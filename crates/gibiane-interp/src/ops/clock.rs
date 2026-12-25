//! `TEMPS` and what it measures: the elapsed time, the processor time of the
//! process and, for each operator, its calls and the elapsed time they took.
//! Memory segments, assistants, procedures and loops are not measured.

use crate::args::{Args, short};
use crate::eval::Interp;
use gibiane_core::{Error, Key, Result, Table, Value};
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::rc::Rc;
use std::time::{Duration, Instant};

/// Processor time this process has used, in milliseconds, where the system tells
/// it: Linux counts it in hundredths of a second.
fn processor_millis() -> Option<i64> {
    let stat = std::fs::read_to_string("/proc/self/stat").ok()?;
    // The command name, in parentheses, may hold blanks.
    let mut fields = stat.rsplit_once(')')?.1.split_whitespace().skip(11);
    let (user, system): (i64, i64) = (fields.next()?.parse().ok()?, fields.next()?.parse().ok()?);
    Some(10 * (user + system))
}

fn millis(duration: Duration) -> i64 {
    i64::try_from(duration.as_millis()).unwrap_or(i64::MAX)
}

/// An instant on both clocks.
#[derive(Clone, Copy)]
struct Mark {
    at: Instant,
    processor: Option<i64>,
}

impl Mark {
    fn now() -> Self {
        Self { at: Instant::now(), processor: processor_millis() }
    }

    /// Elapsed milliseconds from this mark to `now`.
    fn elapsed(self, now: Self) -> i64 {
        millis(now.at.duration_since(self.at))
    }

    fn processor(self, now: Self) -> Option<i64> {
        Some((now.processor? - self.processor?).max(0))
    }

    /// `'HORL'` and `'CPU'`, in milliseconds from this mark to `now`. The
    /// elapsed time stands for the processor time unless `counted`.
    fn table(self, now: Self, counted: bool) -> Value {
        let elapsed = self.elapsed(now);
        let used = self.processor(now).filter(|_| counted).unwrap_or(elapsed);
        table([("HORL", Value::Int(elapsed)), ("CPU", Value::Int(used))])
    }
}

pub struct Timers {
    /// The last `TEMPS 'ZERO'`, or the start.
    zero: Mark,
    /// The last call of `TEMPS`, or the start.
    last: Mark,
    /// Calls of each operator since `zero`, and the elapsed time they took.
    operators: BTreeMap<&'static str, (u64, Duration)>,
}

impl Timers {
    pub fn new() -> Self {
        let now = Mark::now();
        Self { zero: now, last: now, operators: BTreeMap::new() }
    }

    pub fn record(&mut self, operator: &'static str, took: Duration) {
        let entry = self.operators.entry(operator).or_default();
        entry.0 += 1;
        entry.1 += took;
    }
}

fn table<K: Into<String>>(entries: impl IntoIterator<Item = (K, Value)>) -> Value {
    let table: Table = entries.into_iter().map(|(k, v)| (Key::Word(k.into()), v)).collect();
    Value::Table(Rc::new(RefCell::new(table)))
}

fn refuse(word: &str) -> Error {
    Error::unsupported(format!("TEMPS {word}"))
}

/// `TEMPS 'IMPR'`: one line an operator. `'HORL'` or `'APPE'` keeps that column
/// only and sorts on it.
fn print_operators(it: &mut Interp, column: Option<&str>) {
    let mut rows: Vec<_> = it.timers.operators.iter().map(|(n, (c, t))| (*n, *c, *t)).collect();
    match column {
        Some("HORL") => rows.sort_by_key(|r| r.2),
        Some("APPE") => rows.sort_by_key(|r| r.1),
        _ => {}
    }
    let shown = |name: &str, count: String, time: String| match column {
        Some("HORL") => format!(" {name:<9} {time:>12}"),
        Some("APPE") => format!(" {name:<9} {count:>9}"),
        _ => format!(" {name:<9} {count:>9} {time:>12}"),
    };
    it.print(&shown("OPERATEUR", "APPELS".into(), "HORLOGE(ms)".into()));
    for (name, count, time) in rows {
        it.print(&shown(name, count.to_string(), format!("{:.3}", time.as_secs_f64() * 1e3)));
    }
}

/// `TEMPS 'NOEC'`: `DEPART` and `APPEL` hold the times since the start (or the
/// last `'ZERO'`) and since the last call of `TEMPS`, both measured up to `now`,
/// so that `DEPART` is never below `APPEL`; `OPERATEURS` holds, since `'ZERO'`, the calls
/// (`APPE`) and elapsed milliseconds (`HORL`) of each operator.
fn record_table(timers: &Timers, now: Mark) -> Value {
    // Both take the processor time, or both the elapsed one.
    let counted = [timers.zero, timers.last, now].iter().all(|m| m.processor.is_some());
    let operators = timers.operators.iter().map(|(name, (count, took))| {
        let entry = table([
            ("APPE", Value::Int(i64::try_from(*count).unwrap_or(i64::MAX))),
            ("HORL", Value::real(took.as_secs_f64() * 1e3)),
        ]);
        (*name, entry)
    });
    table([
        ("DEPART", timers.zero.table(now, counted)),
        ("APPEL", timers.last.table(now, counted)),
        ("OPERATEURS", table(operators)),
    ])
}

/// `TEMPS`: alone, prints the elapsed and processor times since `'ZERO'`.
/// `'CPU'` gives the processor milliseconds since then (elapsed ones where the
/// system does not count them), `'HORL'` the seconds since 1970, `'NOEC'` a
/// TABLE, `'IMPR'` prints the operators and `'ZERO'` restarts.
pub fn time(it: &mut Interp, args: &mut Args) -> Result<Vec<Value>> {
    let mut option = || args.word().map(|w| short(&w));
    let mode = option();
    let mut column = None;
    while let Some(word) = option() {
        match (mode.as_deref(), word.as_str()) {
            (Some("IMPR"), "HORL" | "APPE") if column.is_none() => column = Some(word),
            (Some(mode), _) => return Err(refuse(&format!("{mode} {word}"))),
            (None, _) => return Err(refuse(&word)),
        }
    }
    // One reading of both clocks serves the whole call and starts the next one.
    let now = Mark::now();
    let results = match mode.as_deref() {
        None => {
            let line = format!(" temps ecoule : {} ms", it.timers.zero.elapsed(now));
            it.print(&line);
            if let Some(used) = it.timers.zero.processor(now) {
                it.print(&format!(" temps CPU : {used} ms"));
            }
            Vec::new()
        }
        Some("HORL") => {
            let date = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH);
            vec![Value::Int(date.map_or(0, |d| i64::try_from(d.as_secs()).unwrap_or(i64::MAX)))]
        }
        Some("CPU") => {
            let zero = it.timers.zero;
            vec![Value::Int(zero.processor(now).unwrap_or_else(|| zero.elapsed(now)))]
        }
        Some("NOEC") => vec![record_table(&it.timers, now)],
        Some("IMPR") => {
            print_operators(it, column.as_deref());
            Vec::new()
        }
        Some("ZERO") => {
            it.timers.zero = now;
            it.timers.operators.clear();
            Vec::new()
        }
        Some(other) => return Err(refuse(other)),
    };
    it.timers.last = now;
    Ok(results)
}
