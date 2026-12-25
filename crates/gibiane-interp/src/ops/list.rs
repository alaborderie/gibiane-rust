use crate::args::{Args, Item, Origin, number, short};
use crate::eval::Interp;
use gibiane_core::{Curve, Error, Evolution, Key, Mesh, NodeField, Result, Value};
use std::cell::RefCell;
use std::collections::HashSet;
use std::f64::consts::{LOG2_E, SQRT_2};
use std::iter::{Peekable, repeat_n};
use std::rc::Rc;
use std::vec::IntoIter;

type Out = Result<Vec<Value>>;

/// Lists longer than this are refused rather than exhausting memory.
const MAX_LIST: usize = 50_000_000;

fn check_length(len: usize, extra: usize) -> Result<()> {
    if extra > MAX_LIST.saturating_sub(len) {
        return Err(Error::value("liste trop longue"));
    }
    Ok(())
}

/// Reads `value` or `n * value`, where `item` is the first of them.
fn repeated<T>(
    item: Item,
    rest: &mut Peekable<IntoIter<Item>>,
    read: impl Fn(&Item) -> Option<T>,
) -> Result<(usize, T)> {
    let (count, item) = if rest.next_if(|i| i.is_symbol("*")).is_some() {
        let count = number(&item)
            .filter(|n| *n >= 0.0 && n.fract() == 0.0)
            .ok_or_else(|| Error::operand("la repetition s'ecrit nombre entier * valeur"))?;
        let value = rest.next().ok_or_else(|| Error::operand("il manque la valeur a repeter"))?;
        (count as usize, value)
    } else {
        (1, item)
    };
    let value = read(&item).ok_or_else(|| Error::operand(format!("element refuse : {}", item.describe())))?;
    Ok((count, value))
}

/// Expands `PAS`, `NPAS` and `n * value` shared by PROG and LECT.
fn progression<T: Copy>(
    args: &mut Args,
    read: impl Fn(&Item) -> Option<T>,
    span: impl Fn(T, T, T) -> Result<usize>,
    at: impl Fn(T, T, usize) -> Result<T>,
    snap_last: bool,
) -> Result<Vec<T>> {
    let mut items = args.take_all().into_iter().peekable();
    let mut out: Vec<T> = Vec::new();
    while let Some(item) = items.next() {
        if !item.as_word().is_some_and(|w| short(w) == "PAS") {
            let (count, value) = repeated(item, &mut items, &read)?;
            check_length(out.len(), count)?;
            out.extend(repeat_n(value, count));
            continue;
        }
        let start = *out.last().ok_or_else(|| Error::operand("PAS sans valeur de depart"))?;
        let step =
            items.next().and_then(|i| read(&i)).ok_or_else(|| Error::operand("PAS attend un nombre"))?;
        let next = items.next().ok_or_else(|| Error::operand("PAS attend une valeur finale ou NPAS"))?;
        if next.as_word().is_some_and(|w| short(w) == "NPAS") {
            let count = match items.next().map(|i| i.value) {
                Some(Value::Int(n)) if n >= 0 => n as usize,
                _ => return Err(Error::operand("NPAS attend un ENTIER positif ou nul")),
            };
            check_length(out.len(), count)?;
            for i in 1..=count {
                out.push(at(start, step, i)?);
            }
            continue;
        }
        // The final value may itself be repeated: `9. PAS 2. 3 * 13.`
        let (repeats, end) = repeated(next, &mut items, &read)?;
        let count = span(start, step, end)?;
        check_length(out.len(), count.saturating_add(repeats))?;
        for i in 1..=count {
            out.push(if snap_last && count == 1 { end } else { at(start, step, i)? });
        }
        out.extend(repeat_n(end, repeats.saturating_sub(1)));
    }
    Ok(out)
}

/// `PROG 'SINU' f ['AMPL' a] ['PHAS' p] times`: `a * sin(360 f t + p)` at each
/// time, angles in degrees as for `SIN`.
fn sine(args: &mut Args) -> Result<Vec<f64>> {
    let amplitude = args.real_after("AMPL")?.unwrap_or(1.0);
    let phase = args.real_after("PHAS")?.unwrap_or(0.0);
    let times = args.need_reals()?;
    let frequency = args.need_real()?;
    if let Some(extra) = args.items.first() {
        return Err(Error::operand(format!("operande en trop : {}", extra.describe())));
    }
    Ok(times
        .iter()
        .map(|t| amplitude * (360.0 * frequency * t + phase).rem_euclid(360.0).to_radians().sin())
        .collect())
}

/// `PROG a 'LOGA' b 'NPAS' n`: `n + 1` values in geometric progression.
fn geometric(args: &mut Args) -> Result<Vec<f64>> {
    let count = match args.after("NPAS")?.map(|i| i.value) {
        Some(Value::Int(n)) if n >= 1 => n as usize,
        _ => return Err(Error::operand("PROG LOGA attend NPAS et un ENTIER positif")),
    };
    check_length(1, count)?;
    let (first, last) = (args.need_real()?, args.need_real()?);
    // Not `first * last`, which underflows to zero for tiny bounds.
    if first == 0.0 || last == 0.0 || (first < 0.0) != (last < 0.0) {
        return Err(Error::value("PROG LOGA : bornes nulles ou de signes opposes"));
    }
    let ((m_first, e_first), (m_last, mut e_last)) = (split(first), split(last));
    // Keeps the mantissas within a factor sqrt 2 of each other, so that their
    // difference is exact and their logarithm never cancels the exponents.
    let mut near = m_last;
    if near > m_first * SQRT_2 {
        (near, e_last) = (near / 2.0, e_last + 1);
    } else if near < m_first / SQRT_2 {
        (near, e_last) = (near * 2.0, e_last - 1);
    }
    // log2 |last / first| is `doublings + rest`, a whole number and a small one.
    let doublings = i64::from(e_last - e_first);
    let rest = ((near - m_first) / m_first).ln_1p() * LOG2_E;
    let mut out = vec![first];
    for i in 1..count {
        // Grows from the nearer bound.
        let (mantissa, exponent, steps) =
            if i <= count - i { (m_first, e_first, i as i64) } else { (near, e_last, -((count - i) as i64)) };
        // The power of two stays apart from the mantissa until the end: a
        // subnormal value is rounded once.
        let (whole, part) = (doublings * steps, count as i64);
        let fraction = (whole.rem_euclid(part) as f64 + steps as f64 * rest) / part as f64;
        let value = join(mantissa * fraction.exp2(), exponent + whole.div_euclid(part) as i32);
        // Rounding must neither leave the bounds nor turn back.
        let previous = out[i - 1];
        out.push(value.copysign(first).clamp(previous.min(last), previous.max(last)));
    }
    out.push(last);
    Ok(out)
}

/// 2^`exponent`, for the exponent of a normal number.
fn power_of_two(exponent: i32) -> f64 {
    f64::from_bits(((exponent + 1023) as u64) << 52)
}

/// The mantissa in [1, 2) and the exponent of a finite non-zero `|x|`.
fn split(x: f64) -> (f64, i32) {
    // A subnormal is first brought among the normal numbers.
    let (x, shift) = if x.is_subnormal() { (x.abs() * power_of_two(54), 54) } else { (x.abs(), 0) };
    let mantissa = f64::from_bits(x.to_bits() & (u64::MAX >> 12) | 1.0_f64.to_bits());
    (mantissa, (x.to_bits() >> 52) as i32 - 1023 - shift)
}

/// `mantissa * 2^exponent`. The first product stays normal, so that only the
/// second one can round.
fn join(mantissa: f64, exponent: i32) -> f64 {
    let half = exponent / 2;
    mantissa * power_of_two(half) * power_of_two(exponent - half)
}

pub fn reals(_: &mut Interp, args: &mut Args) -> Out {
    match args.keyword(&["SINU", "LINE", "EXPO", "LOGA"]) {
        None => {}
        Some("SINU") => return Ok(vec![Value::Reals(Rc::new(sine(args)?))]),
        Some("LOGA") => return Ok(vec![Value::Reals(Rc::new(geometric(args)?))]),
        Some(option) => return Err(Error::unsupported(format!("option {option} de PROG"))),
    }
    let list = progression(
        args,
        number,
        |start, step, end| {
            let ratio = (end - start) / step;
            // An incoherent step leaves just the two bounds.
            Ok(if ratio.is_finite() && ratio > 0.0 { (ratio.round() as usize).max(1) } else { 1 })
        },
        |start, step, i| Ok(start + step * i as f64),
        true,
    )?;
    Ok(vec![Value::Reals(Rc::new(list))])
}

pub fn ints(_: &mut Interp, args: &mut Args) -> Out {
    let list = progression(
        args,
        |i| match i.value {
            Value::Int(v) => Some(v),
            _ => None,
        },
        |start, step, end| {
            let gap = end.checked_sub(start);
            match gap.and_then(|g| g.checked_rem(step).map(|r| (r, g.wrapping_div(step)))) {
                Some((0, n)) if n >= 0 => Ok(n as usize),
                _ => Err(Error::value(format!("PAS {step} ne divise pas l'intervalle {start} {end}"))),
            }
        },
        |start, step, i| {
            step.checked_mul(i as i64)
                .and_then(|d| start.checked_add(d))
                .ok_or_else(|| Error::value("debordement d'ENTIER"))
        },
        false,
    )?;
    Ok(vec![Value::Ints(Rc::new(list))])
}

pub fn words(_: &mut Interp, args: &mut Args) -> Out {
    let mut items = args.take_all().into_iter().peekable();
    let mut out = Vec::new();
    while let Some(item) = items.next() {
        let (count, word) = repeated(item, &mut items, |i| i.as_word().map(|w| w.trim_end().to_owned()))?;
        check_length(out.len(), count)?;
        out.extend(repeat_n(word, count));
    }
    Ok(vec![Value::Words(Rc::new(out))])
}

/// `SUIT (CHPO1 (CHPO2 ...))`: a LISTCHPO, empty without a field.
pub fn fields(_: &mut Interp, args: &mut Args) -> Out {
    let list: Vec<NodeField> = std::iter::from_fn(|| args.node_field()).map(|f| (*f).clone()).collect();
    Ok(vec![Value::NodeFields(Rc::new(list))])
}

pub fn table(_: &mut Interp, args: &mut Args) -> Out {
    // `TABLE T2` gives another name to the same table.
    if let Some(t) = args.table() {
        return Ok(vec![Value::Table(t)]);
    }
    let table = Interp::new_table();
    if let (Some(subtype), Value::Table(t)) = (args.word(), &table) {
        t.borrow_mut().insert(Key::Word("SOUSTYPE".into()), Value::word(&subtype));
    }
    Ok(vec![table])
}

fn numbered(values: impl Iterator<Item = Value>) -> Value {
    let table = Interp::new_table();
    if let Value::Table(t) = &table {
        t.borrow_mut().extend(values.zip(1..).map(|(v, i)| (Key::Int(i), v)));
    }
    table
}

pub fn indices(_: &mut Interp, args: &mut Args) -> Out {
    let t = args.need_table()?;
    let keys: Vec<Value> = t.borrow().keys().map(Key::value).collect();
    Ok(vec![numbered(keys.into_iter())])
}

/// 1-based position checked against a length.
fn rank(i: i64, len: usize) -> Result<usize> {
    usize::try_from(i - 1)
        .ok()
        .filter(|&i| i < len)
        .ok_or_else(|| Error::value(format!("rang {i} hors de l'intervalle 1 a {len}")))
}

fn pick<T: Clone>(list: &[T], ranks: &[i64]) -> Result<Vec<T>> {
    ranks.iter().map(|&i| rank(i, list.len()).map(|i| list[i].clone())).collect()
}

fn mesh_of_nodes(field: &NodeField) -> Value {
    Value::Mesh(Rc::new(Mesh::points(field.nodes(), "DEFA")))
}

fn word_list(names: impl Iterator<Item = String>) -> Value {
    Value::Words(Rc::new(names.collect()))
}

pub fn extract(it: &mut Interp, args: &mut Args) -> Out {
    if let Some(at) = args.items.iter().position(|i| matches!(i.value, Value::Cloud(_))) {
        let Value::Cloud(cloud) = args.remove(at).value else { unreachable!("position() matched") };
        let name = args.need_word()?;
        let column = cloud.iter().find(|c| c.0 == name);
        let column = column.ok_or_else(|| Error::value(format!("NUAGE sans composante {name}")))?;
        return Ok(vec![column.1.clone()]);
    }
    if let Some(list) = args.node_fields() {
        return Ok(vec![match args.ints() {
            Some(ranks) => Value::NodeFields(Rc::new(pick(&list, &ranks)?)),
            None => Value::NodeField(Rc::new(list[rank(args.need_int()?, list.len())?].clone())),
        }]);
    }
    if let Some(f) = args.node_field() {
        return extract_node_field(it, args, &f).map(|v| vec![v]);
    }
    if let Some(f) = args.elem_field() {
        return Ok(vec![match args.keyword(&["MAIL", "COMP", "TYPE", "TITR"]) {
            Some("MAIL") => {
                let zones = f.zones.iter().map(|z| Mesh::single((*z.support).clone()));
                Value::Mesh(Rc::new(zones.reduce(|a, b| a.union(&b)).unwrap_or_default()))
            }
            Some("COMP") => word_list(f.component_names().into_iter()),
            Some(_) => Value::word(&f.subtype),
            None => {
                let name = args.need_word()?;
                let (zone, elem, point) = (args.need_int()?, args.need_int()?, args.need_int()?);
                let zone = &f.zones[rank(zone, f.zones.len())?];
                let values = zone
                    .comp(&name)
                    .ok_or_else(|| Error::value(format!("composante {name} absente de cette zone")))?;
                let elem = rank(elem, zone.support.len())?;
                Value::real(values[elem * zone.per_elem + rank(point, zone.per_elem)?])
            }
        }]);
    }
    if let Some(m) = args.model() {
        return match args.keyword(&["MAIL"]) {
            Some(_) => {
                let zones = m.zones.iter().map(|z| Mesh::single((*z.support).clone()));
                Ok(vec![Value::Mesh(Rc::new(zones.reduce(|a, b| a.union(&b)).unwrap_or_default()))])
            }
            None => Err(Error::unsupported("cette extraction d'un MMODEL")),
        };
    }
    if let Some(e) = args.evolution() {
        let axis = args.keyword(&["ABSC", "ORDO", "COUR"]);
        let n = args.int().unwrap_or(1);
        let curve = &e.curves[rank(n, e.curves.len())?];
        return Ok(vec![match axis {
            Some("ABSC") => Value::Reals(Rc::new(curve.x.clone())),
            Some("ORDO") => Value::Reals(Rc::new(curve.y.clone())),
            Some(_) => Value::Evolution(Rc::new(Evolution { curves: vec![curve.clone()] })),
            None => {
                let name = args.need_word()?;
                let named = e.curves.iter().find_map(|c| match &name {
                    n if *n == c.x_name => Some(c.x.clone()),
                    n if *n == c.y_name => Some(c.y.clone()),
                    _ => None,
                });
                Value::Reals(Rc::new(
                    named.ok_or_else(|| Error::value(format!("aucune liste nommee {name}")))?,
                ))
            }
        }]);
    }
    // A LISTENTI may be the list itself or the ranks to take from another.
    if let Some(list) = args.reals() {
        return Ok(vec![match args.ints() {
            Some(ranks) => Value::Reals(Rc::new(pick(&list, &ranks)?)),
            None => Value::real(list[rank(args.need_int()?, list.len())?]),
        }]);
    }
    if let Some(list) = args.words() {
        return Ok(vec![match args.ints() {
            Some(ranks) => Value::Words(Rc::new(pick(&list, &ranks)?)),
            None => Value::word(&list[rank(args.need_int()?, list.len())?]),
        }]);
    }
    if let Some(at) = args.items.iter().position(|i| i.as_word().is_some()) {
        let item = args.remove(at);
        let text: Vec<char> = item.as_word().unwrap_or_default().chars().collect();
        let picked = match args.ints() {
            Some(ranks) => pick(&text, &ranks)?,
            None => {
                let first = args.need_int()?;
                let last = args.int().unwrap_or(text.len() as i64);
                let (first, last) = (rank(first, text.len())?, rank(last, text.len())?);
                text.get(first..=last)
                    .ok_or_else(|| Error::value("bornes de sous-chaine inversees"))?
                    .to_vec()
            }
        };
        return Ok(vec![Value::word(&picked.into_iter().collect::<String>())]);
    }
    let list = args.need_ints()?;
    Ok(vec![match args.ints() {
        Some(ranks) => Value::Ints(Rc::new(pick(&list, &ranks)?)),
        None => Value::Int(list[rank(args.need_int()?, list.len())?]),
    }])
}

fn extract_node_field(it: &mut Interp, args: &mut Args, f: &NodeField) -> Result<Value> {
    match args.keyword(&["MAIL", "COMP", "TITR", "TYPE", "NATU", "VALE"]) {
        Some("MAIL") => return Ok(mesh_of_nodes(f)),
        Some("COMP") => return Ok(word_list(f.comps.iter().map(|c| c.0.clone()))),
        Some("TITR") => return Ok(Value::word(&f.title)),
        Some("NATU") => return Ok(Value::word(f.nature.name())),
        Some("TYPE") => return Ok(Value::word("")),
        Some(_) => {
            let names = match (args.words(), args.word()) {
                (Some(list), _) => list.to_vec(),
                (None, Some(name)) => vec![name],
                (None, None) => f.comps.iter().map(|c| c.0.clone()).collect(),
            };
            let nodes = args.geometry().map(|m| m.nodes());
            let mut out = Vec::new();
            for name in &names {
                let values = component(f, name)?;
                match &nodes {
                    None => out.extend(values.values()),
                    Some(nodes) => {
                        for n in nodes {
                            out.push(*values.get(n).ok_or_else(|| absent(it, name, *n))?);
                        }
                    }
                }
            }
            return Ok(Value::Reals(Rc::new(out)));
        }
        None => {}
    }
    let name = args.need_word()?;
    let node = args.need_point()?;
    let value = component(f, &name)?.get(&node).copied();
    value.map(Value::real).ok_or_else(|| absent(it, &name, node))
}

fn component<'f>(f: &'f NodeField, name: &str) -> Result<&'f gibiane_core::field::NodeValues> {
    f.comp(name.trim_end()).ok_or_else(|| {
        let known: Vec<&str> = f.comps.iter().map(|c| c.0.as_str()).collect();
        Error::value(format!("composante {name} absente du CHPOINT ({})", known.join(" ")))
    })
}

fn absent(it: &Interp, name: &str, node: usize) -> Error {
    let [x, y, z] = it.nodes.xyz(node);
    Error::value(format!("pas de valeur de {name} au point ({x}, {y}, {z})"))
}

pub fn dimension(_: &mut Interp, args: &mut Args) -> Out {
    let item = args.pop().ok_or_else(|| args.missing("objet dimensionne"))?;
    let n = match &item.value {
        Value::Word(w) => w.chars().count(),
        Value::Reals(v) => v.len(),
        Value::Ints(v) => v.len(),
        Value::Words(v) => v.len(),
        Value::NodeFields(v) => v.len(),
        Value::Table(t) => t.borrow().len(),
        Value::Evolution(e) => e.curves.len(),
        Value::Loading(l) => l.len(),
        Value::Deformed(d) => d.len(),
        Value::Cloud(c) => c.len(),
        _ => return Err(Error::operand(format!("pas de dimension pour {}", item.describe()))),
    };
    Ok(vec![Value::Int(n as i64)])
}

pub fn exists(_: &mut Interp, args: &mut Args) -> Out {
    let item = args.pop().ok_or_else(|| args.missing("nom ou TABLE"))?;
    let Some(sought) = args.pop() else {
        // A bare name that was never assigned does not exist.
        let absent = matches!(item.value, Value::Null) || item.origin == Origin::Unset;
        return Ok(vec![Value::Bool(!absent)]);
    };
    let word = sought.as_word().map(str::trim_end);
    let found = match (&item.value, &sought.value) {
        (Value::Table(t), key) => t.borrow().contains_key(&Key::try_from(key)?),
        (Value::Ints(list), Value::Int(v)) => list.contains(v),
        (Value::Reals(list), v) if number(&sought).is_some() => {
            let tolerance = args.real().unwrap_or(0.0);
            let v = match v {
                Value::Int(i) => *i as f64,
                Value::Real(r) => r.value(),
                _ => f64::NAN,
            };
            list.iter().any(|x| (x - v).abs() <= tolerance)
        }
        (Value::Words(list), _) if word.is_some() => list.iter().any(|w| Some(w.trim_end()) == word),
        (Value::NodeField(f), _) if word.is_some() => f.comps.iter().any(|c| Some(c.0.as_str()) == word),
        (Value::ElemField(f), _) if word.is_some() => {
            f.component_names().iter().any(|c| Some(c.as_str()) == word)
        }
        _ => {
            return Err(Error::operand(format!(
                "recherche impossible de {} dans {}",
                sought.describe(),
                item.describe()
            )));
        }
    };
    Ok(vec![Value::Bool(found)])
}

/// Components named by a MOT or a LISTMOTS, each of which must be one of `known`.
fn named_components(args: &mut Args, kind: &str, known: &[String]) -> Result<Vec<String>> {
    let names: Vec<String> = match args.words() {
        Some(list) => list.iter().map(|n| n.trim_end().to_owned()).collect(),
        None => vec![args.need_word()?],
    };
    match names.iter().find(|n| !known.contains(n)) {
        None => Ok(names),
        Some(n) => Err(Error::value(format!("composante {n} absente du {kind} ({})", known.join(" ")))),
    }
}

/// `ENLE list ranks`, `ENLE table key` and `ENLE field components`: a new object without
/// them. All of them must be there.
pub fn remove(_: &mut Interp, args: &mut Args) -> Out {
    if let Some(f) = args.elem_field() {
        let mut known = f.component_names();
        known.extend(f.zones.iter().flat_map(|z| &z.curves).map(|c| c.0.clone()));
        let names = named_components(args, "MCHAML", &known)?;
        let mut out = (*f).clone();
        for zone in &mut out.zones {
            zone.comps.retain(|c| !names.contains(&c.0));
            zone.given.retain(|c| !names.contains(&c.0));
            zone.curves.retain(|c| !names.contains(&c.0));
        }
        out.zones.retain(|z| !(z.comps.is_empty() && z.curves.is_empty()));
        return Ok(vec![Value::ElemField(Rc::new(out))]);
    }
    if let Some(t) = args.table() {
        let key = args.pop().ok_or_else(|| args.missing("indice"))?;
        // The source keeps its entry.
        let mut out = t.borrow().clone();
        if out.remove(&Key::try_from(&key.value)?).is_none() {
            return Err(Error::value(format!("indice absent de la TABLE : {}", key.describe())));
        }
        return Ok(vec![Value::Table(Rc::new(RefCell::new(out)))]);
    }
    if let Some(f) = args.node_field() {
        let known: Vec<String> = f.comps.iter().map(|c| c.0.clone()).collect();
        let names = named_components(args, "CHPOINT", &known)?;
        let mut out = (*f).clone();
        out.comps.retain(|c| !names.contains(&c.0));
        return Ok(vec![Value::NodeField(Rc::new(out))]);
    }
    // `ENLE L N` or `ENLE L ranks`, all ranks of the list as given.
    let (list, mut values) = list_operand(args)?;
    let ranks = match args.ints() {
        Some(ranks) => ranks.to_vec(),
        None => vec![args.need_int()?],
    };
    let gone = ranks.iter().map(|&n| rank(n, values.len())).collect::<Result<HashSet<_>>>()?;
    let mut at = 0..;
    values.retain(|_| !at.next().is_some_and(|i| gone.contains(&i)));
    Ok(vec![same_list(&list, &values)?])
}

pub fn replace(_: &mut Interp, args: &mut Args) -> Out {
    let (list, mut values) = list_operand(args)?;
    let at = rank(args.need_int()?, values.len())?;
    values[at] = args.pop().ok_or_else(|| args.missing("valeur a mettre"))?.value;
    Ok(vec![same_list(&list, &values)?])
}

/// `INSE L N V`: the new value takes rank N, one past the end included. `V` may
/// be a list of the same type, whose first value takes rank N.
pub fn insert(_: &mut Interp, args: &mut Args) -> Out {
    // Neither a table nor a field has ranks, whatever list comes after it.
    let first = args.items.iter().find(|i| !matches!(i.value, Value::Int(_) | Value::Real(_)));
    if let Some(item) = first
        && matches!(item.value, Value::Table(_) | Value::NodeField(_) | Value::ElemField(_))
    {
        return Err(Error::operand(format!("INSE attend une liste, pas {}", item.describe())));
    }
    let (list, mut values) = list_operand(args)?;
    let at = rank(args.need_int()?, values.len() + 1)?;
    let new = args.pop().ok_or_else(|| args.missing("valeur a inserer"))?.value;
    let new = if new.type_name() == list.type_name() { elements(&new) } else { vec![new] };
    check_length(values.len(), new.len())?;
    values.splice(at..at, new);
    Ok(vec![same_list(&list, &values)?])
}

/// The first list operand and its values.
fn list_operand(args: &mut Args) -> Result<(Value, Vec<Value>)> {
    let at = args
        .items
        .iter()
        .position(|i| {
            matches!(i.value, Value::Reals(_) | Value::Ints(_) | Value::Words(_) | Value::NodeFields(_))
        })
        .ok_or_else(|| args.missing("LISTREEL, LISTENTI, LISTMOTS ou LISTCHPO"))?;
    let list = args.remove(at).value;
    let values = elements(&list);
    Ok((list, values))
}

fn elements(list: &Value) -> Vec<Value> {
    match list {
        Value::Reals(v) => v.iter().map(|x| Value::real(*x)).collect(),
        Value::Ints(v) => v.iter().map(|x| Value::Int(*x)).collect(),
        Value::Words(v) => v.iter().map(|x| Value::word(x)).collect(),
        Value::NodeFields(v) => v.iter().map(|x| Value::NodeField(Rc::new(x.clone()))).collect(),
        _ => Vec::new(),
    }
}

/// A list of the type of `model`, which every value must suit.
fn same_list(model: &Value, values: &[Value]) -> Result<Value> {
    let wrong =
        |v: &Value| Error::operand(format!("valeur de type {} refusee dans cette liste", v.type_name()));
    Ok(match model {
        Value::Reals(_) => Value::Reals(Rc::new(
            values
                .iter()
                .map(|v| match v.coerce("FLOTTANT") {
                    Some(Value::Real(x)) => Ok(x.value()),
                    _ => Err(wrong(v)),
                })
                .collect::<Result<_>>()?,
        )),
        Value::Ints(_) => Value::Ints(Rc::new(
            values
                .iter()
                .map(|v| match v {
                    Value::Int(x) => Ok(*x),
                    _ => Err(wrong(v)),
                })
                .collect::<Result<_>>()?,
        )),
        Value::NodeFields(_) => Value::NodeFields(Rc::new(
            values
                .iter()
                .map(|v| match v {
                    Value::NodeField(x) => Ok((**x).clone()),
                    _ => Err(wrong(v)),
                })
                .collect::<Result<_>>()?,
        )),
        _ => Value::Words(Rc::new(
            values
                .iter()
                .map(|v| match v {
                    Value::Word(x) => Ok(x.to_string()),
                    _ => Err(wrong(v)),
                })
                .collect::<Result<_>>()?,
        )),
    })
}

pub fn sort(_: &mut Interp, args: &mut Args) -> Out {
    let descending = match args.keyword(&["CROI", "DECR"]) {
        Some(order) => order == "DECR",
        None => false,
    };
    if let Some(list) = args.reals() {
        let mut out = list.to_vec();
        out.sort_by(f64::total_cmp);
        if descending {
            out.reverse();
        }
        return Ok(vec![Value::Reals(Rc::new(out))]);
    }
    let mut out = args.need_ints()?.to_vec();
    out.sort_unstable();
    if descending {
        out.reverse();
    }
    Ok(vec![Value::Ints(Rc::new(out))])
}

pub fn evolution(it: &mut Interp, args: &mut Args) -> Out {
    match args.keyword(&["MANU", "CHPO"]) {
        Some("MANU") => {
            let mut names = Vec::new();
            let mut lists = Vec::new();
            for item in args.take_all() {
                match &item.value {
                    Value::Reals(v) => lists.push(v.to_vec()),
                    Value::Word(w) => names.push((lists.len(), w.trim_end().to_owned())),
                    _ => return Err(Error::operand(format!("operande refuse : {}", item.describe()))),
                }
            }
            let [x, y] = <[Vec<f64>; 2]>::try_from(lists)
                .map_err(|_| Error::operand("EVOL MANU attend deux LISTREEL"))?;
            if x.len() != y.len() {
                return Err(Error::value("EVOL MANU : abscisses et ordonnees de longueurs differentes"));
            }
            // The word just before a list is its name; an earlier one is a colour.
            let name = |i: usize| {
                let found = names.iter().rev().find(|n| n.0 == i);
                found.map_or(String::new(), |n| n.1.clone())
            };
            Ok(vec![Value::Evolution(Rc::new(Evolution {
                curves: vec![Curve { x_name: name(0), y_name: name(1), x, y }],
            }))])
        }
        Some(_) => {
            let field = args.need_node_field()?;
            let line = args.need_mesh()?;
            let name = match args.word() {
                Some(name) => name,
                None if field.comps.len() == 1 => field.comps[0].0.clone(),
                None => return Err(args.missing("MOT (nom de composante)")),
            };
            let values = component(&field, &name)?;
            let mut curve =
                Curve { x_name: "ABS".into(), y_name: name.clone(), x: Vec::new(), y: Vec::new() };
            let mut previous = None;
            let mut s = 0.0;
            for n in gibiane_mesh::polyline(&line)? {
                s += previous.map_or(0.0, |p| it.nodes.distance(p, n));
                previous = Some(n);
                curve.x.push(s);
                curve.y.push(*values.get(&n).ok_or_else(|| absent(it, &name, n))?);
            }
            Ok(vec![Value::Evolution(Rc::new(Evolution { curves: vec![curve] }))])
        }
        None => Err(Error::unsupported("cette option de EVOL (MANU et CHPO sont disponibles)")),
    }
}

pub fn interpolate(_: &mut Interp, args: &mut Args) -> Out {
    if args.keyword(&["SPLI", "GAUS", "RATI"]).is_some() {
        return Err(Error::unsupported("IPOL autre que lineaire"));
    }
    let lists: Vec<Rc<Vec<f64>>> = std::iter::from_fn(|| args.reals()).collect();
    let (wanted, x, y) = match (args.evolution(), lists.as_slice()) {
        (Some(e), rest) if !e.curves.is_empty() => {
            let c = &e.curves[0];
            (rest.first().cloned(), c.x.clone(), c.y.clone())
        }
        (None, [x, y]) => (None, x.to_vec(), y.to_vec()),
        (None, [at, x, y]) => (Some(at.clone()), x.to_vec(), y.to_vec()),
        _ => return Err(args.missing("deux LISTREEL ou une EVOLUTIO")),
    };
    let at = interpolation(&x, &y)?;
    if let Some(list) = wanted {
        return Ok(vec![Value::Reals(Rc::new(list.iter().map(|&v| at(v)).collect()))]);
    }
    if let Some(f) = args.node_field() {
        return Ok(vec![Value::NodeField(Rc::new(f.map(at)))]);
    }
    if let Some(f) = args.elem_field() {
        return Ok(vec![Value::ElemField(Rc::new(f.map(at)))]);
    }
    Ok(vec![Value::real(at(args.need_real()?))])
}

/// Piecewise linear function through the points, constant beyond its ends.
pub fn interpolation(x: &[f64], y: &[f64]) -> Result<impl Fn(f64) -> f64 + use<>> {
    if x.len() != y.len() || x.is_empty() {
        return Err(Error::value("IPOL : listes vides ou de longueurs differentes"));
    }
    let mut points: Vec<(f64, f64)> = x.iter().copied().zip(y.iter().copied()).collect();
    if points[0].0 > points[points.len() - 1].0 {
        points.reverse();
    }
    if points.windows(2).any(|p| p[0].0 >= p[1].0) {
        return Err(Error::value("IPOL : abscisses non monotones"));
    }
    Ok(move |v: f64| {
        let i = points.partition_point(|p| p.0 < v);
        match (i.checked_sub(1).map(|i| points[i]), points.get(i)) {
            (Some(a), Some(&b)) => a.1 + (b.1 - a.1) * (v - a.0) / (b.0 - a.0),
            (None, Some(&b)) => b.1,
            (Some(a), None) => a.1,
            (None, None) => f64::NAN,
        }
    })
}

/// `SOMM`: trapezoidal integral of each curve.
pub fn integrate(_: &mut Interp, args: &mut Args) -> Out {
    let absolute = args.keyword(&["ABSO"]).is_some();
    let e = args.need_evolution()?;
    let measure = |v: f64| if absolute { v.abs() } else { v };
    let sums = e
        .curves
        .iter()
        .map(|c| {
            c.x.windows(2)
                .zip(c.y.windows(2))
                .map(|(x, y)| 0.5 * (x[1] - x[0]) * (measure(y[0]) + measure(y[1])))
                .sum()
        })
        .collect();
    Ok(vec![Value::Reals(Rc::new(sums))])
}
