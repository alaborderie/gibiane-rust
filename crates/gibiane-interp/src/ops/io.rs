//! `SORT`, `LIRE`, `SAUV` and `REST`.

mod archive;
mod formats;
mod med;
mod vtk;

pub(crate) use vtk::element_values;

use crate::args::{Args, short};
use crate::eval::Interp;
use gibiane_core::ast::Expr;
use gibiane_core::{Error, ErrorKind, Result, SortFormat, Value};
use std::fmt::Write as _;

pub use archive::{restore, save};
pub use formats::{Input, acquire, acquire_misused, read_table};

type Out = Result<Vec<Value>>;

fn file_error(path: &str, e: std::io::Error) -> Error {
    Error::new(ErrorKind::Value, format!("fichier {path} : {e}"))
}

/// The file named by `OPTI SORT`, with the expected extension.
fn target(it: &Interp, extension: &str) -> Result<String> {
    let path = it.options.sort_file.as_ref().ok_or_else(|| Error::operand("donner OPTI SORT 'fichier'"))?;
    Ok(if path.to_lowercase().ends_with(extension) { path.clone() } else { format!("{path}{extension}") })
}

pub fn output(it: &mut Interp, args: &mut Args) -> Out {
    let format = args
        .keyword(&["VTK", "EXCE", "AVS", "GIBI", "MED"])
        .or_else(|| it.options.sort_format.map(SortFormat::name));
    let (text, extension) = match format {
        Some("VTK") => (vtk::grid(it, args)?, ".vtk"),
        Some("EXCE") => (table(args)?, ".csv"),
        Some("AVS") => (formats::avs(it, args)?, ".avs"),
        Some("GIBI") => (formats::summary(it, args)?, ".gibi"),
        Some(_) => {
            med::write(it, args)?;
            return Ok(Vec::new());
        }
        None => return Err(Error::unsupported("SORT sans VTK, EXCE, AVS, GIBI ni MED")),
    };
    write(&target(it, extension)?, &text)?;
    Ok(Vec::new())
}

pub(super) fn write(path: &str, text: &str) -> Result<()> {
    std::fs::write(path, text).map_err(|e| file_error(path, e))
}

fn quoted(text: &str, separator: char) -> String {
    // Only quotes tell an empty word from the empty cell that ends a column.
    if text.trim().is_empty()
        || text.contains([separator, '"', '\n'])
        || (separator == ' ' && text.contains('\t'))
    {
        format!("\"{}\"", text.replace('"', "\"\""))
    } else {
        text.to_owned()
    }
}

/// `SORT EXCE`: one column per list, two per curve.
pub(super) fn table(args: &mut Args) -> Result<String> {
    let separator = match args.after("SEPA")? {
        None => ',',
        Some(item) => match item.as_word().map(short).as_deref() {
            Some("TABU") => '\t',
            Some("VIRG") => ',',
            Some("PVIR") => ';',
            Some("ESPA") => ' ',
            _ => return Err(Error::value(format!("separateur inconnu : {}", item.describe()))),
        },
    };
    let mut columns: Vec<(String, Vec<String>)> = Vec::new();
    let number = |v: &f64| format!("{v:e}");
    for item in args.take_all() {
        let next = columns.len() + 1;
        match &item.value {
            Value::Evolution(e) => {
                for c in &e.curves {
                    columns.push((c.x_name.clone(), c.x.iter().map(number).collect()));
                    columns.push((c.y_name.clone(), c.y.iter().map(number).collect()));
                }
            }
            Value::Reals(v) => columns.push((format!("L{next}"), v.iter().map(number).collect())),
            Value::Ints(v) => columns.push((format!("L{next}"), v.iter().map(i64::to_string).collect())),
            Value::Words(v) => columns.push((format!("L{next}"), v.to_vec())),
            _ => return Err(Error::operand(format!("SORT EXCE refuse {}", item.describe()))),
        }
    }
    if columns.is_empty() {
        return Err(Error::operand("SORT EXCE attend une EVOLUTIO ou un LISTREEL"));
    }
    // Curves often share the name of their abscissa; `LIRE` needs distinct keys.
    // It trims them, except between blanks.
    let mut used = std::collections::HashSet::new();
    columns.iter_mut().for_each(|c| {
        let name = if separator == ' ' { c.0.as_str() } else { c.0.trim() };
        c.0 = vtk::unique(&mut used, name.to_owned());
    });
    let row = |cells: Vec<String>| cells.join(&separator.to_string());
    let mut out = row(columns.iter().map(|c| quoted(&c.0, separator)).collect());
    out.push('\n');
    for i in 0..columns.iter().map(|c| c.1.len()).max().unwrap_or(0) {
        // Between blanks, only quotes can show an empty cell.
        let empty = if separator == ' ' { "\"\"" } else { "" };
        let cells =
            columns.iter().map(|c| c.1.get(i).map_or_else(|| empty.to_owned(), |v| quoted(v, separator)));
        let _ = writeln!(out, "{}", row(cells.collect()));
    }
    Ok(out)
}

/// Variable names written after `SAUV`; `FORMAT` is accepted and ignored.
fn named(operands: &[Expr]) -> Result<Vec<String>> {
    operands
        .iter()
        .filter_map(|e| match e {
            Expr::Str(w) if short(w) == "FORM" => None,
            Expr::Name(n) if short(n) == "FORM" => None,
            Expr::Name(n) => Some(Ok(n.clone())),
            _ => Some(Err(Error::operand("on attend des noms d'objets"))),
        })
        .collect()
}
