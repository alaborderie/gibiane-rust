//! `SORT AVS` and `GIBI`, and reading with `ACQU` and `LIRE`.

use super::vtk::{Export, collect, element_means, label, unique};
use super::{Out, file_error};
use crate::args::{Args, short};
use crate::eval::Interp;
use gibiane_core::ast::Expr;
use gibiane_core::{ElemKind, Error, Key, NodeId, Real, Result, Value};
use std::collections::{HashMap, HashSet, VecDeque};
use std::fmt::Write as _;
use std::io::Read as _;
use std::rc::Rc;

/// AVS UCD cell name and the Gibiane local node at each UCD position. UCD has
/// linear cells only, and lists the apex of a pyramid first.
fn ucd_cell(kind: ElemKind) -> (&'static str, &'static [usize]) {
    match kind {
        ElemKind::Poi1 => ("pt", &[0]),
        ElemKind::Seg2 => ("line", &[0, 1]),
        ElemKind::Seg3 => ("line", &[0, 2]),
        ElemKind::Tri3 => ("tri", &[0, 1, 2]),
        ElemKind::Tri6 => ("tri", &[0, 2, 4]),
        ElemKind::Qua4 => ("quad", &[0, 1, 2, 3]),
        ElemKind::Qua8 => ("quad", &[0, 2, 4, 6]),
        ElemKind::Tet4 => ("tet", &[0, 1, 2, 3]),
        ElemKind::Te10 => ("tet", kind.corners()),
        ElemKind::Pyr5 => ("pyr", &[4, 0, 1, 2, 3]),
        ElemKind::Pri6 => ("prism", &[0, 1, 2, 3, 4, 5]),
        ElemKind::Cub8 | ElemKind::Cu20 | ElemKind::Cu27 => ("hex", kind.corners()),
        ElemKind::Tri7 => ("tri", kind.corners()),
        ElemKind::Qua9 => ("quad", kind.corners()),
        ElemKind::Te15 => ("tet", kind.corners()),
        ElemKind::Py13 | ElemKind::Py19 => ("pyr", &[12, 0, 2, 4, 6]),
        ElemKind::Pr15 | ElemKind::Pr21 => ("prism", kind.corners()),
        // The outline goes round both sides.
        ElemKind::Rac2 => ("quad", &[0, 1, 3, 2]),
        ElemKind::Rac3 => ("quad", &[0, 2, 5, 3]),
        ElemKind::Lia3 | ElemKind::Lia6 => ("prism", kind.corners()),
        ElemKind::Lia4 | ElemKind::Lia8 => ("hex", kind.corners()),
    }
}

/// One UCD data block: a value per component for each of `count` entities.
fn ucd_data(out: &mut String, columns: &[(String, Vec<f64>)], count: usize) {
    if columns.is_empty() {
        return;
    }
    let _ = writeln!(out, "{}{}", columns.len(), " 1".repeat(columns.len()));
    for (name, _) in columns {
        let _ = writeln!(out, "{name}, none");
    }
    for i in 0..count {
        let values: String = columns.iter().map(|c| format!(" {:e}", c.1[i])).collect();
        let _ = writeln!(out, "{}{values}", i + 1);
    }
}

/// `SORT AVS`: ASCII UCD. Quadratic elements are written with their corners.
pub(super) fn avs(it: &mut Interp, args: &mut Args) -> Result<String> {
    let Export { mesh, nodal, cells, .. } = collect(args)?;
    if mesh.zones.iter().any(|z| z.kind.is_quadratic()) {
        it.warn("SORT AVS : le format UCD est lineaire, les noeuds milieux ne sont pas relies");
    }
    let points = mesh.nodes();
    let index: HashMap<NodeId, usize> = points.iter().enumerate().map(|(i, &n)| (n, i + 1)).collect();
    let mut node_columns: Vec<(String, Vec<f64>)> = nodal
        .iter()
        .flat_map(|(name, field)| {
            let points = &points;
            field.comps.iter().map(move |(component, values)| {
                let column = points.iter().map(|n| values.get(n).copied().unwrap_or(0.0)).collect();
                (format!("{name}_{}", label(component)), column)
            })
        })
        .collect();
    let mut cell_columns: Vec<(String, Vec<f64>)> = cells
        .iter()
        .flat_map(|(name, field)| {
            let mesh = &mesh;
            field.component_names().into_iter().map(move |component| {
                (format!("{name}_{}", label(&component)), element_means(mesh, field, &component))
            })
        })
        .collect();
    for columns in [&mut node_columns, &mut cell_columns] {
        let mut used = HashSet::new();
        columns.iter_mut().for_each(|c| c.0 = unique(&mut used, std::mem::take(&mut c.0)));
    }
    let count = mesh.element_count();
    let mut out = String::from("# gibiane-rust UCD\n");
    let _ = writeln!(out, "{} {count} {} {} 0", points.len(), node_columns.len(), cell_columns.len());
    for &n in &points {
        let [x, y, z] = it.nodes.xyz(n);
        let _ = writeln!(out, "{} {x:e} {y:e} {z:e}", index[&n]);
    }
    let mut cell = 0;
    // The material number is the zone of the mesh.
    for (material, zone) in mesh.zones.iter().enumerate() {
        let (name, order) = ucd_cell(zone.kind);
        for e in zone.elements() {
            cell += 1;
            let ids: String = order.iter().map(|&i| format!(" {}", index[&e[i]])).collect();
            let _ = writeln!(out, "{cell} {} {name}{ids}", material + 1);
        }
    }
    ucd_data(&mut out, &node_columns, points.len());
    ucd_data(&mut out, &cell_columns, count);
    Ok(out)
}

/// `SORT GIBI`: a readable text listing of the mesh and fields. Node
/// numbers are local, from 1. Every node of an element is kept.
pub(super) fn summary(it: &Interp, args: &mut Args) -> Result<String> {
    let Export { mesh, nodal, cells, .. } = collect(args)?;
    let points = mesh.nodes();
    let index: HashMap<NodeId, usize> = points.iter().enumerate().map(|(i, &n)| (n, i + 1)).collect();
    let dim = it.options.dim;
    let mut out = format!("GIBIANE-RUST SUMMARY 1\nDIME {dim}\nNODES {}\n", points.len());
    for &n in &points {
        let xyz: String = it.nodes.xyz(n)[..dim].iter().map(|c| format!(" {c:e}")).collect();
        let _ = writeln!(out, "{}{xyz}", index[&n]);
    }
    for zone in &mesh.zones {
        let _ = writeln!(out, "ELEMENTS {} {} {}", zone.kind.name(), zone.color, zone.len());
        for e in zone.elements() {
            let ids: Vec<String> = e.iter().map(|n| index[n].to_string()).collect();
            let _ = writeln!(out, "{}", ids.join(" "));
        }
    }
    let mut used = HashSet::new();
    for (name, field) in &nodal {
        for (component, values) in &field.comps {
            // `name component` identifies a block.
            let block = unique(&mut used, format!("{name} {}", label(component)));
            // Values outside the written mesh are left out.
            let inside: Vec<_> = points.iter().filter_map(|n| values.get(n).map(|v| (index[n], v))).collect();
            let _ = writeln!(out, "CHPOINT {block} {} {}", field.nature.name(), inside.len());
            for (i, v) in inside {
                let _ = writeln!(out, "{i} {v:e}");
            }
        }
    }
    let mut used = HashSet::new();
    for (name, field) in &cells {
        for component in field.component_names() {
            let block = unique(&mut used, format!("{name} {}", label(&component)));
            let _ = writeln!(out, "MCHAML {block} MEAN {}", mesh.element_count());
            for v in element_means(&mesh, field, &component) {
                let _ = writeln!(out, "{v:e}");
            }
        }
    }
    out.push_str("END\n");
    Ok(out)
}

/// Words of the `OPTI ACQU` file not yet read, each with its line number.
pub struct Input {
    path: String,
    words: VecDeque<(usize, String)>,
}

/// Largest text file `ACQU` and `LIRE` load.
const MAX_BYTES: u64 = 64 << 20;

fn read_file(path: &str) -> Result<String> {
    let mut bytes = Vec::new();
    // One byte past the limit, so that endless files are caught too.
    std::fs::File::open(path)
        .and_then(|file| file.take(MAX_BYTES + 1).read_to_end(&mut bytes))
        .map_err(|e| file_error(path, e))?;
    if bytes.len() as u64 > MAX_BYTES {
        return Err(Error::value(format!("fichier {path} : plus de {} Mio", MAX_BYTES >> 20)));
    }
    let text = gibiane_parser::decode(&bytes);
    // A byte order mark is not part of the first word.
    Ok(text.strip_prefix('\u{feff}').unwrap_or(&text).to_owned())
}

/// Blank separated words; quotes keep blanks, `*` in the first column starts a
/// comment line, and `;` is a separator.
fn words_of(path: &str, text: &str) -> Result<VecDeque<(usize, String)>> {
    let mut out = VecDeque::new();
    for (number, line) in text.lines().enumerate() {
        if line.starts_with(['*', '#']) {
            continue;
        }
        let (mut word, mut quoted, mut started) = (String::new(), false, false);
        for c in line.chars().chain([' ']) {
            if c == '\'' {
                quoted = !quoted;
                started = true;
            } else if !quoted && (c.is_whitespace() || c == ';') {
                if started {
                    out.push_back((number + 1, std::mem::take(&mut word)));
                    started = false;
                }
            } else {
                word.push(c);
                started = true;
            }
        }
        if quoted {
            return Err(Error::value(format!("fichier {path} ligne {} : apostrophe non fermee", number + 1)));
        }
    }
    Ok(out)
}

/// A number, `D` exponents included.
fn real(text: &str) -> Option<f64> {
    text.replace(['D', 'd'], "E").parse::<f64>().ok().filter(|v| v.is_finite())
}

impl Input {
    fn next(&mut self, ty: &str) -> Result<Value> {
        let (line, word) = self.words.pop_front().ok_or_else(|| {
            Error::value(format!("fichier {} : fin atteinte, il manque un {ty}", self.path))
        })?;
        let value = match ty {
            "ENTIER" => word.parse().ok().map(Value::Int),
            "FLOTTANT" => Real::literal(&word.replace(['D', 'd'], "E"))
                .filter(|v| v.value().is_finite())
                .map(Value::Real),
            "LOGIQUE" => match word.to_uppercase().as_str() {
                "VRAI" => Some(Value::Bool(true)),
                "FAUX" => Some(Value::Bool(false)),
                _ => None,
            },
            _ => Some(Value::word(&word)),
        };
        value.ok_or_else(|| {
            Error::value(format!("fichier {} ligne {line} : {ty} attendu, pas '{word}'", self.path))
        })
    }
}

/// `ACQU name*TYPE [n] ...`: the next values of the `OPTI ACQU` file. Lists take
/// their length after the type.
pub fn acquire(it: &mut Interp, operands: &[Expr]) -> Result<()> {
    let usage = || Error::operand("ACQU s'ecrit ACQU nom*TYPE ... (nom*LISTREEL n)");
    if operands.is_empty() {
        return Err(usage());
    }
    let mut input = match it.input.take() {
        Some(input) => input,
        None => {
            let path =
                it.options.acqu_file.clone().ok_or_else(|| Error::operand("donner OPTI ACQU 'fichier'"))?;
            let words = words_of(&path, &read_file(&path)?)?;
            Input { path, words }
        }
    };
    let mut rest = operands.iter();
    let result = (|| {
        while let Some(first) = rest.next() {
            let (Expr::Name(name), Some(Expr::Symbol("*")), Some(Expr::Name(ty) | Expr::Str(ty))) =
                (first, rest.next(), rest.next())
            else {
                return Err(usage());
            };
            let ty = ty.to_uppercase();
            let value = match short(&ty).as_str() {
                "ENTI" => input.next("ENTIER")?,
                "FLOT" => input.next("FLOTTANT")?,
                "LOGI" => input.next("LOGIQUE")?,
                "MOT" => input.next("MOT")?,
                "LIST" if ty.starts_with("LISTR") || ty.starts_with("LISTE") => {
                    let count = match rest.next() {
                        Some(e) => match it.eval(std::slice::from_ref(e))?.as_slice() {
                            [item] => match item.value {
                                Value::Int(n) if n >= 0 => n as usize,
                                _ => return Err(usage()),
                            },
                            _ => return Err(usage()),
                        },
                        None => return Err(usage()),
                    };
                    if count > input.words.len() {
                        return Err(Error::value(format!(
                            "fichier {} : {count} valeurs demandees, il en reste {}",
                            input.path,
                            input.words.len()
                        )));
                    }
                    let mut values = Vec::with_capacity(count);
                    let element = if ty.starts_with("LISTR") { "FLOTTANT" } else { "ENTIER" };
                    for _ in 0..count {
                        values.push(input.next(element)?);
                    }
                    if element == "FLOTTANT" {
                        let reals = values.iter().filter_map(|v| match v {
                            Value::Real(x) => Some(x.value()),
                            _ => None,
                        });
                        Value::Reals(Rc::new(reals.collect()))
                    } else {
                        let ints = values.iter().filter_map(|v| match v {
                            Value::Int(x) => Some(*x),
                            _ => None,
                        });
                        Value::Ints(Rc::new(ints.collect()))
                    }
                }
                _ => return Err(Error::unsupported(format!("ACQU d'un {ty}"))),
            };
            it.set(name, value);
        }
        Ok(())
    })();
    it.input = Some(input);
    result
}

/// `ACQU` anywhere but at the head of an instruction.
pub fn acquire_misused(_: &mut Interp, _: &mut Args) -> Out {
    Err(Error::operand("ACQU doit ouvrir l'instruction : ACQU nom*TYPE ..."))
}

/// The text of a cell, and whether it was written with quotes.
#[derive(Default)]
struct Cell {
    text: String,
    quoted: bool,
}

/// One record of a blank separated file: runs of blanks separate, `"` protects
/// them, and `""` is an empty cell.
fn blank_cells(line: &str) -> Result<Vec<Cell>> {
    let (mut out, mut cell) = (Vec::new(), Cell::default());
    let (mut quoted, mut started) = (false, false);
    let mut chars = line.chars().chain([' ']).peekable();
    while let Some(c) = chars.next() {
        if quoted {
            match c {
                '"' if chars.peek() == Some(&'"') => {
                    chars.next();
                    cell.text.push('"');
                }
                '"' => quoted = false,
                c => cell.text.push(c),
            }
        } else if c == '"' {
            (quoted, started, cell.quoted) = (true, true, true);
        } else if !c.is_whitespace() {
            cell.text.push(c);
            started = true;
        } else if started {
            out.push(std::mem::take(&mut cell));
            started = false;
        }
    }
    if quoted {
        return Err(Error::value(format!("guillemet non ferme : {line}")));
    }
    Ok(out)
}

/// One record of a delimited file; `"` protects separators and doubles itself.
fn cells(line: &str, separator: char) -> Result<Vec<Cell>> {
    let mut out = vec![Cell::default()];
    let mut chars = line.chars().peekable();
    let mut quoted = false;
    while let Some(c) = chars.next() {
        let cell = out.last_mut().expect("never empty");
        match c {
            '"' if quoted && chars.peek() == Some(&'"') => {
                chars.next();
                cell.text.push('"');
            }
            '"' => {
                quoted = !quoted;
                cell.quoted = true;
            }
            c if c == separator && !quoted => out.push(Cell::default()),
            c => cell.text.push(c),
        }
    }
    if quoted {
        return Err(Error::value(format!("guillemet non ferme : {line}")));
    }
    out.iter_mut().for_each(|c| c.text = c.text.trim().to_owned());
    Ok(out)
}

/// The file `LIRE` reads without a name: `OPTI LECT`, else `OPTI ACQU`.
pub(super) fn default_input(it: &Interp) -> Result<String> {
    let path = it.options.lect_file.as_ref().or(it.options.acqu_file.as_ref());
    path.cloned().ok_or_else(|| Error::operand("donner OPTI LECT ou OPTI ACQU 'fichier'"))
}

/// `LIRE 'CSV' ['SEPA' s] ['file']`, or `LIRE 'MED' 'file'`.
pub fn read_table(it: &mut Interp, args: &mut Args) -> Out {
    match args.keyword(&["CSV", "MED"]) {
        Some("CSV") => read_csv(it, args),
        Some(_) => super::med::read(it, args),
        None => Err(Error::unsupported("LIRE sans CSV ni MED")),
    }
}

/// `LIRE 'CSV'`: a TABLE of columns, indexed by the header
/// names, or by 1, 2... when the first line holds numbers. A column of numbers
/// is a LISTREEL, another one a LISTMOTS.
fn read_csv(it: &mut Interp, args: &mut Args) -> Out {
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
    let path = match args.word() {
        Some(path) => path,
        None => default_input(it)?,
    };
    let text = read_file(&path)?;
    let mut rows = Vec::new();
    for (number, line) in text.lines().enumerate().filter(|(_, l)| !l.trim().is_empty()) {
        let row = match separator {
            ' ' => blank_cells(line)?,
            _ => cells(line, separator)?,
        };
        rows.push((number + 1, row));
    }
    let width = rows.first().ok_or_else(|| Error::value(format!("fichier {path} : vide")))?.1.len();
    if let Some((number, row)) = rows.iter().find(|r| r.1.len() != width) {
        return Err(Error::value(format!(
            "fichier {path} ligne {number} : {} colonne(s) au lieu de {width}",
            row.len()
        )));
    }
    let header = rows[0].1.iter().any(|c| real(&c.text).is_none());
    let names = header.then(|| rows.remove(0).1);
    let table = Interp::new_table();
    let Value::Table(t) = &table else { unreachable!("new_table() makes a table") };
    for column in 0..width {
        let key = match &names {
            Some(names) => Key::Word(names[column].text.clone()),
            None => Key::Int(column as i64 + 1),
        };
        // A shorter list ends with empty cells, which are not values of it. A
        // quoted empty cell is an empty word, except between blanks where it is
        // also how another column is padded.
        let value = |c: &Cell| !c.text.is_empty() || (c.quoted && (separator != ' ' || width == 1));
        let mut length = rows.iter().rposition(|r| value(&r.1[column])).map_or(0, |i| i + 1);
        // A column of nothing but `""` holds words, not an empty list of numbers.
        if length == 0 && rows.iter().any(|r| r.1[column].quoted) {
            length = rows.len();
        }
        let column_cells = rows[..length].iter().map(|r| &r.1[column].text);
        let numbers: Option<Vec<f64>> = column_cells.clone().map(|c| real(c)).collect();
        let values = match numbers {
            Some(values) => Value::Reals(Rc::new(values)),
            None => Value::Words(Rc::new(column_cells.cloned().collect())),
        };
        if t.borrow_mut().insert(key, values).is_some() {
            return Err(Error::value(format!("fichier {path} : deux colonnes du meme nom")));
        }
    }
    Ok(vec![table])
}
