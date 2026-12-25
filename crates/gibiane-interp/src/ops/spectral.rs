//! `DIAG 'VALP'` and `POD`.

use crate::args::{Args, number, short};
use crate::eval::Interp;
use crate::ops::fem::{table, word};
use gibiane_core::{Error, Key, Nature, NodeField, Result, Stiffness, Table, Value};
use gibiane_fem as gf;
use std::collections::{BTreeMap, HashMap};
use std::rc::Rc;

type Out = Result<Vec<Value>>;

fn reals(values: Vec<f64>) -> Value {
    Value::Reals(Rc::new(values))
}

/// A table indexed from 1.
fn numbered(values: impl IntoIterator<Item = Value>) -> Value {
    table((1..).map(Key::Int).zip(values))
}

fn canonical(it: &Interp, matrix: &Stiffness) -> Stiffness {
    matrix.canonical(&it.nodes)
}

fn field(dofs: &[(String, usize)], values: &[f64], nature: Nature) -> Value {
    let mut out = NodeField::new(nature);
    for ((name, node), &value) in dofs.iter().zip(values) {
        out.accumulate(name, *node, value);
    }
    Value::NodeField(Rc::new(out))
}

/// `TAB = DIAG 'VALP' K ;`
pub fn eigen(it: &mut Interp, args: &mut Args) -> Out {
    let matrix = args.need_stiffness()?;
    let dense = gf::assemble_symmetric("DIAG", &canonical(it, &matrix))?;
    let spectrum = gf::diagonalize(&dense.rows)?;
    let (negative, zero, positive) = spectrum.inertia();
    let dofs: Vec<(String, usize)> = dense.dofs.iter().map(|&(n, name)| (name.to_owned(), n)).collect();
    let vectors = numbered(spectrum.vectors.iter().map(|v| field(&dofs, v, Nature::Diffuse)));
    Ok(vec![table([
        (word("SOUSTYPE"), Value::word("DIAGONALISATION")),
        (word("VALEURS_PROPRES"), reals(spectrum.values)),
        (word("VECTEURS_PROPRES"), vectors),
        (word("NB_NEGATIVES"), Value::Int(negative as i64)),
        (word("NB_NULLES"), Value::Int(zero as i64)),
        (word("NB_POSITIVES"), Value::Int(positive as i64)),
        (word("TOLERANCE"), Value::real(spectrum.zero)),
    ])])
}

/// The snapshots of a table, as columns over common unknowns.
struct Snapshots {
    columns: Vec<Vec<f64>>,
    /// Unknowns of `CHPOINT` snapshots; `None` for `LISTREEL` ones.
    dofs: Option<(Vec<(String, usize)>, Nature)>,
}

fn snapshots(it: &Interp, source: &Table) -> Result<Snapshots> {
    let mut entries: Vec<(i64, &Value)> = Vec::new();
    for (key, value) in source.iter() {
        match key {
            Key::Int(i) => entries.push((*i, value)),
            Key::Word(w) if w == "SOUSTYPE" => {}
            _ => return Err(Error::operand("POD : la TABLE des instantanes s'indice par des ENTIERs")),
        }
    }
    entries.sort_by_key(|e| e.0);
    let Some(&(_, first)) = entries.first() else {
        return Err(Error::value("POD : TABLE d'instantanes vide"));
    };
    let mixed = || Error::operand("POD : les instantanes sont tous des CHPOINT ou tous des LISTREEL");
    match first {
        Value::Reals(head) => {
            let columns = entries
                .iter()
                .map(|(i, v)| match v {
                    Value::Reals(r) if r.len() == head.len() => Ok(r.to_vec()),
                    Value::Reals(r) => Err(Error::value(format!(
                        "POD : l'instantane {i} a {} valeurs au lieu de {}",
                        r.len(),
                        head.len()
                    ))),
                    _ => Err(mixed()),
                })
                .collect::<Result<_>>()?;
            Ok(Snapshots { columns, dofs: None })
        }
        Value::NodeField(head) => {
            let head = head.canonical(&it.nodes)?;
            let dofs: Vec<(String, usize)> = head
                .comps
                .iter()
                .flat_map(|(name, values)| values.keys().map(move |&n| (name.clone(), n)))
                .collect();
            let at: HashMap<&(String, usize), usize> = dofs.iter().zip(0..).collect();
            let mut columns = Vec::with_capacity(entries.len());
            for (i, value) in &entries {
                let Value::NodeField(f) = value else { return Err(mixed()) };
                let f = f.canonical(&it.nodes)?;
                let other = || {
                    Error::value(format!(
                        "POD : l'instantane {i} n'a pas le support et les composantes du premier"
                    ))
                };
                let mut column = vec![0.0; dofs.len()];
                let mut found = 0;
                for (name, values) in &f.comps {
                    for (&n, &v) in values {
                        column[*at.get(&(name.clone(), n)).ok_or_else(other)?] = v;
                        found += 1;
                    }
                }
                if found != dofs.len() {
                    return Err(other());
                }
                columns.push(column);
            }
            Ok(Snapshots { columns, dofs: Some((dofs, head.nature)) })
        }
        _ => Err(mixed()),
    }
}

/// The terms of the metric between the unknowns of the snapshots, which are zero
/// elsewhere.
fn metric(it: &Interp, matrix: &Stiffness, dofs: &[(String, usize)]) -> Result<Vec<Vec<f64>>> {
    let dense = gf::assemble_symmetric("POD", &canonical(it, matrix))?;
    let numbers: BTreeMap<(&str, usize), usize> =
        dense.dofs.iter().enumerate().map(|(i, &(n, name))| ((name, n), i)).collect();
    let at = dofs
        .iter()
        .map(|(name, n)| {
            numbers.get(&(name.as_str(), *n)).copied().ok_or_else(|| {
                Error::value(format!("POD : la metrique ne porte pas {name} au noeud {}", n + 1))
            })
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(at.iter().map(|&i| at.iter().map(|&j| dense.rows[i][j]).collect()).collect())
}

/// `TAB = POD SNAPSHOTS ('NBMO' n | 'ENER' e) (METRIC) ;`
pub fn pod(it: &mut Interp, args: &mut Args) -> Out {
    let source = args.need_table()?;
    let matrix = args.stiffness();
    let mut wanted = None;
    let mut energy = None;
    while let Some(item) = args.pop() {
        match item.as_word().map(short).as_deref() {
            Some("NBMO") if wanted.is_none() => {
                wanted = match args.pop().map(|i| i.value) {
                    Some(Value::Int(n)) if n >= 1 => Some(n as usize),
                    _ => return Err(Error::value("POD 'NBMO' attend un ENTIER au moins egal a 1")),
                };
            }
            Some("ENER") if energy.is_none() => {
                energy = match args.pop().as_ref().and_then(number) {
                    Some(e) if e > 0.0 && e <= 1.0 => Some(e),
                    _ => return Err(Error::value("POD 'ENER' attend une part d'energie dans ]0, 1]")),
                };
            }
            _ => return Err(Error::operand(format!("POD : operande inattendu : {}", item.describe()))),
        }
    }
    if wanted.is_some() && energy.is_some() {
        return Err(Error::operand("POD : 'NBMO' ou 'ENER', pas les deux"));
    }
    let data = snapshots(it, &source.borrow())?;
    let metric = match (&matrix, &data.dofs) {
        (None, _) => None,
        (Some(k), Some((dofs, _))) => Some(metric(it, k, dofs)?),
        (Some(_), None) => {
            return Err(Error::operand("POD : une metrique RIGIDITE demande des instantanes CHPOINT"));
        }
    };
    let count = data.columns.len();
    let size = data.columns[0].len();
    if wanted.is_some_and(|n| n > count.min(size)) {
        return Err(Error::value(format!(
            "POD 'NBMO' : au plus {} modes pour {count} instantanes de {size} valeurs",
            count.min(size)
        )));
    }
    let mut out = gf::pod(&data.columns, metric.as_deref())?;
    let rank = out.values.len();
    let ratios = std::mem::take(&mut out.shares);
    let mut cumulated = Vec::with_capacity(rank);
    ratios.iter().fold(0.0, |sum, r| {
        cumulated.push(sum + r);
        sum + r
    });
    let kept = match (wanted, energy) {
        // Modes beyond the rank do not exist.
        (Some(n), _) => n.min(rank),
        (_, Some(e)) => modes_holding(&ratios, e),
        _ => rank,
    };
    out.values.truncate(kept);
    let modes = out.modes.iter().take(kept).map(|m| match &data.dofs {
        Some((dofs, nature)) => field(dofs, m, *nature),
        None => reals(m.clone()),
    });
    let modes = numbered(modes);
    let coefficients = numbered(out.coefficients.into_iter().take(kept).map(reals));
    let squares: Vec<f64> = out.values.iter().map(|s| s * s).collect();
    let mut entries = vec![
        (word("SOUSTYPE"), Value::word("POD")),
        (word("NOMBRE_MODES"), Value::Int(kept as i64)),
        (word("RANG"), Value::Int(rank as i64)),
        (word("VALEURS_SINGULIERES"), reals(out.values)),
        (word("MODES"), modes),
        (word("COEFFICIENTS"), coefficients),
        (word("ENERGIE"), reals(ratios[..kept].to_vec())),
        (word("ENERGIE_CUMULEE"), reals(cumulated[..kept].to_vec())),
    ];
    // Squares that are not normal floats are left out rather than given as
    // infinity, zero or a few digits.
    if squares.iter().all(|s| s.is_normal()) {
        entries.push((word("VALEURS_PROPRES"), reals(squares)));
    }
    if out.total.is_normal() {
        entries.push((word("ENERGIE_TOTALE"), Value::real(out.total)));
    }
    Ok(vec![table(entries)])
}

/// Fewest leading modes that leave no more than `1 - target` of the energy.
/// `shares` are those of the modes, decreasing, as `POD` computed them on the
/// scaled snapshots: a subnormal singular value has too few digits to give them
/// back. They are summed from the smallest: a running sum from the largest
/// rounds to 1 before the last modes are in, and all of them are asked by
/// `ENER 1`.
fn modes_holding(shares: &[f64], target: f64) -> usize {
    if target >= 1.0 {
        return shares.len();
    }
    let allowed = (1.0 - target) * shares.iter().rev().sum::<f64>();
    let mut tail = 0.0;
    let mut kept = shares.len();
    while kept > 1 && tail + shares[kept - 1] <= allowed {
        tail += shares[kept - 1];
        kept -= 1;
    }
    kept
}
