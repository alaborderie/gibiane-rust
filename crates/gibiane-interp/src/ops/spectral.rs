//! `DIAG 'VALP'` and `POD`.

use crate::args::{Args, Item, number, short};
use crate::eval::Interp;
use crate::ops::fem::{table, word};
use gibiane_core::matrix::MULTIPLIER;
use gibiane_core::{Error, Key, Mesh, Nature, NodeField, Result, Stiffness, Table, Value};
use gibiane_fem as gf;
use std::cell::RefCell;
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

/// Results kept by a table under one name: the subtype tells the default one, as the
/// notice does. A table that holds fields under integers is itself the list, whatever its
/// subtype, unless a name is given.
fn history(source: &Rc<RefCell<Table>>, wanted: Option<&str>) -> Result<Rc<RefCell<Table>>> {
    let entries = source.borrow();
    let subtype = match entries.get(&word("SOUSTYPE")) {
        Some(Value::Word(w)) => w.trim_end().to_owned(),
        _ => String::new(),
    };
    let direct =
        entries.iter().any(|(k, v)| matches!((k, v), (Key::Int(_), Value::NodeField(_) | Value::Reals(_))));
    let name = match (wanted, subtype.as_str()) {
        (Some(name), _) => name,
        (None, _) if direct => return Ok(source.clone()),
        (None, "PASAPAS" | "RESULTAT_DYNE") => "DEPLACEMENTS",
        (None, "DYNAMIC") => "DEPL",
        (None, "EXEC") => "UN",
        // The engine leaves the subtype of the table of `PASAPAS` to the user.
        (None, _) if entries.contains_key(&word("DEPLACEMENTS")) => "DEPLACEMENTS",
        _ => return Ok(source.clone()),
    };
    match entries.get(&word(name)) {
        Some(Value::Table(t)) => Ok(t.clone()),
        Some(other) => Err(Error::operand(format!(
            "POD : {name} doit etre une TABLE de champs, pas {}",
            other.type_name()
        ))),
        None => Err(Error::value(format!("POD : la TABLE n'a pas de resultat {name}"))),
    }
}

/// The entries of a table indexed by integers, in that order.
fn table_entries(source: &Table) -> Result<Vec<(i64, Value)>> {
    let mut entries = Vec::new();
    for (key, value) in source.iter() {
        match key {
            Key::Int(i) => entries.push((*i, value.clone())),
            Key::Word(w) if w == "SOUSTYPE" => {}
            _ => return Err(Error::operand("POD : la TABLE des instantanes s'indice par des ENTIERs")),
        }
    }
    Ok(entries)
}

/// Keeps the steps `steps`, in the order given.
fn sampled(entries: Vec<(i64, Value)>, steps: &[i64]) -> Result<Vec<(i64, Value)>> {
    let found = |step: &i64| {
        let entry = entries.iter().find(|e| e.0 == *step).cloned();
        entry.ok_or_else(|| Error::value(format!("POD : pas {step} absent du signal")))
    };
    steps.iter().map(found).collect()
}

/// Keeps the components `names`, all of them by default, without the multipliers.
fn filtered(entries: &mut [(i64, Value)], names: Option<&[String]>) -> Result<()> {
    for (i, value) in entries {
        let Value::NodeField(f) = value else {
            return Err(Error::operand(
                "POD : le choix de composantes et les modes officiels demandent des CHPOINT",
            ));
        };
        let mut out = (**f).clone();
        if let Some(names) = names {
            if let Some(n) = names.iter().find(|n| f.comp(n.trim_end()).is_none()) {
                return Err(Error::value(format!("POD : composante {n} absente de l'instantane {i}")));
            }
            out.comps.retain(|c| names.iter().any(|n| n.trim_end() == c.0));
        }
        out.comps.retain(|c| c.0 != MULTIPLIER);
        if out.comps.iter().all(|c| c.1.is_empty()) {
            return Err(Error::value(format!("POD : l'instantane {i} n'a que des multiplicateurs")));
        }
        *value = Value::NodeField(Rc::new(out));
    }
    Ok(())
}

fn snapshots(it: &Interp, entries: &[(i64, Value)]) -> Result<Snapshots> {
    let Some((_, first)) = entries.first() else {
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
            for (i, value) in entries {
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

/// How the official forms compute the modes.
#[derive(Clone, Copy, PartialEq)]
enum Method {
    /// From the products of the snapshots.
    Snapshots,
    /// From the products of the unknowns.
    Classic,
}

/// What follows the signal of `POD`.
#[derive(Default)]
struct Request {
    method: Option<Method>,
    /// Number of modes, `NBMOD` alone or after our `'NBMO'`.
    count: Option<usize>,
    /// Our `'ENER'`.
    energy: Option<f64>,
    modal: bool,
    /// Name of the results in the table.
    name: Option<String>,
}

fn request(args: &mut Args, from_table: bool) -> Result<Request> {
    let mut out = Request::default();
    let number_of_modes = |value: Option<Value>| match value {
        Some(Value::Int(n)) if n >= 1 => Ok(n as usize),
        _ => Err(Error::value("POD : le nombre de modes est un ENTIER au moins egal a 1")),
    };
    while let Some(item) = args.pop() {
        match item.as_word().map(short).as_deref() {
            Some("NBMO") if out.count.is_none() => {
                out.count = Some(number_of_modes(args.pop().map(|i| i.value))?);
            }
            None if matches!(item.value, Value::Int(_)) && out.count.is_none() => {
                out.count = Some(number_of_modes(Some(item.value))?);
            }
            Some("ENER") if out.energy.is_none() => {
                out.energy = match args.pop().as_ref().and_then(number) {
                    Some(e) if e > 0.0 && e <= 1.0 => Some(e),
                    _ => return Err(Error::value("POD 'ENER' attend une part d'energie dans ]0, 1]")),
                };
            }
            Some("SNAP") if out.method.is_none() => out.method = Some(Method::Snapshots),
            Some("CLAS") if out.method.is_none() => out.method = Some(Method::Classic),
            Some("TBAS") if !out.modal => out.modal = true,
            // A word before the method names the results of the table.
            Some(word)
                if from_table
                    && out.name.is_none()
                    && out.method.is_none()
                    && !["NBMO", "ENER", "SNAP", "CLAS", "TBAS"].contains(&word) =>
            {
                out.name = item.as_word().map(|w| w.trim_end().to_owned());
            }
            _ => return Err(Error::operand(format!("POD : operande inattendu : {}", item.describe()))),
        }
    }
    if out.count.is_some() && out.energy.is_some() {
        return Err(Error::operand("POD : un nombre de modes ou 'ENER', pas les deux"));
    }
    if (out.method.is_some() || out.modal) && out.count.is_none() && out.energy.is_none() {
        return Err(Error::operand("POD : il manque le nombre de modes, un ENTIER"));
    }
    Ok(out)
}

/// The results in the forms of the notice: modes whose largest component is 1, as a
/// LISTCHPO and the LISTREEL of the eigenvalues, or as a table `BASE_MODALE`.
fn official(
    pod: gf::Pod,
    kept: usize,
    (dofs, nature): &(Vec<(String, usize)>, Nature),
    modal: bool,
    mesh: Option<Rc<Mesh>>,
) -> Out {
    let mut values = Vec::with_capacity(kept);
    let mut shapes = Vec::with_capacity(kept);
    let mut masses = Vec::with_capacity(kept);
    for (sigma, mode) in pod.values.iter().zip(&pod.modes).take(kept) {
        let square = sigma * sigma;
        if !square.is_normal() {
            return Err(Error::value("POD : valeur propre hors de l'intervalle des flottants"));
        }
        values.push(square);
        // The modes have a unit norm for the metric, hence this generalised mass.
        let largest = mode.iter().fold(0.0f64, |m, v| if v.abs() > m.abs() { *v } else { m });
        let mut shape = NodeField::new(*nature);
        for ((name, node), v) in dofs.iter().zip(mode) {
            shape.accumulate(name, *node, v / largest);
        }
        shapes.push(shape);
        masses.push(1.0 / (largest * largest));
    }
    if !modal {
        return Ok(vec![Value::NodeFields(Rc::new(shapes)), reals(values)]);
    }
    let mut modes = vec![(word("SOUSTYPE"), Value::word("BASE_DE_MODES"))];
    let mut base = vec![(word("SOUSTYPE"), Value::word("BASE_MODALE"))];
    if let Some(mesh) = mesh {
        // Where the notice puts it, and where `VIBR` does.
        base.push((word("MAILLAGE"), Value::Mesh(mesh.clone())));
        modes.push((word("MAILLAGE"), Value::Mesh(mesh)));
    }
    for (i, ((shape, value), mass)) in (1..).zip(shapes.into_iter().zip(values).zip(masses)) {
        let one = table([
            (word("SOUSTYPE"), Value::word("MODE")),
            (word("NUMERO_MODE"), Value::Int(i)),
            (word("VALEUR_PROPRE"), Value::real(value)),
            (word("MASSE_GENERALISEE"), Value::real(mass)),
            (word("DEFORMEE_MODALE"), Value::NodeField(Rc::new(shape))),
        ]);
        modes.push((Key::Int(i), one));
    }
    base.push((word("MODES"), table(modes)));
    Ok(vec![table(base)])
}

/// `POD signal (LISTENTI) (LISTMOTS) ('SNAPSHOTS' | 'CLASSIQUE') (METRIC) NBMOD ('TBAS'
/// (MAILLAGE))`, the signal being a LISTCHPO, or a table and the name of its results.
///
/// Without a method nor `'TBAS'`, our own table of results; `'NBMO' n` and `'ENER' e` are
/// ours as well.
pub fn pod(it: &mut Interp, args: &mut Args) -> Out {
    let list = args.node_fields();
    let source = if list.is_none() {
        Some(args.table().ok_or_else(|| args.missing("LISTCHPO ou TABLE"))?)
    } else {
        None
    };
    let matrix = args.stiffness();
    let (steps, names) = (args.ints(), args.words());
    let modal_word = |i: &Item| i.as_word().is_some_and(|w| short(w) == "TBAS");
    let mesh = if args.items.iter().any(modal_word) { args.mesh() } else { None };
    let Request { method, count: wanted, energy, modal, name } = request(args, source.is_some())?;
    let published = method.is_some() || modal;
    let mut entries = match (&list, &source) {
        (Some(list), _) => {
            (1..).zip(list.iter()).map(|(i, f)| (i, Value::NodeField(Rc::new(f.clone())))).collect()
        }
        (None, Some(t)) => table_entries(&history(t, name.as_deref())?.borrow())?,
        (None, None) => Vec::new(),
    };
    if let Some(steps) = steps {
        entries = sampled(entries, &steps)?;
    }
    if published || names.is_some() || list.is_some() {
        filtered(&mut entries, names.as_deref().map(Vec::as_slice))?;
    }
    let data = snapshots(it, &entries)?;
    let metric = match (&matrix, &data.dofs) {
        (None, _) => None,
        (Some(k), Some((dofs, _))) => Some(metric(it, k, dofs)?),
        (Some(_), None) => {
            return Err(Error::operand("POD : une metrique RIGIDITE demande des instantanes CHPOINT"));
        }
    };
    let count = data.columns.len();
    let size = data.columns[0].len();
    let most = match method {
        Some(Method::Snapshots) => count,
        Some(Method::Classic) => size,
        None => count.min(size),
    };
    if wanted.is_some_and(|n| n > most) {
        return Err(Error::value(format!(
            "POD : au plus {most} modes pour {count} instantanes de {size} valeurs"
        )));
    }
    let compute = if method == Some(Method::Classic) { gf::pod_by_unknowns } else { gf::pod };
    let mut out = compute(&data.columns, metric.as_deref())?;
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
    if let (true, Some(dofs)) = (published, &data.dofs) {
        return official(out, kept, dofs, modal, mesh);
    }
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
