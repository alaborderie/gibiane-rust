//! Standard Gibiane procedures, built in: `@EXCEL1`, `EXTR_RESU`, `CHARTHER`
//! and `G_THETA`. A user `DEBPROC` of the same name takes precedence.

use crate::args::{Args, Item, number, short};
use crate::eval::Interp;
use crate::ops::io;
use crate::ops::objects::check_history;
use gibiane_core::{
    Behaviour, Curve, ElemKind, Error, ErrorKind, Evolution, Key, Load, Model, NodeField, NodeId, Physics,
    Result, Space, Table, Value,
};
use std::collections::{HashMap, HashSet};
use std::rc::Rc;

type Out = Result<Vec<Value>>;

/// `@EXCEL1 objects... ['SEPA' s] 'file'`: curves and lists as columns of a CSV
/// file, or TSV for a `.tsv` name.
pub fn excel(_: &mut Interp, args: &mut Args) -> Out {
    // The file name is the last word that is not the separator.
    let at = (0..args.items.len())
        .rev()
        .find(|&i| {
            let after_sepa = i > 0 && args.items[i - 1].as_word().is_some_and(|w| short(w) == "SEPA");
            !after_sepa && args.items[i].as_word().is_some_and(|w| short(w) != "SEPA")
        })
        .ok_or_else(|| args.missing("MOT (nom du fichier)"))?;
    let mut path = args.remove(at).as_word().unwrap_or_default().trim_end().to_owned();
    let lower = path.to_lowercase();
    if !lower.ends_with(".csv") && !lower.ends_with(".tsv") {
        path.push_str(".csv");
    }
    if lower.ends_with(".tsv") && !args.items.iter().any(|i| i.as_word().is_some_and(|w| short(w) == "SEPA"))
    {
        for word in ["SEPA", "TABU"] {
            args.items.push(crate::args::Item::computed(Value::word(word)));
        }
    }
    check_blanks(args)?;
    io::write(&path, &io::table(args)?)?;
    Ok(Vec::new())
}

/// With `SEPA ESPA` an empty cell, or a blank inside one, would shift the columns
/// that follow.
fn check_blanks(args: &Args) -> Result<()> {
    let is_word = |i: &Item, w: &str| i.as_word().is_some_and(|x| short(x) == w);
    if !args.items.windows(2).any(|p| is_word(&p[0], "SEPA") && is_word(&p[1], "ESPA")) {
        return Ok(());
    }
    let blank = |s: &String| s.is_empty() || s.contains(char::is_whitespace);
    let mut lengths = HashSet::new();
    let mut unreadable = false;
    for item in &args.items {
        match &item.value {
            Value::Evolution(e) => {
                for c in &e.curves {
                    lengths.extend([c.x.len(), c.y.len()]);
                    unreadable |= blank(&c.x_name) || blank(&c.y_name);
                }
            }
            Value::Reals(v) => drop(lengths.insert(v.len())),
            Value::Ints(v) => drop(lengths.insert(v.len())),
            Value::Words(v) => {
                lengths.insert(v.len());
                unreadable |= v.iter().any(blank);
            }
            _ => {}
        }
    }
    if unreadable || lengths.len() > 1 {
        return Err(Error::value(
            "@EXCEL1 : le separateur ESPA demande des colonnes de meme longueur, sans cellule ni titre \
             vides ou contenant un blanc",
        ));
    }
    Ok(())
}

/// The table entry `key`, or an error naming it.
pub(super) fn entry(table: &Table, key: &str) -> Result<Value> {
    table
        .get(&Key::Word(key.to_owned()))
        .cloned()
        .ok_or_else(|| Error::value(format!("la TABLE de resultats n'a pas d'indice {key}")))
}

/// Entries `0, 1, 2...` (or from 1) of a result sub-table.
pub(super) fn steps(value: &Value, name: &str) -> Result<Vec<(i64, Value)>> {
    let Value::Table(t) = value else {
        return Err(Error::operand(format!("resultats : {name} n'est pas une TABLE")));
    };
    let out: Vec<(i64, Value)> = t
        .borrow()
        .iter()
        .filter_map(|(k, v)| match k {
            Key::Int(i) => Some((*i, v.clone())),
            _ => None,
        })
        .collect();
    if out.is_empty() {
        return Err(Error::value(format!("resultats : {name} n'a aucun pas")));
    }
    Ok(out)
}

/// The times of a table of results, by step.
pub(super) fn instants(table: &Table) -> Result<Vec<(i64, f64)>> {
    let times: Vec<(i64, f64)> = steps(&entry(table, "TEMPS")?, "TEMPS")?
        .into_iter()
        .map(|(i, v)| match v {
            Value::Real(t) => Ok((i, t.value())),
            Value::Int(t) => Ok((i, t as f64)),
            _ => Err(Error::operand("resultats : un temps n'est pas un nombre")),
        })
        .collect::<Result<_>>()?;
    if times.windows(2).any(|p| p[0].1 >= p[1].1) {
        return Err(Error::value("resultats : les temps ne croissent pas"));
    }
    Ok(times)
}

/// Results of a step-by-step table such as that of `PASAPAS`: `T.TEMPS.i` and
/// `T.quantity.i`.
///
/// - `EXTR_RESU T`: a summary table (`NB_PAS`, `TEMPS`, `GRANDEURS`);
/// - `EXTR_RESU T 'name' i`: the result of step `i` (ENTIER);
/// - `EXTR_RESU T 'name' t`: the CHPOINT at time `t` (FLOTTANT), linear between
///   steps;
/// - `EXTR_RESU T 'name' 'component' point`: the history as an EVOLUTIO.
pub fn extract_results(_: &mut Interp, args: &mut Args) -> Out {
    let table = args.need_table()?;
    let table = table.borrow().clone();
    let times = instants(&table)?;
    let Some(name) = args.word() else {
        let summary = Interp::new_table();
        if let Value::Table(s) = &summary {
            let quantities: Vec<String> = table
                .iter()
                .filter_map(|(k, v)| match (k, v) {
                    (Key::Word(k), Value::Table(t)) if k != "TEMPS" => {
                        // What `PASAPAS` hands to `PERSO1` is indexed by names, a history by steps.
                        let metadata =
                            k == "ESTIMATION" && !t.borrow().keys().any(|k| matches!(k, Key::Int(_)));
                        (!metadata).then(|| k.clone())
                    }
                    _ => None,
                })
                .collect();
            let mut s = s.borrow_mut();
            s.insert(Key::Word("NB_PAS".into()), Value::Int(times.len() as i64));
            s.insert(Key::Word("TEMPS".into()), Value::Reals(Rc::new(times.iter().map(|t| t.1).collect())));
            s.insert(Key::Word("GRANDEURS".into()), Value::Words(Rc::new(quantities)));
        }
        return Ok(vec![summary]);
    };
    let results = steps(&entry(&table, &name)?, &name)?;
    let at_step = |i: i64| {
        let found = results.iter().find(|r| r.0 == i).map(|r| r.1.clone());
        found.ok_or_else(|| Error::value(format!("EXTR_RESU : pas de resultat {name} au pas {i}")))
    };
    let field_at = |i: i64| match at_step(i)? {
        Value::NodeField(f) => Ok(f),
        _ => Err(Error::operand(format!("EXTR_RESU : {name} n'est pas un CHPOINT"))),
    };
    if let Some(component) = args.word() {
        let node = args.need_point()?;
        let mut curve = Curve {
            x_name: "TEMPS".into(),
            y_name: component.clone(),
            x: Vec::new(),
            y: Vec::new(),
            ..Curve::default()
        };
        for &(i, t) in &times {
            let value = field_at(i)?.comp(&component).and_then(|v| v.get(&node)).copied();
            curve.x.push(t);
            curve.y.push(value.ok_or_else(|| {
                Error::value(format!("EXTR_RESU : pas de valeur de {component} en ce point au pas {i}"))
            })?);
        }
        return Ok(vec![Value::Evolution(Rc::new(Evolution { curves: vec![curve] }))]);
    }
    let item = args.pop().ok_or_else(|| args.missing("pas (ENTIER), temps (FLOTTANT) ou composante"))?;
    if let Value::Int(i) = item.value {
        return at_step(i).map(|v| vec![v]);
    }
    let t = number(&item).ok_or_else(|| Error::operand(format!("temps refuse : {}", item.describe())))?;
    let span = times[times.len() - 1].1 - times[0].1;
    let slack = 1e-9 * span.max(times[times.len() - 1].1.abs());
    let nearest = times.iter().min_by(|a, b| (a.1 - t).abs().total_cmp(&(b.1 - t).abs()));
    if let Some(&(i, _)) = nearest.filter(|s| (s.1 - t).abs() <= slack) {
        return at_step(i).map(|v| vec![v]);
    }
    let after = times.partition_point(|s| s.1 < t);
    if after == 0 || after == times.len() {
        return Err(Error::value(format!("EXTR_RESU : le temps {t} est hors du calcul")));
    }
    let ((i, a), (j, b)) = (times[after - 1], times[after]);
    let w = (t - a) / (b - a);
    let field = field_at(i)?.map(|v| (1.0 - w) * v).add_scaled(&*field_at(j)?, w);
    Ok(vec![Value::NodeField(Rc::new(field))])
}

/// The load name a thermal field stands for, from its components.
fn thermal_name(field: &NodeField) -> Option<&'static str> {
    let only = |name: &str| !field.comps.is_empty() && field.comps.iter().all(|c| c.0 == name);
    [("Q", "Q"), ("FLX", "TIMP"), ("T", "T")].into_iter().find(|p| only(p.0)).map(|p| p.1)
}

/// `CHARTHER ['name'] chpoint (evolution | times values) ...`: a thermal
/// `CHARGEMENT`. The name follows from the field when left out: `Q` for powers
/// (`SOUR`, `FLUX`, `CONV`), `TIMP` for imposed temperatures (`FLX`, from
/// `DEPI`), `T` for known temperatures. Named `TE`, `TECO` or `TERA`, these are
/// those of the outside.
pub fn thermal_loading(_: &mut Interp, args: &mut Args) -> Out {
    let mut items = args.take_all().into_iter().peekable();
    let mut loads = Vec::new();
    while let Some(mut item) = items.next() {
        let mut name = None;
        if let Some(word) = item.as_word() {
            name = Some(word.trim_end().to_uppercase());
            item = items.next().ok_or_else(|| Error::operand("CHARTHER : nom sans CHPOINT"))?;
        }
        let Value::NodeField(field) = item.value else {
            return Err(Error::operand(format!("CHARTHER attend un CHPOINT, pas {}", item.describe())));
        };
        let found = thermal_name(&field)
            .ok_or_else(|| Error::value("CHARTHER : champ non thermique (composante Q, FLX ou T)"))?;
        let accepted: &[&str] = match found {
            "T" => &["T", "TE", "TECO", "TERA"],
            "Q" => &["Q", "FLUX"],
            other => &[other],
        };
        let name = name.unwrap_or_else(|| found.to_owned());
        if !accepted.contains(&name.as_str()) {
            return Err(Error::value(format!("CHARTHER : ce champ est un chargement {found}")));
        }
        let evolution = match items.next().map(|i| i.value) {
            Some(Value::Evolution(e)) => e,
            Some(Value::Reals(x)) => {
                let Some(Value::Reals(y)) = items.next().map(|i| i.value) else {
                    return Err(Error::operand("CHARTHER : LISTREEL des temps sans LISTREEL des valeurs"));
                };
                let curve = Curve {
                    x_name: "TEMPS".into(),
                    y_name: found.into(),
                    x: x.to_vec(),
                    y: y.to_vec(),
                    ..Curve::default()
                };
                Rc::new(Evolution { curves: vec![curve] })
            }
            _ => return Err(Error::operand("CHARTHER : il manque l'evolution en temps")),
        };
        check_history("CHARTHER", &evolution)?;
        loads.push(Load { name, field, evolution, follows: None, libre: false });
    }
    if loads.is_empty() {
        return Err(args.missing("CHPOINT thermique"));
    }
    Ok(vec![Value::Loading(Rc::new(loads))])
}

/// Integration rule of a plane element.
fn rule(kind: ElemKind) -> Result<Vec<([f64; 2], f64)>> {
    let g2 = 1.0 / 3f64.sqrt();
    let g3 = 0.6f64.sqrt();
    let square = |g: &[(f64, f64)]| {
        g.iter().flat_map(|&(s, w)| g.iter().map(move |&(r, v)| ([r, s], v * w))).collect()
    };
    Ok(match kind {
        ElemKind::Tri3 => vec![([1.0 / 3.0; 2], 0.5)],
        ElemKind::Tri6 => {
            let (near, far) = (1.0 / 6.0, 2.0 / 3.0);
            [[near, near], [far, near], [near, far]].map(|p| (p, near)).to_vec()
        }
        ElemKind::Qua4 => square(&[(-g2, 1.0), (g2, 1.0)]),
        ElemKind::Qua8 => square(&[(-g3, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g3, 5.0 / 9.0)]),
        other => return Err(Error::unsupported(format!("G_THETA sur des elements {}", other.name()))),
    })
}

/// Derivatives of the shape functions in the reference element.
fn derivatives(kind: ElemKind, [r, s]: [f64; 2]) -> Vec<[f64; 2]> {
    const CORNERS: [[f64; 2]; 4] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    match kind {
        ElemKind::Tri3 => vec![[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]],
        // Corners and mid-sides alternate, as in the connectivity.
        ElemKind::Tri6 => {
            let t = 1.0 - r - s;
            vec![
                [1.0 - 4.0 * t, 1.0 - 4.0 * t],
                [4.0 * (t - r), -4.0 * r],
                [4.0 * r - 1.0, 0.0],
                [4.0 * s, 4.0 * r],
                [0.0, 4.0 * s - 1.0],
                [-4.0 * s, 4.0 * (t - s)],
            ]
        }
        ElemKind::Qua4 => {
            CORNERS.iter().map(|&[a, b]| [0.25 * a * (1.0 + b * s), 0.25 * b * (1.0 + a * r)]).collect()
        }
        _ => {
            let mut out = Vec::with_capacity(8);
            for (i, &[a, b]) in CORNERS.iter().enumerate() {
                let (p, q, m) = (1.0 + a * r, 1.0 + b * s, a * r + b * s - 1.0);
                out.push([0.25 * a * q * (m + p), 0.25 * b * p * (m + q)]);
                out.push(match i {
                    0 => [-r * (1.0 - s), -0.5 * (1.0 - r * r)],
                    1 => [0.5 * (1.0 - s * s), -s * (1.0 + r)],
                    2 => [-r * (1.0 + s), 0.5 * (1.0 - r * r)],
                    _ => [-0.5 * (1.0 - s * s), -s * (1.0 - r)],
                });
            }
            out
        }
    }
}

/// Refuses a domain that the boundary of the mesh cuts: there `q` must be 0 or
/// the constant 1, except along the faces of the crack (and the ligament ahead
/// of it in a half model).
fn check_domain(it: &Interp, model: &Model, crack: &Crack, q: impl Fn(NodeId) -> f64) -> Result<()> {
    let mut edges: HashMap<(NodeId, NodeId), (usize, Vec<NodeId>)> = HashMap::new();
    for zone in &model.zones {
        for element in zone.support.elements() {
            for edge in zone.support.kind.edges() {
                let nodes: Vec<NodeId> = edge.iter().map(|&i| element[i]).collect();
                let (a, b) = (nodes[0], nodes[nodes.len() - 1]);
                edges.entry((a.min(b), a.max(b))).or_insert((0, nodes)).0 += 1;
            }
        }
    }
    let [ex, ey] = crack.along;
    // Distances from the tip along the crack and across it.
    let local = |n: NodeId| {
        let p = it.nodes.xyz(n);
        let (x, y) = (p[0] - crack.tip[0], p[1] - crack.tip[1]);
        (ex * x + ey * y, ex * y - ey * x)
    };
    if crack.half {
        let sides = model.zones.iter().flat_map(|z| z.support.conn.iter()).filter(|&&n| q(n) > 0.0);
        let (low, high) = sides.fold((false, false), |(low, high), &n| {
            let (ahead, aside) = local(n);
            let slack = 1e-3 * ahead.hypot(aside);
            (low || aside < -slack, high || aside > slack)
        });
        if low && high {
            return Err(Error::value(
                "G_THETA : SYME double la valeur d'un demi-modele, or les deux cotes de la fissure sont mailles",
            ));
        }
    }
    let on_crack_line = |n: NodeId| {
        let (ahead, aside) = local(n);
        let slack = 1e-3 * ahead.abs();
        aside.abs() <= slack && (crack.half || ahead <= slack)
    };
    let cut = edges.values().filter(|e| e.0 == 1).any(|(_, nodes)| {
        let all = |value: f64| nodes.iter().all(|&n| q(n) == value);
        !all(0.0) && !all(1.0) && !nodes.iter().all(|&n| on_crack_line(n))
    });
    if cut {
        return Err(Error::value(
            "G_THETA : le bord du maillage (hors levres de la fissure) coupe le domaine d'integration ; \
             reduire le rayon exterieur ou verifier DIRE",
        ));
    }
    Ok(())
}

/// Crack tip, direction of the crack and integration annulus.
struct Crack {
    tip: [f64; 2],
    /// Unit vector of crack extension.
    along: [f64; 2],
    inner: f64,
    outer: f64,
    /// Only one side of the crack line is meshed.
    half: bool,
}

/// Domain form of the J integral over the annulus, `q` falling from 1 inside
/// `inner` to 0 beyond `outer`, both interpolated at the nodes:
/// `J = ∫ (σ_ij u_j,1 - W δ_1i) q,i dA` in the axes of the crack.
fn j_integral(
    it: &Interp,
    model: &Model,
    material: &gibiane_core::ElemField,
    u: &NodeField,
    crack: &Crack,
) -> Result<f64> {
    let [ex, ey] = crack.along;
    let value = |name: &str, n: NodeId| {
        let found = u.comp(name).and_then(|v| v.get(&n)).copied();
        found.ok_or_else(|| Error::value(format!("G_THETA : pas de {name} au noeud {}", n + 1)))
    };
    let radius = |n: NodeId| {
        let p = it.nodes.xyz(n);
        (p[0] - crack.tip[0]).hypot(p[1] - crack.tip[1])
    };
    let q = |n: NodeId| ((crack.outer - radius(n)) / (crack.outer - crack.inner)).clamp(0.0, 1.0);
    check_domain(it, model, crack, q)?;
    let (mut total, mut active) = (0.0, false);
    for zone in &model.zones {
        if zone.physics != Physics::Elastic
            || zone.behaviour != Behaviour::Isotropic
            || !matches!(zone.space, Space::PlaneStrain | Space::PlaneStress)
        {
            return Err(Error::new(
                ErrorKind::Model,
                "G_THETA : elasticite plane isotrope (contraintes ou deformations planes) seulement",
            ));
        }
        if zone.mean_dilatation {
            return Err(Error::unsupported("G_THETA avec BBAR ou un element incompressible"));
        }
        let kind = zone.support.kind;
        let points = rule(kind)?;
        let data = material
            .zones
            .iter()
            .find(|m| m.support.same_support(&zone.support) && m.comp("YOUN").is_some())
            .ok_or_else(|| Error::new(ErrorKind::Model, "G_THETA : materiau (YOUN NU) absent d'une zone"))?;
        for (e, element) in zone.support.elements().enumerate() {
            let mean = |name: &str| -> Result<f64> {
                let values = data.comp(name).ok_or_else(|| {
                    Error::new(ErrorKind::Model, format!("G_THETA : parametre {name} absent"))
                })?;
                let part = &values[e * data.per_elem..(e + 1) * data.per_elem];
                Ok(part.iter().sum::<f64>() / part.len() as f64)
            };
            let weights: Vec<f64> = element.iter().map(|&n| q(n)).collect();
            if weights.iter().all(|&w| w == weights[0]) {
                continue;
            }
            active = true;
            let (young, poisson) = (mean("YOUN")?, mean("NU")?);
            let plane_stress = zone.space == Space::PlaneStress;
            // Incompressibility is only singular in plane strain.
            let valid_poisson = poisson > -1.0 && poisson < if plane_stress { 1.0 } else { 0.5 };
            if !(young.is_finite() && young > 0.0 && valid_poisson) {
                return Err(Error::value(format!(
                    "G_THETA : materiau invalide (YOUN = {young}, NU = {poisson})"
                )));
            }
            let mu = young / (2.0 * (1.0 + poisson));
            let lambda = if plane_stress {
                young * poisson / (1.0 - poisson * poisson)
            } else {
                young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
            };
            // Nodes and displacements in the axes of the crack.
            let turn = |x: f64, y: f64| [ex * x + ey * y, -ey * x + ex * y];
            let first = it.nodes.xyz(element[0]);
            let xy: Vec<[f64; 2]> = element
                .iter()
                .map(|&n| {
                    let p = it.nodes.xyz(n);
                    turn(p[0] - first[0], p[1] - first[1])
                })
                .collect();
            let moved: Vec<[f64; 2]> =
                element.iter().map(|&n| Ok(turn(value("UX", n)?, value("UY", n)?))).collect::<Result<_>>()?;
            for &(point, weight) in &points {
                let local = derivatives(kind, point);
                let mut jac = [[0.0; 2]; 2];
                for (d, x) in local.iter().zip(&xy) {
                    for a in 0..2 {
                        for i in 0..2 {
                            jac[a][i] += d[a] * x[i];
                        }
                    }
                }
                let det = jac[0][0] * jac[1][1] - jac[0][1] * jac[1][0];
                if det == 0.0 {
                    return Err(Error::new(ErrorKind::Model, "G_THETA : element de mesure nulle"));
                }
                // grad[j][i] = d u_j / d x_i, and grad_q[i] = d q / d x_i.
                let (mut grad, mut grad_q) = ([[0.0; 2]; 2], [0.0; 2]);
                for ((d, v), &w) in local.iter().zip(&moved).zip(&weights) {
                    let g = [
                        (jac[1][1] * d[0] - jac[0][1] * d[1]) / det,
                        (-jac[1][0] * d[0] + jac[0][0] * d[1]) / det,
                    ];
                    for i in 0..2 {
                        grad_q[i] += w * g[i];
                        for j in 0..2 {
                            grad[j][i] += v[j] * g[i];
                        }
                    }
                }
                let (xx, yy, xy2) = (grad[0][0], grad[1][1], grad[0][1] + grad[1][0]);
                let sx = lambda * (xx + yy) + 2.0 * mu * xx;
                let sy = lambda * (xx + yy) + 2.0 * mu * yy;
                let sxy = mu * xy2;
                let energy = 0.5 * (sx * xx + sy * yy + sxy * xy2);
                let p1 = sx * grad[0][0] + sxy * grad[1][0] - energy;
                let p2 = sxy * grad[0][0] + sy * grad[1][0];
                total += weight * det.abs() * (p1 * grad_q[0] + p2 * grad_q[1]);
            }
        }
    }
    if !active {
        return Err(Error::value("G_THETA : aucun element ne traverse la couronne d'integration"));
    }
    Ok(total)
}

/// `G_THETA model material displacement tip r_in r_out ['DIRE' vector]
/// ['SYME']`: energy release rate J (= G in linear elasticity) of a straight
/// traction-free crack, without body or thermal loads. `SYME` doubles the value
/// of a half model cut along the crack line.
pub fn energy_release(it: &mut Interp, args: &mut Args) -> Out {
    let half = args.keyword(&["SYME"]).is_some();
    let along = match args.after("DIRE")? {
        None => [1.0, 0.0],
        Some(item) => {
            let Value::Point(p) = item.value else {
                return Err(Error::operand("DIRE attend un POINT (vecteur)"));
            };
            let [x, y, _] = it.nodes.xyz(p);
            let length = x.hypot(y);
            if length == 0.0 {
                return Err(Error::value("DIRE : vecteur nul"));
            }
            [x / length, y / length]
        }
    };
    if it.options.dim != 2 {
        return Err(Error::unsupported("G_THETA hors de la dimension 2"));
    }
    let model = args.need_model()?;
    let fields = args.elem_fields();
    if fields.is_empty() {
        return Err(args.missing("MCHAML (materiau)"));
    }
    let material = gibiane_fem::merge(&fields)?;
    let u = args.need_node_field()?;
    let [tip_x, tip_y, _] = it.nodes.xyz(args.need_point()?);
    let (inner, outer) = (args.need_real()?, args.need_real()?);
    if !(inner >= 0.0 && outer > inner) {
        return Err(Error::value("G_THETA : il faut 0 <= rayon interieur < rayon exterieur"));
    }
    let crack = Crack { tip: [tip_x, tip_y], along, inner, outer, half };
    let j = j_integral(it, &model, &material, &u, &crack)?;
    let j = if half { 2.0 * j } else { j };
    if !j.is_finite() {
        return Err(Error::value("G_THETA : J n'est pas un nombre fini"));
    }
    Ok(vec![Value::real(j)])
}
