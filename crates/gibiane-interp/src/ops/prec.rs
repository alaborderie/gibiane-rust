//! `PREC`: losses of prestress and effective stresses of tendons meshed as bars.
//!
//! `PRE1 = PREC MODARM MATARM F1 (TAB1) (MAIL1 | POIN1) (PRE0) ;`
//!
//! Every connected line of the bar model is a cable. `F1` is applied at its last
//! point, or at the ends that `MAIL1`/`POIN1` name. Without `TAB1` nothing is
//! lost. With it: friction `F1 exp(-FF alpha - PHIF s)`, then the anchorage
//! draw-in `GANC`, then the relaxation of the steel,
//! `dF = 0.06 RH10 (F / (SECT FPRG) - RMU0) F` (BPEL 91, the notice gives no
//! formula). `PRE1` has `EFFX`, the force in each element, and `SMXX`, the same
//! over `SECT`.
//!
//! `PRE0` must come from the same model and characteristics. A field does not
//! record them, so its `SMXX` is compared with its `EFFX` over `SECT`: another
//! section is refused, another material of the same section cannot be told.

use crate::args::Args;
use crate::eval::Interp;
use gibiane_core::{
    ElemField, ElemKind, Error, FieldZone, Key, Model, NodeId, Physics, Points, Result, Table, Value,
};
use gibiane_fem as gf;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

type Out = Result<Vec<Value>>;

const KEYS: [&str; 6] = ["FF", "PHIF", "GANC", "RMU0", "FPRG", "RH10"];
/// Keywords of `PRECONT`, which `PREC` used to run.
const TENDON: [&str; 8] = ["TENS", "FROT", "PHI", "ANCR", "RECU", "YOUN", "SECT", "AXE"];

struct Losses {
    friction: gf::Friction,
    slip: f64,
    mu0: f64,
    strength: f64,
    /// Relaxation at 1000 hours, in percent.
    rho: f64,
}

impl Losses {
    fn read(table: &Table) -> Result<Self> {
        for key in table.keys() {
            if !matches!(key, Key::Word(w) if KEYS.contains(&w.as_str())) {
                let name = match key {
                    Key::Word(w) => w.clone(),
                    other => format!("{:?}", other),
                };
                return Err(Error::unsupported(format!("PREC : indice {name} de TAB1 NON DISPONIBLE")));
            }
        }
        let number = |name: &str, default: f64| {
            let value = match table.get(&Key::Word(name.into())) {
                None => default,
                Some(Value::Int(v)) => *v as f64,
                Some(Value::Real(v)) => v.value(),
                Some(_) => return Err(Error::operand(format!("PREC : TAB1.'{name}' attend un nombre"))),
            };
            if !(value.is_finite() && value >= 0.0) {
                return Err(Error::value(format!("PREC : TAB1.'{name}' doit etre positif ou nul")));
            }
            Ok(value)
        };
        let losses = Self {
            friction: gf::Friction { mu: number("FF", 0.18)?, phi: number("PHIF", 0.002)? },
            slip: number("GANC", 0.0)?,
            mu0: number("RMU0", 0.43)?,
            strength: number("FPRG", 1700e6)?,
            rho: number("RH10", 2.5)?,
        };
        if losses.strength == 0.0 {
            return Err(Error::value("PREC : TAB1.'FPRG' doit etre strictement positif"));
        }
        Ok(losses)
    }

    /// Force left once the steel of section `area` has relaxed.
    fn relaxed(&self, force: f64, area: f64) -> Result<f64> {
        let stress = finite(force / area, "la contrainte")?;
        if self.rho > 0.0 && stress > self.strength {
            return Err(Error::value(format!(
                "PREC : contrainte initiale {stress:E} au-dela de FPRG = {:E}",
                self.strength
            )));
        }
        let share = 0.06 * self.rho * (stress / self.strength - self.mu0).max(0.0);
        if share > 1.0 {
            return Err(Error::value("PREC : la relaxation depasse la tension (RH10, FPRG, unites ?)"));
        }
        Ok(force * (1.0 - share))
    }
}

fn finite(value: f64, what: &str) -> Result<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(Error::value(format!("PREC : {what} depasse les nombres representables (F1, SECT, unites ?)")))
    }
}

/// One element of the model: its zone and rank there, and its two nodes.
#[derive(Clone, Copy)]
struct Segment {
    zone: usize,
    elem: usize,
    nodes: [NodeId; 2],
}

/// A cable: nodes in order, and the segments between them.
struct Cable {
    nodes: Vec<NodeId>,
    segments: Vec<usize>,
}

/// Connected lines of `segments`, each running the way its first segment does.
fn cables(segments: &[Segment]) -> Result<Vec<Cable>> {
    let mut around: BTreeMap<NodeId, Vec<usize>> = BTreeMap::new();
    for (i, s) in segments.iter().enumerate() {
        if s.nodes[0] == s.nodes[1] {
            return Err(Error::value("PREC : segment de longueur nulle"));
        }
        for n in s.nodes {
            around.entry(n).or_default().push(i);
        }
    }
    if around.values().any(|s| s.len() > 2) {
        return Err(Error::value("PREC : un cable bifurque"));
    }
    let mut used = vec![false; segments.len()];
    let mut out = Vec::new();
    for (&end, _) in around.iter().filter(|(_, s)| s.len() == 1) {
        let mut cable = Cable { nodes: vec![end], segments: Vec::new() };
        let mut here = end;
        while let Some(&i) = around[&here].iter().find(|&&i| !used[i]) {
            used[i] = true;
            let [a, b] = segments[i].nodes;
            here = if a == here { b } else { a };
            cable.nodes.push(here);
            cable.segments.push(i);
        }
        if cable.segments.is_empty() {
            continue;
        }
        let first = cable.segments.iter().copied().min().unwrap_or(0);
        let at = cable.segments.iter().position(|&i| i == first).unwrap_or(0);
        if segments[first].nodes[0] != cable.nodes[at] {
            cable.nodes.reverse();
            cable.segments.reverse();
        }
        out.push(cable);
    }
    if used.contains(&false) {
        return Err(Error::value("PREC : un cable ferme sur lui-meme n'a pas d'extremite"));
    }
    Ok(out)
}

fn segments(it: &Interp, model: &Model) -> Result<Vec<Segment>> {
    let mut out = Vec::new();
    for (zone, z) in model.zones.iter().enumerate() {
        if z.physics != Physics::Bar || z.support.kind != ElemKind::Seg2 {
            return Err(Error::unsupported(format!(
                "PREC : modele {} sur {} NON DISPONIBLE (BARR sur SEG2)",
                z.physics.name(),
                z.support.kind.name()
            )));
        }
        for (elem, e) in z.support.elements().enumerate() {
            let nodes = [it.nodes.canonical(e[0]), it.nodes.canonical(e[1])];
            out.push(Segment { zone, elem, nodes });
        }
    }
    if out.is_empty() {
        return Err(Error::value("PREC : modele vide"));
    }
    Ok(out)
}

/// The value of `name` on one element of a field, which must give one.
fn on_element(field: &ElemField, model: &Model, at: Segment, name: &str) -> Result<f64> {
    let support = &model.zones[at.zone].support;
    let zone = field
        .zones
        .iter()
        .find(|z| z.support.same_support(support) && z.comp(name).is_some())
        .ok_or_else(|| Error::operand(format!("PREC : {name} manque sur le modele")))?;
    if zone.per_elem != 1 {
        return Err(Error::unsupported(format!("PREC : {name} variable dans l'element NON DISPONIBLE")));
    }
    zone.comp(name)
        .and_then(|v| v.get(at.elem))
        .copied()
        .ok_or_else(|| Error::operand(format!("PREC : {name} manque sur le modele")))
}

fn positive(value: f64, name: &str) -> Result<f64> {
    if value.is_finite() && value > 0.0 {
        Ok(value)
    } else {
        Err(Error::value(format!("PREC : {name} doit etre strictement positif")))
    }
}

/// The stresses `PRE0` must lie on the model, and nowhere else.
fn check_initial(initial: &ElemField, model: &Model) -> Result<()> {
    let on_model = |z: &FieldZone| model.zones.iter().any(|m| m.support.same_support(&z.support));
    if !initial.zones.iter().all(on_model) {
        return Err(Error::value("PREC : PRE0 porte sur un autre modele que MODARM"));
    }
    if initial.zones.iter().flat_map(|z| &z.comps).any(|(_, v)| v.iter().any(|v| !v.is_finite())) {
        return Err(Error::value("PREC : PRE0 contient une valeur non finie"));
    }
    Ok(())
}

/// The force of `PRE0` on one element, which must go with its stress and `area`.
fn initial_effort(initial: &ElemField, model: &Model, at: Segment, area: f64) -> Result<f64> {
    let effort = on_element(initial, model, at, "EFFX")?;
    let stress = on_element(initial, model, at, "SMXX")?;
    let expected = finite(effort / area, "la contrainte de PRE0")?;
    if (expected - stress).abs() > 1e-9 * expected.abs().max(stress.abs()) {
        return Err(Error::value(format!(
            "PREC : PRE0 ne va pas avec MATARM : SMXX = {stress:E} mais EFFX / SECT = {expected:E}"
        )));
    }
    Ok(effort)
}

pub fn prestress_losses(it: &mut Interp, args: &mut Args) -> Out {
    if let Some(word) = args.keyword(&TENDON) {
        return Err(Error::operand(format!(
            "PREC modele materiau force : {word} est un mot de PRECONT (extension du moteur)"
        )));
    }
    let model = args.need_model()?;
    let losses = args.table().map(|t| Losses::read(&t.borrow())).transpose()?;
    let (mut initial, mut materials): (Vec<_>, Vec<_>) =
        args.elem_fields().into_iter().partition(|f| f.subtype == "CONTRAINTES");
    let (Some(material), true) = (materials.pop(), materials.is_empty()) else {
        return Err(Error::operand("PREC : donner un champ de caracteristiques MATARM"));
    };
    let previous = initial.pop();
    if !initial.is_empty() {
        return Err(Error::operand("PREC : un seul champ de contraintes initiales PRE0"));
    }
    let force = args.need_real()?;
    if !(force.is_finite() && force >= 0.0) {
        return Err(Error::value("PREC : la force F1 doit etre positive ou nulle"));
    }
    let point = args.point();
    let support = if point.is_none() { args.mesh() } else { None };

    let segments = segments(it, &model)?;
    let cables = cables(&segments)?;
    for cable in &cables {
        let points: Vec<[f64; 3]> = cable.nodes.iter().map(|&n| it.nodes.xyz(n)).collect();
        gf::check_cable(&points).map_err(|mut e| {
            e.message = format!("PREC : {}", e.message);
            e
        })?;
    }
    let given: Option<BTreeSet<NodeId>> = match (point, &support) {
        (Some(p), _) => {
            if cables.len() > 1 {
                return Err(Error::operand("PREC : POIN1 ne vaut que pour un seul cable"));
            }
            Some([it.nodes.canonical(p)].into())
        }
        (None, Some(mesh)) => {
            if mesh.zones.iter().any(|z| z.kind != ElemKind::Poi1) {
                return Err(Error::operand("PREC : MAIL1 est un maillage de POI1"));
            }
            Some(mesh.nodes().into_iter().map(|n| it.nodes.canonical(n)).collect())
        }
        (None, None) => None,
    };
    let ends = |c: &Cable| [c.nodes[0], c.nodes[c.nodes.len() - 1]];
    if let Some(given) = &given
        && !given.iter().all(|n| cables.iter().any(|c| ends(c).contains(n)))
    {
        return Err(Error::value("PREC : les points de MAIL1 sont des extremites de cables"));
    }
    if let Some(previous) = &previous {
        check_initial(previous, &model)?;
        it.warn("PREC : la notice ne dit pas comment PRE0 se combine, ses forces sont ajoutees");
    }

    let mut efforts = vec![0.0; segments.len()];
    for cable in &cables {
        let active = match &given {
            None => [false, true],
            Some(given) => ends(cable).map(|n| given.contains(&n)),
        };
        if active == [false; 2] {
            return Err(Error::value("PREC : un cable sans point de MAIL1"));
        }
        let areas = cable
            .segments
            .iter()
            .map(|&i| positive(on_element(&material, &model, segments[i], "SECT")?, "SECT"))
            .collect::<Result<Vec<_>>>()?;
        let tensions = match &losses {
            None => vec![force; cable.segments.len()],
            Some(losses) => {
                let draw = if losses.slip > 0.0 {
                    let rigidity = cable
                        .segments
                        .iter()
                        .zip(&areas)
                        .map(|(&i, area)| {
                            Ok(positive(on_element(&material, &model, segments[i], "YOUN")?, "YOUN")? * area)
                        })
                        .collect::<Result<Vec<_>>>()?;
                    if rigidity.iter().any(|r| (r - rigidity[0]).abs() > 1e-12 * rigidity[0]) {
                        return Err(Error::unsupported(
                            "PREC : GANC avec YOUN*SECT variable le long du cable NON DISPONIBLE",
                        ));
                    }
                    Some(gf::DrawIn { slip: losses.slip, rigidity: rigidity[0] })
                } else {
                    None
                };
                let points: Vec<[f64; 3]> = cable.nodes.iter().map(|&n| it.nodes.xyz(n)).collect();
                let stressed =
                    gf::stress_tendon(&points, force, losses.friction, active, draw).map_err(|mut e| {
                        e.message = e.message.replace("PRECONT", "PREC").replace("TENS", "F1");
                        e
                    })?;
                stressed
                    .mean
                    .iter()
                    .zip(&areas)
                    .map(|(&t, &area)| losses.relaxed(t, area))
                    .collect::<Result<Vec<_>>>()?
            }
        };
        for (&i, t) in cable.segments.iter().zip(tensions) {
            efforts[i] = t;
        }
    }

    let mut zones: Vec<FieldZone> = model
        .zones
        .iter()
        .map(|z| {
            let mut zone = FieldZone::new(z.support.clone(), Points::Gauss, 1);
            zone.comps = vec![("EFFX".into(), Vec::new()), ("SMXX".into(), Vec::new())];
            zone
        })
        .collect();
    for (&segment, effort) in segments.iter().zip(efforts) {
        let area = positive(on_element(&material, &model, segment, "SECT")?, "SECT")?;
        let before = match &previous {
            Some(previous) => initial_effort(previous, &model, segment, area)?,
            None => 0.0,
        };
        let total = finite(before + effort, "la force")?;
        zones[segment.zone].comps[0].1.push(total);
        zones[segment.zone].comps[1].1.push(finite(total / area, "la contrainte")?);
    }
    Ok(vec![Value::ElemField(Rc::new(ElemField { zones, subtype: "CONTRAINTES".into() }))])
}
