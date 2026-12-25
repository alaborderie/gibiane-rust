//! `DECONV`, built in as a procedure (a user `DEBPROC DECONV` takes precedence),
//! and the response spectrum `SPO`.

use crate::args::{Args, Item, as_geometry, short};
use crate::eval::Interp;
use crate::ops::fem::{Out, model_error, table, word};
use crate::ops::nonlinear::Settings;
use crate::ops::objects::check_history;
use gibiane_core::{
    Curve, Error, ErrorKind, Evolution, Key, Load, Mesh, Model, Nature, NodeField, NodeId, Result, Space,
    Value,
};
use gibiane_fem as gf;
use std::collections::HashSet;
use std::rc::Rc;

/// Share of the peak under which the start of an accelerogram counts as still.
const STILL: f64 = 1e-3;
/// Points at rest that the notice asks at the start of the accelerogram.
const POINTS_AT_REST: usize = 100;
/// Default cutoff frequency, in Hz.
const CUTOFF: f64 = 50.0;

/// One entry of `COUCHE`.
struct Stratum {
    side: Rc<Mesh>,
    density: f64,
    poisson: f64,
    young: f64,
    ratio: f64,
    top: f64,
    bottom: f64,
}

fn empty(name: &str) -> Error {
    Error::new(ErrorKind::Mesh, format!("DECONV : {name} n'a aucun element"))
}

/// Refuses a result that left the numbers a float can hold.
fn finite(name: &str, values: &[f64]) -> Result<()> {
    match values.iter().any(|v| !v.is_finite()) {
        true => Err(Error::value(format!("DECONV : {name} non fini : donnees trop grandes"))),
        false => Ok(()),
    }
}

fn refused(name: &str, value: f64) -> Error {
    Error::value(format!("DECONV : {name} = {value} impossible"))
}

/// Integer entries of a table, in order.
fn ranked(source: &Settings) -> Vec<(i64, Value)> {
    let entries = source.0.borrow();
    let rank = |(k, v): (&Key, &Value)| if let Key::Int(i) = k { Some((*i, v.clone())) } else { None };
    entries.iter().filter_map(rank).collect()
}

fn strata(it: &Interp, source: &Settings) -> Result<Vec<Stratum>> {
    let mut out = Vec::new();
    for (i, value) in ranked(source) {
        let Value::Table(t) = value else {
            return Err(Error::operand(format!("DECONV : COUCHE . {i} n'est pas une TABLE")));
        };
        let t = Settings(t);
        let need = |name: &str, valid: fn(f64) -> bool| {
            let v = t.real(it, name)?.ok_or_else(|| {
                Error::operand(format!("DECONV : il manque l'indice {name} dans COUCHE . {i}"))
            })?;
            if v.is_finite() && valid(v) { Ok(v) } else { Err(refused(&format!("COUCHE . {i} . {name}"), v)) }
        };
        let side = t.mesh(it, "FRONTIERE")?.ok_or_else(|| {
            Error::operand(format!("DECONV : il manque l'indice FRONTIERE dans COUCHE . {i}"))
        })?;
        if side.nodes().is_empty() {
            return Err(empty(&format!("COUCHE . {i} . FRONTIERE")));
        }
        let heights = side.nodes().into_iter().map(|n| it.nodes.xyz(n)[1]);
        let (bottom, top) =
            heights.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), y| (low.min(y), high.max(y)));
        out.push(Stratum {
            density: need("MASSE_VOLUMIQUE", |v| v > 0.0)?,
            poisson: need("POISSON", |v| v > -1.0 && v < 0.5)?,
            young: need("YOUNG", |v| v > 0.0)?,
            ratio: need("AMORTISSEMENT", |v| (0.0..1.0).contains(&v))?,
            side,
            top,
            bottom,
        });
    }
    if out.is_empty() {
        return Err(Error::operand("DECONV : la TABLE COUCHE n'a aucune couche"));
    }
    out.sort_by(|a, b| b.top.total_cmp(&a.top));
    Ok(out)
}

/// Checks that the layers make one vertical line down to the horizontal base, and
/// gives its abscissa.
fn check_shape(it: &Interp, strata: &[Stratum], base: &Mesh) -> Result<f64> {
    let (first, last) = (&strata[0], &strata[strata.len() - 1]);
    let height = first.top - last.bottom;
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-6 * height;
    let x = it.nodes.xyz(first.side.nodes()[0])[0];
    let bad = |what: &str| Err(Error::value(format!("DECONV : {what}")));
    for s in strata {
        let mut length = 0.0;
        for zone in &s.side.zones {
            for elem in zone.elements() {
                length += it.nodes.distance(elem[0], elem[elem.len() - 1]);
            }
        }
        if s.side.nodes().iter().any(|&n| !near(it.nodes.xyz(n)[0], x)) {
            return bad("les frontieres des couches doivent etre sur une meme verticale");
        }
        if !(length > 0.0 && near(length, s.top - s.bottom)) {
            return bad("la frontiere d'une couche n'est pas une ligne continue");
        }
    }
    if strata.windows(2).any(|p| !near(p[0].bottom, p[1].top)) {
        return bad("les couches se recouvrent ou laissent un vide");
    }
    let bottom = base.nodes();
    if bottom.iter().any(|&n| !near(it.nodes.xyz(n)[1], last.bottom)) {
        return bad("FOND_SOL doit etre horizontal et au bas de la derniere couche");
    }
    if !bottom.iter().any(|&n| near(it.nodes.xyz(n)[0], x)) {
        return bad("FOND_SOL ne touche pas la frontiere verticale");
    }
    Ok(x)
}

/// Every edge of the boundary must bound the model: each has one element behind it.
fn check_edges(model: &Model, ground: Option<&Mesh>, lines: &[&Mesh]) -> Result<()> {
    let mut edges = std::collections::HashMap::new();
    for zone in &model.zones {
        for elem in zone.support.elements() {
            for edge in zone.support.kind.edges() {
                *edges.entry(sorted(edge.iter().map(|&i| elem[i]))).or_insert(0) += 1;
            }
        }
    }
    for elem in lines.iter().flat_map(|m| &m.zones).flat_map(|z| z.elements()) {
        if edges.get(&sorted(elem.iter().copied())) != Some(&1) {
            return Err(model_error("DECONV : la frontiere donnee n'est pas un bord de MOD_SOL"));
        }
    }
    if let Some(ground) = ground {
        let own: HashSet<NodeId> = ground.nodes().into_iter().collect();
        if lines.iter().flat_map(|m| m.nodes()).any(|n| !own.contains(&n)) {
            return Err(Error::value("DECONV : la frontiere donnee n'appartient pas au maillage SOL"));
        }
    }
    Ok(())
}

fn sorted(nodes: impl Iterator<Item = NodeId>) -> Vec<NodeId> {
    let mut out: Vec<NodeId> = nodes.collect();
    out.sort_unstable();
    out
}

/// Accelerogram sampled at a constant step.
fn signal(evolution: &Evolution) -> Result<(&Curve, f64)> {
    check_history("DECONV", evolution)?;
    let curve = &evolution.curves[0];
    let steps = curve.x.len() - 1;
    if steps < 2 {
        return Err(Error::value("DECONV : accelerogramme trop court"));
    }
    if curve.x.iter().chain(&curve.y).any(|v| !v.is_finite()) {
        return Err(Error::value("DECONV : accelerogramme non fini"));
    }
    let dt = (curve.x[steps] - curve.x[0]) / steps as f64;
    let regular = |(i, t): (usize, &f64)| (t - curve.x[0] - i as f64 * dt).abs() <= 1e-3 * dt;
    if !(dt > 0.0 && curve.x.iter().enumerate().all(regular)) {
        return Err(Error::value("DECONV : l'accelerogramme doit avoir un pas de temps constant et positif"));
    }
    Ok((curve, dt))
}

/// `(NATURE, CONTROLE)` of `P_GAMMA . ENTREE`, and the points asked.
type Points = (gf::Control, Vec<(i64, gf::Place)>);

fn points(it: &Interp, source: &Settings, strata: &[Stratum], x: f64) -> Result<Points> {
    let height = strata[0].top - strata[strata.len() - 1].bottom;
    let place = |value: &Value, name: &str| {
        let nodes = as_geometry(value)
            .ok_or_else(|| Error::operand(format!("DECONV : {name} doit etre un POINT ou un MAILLAGE")))?
            .nodes();
        let [node] = nodes.as_slice() else {
            return Err(Error::value(format!("DECONV : {name} doit avoir un seul point")));
        };
        let [px, py, _] = it.nodes.xyz(*node);
        let slack = 1e-6 * height;
        let layer = strata.iter().position(|s| py <= s.top + slack && py >= s.bottom - slack);
        match layer.filter(|_| (px - x).abs() <= slack) {
            Some(layer) => {
                let s = &strata[layer];
                Ok(gf::Place { layer, below: (s.top - py).clamp(0.0, s.top - s.bottom) })
            }
            None => Err(Error::value(format!("DECONV : {name} n'est pas sur la frontiere verticale"))),
        }
    };
    let mut control = gf::Control::Surface;
    if let Some(input) = source.table(it, "ENTREE")? {
        let nature = input.read(it, "NATURE", "MOT", |v| match v {
            Value::Word(w) => Some(short(w)),
            _ => None,
        })?;
        control = match nature.as_deref() {
            Some("INSI") => {
                let at = input
                    .get(it, "CONTROLE")?
                    .ok_or_else(|| Error::operand("DECONV : NATURE INSIDE demande un CONTROLE"))?;
                gf::Control::Inside(place(&at, "CONTROLE")?)
            }
            Some("OUTC") => gf::Control::Outcrop,
            Some(other) => return Err(Error::value(format!("DECONV : NATURE {other} inconnue"))),
            None => return Err(Error::operand("DECONV : il manque NATURE dans P_GAMMA . ENTREE")),
        };
    }
    let asked = ranked(source)
        .into_iter()
        .map(|(i, v)| Ok((i, place(&v.canonical(&it.nodes)?, &format!("P_GAMMA . {i}"))?)))
        .collect::<Result<_>>()?;
    Ok((control, asked))
}

/// The accelerogram must start with a rest longer than the time its waves need
/// from the control point down to the base: they reached it before.
fn check_rest(
    it: &mut Interp,
    curve: &Curve,
    dt: f64,
    layers: &[gf::Layer],
    control: gf::Control,
) -> Result<()> {
    let peak = curve.y.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
    if peak == 0.0 {
        return Err(Error::value("DECONV : accelerogramme nul"));
    }
    let rest = curve.y.iter().take_while(|v| v.abs() <= STILL * peak).count();
    let place = match control {
        gf::Control::Surface => gf::Place { layer: 0, below: 0.0 },
        gf::Control::Inside(p) => p,
        gf::Control::Outcrop => return Ok(()),
    };
    let travel: f64 = layers[place.layer..].iter().map(|l| l.thickness / l.speed()).sum::<f64>()
        - place.below / layers[place.layer].speed();
    if (rest as f64) * dt < travel {
        return Err(Error::value(format!(
            "DECONV : l'accelerogramme commence par {rest} points au repos ({:.4} s) ; il faut au moins le \
             temps de parcours des ondes jusqu'au fond, {travel:.4} s",
            rest as f64 * dt
        )));
    }
    if rest < POINTS_AT_REST {
        it.warn(format!(
            "DECONV : {rest} points au repos au debut de l'accelerogramme, {POINTS_AT_REST} conseilles"
        ));
    }
    Ok(())
}

/// `TABRESU = DECONV COUCHE FOND_SOL MOD_SOL (SOL) DIR GAMMAO F1 F2 (FC) (TYP_F)
/// (P_GAMMA)`: absorbing boundary of a soil mesh and seismic load on it, for
/// vertically propagating waves.
pub fn deconvolution(it: &mut Interp, args: &mut Args) -> Out {
    let layers = Settings(args.need_table()?);
    let base = args.need_mesh()?;
    let model = args.need_model()?;
    let ground = args.mesh();
    let direction = args.keyword(&["HORI", "VERT"]).ok_or_else(|| args.missing("MOT (HORI ou VERT)"))?;
    let evolution = args.need_evolution()?;
    let (f1, f2) = (args.need_real()?, args.need_real()?);
    let cutoff = args.real().unwrap_or(CUTOFF);
    let dashpots = match args.keyword(&["WHIT", "LYSM"]) {
        Some("LYSM") => gf::Dashpots::Lysmer,
        _ => gf::Dashpots::White,
    };
    let wanted = args.table().map(Settings);
    if let Some(item) = args.items.first() {
        return Err(Error::operand(format!("DECONV : operande inattendu : {}", item.describe())));
    }
    for (name, f) in [("F1", f1), ("F2", f2), ("FC", cutoff)] {
        if !(f > 0.0 && f.is_finite()) {
            return Err(refused(name, f));
        }
    }
    let vertical = direction == "VERT";
    let space = model.zones[0].space;
    let known = match space {
        Space::PlaneStrain => true,
        Space::Axisymmetric | Space::Fourier(0) => vertical,
        Space::Fourier(1) => !vertical,
        _ => false,
    };
    if !known || model.zones.iter().any(|z| z.space != space || z.physics != gibiane_core::Physics::Elastic) {
        return Err(Error::unsupported(format!(
            "DECONV {direction} en mode {} : MOD_SOL est un massif mecanique, en deformations planes, ou en \
             mode FOUR 0 (VERT) ou FOUR 1 (HORI)",
            space.name()
        )));
    }
    let strata = strata(it, &layers)?;
    if base.nodes().is_empty() {
        return Err(empty("FOND_SOL"));
    }
    if ground.as_ref().is_some_and(|g| g.nodes().is_empty()) {
        return Err(empty("SOL"));
    }
    let x = check_shape(it, &strata, &base)?;
    let lines: Vec<&Mesh> = strata.iter().map(|s| &*s.side).chain([&*base]).collect();
    check_edges(&model, ground.as_deref(), &lines)?;
    let centre = base.nodes().iter().map(|&n| it.nodes.xyz(n)[0] - x).sum::<f64>();
    let outward = if centre < 0.0 { 1.0 } else { -1.0 };
    let ground = gf::Ground {
        space,
        vertical,
        outward,
        base: &base,
        layers: strata
            .iter()
            .map(|s| {
                let dashpots = dashpots.of(s.density, s.young, s.poisson)?;
                let mu = s.young / (2.0 * (1.0 + s.poisson));
                let modulus =
                    if vertical { 2.0 * mu * (1.0 - s.poisson) / (1.0 - 2.0 * s.poisson) } else { mu };
                Ok(gf::GroundLayer {
                    wave: gf::Layer {
                        thickness: s.top - s.bottom,
                        density: s.density,
                        modulus,
                        damping: gf::rayleigh(s.ratio, f1, f2),
                    },
                    side: &s.side,
                    top: s.top,
                    dashpots,
                    confinement: s.poisson / (1.0 - s.poisson),
                })
            })
            .collect::<Result<_>>()?,
    };
    let column: Vec<gf::Layer> = ground.layers.iter().map(|l| l.wave).collect();
    let (control, asked) = match &wanted {
        Some(source) => points(it, source, &strata, x)?,
        None => (gf::Control::Surface, Vec::new()),
    };
    let (curve, dt) = signal(&evolution)?;
    check_rest(it, curve, dt, &column, control)?;
    let motion = gf::deconvolve(&column, &curve.y, dt, cutoff, control)?;

    let evolution = |x_name: &str, y_name: &str, x: Vec<f64>, y: Vec<f64>| {
        Rc::new(Evolution {
            curves: vec![Curve { x_name: x_name.into(), y_name: y_name.into(), x, y, ..Curve::default() }],
        })
    };
    let in_time = |name: &str, y: Vec<f64>| evolution("TEMPS", name, curve.x.clone(), y);
    let load = |field: NodeField, name: &str, shares: &[(gf::Place, gf::Share)]| {
        let history = motion.history(shares);
        let peak = history.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
        finite("CHAR", &history)?;
        for (_, values) in &field.comps {
            finite("CHAR", &values.values().map(|v| v * peak).collect::<Vec<_>>())?;
        }
        let evolution = in_time(name, history);
        Ok(Load { name: "MECA".into(), field: Rc::new(field), evolution, follows: None, libre: false })
    };
    let forces = ground.loads(&it.nodes)?;
    let mut loads: Vec<Load> =
        forces.base.into_iter().map(|(field, s)| load(field, "FOND", &s)).collect::<Result<_>>()?;
    for (node, name, shares) in forces.side {
        let mut unit = NodeField::new(Nature::Discrete);
        unit.accumulate(name, node, 1.0);
        loads.push(load(unit, name, &shares)?);
    }
    let accelerations = asked.into_iter().map(|(i, place)| {
        let share = gf::Share { acceleration: 1.0, ..gf::Share::default() };
        let history = motion.history(&[(place, share)]);
        finite("ACCE", &history)?;
        Ok((Key::Int(i), Value::Evolution(in_time("ACCE", history))))
    });
    let accelerations: Vec<_> = accelerations.collect::<Result<_>>()?;
    let (depths, strains) = largest_strains(it, &strata, &motion)?;
    Ok(vec![table([
        (word("CHAR"), Value::Loading(Rc::new(loads))),
        (word("AMOR"), Value::Stiffness(Rc::new(ground.damping(&it.nodes)?))),
        (word("DEFO"), Value::Evolution(evolution("PROF", "DEFO", depths, strains))),
        (word("ACCE"), table(accelerations)),
        (word("PAS"), Value::real(dt)),
        (word("FCDYN"), Value::real(0.25 / dt)),
    ])])
}

/// Largest distortion (SV) or axial strain (P) in time, at the middle of each edge
/// of the vertical boundary, against the depth.
fn largest_strains(it: &Interp, strata: &[Stratum], motion: &gf::Motion) -> Result<(Vec<f64>, Vec<f64>)> {
    let mut out: Vec<(f64, f64)> = Vec::new();
    for (layer, s) in strata.iter().enumerate() {
        for elem in s.side.zones.iter().flat_map(|z| z.elements()) {
            let y = 0.5 * (it.nodes.xyz(elem[0])[1] + it.nodes.xyz(elem[elem.len() - 1])[1]);
            let share = gf::Share { strain: 1.0, ..gf::Share::default() };
            let history = motion.history(&[(gf::Place { layer, below: s.top - y }, share)]);
            finite("DEFO", &history)?;
            out.push((strata[0].top - y, history.iter().fold(0.0, |m, v| m.max(v.abs()))));
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(out.into_iter().unzip())
}

/// Frequencies of a spectrum when none are given, from the duration of the signal, its
/// mean step and the damping: from `1 / T` to `1 / (2 DT)`, `1 / T` apart up to
/// `1 / (z T)`, then `z F` apart.
///
/// A duration whose grid leaves the floats, or stops advancing in them, is refused.
fn default_frequencies(times: &[f64], ratio: f64) -> Result<Vec<f64>> {
    let steps = times.len() - 1;
    let duration = times[steps] - times[0];
    let first = 1.0 / duration;
    let last = steps as f64 / 2.0 * first * (1.0 + 1e-9);
    let usable = |v: f64| v.is_finite() && v > 0.0;
    let refused = || {
        Err(Error::value(format!(
            "SPO : duree {duration:e} hors des limites des frequences par defaut ; donner FREQ"
        )))
    };
    if !(usable(duration) && usable(first) && last.is_finite()) {
        return refused();
    }
    let mut out = Vec::new();
    let mut f = first;
    while f <= last {
        out.push(f);
        let rank = out.len() as f64;
        let next = if rank * ratio >= 1.0 { f * (1.0 + ratio) } else { (rank + 1.0) / duration };
        if !(next.is_finite() && next > f) {
            return refused();
        }
        f = next;
    }
    Ok(out)
}

/// `SPO EVOL 'AMOR' ratios ('FREQ' frequencies) ('TEMP' times) ('COUL' c) MOT`:
/// largest response of oscillators carried by a base with these accelerations, by
/// frequency, a curve for each damping. `DEPL` is the relative displacement `D`,
/// `VITE` the pseudo-velocity `w D`, `ACCE` the pseudo-acceleration `w^2 D` and
/// `ACCA` the absolute acceleration. `TEMP` gives the only times looked at.
pub fn spectrum(_: &mut Interp, args: &mut Args) -> Out {
    let evolution = args.need_evolution()?;
    let list = |item: Option<Item>, name: &str| match item.map(|i| i.value) {
        Some(Value::Reals(v)) if !v.is_empty() => Ok(Some(v.to_vec())),
        Some(_) => Err(Error::operand(format!("SPO : {name} attend un LISTREEL non vide"))),
        None => Ok(None),
    };
    let ratios = list(args.after("AMOR")?, "AMOR")?.ok_or_else(|| args.missing("MOT (AMOR)"))?;
    let frequencies = list(args.after("FREQ")?, "FREQ")?;
    let instants = list(args.after("TEMP")?, "TEMP")?;
    args.after("COUL")?;
    let kind = args
        .keyword(&["DEPL", "VITE", "ACCE", "ACCA"])
        .ok_or_else(|| args.missing("MOT (DEPL, VITE, ACCE ou ACCA)"))?;
    if let Some(item) = args.items.first() {
        return Err(Error::operand(format!("SPO : operande inattendu : {}", item.describe())));
    }
    check_history("SPO", &evolution)?;
    let base = &evolution.curves[0];
    if base.x.len() < 2 || base.x.iter().any(|t| !t.is_finite()) || base.x.windows(2).any(|p| p[0] >= p[1]) {
        return Err(Error::value("SPO : il faut au moins deux temps, finis et strictement croissants"));
    }
    let response = match kind {
        "DEPL" => gf::Response::Displacement,
        "VITE" => gf::Response::PseudoVelocity,
        "ACCE" => gf::Response::PseudoAcceleration,
        _ => gf::Response::Acceleration,
    };
    let mut curves = Vec::new();
    for ratio in ratios {
        let x = match &frequencies {
            Some(given) => given.clone(),
            None => default_frequencies(&base.x, ratio)?,
        };
        if x.is_empty() {
            return Err(Error::value("SPO : signal trop court pour les frequences par defaut ; donner FREQ"));
        }
        let largest =
            |&f: &f64| gf::Oscillator::new(f, ratio)?.peak(&base.x, &base.y, response, instants.as_deref());
        let y = x.iter().map(largest).collect::<Result<_>>()?;
        curves.push(Curve { x_name: "FREQ".into(), y_name: kind.into(), x, y, ..Curve::default() });
    }
    Ok(vec![Value::Evolution(Rc::new(Evolution { curves }))])
}
