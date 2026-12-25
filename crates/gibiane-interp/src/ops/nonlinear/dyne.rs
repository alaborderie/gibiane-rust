//! `DYNE`: response to a load from rest, on a modal base or on the matrices.

use super::operators::work;
use super::{Histories, Settings, absent};
use crate::args::{Args, short};
use crate::eval::Interp;
use crate::ops::fem::{Out, table, word};
use gibiane_core::{Error, Key, NodeField, Result, Value};
use gibiane_fem as gf;
use std::collections::BTreeMap;
use std::rc::Rc;

/// `DYNE ('NEWMARK') TBAS CHARGEMENT NP DT (NINS) (LISTREEL)`: `NP` steps of
/// `DT`, one kept every `NINS`. `TBAS` is a `BASE_MODALE`, with reduced dampings
/// in the list, or a table `RAIDEUR_ET_MASSE`. The scheme is the average
/// acceleration one. A mode of negative frequency, for `w^2 < 0` as in `VIBR`,
/// diverges: it takes no reduced damping, and steps under `2 / |w|`. The matrices
/// follow the same rule, with the growth rate instead of `|w|` when damped.
pub fn dyne(it: &mut Interp, args: &mut Args) -> Out {
    if let Some(name) = args.word().map(|w| short(&w)).filter(|w| w != "NEWM") {
        return Err(Error::unsupported(format!("DYNE : schema {name}")));
    }
    let base = Settings(args.need_table()?);
    let given = args.need_loading()?;
    if given.iter().any(|l| l.libre) {
        return Err(Error::unsupported("DYNE : CHARGEMENT LIBRE NON DISPONIBLE"));
    }
    let loads = Histories::new(&given, &["MECA"])?;
    let count = |n: i64, what: &str| {
        usize::try_from(n).ok().filter(|n| *n > 0).ok_or_else(|| Error::value(format!("DYNE : {what} = {n}")))
    };
    let steps = count(args.need_int()?, "nombre de pas")?;
    let dt = args.need_real()?;
    if dt <= 0.0 || !dt.is_finite() {
        return Err(Error::value(format!("DYNE : pas de temps {dt}")));
    }
    let every = count(args.int().unwrap_or(1), "NINS")?;
    let damping = args.reals();
    let times: Vec<f64> = (0..=steps).map(|i| i as f64 * dt).collect();
    let kind = base.read(it, "SOUSTYPE", "MOT", |v| match v {
        Value::Word(w) => Some(w.trim_end().to_owned()),
        _ => None,
    })?;
    let histories = match kind.as_deref() {
        Some("BASE_MODALE") => modal(it, &base, &loads, &times, every, damping)?,
        Some("RAIDEUR_ET_MASSE") if damping.is_none() => direct(it, &base, &loads, &times, every)?,
        Some("RAIDEUR_ET_MASSE") => {
            return Err(Error::operand("RAIDEUR_ET_MASSE : donner la matrice AMORTISSEMENT dans la TABLE"));
        }
        _ => return Err(Error::operand("DYNE attend une TABLE BASE_MODALE ou RAIDEUR_ET_MASSE")),
    };
    let mut values = histories.iter().flatten().flat_map(|f| &f.comps).flat_map(|c| c.1.values());
    if values.any(|v| !v.is_finite()) {
        return Err(Error::value("DYNE : la reponse n'est pas finie (depassement de capacite)"));
    }
    let kept: Vec<f64> = times.iter().step_by(every).copied().collect();
    let ranked = |values: Vec<Value>| table((0..).map(Key::Int).zip(values));
    let mut entries = vec![
        (word("SOUSTYPE"), Value::word("RESULTAT_DYNE")),
        (word("TEMPS_DE_SORTIE"), Value::Reals(Rc::new(kept.clone()))),
        (word("TEMPS"), ranked(kept.into_iter().map(Value::real).collect())),
    ];
    for (name, fields) in ["DEPLACEMENTS", "VITESSES", "ACCELERATIONS"].iter().zip(histories) {
        let fields = fields.into_iter().map(|f| Value::NodeField(Rc::new(f)));
        entries.push((word(name), ranked(fields.collect())));
    }
    Ok(vec![table(entries)])
}

/// Displacements, velocities and accelerations at the times kept.
type Motion = [Vec<NodeField>; 3];

struct Mode {
    frequency: f64,
    mass: f64,
    shape: Rc<NodeField>,
}

fn read_modes(it: &Interp, base: &Settings) -> Result<Vec<Mode>> {
    let list = base.table(it, "MODES")?.ok_or_else(|| absent("MODES"))?;
    let modes: BTreeMap<Key, Value> = list
        .0
        .borrow()
        .iter()
        .filter(|e| matches!(e.0, Key::Int(_)))
        .map(|e| (e.0.clone(), e.1.clone()))
        .collect();
    let read = |value: Value| {
        let Value::Table(t) = value else { return Err(Error::operand("MODES . i doit etre une TABLE")) };
        let t = Settings(t);
        let shape = t.read(it, "DEFORMEE_MODALE", "CHPOINT", |v| match v {
            Value::NodeField(f) => Some(f.clone()),
            _ => None,
        })?;
        let frequency = t.real(it, "FREQUENCE")?.ok_or_else(|| absent("FREQUENCE"))?;
        let mass = t.real(it, "MASSE_GENERALISEE")?.ok_or_else(|| absent("MASSE_GENERALISEE"))?;
        if !frequency.is_finite() {
            return Err(Error::value(format!("DYNE : FREQUENCE = {frequency}")));
        }
        if !(mass > 0.0 && mass.is_finite()) {
            return Err(Error::value(format!(
                "DYNE : MASSE_GENERALISEE = {mass}, il faut une masse positive"
            )));
        }
        Ok(Mode { frequency, mass, shape: shape.ok_or_else(|| absent("DEFORMEE_MODALE"))? })
    };
    let modes: Vec<Mode> = modes.into_values().map(read).collect::<Result<_>>()?;
    if modes.is_empty() {
        return Err(Error::operand("DYNE : base modale vide"));
    }
    Ok(modes)
}

fn modal(
    it: &Interp,
    base: &Settings,
    loads: &Histories,
    times: &[f64],
    every: usize,
    damping: Option<Rc<Vec<f64>>>,
) -> Result<Motion> {
    let modes = read_modes(it, base)?;
    let damping = damping.map_or_else(|| vec![0.0], |d| d.to_vec());
    if damping.iter().any(|z| *z < 0.0 || !z.is_finite()) || ![1, modes.len()].contains(&damping.len()) {
        return Err(Error::value("DYNE : donner un amortissement reduit, ou un par mode, positifs"));
    }
    let kept = times.iter().step_by(every).count();
    let mut out: Motion = std::array::from_fn(|_| vec![NodeField::default(); kept]);
    for (i, mode) in modes.iter().enumerate() {
        // Each load acts on the mode through a constant work.
        let mut forces = vec![0.0; times.len()];
        for h in &loads.0 {
            let share = work(&mode.shape, &h.field);
            forces.iter_mut().zip(times).for_each(|(f, t)| *f += share * (h.factor)(*t));
        }
        let ratio = damping[i % damping.len()];
        let answer = gf::oscillator(mode.mass, mode.frequency, ratio, &forces, times[1] - times[0])?;
        let mut shape = (*mode.shape).clone();
        shape.comps.retain(|c| c.0 != gibiane_core::matrix::MULTIPLIER);
        for (rank, q) in answer.iter().step_by(every).enumerate() {
            for (fields, q) in out.iter_mut().zip(q) {
                fields[rank] = fields[rank].add_scaled(&shape, *q);
            }
        }
    }
    out.iter_mut().flatten().for_each(|f| f.nature = gibiane_core::Nature::Diffuse);
    Ok(out)
}

fn direct(it: &Interp, base: &Settings, loads: &Histories, times: &[f64], every: usize) -> Result<Motion> {
    // Written numbers cancel here, once for the check and for the scheme.
    let read = |name| base.stiffness(it, name)?.map(|m| gf::with_exact_scales(&m)).transpose();
    let stiffness = read("RAIDEUR")?.ok_or_else(|| absent("RAIDEUR"))?;
    let inertia = gf::Inertia {
        mass: read("MASSE")?.ok_or_else(|| absent("MASSE"))?,
        damping: read("AMORTISSEMENT")?,
        scheme: gf::Newmark::AVERAGE,
    };
    let blocked = gf::conditions_of(&stiffness);
    let dt = times[1] - times[0];
    gf::check_step(&it.nodes, &stiffness, &blocked, &inertia.mass, inertia.damping.as_ref(), dt)?;
    // The scheme then moves the matrices that were checked.
    let inertia = gf::Inertia {
        mass: gf::without_cancellation(&inertia.mass)?,
        damping: inertia.damping.as_ref().map(gf::without_cancellation).transpose()?,
        ..inertia
    };
    let structure = gf::Structure::Matrix(gf::without_cancellation(&stiffness)?);
    let mut mechanics = gf::Mechanics::new(structure, blocked, Some(inertia), 1e-8);
    let action =
        |t: f64| Ok(gf::Action { load: loads.at(&["MECA"], t).unwrap_or_default(), ..Default::default() });
    let rest = NodeField::default();
    let rate = loads.rate(&["MECA"], times[0]).unwrap_or_default();
    let mut state = mechanics.start(&it.nodes, times[0], &rest, &rest, &action(times[0])?, &rate)?;
    let mut out: Motion = Default::default();
    for (rank, time) in times.iter().enumerate() {
        if rank > 0 {
            state = mechanics.advance(&it.nodes, &state, *time, &action)?;
        }
        if rank % every == 0 {
            out[0].push(state.solution());
            out[1].push(state.velocity.clone());
            out[2].push(state.acceleration.clone());
        }
    }
    Ok(out)
}
