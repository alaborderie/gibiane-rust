//! `COMP`: the laws of `PASAPAS` at each integration point, without equilibrium.
//!
//! The laws keep strains: the stress follows from the total strain less what is
//! inelastic and what is free of stress. The state at the start gives the latter,
//! `E0 - EI0 - S0 / D0`. It holds the thermal strain, whatever its reference, and
//! any strain that explains an initial stress. Over the step it only changes by
//! `ALPH (T - TALP)`, so that a reference left out of the material cancels.

use crate::body::{Law, Past};
use crate::material::{Elasticity, Properties, Tensor, check_parameter};
use crate::plastic::Inelastic;
use crate::post::{Temperature, TensorField, bar_section, tensor_names, thermal_strain};
use crate::property_law::{at_temperature, law_follows};
use crate::shape::{stiffness_points, stiffness_rule};
use crate::viscoplast::{self, variable_names};
use gibiane_core::{
    Behaviour, ElemField, Error, ErrorKind, FieldZone, Model, ModelZone, Physics, Points, Result, Space,
};

/// Free strain, relative to the strains it is the difference of, that is only
/// rounding. The thermal strain is then used as it is, which cannot drift.
const ROUNDING: f64 = 1e-12;

const START: &str = "l'etat initial (CHE2)";
const END: &str = "l'etat final (CHE3)";

/// State of each point after a step: stresses, internal and inelastic variables,
/// followed by all that `after` gives. It can start the next step.
pub fn integrate(model: &Model, before: &ElemField, after: &ElemField) -> Result<ElemField> {
    if model.zones.is_empty() {
        return Err(Error::operand("COMP : modele vide"));
    }
    // A zone that no zone of the model reads would be dropped without a word.
    for (field, name) in [(before, START), (after, END)] {
        let foreign = |f: &FieldZone| !model.zones.iter().any(|z| f.support.same_support(&z.support));
        if field.zones.iter().any(foreign) {
            return Err(Error::operand(format!("COMP : {name} porte une zone hors du maillage du modele")));
        }
    }
    let mut out = ElemField::default();
    for zone in &model.zones {
        out = out.union(&Step::new(zone, before, after)?.run()?)?;
    }
    out.subtype = "ETAT FINAL".into();
    Ok(out)
}

/// The components of the state that a law keeps, in the order of [`past`]: those of
/// `VARIABLES_INTERNES`, then the inelastic strains `EIXX`, ...
fn state_names(zone: &ModelZone) -> Result<Vec<String>> {
    let strains = tensor_names(zone)?[0];
    if !(zone.behaviour.is_plastic() || zone.behaviour.is_viscoplastic()) {
        return Ok(Vec::new());
    }
    let mut names = variable_names(zone.behaviour, strains);
    if zone.behaviour != Behaviour::ViscoplasticChaboche {
        names.extend(strains.iter().map(|s| format!("EI{}", &s[2..])));
    }
    Ok(names)
}

/// The state that holds these values of [`state_names`], and its inelastic strain.
fn past(zone: &ModelZone, count: usize, values: &[f64]) -> (Option<Past>, Tensor) {
    let tensor = |from: usize| {
        let mut out = [0.0; 6];
        out[..count].copy_from_slice(&values[from..from + count]);
        out
    };
    if values.is_empty() {
        return (None, [0.0; 6]);
    }
    let (cumulated, strain) = (values[0], tensor(values.len() - count));
    let state = if zone.behaviour.is_plastic() {
        Past::Plastic(Inelastic { strain, cumulated })
    } else {
        let mut state = viscoplast::State { strain, cumulated, ..Default::default() };
        if zone.behaviour == Behaviour::ViscoplasticChaboche {
            (state.isotropic, state.kinematic) = (values[1], tensor(2));
        }
        Past::Viscoplastic(state)
    };
    (Some(state), strain)
}

/// The reverse of [`past`].
fn values(zone: &ModelZone, count: usize, state: &Past) -> Vec<f64> {
    match state {
        Past::Plastic(p) => [&[p.cumulated], &p.strain[..count]].concat(),
        Past::Viscoplastic(v) if zone.behaviour == Behaviour::ViscoplasticChaboche => {
            [&[v.cumulated, v.isotropic], &v.kinematic[..count], &v.strain[..count]].concat()
        }
        Past::Viscoplastic(v) => [&[v.cumulated], &v.strain[..count]].concat(),
        _ => Vec::new(),
    }
}

/// One of the two states, on one zone.
struct Side {
    field: ElemField,
    name: &'static str,
}

impl Side {
    /// The part of `field` on `zone`. A component that the law does not know, that is
    /// given twice or is not finite is refused.
    fn new(zone: &ModelZone, field: &ElemField, name: &'static str) -> Result<Self> {
        let own = |f: &&FieldZone| f.support.same_support(&zone.support);
        let zones: Vec<FieldZone> = field.zones.iter().filter(own).cloned().collect();
        let field = ElemField { zones, subtype: field.subtype.clone() };
        let one = Model { zones: vec![zone.clone()] };
        let mut state = state_names(zone)?;
        state.extend(tensor_names(zone)?.concat().iter().map(|n| (*n).to_owned()));
        state.extend(["T", "TEMP"].map(str::to_owned));
        let mut met: Vec<&str> = Vec::new();
        for f in &field.zones {
            for name_of in f.comps.iter().map(|c| &c.0).chain(f.curves.iter().map(|c| &c.0)) {
                if met.contains(&name_of.as_str()) {
                    return Err(Error::operand(format!("COMP : {name_of} donne deux fois dans {name}")));
                }
                met.push(name_of);
                if !state.contains(name_of) {
                    check_parameter(&one, name_of).map_err(|_| {
                        Error::unsupported(format!("COMP : composante {name_of} de {name} pour cette loi"))
                    })?;
                }
            }
            if let Some(c) = f.comps.iter().find(|c| c.1.iter().any(|v| !v.is_finite())) {
                return Err(Error::value(format!("COMP : composante {} de {name} non finie", c.0)));
            }
        }
        Ok(Self { field, name })
    }

    fn has(&self, name: &str) -> bool {
        self.field.zones.iter().any(|z| z.comp(name).is_some() || z.curve(name).is_some())
    }

    /// Whether an elastic material is given.
    fn has_modulus(&self) -> bool {
        self.has("YOUN") || self.has("YG1")
    }

    fn require<'n>(&self, names: impl IntoIterator<Item = &'n str>) -> Result<()> {
        let missing: Vec<&str> = names.into_iter().filter(|n| !self.has(n)).collect();
        if missing.is_empty() {
            return Ok(());
        }
        Err(Error::operand(format!("COMP : {} ne donne pas {}", self.name, missing.join(" "))))
    }
}

struct Step<'a> {
    zone: &'a ModelZone,
    one: Model,
    before: Side,
    after: Side,
    heated: bool,
}

impl<'a> Step<'a> {
    fn new(zone: &'a ModelZone, before: &ElemField, after: &ElemField) -> Result<Self> {
        let law = zone.behaviour;
        let known = matches!(law, Behaviour::Isotropic | Behaviour::Orthotropic)
            || law.is_plastic()
            || law.is_viscoplastic();
        if !matches!(zone.physics, Physics::Bar | Physics::Elastic) || !known {
            let name = if law == Behaviour::Damage { "ENDOMMAGEMENT" } else { zone.physics.name() };
            let name = if law.is_viscoelastic() { "FLUAGE MAXWELL ou KELVIN" } else { name };
            return Err(Error::unsupported(format!(
                "COMP pour {name} : seulement les barres et massifs elastiques, plastiques, \
                 viscoplastiques ou FLUAGE NORTON"
            )));
        }
        let before = Side::new(zone, before, START)?;
        let after = Side::new(zone, after, END)?;
        let [strains, stresses] = tensor_names(zone)?;
        let state = state_names(zone)?;
        before.require(stresses.iter().chain(strains).copied().chain(state.iter().map(String::as_str)))?;
        after.require(strains.iter().copied())?;
        if law.is_viscoplastic() {
            before.require(["TEMP"])?;
            after.require(["TEMP"])?;
        }
        let one = Model { zones: vec![zone.clone()] };
        let varies = |side: &Side| ["YOUN", "NU", "ALPH"].iter().any(|n| law_follows(&one, &side.field, n));
        let heated = before.has("T") || after.has("T") || varies(&before) || varies(&after);
        if heated {
            before.require(["T"])?;
            after.require(["T"])?;
        }
        Ok(Self { zone, one, before, after, heated })
    }

    /// The material of a side, its tables read at its temperature.
    fn material(&self, side: &Side) -> Result<ElemField> {
        if !self.heated {
            return Ok(side.field.clone());
        }
        at_temperature(&self.one, &side.field, Temperature::Elements(&side.field), false)
    }

    /// `ALPH (T - TALP)` with the expansion of `material`, `None` for a material that
    /// does not expand.
    fn expansion(&self, material: &Side, temperature: &Side) -> Result<Option<ElemField>> {
        let expands = material
            .field
            .zones
            .iter()
            .any(|f| f.comps.iter().any(|c| c.0.starts_with("ALP")) || f.curve("ALPH").is_some());
        if !self.heated || !expands {
            return Ok(None);
        }
        // Between two temperatures a constant coefficient does without a reference.
        if law_follows(&self.one, &material.field, "ALPH") && !(material.has("TALP") || material.has("TREF"))
        {
            return Err(Error::operand("COMP : ALPH variable sans temperature de reference TALP"));
        }
        let heat = Temperature::Elements(&temperature.field);
        thermal_strain(&self.one, &material.field, heat, None).map(Some)
    }

    /// What the state at the start says of the strains free of stress.
    fn start(&self) -> Result<Start<'_>> {
        let zone = self.zone;
        let rule = stiffness_rule(zone);
        let [strains, stresses] = tensor_names(zone)?;
        let field = &self.before.field;
        let read = |names| TensorField::new(field, zone, names)?.ok_or_else(incomplete);
        let (strain, stress) = (read(strains)?, read(stresses)?);
        let loaded = points(zone).any(|(e, g)| stress.at(e, g).iter().any(|s| *s != 0.0));
        if loaded && !self.before.has_modulus() {
            return Err(Error::operand(
                "COMP : des contraintes initiales demandent les caracteristiques du materiau dans CHE2",
            ));
        }
        let material = self.material(&self.before)?;
        let elastic = if loaded {
            let props = Properties::new(&material, zone);
            let law = Elasticity::new(zone, &props, "YOUN", &rule).map_err(as_operand)?;
            let area = bar_section(zone, &props).map_err(as_operand)?;
            let one = |(e, g)| {
                let (hooke, s) = (law.at(e, g)?, stress.at(e, g).map(|s| s / area(e, g)));
                let size = |row: &Tensor| row.iter().zip(&s).map(|(c, s)| (c * s).abs()).sum();
                Ok((hooke.strain(&s), hooke.compliance.each_ref().map(size)))
            };
            points(zone).map(one).collect::<Result<_>>()?
        } else {
            Vec::new()
        };
        Ok(Start { zone, per_elem: rule.len(), strain, elastic })
    }

    /// The thermal strains at the start and at the end.
    fn thermal(&self) -> Result<[Option<ElemField>; 2]> {
        // Without a material at the start, that of the end serves for both.
        let own = if self.before.has_modulus() { &self.before } else { &self.after };
        let ends = [self.expansion(own, &self.before)?, self.expansion(&self.after, &self.after)?];
        if ends[0].is_some() != ends[1].is_some() {
            return Err(Error::operand("COMP : dilatation ALPH donnee dans un seul des deux etats"));
        }
        if ends[0].is_some() {
            let rule = stiffness_rule(self.zone);
            let read = |side: &'_ Side| -> Result<Vec<f64>> {
                let found = Properties::new(&side.field, self.zone).first(&["TALP", "TREF"], &rule)?;
                Ok(points(self.zone).map(|(e, g)| found.as_ref().map_or(0.0, |p| p.at(e, g))).collect())
            };
            if read(own)? != read(&self.after)? {
                return Err(Error::operand(
                    "COMP : temperatures de reference TALP differentes dans les deux etats",
                ));
            }
        }
        Ok(ends)
    }

    fn run(&self) -> Result<ElemField> {
        let zone = self.zone;
        let rule = stiffness_rule(zone);
        let [strain_names, stress_names] = tensor_names(zone)?;
        let count = strain_names.len();
        let state_names = state_names(zone)?;

        let material = self.material(&self.after)?;
        let props = Properties::new(&material, zone);
        let law = Law::new(zone, &props, false).map_err(as_operand)?;
        let area = bar_section(zone, &props).map_err(as_operand)?;

        let old = Properties::new(&self.before.field, zone);
        let state = state_names.iter().map(|n| old.require(n, &rule)).collect::<Result<Vec<_>>>()?;
        let new = Properties::new(&self.after.field, zone);
        let times = old.get("TEMP", &rule)?.zip(new.get("TEMP", &rule)?);
        let last = TensorField::new(&self.after.field, zone, strain_names)?.ok_or_else(incomplete)?;
        let start = self.start()?;
        let ends = self.thermal()?;
        let [then, now] = ends.each_ref().map(|f| expansion(zone, f.as_ref()));
        let (then, now) = (then?, now?);
        let at = |f: &Option<TensorField>, e, g| f.as_ref().map_or([0.0; 6], |f| f.at(e, g));

        let mut out = FieldZone::new(zone.support.clone(), Points::Gauss, rule.len());
        let names = stress_names.iter().map(|n| (*n).to_owned()).chain(state_names);
        out.comps = names.map(|n| (n, Vec::with_capacity(zone.support.len() * rule.len()))).collect();
        for (e, g) in points(zone) {
            let given: Vec<f64> = state.iter().map(|p| p.at(e, g)).collect();
            if let Some(p) = given.first().filter(|p| **p < 0.0) {
                return Err(Error::value(format!("COMP : EPSE = {p:E} negatif dans CHE2")));
            }
            let (old, inelastic) = past(zone, count, &given);
            let lapse = times.as_ref().map_or(0.0, |(a, b)| b.at(e, g) - a.at(e, g));
            if lapse < 0.0 {
                return Err(Error::value("COMP : TEMP final anterieur a TEMP initial"));
            }
            let other = start.unexplained(e, g, &inelastic, &at(&then, e, g));
            let (end, thermal) = (last.at(e, g), at(&now, e, g));
            let strain = std::array::from_fn(|i| end[i] - (thermal[i] + other[i]));
            let answer = law.update(e, g, &strain, old.as_ref(), lapse)?;
            let state = answer.past.as_ref().map_or_else(Vec::new, |p| values(zone, count, p));
            let stresses = answer.stress[..count].iter().map(|s| s * area(e, g));
            out.comps.iter_mut().zip(stresses.chain(state)).for_each(|(c, v)| c.1.push(v));
        }
        if let Some(c) = out.comps.iter().find(|c| c.1.iter().any(|v| !v.is_finite())) {
            return Err(Error::value(format!("COMP : composante {} hors des nombres representables", c.0)));
        }
        let mut rest = self.after.field.clone();
        for f in &mut rest.zones {
            f.comps.retain(|c| out.comps.iter().all(|o| o.0 != c.0));
            f.given.retain(|c| out.comps.iter().all(|o| o.0 != c.0));
        }
        rest.zones.retain(|z| !(z.comps.is_empty() && z.curves.is_empty()));
        ElemField { zones: vec![out], subtype: String::new() }.union(&rest)
    }
}

struct Start<'a> {
    zone: &'a ModelZone,
    per_elem: usize,
    strain: TensorField<'a>,
    /// At each point, the elastic strain of the initial stress and the size of the
    /// terms it is the sum of. Empty without stresses.
    elastic: Vec<(Tensor, Tensor)>,
}

impl Start<'_> {
    /// The strain at the start that neither the stress, nor the flow, nor the heat
    /// explains. Null when it is only rounding.
    fn unexplained(&self, e: usize, g: usize, inelastic: &Tensor, thermal: &Tensor) -> Tensor {
        let strain = self.strain.at(e, g);
        let (elastic, sizes) = self.elastic.get(e * self.per_elem + g).copied().unwrap_or_default();
        let (mut out, mut size) = ([0.0; 6], 0.0f64);
        for i in 0..6 {
            // The thickness of plane stress is free, and its strain often unknown. A
            // bar shows nothing across it.
            let hidden = self.zone.space == Space::PlaneStress && i == 2;
            if hidden || (self.zone.physics == Physics::Bar && i > 0) {
                continue;
            }
            out[i] = strain[i] - inelastic[i] - elastic[i] - thermal[i];
            size = size.max(strain[i].abs() + inelastic[i].abs() + sizes[i] + thermal[i].abs());
        }
        if out.iter().all(|v| v.abs() <= ROUNDING * size) { [0.0; 6] } else { out }
    }
}

fn expansion<'a>(zone: &'a ModelZone, field: Option<&'a ElemField>) -> Result<Option<TensorField<'a>>> {
    match field {
        Some(f) => TensorField::new(f, zone, tensor_names(zone)?[0]),
        None => Ok(None),
    }
}

/// Each element with each of its stiffness points.
fn points(zone: &ModelZone) -> impl Iterator<Item = (usize, usize)> + use<> {
    let count = stiffness_points(zone);
    (0..zone.support.len()).flat_map(move |e| (0..count).map(move |g| (e, g)))
}

/// What a law lacks is an operand that lacks here.
fn as_operand(e: Error) -> Error {
    match e.kind {
        ErrorKind::Model => Error::operand(format!("COMP : {}", e.message)),
        _ => e,
    }
}

fn incomplete() -> Error {
    Error::operand("COMP : deformations ou contraintes incompletes")
}
