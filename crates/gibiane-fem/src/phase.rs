//! Phase change by the enthalpy balance. A node holds, besides its sensible heat,
//! the latent energy `energy * f` of its liquid fraction `f`: 0 below the
//! transition, 1 above it, and free in between at a single temperature
//! (`solidus == liquidus`) or linear in the temperature over an interval.
//!
//! A node shared by zones of different transition temperatures holds one such
//! plateau per temperature, all at the same nodal temperature `T`, so their
//! enthalpies add up: `C T + sum L_k f_k`. At most one plateau of a node is
//! mushy at a time, and those below it are full, those above it empty.

use crate::algebra::{diagonal, lump};
use crate::element::capacity;
use crate::material::Properties;
use crate::model_error;
use crate::shape::stiffness_rule;
use crate::varying::VaryingZone;
use gibiane_core::{Behaviour, ElemField, Error, Model, ModelZone, NodeId, NodeStore, Result};
use std::collections::BTreeMap;

/// Relative rounding allowed on a temperature or a fraction at a phase boundary.
const ROUNDING: f64 = 1e-10;

/// One latent heat lumped at one node.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Latent {
    pub node: NodeId,
    pub solidus: f64,
    pub liquidus: f64,
    /// Energy absorbed from solid to liquid.
    pub energy: f64,
}

/// Which branch of the enthalpy a node is on during the solution of a step.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Phase {
    Solid,
    Mushy,
    Liquid,
    /// The temperature is imposed: the fraction follows from it.
    Fixed,
}

impl Latent {
    pub(crate) fn isothermal(&self) -> bool {
        self.solidus == self.liquidus
    }

    /// Fraction that a temperature determines; none at a single transition
    /// temperature, where any value from 0 to 1 is possible.
    pub(crate) fn fraction(&self, t: f64) -> Option<f64> {
        if t < self.solidus {
            Some(0.0)
        } else if t > self.liquidus {
            Some(1.0)
        } else if self.isothermal() {
            None
        } else {
            Some(self.linear(t))
        }
    }

    /// The fraction of the interval, continued outside of it.
    pub(crate) fn linear(&self, t: f64) -> f64 {
        (t - self.solidus) / (self.liquidus - self.solidus)
    }

    /// The branch that a solution calls for, and the fraction on it. `fraction`
    /// is the one solved for when the node is mushy.
    pub(crate) fn branch(&self, phase: Phase, t: f64, fraction: f64) -> (Phase, f64) {
        let margin = ROUNDING * self.solidus.abs().max(self.liquidus.abs()).max(1.0);
        let mushy = || (Phase::Mushy, if self.isothermal() { fraction } else { self.linear(t) });
        match phase {
            Phase::Solid if t > self.solidus + margin => mushy(),
            Phase::Liquid if t < self.liquidus - margin => mushy(),
            Phase::Mushy if fraction < -ROUNDING => (Phase::Solid, 0.0),
            Phase::Mushy if fraction > 1.0 + ROUNDING => (Phase::Liquid, 1.0),
            _ => (phase, fraction),
        }
    }
}

/// Latent heat of the `PHASE` zones: `rho QLAT` integrated and lumped like the
/// capacity, `TPHA` the transition temperature. One entry per node and `TPHA`;
/// zones with the same `TPHA` add up. A variable density is that at `TPHA`, where
/// the latent heat is absorbed.
pub(crate) fn latent_heat(
    nodes: &NodeStore,
    model: &Model,
    material: &ElemField,
    varying: &[VaryingZone],
) -> Result<Vec<Latent>> {
    // Keyed by the node and the bits of `TPHA`.
    let mut found: BTreeMap<(NodeId, u64), f64> = BTreeMap::new();
    for zone in model.zones.iter().filter(|z| z.behaviour == Behaviour::PhaseChange) {
        let dense = varying.iter().find(|v| v.is(zone) && v.has_density());
        let at_transition = match dense {
            Some(v) => Some(v.at_transition(transition(material, zone)?)),
            None => None,
        };
        let (temperature, weighted) = zone_values(at_transition.as_ref().unwrap_or(material), zone)?;
        // `-0` and `0` are one temperature.
        let key = (temperature + 0.0).to_bits();
        let domain = Model { zones: vec![zone.clone()] };
        let lumped = lump(&capacity(nodes, &domain, &weighted)?)?;
        for (&node, &energy) in diagonal(&lumped)?.comp("T").into_iter().flatten() {
            if let Some(v) = dense.filter(|_| energy > 0.0) {
                v.check_transition(temperature)?;
            }
            *found.entry((node, key)).or_insert(0.0) += energy;
        }
    }
    Ok(found
        .into_iter()
        .map(|((node, t), energy)| {
            let t = f64::from_bits(t);
            Latent { node, solidus: t, liquidus: t, energy }
        })
        .collect())
}

/// `TPHA` of a zone.
fn transition(material: &ElemField, zone: &ModelZone) -> Result<f64> {
    let own = material.zones.iter().filter(|f| f.support.same_support(&zone.support));
    let temperatures: Vec<f64> = own.filter_map(|f| f.comp("TPHA")).flatten().copied().collect();
    let Some(&temperature) = temperatures.first() else {
        return Err(model_error("changement de phase : TPHA absent du materiau"));
    };
    if !temperature.is_finite() || temperatures.iter().any(|t| *t != temperature) {
        return Err(Error::unsupported("changement de phase : TPHA doit etre une constante finie par zone"));
    }
    Ok(temperature)
}

/// `TPHA` of a zone, and its material in which `QLAT` stands for `C`.
fn zone_values(material: &ElemField, zone: &ModelZone) -> Result<(f64, ElemField)> {
    let rule = stiffness_rule(zone);
    let props = Properties::new(material, zone);
    for name in ["RHO", "C"] {
        let values = props.require(name, &rule)?;
        let positive = (0..zone.support.len())
            .all(|e| (0..rule.len()).all(|g| values.at(e, g) > 0.0 && values.at(e, g).is_finite()));
        if !positive {
            return Err(Error::value(format!("changement de phase : {name} doit etre positif")));
        }
    }
    let mut weighted = material.clone();
    weighted.zones.retain(|f| f.support.same_support(&zone.support));
    let mut latent = false;
    for field in &mut weighted.zones {
        field.comps.retain(|c| c.0 != "C");
        for (name, values) in &mut field.comps {
            if name == "QLAT" {
                if !values.iter().all(|v| *v >= 0.0 && v.is_finite()) {
                    return Err(Error::value("changement de phase : QLAT doit etre positif ou nul"));
                }
                "C".clone_into(name);
                latent = true;
            }
        }
    }
    let temperature = transition(material, zone)?;
    if !latent {
        return Err(model_error("changement de phase : QLAT absent du materiau"));
    }
    Ok((temperature, weighted))
}
