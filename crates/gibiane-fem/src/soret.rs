//! `SORET`: matrix of the flux `J = -D K grad(H) C` that a potential `H` drives
//! through a conductor or a species, proportional to the unknown `C`.
//!
//! With `dC/dt + div J = s` and the test function `N_a`, the flux gives
//! `- int grad(N_a) . J`, so that beside the matrix of `COND`,
//! `int grad(N_a) . D grad(N_b)`, stands
//!
//! ```text
//! K_ab = int (grad N_a . D grad H) K N_b dV
//! ```
//!
//! with the same sign. It is not symmetric, and each of its columns sums to zero:
//! what leaves a node enters the others. The rule of integration is that of
//! `COND`. Nothing is added against the oscillations of advection.

use crate::element::{block, thickness};
use crate::material::{Conduction, Properties, Property};
use crate::model_error;
use crate::oscillator::{Scaled, ldexp};
use crate::post::element_values;
use crate::shape::{RulePoint, gauss_points, stiffness_rule};
use gibiane_core::mesh::dot;
use gibiane_core::{
    Behaviour, ElemField, Error, Model, ModelZone, NodeField, NodeStore, Physics, Result, Stiffness,
    StiffnessKind,
};

/// `factor` holds `K`, a field of one component whatever its name, and
/// `potential` is `H`: its first component.
pub fn soret(
    nodes: &NodeStore,
    model: &Model,
    material: &ElemField,
    factor: &ElemField,
    potential: &NodeField,
) -> Result<Stiffness> {
    let (name, _) =
        potential.comps.first().ok_or_else(|| Error::operand("SORET : CHPOINT du potentiel vide"))?;
    if model.zones.is_empty() {
        return Err(model_error("SORET : modele vide"));
    }
    let mut out = Stiffness { blocks: Vec::new(), kind: StiffnessKind::Conductivity };
    for zone in &model.zones {
        check_zone(zone)?;
        let data = matrices(nodes, zone, &Properties::new(material, zone), factor, (name, potential))?;
        out.blocks.push(block(zone, data));
    }
    Ok(out)
}

fn check_zone(zone: &ModelZone) -> Result<()> {
    if !matches!(zone.physics, Physics::Conduction | Physics::Diffusion(_)) {
        return Err(model_error(format!(
            "SORET attend un modele THERMIQUE CONDUCTION ou DIFFUSION FICK, pas {}",
            zone.physics.name()
        )));
    }
    if zone.behaviour == Behaviour::PhaseChange {
        return Err(Error::unsupported("SORET d'un modele THERMIQUE PHASE"));
    }
    Ok(())
}

/// The multiplier over a zone.
fn multiplier<'a>(factor: &'a ElemField, zone: &'a ModelZone, rule: &[RulePoint]) -> Result<Property<'a>> {
    let own = factor.zones.iter().filter(|z| z.support.same_support(&zone.support));
    let names: Vec<&str> = own.flat_map(|z| &z.comps).map(|c| c.0.as_str()).collect();
    match names.as_slice() {
        [name] => Properties::new(factor, zone).require(name, rule),
        [] => Err(model_error(format!(
            "SORET : le multiplicateur K n'est pas donne sur les elements {}",
            zone.support.kind.name()
        ))),
        _ => Err(Error::operand(format!(
            "SORET : le multiplicateur K doit avoir une seule composante, pas {}",
            names.join(", ")
        ))),
    }
}

fn matrices(
    nodes: &NodeStore,
    zone: &ModelZone,
    material: &Properties,
    factor: &ElemField,
    (name, potential): (&str, &NodeField),
) -> Result<Vec<f64>> {
    let kind = zone.support.kind;
    let rule = stiffness_rule(zone);
    let conduction = Conduction::new(zone, material, &rule)?;
    let depth = thickness(zone, material, &rule)?;
    let multiplier = multiplier(factor, zone, &rule)?;
    let given: Vec<(usize, &str)> = (0..kind.nodes()).map(|n| (n, name)).collect();
    let size = kind.nodes();
    let mut out = vec![0.0; zone.support.len() * size * size];
    for (e, (elem, matrix)) in zone.support.elements().zip(out.chunks_exact_mut(size * size)).enumerate() {
        let h = element_values(&given, elem, potential)?;
        if let Some(v) = h.iter().find(|v| !v.is_finite()) {
            return Err(Error::value(format!("SORET : potentiel {name} = {v:E} non fini")));
        }
        let (rise, rise_e) = rises(&h);
        for (g, p) in gauss_points(kind, &rule, nodes, elem, zone.space)?.iter().enumerate() {
            let k = multiplier.at(e, g);
            if !k.is_finite() {
                return Err(Error::value(format!("SORET : multiplicateur K = {k:E} non fini")));
            }
            let mut slope = [0.0; 3];
            for (grad, v) in p.grad.iter().zip(&rise) {
                slope.iter_mut().zip(grad).for_each(|(s, g)| *s += v * g);
            }
            // The powers of two of `H`, `D`, `K` and the section are set aside and
            // put back last, so that only the term itself can leave the reals.
            let tensor = conduction.at(e, g)?;
            let top = tensor.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
            let d_e = Scaled::new(top, 0).e;
            // `D` is symmetric.
            let driven = tensor.map(|row| dot(row.map(|v| ldexp(v, -d_e)), slope));
            let (k, section) = (Scaled::new(k, 0), Scaled::new(depth(e, g), 0));
            let weight = k.m * p.weight * section.m;
            let power = rise_e + d_e + k.e + section.e;
            for (row, grad) in matrix.chunks_exact_mut(size).zip(&p.grad) {
                let entering = weight * dot(*grad, driven);
                row.iter_mut().zip(&p.n).for_each(|(v, n)| *v += ldexp(entering * n, power));
            }
        }
        if matrix.iter().any(|v| !v.is_finite()) {
            return Err(Error::value("SORET : un terme de la matrice depasse le plus grand reel"));
        }
    }
    Ok(out)
}

/// The finite potentials of an element, counted from the middle of their range
/// and divided by `2^e`, with `e`. The gradients of the shape functions only sum
/// to zero but for rounding, that a large uniform potential would amplify: it
/// gives exact zeros here. Counted from the middle, no difference overflows.
fn rises(h: &[f64]) -> (Vec<f64>, i32) {
    let (low, high) = h.iter().fold((h[0], h[0]), |(a, b), &v| (a.min(v), b.max(v)));
    // Half of the smallest numbers is not one.
    let middle = if low == high { low } else { 0.5 * low + 0.5 * high };
    let rise: Vec<f64> = h.iter().map(|v| v - middle).collect();
    let e = Scaled::new(rise.iter().fold(0.0, |m, v| m.max(v.abs())), 0).e;
    (rise.iter().map(|&v| ldexp(v, -e)).collect(), e)
}
