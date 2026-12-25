//! Biot poroelasticity of a saturated solid, in displacement and pore pressure.
//!
//! ```text
//! div(s) + f = 0           s = D e(u) - alpha p I
//! alpha div(u') + p' / M - div(k / mu grad p) = 0
//! ```
//!
//! become `K u - Q p = f` and `Qt u' + S p' + H p = q`. The displacements have the
//! degree of the element, the pressure lives at its corners: quadratic elements are
//! of the Taylor-Hood family.
//!
//! On linear elements both fields have the same degree, which lets the pressure
//! oscillate when the fluid has no time to move. The part of the pressure that its
//! mean over the element does not see is then given a storage of its own (polynomial
//! pressure projection of Bochev and Dohrmann), `alpha^2 / 2G` per unit volume. In
//! one dimension it is `alpha^2` over the oedometric modulus: eliminating the
//! displacements then leaves the consistent storage `alpha^2 / Mo + 1 / M` of the
//! consolidation equation. It vanishes for a uniform pressure, and with the size of
//! the elements.

use crate::algebra::{multiply_elements, read};
use crate::body::completed;
use crate::element::{add_upper, conductivity, mirror, stiffness as rigidity, strain_columns, thickness};
use crate::evolution::{check_imposed, no_multipliers, same_step, separate};
use crate::fluid::checked;
use crate::material::{Hooke, Properties, Property, Tensor, isotropic};
use crate::model_error;
use crate::post::stress;
use crate::shape::{GaussPoint, RulePoint, gauss_points, mass_quadrature, quadrature, stiffness_rule};
use crate::solve::Solver;
use gibiane_core::matrix::{MULTIPLIER, MULTIPLIER_DUAL};
use gibiane_core::mesh::dot;
use gibiane_core::{
    Constraint, ElemField, ElemKind, ElementBlock, Error, Model, ModelZone, Nature, NodeField, NodeStore,
    Physics, Result, Space, StiffBlock, Stiffness, StiffnessKind,
};
use std::borrow::Cow;
use std::rc::Rc;

/// Unknowns of an element: displacements at each node, and `P` at each corner.
pub fn dofs(zone: &ModelZone) -> Vec<(usize, &'static str)> {
    let kind = zone.support.kind;
    let mut out = Vec::new();
    for n in 0..kind.nodes() {
        out.extend(zone.space.translations().iter().map(|&u| (n, u)));
        if kind.corners().contains(&n) {
            out.push((n, "P"));
        }
    }
    out
}

/// The displacements among the unknowns of an element, for any physics.
pub fn displacements<'a>(zone: &ModelZone, u: &'a [f64]) -> Cow<'a, [f64]> {
    if zone.physics != Physics::Porous {
        return Cow::Borrowed(u);
    }
    dofs(zone).iter().zip(u).filter(|(d, _)| d.1 != "P").map(|(_, u)| *u).collect()
}

/// Value of the function of each corner at each node. The linear functions are
/// combinations of the quadratic ones, with these weights.
fn corner_weights(kind: ElemKind) -> Vec<Vec<f64>> {
    let corners = kind.corners();
    let weight = |node: usize, corner: usize| match kind.edges().iter().find(|e| e.len() == 3 && e[1] == node)
    {
        Some(e) if e.contains(&corner) => 0.5,
        _ => f64::from(u8::from(node == corner)),
    };
    corners.iter().map(|&c| (0..kind.nodes()).map(|n| weight(n, c)).collect()).collect()
}

/// Pressure functions and their gradients at a point.
fn pressure(weights: &[Vec<f64>], p: &GaussPoint) -> (Vec<f64>, Vec<[f64; 3]>) {
    let value = |w: &Vec<f64>| w.iter().zip(&p.n).map(|(w, n)| w * n).sum();
    let slope = |w: &Vec<f64>| [0, 1, 2].map(|i| w.iter().zip(&p.grad).map(|(w, g)| w * g[i]).sum());
    (weights.iter().map(value).collect(), weights.iter().map(slope).collect())
}

/// Coefficients of a porous material at the points of a rule.
pub struct Porous<'a> {
    space: Space,
    young: Property<'a>,
    nu: Property<'a>,
    biot: Property<'a>,
    modulus: Property<'a>,
}

type Mobility<'a> = (Option<Property<'a>>, Option<Property<'a>>);

/// `PERM` and the viscosity of the fluid, refused when they are given wrong. The
/// viscosity is `VISC`; `VISQ`, its former name here, is still read.
fn mobility<'a>(zone: &ModelZone, props: &Properties<'a>, rule: &[RulePoint]) -> Result<Mobility<'a>> {
    let permeability = (props.get("PERM", rule)?)
        .map(|p| checked(zone, p, ("PERM", rule), (|v| v >= 0.0, "positif ou nul")))
        .transpose()?;
    if props.has("VISC") && props.has("VISQ") {
        return Err(model_error("POREUX : VISC et VISQ designent la meme viscosite, donner VISC"));
    }
    let name = if props.has("VISQ") { "VISQ" } else { "VISC" };
    let viscosity = (props.get(name, rule)?)
        .map(|p| checked(zone, p, (name, rule), (|v| v > 0.0, "strictement positif")))
        .transpose()?;
    Ok((permeability, viscosity))
}

impl<'a> Porous<'a> {
    pub fn new(zone: &ModelZone, props: &Properties<'a>, rule: &[RulePoint]) -> Result<Self> {
        if zone.space == Space::PlaneStress {
            return Err(Error::unsupported("POREUX en contraintes planes"));
        }
        mobility(zone, props, rule)?;
        let get = |name: &str, valid: fn(f64) -> bool, wanted: &str| {
            checked(zone, props.require(name, rule)?, (name, rule), (valid, wanted))
        };
        Ok(Self {
            space: zone.space,
            young: get("YOUN", |v| v > 0.0, "strictement positif")?,
            nu: props.require("NU", rule)?,
            biot: get("COB", |v| (0.0..=1.0).contains(&v), "dans [0, 1]")?,
            modulus: get("MOB", |v| v > 0.0, "strictement positif")?,
        })
    }

    fn law(&self, e: usize, g: usize) -> Result<Hooke> {
        isotropic(self.space, self.young.at(e, g), self.nu.at(e, g))
    }

    /// Storage given to what the mean of the pressure does not see.
    fn stabilisation(&self, e: usize, g: usize) -> Result<f64> {
        let law = self.law(e, g)?;
        let modulus = if self.space == Space::Line { law.stiffness[0][0] } else { 2.0 * law.stiffness[3][3] };
        Ok(self.biot.at(e, g).powi(2) / modulus)
    }

    /// `D e - alpha p I` for the unknowns `u` of an element.
    pub fn total_stress(
        &self,
        zone: &ModelZone,
        e: usize,
        g: usize,
        p: &GaussPoint,
        u: &[f64],
    ) -> Result<Tensor> {
        let mut out = self.law(e, g)?.stress(&crate::post::strain_at(zone, p, u));
        let corners = pressure(&corner_weights(zone.support.kind), p).0;
        let values = dofs(zone).into_iter().zip(u).filter(|(d, _)| d.1 == "P").map(|(_, p)| p);
        let pore: f64 = corners.iter().zip(values).map(|(n, p)| n * p).sum();
        out[..3].iter_mut().for_each(|s| *s -= self.biot.at(e, g) * pore);
        Ok(out)
    }
}

/// `RIGI`: `[K, -Q; -Qt, -S]`, the response without flow.
pub fn stiffness(nodes: &NodeStore, zone: &ModelZone, props: &Properties) -> Result<Vec<f64>> {
    let kind = zone.support.kind;
    let all = dofs(zone);
    let size = all.len();
    let ranks = |pore: bool| -> Vec<usize> { (0..size).filter(|&i| (all[i].1 == "P") == pore).collect() };
    let (solid, pore) = (ranks(false), ranks(true));
    let weights = corner_weights(kind);
    let (rule, storage) = (stiffness_rule(zone), mass_quadrature(kind));
    let (law, storing) = (Porous::new(zone, props, &rule)?, Porous::new(zone, props, &storage)?);
    let (depth, stored) = (thickness(zone, props, &rule)?, thickness(zone, props, &storage)?);
    let mut out = vec![0.0; zone.support.len() * size * size];
    let mut elastic = vec![0.0; solid.len() * solid.len()];
    for (e, (elem, k)) in zone.support.elements().zip(out.chunks_exact_mut(size * size)).enumerate() {
        elastic.fill(0.0);
        for (g, p) in gauss_points(kind, &rule, nodes, elem, zone.space)?.iter().enumerate() {
            let (columns, weight) = (strain_columns(zone, p), p.weight * depth(e, g));
            add_upper(&mut elastic, &columns, &law.law(e, g)?.stiffness, weight);
            let at = pressure(&weights, p).0;
            for (&i, b) in solid.iter().zip(&columns) {
                let volume = b[0] + b[1] + b[2];
                for (&j, n) in pore.iter().zip(&at) {
                    let v = -weight * law.biot.at(e, g) * volume * n;
                    k[i * size + j] += v;
                    k[j * size + i] += v;
                }
            }
        }
        mirror(&mut elastic, solid.len());
        for (&i, row) in solid.iter().zip(elastic.chunks_exact(solid.len())) {
            solid.iter().zip(row).for_each(|(&j, v)| k[i * size + j] = *v);
        }
        let points = gauss_points(kind, &storage, nodes, elem, zone.space)?;
        let at: Vec<Vec<f64>> = points.iter().map(|p| pressure(&weights, p).0).collect();
        let volume: f64 = points.iter().map(|p| p.weight).sum();
        let mean = |a: usize| points.iter().zip(&at).map(|(p, n)| p.weight * n[a]).sum::<f64>() / volume;
        let means: Vec<f64> = (0..pore.len()).map(mean).collect();
        for (g, (p, n)) in points.iter().zip(&at).enumerate() {
            let weight = p.weight * stored(e, g);
            let compliance = weight / storing.modulus.at(e, g);
            let extra = if kind.is_quadratic() { 0.0 } else { weight * storing.stabilisation(e, g)? };
            for (a, &i) in pore.iter().enumerate() {
                for (b, &j) in pore.iter().enumerate() {
                    let seen = (n[a] - means[a]) * (n[b] - means[b]);
                    k[i * size + j] -= compliance * n[a] * n[b] + extra * seen;
                }
            }
        }
    }
    Ok(out)
}

/// `COND`: `H = int(k / mu grad N' grad N)` on the pressures alone.
pub fn permeability(nodes: &NodeStore, model: &Model, material: &ElemField) -> Result<Stiffness> {
    let mut out = Stiffness { blocks: Vec::new(), kind: StiffnessKind::Conductivity };
    for zone in &model.zones {
        if zone.physics != Physics::Porous {
            return Err(model_error("COND : un modele POREUX ne se melange pas a un autre"));
        }
        let props = Properties::new(material, zone);
        let kind = zone.support.kind;
        let weights = corner_weights(kind);
        let rule = quadrature(kind);
        let depth = thickness(zone, &props, &rule)?;
        let (permeability, viscosity) = mobility(zone, &props, &rule)?;
        let permeability = permeability.ok_or_else(|| model_error("parametre PERM absent du materiau"))?;
        let n = weights.len();
        let mut data = vec![0.0; zone.support.len() * n * n];
        for (e, (elem, h)) in zone.support.elements().zip(data.chunks_exact_mut(n * n)).enumerate() {
            for (g, p) in gauss_points(kind, &rule, nodes, elem, zone.space)?.iter().enumerate() {
                let slopes = pressure(&weights, p).1;
                let mobility = permeability.at(e, g) / viscosity.as_ref().map_or(1.0, |v| v.at(e, g));
                for (a, ga) in slopes.iter().enumerate() {
                    for (b, gb) in slopes.iter().enumerate() {
                        h[a * n + b] += p.weight * depth(e, g) * mobility * dot(*ga, *gb);
                    }
                }
            }
        }
        let corners = kind.corners().iter().map(|&c| (c, "P")).collect();
        let block = ElementBlock::computed(zone.support.clone(), corners, data);
        out.blocks.push(Rc::new(StiffBlock::Elements(block)));
    }
    Ok(out)
}

/// Consolidation of a linear structure that holds porous zones, by the theta
/// scheme. Each step solves the balance of forces at its end and the balance of the
/// fluid over it:
///
/// ```text
/// K u1 - Q p1 = f1
/// -Qt u1 - (S + theta dt H) p1 = -Qt u0 - S p0 + (1 - theta) dt H p0 - dt q
/// ```
///
/// The storage is not lumped: in 1D, steps below `h^2 / (6 theta cv)` make the
/// pressure overshoot next to a drained face that jumps.
pub struct Consolidation {
    model: Model,
    material: ElemField,
    blocked: Stiffness,
    /// `[K, -Q; -Qt, -S]`
    rigidity: Stiffness,
    permeability: Stiffness,
    theta: f64,
    solver: Option<(f64, Solver)>,
}

#[derive(Clone)]
pub struct PorousState {
    pub time: f64,
    /// Displacements and pressures.
    pub fields: NodeField,
    /// Those of the pressures are flow rates that leave through the conditions.
    pub multipliers: NodeField,
    /// Flow rates given at that time.
    supply: NodeField,
}

impl PorousState {
    pub fn solution(&self) -> NodeField {
        let mut out = self.fields.clone();
        out.comps.extend(self.multipliers.comps.iter().cloned());
        out
    }
}

fn on_pressure(c: &Constraint) -> bool {
    c.terms.iter().any(|t| t.1 == "P")
}

impl Consolidation {
    pub fn new(
        nodes: &NodeStore,
        model: &Model,
        material: ElemField,
        blocked: Stiffness,
        theta: f64,
    ) -> Result<Self> {
        if !(0.5..=1.0).contains(&theta) {
            return Err(Error::value(format!("theta = {theta} hors de [1/2, 1]")));
        }
        let other = |z: &&ModelZone| {
            z.behaviour.is_plastic()
                || z.behaviour.is_viscoplastic()
                || z.physics.is_scalar()
                || (z.physics.has_pressure() && z.physics != Physics::Porous)
        };
        if let Some(z) = model.zones.iter().find(other) {
            let what = match z.behaviour {
                b if b.is_plastic() => "PLASTIQUE",
                b if b.is_viscoplastic() => "VISCOPLASTIQUE",
                _ => z.physics.name(),
            };
            return Err(Error::unsupported(format!("PASAPAS : modele POREUX avec {what}")));
        }
        if blocked.is_unilateral() {
            return Err(Error::unsupported("BLOQ MAXI ou MINI avec un modele POREUX"));
        }
        if blocked.constraints().any(|c| on_pressure(c) && c.terms.iter().any(|t| t.1 != "P")) {
            return Err(Error::unsupported("relation entre P et un deplacement"));
        }
        let porous =
            Model { zones: model.zones.iter().filter(|z| z.physics == Physics::Porous).cloned().collect() };
        Ok(Self {
            rigidity: rigidity(nodes, model, &material)?,
            permeability: conductivity(nodes, &porous, &material)?,
            model: model.clone(),
            material,
            blocked,
            theta,
            solver: None,
        })
    }

    /// Forces and imposed values, then flow rates that enter at nodes (`FP`).
    fn split(&self, load: &NodeField) -> Result<(NodeField, NodeField)> {
        check_imposed(&self.blocked, load)?;
        let (mut forces, mut supply) = (load.clone(), load.clone());
        forces.comps.retain(|c| c.0 != "FP");
        supply.comps.retain(|c| c.0 == "FP");
        Ok((forces, supply))
    }

    /// State at the first time. Given fields are kept. Otherwise it is the answer to
    /// the loads of a fluid that had no time to flow: without its conditions on the
    /// pressure, which only act by letting it do so.
    pub fn start(
        &self,
        nodes: &NodeStore,
        time: f64,
        given: Option<&NodeField>,
        load: &NodeField,
    ) -> Result<PorousState> {
        let (mut forces, supply) = self.split(load)?;
        let mut multipliers = no_multipliers(&self.blocked);
        if let Some(given) = given {
            let fields = completed(given, &self.model, &[&self.blocked]);
            return Ok(PorousState { time, fields, multipliers, supply });
        }
        let kept: Vec<Constraint> = self.blocked.constraints().filter(|c| !on_pressure(c)).cloned().collect();
        if let Some(values) = forces.comps.iter_mut().find(|c| c.0 == MULTIPLIER_DUAL) {
            values.1.retain(|n, _| kept.iter().any(|c| c.multiplier == *n));
        }
        let mut matrix = self.rigidity.clone();
        matrix.blocks.push(Rc::new(StiffBlock::Constraints(kept)));
        let (fields, found) = separate(Solver::new(matrix).solve(nodes, &forces, false)?);
        for (n, v) in multipliers.comp_mut(MULTIPLIER) {
            *v = read(&found, MULTIPLIER, *n);
        }
        Ok(PorousState { time, fields, multipliers, supply })
    }

    pub fn advance(
        &mut self,
        nodes: &NodeStore,
        from: &PorousState,
        to: f64,
        load: &NodeField,
    ) -> Result<PorousState> {
        let (mut rhs, supply) = self.split(load)?;
        rhs.nature = Nature::Discrete;
        let (dt, theta) = (to - from.time, self.theta);
        let pores = |f: NodeField, factor: f64, rhs: &mut NodeField| {
            for (&n, v) in f.comp("FP").into_iter().flatten() {
                rhs.accumulate("FP", n, factor * v);
            }
        };
        pores(multiply_elements(&self.rigidity, &from.fields)?, 1.0, &mut rhs);
        pores(multiply_elements(&self.permeability, &from.fields)?, (1.0 - theta) * dt, &mut rhs);
        pores(from.supply.clone(), -(1.0 - theta) * dt, &mut rhs);
        pores(supply.clone(), -theta * dt, &mut rhs);
        if !self.solver.as_ref().is_some_and(|s| same_step(s.0, dt)) {
            let mut matrix = self.rigidity.clone();
            matrix.blocks.extend(self.permeability.scaled(-theta * dt).blocks);
            matrix.blocks.extend(self.blocked.blocks.iter().cloned());
            self.solver = Some((dt, Solver::new(matrix)));
        }
        let Some((_, solver)) = &mut self.solver else { return Err(Error::operand("RIGIDITE vide")) };
        let (fields, mut multipliers) = separate(solver.solve(nodes, &rhs, false)?);
        for c in self.blocked.constraints().filter(|c| on_pressure(c)) {
            if let Some(v) = multipliers.comp_mut(MULTIPLIER).get_mut(&c.multiplier) {
                *v /= -dt;
            }
        }
        Ok(PorousState { time: to, fields, multipliers, supply })
    }

    pub fn blocked(&self) -> &Stiffness {
        &self.blocked
    }

    /// Total stresses.
    pub fn stress(&self, nodes: &NodeStore, state: &PorousState) -> Result<ElemField> {
        stress(nodes, &self.model, &self.material, &state.fields)
    }
}
