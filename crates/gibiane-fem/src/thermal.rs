//! Transient and steady conduction or diffusion (`PASAPAS`): theta scheme in time, Newton's
//! method for radiation and variable parameters, active set on the enthalpy for
//! phase change. The equations of a species that diffuses are those of a linear
//! conduction, under other names.

mod newton;

use crate::algebra::{combination, diagonal, diagonal_matrix, lump, multiply_elements, norm, read};
use crate::body::completed;
use crate::constraint::reactions;
use crate::element::{capacity, conducting, conductivity};
use crate::evolution::{check_imposed, no_multipliers, same_step, separate, with_gaps};
use crate::load::{Outside, convection_load, radiation};
use crate::phase::{Latent, Phase, latent_heat};
use crate::solve::Solver;
use crate::varying::{VaryingZone, split};
use gibiane_core::field::NodeValues;
use gibiane_core::matrix::{MULTIPLIER, MULTIPLIER_DUAL};
use gibiane_core::{
    Constraint, ElemField, Error, ErrorKind, Model, ModelZone, Nature, NodeField, NodeId, NodeStore, Physics,
    Result, Sense, StiffBlock, Stiffness, StiffnessKind,
};
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

const MAX_ITERATIONS: usize = 50;
/// Iterations after which the phase of one node changes at a time (Murty's least
/// index rule), which cannot cycle for a positive definite matrix.
const ONE_BY_ONE: usize = 30;

/// What acts on the domain at some time.
#[derive(Clone, Default)]
pub struct Supply {
    /// Powers, and imposed temperatures under the dual of the multipliers.
    pub power: NodeField,
    /// Outside temperatures of exchange boundaries; `TE` of the material if absent.
    pub convection: Option<NodeField>,
    pub radiation: Option<NodeField>,
}

pub struct Heat {
    model: Model,
    material: ElemField,
    blocked: Stiffness,
    /// Of the zones where it is constant, as the capacity below.
    conductivity: Stiffness,
    /// Zones whose conductivity or density follows the temperature.
    varying: Vec<VaryingZone>,
    /// Absent for a succession of steady states.
    capacity: Option<Stiffness>,
    /// 1 for implicit Euler, 1/2 for Crank-Nicolson.
    theta: f64,
    /// Absolute temperature of the zero of the scale in use.
    zero: f64,
    precision: f64,
    has: [bool; 2],
    /// Latent heats of the nodes that change phase, by node then temperature.
    latent: Vec<Latent>,
    /// Step, mushy nodes and solver of the linear problem.
    solver: Option<(f64, Vec<usize>, Solver)>,
    reference: f64,
    /// Largest power that a free node of each body has had, with a variable parameter.
    strongest: NodeValues,
    /// Size of the constant conductances, which sets the rounding of their flows.
    conductance: f64,
}

#[derive(Clone)]
pub struct HeatState {
    pub time: f64,
    pub temperature: NodeField,
    pub multipliers: NodeField,
    /// Power entering each node, storage aside.
    flow: NodeField,
    /// Liquid fraction of each latent heat.
    liquid: Vec<f64>,
    /// Nodes that the supply loaded, as `Heat::loaded` gives them.
    loaded: BTreeSet<NodeId>,
}

struct Balance {
    left: NodeField,
    /// Size of the powers that it sums.
    size: f64,
    flow: NodeField,
    /// Tangent of radiation.
    radiating: Option<Stiffness>,
    /// Residual that rounding of the stored powers alone may leave.
    storage_rounding: f64,
    /// Size at each node of the powers that it sums.
    scale: NodeValues,
    /// What the stored powers of each node move for one unit in the last place of
    /// the unknowns: those proportional to them, and what a table or a melting
    /// interval adds, which may be steep.
    grain: NodeValues,
    steep: NodeValues,
    /// Nodes that have a load of their own in this step.
    loaded: BTreeSet<NodeId>,
}

impl HeatState {
    pub fn solution(&self) -> NodeField {
        let mut out = self.temperature.clone();
        out.comps.extend(self.multipliers.comps.iter().cloned());
        out
    }
}

pub struct HeatOptions {
    pub theta: f64,
    pub zero: f64,
    pub precision: f64,
}

impl Heat {
    pub fn new(
        nodes: &NodeStore,
        model: &Model,
        material: ElemField,
        blocked: Stiffness,
        options: &HeatOptions,
    ) -> Result<Self> {
        let zones = model.zones.iter().filter(|z| z.physics.is_thermal()).cloned().collect();
        Self::over(nodes, Model { zones }, material, blocked, options, "C")
    }

    /// Diffusion of the species of a model: the state holds their concentrations.
    /// `zero` has no meaning there.
    pub fn diffusion(
        nodes: &NodeStore,
        model: &Model,
        material: ElemField,
        blocked: Stiffness,
        options: &HeatOptions,
    ) -> Result<Self> {
        let zones = model.zones.iter().filter(|z| z.physics.species().is_some()).cloned().collect();
        Self::over(nodes, Model { zones }, material, blocked, options, "CDIF")
    }

    /// `storage` names the parameter that makes a calculation a transient one.
    fn over(
        nodes: &NodeStore,
        model: Model,
        material: ElemField,
        blocked: Stiffness,
        options: &HeatOptions,
        storage: &str,
    ) -> Result<Self> {
        if !(0.5..=1.0).contains(&options.theta) {
            return Err(Error::value(format!("theta = {} hors de [1/2, 1]", options.theta)));
        }
        let stores = material.component_names().iter().any(|n| n == storage);
        let (mut varying, material) = split(&model, &material)?;
        let without = |varies: &dyn Fn(&VaryingZone) -> bool| {
            let constant = |z: &&ModelZone| {
                z.physics != Physics::Conduction || !varying.iter().any(|v| v.is(z) && varies(v))
            };
            Model { zones: model.zones.iter().filter(constant).cloned().collect() }
        };
        let conductivity = conductivity(nodes, &without(&VaryingZone::conducts), &material)?;
        let dense = without(&VaryingZone::has_density);
        let capacity = match stores {
            false => None,
            // Every zone that conducts may have a variable density.
            true if varying.iter().any(VaryingZone::has_density) && conducting(&dense).next().is_none() => {
                Some(Stiffness { kind: StiffnessKind::Capacity, ..Stiffness::default() })
            }
            true => Some(capacity(nodes, &dense, &material)?),
        };
        for zone in &mut varying {
            zone.prepare(nodes, stores)?;
        }
        let has =
            [Physics::Convection, Physics::Radiation].map(|p| model.zones.iter().any(|z| z.physics == p));
        let simple = |c: &Constraint| c.sense == Sense::Equal && c.terms.len() == 1;
        if !varying.is_empty() && !blocked.constraints().all(simple) {
            return Err(Error::unsupported("K ou RHO variable : seul un blocage simple de T est accepte"));
        }
        let latent = latent_heat(nodes, &model, &material, &varying)?;
        let mut heat = Self {
            conductance: norm(&diagonal(&conductivity)?),
            conductivity,
            varying,
            theta: if capacity.is_some() { options.theta } else { 1.0 },
            capacity,
            model,
            material,
            blocked,
            zero: options.zero,
            precision: options.precision,
            has,
            latent: Vec::new(),
            solver: None,
            reference: 0.0,
            strongest: NodeValues::new(),
        };
        heat.set_latent(latent)?;
        Ok(heat)
    }

    /// Latent heat at nodes, in place of that of the material. A node may hold
    /// several isothermal ones at distinct temperatures, but an interval only
    /// alone. The capacity of a model that changes phase is lumped, so that each
    /// node has its own enthalpy. Call before `start`.
    pub fn set_latent(&mut self, mut latent: Vec<Latent>) -> Result<()> {
        let valid = |l: &Latent| {
            l.energy >= 0.0
                && l.energy.is_finite()
                && l.solidus.is_finite()
                && l.liquidus.is_finite()
                && l.solidus <= l.liquidus
        };
        if !latent.iter().all(valid) {
            return Err(Error::value("changement de phase : chaleur latente ou temperatures invalides"));
        }
        latent.retain(|l| l.energy > 0.0);
        latent.sort_by(|a, b| a.node.cmp(&b.node).then(a.solidus.total_cmp(&b.solidus)));
        let apart = |l: &[Latent]| {
            l[0].node != l[1].node || (l[0].isothermal() && l[1].isothermal() && l[0].solidus < l[1].solidus)
        };
        if !latent.windows(2).all(apart) {
            return Err(Error::value(
                "changement de phase : paliers d'un noeud confondus ou avec intervalle",
            ));
        }
        if !latent.is_empty() {
            let Some(c) = &self.capacity else {
                return Err(Error::operand("changement de phase : donner la capacite RHO et C"));
            };
            let changes = |n: NodeId| latent.binary_search_by_key(&n, |l| l.node).is_ok();
            for c in self.blocked.constraints() {
                let on_phase = c.terms.iter().any(|t| t.1 == "T" && changes(t.0));
                if on_phase && (c.sense != Sense::Equal || c.terms.len() != 1) {
                    return Err(Error::unsupported(
                        "changement de phase : seul un blocage simple de T est accepte",
                    ));
                }
            }
            self.capacity = Some(lump(c)?);
            self.varying.iter_mut().try_for_each(VaryingZone::lump)?;
        }
        self.latent = latent;
        self.solver = None;
        Ok(())
    }

    pub fn changes_phase(&self) -> bool {
        !self.latent.is_empty()
    }

    pub fn stores_variable_density(&self) -> bool {
        self.is_transient() && self.varying.iter().any(VaryingZone::has_density)
    }

    /// Liquid fraction of each latent heat, by node then temperature: a node
    /// comes once per transition temperature.
    pub fn liquid_fractions<'a>(&'a self, state: &'a HeatState) -> impl Iterator<Item = (NodeId, f64)> + 'a {
        self.latent.iter().zip(&state.liquid).map(|(l, f)| (l.node, *f))
    }

    /// Latent energy held, zero when all is solid.
    pub fn latent_energy(&self, state: &HeatState) -> f64 {
        self.latent.iter().zip(&state.liquid).map(|(l, f)| l.energy * f).sum()
    }

    pub fn is_transient(&self) -> bool {
        self.capacity.is_some()
    }

    /// Power entering each node at a temperature, and the tangent of radiation.
    fn flow(
        &self,
        nodes: &NodeStore,
        t: &NodeField,
        supply: &Supply,
    ) -> Result<(NodeField, Option<Stiffness>)> {
        let mut out = supply.power.clone();
        out.comps.retain(|c| c.0 != MULTIPLIER_DUAL);
        // The bound of a table is tight: it needs flows that a uniform temperature
        // leaves exactly null.
        let constant = match self.varying.is_empty() {
            true => multiply_elements(&self.conductivity, t)?,
            false => conducted(&self.conductivity, t),
        };
        out = out.add_scaled(&constant, -1.0);
        for zone in &self.varying {
            out = out.add_scaled(&zone.conducted(t), -1.0);
        }
        let given = |name: &Option<NodeField>, physics: Physics| {
            let own = self.model.zones.iter().filter(|z| z.physics == physics).any(|z| {
                let fields = self.material.zones.iter().filter(|f| f.support.same_support(&z.support));
                fields.into_iter().any(|f| f.comp("TE").is_some())
            });
            name.is_some() || own
        };
        // An exchange without outside temperature has its load in the powers.
        if self.has[0] && given(&supply.convection, Physics::Convection) {
            let outside = supply.convection.as_ref().map_or(Outside::Material, Outside::Field);
            let load = convection_load(nodes, &self.model, &self.material, &outside)?;
            out = out.add_scaled(&load, 1.0);
        }
        if !self.has[1] {
            return Ok((out, None));
        }
        let outside = supply.radiation.as_ref().map_or(Outside::Material, Outside::Field);
        let r = radiation(nodes, &self.model, &self.material, t, &outside, self.zero)?;
        Ok((out.add_scaled(&r.power, 1.0), Some(r.tangent)))
    }

    pub fn start(
        &self,
        nodes: &NodeStore,
        time: f64,
        temperature: &NodeField,
        supply: &Supply,
    ) -> Result<HeatState> {
        check_imposed(&self.blocked, &supply.power)?;
        let temperature = completed(temperature, &self.model, &[&self.blocked]);
        // A steady calculation starts from a guess.
        if self.is_transient() {
            self.varying.iter().try_for_each(|z| z.check(&temperature))?;
        }
        let (flow, _) = self.flow(nodes, &temperature, supply)?;
        let fraction = |l: &Latent| {
            l.fraction(read(&temperature, "T", l.node)).ok_or_else(|| {
                Error::value(format!(
                    "changement de phase : temperature initiale egale a {}, fraction liquide indeterminee",
                    l.solidus
                ))
            })
        };
        let liquid = self.latent.iter().map(fraction).collect::<Result<_>>()?;
        let (multipliers, loaded) = (no_multipliers(&self.blocked), self.loaded(supply));
        Ok(HeatState { time, temperature, multipliers, flow, liquid, loaded })
    }

    /// Nodes that receive a power, whatever its size, or that exchange or radiate.
    fn loaded(&self, supply: &Supply) -> BTreeSet<NodeId> {
        let boundary = |z: &&ModelZone| matches!(z.physics, Physics::Convection | Physics::Radiation);
        let zones = self.model.zones.iter().filter(boundary);
        let mut out: BTreeSet<NodeId> = zones.flat_map(|z| z.support.elements().flatten()).copied().collect();
        let powers = supply.power.comp("Q").into_iter().flatten();
        out.extend(powers.filter(|(_, q)| **q != 0.0).map(|(&n, _)| n));
        out
    }

    /// Temperatures that single conditions impose. With a variable parameter,
    /// which takes equalities only, those of a node must agree: the linear
    /// solver checks that for the others.
    fn imposed(&self, supply: &Supply) -> Result<BTreeMap<NodeId, f64>> {
        let mut imposed = BTreeMap::new();
        for c in self.blocked.constraints() {
            if let [(node, "T", coefficient)] = c.terms[..] {
                let value = read(&supply.power, MULTIPLIER_DUAL, c.multiplier);
                let given: f64 = value / coefficient;
                let first = *imposed.entry(node).or_insert(given);
                let apart = (given - first).abs() > 1e-10 * given.abs().max(first.abs());
                if apart && !self.varying.is_empty() {
                    return Err(Error::new(
                        ErrorKind::IncompatibleConstraints,
                        format!(
                            "valeurs imposees contradictoires : {given:E} et {first:E} pour la meme condition"
                        ),
                    ));
                }
            }
        }
        Ok(imposed)
    }

    /// Branch and fraction of each phase node before the iterations of a step.
    fn phases(&self, from: &HeatState, supply: &Supply) -> Result<(Vec<Phase>, Vec<f64>)> {
        let imposed = self.imposed(supply)?;
        let first = |(l, &f): (&Latent, &f64)| match imposed.get(&l.node) {
            // At the transition itself the fraction stays what it was.
            Some(&t) => (Phase::Fixed, l.fraction(t).unwrap_or(f)),
            None if f <= 0.0 => (Phase::Solid, 0.0),
            None if f >= 1.0 => (Phase::Liquid, 1.0),
            None => (Phase::Mushy, f),
        };
        Ok(self.latent.iter().zip(&from.liquid).map(first).unzip())
    }

    /// The user's conditions and, for each mushy node at a single transition
    /// temperature, one that holds it there.
    fn conditions(&self, mushy: &[usize]) -> Stiffness {
        // The node carries its own multiplier: conditions of the user have
        // nodes of their own.
        let pin = |l: &Latent| Constraint {
            sense: Sense::Equal,
            multiplier: l.node,
            terms: vec![(l.node, "T", 1.0)],
        };
        let pins: Vec<Constraint> =
            mushy.iter().map(|&i| &self.latent[i]).filter(|l| l.isothermal()).map(pin).collect();
        let mut out = self.blocked.clone();
        if !pins.is_empty() {
            out.blocks.push(Rc::new(StiffBlock::Constraints(pins)));
            out.kind = StiffnessKind::Conductivity;
        }
        out
    }

    /// A mushy node of an interval stores its latent heat over it.
    fn mushy_storage(&self, dt: f64, mushy: &[usize]) -> Result<Stiffness> {
        let mut stored = NodeField::new(Nature::Diffuse);
        for l in mushy.iter().map(|&i| &self.latent[i]).filter(|l| !l.isothermal()) {
            stored.accumulate("T", l.node, l.energy / (l.liquidus - l.solidus) / dt);
        }
        if stored.comps.is_empty() { Ok(Stiffness::default()) } else { diagonal_matrix(&stored) }
    }

    /// Effective matrix: conduction, storage, exchange and conditions.
    fn effective(
        &self,
        dt: f64,
        radiating: Option<&Stiffness>,
        mushy: &[usize],
        conditions: &Stiffness,
    ) -> Result<Stiffness> {
        let mut terms = vec![(self.theta, &self.conductivity)];
        terms.extend(self.capacity.iter().map(|c| (1.0 / dt, c)));
        terms.extend(radiating.map(|r| (self.theta, r)));
        let mut matrix = combination(&terms);
        matrix.blocks.extend(self.mushy_storage(dt, mushy)?.blocks);
        matrix.blocks.extend(conditions.blocks.iter().cloned());
        Ok(matrix)
    }

    /// What a step leaves at each node, supports aside.
    fn balance(
        &self,
        nodes: &NodeStore,
        from: &HeatState,
        (dt, t, liquid): (f64, &NodeField, &[f64]),
        supply: &Supply,
    ) -> Result<Balance> {
        let (flow, radiating) = self.flow(nodes, t, supply)?;
        let mut left = flow.map(|q| self.theta * q).add_scaled(&from.flow, 1.0 - self.theta);
        let mut size = norm(&left);
        let mut scale = NodeValues::new();
        add_sizes(&left, &mut scale);
        add_sizes(&supply.power, &mut scale);
        // Power that one unit in the last place of the unknowns moves at each node.
        let (mut grain, mut steep) = (NodeValues::new(), NodeValues::new());
        if let Some(c) = &self.capacity {
            let mut stored = multiply_elements(c, &t.add_scaled(&from.temperature, -1.0))?;
            add_magnitudes(c, t, 1.0 / dt, &mut grain);
            for zone in &self.varying {
                stored = stored.add_scaled(&zone.stored(&from.temperature, t), 1.0);
                if let Some((low, rest)) = zone.capacity_parts(&from.temperature, t) {
                    add_magnitudes(&low, t, 1.0 / dt, &mut grain);
                    add_magnitudes(&rest, t, 1.0 / dt, &mut steep);
                }
            }
            let stored = stored.map(|q| q / dt);
            size = size.max(norm(&stored));
            add_sizes(&stored, &mut scale);
            left = left.add_scaled(&stored, -1.0);
        }
        if !self.latent.is_empty() {
            let mut absorbed = NodeField::new(Nature::Discrete);
            for ((l, f), before) in self.latent.iter().zip(liquid).zip(&from.liquid) {
                absorbed.accumulate("Q", l.node, l.energy * (f - before) / dt);
                // A node in transition: its fraction, and the temperature that
                // sets it over an interval.
                if *f > 0.0 && *f < 1.0 {
                    *grain.entry(l.node).or_insert(0.0) += l.energy * f / dt;
                    if !l.isothermal() {
                        let slope = read(t, "T", l.node).abs() / (l.liquidus - l.solidus);
                        *steep.entry(l.node).or_insert(0.0) += l.energy * slope / dt;
                    }
                }
            }
            size = size.max(norm(&absorbed));
            add_sizes(&absorbed, &mut scale);
            left = left.add_scaled(&absorbed, -1.0);
        }
        let both = t.comps.iter().flat_map(|c| &c.1).map(|(n, _)| at(&grain, *n) + at(&steep, *n));
        let storage_rounding = f64::EPSILON * both.map(|v| v * v).sum::<f64>().sqrt();
        let mut loaded = self.loaded(supply);
        if self.theta < 1.0 {
            loaded.extend(&from.loaded);
        }
        Ok(Balance { left, size, flow, radiating, storage_rounding, scale, grain, steep, loaded })
    }

    /// Residual that rounding of the conducted power alone may leave. The
    /// storage has its own bound, in `Balance`.
    fn rounding(&self, t: &NodeField) -> f64 {
        let hottest = t.comps.iter().flat_map(|c| c.1.values()).fold(0.0, |m: f64, v| m.max(v.abs()));
        16.0 * f64::EPSILON * self.conductance * hottest
    }

    /// Moves the nodes to the branch that the temperatures and the fractions
    /// solved for call for: all of them, or the first one. Tells whether none did.
    fn settle(&self, t: &NodeField, phases: &mut [Phase], liquid: &mut [f64], one_by_one: bool) -> bool {
        let mut settled = true;
        for (i, l) in self.latent.iter().enumerate() {
            let mut next = l.branch(phases[i], read(t, "T", l.node), liquid[i]);
            // A node enters its plateaus in turn: melting the lowest solid
            // one, freezing the highest liquid one.
            let kept = |j: usize, full: Phase| {
                self.latent.get(j).is_none_or(|o| o.node != l.node || phases[j] == full)
            };
            if next.0 == Phase::Mushy
                && !match phases[i] {
                    Phase::Solid => i == 0 || kept(i - 1, Phase::Liquid),
                    Phase::Liquid => kept(i + 1, Phase::Solid),
                    _ => true,
                }
            {
                next = (phases[i], liquid[i]);
            }
            if next.0 != phases[i] {
                // `settled` is still true at the first wrong node only.
                if settled || !one_by_one {
                    (phases[i], liquid[i]) = next;
                }
                settled = false;
            }
        }
        settled
    }

    /// State at the time `to`. The multipliers are the mean powers brought by
    /// the imposed temperatures over the step.
    pub fn advance(
        &mut self,
        nodes: &NodeStore,
        from: &HeatState,
        to: f64,
        supply: &Supply,
    ) -> Result<HeatState> {
        check_imposed(&self.blocked, &supply.power)?;
        if !self.varying.is_empty() {
            return self.advance_varying(nodes, from, to, supply);
        }
        let dt = to - from.time;
        let mut t = from.temperature.clone();
        let mut multipliers = from.multipliers.clone();
        let mut residual = f64::INFINITY;
        let (mut phases, mut liquid) = self.phases(from, supply)?;
        let mut settled = true;
        for iteration in 0..=MAX_ITERATIONS + 4 * self.latent.len() {
            let Balance { left, size, flow, radiating, storage_rounding, .. } =
                self.balance(nodes, from, (dt, &t, &liquid), supply)?;
            let supports = reactions(&self.blocked, &multipliers)?;
            residual = norm(&left.add_scaled(&supports, 1.0));
            self.reference = self.reference.max(size).max(norm(&supports));
            let enough = (self.precision * self.reference).max(self.rounding(&t) + storage_rounding);
            if iteration > 0 && settled && residual <= enough {
                liquid.iter_mut().for_each(|f| *f = f.clamp(0.0, 1.0));
                let loaded = self.loaded(supply);
                return Ok(HeatState { time: to, temperature: t, multipliers, flow, liquid, loaded });
            }
            if !residual.is_finite() {
                break;
            }
            let mushy: Vec<usize> = (0..phases.len()).filter(|&i| phases[i] == Phase::Mushy).collect();
            let fits = |s: &(f64, Vec<usize>, Solver)| same_step(s.0, dt) && s.1 == mushy;
            let conditions = self.conditions(&mushy);
            if radiating.is_some() || !self.solver.as_ref().is_some_and(fits) {
                let matrix = self.effective(dt, radiating.as_ref(), &mushy, &conditions)?;
                let previous = self.solver.as_ref().map(|s| &s.2);
                self.solver = Some((dt, mushy.clone(), Solver::new(matrix).starting_from(previous)));
            }
            let mut imposed = supply.power.clone();
            for l in mushy.iter().map(|&i| &self.latent[i]).filter(|l| l.isothermal()) {
                imposed.comp_mut(MULTIPLIER_DUAL).insert(l.node, l.solidus);
            }
            let load = with_gaps(&conditions, &left, &imposed, &t);
            let Some((.., solver)) = &mut self.solver else { break };
            let (change, lambda) = separate(solver.solve(nodes, &load, false)?);
            multipliers = no_multipliers(&self.blocked);
            for (&node, value) in multipliers.comp_mut(MULTIPLIER).iter_mut() {
                *value = read(&lambda, MULTIPLIER, node);
            }
            t = t.add_scaled(&change, 1.0);
            for &i in &mushy {
                let l = &self.latent[i];
                // The reaction that holds the temperature is the latent power not
                // yet counted.
                liquid[i] = if l.isothermal() {
                    liquid[i] + read(&lambda, MULTIPLIER, l.node) * dt / l.energy
                } else {
                    l.linear(read(&t, "T", l.node))
                };
            }
            settled = self.settle(&t, &mut phases, &mut liquid, iteration >= ONE_BY_ONE);
        }
        let what =
            if self.model.zones.iter().any(|z| z.physics.is_thermal()) { "thermique" } else { "diffusion" };
        Err(diverged(what, to, residual))
    }
}

fn at(values: &NodeValues, node: NodeId) -> f64 {
    values.get(&node).copied().unwrap_or(0.0)
}

/// `M t` from the differences of temperature in each element: the terms of a
/// conduction row add up to zero, those of an exchange have one sign.
fn conducted(matrix: &Stiffness, t: &NodeField) -> NodeField {
    let mut out = NodeField::new(Nature::Discrete);
    for block in matrix.elements() {
        let size = block.dofs.len();
        for (elem, k) in block.support.elements().zip(block.data().chunks_exact(size * size)) {
            let u: Vec<f64> = block.dofs.iter().map(|d| read(t, "T", elem[d.0])).collect();
            for (d, row) in block.dofs.iter().zip(k.chunks_exact(size)) {
                let (sum, sizes) = row.iter().fold((0.0, 0.0), |(s, a), k| (s + k, a + k.abs()));
                let exchanged = if f64::abs(sum) > 1e-9 * sizes { sum * u[0] } else { 0.0 };
                let differences = row.iter().zip(&u).map(|(k, u_j)| k * (u_j - u[0])).sum::<f64>();
                out.accumulate("Q", elem[d.0], differences + exchanged);
            }
        }
    }
    out
}

/// Keeps at each node the largest power of a field, multipliers aside.
fn add_sizes(powers: &NodeField, out: &mut NodeValues) {
    for (name, values) in &powers.comps {
        if name == "Q" {
            for (&n, v) in values {
                let size = out.entry(n).or_insert(0.0);
                *size = size.max(v.abs());
            }
        }
    }
}

/// Adds `scale |M| |x|` at each node, for a matrix of temperatures.
fn add_magnitudes(matrix: &Stiffness, x: &NodeField, scale: f64, out: &mut NodeValues) {
    add_products(matrix, x, |v| scale * v.abs(), out);
}

/// Adds at each node the size of the sum, in each element, of `part(M_ij x_j)`.
fn add_products(matrix: &Stiffness, x: &NodeField, part: impl Fn(f64) -> f64, out: &mut NodeValues) {
    for block in matrix.elements() {
        let size = block.dofs.len();
        for (elem, k) in block.support.elements().zip(block.data().chunks_exact(size * size)) {
            let u: Vec<f64> = block.dofs.iter().map(|&(n, name)| read(x, name, elem[n])).collect();
            for (&(n, _), row) in block.dofs.iter().zip(k.chunks_exact(size)) {
                let sum: f64 = row.iter().zip(&u).map(|(k, u)| part(k * u)).sum();
                *out.entry(elem[n]).or_insert(0.0) += sum.abs();
            }
        }
    }
}

fn diverged(what: &str, to: f64, residual: f64) -> Error {
    Error::value(format!("{what} : pas de convergence a t = {to:E}, residu {residual:.1e}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::material::characteristics;
    use gibiane_core::{ElemKind, Space, Zone};

    /// The rounding allowed on the storage is a few units in the last place of
    /// the temperatures: a state that far from the solution is still refused.
    #[test]
    fn storage_rounding_does_not_hide_a_wrong_state() {
        let mut nodes = NodeStore::default();
        let ids: Vec<NodeId> =
            (0..5).map(|i| nodes.add([f64::from(i) * 0.25, 0.0, 0.0], 0.0).unwrap()).collect();
        let support = Rc::new(Zone::new(ElemKind::Seg2, "DEFA", ids.windows(2).flatten().copied().collect()));
        let model = Model { zones: vec![ModelZone::new(support, Physics::Conduction, Space::Line)] };
        let list = [("K", 1.6), ("RHO", 1025.0), ("C", 2000.0)].map(|(n, v)| (n.to_owned(), v));
        let material = characteristics(&model, &list);
        let options = HeatOptions { theta: 1.0, zero: 0.0, precision: 1e-10 };
        let mut heat = Heat::new(&nodes, &model, material, Stiffness::default(), &options).unwrap();
        let dt = 0.001;
        let mut power = NodeField::new(Nature::Discrete);
        for (i, &n) in ids.iter().enumerate() {
            power.accumulate("Q", n, if i == 0 || i == 4 { 12.5 } else { 25.0 });
        }
        let supply = Supply { power, ..Supply::default() };
        let start = NodeField::scalar("T", ids.iter().map(|&n| (n, 280.0)).collect(), Nature::Diffuse);
        let from = heat.start(&nodes, 0.0, &start, &supply).unwrap();
        let next = heat.advance(&nodes, &from, dt, &supply).unwrap();
        let residual = |t: &NodeField| {
            let b = heat.balance(&nodes, &from, (dt, t, &next.liquid), &supply).unwrap();
            let enough = (heat.precision * heat.reference).max(heat.rounding(t) + b.storage_rounding);
            (norm(&b.left), enough)
        };
        let (left, enough) = residual(&next.temperature);
        assert!(left <= enough, "{left:e} > {enough:e}");
        // The bound is a small part of the power brought: the source is 100.
        assert!(enough < 1e-3, "{enough:e}");
        // One node off by 32 units in the last place of 280 K.
        for offset in [32.0 * 5.7e-14, -32.0 * 5.7e-14] {
            let mut wrong = next.temperature.clone();
            *wrong.comp_mut("T").get_mut(&ids[2]).unwrap() += offset;
            let (left, enough) = residual(&wrong);
            assert!(left > 2.0 * enough, "{left:e} <= {enough:e}");
        }
    }

    /// The same for the bound of each node when a parameter follows the
    /// temperature.
    #[test]
    fn local_rounding_does_not_hide_a_wrong_node() {
        let mut nodes = NodeStore::default();
        let ids: Vec<NodeId> =
            (0..5).map(|i| nodes.add([f64::from(i) * 0.25, 0.0, 0.0], 0.0).unwrap()).collect();
        let support = Rc::new(Zone::new(ElemKind::Seg2, "DEFA", ids.windows(2).flatten().copied().collect()));
        let model = Model { zones: vec![ModelZone::new(support, Physics::Conduction, Space::Line)] };
        let list = [("K", 1.6), ("C", 2000.0)].map(|(n, v)| (n.to_owned(), v));
        let mut material = characteristics(&model, &list);
        let (x, y) = (vec![250.0, 310.0], vec![1025.0, 1025.0]);
        let curve =
            gibiane_core::Curve { x_name: "T".into(), y_name: "RHO".into(), x, y, ..Default::default() };
        material.zones[0].curves.push(("RHO".into(), Rc::new(curve)));
        let options = HeatOptions { theta: 1.0, zero: 0.0, precision: 1e-10 };
        let mut heat = Heat::new(&nodes, &model, material, Stiffness::default(), &options).unwrap();
        let dt = 0.001;
        let mut power = NodeField::new(Nature::Discrete);
        for (i, &n) in ids.iter().enumerate() {
            power.accumulate("Q", n, if i == 0 || i == 4 { 12.5 } else { 25.0 });
        }
        let supply = Supply { power, ..Supply::default() };
        let start = NodeField::scalar("T", ids.iter().map(|&n| (n, 280.0)).collect(), Nature::Diffuse);
        let from = heat.start(&nodes, 0.0, &start, &supply).unwrap();
        let next = heat.advance(&nodes, &from, dt, &supply).unwrap();
        let worst = |t: &NodeField| {
            let b = heat.balance(&nodes, &from, (dt, t, &next.liquid), &supply).unwrap();
            let resolved = heat.tolerances(t, &b, &heat.bodies(&BTreeMap::new())).resolved;
            let left = b.left.comp("Q").unwrap();
            left.iter().fold(0.0, |m: f64, (n, r)| m.max(r.abs() / resolved[n]))
        };
        assert!(worst(&next.temperature) <= 1.0);
        for offset in [32.0 * 5.7e-14, -32.0 * 5.7e-14] {
            for n in &ids {
                let mut wrong = next.temperature.clone();
                *wrong.comp_mut("T").get_mut(n).unwrap() += offset;
                assert!(worst(&wrong) > 2.0);
            }
        }
    }

    /// `K` jumps to 2^47 within a few units in the last place of 340 K, where one
    /// unit moves 16 W. Whatever the node on the jump, looked for or imposed, that
    /// excuses no visible part of what is left at itself or at its neighbours.
    #[test]
    fn a_steep_table_excuses_no_imbalance() {
        let mut nodes = NodeStore::default();
        let ids: Vec<NodeId> =
            (0..3).map(|i| nodes.add([f64::from(i) * 0.5, 0.0, 0.0], 0.0).unwrap()).collect();
        let support = Rc::new(Zone::new(ElemKind::Seg2, "DEFA", ids.windows(2).flatten().copied().collect()));
        let model = Model { zones: vec![ModelZone::new(support, Physics::Conduction, Space::Line)] };
        let held = BTreeMap::from([(ids[0], 260.0), (ids[2], 340.0)]);
        for ulps in [4.0, 32.0, 128.0] {
            let mut material = characteristics::<f64>(&model, &[]);
            let y = vec![1.0, 1.0, 2.0, (1_u64 << 47) as f64];
            let x = vec![250.0, 260.0, 340.0 - ulps * 2.0_f64.powi(-44), 340.0];
            let curve =
                gibiane_core::Curve { x_name: "T".into(), y_name: "K".into(), x, y, ..Default::default() };
            material.zones[0].curves.push(("K".into(), Rc::new(curve)));
            let options = HeatOptions { theta: 1.0, zero: 0.0, precision: 1e-10 };
            let heat = Heat::new(&nodes, &model, material, Stiffness::default(), &options).unwrap();
            for middle in [300.0, 340.0] {
                let values = ids.iter().copied().zip([260.0, middle, 340.0]);
                let t = NodeField::scalar("T", values.collect(), Nature::Diffuse);
                let from = heat.start(&nodes, 0.0, &t, &Supply::default()).unwrap();
                let b = heat.balance(&nodes, &from, (1.0, &t, &from.liquid), &Supply::default()).unwrap();
                let left = read(&b.left, "Q", ids[1]).abs();
                let allowed = heat.tolerances(&t, &b, &heat.bodies(&held));
                let (computed, resolved) = (allowed.computed, allowed.resolved);
                assert!(left > 40.0 && computed[&ids[1]] < 1e-6, "{ulps} {middle}: {left}");
                assert!(resolved[&ids[1]] < 1e-4 * left, "{ulps} {middle}: {left}");
            }
        }
    }

    /// A power brought where the temperature is imposed goes to the support: it
    /// changes nothing in what the other nodes may leave.
    #[test]
    fn a_load_on_a_held_node_widens_no_tolerance() {
        let (nodes, heat, ids) = steep_bar();
        let values = ids.iter().copied().zip([260.0, 340.0]);
        let t = NodeField::scalar("T", values.collect(), Nature::Diffuse);
        let allowed = |held: f64| {
            let mut power = NodeField::new(Nature::Discrete);
            power.accumulate("Q", ids[0], held);
            power.accumulate("Q", ids[1], 119.0);
            let supply = Supply { power, ..Supply::default() };
            let from = heat.start(&nodes, 0.0, &t, &supply).unwrap();
            let b = heat.balance(&nodes, &from, (1.0, &t, &from.liquid), &supply).unwrap();
            let allowed = heat.tolerances(&t, &b, &heat.bodies(&BTreeMap::from([(ids[0], 260.0)])));
            let (computed, resolved) = (allowed.computed, allowed.resolved);
            (computed[&ids[1]], resolved[&ids[1]])
        };
        let alone = allowed(0.0);
        assert!(alone.1 < 0.01, "{alone:?}");
        assert_eq!(allowed(1e6), alone);
        assert_eq!(allowed(1e15), alone);
    }

    /// Rounding stops the iterations only when nothing decreases any more and the
    /// step is a few units in the last place: 17 W falling to 5 W is progress.
    #[test]
    fn a_decreasing_residual_or_a_visible_step_is_not_stuck() {
        let (_, heat, ids) = steep_bar();
        let field = |v: f64| NodeField::scalar("T", ids.iter().map(|&n| (n, v)).collect(), Nature::Diffuse);
        let (t, null) = (field(340.0), field(2.0_f64.powi(-44)));
        let bodies = heat.bodies(&BTreeMap::new());
        let stuck = |change: &NodeField, left: (f64, f64)| heat.stuck(&t, change, left, &bodies);
        assert!(stuck(&null, (5.0, 5.0)) && stuck(&null, (5.0, 17.0)));
        for before in [17.0, 5.001, f64::INFINITY] {
            assert!(!stuck(&null, (before, 5.0)), "{before}");
        }
        // Null to the precision asked, but thousands of units in the last place.
        assert!(!stuck(&field(1e-9), (5.0, 5.0)));
    }

    /// One element whose `K` jumps to 2^47 within 4 units in the last place of 340 K.
    fn steep_bar() -> (NodeStore, Heat, Vec<NodeId>) {
        let mut nodes = NodeStore::default();
        let ids: Vec<NodeId> = [0.0, 1.0].iter().map(|&x| nodes.add([x, 0.0, 0.0], 0.0).unwrap()).collect();
        let support = Rc::new(Zone::new(ElemKind::Seg2, "DEFA", ids.clone()));
        let model = Model { zones: vec![ModelZone::new(support, Physics::Conduction, Space::Line)] };
        let mut material = characteristics::<f64>(&model, &[]);
        let y = vec![1.0, 1.0, 2.0, (1_u64 << 47) as f64];
        let x = vec![250.0, 260.0, 340.0 - 4.0 * 2.0_f64.powi(-44), 340.0];
        let curve =
            gibiane_core::Curve { x_name: "T".into(), y_name: "K".into(), x, y, ..Default::default() };
        material.zones[0].curves.push(("K".into(), Rc::new(curve)));
        let options = HeatOptions { theta: 1.0, zero: 0.0, precision: 1e-8 };
        let heat = Heat::new(&nodes, &model, material, Stiffness::default(), &options).unwrap();
        (nodes, heat, ids)
    }
}
