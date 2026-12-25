//! Newton's method for a step whose parameters follow the temperature.
//!
//! The nodes whose temperature is held, by a condition or by a transition, take
//! it at once. The unknowns are then the liquid fractions of the latter and the
//! temperatures of the others. They follow Newton's direction, shortened until
//! what is left decreases; what is left under a condition is its reaction.
//!
//! With the integral of `K` at the nodes, the tangent of a zone is its matrix for
//! `K = 1` times the diagonal of the nodal conductivities, which is not symmetric.
//! The unknown is therefore the change of temperature times a conductivity of the
//! node: the tangent is then symmetric, but where zones with different tables meet
//! and for the storage. A few iterations of GMRES on the symmetric part, which the
//! direct solver factorises, do the rest.

use super::{
    Balance, Heat, HeatState, MULTIPLIER, ONE_BY_ONE, Supply, add_magnitudes, add_products, at, diverged,
};
use crate::algebra::{conditions_of, diagonal, multiply_elements, norm, read};
use crate::evolution::no_multipliers;
use crate::phase::Phase;
use crate::solve::Solver;
use gibiane_core::field::NodeValues;
use gibiane_core::{
    ElementBlock, Error, Nature, NodeField, NodeId, NodeStore, Result, StiffBlock, Stiffness, StiffnessKind,
};
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

const MAX_ITERATIONS: usize = 100;
/// Changes of branches, more for more fronts.
const MAX_ROUNDS: usize = 50;
/// Shortest part of a direction.
const SHORTEST: f64 = 1e-3;
/// Precision of a direction, and size of the space it is looked for in.
const DIRECTION: f64 = 1e-8;
const MAX_DIRECTIONS: usize = 60;
/// Largest part of the powers of a node that the last place of the temperatures
/// may leave unbalanced there by conduction or steep storage.
const UNRESOLVED: f64 = 1e-5;
/// Or, for a node without a load of its own, largest part of the powers of its
/// body: far from the loads, a flow fades below any rounding.
const NEGLIGIBLE: f64 = 1e-7;
/// Units in the last place that a temperature may still have to move.
const SETTLED: f64 = 4.0;

/// Where the iterations of a step are.
#[derive(Clone)]
struct Guess {
    t: NodeField,
    phases: Vec<Phase>,
    liquid: Vec<f64>,
}

/// What may be left at each node.
pub(super) struct Tolerances {
    /// For the precision asked.
    pub(super) computed: NodeValues,
    /// With what the last place of the unknowns moves.
    pub(super) resolved: NodeValues,
    /// Largest powers of a free node of each body, in this step and before.
    strongest: NodeValues,
}

/// A symmetric matrix, and what multiplies its columns at each node.
type Term = (Stiffness, NodeValues);

/// `matrix_ij f(scale_i, scale_j)`.
fn scaled((matrix, scale): &Term, f: impl Fn(f64, f64) -> f64) -> Stiffness {
    let mut out = Stiffness { blocks: Vec::new(), kind: matrix.kind };
    for b in matrix.elements() {
        let size = b.dofs.len();
        let mut data = b.data().into_owned();
        for (elem, k) in b.support.elements().zip(data.chunks_exact_mut(size * size)) {
            let s: Vec<f64> = b.dofs.iter().map(|d| scale[&elem[d.0]]).collect();
            for (row, si) in k.chunks_exact_mut(size).zip(&s) {
                row.iter_mut().zip(&s).for_each(|(v, sj)| *v *= f(*si, *sj));
            }
        }
        let scaled = ElementBlock::computed(b.support.clone(), b.dofs.clone(), data);
        out.blocks.push(Rc::new(StiffBlock::Elements(scaled)));
    }
    out
}

fn product(a: &NodeField, b: &NodeField) -> f64 {
    let values = a.comps.iter().flat_map(|c| c.1.values());
    values.zip(b.comps.iter().flat_map(|c| c.1.values())).map(|(x, y)| x * y).sum()
}

/// Solves `apply(x) = b` by GMRES. Stops at the end of its space: a poor
/// direction is still one.
fn gmres(b: &NodeField, mut apply: impl FnMut(&NodeField) -> Result<NodeField>) -> Result<NodeField> {
    let size = norm(b);
    if size == 0.0 || !size.is_finite() {
        return Ok(b.clone());
    }
    let mut basis = vec![b.map(|v| v / size)];
    // Columns of the triangle, rotations, and right-hand side.
    let (mut columns, mut rotations, mut rhs) = (Vec::<Vec<f64>>::new(), Vec::new(), vec![size]);
    while columns.len() < MAX_DIRECTIONS && rhs[columns.len()].abs() > DIRECTION * size {
        let mut next = apply(&basis[columns.len()])?;
        let mut column = vec![0.0; basis.len()];
        // Twice, against rounding.
        for _ in 0..2 {
            for (h, v) in column.iter_mut().zip(&basis) {
                let part = product(&next, v);
                next = next.add_scaled(v, -part);
                *h += part;
            }
        }
        let length = norm(&next);
        for (i, &(c, s)) in rotations.iter().enumerate() {
            let (a, b): (f64, f64) = (column[i], column[i + 1]);
            (column[i], column[i + 1]) = (c * a + s * b, c * b - s * a);
        }
        let last = column.len() - 1;
        let radius = column[last].hypot(length);
        if radius == 0.0 || !radius.is_finite() {
            break;
        }
        let (c, s) = (column[last] / radius, length / radius);
        column[last] = radius;
        rotations.push((c, s));
        rhs.push(-s * rhs[last]);
        rhs[last] *= c;
        columns.push(column);
        if length <= f64::EPSILON * radius {
            break;
        }
        basis.push(next.map(|v| v / length));
    }
    let mut weights = rhs[..columns.len()].to_vec();
    for i in (0..weights.len()).rev() {
        let known: f64 = (i + 1..weights.len()).map(|j| columns[j][i] * weights[j]).sum();
        weights[i] = (weights[i] - known) / columns[i][i];
    }
    let zero = b.map(|_| 0.0);
    Ok(weights.iter().zip(&basis).fold(zero, |x, (w, v)| x.add_scaled(v, *w)))
}

impl Heat {
    pub(super) fn advance_varying(
        &mut self,
        nodes: &NodeStore,
        from: &HeatState,
        to: f64,
        supply: &Supply,
    ) -> Result<HeatState> {
        let imposed = self.imposed(supply)?;
        let (phases, liquid) = self.phases(from, supply)?;
        let mut now = Guess { t: from.temperature.clone(), phases, liquid };
        now.t.comp_mut("T").extend(&imposed);
        for round in 0..=MAX_ROUNDS + 4 * self.latent.len() {
            let (balance, strongest) = self.solve_branches(nodes, from, to, &mut now, supply)?;
            // Only an exact solution tells which branches are wrong.
            if self.settle(&now.t, &mut now.phases, &mut now.liquid, round >= ONE_BY_ONE) {
                self.varying.iter().try_for_each(|z| z.check(&now.t))?;
                self.strongest = strongest;
                let multipliers = self.supported(&balance.left);
                now.liquid.iter_mut().for_each(|f| *f = f.clamp(0.0, 1.0));
                let Guess { t: temperature, liquid, .. } = now;
                let Balance { flow, .. } = balance;
                let loaded = self.loaded(supply);
                return Ok(HeatState { time: to, temperature, multipliers, flow, liquid, loaded });
            }
            for i in self.pinned(&now.phases) {
                now.t.comp_mut("T").insert(self.latent[i].node, self.latent[i].solidus);
            }
        }
        Err(Error::value(format!("changement de phase : fronts indetermines a t = {to:E}")))
    }

    /// Balances the powers for given branches of the enthalpy. Gives also the
    /// largest ones, which wrong branches may make much too large.
    fn solve_branches(
        &mut self,
        nodes: &NodeStore,
        from: &HeatState,
        to: f64,
        now: &mut Guess,
        supply: &Supply,
    ) -> Result<(Balance, NodeValues)> {
        let dt = to - from.time;
        let held = self.imposed(supply)?;
        let bodies = self.bodies(&held);
        let mut balance = self.at_guess(nodes, from, dt, now, supply)?;
        let mut residual = f64::INFINITY;
        for iteration in 0..=MAX_ITERATIONS {
            let free = without(&balance.left, &held);
            let previous = std::mem::replace(&mut residual, norm(&free));
            let Tolerances { computed, resolved, strongest } = self.tolerances(&now.t, &balance, &bodies);
            // One more iteration costs little and gives digits that would be lost
            // at every step, until rounding stops them.
            let exhausted = excess(&free, &computed).1 <= 1e-3 || residual > 0.1 * previous;
            if iteration > 0 && exhausted && holds(&free, &computed) {
                return Ok((balance, strongest));
            }
            if !residual.is_finite() {
                break;
            }
            let (change, melting) = self.direction(nodes, dt, now, &balance, &free)?;
            // What the last place of the temperatures moves is no excuse by itself:
            // where `K` is large it covers any imbalance. It counts only once
            // Newton's method has nowhere left to go.
            let balanced = holds(&free, &resolved);
            if balanced && self.stuck(&now.t, &change, (previous, residual), &bodies) {
                return Ok((balance, strongest));
            }
            let free_nodes = free.comp("Q").into_iter().flatten();
            let enough = free_nodes.fold(0.0, |m: f64, (n, _)| m.hypot(at(&resolved, *n)));
            let excess = excess(&free, &resolved);
            let mut part = 1.0;
            loop {
                let mut next = Guess { t: now.t.add_scaled(&change, part), ..now.clone() };
                for (f, df) in next.liquid.iter_mut().zip(&melting) {
                    *f += part * df;
                }
                balance = self.at_guess(nodes, from, dt, &mut next, supply)?;
                // Once the norm is met, the direction is shortened on what each
                // node has left, in units of its tolerance.
                let after = without(&balance.left, &held);
                let target = 1.0 - 1e-4 * part;
                let decreased = if residual <= enough {
                    self::excess(&after, &resolved).1 <= target * excess.1
                } else {
                    norm(&after) <= target * residual
                };
                if decreased || part <= SHORTEST || balanced {
                    *now = next;
                    break;
                }
                part /= 2.0;
            }
        }
        Err(diverged("thermique", to, residual))
    }

    /// The body of each free node, named by one of its nodes. Nodes that only held
    /// ones connect are in different bodies: no power goes from one to the other.
    pub(super) fn bodies(&self, held: &BTreeMap<NodeId, f64>) -> BTreeMap<NodeId, NodeId> {
        fn root(parents: &mut BTreeMap<NodeId, NodeId>, mut n: NodeId) -> NodeId {
            loop {
                let parent = *parents.entry(n).or_insert(n);
                if parent == n {
                    return n;
                }
                let above = parents[&parent];
                parents.insert(n, above);
                n = above;
            }
        }
        let mut parents = BTreeMap::new();
        for elem in self.model.zones.iter().flat_map(|z| z.support.elements()) {
            let mut free = elem.iter().filter(|n| !held.contains_key(n));
            let Some(&first) = free.next() else { continue };
            let first = root(&mut parents, first);
            for &n in free {
                let other = root(&mut parents, n);
                parents.insert(other, first);
            }
        }
        let nodes: Vec<NodeId> = parents.keys().copied().collect();
        nodes.into_iter().map(|n| (n, root(&mut parents, n))).collect()
    }

    /// What may be left at each node. First the precision asked of its own powers
    /// and the rounding of their sum. Then also what the last place of the unknowns
    /// moves. For conduction and steep storage, that is no more than a small part of
    /// its powers: a large conductivity could move them all. A node without a load of
    /// its own may also leave a negligible part of what the free nodes of its body
    /// have had; elsewhere that would hide the load. Loads and reactions where the
    /// temperature is held never count, for the same reason.
    pub(super) fn tolerances(
        &self,
        t: &NodeField,
        balance: &Balance,
        bodies: &BTreeMap<NodeId, NodeId>,
    ) -> Tolerances {
        let (mut summed, mut moved) = (NodeValues::new(), NodeValues::new());
        add_magnitudes(&self.conductivity, t, 1.0, &mut moved);
        add_products(&self.conductivity, t, |v| v, &mut summed);
        if let Some(r) = &balance.radiating {
            add_magnitudes(r, t, 1.0, &mut summed);
        }
        self.varying.iter().for_each(|z| z.add_conduction_magnitudes(t, &mut summed, &mut moved));
        // In a steady flow the powers of a node cancel: what goes through counts.
        let powers = |n: NodeId| at(&balance.scale, n) + at(&summed, n);
        let mut strongest = self.strongest.clone();
        for (&n, &body) in bodies {
            let size = strongest.entry(body).or_insert(0.0);
            *size = powers(n).max(*size);
        }
        let (computed, resolved) = t
            .comp("T")
            .into_iter()
            .flatten()
            .map(|(&n, _)| {
                let body = bodies.get(&n).filter(|_| !balance.loaded.contains(&n));
                let around = body.map_or(0.0, |&body| at(&strongest, body));
                let bound = (UNRESOLVED * powers(n)).max(NEGLIGIBLE * around);
                let last_place = |of: f64| SETTLED * f64::EPSILON * of;
                // Nodes that nothing has reached yet hold values that underflow.
                let computed = (self.precision + 16.0 * f64::EPSILON) * powers(n) + f64::MIN_POSITIVE;
                let unknowns = last_place(at(&balance.grain, n))
                    + last_place(at(&moved, n) + at(&balance.steep, n)).min(bound);
                ((n, computed), (n, computed + unknowns))
            })
            .unzip();
        Tolerances { computed, resolved, strongest }
    }

    /// Whether rounding alone stops Newton's method: what is left, `after` one more
    /// step, does not decrease at all, and the next step moves each temperature by
    /// a few units in the last place of the hottest one that its body touches, as
    /// conduction carries the rounding of one node to the others.
    pub(super) fn stuck(
        &self,
        t: &NodeField,
        change: &NodeField,
        (before, after): (f64, f64),
        bodies: &BTreeMap<NodeId, NodeId>,
    ) -> bool {
        if after < before {
            return false;
        }
        let mut hottest = NodeValues::new();
        for elem in self.model.zones.iter().flat_map(|z| z.support.elements()) {
            if let Some(&body) = elem.iter().find_map(|n| bodies.get(n)) {
                let highest = hottest.entry(body).or_insert(0.0);
                *highest = elem.iter().fold(*highest, |m: f64, &n| m.max(read(t, "T", n).abs()));
            }
        }
        let settled =
            |n: NodeId| SETTLED * f64::EPSILON * bodies.get(&n).map_or(0.0, |&body| at(&hottest, body));
        change.comp("T").into_iter().flatten().all(|(&n, v)| v.abs() <= settled(n))
    }

    /// Latent heats in progress at a single temperature.
    fn pinned<'a>(&'a self, phases: &'a [Phase]) -> impl Iterator<Item = usize> + 'a {
        (0..phases.len()).filter(|&i| phases[i] == Phase::Mushy && self.latent[i].isothermal())
    }

    /// What is left at each node, the fractions of the intervals following the
    /// temperature.
    fn at_guess(
        &self,
        nodes: &NodeStore,
        from: &HeatState,
        dt: f64,
        guess: &mut Guess,
        supply: &Supply,
    ) -> Result<Balance> {
        for ((l, phase), f) in self.latent.iter().zip(&guess.phases).zip(&mut guess.liquid) {
            if *phase == Phase::Mushy && !l.isothermal() {
                *f = l.linear(read(&guess.t, "T", l.node));
            }
        }
        self.balance(nodes, from, (dt, &guess.t, &guess.liquid), supply)
    }

    /// Multipliers of the conditions, which take what is left at their nodes. The
    /// first condition of a node takes it all.
    fn supported(&self, left: &NodeField) -> NodeField {
        let mut out = no_multipliers(&self.blocked);
        let mut done = BTreeSet::new();
        for c in self.blocked.constraints() {
            let (node, _, coefficient) = c.terms[0];
            if done.insert(node) {
                out.comp_mut(MULTIPLIER).insert(c.multiplier, read(left, "Q", node) / coefficient);
            }
        }
        out
    }

    /// Conductivity that scales the unknown of each node: the mean of its zones
    /// with a table, and one common value elsewhere.
    fn scales(&self, t: &NodeField) -> Result<NodeValues> {
        let (mut weights, mut sums) = (NodeValues::new(), NodeValues::new());
        for zone in &self.varying {
            let Some(k) = zone.nodal_conductivity(t) else { continue };
            for (&n, w) in diagonal(zone.unit())?.comp("T").into_iter().flatten() {
                *weights.entry(n).or_insert(0.0) += w;
                *sums.entry(n).or_insert(0.0) += w * k[&n];
            }
        }
        sums.iter_mut().for_each(|(n, s)| *s /= weights[n]);
        let common = if sums.is_empty() { 1.0 } else { sums.values().sum::<f64>() / sums.len() as f64 };
        let every = t.comp("T").into_iter().flatten();
        Ok(every.map(|(&n, _)| (n, sums.get(&n).copied().unwrap_or(common))).collect())
    }

    /// Newton's change of the temperatures, none where they are held, and of the
    /// liquid fractions.
    fn direction(
        &mut self,
        nodes: &NodeStore,
        dt: f64,
        now: &Guess,
        balance: &Balance,
        left: &NodeField,
    ) -> Result<(NodeField, Vec<f64>)> {
        let mut held: BTreeSet<NodeId> = self.pinned(&now.phases).map(|i| self.latent[i].node).collect();
        held.extend(self.blocked.constraints().map(|c| c.terms[0].0));
        let scales = self.scales(&now.t)?;
        let inverse: NodeValues = scales.iter().map(|(&n, k)| (n, 1.0 / k)).collect();
        let mushy: Vec<usize> = (0..now.phases.len()).filter(|&i| now.phases[i] == Phase::Mushy).collect();
        let mut terms: Vec<Term> = vec![(self.conductivity.scaled(self.theta), inverse.clone())];
        terms.extend(balance.radiating.iter().map(|r| (r.scaled(self.theta), inverse.clone())));
        terms.extend(self.capacity.iter().map(|c| (c.scaled(1.0 / dt), inverse.clone())));
        terms.push((self.mushy_storage(dt, &mushy)?, inverse.clone()));
        for zone in &self.varying {
            terms.extend(zone.capacity(&now.t).map(|c| (c.scaled(1.0 / dt), inverse.clone())));
            if let Some(mut k) = zone.nodal_conductivity(&now.t) {
                k.iter_mut().for_each(|(n, k)| *k *= inverse[n]);
                terms.push((zone.unit().scaled(self.theta), k));
            }
        }
        let gather = |f: fn(f64, f64) -> f64| Stiffness {
            blocks: terms.iter().flat_map(|t| scaled(t, f).blocks).collect(),
            kind: StiffnessKind::Conductivity,
        };
        // The geometric mean keeps the symmetric part positive.
        let mut symmetric = gather(|a, b| (a * b).sqrt());
        symmetric.blocks.extend(conditions_of(&self.conditions(&mushy)).blocks);
        let tangent = gather(|_, b| b);
        let mut solver = Solver::new(symmetric);
        let mut solve = |load: &NodeField| -> Result<NodeField> {
            let mut out = NodeField::scalar("T", scales.keys().map(|&n| (n, 0.0)).collect(), Nature::Diffuse);
            let solution = solver.solve(nodes, load, false)?;
            // Exactly none where the temperature is held: GMRES would amplify it.
            let free = |n: &NodeId| !held.contains(n);
            out.comp_mut("T").extend(solution.comp("T").into_iter().flatten().filter(|v| free(v.0)));
            Ok(out)
        };
        let first = solve(left)?;
        let mut change = gmres(&first, |x| solve(&multiply_elements(&tangent, x)?))?;
        // At a node held at its transition, what this leaves is latent.
        let left = left.add_scaled(&multiply_elements(&tangent, &change)?, -1.0);
        let mut melting = vec![0.0; self.latent.len()];
        for i in self.pinned(&now.phases) {
            let l = &self.latent[i];
            melting[i] = read(&left, "Q", l.node) * dt / l.energy;
        }
        change.comp_mut("T").iter_mut().for_each(|(n, v)| *v *= inverse[n]);
        Ok((change, melting))
    }
}

/// What is left at each node in units of its tolerance: the largest, and the
/// norm.
fn excess(left: &NodeField, tolerance: &NodeValues) -> (f64, f64) {
    let ratios = left
        .comp("Q")
        .into_iter()
        .flatten()
        .map(|(n, &r)| if r == 0.0 { 0.0 } else { r.abs() / tolerance.get(n).copied().unwrap_or(0.0) });
    ratios.fold((0.0, 0.0), |(largest, norm): (f64, f64), r| (largest.max(r), norm.hypot(r)))
}

/// Whether each node balances at its own scale: a norm lets the powers of one node
/// hide what is left at another.
fn holds(left: &NodeField, tolerance: &NodeValues) -> bool {
    excess(left, tolerance).0 <= 1.0
}

/// The powers of a field, but those of some nodes.
fn without(field: &NodeField, held: &BTreeMap<NodeId, f64>) -> NodeField {
    let mut out = field.clone();
    out.comps.retain(|c| c.0 == "Q");
    out.comp_mut("Q").retain(|n, _| !held.contains_key(n));
    out
}
