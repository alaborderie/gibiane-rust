//! Impacts on unilateral bounds in dynamics, and the energies of a motion.
//!
//! The average acceleration scheme that simply holds a bound at the end of the
//! step loses or creates energy at each impact. Here the instant of impact is
//! located inside the step, the velocity jumps there by the restitution law
//! `J v+ = -e J v-` in the metric of the masses, and the motion starts again.

use super::{
    Action, Mechanics, REST, State, extent, first_contacts, joined, largest, no_multipliers, plus, room,
    separate, split, with_gaps, work,
};
use crate::algebra::{combination, multiply_elements};
use crate::constraint::reactions;
use crate::solve::Solver;
use gibiane_core::matrix::MULTIPLIER_DUAL;
use gibiane_core::{Constraint, Error, NodeField, NodeId, NodeStore, Result, Sense, StiffBlock, Stiffness};
use std::collections::BTreeSet;
use std::rc::Rc;

/// Impacts in one step beyond which the step is refused.
const MAX_IMPACTS: usize = 100;

/// Share of a step within which two instants are the same one.
const INSTANT: f64 = 1e-12;

/// Share of a step under which the accelerations left by the former one are
/// taken from the balance of forces instead.
const SHORT: f64 = 1e-3;

/// Works since the first state. Forces are taken as linear over each step, so
/// that `external = kinetic - kinetic(0) + internal + damping + impact` holds
/// exactly for a linear structure with the average acceleration scheme.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Energies {
    /// Of the loads and of the supports that move.
    pub external: f64,
    /// Elastic energy stored and plastic dissipation.
    pub internal: f64,
    pub damping: f64,
    /// Kinetic energy lost in impacts.
    pub impact: f64,
}

impl Energies {
    /// Energies after the move `du`. `ends` holds the resisting forces and the
    /// velocity at both ends of the step.
    pub(super) fn after(
        mut self,
        damping: Option<&Stiffness>,
        du: &NodeField,
        ends: [(&NodeField, &NodeField); 2],
        loads: [&NodeField; 2],
        supports: &[NodeField; 2],
    ) -> Result<Self> {
        for (i, (resisting, velocity)) in ends.into_iter().enumerate() {
            let damped = match damping {
                Some(c) => work(du, &multiply_elements(c, velocity)?),
                None => 0.0,
            };
            self.external += 0.5 * (work(du, loads[i]) + work(du, &supports[i]));
            self.damping += 0.5 * damped;
            self.internal += 0.5 * (work(du, resisting) - damped);
        }
        Ok(self)
    }
}

/// Speed at which each bound moves, under the dual of the multipliers.
type Rates = NodeField;

fn speed(c: &Constraint, v: &NodeField, rates: &Rates) -> f64 {
    let reached: f64 = c
        .terms
        .iter()
        .map(|&(n, name, coef)| coef * v.comp(name).and_then(|x| x.get(&n)).copied().unwrap_or(0.0))
        .sum();
    reached - rates.comp(MULTIPLIER_DUAL).and_then(|r| r.get(&c.multiplier)).copied().unwrap_or(0.0)
}

/// How far `u` is inside the bound: negative beyond it. And the rounding on it.
fn margin(c: &Constraint, u: &NodeField, limits: &NodeField, scale: f64) -> (f64, f64) {
    let (room, rounding) = room(c, u, limits, scale);
    (if c.sense == Sense::AtMost { room } else { -room }, rounding)
}

/// Gives the unknown of a condition on a single one its imposed value without
/// rounding. A relation between several keeps what the solve gives.
fn pin(c: &Constraint, field: &mut NodeField, imposed: &NodeField) {
    if let &[(n, name, coef)] = c.terms.as_slice() {
        let value = imposed.comp(MULTIPLIER_DUAL).and_then(|r| r.get(&c.multiplier)).copied();
        field.comp_mut(name).insert(n, value.unwrap_or(0.0) / coef);
    }
}

/// What each condition has to travel in a step of length `dt`.
///
/// The accelerations are this travel divided by `dt^2`, which for a short step
/// makes huge forces of the rounding of the positions it is the difference of,
/// and the next step turns them into speed. So a travel that the velocity
/// explains but for rounding is the one the velocity gives.
pub(super) fn travel(blocked: &Stiffness, imposed: &NodeField, from: &State, dt: f64) -> NodeField {
    let scale = largest(&from.displacement);
    let mut out = NodeField::default();
    for c in blocked.constraints() {
        let (gap, rounding) = room(c, &from.displacement, imposed, scale);
        let steady = dt * speed(c, &from.velocity, &Rates::default());
        let same = (gap - steady).abs() <= 1e-2 * rounding;
        out.accumulate(MULTIPLIER_DUAL, c.multiplier, if same { steady } else { gap });
    }
    out
}

fn towards(c: &Constraint, speed: f64) -> f64 {
    if c.sense == Sense::AtMost { speed } else { -speed }
}

impl Mechanics {
    /// Follows the impacts on the unilateral bounds with a restitution in
    /// `[0, 1]`.
    pub fn with_restitution(mut self, e: f64) -> Result<Self> {
        if !(0.0..=1.0).contains(&e) {
            return Err(Error::value(format!("RESTITUTION = {e} hors de [0, 1]")));
        }
        self.restitution = Some(e);
        Ok(self)
    }

    /// `0.5 v M v`
    pub fn kinetic(&self, state: &State) -> Result<f64> {
        let Some(i) = &self.inertia else { return Ok(0.0) };
        Ok(0.5 * work(&state.velocity, &multiply_elements(&i.mass, &state.velocity)?))
    }

    pub fn energies(&self, state: &State) -> Energies {
        state.energies
    }

    /// Refuses a first state beyond a bound, and notes the bounds it rests on:
    /// those it reaches without leaving them, by its velocity or, without one,
    /// by its acceleration.
    pub fn touch(
        &self,
        nodes: &NodeStore,
        mut state: State,
        actions: &dyn Fn(f64) -> Result<Action>,
    ) -> Result<State> {
        let action = actions(state.time)?;
        let limits = split(&self.blocked, &action.load)?.1;
        let rates = split(&self.blocked, &action.rate)?.1;
        let still = 1e-9 * largest(&state.velocity).max(largest(&rates));
        let idle = 1e-9 * largest(&state.acceleration);
        let scale = largest(&state.displacement).max(REST * extent(nodes, &state.displacement));
        for c in self.blocked.constraints().filter(|c| c.sense != Sense::Equal) {
            let (margin, rounding) = margin(c, &state.displacement, &limits, scale);
            if margin < -rounding {
                return Err(Error::value("etat initial au-dela d'une butee (BLOQ MAXI ou MINI)"));
            }
            let approach = towards(c, speed(c, &state.velocity, &rates));
            let pull = towards(c, speed(c, &state.acceleration, &NodeField::default()));
            let leaves = approach < -still || (approach <= still && pull < -idle);
            if margin <= rounding && !leaves {
                state.resting.insert(c.multiplier);
            }
        }
        self.land(nodes, &self.blocked, &mut state, &limits)?;
        Ok(state)
    }

    /// Puts the structure exactly on the bounds it rests on. Left beyond one,
    /// even by the travel of the bisection, a short step would throw it back
    /// with an acceleration of `4 gap / dt^2`.
    fn land(&self, nodes: &NodeStore, all: &Stiffness, state: &mut State, limits: &NodeField) -> Result<()> {
        let Some(inertia) = &self.inertia else { return Ok(()) };
        if state.resting.is_empty() {
            return Ok(());
        }
        let resting: Vec<NodeId> = state.resting.iter().copied().collect();
        let mut held = Self::keeping(all, &resting);
        for block in &mut held.blocks {
            if let StiffBlock::Constraints(list) = Rc::make_mut(block) {
                list.iter_mut().for_each(|c| c.sense = Sense::Equal);
            }
        }
        let gaps = with_gaps(&held, &NodeField::default(), limits, &state.displacement);
        let solved =
            Solver::new(joined(combination(&[(1.0, &inertia.mass)]), &held)).solve(nodes, &gaps, false)?;
        state.displacement = plus(&state.displacement, &separate(solved).0, 1.0);
        held.constraints().for_each(|c| pin(c, &mut state.displacement, limits));
        Ok(())
    }

    /// The equalities and the bounds of `held`.
    fn keeping(all: &Stiffness, held: &[NodeId]) -> Stiffness {
        let kept = all
            .constraints()
            .filter(|c| c.sense == Sense::Equal || held.contains(&c.multiplier))
            .cloned()
            .collect();
        Stiffness::single(StiffBlock::Constraints(kept), all.kind)
    }

    /// Smooth motion that only knows of the bounds of `held`.
    fn flight(
        &mut self,
        nodes: &NodeStore,
        all: &Stiffness,
        from: &State,
        to: f64,
        actions: &dyn Fn(f64) -> Result<Action>,
    ) -> Result<State> {
        let held: Vec<NodeId> = from.resting.iter().copied().collect();
        if held != self.held {
            (self.solver, self.reusable, self.held) = (None, None, held);
        }
        self.blocked = Self::keeping(all, &self.held);
        let kept: BTreeSet<NodeId> = self.blocked.constraints().map(|c| c.multiplier).collect();
        // The values of the bounds left out are not lost: they are judged apart.
        let filtered = |t: f64| {
            let mut action = actions(t)?;
            split(all, &action.load)?;
            for c in action.load.comps.iter_mut().filter(|c| c.0 == MULTIPLIER_DUAL) {
                c.1.retain(|n, _| kept.contains(n));
            }
            Ok(action)
        };
        let next = self.advance_smooth(nodes, from, to, &filtered);
        self.blocked = all.clone();
        let mut next = next?;
        next.multipliers = plus(&no_multipliers(all), &next.multipliers, 1.0);
        Ok(next)
    }

    pub(super) fn advance_with_impacts(
        &mut self,
        nodes: &NodeStore,
        from: &State,
        to: f64,
        actions: &dyn Fn(f64) -> Result<Action>,
        restitution: f64,
    ) -> Result<State> {
        // An error leaves the run: the bounds taken out need not come back.
        let all = self.blocked.clone();
        let whole = to - from.time;
        let mut current = from.clone();
        // The bounds on which the structure arrives fast, to be bounced at once.
        let mut struck: Vec<NodeId> = Vec::new();
        for _ in 0..MAX_IMPACTS {
            let limits_at = |t: f64| Ok::<_, Error>(split(&all, &actions(t)?.load)?.1);
            let rates = split(&all, &actions(current.time)?.rate)?.1;
            let size = largest(&current.velocity).max(largest(&rates));
            for c in all.constraints().filter(|c| current.resting.contains(&c.multiplier)) {
                if towards(c, speed(c, &current.velocity, &rates)) > 1e-9 * size {
                    struck.push(c.multiplier);
                }
            }
            if !struck.is_empty() {
                current = self.bounce(nodes, &all, current, &struck, &rates, restitution, whole)?;
                struck.clear();
            }
            // The bisection does not tell such a remnant from no time at all.
            if to - current.time <= INSTANT * whole {
                current.time = to;
                return Ok(current);
            }
            if current.span < SHORT * (to - current.time) {
                let resting: Vec<NodeId> = current.resting.iter().copied().collect();
                current = self.balanced(nodes, &all, current, &resting, &rates)?;
            }
            let end = self.flight(nodes, &all, &current, to, actions)?;
            let crossed = |s: &State| -> Result<Vec<NodeId>> {
                let limits = limits_at(s.time)?;
                let scale = largest(&s.displacement).max(REST * extent(nodes, &s.displacement));
                Ok(all
                    .constraints()
                    .filter(|c| c.sense != Sense::Equal && !s.resting.contains(&c.multiplier))
                    .filter(|c| {
                        let (margin, rounding) = margin(c, &s.displacement, &limits, scale);
                        // And the travel of the bisection resolution.
                        let travel = 1e-10 * whole * speed(c, &s.velocity, &NodeField::default()).abs();
                        margin < -(rounding + travel)
                    })
                    .map(|c| c.multiplier)
                    .collect())
            };
            let mut hit = crossed(&end)?;
            if hit.is_empty() {
                return self.released(nodes, &all, end, &limits_at(to)?);
            }
            // Bisection on the instant of the first crossing.
            let (mut low, mut high, mut at_high) = (current.time, to, end);
            while high - low > INSTANT * whole {
                let middle = 0.5 * (low + high);
                if middle <= low || middle >= high {
                    break;
                }
                let s = self.flight(nodes, &all, &current, middle, actions)?;
                let beyond = crossed(&s)?;
                if beyond.is_empty() {
                    low = middle;
                } else {
                    (high, at_high, hit) = (middle, s, beyond);
                }
            }
            current = at_high;
            current.resting.extend(hit.iter().copied());
            let limits = limits_at(current.time)?;
            // Those reached but for rounding are struck together.
            let rates = split(&all, &actions(current.time)?.rate)?.1;
            let scale = largest(&current.displacement).max(REST * extent(nodes, &current.displacement));
            for c in all.constraints().filter(|c| c.sense != Sense::Equal) {
                let (margin, rounding) = margin(c, &current.displacement, &limits, scale);
                if margin <= rounding && towards(c, speed(c, &current.velocity, &rates)) > 0.0 {
                    current.resting.insert(c.multiplier);
                }
            }
            self.land(nodes, &all, &mut current, &limits)?;
        }
        Err(Error::value(format!(
            "plus de {MAX_IMPACTS} impacts entre t = {:E} et t = {to:E} : reduire le pas ou RESTITUTION",
            from.time
        )))
    }

    /// Forgets the bounds that the structure has left.
    fn released(
        &self,
        nodes: &NodeStore,
        all: &Stiffness,
        mut state: State,
        limits: &NodeField,
    ) -> Result<State> {
        let scale = largest(&state.displacement).max(REST * extent(nodes, &state.displacement));
        for c in all.constraints() {
            let (margin, rounding) = margin(c, &state.displacement, limits, scale);
            if margin > rounding {
                state.resting.remove(&c.multiplier);
            }
        }
        Ok(state)
    }

    /// The state with the accelerations and the multipliers that balance its
    /// forces, on those of the bounds `resting` that its velocity does not leave.
    fn balanced(
        &self,
        nodes: &NodeStore,
        all: &Stiffness,
        mut state: State,
        resting: &[NodeId],
        rates: &Rates,
    ) -> Result<State> {
        let Some(inertia) = &self.inertia else { return Ok(state) };
        let reached = state.displacement.map(|_| 0.0);
        let fixed =
            first_contacts(&Self::keeping(all, resting), (&reached, &reached), (&state.velocity, rates));
        let load = plus(&state.external, &state.resisting, -1.0);
        let solved =
            Solver::new(joined(combination(&[(1.0, &inertia.mass)]), &fixed)).solve(nodes, &load, false)?;
        let (acceleration, multipliers) = separate(solved);
        state.acceleration = plus(&state.acceleration.map(|_| 0.0), &acceleration, 1.0);
        state.multipliers = plus(&no_multipliers(all), &multipliers, 1.0);
        state.inertial = plus(&load, &reactions(&fixed, &state.multipliers)?, 1.0);
        state.span = f64::INFINITY;
        Ok(state)
    }

    /// State after the impact on the bounds `struck`.
    #[allow(clippy::too_many_arguments)]
    fn bounce(
        &mut self,
        nodes: &NodeStore,
        all: &Stiffness,
        state: State,
        struck: &[NodeId],
        rates: &Rates,
        restitution: f64,
        whole: f64,
    ) -> Result<State> {
        let Some(inertia) = &self.inertia else { return Ok(state) };
        let resting: Vec<NodeId> = state.resting.iter().copied().collect();
        let mut restitutions: Vec<f64> = vec![restitution; struck.len()];
        let kinetic = self.kinetic(&state)?;
        let damped = |v: &NodeField| inertia.damping.as_ref().map(|c| multiply_elements(c, v)).transpose();
        let internal = match damped(&state.velocity)? {
            Some(f) => plus(&state.resisting, &f, -1.0),
            None => state.resisting.clone(),
        };
        loop {
            // The velocity jumps with equal conditions: the kinetic energy of
            // the jump is then the least possible.
            let mut held = Self::keeping(all, &resting);
            let mut wanted = no_multipliers(&held).map(|_| 0.0);
            wanted.comps.iter_mut().for_each(|c| c.0 = MULTIPLIER_DUAL.to_owned());
            for block in &mut held.blocks {
                if let StiffBlock::Constraints(list) = Rc::make_mut(block) {
                    for c in list.iter_mut() {
                        if let Some(i) = struck.iter().position(|&n| n == c.multiplier) {
                            let jump = -(1.0 + restitutions[i]) * speed(c, &state.velocity, rates);
                            wanted.comp_mut(MULTIPLIER_DUAL).insert(c.multiplier, jump);
                        }
                        c.sense = Sense::Equal;
                    }
                }
            }
            let solved = Solver::new(joined(combination(&[(1.0, &inertia.mass)]), &held))
                .solve(nodes, &wanted, false)?;
            let mut velocity = plus(&state.velocity, &separate(solved).0, 1.0);
            // What does not bounce takes the speed of its bound, to the bit.
            for c in all.constraints() {
                if struck.iter().position(|&n| n == c.multiplier).is_some_and(|i| restitutions[i] == 0.0) {
                    pin(c, &mut velocity, rates);
                }
            }
            let resisting = match damped(&velocity)? {
                Some(f) => plus(&internal, &f, 1.0),
                None => internal.clone(),
            };
            let mut next =
                self.balanced(nodes, all, State { velocity, resisting, ..state.clone() }, &resting, rates)?;
            // Bounds left so slowly that the forces bring the structure back
            // within the step: it rests on them.
            let mut settled = false;
            for c in all.constraints() {
                let Some(i) = struck.iter().position(|&n| n == c.multiplier) else { continue };
                let away = -towards(c, speed(c, &next.velocity, rates));
                let pull = towards(c, speed(c, &next.acceleration, &NodeField::default()));
                if restitutions[i] > 0.0 && pull > 0.0 && 2.0 * away < 1e-3 * whole * pull {
                    restitutions[i] = 0.0;
                    settled = true;
                }
            }
            if settled {
                continue;
            }
            for c in all.constraints() {
                if let Some(i) = struck.iter().position(|&n| n == c.multiplier)
                    && restitutions[i] * speed(c, &state.velocity, rates).abs() > 0.0
                {
                    next.resting.remove(&c.multiplier);
                }
            }
            next.energies.impact += kinetic - self.kinetic(&next)?;
            return Ok(next);
        }
    }
}
