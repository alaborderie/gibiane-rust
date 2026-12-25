//! Step-by-step equilibrium of a structure (`PASAPAS`, `DYNE`): Newton-Raphson
//! iterations on the balance of nodal forces, with inertia integrated by the
//! Newmark scheme or its HHT-alpha variant.

use crate::algebra::{combination, multiply_elements, norm};
use crate::body::{Body, Memory, Response, Tangent, completed};
use crate::constraint::reactions;
use crate::follower::Follower;
use crate::modal::eigenvalue;
use crate::skew::{self, skew_part};
use crate::solve::{Solver, foreign};
use gibiane_core::matrix::{MULTIPLIER, MULTIPLIER_DUAL, dual_of};
use gibiane_core::{
    Constraint, ElemField, Error, ErrorKind, Model, Nature, NodeField, NodeId, NodeStore, Result, Sense,
    StiffBlock, Stiffness,
};
use std::collections::BTreeSet;
use std::f64::consts::PI;
use std::rc::Rc;

mod impact;

pub use impact::Energies;

/// Iterations before a step is cut in two, and cuts before giving up.
const MAX_ITERATIONS: usize = 30;
const MAX_CUTS: i32 = 10;

/// Iterations with the secant stiffness of a material that softens, tried before
/// the step is cut: each gains less, but they go on where the consistent tangent
/// is singular or points the wrong way.
const MAX_SECANT_ITERATIONS: usize = 100;

/// Share of the elastic stiffness in the tangent of the yielding points, once
/// the consistent one is singular. In perfect plasticity a part between two
/// yielding ones has no tangent stiffness, balanced or not. The share only
/// directs the iterations: the law and the balance asked for stay the same.
const ELASTIC_SHARE: f64 = 1e-6;

/// What each solve leaves of that share in viscoplastic matter, and the least
/// share. There the stiffness vanishes only where no stress is left: it comes
/// back with the first move, often far below the share, which would then hold
/// the iterations back.
const FADING: f64 = 1e-2;
const LEAST_SHARE: f64 = 1e-12;

/// Most that such a move is lengthened. The stiffness left where nearly no stress
/// is may be far below the least share: the move is then as much too short.
const LONGEST: f64 = 1e18;

/// Displacement, relative to the size of the mesh, below which the conditions
/// of a solved state are not judged against the displacements themselves: where
/// they all vanish, as in a heated bar held everywhere, what is left is the
/// rounding of solves. A condition may then miss by 1e-13 of this. An imposed
/// value that no solve has applied is judged exactly.
const REST: f64 = 1e-6;

const INVERTED: &str = "configuration invalide : un element est ecrase ou retourne (det F <= 0)";

/// Newmark parameters, and the shift `alpha <= 0` of Hilber, Hughes and Taylor.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Newmark {
    beta: f64,
    gamma: f64,
    alpha: f64,
}

impl Newmark {
    /// Constant average acceleration: no damping, unconditionally stable.
    pub const AVERAGE: Self = Self { beta: 0.25, gamma: 0.5, alpha: 0.0 };

    pub fn new(beta: f64, gamma: f64) -> Result<Self> {
        if gamma < 0.5 || beta < 0.5 * gamma || !beta.is_finite() || !gamma.is_finite() {
            return Err(Error::value(format!(
                "schema de Newmark instable : beta = {beta}, gamma = {gamma} (il faut 2 beta >= gamma >= 1/2)"
            )));
        }
        Ok(Self { beta, gamma, alpha: 0.0 })
    }

    /// Second-order scheme that damps the frequencies a step cannot follow.
    pub fn hht(alpha: f64) -> Result<Self> {
        if !(-1.0 / 3.0..=0.0).contains(&alpha) {
            return Err(Error::value(format!("HHT : alpha = {alpha} hors de [-1/3, 0]")));
        }
        Ok(Self { beta: 0.25 * (1.0 - alpha) * (1.0 - alpha), gamma: 0.5 - alpha, alpha })
    }

    /// Accelerations, velocities and inertial forces that the scheme ties to the
    /// displacement `moved` of a step.
    ///
    /// A light mass has accelerations so large that the displacements are lost
    /// in the rounding of `dt^2 a`. So the velocities come from the displacements,
    /// with the share `1 - gamma / (2 beta)` of the former accelerations, zero for
    /// the average acceleration. The inertial forces follow their own recurrence,
    /// since the product of the mass by such accelerations is as inaccurate.
    fn motion(
        &self,
        mass: &Stiffness,
        from: &State,
        moved: &NodeField,
        dt: f64,
    ) -> Result<(NodeField, NodeField, NodeField)> {
        let Self { beta, gamma, .. } = *self;
        let (v0, a0) = (&from.velocity, &from.acceleration);
        let gained = plus(moved, v0, -dt).map(|x| x / (beta * dt * dt));
        let kept = 0.5 / beta - 1.0;
        let velocity = plus(&moved.map(|x| x * gamma / (beta * dt)), v0, 1.0 - gamma / beta);
        Ok((
            plus(&gained, a0, -kept),
            plus(&velocity, a0, dt * (1.0 - 0.5 * gamma / beta)),
            plus(&multiply_elements(mass, &gained)?, &from.inertial, -kept),
        ))
    }
}

pub enum Structure {
    Body(Body),
    /// A matrix given as such.
    Matrix(Stiffness),
}

pub struct Inertia {
    pub mass: Stiffness,
    pub damping: Option<Stiffness>,
    pub scheme: Newmark,
}

/// What acts on the structure at some time.
#[derive(Clone, Default)]
pub struct Action {
    /// Forces, and imposed values under the dual of the multipliers.
    pub load: NodeField,
    /// Thermal strains.
    pub free_strain: Option<ElemField>,
    /// Material at the temperature of that time, where it follows it.
    pub material: Option<Rc<ElemField>>,
    /// Loads that follow the structure, and their factors.
    pub following: Vec<(Rc<Follower>, f64)>,
    /// Speed of the imposed values just after that time, for the impacts.
    pub rate: NodeField,
}

pub struct Mechanics {
    pub structure: Structure,
    /// Conditions, unilateral ones included.
    pub blocked: Stiffness,
    pub inertia: Option<Inertia>,
    /// Largest unbalanced force, relative to the forces at play.
    pub precision: f64,
    /// Largest forces met so far in balanced states, and at the start of steps.
    reference: f64,
    solver: Option<Solver>,
    /// What the matrix of `solver` lacks: the unsymmetric part of the tangent.
    skew: Option<Stiffness>,
    /// Step for which `solver` holds the constant tangent of a linear response.
    reusable: Option<f64>,
    /// Restitution of the impacts on unilateral bounds in dynamics. Without it
    /// a bound simply holds at the end of the step that reaches it.
    restitution: Option<f64>,
    /// Bounds held by the last solve with impacts.
    held: Vec<NodeId>,
    /// Most iterations of a step before it is cut, unless it is `secant`.
    iterations: usize,
    /// Set while `settle` runs: its steps are a share of the loads, not time.
    instant: bool,
}

#[derive(Clone)]
pub struct State {
    pub time: f64,
    pub displacement: NodeField,
    /// Multipliers of the conditions.
    pub multipliers: NodeField,
    /// Zero in statics.
    pub velocity: NodeField,
    pub acceleration: NodeField,
    pub stress: Option<ElemField>,
    pub memory: Memory,
    /// Forces that give the masses their acceleration.
    inertial: NodeField,
    /// Internal and damping forces, and applied ones, for the HHT scheme.
    resisting: NodeField,
    external: NodeField,
    /// Works since the first state, in dynamics.
    energies: Energies,
    /// Bounds on which the structure rests, when impacts are followed.
    resting: BTreeSet<NodeId>,
    /// Length of the step whose scheme gave the accelerations, infinite when
    /// the balance of forces did.
    span: f64,
}

impl State {
    /// Displacement completed by the multipliers, as `RESO` gives it.
    pub fn solution(&self) -> NodeField {
        let mut out = self.displacement.clone();
        out.comps.extend(self.multipliers.comps.iter().cloned());
        out
    }
}

/// `a + k b` on the components of `a` and `b`, of the nature of `a`.
fn plus(a: &NodeField, b: &NodeField, k: f64) -> NodeField {
    let mut out = a.add_scaled(b, k);
    out.nature = a.nature;
    out
}

/// Steps equal but for rounding share a matrix: the iterations make up for it.
pub fn same_step(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * a.abs()
}

/// Why a step has no answer.
enum Failure {
    Diverged,
    /// The balance holds, but for matter turned inside out.
    Inverted,
    /// What a load follows has collapsed.
    Collapsed(Error),
}

fn largest(f: &NodeField) -> f64 {
    f.comps.iter().flat_map(|c| c.1.values()).fold(0.0, |m: f64, x| m.max(x.abs()))
}

/// Imposed value of a condition less the one reached, and the rounding on it.
/// `scale` is the largest value of the field.
fn room(c: &Constraint, field: &NodeField, limits: &NodeField, scale: f64) -> (f64, f64) {
    let limit = read(limits, MULTIPLIER_DUAL, c.multiplier);
    let (mut value, mut size) = (0.0, limit.abs());
    for &(n, name, coef) in &c.terms {
        let term = coef * read(field, name, n);
        value += term;
        size += term.abs() + 1e-3 * coef.abs() * scale;
    }
    (limit - value, 1e-10 * size)
}

/// Conditions that hold the first accelerations: the equalities, and the bounds
/// reached at `u` that `v` does not leave. `imposed` and `rate` are the imposed
/// values and their speed.
fn first_contacts(
    blocked: &Stiffness,
    (u, imposed): (&NodeField, &NodeField),
    (v, rate): (&NodeField, &NodeField),
) -> Stiffness {
    let scales = (largest(u), largest(v));
    // Whether a side is within its bound, beyond rounding.
    let within = |c: &Constraint, field: &NodeField, limits: &NodeField, scale: f64| {
        let (room, rounding) = room(c, field, limits, scale);
        if c.sense == Sense::AtMost { room > rounding } else { -room > rounding }
    };
    let acts = |c: &&Constraint| {
        c.sense == Sense::Equal || !(within(c, u, imposed, scales.0) || within(c, v, rate, scales.1))
    };
    let kept = blocked.constraints().filter(acts).cloned().collect();
    Stiffness::single(StiffBlock::Constraints(kept), blocked.kind)
}

fn read(f: &NodeField, name: &str, n: NodeId) -> f64 {
    f.comp(name).and_then(|c| c.get(&n)).copied().unwrap_or(0.0)
}

/// Refuses, as `RESO` does, the imposed values of a load that no condition of
/// `blocked` carries: nothing would apply them.
pub fn check_imposed(blocked: &Stiffness, load: &NodeField) -> Result<()> {
    let Some(values) = load.comp(MULTIPLIER_DUAL) else { return Ok(()) };
    let held: BTreeSet<NodeId> = blocked.constraints().map(|c| c.multiplier).collect();
    if values.iter().all(|(n, v)| *v == 0.0 || held.contains(n)) {
        return Ok(());
    }
    let cause = "DEPI d'un BLOQ absent des blocages tenus";
    Err(Error::operand(format!("{} : {cause}", foreign(MULTIPLIER_DUAL, MULTIPLIER))))
}

/// Forces and imposed values of a load, the latter checked.
fn split(blocked: &Stiffness, load: &NodeField) -> Result<(NodeField, NodeField)> {
    check_imposed(blocked, load)?;
    let (mut forces, mut values) = (load.clone(), load.clone());
    forces.comps.retain(|c| c.0 != MULTIPLIER_DUAL);
    values.comps.retain(|c| c.0 == MULTIPLIER_DUAL);
    Ok((forces, values))
}

/// Loads completed by what each condition still lacks at `u`.
pub fn with_gaps(blocked: &Stiffness, forces: &NodeField, imposed: &NodeField, u: &NodeField) -> NodeField {
    let mut out = forces.clone();
    for c in blocked.constraints() {
        let reached: f64 = c.terms.iter().map(|&(n, name, coef)| coef * read(u, name, n)).sum();
        out.accumulate(MULTIPLIER_DUAL, c.multiplier, read(imposed, MULTIPLIER_DUAL, c.multiplier) - reached);
    }
    out
}

/// Diagonal of the box around the nodes of `u`.
fn extent(nodes: &NodeStore, u: &NodeField) -> f64 {
    let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for &n in u.comps.iter().flat_map(|c| c.1.keys()) {
        let x = nodes.xyz(n);
        for i in 0..3 {
            (low[i], high[i]) = (low[i].min(x[i]), high[i].max(x[i]));
        }
    }
    (0..3).map(|i| (high[i] - low[i]).max(0.0).powi(2)).sum::<f64>().sqrt()
}

/// Whether `u` satisfies the conditions, bounds included, by the measure of
/// `with_gaps` against the solutions: exactly without `rest`, else but for
/// rounding, `rest` being the least displacement by which it is measured.
fn meets(blocked: &Stiffness, imposed: &NodeField, u: &NodeField, rest: Option<f64>) -> bool {
    let scale = largest(u).max(rest.unwrap_or(0.0));
    blocked.constraints().all(|c| {
        let (room, rounding) = room(c, u, imposed, scale);
        let rounding = if rest.is_some() { rounding } else { 0.0 };
        match c.sense {
            Sense::Equal => room.abs() <= rounding,
            Sense::AtMost => room >= -rounding,
            Sense::AtLeast => room <= rounding,
        }
    })
}

/// Work of nodal forces in a displacement.
fn work(u: &NodeField, forces: &NodeField) -> f64 {
    let duals = u.comps.iter().filter_map(|(name, values)| Some((values, forces.comp(dual_of(name)?)?)));
    duals.flat_map(|(u, f)| u.iter().filter_map(|(n, u)| Some(u * f.get(n)?))).sum()
}

/// Share of a move at which the unbalanced forces nearly stop working in it: one
/// at most, unless the move may be `extended`. `work` decreases along the move.
fn reach(work: impl Fn(f64) -> Result<f64>, extended: bool) -> Result<f64> {
    let (first, last) = (work(0.0)?, work(1.0)?);
    if first <= 0.0 {
        return Ok(1.0);
    }
    let (mut low, mut high) = ((0.0, first), (1.0, last));
    while extended && high.1 > 0.1 * first && high.0 < LONGEST {
        // Too long a move may lead to stresses that no number holds.
        let Ok(w) = work(8.0 * high.0) else { return Ok(high.0) };
        (low, high) = (high, (8.0 * high.0, w));
    }
    if high.1 >= -0.1 * first {
        return Ok(high.0);
    }
    for i in 0..60 {
        // False position, helped by a bisection when one side does not move.
        let share = if i % 3 == 2 { 0.5 } else { low.1 / (low.1 - high.1) };
        let at = low.0 + (high.0 - low.0) * share;
        let w = work(at)?;
        if w.abs() <= 0.1 * first {
            return Ok(at);
        }
        *(if w > 0.0 { &mut low } else { &mut high }) = (at, w);
    }
    Ok(low.0)
}

/// The unknowns of a solution, then its multipliers.
pub fn separate(mut solution: NodeField) -> (NodeField, NodeField) {
    let mut multipliers = solution.clone();
    solution.comps.retain(|c| c.0 != MULTIPLIER);
    multipliers.comps.retain(|c| c.0 == MULTIPLIER);
    (solution, multipliers)
}

pub fn no_multipliers(blocked: &Stiffness) -> NodeField {
    let mut out = NodeField::default();
    blocked.constraints().for_each(|c| out.accumulate(MULTIPLIER, c.multiplier, 0.0));
    out
}

fn joined(elements: Stiffness, blocked: &Stiffness) -> Stiffness {
    let mut out = elements;
    out.blocks.extend(blocked.blocks.iter().cloned());
    out
}

impl Mechanics {
    pub fn new(structure: Structure, blocked: Stiffness, inertia: Option<Inertia>, precision: f64) -> Self {
        Self {
            structure,
            blocked,
            inertia,
            precision,
            reference: 0.0,
            solver: None,
            skew: None,
            reusable: None,
            restitution: None,
            held: Vec::new(),
            iterations: MAX_ITERATIONS,
            instant: false,
        }
    }

    // The state of a Newton iteration, passed on to `Body::respond`.
    #[allow(clippy::too_many_arguments)]
    fn respond(
        &self,
        nodes: &NodeStore,
        u: &NodeField,
        memory: &Memory,
        free: Option<&ElemField>,
        tangent: Option<Tangent>,
        lapse: f64,
        material: Option<&ElemField>,
    ) -> Result<Response> {
        match &self.structure {
            Structure::Body(body) => body.respond(nodes, u, memory, free, tangent, lapse, material),
            Structure::Matrix(k) => {
                let forces = multiply_elements(k, u)?;
                Ok(Response {
                    magnitude: norm(&forces),
                    rounding: 0.0,
                    forces,
                    stress: ElemField::default(),
                    memory: Memory::default(),
                    tangent: tangent.map(|_| combination(&[(1.0, k)])),
                    linear: true,
                    inverted: false,
                })
            }
        }
    }

    /// Loads that follow the structure displaced by `u`, whose stiffness goes to
    /// `tangent`.
    fn follow(
        &self,
        nodes: &NodeStore,
        u: &NodeField,
        action: &Action,
        mut tangent: Option<&mut Stiffness>,
    ) -> Result<NodeField> {
        let mut out = NodeField::new(Nature::Discrete);
        if action.following.is_empty() {
            return Ok(out);
        }
        if self.inertia.is_some() {
            return Err(Error::unsupported("chargement suiveur en dynamique"));
        }
        if !matches!(&self.structure, Structure::Body(b) if b.is_large()) {
            return Err(Error::operand("un chargement suiveur demande GRANDS_DEPLACEMENTS = VRAI"));
        }
        for (follower, factor) in &action.following {
            follower.act(nodes, u, *factor, &mut out, tangent.as_deref_mut())?;
        }
        Ok(out)
    }

    /// State at the first time, for given displacements and velocities. The
    /// first accelerations balance the forces, without which a sudden load
    /// would act late; a stop already reached takes its part of them.
    /// `imposed_rate` is the speed of the imposed values.
    pub fn start(
        &self,
        nodes: &NodeStore,
        time: f64,
        displacement: &NodeField,
        velocity: &NodeField,
        action: &Action,
        imposed_rate: &NodeField,
    ) -> Result<State> {
        let mut matrices = vec![&self.blocked];
        if let Structure::Matrix(k) = &self.structure {
            matrices.push(k);
        }
        if let Some(i) = &self.inertia {
            matrices.push(&i.mass);
            matrices.extend(&i.damping);
        }
        let empty = Model::default();
        let (model, memory) = match &self.structure {
            Structure::Body(body) => (body.model(), body.initial()),
            Structure::Matrix(_) => (&empty, Memory::default()),
        };
        let u = completed(displacement, model, &matrices);
        let v = completed(velocity, model, &matrices);
        let material = action.material.as_deref();
        let r = self.respond(nodes, &u, &memory, action.free_strain.as_ref(), None, 0.0, material)?;
        if r.inverted {
            return Err(Error::value(format!("deplacements initiaux : {INVERTED}")));
        }
        let (external, imposed) = split(&self.blocked, &action.load)?;
        let external = plus(&external, &self.follow(nodes, &u, action, None)?, 1.0);
        let mut resisting = r.forces;
        let mut acceleration = u.map(|_| 0.0);
        let mut multipliers = no_multipliers(&self.blocked);
        let mut inertial = acceleration.clone();
        if let Some(Inertia { mass, damping, .. }) = &self.inertia {
            if let Some(c) = damping {
                resisting = plus(&resisting, &multiply_elements(c, &v)?, 1.0);
            }
            // The conditions are read on accelerations: the bounds may open.
            let fixed = first_contacts(&self.blocked, (&u, &imposed), (&v, imposed_rate));
            let load = plus(&external, &resisting, -1.0);
            let solved = Solver::new(joined(combination(&[(1.0, mass)]), &fixed)).solve(nodes, &load, false);
            let (a, lambda) = separate(solved.map_err(|e| match e.kind {
                ErrorKind::SingularMatrix | ErrorKind::Operand => {
                    Error::new(e.kind, format!("acceleration initiale : masse incomplete. {}", e.message))
                }
                _ => e,
            })?);
            acceleration = plus(&acceleration, &a, 1.0);
            multipliers = plus(&multipliers, &lambda, 1.0);
            // By the balance: a nearly singular mass leaves few digits to `M a`.
            inertial = plus(&load, &reactions(&self.blocked, &multipliers)?, 1.0);
        }
        Ok(State {
            time,
            displacement: u,
            multipliers,
            velocity: v,
            acceleration,
            stress: matches!(self.structure, Structure::Body(_)).then_some(r.stress),
            memory: r.memory,
            inertial,
            resisting,
            external,
            energies: Energies::default(),
            resting: BTreeSet::new(),
            span: f64::INFINITY,
        })
    }

    /// Statics only: the state that balances `action`, reached from the
    /// unloaded structure by a proportional loading. `start` keeps its null
    /// displacements when they already balance the forces and meet the conditions
    /// exactly.
    pub fn settle(&mut self, nodes: &NodeStore, start: State, action: &Action) -> Result<State> {
        let (external, imposed) = split(&self.blocked, &action.load)?;
        let still = action.following.iter().all(|f| f.1 == 0.0)
            && norm(&plus(&external, &start.resisting, -1.0)) == 0.0;
        if still && meets(&self.blocked, &imposed, &start.displacement, None) {
            return Ok(start);
        }
        let memory = match &self.structure {
            Structure::Body(body) => body.initial(),
            Structure::Matrix(_) => Memory::default(),
        };
        // The share of the action stands for the time.
        let unloaded = State { time: 0.0, memory, ..start.clone() };
        let share = |s: f64| {
            Ok(Action {
                load: action.load.map(|v| v * s),
                free_strain: action.free_strain.as_ref().map(|f| f.map(|v| v * s)),
                material: action.material.clone(),
                following: action.following.iter().map(|(f, factor)| (f.clone(), factor * s)).collect(),
                rate: NodeField::default(),
            })
        };
        self.instant = true;
        let settled = self.advance(nodes, &unloaded, 1.0, &share);
        self.instant = false;
        let settled = settled.map_err(|e| {
            Error::new(
                e.kind,
                format!("equilibre au premier instant, t etant la part du chargement : {}", e.message),
            )
        })?;
        Ok(State { time: start.time, ..settled })
    }

    /// State at the time `to`. A step that does not converge is cut in two,
    /// then the cuts grow back.
    pub fn advance(
        &mut self,
        nodes: &NodeStore,
        from: &State,
        to: f64,
        actions: &dyn Fn(f64) -> Result<Action>,
    ) -> Result<State> {
        match self.restitution {
            Some(e) if self.inertia.is_some() && self.blocked.is_unilateral() => {
                self.advance_with_impacts(nodes, from, to, actions, e)
            }
            _ => self.advance_smooth(nodes, from, to, actions),
        }
    }

    fn advance_smooth(
        &mut self,
        nodes: &NodeStore,
        from: &State,
        to: f64,
        actions: &dyn Fn(f64) -> Result<Action>,
    ) -> Result<State> {
        let whole = to - from.time;
        let mut step = whole;
        let mut current = from.clone();
        loop {
            let last = current.time + step * (1.0 + 1e-9) >= to;
            let target = if last { to } else { current.time + step };
            let action = actions(target)?;
            let mut outcome = self.step(nodes, &current, target, &action, Tangent::Consistent)?;
            if matches!(outcome, Err(Failure::Diverged | Failure::Collapsed(_))) {
                // A tangent lost in its rounding may go unnoticed.
                if self.softens() {
                    outcome = self.step(nodes, &current, target, &action, Tangent::Secant)?;
                } else if self.only_flows_in_time() && self.is_convex() {
                    outcome = self.step(nodes, &current, target, &action, Tangent::Regular(ELASTIC_SHARE))?;
                }
            }
            match outcome {
                Ok(next) if last => return Ok(next),
                Ok(next) => {
                    current = next;
                    step *= 2.0;
                }
                Err(_) if step > whole * 0.5f64.powi(MAX_CUTS) => step *= 0.5,
                Err(failure) => {
                    let between = format!("entre t = {:E} et t = {target:E}", current.time);
                    return Err(Error::value(match failure {
                        Failure::Diverged => {
                            format!("pas de convergence {between} : chargement au-dela de la charge limite ?")
                        }
                        Failure::Inverted => format!("{between}, {INVERTED}"),
                        Failure::Collapsed(e) => format!("pas de convergence {between} : {}", e.message),
                    }));
                }
            }
        }
    }

    /// One implicit step, whose iterations begin with the stiffness `first`.
    fn step(
        &mut self,
        nodes: &NodeStore,
        from: &State,
        to: f64,
        action: &Action,
        first: Tangent,
    ) -> Result<std::result::Result<State, Failure>> {
        let dt = to - from.time;
        let (dead, imposed) = split(&self.blocked, &action.load)?;
        let free = action.free_strain.as_ref();
        let alpha = self.inertia.as_ref().map_or(0.0, |i| i.scheme.alpha);
        // Loads the scheme weighs, less the part of the resistance it takes at
        // the start of the step.
        let mut lasting = dead.map(|f| (1.0 + alpha) * f);
        if alpha != 0.0 {
            lasting = plus(&plus(&lasting, &from.external, -alpha), &from.resisting, alpha);
        }
        // Time the material creeps over, and time the tangent depends on.
        let lapse = if self.instant { 0.0 } else { dt };
        let creeps = matches!(&self.structure, Structure::Body(b) if b.creeps());
        let key = if self.inertia.is_some() {
            dt
        } else if creeps {
            lapse
        } else {
            0.0
        };
        // A matrix of a material that follows the temperature holds for one step.
        if action.material.is_some() || self.reusable.is_some_and(|k| !same_step(k, key)) {
            self.reusable = None;
        }
        let material = action.material.as_deref();
        let (mut u, mut multipliers) = (from.displacement.clone(), from.multipliers.clone());
        // Kept apart from `u`, whose rounding a short step would amplify.
        let mut moved = u.map(|_| 0.0);
        let rest = REST * extent(nodes, &u);
        let travel = self.restitution.map(|_| impact::travel(&self.blocked, &imposed, from, dt));
        let secant = first == Tangent::Secant;
        let mut elastic_share = if let Tangent::Regular(share) = first { share } else { 0.0 };
        // A singular tangent spends an iteration without moving anything.
        let mut solved = false;
        // State that only the rounding of the forces keeps from the balance asked for.
        let mut rounded: Option<State> = None;
        for iteration in 0..=if secant { MAX_SECANT_ITERATIONS } else { self.iterations } {
            let wanted = match elastic_share {
                _ if secant => Tangent::Secant,
                0.0 => Tangent::Consistent,
                share => Tangent::Regular(share),
            };
            let mut r = self.respond(
                nodes,
                &u,
                &from.memory,
                free,
                self.reusable.is_none().then_some(wanted),
                lapse,
                material,
            )?;
            if !r.linear && self.reusable.take().is_some() {
                r = self.respond(nodes, &u, &from.memory, free, Some(wanted), lapse, material)?;
            }
            let following = match self.follow(nodes, &u, action, r.tangent.as_mut()) {
                // An iteration may go too far: a shorter step may not.
                Err(e) if e.kind == ErrorKind::Value => return Ok(Err(Failure::Collapsed(e))),
                other => other?,
            };
            let applied = plus(&lasting, &following, 1.0);
            let mut resisting = r.forces;
            let mut balance = applied.clone();
            let mut size = norm(&applied).max(r.magnitude);
            let (mut acceleration, mut velocity) = (from.acceleration.clone(), from.velocity.clone());
            let mut inertial = from.inertial.clone();
            if let Some(Inertia { mass, damping, scheme }) = &self.inertia {
                (acceleration, velocity, inertial) = scheme.motion(mass, from, &moved, dt)?;
                if let Some(c) = damping {
                    resisting = plus(&resisting, &multiply_elements(c, &velocity)?, 1.0);
                }
                size = size.max(norm(&inertial));
                balance = plus(&balance, &inertial, -1.0);
            }
            balance = plus(&balance, &resisting, -(1.0 + alpha));
            let supports = reactions(&self.blocked, &multipliers)?;
            let residual = norm(&plus(&balance, &supports, 1.0));
            if !residual.is_finite() {
                return Ok(Err(Failure::Diverged));
            }
            // An iteration thrown far away meets huge forces: they must not make
            // the unbalance of the next ones look small.
            let reference = match elastic_share {
                0.0 => self.reference.max(size).max(norm(&supports)),
                _ => self.reference,
            };
            // The balance of forces says nothing of the imposed values: they
            // act through the move of a solution only.
            let exact = residual <= self.precision * reference;
            // Rounding excuses no part of a load: it could be all of it.
            let excused = residual <= r.rounding && norm(&applied) == 0.0;
            let balanced = solved && (exact || excused) && meets(&self.blocked, &imposed, &u, Some(rest));
            if balanced || iteration == 0 {
                self.reference = reference;
            }
            if !balanced && rounded.is_some() {
                return Ok(rounded.ok_or(Failure::Diverged));
            }
            if balanced {
                if r.inverted {
                    return Ok(Err(Failure::Inverted));
                }
                let external = plus(&dead, &following, 1.0);
                let energies = match &self.inertia {
                    Some(i) => {
                        let ends = [(from, &from.resisting, &from.velocity), (from, &resisting, &velocity)];
                        let supports = [reactions(&self.blocked, &from.multipliers)?, supports];
                        let loads = [&from.external, &external];
                        from.energies.after(
                            i.damping.as_ref(),
                            &moved,
                            ends.map(|e| (e.1, e.2)),
                            loads,
                            &supports,
                        )?
                    }
                    None => from.energies,
                };
                let state = State {
                    time: to,
                    displacement: u.clone(),
                    multipliers: multipliers.clone(),
                    velocity,
                    acceleration,
                    stress: matches!(self.structure, Structure::Body(_)).then_some(r.stress),
                    memory: r.memory,
                    inertial,
                    resisting,
                    external,
                    energies,
                    resting: from.resting.clone(),
                    span: dt,
                };
                if exact || rounded.is_some() {
                    return Ok(Ok(state));
                }
                // One more iteration brings what it can: a vanishing tangent may
                // also throw it away.
                rounded = Some(state);
            }
            if let Some(tangent) = &r.tangent {
                let elements = self.effective(tangent, dt, alpha);
                // The search of the contacts needs a symmetric matrix: there the
                // iterations do without the rest, and take more of them.
                self.skew = if self.blocked.is_unilateral() { None } else { skew_part(&elements) };
                let matrix = joined(elements, &self.blocked);
                self.solver = Some(Solver::new(matrix).starting_from(self.solver.as_ref()));
                self.reusable = r.linear.then_some(key);
            }
            let Some(solver) = &mut self.solver else { return Ok(Err(Failure::Diverged)) };
            let load = match &travel {
                Some(travel) => with_gaps(&self.blocked, &balance, travel, &moved),
                None => with_gaps(&self.blocked, &balance, &imposed, &u),
            };
            let solution = match &self.skew {
                Some(skew) => skew::solve(solver, skew, nodes, &load),
                None => solver.solve(nodes, &load, false),
            };
            match solution {
                Ok(solution) => {
                    // Until a solve of this step, a gap may be a new imposed
                    // value, that a shortened move would lose.
                    let rounding = solved.then_some(rest);
                    solved = true;
                    let (mut du, lambda) = separate(solution);
                    let share = elastic_share;
                    if share > 0.0 && self.only_flows_in_time() {
                        elastic_share = (share * FADING).max(LEAST_SHARE);
                    }
                    // Such a move may go much too far. The energy whose slope is
                    // the unbalance is convex: it has one minimum along the move.
                    if share > 0.0 && meets(&self.blocked, &imposed, &u, rounding) {
                        let share = reach(
                            |s| {
                                let r = self.respond(
                                    nodes,
                                    &plus(&u, &du, s),
                                    &from.memory,
                                    free,
                                    None,
                                    lapse,
                                    material,
                                )?;
                                Ok(work(&du, &plus(&applied, &r.forces, -1.0)))
                            },
                            self.only_flows_in_time(),
                        )?;
                        du = du.map(|v| share * v);
                    }
                    moved = plus(&moved, &du, 1.0);
                    u = plus(&from.displacement, &moved, 1.0);
                    multipliers = plus(&no_multipliers(&self.blocked), &lambda, 1.0);
                }
                Err(e) if e.kind == ErrorKind::SingularMatrix && rounded.is_some() => {
                    return Ok(rounded.ok_or(Failure::Collapsed(e)));
                }
                Err(e)
                    if e.kind == ErrorKind::SingularMatrix
                        && !r.linear
                        && elastic_share == 0.0
                        && self.is_convex() =>
                {
                    elastic_share = ELASTIC_SHARE;
                }
                Err(e) if e.kind == ErrorKind::SingularMatrix && !r.linear => {
                    return Ok(Err(Failure::Diverged));
                }
                Err(e) => return Err(e),
            }
        }
        Ok(Err(Failure::Diverged))
    }

    fn only_flows_in_time(&self) -> bool {
        matches!(&self.structure, Structure::Body(b) if b.only_flows_in_time())
    }

    fn softens(&self) -> bool {
        matches!(&self.structure, Structure::Body(b) if b.softens())
    }

    /// Whether each step minimises a convex energy: statics of materials that
    /// neither soften nor recover, in small displacements.
    fn is_convex(&self) -> bool {
        self.inertia.is_none()
            && !self.softens()
            && matches!(&self.structure, Structure::Body(b) if !b.is_large() && !b.recovers())
    }

    fn effective(&self, tangent: &Stiffness, dt: f64, alpha: f64) -> Stiffness {
        let Some(Inertia { mass, damping, scheme: Newmark { beta, gamma, .. } }) = &self.inertia else {
            return combination(&[(1.0, tangent)]);
        };
        let mut terms = vec![(1.0 + alpha, tangent), (1.0 / (beta * dt * dt), mass)];
        terms.extend(damping.iter().map(|c| ((1.0 + alpha) * gamma / (beta * dt), c)));
        combination(&terms)
    }
}

/// Displacement, velocity and acceleration of `m (x'' + 2 z w x' + w^2 x) = f`
/// from rest, at each step of the average acceleration scheme. As in `VIBR`,
/// the frequency has the sign of `w^2`: a negative one is a mode that diverges,
/// for which a reduced damping `z` means nothing.
pub fn oscillator(mass: f64, frequency: f64, damping: f64, forces: &[f64], dt: f64) -> Result<Vec<[f64; 3]>> {
    let (c, k) = (2.0 * damping * (2.0 * PI * frequency), eigenvalue(frequency));
    if k < 0.0 && damping != 0.0 {
        return Err(Error::value(format!(
            "FREQUENCE = {frequency} : pas d'amortissement reduit pour un mode instable (w2 < 0)"
        )));
    }
    // The scheme turns the growth of an unstable mode into alternating signs
    // from |w| dt = 2 on, where this vanishes but for rounding.
    if 1.0 + 0.25 * k * dt * dt <= 1e-12 {
        return Err(Error::value(format!(
            "FREQUENCE = {frequency} : mode instable, il faut un pas de temps inferieur a {:E}",
            1.0 / (PI * frequency.abs())
        )));
    }
    let mut out: Vec<[f64; 3]> = Vec::with_capacity(forces.len());
    for f in forces {
        let next = match out.last() {
            None => [0.0, 0.0, f / mass],
            Some(&[x, v, a]) => {
                // By the displacement: a light mass has accelerations in whose
                // rounding it would be lost.
                let push = f / mass + a + 4.0 * v / dt + c * v - k * x;
                let dx = push / (4.0 / (dt * dt) + 2.0 * c / dt + k);
                let (x1, v1) = (x + dx, 2.0 * dx / dt - v);
                [x1, v1, f / mass - c * v1 - k * x1]
            }
        };
        out.push(next);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gibiane_core::{Behaviour, ElemKind, FieldZone, ModelZone, Physics, Points, Space, Zone};

    const AXES: [&str; 3] = ["UX", "UY", "UZ"];

    /// A viscoplastic bar, square or cube of unit size, without a threshold, and
    /// the positions of its nodes.
    fn part(space: Space, young: f64) -> (NodeStore, Vec<NodeId>, Vec<[f64; 3]>, Body) {
        let square = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let (kind, corners, physics) = match space {
            Space::Line => (ElemKind::Seg2, square[..2].to_vec(), Physics::Bar),
            Space::Solid => {
                let top = square.map(|[x, y, _]| [x, y, 1.0]);
                (ElemKind::Cub8, [square, top].concat(), Physics::Elastic)
            }
            _ => (ElemKind::Qua4, square.to_vec(), Physics::Elastic),
        };
        let mut nodes = NodeStore::default();
        let ids: Vec<NodeId> = corners.iter().map(|x| nodes.add(*x, 0.0).unwrap()).collect();
        let support = Rc::new(Zone::new(kind, "DEFA", ids.clone()));
        let behaviour = Behaviour::ViscoplasticPerfect;
        let model =
            Model { zones: vec![ModelZone { behaviour, ..ModelZone::new(support.clone(), physics, space) }] };
        let mut values = FieldZone::new(support, Points::Constant, 1);
        let given = [("YOUN", young), ("NU", 0.3), ("SIGY", 0.0), ("K", 20.0), ("N", 0.25), ("SECT", 1.0)];
        values.comps = given.iter().map(|(name, v)| ((*name).to_owned(), vec![*v])).collect();
        let material = ElemField { zones: vec![values], subtype: "CARACTERISTIQUES".to_owned() };
        (nodes, ids, corners, Body::new(&model, material, false).unwrap())
    }

    /// The rounding allowed on the forces comes from strains only: no shift, however
    /// long, and no small rotation makes an unbalanced force look like rounding.
    #[test]
    fn rigid_motions_allow_no_unbalance() {
        for space in [Space::Line, Space::PlaneStress, Space::PlaneStrain, Space::Solid] {
            let (nodes, ids, corners, body) = part(space, 1e12);
            let dim = space.dim();
            let rounding = |of: &dyn Fn([f64; 3]) -> [f64; 3]| {
                let mut u = NodeField::default();
                for (n, x) in ids.iter().zip(&corners) {
                    (0..dim).for_each(|i| u.accumulate(AXES[i], *n, of(*x)[i]));
                }
                body.respond(&nodes, &u, &body.initial(), None, None, 1.0, None).unwrap().rounding
            };
            let strained = rounding(&|x| [1e-3 * x[0], 0.0, 0.0]);
            assert!(strained > 1e-7, "{space:?}: {strained:e}");
            for shift in [1e-3, 1.0, 1e6] {
                let moved = rounding(&|_| [shift; 3]);
                assert!(moved <= 1e-12 * strained * shift.max(1.0), "{space:?} {shift}: {moved:e}");
                // Exactly representable, the strain stays the same after the shift.
                let both = rounding(&|x| [shift + x[0] / 1024.0, shift, shift]);
                let alone = rounding(&|x| [x[0] / 1024.0, 0.0, 0.0]);
                assert!((both / alone - 1.0).abs() < 1e-6, "{space:?} {shift}: {both:e} {alone:e}");
            }
            if dim > 1 {
                let turned = rounding(&|x| [-1e-2 * x[1], 1e-2 * x[0], 0.0]);
                assert!(turned <= 1e-12 * strained, "{space:?}: {turned:e}");
            }
        }
    }

    /// The bar pulled by `force` once its left end has moved by `shift`.
    fn pulled(iterations: usize, shift: f64, force: f64) -> Result<State> {
        let (mut nodes, ids, _, body) = part(Space::Line, 1e12);
        let multiplier = nodes.add([0.0; 3], 0.0).unwrap();
        let held = Constraint { terms: vec![(ids[0], "UX", 1.0)], multiplier, sense: Sense::Equal };
        let blocked = Stiffness::single(StiffBlock::Constraints(vec![held]), Default::default());
        let mut mechanics = Mechanics::new(Structure::Body(body), blocked, None, 1e-6);
        mechanics.iterations = iterations;
        let action = |t: f64| {
            let mut load = NodeField::new(Nature::Discrete);
            load.accumulate("FX", ids[1], t * force);
            load.accumulate(MULTIPLIER_DUAL, multiplier, t * shift);
            Ok(Action { load, ..Action::default() })
        };
        let rest = NodeField::default();
        let start = mechanics.start(&nodes, 0.0, &rest, &rest, &action(0.0)?, &rest)?;
        mechanics.advance(&nodes, &start, 1.0, &action)
    }

    /// One iteration leaves this step far from its balance: it is refused, not
    /// taken for rounding.
    #[test]
    fn too_few_iterations_are_refused() {
        for shift in [0.0, 1e-3, 1.0, 1e3] {
            let e = pulled(1, shift, 1e-6).err().expect("one iteration");
            assert!(e.message.contains("pas de convergence"), "{shift}: {}", e.message);
            let state = pulled(MAX_ITERATIONS, shift, 1e-6).unwrap();
            let (left, right) = state
                .displacement
                .comp("UX")
                .map(|c| {
                    let v: Vec<f64> = c.values().copied().collect();
                    (v[0], v[1])
                })
                .unwrap();
            assert!((right - left - (1e-6f64 / 20.0).powf(0.25)).abs() < 1e-8, "{shift}: {left} {right}");
        }
    }
}
