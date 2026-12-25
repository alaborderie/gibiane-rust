//! Steps that a linear structure in motion allows.
//!
//! On a solution `x exp(l t)` of `M u'' + C u' + K u = 0`, the average
//! acceleration scheme multiplies by `(1 + l dt / 2) / (1 - l dt / 2)` at each
//! step. It is stable whatever the step when nothing grows. But once the growth
//! rate `Re l` reaches `s = 2 / dt`, a growing solution comes out with
//! alternating signs, and grows less as the step increases.
//!
//! With `l = s + v`, the question is whether some `v` has a positive real part in
//! `(v^2 M + v D + A) x = 0`, with `D = 2 s M + C` and `A = s^2 M + s C + K`, the
//! matrix that each step solves. `M` has no negative eigenvalue. The unknowns that
//! no term of the matrices nor of the conditions couples make blocks, each with
//! its own answer, on the displacements that the conditions allow:
//!
//! - For a real `v`, each change of the number of negative eigenvalues of that
//!   matrix is a solution. So a count that differs at any larger rate, even with
//!   the matrices moved by their rounding, proves a growth.
//! - When `D` has no negative eigenvalue there is no other growth, and the count
//!   never increases with `v`. It never goes under that of the stiffness on the
//!   unknowns that have neither mass nor damping: these follow the others in
//!   equilibrium. A count at that value proves that nothing grows.
//! - Else only the values of `l` tell. They are computed thrice, from
//!   different matrices: what separates the results is their error. How many are
//!   finite is known exactly, so that a very large one is not taken for one of
//!   those at infinity, that the conditions and the missing masses bring.
//!
//! No rate is ever supposed to be the largest. A step passes only when each block
//! is shown to be stable. A computation that fails, or whose error reaches `s`,
//! refuses the step as not verifiable.
//!
//! Each coefficient of `K`, `C` and `M` is first the exact sum of the terms given
//! for it, in any order: terms that cancel hide nothing. The scheme must then move
//! the same matrices, those of [`crate::without_cancellation`]. Numbers written in
//! the data cancel before, in [`crate::with_exact_scales`]. A computed term counts
//! as its double, but where its error could change what is left of a mass, or
//! of `s^2 M + s C + K`, the matrices are refused: nobody knows what they are.
//!
//! An element of `M` or `C` whose eigenvalues are positive up to its own rounding
//! is taken as positive. So a skew damper is, though its terms are rounded, while
//! a small damping of its own is never taken for the rounding of another one.
//!
//! Limits that remain:
//! - The values of `l` take a dense matrix. A block that needs them and has more
//!   than `MAX_STATES` displacements and velocities, all coupled, is refused.
//! - From `MAX_PRECISE` states on, they only have the double precision: such a
//!   block is refused when its largest rate is so far beyond `s` that rounding
//!   hides the answer.
//! - A rate over `BLURRED` times what the rows of the matrices give comes from
//!   terms that cancel almost to their rounding. It may be an infinite one, and
//!   the step is refused as not verifiable.
//! - The number of finite rates of a large block whose damping or mass is
//!   singular may take too long to prove: the step is refused as not verifiable.
//! - Only terms that are exactly zero uncouple: a coupling left by rounding keeps
//!   two parts in the same block.
//! - A pivot under 1e-13 of its row counts as zero, hence a step within about
//!   1e-13 of the limit, in relative value, is on it.

use crate::algebra::without_cancellation;
use crate::dd::{Dd, Real};
use crate::eigen::eigenvalues;
use crate::ldlt::{Ldlt, SingularAt};
use crate::modular::{exact_terms, finite_solutions, same_place};
use crate::solve::{MAX_ERROR as MAX_ROUNDED, System, need_symmetric};
use crate::sparse::Csr;
use gibiane_core::matrix::{ElementBlock, MULTIPLIER, StiffBlock};
use gibiane_core::{Decimal, Error, NodeStore, Real as Scale, Result, Sense, Stiffness};
use std::cell::OnceCell;
use std::collections::HashSet;
use std::rc::Rc;

type Triplet = (usize, usize, f64);

/// Part of its row under which a value may be due to rounding.
const ROUNDING: f64 = 1e-14;

/// Stiffness that settles what only an open stop holds, relative to its row.
const NEUTRAL: f64 = 1e-10;

/// Growth beyond `s`, relative to it, that the test on `D` lets through.
const HIDDEN: f64 = 1e-9;

/// Relative distance to `s` under which a rate is on the limit, not beyond.
const ON_LIMIT: f64 = 1e-13;

/// Largest error of a rate on the limit, relative to `s`.
const MAX_ERROR: f64 = 1e-9;

/// Rates beyond this many times those of the rows are not told from infinite ones.
const BLURRED: f64 = 1e12;

/// Most displacements and velocities of a block for which `l` is computed.
const MAX_STATES: usize = 1200;

/// Most of them for which it is in double-double precision.
const MAX_PRECISE: usize = 120;

/// Refuses a step `dt` of the average acceleration scheme that turns a growth
/// into alternating signs. The bounds of `blocked` count as open: a coarse step
/// otherwise has several answers, one per state of contact.
pub fn check_step(
    nodes: &NodeStore,
    stiffness: &Stiffness,
    blocked: &Stiffness,
    mass: &Stiffness,
    damping: Option<&Stiffness>,
    dt: f64,
) -> Result<()> {
    let none = Stiffness::default();
    for matrix in [stiffness, mass, damping.unwrap_or(&none)] {
        need_symmetric(matrix, "integration en temps")?;
    }
    let rounded = Rounded::new(blocked, [stiffness, mass, damping.unwrap_or(&none)], dt)?;
    let s = 2.0 / dt;
    let factors = [1.0, s * s, s];
    rounded.check_given(nodes, factors)?;
    let motion = Motion::new(stiffness, blocked, mass, damping)?;
    let n = match motion.unresolved(nodes, dt)? {
        // An unstable step is told as such, even when its matrix nearly vanishes.
        Growths::Count(0) => return rounded.check_step(nodes, factors),
        Growths::Count(n) => n,
        Growths::Unknown(why) => {
            return Err(Error::unsupported(format!(
                "stabilite non verifiable au pas {dt:E}, {why}. \
                 Un pas plus court peut suffire"
            )));
        }
    };
    let mut advice = String::new();
    for k in 1..=40 {
        let shorter = dt * 0.5f64.powi(k);
        if matches!(motion.unresolved(nodes, shorter), Ok(Growths::Count(0))) {
            advice = format!(", par exemple {shorter:E}");
            break;
        }
    }
    Err(Error::value(format!(
        "structure instable, {n} mode(s) croissent trop vite pour le pas {dt:E} : \
         il faut un pas de temps inferieur a 2 / (taux de croissance){advice}"
    )))
}

/// `K`, `M` and `C`, with what rounding may change in them: in the terms computed
/// before, and in the coefficients that the scheme adds up.
struct Rounded {
    system: System,
    values: [Vec<Triplet>; 3],
    errors: [Vec<Triplet>; 3],
}

impl Rounded {
    fn new(blocked: &Stiffness, matrices: [&Stiffness; 3], dt: f64) -> Result<Self> {
        let [k, m, c] = matrices;
        let moved = [without_cancellation(k)?, without_cancellation(m)?, without_cancellation(c)?];
        let all = [k, m, c, &moved[0], &moved[1], &moved[2]];
        // A bound counts as holding its own.
        let (system, values) = System::with_active(&blocked.with_sense(Sense::Equal), &[], all)?;
        let multipliers: Vec<bool> = system.names().map(|name| name == MULTIPLIER).collect();
        let fixed = drop_fixed(&mut system.conditions().to_vec(), &multipliers);
        let moving = |mut all: Vec<Triplet>| {
            all.retain(|t| !fixed[t.0] && !fixed[t.1]);
            all
        };
        // The factors of `M` and `C` in a step are exact for a power of two.
        let factor = if dt.to_bits() << 12 == 0 { 0.0 } else { 4.0 * f64::EPSILON };
        let sized = |t: &Triplet, e: f64| (t.0, t.1, e * t.2.abs());
        let errors = |matrix: &Stiffness, given: &[Triplet], moved: &[Triplet], factor: f64| {
            let from_scales = matrix.elements().flat_map(|b| {
                let (scale, relative) = (scale_error(b.scale), b.error + factor);
                // The error of a scale may have no bound.
                b.unit.iter().map(move |u| (if *u == 0.0 { 0.0 } else { u.abs() * scale }, relative))
            });
            let with_scale = |(t, (scale, e)): (&Triplet, (f64, f64))| (t.0, t.1, scale + e * t.2.abs());
            let mut out: Vec<Triplet> = given.iter().zip(from_scales).map(with_scale).collect();
            out.extend(moved.iter().map(|t| sized(t, 0.5 * f64::EPSILON)));
            moving(out)
        };
        let [vk, vm, vc, sk, sm, sc] = values;
        let errors = [errors(k, &vk, &sk, 0.0), errors(m, &vm, &sm, factor), errors(c, &vc, &sc, factor)];
        Ok(Self { system, values: [vk, vm, vc].map(moving), errors })
    }

    /// The matrices times `factors`, on the same places.
    fn sum(parts: &[Vec<Triplet>; 3], factors: [f64; 3]) -> Vec<Triplet> {
        let scaled = parts.iter().zip(factors).filter(|p| p.1 != 0.0);
        scaled.flat_map(|(part, k)| part.iter().map(move |t| (t.0, t.1, k * t.2))).collect()
    }

    /// Exact sum of the terms at each place, rounded once.
    fn left(terms: Vec<Triplet>) -> Vec<Triplet> {
        let mut left = exact_terms(terms);
        // The first of the terms at a place is their rounded sum.
        left.dedup_by(|b, a| same_place(a, b));
        left
    }

    /// Coefficients that rounding may change by more than [`MAX_ROUNDED`] of the
    /// `rows` where they stand, with this error.
    fn doubtful(&self, rows: &[f64], factors: [f64; 3]) -> Vec<Triplet> {
        let mut errors = Self::sum(&self.errors, factors);
        errors.sort_by_key(|t| (t.0, t.1));
        let total = |group: &[Triplet]| (group[0].0, group[0].1, group.iter().map(|t| t.2).sum::<f64>());
        let mut out: Vec<Triplet> = errors.chunk_by(same_place).map(total).collect();
        out.retain(|&(i, j, error)| error > MAX_ROUNDED * rows[i].sqrt() * rows[j].sqrt());
        out
    }

    /// Refuses matrices of which one, by itself, is not known.
    fn check_given(&self, nodes: &NodeStore, factors: [f64; 3]) -> Result<()> {
        let [k, m, c] = [0, 1, 2].map(|p| {
            let rows = largest_by_row(self.system.len(), &Self::left(self.values[p].clone()));
            rows.into_iter().map(|r| factors[p] * r).collect::<Vec<f64>>()
        });
        let sums: Vec<f64> = (0..self.system.len()).map(|i| k[i] + m[i] + c[i]).collect();
        self.refuse(nodes, "une masse", &self.doubtful(&m, [0.0, factors[1], 0.0]))?;
        self.refuse(nodes, "la matrice d'un pas", &self.doubtful(&sums, factors))
    }

    /// Refuses the matrix that each step solves when `K`, `M` and `C` cancel each
    /// other up to their rounding. A condition may still hold an unknown on which
    /// nothing else is left: the doubtful coefficients then count for nothing, even
    /// `1 / MAX_ROUNDED` times larger.
    fn check_step(&self, nodes: &NodeStore, factors: [f64; 3]) -> Result<()> {
        let left = Self::left(Self::sum(&self.values, factors));
        let doubtful = self.doubtful(&largest_by_row(self.system.len(), &left), factors);
        if doubtful.is_empty() {
            return Ok(());
        }
        let count = |sign: f64| -> Result<Option<usize>> {
            let shift = doubtful.iter().map(|t| (t.0, t.0, sign * t.2 / MAX_ROUNDED));
            let matrix = self.system.matrix(left.iter().copied().chain(shift))?;
            Ok(Ldlt::new(&matrix)?.ok().map(|f| f.negatives()))
        };
        let least = count(-1.0)?;
        if least.is_some() && least == count(1.0)? {
            return Ok(());
        }
        self.refuse(nodes, "la matrice d'un pas", &doubtful)
    }

    fn refuse(&self, nodes: &NodeStore, what: &str, doubtful: &[Triplet]) -> Result<()> {
        let Some(&(i, ..)) = doubtful.first() else { return Ok(()) };
        let (node, name) = self.system.unknown(i);
        let [x, y, z] = nodes.xyz(node);
        Err(Error::value(format!(
            "{what} ne se distingue pas de l'arrondi des termes qui s'y annulent : inconnue {name} au \
             point ({x}, {y}, {z}). Ecrire les termes calcules en nombres decimaux, retirer ceux qui \
             se compensent, ou changer le pas"
        )))
    }
}

/// Bound on the error of the double of a scale: for a written number, what this
/// double leaves of it.
fn scale_error(scale: Scale) -> f64 {
    match scale.base() {
        None => Decimal::sum_and_rest(&[scale.scale()]).1.abs(),
        Some(_) => scale.estimate().1,
    }
}

/// Growing solutions that a step cannot follow.
enum Growths {
    /// How many are known, zero only when there is none.
    Count(usize),
    /// Why the answer stays open.
    Unknown(String),
}

struct Motion {
    system: System,
    /// Those that have a mass or a damping: nothing else moves by itself.
    blocks: Vec<Block>,
}

impl Motion {
    fn new(
        stiffness: &Stiffness,
        blocked: &Stiffness,
        mass: &Stiffness,
        damping: Option<&Stiffness>,
    ) -> Result<Self> {
        let none = Stiffness::default();
        let damping = damping.unwrap_or(&none);
        let (light, active) = (not_positive(mass), not_positive(damping));
        let (system, values) =
            System::with_active(blocked, &[], [stiffness, mass, damping, &light, &active])?;
        let [stiffness, mass, damping, light, active] = values.map(exact_terms);
        let conditions = exact_terms(system.conditions().to_vec());
        let multipliers: Vec<bool> = system.names().map(|name| name == MULTIPLIER).collect();
        let mut blocks = split([stiffness, mass, damping, light, active, conditions], &multipliers);
        for block in &mut blocks {
            block.check_mass()?;
            block.hold_loose(blocked.is_unilateral())?;
        }
        Ok(Self { system, blocks })
    }

    fn unresolved(&self, nodes: &NodeStore, dt: f64) -> Result<Growths> {
        let (mut count, mut unknown) = (0, None);
        for block in &self.blocks {
            match block.unresolved(2.0 / dt)? {
                Ok(Growths::Count(n)) => count += n,
                Ok(Growths::Unknown(why)) => unknown = Some(why),
                Err(SingularAt(at)) => return Err(self.system.singular(nodes, block.unknowns[at])),
            }
        }
        Ok(unknown.filter(|_| count == 0).map_or(Growths::Count(count), Growths::Unknown))
    }
}

/// The blocks of `matrix` with an element that has a negative eigenvalue.
fn not_positive(matrix: &Stiffness) -> Stiffness {
    let keep = |b: &&Rc<StiffBlock>| matches!(&***b, StiffBlock::Elements(e) if !is_positive(e));
    Stiffness { blocks: matrix.blocks.iter().filter(keep).cloned().collect(), kind: matrix.kind }
}

/// Whether no element has a negative eigenvalue beyond its rounding, once its
/// unknowns have the same scale: Cholesky's factorisation of each one.
fn is_positive(block: &ElementBlock) -> bool {
    let n = block.dofs.len();
    let rounding = 8.0 * n as f64 * f64::EPSILON;
    n > 0
        && block.data().chunks_exact(n * n).all(|e| {
            let scale: Vec<f64> = (0..n).map(|i| e[i * n + i].sqrt()).collect();
            let mut l = vec![0.0; n * n];
            (0..n).all(|i| {
                if scale[i] == 0.0 {
                    return (0..n).all(|j| e[i * n + j] == 0.0 && e[j * n + i] == 0.0);
                }
                for j in (0..=i).filter(|&j| scale[j] != 0.0) {
                    let term = (0.5 * e[i * n + j] + 0.5 * e[j * n + i]) / scale[i] / scale[j];
                    let sum: f64 = (0..j).map(|k| l[i * n + k] * l[j * n + k]).sum();
                    l[i * n + j] = if i > j {
                        (term - sum) / l[j * n + j]
                    } else if term + rounding > sum {
                        (term + rounding - sum).sqrt()
                    } else {
                        return false;
                    };
                }
                true
            })
        })
}

/// Parts of the stiffness, mass, damping and conditions that no term couples, for
/// those with a mass or a damping. An unknown held at zero couples nothing: parts
/// that only share a support are apart.
fn split(mut all: [Vec<Triplet>; 6], multipliers: &[bool]) -> Vec<Block> {
    let n = multipliers.len();
    // Each unknown points to another one of its block, or to itself.
    let mut parent: Vec<usize> = (0..n).collect();
    let root = |parent: &mut Vec<usize>, mut i: usize| {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    };
    let fixed = drop_fixed(&mut all[5], multipliers);
    all.iter_mut().for_each(|t| t.retain(|t| !fixed[t.0] && !fixed[t.1]));
    for &(i, j, _) in all.iter().flatten() {
        let (a, b) = (root(&mut parent, i), root(&mut parent, j));
        parent[a.max(b)] = a.min(b);
    }
    let mut moves = vec![false; n];
    all[1].iter().chain(&all[2]).for_each(|t| moves[root(&mut parent, t.0)] = true);
    let (mut blocks, mut rank, mut home) = (Vec::<Block>::new(), vec![0; n], vec![None; n]);
    for i in 0..n {
        let first = root(&mut parent, i);
        if !moves[first] {
            continue;
        }
        let b = *home[first].get_or_insert(blocks.len());
        if b == blocks.len() {
            blocks.push(Block::default());
        }
        home[i] = Some(b);
        rank[i] = blocks[b].unknowns.len();
        blocks[b].unknowns.push(i);
        blocks[b].multipliers.push(multipliers[i]);
    }
    let [stiffness, mass, damping, light, active, conditions] = all;
    let mut share = |all: Vec<Triplet>, part: fn(&mut Block) -> &mut Vec<Triplet>| {
        for (i, j, v) in all {
            if let Some(b) = home[i] {
                part(&mut blocks[b]).push((rank[i], rank[j], v));
            }
        }
    };
    share(stiffness, |b| &mut b.stiffness);
    share(mass, |b| &mut b.mass);
    share(damping, |b| &mut b.damping);
    share(light, |b| &mut b.light);
    share(active, |b| &mut b.active);
    share(conditions, |b| &mut b.conditions);
    blocks
}

/// Finds the unknowns that a condition holds at zero, once those of the other
/// conditions are gone, together with the multipliers of these conditions.
fn drop_fixed(conditions: &mut Vec<Triplet>, multipliers: &[bool]) -> Vec<bool> {
    let mut fixed = vec![false; multipliers.len()];
    loop {
        conditions.retain(|t| !fixed[t.0] && !fixed[t.1]);
        let mut bound = vec![(0, 0); multipliers.len()];
        for &(i, j, _) in conditions.iter().filter(|t| multipliers[t.0] && t.0 != t.1) {
            bound[i] = (bound[i].0 + 1, j);
        }
        let before = fixed.iter().filter(|f| **f).count();
        for (i, _) in bound.iter().enumerate().filter(|(_, b)| b.0 == 1) {
            if !fixed[bound[i].1] {
                (fixed[i], fixed[bound[i].1]) = (true, true);
            }
        }
        if fixed.iter().filter(|f| **f).count() == before {
            return fixed;
        }
    }
}

/// Computed rate, real and imaginary part, and estimate of its error.
struct Rate {
    real: f64,
    imaginary: f64,
    error: f64,
}

#[derive(Default)]
struct Block {
    /// Ranks in the whole system.
    unknowns: Vec<usize>,
    multipliers: Vec<bool>,
    stiffness: Vec<Triplet>,
    mass: Vec<Triplet>,
    damping: Vec<Triplet>,
    /// Elements of the mass and of the damping that are not positive.
    light: Vec<Triplet>,
    active: Vec<Triplet>,
    conditions: Vec<Triplet>,
    /// Whether nothing holds some unknown, whatever the rate.
    singular: bool,
    /// Whether the mass may be negative by its rounding only.
    doubtful_mass: bool,
    /// Counts of `negatives` that hold beyond the rounding of the matrices, for
    /// larger and larger rates.
    counts: OnceCell<Vec<(f64, usize)>>,
    /// All the rates, or why they are unknown. No step changes them.
    rates: OnceCell<std::result::Result<Vec<Rate>, String>>,
}

impl Block {
    fn len(&self) -> usize {
        self.unknowns.len()
    }

    /// Largest term of each row of the stiffness, mass and damping.
    fn rows(&self) -> [Vec<f64>; 3] {
        [&self.stiffness, &self.mass, &self.damping].map(|t| largest_by_row(self.len(), t))
    }

    /// Refuses a mass with a negative eigenvalue.
    fn check_mass(&mut self) -> Result<()> {
        if self.light.is_empty() || self.is_positive(&[(1.0, &self.mass)])? {
            return Ok(());
        }
        let mass = largest_by_row(self.len(), &self.mass);
        let largest = mass.iter().fold(0.0, |m: f64, v| m.max(*v));
        let shift: Vec<f64> = self.over(&mass, |m| ROUNDING * if m > 0.0 { m } else { largest });
        if self.negatives(&[(1.0, &self.mass)], &shift)?.is_ok_and(|n| n == 0) {
            self.doubtful_mass = true;
            return Ok(());
        }
        Err(Error::value("la matrice de masse n'est pas positive"))
    }

    /// With `bounds`, some massless unknowns may have nothing but a stop to hold
    /// them. They follow the others, so a stiffness too small to be felt settles
    /// them.
    fn hold_loose(&mut self, bounds: bool) -> Result<()> {
        if self.is_regular()? {
            return Ok(());
        }
        if bounds {
            let [k, m, c] = self.rows();
            let largest = k.iter().fold(0.0, |m: f64, v| m.max(*v));
            for i in (0..self.len()).filter(|&i| !self.multipliers[i] && m[i] == 0.0 && c[i] == 0.0) {
                let own = if k[i] > 0.0 { k[i] } else { largest.max(1.0) };
                self.stiffness.push((i, i, NEUTRAL * own));
            }
        }
        self.singular = !bounds;
        Ok(())
    }

    /// Whether the matrix of some rate is regular.
    fn is_regular(&self) -> Result<bool> {
        let fastest = self.fastest();
        for k in [1.3, 1.7e3, 1.9e6, 2.3e-3] {
            if self.negatives(&self.at(k * fastest), &[])?.is_ok() {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// `value` of each unknown, zero for the multipliers.
    fn over(&self, rows: &[f64], value: impl Fn(f64) -> f64) -> Vec<f64> {
        rows.iter().zip(&self.multipliers).map(|(r, m)| if *m { 0.0 } else { value(*r) }).collect()
    }

    /// Estimate of the largest rate, unless terms cancel. A condition may bring to
    /// any unknown the stiffness of another one, so the largest one counts.
    fn fastest(&self) -> f64 {
        let [k, m, c] = self.rows();
        let [stiffest, most_damped] = [&k, &c].map(|r| r.iter().fold(0.0, |m: f64, v| m.max(*v)));
        let rate = |i: usize| match (m[i] > 0.0, c[i] > 0.0) {
            (true, _) => (stiffest / m[i]).sqrt().max(most_damped / m[i]),
            (false, true) => stiffest / c[i],
            _ => 0.0,
        };
        let largest = (0..m.len()).map(rate).fold(0.0, f64::max);
        if largest > 0.0 { largest } else { 1.0 }
    }

    /// The matrix `l^2 M + l C + K`.
    fn at(&self, l: f64) -> [(f64, &Vec<Triplet>); 3] {
        [(l * l, &self.mass), (l, &self.damping), (1.0, &self.stiffness)]
    }

    /// Sum of matrices and of a diagonal, with the conditions.
    fn sum(&self, terms: &[(f64, &Vec<Triplet>)], diagonal: &[f64]) -> Csr {
        let scaled = terms.iter().flat_map(|&(k, t)| t.iter().map(move |&(i, j, v)| (i, j, k * v)));
        let diagonal = diagonal.iter().enumerate().map(|(i, &v)| (i, i, v));
        let all: Vec<Triplet> = scaled.chain(diagonal).chain(self.conditions.iter().copied()).collect();
        Csr::from_triplets(self.len(), &all)
    }

    /// Negative eigenvalues on the displacements that the conditions allow.
    fn negatives(
        &self,
        terms: &[(f64, &Vec<Triplet>)],
        diagonal: &[f64],
    ) -> Result<std::result::Result<usize, SingularAt>> {
        // Each condition accounts for one negative pivot of its own.
        let own = self.multipliers.iter().filter(|m| **m).count();
        let matrix = self.sum(terms, diagonal);
        if !(0..self.len()).flat_map(|i| matrix.row(i)).all(|t| t.1.is_finite()) {
            return Ok(Err(SingularAt(0)));
        }
        Ok(Ldlt::new(&matrix)?.map(|f| f.negatives().saturating_sub(own)))
    }

    /// Whether a matrix is shown to have no negative eigenvalue. The unknowns that
    /// it leaves out get a diagonal too small to change the others.
    fn is_positive(&self, terms: &[(f64, &Vec<Triplet>)]) -> Result<bool> {
        let mut rows = vec![0.0; self.len()];
        for (k, t) in terms {
            rows.iter_mut().zip(largest_by_row(self.len(), t)).for_each(|(r, v)| *r += k * v);
        }
        let least = rows.iter().filter(|r| **r > 0.0).fold(f64::INFINITY, |m: f64, r| m.min(*r));
        let tiny = if least.is_finite() { 1e-30 * least } else { 1.0 };
        let shift = self.over(&rows, |r| if r > 0.0 { 0.0 } else { tiny });
        Ok(self.negatives(terms, &shift)?.is_ok_and(|n| n == 0))
    }

    /// Whether `D = 2 s M + C` is shown to have no negative eigenvalue. The
    /// elements known as positive may be left out.
    fn is_damped(&self, s: f64) -> Result<bool> {
        let inertia = (2.0 * s * (1.0 + HIDDEN), &self.mass);
        Ok(self.active.is_empty()
            || self.is_positive(&[inertia, (1.0, &self.active)])?
            || self.is_positive(&[inertia, (1.0, &self.damping)])?)
    }

    /// Negative eigenvalues at `l`, if the rounding of the matrices cannot change
    /// their number.
    fn certain_negatives(&self, l: f64) -> Result<Option<usize>> {
        let [k, m, c] = [&self.stiffness, &self.mass, &self.damping].map(|t| largest_by_row(self.len(), t));
        let rows: Vec<f64> = (0..self.len()).map(|i| l * (l * m[i] + c[i]) + k[i]).collect();
        let [low, high] = [-ROUNDING, ROUNDING].map(|e| self.over(&rows, |r| e * r));
        let low = self.negatives(&self.at(l), &low)?.ok();
        Ok(if low.is_some() && low == self.negatives(&self.at(l), &high)?.ok() { low } else { None })
    }

    /// Certain counts for large rates. They only serve to find a growth: a rate
    /// beyond the last one is not excluded.
    fn counts(&self) -> Result<&[(f64, usize)]> {
        if self.counts.get().is_none() {
            let (fastest, mut counts) = (self.fastest(), Vec::new());
            for k in 0..8 {
                let l = 4.0 * fastest * 100f64.powi(k);
                if let Some(count) = self.certain_negatives(l)? {
                    counts.push((l, count));
                }
            }
            let _ = self.counts.set(counts);
        }
        Ok(self.counts.get().map_or(&[], Vec::as_slice))
    }

    /// Negative eigenvalues of the stiffness on the unknowns without mass nor
    /// damping, when the others are held: at least as many remain at any rate.
    fn settled(&self) -> Result<usize> {
        let [k, m, c] = self.rows();
        let free: Vec<bool> =
            (0..self.len()).map(|i| !self.multipliers[i] && m[i] == 0.0 && c[i] == 0.0).collect();
        if !free.contains(&true) {
            return Ok(0);
        }
        let mut conditions = self.conditions.clone();
        conditions.retain(|t| free[t.0] || free[t.1]);
        let fixed = drop_fixed(&mut conditions, &self.multipliers);
        let mut rank = vec![None; self.len()];
        let mut part = Self::default();
        let bound: HashSet<usize> = conditions.iter().map(|t| t.0).collect();
        for i in
            (0..self.len()).filter(|&i| !fixed[i] && (free[i] || self.multipliers[i] && bound.contains(&i)))
        {
            rank[i] = Some(part.unknowns.len());
            part.unknowns.push(i);
            part.multipliers.push(self.multipliers[i]);
        }
        let local = |t: &Triplet| Some((rank[t.0]?, rank[t.1]?, t.2));
        part.stiffness = self.stiffness.iter().filter_map(local).collect();
        part.conditions = conditions.iter().filter_map(local).collect();
        // Only what is negative beyond rounding counts.
        let rows: Vec<f64> = part.unknowns.iter().map(|&i| k[i]).collect();
        let shift = part.over(&rows, |r| ROUNDING * if r > 0.0 { r } else { 1.0 });
        Ok(part.negatives(&[(1.0, &part.stiffness)], &shift)?.unwrap_or(0))
    }

    /// Growths beyond `s`, or the unknown that nothing holds whatever the step.
    fn unresolved(&self, s: f64) -> Result<std::result::Result<Growths, SingularAt>> {
        if self.doubtful_mass {
            return Ok(Ok(Growths::Unknown("masse nulle ou negative aux arrondis pres".into())));
        }
        let mut stuck = None;
        // On the limit the matrix is singular: the answer is just beyond.
        for margin in [0.0, 1e-12, 1e-9, 1e-6] {
            let s = s * (1.0 - margin);
            let count = match self.negatives(&self.at(s), &[])? {
                Ok(count) => count,
                Err(at) => {
                    stuck = Some(at);
                    continue;
                }
            };
            if self.is_damped(s)? && (count == 0 || count == self.settled()?) {
                return Ok(Ok(Growths::Count(0)));
            }
            let beyond = self.counts()?.iter().filter(|c| c.0 > s).map(|c| c.1.abs_diff(count));
            return match beyond.max() {
                Some(real) if real > 0 => Ok(Ok(Growths::Count(real))),
                _ => Ok(Ok(self.beyond(s)?)),
            };
        }
        match stuck {
            // Nothing holds the structure, whatever the step.
            Some(at) if self.singular => Ok(Err(at)),
            // This step cannot be solved, but the rates may still be known.
            _ => Ok(Ok(self.beyond(s)?)),
        }
    }

    /// Counts the rates, or their conjugate pairs, of real part above `s`.
    fn beyond(&self, s: f64) -> Result<Growths> {
        if self.rates.get().is_none() {
            let _ = self.rates.set(self.compute_rates()?);
        }
        let rates = match self.rates.get() {
            Some(Ok(rates)) => rates,
            Some(Err(why)) => return Ok(Growths::Unknown(why.clone())),
            None => return Ok(Growths::Unknown("taux de croissance non calcules".into())),
        };
        let (mut count, mut doubtful) = (0, false);
        let largest = BLURRED * self.fastest();
        for r in rates.iter().filter(|r| r.imaginary >= 0.0) {
            let excess = r.real - s;
            let size = r.real.hypot(r.imaginary);
            if !size.is_finite() || size > largest {
                doubtful = true;
            } else if excess > r.error.max(ON_LIMIT * s) {
                count += 1;
            } else if !(excess < -r.error || r.error <= MAX_ERROR * s) {
                doubtful = true;
            }
        }
        if count == 0 && doubtful {
            return Ok(Growths::Unknown("taux de croissance noye dans les arrondis".into()));
        }
        Ok(Growths::Count(count))
    }

    /// Unknowns that move by themselves, and which of them have a mass.
    fn states(&self) -> (Vec<usize>, Vec<usize>) {
        let [_, m, c] = self.rows();
        let moving: Vec<usize> = (0..self.len()).filter(|&i| m[i] > 0.0 || c[i] > 0.0).collect();
        let heavy = (0..moving.len()).filter(|&i| m[moving[i]] > 0.0).collect();
        (moving, heavy)
    }

    fn compute_rates(&self) -> Result<std::result::Result<Vec<Rate>, String>> {
        let (moving, heavy) = self.states();
        let states = moving.len() + heavy.len();
        if states > MAX_STATES {
            return Ok(Err(format!("plus de {MAX_STATES} deplacements et vitesses couples")));
        }
        let constant = [&self.stiffness[..], &self.conditions].concat();
        let finite = match finite_solutions(self.len(), [&constant, &self.damping, &self.mass]) {
            Ok(finite) => finite,
            Err(why) => return Ok(Err(why.into())),
        };
        let rates = if states <= MAX_PRECISE {
            self.rates_thrice::<Dd>(&moving, &heavy, finite)?
        } else {
            self.rates_thrice::<f64>(&moving, &heavy, finite)?
        };
        Ok(rates.ok_or_else(|| "taux de croissance non calculables".into()))
    }

    /// The rates from three distances, near the largest rate.
    fn rates_thrice<T: Real>(
        &self,
        moving: &[usize],
        heavy: &[usize],
        finite: usize,
    ) -> Result<Option<Vec<Rate>>> {
        let mut distance = 2.0 * self.fastest();
        let Some(mut first) = self.rates_from::<T>(moving, heavy, distance, finite)? else { return Ok(None) };
        let (second, near) = loop {
            let largest = first.iter().fold(0.0, |m: f64, r| m.max(r.0.value().hypot(r.1.value())));
            let near = if largest > 0.0 { 2.5 * largest } else { 2.5 * distance };
            let Some(next) = self.rates_from::<T>(moving, heavy, near, finite)? else { return Ok(None) };
            // From too far away the first result has few digits.
            if distance <= 10.0 * near {
                break (next, near);
            }
            (first, distance) = (next, near);
        };
        // Two results may share an error by chance, when rates are close as seen
        // from the distance.
        let Some(third) = self.rates_from::<T>(moving, heavy, 1.7 * near, finite)? else { return Ok(None) };
        let rate = |&(real, imaginary, rounding): &(T, T, f64)| {
            let gap = |r: &(T, T, f64)| (r.0 - real).value().hypot((r.1 - imaginary).value());
            let nearest = |other: &Vec<(T, T, f64)>| other.iter().map(gap).fold(f64::INFINITY, f64::min);
            let gap = nearest(&first).max(nearest(&third));
            // The result is rounded to `f64` in the end.
            let error = 10.0 * gap + rounding + 4.0 * f64::EPSILON * real.value().abs();
            Rate { real: real.value(), imaginary: imaginary.value(), error }
        };
        Ok(Some(second.iter().map(rate).collect()))
    }

    /// All `l`, from the eigenvalues `w = d / (l - d)` of a matrix on the
    /// displacements `u` and the velocities `u / w`, for a distance near `d`.
    /// Solutions at infinity, due to the conditions and to missing masses, are at
    /// `w = 0`, up to rounding: all but the `finite` largest `w`. `None` when a step
    /// fails or when nothing separates both groups. The third value is the effect of
    /// the rounding of the matrix, which all distances may share.
    fn rates_from<T: Real>(
        &self,
        moving: &[usize],
        heavy: &[usize],
        d: f64,
        finite: usize,
    ) -> Result<Option<Vec<(T, T, f64)>>> {
        let Some(shifted) = self.shifted(d)? else { return Ok(None) };
        let d = Dd::from(shifted.at);
        // Rows of `d (2 d M + C)` and of `d^2 M`.
        let square = d * d;
        let mass = |k: Dd| self.mass.iter().map(move |&(i, j, v)| (i, j, k * v.into()));
        let damping = self.damping.iter().map(|&(i, j, v)| (i, j, d * v.into()));
        let impulse = precise_rows(self.len(), mass(square + square).chain(damping));
        let inertia = precise_rows(self.len(), mass(square));
        // Unknowns of different units become comparable.
        let [k, m, c] = self.rows();
        let size = |i: usize| (shifted.at * (shifted.at * m[i] + c[i]) + k[i]).sqrt();
        let n = moving.len();
        let mut columns = Vec::with_capacity(n + heavy.len());
        let mut precision = T::EPSILON;
        for state in 0..n + heavy.len() {
            let (matrix, at) = if state < n { (&impulse, state) } else { (&inertia, heavy[state - n]) };
            let mut load = vec![Dd::ZERO; self.len()];
            let own = Dd::from(size(moving[at]));
            matrix[moving[at]].iter().for_each(|&(j, v)| load[j] = -(v / own));
            let Some((u, reached)) = shifted.solve(&load, T::EPSILON) else { return Ok(None) };
            precision = precision.max(reached);
            let u = moving.iter().map(|&i| T::from(u[i] * size(i).into()));
            let velocity = heavy.iter().map(|&i| T::from(f64::from(u8::from(i == state))));
            columns.push(u.chain(velocity).collect::<Vec<T>>());
        }
        let largest = columns.iter().flatten().fold(0.0, |m: f64, v| m.max(v.value().abs()));
        // The transpose has the same eigenvalues.
        let Some(mut values) = eigenvalues(columns) else { return Ok(None) };
        let size = |v: &(T, T)| (v.0 * v.0 + v.1 * v.1).value();
        values.sort_by(|a, b| size(b).total_cmp(&size(a)));
        let apart = match (finite.checked_sub(1).map(|i| values.get(i)), values.get(finite)) {
            (Some(None), _) => false,
            (Some(Some(last)), Some(next)) => size(next) < 0.01 * size(last),
            _ => true,
        };
        if !apart || !values.iter().all(|v| size(v).is_finite()) {
            return Ok(None);
        }
        values.truncate(finite);
        let mut out = Vec::with_capacity(values.len());
        for (x, y) in values {
            let square = x * x + y * y;
            let k = T::from(d) / square;
            let rounding = 10.0 * precision * largest.max(1.0) * k.value();
            out.push((T::from(d) + k * x, -(k * y), rounding));
        }
        Ok(Some(out))
    }

    /// The matrix of a rate near `d`, chosen where it is regular.
    fn shifted(&self, d: f64) -> Result<Option<Shifted>> {
        for d in [d, 1.37 * d, 1.91 * d, 2.63 * d] {
            if let Ok(factor) = Ldlt::new(&self.sum(&self.at(d), &[]))? {
                let l = Dd::from(d);
                let scaled = |k: Dd, t: &'_ [Triplet]| -> Vec<(usize, usize, Dd)> {
                    t.iter().map(|&(i, j, v)| (i, j, k * v.into())).collect()
                };
                let one = Dd::from(1.0);
                let parts = [
                    scaled(l * l, &self.mass),
                    scaled(l, &self.damping),
                    scaled(one, &self.stiffness),
                    scaled(one, &self.conditions),
                ];
                let rows = precise_rows(self.len(), parts.into_iter().flatten());
                return Ok(Some(Shifted { at: d, rows, factor }));
            }
        }
        Ok(None)
    }
}

type PreciseRows = Vec<Vec<(usize, Dd)>>;

fn precise_rows(n: usize, triplets: impl Iterator<Item = (usize, usize, Dd)>) -> PreciseRows {
    let mut out: PreciseRows = vec![Vec::new(); n];
    for (i, j, v) in triplets {
        match out[i].iter_mut().find(|t| t.0 == j) {
            Some(t) => t.1 = t.1 + v,
            None => out[i].push((j, v)),
        }
    }
    out
}

/// The matrix of one rate, and its factors in double precision.
struct Shifted {
    at: f64,
    rows: PreciseRows,
    factor: Ldlt,
}

impl Shifted {
    /// Solution refined up to the relative precision `epsilon`, or as far as it
    /// goes, and the precision reached: an unknown that is barely held loses `NEUTRAL` of it. `None` when it
    /// stays further.
    fn solve(&self, load: &[Dd], epsilon: f64) -> Option<(Vec<Dd>, f64)> {
        let values = |x: &[Dd]| x.iter().map(|v| v.value()).collect::<Vec<f64>>();
        // Largest entry once expressed in the equilibrated unknowns.
        let norm =
            |x: &[f64]| x.iter().zip(self.factor.scale()).fold(0.0_f64, |m, (v, s)| m.max((v / s).abs()));
        let mut x = vec![Dd::ZERO; load.len()];
        let mut last = f64::INFINITY;
        for _ in 0..20 {
            let rest =
                |(row, b): (&Vec<(usize, Dd)>, &Dd)| row.iter().fold(*b, |sum, &(j, v)| sum - v * x[j]);
            let residual: Vec<Dd> = self.rows.iter().zip(load).map(rest).collect();
            let correction = self.factor.solve(&values(&residual));
            x.iter_mut().zip(&correction).for_each(|(x, d)| *x = *x + (*d).into());
            let (step, size) = (norm(&correction), norm(&values(&x)));
            let step = if step == 0.0 { 0.0 } else { step / size };
            if step <= epsilon {
                return Some((x, epsilon));
            }
            let improving = step < 0.5 * last;
            last = last.min(step);
            if !improving {
                break;
            }
        }
        (last <= epsilon / NEUTRAL).then_some((x, last))
    }
}

/// Largest term of each row. Those of [`exact_terms`] are the coefficients, then
/// their far smaller remainders.
fn largest_by_row(n: usize, triplets: &[Triplet]) -> Vec<f64> {
    let mut out = vec![0.0f64; n];
    triplets.iter().for_each(|t| out[t.0] = out[t.0].max(t.2.abs()));
    out
}
