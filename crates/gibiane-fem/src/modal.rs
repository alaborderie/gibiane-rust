//! `VIBR`: natural frequencies and mode shapes of `K x = w^2 M x`.
//!
//! The conditions carried by `K` stay in the shifted matrix, so every vector
//! the solver produces satisfies them. The eigenvalues nearest to a shift come
//! from a block Krylov space of `(K - shift M)^-1 M` with full
//! reorthogonalisation. The inertia of shifted factorisations counts the
//! eigenvalues below a bound: a set of modes is returned only once its size
//! agrees with that count, so none can be missing.
//!
//! An eigenvalue is read as its distance to a shift, hence with the round-off
//! of that shift. Stiffnesses of very different sizes give eigenvalues of very
//! different sizes, so a small one is always searched from a small shift, and
//! only the round-off of its own mode can make it a zero.
//!
//! The round-off of a stiff element can hide a soft spring, or the assembled
//! matrix lose it. The modes in that case are computed again from the energies of
//! the elements, see [`crate::energy`]: Rayleigh quotients on the space of all the
//! modes that could be mistaken for each other, and corrections from residuals.
//!
//! What cancels in a coefficient is exact when it is data: 1e16 less
//! 9999999999999998 is 2, in any unit. So is a computed number less itself.
//! Between results of different computations, such as the square root of 1e32 and
//! 1e16, a small difference is round-off or not, even when it is zero: nobody
//! knows. `VIBR` then fails rather than drop a mass or a mode that depends on it,
//! or call it rigid.
//!
//! A pressure without mass (`LIQUIDE`, `POREUX`) is held by a negative stiffness.
//! It stands for the displacements it balances: like the multiplier of a condition,
//! it gives one negative pivot whatever the shift, and no mode of its own.
//!
//! Limit: displacements are doubles, so the energy of a stiff element is known to
//! about 1e-30 of its stiffness. A mode held by less, such as a spring 1e25 times
//! softer than the bar it holds, is refused in the same way.

use crate::eigen::{inner, symmetric_eigen};
use crate::energy::{Elements, Triplet};
use crate::fluid::check_level;
use crate::ldlt::Ldlt;
use crate::solve::{System, need_symmetric};
use crate::sparse::Csr;
use crate::wide::Wide;
use gibiane_core::matrix::MULTIPLIER;
use gibiane_core::{Constraint, Error, ErrorKind, NodeField, NodeStore, Result, StiffBlock, Stiffness};
use std::f64::consts::PI;

/// Intervals with more modes than this are cut in two.
const MAX_PER_SHIFT: usize = 40;

/// Relative residual under which a mode is converged; the error on its
/// eigenvalue is of the order of the square.
const CONVERGED: f64 = 1e-10;

/// Starting vectors, enough to separate the usual double frequencies at once.
const BLOCK: usize = 4;

/// Larger Krylov spaces are given up.
const MAX_BASIS: usize = 1500;

/// Largest ratio between the bounds of an interval searched from one shift.
const SPREAD: f64 = 1e6;

/// Values under this many times their round-off cannot be told from zero.
const ROUNDED: f64 = 50.0;

/// Eigenvalues with a larger relative round-off are computed again.
const PRECISE: f64 = 1e-9;

/// Relative round-off above which a value is in doubt.
const DOUBTFUL: f64 = 1e-5;

/// Relative residual above which a mode of a fluid is refused.
const UNBALANCED: f64 = 1e-6;

/// Corrections allowed to the modes computed again.
const MAX_CORRECTIONS: usize = 40;

pub enum Wanted {
    /// The modes whose `w^2` is nearest to that of a frequency.
    Nearest { frequency: f64, count: usize },
    /// Every mode between two frequencies.
    Between(f64, f64),
}

pub struct Mode {
    /// Rank among all the modes of the structure, from 1.
    pub rank: usize,
    /// Hertz; negative when `w^2` is, for an unstable structure.
    pub frequency: f64,
    /// Largest displacement 1, or largest pressure 1 without displacements,
    /// multipliers of the conditions included.
    pub shape: NodeField,
    pub generalized_mass: f64,
    /// `x' M d` for a unit translation `d` along each axis.
    pub participation: [f64; 3],
}

/// `w^2` of a frequency, with its sign.
pub(crate) fn eigenvalue(frequency: f64) -> f64 {
    let w = 2.0 * PI * frequency;
    w * w.abs()
}

fn frequency(eigenvalue: f64) -> f64 {
    eigenvalue.abs().sqrt().copysign(eigenvalue) / (2.0 * PI)
}

/// Modes by increasing frequency. Fewer than asked for are returned when the
/// structure has no more.
pub fn modes(
    nodes: &NodeStore,
    stiffness: &Stiffness,
    mass: &Stiffness,
    wanted: Wanted,
) -> Result<Vec<Mode>> {
    let problem = Problem::new(nodes, stiffness, mass)?;
    let pairs = match wanted {
        Wanted::Nearest { frequency, count } => problem.nearest(eigenvalue(frequency), count)?,
        Wanted::Between(low, high) => problem.interval(eigenvalue(low), eigenvalue(high))?,
    };
    pairs.into_iter().map(|p| problem.mode(p)).collect()
}

struct Pair {
    rank: usize,
    eigenvalue: f64,
    /// Round-off of the eigenvalue; that of its shift alone until it is refined.
    error: f64,
    /// Why the eigenvalue is not known, for a request that depends on it.
    doubt: Option<Error>,
    vector: Vec<f64>,
}

/// The pairs, unless one of them is not known.
fn certain(pairs: Vec<Pair>) -> Result<Vec<Pair>> {
    pairs.into_iter().map(|mut p| p.doubt.take().map_or(Ok(p), Err)).collect()
}

/// A value that is no eigenvalue, and the number of eigenvalues below it.
#[derive(Clone, Copy)]
struct Bound {
    value: f64,
    below: usize,
}

struct Shifted {
    shift: f64,
    matrix: Csr,
    factor: Ldlt,
}

impl Shifted {
    /// `(K - shift M)^-1 b`, conditions satisfied, with one refinement step.
    fn solve(&self, b: &[f64]) -> Vec<f64> {
        let mut x = self.factor.solve(b);
        let residual = self.matrix.residual(b, &x);
        x.iter_mut().zip(self.factor.solve(&residual)).for_each(|(x, d)| *x += d);
        x
    }
}

struct Problem<'a> {
    nodes: &'a NodeStore,
    system: System,
    /// One term for each coefficient.
    k: Vec<Triplet>,
    /// Round-off of each term of `k`.
    k_error: Vec<f64>,
    /// The stiffness again, element by element.
    elements: Elements,
    m: Vec<Triplet>,
    mass: Csr,
    /// Range of the eigenvalues, from the ratios of diagonal terms.
    smallest: f64,
    scale: f64,
    /// Largest round-off that the stiffness leaves on an eigenvalue.
    margin: f64,
    /// Negative pivots that are no eigenvalues, at any shift.
    auxiliary: usize,
}

/// Number of independent conditions on the pressures.
fn held_pressures(stiffness: &Stiffness) -> Result<usize> {
    let on_pressure = |c: &&Constraint| c.terms.iter().any(|t| t.1 == "P");
    let own: Vec<Constraint> = stiffness.constraints().filter(on_pressure).cloned().collect();
    if own.iter().any(|c| c.terms.iter().any(|t| t.1 != "P")) {
        return Err(Error::unsupported("VIBR : relation entre P et une autre inconnue"));
    }
    if own.is_empty() {
        return Ok(0);
    }
    let own = Stiffness::single(StiffBlock::Constraints(own), stiffness.kind);
    Ok(System::new::<0>(&own, [])?.0.independent)
}

impl<'a> Problem<'a> {
    fn new(nodes: &'a NodeStore, stiffness: &Stiffness, mass: &Stiffness) -> Result<Self> {
        check_level(nodes, &[stiffness, mass], stiffness.constraints(), None)?;
        need_symmetric(stiffness, "VIBR")?;
        need_symmetric(mass, "VIBR")?;
        let (system, _) = System::new(stiffness, [stiffness, mass])?;
        let mut elements = Elements::new(&system, stiffness);
        let (k, k_error) = elements.coefficients();
        let (m, m_error) = Elements::new(&system, mass).coefficients();
        if !k.iter().chain(&m).all(|t| t.2.is_finite()) {
            return Err(Error::value("VIBR : la matrice contient des termes non finis"));
        }
        for (what, terms, errors) in [("une rigidite", &k, &k_error), ("une masse", &m, &m_error)] {
            if let Some(at) = errors.iter().position(|e| !e.is_finite()) {
                return Err(in_doubt(what, terms[at].2, f64::INFINITY));
            }
        }
        elements.find_rigid_motions(&system, nodes);
        let n = system.len();
        if let Some(at) = doubtful(n, &m, &m_error) {
            return Err(in_doubt("une masse", m[at].2, m_error[at]));
        }
        let (dk, dm) = (diagonal(n, &k), diagonal(n, &m));
        if dm.iter().all(|m| *m == 0.0) {
            return Err(Error::value("VIBR : masse nulle"));
        }
        let massless = |i: usize| system.unknown(i).1 == "P" && dm[i] == 0.0 && dk[i] < 0.0;
        let count = (0..n).filter(|&i| massless(i)).count();
        if count > 0 && (0..n).any(|i| system.unknown(i).1 == "P" && !massless(i)) {
            return Err(Error::unsupported("VIBR : inconnues P avec et sans masse"));
        }
        let auxiliary = if count > 0 {
            system.independent + count - held_pressures(stiffness)?
        } else {
            system.independent
        };
        // A pressure stiffens what it is coupled with.
        let mut through = vec![0.0; n];
        for &(i, j, v) in k.iter().filter(|t| t.0 != t.1 && count > 0 && massless(t.1) && !massless(t.0)) {
            through[i] += v * v / dk[j].abs();
        }
        let ratios = || {
            let massive = dk.iter().zip(&through).zip(&dm).filter(|(_, m)| **m != 0.0);
            massive.map(|((k, t), m)| (k / m).abs() + t / m.abs())
        };
        let scale = Some(ratios().fold(0.0, f64::max)).filter(|s| *s > 0.0).unwrap_or(1.0);
        // Squared direction cosines that should be zero reach about 1e-32.
        let smallest = ratios().filter(|r| *r > 1e-30 * scale).fold(scale, f64::min);
        let mut rows = vec![0.0; n];
        k.iter().zip(&k_error).for_each(|(t, e)| rows[t.0] += e);
        // The row of a potential is not in the units of its mass.
        let massive =
            (0..n).filter(|&i| dm[i] != 0.0 && system.unknown(i).1 != "PI").map(|i| (rows[i], dm[i]));
        let margin = massive.fold(16.0 * f64::EPSILON * scale, |most: f64, (e, m)| most.max(e / m.abs()));
        let mass = Csr::from_triplets(n, &m);
        Ok(Self { nodes, system, k, k_error, elements, m, mass, smallest, scale, margin, auxiliary })
    }

    fn try_factorise(&self, shift: f64) -> Result<std::result::Result<Shifted, usize>> {
        let elements = self.k.iter().copied().chain(self.m.iter().map(|&(i, j, v)| (i, j, -shift * v)));
        let matrix = self.system.matrix(elements)?;
        Ok(match Ldlt::with_scale(&matrix, self.system.equilibration(&matrix))? {
            Ok(factor) => Ok(Shifted { shift, matrix, factor }),
            Err(at) => Err(at.0),
        })
    }

    /// Factorises at the first of the shifts that is no eigenvalue.
    fn first_regular(&self, shifts: impl IntoIterator<Item = f64>) -> Result<Shifted> {
        let mut failure = 0;
        for shift in shifts {
            match self.try_factorise(shift)? {
                Ok(shifted) => return Ok(shifted),
                Err(at) => failure = at,
            }
        }
        Err(self.system.singular(self.nodes, failure))
    }

    /// Factorises near `shift`, moving away from it when it is an eigenvalue.
    fn factorise(&self, shift: f64) -> Result<Shifted> {
        let near = [0.0, 1.0, 7.0, 50.0].map(|k| k * 1e-7 * shift.abs());
        let near = near.into_iter().take(if shift == 0.0 { 1 } else { 4 });
        // Next to rigid modes only a step on the scale of the stiffness helps.
        let far = [self.smallest, self.scale, 7.0 * self.scale, 50.0 * self.scale].map(|k| k * 1e-9);
        self.first_regular(near.chain(far).map(|step| shift - step))
    }

    fn below(&self, s: &Shifted) -> usize {
        // Each condition accounts for one negative pivot of its own.
        s.factor.negatives().saturating_sub(self.auxiliary)
    }

    fn bound(&self, value: f64) -> Result<Bound> {
        let s = self.factorise(value)?;
        Ok(Bound { value: s.shift, below: self.below(&s) })
    }

    /// Bound at `value`, or beyond it in the direction of `side` where rigid
    /// modes, which are zeros up to round-off, make the count uncertain.
    fn outer_bound(&self, value: f64, side: f64) -> Result<Bound> {
        let margin = 1e-10 * self.smallest;
        let itself = (value.abs() > margin).then_some(value + side * 1e-9 * value.abs());
        let beyond = [margin, 1e-10 * self.scale, 1e-9 * self.scale].map(|m| value + side * m);
        let s = self.first_regular(itself.into_iter().chain(beyond))?;
        Ok(Bound { value: s.shift, below: self.below(&s) })
    }

    /// Every mode from `low` to `high`, bounds included.
    fn interval(&self, low: f64, high: f64) -> Result<Vec<Pair>> {
        if low.is_nan() || high.is_nan() || low > high {
            return Err(Error::value(format!("VIBR : intervalle incorrect, de {low:E} a {high:E}")));
        }
        let mut out = Vec::new();
        // A mode may be seen out of the interval because of its round-off.
        let (first, last) = (low - self.margin, high + self.margin);
        self.between(self.outer_bound(first, -1.0)?, self.outer_bound(last, 1.0)?, &mut out)?;
        let mut out = self.refine(out)?;
        out.retain(|p| {
            let nearest = p.eigenvalue.clamp(low, high);
            (p.eigenvalue - nearest).abs() <= 1e-8 * nearest.abs() + p.error
        });
        certain(out)
    }

    /// Round-off of `x' K x / x' M x` and of the shift: what the assembled
    /// matrix cannot tell from zero for this mode, whatever the other ones are.
    fn noise(&self, p: &Pair) -> f64 {
        let x = &p.vector;
        let terms = self.k.iter().zip(&self.k_error);
        let energy: f64 = terms.map(|(&(i, j, _), &e)| (x[i] * e * x[j]).abs()).sum();
        p.error + energy / inner(x, &self.mass.multiply(x)).abs()
    }

    /// The shift, more than the stiffness, limits the precision of this mode.
    fn is_lost(&self, p: &Pair) -> bool {
        p.error > 1e-9 * p.eigenvalue.abs() && 2.0 * p.error > self.noise(p)
    }

    /// Gives each mode its eigenvalue without the round-off of the assembled
    /// matrix, and an exact zero to the rigid ones, or tells why it cannot. The
    /// modes given must hold all those that this round-off could mix with them.
    fn refine(&self, pairs: Vec<Pair>) -> Result<Vec<Pair>> {
        let mut ranks: Vec<usize> = pairs.iter().map(|p| p.rank).collect();
        let (mut sure, mut lost) = (Vec::new(), Vec::new());
        for mut p in pairs {
            p.error = self.noise(&p);
            let precise = p.error <= PRECISE * p.eigenvalue.abs();
            if precise { sure.push(p) } else { lost.push(p) }
        }
        if !lost.is_empty() {
            match self.corrected(&lost)? {
                Some(better) => sure.extend(better),
                // Good enough as they are, unless they cannot be told from zero.
                None => sure.extend(lost.into_iter().map(|mut p| {
                    if p.eigenvalue.abs() <= ROUNDED * p.error {
                        p.doubt = Some(in_doubt("la rigidite d'un mode", p.eigenvalue, p.error));
                    }
                    p
                })),
            }
        }
        ranks.sort_unstable();
        sure.sort_by(|a, b| a.eigenvalue.total_cmp(&b.eigenvalue));
        sure.iter_mut().zip(ranks).for_each(|(p, rank)| p.rank = rank);
        Ok(sure)
    }

    /// Modes computed from the energies of the elements, or `None` when they do
    /// not converge. Each step solves the problem reduced to the space of the
    /// vectors, then removes from them what their residuals show: the assembled
    /// matrix only serves for corrections, so its round-off does not remain.
    fn corrected(&self, lost: &[Pair]) -> Result<Option<Vec<Pair>>> {
        // Far enough for the round-off, near enough to separate the other modes.
        let level = lost.iter().fold(0.0, |m: f64, p| m.max(p.error));
        let mut shifted = None;
        for far in [-30.0, -300.0, -3000.0] {
            if shifted.is_none() {
                shifted = self.try_factorise(far * level)?.ok();
            }
        }
        let Some(shifted) = shifted else { return Ok(None) };
        let mut vectors: Vec<Vec<f64>> = lost.iter().map(|p| p.vector.clone()).collect();
        for _ in 0..MAX_CORRECTIONS {
            if !self.orthonormalise(&mut vectors) {
                return Ok(None);
            }
            let (mut energies, forces) = self.elements.products(&vectors);
            let turn = jacobi(&mut energies);
            vectors = turn.iter().map(|t| combine(&vectors, t)).collect();
            let forces: Vec<Vec<f64>> = turn.iter().map(|t| combine(&forces, t)).collect();
            let mut settled = true;
            for (i, (x, f)) in vectors.iter_mut().zip(forces).enumerate() {
                let value = energies[i][i];
                let momentum = self.mass.multiply(x);
                let residual: Vec<f64> = f.iter().zip(&momentum).map(|(f, m)| f - value * m).collect();
                let change = shifted.solve(&residual);
                // What the correction takes from the energy, to second order.
                let gain = inner(&residual, &change).abs();
                settled &= gain <= 1e-12 * value.abs() + 16.0 * self.elements.shape_error(x);
                for (at, (x, d)) in x.iter_mut().zip(change).enumerate() {
                    // The residual is what the conditions have to balance.
                    let multiplier = self.system.unknown(at).1 == MULTIPLIER;
                    *x = if multiplier { -d } else { *x - d };
                }
            }
            if settled {
                return Ok(Some(vectors.into_iter().map(|x| self.measured(x)).collect()));
            }
        }
        Ok(None)
    }

    /// The mode of a converged vector, in doubt when its stiffness is only made of
    /// what cannot be told from round-off.
    fn measured(&self, vector: Vec<f64>) -> Pair {
        let energy = self.elements.energy(&vector);
        let mass = inner(&vector, &self.mass.multiply(&vector)).abs();
        let eigenvalue = energy.value / mass;
        let error = (energy.data + energy.shape) / mass;
        let pair = |eigenvalue, error, doubt| Pair { rank: 0, eigenvalue, error, doubt, vector };
        if error <= DOUBTFUL * eigenvalue.abs() {
            pair(eigenvalue, error, None)
        } else if !energy.strained {
            pair(0.0, 0.0, None)
        } else {
            let doubt = if energy.shape > energy.data {
                Error::value(format!(
                    "VIBR : la rigidite d'un mode ({eigenvalue:.3E}) se perd dans l'arrondi ({error:.1E}) de celle, \
                     bien plus grande, des elements qu'il ne deforme pas"
                ))
            } else {
                in_doubt("la rigidite d'un mode", eigenvalue, error)
            };
            pair(eigenvalue, error, Some(doubt))
        }
    }

    /// Makes the vectors orthonormal for the mass; `false` when they are not
    /// independent.
    fn orthonormalise(&self, vectors: &mut [Vec<f64>]) -> bool {
        for at in 0..vectors.len() {
            let (done, rest) = vectors.split_at_mut(at);
            let x = &mut rest[0];
            let before = inner(x, &self.mass.multiply(x));
            for _ in 0..2 {
                for q in done.iter() {
                    let k = inner(&self.mass.multiply(q), x);
                    x.iter_mut().zip(q).for_each(|(x, q)| *x -= k * q);
                }
            }
            let square = inner(x, &self.mass.multiply(x));
            if square.is_nan() || square <= 1e-12 * before {
                return false;
            }
            x.iter_mut().for_each(|x| *x /= square.sqrt());
        }
        true
    }

    /// A bound that splits an interval too wide for one shift, if it needs to.
    fn cut(&self, low: Bound, high: Bound) -> Result<Option<Bound>> {
        let (a, b) = (low.value, high.value);
        let zero = -1e-10 * self.smallest;
        let (little, big) = if a.abs() < b.abs() { (a, b) } else { (b, a) };
        let mut at = Vec::new();
        if a < 2.0 * zero && b > 0.0 {
            at.extend([zero, -1e-10 * self.scale]);
        }
        if little.abs() * SPREAD < big.abs() {
            at.push((little.abs().sqrt() * big.abs().sqrt()).copysign(big));
        }
        for value in at.into_iter().filter(|v| a < *v && *v < b) {
            if let Ok(s) = self.try_factorise(value)? {
                return Ok(Some(Bound { value, below: self.below(&s) }));
            }
        }
        Ok(None)
    }

    fn between(&self, low: Bound, high: Bound, out: &mut Vec<Pair>) -> Result<()> {
        let count = high.below.saturating_sub(low.below);
        if count == 0 {
            return Ok(());
        }
        if let Some(cut) = self.cut(low, high)? {
            self.between(low, cut, out)?;
            return self.between(cut, high, out);
        }
        let middle = 0.5 * (low.value + high.value);
        let radius = 0.5 * (high.value - low.value);
        // A cluster of equal eigenvalues cannot be cut further.
        if count > MAX_PER_SHIFT && radius > 1e-6 * middle.abs() {
            let middle = self.bound(middle)?;
            self.between(low, middle, out)?;
            return self.between(middle, high, out);
        }
        if low.value < 0.0 && high.value > 0.0 {
            // Rigid modes: a shift too near makes the inverse inaccurate, one
            // too far loses small eigenvalues in its own round-off.
            let resolution = 1e-9 * radius / (4.0 * f64::EPSILON);
            let middling = self.scale.sqrt() * self.smallest.sqrt();
            for shift in [self.scale, middling, self.smallest].map(|s| -1e-9 * s) {
                if -shift > resolution {
                    continue;
                }
                let Ok(shifted) = self.try_factorise(shift)? else { continue };
                if let Ok(found) = self.search(&shifted, low, high)
                    && !found.iter().any(|p| self.is_lost(p))
                {
                    out.extend(found);
                    return Ok(());
                }
            }
        }
        out.extend(self.search(&self.factorise(middle)?, low, high)?);
        Ok(())
    }

    /// The modes between two bounds, seen from one shift.
    fn search(&self, shifted: &Shifted, low: Bound, high: Bound) -> Result<Vec<Pair>> {
        let count = high.below.saturating_sub(low.below);
        let mut space = Krylov::new(self, shifted);
        loop {
            let ritz = space.ritz();
            let inside = |r: &&Ritz| {
                let value = shifted.shift + r.distance;
                r.converged && low.value <= value && value <= high.value
            };
            let found: Vec<&Ritz> = ritz.iter().filter(inside).collect();
            if found.len() >= count {
                return Ok(space.pairs(&found, low.below));
            }
            space.grow_or_fail(&ritz)?;
        }
    }

    fn nearest(&self, target: f64, count: usize) -> Result<Vec<Pair>> {
        if count == 0 {
            return Ok(Vec::new());
        }
        let (found, mut seen) = self.seen_from(target, count)?;
        let distance = |p: &Pair| (p.eigenvalue - target).abs();
        let mut pairs = self.refine(found)?;
        // The round-off of a farther mode may hide that it is nearer.
        for _ in 0..4 {
            pairs.sort_by(|a, b| distance(a).total_cmp(&distance(b)));
            let Some(last) = pairs.get(count - 1).map(distance) else { break };
            let reach = last + self.margin;
            if reach <= seen {
                break;
            }
            seen = 1.01 * reach;
            let mut found = Vec::new();
            let (low, high) = (target - seen, target + seen);
            self.between(self.outer_bound(low, -1.0)?, self.outer_bound(high, 1.0)?, &mut found)?;
            pairs = self.refine(found)?;
        }
        // A mode in doubt counts from the nearest it may be.
        let nearest = |p: &Pair| distance(p) - if p.doubt.is_some() { p.error } else { 0.0 };
        pairs.sort_by(|a, b| nearest(a).total_cmp(&nearest(b)));
        pairs.truncate(count);
        let mut pairs = certain(pairs)?;
        pairs.sort_by_key(|p| p.rank);
        Ok(pairs)
    }

    /// At least `count` modes around a value, or all of them, and the distance
    /// under which none is missing.
    fn seen_from(&self, target: f64, count: usize) -> Result<(Vec<Pair>, f64)> {
        let shifted = self.factorise(target)?;
        let mut space = Krylov::new(self, &shifted);
        loop {
            let ritz = space.ritz();
            // Enough converged modes, up to a gap before the next one: a bound
            // placed in the gap tells whether any is missing.
            let ready = ritz.iter().take_while(|r| r.converged).count();
            let gap = |k: usize| match ritz.get(k) {
                Some(next) => next.distance.abs() - ritz[k - 1].distance.abs() > 1e-6 * next.distance.abs(),
                None => space.exhausted,
            };
            let cut = (count.min(ritz.len()).max(1)..=ready).find(|&k| gap(k));
            if let Some(k) = cut.filter(|&k| k >= count || space.exhausted) {
                let last = ritz[k - 1].distance.abs();
                let radius = ritz
                    .get(k)
                    .map_or(1.5 * last, |next| (0.5 * (last + next.distance.abs())).min(1.5 * last));
                let low = self.bound(shifted.shift - radius)?;
                let high = self.bound(shifted.shift + radius)?;
                if high.below.saturating_sub(low.below) == k {
                    let found: Vec<&Ritz> = ritz[..k].iter().collect();
                    let pairs = space.pairs(&found, low.below);
                    let seen = (target - low.value).min(high.value - target);
                    let seen = if pairs.len() < count { f64::INFINITY } else { seen };
                    return Ok((self.complete(pairs, count, low, high)?, seen));
                }
                // Copies of a multiple frequency need more starting vectors.
                space.restart();
            }
            space.grow_or_fail(&ritz)?;
        }
    }

    /// Searches again, from nearer shifts, the pairs found between two bounds
    /// when one is lost in the round-off of its shift or when some are lacking:
    /// those too far to be seen from there.
    fn complete(&self, pairs: Vec<Pair>, count: usize, low: Bound, high: Bound) -> Result<Vec<Pair>> {
        let (mut low, mut high) = (low, high);
        if pairs.len() < count {
            let end = 1e3 * self.scale;
            if low.value > -end {
                low = self.bound(-end)?;
            }
            if high.value < end {
                high = self.bound(end)?;
            }
        }
        if high.below.saturating_sub(low.below) == pairs.len() && !pairs.iter().any(|p| self.is_lost(p)) {
            return Ok(pairs);
        }
        let mut out = Vec::new();
        self.between(low, high, &mut out)?;
        Ok(out)
    }

    /// Refuses a mode of a fluid that does not satisfy its equations. The massless
    /// pressures are a saddle point of the energy: an error on them moves the
    /// eigenvalue, and nothing else would tell.
    fn check_fluid(&self, pair: &Pair) -> Result<()> {
        if self.auxiliary == self.system.independent {
            return Ok(());
        }
        let shifted = self.k.iter().copied();
        let inertia = self.m.iter().map(|&(i, j, v)| (i, j, -pair.eigenvalue * v));
        let matrix = self.system.matrix(shifted.chain(inertia))?;
        let scale = self.system.equilibration(&matrix);
        // The reactions of the conditions are not known here.
        let mut held = vec![false; self.system.len()];
        for &(i, j, _) in self.system.conditions() {
            (held[i], held[j]) = (true, true);
        }
        let (mut left, mut terms) = (0.0_f64, 0.0_f64);
        for i in (0..held.len()).filter(|&i| !held[i]) {
            let products = matrix.row(i).map(|(j, v)| scale[i] * v * pair.vector[j]);
            let (sum, size) = products.fold((0.0, 0.0), |(s, a), v| (s + v, a + v.abs()));
            (left, terms) = (left.max(sum.abs()), terms.max(size));
        }
        if left <= UNBALANCED * terms {
            return Ok(());
        }
        let f = frequency(pair.eigenvalue);
        Err(Error::value(format!(
            "VIBR : le mode du LIQUIDE vers {f:.4E} Hz ne verifie pas ses equations (residu {:.1E})",
            left / terms
        )))
    }

    /// Normalises a vector and derives what `VIBR` gives with it.
    fn mode(&self, pair: Pair) -> Result<Mode> {
        self.check_fluid(&pair)?;
        let Pair { rank, eigenvalue, mut vector, .. } = pair;
        let names: Vec<&str> = self.system.names().collect();
        let largest = |keep: &dyn Fn(&str) -> bool| {
            let kept = || vector.iter().zip(&names).filter(|(_, n)| keep(n)).map(|(v, _)| *v);
            let size = kept().fold(0.0, |m: f64, v| m.max(v.abs()));
            // The first among equals fixes the sign.
            kept().find(|v| v.abs() >= size * (1.0 - 1e-9)).filter(|v| *v != 0.0)
        };
        let size = largest(&|n| n.starts_with('U'))
            .or_else(|| largest(&|n| n == "P"))
            .or_else(|| largest(&|n| n != MULTIPLIER))
            .unwrap_or(1.0);
        vector.iter_mut().for_each(|v| *v /= size);
        let momentum = self.mass.multiply(&vector);
        let mut participation = [0.0; 3];
        for (name, p) in names.iter().zip(&momentum) {
            match *name {
                "UX" => participation[0] += p,
                "UY" => participation[1] += p,
                "UZ" => participation[2] += p,
                _ => {}
            }
        }
        let shape: Vec<Wide> = vector.iter().map(|&v| v.into()).collect();
        Ok(Mode {
            rank,
            frequency: frequency(eigenvalue),
            generalized_mass: inner(&vector, &momentum),
            shape: self.system.field(&shape)?,
            participation,
        })
    }
}

/// Approximate eigenpair.
struct Ritz {
    /// Eigenvalue minus shift.
    distance: f64,
    coordinates: Vec<f64>,
    converged: bool,
}

/// `M`-orthonormal basis grown by applying the shifted inverse to its own
/// vectors.
struct Krylov<'a> {
    problem: &'a Problem<'a>,
    shifted: &'a Shifted,
    basis: Vec<Vec<f64>>,
    /// `M` times each basis vector.
    momentum: Vec<Vec<f64>>,
    /// Shifted inverse of each basis vector.
    images: Vec<Vec<f64>>,
    /// Products of basis vectors with images.
    projected: Vec<Vec<f64>>,
    /// Next image to add to the basis.
    next: usize,
    /// The basis spans every mode of finite frequency.
    exhausted: bool,
    seed: u64,
}

impl<'a> Krylov<'a> {
    fn new(problem: &'a Problem<'a>, shifted: &'a Shifted) -> Self {
        let mut out = Self {
            problem,
            shifted,
            basis: Vec::new(),
            momentum: Vec::new(),
            images: Vec::new(),
            projected: Vec::new(),
            next: 0,
            exhausted: false,
            seed: 0x9E37_79B9_7F4A_7C15,
        };
        out.restart();
        for _ in 0..4 {
            out.grow();
        }
        out
    }

    /// Adds new random directions to the space.
    fn restart(&mut self) {
        for _ in 0..BLOCK {
            let noise: Vec<f64> = (0..self.problem.system.len())
                .map(|_| {
                    self.seed = self.seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    (self.seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0
                })
                .collect();
            // Two applications leave only the range of the inverse. A mode very
            // close to the shift would hide the others if it were not removed
            // in between.
            let mut once = self.shifted.solve(&self.problem.mass.multiply(&noise));
            let (before, after) = self.orthogonalise(&mut once);
            if after > 1e-13 * before {
                let twice = self.shifted.solve(&self.problem.mass.multiply(&once));
                self.push(twice);
            }
        }
    }

    /// Removes what the basis contains of `v`; gives its norm before and after.
    fn orthogonalise(&self, v: &mut [f64]) -> (f64, f64) {
        let norm = |v: &[f64]| inner(v, &self.problem.mass.multiply(v)).max(0.0).sqrt();
        let before = norm(v);
        for _ in 0..2 {
            for (q, p) in self.basis.iter().zip(&self.momentum) {
                let k = inner(p, v);
                v.iter_mut().zip(q).for_each(|(v, q)| *v -= k * q);
            }
        }
        (before, norm(v))
    }

    /// Orthonormalises `v` and adds it, unless the basis already contains it.
    fn push(&mut self, mut v: Vec<f64>) {
        let (before, size) = self.orthogonalise(&mut v);
        if size <= 1e-10 * before {
            return;
        }
        let mut momentum = self.problem.mass.multiply(&v);
        v.iter_mut().chain(&mut momentum).for_each(|x| *x /= size);
        let image = self.shifted.solve(&momentum);
        let row: Vec<f64> = self.momentum.iter().map(|p| inner(p, &image)).collect();
        for (r, x) in self.projected.iter_mut().zip(&row) {
            r.push(*x);
        }
        self.projected.push(row);
        let own = inner(&momentum, &image);
        self.projected.last_mut().expect("just pushed").push(own);
        self.basis.push(v);
        self.momentum.push(momentum);
        self.images.push(image);
    }

    /// Adds about a fifth more vectors.
    fn grow(&mut self) {
        let goal = self.basis.len() + (self.basis.len() / 5).max(2 * BLOCK);
        while self.basis.len() < goal {
            if self.next == self.images.len() {
                let before = self.basis.len();
                self.restart();
                if self.basis.len() == before {
                    self.exhausted = true;
                    return;
                }
                continue;
            }
            let v = self.images[self.next].clone();
            self.next += 1;
            self.push(v);
        }
    }

    fn grow_or_fail(&mut self, ritz: &[Ritz]) -> Result<()> {
        if self.exhausted || self.basis.len() > MAX_BASIS {
            let converged = ritz.iter().filter(|r| r.converged).count();
            return Err(Error::new(
                ErrorKind::SingularMatrix,
                format!("VIBR : pas de convergence, {converged} mode(s) obtenu(s)"),
            ));
        }
        self.grow();
        Ok(())
    }

    /// Approximations by increasing distance to the shift.
    fn ritz(&self) -> Vec<Ritz> {
        let (values, vectors) = symmetric_eigen(&self.projected);
        let top = values.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
        let mut out: Vec<(f64, Vec<f64>)> =
            values.into_iter().zip(vectors).filter(|(v, _)| v.abs() > 1e-13 * top).collect();
        out.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));
        let mut trusted = true;
        out.into_iter()
            .map(|(value, coordinates)| {
                // Beyond the first unconverged one the residuals are not needed.
                let round_off = 1e-14 * top;
                trusted =
                    trusted && self.residual(value, &coordinates) <= (CONVERGED * value.abs()).max(round_off);
                Ritz { distance: 1.0 / value, coordinates, converged: trusted }
            })
            .collect()
    }

    fn residual(&self, value: f64, coordinates: &[f64]) -> f64 {
        let image = combine(&self.images, coordinates);
        let vector = combine(&self.basis, coordinates);
        let r: Vec<f64> = image.iter().zip(&vector).map(|(a, x)| a - value * x).collect();
        inner(&r, &self.problem.mass.multiply(&r)).max(0.0).sqrt()
    }

    /// Eigenpairs ranked after the `below` first ones. A last application of
    /// the inverse gives the multipliers of the conditions.
    fn pairs(&self, found: &[&Ritz], below: usize) -> Vec<Pair> {
        let mut found = found.to_vec();
        found.sort_by(|a, b| a.distance.total_cmp(&b.distance));
        found
            .iter()
            .enumerate()
            .map(|(i, r)| {
                let image = combine(&self.images, &r.coordinates);
                Pair {
                    rank: below + i + 1,
                    eigenvalue: self.shifted.shift + r.distance,
                    error: 4.0 * f64::EPSILON * self.shifted.shift.abs(),
                    doubt: None,
                    vector: image.into_iter().map(|v| v * r.distance).collect(),
                }
            })
            .collect()
    }
}

fn diagonal(n: usize, terms: &[Triplet]) -> Vec<f64> {
    let mut d = vec![0.0; n];
    terms.iter().filter(|t| t.0 == t.1).for_each(|t| d[t.0] += t.2);
    d
}

/// A coefficient known less precisely than the masses it couples allow.
fn doubtful(n: usize, terms: &[Triplet], errors: &[f64]) -> Option<usize> {
    let size: Vec<f64> = diagonal(n, terms).iter().map(|d| d.abs().sqrt()).collect();
    (0..terms.len()).find(|&at| errors[at] > DOUBTFUL * size[terms[at].0] * size[terms[at].1])
}

fn in_doubt(what: &str, value: f64, error: f64) -> Error {
    Error::value(format!(
        "VIBR : {what} ({value:.3E}) ne se distingue pas de l'arrondi ({error:.1E}) des termes calcules qui s'y \
         annulent. Ecrire ces termes en nombres decimaux d'au plus 38 chiffres, ou retirer ceux qui se compensent"
    ))
}

/// Diagonalises a symmetric matrix, whose upper half is read, by Jacobi
/// rotations, which keep the small eigenvalues of a graded matrix; gives the
/// eigenvectors.
fn jacobi(a: &mut [Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let given = a.to_vec();
    for (i, row) in a.iter_mut().enumerate() {
        row.iter_mut().enumerate().for_each(|(j, v)| *v = given[i.min(j)][i.max(j)]);
    }
    let mut vectors: Vec<Vec<f64>> =
        (0..n).map(|i| (0..n).map(|j| f64::from(u8::from(i == j))).collect()).collect();
    for _ in 0..30 {
        let mut turned = false;
        for p in 0..n {
            for q in p + 1..n {
                let couple = a[p][q];
                if couple.abs() <= f64::EPSILON * a[p][p].abs().sqrt() * a[q][q].abs().sqrt() {
                    continue;
                }
                turned = true;
                let ratio = 0.5 * (a[q][q] - a[p][p]) / couple;
                let tangent = 1.0f64.copysign(ratio) / (ratio.abs() + ratio.hypot(1.0));
                let cosine = 1.0 / tangent.hypot(1.0);
                let sine = tangent * cosine;
                let turn = |x: f64, y: f64| (cosine * x - sine * y, sine * x + cosine * y);
                for row in a.iter_mut() {
                    (row[p], row[q]) = turn(row[p], row[q]);
                }
                for rows in [&mut *a, &mut vectors[..]] {
                    let (head, tail) = rows.split_at_mut(q);
                    for (x, y) in head[p].iter_mut().zip(&mut tail[0]) {
                        (*x, *y) = turn(*x, *y);
                    }
                }
                (a[p][q], a[q][p]) = (0.0, 0.0);
            }
        }
        if !turned {
            break;
        }
    }
    vectors
}

fn combine(vectors: &[Vec<f64>], coordinates: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; vectors.first().map_or(0, Vec::len)];
    for (v, k) in vectors.iter().zip(coordinates) {
        out.iter_mut().zip(v).for_each(|(o, x)| *o += k * x);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_eigenvalues_survive_next_to_large_ones() {
        // 1e20 and 2 along axes turned by 1e-10, then a double eigenvalue.
        let t = 1e-10;
        let mut a = vec![vec![1e20, 1e20 * t, 0.0], vec![0.0, 1e20 * t * t + 2.0, 0.0], vec![0.0, 0.0, 2.0]];
        let vectors = jacobi(&mut a);
        assert!((a[0][0] / 1e20 - 1.0).abs() < 1e-14);
        assert!((a[1][1] - 2.0).abs() < 1e-14 && a[2][2] == 2.0);
        assert!((vectors[0][1] - t).abs() < 1e-24 && (vectors[1][0] + t).abs() < 1e-24);
    }
}
