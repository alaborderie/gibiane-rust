//! Undamped resonance of a harmonic system.
//!
//! At a natural frequency `K` and `-w2 M` cancel, but rounding leaves a residue.
//! The factorisation scales it up and takes it for a stiffness. The coefficients
//! alone do not tell this residue from a small true difference, which must stay:
//! beside a small damping it decides the response. So the matrix is left as it
//! is, and a resonance is a real motion `x`, found by inverse iteration, that
//!
//! - meets no force beyond the rounding of the terms that were summed;
//! - dissipates nothing. Rounding of `K - w2 M` cannot hide a damping.

use crate::ldlt::Ldlt;
use crate::sparse::{Csr, independent_systems};
use crate::wide::Wide;

/// Rounding allowed on each harmonic term, relative to its size: that of `w`
/// (squared), of the matrices and of the products.
const ROUNDING: f64 = 4.0 * f64::EPSILON;

/// Each step brings the noise of a resonance out by several orders of magnitude.
const STEPS: usize = 4;

/// Role of an unknown in a harmonic system.
#[derive(Clone, Copy)]
pub struct Role {
    pub imaginary: bool,
    /// The other part of the same displacement.
    pub other_part: Option<usize>,
}

/// Sum of the magnitudes of the terms behind each coefficient of a symmetric
/// matrix.
pub struct Sizes {
    rows: Vec<Vec<(usize, Wide)>>,
}

impl Sizes {
    pub fn new(n: usize, triplets: impl Iterator<Item = (usize, usize, Wide)>) -> Self {
        let mut rows = vec![Vec::new(); n];
        triplets.for_each(|(i, j, v)| rows[i].push((j, v)));
        for row in &mut rows {
            row.sort_by_key(|t| t.0);
            row.dedup_by(|next, kept| {
                let same = next.0 == kept.0;
                if same {
                    kept.1 = kept.1 + next.1;
                }
                same
            });
        }
        Self { rows }
    }

    /// Diagonal `d` that brings the largest entry of each row of `d A d` near 1.
    fn equilibration(&self) -> Vec<Wide> {
        // First by powers of two, which brings all entries into range.
        let half = |row: &Vec<(usize, Wide)>| {
            let largest = row.iter().filter(|t| t.1 != Wide::ZERO).map(|t| t.1.exponent).max();
            -largest.unwrap_or(0).div_euclid(2)
        };
        let power: Vec<i32> = self.rows.iter().map(half).collect();
        let mut triplets = Vec::new();
        for (i, row) in self.rows.iter().enumerate() {
            triplets.extend(row.iter().map(|&(j, v)| (i, j, v.shift(power[i] + power[j]).value())));
        }
        let rest = Csr::from_triplets(self.rows.len(), &triplets).equilibration();
        rest.into_iter().zip(power).map(|(d, p)| Wide::new(d, p)).collect()
    }

    /// Bound of `A x` at row `i`.
    fn bound(&self, i: usize, x: &[Wide]) -> Wide {
        self.rows[i].iter().fold(Wide::ZERO, |sum, &(j, v)| sum + v * x[j].abs())
    }
}

/// Force and power of a motion in one independent system.
#[derive(Clone, Copy)]
struct Balance {
    force: Wide,
    /// Size of the terms of the force.
    terms: Wide,
    power: Wide,
    /// Size of the terms of the power.
    damping: Wide,
}

/// Unknown that moves most in an undamped resonance of `a`, if there is one.
///
/// Forces, dampings and motions are `Wide`: a damping far below the stiffnesses
/// counts as soon as it is not zero, so its power must not vanish.
pub fn undamped_mode(a: &Csr, factor: &Ldlt, sizes: &Sizes, roles: &[Role]) -> Option<usize> {
    let scale = sizes.equilibration();
    // Independent systems are judged apart: one may be close to its resonance.
    let (system, count) = independent_systems(a);
    let rounding = Wide::from(ROUNDING);
    [false, true].into_iter().find_map(|imaginary| {
        let y = slowest_motion(factor, &scale, &system, count, |i| roles[i].imaginary == imaginary);
        let x: Vec<Wide> = y.iter().zip(&scale).map(|(&v, &s)| Wide::from(v) * s).collect();
        let zero = Wide::ZERO;
        let mut found = vec![Balance { force: zero, terms: zero, power: zero, damping: zero }; count];
        for (i, role) in roles.iter().enumerate() {
            let sums = &mut found[system[i]];
            let (left, bound) = (a.row_product(i, &x), scale[i] * sizes.bound(i, &x));
            if role.imaginary == imaginary {
                sums.force = sums.force.max(scale[i] * left.abs());
                sums.terms = sums.terms.max(bound);
            } else {
                // The damping couples both parts of the motion.
                sums.power = sums.power + role.other_part.map_or(zero, |j| x[j] * left);
                sums.damping = sums.damping.max(bound);
            }
        }
        let resonant = |s: usize| {
            let Balance { force, terms, power, damping } = found[s];
            terms > zero && force <= rounding * terms && power.abs() <= rounding * damping
        };
        (0..a.len())
            .filter(|&i| y[i] != 0.0 && resonant(system[i]))
            .max_by(|&i, &j| y[i].abs().total_cmp(&y[j].abs()))
    })
}

/// Motion of the `kept` unknowns that each independent system resists least, in
/// units of `scale`, its largest entry being 1.
fn slowest_motion(
    factor: &Ldlt,
    scale: &[Wide],
    system: &[usize],
    count: usize,
    kept: impl Fn(usize) -> bool,
) -> Vec<f64> {
    let normalise = |y: &[Wide]| -> Vec<f64> {
        let mut largest = vec![Wide::ZERO; count];
        y.iter().zip(system).for_each(|(v, &s)| largest[s] = largest[s].max(v.abs()));
        let unit = |s: usize| if largest[s] > Wide::ZERO { largest[s] } else { Wide::from(1.0) };
        y.iter().zip(system).map(|(&v, &s)| (v / unit(s)).value()).collect()
    };
    let keep = |y: Vec<Wide>| -> Vec<Wide> {
        y.into_iter().enumerate().map(|(i, v)| if kept(i) { v } else { Wide::ZERO }).collect()
    };
    // From the unknowns of `factor` to those of `scale`.
    let ratio: Vec<Wide> = factor.scale().iter().zip(scale).map(|(&f, &s)| Wide::from(f) / s).collect();
    let convert =
        |y: &[f64]| -> Vec<Wide> { y.iter().zip(&ratio).map(|(&v, &r)| Wide::from(v) * r).collect() };
    // Uneven values, so that no regular mode is orthogonal to the start.
    let start = (0..scale.len()).map(|i| Wide::from(0.5 + (i as f64 * 0.618_033_988_749_895).fract()));
    let mut y = normalise(&keep(start.collect()));
    for _ in 0..STEPS {
        let moved = factor.solve_scaled(normalise(&convert(&y)));
        y = normalise(&keep(convert(&moved)));
    }
    y
}
