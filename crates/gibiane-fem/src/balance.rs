//! A system in units that bring its coefficients near 1. They are powers of two,
//! so nothing is rounded: products with the unknowns keep all their digits where
//! those of the given matrix would fall among the subnormal numbers.

use crate::ldlt::Ldlt;
use crate::sparse::Csr;
use crate::wide::Wide;
use gibiane_core::{Error, ErrorKind, Result};
use std::ops::Add;

/// Exponents of the largest load tried in turn. The first leaves room for a gain
/// of 2^120 and keeps what is 2^1900 times smaller than the load. The next ones
/// are for larger gains, down to where the smallest load of a part stays normal.
const TOPS: [i32; 6] = [900, 600, 300, 0, -300, -600];

/// Loads further apart than this power of two are solved for separately.
const SPREAD: i32 = 400;

/// The solution is beyond the largest number.
pub fn too_large() -> Error {
    Error::new(ErrorKind::SingularMatrix, "la solution depasse le plus grand reel")
}

pub struct Balanced {
    /// `p A p`.
    pub a: Csr,
    /// Exponents of `p`.
    power: Vec<i32>,
    /// The given scaling is `p * rest`.
    rest: Vec<f64>,
}

impl Balanced {
    /// Balances `a` with a `scale` that brings its rows near 1.
    pub fn new(a: &Csr, scale: &[f64]) -> Self {
        let power: Vec<i32> = scale.iter().map(|&s| Wide::from(s).exponent).collect();
        let rest = scale.iter().zip(&power).map(|(&s, p)| Wide::new(s, -p).value()).collect();
        Self { a: a.scaled(&power), power, rest }
    }

    /// Solution in the given units, where it may exceed the largest number: what
    /// follows from it may not. `attempt` solves in the balanced units, for a
    /// second member whose unit is free: what overflows there is tried again with
    /// smaller numbers. So the size of the solution, not only that of the load,
    /// sets the unit. Loads of very different sizes add their solutions.
    pub fn solve_in_range(
        &self,
        rhs: &[Wide],
        mut attempt: impl FnMut(&[f64]) -> Result<Vec<f64>>,
    ) -> Result<Vec<Wide>> {
        let mut left: Vec<Wide> = rhs.iter().zip(&self.power).map(|(b, &p)| b.shift(p)).collect();
        let mut sum = vec![Wide::ZERO; rhs.len()];
        loop {
            let largest = left.iter().fold(Wide::ZERO, |m, v| m.max(v.abs())).exponent;
            let part: Vec<Wide> = left
                .iter_mut()
                .map(|v| {
                    if v.exponent >= largest - SPREAD { std::mem::replace(v, Wide::ZERO) } else { Wide::ZERO }
                })
                .collect();
            let mut found = None;
            for top in TOPS {
                let unit = largest - top;
                let x = attempt(&part.iter().map(|v| v.shift(-unit).value()).collect::<Vec<_>>())?;
                if x.iter().all(|v| v.is_finite()) {
                    found = Some((x, unit));
                    break;
                }
            }
            let (x, unit) = found.ok_or_else(too_large)?;
            for ((sum, v), p) in sum.iter_mut().zip(x).zip(&self.power) {
                *sum = *sum + Wide::new(v, p + unit);
            }
            if left.iter().all(|v| *v == Wide::ZERO) {
                return Ok(sum);
            }
        }
    }

    /// `|b| + |A| |x|`, the sizes of what each equation sums.
    pub fn summed(&self, x: &[Wide], b: &[Wide]) -> Vec<Wide> {
        let row = |i: usize| {
            let terms = self.a.row(i).map(|(j, v)| (Wide::from(v) * x[j]).abs().shift(-self.power[j]));
            b[i].abs() + terms.fold(Wide::ZERO, Add::add).shift(-self.power[i])
        };
        (0..x.len()).map(row).collect()
    }

    /// Change of the combination `weights` of the unknowns per unit of each second
    /// member. It is zero for those of an independent part. Times what the
    /// equations sum, it bounds the effect of relative changes (Skeel 1979).
    pub fn influence(&self, factor: &Ldlt, weights: &[(usize, Wide)]) -> Result<Vec<Wide>> {
        // The matrix is symmetric: this is a combination of rows of its inverse.
        let mut rhs = vec![Wide::ZERO; self.power.len()];
        weights.iter().for_each(|&(i, k)| rhs[i] = rhs[i] + k);
        self.solve_in_range(&rhs, |rhs| Ok(self.solve(factor, rhs)))
    }

    /// Solution in the balanced units. `factor` is that of the given matrix, with
    /// the given scaling.
    pub fn solve(&self, factor: &Ldlt, rhs: &[f64]) -> Vec<f64> {
        let mut x = factor.solve_scaled(rhs.iter().zip(&self.rest).map(|(b, s)| b * s).collect());
        x.iter_mut().zip(&self.rest).for_each(|(v, s)| *v *= s);
        factor.close(&self.a, rhs, &mut x);
        x
    }

    /// Largest `change` relative to `x`, in the unknowns of the given scaling.
    pub fn relative_change(&self, factor: &Ldlt, change: &[f64], x: &[f64]) -> f64 {
        let scaled = |y: &[f64]| -> Vec<f64> { y.iter().zip(&self.rest).map(|(v, s)| v / s).collect() };
        factor.relative_change(&scaled(change), &scaled(x))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two unknowns apart, the first one multiplied by `2^gain` in two steps, as
    /// a solver whose intermediate results are as large as its solution.
    fn run(gain: i32, rhs: [f64; 2]) -> Result<Vec<f64>> {
        let system = Balanced::new(&Csr::from_triplets(2, &[(0, 0, 1.0), (1, 1, 1.0)]), &[1.0, 1.0]);
        let half = 2.0_f64.powi(gain / 2);
        let x = system.solve_in_range(&rhs.map(Wide::from), |b| Ok(vec![b[0] * half * half, b[1]]))?;
        Ok(x.into_iter().map(Wide::value).collect())
    }

    #[test]
    fn the_solution_sets_the_unit() {
        let power = |e: i32| Wide::new(1.0, e).value();
        for (gain, load) in [(0, 1023), (30, -1030), (200, -1074), (600, 400), (1400, -400), (1600, -1074)] {
            assert_eq!(run(gain, [power(load), 0.0]).unwrap(), [power(load + gain), 0.0], "{gain} {load}");
        }
        // Loads as far apart as numbers can be.
        assert_eq!(run(30, [power(990), power(-1074)]).unwrap(), [power(1020), power(-1074)]);
        assert_eq!(run(1000, [power(-1074), power(1023)]).unwrap(), [power(-74), power(1023)]);
        assert_eq!(run(30, [0.0, 0.0]).unwrap(), [0.0, 0.0]);
        for (gain, load) in [(2, 1022), (30, 1000), (1400, 0)] {
            assert_eq!(run(gain, [power(load), 0.0]).unwrap(), [f64::INFINITY, 0.0]);
        }
        assert_eq!(run(2000, [1.0, 0.0]).unwrap_err().kind, ErrorKind::SingularMatrix);
    }
}
