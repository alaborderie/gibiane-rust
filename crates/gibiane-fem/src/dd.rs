//! Double-double arithmetic: about 32 significant digits as the unevaluated
//! sum of two `f64` (Dekker 1971, Knuth).

use std::ops::{Add, Div, Mul, Neg, Sub};

/// Precision that an algorithm runs in: `f64` or [`Dd`].
pub trait Real:
    Copy
    + From<f64>
    + From<Dd>
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    /// Relative error of an operation.
    const EPSILON: f64;
    /// Nearest `f64`.
    fn value(self) -> f64;
    fn sqrt(self) -> Self;
}

impl Real for f64 {
    const EPSILON: f64 = f64::EPSILON;
    fn value(self) -> f64 {
        self
    }
    fn sqrt(self) -> Self {
        self.sqrt()
    }
}

impl Real for Dd {
    /// A few units above the error of one operation, about 2^-104.
    const EPSILON: f64 = 16.0 * f64::EPSILON * f64::EPSILON;
    fn value(self) -> f64 {
        self.hi
    }
    fn sqrt(self) -> Self {
        if self.hi <= 0.0 {
            return Self::ZERO;
        }
        // One Newton step doubles the digits of the first root.
        let root = Self::from(self.hi.sqrt());
        root + (self - root * root) / (root + root)
    }
}

impl From<Dd> for f64 {
    fn from(x: Dd) -> Self {
        x.hi
    }
}

/// `hi + lo`, with `lo` at most half a unit in the last place of `hi`.
#[derive(Clone, Copy)]
pub struct Dd {
    hi: f64,
    lo: f64,
}

impl Dd {
    pub const ZERO: Self = Self { hi: 0.0, lo: 0.0 };

    /// Exact sum, for `|a| >= |b|`.
    fn ordered_sum(a: f64, b: f64) -> Self {
        let hi = a + b;
        Self { hi, lo: b - (hi - a) }
    }

    /// Exact sum.
    fn sum(a: f64, b: f64) -> Self {
        let hi = a + b;
        let t = hi - a;
        Self { hi, lo: (a - (hi - t)) + (b - t) }
    }

    /// Nearest `f64`.
    pub fn value(self) -> f64 {
        self.hi
    }

    /// Two numbers whose exact sum this is.
    pub fn parts(self) -> [f64; 2] {
        [self.hi, self.lo]
    }

    pub fn abs(self) -> f64 {
        self.hi.abs()
    }
}

impl From<f64> for Dd {
    fn from(hi: f64) -> Self {
        Self { hi, lo: 0.0 }
    }
}

impl Neg for Dd {
    type Output = Self;
    fn neg(self) -> Self {
        Self { hi: -self.hi, lo: -self.lo }
    }
}

impl Add for Dd {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        let (high, low) = (Self::sum(self.hi, other.hi), Self::sum(self.lo, other.lo));
        let partial = Self::ordered_sum(high.hi, high.lo + low.hi);
        Self::ordered_sum(partial.hi, partial.lo + low.lo)
    }
}

impl Sub for Dd {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        self + -other
    }
}

impl Mul for Dd {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        let hi = self.hi * other.hi;
        let lo = self.hi.mul_add(other.hi, -hi);
        Self::ordered_sum(hi, lo + (self.hi * other.lo + self.lo * other.hi))
    }
}

impl Div for Dd {
    type Output = Self;
    fn div(self, other: Self) -> Self {
        let first = self.hi / other.hi;
        let rest = self - other * first.into();
        let second = rest.hi / other.hi;
        let third = (rest - other * second.into()).hi / other.hi;
        Self::ordered_sum(first, second) + third.into()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keeps_what_double_precision_loses() {
        let tiny = 0.5_f64.powi(80);
        let sum = Dd::from(1.0) + Dd::from(tiny);
        assert_eq!((sum - Dd::from(1.0)).value(), tiny);
        let a = 1.0 + f64::EPSILON;
        let square = Dd::from(a) * Dd::from(a) - Dd::from(1.0) - Dd::from(2.0 * f64::EPSILON);
        assert_eq!(square.value(), f64::EPSILON * f64::EPSILON);
        let root = Dd::from(2.0).sqrt();
        assert!((root * root - Dd::from(2.0)).abs() < 1e-31);
        for (n, d) in [(15.0, 22.0), (1.0, 3.0), (-7.0, 1e-30)] {
            let back = Dd::from(n) / Dd::from(d) * Dd::from(d) - Dd::from(n);
            assert!(back.abs() <= 1e-31 * f64::abs(n), "{n}/{d}: {}", back.value());
        }
    }
}
