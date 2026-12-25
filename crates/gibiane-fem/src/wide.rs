//! Numbers with the precision of `f64` and an exponent that neither overflows
//! nor vanishes, for products of factors whose sizes compensate.

use std::cmp::Ordering;
use std::ops::{Add, Div, Mul, Neg};

/// `mantissa * 2^exponent`, with `1 <= |mantissa| < 2`, or zero.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wide {
    mantissa: f64,
    pub exponent: i32,
}

impl Wide {
    pub const ZERO: Self = Self { mantissa: 0.0, exponent: i32::MIN / 2 };

    /// `v * 2^exponent`, exactly. `v` is finite.
    pub fn new(v: f64, exponent: i32) -> Self {
        if v == 0.0 {
            return Self::ZERO;
        }
        // A subnormal number is first brought among the normal ones.
        let (v, exponent) = if v.is_normal() { (v, exponent) } else { (v * 2.0_f64.powi(54), exponent - 54) };
        let own = (v.to_bits() >> 52 & 0x7ff) as i32 - 1023;
        let mantissa = f64::from_bits(v.to_bits() & !(0x7ff << 52) | 1023 << 52);
        Self { mantissa, exponent: exponent + own }
    }

    /// Nearest `f64`: rounded among the subnormal numbers, else exact or infinite.
    pub fn value(self) -> f64 {
        match self.exponent {
            ..-1080 => 0.0 * self.mantissa,
            -1080..-1022 => self.mantissa * f64::MIN_POSITIVE * 2.0_f64.powi(self.exponent + 1022),
            -1022..1024 => self.mantissa * 2.0_f64.powi(self.exponent),
            _ => self.mantissa * f64::INFINITY,
        }
    }

    pub fn abs(self) -> Self {
        Self { mantissa: self.mantissa.abs(), ..self }
    }

    /// `self * 2^exponent`, exactly.
    pub fn shift(self, exponent: i32) -> Self {
        Self::new(self.mantissa, self.exponent.saturating_add(exponent))
    }

    pub fn max(self, other: Self) -> Self {
        if other > self { other } else { self }
    }

    /// Two numbers whose sum is the exact product.
    pub fn exact_product(self, other: Self) -> [Self; 2] {
        let product = self.mantissa * other.mantissa;
        let error = self.mantissa.mul_add(other.mantissa, -product);
        let exponent = self.exponent.saturating_add(other.exponent);
        [Self::new(product, exponent), Self::new(error, exponent)]
    }
}

impl From<f64> for Wide {
    fn from(v: f64) -> Self {
        Self::new(v, 0)
    }
}

impl Mul for Wide {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        Self::new(self.mantissa * other.mantissa, self.exponent.saturating_add(other.exponent))
    }
}

impl Div for Wide {
    type Output = Self;
    fn div(self, other: Self) -> Self {
        Self::new(self.mantissa / other.mantissa, self.exponent.saturating_sub(other.exponent))
    }
}

impl Add for Wide {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        let (large, small) = if self.exponent >= other.exponent { (self, other) } else { (other, self) };
        let below = large.exponent.saturating_sub(small.exponent);
        if below > 200 {
            return large;
        }
        Self::new(large.mantissa + small.mantissa * 2.0_f64.powi(-below), large.exponent)
    }
}

impl Neg for Wide {
    type Output = Self;
    fn neg(self) -> Self {
        Self { mantissa: -self.mantissa, ..self }
    }
}

impl PartialOrd for Wide {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        (*self + -*other).mantissa.partial_cmp(&0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_survive_the_round_trip() {
        let tiny = f64::from_bits(1);
        for v in [0.0, 1.0, -3.5, tiny, -7.0 * tiny, f64::MIN_POSITIVE, f64::MAX, -f64::MAX] {
            assert_eq!(Wide::from(v).value(), v);
        }
        assert_eq!(Wide::new(1.0, 1024).value(), f64::INFINITY);
        // Below the smallest number: rounded once, ties to even.
        for (v, want) in [(1.5, 2.0), (2.5, 2.0), (0.5, 0.0), (0.75, 1.0), (0.25, 0.0)] {
            assert_eq!(Wide::new(-v, -1074).value(), -want * tiny, "{v}");
        }
    }

    #[test]
    fn factors_beyond_the_range_compensate() {
        let w = |v: f64| Wide::from(v);
        assert!(((w(1e-200) * w(1e-200) * w(1e300)).value() / 1e-100 - 1.0).abs() < 1e-15);
        assert!(((w(1e300) / w(1e-300) / w(1e305)).value() / 1e295 - 1.0).abs() < 1e-15);
        assert_eq!(w(3.0) * w(0.0), Wide::ZERO);
        assert_eq!((w(1e300) * w(1e300) + -(w(1e300) * w(1e300))).value(), 0.0);
        assert_eq!((w(0.1) + w(0.2)).value(), 0.1 + 0.2);
        assert_eq!(w(-4.0) + Wide::ZERO, w(-4.0));
    }

    #[test]
    fn order_follows_the_values() {
        let square = |v: f64| Wide::from(v) * Wide::from(v);
        let sorted =
            [-square(1e300), -square(1e-300), Wide::ZERO, square(1e-300), Wide::from(1.0), square(1e300)];
        for pair in sorted.windows(2) {
            assert!(pair[0] < pair[1] && pair[1] > pair[0] && pair[0] <= pair[0]);
            assert_eq!(pair[0].max(pair[1]), pair[1]);
        }
    }
}
