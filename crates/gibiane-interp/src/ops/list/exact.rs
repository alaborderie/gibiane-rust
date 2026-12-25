//! Quotients of sums of whole numbers times powers of two, computed exactly and
//! rounded once. Every finite double is such a number.

use std::cmp::Ordering;
use std::iter::repeat_n;

/// `n * 2^e`.
pub type Dyadic = (i128, i32);

/// A whole number: digits of 64 bits, the lowest first and the highest not zero.
#[derive(Default)]
struct Natural(Vec<u64>);

impl Natural {
    fn new(n: u128) -> Self {
        let mut new = Self(vec![n as u64, (n >> 64) as u64]);
        new.trim();
        new
    }

    fn trim(&mut self) {
        while self.0.last() == Some(&0) {
            self.0.pop();
        }
    }

    fn bits(&self) -> i32 {
        self.0.last().map_or(0, |last| 64 * self.0.len() as i32 - last.leading_zeros() as i32)
    }

    /// Multiplies a number that is not zero by 2^`by`.
    fn shift(&mut self, by: u32) {
        let mut carry = 0;
        for digit in &mut self.0 {
            let wide = u128::from(*digit) << (by % 64) | carry;
            *digit = wide as u64;
            carry = wide >> 64;
        }
        self.0.push(carry as u64);
        self.trim();
        self.0.splice(0..0, repeat_n(0, by as usize / 64));
    }

    fn add(&mut self, other: &Self) {
        self.0.resize(self.0.len().max(other.0.len()) + 1, 0);
        let mut carry = false;
        for (i, digit) in self.0.iter_mut().enumerate() {
            (*digit, carry) = digit.carrying_add(other.0.get(i).copied().unwrap_or(0), carry);
        }
        self.trim();
    }

    /// Takes away `other`, at most equal to `self`.
    fn subtract(&mut self, other: &Self) {
        let mut borrow = false;
        for (i, digit) in self.0.iter_mut().enumerate() {
            (*digit, borrow) = digit.borrowing_sub(other.0.get(i).copied().unwrap_or(0), borrow);
        }
        self.trim();
    }

    fn compare(&self, other: &Self) -> Ordering {
        let by_length = self.0.len().cmp(&other.0.len());
        by_length.then_with(|| self.0.iter().rev().cmp(other.0.iter().rev()))
    }
}

/// The sum of the terms: its sign, and its magnitude as `(n, e)`, `n` times 2^`e`.
fn sum(terms: &[Dyadic]) -> (Ordering, Natural, i32) {
    let terms = || terms.iter().filter(|t| t.0 != 0);
    let low = terms().map(|t| t.1).min().unwrap_or(0);
    let [mut above, mut below] = [Natural::default(), Natural::default()];
    for &(n, e) in terms() {
        let mut term = Natural::new(n.unsigned_abs());
        term.shift((e - low) as u32);
        if n > 0 { above.add(&term) } else { below.add(&term) }
    }
    let sign = above.compare(&below);
    if sign == Ordering::Less {
        std::mem::swap(&mut above, &mut below);
    }
    above.subtract(&below);
    (sign, above, low)
}

/// The double nearest to the sum of `numerator` over that of `denominator`, the even
/// one of two as near. The denominator is positive, and the quotient at most the
/// largest double. A negative one too small for any double gives -0.
pub fn quotient(numerator: &[Dyadic], denominator: &[Dyadic]) -> f64 {
    let (sign, mut rest, low) = sum(numerator);
    let (positive, mut whole, whole_low) = sum(denominator);
    debug_assert_eq!(positive, Ordering::Greater);
    if sign == Ordering::Equal {
        return 0.0;
    }
    // Brings `rest / whole` into [1, 2): the quotient is that times 2^`exponent`.
    let longer = rest.bits() - whole.bits();
    if longer > 0 {
        whole.shift(longer as u32)
    } else {
        rest.shift(longer.unsigned_abs())
    }
    let mut exponent = longer + low - whole_low;
    if rest.compare(&whole) == Ordering::Less {
        rest.shift(1);
        exponent -= 1;
    }
    // The last of 53 binary digits, or that of the subnormal numbers.
    let last = (exponent - 52).max(-1074);
    let mut digits = 0_u64;
    for _ in last..=exponent {
        digits *= 2;
        if rest.compare(&whole) != Ordering::Less {
            rest.subtract(&whole);
            digits += 1;
        }
        rest.shift(1);
    }
    // `rest` is now twice the remainder, unless the quotient is below half the
    // smallest double.
    let up = match rest.compare(&whole) {
        _ if exponent < last - 1 => false,
        Ordering::Less => false,
        Ordering::Equal => digits % 2 == 1,
        Ordering::Greater => true,
    };
    // The leading digit of a normal number adds one to its exponent, and so does a
    // carry out of the digits.
    let magnitude = f64::from_bits((((last + 1074) as u64) << 52) + digits + u64::from(up));
    if sign == Ordering::Less { -magnitude } else { magnitude }
}
