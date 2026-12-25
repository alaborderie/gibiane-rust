//! Sums, products and quotients of doubles computed exactly and rounded once. Every
//! finite double is a whole number times a power of two, and so are their sums and
//! products.

use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::iter::repeat_n;
use std::ops::{Add, Mul, Neg, Sub};

/// A whole number: digits of 64 bits, the lowest first and the highest not zero.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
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

    /// Divides by the largest power of two that leaves it whole, and gives its exponent.
    fn strip(&mut self) -> u32 {
        let Some(words) = self.0.iter().position(|&d| d != 0) else { return 0 };
        self.0.drain(..words);
        let bits = self.0[0].trailing_zeros();
        if bits > 0 {
            for i in 0..self.0.len() {
                let next = self.0.get(i + 1).copied().unwrap_or(0);
                self.0[i] = self.0[i] >> bits | next << (64 - bits);
            }
            self.trim();
        }
        64 * words as u32 + bits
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

    fn times(&self, other: &Self) -> Self {
        let mut out = vec![0; self.0.len() + other.0.len()];
        for (i, &a) in self.0.iter().enumerate() {
            let mut carry = 0;
            for (j, &b) in other.0.iter().enumerate() {
                (out[i + j], carry) = a.carrying_mul_add(b, out[i + j], carry);
            }
            out[i + other.0.len()] = carry;
        }
        let mut out = Self(out);
        out.trim();
        out
    }

    fn compare(&self, other: &Self) -> Ordering {
        let by_length = self.0.len().cmp(&other.0.len());
        by_length.then_with(|| self.0.iter().rev().cmp(other.0.iter().rev()))
    }
}

/// A number held exactly: `size * 2^low`, or its opposite when `negative`.
#[derive(Clone, Debug, Default)]
pub struct Exact {
    negative: bool,
    size: Natural,
    low: i32,
}

impl From<f64> for Exact {
    /// `x` must be finite.
    fn from(x: f64) -> Self {
        debug_assert!(x.is_finite());
        let (exponent, digits) = ((x.to_bits() >> 52 & 0x7ff) as i32, x.to_bits() & (u64::MAX >> 12));
        // A normal number has a leading digit that is not written.
        let digits = if exponent > 0 { digits | 1 << 52 } else { digits };
        let zeros = if digits == 0 { 0 } else { digits.trailing_zeros() };
        let size = Natural::new(u128::from(digits >> zeros));
        Self { negative: x < 0.0, size, low: exponent.max(1) - 1075 + zeros as i32 }
    }
}

impl Exact {
    pub fn is_zero(&self) -> bool {
        self.size.0.is_empty()
    }

    pub fn is_negative(&self) -> bool {
        self.negative
    }

    pub fn abs(self) -> Self {
        Self { negative: false, ..self }
    }

    /// `self * 2^by`.
    pub fn shifted(self, by: i32) -> Self {
        Self { low: self.low + by, ..self }
    }

    /// The power of two of the leading digit.
    fn exponent(&self) -> i32 {
        self.low + self.size.bits() - 1
    }

    /// The nearest double, the even one of two as near; infinite when too large.
    pub fn value(&self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let exponent = self.exponent();
        let last = last_digit(exponent);
        // Digits below the last one kept.
        let cut = last - self.low;
        if cut <= 0 {
            return assemble(self.negative, self.size.0[0] << -cut, last, false);
        }
        let (word, bit) = (cut as usize / 64, cut as u32 % 64);
        let digit = |i: usize| self.size.0.get(i).copied().unwrap_or(0);
        let digits = (u128::from(digit(word + 1)) << 64 | u128::from(digit(word))) >> bit;
        let (word, bit) = ((cut - 1) as usize / 64, (cut - 1) as u32 % 64);
        let half = digit(word) >> bit & 1 == 1;
        let below = digit(word) & ((1 << bit) - 1) != 0 || self.size.0.iter().take(word).any(|&d| d != 0);
        assemble(self.negative, digits as u64, last, half && (below || digits % 2 == 1))
    }

    /// The double nearest to `self / by`, rounded as `value` does. `by` is positive.
    /// A negative quotient too small for any double gives -0.
    pub fn over(&self, by: &Self) -> f64 {
        debug_assert!(!by.is_zero() && !by.negative);
        if self.is_zero() {
            return 0.0;
        }
        let (mut rest, whole, exponent) = self.aligned(by);
        let last = last_digit(exponent);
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
        assemble(self.negative, digits, last, up)
    }

    /// `self / by`, cut toward zero to a whole number of 2^`unit`. `by` is positive.
    fn cut(&self, by: &Self, unit: i32) -> Self {
        if self.is_zero() {
            return Self::default();
        }
        let (mut rest, whole, exponent) = self.aligned(by);
        let mut size = Natural::default();
        let mut made = 0;
        while made <= exponent - unit && !rest.0.is_empty() {
            size.shift(1);
            if rest.compare(&whole) != Ordering::Less {
                rest.subtract(&whole);
                size.add(&Natural::new(1));
            }
            rest.shift(1);
            made += 1;
        }
        let negative = self.negative && !size.0.is_empty();
        Self { negative, size, low: exponent - made + 1 }
    }

    /// `rest`, `whole` and `exponent`, such that `|self| / by` is `rest / whole`, which is
    /// in [1, 2), times 2^`exponent`.
    fn aligned(&self, by: &Self) -> (Natural, Natural, i32) {
        let (mut rest, mut whole) = (self.size.clone(), by.size.clone());
        let longer = rest.bits() - whole.bits();
        if longer > 0 {
            whole.shift(longer as u32)
        } else {
            rest.shift(longer.unsigned_abs())
        }
        let mut exponent = longer + self.low - by.low;
        if rest.compare(&whole) == Ordering::Less {
            rest.shift(1);
            exponent -= 1;
        }
        (rest, whole, exponent)
    }
}

/// Up to so many denominators are always brought together.
const FEW: usize = 256;

/// A sum of fractions, rounded once. Those over the same denominator, but for a power of
/// two, are added as they come, so that what cancels among them is gone at once.
#[derive(Debug, Default)]
pub struct Fractions {
    /// The sum of the numerators over each odd denominator.
    by: BTreeMap<Natural, Exact>,
}

impl Fractions {
    /// Adds `over / under`. `under` is positive.
    pub fn add(&mut self, over: Exact, under: &Exact) {
        debug_assert!(!under.is_zero() && !under.negative);
        let mut odd = under.size.clone();
        let zeros = odd.strip() as i32;
        let sum = self.by.entry(odd).or_default();
        *sum = std::mem::take(sum) + &over.shifted(-under.low - zeros);
    }

    /// The double nearest to the sum times 2^`by`, rounded as `Exact::value` does.
    pub fn value(self, by: i32) -> f64 {
        let terms: Vec<(Exact, Exact)> = self
            .by
            .into_iter()
            .filter(|(_, over)| !over.is_zero())
            .map(|(size, over)| (over, Exact { negative: false, size, low: 0 }))
            .collect();
        // Many denominators make a huge common one. Cut quotients are tried first, with
        // more and more digits until the cuts can no longer change the rounding. A sum
        // that is zero, or halfway between two doubles, never gets there.
        if terms.len() > FEW {
            let top = terms.iter().map(|(n, d)| n.exponent() - d.exponent()).max().unwrap_or(0);
            for digits in [192, 384, 768, 1536, 3072] {
                let unit = top - digits;
                let sum = terms.iter().fold(Exact::default(), |sum, (n, d)| sum + &n.cut(d, unit));
                // Each cut lost less than 2^unit.
                let lost = Exact::from(terms.len() as f64).shifted(unit);
                let [low, high] = [sum.clone() - lost.clone(), sum + &lost].map(|s| s.shifted(by).value());
                if low.to_bits() == high.to_bits() {
                    return low;
                }
            }
        }
        let (over, under) = together(&terms);
        over.shifted(by).over(&under)
    }
}

/// The sum of fractions as one. Halves of like size are joined, which keeps the products small.
fn together(terms: &[(Exact, Exact)]) -> (Exact, Exact) {
    match terms {
        [] => (Exact::default(), 1.0.into()),
        [one] => one.clone(),
        _ => {
            let (left, right) = terms.split_at(terms.len() / 2);
            let ((a, b), (c, d)) = (together(left), together(right));
            (&a * &d + &c * &b, &b * &d)
        }
    }
}

/// The last of the 53 binary digits of a number, or that of the subnormal numbers.
fn last_digit(exponent: i32) -> i32 {
    (exponent - 52).max(-1074)
}

/// The double `digits * 2^last`, plus one last digit when `up`.
fn assemble(negative: bool, digits: u64, last: i32, up: bool) -> f64 {
    let size = if last > 1023 - 52 {
        f64::INFINITY
    } else {
        // The leading digit of a normal number adds one to its exponent, and so does a
        // carry out of the digits.
        f64::from_bits((((last + 1074) as u64) << 52) + digits + u64::from(up))
    };
    if negative { -size } else { size }
}

impl Neg for Exact {
    type Output = Self;
    fn neg(self) -> Self {
        Self { negative: !self.negative && !self.is_zero(), ..self }
    }
}

impl Add<&Exact> for Exact {
    type Output = Self;
    fn add(mut self, other: &Self) -> Self {
        if other.is_zero() {
            return self;
        }
        if self.is_zero() {
            return other.clone();
        }
        let mut term = other.size.clone();
        let low = self.low.min(other.low);
        self.size.shift((self.low - low) as u32);
        term.shift((other.low - low) as u32);
        self.low = low;
        if self.negative == other.negative {
            self.size.add(&term);
            return self;
        }
        if self.size.compare(&term) == Ordering::Less {
            std::mem::swap(&mut self.size, &mut term);
            self.negative = other.negative;
        }
        self.size.subtract(&term);
        self.negative &= !self.is_zero();
        self
    }
}

impl Add for Exact {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        self + &other
    }
}

impl Sub for Exact {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        self + &-other
    }
}

impl Mul for &Exact {
    type Output = Exact;
    fn mul(self, other: Self) -> Exact {
        let size = self.size.times(&other.size);
        Exact {
            negative: self.negative != other.negative && !size.0.is_empty(),
            size,
            low: self.low + other.low,
        }
    }
}

impl PartialEq for Exact {
    fn eq(&self, other: &Self) -> bool {
        self.partial_cmp(other) == Some(Ordering::Equal)
    }
}

impl PartialOrd for Exact {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        let gap = self.clone() - other.clone();
        Some(match (gap.is_zero(), gap.negative) {
            (true, _) => Ordering::Equal,
            (_, true) => Ordering::Less,
            _ => Ordering::Greater,
        })
    }
}

/// `b - a`, exactly.
pub fn between(a: [f64; 3], b: [f64; 3]) -> [Exact; 3] {
    [0, 1, 2].map(|i| Exact::from(b[i]) - Exact::from(a[i]))
}

pub fn dot(a: &[Exact; 3], b: &[Exact; 3]) -> Exact {
    &a[0] * &b[0] + &a[1] * &b[1] + &a[2] * &b[2]
}

pub fn cross(a: &[Exact; 3], b: &[Exact; 3]) -> [Exact; 3] {
    [(1, 2), (2, 0), (0, 1)].map(|(i, j)| &a[i] * &b[j] - &a[j] * &b[i])
}

/// The numbers as doubles, all divided by the power of two that brings the largest one
/// into [1, 2]: none overflows, and none that matters beside it vanishes.
pub fn scaled<const N: usize>(numbers: &[Exact; N]) -> [f64; N] {
    let top = numbers.iter().filter(|n| !n.is_zero()).map(Exact::exponent).max().unwrap_or(0);
    numbers.each_ref().map(|n| n.clone().shifted(-top).value())
}

/// The unit vector along `v`, which is not zero.
pub fn unit(v: &[Exact; 3]) -> [f64; 3] {
    let v = scaled(v);
    let length = v[0].hypot(v[1]).hypot(v[2]);
    v.map(|x| x / length)
}

/// Relative error that a computed coordinate may bear.
const ROUND_OFF: f64 = 16.0 * f64::EPSILON;

/// A vector across the plane of three points, `(b - a) x (c - a)`, exactly. None when
/// they are aligned, or could be but for the rounding of their coordinates, whose
/// largest sizes are `sizes`.
pub fn normal([a, b, c]: [[f64; 3]; 3], sizes: [f64; 3]) -> Option<[Exact; 3]> {
    let (u, v) = (between(a, b), between(a, c));
    let normal = cross(&u, &v);
    let size = sizes.map(Exact::from);
    let widest = |i: usize| {
        let (p, q) = (u[i].clone().abs(), v[i].clone().abs());
        if p < q { q } else { p }
    };
    let width = [0, 1, 2].map(widest);
    let doubtful = [(1, 2), (2, 0), (0, 1)]
        .map(|(i, j)| &Exact::from(ROUND_OFF) * &(&size[i] * &width[j] + &size[j] * &width[i]));
    normal.iter().zip(&doubtful).any(|(n, d)| n.clone().abs() > *d).then_some(normal)
}

/// Whether two points are the same but for the rounding of coordinates of size `size`.
pub fn coincide(a: [f64; 3], b: [f64; 3], size: f64) -> bool {
    let limit = &Exact::from(ROUND_OFF) * &Exact::from(size);
    between(a, b).into_iter().all(|gap| gap.abs() <= limit)
}

/// Whether every number is zero or has a size from 1 / `most` to `most`. The bounds on
/// the rounding of a determinant are relative: they hold only while no product, at any
/// step, overflows or loses digits below the smallest normal double.
fn within(numbers: &[[f64; 2]], most: f64) -> bool {
    numbers.iter().flatten().all(|x| *x == 0.0 || (1.0 / most..=most).contains(&x.abs()))
}

/// Which way `a`, `b`, `c` of a plane turn: `Greater` when counterclockwise. Exact for
/// all finite coordinates: doubles decide when they are sure to, whole numbers otherwise.
pub fn orient2d(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> Ordering {
    let [p, q] = [a, b].map(|p| [p[0] - c[0], p[1] - c[1]]);
    // Products of two: from 1e-280 to 1e280.
    if within(&[p, q], 1e140) {
        let (left, right) = (p[0] * q[1], p[1] * q[0]);
        let det = left - right;
        // Shewchuk's bound is (3 + 16 u) u, where u is half of EPSILON.
        if det.abs() > 4.0 * f64::EPSILON * (left.abs() + right.abs()) {
            return sign_of(det);
        }
    }
    let gap = |p: [f64; 2]| [0, 1].map(|i| Exact::from(p[i]) - Exact::from(c[i]));
    let (a, b) = (gap(a), gap(b));
    sign(&a[0] * &b[1] - &a[1] * &b[0])
}

/// `Greater` when `d` is inside the circle through the counterclockwise triangle
/// `abc`, `Equal` when on it. Exact for all finite coordinates, as [`orient2d`].
pub fn incircle(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> Ordering {
    let [p, q, r] = [a, b, c].map(|p| [p[0] - d[0], p[1] - d[1]]);
    // Products of two are from 1e-136 to 1e136. A minor that is not zero is at least the
    // last digit of one, above 1e-152, and its product by a lift above 1e-288.
    if within(&[p, q, r], 1e68) {
        let lift = |v: [f64; 2]| v[0] * v[0] + v[1] * v[1];
        let minor = |u: [f64; 2], v: [f64; 2]| {
            let (left, right) = (u[0] * v[1], u[1] * v[0]);
            (left - right, left.abs() + right.abs())
        };
        let terms = [(p, minor(q, r)), (q, minor(r, p)), (r, minor(p, q))];
        let det: f64 = terms.iter().map(|&(v, (m, _))| lift(v) * m).sum();
        let size: f64 = terms.iter().map(|&(v, (_, m))| lift(v) * m).sum();
        // Shewchuk's bound is (10 + 96 u) u, where u is half of EPSILON.
        if det.abs() > 16.0 * f64::EPSILON * size {
            return sign_of(det);
        }
    }
    let gap = |p: [f64; 2]| [0, 1].map(|i| Exact::from(p[i]) - Exact::from(d[i]));
    let [p, q, r] = [a, b, c].map(gap);
    let lift = |v: &[Exact; 2]| &v[0] * &v[0] + &v[1] * &v[1];
    let minor = |u: &[Exact; 2], v: &[Exact; 2]| &u[0] * &v[1] - &u[1] * &v[0];
    sign(&lift(&p) * &minor(&q, &r) + &lift(&q) * &minor(&r, &p) + &lift(&r) * &minor(&p, &q))
}

/// The sign of a double that is not zero.
fn sign_of(x: f64) -> Ordering {
    if x > 0.0 { Ordering::Greater } else { Ordering::Less }
}

fn sign(x: Exact) -> Ordering {
    match (x.is_zero(), x.is_negative()) {
        (true, _) => Ordering::Equal,
        (_, true) => Ordering::Less,
        _ => Ordering::Greater,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const TINY: f64 = f64::from_bits(1);

    fn doubles(count: usize) -> Vec<f64> {
        let mut state = 7_u64;
        let mut random = || {
            // splitmix64
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let z = (state ^ (state >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            let z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        };
        let any = std::iter::from_fn(|| Some(f64::from_bits(random()))).filter(|x| x.is_finite());
        any.take(count).collect()
    }

    #[test]
    fn one_operation_rounds_as_the_processor_does() {
        let mut given = vec![0.0, 1.0, -1.5, 3.0, TINY, -3.0 * TINY, f64::MIN_POSITIVE, f64::MAX, -f64::MAX];
        given.extend(doubles(300));
        given.extend(doubles(300).iter().map(|x| x.fract() + 1.0));
        for (i, &a) in given.iter().enumerate() {
            assert_eq!(Exact::from(a).value(), a);
            for &b in given.iter().skip(i % 7).step_by(7) {
                let (x, y) = (Exact::from(a), Exact::from(b));
                assert_eq!((&x * &y).value(), a * b, "{a} * {b}");
                assert_eq!((x.clone() + &y).value(), a + b, "{a} + {b}");
                assert_eq!((x.clone() - y.clone()).value(), a - b, "{a} - {b}");
                assert_eq!(x.partial_cmp(&y), a.partial_cmp(&b));
                if b != 0.0 {
                    let (up, down) = if b < 0.0 { (-x, -y) } else { (x, y) };
                    assert_eq!(up.over(&down), a / b, "{a} / {b}");
                    let mut one = Fractions::default();
                    one.add(up, &down);
                    assert_eq!(one.value(0), a / b, "{a} / {b}");
                }
            }
        }
    }

    #[test]
    fn nothing_is_lost_before_the_last_rounding() {
        let e = |x: f64| Exact::from(x);
        assert_eq!((e(1e308) + e(1e308) + e(TINY) - e(1e308) - e(1e308)).value(), TINY);
        assert_eq!((&(&e(1e308) * &e(1e308)) * &(&e(1e-300) * &e(1e-300))).value(), 1e16);
        // Ties and what lies just off them.
        let tie = || e(1.0) + e(f64::EPSILON / 2.0);
        assert_eq!(tie().value(), 1.0);
        assert_eq!((tie() + e(TINY)).value(), 1.0 + f64::EPSILON);
        assert_eq!((tie() + e(f64::EPSILON)).value(), 1.0 + 2.0 * f64::EPSILON);
        assert_eq!((&e(TINY) * &e(0.5)).value(), 0.0);
        assert_eq!((&e(TINY) * &e(0.75)).value(), TINY);
        assert_eq!((&e(TINY) * &e(-1.5)).value(), -2.0 * TINY);
        assert_eq!((e(f64::MAX) + e(1e291)).value(), f64::MAX);
        assert_eq!((e(-f64::MAX) - e(1e292)).value(), f64::NEG_INFINITY);
        assert_eq!(e(f64::MAX).over(&e(0.5)), f64::INFINITY);
    }

    #[test]
    fn fractions_are_rounded_once_however_many_their_denominators() {
        let e = |x: f64| Exact::from(x);
        // 1 / k - 1 / (k + 1) - 1 / (k (k + 1)) is zero, over three denominators.
        for count in [7, 100, 300] {
            let sum_of = |more: &[f64]| {
                let mut sum = Fractions::default();
                for k in 1..=count {
                    let k = f64::from(3 * k);
                    sum.add(e(1e100), &e(k));
                    sum.add(e(-1e100), &e(k + 1.0));
                    sum.add(e(-1e100), &(&e(k) * &e(k + 1.0)));
                }
                for &x in more {
                    sum.add(e(x), &e(1.0));
                }
                sum.value(0)
            };
            assert_eq!(sum_of(&[]), 0.0, "{count}");
            assert_eq!(sum_of(&[1.0]), 1.0, "{count}");
            assert_eq!(sum_of(&[-TINY]), -TINY, "{count}");
            // Halfway goes to the even double, and what lies just off it does not.
            assert_eq!(sum_of(&[1.0, f64::EPSILON / 2.0]), 1.0, "{count}");
            assert_eq!(sum_of(&[1.0, f64::EPSILON / 2.0, TINY]), 1.0 + f64::EPSILON, "{count}");
        }
    }

    #[test]
    fn aligned_points_have_no_plane() {
        let flat = |p: [[f64; 3]; 3]| {
            let size = p.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
            normal(p, [size; 3]).is_none()
        };
        assert!(flat([[0.1, 0.1, 0.0], [0.2, 0.2, 0.0], [0.1 + 0.2, 0.3, 0.0]]));
        assert!(flat([[1.0, 2.0, 0.0], [1.0, 2.0, 0.0], [3.0, 1.0, 0.0]]));
        assert!(!flat([[0.0; 3], [1e12, 1.0, 0.0], [1e12, 0.0, 0.0]]));
        assert!(!flat([[0.0; 3], [TINY, 0.0, 0.0], [0.0, TINY, 0.0]]));
        assert!(!flat([[-1e308, 0.0, 0.0], [1e308, 0.0, 0.0], [0.0, 1e308, 0.0]]));
        assert!(coincide([1.0, 0.0, 0.0], [1.0 + f64::EPSILON, 0.0, 0.0], 1.0));
        assert!(!coincide([1e12, 0.0, 0.0], [1e12, 1.0, 0.0], 1e12));
    }

    #[test]
    fn predicates_are_exact_far_from_the_origin_and_on_degenerate_points() {
        let far = |x: f64, y: f64| [1e12 + x, -1e12 + y];
        let (a, b, c) = (far(0.0, 0.0), far(1.0, 0.0), far(0.0, 1.0));
        assert_eq!(orient2d(a, b, c), Ordering::Greater);
        assert_eq!(orient2d(a, c, b), Ordering::Less);
        assert_eq!(orient2d(a, far(0.5, 0.5), far(1.0, 1.0)), Ordering::Equal);
        // The fourth corner of a square is on the circle of the three others.
        assert_eq!(incircle(a, b, c, far(1.0, 1.0)), Ordering::Equal);
        assert_eq!(incircle(a, b, c, far(0.5, 0.5)), Ordering::Greater);
        assert_eq!(incircle(a, b, c, far(2.0, 2.0)), Ordering::Less);
        let up = f64::from_bits(1.0_f64.to_bits() + 1);
        assert_eq!(incircle([0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [up, 1.0]), Ordering::Less);
        assert_eq!(orient2d([0.0, 0.0], [TINY, 0.0], [0.0, TINY]), Ordering::Greater);
    }

    /// Every order of the points, whose parity gives the sign, must agree.
    #[track_caller]
    fn check_orient(points: [[f64; 2]; 3], expected: Ordering) {
        let [a, b, c] = points;
        for [p, q, r] in [[a, b, c], [b, c, a], [c, a, b]] {
            assert_eq!(orient2d(p, q, r), expected, "{p:?} {q:?} {r:?}");
            assert_eq!(orient2d(q, p, r), expected.reverse(), "{q:?} {p:?} {r:?}");
        }
    }

    /// `expected` is the sign of the determinant, whichever way `abc` turns.
    #[track_caller]
    fn check_circle([a, b, c, d]: [[f64; 2]; 4], expected: Ordering) {
        // Each point takes the last place in turn, by an odd number of exchanges.
        for ([p, q, r, s], sign) in [
            ([a, b, c, d], expected),
            ([a, b, d, c], expected.reverse()),
            ([a, d, c, b], expected.reverse()),
            ([d, b, c, a], expected.reverse()),
        ] {
            for [p, q, r] in [[p, q, r], [q, r, p], [r, p, q]] {
                assert_eq!(incircle(p, q, r, s), sign, "{p:?} {q:?} {r:?} {s:?}");
                assert_eq!(incircle(q, p, r, s), sign.reverse(), "{q:?} {p:?} {r:?} {s:?}");
            }
        }
    }

    #[test]
    fn predicates_are_exact_when_a_product_overflows_or_underflows() {
        use Ordering::{Equal, Greater, Less};
        const MAX: f64 = f64::MAX;
        // A minor that vanished in doubles rules the determinant, about -1e-30.
        check_circle([[1e-70, 0.0], [1e150, 0.0], [0.0, 1e-260], [0.0, 0.0]], Less);
        check_circle([[1e-70, -0.0], [1e150, 0.0], [-0.0, 1e-260], [0.0, -0.0]], Less);
        check_circle([[1e150, 0.0], [1e-70, 0.0], [0.0, 1e-260], [0.0, 0.0]], Greater);
        check_circle([[TINY, 0.0], [1e308, 0.0], [0.0, TINY], [0.0, 0.0]], Less);
        check_circle([[TINY, 0.0], [0.0, TINY], [-TINY, 0.0], [0.0, 0.0]], Greater);
        // Squares, whose corners are cocircular, and their neighbours one digit away.
        for s in [TINY, 1e-310, 1e-260, 1e-162, 1e-70, 1e-68, 1.0, 1e68, 1e70, 1e150, 1e308, MAX] {
            let square = [[-s, -s], [s, -s], [s, s], [-s, s]];
            check_circle(square, Equal);
            let near = f64::from_bits(s.to_bits() - 1);
            let [a, b, c, _] = square;
            check_circle([a, b, c, [-near, s]], Greater);
            check_circle([a, b, c, [-s, near]], Greater);
            if near > 0.0 {
                check_circle([[-near, -near], [near, -near], [near, near], [-near, s]], Less);
            }
            check_orient([a, b, c], Greater);
            check_orient([a, [0.0, -0.0], c], Equal);
            check_orient([a, [-0.0, TINY], c], Less);
            check_orient([a, [TINY, 0.0], c], Greater);
        }
        // Differences that overflow, and products of the two ends of the doubles.
        check_orient([[-MAX, -MAX], [MAX, -MAX], [MAX, MAX]], Greater);
        check_orient([[-MAX, 0.0], [MAX, 0.0], [0.0, TINY]], Greater);
        check_orient([[-MAX, 0.0], [MAX, -0.0], [0.0, -TINY]], Less);
        check_orient([[-MAX, 0.0], [MAX, 0.0], [1.0, -0.0]], Equal);
        check_orient([[1e-260, 0.0], [0.0, 1e-70], [0.0, 0.0]], Greater);
        check_orient([[1e308, 1e-260], [1e150, TINY], [0.0, 0.0]], Greater);
        check_orient([[1e-70, 1e-260], [2e-70, 2e-260], [0.0, 0.0]], Equal);
        check_orient([[1e-260, 1e308], [TINY, 1e150], [0.0, 0.0]], Less);
    }

    #[test]
    fn predicates_agree_with_whole_numbers_at_every_scale() {
        let mut state = 5_u64;
        let mut whole = || {
            state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            // Small enough for many alignments and cocircular points.
            (state >> 40) as i128 % 17 - 8
        };
        // Doubles from 2^-1074 to 2^1023, through the edges of both fast paths.
        let scales =
            [-1074, -1022, -900, -540, -466, -465, -227, -226, 0, 222, 225, 226, 464, 465, 900, 1019];
        for _ in 0..400 {
            let points = [(); 4].map(|()| [whole(), whole()]);
            let gap = |i: usize, o: usize| [0, 1].map(|k| points[i][k] - points[o][k]);
            let minor = |u: [i128; 2], v: [i128; 2]| u[0] * v[1] - u[1] * v[0];
            let lift = |u: [i128; 2]| u[0] * u[0] + u[1] * u[1];
            let turn = minor(gap(0, 2), gap(1, 2)).cmp(&0);
            let [p, q, r] = [0, 1, 2].map(|i| gap(i, 3));
            let circle = (lift(p) * minor(q, r) + lift(q) * minor(r, p) + lift(r) * minor(p, q)).cmp(&0);
            for i in scales {
                let at = |n: i128, by: i32| Exact::from(n as f64).shifted(by).value();
                let placed = points.map(|p| p.map(|n| at(n, i)));
                check_circle(placed, circle);
                // The turn keeps its sign when each axis has its own scale.
                for j in scales {
                    let [a, b, c, _] = points.map(|p| [at(p[0], i), at(p[1], j)]);
                    check_orient([a, b, c], turn);
                }
            }
        }
    }
}
