//! Reals that remember the decimal number they were written as.
//!
//! The double of `9999999999999999.` or of `0.3` is not the number that was
//! written, and nothing in it tells a datum from the result of a computation. So
//! a real keeps, next to its double, an exact decimal and, when it does not come
//! from data alone, the computed number that this decimal multiplies. Sums,
//! products and terminating quotients of data are data again.
//!
//! Anything else is a computed number: a double, a bound on its error, and the
//! computation it comes from. Two of them are the same number only when they come
//! from the same operation on the same numbers. Equal doubles prove nothing:
//! `1.0000000000000002 ** 0.5` and `1. ** 0.5` are both 1.

use std::hash::{DefaultHasher, Hash, Hasher};
use std::ops::Neg;
use std::sync::atomic::{AtomicU64, Ordering};

/// Largest exponent kept: far beyond doubles, far below what `i32` holds.
const MAX_EXPONENT: i32 = 1000;

/// Relative error of one operation on doubles, with some margin.
const ROUND_OFF: f64 = f64::EPSILON;

/// Same for a function of the mathematical library.
const FUNCTION_ROUND_OFF: f64 = 4.0 * f64::EPSILON;

/// Error of the double nearest to a number: relative, but for those too small.
fn rounding(v: f64) -> f64 {
    ROUND_OFF * v.abs() + if v.is_normal() { 0.0 } else { f64::MIN_POSITIVE }
}

/// `digits x 10^exponent`, exactly. Without trailing zeros, so that equal numbers
/// have equal parts. Operations give `None` when 38 digits do not hold the result.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Decimal {
    digits: i128,
    exponent: i32,
}

/// Parts of `-12.5E-3`: sign, digits without the zeros of both ends, exponent.
/// An exponent out of `i64` is a bound of it.
fn split(text: &str) -> Option<(bool, String, i64)> {
    let (mantissa, exponent) = text.split_once(['e', 'E']).unwrap_or((text, "0"));
    let negative = mantissa.starts_with('-');
    let mantissa = mantissa.strip_prefix(['+', '-']).unwrap_or(mantissa);
    let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let size = exponent.strip_prefix(['+', '-']).unwrap_or(exponent);
    let numeric = |s: &str| s.bytes().all(|b| b.is_ascii_digit());
    if whole.len() + fraction.len() == 0
        || size.is_empty()
        || ![whole, fraction, size].into_iter().all(numeric)
    {
        return None;
    }
    let size = size.parse::<i64>().unwrap_or(i64::MAX);
    let exponent = if exponent.starts_with('-') { -size } else { size };
    let all = [whole, fraction].concat();
    let digits = all.trim_end_matches('0');
    let exponent = exponent.saturating_add((all.len() - digits.len()) as i64 - fraction.len() as i64);
    Some((negative, digits.trim_start_matches('0').to_owned(), exponent))
}

fn common_divisor(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

impl Decimal {
    pub const ZERO: Self = Self { digits: 0, exponent: 0 };
    pub const ONE: Self = Self { digits: 1, exponent: 0 };

    pub fn new(mut digits: i128, mut exponent: i32) -> Option<Self> {
        if digits == 0 {
            return Some(Self::ZERO);
        }
        while digits % 10 == 0 {
            digits /= 10;
            exponent = exponent.checked_add(1)?;
        }
        (digits != i128::MIN && exponent.unsigned_abs() <= MAX_EXPONENT as u32)
            .then_some(Self { digits, exponent })
    }

    /// Reads `-12.5E-3`.
    pub fn parse(text: &str) -> Option<Self> {
        let (negative, digits, exponent) = split(text)?;
        if digits.is_empty() {
            return Some(Self::ZERO);
        }
        let digits: i128 = digits.parse().ok()?;
        Self::new(if negative { -digits } else { digits }, exponent.try_into().ok()?)
    }

    pub fn digits(self) -> i128 {
        self.digits
    }

    pub fn exponent(self) -> i32 {
        self.exponent
    }

    pub fn is_zero(self) -> bool {
        self.digits == 0
    }

    /// Whether a whole number is odd, or `None` for one that is not whole.
    fn parity(self) -> Option<bool> {
        (self.exponent >= 0).then_some(self.exponent == 0 && self.digits % 2 != 0)
    }

    /// The number of factors of a power worked out exactly.
    fn count(self) -> Option<u32> {
        let tens = 10i128.checked_pow(self.exponent.try_into().ok()?)?;
        self.digits.checked_mul(tens).filter(|n| (0..=64).contains(n)).map(|n| n as u32)
    }

    fn abs(self) -> Self {
        if self.digits < 0 { -self } else { self }
    }

    /// Nearest double, infinite beyond them.
    pub fn value(self) -> f64 {
        format!("{}e{}", self.digits, self.exponent).parse().expect("decimal number")
    }

    /// Nearest double, and a bound on its distance to the number.
    fn rounded(self) -> (f64, f64) {
        let v = self.value();
        let whole = self.is_zero() || (self.exponent >= 0 && v.abs() <= 1.0 / f64::EPSILON);
        (v, if whole { 0.0 } else { rounding(v) })
    }

    /// Decimals whose sum is a finite double, with all its digits.
    fn parts_of(value: f64) -> Vec<Self> {
        // The last binary place is the last decimal one as well.
        let places = 1075usize.saturating_sub((value.to_bits() >> 52 & 0x7ff).max(1) as usize);
        let digits = format!("{:.places$}", value.abs()).replace('.', "");
        let part = |(k, part): (usize, &[u8])| {
            let size = part.iter().fold(0i128, |n, d| 10 * n + i128::from(d - b'0'));
            Self::new(if value < 0.0 { -size } else { size }, 30 * k as i32 - places as i32)
        };
        digits.as_bytes().rchunks(30).enumerate().filter_map(part).filter(|d| !d.is_zero()).collect()
    }

    pub fn plus(self, other: Self) -> Option<Self> {
        if self.is_zero() || other.is_zero() {
            return Some(if self.is_zero() { other } else { self });
        }
        let (high, low) = if self.exponent >= other.exponent { (self, other) } else { (other, self) };
        let shift = 10i128.checked_pow(high.exponent.abs_diff(low.exponent))?;
        Self::new(high.digits.checked_mul(shift)?.checked_add(low.digits)?, low.exponent)
    }

    pub fn times(self, other: Self) -> Option<Self> {
        Self::new(self.digits.checked_mul(other.digits)?, self.exponent + other.exponent)
    }

    /// `None` as well when the quotient has no last digit.
    pub fn over(self, other: Self) -> Option<Self> {
        if other.is_zero() {
            return None;
        }
        let common = common_divisor(self.digits.unsigned_abs(), other.digits.unsigned_abs());
        let common = i128::try_from(common).ok()?;
        let (numerator, divisor) = (self.digits / common, other.digits / common);
        let mut rest = divisor.abs();
        let mut remove = |p: i128| {
            let mut count = 0;
            while rest % p == 0 {
                rest /= p;
                count += 1;
            }
            count
        };
        let places: u32 = remove(2).max(remove(5));
        if rest != 1 {
            return None;
        }
        let factor = 10i128.checked_pow(places)? / divisor;
        let exponent = self.exponent - other.exponent - i32::try_from(places).ok()?;
        Self::new(numerator.checked_mul(factor)?, exponent)
    }

    /// The square root, when it is a decimal number: an even power of ten times a
    /// square, whatever the doubles of the two are.
    fn sqrt(self) -> Option<Self> {
        let root = self.digits.checked_isqrt()?;
        let exact = self.exponent % 2 == 0 && root * root == self.digits;
        exact.then(|| Self::new(root, self.exponent / 2)).flatten()
    }

    /// The same quotient in lowest terms, without signs: `2/6` is `1/3`.
    fn lowest_terms(self, other: Self) -> (Self, Self) {
        let common = common_divisor(self.digits.unsigned_abs(), other.digits.unsigned_abs());
        let reduced = || {
            let common = i128::try_from(common).ok().filter(|c| *c != 0)?;
            let numerator = Self::new(self.digits / common, self.exponent - other.exponent)?;
            Some((numerator.abs(), Self::new(other.digits / common, 0)?.abs()))
        };
        reduced().unwrap_or((self.abs(), other.abs()))
    }

    /// Sum of any number of terms of any sizes, exact until it is rounded once,
    /// and a bound on that rounding: zero for a sum that is zero.
    pub fn sum(terms: &[Self]) -> (f64, f64) {
        let short = terms.iter().try_fold(Self::ZERO, |sum, t| sum.plus(*t));
        if let Some(sum) = short {
            return sum.rounded();
        }
        let lowest = terms.iter().map(|t| t.exponent).min().unwrap_or(0);
        let highest = terms.iter().map(|t| t.exponent).max().unwrap_or(0);
        // Room for the 39 digits of the highest term and for the carries.
        let mut places = vec![0i64; (highest - lowest) as usize + 60];
        for t in terms {
            let mut rest = t.digits;
            for place in places.iter_mut().skip((t.exponent - lowest) as usize) {
                if rest == 0 {
                    break;
                }
                *place += (rest % 10) as i64;
                rest /= 10;
            }
        }
        let carry = |places: &mut [i64]| {
            places.iter_mut().fold(0, |carry, d| {
                let all = *d + carry;
                *d = all.rem_euclid(10);
                all.div_euclid(10)
            })
        };
        let negative = carry(&mut places) < 0;
        if negative {
            places.iter_mut().for_each(|d| *d = -*d);
            carry(&mut places);
        }
        if places.iter().all(|d| *d == 0) {
            return (0.0, 0.0);
        }
        let digits: String = places.iter().rev().map(|d| char::from(b'0' + *d as u8)).collect();
        let size: f64 = format!("{digits}e{lowest}").parse().expect("decimal number");
        (if negative { -size } else { size }, rounding(size))
    }

    /// The same sum, and what its double leaves of it: about 32 digits in all.
    pub fn sum_and_rest(terms: &[Self]) -> (f64, f64) {
        let (sum, _) = Self::sum(terms);
        if !sum.is_finite() {
            return (sum, 0.0);
        }
        let taken = Self::parts_of(sum).into_iter().map(|d| -d);
        (sum, Self::sum(&terms.iter().copied().chain(taken).collect::<Vec<_>>()).0)
    }
}

impl Neg for Decimal {
    type Output = Self;
    fn neg(self) -> Self {
        Self { digits: -self.digits, ..self }
    }
}

impl From<i64> for Decimal {
    fn from(v: i64) -> Self {
        Self::new(v.into(), 0).expect("an integer of 19 digits")
    }
}

/// The computation a number comes from. Equal sources mean equal numbers.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Source(u128);

impl Source {
    /// No computation: the data themselves.
    pub const DATA: Self = Self(0);

    /// An operation and the numbers it applies to.
    pub fn of(operation: &impl Hash) -> Self {
        let mut hasher = DefaultHasher::new();
        operation.hash(&mut hasher);
        let high = hasher.finish();
        hasher.write_u8(1);
        Self(u128::from(high) << 64 | u128::from(hasher.finish()))
    }

    /// A computation nothing is known of, unlike any other.
    pub fn unknown() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        Self::of(&("unknown", NEXT.fetch_add(1, Ordering::Relaxed)))
    }
}

/// A computed number: within `error` of `value`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Base {
    pub value: f64,
    pub error: f64,
    pub source: Source,
}

/// A double, and where it comes from: `scale x base`, or `scale` alone for data.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Real {
    value: f64,
    scale: Decimal,
    base: Option<Base>,
}

/// What two computed numbers must share to be the same one.
type Identity = (Decimal, Source);

/// Values of `f` at the corners of a box: its bounds where `f` is monotonic in
/// each of its operands.
fn corners(f: impl Fn(f64, f64) -> f64, [a, b]: [f64; 2], [c, d]: [f64; 2]) -> [f64; 4] {
    [f(a, c), f(a, d), f(b, c), f(b, d)]
}

impl Real {
    /// A number written in the source, as [`Decimal::parse`] reads it.
    pub fn literal(text: &str) -> Option<Self> {
        let value: f64 = text.parse().ok()?;
        if let Some(scale) = Decimal::parse(text) {
            return Some(Self { value, scale, base: None });
        }
        // Too long or too small: known up to its double, and told from others by
        // its digits.
        let (negative, digits, exponent) = split(text)?;
        let beyond = matches!(exponent, i64::MIN..=-1_000_000_000)
            .then(|| text.trim_start_matches(['+', '-']).to_owned());
        let source = Source::of(&("literal", digits, exponent, beyond));
        Some(Self::computed(value, negative, value.abs(), rounding(value), source))
    }

    /// Puts back together what the accessors gave.
    pub fn from_parts(value: f64, scale: Decimal, base: Option<Base>) -> Self {
        match base {
            // A computed number known to be zero is the number zero.
            Some(b) if b.value == 0.0 && b.error == 0.0 => Self { value, scale: Decimal::ZERO, base: None },
            _ => Self { value, scale, base },
        }
    }

    /// The double every computation uses.
    pub fn value(self) -> f64 {
        self.value
    }

    pub fn scale(self) -> Decimal {
        self.scale
    }

    pub fn base(self) -> Option<Base> {
        self.base
    }

    pub fn identity(self) -> Identity {
        (self.scale, self.base.map_or(Source::DATA, |b| b.source))
    }

    /// The number, when no computation is left in it.
    fn exact(self) -> Option<Decimal> {
        (self.base.is_none() || self.scale.is_zero()).then_some(self.scale)
    }

    /// Sign of the number, which its double may have lost: `None` when unknown.
    fn is_negative(self) -> Option<bool> {
        let (value, error) = self.estimate();
        match self.exact() {
            Some(scale) => Some(scale.digits < 0),
            None => (value.abs() > error).then_some(value < 0.0),
        }
    }

    /// The best double for the number, and a bound on its error. Unlike
    /// [`Real::value`], it does not hold the round-off of operations on data.
    pub fn estimate(self) -> (f64, f64) {
        let (scale, off) = self.scale.rounded();
        match self.base {
            None => (scale, off),
            Some(_) if self.scale.is_zero() => (0.0, 0.0),
            Some(b) => {
                let value = scale * b.value;
                let lost = if scale.abs() == 1.0 { 0.0 } else { rounding(value) };
                let truncated = if off == 0.0 { 0.0 } else { off * (b.value.abs() + b.error) };
                (value, scale.abs() * b.error + truncated + lost)
            }
        }
    }

    /// `+-base`, from a computation whose operands had their signs taken out.
    fn computed(value: f64, negative: bool, base: f64, error: f64, source: Source) -> Self {
        let scale = if negative { -Decimal::ONE } else { Decimal::ONE };
        let known = base.is_finite() && !error.is_nan();
        let (base, error) = if known { (base, error) } else { (value, f64::INFINITY) };
        Self::from_parts(value, scale, Some(Base { value: base, error, source }))
    }

    /// Exact multiple of a base, unless that multiple is no usual double.
    fn known(value: f64, scale: Option<Decimal>, base: Option<Base>) -> Option<Self> {
        let usual = |s: &Decimal| base.is_none() || s.is_zero() || s.value().is_normal();
        scale.filter(usual).map(|scale| Self { value, scale, base })
    }

    pub fn plus(self, other: Self) -> Self {
        let value = self.value + other.value;
        let base = if self.scale.is_zero() { other.base } else { self.base };
        let same = self.scale.is_zero() || other.scale.is_zero() || self.identity().1 == other.identity().1;
        let sum = same.then(|| self.scale.plus(other.scale)).flatten();
        Self::known(value, sum, base).unwrap_or_else(|| {
            // `b - a` is the opposite of `a - b`.
            let order = |r: &Self| (r.identity().1, r.scale.abs());
            let (first, last) = if order(&self) <= order(&other) { (self, other) } else { (other, self) };
            let negative = first.scale.digits < 0;
            let (first, last) = if negative { (-first, -last) } else { (first, last) };
            let ((a, da), (b, db)) = (first.estimate(), last.estimate());
            let source = Source::of(&("+", first.identity(), last.identity()));
            Self::computed(value, negative, a + b, da + db + ROUND_OFF * (a + b).abs(), source)
        })
    }

    pub fn minus(self, other: Self) -> Self {
        self.plus(-other)
    }

    pub fn times(self, other: Self) -> Self {
        let value = self.value * other.value;
        if self.scale.is_zero() || other.scale.is_zero() {
            return Self { value, scale: Decimal::ZERO, base: None };
        }
        let product = (self.base.is_none() || other.base.is_none()).then(|| self.scale.times(other.scale));
        Self::known(value, product.flatten(), self.base.or(other.base)).unwrap_or_else(|| {
            let (first, last) = (self.unsigned(), other.unsigned());
            let (first, last) =
                if first.identity() <= last.identity() { (first, last) } else { (last, first) };
            let ((a, da), (b, db)) = (first.estimate(), last.estimate());
            let error = a.abs() * db + b.abs() * da + da * db + rounding(a * b);
            let source = Source::of(&("*", first.identity(), last.identity()));
            Self::computed(value, self.is_opposite(other), a * b, error, source)
        })
    }

    pub fn over(self, other: Self) -> Self {
        let value = self.value / other.value;
        let scale = other.base.is_none().then(|| self.scale.over(other.scale)).flatten();
        Self::known(value, scale, self.base).unwrap_or_else(|| {
            let (first, last) = (self.unsigned(), other.unsigned());
            let ((a, da), (b, db)) = (first.estimate(), last.estimate());
            let quotient = a / b;
            // A divisor that may be zero gives anything.
            let room = b.abs() - db;
            let error = if room > 0.0 { da / room + quotient.abs() * (db / room) } else { f64::INFINITY };
            let (numerator, divisor) = self.scale.lowest_terms(other.scale);
            let source = Source::of(&("/", numerator, first.identity().1, divisor, last.identity().1));
            Self::computed(value, self.is_opposite(other), quotient, error + rounding(quotient), source)
        })
    }

    /// The sign and the parity are those of the numbers: the doubles of -1 and of
    /// 65, once computed, may be 0 and 64.
    pub fn power(self, exponent: Self) -> Self {
        let value = self.value.powf(exponent.value);
        // For a number of unknown sign, the bounds below are tighter.
        let half = Decimal { digits: 5, exponent: -1 };
        if exponent.exact() == Some(half) && self.is_negative() == Some(false) {
            return Self { value, ..self.sqrt() };
        }
        let factors = exponent.exact().and_then(Decimal::count).zip(self.exact());
        let product = factors.and_then(|(n, x)| (0..n).try_fold(Decimal::ONE, |p, _| p.times(x)));
        Self::known(value, product, None).unwrap_or_else(|| {
            let size = self.magnitude().map2("**", exponent, f64::powf, |[low, high], exponents| {
                corners(f64::powf, [low.max(0.0), high], exponents)
            });
            let doubtful = |best, error| {
                let source = Source::of(&("** of any sign", self.identity(), exponent.identity()));
                Self::computed(value, false, best, error, source)
            };
            let whole = exponent.exact().map(Decimal::parity);
            let power = match (self.is_negative(), whole) {
                (Some(false), _) | (_, Some(Some(false))) => size,
                (Some(true), Some(Some(true))) => -size,
                (None, Some(Some(true))) => {
                    let (best, error) = size.estimate();
                    let best = best.copysign(self.estimate().0);
                    doubtful(best, 2.0 * best.abs() + error)
                }
                // It only exists if the base is not negative.
                (None, Some(None)) => size,
                // No such number, or one of unknown sign.
                (Some(true), Some(None)) | (_, None) => doubtful(value, f64::INFINITY),
            };
            Self { value, ..power }
        })
    }

    /// Exact for the square of a decimal number, as `** 0.5` is.
    pub fn sqrt(self) -> Self {
        let value = self.value.sqrt();
        Self::known(value, self.exact().and_then(Decimal::sqrt), None).unwrap_or_else(|| {
            self.map("SQRT", f64::sqrt, |low, high| [low, high].map(|x| f64::sqrt(x.max(0.0))))
        })
    }

    /// `f` of one number, known as `name`. `ends` gives values that bound `f`
    /// between two numbers, or NaN when it has no bound there.
    pub fn map(self, name: &str, f: impl Fn(f64) -> f64, ends: impl Fn(f64, f64) -> [f64; 2]) -> Self {
        let (a, error) = self.estimate();
        let wide = error + FUNCTION_ROUND_OFF * a.abs();
        let ends = ends(a - wide, a + wide);
        // `SIN 180` is an exact zero, but not a function too small for doubles all around.
        let exact = error == 0.0 && (a == 0.0 || ends.iter().any(|v| v.abs() >= f64::MIN_POSITIVE));
        let source = Source::of(&("of one", name, self.identity()));
        Self::function(source, f(self.value), f(a), &ends, exact)
    }

    /// `f` of two numbers, as [`Real::map`]. `ends` is given an interval for each.
    /// `f` is only zero where its first operand is: any other zero is an underflow.
    pub fn map2(
        self,
        name: &str,
        other: Self,
        f: impl Fn(f64, f64) -> f64,
        ends: impl Fn([f64; 2], [f64; 2]) -> [f64; 4],
    ) -> Self {
        let ((a, da), (b, db)) = (self.estimate(), other.estimate());
        let (wide_a, wide_b) = (da + FUNCTION_ROUND_OFF * a.abs(), db + FUNCTION_ROUND_OFF * b.abs());
        let ends = ends([a - wide_a, a + wide_a], [b - wide_b, b + wide_b]);
        let exact = a == 0.0 && da == 0.0 && (db == 0.0 || ends == [0.0; 4]);
        let source = Source::of(&("of two", name, self.identity(), other.identity()));
        Self::function(source, f(self.value, other.value), f(a, b), &ends, exact)
    }

    /// `best` is the function of the best operands. If it is zero, `exact` tells
    /// whether the function is.
    fn function(source: Source, value: f64, best: f64, ends: &[f64], exact: bool) -> Self {
        let error = if best == 0.0 && exact {
            0.0
        } else {
            let own =
                FUNCTION_ROUND_OFF * best.abs() + if best.is_normal() { 0.0 } else { f64::MIN_POSITIVE };
            let away = |v: &f64| if v.is_nan() { f64::INFINITY } else { (v - best).abs() };
            own + ends.iter().map(away).fold(0.0, f64::max)
        };
        Self::computed(value, false, best, error, source)
    }

    /// Absolute value, exact unless the sign is not known.
    pub fn magnitude(self) -> Self {
        let (value, error) = self.estimate();
        match self.base {
            Some(_) if value.abs() <= error && !self.scale.is_zero() => {
                self.map("ABS", f64::abs, |low, high| [low.abs(), high.abs()])
            }
            None if self.scale.digits >= 0 => Self { value: self.value.abs(), ..self },
            Some(_) if value >= 0.0 => Self { value: self.value.abs(), ..self },
            _ => Self { value: self.value.abs(), ..-self },
        }
    }

    /// One of two numbers of the same double, when nothing tells which.
    pub fn either(self, other: Self) -> Self {
        let ((a, da), (b, db)) = (self.estimate(), other.estimate());
        let error = da.max((b - a).abs() + db);
        Self::computed(self.value, false, a, error, Source::unknown())
    }

    fn unsigned(self) -> Self {
        Self { scale: self.scale.abs(), ..self }
    }

    fn is_opposite(self, other: Self) -> bool {
        (self.scale.digits < 0) != (other.scale.digits < 0)
    }
}

/// A computed double nothing else is known of, taken as right to its last digits.
impl From<f64> for Real {
    fn from(value: f64) -> Self {
        let error = if value == 0.0 { 0.0 } else { rounding(value) };
        Self::computed(value, false, value, error, Source::unknown())
    }
}

impl From<i64> for Real {
    fn from(v: i64) -> Self {
        Self { value: v as f64, scale: v.into(), base: None }
    }
}

impl Neg for Real {
    type Output = Self;
    fn neg(self) -> Self {
        Self { value: -self.value, scale: -self.scale, base: self.base }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn d(text: &str) -> Decimal {
        Decimal::parse(text).unwrap()
    }

    fn r(text: &str) -> Real {
        Real::literal(text).unwrap()
    }

    /// The difference of two numbers is an exact zero.
    fn same(a: Real, b: Real) -> bool {
        a.minus(b).scale().is_zero()
    }

    #[test]
    fn decimals_are_read_exactly() {
        for (a, b) in
            [("-12.50E-3", "-0.0125"), ("+1.E16", "10000000000000000."), (".5", "5E-1"), ("-0.", "0")]
        {
            assert_eq!(d(a), d(b), "{a}");
        }
        assert_ne!(d("9999999999999999."), d("1.E16"));
        assert_eq!(d("9999999999999999999998.").digits(), 9999999999999999999998);
        assert_eq!(d("1.00000000000000000000000000000000000000000000"), Decimal::ONE);
        assert_eq!(d("100000000000000000000000000000000000000000000.000"), d("1.E44"));
        assert_eq!(d("0.E-99999999999999999999999"), Decimal::ZERO);
        for refused in
            ["1.E99999", "1234567890123456789012345678901234567891.", "1.E", "x", "", ".", "--1", "1.2.3"]
        {
            assert_eq!(Decimal::parse(refused), None, "{refused}");
        }
    }

    /// `i32::MIN` made its absolute value overflow.
    #[test]
    fn extreme_exponents_are_read_without_overflow() {
        for text in [
            "1.E-2147483648",
            "10.E-2147483648",
            "0.1E-2147483648",
            "1.E-2147483647",
            "1.E-9223372036854775808",
            "0.1E-9223372036854775808",
            "1.E-99999999999999999999999",
            "1.E-1001",
        ] {
            assert_eq!(Decimal::parse(text), None, "{text}");
            for text in [text.to_owned(), format!("-{text}")] {
                let v = r(&text);
                assert_eq!((v.value(), same(v, v)), (0.0, true), "{text}");
                // It is no zero, and nothing is lost of that.
                assert!(v.estimate().1 > 0.0 && !same(v, r("0.")), "{text}");
                assert!(v.times(r("1.E300")).estimate().1 > 0.0, "{text}");
            }
        }
        assert!(!same(r("1.E-2147483648"), r("2.E-2147483648")));
        assert!(!same(r("1.E-99999999999999999999998"), r("1.E-99999999999999999999999")));
        for text in ["1.E2147483647", "1.E2147483648", "1.E99999999999999999999"] {
            assert_eq!((Decimal::parse(text), r(text).value()), (None, f64::INFINITY), "{text}");
        }
        assert_eq!(Decimal::new(1, i32::MIN), None);
        assert_eq!(Decimal::new(10, i32::MAX), None);
        let (small, large) = (d("1.E-1000"), d("1.E1000"));
        assert_eq!((small.times(small), small.over(large), large.over(small)), (None, None, None));
        assert_eq!(small.plus(large), None);
        assert_eq!(Decimal::sum(&[small, large, -large]), (0.0, f64::MIN_POSITIVE));
    }

    #[test]
    fn data_combine_into_data() {
        let zero = r("0.1").plus(r("0.2")).minus(r("0.3"));
        assert_eq!((zero.scale(), zero.base(), zero.estimate()), (Decimal::ZERO, None, (0.0, 0.0)));
        // The double stays that of the usual arithmetic.
        assert_eq!(zero.value(), 0.1 + 0.2 - 0.3);
        assert_eq!(r("0.1").times(r("3.")).scale(), d("0.3"));
        assert_eq!(r("3.E30").over(r("-8000.")).scale(), d("-3.75E26"));
        assert_eq!(r("10.").power(16i64.into()).scale(), d("1E16"));
        assert_eq!(r("1.").over(r("0.")).value(), f64::INFINITY);
        assert_eq!(r("-0.3").magnitude(), r("0.3"));
    }

    /// Judged on the written decimals, for `** 0.5` and `sqrt` alike.
    #[test]
    fn exact_square_roots_of_data_are_data() {
        for (square, root) in [
            ("0.", "0."),
            ("4.", "2."),
            ("2.25", "1.5"),
            ("0.01", "0.1"),
            ("1.E14", "1.E7"),
            ("1.E32", "1.E16"),
            // Their doubles have digits on both sides of a chunk of `parts_of`.
            ("100000020000001.", "10000001."),
            ("0.000100000020000001", "0.010000001"),
            ("99999999999999999980000000000000000001.", "9999999999999999999."),
        ] {
            for found in [r(square).power(r("0.5")), r(square).sqrt()] {
                assert_eq!((found.scale(), found.base()), (d(root), None), "{square}");
            }
        }
        let computed = r("4.E16").plus(Real::from(1.0));
        let others = [r("2."), r("1.E15"), r("100000020000002."), r("4.E16").plus(r("1.")), 4.0.into()];
        for square in others.into_iter().chain([computed]) {
            let (power, root) = (square.power(r("0.5")), square.sqrt());
            assert!(same(power, root) && root.base().is_some(), "{square:?}");
            let (value, error) = root.estimate();
            assert_eq!(value, square.estimate().0.sqrt());
            assert!(error > 0.0 && error <= 8.0 * f64::EPSILON * value, "{square:?}: {error:e}");
        }
        assert_eq!(r("4.").power(r("0.5")).power(r("0.")).minus(r("1.")), r("0."));
        // The exact number is -1, and its double 0.
        let negative = r("9999999999999999.").minus(r("1.E16"));
        assert!(negative.sqrt().estimate().1.is_infinite());
        assert!(negative.power(r("0.5")).estimate().1.is_infinite());
        for negative in [r("-4."), r("-1.E14")] {
            assert!(negative.sqrt().value().is_nan() && negative.power(r("0.5")).value().is_nan());
        }
    }

    #[test]
    fn computed_numbers_are_told_from_data() {
        let third = r("-1.").over(r("3."));
        assert_eq!((third.scale(), third.base().unwrap().value), (d("-1"), 1.0 / 3.0));
        let gone = third.times(r("2.")).minus(third).minus(third);
        assert_eq!((gone.scale(), gone.estimate()), (Decimal::ZERO, (0.0, 0.0)));
        assert_eq!(gone.plus(r("4.")).scale(), d("4"));
        assert_eq!(gone.plus(r("4.")).base(), None);
        assert_eq!(third.plus(r("1.")).value(), 1.0 - 1.0 / 3.0);
        // One digit too many for exact arithmetic.
        let long = r("1.234567890123456789012345678901");
        assert_eq!(long.times(long).base().unwrap().value, long.value() * long.value());
    }

    /// Equal numbers for the same operation on the same numbers, whatever the
    /// order and the signs; equal doubles are not enough.
    #[test]
    fn computations_are_the_same_number_only_from_the_same_operands() {
        let half = r("0.5");
        let (a, b) = (r("1.0000000000000002").power(half), r("1.").power(half));
        assert_eq!((a.value(), b.value()), (1.0, 1.0));
        let left = a.minus(b);
        assert!(!same(a, b) && left.value() == 0.0);
        // The true difference is 1e-16.
        assert!(left.estimate().1 >= 1e-16 && left.estimate().1 < 1e-14);
        assert!(same(a, r("1.0000000000000002").power(half)));
        // An unknown sign is not given to a zero.
        assert!(same(a.minus(b), -b.minus(a)) && !same(a.minus(b), b.minus(a)));
        assert!(same(a.plus(r("4.")), r("4.").plus(a)));
        assert!(same(a.times(b), b.times(a)) && same(a.times(b), -(-b).times(a)));
        assert!(same(r("1.").over(r("3.")), r("-20.").over(r("-60."))));
        assert!(!same(r("1.").over(r("3.")), r("1.0000000000000000000001").over(r("3."))));
        assert!(same(r("-8.").power(r("3.")).power(r("71.")), -(r("512.").power(r("71.")))));
        assert!(!same(1.0.into(), 1.0.into()));
        let (long, longer) =
            (r("1000000000000000000000000000000000000003."), r("1000000000000000000000000000000000000001."));
        assert_eq!(long.value(), longer.value());
        assert!(!same(long, longer) && same(long, r("1000000000000000000000000000000000000003.000")));
        assert!(same(long, -r("-1000000000000000000000000000000000000003.")));
    }

    /// A function of one number is not that of this number and zero, and neither
    /// is an operator of the same operands.
    #[test]
    fn functions_are_told_by_their_operands() {
        let one = |x: Real| x.map("F", |x| x, |low, high| [low, high]);
        let two = |x: Real, y: Real| x.map2("F", y, |x, _| x, |x, _| [x[0], x[0], x[1], x[1]]);
        let (x, zero) = (r("3."), r("0."));
        assert!(same(one(x), one(x)) && same(two(x, zero), two(x, zero)));
        assert!(!same(one(x), two(x, zero)) && !same(two(x, zero), two(zero, x)));
    }

    /// The doubles of 1E16 - 1 and 1E16 + 1 are 1E16: signs and exponents that
    /// come from their differences are not those of the doubles.
    #[test]
    fn powers_have_the_sign_and_the_exponent_of_the_numbers() {
        let less = r("9999999999999999.").minus(r("1.E16"));
        let more = r("1.E16").plus(r("1.")).minus(r("1.E16"));
        assert_eq!((less.value(), less.scale(), more.value(), more.scale()), (0.0, d("-1"), 0.0, d("1")));
        let odd = r("1.").power(r("65."));
        assert!(same(less.power(r("65.")), -odd) && !same(less.power(r("65.")), odd));
        assert!(same(less.power(r("66.")), r("1.").power(r("66."))));
        assert_eq!(less.power(r("65.")).value(), 0.0);
        // The exponent.
        let two = r("2.").power(more);
        assert_eq!((two.value(), two.scale(), two.base()), (1.0, d("2"), None));
        assert_eq!(r("-2.").power(r("3.").plus(less).plus(more)).scale(), d("-8"));
        // 2^53 + 1 is odd, and its double is not.
        let large = r("-1.").power(r("9007199254740993."));
        assert!(large.value() == 1.0 && (large.estimate().0 + 1.0).abs() <= large.estimate().1);
        // What underflows keeps its sign.
        let (up, down) = (r("1.E-200").power(r("65.")), r("-1.E-200").power(r("65.")));
        assert!(!same(up, down) && same(up, -down) && down.estimate().1 > 0.0);
        // An exponent only known by its double may be odd, even or no whole number.
        let three = r("27.").power(r("1.").over(r("3.")));
        assert_eq!(r("-2.").power(three).value(), -8.0);
        assert!(r("-2.").power(three).estimate().1.is_infinite());
        assert!(!same(r("-2.").power(three), r("2.").power(three)));
        assert!(r("2.").power(three).estimate().1 < 1e-13);
        assert_eq!(r("-2.").power(r("9.").power(r("0.5"))).scale(), d("-8"));
        // No real power, though the double of the exponent is whole.
        assert!(r("-1.").power(r("9007199254740993.5")).estimate().1.is_infinite());
        // The sign of the base is lost: both are in the interval.
        let unsure = r("1.0000000000000002").power(r("0.5")).minus(r("1.").power(r("0.5")));
        for (n, truth) in [("3.", 1e-48), ("4.", 1e-64)] {
            let (value, error) = unsure.power(r(n)).estimate();
            assert!((value - truth).abs() <= error && (value + 1e-48).abs() <= error.max(1e-48), "{n}");
        }
        assert!(unsure.power(r("-3.")).estimate().1.is_infinite());
    }

    /// A computed zero without error is the number zero, whatever power it is given.
    #[test]
    fn powers_of_computed_zeros_are_exact() {
        let sin = |x: Real| {
            let f = |x: f64| if x == 180.0 { 0.0 } else { x.to_radians().sin() };
            x.map("SIN", f, |low, high| [f(low), f(high)])
        };
        let (two, half) = (r("16.").power(r("0.25")), r("0.0625").power(r("0.25")));
        assert!(two.base().is_some() && half.base().is_some());
        for zero in [r("0."), r("-0."), sin(r("180.")), sin(r("0.")), 0.0.into()] {
            assert_eq!((zero.scale(), zero.base()), (Decimal::ZERO, None));
            for positive in [two, half, r("4.").power(r("0.5")), r("0.5"), r("2."), r("65."), r("1.E-5")] {
                let power = zero.power(positive);
                assert_eq!((power.value(), power.estimate()), (0.0, (0.0, 0.0)), "{zero:?} {positive:?}");
            }
            assert_eq!(zero.power(zero).scale(), Decimal::ONE);
            assert_eq!(two.power(zero).scale(), Decimal::ONE);
            assert_eq!(r("-2.").power(zero).scale(), Decimal::ONE);
            for negative in [-two, -half, r("-2."), r("-0.5")] {
                assert!(zero.power(negative).estimate().1.is_infinite(), "{zero:?} {negative:?}");
            }
            // An exponent of unknown sign.
            assert!(zero.power(two.minus(r("2."))).estimate().1.is_infinite());
            assert_eq!(zero.times(two).estimate(), (0.0, 0.0));
        }
        // A zero with an error may be negative, and the exponent not whole.
        let unsure = r("1.0000000000000002").power(half).minus(r("1.").power(half));
        assert!(unsure.power(two).estimate().1.is_infinite());
        let old =
            Real::from_parts(0.0, Decimal::ONE, Some(Base { value: 0.0, error: 0.0, source: Source(7) }));
        assert_eq!(old, r("0."));
    }

    /// No power of a number other than zero is zero, however its double is rounded.
    #[test]
    fn underflows_are_not_zeros() {
        for (x, n) in [
            ("2.", "-1074."),
            ("2.", "-1075."),
            ("2.", "-1076."),
            ("2.", "-5000."),
            ("-2.", "-1075."),
            ("4.", "-537.5"),
            ("0.5", "1075."),
            ("0.5", "1076."),
            ("32.", "-215."),
        ] {
            let power = r(x).power(r(n));
            let (value, error) = power.estimate();
            assert!(value.abs() <= f64::from_bits(1) && error >= f64::from_bits(1), "{x} {n}: {power:?}");
            assert!(power.times(r("1.E300")).estimate().1 > 0.0, "{x} {n}");
            assert!(power.minus(r("0.")).estimate().1 > 0.0, "{x} {n}");
        }
        let exp = |x: &str| r(x).map("EXP", f64::exp, |low, high| [low, high].map(f64::exp));
        for x in ["-745.", "-745.1332191019412", "-746.", "-1000."] {
            assert!(exp(x).estimate().1 > 0.0, "{x}");
        }
    }

    /// Products of small errors that underflow are not exact zeros.
    #[test]
    fn errors_do_not_underflow() {
        let unsure = r("1.0000000000000002").power(r("0.5")).minus(r("1.").power(r("0.5")));
        let tiny = unsure.times(r("1.E-300")).times(r("1.E-7"));
        assert!(tiny.estimate().1 > 0.0, "{tiny:?}");
        // 1e-300 (1 + 1e-10) as a divisor.
        let near = Real::computed(1e-300, false, 1e-300, 1e-310, Source::unknown());
        assert!(r("1.E-324").over(near).estimate().1 >= 1e-34);
    }

    #[test]
    fn errors_bound_what_operations_lose() {
        // Zeros of doubles that are not: what is left is under the error.
        let root = |x: &str| r(x).power(r("0.5"));
        let near = |v: Real, truth: f64| {
            let (value, error) = v.estimate();
            assert!((value - truth).abs() <= error, "{v:?} for {truth:e}");
        };
        let small = root("1.0000000000000002").minus(root("1."));
        near(small, 1e-16);
        near(small.power(r("0.5")), 1e-8);
        near(small.map("SQRT", f64::sqrt, |low, high| [low.max(0.0), high].map(f64::sqrt)), 1e-8);
        near(small.times(root("1.E32")), 1.0);
        near(small.over(r("1.E-16")), 1.0);
        assert!(root("4.").over(small).estimate().1.is_infinite());
        near(root("1.E32").plus(r("4.")).minus(r("1.E16")), 4.0);
        near(r("1.E-200").power(r("2.5")), 0.0);
        assert!(r("1.E-200").power(r("2.5")).estimate().1 > 0.0);
        assert!(r("-1000.").map("EXP", f64::exp, |low, high| [low, high].map(f64::exp)).estimate().1 > 0.0);
        near(r("0.1").plus(r("0.2")).minus(r("0.3")).power(r("0.5")), 0.0);
        for zero in [
            r("0.").power(r("0.5")),
            r("1.").map("LOG", f64::ln, |low, high| [low, high].map(f64::ln)),
            0.0.into(),
        ] {
            assert_eq!(zero.estimate(), (0.0, 0.0));
        }
        near(root("1.").either(small.plus(root("1."))), 1.0);
    }

    /// Against integers, with terms far too different for 38 digits as well.
    #[test]
    fn sums_are_exact_and_rounded_once() {
        let mut seed = 1u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            seed >> 20
        };
        for _ in 0..5_000 {
            let unit = (next() % 500) as i32 - 300;
            let mut exact = 0i128;
            let mut terms = Vec::new();
            for _ in 0..next() % 6 + 1 {
                let v = i128::from(next() % 1_000_000) * 10i128.pow((next() % 25) as u32);
                let less = v / 1_000_000 * 999_999;
                exact += v - less;
                terms.extend([Decimal::new(v, unit).unwrap(), Decimal::new(-less, unit).unwrap()]);
            }
            let expected = Decimal::new(exact, unit).unwrap().value();
            assert_eq!(Decimal::sum(&terms).0, expected, "{terms:?}");
            // Too large for the short way, and gone in the end.
            let far = Decimal::new(7, unit + 60).unwrap();
            terms.insert(0, far);
            terms.push(-far);
            let at = next() as usize % terms.len();
            terms.rotate_left(at);
            assert_eq!(Decimal::sum(&terms).0, expected, "{terms:?}");
        }
        assert_eq!(Decimal::sum(&[d("1E300"), d("-4"), d("-1E300")]).0, -4.0);
        assert_eq!(Decimal::sum(&[d("1E300"), d("4"), d("-4"), d("-1E300")]), (0.0, 0.0));
        assert_eq!(Decimal::sum(&[]), (0.0, 0.0));
        assert_eq!(Decimal::sum_and_rest(&[d("9999999999999997.")]), (9999999999999996.0, 1.0));
        assert_eq!(Decimal::sum_and_rest(&[d("-1E300"), d("3E-300")]).0, -1e300);
        assert_eq!(Decimal::sum_and_rest(&[d("1E400")]), (f64::INFINITY, 0.0));
        let (tenth, rest) = Decimal::sum_and_rest(&[d("0.1")]);
        assert_eq!((tenth, rest), (0.1, -5.551115123125783e-18));
        for value in [1.0, -0.1, 1e300, 5e-324, 1.5e-310, 123456789.125] {
            let parts = Decimal::parts_of(value);
            assert_eq!(Decimal::sum(&parts).0, value);
        }
    }
}
