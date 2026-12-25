//! Exact answers on matrices given in `f64`.
//!
//! Every finite `f64` is `m 2^e`, so sums of them are exact in fixed point, and
//! each has an exact residue modulo an odd prime. A value that is not zero may
//! have a zero residue: residues alone never prove that something is zero.

use std::collections::BTreeMap;

type Triplet = (usize, usize, f64);

/// Largest prime in use. The next ones are just below, all above `2^60`.
const LARGEST_PRIME: u64 = (1 << 61) - 1;

/// Products of residues that the proof of a degree may take.
const MAX_PRODUCTS: usize = 300_000_000;

/// Integers modulo an odd prime under `2^62`.
#[derive(Clone, Copy)]
struct Field(u64);

impl Field {
    fn add(self, a: u64, b: u64) -> u64 {
        (a + b) % self.0
    }

    fn multiply(self, a: u64, b: u64) -> u64 {
        (u128::from(a) * u128::from(b) % u128::from(self.0)) as u64
    }

    fn power(self, mut base: u64, mut exponent: u64) -> u64 {
        let mut out = 1;
        while exponent > 0 {
            if exponent & 1 == 1 {
                out = self.multiply(out, base);
            }
            base = self.multiply(base, base);
            exponent >>= 1;
        }
        out
    }

    fn inverse(self, a: u64) -> u64 {
        self.power(a, self.0 - 2)
    }

    fn residue(self, v: f64) -> u64 {
        let (mantissa, shift) = parts(v);
        // The inverse of 2 is (p + 1) / 2.
        let two = if shift < 1074 { self.0.div_ceil(2) } else { 2 };
        let size = self.multiply(mantissa % self.0, self.power(two, shift.abs_diff(1074) as u64));
        if v < 0.0 { (self.0 - size) % self.0 } else { size }
    }
}

/// `m` and `e` of `|v| = m 2^(e - 1074)`.
fn parts(v: f64) -> (u64, usize) {
    let bits = v.to_bits();
    let (biased, fraction) = ((bits >> 52 & 0x7ff) as usize, bits & ((1 << 52) - 1));
    if biased == 0 { (fraction, 0) } else { (fraction | 1 << 52, biased - 1) }
}

/// Whether `n`, above 37, is prime: Miller and Rabin's test, which these bases
/// make exact under `2^64`.
fn is_prime(n: u64) -> bool {
    let (field, twos) = (Field(n), (n - 1).trailing_zeros());
    [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37].iter().all(|&base| {
        let mut x = field.power(base, (n - 1) >> twos);
        x == 1
            || (0..twos).any(|_| {
                let found = x == n - 1;
                x = field.multiply(x, x);
                found
            })
    })
}

/// Sum of finite values, up to the rounding of the result only: it is zero when
/// the exact sum is, and in no other case.
pub fn exact_sum(values: impl Iterator<Item = f64>) -> f64 {
    // Digits of 32 bits from 2^-1074 on, with a margin for the carries.
    let mut digits = [0i64; 70];
    for v in values {
        let (mantissa, shift) = parts(v);
        let wide = u128::from(mantissa) << (shift % 32);
        for (k, digit) in digits[shift / 32..][..3].iter_mut().enumerate() {
            let part = (wide >> (32 * k)) as u32;
            *digit += if v < 0.0 { -i64::from(part) } else { i64::from(part) };
        }
    }
    let carry = |digits: &mut [i64; 70]| {
        let mut over = 0;
        for digit in digits.iter_mut() {
            let all = *digit + over;
            (*digit, over) = (all & 0xffff_ffff, all >> 32);
        }
        over < 0
    };
    let negative = carry(&mut digits);
    if negative {
        // The digits are those of the complement.
        digits.iter_mut().for_each(|d| *d = -*d);
        carry(&mut digits);
    }
    let size = digits.iter().enumerate().rev().filter(|d| *d.1 != 0).fold(0.0, |sum, (k, &d)| {
        // The power itself is exact from 2^-1022 on only.
        let k = 32 * k as i32;
        sum + d as f64 * if k < 64 { f64::from_bits(1) * 2f64.powi(k) } else { 2f64.powi(k - 1074) }
    });
    if negative { -size } else { size }
}

/// Whether two terms add up.
pub fn same_place(a: &Triplet, b: &Triplet) -> bool {
    (a.0, a.1) == (b.0, b.1)
}

/// The terms, sorted, those at the same place replaced by their exact sum: its
/// rounded value, then what this value leaves, and so on. Nothing remains of a
/// sum that is zero. So neither the order of the terms nor the digits that they
/// cancel matter any more, and adding what remains in `f64` gives the rounded sum.
pub fn exact_terms(mut triplets: Vec<Triplet>) -> Vec<Triplet> {
    triplets.retain(|t| t.2 != 0.0);
    triplets.sort_by_key(|t| (t.0, t.1));
    let mut out = Vec::with_capacity(triplets.len());
    for group in triplets.chunk_by(same_place) {
        let (i, j, _) = group[0];
        let first = out.len();
        loop {
            let found = out[first..].iter().map(|t: &Triplet| -t.2);
            let rest = exact_sum(group.iter().map(|t| t.2).chain(found));
            if rest == 0.0 {
                break;
            }
            out.push((i, j, rest));
            // One term is exact, and a sum beyond the largest `f64` has no other.
            if group.len() == 1 || !rest.is_finite() {
                break;
            }
        }
    }
    out
}

/// Row of a matrix whose terms are polynomials of degree two at most.
type Row = BTreeMap<usize, [u64; 3]>;

/// Degree of a row, and the last column that has it. `None` for a zero row.
fn lead(row: &Row) -> Option<(usize, usize)> {
    row.iter().filter_map(|(&j, p)| p.iter().rposition(|v| *v != 0).map(|d| (d, j))).max()
}

/// Number of finite `l`, with their multiplicity, for which
/// `parts[0] + l parts[1] + l^2 parts[2]` is singular: the degree of its
/// determinant. The error says why it is not known, or that all `l` do.
///
/// The degree modulo a prime is the exact one, unless the prime divides the first
/// coefficients: it is never above. So it is exact as soon as it reaches an upper
/// bound, or once the primes that agree have a product that no coefficient
/// reaches: one that they all divide is zero.
pub fn finite_solutions(n: usize, parts: [&[Triplet]; 3]) -> Result<usize, &'static str> {
    let (bound, size) = (degree_bound(n, parts), coefficient_bits(n, parts));
    let (mut found, mut proven, mut products) = (None, 0, 0);
    for prime in (0..).map(|k| LARGEST_PRIME - 2 * k).filter(|p| is_prime(*p)) {
        let (degree, cost) = degree_modulo(Field(prime), n, parts);
        found = found.max(degree);
        proven += 60;
        products += cost;
        if found == Some(bound) || proven > size {
            break;
        }
        // The primes that remain cost about the same.
        if products / (proven / 60) * (size / 60 + 1) > MAX_PRODUCTS {
            return Err("nombre de taux de croissance non prouve");
        }
    }
    found.ok_or("matrices singulieres pour tout taux de croissance")
}

/// Upper bound of the degree of the determinant: the sum of any `y` such that the
/// degree of each term `(i, j)` is at most `(y[i] + y[j]) / 2`.
fn degree_bound(n: usize, parts: [&[Triplet]; 3]) -> usize {
    let mut terms = vec![BTreeMap::<usize, i64>::new(); n];
    for (degree, part) in (0..).zip(parts) {
        for &(i, j, _) in part {
            terms[i].insert(j, degree);
            terms[j].insert(i, degree);
        }
    }
    let mut y: Vec<i64> = terms.iter().map(|row| row.values().copied().max().unwrap_or(0)).collect();
    // The multipliers go under zero, as far as what they hold allows.
    for (i, row) in terms.iter().enumerate() {
        let least = row.iter().map(|(&j, &degree)| if i == j { degree } else { 2 * degree - y[j] });
        y[i] = least.max().unwrap_or(0);
    }
    y.iter().sum::<i64>().max(0) as usize
}

/// Bits of the coefficients of the determinant, once each row is multiplied by
/// the power of two that makes it an integer one: the product of the sums of
/// the sizes of each row is above them.
fn coefficient_bits(n: usize, parts: [&[Triplet]; 3]) -> usize {
    // Position of the first and of the last bit, and number of terms.
    let mut rows = vec![(0, usize::MAX, 0usize); n];
    for &(i, _, v) in parts.into_iter().flatten().filter(|t| t.2 != 0.0) {
        let (mantissa, shift) = self::parts(v);
        let (high, low, count) = &mut rows[i];
        *high = (*high).max(shift + 64 - mantissa.leading_zeros() as usize);
        *low = (*low).min(shift + mantissa.trailing_zeros() as usize);
        *count += 1;
    }
    let bits = |&(high, low, count): &(usize, usize, usize)| {
        high.saturating_sub(low) + count.next_power_of_two().trailing_zeros() as usize
    };
    rows.iter().map(bits).sum()
}

/// Degree of the determinant modulo a prime, `None` when it is zero, and number
/// of products that it took.
///
/// Two rows of same leading column are combined until there are none (weak Popov
/// form, Mulders and Storjohann 2003). The degree is then the sum of theirs.
fn degree_modulo(field: Field, n: usize, parts: [&[Triplet]; 3]) -> (Option<usize>, usize) {
    let mut rows = vec![Row::new(); n];
    let mut products = 0;
    for (degree, part) in parts.into_iter().enumerate() {
        products += part.len();
        for &(i, j, v) in part {
            let term = &mut rows[i].entry(j).or_default()[degree];
            *term = field.add(*term, field.residue(v));
        }
    }
    let mut owner: BTreeMap<usize, (usize, Row)> = BTreeMap::new();
    for mut row in rows {
        loop {
            row.retain(|_, p| *p != [0; 3]);
            let Some((degree, column)) = lead(&row) else { return (None, products) };
            let Some((other_degree, other)) = owner.get_mut(&column) else {
                owner.insert(column, (degree, row));
                break;
            };
            if (degree, row.len()) < (*other_degree, other.len()) {
                std::mem::swap(&mut row, other);
                *other_degree = degree;
                continue;
            }
            let shift = degree - *other_degree;
            let inverse = field.inverse(other[&column][*other_degree]);
            let quotient = field.multiply(row[&column][degree], inverse);
            products += 3 * other.len();
            for (&j, p) in other.iter() {
                let target = row.entry(j).or_default();
                for (d, &v) in p.iter().enumerate().filter(|t| *t.1 != 0) {
                    let less = field.0 - field.multiply(quotient, v);
                    target[d + shift] = field.add(target[d + shift], less);
                }
            }
        }
    }
    (Some(owner.values().map(|(degree, _)| degree).sum()), products)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn residues_follow_exact_sums() {
        let field = Field(LARGEST_PRIME - 30);
        let residue = |v| field.residue(v);
        for (a, b) in [(0.1, 0.2), (-3.0, 1e-300), (1e300, 7.0), (5e-324, -1.0)] {
            assert_eq!(field.add(residue(a), residue(-a)), 0);
            assert_ne!(field.add(residue(a), residue(b)), 0);
            assert_eq!(residue(2.0 * a), field.add(residue(a), residue(a)));
        }
        assert_eq!(field.multiply(residue(3.0), field.inverse(residue(3.0))), 1);
        assert_eq!(residue(0.75), field.multiply(3, field.inverse(4)));
    }

    /// Whatever the order of the terms, and what they cancel on the way.
    #[test]
    fn terms_become_their_exact_sum() {
        let big = 2f64.powi(56);
        let mut terms = [big, 9.0, -big, -8.0, -2f64.powi(-61)];
        for turn in 0..terms.len() {
            for swap in 1..terms.len() {
                terms.swap(0, swap);
                let all = terms.iter().flat_map(|&v| [(0, 0, v), (1, 0, v), (1, 0, -v)]).collect();
                assert_eq!(exact_terms(all), [(0, 0, 1.0), (0, 0, -2f64.powi(-61))], "{turn} {terms:?}");
            }
        }
        // The rounded sum is zero, the exact one is not.
        assert_eq!(exact_terms([1.0, 1e-30, -1.0].map(|v| (0, 0, v)).to_vec()), [(0, 0, 1e-30)]);
        assert_eq!(exact_terms([f64::MAX, f64::MAX].map(|v| (0, 0, v)).to_vec()), [(0, 0, f64::INFINITY)]);
    }

    #[test]
    fn finite_solutions_are_counted_whatever_their_size() {
        let pair = |a: f64, b: f64, c: f64| vec![(0, 0, a), (0, 1, b), (1, 0, b), (1, 1, c)];
        let stiffness = pair(-400.0, 0.0, -100.0);
        let count = |c: &[Triplet], m: &[Triplet]| finite_solutions(2, [&stiffness, c, m]).ok();
        let damper = pair(2.0, -2.0, 2.0);
        // The displacement that does not stretch the damper moves by itself only
        // with some damping or mass of its own, however small.
        assert_eq!(count(&damper, &[]), Some(1));
        assert_eq!(count(&[damper.clone(), vec![(0, 0, 1e-40)]].concat(), &[]), Some(2));
        assert_eq!(count(&damper, &[(1, 1, 1e-40)]), Some(3));
        assert_eq!(count(&[], &pair(1.0, 0.0, 1.0)), Some(4));
        assert_eq!(count(&[], &[]), Some(0));
        assert_eq!(finite_solutions(2, [&damper, &damper, &[]]).ok(), None);
        // A condition removes the displacement that it holds.
        let held = [pair(-400.0, 0.0, 0.0), vec![(1, 0, 1.0), (0, 1, 1.0)]].concat();
        assert_eq!(finite_solutions(2, [&held, &[], &[(0, 0, 1.0)]]).ok(), Some(0));
    }

    /// The determinants of these masses are multiples of `2^61 - 1`.
    #[test]
    fn finite_solutions_are_counted_whatever_they_divide() {
        let unit = [(0, 0, 1.0), (1, 1, 1.0)];
        let two = |k: &[Triplet], c: &[Triplet], m: &[Triplet]| finite_solutions(2, [k, c, m]).ok();
        let (a, b) = (2f64.powi(30), 2f64.powi(31));
        for (scale, side) in [(1.0, 1.0), (1.0, -1.0), (2f64.powi(-30), 1.0), (2f64.powi(500), 1.0)] {
            let mass = [(0, 0, a), (1, 1, b), (0, 1, side), (1, 0, side)].map(|(i, j, v)| (i, j, scale * v));
            assert_eq!(two(&unit, &[], &mass), Some(4));
            assert_eq!(two(&unit, &mass, &[]), Some(2));
            // Nor is a stiffness taken for a singular one.
            assert_eq!(two(&mass, &[], &[]), Some(0));
        }
        let prime = [(0, 0, 1.0 - 2f64.powi(-31)), (0, 0, 2f64.powi(-31) - 2f64.powi(-61))];
        assert_eq!(exact_terms(prime.to_vec()), [(0, 0, 1.0), (0, 0, -2f64.powi(-61))]);
        assert_eq!(finite_solutions(1, [&unit[..1], &[], &prime]).ok(), Some(2));
    }

    #[test]
    fn sums_are_zero_only_when_exact() {
        let sum = |v: &[f64]| exact_sum(v.iter().copied());
        assert_eq!(sum(&[1.0, 1e-20, 1e-40, -1.0, -1e-20]), 1e-40);
        assert_eq!(sum(&[1e300, -5e-324, -1e300]), -5e-324);
        assert_eq!(sum(&[1e300, 0.1, -1e300, -0.1]), 0.0);
        assert_eq!(sum(&[f64::MAX, -f64::MAX, f64::MIN_POSITIVE]), f64::MIN_POSITIVE);
        for v in [0.1, -3.0, f64::MAX, f64::MIN, 5e-324, -1e-310] {
            assert_eq!(sum(&[v]), v);
        }
    }

    #[test]
    fn primes_are_told_from_other_numbers() {
        assert!([LARGEST_PRIME, 1_000_000_007].into_iter().all(is_prime));
        // The square of a prime, and a strong pseudoprime to the bases up to 23.
        assert!(![1_000_000_007 * 1_000_000_007, 3_825_123_056_546_413_051].into_iter().any(is_prime));
    }

    /// Only the bound on the coefficients proves that a term of the determinant
    /// is zero, for a chain of dampers. A larger one would take too long.
    #[test]
    fn a_degree_is_proven_or_left_unknown() {
        let count = |n: usize| {
            let stiffness: Vec<Triplet> = (0..n).map(|i| (i, i, 1.0 + i as f64)).collect();
            let link = |i: usize| [(i, i, 0.1), (i, i + 1, -0.1), (i + 1, i, -0.1), (i + 1, i + 1, 0.1)];
            finite_solutions(n, [&stiffness, &(0..n - 1).flat_map(link).collect::<Vec<_>>(), &[]])
        };
        assert_eq!(count(60), Ok(59));
        assert!(count(4000).is_err());
    }
}
