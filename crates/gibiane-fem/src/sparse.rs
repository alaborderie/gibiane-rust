//! Sparse symmetric storage and fill-reducing elimination order.

use crate::wide::Wide;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};
use std::ops::{Add, Neg};

/// Compressed rows, columns sorted, duplicates summed whatever their order.
pub struct Csr {
    start: Vec<usize>,
    col: Vec<usize>,
    val: Vec<f64>,
}

impl Csr {
    pub fn from_triplets(n: usize, triplets: &[(usize, usize, f64)]) -> Self {
        let mut count = vec![0; n + 1];
        for t in triplets {
            count[t.0 + 1] += 1;
        }
        for i in 0..n {
            count[i + 1] += count[i];
        }
        let mut next = count.clone();
        let mut entries = vec![(0, 0.0); triplets.len()];
        for &(i, j, v) in triplets {
            entries[next[i]] = (j, v);
            next[i] += 1;
        }
        let mut out = Self { start: vec![0], col: Vec::new(), val: Vec::new() };
        let mut parts = Vec::new();
        for i in 0..n {
            let row = &mut entries[count[i]..count[i + 1]];
            row.sort_by_key(|e| e.0);
            for terms in row.chunk_by(|a, b| a.0 == b.0) {
                out.col.push(terms[0].0);
                out.val.push(rounded_sum(terms, &mut parts));
            }
            out.start.push(out.col.len());
        }
        out
    }

    pub fn len(&self) -> usize {
        self.start.len() - 1
    }

    pub fn row(&self, i: usize) -> impl Iterator<Item = (usize, f64)> + Clone + '_ {
        let r = self.start[i]..self.start[i + 1];
        self.col[r.clone()].iter().copied().zip(self.val[r].iter().copied())
    }

    pub fn multiply(&self, x: &[f64]) -> Vec<f64> {
        (0..self.len()).map(|i| self.row(i).map(|(j, v)| v * x[j]).sum()).collect()
    }

    /// `b - A x`, whose digits are right however much it cancels, so that refinement
    /// keeps improving ill-conditioned solutions.
    pub fn residual(&self, b: &[f64], x: &[f64]) -> Vec<f64> {
        (0..self.len()).map(|i| accumulate(b[i], self.row(i).map(|(j, v)| (-v, x[j])))).collect()
    }

    /// Unknown `at` that equation `i` of `A x = b` gives from the other ones.
    pub fn solve_row(&self, i: usize, at: usize, b: &[f64], x: &[f64]) -> f64 {
        let others = self.row(i).filter(|t| t.0 != at).map(|(j, v)| (-v, x[j]));
        let own = self.row(i).find(|t| t.0 == at).map_or(0.0, |t| t.1);
        accumulate(b[i], others) / own
    }

    /// `A x` at row `i`, accumulated likewise, whatever the sizes of its terms.
    pub fn row_product(&self, i: usize, x: &[Wide]) -> Wide {
        let terms = || self.row(i).map(|(j, v)| (Wide::from(v), x[j])).filter(|t| t.0 * t.1 != Wide::ZERO);
        let Some(unit) = terms().map(|(v, x)| v.exponent + x.exponent).max() else { return Wide::ZERO };
        let near_one =
            terms().map(|(v, x)| (v.shift(x.exponent - unit).value(), x.shift(-x.exponent).value()));
        Wide::new(accumulate(0.0, near_one), unit)
    }

    /// `d A d` for the powers of two `d = 2^power`, exact but for what vanishes.
    pub fn scaled(&self, power: &[i32]) -> Self {
        let scaled = |i: usize| self.row(i).map(move |(j, v)| Wide::new(v, power[i] + power[j]).value());
        Self {
            start: self.start.clone(),
            col: self.col.clone(),
            val: (0..self.len()).flat_map(scaled).collect(),
        }
    }

    /// Diagonal `d` that brings the largest entry of each row of `d A d` near 1.
    pub fn equilibration(&self) -> Vec<f64> {
        self.equilibration_from(vec![1.0; self.len()])
    }

    /// The same, from a first guess `d`. Where several scalings suit, as between two
    /// unknowns that are only coupled with each other, the guess settles which.
    pub fn equilibration_from(&self, mut d: Vec<f64>) -> Vec<f64> {
        for _ in 0..8 {
            let norms: Vec<f64> = (0..self.len())
                .map(|i| self.row(i).map(|(j, v)| (d[i] * v * d[j]).abs()).fold(0.0, f64::max))
                .collect();
            for (di, norm) in d.iter_mut().zip(norms) {
                if norm > 0.0 {
                    *di /= norm.sqrt();
                }
            }
        }
        d
    }
}

/// Sum of the values of `terms`, rounded once: a small term survives between two
/// large ones that cancel, in any order. `parts` is working space.
fn rounded_sum(terms: &[(usize, f64)], parts: &mut Vec<f64>) -> f64 {
    let values = terms.iter().map(|t| t.1);
    if terms.len() <= 2 {
        return values.sum();
    }
    let sum = expansion_sum(values.clone(), parts);
    // A partial sum overflowed, perhaps not the total.
    if sum.is_finite() { sum } else { fixed_point_sum(values) }
}

/// Exact sum on an integer that spans every `f64`, in units of the smallest one,
/// then rounded to nearest, ties to even. Infinite only if the total overflows.
fn fixed_point_sum(values: impl Iterator<Item = f64> + Clone) -> f64 {
    if values.clone().any(|v| !v.is_finite()) {
        return values.filter(|v| !v.is_finite()).sum();
    }
    // Digits in base 2^32, lowest first. Each term adds less than 2^32 to a
    // digit, so 2^31 terms fit before the carries.
    let mut digits = [0_i64; 68];
    for v in values {
        let exponent = (v.to_bits() >> 52 & 0x7ff) as usize;
        let fraction = v.to_bits() & ((1 << 52) - 1);
        let (mantissa, shift) =
            if exponent == 0 { (fraction, 0) } else { (fraction | 1 << 52, exponent - 1) };
        let shifted = u128::from(mantissa) << (shift % 32);
        for (k, digit) in digits[shift / 32..][..3].iter_mut().enumerate() {
            let part = (shifted >> (32 * k)) as u32;
            *digit += if v < 0.0 { -i64::from(part) } else { i64::from(part) };
        }
    }
    let negative = carry(&mut digits) < 0;
    if negative {
        digits.iter_mut().for_each(|d| *d = -*d);
        carry(&mut digits);
    }
    let Some(top) = digits.iter().rposition(|&d| d != 0) else { return 0.0 };
    let length = 32 * top + (64 - digits[top].leading_zeros() as usize);
    // The 53 leading bits, or fewer for a subnormal number, and what they leave.
    let low = length.saturating_sub(53);
    let window = (0..3).filter_map(|k| digits.get(low / 32 + k).map(|&d| (d as u128) << (32 * k)));
    let mut mantissa = (window.sum::<u128>() >> (low % 32)) as u64 & ((1 << 53) - 1);
    if low > 0 {
        let (at, bit) = ((low - 1) / 32, (low - 1) % 32);
        let half = digits[at] >> bit & 1 == 1;
        let below = digits[at] & ((1 << bit) - 1) != 0 || digits[..at].iter().any(|&d| d != 0);
        mantissa += u64::from(half && (below || mantissa & 1 == 1));
    }
    // A mantissa of 2^52 or more carries into the exponent, as it should.
    let size = f64::from_bits((((low as u64) << 52) + mantissa).min(f64::INFINITY.to_bits()));
    if negative { -size } else { size }
}

/// Brings the digits into `0..2^32`. Returns the last carry, negative for a
/// negative number.
fn carry(digits: &mut [i64]) -> i64 {
    digits.iter_mut().fold(0, |carry, digit| {
        let sum = *digit + carry;
        *digit = sum & 0xffff_ffff;
        sum >> 32
    })
}

/// Numbers whose sums are rounded to nearest.
trait Rounded: Copy + PartialOrd + From<f64> + Add<Output = Self> + Neg<Output = Self> {}
impl Rounded for f64 {}
impl Rounded for Wide {}

/// Exact sum kept in `parts`, numbers of increasing size that do not overlap,
/// then rounded to nearest (Shewchuk 1997).
fn expansion_sum<T: Rounded>(values: impl Iterator<Item = T>, parts: &mut Vec<T>) -> T {
    let zero = T::from(0.0);
    parts.clear();
    for mut sum in values {
        let mut kept = 0;
        for k in 0..parts.len() {
            let (next, error) = exact_sum(sum, parts[k]);
            if error != zero {
                parts[kept] = error;
                kept += 1;
            }
            sum = next;
        }
        parts.truncate(kept);
        parts.push(sum);
    }
    let (mut sum, mut error) = (zero, zero);
    while error == zero
        && let Some(part) = parts.pop()
    {
        (sum, error) = exact_sum(sum, part);
    }
    // Halfway between two numbers, the parts below decide.
    if parts.last().is_some_and(|&below| (below > zero) == (error > zero)) {
        let twice = error + error;
        let next = sum + twice;
        if next + -sum == twice {
            sum = next;
        }
    }
    sum
}

/// Sum of products rounded once, whatever the sizes of the factors.
pub fn sum_of_products(terms: impl IntoIterator<Item = (Wide, Wide)>) -> Wide {
    expansion_sum(terms.into_iter().flat_map(|(a, b)| a.exact_product(b)), &mut Vec::new())
}

/// The same as a number, rounded once even if it is subnormal. Infinite if it is
/// too large.
pub fn number_from_products(terms: &[(Wide, Wide)]) -> f64 {
    let sum = sum_of_products(terms.iter().copied());
    if sum.exponent >= f64::MIN_EXP - 1 {
        return sum.value();
    }
    // Next to the smallest normal number, the last digit of a `Wide` is that of
    // the subnormal numbers.
    let least = Wide::from(if sum < Wide::ZERO { -f64::MIN_POSITIVE } else { f64::MIN_POSITIVE });
    let shifted = sum_of_products(terms.iter().copied().chain([(least, 1.0.into())]));
    (shifted + -least).value()
}

/// What is left of terms whose sizes add up to 1, below which twice the working
/// precision may not give its digits.
const CANCELLED: f64 = 1.0 / (1_u64 << 60) as f64;

/// `start` and the products of `terms`. Twice the working precision is enough,
/// unless the terms cancel almost entirely: the sum is then exact.
fn accumulate(start: f64, terms: impl Iterator<Item = (f64, f64)> + Clone) -> f64 {
    let (mut sum, mut lost, mut size) = (start, 0.0, start.abs());
    for (a, b) in terms.clone() {
        let (product, error) = exact_product(a, b);
        size += product.abs();
        let next = sum + product;
        let kept = next - sum;
        lost += (sum - (next - kept)) + (product - kept) + error;
        sum = next;
    }
    let total = sum + lost;
    if !total.is_finite() || total.abs() >= CANCELLED * size {
        return total;
    }
    sum_of_products(terms.chain([(start, 1.0)]).map(|(a, b)| (a.into(), b.into()))).value()
}

/// Rounded sum and its rounding error (Knuth).
fn exact_sum<T: Rounded>(a: T, b: T) -> (T, T) {
    let sum = a + b;
    let t = sum + -a;
    (sum, (a + -(sum + -t)) + (b + -t))
}

/// Rounded product and its rounding error.
fn exact_product(a: f64, b: f64) -> (f64, f64) {
    let product = a * b;
    (product, a.mul_add(b, -product))
}

/// Number of the independent system of each unknown, and how many there are.
pub fn independent_systems(a: &Csr) -> (Vec<usize>, usize) {
    let mut system = vec![usize::MAX; a.len()];
    let mut count = 0;
    let mut pending = Vec::new();
    for first in 0..a.len() {
        if system[first] != usize::MAX {
            continue;
        }
        pending.push(first);
        system[first] = count;
        while let Some(i) = pending.pop() {
            for (j, _) in a.row(i).filter(|t| t.1 != 0.0) {
                if system[j] == usize::MAX {
                    system[j] = count;
                    pending.push(j);
                }
            }
        }
        count += 1;
    }
    (system, count)
}

/// Unknowns eliminated together and the ones their elimination couples.
pub struct Front {
    pub columns: Vec<usize>,
    pub rows: Vec<usize>,
    /// Front where the coupled unknowns are assembled next.
    pub parent: Option<usize>,
}

const NONE: usize = usize::MAX;

/// Quotient graph of the elimination. Variables with identical neighbours are
/// merged and counted by `weight`; an eliminated variable becomes an element
/// that lists the variables it couples.
struct Quotient {
    weight: Vec<usize>,
    members: Vec<Vec<usize>>,
    variables: Vec<Vec<usize>>,
    elements: Vec<Vec<usize>>,
    boundary: Vec<Vec<usize>>,
    boundary_weight: Vec<usize>,
    /// Element that absorbed each one.
    absorbed_by: Vec<usize>,
}

impl Quotient {
    /// Variables with the same closed neighbourhood start merged: typically all
    /// the unknowns of a node. The multiplier of a single unknown has no
    /// diagonal to eliminate it with, so it goes along with that unknown.
    fn new(a: &Csr) -> Self {
        let n = a.len();
        let partner: Vec<Option<usize>> = (0..n)
            .map(|i| {
                let mut near = a.row(i).filter(|&(j, v)| j != i || v != 0.0).map(|e| e.0);
                near.next().filter(|&j| j != i && near.next().is_none())
            })
            .collect();
        let follows = |i: usize| partner[i].filter(|&j| partner[j].is_none());
        let mut first: HashMap<Vec<usize>, usize> = HashMap::with_capacity(n);
        let mut owner = vec![0; n];
        let mut members = vec![Vec::new(); n];
        for i in (0..n).filter(|&i| follows(i).is_none()) {
            let mut key: Vec<usize> = a.row(i).map(|e| e.0).filter(|&j| follows(j).is_none()).collect();
            if let Err(at) = key.binary_search(&i) {
                key.insert(at, i);
            }
            owner[i] = *first.entry(key).or_insert(i);
            members[owner[i]].push(i);
        }
        for i in 0..n {
            if let Some(j) = follows(i) {
                owner[i] = owner[j];
                members[owner[j]].push(i);
            }
        }
        let mut variables = vec![Vec::new(); n];
        for i in (0..n).filter(|&i| owner[i] == i) {
            let mut near: Vec<usize> = a.row(i).map(|e| owner[e.0]).filter(|&j| j != i).collect();
            near.sort_unstable();
            near.dedup();
            variables[i] = near;
        }
        Self {
            weight: members.iter().map(Vec::len).collect(),
            members,
            variables,
            elements: vec![Vec::new(); n],
            boundary: vec![Vec::new(); n],
            boundary_weight: vec![0; n],
            absorbed_by: vec![NONE; n],
        }
    }

    /// Eliminates `p` and returns the variables it couples.
    fn eliminate(&mut self, p: usize, mark: &mut [usize]) -> Vec<usize> {
        let mut near = Vec::new();
        self.weight[p] = 0;
        let elements = std::mem::take(&mut self.elements[p]);
        let direct = std::mem::take(&mut self.variables[p]);
        let through = elements.iter().flat_map(|&e| &self.boundary[e]);
        for &i in direct.iter().chain(through) {
            if self.weight[i] > 0 && mark[i] != p {
                mark[i] = p;
                near.push(i);
            }
        }
        for e in elements {
            self.absorb(e, p);
        }
        near
    }

    fn absorb(&mut self, e: usize, into: usize) {
        self.absorbed_by[e] = into;
        self.boundary[e] = Vec::new();
    }

    fn merge(&mut self, from: usize, into: usize) {
        let members = std::mem::take(&mut self.members[from]);
        self.members[into].extend(members);
        self.weight[from] = 0;
        self.variables[from] = Vec::new();
        self.elements[from] = Vec::new();
    }
}

/// Approximate minimum degree elimination (Amestoy, Davis and Duff), returned
/// as fronts in which children come before their parent.
pub fn elimination_fronts(a: &Csr) -> Vec<Front> {
    let n = a.len();
    let mut q = Quotient::new(a);
    let mut degree: Vec<usize> = (0..n).map(|i| q.variables[i].iter().map(|&j| q.weight[j]).sum()).collect();
    let mut queue: BinaryHeap<_> =
        (0..n).filter(|&i| q.weight[i] > 0).map(|i| Reverse((degree[i], i))).collect();
    let mut mark = vec![NONE; n];
    // Weight of each element outside the current one, valid when stamped.
    let (mut outside, mut stamp) = (vec![0; n], vec![NONE; n]);
    let mut fronts: Vec<Front> = Vec::new();
    let mut pivots: Vec<usize> = Vec::new();
    let mut front_of = vec![NONE; n];
    while let Some(Reverse((d, p))) = queue.pop() {
        if q.weight[p] == 0 || d != degree[p] {
            continue;
        }
        let near = q.eliminate(p, &mut mark);
        for &i in &near {
            for &e in q.elements[i].iter().filter(|&&e| q.absorbed_by[e] == NONE) {
                if stamp[e] != p {
                    stamp[e] = p;
                    outside[e] = q.boundary_weight[e];
                }
                outside[e] -= q.weight[i];
            }
        }
        let mut alike: HashMap<(Vec<usize>, Vec<usize>), usize> = HashMap::new();
        for &i in &near {
            let mut elements = std::mem::take(&mut q.elements[i]);
            elements.retain(|&e| {
                if q.absorbed_by[e] == NONE && outside[e] == 0 {
                    q.absorb(e, p);
                }
                q.absorbed_by[e] == NONE
            });
            let mut variables = std::mem::take(&mut q.variables[i]);
            variables.retain(|&j| q.weight[j] > 0 && mark[j] != p);
            if elements.is_empty() && variables.is_empty() {
                // Nothing else depends on it: it can go with the pivot.
                q.merge(i, p);
                q.weight[p] = 0;
                continue;
            }
            degree[i] = elements.iter().map(|&e| outside[e]).sum::<usize>()
                + variables.iter().map(|&j| q.weight[j]).sum::<usize>();
            elements.push(p);
            elements.sort_unstable();
            variables.sort_unstable();
            match alike.get(&(variables.clone(), elements.clone())) {
                Some(&twin) => {
                    q.weight[twin] += q.weight[i];
                    q.merge(i, twin);
                }
                None => {
                    alike.insert((variables.clone(), elements.clone()), i);
                    q.variables[i] = variables;
                    q.elements[i] = elements;
                }
            }
        }
        let boundary: Vec<usize> = near.into_iter().filter(|&i| q.weight[i] > 0).collect();
        let total: usize = boundary.iter().map(|&i| q.weight[i]).sum();
        for &i in &boundary {
            degree[i] += total - q.weight[i];
            queue.push(Reverse((degree[i], i)));
        }
        front_of[p] = fronts.len();
        pivots.push(p);
        fronts.push(Front {
            columns: q.members[p].clone(),
            rows: boundary.iter().flat_map(|&i| q.members[i].iter().copied()).collect(),
            parent: None,
        });
        q.boundary[p] = boundary;
        q.boundary_weight[p] = total;
    }
    for (front, &p) in fronts.iter_mut().zip(&pivots) {
        let parent = q.absorbed_by[p];
        front.parent = (parent != NONE).then(|| front_of[parent]);
    }
    postorder(amalgamate(fronts))
}

/// Joins a front to its parent when that adds few explicit zeros.
fn amalgamate(mut fronts: Vec<Front>) -> Vec<Front> {
    let mut into: Vec<usize> = (0..fronts.len()).collect();
    for c in 0..fronts.len() {
        let Some(p) = fronts[c].parent else { continue };
        let (own, coupled) = (fronts[c].columns.len(), fronts[c].rows.len());
        let size = fronts[p].columns.len() + fronts[p].rows.len();
        let zeros = own * (size - coupled);
        if zeros * 8 <= own * (own + size) {
            let mut columns = std::mem::take(&mut fronts[c].columns);
            columns.append(&mut fronts[p].columns);
            fronts[p].columns = columns;
            into[c] = p;
        }
    }
    // Parents have higher ranks, so resolving from the last one is enough.
    for c in (0..fronts.len()).rev() {
        into[c] = into[into[c]];
        fronts[c].parent = fronts[c].parent.map(|p| into[p]);
    }
    let mut rank = vec![NONE; fronts.len()];
    let kept: Vec<usize> = (0..fronts.len()).filter(|&f| into[f] == f).collect();
    kept.iter().enumerate().for_each(|(new, &old)| rank[old] = new);
    let mut out: Vec<Front> =
        fronts.into_iter().zip(&into).enumerate().filter(|(f, (_, i))| f == *i).map(|f| f.1.0).collect();
    out.iter_mut().for_each(|f| f.parent = f.parent.map(|p| rank[p]));
    out
}

/// Depth-first order: contributions are used soon after they are computed.
fn postorder(fronts: Vec<Front>) -> Vec<Front> {
    let count = fronts.len();
    let mut children = vec![Vec::new(); count];
    let mut stack = Vec::new();
    for (f, front) in fronts.iter().enumerate() {
        match front.parent {
            Some(p) => children[p].push(f),
            None => stack.push(f),
        }
    }
    // Parents before children, then reversed.
    let mut order = Vec::with_capacity(count);
    while let Some(f) = stack.pop() {
        order.push(f);
        stack.extend(&children[f]);
    }
    order.reverse();
    let mut rank = vec![0; count];
    order.iter().enumerate().for_each(|(new, &old)| rank[old] = new);
    let mut slots: Vec<Option<Front>> = fronts.into_iter().map(Some).collect();
    order
        .iter()
        .filter_map(|&old| slots[old].take())
        .map(|f| Front { parent: f.parent.map(|p| rank[p]), ..f })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every coupling must be covered by the front of whichever unknown goes
    /// first, and pass on to its parent.
    #[test]
    fn fronts_cover_the_matrix() {
        let (nx, ny) = (13, 9);
        let mut triplets = Vec::new();
        for i in 0..nx * ny {
            triplets.push((i, i, 4.0));
            let right = (i % nx + 1 < nx).then_some(i + 1);
            let above = (i + nx < nx * ny).then_some(i + nx);
            for j in right.into_iter().chain(above) {
                triplets.extend([(i, j, -1.0), (j, i, -1.0)]);
            }
        }
        let a = Csr::from_triplets(nx * ny, &triplets);
        let fronts = elimination_fronts(&a);
        let mut home = vec![NONE; a.len()];
        for (f, front) in fronts.iter().enumerate() {
            for &c in &front.columns {
                assert_eq!(home[c], NONE);
                home[c] = f;
            }
        }
        assert!(home.iter().all(|&h| h != NONE));
        for i in 0..a.len() {
            for (j, _) in a.row(i).filter(|&(j, _)| home[j] > home[i]) {
                assert!(fronts[home[i]].rows.contains(&j));
            }
        }
        for (f, front) in fronts.iter().enumerate() {
            let Some(p) = front.parent else {
                assert!(front.rows.is_empty());
                continue;
            };
            assert!(p > f);
            assert!(front.rows.iter().all(|r| fronts[p].rows.contains(r) || fronts[p].columns.contains(r)));
        }
    }

    #[test]
    fn duplicates_are_summed() {
        let a = Csr::from_triplets(2, &[(0, 1, 1.0), (0, 0, 2.0), (0, 1, 3.0), (1, 1, 1.0)]);
        assert_eq!(a.multiply(&[1.0, 10.0]), [42.0, 10.0]);
    }

    /// Visits every order of the first `k` of `values`, the others in place.
    fn orders<T>(values: &mut [T], k: usize, visit: &mut impl FnMut(&[T])) {
        if k == 0 {
            return visit(values);
        }
        for i in 0..k {
            values.swap(i, k - 1);
            orders(values, k - 1, visit);
            values.swap(i, k - 1);
        }
    }

    /// The sum is the exact one rounded once, so the order of the terms and a
    /// power of two on all of them change nothing.
    #[test]
    fn sums_do_not_depend_on_the_order_or_the_scale() {
        let p = |e: i32| 2.0_f64.powi(e);
        for (terms, want) in [
            (vec![1e16, 1.0, -1e16], 1.0),
            (vec![1e16, -1e16, 1.0, -1.0], 0.0),
            // Three levels: twice the working precision would not do.
            (vec![p(200), p(100), 1.0, -p(200), -p(100)], 1.0),
            (vec![p(400), p(200), 3.0, -p(400), -p(200), p(-60)], 3.0),
            // Ties are settled by what lies below them.
            (vec![1.0, p(-53), p(-120)], 1.0 + p(-52)),
            (vec![1.0, p(-53), -p(-120)], 1.0),
            (vec![0.1, 0.2, 0.3, -0.6], p(-55)),
        ] {
            for scale in [1.0, p(-500), p(500)] {
                let mut scaled: Vec<f64> = terms.iter().map(|v| v * scale).collect();
                let n = scaled.len();
                orders(&mut scaled, n, &mut |order| {
                    let triplets: Vec<_> = order.iter().map(|&v| (0, 0, v)).collect();
                    let a = Csr::from_triplets(1, &triplets);
                    let got: Vec<_> = a.row(0).collect();
                    assert_eq!(got, [(0, want * scale)], "{order:?}");
                });
            }
        }
    }

    fn sum(terms: &[f64]) -> f64 {
        let triplets: Vec<_> = terms.iter().map(|&v| (0, 0, v)).collect();
        Csr::from_triplets(1, &triplets).row(0).next().unwrap().1
    }

    /// Partial sums beyond the largest number do not matter, only the total:
    /// what the overflow leaves aside is kept down to the smallest number.
    #[test]
    fn sums_survive_an_intermediate_overflow() {
        let tiny = f64::from_bits(1);
        let max = f64::MAX;
        // Half a unit in the last place of the largest number.
        let half = 2.0_f64.powi(970);
        for (mut terms, want) in [
            (vec![1.5e308, 1.5e308, -1.5e308, -1e308], 1.5e308 - 1e308),
            (vec![1e308, 1e308, -1e308, -1e308, 1e-305], 1e-305),
            (vec![1e308, 1e308, -1e308, -1e308, -tiny], -tiny),
            (vec![max, max, -max, -max, 3.0 * tiny], 3.0 * tiny),
            (vec![max, max, -max, -max, 1e16, 1.0, -1e16], 1.0),
            (vec![max, max, -max, -max, f64::MIN_POSITIVE, -tiny], f64::MIN_POSITIVE - tiny),
            (vec![max, max, -max, -max], 0.0),
            (vec![max, max, -max], max),
            // A tie at the top, settled by the smallest number.
            (vec![max, half, -tiny], max),
            (vec![-max, -half, tiny], -max),
            (vec![max, half, tiny], f64::INFINITY),
            (vec![max, max, -max, half], f64::INFINITY),
            // Ties to even on both sides, below an overflow.
            (vec![max, max, -max, -max, 1.0, 2.0_f64.powi(-53)], 1.0),
            (vec![max, max, -max, -max, 1.0, 2.0_f64.powi(-53), tiny], 1.0 + f64::EPSILON),
        ] {
            let n = terms.len();
            orders(&mut terms, n, &mut |order| assert_eq!(sum(order), want, "{order:?}"));
        }
        for (terms, want) in [([1.5e308; 3], f64::INFINITY), ([-1.5e308; 3], f64::NEG_INFINITY)] {
            assert_eq!(sum(&terms), want);
        }
    }

    /// Thousands of terms of every size that cancel by pairs leave the others.
    #[test]
    fn long_sums_of_every_size_are_exact() {
        let mut seed = 7_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for want in [1e-305, -f64::from_bits(1), 0.1, -1e300, f64::MAX, 0.0] {
            let pairs = (0..2000).map(|_| f64::from_bits(next())).filter(|v| v.is_finite());
            let mut terms: Vec<f64> =
                pairs.flat_map(|v| [v, -v]).chain([f64::MAX, -f64::MAX, want]).collect();
            for _ in 0..20 {
                for i in (1..terms.len()).rev() {
                    terms.swap(i, (next() % (i as u64 + 1)) as usize);
                }
                assert_eq!(sum(&terms), want);
            }
        }
    }

    /// Neither the products nor their partial sums need to be numbers.
    #[test]
    fn products_beyond_the_range_are_summed_exactly() {
        let sum = |terms: &[(f64, f64)]| sum_of_products(terms.iter().map(|&(a, b)| (a.into(), b.into())));
        assert_eq!(sum(&[(1e200, 1e200), (3.0, 1e-100), (-1e200, 1e200)]).value(), 3.0 * 1e-100);
        assert_eq!(sum(&[(1e10, 1e300), (-1e10, 1e300), (1.0, 7.0)]).value(), 7.0);
        assert_eq!(sum(&[(f64::MAX, 1.0), (f64::MAX, 1.0), (-1.0, f64::MAX)]).value(), f64::MAX);
        assert_eq!(sum(&[(f64::MAX, 2.0)]).value(), f64::INFINITY);
        // (1 + e)(1 - e) - 1 = -e2, lost by a rounded product.
        let e = 2.0_f64.powi(-30);
        assert_eq!(sum(&[(1.0 + e, 1.0 - e), (-1.0, 1.0)]).value(), -e * e);
        assert_eq!(sum(&[]), Wide::ZERO);
    }

    /// Twice the working precision loses the 1 between forces that cancel.
    #[test]
    fn residuals_keep_what_large_terms_leave() {
        let mut terms = [1e100, 1e50, 1.0, -1e50, -1e100];
        orders(&mut terms, 5, &mut |order| {
            let row: Vec<_> = order.iter().enumerate().map(|(j, &v)| (0, j, v)).collect();
            let a = Csr::from_triplets(5, &row);
            assert_eq!(a.residual(&[0.0; 5], &[1.0; 5])[0], -1.0, "{order:?}");
            assert_eq!(a.residual(&[3.0, 0.0, 0.0, 0.0, 0.0], &[1.0; 5])[0], 2.0, "{order:?}");
        });
        let a = Csr::from_triplets(1, &[(0, 0, 1.0)]);
        assert!(!a.residual(&[1.0], &[f64::INFINITY])[0].is_finite());
        assert!(a.residual(&[f64::NAN], &[1.0])[0].is_nan());
    }

    /// The exponents of products span twice those of numbers.
    #[test]
    fn small_products_survive_large_ones() {
        let sum = |terms: &[(f64, f64)]| sum_of_products(terms.iter().map(|&(a, b)| (a.into(), b.into())));
        let (max, tiny) = (f64::MAX, f64::from_bits(1));
        for (mut terms, want) in [
            (vec![(1e300, 1.0), (-1e300, 1.0), (1e-300, 1.0)], Wide::from(1e-300)),
            (vec![(max, max), (-max, max), (tiny, tiny)], Wide::new(1.0, -2148)),
            (vec![(max, max), (-max, max), (max, tiny), (-tiny, tiny), (-max, tiny)], Wide::new(-1.0, -2148)),
            (vec![(max, max), (tiny, tiny), (-max, max), (1.0, 1e-300), (-tiny, tiny)], Wide::from(1e-300)),
            // Halfway between two numbers, settled by the smallest product.
            (vec![(max, max), (-max, max), (1.0, 1.0), (f64::EPSILON, 0.5)], Wide::from(1.0)),
            (vec![(1.0, 1.0), (f64::EPSILON, 0.5), (tiny, tiny)], Wide::from(1.0 + f64::EPSILON)),
            (vec![(-1.0, 1.0), (-f64::EPSILON, 0.5), (tiny, tiny)], Wide::from(-1.0)),
        ] {
            let n = terms.len();
            orders(&mut terms, n, &mut |order| assert_eq!(sum(order), want, "{order:?}"));
        }
    }

    /// Rounded first to 53 digits, these totals would fall halfway between two
    /// subnormal numbers.
    #[test]
    fn subnormal_totals_are_rounded_once() {
        let tiny = f64::from_bits(1);
        let small = 2.0_f64.powi(-60);
        for sign in [1.0, -1.0] {
            for (terms, want) in [
                (vec![(0.5, tiny)], 0.0),
                (vec![(0.5, tiny), (small, tiny)], tiny),
                (vec![(1.5, tiny)], 2.0 * tiny),
                (vec![(1.5, tiny), (-small, tiny)], tiny),
                (vec![(0.5, tiny), (small, tiny), (1e300, 1e300), (-1e300, 1e300)], tiny),
                (vec![(1.0, f64::MIN_POSITIVE), (-0.5, tiny), (-small, tiny)], f64::MIN_POSITIVE - tiny),
                (vec![(1.0, f64::MIN_POSITIVE), (-0.5, tiny)], f64::MIN_POSITIVE),
                (vec![(1.0, f64::MIN_POSITIVE), (-1.0, f64::MIN_POSITIVE)], 0.0),
            ] {
                let mut terms: Vec<_> =
                    terms.into_iter().map(|(a, b)| (Wide::from(sign * a), Wide::from(b))).collect();
                let n = terms.len();
                orders(&mut terms, n, &mut |order| {
                    assert_eq!(number_from_products(order), sign * want, "{order:?}")
                });
            }
        }
    }

    /// Products of large numbers keep an exact residual.
    #[test]
    fn residual_near_the_largest_number() {
        let a = Csr::from_triplets(1, &[(0, 0, 1e308)]);
        assert_eq!(a.residual(&[1e308], &[1.0]), [0.0]);
        // 1e308 (1 + e) (1 - e) = 1e308 (1 - e2), lost by a rounded product.
        let e = 2.0_f64.powi(-30);
        let a = Csr::from_triplets(1, &[(0, 0, 2.0_f64.powi(1023) * (1.0 + e))]);
        assert_eq!(a.residual(&[2.0_f64.powi(1023)], &[1.0 - e]), [2.0_f64.powi(963)]);
    }
}
