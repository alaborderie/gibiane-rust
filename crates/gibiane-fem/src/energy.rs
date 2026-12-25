//! Element matrices kept apart, for energies free of the round-off of `K`.
//!
//! In the assembled matrix a soft spring disappears in the last digits of a stiff
//! bar. Two facts, lost by assembly, keep it:
//!
//! - an element matrix is a scale, often an exact decimal, times a unit matrix.
//!   Copies of one element differ by their scales only, which are summed exactly:
//!   bars of moduli 1e16, 2e16, -3e16 and 4 are a bar of modulus 4. Copies come
//!   from the same computation: matrices of equal doubles from different ones stay
//!   apart, each with its error, since what is left of them is not known;
//! - a rigid motion does not strain an element. Its energy is computed from what
//!   is left of the displacements without that motion, hence without the
//!   round-off of large terms that should cancel.
//!
//! The compressibility of a fluid is far below the coupling of its pressure with
//! its potential, in units that are not even the same. They count as two elements,
//! or a uniform pressure would pass for a rigid motion.

use crate::solve::{System, equation_sign};
use gibiane_core::{Base, Decimal, ElementBlock, NodeStore, Real, Source, Stiffness};
use std::collections::HashMap;

pub type Triplet = (usize, usize, f64);

/// Relative round-off of the displacements of a mode.
const SHAPE_ERROR: f64 = 2.0 * f64::EPSILON;

/// Energy, in units of that of this round-off, that shows a real strain.
const STRAINED: f64 = 1e5;

/// Relative forces under which a motion is rigid for an element.
const RIGID: f64 = 1e-12;

/// The copies of one element.
struct Group {
    /// Unknowns, in increasing order.
    ids: Vec<usize>,
    /// Symmetric, by rows.
    unit: Vec<f64>,
    /// Relative error of the unit matrix, and what it was computed from.
    error: f64,
    source: Source,
    /// The scales are these decimals times one computed number, if any.
    terms: Vec<Decimal>,
    base: Option<Base>,
    /// Their sum, and a bound on its error.
    scale: f64,
    doubt: f64,
    /// Orthonormal motions without strain.
    rigid: Vec<Vec<f64>>,
    /// Names of the unknowns when a pressure is among others: their sizes, in
    /// different units, do not compare.
    names: Option<Vec<&'static str>>,
}

impl Group {
    fn settle(&mut self) {
        let (sum, off) = Decimal::sum(&self.terms);
        if sum == 0.0 && off == 0.0 {
            return;
        }
        let (value, error) = self.base.map_or((1.0, 0.0), |b| (b.value, b.error));
        self.scale = sum * value;
        self.doubt = sum.abs() * error + if off == 0.0 { 0.0 } else { off * (value.abs() + error) };
        if (value != 0.0 || error != 0.0) && !self.scale.is_normal() {
            self.doubt += f64::MIN_POSITIVE;
        }
    }

    /// Nothing is left of the copies.
    fn is_gone(&self) -> bool {
        self.scale == 0.0 && self.doubt == 0.0
    }

    /// Error of the matrix for a unit coefficient.
    fn coefficient_error(&self) -> f64 {
        (self.error + f64::EPSILON) * self.scale.abs() + self.doubt
    }

    fn largest(&self) -> f64 {
        let scale = self.scale.abs() + self.doubt;
        scale * self.unit.iter().fold(0.0, |m: f64, v| m.max(v.abs())) * self.ids.len() as f64
    }

    /// Displacements without their rigid part.
    fn strained(&self, x: &[f64]) -> Vec<f64> {
        let mut d: Vec<f64> = self.ids.iter().map(|&i| x[i]).collect();
        for _ in 0..2 {
            remove(&self.rigid, &mut d);
        }
        d
    }

    /// Forces of the unit matrix, whose terms go through `f`.
    fn times(&self, d: &[f64], f: impl Fn(f64) -> f64) -> Vec<f64> {
        let row = |row: &[f64]| row.iter().zip(d).map(|(u, d)| f(*u) * d).sum::<f64>();
        self.unit.chunks_exact(d.len()).map(row).collect()
    }
}

fn inner(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn remove(basis: &[Vec<f64>], v: &mut [f64]) {
    for q in basis {
        let k = inner(q, v);
        v.iter_mut().zip(q).for_each(|(v, q)| *v -= k * q);
    }
}

/// `x' K x`, and what is known of it.
#[derive(Clone, Copy, Default)]
pub struct Energy {
    pub value: f64,
    /// Round-off of the terms of the elements.
    pub data: f64,
    /// Round-off of `x`.
    pub shape: f64,
    /// Some element is strained by more than the round-off of `x`.
    pub strained: bool,
}

/// A matrix as its distinct elements.
pub struct Elements(Vec<Group>);

impl Elements {
    pub fn new(system: &System, matrix: &Stiffness) -> Self {
        let mut groups: Vec<Group> = Vec::new();
        let mut same: HashMap<Vec<usize>, Vec<usize>> = HashMap::new();
        let mut add = |ids: &[usize], unit: &dyn Fn(usize, usize) -> f64, block: &ElementBlock| {
            let mut order: Vec<usize> = (0..ids.len()).collect();
            order.sort_by_key(|&i| ids[i]);
            let ids: Vec<usize> = order.iter().map(|&i| ids[i]).collect();
            let mean = |r: usize, c: usize| 0.5 * unit(r, c) + 0.5 * unit(c, r);
            let unit: Vec<f64> =
                order.iter().flat_map(|&r| order.iter().map(move |&c| mean(r, c) + 0.0)).collect();
            let names: Vec<&str> = ids.iter().map(|&i| system.unknown(i).1).collect();
            let mixed = names.contains(&"P") && names.iter().any(|n| *n != "P");
            let origin = |scale: Real| scale.base().map(|b| b.source);
            let is_copy = |g: &Group| {
                (g.source, g.base.map(|b| b.source)) == (block.source, origin(block.scale)) && g.unit == unit
            };
            let copies = same.entry(ids.clone()).or_default();
            match copies.iter().find(|&&g| is_copy(&groups[g])) {
                Some(&g) => {
                    groups[g].terms.push(block.scale.scale());
                    groups[g].error = groups[g].error.max(block.error);
                }
                None => {
                    copies.push(groups.len());
                    groups.push(Group {
                        ids,
                        unit,
                        error: block.error,
                        source: block.source,
                        terms: vec![block.scale.scale()],
                        base: block.scale.base(),
                        scale: 0.0,
                        doubt: 0.0,
                        rigid: Vec::new(),
                        names: mixed.then_some(names),
                    });
                }
            }
        };
        for block in matrix.elements() {
            let n = block.dofs.len();
            let sign: Vec<f64> = block.dofs.iter().map(|d| equation_sign(d.1)).collect();
            for (ids, unit) in system.rows(block).zip(block.unit.chunks_exact(n * n)) {
                // Springs along several axes are as many springs.
                if (0..n * n).all(|i| i / n == i % n || unit[i] == 0.0) {
                    (0..n).for_each(|i| add(&ids[i..=i], &|_, _| sign[i] * unit[i * n + i], block));
                } else if block.dofs.iter().any(|d| d.1 == "PI") {
                    let is_pressure = |i: usize| block.dofs[i].1 == "P";
                    let own: Vec<usize> = (0..n).filter(|&i| is_pressure(i)).collect();
                    let pressures: Vec<usize> = own.iter().map(|&i| ids[i]).collect();
                    add(&pressures, &|r, c| unit[own[r] * n + own[c]], block);
                    let rest = |r, c| if is_pressure(r) && is_pressure(c) { 0.0 } else { unit[r * n + c] };
                    add(&ids, &rest, block);
                } else {
                    add(&ids, &|r, c| sign[r] * unit[r * n + c], block);
                }
            }
        }
        groups.iter_mut().for_each(Group::settle);
        Self(groups)
    }

    /// Sums of the terms of each coefficient, rounded once, and their round-off.
    /// A sum that vanishes stays as a zero, to keep its unknowns coupled.
    pub fn coefficients(&self) -> (Vec<Triplet>, Vec<f64>) {
        let mut terms: Vec<(usize, usize, f64, f64)> = Vec::new();
        for g in &self.0 {
            let (n, error) = (g.ids.len(), g.coefficient_error());
            let values = g.unit.iter().enumerate();
            terms.extend(values.map(|(at, u)| (g.ids[at / n], g.ids[at % n], u * g.scale, u.abs() * error)));
        }
        // The order of the matrices does not matter.
        terms.sort_unstable_by(|a, b| (a.0, a.1).cmp(&(b.0, b.1)).then(a.2.total_cmp(&b.2)));
        let same = terms.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1));
        same.map(|c| ((c[0].0, c[0].1, sum(c.iter().map(|t| t.2))), c.iter().map(|t| t.3).sum::<f64>()))
            .unzip()
    }

    /// Finds the rigid motions of each element.
    pub fn find_rigid_motions(&mut self, system: &System, nodes: &NodeStore) {
        for g in self.0.iter_mut().filter(|g| g.ids.len() > 1) {
            g.rigid = rigid_motions(g, system, nodes);
        }
    }

    /// `x' K y` for each pair of vectors, and `K y`.
    pub fn products(&self, vectors: &[Vec<f64>]) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
        let mut energies = vec![vec![0.0; vectors.len()]; vectors.len()];
        let mut forces: Vec<Vec<f64>> = vectors.iter().map(|v| vec![0.0; v.len()]).collect();
        for g in self.0.iter().filter(|g| g.scale != 0.0) {
            let strained: Vec<Vec<f64>> = vectors.iter().map(|x| g.strained(x)).collect();
            for (j, d) in strained.iter().enumerate() {
                let f: Vec<f64> = g.times(d, |v| v).iter().map(|f| f * g.scale).collect();
                g.ids.iter().zip(&f).for_each(|(&i, f)| forces[j][i] += f);
                strained.iter().zip(&mut energies).for_each(|(d, row)| row[j] += inner(d, &f));
            }
        }
        (energies, forces)
    }

    /// `x' K x` with its round-off.
    pub fn energy(&self, x: &[f64]) -> Energy {
        let mut out = Energy::default();
        let mut size = 0.0;
        for g in self.0.iter().filter(|g| !g.is_gone()) {
            let d = g.strained(x);
            let value = g.scale * inner(&d, &g.times(&d, |v| v));
            let absolute: Vec<f64> = d.iter().map(|d| d.abs()).collect();
            let terms = inner(&absolute, &g.times(&absolute, f64::abs));
            let shape = g.shape_error(x);
            out.value += value;
            out.data += terms * g.coefficient_error();
            out.shape += shape;
            out.strained |= terms * (g.scale.abs() + g.doubt) > STRAINED * shape;
            size += value.abs();
        }
        out.data += f64::EPSILON * size;
        out
    }

    pub fn shape_error(&self, x: &[f64]) -> f64 {
        self.0.iter().map(|g| g.shape_error(x)).sum()
    }
}

impl Group {
    fn shape_error(&self, x: &[f64]) -> f64 {
        if let Some(names) = &self.names {
            let own = || names.iter().zip(&self.ids);
            let size = |name| own().filter(|t| t.0 == name).fold(0.0, |m: f64, t| m.max(x[*t.1].abs()));
            let sizes: Vec<f64> = names.iter().map(|n| SHAPE_ERROR * size(n)).collect();
            return (self.scale.abs() + self.doubt) * inner(&sizes, &self.times(&sizes, f64::abs));
        }
        let largest = self.ids.iter().fold(0.0, |m: f64, &i| m.max(x[i].abs()));
        self.largest() * (SHAPE_ERROR * largest).powi(2)
    }
}

/// Motions of the unknowns of an element, among the translations and rotations
/// of space, that give no force: found by trying them, since a spring to the
/// ground or a hoop resists some of them.
fn rigid_motions(g: &Group, system: &System, nodes: &NodeStore) -> Vec<Vec<f64>> {
    let unknowns: Vec<_> = g.ids.iter().map(|&i| system.unknown(i)).collect();
    let count = unknowns.len() as f64;
    let centre = unknowns.iter().fold([0.0; 3], |c, u| {
        let p = nodes.xyz(u.0);
        [0, 1, 2].map(|a| c[a] + p[a] / count)
    });
    let mut names: Vec<&str> = Vec::new();
    for (_, name) in &unknowns {
        if !names.contains(name) {
            names.push(name);
        }
    }
    let translation = |name: &str| unknowns.iter().map(|u| f64::from(u8::from(u.1 == name))).collect();
    let rotation = |axis: usize| {
        let (next, last) = ((axis + 1) % 3, (axis + 2) % 3);
        let turned = |&(node, name): &(_, &str)| {
            let p = nodes.xyz(node);
            match ["UX", "UY", "UZ", "RX", "RY", "RZ"].iter().position(|n| *n == name) {
                Some(a) if a == next => -(p[last] - centre[last]),
                Some(a) if a == last => p[next] - centre[next],
                Some(a) if a == axis + 3 => 1.0,
                _ => 0.0,
            }
        };
        unknowns.iter().map(turned).collect()
    };
    let size = unknowns.iter().fold(0.0, |m: f64, u| {
        m.max(nodes.xyz(u.0).iter().zip(centre).map(|(p, c)| (p - c).abs()).fold(0.0, f64::max))
    });
    let far = unknowns.iter().flat_map(|u| nodes.xyz(u.0)).fold(0.0, |m: f64, p| m.max(p.abs()));
    // Far from the origin, the sizes of the element are less precise.
    let rigid = if size > 0.0 { RIGID * (1.0 + far / size) } else { RIGID };
    let motions: Vec<Vec<f64>> = names.iter().map(|n| translation(n)).chain((0..3).map(rotation)).collect();
    let mut out: Vec<Vec<f64>> = Vec::new();
    for mut motion in motions {
        let absolute: Vec<f64> = motion.iter().map(|v| v.abs()).collect();
        let n = motion.len();
        let force = |row: &[f64]| {
            (inner(row, &motion).abs(), row.iter().zip(&absolute).map(|(u, r)| u.abs() * r).sum())
        };
        let (force, largest) = g
            .unit
            .chunks_exact(n)
            .map(force)
            .fold((0.0, 0.0), |m: (f64, f64), f: (f64, f64)| (m.0.max(f.0), m.1.max(f.1)));
        let length = inner(&motion, &motion).sqrt();
        if length == 0.0 || force > rigid * largest {
            continue;
        }
        remove(&out, &mut motion);
        remove(&out, &mut motion);
        let left = inner(&motion, &motion).sqrt();
        if left > 1e-6 * length {
            motion.iter_mut().for_each(|v| *v /= left);
            out.push(motion);
        }
    }
    out
}

/// Sum of doubles without error until it is rounded at the end.
///
/// The next term always has the sign opposite to the sum so far, so that the sum
/// never exceeds the largest term before it takes its final sign.
fn sum(terms: impl Iterator<Item = f64> + Clone) -> f64 {
    let mut positive = terms.clone().filter(|t| *t > 0.0);
    let mut negative = terms.filter(|t| *t < 0.0);
    // Parts by increasing size, without common digits: the last has the sign.
    let mut parts: Vec<f64> = Vec::new();
    loop {
        let up = parts.last().is_some_and(|sum| *sum < 0.0);
        let next = if up {
            positive.next().or_else(|| negative.next())
        } else {
            negative.next().or_else(|| positive.next())
        };
        let Some(mut carried) = next else { break };
        parts.retain_mut(|part| {
            let (high, low) = exact_sum(carried, *part);
            carried = high;
            *part = low;
            low != 0.0
        });
        if carried != 0.0 {
            parts.push(carried);
        }
    }
    parts.iter().fold(0.0, |sum, part| sum + part)
}

/// `a + b` rounded, and what the rounding lost.
fn exact_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let kept = sum - a;
    (sum, (a - (sum - kept)) + (b - kept))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Integers small enough for the exact sum to be known, of all sizes.
    #[test]
    fn sums_are_exact_and_do_not_depend_on_the_order() {
        let mut seed = 1u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            seed >> 20
        };
        for _ in 0..20_000 {
            let mut exact = 0i128;
            let mut terms = Vec::new();
            for _ in 0..next() % 9 + 1 {
                let v = i128::from(next() % 1000) << (next() % 100);
                let v = if next() % 2 == 0 { v } else { -v };
                exact += v;
                terms.push(v as f64);
            }
            // Without its large terms, the sum is a small one next to nothing.
            if next() % 2 == 0 {
                let small = i128::from(next() % 1000) - 500;
                terms.push(-(terms.iter().fold(0i128, |s, t| s + *t as i128) as f64));
                exact += *terms.last().unwrap() as i128 + small;
                terms.push(small as f64);
            }
            for _ in 0..4 {
                let found = sum(terms.iter().copied());
                let off = (found as i128 - exact).abs() as f64;
                assert!(off <= f64::EPSILON * (exact as f64).abs(), "{terms:?}: {found:?} for {exact}");
                if exact as f64 as i128 == exact {
                    assert_eq!(found, exact as f64, "{terms:?}");
                }
                let at = next() as usize % terms.len();
                terms.rotate_left(at);
                terms.swap(0, at);
            }
        }
        assert_eq!(sum([1.7e308, 1.7e308, -4.0, -1.7e308, -1.7e308].into_iter()), -4.0);
        assert!(!sum([1.7e308, 1.7e308].into_iter()).is_finite());
    }
}
