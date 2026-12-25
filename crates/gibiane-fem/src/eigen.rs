//! Eigenvalues of dense matrices.

use crate::dd::Real;
use std::ops::Range;

/// Eigenvalues, and eigenvectors in the same order, of a symmetric matrix given
/// by rows: Householder reduction to tridiagonal form, then implicit QL.
pub fn symmetric_eigen(a: &[Vec<f64>]) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    let mut a = a.to_vec();
    // Rows of `q` are the eigenvectors, once the rotations below are applied.
    let mut q: Vec<Vec<f64>> =
        (0..n).map(|i| (0..n).map(|j| f64::from(u8::from(i == j))).collect()).collect();
    for k in 0..n.saturating_sub(2) {
        let mut v: Vec<f64> = (0..n).map(|i| if i > k { a[i][k] } else { 0.0 }).collect();
        let size = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if size == 0.0 {
            continue;
        }
        v[k + 1] += size.copysign(v[k + 1]);
        let square: f64 = v.iter().map(|x| x * x).sum();
        // A <- H A H with H = I - 2 v v' / v'v, a rank-two update.
        let p: Vec<f64> = a.iter().map(|row| 2.0 / square * inner(row, &v)).collect();
        let half = inner(&p, &v) / square;
        let w: Vec<f64> = p.iter().zip(&v).map(|(p, v)| p - half * v).collect();
        for (i, row) in a.iter_mut().enumerate() {
            for (x, (vj, wj)) in row.iter_mut().zip(v.iter().zip(&w)) {
                *x -= v[i] * wj + w[i] * vj;
            }
        }
        // Rows of q are combined, so that q A0 q' = A.
        let mut shift = vec![0.0; n];
        for (row, vi) in q.iter().zip(&v) {
            shift.iter_mut().zip(row).for_each(|(s, x)| *s += 2.0 / square * vi * x);
        }
        for (row, vi) in q.iter_mut().zip(&v) {
            row.iter_mut().zip(&shift).for_each(|(x, s)| *x -= vi * s);
        }
    }
    let mut d: Vec<f64> = (0..n).map(|i| a[i][i]).collect();
    // Coupling of i and i + 1.
    let mut e: Vec<f64> = (0..n).map(|i| if i + 1 < n { a[i + 1][i] } else { 0.0 }).collect();
    let scale = d.iter().chain(&e).fold(0.0, |m: f64, v| m.max(v.abs()));
    for l in 0..n {
        for _ in 0..200 {
            let negligible = |m: usize| {
                e[m].abs() <= f64::EPSILON * (d[m].abs() + d[m + 1].abs()).max(f64::EPSILON * scale)
            };
            let m = (l..n - 1).find(|&m| negligible(m)).unwrap_or(n - 1);
            if m == l {
                break;
            }
            // Wilkinson's shift, then a bulge chased from m up to l.
            let g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut g = d[m] - d[l] + e[l] / (g + g.hypot(1.0).copysign(g));
            let (mut s, mut c, mut p) = (1.0, 1.0, 0.0);
            let mut split = false;
            for i in (l..m).rev() {
                let (f, b) = (s * e[i], c * e[i]);
                let r = f.hypot(g);
                e[i + 1] = r;
                if r == 0.0 {
                    d[i + 1] -= p;
                    split = true;
                    break;
                }
                (s, c) = (f / r, g / r);
                let base = d[i + 1] - p;
                let t = (d[i] - base) * s + 2.0 * c * b;
                p = s * t;
                d[i + 1] = base + p;
                g = c * t - b;
                let (upper, lower) = q.split_at_mut(i + 1);
                for (x, y) in upper[i].iter_mut().zip(&mut lower[0]) {
                    (*x, *y) = (c * *x - s * *y, s * *x + c * *y);
                }
            }
            if !split {
                d[l] -= p;
                e[l] = g;
            }
            e[m] = 0.0;
        }
    }
    (d, q)
}

/// Eigenvalues, real and imaginary parts, of any real matrix given by rows:
/// Householder reduction to Hessenberg form, then the double shift QR iteration
/// of Francis. `None` when it does not converge.
pub fn eigenvalues<T: Real>(mut h: Vec<Vec<T>>) -> Option<Vec<(T, T)>> {
    let n = h.len();
    let (zero, half) = (T::from(0.0), T::from(0.5));
    let abs = |v: T| v.value().abs();
    for k in 0..n.saturating_sub(2) {
        let column: Vec<T> = h[k + 1..].iter().map(|row| row[k]).collect();
        reflect(&mut h, k + 1, &column, k..n, 0..n);
    }
    let scale = h.iter().flatten().fold(0.0, |m: f64, v| m.max(abs(*v)));
    let mut out = Vec::with_capacity(n);
    // The rows from `end` on are done.
    let (mut end, mut sweeps) = (n, 0);
    while end > 0 {
        let last = end - 1;
        // Compared with the whole matrix: around a multiple zero the rounding of
        // the other terms keeps coming back.
        let negligible = |i: &usize| abs(h[*i][i - 1]) <= T::EPSILON * scale;
        let first = (1..end).rev().find(negligible).unwrap_or(0);
        if first == last {
            out.push((h[last][last], zero));
            (end, sweeps) = (last, 0);
            continue;
        }
        let (a, b, c, d) = (h[last - 1][last - 1], h[last - 1][last], h[last][last - 1], h[last][last]);
        if first + 1 == last {
            let (mean, gap) = (half * (a + d), half * (a - d));
            let square = gap * gap + b * c;
            out.extend(if square.value() < 0.0 {
                let root = (-square).sqrt();
                [(mean, root), (mean, -root)]
            } else {
                let root = square.sqrt();
                [(mean + root, zero), (mean - root, zero)]
            });
            (end, sweeps) = (first, 0);
            continue;
        }
        sweeps += 1;
        if sweeps > 100 {
            return None;
        }
        // Block whose eigenvalues are the shifts, now and then an arbitrary one to
        // leave a cycle.
        let (a, coupling, d) = if sweeps % 10 == 0 {
            let size = abs(c) + abs(h[last - 1][last - 2]);
            let shift = d + T::from(0.75 * size);
            (shift, T::from(-0.4375 * size * size), shift)
        } else {
            (a, b * c, d)
        };
        // Written with differences, all that is left between close eigenvalues.
        let (p, q, r) = (h[first][first], h[first + 1][first], h[first + 1][first + 1]);
        let mut bulge = vec![
            (p - a) * (p - d) - coupling + h[first][first + 1] * q,
            q * ((p - a) + (r - d)),
            q * h[first + 2][first + 1],
        ];
        for k in first..last {
            let left = k.saturating_sub(1).max(first);
            reflect(&mut h, k, &bulge, left..end, first..end.min(k + 4));
            bulge = (k + 1..end.min(k + 4)).map(|i| h[i][k]).collect();
        }
    }
    Some(out)
}

/// `H A H` with the reflection that turns `x`, on the unknowns from `at` on,
/// into its first direction, for the columns and the rows that it changes.
fn reflect<T: Real>(a: &mut [Vec<T>], at: usize, x: &[T], columns: Range<usize>, rows: Range<usize>) {
    let dot = |a: &[T], b: &[T]| a.iter().zip(b).fold(T::from(0.0), |sum, (x, y)| sum + *x * *y);
    let largest = x.iter().fold(0.0, |m: f64, v| m.max(v.value().abs()));
    if x[1..].iter().all(|v| v.value() == 0.0) {
        return;
    }
    let mut v: Vec<T> = x.iter().map(|x| *x / T::from(largest)).collect();
    let norm = dot(&v, &v).sqrt();
    v[0] = if v[0].value() < 0.0 { v[0] - norm } else { v[0] + norm };
    let factor = T::from(2.0) / dot(&v, &v);
    let mut sums = vec![T::from(0.0); columns.len()];
    for (row, v) in a[at..].iter().zip(&v) {
        let k = factor * *v;
        sums.iter_mut().zip(&row[columns.clone()]).for_each(|(s, x)| *s = *s + k * *x);
    }
    for (row, v) in a[at..].iter_mut().zip(&v) {
        row[columns.clone()].iter_mut().zip(&sums).for_each(|(x, s)| *x = *x - *v * *s);
    }
    for row in &mut a[rows] {
        let part = &mut row[at..at + v.len()];
        let sum = factor * dot(part, &v);
        part.iter_mut().zip(&v).for_each(|(x, v)| *x = *x - sum * *v);
    }
}

pub fn inner(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The second difference matrix has eigenvalues `2 - 2 cos(k pi / (n + 1))`.
    #[test]
    fn second_difference_matrix_in_a_rotated_basis() {
        let n: usize = 40;
        let mut a = vec![vec![0.0; n]; n];
        for i in 0..n {
            a[i][i] = 2.0;
            if i + 1 < n {
                (a[i][i + 1], a[i + 1][i]) = (-1.0, -1.0);
            }
        }
        // A reflection fills the matrix without moving its eigenvalues.
        let v: Vec<f64> = (0..n).map(|i| (1.0 + i as f64).sqrt()).collect();
        let square = inner(&v, &v);
        let reflect = |m: &[Vec<f64>]| -> Vec<Vec<f64>> {
            m.iter()
                .map(|row| {
                    let k = 2.0 * inner(row, &v) / square;
                    row.iter().zip(&v).map(|(x, v)| x - k * v).collect()
                })
                .collect()
        };
        let transpose =
            |m: &[Vec<f64>]| -> Vec<Vec<f64>> { (0..n).map(|j| m.iter().map(|r| r[j]).collect()).collect() };
        let a = reflect(&transpose(&reflect(&a)));
        let (mut values, vectors) = symmetric_eigen(&a);
        for (value, x) in values.iter().zip(&vectors) {
            assert!((inner(x, x) - 1.0).abs() < 1e-12);
            for (row, xi) in a.iter().zip(x) {
                assert!((inner(row, x) - value * xi).abs() < 1e-12);
            }
        }
        values.sort_by(f64::total_cmp);
        for (k, value) in values.iter().enumerate() {
            let exact = 2.0 - 2.0 * (std::f64::consts::PI * (k + 1) as f64 / (n + 1) as f64).cos();
            assert!((value - exact).abs() < 1e-12, "{k}");
        }
    }

    /// Companion matrices of `(x - 3)(x + 2)(x^2 - 2 x + 5)(x^2 + 9)` and of
    /// `x^n - 1`, whose roots all have the size 1, for which QR needs its
    /// arbitrary shifts.
    #[test]
    fn eigenvalues_of_companion_matrices() {
        let check = |last: &[f64], exact: Vec<(f64, f64)>| {
            let n = last.len();
            let row = |i: usize| {
                (0..n).map(move |j| if i == 0 { last[j] } else { f64::from(u8::from(i == j + 1)) })
            };
            let found = eigenvalues((0..n).map(|i| row(i).collect()).collect()).expect("converges");
            assert_eq!(found.len(), n);
            for (x, y) in exact {
                assert!(found.iter().any(|f| (f.0 - x).hypot(f.1 - y) < 1e-10), "{x} {y} : {found:?}");
            }
        };
        let roots = vec![(3.0, 0.0), (-2.0, 0.0), (1.0, 2.0), (1.0, -2.0), (0.0, 3.0), (0.0, -3.0)];
        check(&[3.0, -10.0, 20.0, 21.0, -63.0, 270.0], roots);
        for n in 1..30 {
            let mut last = vec![0.0; n];
            last[n - 1] = 1.0;
            let turn = |k: usize| std::f64::consts::TAU * k as f64 / n as f64;
            check(&last, (0..n).map(|k| (turn(k).cos(), turn(k).sin())).collect());
        }
    }

    /// A nilpotent chain hidden by a reflection, beside other values.
    #[test]
    fn eigenvalues_beside_a_defective_zero() {
        let n = 12;
        let mut a = vec![vec![0.0; n]; n];
        for i in 0..n {
            if i < 3 {
                a[i][i + 1] = 1.0;
            } else if i > 3 {
                a[i][i] = i as f64;
            }
        }
        let v: Vec<f64> = (0..n).map(|i| (1.0 + i as f64).sqrt()).collect();
        reflect(&mut a, 0, &v, 0..n, 0..n);
        let found = eigenvalues(a).expect("converges");
        // Rounding moves the zeros by its fourth root.
        assert_eq!(found.iter().filter(|(x, y)| x.hypot(*y) < 1e-2).count(), 4);
        for i in 4..n {
            assert!(found.iter().any(|(x, y)| (x - i as f64).hypot(*y) < 1e-10), "{i} : {found:?}");
        }
    }

    #[test]
    fn multiple_and_zero_eigenvalues() {
        for n in 0..6 {
            let (values, vectors) = symmetric_eigen(&vec![vec![1.0; n]; n]);
            let sum: f64 = values.iter().sum();
            assert!((sum - n as f64).abs() < 1e-13);
            assert_eq!(values.iter().filter(|v| v.abs() > 1e-12).count(), usize::from(n > 0));
            assert_eq!(vectors.len(), n);
        }
    }
}
