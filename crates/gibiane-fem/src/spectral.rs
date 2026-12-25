//! Dense symmetric diagonalization of a matrix (`DIAG 'VALP'`) and the snapshot
//! proper orthogonal decomposition (`POD`).

use crate::eigen::{inner, symmetric_eigen};
use gibiane_core::matrix::{is_imaginary, primal_rank};
use gibiane_core::{Error, NodeId, Result, Stiffness};
use std::collections::BTreeMap;

/// Largest matrix diagonalized as a dense one.
pub const MAX_DENSE: usize = 2000;
/// Largest number of snapshots.
pub const MAX_SNAPSHOTS: usize = 1000;
const MAX_SWEEPS: usize = 60;

/// One unknown: a node and the name of a primal component.
pub type Dof = (NodeId, &'static str);

/// The assembled elements of a matrix, dense, over its unknowns ordered by node
/// then component.
pub struct Dense {
    pub dofs: Vec<Dof>,
    pub rows: Vec<Vec<f64>>,
}

/// Assembles a symmetric matrix. Conditions (`BLOQ`, `RELA`) are refused: their
/// multipliers are not unknowns of the matrix whose spectrum is asked.
pub fn assemble_symmetric(operator: &str, matrix: &Stiffness) -> Result<Dense> {
    if matrix.constraints().next().is_some() {
        return Err(Error::unsupported(format!(
            "{operator} d'une RIGIDITE avec conditions (BLOQ, RELA) : retirer les multiplicateurs"
        )));
    }
    let mut numbers = BTreeMap::<(NodeId, usize), (Dof, usize)>::new();
    for block in matrix.elements() {
        block.check()?;
        for elem in block.support.elements() {
            for &(local, name) in &block.dofs {
                numbers.entry((elem[local], primal_rank(name))).or_insert(((elem[local], name), 0));
            }
        }
    }
    let n = numbers.len();
    if n == 0 {
        return Err(Error::value(format!("{operator} : RIGIDITE sans inconnue")));
    }
    if n > MAX_DENSE {
        return Err(Error::unsupported(format!("{operator} dense de {n} inconnues (maximum {MAX_DENSE})")));
    }
    let mut dofs = Vec::with_capacity(n);
    for (i, value) in numbers.values_mut().enumerate() {
        value.1 = i;
        dofs.push(value.0);
    }
    let mut rows = vec![vec![0.0; n]; n];
    for block in matrix.elements() {
        let size = block.dofs.len();
        for (elem, k) in block.support.elements().zip(block.data().chunks_exact(size * size)) {
            let at: Vec<usize> =
                block.dofs.iter().map(|&(l, name)| numbers[&(elem[l], primal_rank(name))].1).collect();
            for (i, row) in k.chunks_exact(size).enumerate() {
                for (j, v) in row.iter().enumerate() {
                    rows[at[i]][at[j]] += v;
                }
            }
        }
    }
    let largest = rows.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    if !rows.iter().flatten().all(|v| v.is_finite()) {
        return Err(Error::value(format!("{operator} : terme non fini dans la RIGIDITE")));
    }
    for i in 1..n {
        let (above, below) = rows.split_at_mut(i);
        for (j, row) in above.iter_mut().enumerate() {
            let (a, b) = (below[0][j], row[i]);
            // A damped `IMPE` couples real and imaginary unknowns by a skew
            // term. It is compared with itself only: beside a large stiffness
            // it would pass for round-off.
            let coupling = is_imaginary(dofs[i].1) != is_imaginary(dofs[j].1);
            let scale = if coupling { a.abs().max(b.abs()) } else { largest };
            if (a - b).abs() > 1e-10 * scale {
                return Err(Error::value(format!("{operator} : la RIGIDITE n'est pas symetrique")));
            }
            let mean = 0.5 * a + 0.5 * b;
            (below[0][j], row[i]) = (mean, mean);
        }
    }
    Ok(Dense { dofs, rows })
}

/// `Q^T A Q = diag(values)`.
pub struct Spectrum {
    /// Ascending.
    pub values: Vec<f64>,
    /// Orthonormal eigenvectors, the i-th for the i-th value. The largest
    /// component of each (the first of them on a tie) is positive.
    pub vectors: Vec<Vec<f64>>,
    /// Eigenvalues no larger than this in magnitude are counted as zero.
    pub zero: f64,
}

impl Spectrum {
    /// Numbers of negative, zero and positive eigenvalues.
    pub fn inertia(&self) -> (usize, usize, usize) {
        let negative = self.values.iter().filter(|v| **v < -self.zero).count();
        let positive = self.values.iter().filter(|v| **v > self.zero).count();
        (negative, self.values.len() - negative - positive, positive)
    }
}

/// Makes the largest component of `v` positive; `true` when it was negated.
fn orient(v: &mut [f64]) -> bool {
    let largest = v.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    let negate = v.iter().find(|x| x.abs() >= largest * (1.0 - 1e-9)).is_some_and(|x| *x < 0.0);
    if negate {
        v.iter_mut().for_each(|x| *x = -*x);
    }
    negate
}

/// Eigenvalues and eigenvectors of a symmetric matrix.
pub fn diagonalize(rows: &[Vec<f64>]) -> Result<Spectrum> {
    let n = rows.len();
    let largest = rows.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    // Scaled to unity, so that the squares of the reduction stay in range.
    let scale = if largest > 0.0 { largest } else { 1.0 };
    let unit: Vec<Vec<f64>> = rows.iter().map(|r| r.iter().map(|v| v / scale).collect()).collect();
    let (values, vectors) = symmetric_eigen(&unit);
    let mut pairs: Vec<(f64, Vec<f64>)> = values.into_iter().zip(vectors).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    for (value, vector) in &mut pairs {
        let residual = unit.iter().zip(vector.iter()).map(|(row, x)| inner(row, vector) - *value * x);
        if residual.map(|r| r * r).sum::<f64>().sqrt() > 1e-9 * n as f64 {
            return Err(Error::value("DIAG : l'iteration des valeurs propres n'a pas converge"));
        }
        orient(vector);
    }
    let bound = pairs.iter().fold(0.0f64, |m, p| m.max(p.0.abs()));
    let zero = 10.0 * n as f64 * f64::EPSILON * bound * scale;
    let (values, vectors): (Vec<f64>, Vec<Vec<f64>>) = pairs.into_iter().map(|p| (p.0 * scale, p.1)).unzip();
    if !values.iter().all(|v| v.is_finite()) {
        return Err(Error::value("DIAG : valeur propre hors de l'intervalle des flottants"));
    }
    Ok(Spectrum { values, vectors, zero })
}

/// Lower factor of `m / unit = L L^T`; `None` on a pivot that is not positive.
fn cholesky(m: &[Vec<f64>], unit: f64) -> Option<Vec<Vec<f64>>> {
    let n = m.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let rest = m[i][j] / unit - inner(&l[i][..j], &l[j][..j]);
            if i == j {
                if rest <= 0.0 {
                    return None;
                }
                l[i][j] = rest.sqrt();
            } else {
                l[i][j] = rest / l[j][j];
            }
        }
    }
    Some(l)
}

/// Product of three non-negative numbers without an intermediate overflow or
/// underflow: the largest and the smallest are multiplied first.
fn product(mut f: [f64; 3]) -> f64 {
    f.sort_by(f64::total_cmp);
    f[0] * f[2] * f[1]
}

/// `x_j = sum_k coefficients[k][j] modes[k]`, the modes orthonormal for the
/// inner product and ordered by decreasing singular value.
pub struct Pod {
    /// Sum of the squared norms of all the snapshots. It may leave the range of
    /// the floats when `values` and `shares` do not.
    pub total: f64,
    /// Share of `total` held by each mode, formed before the scale is restored:
    /// they keep their digits when `values` are subnormal.
    pub shares: Vec<f64>,
    /// Nonzero singular values only: their number is the numerical rank.
    pub values: Vec<f64>,
    pub modes: Vec<Vec<f64>>,
    pub coefficients: Vec<Vec<f64>>,
}

/// Snapshots scaled to unity and brought to the Euclidean inner product: `L^T s` with
/// `M = L L^T` scaled as well.
struct Weighted {
    x: Vec<Vec<f64>>,
    /// Scale of the snapshots, and of the metric.
    largest: f64,
    unit: f64,
    factor: Option<Vec<Vec<f64>>>,
}

fn weighted(snapshots: &[Vec<f64>], metric: Option<&[Vec<f64>]>) -> Result<Weighted> {
    let size = snapshots.first().map_or(0, Vec::len);
    if size == 0 {
        return Err(Error::value("POD : aucun instantane"));
    }
    if snapshots.iter().any(|s| s.len() != size) {
        return Err(Error::value("POD : instantanes de tailles differentes"));
    }
    if !snapshots.iter().flatten().all(|v| v.is_finite()) {
        return Err(Error::value("POD : valeur non finie dans les instantanes"));
    }
    // Snapshots and metric are both scaled to unity, so that no square leaves
    // the range of the floats.
    let mut unit = 1.0;
    let mut factor = None;
    if let Some(m) = metric {
        let spectrum = diagonalize(m)?;
        let indefinite =
            || Error::value("POD : la metrique n'est pas definie positive sur les inconnues des instantanes");
        if spectrum.values.first().is_none_or(|v| *v <= spectrum.zero) {
            return Err(indefinite());
        }
        unit = m.iter().flatten().fold(0.0f64, |u, v| u.max(v.abs()));
        factor = Some(cholesky(m, unit).ok_or_else(indefinite)?);
    }
    let largest = snapshots.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    if largest == 0.0 {
        return Err(Error::value("POD : tous les instantanes sont nuls"));
    }
    let x: Vec<Vec<f64>> = snapshots
        .iter()
        .map(|s| {
            let s: Vec<f64> = s.iter().map(|v| v / largest).collect();
            match &factor {
                // `L^T s`
                Some(l) => (0..size).map(|j| (j..size).map(|i| l[i][j] * s[i]).sum()).collect(),
                None => s,
            }
        })
        .collect();
    Ok(Weighted { x, largest, unit, factor })
}

/// Solves `L^T mode = u`, then undoes the scale of the metric.
fn unweight(mode: &mut [f64], factor: Option<&[Vec<f64>]>, unit: f64) {
    let Some(l) = factor else { return };
    let size = mode.len();
    for i in (0..size).rev() {
        let above: f64 = (i + 1..size).map(|j| l[j][i] * mode[j]).sum();
        mode[i] = (mode[i] - above) / l[i][i];
    }
    mode.iter_mut().for_each(|a| *a /= unit.sqrt());
}

/// The same decomposition as [`pod`], by rotations of the unknowns and not of the
/// snapshots: its cost grows with the square of the number of unknowns, and with the
/// number of snapshots only, however many.
pub fn pod_by_unknowns(snapshots: &[Vec<f64>], metric: Option<&[Vec<f64>]>) -> Result<Pod> {
    let Weighted { x, largest, unit, factor } = weighted(snapshots, metric)?;
    let size = x[0].len();
    if size > MAX_SNAPSHOTS {
        return Err(Error::unsupported(format!(
            "POD 'CLASSIQUE' de {size} inconnues (maximum {MAX_SNAPSHOTS})"
        )));
    }
    let rows: Vec<Vec<f64>> = (0..size).map(|i| x.iter().map(|s| s[i]).collect()).collect();
    let turned = pod(&rows, None)?;
    let length = largest * unit.sqrt();
    let mut out = Pod {
        total: turned.total * length * length,
        shares: turned.shares,
        values: Vec::new(),
        modes: Vec::new(),
        coefficients: Vec::new(),
    };
    for ((sigma, in_time), in_space) in turned.values.iter().zip(&turned.modes).zip(&turned.coefficients) {
        let mut mode: Vec<f64> = in_space.iter().map(|c| c / sigma).collect();
        unweight(&mut mode, factor.as_deref(), unit);
        let sign = if orient(&mut mode) { -1.0 } else { 1.0 };
        let value = product([*sigma, largest, unit.sqrt()]);
        if value == 0.0 || !value.is_finite() || !mode.iter().all(|a| a.is_finite()) {
            return Err(Error::value("POD : valeur singuliere ou mode hors de l'intervalle des flottants"));
        }
        out.coefficients.push(in_time.iter().map(|c| sign * value * c).collect());
        out.values.push(value);
        out.modes.push(mode);
    }
    Ok(out)
}

/// Singular value decomposition of the snapshots by one-sided Jacobi rotations
/// (Hestenes) in the inner product `x^T M y`, Euclidean without `metric`. The
/// snapshots are rotated, not their Gram matrix, so small singular values keep
/// their accuracy. With `M = L L^T` the rotations act on `L^T x` in the
/// Euclidean product: no product by `M` is carried along the rotations, where
/// its round-off would swamp what is left of nearly dependent snapshots.
pub fn pod(snapshots: &[Vec<f64>], metric: Option<&[Vec<f64>]>) -> Result<Pod> {
    let count = snapshots.len();
    if count > MAX_SNAPSHOTS {
        return Err(Error::unsupported(format!("POD de {count} instantanes (maximum {MAX_SNAPSHOTS})")));
    }
    let Weighted { mut x, largest, unit, factor } = weighted(snapshots, metric)?;
    let size = x[0].len();
    let mut v: Vec<Vec<f64>> =
        (0..count).map(|i| (0..count).map(|j| f64::from(u8::from(i == j))).collect()).collect();
    let squares: Vec<f64> = x.iter().map(|a| inner(a, a)).collect();
    let energy: f64 = squares.iter().sum();
    // The scale of a norm, and of a square. It may leave the range of the floats
    // when a singular value does not, so the values are not formed from it.
    let length = largest * unit.sqrt();
    let total = energy * length * length;
    let noise = size.max(count) as f64 * f64::EPSILON;
    // A column this small is what round-off leaves of a dependent snapshot.
    let floor = squares.iter().fold(0.0f64, |m, s| m.max(*s)) * noise * noise;
    let rotate = |columns: &mut [Vec<f64>], p: usize, q: usize, c: f64, s: f64| {
        let (head, tail) = columns.split_at_mut(q);
        for (a, b) in head[p].iter_mut().zip(&mut tail[0]) {
            (*a, *b) = (c * *a - s * *b, s * *a + c * *b);
        }
    };
    let mut settled = false;
    for _ in 0..MAX_SWEEPS {
        settled = true;
        for p in 0..count {
            for q in p + 1..count {
                let (a, b) = (inner(&x[p], &x[p]), inner(&x[q], &x[q]));
                let couple = inner(&x[p], &x[q]);
                if a <= floor || b <= floor || couple.abs() <= noise * a.sqrt() * b.sqrt() {
                    continue;
                }
                settled = false;
                let ratio = 0.5 * (b - a) / couple;
                let tangent = 1.0f64.copysign(ratio) / (ratio.abs() + ratio.hypot(1.0));
                let cosine = 1.0 / tangent.hypot(1.0);
                let sine = tangent * cosine;
                for columns in [&mut x, &mut v] {
                    rotate(columns, p, q, cosine, sine);
                }
            }
        }
        if settled {
            break;
        }
    }
    if !settled {
        return Err(Error::value("POD : les rotations de Jacobi n'ont pas converge"));
    }
    let norms: Vec<f64> = x.iter().map(|s| inner(s, s).sqrt()).collect();
    let bound = norms.iter().fold(0.0f64, |m, s| m.max(*s)) * noise;
    let mut order: Vec<usize> = (0..count).filter(|&k| norms[k] > bound).collect();
    order.sort_by(|&a, &b| norms[b].total_cmp(&norms[a]));
    let mut out =
        Pod { total, shares: Vec::new(), values: Vec::new(), modes: Vec::new(), coefficients: Vec::new() };
    for k in order {
        let mut mode: Vec<f64> = x[k].iter().map(|a| a / norms[k]).collect();
        unweight(&mut mode, factor.as_deref(), unit);
        let sign = if orient(&mut mode) { -1.0 } else { 1.0 };
        let value = product([norms[k], largest, unit.sqrt()]);
        let coefficients: Vec<f64> = v[k].iter().map(|c| sign * value * c).collect();
        // A coefficient that counts for its own snapshot, beyond round-off, may
        // not vanish: the snapshot would not be rebuilt.
        let lost = coefficients
            .iter()
            .zip(&v[k])
            .zip(&squares)
            .any(|((c, v), square)| *c == 0.0 && norms[k] * v.abs() > noise * square.sqrt());
        if value == 0.0
            || lost
            || !value.is_finite()
            || mode.iter().all(|a| *a == 0.0)
            || !mode.iter().all(|a| a.is_finite())
        {
            return Err(Error::value(
                "POD : valeur singuliere, coefficient ou mode hors de l'intervalle des flottants",
            ));
        }
        out.shares.push(norms[k] * norms[k] / energy);
        out.coefficients.push(coefficients);
        out.values.push(value);
        out.modes.push(mode);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `Q^T A Q = diag`, `Q^T Q = I`.
    fn check(a: &[Vec<f64>], expected: &[f64]) {
        let s = diagonalize(a).unwrap();
        let bound = expected.iter().fold(1e-300f64, |m, v| m.max(v.abs()));
        for (got, want) in s.values.iter().zip(expected) {
            assert!((got - want).abs() <= 1e-12 * bound, "{got} {want}");
        }
        for (i, qi) in s.vectors.iter().enumerate() {
            let aq: Vec<f64> = a.iter().map(|row| inner(row, qi)).collect();
            for (j, qj) in s.vectors.iter().enumerate() {
                let same = f64::from(u8::from(i == j));
                assert!((inner(qi, qj) - same).abs() <= 1e-12);
                assert!((inner(qj, &aq) - same * s.values[i]).abs() <= 1e-12 * bound);
            }
        }
    }

    #[test]
    fn repeated_negative_and_extreme_eigenvalues() {
        check(&[vec![2.0, 1.0], vec![1.0, 2.0]], &[1.0, 3.0]);
        check(&[vec![1.0, 2.0], vec![2.0, 1.0]], &[-1.0, 3.0]);
        let ones = vec![vec![2.0, 1.0, 1.0], vec![1.0, 2.0, 1.0], vec![1.0, 1.0, 2.0]];
        check(&ones, &[1.0, 1.0, 4.0]);
        check(&[vec![2e300, 1e300], vec![1e300, 2e300]], &[1e300, 3e300]);
        check(&[vec![2e-300, 1e-300], vec![1e-300, 2e-300]], &[1e-300, 3e-300]);
        check(&[vec![0.0; 2], vec![0.0; 2]], &[0.0, 0.0]);
        let s = diagonalize(&[vec![1.0, -1.0, 0.0], vec![-1.0, 2.0, -1.0], vec![0.0, -1.0, 1.0]]).unwrap();
        assert_eq!(s.inertia(), (0, 1, 2));
    }

    #[test]
    fn graded_singular_values_stay_accurate() {
        // sigma = 1 and 1e-9, which a Gram matrix would lose.
        let (a, b) = ([0.6, 0.8, 0.0], [-0.8, 0.6, 0.0]);
        let snapshot = |p: f64, q: f64| (0..3).map(|i| p * a[i] + 1e-9 * q * b[i]).collect::<Vec<_>>();
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let x = [snapshot(s, s), snapshot(s, -s)];
        let out = pod(&x, None).unwrap();
        assert!((out.values[0] - 1.0).abs() < 1e-14 && (out.values[1] / 1e-9 - 1.0).abs() < 1e-6);
        assert!(inner(&out.modes[0], &out.modes[1]).abs() < 1e-14);
    }

    #[test]
    fn metric_changes_the_inner_product() {
        let metric = vec![vec![4.0, 0.0], vec![0.0, 1.0]];
        let out = pod(&[vec![1.0, 0.0], vec![0.0, 1.0]], Some(&metric)).unwrap();
        assert!((out.values[0] - 2.0).abs() < 1e-14 && (out.values[1] - 1.0).abs() < 1e-14);
        assert!((out.modes[0][0] - 0.5).abs() < 1e-14 && (out.total - 5.0).abs() < 1e-14);
        assert!(pod(&[vec![1.0, 0.0]], Some(&[vec![1.0, 1.0], vec![1.0, 1.0]])).is_err());
    }
}
