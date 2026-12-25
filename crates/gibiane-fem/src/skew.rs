//! Systems whose elements are not symmetric: damage that grows, loads that turn
//! with the structure. The direct solver keeps their symmetric part, and GMRES
//! (Saad and Schultz, 1986) restores the rest around it.

use crate::algebra::{multiply_elements, norm};
use crate::solve::Solver;
use gibiane_core::{ElementBlock, NodeField, NodeStore, Result, StiffBlock, Stiffness};
use std::rc::Rc;

/// Corrections kept, and where they stop.
const MAX_VECTORS: usize = 60;
const PRECISION: f64 = 1e-12;

/// `(K - K^T) / 2` over the elements, `None` when nothing is left.
pub fn skew_part(matrix: &Stiffness) -> Option<Stiffness> {
    let mut out = Stiffness { blocks: Vec::new(), kind: matrix.kind };
    for block in matrix.elements() {
        let (size, data) = (block.dofs.len(), block.data());
        let half = |(at, v): (usize, &f64)| {
            let (first, i, j) = (at - at % (size * size), at / size % size, at % size);
            0.5 * (v - data[first + j * size + i])
        };
        let skew: Vec<f64> = data.iter().enumerate().map(half).collect();
        if skew.iter().any(|v| *v != 0.0) {
            let skew = ElementBlock::computed(block.support.clone(), block.dofs.clone(), skew);
            let skew = ElementBlock { pole: block.pole, ..skew };
            out.blocks.push(Rc::new(StiffBlock::Elements(skew)));
        }
    }
    (!out.blocks.is_empty()).then_some(out)
}

fn dot(a: &NodeField, b: &NodeField) -> f64 {
    let pairs = a.comps.iter().filter_map(|(name, values)| Some((values, b.comp(name)?)));
    pairs.flat_map(|(a, b)| a.iter().filter_map(|(n, v)| Some(v * b.get(n)?))).sum()
}

/// Solves `(S + N) x = f`, where `solver` holds `S` and its conditions, and `N`
/// is `skew`. The unknown is the force `z` such that `x = S^-1 (f + z)`, hence
/// `z + N S^-1 z = -N S^-1 f`. The solution may stay approximate: it is a
/// direction for iterations that judge their own balance.
pub fn solve(
    solver: &mut Solver,
    skew: &Stiffness,
    nodes: &NodeStore,
    load: &NodeField,
) -> Result<NodeField> {
    let first = solver.solve(nodes, load, false)?;
    let start = multiply_elements(skew, &first)?.map(|v| -v);
    let size = norm(&start);
    if size == 0.0 || !size.is_finite() {
        return Ok(first);
    }
    let mut basis = vec![start.map(|v| v / size)];
    let mut moves: Vec<NodeField> = Vec::new();
    // Columns of the triangular factor, the rotations that made it, and the
    // second member they turn.
    let mut columns: Vec<Vec<f64>> = Vec::new();
    let mut rotations: Vec<(f64, f64)> = Vec::new();
    let mut rhs = vec![size];
    for k in 0..MAX_VECTORS {
        let step = solver.solve(nodes, &basis[k], false)?;
        let mut next = basis[k].add_scaled(&multiply_elements(skew, &step)?, 1.0);
        moves.push(step);
        let mut column = vec![0.0; k + 1];
        // Twice, against rounding.
        for _ in 0..2 {
            for (h, v) in column.iter_mut().zip(&basis) {
                let along = dot(&next, v);
                *h += along;
                next = next.add_scaled(v, -along);
            }
        }
        let rest = norm(&next);
        for (i, &(c, s)) in rotations.iter().enumerate() {
            (column[i], column[i + 1]) =
                (c * column[i] + s * column[i + 1], c * column[i + 1] - s * column[i]);
        }
        let radius = column[k].hypot(rest);
        if radius == 0.0 || !radius.is_finite() {
            moves.pop();
            break;
        }
        let (c, s) = (column[k] / radius, rest / radius);
        column[k] = radius;
        columns.push(column);
        rotations.push((c, s));
        rhs.push(-s * rhs[k]);
        rhs[k] *= c;
        if rhs[k + 1].abs() <= PRECISION * size {
            break;
        }
        basis.push(next.map(|v| v / rest));
    }
    let count = moves.len();
    let mut weights = vec![0.0; count];
    for i in (0..count).rev() {
        let known: f64 = (i + 1..count).map(|j| columns[j][i] * weights[j]).sum();
        weights[i] = (rhs[i] - known) / columns[i][i];
    }
    Ok(moves.iter().zip(weights).fold(first, |x, (step, w)| x.add_scaled(step, w)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constraint::{ImposedValue, block, impose, reactions};
    use gibiane_core::{ElemKind, NodeStore, Zone};

    /// A chain of unsymmetric elements, held at one end and moved at the other.
    #[test]
    fn the_whole_matrix_is_solved() {
        let mut nodes = NodeStore::default();
        let points: Vec<usize> = (0..12).map(|i| nodes.add([i as f64, 0.0, 0.0], 0.0).unwrap()).collect();
        let conn: Vec<usize> = points.windows(2).flat_map(|p| [p[0], p[1]]).collect();
        let data: Vec<f64> = (0..11).flat_map(|i| [4.0, -1.0 - 0.2 * i as f64, -3.0, 5.0]).collect();
        let zone = Rc::new(Zone::new(ElemKind::Seg2, "DEFA", conn));
        let dofs = vec![(0, "UX"), (1, "UX")];
        let elements = |data| StiffBlock::Elements(ElementBlock::computed(zone.clone(), dofs.clone(), data));
        let k = Stiffness::single(elements(data), Default::default());
        let held = block(&mut nodes, &["UX"], &[points[0], points[11]]).unwrap();
        let mut one = NodeField::default();
        one.accumulate("UX", points[11], 0.5);
        one.accumulate("UX", points[0], 0.0);
        let mut load = impose(&held, ImposedValue::Field(&one)).unwrap();
        points[1..11].iter().for_each(|&n| load.accumulate("FX", n, 1.0 + n as f64));
        let mut both = k.clone();
        both.blocks.extend(held.blocks.iter().cloned());
        let skew = skew_part(&k).unwrap();
        let x = solve(&mut Solver::new(both), &skew, &nodes, &load).unwrap();
        let balance = multiply_elements(&k, &x).unwrap().add_scaled(&reactions(&held, &x).unwrap(), -1.0);
        for &n in &points {
            let given = load.comp("FX").and_then(|f| f.get(&n)).copied().unwrap_or(0.0);
            assert!((balance.comp("FX").unwrap()[&n] - given).abs() < 1e-9, "{n}");
        }
        assert!((x.comp("UX").unwrap()[&points[11]] - 0.5).abs() < 1e-12);
        let symmetric = Stiffness::single(elements([2.0, -1.0, -1.0, 2.0].repeat(11)), Default::default());
        assert!(skew_part(&symmetric).is_none());
    }
}
