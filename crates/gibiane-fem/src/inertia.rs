//! `DIAGNEG`: signs of the eigenvalues of a stiffness, by Sylvester's law of
//! inertia on its `L D L'` factorisation.
//!
//! The matrix with its `m` independent conditions `B`,
//!
//! ```text
//! [ K  B' ]
//! [ B  0  ]
//! ```
//!
//! has `m` negative eigenvalues more than `K` on the motions that satisfy the
//! conditions. They are those of the multipliers, and are taken out.
//!
//! A null eigenvalue comes out of the round-off with either sign. The count is
//! thus made on two matrices around `K`, each diagonal term moved up or down by
//! more than the round-off of its row. Between them, no eigenvalue changes sign
//! unless it is null for all that is known of `K`.
//!
//! What is negligible is judged in units that `K` alone gives to its unknowns. The
//! unit of a condition is arbitrary: `1e15 u = 1e15 v` is `u = v`. Its row and its
//! column are brought near 1 in those units, a congruence, which keeps the signs.

use crate::energy::Elements;
use crate::ldlt::Ldlt;
use crate::model_error;
use crate::solve::System;
use crate::sparse::Csr;
use gibiane_core::matrix::MULTIPLIER;
use gibiane_core::{Error, NodeStore, Result, Stiffness};

/// Round-off of the factorisation, for a row brought near 1.
const ROUND_OFF: f64 = 1e-12;

/// Relative difference between two symmetric terms of an element matrix.
const SYMMETRIC: f64 = 1e-10;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SignCount {
    /// Negative eigenvalues.
    pub negative: usize,
    /// Eigenvalues that round-off does not tell from zero, not counted above.
    pub undetermined: usize,
}

/// Counts the eigenvalues of `matrix` on the motions its conditions allow.
pub fn inertia(nodes: &NodeStore, matrix: &Stiffness) -> Result<SignCount> {
    let (system, _) = System::new(matrix, [matrix])?;
    if system.is_harmonic() {
        return Err(Error::unsupported("signes des valeurs propres d'une matrice harmonique"));
    }
    check_symmetry(matrix)?;
    let n = system.len();
    let (terms, errors) = Elements::new(&system, matrix).coefficients();
    if terms.iter().any(|t| !t.2.is_finite()) || errors.iter().any(|e| !e.is_finite()) {
        return Err(Error::value("un coefficient de la matrice assemblee n'est pas connu"));
    }
    let scale = scaling(&system, &Csr::from_triplets(n, &terms));
    // Sum of the errors of each row, in the units of `scale`.
    let mut doubt = vec![0.0; n];
    terms.iter().zip(&errors).for_each(|(t, e)| doubt[t.0] += e * scale[t.1] / scale[t.0]);
    let moved = |side: f64| {
        let own = (0..n).filter(|&i| system.unknown(i).1 != MULTIPLIER);
        let shift = own.map(|i| (i, i, side * (doubt[i] + ROUND_OFF / (scale[i] * scale[i]))));
        let a = system.matrix(terms.iter().copied().chain(shift))?;
        let factor = Ldlt::with_scale(&a, scale.clone())?.map_err(|at| system.singular(nodes, at.0))?;
        factor
            .negatives()
            .checked_sub(system.independent)
            .ok_or_else(|| Error::value("signes des multiplicateurs incoherents"))
    };
    let (negative, at_most) = (moved(1.0)?, moved(-1.0)?);
    Ok(SignCount { negative, undetermined: at_most.saturating_sub(negative) })
}

/// Scaling of the matrix completed by its conditions: that of `k` alone for the
/// unknowns it holds, then for each multiplier what brings its row to 1.
fn scaling(system: &System, k: &Csr) -> Vec<f64> {
    let is_multiplier = |i: usize| system.unknown(i).1 == MULTIPLIER;
    let mut scale = system.equilibration(k);
    let mut known: Vec<bool> = (0..k.len()).map(|i| k.row(i).any(|t| t.1 != 0.0)).collect();
    let mut rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); k.len()];
    let coupled = system.conditions().iter().filter(|t| is_multiplier(t.0) && t.0 != t.1);
    coupled.for_each(|&(row, j, v)| rows[row].push((j, v.abs())));
    let largest = |row: &[(usize, f64)], scale: &[f64], known: &[bool]| {
        row.iter().filter(|t| known[t.0]).map(|&(j, v)| v * scale[j]).fold(0.0, f64::max)
    };
    // An unknown without stiffness takes its unit from those it is tied to.
    loop {
        let mut found = false;
        for row in &rows {
            if row.iter().all(|t| known[t.0]) {
                continue;
            }
            let size = largest(row, &scale, &known);
            for &(j, v) in row.iter().filter(|t| t.1 > 0.0 && size > 0.0) {
                if !known[j] {
                    (scale[j], known[j], found) = (size / v, true, true);
                }
            }
        }
        if !found {
            break;
        }
    }
    known.fill(true);
    for (i, row) in rows.iter().enumerate() {
        let size = largest(row, &scale, &known);
        if size > 0.0 {
            scale[i] = 1.0 / size;
        }
    }
    scale
}

/// Each pair of terms is judged against its own size: a stiff unknown elsewhere in
/// the element hides nothing.
fn check_symmetry(matrix: &Stiffness) -> Result<()> {
    for block in matrix.elements() {
        let size = block.dofs.len();
        if !block.unit.chunks_exact(size * size).all(|k| is_symmetric(k, size, block.error)) {
            return Err(model_error("signes des valeurs propres d'une RIGIDITE non symetrique"));
        }
    }
    Ok(())
}

/// Whether the terms of `k` are symmetric but for the round-off of sums that nearly
/// cancel, `error` relative to the rows and columns they are in.
pub(crate) fn is_symmetric(k: &[f64], size: usize, error: f64) -> bool {
    let pairs = (0..size).flat_map(|i| (0..i).map(move |j| (i, j)));
    let apart = pairs.filter_map(|(i, j)| {
        let (a, b) = (k[i * size + j], k[j * size + i]);
        let gap = (a - b).abs();
        (gap > SYMMETRIC * a.abs().max(b.abs())).then_some((i, j, gap))
    });
    let apart: Vec<_> = apart.collect();
    if apart.is_empty() {
        return true;
    }
    let terms: Vec<_> = k.iter().enumerate().map(|(at, &v)| (at / size, at % size, v)).collect();
    // Both halves count for the size of a row.
    let both = terms.iter().map(|&(i, j, v)| (i, j, v.abs().max(k[j * size + i].abs())));
    let scale = Csr::from_triplets(size, &both.collect::<Vec<_>>()).equilibration();
    apart.into_iter().all(|(i, j, gap)| gap * scale[i] * scale[j] <= error)
}

#[cfg(test)]
mod tests {
    use super::*;
    use gibiane_core::{ElemKind, ElementBlock, StiffBlock, StiffnessKind, Zone};
    use std::rc::Rc;

    fn block(data: &[f64]) -> Result<SignCount> {
        let names = ["UX", "UY", "UZ"];
        let size = data.len().isqrt();
        let mut nodes = NodeStore::default();
        let node = nodes.add([0.0; 3], 0.0)?;
        let support = Rc::new(Zone::new(ElemKind::Poi1, "DEFA", vec![node]));
        let dofs = names[..size].iter().map(|&n| (0, n)).collect();
        let block = ElementBlock::computed(support, dofs, data.to_vec());
        inertia(&nodes, &Stiffness::single(StiffBlock::Elements(block), StiffnessKind::Stiffness))
    }

    #[test]
    fn a_stiff_term_hides_no_asymmetry() {
        for stiff in [1.0, 1e15, 1e-15, 1e100] {
            for data in [
                [stiff, 0.0, 0.0, 0.0, 1.0, -2.0, 0.0, 2.0, 1.0],
                [1.0, 0.0, -2.0, 0.0, stiff, 0.0, 2.0, 0.0, 1.0],
                [stiff, 0.0, 0.0, 0.0, 0.0, 1e-3, 0.0, 0.0, 0.0],
            ] {
                let e = block(&data).unwrap_err();
                assert!(e.message.contains("non symetrique"), "{data:?} : {}", e.message);
            }
        }
        assert!(block(&[1e15, -2.0, 2.0, 1e15]).is_err());
    }

    #[test]
    fn round_off_is_no_asymmetry() {
        let none = |negative| SignCount { negative, undetermined: 0 };
        // Terms that should cancel, each row in its own unit.
        assert_eq!(block(&[1e15, 0.1, -0.1, 1e15]).unwrap(), none(0));
        assert_eq!(block(&[1e15, 1e-16, -1e-16, -1e-15]).unwrap(), none(1));
        assert_eq!(block(&[1e15, 0.0, 0.0, 0.0, 1.0, 2.0, 0.0, 2.0 + 1e-14, 1.0]).unwrap(), none(1));
    }
}
