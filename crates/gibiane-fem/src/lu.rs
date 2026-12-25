//! Sparse `L U` factorisation with threshold partial pivoting, column by column
//! (Gilbert and Peierls, 1988), for the systems that `L D L'` cannot hold: those
//! whose matrix is not symmetric.
//!
//! A row whose only coefficient gives an unknown, a blocked value, is eliminated
//! first, without fill. The other columns follow the order of the symmetric
//! solver, and keep their diagonal pivot unless it is too small.

use crate::sparse::{Csr, elimination_fronts};
use gibiane_core::{Error, Result};

/// Factors larger than this are refused (16 bytes per entry).
const MAX_ENTRIES: usize = 125_000_000;

/// Pivots are compared with the entries of a matrix scaled near 1.
const SINGULAR_PIVOT: f64 = 1e-13;

/// The preferred pivot is kept down to this part of the largest candidate.
const THRESHOLD: f64 = 0.1;

const NONE: usize = usize::MAX;

type Column = Vec<(usize, f64)>;

pub struct Lu {
    /// Column and row eliminated at each step.
    columns: Vec<usize>,
    rows: Vec<usize>,
    pivots: Vec<f64>,
    /// Below the pivot, by row of the matrix.
    lower: Vec<Column>,
    /// Above the pivot, by step.
    upper: Vec<Column>,
}

/// The unknown for which no pivot is left.
pub struct Singular(pub usize);

/// Columns in the order of their elimination, with the row preferred for each.
fn order(a: &Csr) -> Vec<(usize, usize)> {
    let mut out = Vec::with_capacity(a.len());
    let mut done = vec![false; a.len()];
    for i in 0..a.len() {
        let mut terms = a.row(i).filter(|t| t.1 != 0.0);
        if let (Some((u, _)), None) = (terms.next(), terms.next())
            && u != i
            && !done[u]
            && !done[i]
        {
            out.extend([(u, i), (i, u)]);
            (done[u], done[i]) = (true, true);
        }
    }
    let rest: Vec<usize> = (0..a.len()).filter(|&i| !done[i]).collect();
    let mut rank = vec![NONE; a.len()];
    rest.iter().enumerate().for_each(|(r, &i)| rank[i] = r);
    let near = |&i: &usize| a.row(i).filter(|t| rank[t.0] != NONE).map(move |(j, v)| (i, j, v));
    let inner: Vec<_> = rest.iter().flat_map(near).map(|(i, j, v)| (rank[i], rank[j], v)).collect();
    let fronts = elimination_fronts(&Csr::from_triplets(rest.len(), &inner));
    out.extend(fronts.iter().flat_map(|f| &f.columns).map(|&r| (rest[r], rest[r])));
    out
}

impl Lu {
    /// Factorises `a`, whose pattern is symmetric.
    pub fn new(a: &Csr) -> Result<std::result::Result<Self, Singular>> {
        let n = a.len();
        let mut by_column: Vec<Column> = vec![Vec::new(); n];
        (0..n).for_each(|i| a.row(i).filter(|t| t.1 != 0.0).for_each(|(j, v)| by_column[j].push((i, v))));
        let mut out = Self {
            columns: Vec::with_capacity(n),
            rows: Vec::with_capacity(n),
            pivots: Vec::with_capacity(n),
            lower: Vec::with_capacity(n),
            upper: Vec::with_capacity(n),
        };
        // Step that eliminated each row, values of the column, rows it reaches.
        let mut step = vec![NONE; n];
        let mut x = vec![0.0; n];
        let mut seen = vec![NONE; n];
        let mut entries = 0;
        for (k, (column, preferred)) in order(a).into_iter().enumerate() {
            let reached = out.reach(&by_column[column], &step, &mut seen, k);
            by_column[column].iter().for_each(|&(i, v)| x[i] = v);
            let (mut above, mut below) = (Vec::new(), Vec::new());
            for &i in reached.iter().rev() {
                if step[i] == NONE {
                    continue;
                }
                let value = x[i];
                x[i] = 0.0;
                if value != 0.0 {
                    above.push((step[i], value));
                    out.lower[step[i]].iter().for_each(|&(r, l)| x[r] -= l * value);
                }
            }
            for &i in reached.iter().filter(|&&i| step[i] == NONE) {
                below.push((i, std::mem::replace(&mut x[i], 0.0)));
            }
            let largest = below.iter().fold(0.0, |m: f64, t| m.max(t.1.abs()));
            // Not a number, too, leaves no pivot.
            if largest.is_nan() || largest <= SINGULAR_PIVOT {
                return Ok(Err(Singular(column)));
            }
            let kept = below.iter().position(|t| t.0 == preferred && t.1.abs() >= THRESHOLD * largest);
            let at = kept.or_else(|| below.iter().position(|t| t.1.abs() == largest)).unwrap_or(0);
            let (row, pivot) = below.swap_remove(at);
            below.retain(|t| t.1 != 0.0);
            below.iter_mut().for_each(|t| t.1 /= pivot);
            entries += above.len() + below.len();
            if entries > MAX_ENTRIES {
                return Err(Error::value("matrice non symetrique trop grande pour le solveur direct"));
            }
            step[row] = k;
            out.columns.push(column);
            out.rows.push(row);
            out.pivots.push(pivot);
            out.lower.push(below);
            out.upper.push(above);
        }
        Ok(Ok(out))
    }

    /// Rows that the column `start` fills, each after those that depend on it.
    fn reach(&self, start: &[(usize, f64)], step: &[usize], seen: &mut [usize], mark: usize) -> Vec<usize> {
        let mut out = Vec::new();
        let mut stack: Vec<(usize, usize)> = Vec::new();
        for &(root, _) in start {
            if seen[root] == mark {
                continue;
            }
            seen[root] = mark;
            stack.push((root, 0));
            while let Some((i, next)) = stack.last_mut() {
                let below: &[(usize, f64)] = if step[*i] == NONE { &[] } else { &self.lower[step[*i]] };
                match below.get(*next) {
                    Some(&(r, _)) => {
                        *next += 1;
                        if seen[r] != mark {
                            seen[r] = mark;
                            stack.push((r, 0));
                        }
                    }
                    None => {
                        out.push(*i);
                        stack.pop();
                    }
                }
            }
        }
        out
    }

    pub fn solve(&self, b: &[f64]) -> Vec<f64> {
        let mut left = b.to_vec();
        let mut y: Vec<f64> = Vec::with_capacity(b.len());
        for (&row, below) in self.rows.iter().zip(&self.lower) {
            let v = left[row];
            y.push(v);
            below.iter().for_each(|&(i, l)| left[i] -= l * v);
        }
        let mut x = vec![0.0; b.len()];
        for k in (0..b.len()).rev() {
            let v = y[k] / self.pivots[k];
            x[self.columns[k]] = v;
            self.upper[k].iter().for_each(|&(s, u)| y[s] -= u * v);
        }
        x
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Advection against diffusion on a square grid, one side held by
    /// multipliers and two unknowns tied together.
    fn grid(side: usize, pull: f64) -> Csr {
        let at = |i: usize, j: usize| i * side + j;
        let mut t = Vec::new();
        for i in 0..side {
            for j in 0..side {
                let mut link = |to: usize, drift: f64| {
                    let from = at(i, j);
                    t.extend([
                        (from, from, 1.0),
                        (from, to, -1.0 + drift),
                        (to, to, 1.0),
                        (to, from, -1.0 - drift),
                    ]);
                };
                if i + 1 < side {
                    link(at(i + 1, j), pull);
                }
                if j + 1 < side {
                    link(at(i, j + 1), 0.3 * pull);
                }
            }
        }
        let n = side * side;
        for j in 0..side {
            t.extend([(n + j, at(0, j), 1.0), (at(0, j), n + j, 1.0)]);
        }
        let last = n + side;
        for (u, c) in [(at(side - 1, 0), 1.0), (at(side - 1, side - 1), -1.0)] {
            t.extend([(last, u, c), (u, last, c)]);
        }
        Csr::from_triplets(last + 1, &t)
    }

    #[test]
    fn unsymmetric_systems_with_multipliers_are_solved() {
        for pull in [0.0, 0.4, 3.0, 40.0] {
            let a = grid(9, pull);
            let Ok(lu) = Lu::new(&a).unwrap() else { panic!("singular for {pull}") };
            let wanted: Vec<f64> = (0..a.len()).map(|i| 1.0 + (i * i % 17) as f64).collect();
            let x = lu.solve(&a.multiply(&wanted));
            let gap = x.iter().zip(&wanted).fold(0.0, |m: f64, (x, w)| m.max((x - w).abs()));
            assert!(gap < 1e-9, "{pull}: {gap:e}");
        }
    }

    #[test]
    fn a_singular_matrix_names_an_unknown() {
        // No row holds the level of the unknowns 0 and 1.
        let t = [(0, 0, 1.0), (0, 1, -1.0), (1, 0, -1.0), (1, 1, 1.0), (2, 2, 1.0)];
        let Err(Singular(at)) = Lu::new(&Csr::from_triplets(3, &t)).unwrap() else { panic!("solved") };
        assert!(at < 2);
        assert!(Lu::new(&Csr::from_triplets(1, &[(0, 0, f64::NAN)])).unwrap().is_err());
    }
}
