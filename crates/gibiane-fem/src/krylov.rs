//! `KRES` and `RESO ITER`: Krylov solvers, independent of the factorisation.
//!
//! Conditions on a single unknown are eliminated, which leaves a symmetric
//! positive definite system for the preconditioned conjugate gradient. Other
//! linear relations keep their multipliers: GMRES or BiCGSTAB then solve the
//! saddle point problem.

use crate::balance::Balanced;
use crate::fluid::check_level;
use crate::solve::{System, is_unsymmetric};
use crate::sparse::Csr;
use gibiane_core::matrix::MULTIPLIER;
use gibiane_core::{Error, NodeField, NodeStore, Result, Stiffness};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    /// Conjugate gradient, or GMRES when the matrix is not positive definite.
    Automatic,
    ConjugateGradient,
    Gmres,
    BiCgStab,
}

#[derive(Clone, Copy, Debug)]
pub struct Iterative {
    pub method: Method,
    /// Residual relative to the second member, both scaled by the diagonal.
    pub tolerance: f64,
    pub max_iterations: Option<usize>,
}

impl Default for Iterative {
    fn default() -> Self {
        Self { method: Method::Automatic, tolerance: 1e-12, max_iterations: None }
    }
}

/// Krylov vectors kept before GMRES restarts.
const RESTART: usize = 200;

/// Solves `K x = f` for each second member. Also returns the iterations made.
pub fn solve_iterative(
    nodes: &NodeStore,
    matrix: &Stiffness,
    loads: &[&NodeField],
    options: Iterative,
    ignore_foreign: bool,
) -> Result<(Vec<NodeField>, usize)> {
    if !(options.tolerance > 0.0 && options.tolerance < 1.0) {
        return Err(Error::value("precision du solveur iteratif hors de ]0, 1["));
    }
    for load in loads {
        check_level(nodes, &[matrix], matrix.constraints(), Some(load))?;
    }
    if matrix.elements().any(|b| b.dofs.iter().any(|d| d.1 == "PI")) {
        return Err(Error::unsupported("solveur iteratif d'un modele LIQUIDE : employer RESO"));
    }
    let mut options = options;
    let (system, elements) = if is_unsymmetric(matrix, "resolution")? {
        match options.method {
            Method::Automatic => options.method = Method::Gmres,
            Method::ConjugateGradient => {
                return Err(Error::unsupported(
                    "gradient conjugue d'une matrice non symetrique (comme celle de SORET) : essayer GMRES",
                ));
            }
            _ => {}
        }
        System::unsymmetric(matrix)?
    } else {
        let (system, [elements]) = System::new(matrix, [matrix])?;
        (system, elements)
    };
    let a = system.matrix(elements)?;
    system.check_resonance(nodes, &a)?;
    let a = Balanced::new(&a, &a.equilibration());
    let reduced = Reduced::new(&a.a, &system)?;
    let mut iterations = 0;
    let solutions = loads
        .iter()
        .map(|load| {
            let x = a.solve_in_range(&system.second_member(load, ignore_foreign)?, |rhs| {
                let (x, count) = reduced.solve(&a.a, rhs, options).map_err(|failure| match failure {
                    Failure::Singular(at) => system.singular(nodes, reduced.free[at]),
                    Failure::Indefinite => Error::value(
                        "gradient conjugue : la matrice n'est pas definie positive (essayer GMRES)",
                    ),
                    Failure::Stalled(residual) => Error::value(format!(
                        "solveur iteratif : pas de convergence, residu relatif {residual:.1e}"
                    )),
                })?;
                iterations += count;
                Ok(x)
            })?;
            system.field(&x)
        })
        .collect::<Result<_>>()?;
    Ok((solutions, iterations))
}

enum Failure {
    /// No diagonal term at this row.
    Singular(usize),
    Indefinite,
    /// Residual left after the last iteration allowed.
    Stalled(f64),
}

/// The system without the conditions on a single unknown.
struct Reduced {
    /// `(multiplier, unknown, coefficient)`
    pinned: Vec<(usize, usize, f64)>,
    /// Rows `coefficient x = value` alone.
    alone: Vec<(usize, f64)>,
    free: Vec<usize>,
    /// Scaled matrix of the free unknowns, unit diagonal but for multipliers.
    a: Csr,
    scale: Vec<f64>,
    /// Whether each free unknown is a multiplier.
    dual: Vec<bool>,
}

impl Reduced {
    fn new(a: &Csr, system: &System) -> Result<Self> {
        let multiplier: Vec<bool> = system.names().map(|n| n == MULTIPLIER).collect();
        let (mut pinned, mut alone) = (Vec::new(), Vec::new());
        let mut kept = vec![true; a.len()];
        for i in (0..a.len()).filter(|&i| multiplier[i]) {
            let mut terms = a.row(i).filter(|t| t.1 != 0.0);
            let (first, second) = (terms.next(), terms.next());
            match (first, second) {
                (Some((j, v)), None) if j == i => {
                    alone.push((i, v));
                    kept[i] = false;
                }
                (Some((j, v)), None) => {
                    pinned.push((i, j, v));
                    kept[i] = false;
                    kept[j] = false;
                }
                _ => {}
            }
        }
        let free: Vec<usize> = (0..a.len()).filter(|&i| kept[i]).collect();
        let mut rank = vec![usize::MAX; a.len()];
        free.iter().enumerate().for_each(|(r, &i)| rank[i] = r);
        let dual: Vec<bool> = free.iter().map(|&i| multiplier[i]).collect();
        let diagonal = |i: usize| a.row(i).find(|t| t.0 == i).map_or(0.0, |t| t.1.abs());
        let mut size: Vec<f64> = free.iter().map(|&i| diagonal(i)).collect();
        if system.is_harmonic() {
            // The diagonal nearly vanishes at a resonance, where the damping rules.
            for (size, &i) in size.iter_mut().zip(&free).filter(|(_, i)| !multiplier[**i]) {
                let near = a.row(i).filter(|t| kept[t.0] && !multiplier[t.0]);
                *size = near.fold(*size, |m, t| m.max(t.1.abs()));
            }
        }
        // A multiplier is measured by the flexibility its condition works on.
        for (r, &i) in free.iter().enumerate().filter(|(r, _)| dual[*r]) {
            size[r] = a
                .row(i)
                .filter(|t| kept[t.0] && size[rank[t.0]] > 0.0 && !multiplier[t.0])
                .map(|(j, v)| v * v / size[rank[j]])
                .sum();
        }
        let scale: Vec<f64> = size.iter().map(|s| if *s > 0.0 { 1.0 / s.sqrt() } else { 0.0 }).collect();
        let mut triplets = Vec::new();
        for (r, &i) in free.iter().enumerate() {
            let near = a.row(i).filter(|t| kept[t.0]);
            triplets.extend(near.map(|(j, v)| (r, rank[j], scale[r] * v * scale[rank[j]])));
        }
        Ok(Self { pinned, alone, a: Csr::from_triplets(free.len(), &triplets), free, scale, dual })
    }

    /// Solution and iterations made. It is not finite where numbers overflowed.
    fn solve(&self, a: &Csr, rhs: &[f64], options: Iterative) -> Result<(Vec<f64>, usize), Failure> {
        let mut x = vec![0.0; a.len()];
        self.alone.iter().for_each(|&(i, v)| x[i] = rhs[i] / v);
        self.pinned.iter().for_each(|&(i, j, v)| x[j] = rhs[i] / v);
        let mut iterations = 0;
        if !self.free.is_empty() {
            if let Some(at) = self.scale.iter().position(|s| *s == 0.0) {
                return Err(Failure::Singular(at));
            }
            let left = a.residual(rhs, &x);
            if left.iter().any(|v| !v.is_finite()) {
                return Ok((left, 0));
            }
            let mut b: Vec<f64> = self.free.iter().zip(&self.scale).map(|(&i, s)| s * left[i]).collect();
            // Near 1, so that the squares in the norms neither overflow nor vanish.
            // A power of two changes no rounding.
            let largest = b.iter().fold(f64::MIN_POSITIVE, |m, v| m.max(v.abs()));
            let unit = f64::from_bits(largest.to_bits() & f64::INFINITY.to_bits());
            b.iter_mut().for_each(|v| *v /= unit);
            let (y, count) = self.krylov(&b, options)?;
            iterations = count;
            self.free.iter().zip(y.iter().zip(&self.scale)).for_each(|(&i, (y, s))| x[i] = y * unit * s);
        }
        // The multipliers close the rows of the unknowns they pin.
        let left = a.residual(rhs, &x);
        self.pinned.iter().for_each(|&(i, j, v)| x[i] = left[j] / v);
        Ok((x, iterations))
    }

    fn krylov(&self, b: &[f64], options: Iterative) -> Result<(Vec<f64>, usize), Failure> {
        let Iterative { method, tolerance, max_iterations } = options;
        let limit = max_iterations.unwrap_or(20 * b.len() + 1000);
        let saddle = self.dual.contains(&true);
        match method {
            Method::ConjugateGradient if saddle => Err(Failure::Indefinite),
            Method::ConjugateGradient => self.conjugate_gradient(b, tolerance, limit),
            Method::Gmres => self.gmres(b, tolerance, limit),
            Method::BiCgStab => self.bicgstab(b, tolerance, limit),
            Method::Automatic if saddle => self.gmres(b, tolerance, limit),
            Method::Automatic => match self.conjugate_gradient(b, tolerance, limit) {
                Err(Failure::Indefinite) => self.gmres(b, tolerance, limit),
                other => other,
            },
        }
    }

    /// Symmetric Gauss-Seidel on the stiffness, identity on the multipliers:
    /// positive definite in both cases.
    fn precondition(&self, r: &[f64]) -> Vec<f64> {
        let mut y = r.to_vec();
        let coupled = |i: usize, j: usize| !self.dual[i] && !self.dual[j];
        for i in 0..y.len() {
            let below = self.a.row(i).take_while(|t| t.0 < i).filter(|t| coupled(i, t.0));
            y[i] -= below.map(|(j, v)| v * y[j]).sum::<f64>();
        }
        for i in (0..y.len()).rev() {
            let above = self.a.row(i).filter(|t| t.0 > i && coupled(i, t.0));
            y[i] -= above.map(|(j, v)| v * y[j]).sum::<f64>();
        }
        y
    }

    fn conjugate_gradient(&self, b: &[f64], tolerance: f64, limit: usize) -> Outcome {
        let target = Target::new(self, b, tolerance);
        let mut x = vec![0.0; b.len()];
        let mut done = 0;
        // Restarted from the true residual when the recurrence has drifted.
        while let Some(mut r) = target.left(&x, done, limit)? {
            let mut z = self.precondition(&r);
            let mut p = z.clone();
            let mut rz = dot(&r, &z);
            while done < limit {
                let ap = self.a.multiply(&p);
                let curvature = dot(&p, &ap);
                if curvature <= 0.0 {
                    return Err(Failure::Indefinite);
                }
                let step = rz / curvature;
                axpy(&mut x, step, &p);
                axpy(&mut r, -step, &ap);
                done += 1;
                if norm(&r) <= target.threshold {
                    break;
                }
                z = self.precondition(&r);
                let next = dot(&r, &z);
                let beta = next / rz;
                rz = next;
                p.iter_mut().zip(&z).for_each(|(p, z)| *p = z + beta * *p);
            }
        }
        Ok((x, done))
    }

    /// Right-preconditioned, so that the residual it minimises is the true one.
    fn gmres(&self, b: &[f64], tolerance: f64, limit: usize) -> Outcome {
        let target = Target::new(self, b, tolerance);
        let mut x = vec![0.0; b.len()];
        let mut done = 0;
        while let Some(mut r) = target.left(&x, done, limit)? {
            let size = norm(&r);
            r.iter_mut().for_each(|v| *v /= size);
            let mut basis = vec![r];
            // Columns of the triangular factor, rotations, reduced second member.
            let mut upper: Vec<Vec<f64>> = Vec::new();
            let mut rotations: Vec<(f64, f64)> = Vec::new();
            let mut g = vec![size];
            while upper.len() < RESTART.min(b.len()) && done < limit {
                let k = upper.len();
                let mut w = self.a.multiply(&self.precondition(&basis[k]));
                let before = norm(&w);
                let mut h = vec![0.0; k + 1];
                for _ in 0..2 {
                    for (h, v) in h.iter_mut().zip(&basis) {
                        let c = dot(&w, v);
                        *h += c;
                        axpy(&mut w, -c, v);
                    }
                }
                let after = norm(&w);
                for (i, &(c, s)) in rotations.iter().enumerate() {
                    (h[i], h[i + 1]) = (c * h[i] + s * h[i + 1], c * h[i + 1] - s * h[i]);
                }
                let length = h[k].hypot(after);
                if length == 0.0 {
                    break;
                }
                let (c, s) = (h[k] / length, after / length);
                h[k] = length;
                rotations.push((c, s));
                upper.push(h);
                g.push(-s * g[k]);
                g[k] *= c;
                done += 1;
                if g[k + 1].abs() <= target.threshold || after <= 1e-15 * before {
                    break;
                }
                w.iter_mut().for_each(|v| *v /= after);
                basis.push(w);
            }
            let mut y = g[..upper.len()].to_vec();
            for i in (0..y.len()).rev() {
                y[i] /= upper[i][i];
                let yi = y[i];
                y[..i].iter_mut().zip(&upper[i]).for_each(|(y, h)| *y -= h * yi);
            }
            let mut z = vec![0.0; b.len()];
            y.iter().zip(&basis).for_each(|(y, v)| axpy(&mut z, *y, v));
            if y.is_empty() {
                return Err(Failure::Stalled(size / target.size));
            }
            axpy(&mut x, 1.0, &self.precondition(&z));
        }
        Ok((x, done))
    }

    fn bicgstab(&self, b: &[f64], tolerance: f64, limit: usize) -> Outcome {
        let target = Target::new(self, b, tolerance);
        let mut x = vec![0.0; b.len()];
        let mut done = 0;
        while let Some(mut r) = target.left(&x, done, limit)? {
            let shadow = r.clone();
            let mut p = r.clone();
            let mut rho = dot(&shadow, &r);
            while done < limit {
                done += 1;
                let direction = self.precondition(&p);
                let v = self.a.multiply(&direction);
                let alpha = rho / dot(&shadow, &v);
                if !alpha.is_finite() {
                    break;
                }
                axpy(&mut x, alpha, &direction);
                axpy(&mut r, -alpha, &v);
                let direction = self.precondition(&r);
                let t = self.a.multiply(&direction);
                let omega = dot(&t, &r) / dot(&t, &t);
                if !omega.is_finite() {
                    break;
                }
                axpy(&mut x, omega, &direction);
                axpy(&mut r, -omega, &t);
                let next = dot(&shadow, &r);
                // A breakdown starts over from the residual reached.
                if norm(&r) <= target.threshold || omega == 0.0 || next.abs() <= 1e-30 * rho.abs() {
                    break;
                }
                let beta = next / rho * alpha / omega;
                rho = next;
                for ((p, r), v) in p.iter_mut().zip(&r).zip(&v) {
                    *p = r + beta * (*p - omega * v);
                }
            }
        }
        Ok((x, done))
    }
}

type Outcome = Result<(Vec<f64>, usize), Failure>;

/// When to stop, judged on the true residual.
struct Target<'a> {
    a: &'a Csr,
    b: &'a [f64],
    size: f64,
    threshold: f64,
    best: std::cell::Cell<f64>,
}

impl<'a> Target<'a> {
    fn new(system: &'a Reduced, b: &'a [f64], tolerance: f64) -> Self {
        let size = norm(b);
        Self { a: &system.a, b, size, threshold: tolerance * size, best: f64::INFINITY.into() }
    }

    /// Residual to reduce further, or `None` once converged. Rounding sets a
    /// floor: within a factor 100 of the target, a stalled residual is accepted.
    fn left(&self, x: &[f64], done: usize, limit: usize) -> Result<Option<Vec<f64>>, Failure> {
        let r = self.a.residual(self.b, x);
        let size = norm(&r);
        if size <= self.threshold * 1.01 {
            return Ok(None);
        }
        let stalled = size > 0.5 * self.best.get();
        if stalled && size <= 100.0 * self.threshold {
            return Ok(None);
        }
        if done >= limit || size.is_nan() {
            return Err(Failure::Stalled(size / self.size));
        }
        self.best.set(size.min(self.best.get()));
        Ok(Some(r))
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    y.iter_mut().zip(x).for_each(|(y, x)| *y += a * x);
}
