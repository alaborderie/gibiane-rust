//! `IMPE`: linear damped harmonic response, solved as one real system.
//!
//! Convention of the CEA dynamics course (D. Combescure, "Elements de dynamique
//! des structures", 2006): load `F = Fr cos(wt) + Fi sin(wt)`, response
//! `U = Ur cos(wt) + Ui sin(wt)`, with `w` in rad/s and
//!
//! ```text
//! [ K - w2 M     w C    ] [Ur]   [Fr]
//! [  - w C     K - w2 M ] [Ui] = [Fi]
//! ```
//!
//! `Ur` sits on `UX, UY, ...` and `Ui` on `IUX, IUY, ...`. `RESO` factorises
//! symmetric matrices only, so `solve` negates the imaginary equations, which
//! makes this system symmetric without changing its solution.

use crate::solve::need_symmetric;
use crate::wide::Wide;
use gibiane_core::matrix::{ElementBlock, imaginary_of};
use gibiane_core::{Constraint, Error, NodeStore, Result, StiffBlock, Stiffness, StiffnessKind};
use std::rc::Rc;

/// What a real matrix stands for in the harmonic system.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Part {
    Stiffness,
    Mass,
    Damping,
}

/// Impedance of `matrix` at the angular frequency `omega` (rad/s), on the real
/// and imaginary unknowns. Blockings are only accepted with a stiffness, and
/// those of the imaginary unknowns get multiplier nodes of their own.
pub fn impedance(nodes: &mut NodeStore, matrix: &Stiffness, part: Part, omega: f64) -> Result<Stiffness> {
    if !(omega.is_finite() && omega >= 0.0) {
        return Err(Error::value(format!("IMPE : pulsation {omega} negative ou non finie")));
    }
    // Real diagonal, coupling above and below, as factors of the given matrix.
    // The square of `omega` may leave the range that its product with a mass is in.
    let (one, w) = (Wide::from(1.0), Wide::from(omega));
    let (diagonal, above, below, kind) = match part {
        Part::Stiffness => (one, 0.0, 0.0, StiffnessKind::Stiffness),
        Part::Mass => (-(w * w), 0.0, 0.0, StiffnessKind::Mass),
        Part::Damping => (Wide::ZERO, omega, -omega, StiffnessKind::Damping),
    };
    if part != Part::Stiffness && matrix.constraints().next().is_some() {
        return Err(Error::value("IMPE : une matrice avec blocages n'est admise qu'avec 'RAIDEUR'"));
    }
    // Here, as the scaled terms below no longer tell what was given.
    need_symmetric(matrix, "IMPE")?;
    let mut blocks = Vec::new();
    for block in matrix.elements() {
        block.check()?;
        let given = block.data();
        if given.iter().any(|v| !v.is_finite()) {
            return Err(Error::value("IMPE : la matrice contient des termes non finis"));
        }
        let size = block.dofs.len();
        let mut dofs = block.dofs.clone();
        for &(node, name) in &block.dofs {
            dofs.push((node, imaginary(name)?));
        }
        let mut data = vec![0.0; 4 * size * size * block.support.len()];
        for (elem, out) in given.chunks_exact(size * size).zip(data.chunks_exact_mut(4 * size * size)) {
            for r in 0..size {
                for c in 0..size {
                    let v = elem[r * size + c];
                    let (low, high) = (r * 2 * size + c, (r + size) * 2 * size + c);
                    let own = (diagonal * v.into()).value();
                    (out[low], out[high + size]) = (own, own);
                    (out[low + size], out[high]) = (above * v, below * v);
                }
            }
        }
        if data.iter().any(|v| !v.is_finite()) {
            return Err(Error::value(
                "IMPE : un terme du produit par la pulsation depasse le plus grand reel",
            ));
        }
        let support = block.support.clone();
        let part = ElementBlock { pole: block.pole, ..ElementBlock::computed(support, dofs, data) };
        blocks.push(Rc::new(StiffBlock::Elements(part)));
    }
    let real: Vec<Constraint> = matrix.constraints().cloned().collect();
    if !real.is_empty() {
        nodes.reserve(real.len())?;
        let mut copies = Vec::with_capacity(real.len());
        for bound in &real {
            let mut terms = Vec::with_capacity(bound.terms.len());
            for &(node, name, coef) in &bound.terms {
                terms.push((node, imaginary(name)?, coef));
            }
            let multiplier = nodes.add(nodes.xyz(bound.multiplier), nodes.density(bound.multiplier))?;
            copies.push(Constraint { sense: bound.sense, multiplier, terms });
        }
        blocks.push(Rc::new(StiffBlock::Constraints(real)));
        blocks.push(Rc::new(StiffBlock::Constraints(copies)));
    }
    if blocks.is_empty() {
        return Err(Error::operand("IMPE : RIGIDITE vide"));
    }
    Ok(Stiffness { blocks, kind })
}

fn imaginary(name: &str) -> Result<&'static str> {
    imaginary_of(name).ok_or_else(|| {
        Error::value(format!(
            "IMPE : inconnue {name} sans partie imaginaire (deplacements, rotations et inconnues d'un LIQUIDE seuls)"
        ))
    })
}
