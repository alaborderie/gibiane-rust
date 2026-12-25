//! Generalized plane strain (`OPTI MODE PLAN GENE`).
//!
//! The section moves along Z as a rigid plane: at the height `z`, a point
//! `(x, y)` goes up by `z (UZ + (y - y0) RX - (x - x0) RY)`, where `UZ`, `RX` and
//! `RY` belong to the support point `(x0, y0)` alone. They are an extension and
//! two curvatures, per unit of height, and `RX`, `RY` turn the section by the
//! right-hand rule. The virtual work of `FZ`, `MX` and `MY` on them balances
//! the resultant and the moments of `SMZZ` about that point.

use crate::material::Tensor;
use crate::shape::GaussPoint;
use gibiane_core::{Error, Model, NodeId, NodeStore, Result};

/// Unknowns of the support point, in the order of [`columns`].
pub const UNKNOWNS: [&str; 3] = ["UZ", "RX", "RY"];

/// Position of each integration point relative to the support point.
pub fn place(nodes: &NodeStore, pole: NodeId, elem: &[NodeId], points: &mut [GaussPoint]) {
    let [x0, y0, _] = nodes.xyz(pole);
    for p in points {
        p.arm = [0.0; 2];
        for (n, &node) in p.n.iter().zip(elem) {
            let [x, y, _] = nodes.xyz(node);
            p.arm[0] += n * (x - x0);
            p.arm[1] += n * (y - y0);
        }
    }
}

/// Strain that each unknown of the support point adds at an integration point.
pub fn columns(p: &GaussPoint) -> [Tensor; 3] {
    let [x, y] = p.arm;
    [1.0, y, -x].map(|zz| [0.0, 0.0, zz, 0.0, 0.0, 0.0])
}

/// Refuses `what` for a model whose section moves as a whole.
pub fn refuse(model: &Model, what: &str) -> Result<()> {
    if model.zones.iter().any(|z| z.space.pole().is_some()) {
        return Err(Error::unsupported(format!("{what} en mode PLAN GENE")));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::shape::gauss_points;
    use gibiane_core::{ElemKind, Space};

    #[test]
    fn a_point_off_the_support_stretches_by_the_two_curvatures() {
        let mut nodes = NodeStore::default();
        let [a, b, c, pole] = [[1.0, 2.0], [4.0, 2.0], [1.0, 5.0], [5.0, 7.0]]
            .map(|[x, y]| nodes.add([x, y, 0.0], 1.0).unwrap());
        let space = Space::GeneralizedPlaneStrain(Some(pole));
        let rule = [([1.0 / 3.0, 1.0 / 3.0, 0.0], 0.5)];
        let points = gauss_points(ElemKind::Tri3, &rule, &nodes, &[a, b, c], space).unwrap();
        // One point, at the centroid (2, 3).
        let zz: Vec<f64> = columns(&points[0]).iter().map(|c| c[2]).collect();
        for (got, wanted) in zz.iter().zip([1.0, -4.0, 3.0]) {
            assert!((got - wanted).abs() < 1e-14, "{zz:?}");
        }
    }
}
