//! Shape functions, quadrature and isoparametric geometry.

use crate::model_error;
use gibiane_core::{ElemKind, ModelZone, NodeId, NodeStore, Physics, Result, Space};

/// Reference coordinates and weight of an integration point.
pub type RulePoint = ([f64; 3], f64);

/// Integration point mapped onto a real element.
pub struct GaussPoint {
    pub n: Vec<f64>,
    /// Gradient of each shape function in global coordinates. On a line or a
    /// surface embedded in a larger space it is the tangential gradient.
    pub grad: Vec<[f64; 3]>,
    /// Quadrature weight times length, area or volume measure, and times the
    /// circumference in an axisymmetric calculation.
    pub weight: f64,
    /// Distance to the axis of revolution (the X coordinate).
    pub radius: f64,
    /// Position relative to the support point of a generalized plane strain.
    pub arm: [f64; 2],
    /// What the mean dilatation of the element adds to each normal strain, per
    /// unknown. Empty for a standard element: see `element::strain_points`.
    pub dilatation: Vec<f64>,
}

/// Values and reference derivatives of the shape functions.
pub fn shape(kind: ElemKind, [r, s, t]: [f64; 3]) -> Result<(Vec<f64>, Vec<[f64; 3]>)> {
    let tri = [1.0 - r - s, r, s];
    const TRI_D: [[f64; 2]; 3] = [[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]];
    Ok(match kind {
        ElemKind::Poi1 => (vec![1.0], vec![[0.0; 3]]),
        ElemKind::Seg2 => (vec![0.5 * (1.0 - r), 0.5 * (1.0 + r)], vec![[-0.5, 0.0, 0.0], [0.5, 0.0, 0.0]]),
        ElemKind::Seg3 => (
            vec![0.5 * r * (r - 1.0), 1.0 - r * r, 0.5 * r * (r + 1.0)],
            vec![[r - 0.5, 0.0, 0.0], [-2.0 * r, 0.0, 0.0], [r + 0.5, 0.0, 0.0]],
        ),
        ElemKind::Tri3 => (tri.to_vec(), TRI_D.iter().map(|d| [d[0], d[1], 0.0]).collect()),
        ElemKind::Tri6 => {
            let (mut n, mut d) = (Vec::with_capacity(6), Vec::with_capacity(6));
            for i in 0..3 {
                let j = (i + 1) % 3;
                n.push(tri[i] * (2.0 * tri[i] - 1.0));
                d.push([0, 1, 2].map(|k| if k < 2 { (4.0 * tri[i] - 1.0) * TRI_D[i][k] } else { 0.0 }));
                n.push(4.0 * tri[i] * tri[j]);
                d.push(
                    [0, 1, 2].map(|k| {
                        if k < 2 { 4.0 * (TRI_D[i][k] * tri[j] + tri[i] * TRI_D[j][k]) } else { 0.0 }
                    }),
                );
            }
            (n, d)
        }
        ElemKind::Qua4 => QUAD
            .iter()
            .map(|&[a, b]| {
                let (p, q) = (1.0 + a * r, 1.0 + b * s);
                (0.25 * p * q, [0.25 * a * q, 0.25 * b * p, 0.0])
            })
            .unzip(),
        ElemKind::Qua8 => {
            const MID: [[f64; 2]; 4] = [[0.0, -1.0], [1.0, 0.0], [0.0, 1.0], [-1.0, 0.0]];
            let (mut n, mut d) = (Vec::with_capacity(8), Vec::with_capacity(8));
            for (&[a, b], &[c, e]) in QUAD.iter().zip(&MID) {
                let (p, q, m) = (1.0 + a * r, 1.0 + b * s, a * r + b * s - 1.0);
                n.push(0.25 * p * q * m);
                d.push([0.25 * a * q * (m + p), 0.25 * b * p * (m + q), 0.0]);
                if c == 0.0 {
                    let q = 1.0 + e * s;
                    n.push(0.5 * (1.0 - r * r) * q);
                    d.push([-r * q, 0.5 * e * (1.0 - r * r), 0.0]);
                } else {
                    let p = 1.0 + c * r;
                    n.push(0.5 * (1.0 - s * s) * p);
                    d.push([0.5 * c * (1.0 - s * s), -s * p, 0.0]);
                }
            }
            (n, d)
        }
        ElemKind::Tet4 => (
            vec![1.0 - r - s - t, r, s, t],
            vec![[-1.0, -1.0, -1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        ),
        ElemKind::Te10 => {
            const D: [[f64; 3]; 4] = [[-1.0, -1.0, -1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            let l = [1.0 - r - s - t, r, s, t];
            [[0, 0], [0, 1], [1, 1], [1, 2], [2, 2], [2, 0], [0, 3], [1, 3], [2, 3], [3, 3]]
                .iter()
                .map(|&[i, j]| {
                    if i == j {
                        (l[i] * (2.0 * l[i] - 1.0), D[i].map(|d| (4.0 * l[i] - 1.0) * d))
                    } else {
                        (4.0 * l[i] * l[j], [0, 1, 2].map(|k| 4.0 * (D[i][k] * l[j] + l[i] * D[j][k])))
                    }
                })
                .unzip()
        }
        ElemKind::Pri6 => [-1.0, 1.0]
            .iter()
            .flat_map(|&c| (0..3).map(move |i| (c, i)))
            .map(|(c, i)| {
                let h = 0.5 * (1.0 + c * t);
                (tri[i] * h, [TRI_D[i][0] * h, TRI_D[i][1] * h, 0.5 * c * tri[i]])
            })
            .unzip(),
        ElemKind::Cub8 => [-1.0, 1.0]
            .iter()
            .flat_map(|&c| QUAD.iter().map(move |&[a, b]| (a, b, c)))
            .map(|(a, b, c)| {
                let (p, q, h) = (1.0 + a * r, 1.0 + b * s, 1.0 + c * t);
                (0.125 * p * q * h, [0.125 * a * q * h, 0.125 * b * p * h, 0.125 * c * p * q])
            })
            .unzip(),
        // Serendipity functions, one per node of the cube.
        ElemKind::Cu20 => CUBE
            .iter()
            .map(|node| {
                let x = [r, s, t];
                // One factor per axis and its derivative: a bubble across the
                // middle of an edge, a linear function elsewhere.
                let factor = |k: usize| {
                    if node[k] == 0.0 {
                        (1.0 - x[k] * x[k], -2.0 * x[k])
                    } else {
                        (1.0 + node[k] * x[k], node[k])
                    }
                };
                let f = [factor(0), factor(1), factor(2)];
                let product = f[0].0 * f[1].0 * f[2].0;
                let slope = [f[0].1 * f[1].0 * f[2].0, f[0].0 * f[1].1 * f[2].0, f[0].0 * f[1].0 * f[2].1];
                if node.contains(&0.0) {
                    (0.25 * product, slope.map(|v| 0.25 * v))
                } else {
                    let m = node.iter().zip(x).map(|(a, x)| a * x).sum::<f64>() - 2.0;
                    (0.125 * product * m, [0, 1, 2].map(|k| 0.125 * (slope[k] * m + product * node[k])))
                }
            })
            .unzip(),
        // Rational functions, linear on the triangular faces: the section at
        // height t is the square |r|, |s| <= 1 - t.
        ElemKind::Pyr5 => {
            let height = 1.0 - t;
            let (x, y) = if height > 0.0 { (r / height, s / height) } else { (0.0, 0.0) };
            let (mut n, mut d): (Vec<f64>, Vec<[f64; 3]>) = QUAD
                .iter()
                .map(|&[a, b]| {
                    let value = 0.25 * height * (1.0 + a * x) * (1.0 + b * y);
                    let slope = [a * (1.0 + b * y), b * (1.0 + a * x), a * b * x * y - 1.0];
                    (value, slope.map(|v| 0.25 * v))
                })
                .unzip();
            n.push(t);
            d.push([0.0, 0.0, 1.0]);
            (n, d)
        }
        _ => {
            return Err(gibiane_core::Error::unsupported(format!(
                "element fini {} : pas de fonctions de forme",
                kind.name()
            )));
        }
    })
}

const QUAD: [[f64; 2]; 4] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];

/// Nodes of the reference CU20.
const CUBE: [[f64; 3]; 20] = [
    [-1.0, -1.0, -1.0],
    [0.0, -1.0, -1.0],
    [1.0, -1.0, -1.0],
    [1.0, 0.0, -1.0],
    [1.0, 1.0, -1.0],
    [0.0, 1.0, -1.0],
    [-1.0, 1.0, -1.0],
    [-1.0, 0.0, -1.0],
    [-1.0, -1.0, 0.0],
    [1.0, -1.0, 0.0],
    [1.0, 1.0, 0.0],
    [-1.0, 1.0, 0.0],
    [-1.0, -1.0, 1.0],
    [0.0, -1.0, 1.0],
    [1.0, -1.0, 1.0],
    [1.0, 0.0, 1.0],
    [1.0, 1.0, 1.0],
    [0.0, 1.0, 1.0],
    [-1.0, 1.0, 1.0],
    [-1.0, 0.0, 1.0],
];

/// Nodes of the reference TE10.
pub const TETRAHEDRON: [[f64; 3]; 10] = [
    [0.0, 0.0, 0.0],
    [0.5, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [0.5, 0.5, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.5, 0.0],
    [0.0, 0.0, 0.5],
    [0.5, 0.0, 0.5],
    [0.0, 0.5, 0.5],
    [0.0, 0.0, 1.0],
];

/// Points and weights that integrate the stiffness of a parallelogram-shaped
/// element exactly.
pub fn quadrature(kind: ElemKind) -> Vec<RulePoint> {
    let g2: &[(f64, f64)] = &[(-1.0 / 3f64.sqrt(), 1.0), (1.0 / 3f64.sqrt(), 1.0)];
    let g3: &[(f64, f64)] = &[(-0.6f64.sqrt(), 5.0 / 9.0), (0.0, 8.0 / 9.0), (0.6f64.sqrt(), 5.0 / 9.0)];
    let square = |g: &[(f64, f64)]| -> Vec<RulePoint> {
        g.iter().flat_map(|&(s, w)| g.iter().map(move |&(r, v)| ([r, s, 0.0], v * w))).collect()
    };
    let cube = |g: &[(f64, f64)]| -> Vec<RulePoint> {
        g.iter()
            .flat_map(|&(t, w)| square(g).into_iter().map(move |([r, s, _], v)| ([r, s, t], v * w)))
            .collect()
    };
    let third = 1.0 / 3.0;
    // Interior points, so that none falls on an axis of revolution.
    let (near, far) = (1.0 / 6.0, 2.0 / 3.0);
    let tri3: Vec<_> =
        [[near, near], [far, near], [near, far]].iter().map(|&[r, s]| ([r, s, 0.0], near)).collect();
    match kind {
        ElemKind::Poi1 => vec![([0.0; 3], 1.0)],
        ElemKind::Seg2 => g2.iter().map(|&(r, w)| ([r, 0.0, 0.0], w)).collect(),
        ElemKind::Seg3 => g3.iter().map(|&(r, w)| ([r, 0.0, 0.0], w)).collect(),
        ElemKind::Tri3 => vec![([third, third, 0.0], 0.5)],
        ElemKind::Tri6 => tri3,
        ElemKind::Qua4 => square(g2),
        ElemKind::Qua8 => square(g3),
        ElemKind::Tet4 => vec![([0.25; 3], 1.0 / 6.0)],
        ElemKind::Pri6 => {
            g2.iter().flat_map(|&(t, w)| tri3.iter().map(move |&([r, s, _], v)| ([r, s, t], v * w))).collect()
        }
        ElemKind::Pyr5 => pyramid(),
        ElemKind::Cub8 => cube(g2),
        ElemKind::Te10 => four_points(),
        ElemKind::Cu20 => cube(g3),
        // One point, for `shape` to refuse the element: no point would give zero.
        _ => vec![(centre(kind), 1.0)],
    }
}

/// Tetrahedron rule exact to degree two; point `i` is the one nearest corner `i`.
fn four_points() -> Vec<RulePoint> {
    let near = (5.0 - 5f64.sqrt()) / 20.0;
    let far = 1.0 - 3.0 * near;
    [[near; 3], [far, near, near], [near, far, near], [near, near, far]].map(|xi| (xi, 1.0 / 24.0)).to_vec()
}

/// Square sections shrink towards the apex: two-point Gauss for the weight
/// `(1 - t)^2` along the height, two by two in each section.
fn pyramid() -> Vec<RulePoint> {
    let half = (8.0f64 / 45.0).sqrt() / 2.0;
    let (h1, h2) = (2.0 / 3.0 + half, 2.0 / 3.0 - half);
    let w1 = (0.25 - h2 / 3.0) / (h1 - h2);
    let g = 1.0 / 3f64.sqrt();
    [(h1, w1), (h2, 1.0 / 3.0 - w1)]
        .iter()
        .flat_map(|&(h, w)| QUAD.iter().map(move |&[a, b]| ([a * g * h, b * g * h, 1.0 - h], w)))
        .collect()
}

/// Points that integrate products of two shape functions, and of the radius in
/// an axisymmetric calculation, on a parallelogram-shaped element.
pub fn mass_quadrature(kind: ElemKind) -> Vec<RulePoint> {
    match kind {
        ElemKind::Tri3 | ElemKind::Tri6 => {
            let root = 15f64.sqrt();
            let mut out = vec![([1.0 / 3.0, 1.0 / 3.0, 0.0], 9.0 / 80.0)];
            for sign in [-1.0, 1.0] {
                let a = (6.0 + sign * root) / 21.0;
                let w = (155.0 + sign * root) / 2400.0;
                out.extend([[a, a], [1.0 - 2.0 * a, a], [a, 1.0 - 2.0 * a]].map(|[r, s]| ([r, s, 0.0], w)));
            }
            out
        }
        ElemKind::Tet4 => four_points(),
        // Fifteen points, exact to degree five.
        ElemKind::Te10 => {
            let root = 15f64.sqrt();
            let mut out = vec![([0.25; 3], 8.0 / 405.0)];
            for sign in [-1.0, 1.0] {
                let near = (7.0 + sign * root) / 34.0;
                let far = 1.0 - 3.0 * near;
                let w = (2665.0 - sign * 14.0 * root) / 226_800.0;
                out.extend(
                    [[near; 3], [far, near, near], [near, far, near], [near, near, far]].map(|xi| (xi, w)),
                );
            }
            let a = (10.0 - 2.0 * root) / 40.0;
            let b = 0.5 - a;
            out.extend(
                [[a, a, b], [a, b, a], [b, a, a], [a, b, b], [b, a, b], [b, b, a]]
                    .map(|xi| (xi, 5.0 / 567.0)),
            );
            out
        }
        _ => quadrature(kind),
    }
}

pub fn centre(kind: ElemKind) -> [f64; 3] {
    match kind {
        ElemKind::Tri3 | ElemKind::Tri6 | ElemKind::Pri6 => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        ElemKind::Tet4 | ElemKind::Te10 => [0.25; 3],
        ElemKind::Pyr5 => [0.0, 0.0, 0.25],
        _ => [0.0; 3],
    }
}

/// Number of stiffness integration points of the elements of a zone.
pub fn stiffness_points(zone: &ModelZone) -> usize {
    stiffness_rule(zone).len()
}

/// Points carrying the strains and stresses of a zone of a model.
pub fn stiffness_rule(zone: &ModelZone) -> Vec<RulePoint> {
    match (zone.physics, zone.support.kind) {
        (Physics::Bar, ElemKind::Seg2) => vec![([0.0; 3], 2.0)],
        // Curvatures vary linearly over a DKT.
        (Physics::Dkt, _) => quadrature(ElemKind::Tri6),
        // EPZZ is linear over a section that moves as a whole, so bending
        // integrates to degree two: one point would leave a curvature free.
        (_, ElemKind::Tri3) if zone.space.pole().is_some() => quadrature(ElemKind::Tri6),
        (_, kind) => quadrature(kind),
    }
}

/// Maps every integration point of an element. Elements that fill the space of
/// the calculation must not be folded over. `elem` may end with a node that its
/// shape functions do not know, as [`ModelZone::elements`] gives it.
///
/// [`ModelZone::elements`]: gibiane_core::ModelZone::elements
pub fn gauss_points(
    kind: ElemKind,
    rule: &[RulePoint],
    nodes: &NodeStore,
    elem: &[NodeId],
    space: Space,
) -> Result<Vec<GaussPoint>> {
    let mut points =
        rule.iter().map(|&(xi, w)| map_point(kind, nodes, elem, xi, w)).collect::<Result<Vec<_>>>()?;
    let folded = kind.dim() == space.dim() && points.iter().any(|p| p.1 * points[0].1 <= 0.0);
    // Badly placed mid-side nodes can fold a quadratic solid between its
    // integration points: its nodes are checked too.
    let inside_out = |p: &(GaussPoint, f64)| -> Result<bool> {
        let at: &[[f64; 3]] = match kind {
            ElemKind::Te10 => &TETRAHEDRON,
            ElemKind::Cu20 => &CUBE,
            _ => return Ok(false),
        };
        let xyz: Vec<[f64; 3]> = elem.iter().map(|&e| nodes.xyz(e)).collect();
        for &xi in at {
            let [a, b, c] = tangents(&xyz, &shape(kind, xi)?.1);
            let det = gibiane_core::mesh::dot(a, gibiane_core::mesh::cross(b, c));
            // Zero at a corner is legitimate: quarter-point elements.
            if det * p.1.signum() < -1e-9 * p.1.abs() {
                return Ok(true);
            }
        }
        Ok(false)
    };
    if folded || points.first().map_or(Ok(false), inside_out)? {
        return Err(model_error(format!(
            "element {} retourne ou trop distordu (jacobien change de signe)",
            kind.name()
        )));
    }
    if space.is_revolution() {
        for (p, _) in &mut points {
            if p.radius < 0.0 {
                return Err(model_error("axe de revolution : element du cote des rayons negatifs"));
            }
            p.weight *= space.turn(p.radius);
        }
    }
    let mut points: Vec<GaussPoint> = points.into_iter().map(|p| p.0).collect();
    if let Some(pole) = space.pole() {
        crate::plan_gene::place(nodes, pole, elem, &mut points);
    }
    Ok(points)
}

/// Volume carried by each integration point of a solid element.
pub fn volume_weights(nodes: &NodeStore, kind: ElemKind, elem: &[NodeId]) -> Result<Vec<f64>> {
    let points = gauss_points(kind, &quadrature(kind), nodes, elem, Space::Solid)?;
    Ok(points.iter().map(|p| p.weight).collect())
}

/// Columns of the Jacobian: derivative of the position along each reference axis,
/// zero beyond the dimension of the element.
fn tangents(xyz: &[[f64; 3]], dn: &[[f64; 3]]) -> [[f64; 3]; 3] {
    let mut jac = [[0.0; 3]; 3];
    for (x, g) in xyz.iter().zip(dn) {
        for (column, slope) in jac.iter_mut().zip(g) {
            for i in 0..3 {
                column[i] += slope * x[i];
            }
        }
    }
    jac
}

/// Returns the mapped point and the signed Jacobian when it is square.
pub fn map_point(
    kind: ElemKind,
    nodes: &NodeStore,
    elem: &[NodeId],
    xi: [f64; 3],
    weight: f64,
) -> Result<(GaussPoint, f64)> {
    let d = kind.dim();
    let (n, dn) = shape(kind, xi)?;
    let xyz: Vec<[f64; 3]> = elem.iter().map(|&e| nodes.xyz(e)).collect();
    let radius = n.iter().zip(&xyz).map(|(n, x)| n * x[0]).sum();
    if d == 0 {
        return Ok((
            GaussPoint { n, grad: vec![[0.0; 3]], weight, radius, arm: [0.0; 2], dilatation: Vec::new() },
            1.0,
        ));
    }
    let mut jac = tangents(&xyz, &dn);
    // Completing with unit normals makes lines and surfaces invertible too,
    // with a determinant equal to their length or area measure.
    use gibiane_core::mesh::{cross, dot, unit};
    match d {
        1 => {
            let axis = unit(jac[0])?;
            let least = (0..3).min_by(|&a, &b| axis[a].abs().total_cmp(&axis[b].abs())).unwrap_or(0);
            let mut e = [0.0; 3];
            e[least] = 1.0;
            jac[1] = unit(cross(axis, e))?;
            jac[2] = cross(axis, jac[1]);
        }
        2 => jac[2] = unit(cross(jac[0], jac[1]))?,
        _ => {}
    }
    let det = dot(jac[0], cross(jac[1], jac[2]));
    let size: f64 = jac.iter().take(d).map(|c| gibiane_core::mesh::norm(*c)).product();
    if det.abs() <= 1e-12 * size || size == 0.0 {
        return Err(model_error(format!("element {} de mesure nulle", kind.name())));
    }
    let dual =
        [cross(jac[1], jac[2]), cross(jac[2], jac[0]), cross(jac[0], jac[1])].map(|v| v.map(|x| x / det));
    let grad = dn.iter().map(|g| [0, 1, 2].map(|i| (0..d).map(|k| g[k] * dual[k][i]).sum())).collect();
    // A plane element is signed by its orientation in the plane.
    let signed = if d == 2 { det * jac[2][2].signum() } else { det };
    Ok((
        GaussPoint { n, grad, weight: weight * det.abs(), radius, arm: [0.0; 2], dilatation: Vec::new() },
        signed,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    const KINDS: [ElemKind; 12] = [
        ElemKind::Seg2,
        ElemKind::Seg3,
        ElemKind::Tri3,
        ElemKind::Tri6,
        ElemKind::Qua4,
        ElemKind::Qua8,
        ElemKind::Tet4,
        ElemKind::Pri6,
        ElemKind::Cub8,
        ElemKind::Pyr5,
        ElemKind::Te10,
        ElemKind::Cu20,
    ];

    #[test]
    fn partition_of_unity_and_consistent_derivatives() {
        let at = [0.21, 0.17, 0.13];
        for kind in KINDS {
            let (n, dn) = shape(kind, at).unwrap();
            assert_eq!(n.len(), kind.nodes());
            assert!((n.iter().sum::<f64>() - 1.0).abs() < 1e-14, "{kind:?}");
            for k in 0..kind.dim() {
                let step = |h: f64| {
                    let mut x = at;
                    x[k] += h;
                    shape(kind, x).unwrap().0
                };
                let (p, m) = (step(1e-6), step(-1e-6));
                for i in 0..n.len() {
                    let numeric = (p[i] - m[i]) / 2e-6;
                    assert!((numeric - dn[i][k]).abs() < 1e-8, "{kind:?} node {i} axis {k}");
                }
            }
        }
    }

    #[test]
    fn measures_of_reference_elements() {
        let expected = [2.0, 2.0, 0.5, 0.5, 4.0, 4.0, 1.0 / 6.0, 1.0, 8.0, 4.0 / 3.0, 1.0 / 6.0, 8.0];
        for (kind, measure) in KINDS.iter().zip(expected) {
            for rule in [quadrature(*kind), mass_quadrature(*kind)] {
                let sum: f64 = rule.iter().map(|q| q.1).sum();
                assert!((sum - measure).abs() < 1e-14, "{kind:?}");
            }
        }
    }

    /// `r^a s^b` over the unit triangle is `a! b! / (a + b + 2)!`.
    #[test]
    fn triangle_mass_rule_is_exact_to_degree_five() {
        let factorial = |n: i32| (1..=n).map(f64::from).product::<f64>();
        for a in 0..=5 {
            for b in 0..=5 - a {
                let sum: f64 = mass_quadrature(ElemKind::Tri6)
                    .iter()
                    .map(|&([r, s, _], w)| w * r.powi(a) * s.powi(b))
                    .sum();
                let exact = factorial(a) * factorial(b) / factorial(a + b + 2);
                assert!((sum - exact).abs() < 1e-15, "{a} {b}");
            }
        }
    }

    /// Each function is one at its node and zero at the others, and any
    /// polynomial of degree two is interpolated exactly.
    #[test]
    fn quadratic_solids_interpolate_quadratic_fields() {
        let field = |[x, y, z]: [f64; 3]| {
            1.0 - 2.0 * x + 0.5 * y + 3.0 * z + x * x - 4.0 * y * y + 0.7 * z * z + 2.0 * x * y - y * z
                + 1.5 * x * z
        };
        for (kind, at) in [(ElemKind::Te10, &TETRAHEDRON[..]), (ElemKind::Cu20, &CUBE[..])] {
            for (i, &xi) in at.iter().enumerate() {
                for (j, n) in shape(kind, xi).unwrap().0.iter().enumerate() {
                    assert!((n - f64::from(u8::from(i == j))).abs() < 1e-14, "{kind:?} {i} {j}");
                }
            }
            for edge in kind.edges() {
                let [a, middle, b] = [edge[0], edge[1], edge[2]].map(|i| at[i]);
                assert_eq!(middle, [0, 1, 2].map(|k| 0.5 * (a[k] + b[k])), "{kind:?}");
            }
            let xi = [0.23, 0.31, 0.17];
            let value: f64 = shape(kind, xi).unwrap().0.iter().zip(at).map(|(n, &x)| n * field(x)).sum();
            assert!((value - field(xi)).abs() < 1e-14, "{kind:?}");
        }
    }

    /// `r^a s^b t^c` over the unit tetrahedron is `a! b! c! / (a + b + c + 3)!`.
    #[test]
    fn tetrahedron_rules_are_exact_to_their_degree() {
        let factorial = |n: i32| (1..=n).map(f64::from).product::<f64>();
        for (rule, degree) in [(quadrature(ElemKind::Te10), 2), (mass_quadrature(ElemKind::Te10), 5)] {
            for a in 0..=degree {
                for b in 0..=degree - a {
                    for c in 0..=degree - a - b {
                        let sum: f64 =
                            rule.iter().map(|&([r, s, t], w)| w * r.powi(a) * s.powi(b) * t.powi(c)).sum();
                        let exact = factorial(a) * factorial(b) * factorial(c) / factorial(a + b + c + 3);
                        assert!((sum - exact).abs() < 1e-15, "{a} {b} {c}");
                    }
                }
            }
        }
    }
}
