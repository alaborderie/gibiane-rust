//! Shell elements: `COQ2` (thin shells of revolution and cylinders), `DKT`
//! (discrete Kirchhoff triangle) and `COQ4` (assumed shear quadrilateral).
//!
//! A shell point `z` along the normal moves by `u + theta x z n`. Bending
//! strains are those of the outer side `z > 0`, and moments work with them.

use crate::element::{mirror, zone_dofs};
use crate::material::{Properties, Property, isotropic};
use crate::model_error;
use crate::shape::{RulePoint, map_point, shape, stiffness_rule};
use gibiane_core::mesh::{cross, dot, norm, scale, sub, unit};
use gibiane_core::{Behaviour, ElemKind, Error, ModelZone, NodeId, NodeStore, Physics, Result, Space};

/// Generalised strains: membrane `11 22 12`, bending `11 22 12`, transverse
/// shear `1n 2n`, and the drilling rotation relative to the membrane.
pub const ROWS: usize = 9;
pub type Strains = [f64; ROWS];

const MEMBRANE: std::ops::Range<usize> = 0..3;
const DRILLING: usize = 8;

/// Share of the shear stiffness given to the drilling rotation: enough to hold
/// it on a flat shell, too little to be felt elsewhere.
const DRILLING_SHARE: f64 = 1e-3;

/// `(row, strain name, stress name)` of the components a zone shows.
pub fn components(zone: &ModelZone) -> &'static [(usize, &'static str, &'static str)] {
    const ALL: [(usize, &str, &str); 8] = [
        (0, "EPSS", "N11"),
        (1, "EPTT", "N22"),
        (2, "GAST", "N12"),
        (3, "RTSS", "M11"),
        (4, "RTTT", "M22"),
        (5, "RTST", "M12"),
        (6, "GASN", "V1"),
        (7, "GATN", "V2"),
    ];
    const REVOLUTION: [(usize, &str, &str); 4] = [ALL[0], ALL[1], ALL[3], ALL[4]];
    match zone.physics {
        Physics::Coq2 => &REVOLUTION,
        Physics::Coq4 => &ALL,
        _ => ALL.split_at(6).0,
    }
}

/// An integration point of a shell element.
pub struct ShellPoint {
    pub weight: f64,
    /// Generalised strains of each unknown, in the order of `zone_dofs`.
    pub strain: Vec<Strains>,
    /// Linear shape functions, and their gradients along the local axes.
    pub n: Vec<f64>,
    pub grad: Vec<[f64; 2]>,
    pub normal: [f64; 3],
    /// Distance to the axis of revolution.
    pub radius: Option<f64>,
    /// `COQ2` only: the normal deflection that a unit deflection, then a unit
    /// rotation, of each node gives here.
    pub deflection: Vec<[f64; 2]>,
}

pub fn points(nodes: &NodeStore, zone: &ModelZone, elem: &[NodeId]) -> Result<Vec<ShellPoint>> {
    let rule = stiffness_rule(zone);
    if zone.physics == Physics::Coq2 {
        return rule.iter().map(|p| meridian_point(nodes, zone.space, elem, *p)).collect();
    }
    let facet = Facet::new(nodes, elem)?;
    rule.iter().map(|p| facet.point(*p)).collect()
}

/// Linear displacement along the meridian, cubic deflection. The rotation is
/// the slope of the deflection, positive from the first axis to the second.
fn meridian_point(
    nodes: &NodeStore,
    space: Space,
    elem: &[NodeId],
    (xi, w): RulePoint,
) -> Result<ShellPoint> {
    let (p, _) = map_point(ElemKind::Seg2, nodes, elem, xi, w)?;
    let axis = unit(sub(nodes.xyz(elem[1]), nodes.xyz(elem[0])))?;
    let (l, [c, s, _]) = (nodes.distance(elem[0], elem[1]), axis);
    let x = 0.5 * (1.0 + xi[0]);
    let slope =
        [6.0 * (x * x - x) / l, 1.0 - 4.0 * x + 3.0 * x * x, 6.0 * (x - x * x) / l, 3.0 * x * x - 2.0 * x];
    let curve =
        [(12.0 * x - 6.0) / (l * l), (6.0 * x - 4.0) / l, (6.0 - 12.0 * x) / (l * l), (6.0 * x - 2.0) / l];
    let value = [
        1.0 - 3.0 * x * x + 2.0 * x * x * x,
        l * (x - 2.0 * x * x + x * x * x),
        3.0 * x * x - 2.0 * x * x * x,
        l * (x * x * x - x * x),
    ];
    let radius = (space == Space::Axisymmetric).then_some(p.radius);
    if radius.is_some_and(|r| r <= 0.0) {
        return Err(model_error("mode AXIS : element du cote des rayons negatifs"));
    }
    let mut strain = Vec::with_capacity(6);
    for a in 0..2 {
        // Local displacements: along the meridian, along the normal, rotation.
        let mut local = [[0.0; ROWS]; 3];
        local[0][0] = [-1.0 / l, 1.0 / l][a];
        for (column, h) in [(1, 2 * a), (2, 2 * a + 1)] {
            local[column][3] = -curve[h];
            if let Some(r) = radius {
                local[column][1] = -s * value[h] / r;
                local[column][4] = -c * slope[h] / r;
            }
        }
        if let Some(r) = radius {
            local[0][1] = c * p.n[a] / r;
        }
        let turn = |x: f64, y: f64| std::array::from_fn(|k| x * local[0][k] + y * local[1][k]);
        strain.extend([turn(c, -s), turn(s, c), local[2]]);
    }
    Ok(ShellPoint {
        weight: p.weight * radius.map_or(1.0, |r| 2.0 * std::f64::consts::PI * r),
        strain,
        grad: vec![[-1.0 / l, 0.0], [1.0 / l, 0.0]],
        n: p.n,
        normal: [-s, c, 0.0],
        radius,
        deflection: vec![[value[0], value[1]], [value[2], value[3]]],
    })
}

/// Flat element in its own frame. Nodes of a warped quadrangle are tied to
/// their projection on the mean plane by rigid links.
struct Facet {
    kind: ElemKind,
    /// Rows: local axes in global coordinates.
    frame: [[f64; 3]; 3],
    xy: Vec<[f64; 2]>,
    offset: Vec<f64>,
}

impl Facet {
    fn new(nodes: &NodeStore, elem: &[NodeId]) -> Result<Self> {
        let x: Vec<[f64; 3]> = elem.iter().map(|&n| nodes.xyz(n)).collect();
        let count = x.len() as f64;
        let centre = [0, 1, 2].map(|i| x.iter().map(|p| p[i]).sum::<f64>() / count);
        let (first, second) = if elem.len() == 3 {
            (sub(x[1], x[0]), sub(x[2], x[0]))
        } else {
            (sub(sub(x[2], x[0]), sub(x[3], x[1])), gibiane_core::mesh::add(sub(x[2], x[0]), sub(x[3], x[1])))
        };
        let normal = cross(first, second);
        if norm(normal) <= 1e-12 * norm(first) * norm(second) {
            return Err(model_error("element de coque de surface nulle"));
        }
        let normal = unit(normal)?;
        let axis = unit(sub(first, scale(normal, dot(first, normal))))?;
        let frame = [axis, cross(normal, axis), normal];
        let local: Vec<[f64; 3]> = x.iter().map(|p| frame.map(|a| dot(a, sub(*p, centre)))).collect();
        Ok(Self {
            kind: if elem.len() == 3 { ElemKind::Tri3 } else { ElemKind::Qua4 },
            frame,
            xy: local.iter().map(|p| [p[0], p[1]]).collect(),
            offset: local.iter().map(|p| p[2]).collect(),
        })
    }

    /// `dx/dxi` by rows of reference coordinates, for the given derivatives.
    fn jacobian(&self, dn: &[[f64; 3]]) -> [[f64; 2]; 2] {
        let mut j = [[0.0; 2]; 2];
        for (d, x) in dn.iter().zip(&self.xy) {
            for (k, row) in j.iter_mut().enumerate() {
                row[0] += d[k] * x[0];
                row[1] += d[k] * x[1];
            }
        }
        j
    }

    fn point(&self, (xi, w): RulePoint) -> Result<ShellPoint> {
        let (n, dn) = shape(self.kind, xi)?;
        let j = self.jacobian(&dn);
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if det <= 0.0 {
            return Err(model_error(format!("element {} retourne ou trop distordu", self.kind.name())));
        }
        let inverse = [[j[1][1] / det, -j[0][1] / det], [-j[1][0] / det, j[0][0] / det]];
        let to_local = |d: &[f64; 3]| inverse.map(|row| row[0] * d[0] + row[1] * d[1]);
        let grad: Vec<[f64; 2]> = dn.iter().map(to_local).collect();
        // Unknowns `u v w rx ry rz` of each node in the local frame.
        let mut b = vec![[[0.0; ROWS]; 6]; n.len()];
        for (b, (&[x, y], n)) in b.iter_mut().zip(grad.iter().zip(&n)) {
            b[0][0] = x;
            b[1][1] = y;
            b[0][2] = y;
            b[1][2] = x;
            b[5][DRILLING] = *n;
            b[0][DRILLING] = 0.5 * y;
            b[1][DRILLING] = -0.5 * x;
        }
        if self.kind == ElemKind::Tri3 {
            let (_, dn) = shape(ElemKind::Tri6, xi)?;
            let grad: Vec<[f64; 2]> = dn.iter().map(to_local).collect();
            self.kirchhoff(&mut b, &grad);
        } else {
            for (b, &[x, y]) in b.iter_mut().zip(&grad) {
                slopes(b, [x, y], [1.0, 0.0], [0.0, 1.0]);
            }
            self.assumed_shear(&mut b, xi, &inverse)?;
        }
        let mut strain = Vec::with_capacity(6 * n.len());
        for (b, &z) in b.iter_mut().zip(&self.offset) {
            let (x, y) = (b[0], b[1]);
            b[4].iter_mut().zip(x).for_each(|(b, x)| *b -= z * x);
            b[3].iter_mut().zip(y).for_each(|(b, y)| *b += z * y);
            for group in b.as_chunks::<3>().0 {
                strain.extend((0..3).map(|i| {
                    let mut out = [0.0; ROWS];
                    for (axis, column) in self.frame.iter().zip(group) {
                        out.iter_mut().zip(column).for_each(|(o, c)| *o += axis[i] * c);
                    }
                    out
                }));
            }
        }
        let deflection = Vec::new();
        Ok(ShellPoint { weight: w * det, strain, n, grad, normal: self.frame[2], radius: None, deflection })
    }

    /// Batoz's DKT: quadratic rotations of the normal whose tangential part
    /// follows the slope of a cubic deflection at the middle of each side.
    fn kirchhoff(&self, b: &mut [[Strains; 6]], grad: &[[f64; 2]]) {
        for (a, b) in b.iter_mut().enumerate() {
            slopes(b, grad[2 * a], [1.0, 0.0], [0.0, 1.0]);
        }
        for i in 0..3 {
            let j = (i + 1) % 3;
            let g = grad[2 * i + 1];
            let (dx, dy) = (self.xy[j][0] - self.xy[i][0], self.xy[j][1] - self.xy[i][1]);
            let l = dx.hypot(dy);
            let (c, s) = (dx / l, dy / l);
            // Rotations at mid-side caused by those of either end.
            let from_x = [0.5 * s * s - 0.25 * c * c, -0.75 * c * s];
            let from_y = [-0.75 * c * s, 0.5 * c * c - 0.25 * s * s];
            for (end, sign) in [(i, 1.0), (j, -1.0)] {
                slopes(&mut b[end], g, from_x, from_y);
                let k = sign * 1.5 / l;
                add_bending(&mut b[end][2], g, [k * c, k * s]);
            }
        }
    }

    /// Bathe and Dvorkin's MITC4: covariant shears sampled at mid-sides.
    fn assumed_shear(
        &self,
        b: &mut [[Strains; 6]],
        [r, s, _]: [f64; 3],
        inverse: &[[f64; 2]; 2],
    ) -> Result<()> {
        let samples = [
            (0, [0.0, -1.0, 0.0], 0.5 * (1.0 - s)),
            (0, [0.0, 1.0, 0.0], 0.5 * (1.0 + s)),
            (1, [-1.0, 0.0, 0.0], 0.5 * (1.0 - r)),
            (1, [1.0, 0.0, 0.0], 0.5 * (1.0 + r)),
        ];
        for (along, xi, share) in samples {
            let (n, dn) = shape(self.kind, xi)?;
            let tangent = self.jacobian(&dn)[along];
            for (b, (n, dn)) in b.iter_mut().zip(n.iter().zip(&dn)) {
                for k in 0..2 {
                    let c = share * inverse[k][along];
                    b[2][6 + k] += c * dn[along];
                    b[4][6 + k] += c * n * tangent[0];
                    b[3][6 + k] -= c * n * tangent[1];
                }
            }
        }
        Ok(())
    }
}

/// Bending strains of rotations of the normal `beta = (ry, -rx)`, given what
/// the shape of gradient `g` receives from `beta_x` and from `beta_y`.
fn slopes(b: &mut [Strains; 6], g: [f64; 2], from_x: [f64; 2], from_y: [f64; 2]) {
    add_bending(&mut b[4], g, from_x);
    add_bending(&mut b[3], g, from_y.map(|v| -v));
}

fn add_bending(column: &mut Strains, g: [f64; 2], beta: [f64; 2]) {
    column[3] += g[0] * beta[0];
    column[4] += g[1] * beta[1];
    column[5] += g[1] * beta[0] + g[0] * beta[1];
}

/// Isotropic shell stiffness over a zone.
pub struct ShellLaw<'a> {
    zone: &'a ModelZone,
    young: Property<'a>,
    nu: Property<'a>,
    thickness: Property<'a>,
}

pub type ShellMatrix = [[f64; ROWS]; ROWS];

impl<'a> ShellLaw<'a> {
    pub fn new(zone: &'a ModelZone, props: &Properties<'a>, rule: &[RulePoint]) -> Result<Self> {
        if zone.behaviour != Behaviour::Isotropic {
            return Err(Error::unsupported("coque a comportement autre qu'elastique isotrope"));
        }
        Ok(Self {
            zone,
            young: props.require("YOUN", rule)?,
            nu: props.require("NU", rule)?,
            thickness: props.require("EPAI", rule)?,
        })
    }

    pub fn thickness(&self, e: usize, g: usize) -> Result<f64> {
        let h = self.thickness.at(e, g);
        if h > 0.0 { Ok(h) } else { Err(model_error(format!("epaisseur de coque {h} incorrecte"))) }
    }

    pub fn at(&self, e: usize, g: usize) -> Result<ShellMatrix> {
        let (young, nu, h) = (self.young.at(e, g), self.nu.at(e, g), self.thickness(e, g)?);
        let plane = isotropic(Space::PlaneStress, young, nu)?;
        let mut out = [[0.0; ROWS]; ROWS];
        let bending = h * h * h / 12.0;
        for (i, from) in [0, 1, 3].into_iter().enumerate() {
            for (j, to) in [0, 1, 3].into_iter().enumerate() {
                out[i][j] = h * plane.stiffness[from][to];
                out[i + 3][j + 3] = bending * plane.stiffness[from][to];
            }
        }
        if self.zone.physics == Physics::Coq2 && self.zone.space == Space::PlaneStress {
            // Free to contract across the plane.
            for (row, factor) in [(0, h), (3, bending)] {
                out[row] = [0.0; ROWS];
                out[row + 1] = [0.0; ROWS];
                out[row][row] = factor * young;
            }
        }
        let shear = h * plane.stiffness[3][3];
        out[6][6] = 5.0 / 6.0 * shear;
        out[7][7] = 5.0 / 6.0 * shear;
        out[DRILLING][DRILLING] = DRILLING_SHARE * shear;
        Ok(out)
    }
}

pub fn resultants(d: &ShellMatrix, strain: &Strains) -> Strains {
    std::array::from_fn(|i| d[i].iter().zip(strain).map(|(a, b)| a * b).sum())
}

pub fn strain_of(p: &ShellPoint, u: &[f64]) -> Strains {
    let mut out = [0.0; ROWS];
    for (column, v) in p.strain.iter().zip(u) {
        out.iter_mut().zip(column).for_each(|(o, c)| *o += c * v);
    }
    out
}

fn product(a: &Strains, b: &Strains) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Fills one symmetric matrix per element from a function of the integration
/// point and two unknowns. Both halves only agree to their rounding, which is all
/// that is left where resultants given in the axes of the facet cancel out: a
/// column under `KSIG` has such rows. The upper half is kept for both.
fn matrices(
    nodes: &NodeStore,
    zone: &ModelZone,
    mut entries: impl FnMut(usize, usize, &ShellPoint, &mut [f64]) -> Result<()>,
) -> Result<Vec<f64>> {
    let size = zone_dofs(zone).len();
    let mut out = vec![0.0; zone.support.len() * size * size];
    for (e, (elem, k)) in zone.support.elements().zip(out.chunks_exact_mut(size * size)).enumerate() {
        for (g, p) in points(nodes, zone, elem)?.iter().enumerate() {
            entries(e, g, p, k)?;
        }
        mirror(k, size);
    }
    Ok(out)
}

pub fn stiffness(nodes: &NodeStore, zone: &ModelZone, props: &Properties) -> Result<Vec<f64>> {
    let law = ShellLaw::new(zone, props, &stiffness_rule(zone))?;
    matrices(nodes, zone, |e, g, p, k| {
        let d = law.at(e, g)?;
        let size = p.strain.len();
        for (i, column) in p.strain.iter().enumerate() {
            let s = resultants(&d, column);
            for (j, other) in p.strain.iter().enumerate() {
                k[i * size + j] += p.weight * product(&s, other);
            }
        }
        Ok(())
    })
}

/// Consistent mass for linear displacements and rotations. The section turns
/// with `RHO EPAI^3 / 12` about any axis.
pub fn mass(nodes: &NodeStore, zone: &ModelZone, props: &Properties) -> Result<Vec<f64>> {
    let rule = stiffness_rule(zone);
    let density = props.require("RHO", &rule)?;
    let thickness = props.require("EPAI", &rule)?;
    let axes = zone.space.translations().len();
    matrices(nodes, zone, |e, g, p, m| {
        let h = thickness.at(e, g);
        let c = p.weight * density.at(e, g) * h;
        add_nodal(m, p.strain.len(), p.n.len(), |i, j, axis| {
            c * p.n[i] * p.n[j] * if axis < axes { 1.0 } else { h * h / 12.0 }
        });
        Ok(())
    })
}

/// Work of the membrane forces in the rotations of the shell, for linear
/// displacements. `forces` gives `N11 N22 N12`.
pub fn geometric(
    nodes: &NodeStore,
    zone: &ModelZone,
    forces: impl Fn(usize, usize) -> [f64; 3],
) -> Result<Vec<f64>> {
    let axes = zone.space.translations().len();
    matrices(nodes, zone, |e, g, p, k| {
        let [n11, n22, n12] = forces(e, g);
        add_nodal(k, p.strain.len(), p.n.len(), |i, j, axis| {
            let ([ax, ay], [bx, by]) = (p.grad[i], p.grad[j]);
            if axis >= axes {
                return 0.0;
            }
            let across = match p.radius {
                Some(r) if axis == 0 => n22 * p.n[i] * p.n[j] / (r * r),
                Some(_) => 0.0,
                None => n22 * ay * by + n12 * (ax * by + ay * bx),
            };
            p.weight * (n11 * ax * bx + across)
        });
        Ok(())
    })
}

/// Adds `f(node, node, unknown)` to the terms that couple an unknown to itself.
fn add_nodal(m: &mut [f64], size: usize, nodes: usize, f: impl Fn(usize, usize, usize) -> f64) {
    let per_node = size / nodes;
    for i in 0..nodes {
        for j in 0..nodes {
            for a in 0..per_node {
                m[(i * per_node + a) * size + j * per_node + a] += f(i, j, a);
            }
        }
    }
}

/// Nodal forces of generalised stresses on one element.
pub fn forces(points: &[ShellPoint], stress: impl Fn(usize) -> Strains) -> Vec<f64> {
    let mut out = vec![0.0; points[0].strain.len()];
    for (g, p) in points.iter().enumerate() {
        let s = stress(g);
        out.iter_mut().zip(&p.strain).for_each(|(f, column)| *f += p.weight * product(&s, column));
    }
    out
}

/// Membrane strains of a free expansion.
pub fn expansion(value: f64) -> Strains {
    let mut out = [0.0; ROWS];
    out[MEMBRANE][..2].fill(value);
    out
}
