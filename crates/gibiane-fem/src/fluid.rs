//! Linear acoustics of a fluid at rest and its coupling with a structure.
//!
//! The fluid moves by `u_f = grad(psi) / rho` around rest. With the pressure `p`
//! and the potential `psi` as unknowns, the harmonic equations
//!
//! ```text
//! div u_f = -p / (rho c^2)      grad p = w^2 rho u_f      u_f.n = u.n on the wall
//! ```
//!
//! give a symmetric system `(K - w^2 M) x = f` on `(u, p, psi)`:
//!
//! ```text
//!     [ Ks   -C    0  ]       [ Ms  0  0  ]
//! K = [ -Ct  -Mf   Kf ]   M = [ 0   0  0  ]
//!     [ 0     Kf   0  ]       [ 0   0  Kf ]
//!
//! Kf = int(grad N' grad N / rho)   Mf = int(N' N / (rho c^2))   C = int(Nu' n Np)
//! ```
//!
//! where `n` leaves the fluid. Eliminating `psi`, the lines read
//! `Ks u - C p = w^2 Ms u` and `Kf p = w^2 (Mf p + Ct u)`, the usual formulation in
//! displacement and pressure. `M` has no negative eigenvalue, and the pressure
//! accounts for as many negative ones of `K - w^2 M` as it has unknowns, whatever
//! `w` is: that is what `VIBR` relies on. At `w = 0` the pressure is uniform.
//!
//! `PI` is `psi / s` with `s = RORF CREF^2`, 1 by default: a unit for the potential,
//! without effect on displacements and pressures. The fluid only sees its gradient,
//! so its level is to be fixed in each volume of fluid: [`check_level`].

use crate::element::thickness;
use crate::load::{Behind, oriented_area};
use crate::material::{Properties, Property};
use crate::model_error;
use crate::shape::{RulePoint, gauss_points, mass_quadrature, quadrature, shape, stiffness_rule};
use gibiane_core::matrix::{MULTIPLIER_DUAL, is_imaginary};
use gibiane_core::mesh::{add, dot, scale, sub, unit};
use gibiane_core::{
    Constraint, ElemField, ElemKind, Error, ErrorKind, Model, ModelZone, NodeField, NodeId, NodeStore,
    Physics, Result, Sense, Space, Stiffness,
};
use std::collections::{BTreeMap, HashMap, HashSet};

/// The parameter `name`, refused unless `valid` everywhere.
pub fn checked<'a>(
    zone: &ModelZone,
    property: Property<'a>,
    (name, rule): (&str, &[RulePoint]),
    (valid, wanted): (impl Fn(f64) -> bool, &str),
) -> Result<Property<'a>> {
    for e in 0..zone.support.len() {
        for g in 0..rule.len() {
            let v = property.at(e, g);
            if !v.is_finite() || !valid(v) {
                return Err(Error::value(format!(
                    "{} : {name} = {v} doit etre {wanted}",
                    zone.physics.name()
                )));
            }
        }
    }
    Ok(property)
}

fn positive<'a>(
    zone: &ModelZone,
    props: &Properties<'a>,
    name: &str,
    rule: &[RulePoint],
) -> Result<Property<'a>> {
    checked(zone, props.require(name, rule)?, (name, rule), (|v| v > 0.0, "strictement positif"))
}

/// Unit of the potential of a zone: `RORF CREF^2`.
fn potential_unit(zone: &ModelZone, props: &Properties) -> Result<f64> {
    let rule = [(crate::shape::centre(zone.support.kind), 1.0)];
    let mut out = 1.0;
    for (name, power) in [("RORF", 1), ("CREF", 2)] {
        if props.has(name) {
            let p = positive(zone, props, name, &rule)?;
            if (1..zone.support.len()).any(|e| p.at(e, 0) != p.at(0, 0)) {
                return Err(Error::value(format!("LIQUIDE : {name} doit etre uniforme")));
            }
            out *= p.at(0, 0).powi(power);
        }
    }
    Ok(out)
}

/// The zones of a fluid share their potential, hence its unit.
pub fn check_units(model: &Model, material: &ElemField) -> Result<()> {
    let mut common = None;
    for zone in model.zones.iter().filter(|z| z.physics == Physics::Liquid) {
        let own = potential_unit(zone, &Properties::new(material, zone))?;
        if *common.get_or_insert(own) != own {
            return Err(Error::value("LIQUIDE : RORF et CREF doivent etre les memes dans tout le fluide"));
        }
    }
    Ok(())
}

/// Puts `values`, by rows, in the block of the unknowns `(a, b)` of a matrix of `P`
/// and `PI` node by node.
fn place(out: &mut [f64], n: usize, (a, b): (usize, usize), i: usize, j: usize, v: f64) {
    out[(2 * i + a) * 2 * n + 2 * j + b] += v;
}

/// `Mf` and `Kf` between the pressure and the potential.
pub fn stiffness(nodes: &NodeStore, zone: &ModelZone, props: &Properties) -> Result<Vec<f64>> {
    let mut out = potential(nodes, zone, props, 1)?;
    let kind = zone.support.kind;
    let n = kind.nodes();
    let rule = mass_quadrature(kind);
    let (rho, c) = (positive(zone, props, "RHO", &rule)?, positive(zone, props, "CSON", &rule)?);
    let depth = thickness(zone, props, &rule)?;
    for (e, (elem, k)) in zone.support.elements().zip(out.chunks_exact_mut(4 * n * n)).enumerate() {
        for (g, p) in gauss_points(kind, &rule, nodes, elem, zone.space)?.iter().enumerate() {
            let weight = p.weight * depth(e, g) / (rho.at(e, g) * c.at(e, g) * c.at(e, g));
            for i in 0..n {
                (0..n).for_each(|j| place(k, n, (0, 0), i, j, -weight * p.n[i] * p.n[j]));
            }
        }
    }
    Ok(out)
}

/// `Kf` on the potential, which carries the inertia of the fluid.
pub fn mass(nodes: &NodeStore, zone: &ModelZone, props: &Properties) -> Result<Vec<f64>> {
    potential(nodes, zone, props, 2)
}

/// `s Kf` between `P` and `PI` (`power` 1), or `s^2 Kf` on `PI` (`power` 2).
fn potential(nodes: &NodeStore, zone: &ModelZone, props: &Properties, power: i32) -> Result<Vec<f64>> {
    let kind = zone.support.kind;
    let n = kind.nodes();
    let rule = quadrature(kind);
    let rho = positive(zone, props, "RHO", &rule)?;
    let unit = potential_unit(zone, props)?.powi(power);
    let depth = thickness(zone, props, &rule)?;
    let mut out = vec![0.0; zone.support.len() * 4 * n * n];
    for (e, (elem, k)) in zone.support.elements().zip(out.chunks_exact_mut(4 * n * n)).enumerate() {
        for (g, p) in gauss_points(kind, &rule, nodes, elem, zone.space)?.iter().enumerate() {
            let weight = unit * p.weight * depth(e, g) / rho.at(e, g);
            for i in 0..n {
                for j in 0..n {
                    let v = weight * dot(p.grad[i], p.grad[j]);
                    if power == 2 {
                        place(k, n, (1, 1), i, j, v);
                    } else {
                        place(k, n, (0, 1), i, j, v);
                        place(k, n, (1, 0), i, j, v);
                    }
                }
            }
        }
    }
    Ok(out)
}

/// `-C` between the displacements and the pressure of an interface. The normal is
/// that of the elements, which must leave the fluid. Each element of the interface is
/// a whole face of the fluid of the same model, and of its structure if it holds one:
/// both sides then see the same shape functions.
pub fn interface(
    nodes: &NodeStore,
    model: &Model,
    material: &ElemField,
    zone: &ModelZone,
) -> Result<Vec<f64>> {
    let kind = zone.support.kind;
    let of = |keep: &dyn Fn(&ModelZone) -> bool| Model {
        zones: model.zones.iter().filter(|z| keep(z)).cloned().collect(),
    };
    let fluid = of(&|z| z.physics == Physics::Liquid && z.support.kind.dim() == kind.dim() + 1);
    if fluid.zones.is_empty() {
        return Err(model_error("RACCORD : le modele doit contenir le LIQUIDE qui le borde"));
    }
    let structure = of(&|z| !z.physics.is_thermal() && !z.physics.has_pressure());
    let held: HashSet<NodeId> = structure.zones.iter().flat_map(|z| z.support.conn.iter().copied()).collect();
    if !held.is_empty() && zone.support.conn.iter().any(|n| !held.contains(n)) {
        return Err(model_error("RACCORD : l'interface n'appartient pas a la structure du modele"));
    }
    let (behind, wall) = (Behind::new(&fluid), Behind::new(&structure));
    let depths = fluid.zones.iter().map(|z| {
        let rule = stiffness_rule(z);
        Ok((thickness(z, &Properties::new(material, z), &rule)?, rule.len()))
    });
    let depths = depths.collect::<Result<Vec<_>>>()?;
    let (dim, n) = (zone.space.dim(), kind.nodes());
    let (own, size) = (dim + 1, (dim + 1) * n);
    let mut out = vec![0.0; zone.support.len() * size * size];
    for (face, k) in zone.support.elements().zip(out.chunks_exact_mut(size * size)) {
        let mut found = behind.find(face);
        let (Some(owner), None) = (found.next(), found.next()) else {
            return Err(model_error("RACCORD : l'interface ne suit pas le bord du LIQUIDE"));
        };
        let inside = (fluid.zones[owner.0].support.kind, behind.nodes(owner));
        if !is_side(inside, kind, face) {
            return Err(unlike("du LIQUIDE"));
        }
        if !held.is_empty() && kind != ElemKind::Poi1 {
            check_wall(&structure, &wall, kind, face)?;
        }
        let (depth, points) = &depths[owner.0];
        let section = depth(owner.1, 0);
        if (1..*points).any(|g| depth(owner.1, g) != section) {
            return Err(Error::unsupported("RACCORD : section variable dans l'element de fluide"));
        }
        for (shapes, area) in normals(nodes, zone, face, inside)? {
            for (i, ni) in shapes.iter().enumerate() {
                for (j, nj) in shapes.iter().enumerate() {
                    for (axis, a) in area[..dim].iter().enumerate() {
                        let (r, c, v) = (own * i + axis, own * j + dim, -section * ni * nj * a);
                        k[r * size + c] += v;
                        k[c * size + r] += v;
                    }
                }
            }
        }
    }
    Ok(out)
}

fn unlike(side: &str) -> Error {
    model_error(format!(
        "RACCORD : chaque element de l'interface doit etre une face entiere d'un element du bord {side}, \
         de meme type et de memes noeuds"
    ))
}

/// Whether two elements of type `kind` go round the same nodes, in either sense.
fn same_face(kind: ElemKind, a: &[NodeId], b: impl Fn(usize) -> NodeId) -> bool {
    let n = kind.nodes();
    if kind.dim() < 2 {
        return (0..n).all(|i| a[i] == b(i)) || (0..n).all(|i| a[i] == b(n - 1 - i));
    }
    // Quadratic faces alternate corners and mid-side nodes.
    let step = if kind.is_quadratic() { 2 } else { 1 };
    (0..n)
        .step_by(step)
        .any(|s| (0..n).all(|i| a[i] == b((s + i) % n)) || (0..n).all(|i| a[i] == b((s + n - i) % n)))
}

/// Whether `face`, of type `kind`, is one of the sides of an element.
fn is_side((behind, inside): (ElemKind, &[NodeId]), kind: ElemKind, face: &[NodeId]) -> bool {
    let sides = match behind.dim() {
        1 => return behind.corners().iter().any(|&i| inside[i] == face[0]),
        2 => behind.edges(),
        _ => behind.faces(),
    };
    sides.iter().any(|side| side.len() == face.len() && same_face(kind, face, |i| inside[side[i]]))
}

/// The structure behind a face: a single solid element, or shells, beams and
/// membranes that are the face itself.
fn check_wall(structure: &Model, wall: &Behind, kind: ElemKind, face: &[NodeId]) -> Result<()> {
    let mut solids: HashSet<Vec<NodeId>> = HashSet::new();
    let mut skin = false;
    for at in wall.find(face) {
        let (behind, inside) = (structure.zones[at.0].support.kind, wall.nodes(at));
        if behind == kind {
            skin |= same_face(kind, face, |i| inside[i]);
        } else if behind.dim() == kind.dim() + 1 && is_side((behind, inside), kind, face) {
            // Several laws may share one element.
            let mut key = inside.to_vec();
            key.sort_unstable();
            solids.insert(key);
        }
    }
    if solids.len() > 1 || (solids.is_empty() && !skin) {
        return Err(unlike("de la structure"));
    }
    Ok(())
}

/// Shape functions, and normal that leaves the fluid times the measure, at the
/// integration points of a face of a fluid element.
fn normals(
    nodes: &NodeStore,
    zone: &ModelZone,
    face: &[NodeId],
    (behind, inside): (ElemKind, &[NodeId]),
) -> Result<Vec<(Vec<f64>, [f64; 3])>> {
    if behind.dim() == 1 {
        // The end of a pipe.
        let ends = behind.corners();
        let at = ends.iter().position(|&i| inside[i] == face[0]).ok_or_else(|| unlike("du LIQUIDE"))?;
        let side = [-1.0, 1.0][at];
        let slopes = shape(behind, [side, 0.0, 0.0])?.1;
        let along =
            inside.iter().zip(slopes).fold([0.0; 3], |t, (&i, d)| add(t, scale(nodes.xyz(i), side * d[0])));
        return Ok(vec![(vec![1.0], unit(along)?)]);
    }
    let kind = zone.support.kind;
    let mean = |list: &[NodeId]| {
        scale(list.iter().fold([0.0; 3], |c, &i| add(c, nodes.xyz(i))), 1.0 / list.len() as f64)
    };
    let corners: Vec<NodeId> = kind.corners().iter().map(|&i| face[i]).collect();
    let (.., plane, _) = {
        let (n, area, x) = oriented_area(nodes, kind.linear(), &corners, crate::shape::centre(kind))?;
        (n, area, x)
    };
    let (from, plane) = (mean(&corners), unit(plane)?);
    let inner = behind.corners().iter().map(|&i| inside[i]).filter(|i| !corners.contains(i));
    if inner.map(|i| dot(sub(nodes.xyz(i), from), plane)).sum::<f64>() > 0.0 {
        return Err(model_error(
            "RACCORD : normale de l'interface dirigee vers le LIQUIDE ; elle doit en sortir (INVE)",
        ));
    }
    mass_quadrature(kind)
        .iter()
        .map(|&(xi, w)| {
            let (n, area, x) = oriented_area(nodes, kind, face, xi)?;
            let turn =
                if zone.space == Space::Axisymmetric { 2.0 * std::f64::consts::PI * x[0] } else { 1.0 };
            Ok((n, scale(area, w * turn)))
        })
        .collect()
}

/// Refuses a system that does not fix the level of the potential exactly once per
/// volume of fluid. Without any level it is singular. With several, `p = w^2 PI`
/// plus a constant would not hold any more, and the fluid would not follow its law
/// of motion.
///
/// Points where one pressure is imposed all have the same potential as soon as the
/// fluid oscillates, so `PI` may be fixed at all of them. This leaves out the flows
/// from one to another, which nothing brings back. `load` gives the pressures.
pub fn check_level<'a>(
    nodes: &NodeStore,
    matrices: &[&Stiffness],
    conditions: impl Iterator<Item = &'a Constraint>,
    load: Option<&NodeField>,
) -> Result<()> {
    let is_potential = |name: &str| matches!(name, "PI" | "IPI");
    // Volumes of fluid: classes of nodes joined by elements.
    let mut parent: HashMap<(NodeId, bool), (NodeId, bool)> = HashMap::new();
    fn root(parent: &mut HashMap<(NodeId, bool), (NodeId, bool)>, mut at: (NodeId, bool)) -> (NodeId, bool) {
        while let Some(&up) = parent.get(&at).filter(|up| **up != at) {
            let above = parent[&up];
            parent.insert(at, above);
            at = up;
        }
        parent.entry(at).or_insert(at);
        at
    }
    for block in matrices.iter().flat_map(|m| m.elements()) {
        let own: Vec<_> = block.dofs.iter().filter(|d| is_potential(d.1)).collect();
        let Some(&&(first, name)) = own.first() else { continue };
        for elem in block.support.elements() {
            let mut joined = root(&mut parent, (elem[first], is_imaginary(name)));
            for &&(i, name) in &own {
                let other = root(&mut parent, (elem[i], is_imaginary(name)));
                // The parts of a harmonic system are coupled by damping only.
                if other.1 == joined.1 {
                    parent.insert(other, joined);
                } else {
                    joined = other;
                }
            }
        }
    }
    if parent.is_empty() {
        return Ok(());
    }
    let mut levels: BTreeMap<(NodeId, bool), BTreeMap<NodeId, f64>> = BTreeMap::new();
    for at in parent.keys().copied().collect::<Vec<_>>() {
        levels.entry(root(&mut parent, at)).or_default();
    }
    let given = load.and_then(|l| l.comp(MULTIPLIER_DUAL));
    let mut pressures = HashMap::new();
    for c in conditions {
        let imposed = given.and_then(|g| g.get(&c.multiplier)).copied().unwrap_or(0.0);
        match c.terms[..] {
            [(node, name, factor)] if matches!(name, "P" | "IP") && c.sense == Sense::Equal => {
                pressures.insert((node, is_imaginary(name)), imposed / factor);
            }
            [(node, name, factor)] if is_potential(name) => {
                let volume = root(&mut parent, (node, is_imaginary(name)));
                levels.entry(volume).or_default().insert(node, imposed / factor);
            }
            _ if c.terms.iter().any(|t| is_potential(t.1)) => {
                return Err(Error::unsupported("LIQUIDE : relation sur PI ; bloquer PI en un seul point"));
            }
            _ => {}
        }
    }
    for ((node, imaginary), points) in levels {
        let [x, y, z] = nodes.xyz(node);
        let volume = format!("le volume de LIQUIDE autour du point ({x}, {y}, {z})");
        if points.is_empty() {
            return Err(Error::new(
                ErrorKind::SingularMatrix,
                format!("matrice singuliere : bloquer PI en un point dans {volume}"),
            ));
        }
        if points.len() == 1 {
            continue;
        }
        let held: Option<Vec<f64>> =
            points.keys().map(|&n| pressures.get(&(n, imaginary)).copied()).collect();
        let Some(held) = held else {
            return Err(model_error(format!(
                "PI est bloque en {} points dans {volume} : un seul fixe son niveau, sauf la ou P est impose",
                points.len()
            )));
        };
        let uneven = |v: &[f64]| {
            let (low, high) = v.iter().fold((v[0], v[0]), |m, x| (m.0.min(*x), m.1.max(*x)));
            high - low > 1e-12 * low.abs().max(high.abs())
        };
        if uneven(&held) || uneven(&points.into_values().collect::<Vec<_>>()) {
            return Err(model_error(format!(
                "PI est bloque en plusieurs points ou P ou PI n'a pas partout la meme valeur dans {volume}"
            )));
        }
    }
    Ok(())
}
