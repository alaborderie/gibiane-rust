//! `BLOQ`, `RELA`, `DEPI` and `REAC`: linear conditions imposed through
//! Lagrange multipliers.

use crate::sparse::number_from_products;
use crate::wide::Wide;
use gibiane_core::matrix::{MULTIPLIER, MULTIPLIER_DUAL, dual_of};
use gibiane_core::mesh::{cross, dot, norm, scale, sub};
use gibiane_core::{
    Constraint, Error, Nature, NodeField, NodeId, NodeStore, Result, Sense, Space, StiffBlock, Stiffness,
    StiffnessKind,
};
use std::collections::BTreeMap;

/// Blocks each named unknown at each node. Every condition gets its own node to
/// carry the multiplier.
pub fn block(nodes: &mut NodeStore, names: &[&'static str], support: &[NodeId]) -> Result<Stiffness> {
    let count = names.len().saturating_mul(support.len());
    nodes.reserve(count)?;
    let mut out = Vec::with_capacity(count);
    for &name in names {
        for &n in support {
            let (xyz, density) = (nodes.xyz(n), nodes.density(n));
            let multiplier = nodes.add(xyz, density)?;
            out.push(Constraint { sense: Sense::Equal, multiplier, terms: vec![(n, name, 1.0)] });
        }
    }
    Ok(Stiffness::single(StiffBlock::Constraints(out), StiffnessKind::Stiffness))
}

/// Left-hand side of one condition: coefficient of each unknown, and the
/// largest term added to it.
#[derive(Default)]
struct Relation(BTreeMap<(NodeId, &'static str), (f64, f64)>);

impl Relation {
    fn add(&mut self, node: NodeId, name: &'static str, coef: f64) {
        let (sum, largest) = self.0.entry((node, name)).or_insert((0.0, 0.0));
        *sum += coef;
        *largest = largest.max(coef.abs());
    }

    /// Drops the terms that only hold the round-off of coordinates.
    fn without_round_off(mut self) -> Self {
        let largest = self.0.values().fold(0.0, |m: f64, v| m.max(v.0.abs()));
        self.0.retain(|_, v| v.0.abs() > 1e-14 * largest);
        self
    }

    /// Adds `coef` times the displacement of `b` relative to `a`.
    fn add_difference(&mut self, (a, b): (NodeId, NodeId), name: &'static str, coef: f64) {
        self.add(b, name, coef);
        self.add(a, name, -coef);
    }
}

/// Gives each relation its multiplier, dropping the terms that cancel out.
fn relations(nodes: &mut NodeStore, list: Vec<Relation>) -> Result<Stiffness> {
    nodes.reserve(list.len())?;
    let mut out = Vec::with_capacity(list.len());
    for Relation(terms) in list {
        if terms.values().any(|v| !v.0.is_finite()) {
            return Err(Error::value("RELA : coefficient non fini"));
        }
        // A small coefficient counts, unless larger ones cancelled into it.
        let terms: Vec<_> = terms
            .into_iter()
            .filter(|(_, (v, largest))| v.abs() > 1e-14 * largest)
            .map(|((n, name), (v, _))| (n, name, v))
            .collect();
        let Some(&(first, ..)) = terms.first() else {
            return Err(Error::value("RELA : relation dont tous les coefficients sont nuls"));
        };
        let (xyz, density) = (nodes.xyz(first), nodes.density(first));
        out.push(Constraint { sense: Sense::Equal, multiplier: nodes.add(xyz, density)?, terms });
    }
    Ok(Stiffness::single(StiffBlock::Constraints(out), StiffnessKind::Stiffness))
}

/// `RELA c1 UX G1 + c2 UY G2 ...`: one condition per rank in the supports.
pub fn linear_relation(
    nodes: &mut NodeStore,
    terms: &[(f64, &'static str, Vec<NodeId>)],
) -> Result<Stiffness> {
    let count = terms.first().map_or(0, |t| t.2.len());
    if count == 0 || terms.iter().any(|t| t.2.len() != count) {
        return Err(Error::operand("RELA : les supports n'ont pas le meme nombre de points"));
    }
    let list = (0..count)
        .map(|i| {
            let mut r = Relation::default();
            terms.iter().for_each(|(coef, name, support)| r.add(support[i], name, *coef));
            r
        })
        .collect();
    relations(nodes, list)
}

/// `RELA ENSE`: each named unknown takes one value over the support.
pub fn same_value(nodes: &mut NodeStore, names: &[&'static str], support: &[NodeId]) -> Result<Stiffness> {
    let [first, others @ ..] = support else {
        return Err(Error::operand("RELA ENSE : support vide"));
    };
    if others.is_empty() {
        return Err(Error::operand("RELA ENSE : il faut au moins deux points"));
    }
    let mut list = Vec::with_capacity(names.len() * others.len());
    for &name in names {
        for &n in others {
            let mut r = Relation::default();
            r.add_difference((*first, n), name, 1.0);
            list.push(r);
        }
    }
    relations(nodes, list)
}

/// `RELA CORI`: the support moves as a rigid body. With `rotations` the nodes
/// turn with it; without, only their displacements are bound.
pub fn rigid_body(
    nodes: &mut NodeStore,
    space: Space,
    rotations: bool,
    support: &[NodeId],
) -> Result<Stiffness> {
    if space == Space::Axisymmetric || space == Space::Line {
        return Err(Error::unsupported(format!("RELA CORI en mode {}", space.name())));
    }
    let [a, others @ ..] = support else {
        return Err(Error::operand("RELA CORI : support vide"));
    };
    if others.is_empty() {
        return Err(Error::operand("RELA CORI : il faut au moins deux points"));
    }
    let from_a: Vec<(NodeId, [f64; 3])> =
        others.iter().map(|&n| (n, sub(nodes.xyz(n), nodes.xyz(*a)))).collect();
    let list = if rotations {
        rigid_with_rotations(space, *a, &from_a)
    } else if space.dim() == 2 {
        rigid_plane(space.translations(), *a, &from_a)
    } else {
        rigid_solid(space.translations(), *a, &from_a)
    };
    relations(nodes, list.into_iter().map(Relation::without_round_off).collect())
}

const AXES: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// `u(P) = u(A) + rotation(A) x AP` and equal rotations.
fn rigid_with_rotations(space: Space, a: NodeId, others: &[(NodeId, [f64; 3])]) -> Vec<Relation> {
    let axes = &AXES[if space.dim() == 2 { 2..3 } else { 0..3 }];
    let mut out = Vec::new();
    for &(n, r) in others {
        for (i, &u) in space.translations().iter().enumerate() {
            let mut relation = Relation::default();
            relation.add_difference((a, n), u, 1.0);
            for (&axis, &name) in axes.iter().zip(space.rotations()) {
                relation.add(a, name, -cross(axis, r)[i]);
            }
            out.push(relation);
        }
        for &name in space.rotations() {
            let mut relation = Relation::default();
            relation.add_difference((a, n), name, 1.0);
            out.push(relation);
        }
    }
    out
}

fn farthest(points: &[(NodeId, [f64; 3])], distance: impl Fn([f64; 3]) -> f64) -> (NodeId, [f64; 3], f64) {
    points
        .iter()
        .map(|&(n, r)| (n, r, distance(r)))
        .reduce(|best, p| if p.2 > best.2 { p } else { best })
        .unwrap_or((0, [0.0; 3], 0.0))
}

/// The segment to the farthest point B keeps its length and carries the frame
/// in which every other point keeps its coordinates.
fn rigid_plane(u: &[&'static str], a: NodeId, others: &[(NodeId, [f64; 3])]) -> Vec<Relation> {
    let (b, ab, length) = farthest(others, norm);
    let mut out = Vec::new();
    for &(n, r) in others {
        if n == b && length > 0.0 {
            let mut keep = Relation::default();
            (0..2).for_each(|i| keep.add_difference((a, b), u[i], ab[i] / length));
            out.push(keep);
            continue;
        }
        let square = if length > 0.0 { length * length } else { 1.0 };
        let (along, across) = (dot(r, ab) / square, (ab[0] * r[1] - ab[1] * r[0]) / square);
        for (i, j, sign) in [(0, 1, -1.0), (1, 0, 1.0)] {
            let mut relation = Relation::default();
            relation.add_difference((a, n), u[i], 1.0);
            relation.add_difference((a, b), u[i], -along);
            relation.add_difference((a, b), u[j], -sign * across);
            out.push(relation);
        }
    }
    out
}

/// Same as [`rigid_plane`] with the frame `AB, AC, AB x AC`. Aligned points
/// only define a rigid rod.
fn rigid_solid(u: &[&'static str], a: NodeId, others: &[(NodeId, [f64; 3])]) -> Vec<Relation> {
    let (b, ab, length) = farthest(others, norm);
    let off_axis = |r| if length > 0.0 { norm(cross(ab, r)) / length } else { 0.0 };
    let (c, ac, width) = farthest(others, off_axis);
    let aligned = width <= 1e-9 * length;
    let normal = cross(ab, ac);
    let mut out = Vec::new();
    // Product of a fixed vector with the displacement of a point relative to A.
    let product = |r: &mut Relation, v: [f64; 3], n: NodeId| {
        (0..3).for_each(|i| r.add_difference((a, n), u[i], v[i]));
    };
    if length > 0.0 {
        let mut keep = Relation::default();
        product(&mut keep, scale(ab, 1.0 / length), b);
        out.push(keep);
    }
    if !aligned {
        let mut keep = Relation::default();
        product(&mut keep, scale(ac, 1.0 / norm(ac)), c);
        out.push(keep);
        let mut angle = Relation::default();
        product(&mut angle, scale(ab, 1.0 / length), c);
        product(&mut angle, scale(ac, 1.0 / length), b);
        out.push(angle);
    }
    for &(n, r) in others {
        if (n == b && length > 0.0) || (n == c && !aligned) {
            continue;
        }
        // Coordinates of r in the frame.
        let (x, y, z) = if aligned {
            (if length > 0.0 { dot(r, ab) / (length * length) } else { 0.0 }, 0.0, 0.0)
        } else {
            let square = dot(normal, normal);
            (dot(cross(r, ac), normal) / square, dot(cross(ab, r), normal) / square, dot(r, normal) / square)
        };
        for i in 0..3 {
            let mut relation = Relation::default();
            relation.add_difference((a, n), u[i], 1.0);
            relation.add_difference((a, b), u[i], -x);
            if !aligned {
                relation.add_difference((a, c), u[i], -y);
                for (j, &axis) in AXES.iter().enumerate() {
                    relation.add_difference((a, b), u[j], -z * cross(axis, ac)[i]);
                    relation.add_difference((a, c), u[j], -z * cross(ab, axis)[i]);
                }
            }
            out.push(relation);
        }
    }
    out
}

pub enum ImposedValue<'a> {
    Uniform(f64),
    Field(&'a NodeField),
}

/// Second member that gives its value to each condition of `blocked`.
pub fn impose(blocked: &Stiffness, value: ImposedValue) -> Result<NodeField> {
    let mut out = NodeField::new(Nature::Discrete);
    out.comp_mut(MULTIPLIER_DUAL);
    for c in blocked.constraints() {
        let imposed = match value {
            ImposedValue::Uniform(v) => v,
            ImposedValue::Field(f) => {
                let mut sum = 0.0;
                for &(n, name, coef) in &c.terms {
                    let v = f.comp(name).and_then(|values| values.get(&n)).ok_or_else(|| {
                        Error::value(format!("DEPI : le champ ne donne pas {name} a tous les noeuds lies"))
                    })?;
                    sum += coef * v;
                }
                sum
            }
        };
        out.accumulate(MULTIPLIER_DUAL, c.multiplier, imposed);
    }
    if out.comps[0].1.is_empty() {
        return Err(Error::operand("DEPI : la RIGIDITE ne contient aucun blocage"));
    }
    Ok(out)
}

/// Nodal actions the supports exert on the structure. Those of several conditions
/// on one unknown may cancel, so each total is rounded once.
pub fn reactions(blocked: &Stiffness, solution: &NodeField) -> Result<NodeField> {
    let mut out = NodeField::new(Nature::Discrete);
    let mut actions: BTreeMap<(&'static str, NodeId), Vec<(Wide, Wide)>> = BTreeMap::new();
    let multipliers = solution.comp(MULTIPLIER);
    for c in blocked.constraints() {
        let &lambda = multipliers.and_then(|m| m.get(&c.multiplier)).ok_or_else(|| {
            Error::value("REAC : la solution ne contient pas les multiplicateurs de ces blocages")
        })?;
        if !lambda.is_finite() {
            return Err(Error::value("REAC : un multiplicateur de la solution n'est pas fini"));
        }
        for &(n, name, coef) in &c.terms {
            let dual = dual_of(name).ok_or_else(|| Error::value(format!("inconnue {name} sans duale")))?;
            out.comp_mut(dual);
            actions.entry((dual, n)).or_default().push(((-coef).into(), lambda.into()));
        }
    }
    for ((dual, n), terms) in actions {
        let total = number_from_products(&terms);
        if !total.is_finite() {
            return Err(Error::value(format!("REAC : une reaction {dual} depasse le plus grand reel")));
        }
        out.accumulate(dual, n, total);
    }
    Ok(out)
}
