//! Loads that follow the structure in large displacements: a pressure normal to
//! the deformed boundary, and forces that turn with a segment of the structure.
//! Their dependence on the displacements gives the load stiffness (Hibbitt, 1979;
//! Schweizerhof and Ramm, 1984), not symmetric in general.

use crate::body::CRUSHED;
use crate::load::{Face, Pressure, faces};
use crate::shape::shape;
use gibiane_core::matrix::dual_of;
use gibiane_core::mesh::{add, cross, dot, scale, sub, unit};
use gibiane_core::{
    ElemField, ElemKind, ElementBlock, Error, Mesh, Model, Nature, NodeField, NodeId, NodeStore, Result,
    Space, StiffBlock, Stiffness, Zone,
};
use std::collections::{BTreeMap, HashSet};
use std::f64::consts::PI;
use std::rc::Rc;

type Vector = [f64; 3];

/// A load in the initial configuration, and what it follows.
pub struct Follower {
    space: Space,
    kind: Kind,
}

enum Kind {
    Pressure(Vec<Face>),
    /// Forces turned as the segment between two nodes turns.
    Forces {
        axis: [NodeId; 2],
        segment: Vector,
        forces: BTreeMap<NodeId, Vector>,
    },
}

fn displacement(space: Space, u: &NodeField, node: NodeId) -> Vector {
    let mut out = [0.0; 3];
    for (out, name) in out.iter_mut().zip(space.translations()) {
        *out = u.comp(name).and_then(|c| c.get(&node)).copied().unwrap_or(0.0);
    }
    out
}

/// What goes from a node to another: the initial vector, and what the
/// displacements add to it. Positions far from the origin would drown a small
/// displacement, so they are never added to it: their difference is.
fn apart(nodes: &NodeStore, space: Space, u: &NodeField, from: NodeId, to: NodeId) -> [Vector; 2] {
    let [start, end] = [from, to].map(|n| displacement(space, u, n));
    [sub(nodes.xyz(to), nodes.xyz(from)), sub(end, start)]
}

/// Bound on the angle by which rounding turns the sum of `first` and `change`
/// about the direction of `first`: a few units in the last place of each
/// component, seen across that direction, and of the direction itself.
fn blur([first, change]: [Vector; 2], length: f64) -> f64 {
    let size = dot(first, first).sqrt();
    let error: Vector = std::array::from_fn(|i| first[i].abs() + change[i].abs());
    let along = first.map(|v| v.abs() / size);
    let across: Vector = std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        error[j] * along[k] + error[k] * along[j]
    });
    4.0 * f64::EPSILON * (1.0 + dot(across, across).sqrt() / length)
}

/// Unknowns of the first `count` nodes of an element.
fn unknowns(space: Space, count: usize) -> Vec<(usize, &'static str)> {
    (0..count).flat_map(|n| space.translations().iter().map(move |&name| (n, name))).collect()
}

/// Size of the length or area `now`, refused where it has collapsed from the
/// `first` one or is no number.
fn checked(now: Vector, first: Vector, what: &str) -> Result<f64> {
    let [size, first] = [now, first].map(|v| dot(v, v).sqrt());
    if size.is_finite() && size > CRUSHED * first {
        return Ok(size);
    }
    Err(Error::value(format!("{what} est ecrase : {size:E} pour {first:E} au depart")))
}

fn component(axis: usize) -> Vector {
    std::array::from_fn(|i| if i == axis { 1.0 } else { 0.0 })
}

impl Follower {
    /// Pressure at the nodes of part of the boundary of the massive zones of a
    /// model. As for `PRES`, a positive one pushes into the matter.
    pub fn pressure(
        nodes: &NodeStore,
        model: &Model,
        characteristics: &ElemField,
        field: &NodeField,
        boundary: &Mesh,
    ) -> Result<Self> {
        let (space, faces) = faces(nodes, model, characteristics, &Pressure::Field(field), boundary)?;
        if matches!(space, Space::Fourier(_)) {
            return Err(Error::unsupported("PSUI en mode FOUR"));
        }
        Ok(Self { space, kind: Kind::Pressure(faces) })
    }

    /// Forces turned like the segment `axis`, one `SEG2`. In space the rotation is
    /// the smallest one from its initial direction to the current one: it does
    /// not twist about the segment.
    pub fn forces(nodes: &NodeStore, model: &Model, field: &NodeField, axis: &Mesh) -> Result<Self> {
        let refuse = |why: &str| Err(Error::operand(format!("FSUI : {why}")));
        let mechanical: Vec<_> = model.zones.iter().filter(|z| !z.physics.is_thermal()).collect();
        let Some(space) = mechanical.first().map(|z| z.space) else {
            return refuse("un modele MECANIQUE est attendu");
        };
        if !matches!(space, Space::PlaneStress | Space::PlaneStrain | Space::Solid) {
            return Err(Error::unsupported(format!("FSUI en mode {}", space.name())));
        }
        let own: HashSet<NodeId> = mechanical.iter().flat_map(|z| z.support.conn.iter().copied()).collect();
        let [Zone { kind: ElemKind::Seg2, conn, .. }] = axis.zones.as_slice() else {
            return refuse("le segment suivi doit etre un seul SEG2");
        };
        let &[a, b] = conn.as_slice() else { return refuse("le segment suivi doit etre un seul SEG2") };
        let mut forces: BTreeMap<NodeId, Vector> = BTreeMap::new();
        for (name, values) in &field.comps {
            let Some(at) = space.translations().iter().position(|n| dual_of(n) == Some(name)) else {
                return refuse(&format!("la composante {name} n'est pas une force de ce modele"));
            };
            values.iter().for_each(|(&n, v)| forces.entry(n).or_default()[at] += v);
        }
        if forces.is_empty() || forces.keys().chain([&a, &b]).any(|n| !own.contains(n)) {
            return refuse("les noeuds charges et le segment suivi doivent appartenir au modele");
        }
        let segment = sub(nodes.xyz(b), nodes.xyz(a));
        if unit(segment).is_err() {
            return refuse("le segment suivi est de longueur nulle");
        }
        Ok(Self { space, kind: Kind::Forces { axis: [a, b], segment, forces } })
    }

    /// Adds `factor` times the load of the displaced structure to `load`, and less
    /// its derivative to `tangent`. Refuses displacements that crush the segment or
    /// a face it follows: they have no direction left.
    pub fn act(
        &self,
        nodes: &NodeStore,
        u: &NodeField,
        factor: f64,
        load: &mut NodeField,
        tangent: Option<&mut Stiffness>,
    ) -> Result<()> {
        load.nature = Nature::Discrete;
        let dim = self.space.dim();
        let mut push = |node: NodeId, f: Vector| {
            for (name, f) in self.space.translations().iter().zip(f) {
                load.accumulate(dual_of(name).unwrap_or(name), node, factor * f);
            }
        };
        let block = |kind, conn, data| {
            let support = Rc::new(Zone::new(kind, "DEFA", conn));
            Rc::new(StiffBlock::Elements(ElementBlock::computed(
                support,
                unknowns(self.space, kind.nodes()),
                data,
            )))
        };
        match &self.kind {
            Kind::Pressure(faces) => {
                let mut matrices: Vec<(ElemKind, Vec<NodeId>, Vec<f64>)> = Vec::new();
                for face in faces {
                    let (forces, slopes) = self.push_face(nodes, u, face)?;
                    face.nodes.iter().zip(forces).for_each(|(&n, f)| push(n, f));
                    let data = slopes.iter().map(|v| -factor * v);
                    match matrices.iter_mut().find(|m| m.0 == face.kind) {
                        Some(m) => {
                            m.1.extend(&face.nodes);
                            m.2.extend(data);
                        }
                        None => matrices.push((face.kind, face.nodes.clone(), data.collect())),
                    }
                }
                if let Some(tangent) = tangent {
                    tangent
                        .blocks
                        .extend(matrices.into_iter().map(|(kind, conn, data)| block(kind, conn, data)));
                }
            }
            Kind::Forces { axis: [a, b], segment, forces } => {
                let parts = apart(nodes, self.space, u, *a, *b);
                let now = add(parts[0], parts[1]);
                let length = checked(now, *segment, "FSUI : le segment suivi")?;
                let blur = blur(parts, length);
                let size = 3 * dim;
                let (mut conn, mut data) = (Vec::new(), Vec::new());
                for (&node, &force) in forces {
                    let turn = Turn::new(*segment, now, force, blur);
                    push(node, turn.force);
                    let mut k = vec![0.0; size * size];
                    for j in 0..dim {
                        let slope = turn.slope(j);
                        for i in 0..dim {
                            k[i * size + 2 * dim + j] = -factor * slope[i];
                            k[i * size + dim + j] = factor * slope[i];
                        }
                    }
                    conn.extend([node, *a, *b]);
                    data.extend(k);
                }
                if let Some(tangent) = tangent {
                    tangent.blocks.push(block(ElemKind::Tri3, conn, data));
                }
            }
        }
        Ok(())
    }

    /// Forces at the nodes of a face under its pressure, and their derivatives by
    /// rows.
    fn push_face(&self, nodes: &NodeStore, u: &NodeField, face: &Face) -> Result<(Vec<Vector>, Vec<f64>)> {
        let (dim, count) = (self.space.dim(), face.nodes.len());
        // From the first node of the face.
        let origin = face.nodes[0];
        let (first, at): (Vec<Vector>, Vec<Vector>) = face
            .nodes
            .iter()
            .map(|&n| {
                let [first, change] = apart(nodes, self.space, u, origin, n);
                (first, add(first, change))
            })
            .unzip();
        let (mut forces, mut slopes) = (vec![[0.0; 3]; count], vec![0.0; (dim * count) * (dim * count)]);
        for &(xi, c) in &face.points {
            let (n, dn) = shape(face.kind, xi)?;
            let sum = |at: &[Vector], of: &dyn Fn(usize) -> f64| {
                at.iter().enumerate().fold([0.0; 3], |sum, (i, x)| add(sum, scale(*x, of(i))))
            };
            let tangents = |at: &[Vector]| {
                [sum(at, &|i| dn[i][0]), if dim == 2 { component(2) } else { sum(at, &|i| dn[i][1]) }]
            };
            let [before, tangents] = [&first, &at].map(|at| tangents(at));
            let area = cross(tangents[0], tangents[1]);
            checked(area, cross(before[0], before[1]), "PSUI : une face sous pression")?;
            let around = self.space == Space::Axisymmetric;
            let turn = if around {
                let start = nodes.xyz(origin)[0] + displacement(self.space, u, origin)[0];
                2.0 * PI * (start + sum(&at, &|i| n[i])[0])
            } else {
                1.0
            };
            for (f, n) in forces.iter_mut().zip(&n) {
                *f = add(*f, scale(area, c * turn * n));
            }
            for j in 0..count {
                for a in 0..dim {
                    let mut change = cross(scale(component(a), dn[j][0]), tangents[1]);
                    if dim == 3 {
                        change = add(change, cross(tangents[0], scale(component(a), dn[j][1])));
                    }
                    change = scale(change, turn);
                    if around && a == 0 {
                        change = add(change, scale(area, 2.0 * PI * n[j]));
                    }
                    for (i, n) in n.iter().enumerate() {
                        for (b, v) in change.iter().enumerate().take(dim) {
                            slopes[(i * dim + b) * dim * count + j * dim + a] += c * n * v;
                        }
                    }
                }
            }
        }
        Ok((forces, slopes))
    }
}

/// `a b - c d` within a few units in the last place, however much they cancel
/// (Kahan).
fn difference(a: f64, b: f64, c: f64, d: f64) -> f64 {
    let cd = c * d;
    a.mul_add(b, -cd) + (-c).mul_add(d, cd)
}

/// Vector product that keeps its digits for nearly parallel vectors.
fn accurate_cross(a: Vector, b: Vector) -> Vector {
    [
        difference(a[1], b[2], a[2], b[1]),
        difference(a[2], b[0], a[0], b[2]),
        difference(a[0], b[1], a[1], b[0]),
    ]
}

/// A force turned by the smallest rotation from a segment to another (Rodrigues):
/// `c f + w x f + g a (a.f)`, with `c` and `s` the cosine and the sine of the angle and
/// `w` the vector product of the unit directions. Up to a quarter turn `a = w` and
/// `g = 1 / (1 + c)`; beyond, where `1 + c` cancels, `a = w / s` and `g = 1 - c`.
struct Turn {
    from: Vector,
    to: Vector,
    length: f64,
    given: Vector,
    force: Vector,
    axis: Vector,
    gain: f64,
    /// `s` beyond a quarter turn. Zero for half a turn, where the axis is a choice
    /// and does not vary.
    sine: Option<f64>,
}

impl Turn {
    /// `blur` is the rounding on the direction of `to`. Within it of half a turn
    /// the smallest rotation is any about a normal to the segment: the normal
    /// nearest to Z is taken, that of a motion in the plane XY, or for a segment
    /// along Z the one nearest to X.
    fn new(from: Vector, to: Vector, given: Vector, blur: f64) -> Self {
        let lengths = [from, to].map(|v| dot(v, v).sqrt());
        // Before any rounding of the unit directions.
        let product = scale(accurate_cross(from, to), 1.0 / (lengths[0] * lengths[1]));
        let [from, to] = [scale(from, 1.0 / lengths[0]), scale(to, 1.0 / lengths[1])];
        let (c, s) = (dot(from, to), dot(product, product).sqrt());
        let (axis, gain, sine) = if c >= 0.0 {
            (product, 1.0 / (1.0 + c), None)
        } else if s > blur {
            (scale(product, 1.0 / s), 1.0 - c, Some(s))
        } else {
            let near = component(if from[2].abs() < 0.9 { 2 } else { 0 });
            let normal = add(near, scale(from, -dot(near, from)));
            (scale(normal, 1.0 / dot(normal, normal).sqrt()), 1.0 - c, Some(0.0))
        };
        let force = add(scale(given, c), cross(product, given));
        let force = add(force, scale(axis, dot(axis, given) * gain));
        Self { from, to, length: lengths[1], given, force, axis, gain, sine }
    }

    /// Derivative of the force as the second end of the segment moves along `j`.
    fn slope(&self, j: usize) -> Vector {
        // What the unit direction becomes.
        let change = scale(add(component(j), scale(self.to, -self.to[j])), 1.0 / self.length);
        let (turned, c) = (cross(self.from, change), dot(self.from, change));
        let (axis, gain) = match self.sine {
            None => (turned, -c * self.gain * self.gain),
            Some(0.0) => ([0.0; 3], -c),
            Some(s) => {
                let across = add(turned, scale(self.axis, -dot(self.axis, turned)));
                (scale(across, 1.0 / s), -c)
            }
        };
        let along = dot(self.axis, self.given);
        let out = add(scale(self.given, c), cross(turned, self.given));
        let out = add(out, scale(axis, along * self.gain));
        add(out, scale(self.axis, along * gain + dot(axis, self.given) * self.gain))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algebra::multiply_elements;
    use crate::material::characteristics;
    use gibiane_core::{ModelZone, Physics};

    /// The stiffness of a follower is the opposite of the derivative of its load.
    fn check(nodes: &NodeStore, follower: &Follower, u: &NodeField) {
        let (mut load, mut k) = (NodeField::default(), Stiffness::default());
        follower.act(nodes, u, 1.7, &mut load, Some(&mut k)).unwrap();
        for (name, values) in &u.comps {
            for &n in values.keys() {
                let at = |h: f64| {
                    let (mut u, mut load) = (u.clone(), NodeField::default());
                    u.accumulate(name, n, h);
                    follower.act(nodes, &u, 1.7, &mut load, None).unwrap();
                    load
                };
                let slope = at(1e-6).add_scaled(&at(-1e-6), -1.0).map(|v| v / 2e-6);
                let mut one = NodeField::default();
                one.accumulate(name, n, 1.0);
                let sum = slope.add_scaled(&multiply_elements(&k, &one).unwrap(), 1.0);
                for v in sum.comps.iter().flat_map(|c| c.1.values()) {
                    assert!(v.abs() < 1e-7, "{name} {n} {v:e}");
                }
            }
        }
    }

    /// One element, a displacement far from any symmetry, and one of its faces.
    fn element(kind: ElemKind, points: &[Vector], space: Space) -> (NodeStore, Model, NodeField) {
        let mut nodes = NodeStore::default();
        let conn: Vec<NodeId> = points.iter().map(|&p| nodes.add(p, 0.0).unwrap()).collect();
        let mut u = NodeField::default();
        for (i, name) in space.translations().iter().enumerate() {
            for &n in &conn {
                u.accumulate(name, n, 0.3 * ((3 * n + 5 * i) as f64).sin());
            }
        }
        let support = Rc::new(Zone::new(kind, "DEFA", conn));
        (nodes, Model { zones: vec![ModelZone::new(support, Physics::Elastic, space)] }, u)
    }

    #[test]
    fn the_load_stiffness_is_consistent() {
        let square = [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1.0, 1.0, 0.0]];
        for space in [Space::PlaneStress, Space::PlaneStrain, Space::Axisymmetric] {
            let (nodes, model, u) = element(ElemKind::Qua4, &square, space);
            let material = characteristics(&model, &[("DIM3".to_owned(), 0.5)]);
            let edge = Mesh::single(Zone::new(ElemKind::Seg2, "DEFA", vec![1, 2]));
            let mut p = NodeField::default();
            [(1, 2.0), (2, 3.0)].iter().for_each(|&(n, v)| p.accumulate("P", n, v));
            check(&nodes, &Follower::pressure(&nodes, &model, &material, &p, &edge).unwrap(), &u);
            let mut f = NodeField::default();
            [("FX", 1, 2.0), ("FY", 1, 3.0), ("FY", 3, -1.0)]
                .iter()
                .for_each(|&(c, n, v)| f.accumulate(c, n, v));
            match Follower::forces(&nodes, &model, &f, &edge) {
                Ok(follower) => check(&nodes, &follower, &u),
                Err(_) => assert_eq!(space, Space::Axisymmetric),
            }
        }
        let cube: Vec<Vector> = [0.0, 1.0].iter().flat_map(|&z| square.map(|[x, y, _]| [x, y, z])).collect();
        let (nodes, model, u) = element(ElemKind::Cub8, &cube, Space::Solid);
        let face = Mesh::single(Zone::new(ElemKind::Qua4, "DEFA", vec![1, 2, 6, 5]));
        let mut p = NodeField::default();
        [1, 2, 6, 5].iter().for_each(|&n| p.accumulate("P", n, n as f64));
        let material = characteristics::<f64>(&model, &[]);
        check(&nodes, &Follower::pressure(&nodes, &model, &material, &p, &face).unwrap(), &u);
        let mut f = NodeField::default();
        [("FX", 1, 2.0), ("FY", 1, 3.0), ("FZ", 6, -1.0)].iter().for_each(|&(c, n, v)| f.accumulate(c, n, v));
        let axis = Mesh::single(Zone::new(ElemKind::Seg2, "DEFA", vec![0, 6]));
        check(&nodes, &Follower::forces(&nodes, &model, &f, &axis).unwrap(), &u);
    }

    /// A quarter turn turns the force with it; half a turn reverses it in a plane.
    #[test]
    fn forces_turn_with_their_segment() {
        let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let turned = |to, given| Turn::new(x, to, given, 1e-15).force;
        assert_eq!(turned(y, [2.0, 3.0, 0.0]), [-3.0, 2.0, 0.0]);
        assert_eq!(turned([-1.0, 0.0, 0.0], [2.0, 3.0, 0.0]), [-2.0, -3.0, 0.0]);
        assert_eq!(turned([0.0, 0.0, 1.0], [2.0, 3.0, 5.0]), [-5.0, 3.0, 2.0]);
    }

    /// A segment O P in space, and the displacement that turns it by an angle of
    /// `pi - gap` in the plane of its direction and of `side`, both unit vectors.
    /// The segment starts from `origin`.
    fn turned(origin: Vector, along: Vector, side: Vector, gap: f64) -> (NodeStore, Model, Mesh, NodeField) {
        let (nodes, model, mut u) = element(ElemKind::Seg2, &[origin, add(origin, along)], Space::Solid);
        u = u.map(|_| 0.0);
        let end = add(scale(along, -gap.cos()), scale(side, gap.sin()));
        for (i, name) in Space::Solid.translations().iter().enumerate() {
            u.accumulate(name, 1, end[i] - along[i]);
        }
        (nodes, model, Mesh::single(Zone::new(ElemKind::Seg2, "DEFA", vec![0, 1])), u)
    }

    fn forces(f: Vector) -> NodeField {
        let mut field = NodeField::default();
        ["FX", "FY", "FZ"].iter().zip(f).for_each(|(c, v)| field.accumulate(c, 1, v));
        field
    }

    /// The part of the force along the axis of the rotation stays as it is, the
    /// others turn, up to half a turn: no digit is lost on the way.
    #[test]
    fn forces_near_half_a_turn_are_accurate() {
        let tilted = [2.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0];
        let frames = [
            ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            ([1.0, 0.0, 0.0], [0.0, 0.6, 0.8]),
            ([0.6, 0.8, 0.0], [-0.8, 0.6, 0.0]),
            (tilted, [1.0 / 3.0, -2.0 / 3.0, 2.0 / 3.0]),
        ];
        for (along, side) in frames {
            let normal = cross(along, side);
            for gap in [3.0, 1.56, 0.5, 1e-2, 1e-4, 1e-6, 1.7453292519943295e-8, 1e-10, 1e-12] {
                let (nodes, model, axis, u) = turned([0.0; 3], along, side, gap);
                for (a, b, c) in [(0.0, 0.0, 1e5), (1e5, 0.0, 0.0), (3e4, -5e4, 7e4)] {
                    let given = add(add(scale(along, a), scale(side, b)), scale(normal, c));
                    let follower = Follower::forces(&nodes, &model, &forces(given), &axis).unwrap();
                    let mut load = NodeField::default();
                    follower.act(&nodes, &u, 1.0, &mut load, None).unwrap();
                    let (cos, sin) = (-gap.cos(), gap.sin());
                    let want = add(scale(along, a * cos - b * sin), scale(side, a * sin + b * cos));
                    let want = add(want, scale(normal, c));
                    // The axis is only known as well as the positions of the ends.
                    let exact = [along, side].iter().flatten().all(|v| [0.0, 1.0].contains(v));
                    let error = if exact { 1e-15 } else { 1e-15 + 2e-16 / gap };
                    for (name, want) in ["FX", "FY", "FZ"].iter().zip(want) {
                        let got = load.comp(name).and_then(|c| c.get(&1)).copied().unwrap_or(0.0);
                        assert!(
                            (got - want).abs() <= 4e5 * error,
                            "{along:?} {gap:e} {name} {got:e} {want:e}"
                        );
                    }
                }
            }
        }
    }

    /// Half a turn has no single axis: the one chosen is normal to the segment and
    /// keeps the force across the plane XY.
    #[test]
    fn half_a_turn_is_a_rotation() {
        for along in [[1.0, 0.0, 0.0], [0.6, 0.8, 0.0], [0.0, 0.0, 1.0], [2.0, 2.0, 1.0], [1.0, 2.0, 20.0]] {
            let back = scale(along, -1.0);
            let of = |f| Turn::new(along, back, f, 1e-15).force;
            let images = [0, 1, 2].map(|i| of(component(i)));
            for i in 0..3 {
                for j in 0..3 {
                    let want = if i == j { 1.0 } else { 0.0 };
                    assert!((dot(images[i], images[j]) - want).abs() < 1e-14, "{along:?}");
                }
            }
            assert!((dot(images[0], cross(images[1], images[2])) - 1.0).abs() < 1e-14);
            assert!(sub(of(along), back).iter().all(|v| v.abs() < 1e-13), "{along:?}");
            if along[2] == 0.0 {
                assert_eq!(of([0.0, 0.0, 1e5]), [0.0, 0.0, 1e5]);
            }
        }
    }

    /// The derivative along every displacement in space, in and out of the plane
    /// XY where the segment starts, turns and is pushed. The steps are a share of
    /// the distance to half a turn, where the derivative is infinite.
    #[test]
    fn the_slope_in_space_holds_out_of_the_plane() {
        let frames = [([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), ([0.6, 0.8, 0.0], [-0.8, 0.6, 0.0])];
        let mut out_of_plane = 0.0f64;
        let places = [[0.0; 3], [0.0, 25e6, 0.0], [-25e6, 25e6, 1e8]];
        for ((along, side), origin) in frames.iter().flat_map(|&f| places.map(|o| (f, o))) {
            for gap in [std::f64::consts::PI, 2.5, 1.58, 1.56, 1.0, 0.3, 1e-2, 1e-4] {
                let (nodes, model, axis, u) = turned(origin, along, side, gap);
                for given in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [2.0, -3.0, 0.0]] {
                    let follower = Follower::forces(&nodes, &model, &forces(given), &axis).unwrap();
                    let act = |u: &NodeField, k: Option<&mut Stiffness>| {
                        let mut load = NodeField::default();
                        follower.act(&nodes, u, 1.0, &mut load, k).unwrap();
                        load
                    };
                    let mut k = Stiffness::default();
                    act(&u, Some(&mut k));
                    for node in [0, 1] {
                        for name in Space::Solid.translations() {
                            let h = 1e-4 * gap.min(0.1);
                            let at = |h: f64| {
                                let mut u = u.clone();
                                u.accumulate(name, node, h);
                                act(&u, None)
                            };
                            let slope = at(h).add_scaled(&at(-h), -1.0).map(|v| v / (2.0 * h));
                            let mut one = NodeField::default();
                            one.accumulate(name, node, 1.0);
                            let tangent = multiply_elements(&k, &one).unwrap();
                            if *name == "UZ" && given[2] == 0.0 {
                                out_of_plane = out_of_plane.max(tangent.comp("FZ").unwrap()[&1].abs());
                            }
                            for v in slope.add_scaled(&tangent, 1.0).comps.iter().flat_map(|c| c.1.values()) {
                                assert!(
                                    v.abs() < 1e-6 / gap.min(1.0),
                                    "{along:?} {gap:e} {given:?} {name} {v:e}"
                                );
                            }
                        }
                    }
                }
            }
        }
        assert!(out_of_plane > 1.0);
    }

    /// Load and stiffness of a follower.
    fn acted(nodes: &NodeStore, follower: &Follower, u: &NodeField) -> (Vec<f64>, Vec<f64>) {
        let (mut load, mut k) = (NodeField::default(), Stiffness::default());
        follower.act(nodes, u, 1.0, &mut load, Some(&mut k)).unwrap();
        let mut columns = Vec::new();
        for name in ["UX", "UY", "UZ", "UR"].iter().filter(|n| u.comp(n).is_some()) {
            for n in 0..nodes.len() {
                let mut one = NodeField::default();
                one.accumulate(name, n, 1.0);
                columns.extend(values(&multiply_elements(&k, &one).unwrap()));
            }
        }
        (values(&load), columns)
    }

    fn values(field: &NodeField) -> Vec<f64> {
        field.comps.iter().flat_map(|(_, v)| v.values().copied()).collect()
    }

    const FAR: [Vector; 7] = [
        [25e6, 0.0, 0.0],
        [0.0, 25e6, 0.0],
        [0.0, 0.0, 25e6],
        [-1e8, 0.0, 0.0],
        [0.0, -1e8, 0.0],
        [0.0, 0.0, -1e8],
        [1e8, -25e6, 1e8],
    ];

    /// The place of a structure changes no digit of the forces and of their
    /// derivative, a hair from half a turn on any side, and at half a turn.
    #[test]
    fn a_translation_leaves_turned_forces_alone() {
        let axes = [0, 1, 2].map(component);
        for (i, side) in [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)] {
            for gap in [0.0, 1e-13, 1e-10, 1.74532925199433e-8, 1e-4, 1.0, 3.0] {
                let of = |origin| {
                    let (nodes, model, axis, u) = turned(origin, axes[i], axes[side], gap);
                    let given = forces([3e4, -5e4, 7e4]);
                    acted(&nodes, &Follower::forces(&nodes, &model, &given, &axis).unwrap(), &u)
                };
                let here = of([0.0; 3]);
                FAR.iter().for_each(|&far| assert_eq!(of(far), here, "{i} {side} {gap:e} {far:?}"));
                // The force across the plane of the rotation stays whole.
                if gap > 0.0 {
                    let normal = 3 - i - side;
                    assert!((here.0[normal] - [3e4, -5e4, 7e4][normal]).abs() < 1e-9, "{i} {side} {gap:e}");
                }
            }
        }
    }

    /// Rounding only blurs the components it touches: a segment shortened along
    /// itself keeps the axis that a tiny move across it gives.
    #[test]
    fn a_short_segment_keeps_its_axis() {
        let (nodes, model, axis, mut u) = turned([0.0, 25e6, 0.0], component(0), component(1), 0.0);
        // From (1, 0, 0) to (-1e-6, 0, 1e-15): about Y.
        u.accumulate("UX", 1, 1.0 - 1e-6);
        u.accumulate("UZ", 1, 1e-15);
        let follower = Follower::forces(&nodes, &model, &forces([0.0, 0.0, 1e5]), &axis).unwrap();
        let fz = acted(&nodes, &follower, &u).0[2];
        assert!((fz + 1e5).abs() < 1e-9, "{fz:e}");
    }

    /// The same for a pressure on faces of every kind. Around an axis only a
    /// translation along it is one.
    #[test]
    fn a_translation_leaves_pressures_alone() {
        let square = [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1.0, 1.0, 0.0]];
        let middles = [[1.5, 0.0, 0.0], [2.0, 0.5, 0.0], [1.5, 1.0, 0.0], [1.0, 0.5, 0.0]];
        let mixed: Vec<Vector> = (0..4).flat_map(|i| [square[i], middles[i]]).collect();
        let cube: Vec<Vector> = [0.0, 1.0].iter().flat_map(|&z| square.map(|[x, y, _]| [x, y, z])).collect();
        let (seg2, seg3) = ((ElemKind::Seg2, vec![1, 2]), (ElemKind::Seg3, vec![2, 3, 4]));
        let cases = [
            (ElemKind::Qua4, &square[..], Space::PlaneStrain, seg2.clone()),
            (ElemKind::Qua8, &mixed[..], Space::PlaneStrain, seg3.clone()),
            (ElemKind::Qua4, &square[..], Space::Axisymmetric, seg2),
            (ElemKind::Qua8, &mixed[..], Space::Axisymmetric, seg3),
            (ElemKind::Cub8, &cube[..], Space::Solid, (ElemKind::Qua4, vec![1, 2, 6, 5])),
        ];
        for (kind, points, space, (side, on)) in cases {
            let of = |origin| {
                let points: Vec<Vector> = points.iter().map(|&p| add(origin, p)).collect();
                let (nodes, model, u) = element(kind, &points, space);
                let mut p = NodeField::default();
                on.iter().for_each(|&n| p.accumulate("P", n, 1.0 + n as f64));
                let face = Mesh::single(Zone::new(side, "DEFA", on.clone()));
                let material = characteristics::<f64>(&model, &[]);
                acted(&nodes, &Follower::pressure(&nodes, &model, &material, &p, &face).unwrap(), &u)
            };
            let here = of([0.0; 3]);
            for far in FAR {
                let moves = match space {
                    Space::Solid => far,
                    Space::Axisymmetric => [0.0, far[1], 0.0],
                    _ => [far[0], far[1], 0.0],
                };
                assert_eq!(of(moves), here, "{kind:?} {space:?} {moves:?}");
            }
        }
    }

    /// Nothing gives a direction to a force once its segment, or its face, is a
    /// point: an error, not a number that is none.
    #[test]
    fn collapsed_supports_are_refused() {
        let along = [1.0, 0.0, 0.0];
        for space in [Space::PlaneStress, Space::Solid] {
            let (nodes, model, mut u) = element(ElemKind::Seg2, &[[0.0; 3], along], space);
            let axis = Mesh::single(Zone::new(ElemKind::Seg2, "DEFA", vec![0, 1]));
            let mut f = NodeField::default();
            f.accumulate("FY", 1, 1.0);
            let follower = Follower::forces(&nodes, &model, &f, &axis).unwrap();
            u = u.map(|_| 0.0);
            for shift in [-1.0, -1.0 + 1e-14, f64::NAN, f64::INFINITY] {
                let mut u = u.clone();
                u.accumulate("UX", 1, shift);
                let (mut load, mut k) = (NodeField::default(), Stiffness::default());
                let e = follower.act(&nodes, &u, 1.0, &mut load, Some(&mut k)).unwrap_err();
                assert!(e.message.contains("ecrase"), "{e}");
                assert!(load.comps.is_empty() && k.blocks.is_empty());
            }
            u.accumulate("UX", 1, -0.999);
            follower.act(&nodes, &u, 1.0, &mut NodeField::default(), None).unwrap();
        }
        let square = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let cube: Vec<Vector> = [0.0, 1.0].iter().flat_map(|&z| square.map(|[x, y, _]| [x, y, z])).collect();
        let cases = [
            (ElemKind::Qua4, &square[..], Space::PlaneStrain, ElemKind::Seg2, vec![1, 2]),
            (ElemKind::Cub8, &cube[..], Space::Solid, ElemKind::Qua4, vec![1, 2, 6, 5]),
        ];
        for (kind, points, space, side, on) in cases {
            let (nodes, model, u) = element(kind, points, space);
            let mut p = NodeField::default();
            on.iter().for_each(|&n| p.accumulate("P", n, 1.0));
            let face = Mesh::single(Zone::new(side, "DEFA", on));
            let material = characteristics::<f64>(&model, &[]);
            let follower = Follower::pressure(&nodes, &model, &material, &p, &face).unwrap();
            // The side loses its height.
            let mut u = u.map(|_| 0.0);
            points.iter().enumerate().for_each(|(n, p)| u.accumulate("UY", n, -p[1]));
            let e = follower.act(&nodes, &u, 1.0, &mut NodeField::default(), None).unwrap_err();
            assert!(e.message.contains("ecrase"), "{e}");
        }
    }
}
