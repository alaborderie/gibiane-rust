//! Sweeps, transition meshes and free triangulation.

use crate::build::{CROSSED, Grading, Style, check_unfolded, line_mesh, side_chain, sweep};
use crate::meridian::crosses_axis;
use crate::overlap::check_continuation;
use crate::topology::{SolidCheck, area_vector, signed_volume, turns_back};
use crate::{change_kind, mesh_error, polyline, polylines, reverse};
use gibiane_core::mesh::{
    MAX_NODES, add, check_connectivity, connectivity, cross, dot, norm, scale, sub, unit,
};
use gibiane_core::{ElemKind, Error, Mesh, NodeId, NodeStore, Result, Zone};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::rc::Rc;

/// Rotation by `angle` degrees about the axis through `centre` along `axis`.
pub fn rotation(centre: [f64; 3], axis: [f64; 3], angle: f64) -> Result<impl Fn([f64; 3]) -> [f64; 3]> {
    let k = unit(axis)?;
    let (sin, cos) = angle.to_radians().sin_cos();
    Ok(move |p: [f64; 3]| {
        let r = sub(p, centre);
        let along = scale(k, dot(k, r) * (1.0 - cos));
        add(centre, add(add(scale(r, cos), scale(cross(k, r), sin)), along))
    })
}

/// Path followed by the nodes of a swept mesh.
#[derive(Clone, Copy, Debug)]
pub enum Path {
    Translation([f64; 3]),
    /// Angle in degrees.
    Rotation {
        centre: [f64; 3],
        axis: [f64; 3],
        angle: f64,
    },
}

impl Path {
    fn at(&self, p: [f64; 3], t: f64) -> Result<[f64; 3]> {
        Ok(match *self {
            Self::Translation(v) => add(p, scale(v, t)),
            Self::Rotation { centre, axis, angle } => rotation(centre, axis, angle * t)?(p),
        })
    }

    fn is_full_turn(&self) -> bool {
        matches!(*self, Self::Rotation { angle, .. } if (angle.abs() - 360.0).abs() < 1e-9)
    }

    /// Checks the sweep moves every node, and returns the path length of the
    /// farthest one.
    fn length(&self, nodes: &NodeStore, base: &[NodeId]) -> Result<f64> {
        match *self {
            Self::Translation(v) if norm(v) > 0.0 => Ok(norm(v)),
            Self::Translation(_) => Err(mesh_error("vecteur de translation nul")),
            Self::Rotation { centre, axis, angle } => {
                if angle == 0.0 || angle.abs() > 360.0 + 1e-9 {
                    return Err(mesh_error("angle de rotation nul ou superieur a 360 degres"));
                }
                let k = unit(axis)?;
                let far = base.iter().map(|&n| norm(cross(sub(nodes.xyz(n), centre), k))).fold(0.0, f64::max);
                Ok(far * angle.abs().to_radians())
            }
        }
    }
}

/// The nodes that a rotation leaves in place: those on its axis, within rounding.
fn on_axis(nodes: &NodeStore, base: &[NodeId], path: Path) -> Result<HashSet<NodeId>> {
    let Path::Rotation { centre, axis, .. } = path else { return Ok(HashSet::new()) };
    let k = unit(axis)?;
    let radii: Vec<f64> = base.iter().map(|&n| norm(cross(sub(nodes.xyz(n), centre), k))).collect();
    let far = radii.iter().copied().fold(0.0, f64::max);
    let size = base.iter().flat_map(|&n| nodes.xyz(n)).fold(0.0_f64, |m, x| m.max(x.abs()));
    let near = (1e-9 * far).max(16.0 * f64::EPSILON * size);
    Ok(base.iter().zip(radii).filter(|&(_, r)| r <= near).map(|(&n, _)| n).collect())
}

/// Refuses a surface swept around an axis from both of its sides. One that reaches
/// the axis must lie in a half plane bounded by it: only then are the volumes it
/// sweeps known to be sound.
fn check_profile(nodes: &NodeStore, base: &Mesh, path: Path, still: &HashSet<NodeId>) -> Result<()> {
    let Path::Rotation { centre, axis, .. } = path else { return Ok(()) };
    let k = unit(axis)?;
    let radial = |n: NodeId| {
        let r = sub(nodes.xyz(n), centre);
        sub(r, scale(k, dot(k, r)))
    };
    let all = base.nodes();
    let far = all.iter().map(|&n| radial(n)).max_by(|&a, &b| norm(a).total_cmp(&norm(b)));
    let size = far.map_or(0.0, norm);
    if size <= 0.0 || still.len() == all.len() {
        return Err(mesh_error("VOLU ROTA : surface sur l'axe de rotation, volume nul"));
    }
    let side = scale(far.unwrap_or_default(), 1.0 / size);
    let across = cross(k, side);
    let meridian = |list: &[NodeId]| list.iter().all(|&n| dot(radial(n), across).abs() <= 1e-6 * size);
    // Signed distances of nodes from the axis along each of two directions across it, and
    // the largest distance. Taken element by element: separate parts of a profile need
    // not share a half plane, and rounding far from the origin may move nodes out of one.
    // Positive all over an element along either direction, they keep it off the axis.
    // The first direction is that of its farthest node. The second is the one square to
    // the axis in the plane of the element, whatever its skew. A flat element beside the
    // axis that changes sign along it is refused: it would sweep back over itself.
    let signed = |list: &[NodeId]| {
        let at: Vec<_> =
            list.iter().map(|&n| if still.contains(&n) { [0.0; 3] } else { radial(n) }).collect();
        let far = at.iter().copied().max_by(|&a, &b| norm(a).total_cmp(&norm(b))).unwrap_or_default();
        let size = norm(far);
        let outline: Vec<_> = list.iter().map(|&n| sub(nodes.xyz(n), nodes.xyz(list[0]))).collect();
        let across = cross(k, area_vector(&outline));
        let outward = dot(across, at.iter().copied().fold([0.0; 3], add)).signum();
        let mut directions = vec![scale(far, 1.0 / size)];
        // Rounding alone would choose it for an element without area seen this way.
        if norm(across) > 1e-9 * size * size {
            directions.push(scale(across, outward / norm(across)));
        }
        let view = |d: [f64; 3]| at.iter().map(|&r| dot(r, d)).collect::<Vec<_>>();
        (directions.into_iter().map(view).collect::<Vec<_>>(), size)
    };
    let both_sides =
        |at: &[f64], size: f64| at.iter().any(|&x| x < -1e-9 * size) && at.iter().any(|&x| x > 1e-9 * size);
    let crossed = |e: &[NodeId]| {
        let (views, size) = signed(e);
        views.iter().all(|at| both_sides(at, size))
    };
    if base
        .zones
        .iter()
        .any(|z| z.elements().any(|e| z.kind.corners().iter().all(|&i| still.contains(&e[i]))))
    {
        return Err(mesh_error("VOLU ROTA : element plat sur l'axe de rotation"));
    }
    let torn = || mesh_error("VOLU ROTA : la surface passe d'un cote a l'autre de l'axe");
    if base.zones.iter().any(|z| z.elements().any(crossed)) {
        return Err(torn());
    }
    if !still.is_empty() {
        if !meridian(&all) {
            return Err(Error::unsupported(
                "VOLU ROTA d'une surface qui touche l'axe sans etre dans un demi-plan meridien",
            ));
        }
        // Apart from the axis, separate parts of a profile may face each other. All its
        // nodes outline no element: only the first direction has a meaning.
        let (views, size) = signed(&all);
        if both_sides(&views[0], size) {
            return Err(torn());
        }
    }
    // The middle of a side stays in place just when both its ends do: otherwise the
    // solids on each side of a layer would have different nodes there, or the same twice.
    for zone in base.zones.iter().filter(|z| z.kind.is_quadratic()) {
        let bent = |e: &[NodeId]| {
            let on = |i: usize| still.contains(&e[i % e.len()]);
            (0..e.len()).step_by(2).any(|i| on(i + 1) != (on(i) && on(i + 2)))
        };
        if zone.elements().any(bent) {
            return Err(Error::unsupported("VOLU ROTA : cote courbe contre l'axe de rotation"));
        }
        // Nodes on one side of the axis do not keep a curved side or face there.
        let dips = |e: &[NodeId]| {
            signed(e).0.iter().all(|at| {
                e.iter().zip(at).any(|(n, &r)| r <= 0.0 && !still.contains(n)) || crosses_axis(zone.kind, at)
            })
        };
        if zone.elements().any(dips) {
            return Err(mesh_error("VOLU ROTA : cote ou face courbe qui traverse l'axe entre ses noeuds"));
        }
    }
    Ok(())
}

/// The solid that an element with corners on the axis sweeps over one layer, or none
/// when its place is not handled. [`check_profile`] has accepted its sides. `at(i, level)` is the node `i` of the element at the
/// start, halfway or at the end of the layer.
fn around_axis(
    kind: ElemKind,
    on: &[bool],
    at: impl Fn(usize, usize) -> NodeId,
) -> Result<Vec<(ElemKind, Vec<NodeId>)>> {
    let face = kind.linear();
    let corners = kind.corners();
    let n = corners.len();
    let fixed: Vec<usize> = (0..n).filter(|&i| on[corners[i]]).collect();
    // Corner `i` of the element, turned so that the axis holds the first ones.
    let first = match fixed[..] {
        [a] => a,
        [a, b] if b == a + 1 => a,
        [0, b] if b == n - 1 => b,
        [_, _] => return Err(mesh_error("VOLU ROTA : la surface passe d'un cote a l'autre de l'axe")),
        _ => return Err(mesh_error("VOLU ROTA : element plat sur l'axe de rotation")),
    };
    let step = if kind.is_quadratic() { 2 } else { 1 };
    let turned = |i: usize| (first * step + i) % kind.nodes();
    let low = |i: usize| at(turned(i), 0);
    let middle = |i: usize| at(turned(i), 1);
    let high = |i: usize| at(turned(i), 2);
    let edge_on_axis = fixed.len() == 2;
    use ElemKind::{Pr15, Pri6, Py13, Pyr5, Te10, Tet4};
    Ok(match (face, edge_on_axis, kind.is_quadratic()) {
        (ElemKind::Tri3, false, false) => vec![(Pyr5, vec![low(1), low(2), high(2), high(1), low(0)])],
        (ElemKind::Tri3, true, false) => vec![(Tet4, vec![low(0), low(1), low(2), high(2)])],
        (ElemKind::Qua4, true, false) => {
            vec![(Pri6, vec![low(0), low(3), high(3), low(1), low(2), high(2)])]
        }
        // Two pyramids from the corner on the axis to the two sides away from it.
        (ElemKind::Qua4, false, false) => vec![
            (Pyr5, vec![low(1), low(2), high(2), high(1), low(0)]),
            (Pyr5, vec![low(2), low(3), high(3), high(2), low(0)]),
        ],
        (ElemKind::Tri3, false, true) => {
            let ring = [low(2), low(3), low(4), middle(4), high(4), high(3), high(2), middle(2)];
            let apex = [low(1), low(5), high(5), high(1), low(0)];
            vec![(Py13, ring.into_iter().chain(apex).collect())]
        }
        (ElemKind::Tri3, true, true) => {
            let base = [low(0), low(1), low(2), low(3), low(4), low(5)];
            vec![(Te10, base.into_iter().chain([high(5), high(3), middle(4), high(4)]).collect())]
        }
        (ElemKind::Qua4, true, true) => {
            let lower = [low(0), low(7), low(6), middle(6), high(6), high(7)];
            let upright = [low(1), low(5), high(5)];
            let upper = [low(2), low(3), low(4), middle(4), high(4), high(3)];
            vec![(Pr15, lower.into_iter().chain(upright).chain(upper).collect())]
        }
        _ => {
            return Err(Error::unsupported(
                "VOLU ROTA : QUA8 avec un seul sommet sur l'axe, mailler la surface en TRI6",
            ));
        }
    })
}

/// `ROTA` on a line: the surface it sweeps.
pub fn revolve_line(
    nodes: &mut NodeStore,
    base: &Mesh,
    path: Path,
    grading: Grading,
    style: &Style,
) -> Result<Mesh> {
    let chain = side_chain(base, style)?;
    if !on_axis(nodes, &chain, path)?.is_empty() {
        return Err(Error::unsupported("balayage d'un noeud situe sur l'axe de rotation"));
    }
    let fractions = grading.fractions(path.length(nodes, &chain)?)?;
    let start: Vec<_> = chain.iter().map(|&n| nodes.xyz(n)).collect();
    // A full turn ends on the line it started from.
    let last = path.is_full_turn().then_some(chain.as_slice());
    if last.is_some() && fractions.len() < 4 {
        return Err(mesh_error("un tour complet demande au moins 3 elements"));
    }
    let grid = sweep(nodes, &chain, last, &fractions, style, |i, t| path.at(start[i], t))?;
    grid.surface(style)
}

/// Splits a prism into tetrahedra, each quadrilateral face cut from the vertex
/// that ranks lowest so that neighbours agree.
fn split_prism(element: [NodeId; 6], rank: [usize; 3]) -> [[NodeId; 4]; 3] {
    let mut order = [0, 1, 2];
    order.sort_by_key(|&i| rank[i]);
    let [a, b, c] = order.map(|i| element[i]);
    let [d, e, f] = order.map(|i| element[i + 3]);
    [[a, b, c, f], [a, b, f, e], [a, e, f, d]]
}

/// Do the tetrahedra of [`split_prism`] turn the other way than their prism?
fn split_turns([a, b, c]: [usize; 3]) -> bool {
    (a > b) ^ (b > c) ^ (a > c)
}

/// Places of the ten nodes of a TE10 as pairs of corners: a corner twice, or the
/// two ends of an edge.
const TE10_PAIRS: [[usize; 2]; 10] =
    [[0, 0], [0, 1], [1, 1], [1, 2], [2, 2], [2, 0], [0, 3], [1, 3], [2, 3], [3, 3]];

/// Kind and exact number of the elements `VOLU` makes from each zone of a
/// TRI3 and QUA4, or TRI6 and QUA8, surface.
pub fn swept_elements(base: &Mesh, layers: usize, tetrahedra: bool) -> Vec<(ElemKind, usize)> {
    base.zones
        .iter()
        .map(|zone| {
            let (kind, per) = match (tetrahedra, zone.kind) {
                // Three per prism: one prism for a triangle, two for a quadrilateral.
                (true, face) if face.is_quadratic() => (ElemKind::Te10, 3 * (face.corners().len() - 2)),
                (true, face) => (ElemKind::Tet4, 3 * (face.nodes() - 2)),
                (false, ElemKind::Qua4) => (ElemKind::Cub8, 1),
                (false, ElemKind::Qua8) => (ElemKind::Cu20, 1),
                (false, ElemKind::Tri6) => (ElemKind::Pr15, 1),
                (false, _) => (ElemKind::Pri6, 1),
            };
            let faces = zone.conn.len() / zone.kind.nodes();
            (kind, faces.saturating_mul(layers).saturating_mul(per))
        })
        .collect()
}

/// Checks that `VOLU` can sweep this surface; tells whether it has middle nodes.
fn check_swept(base: &Mesh, tetrahedra: bool) -> Result<bool> {
    let quadratic = base.zones.iter().any(|z| z.kind.is_quadratic());
    for zone in &base.zones {
        match (tetrahedra, zone.kind) {
            (_, ElemKind::Qua4 | ElemKind::Tri3) if quadratic => {
                return Err(Error::unsupported(
                    "VOLU d'une surface melant elements lineaires et quadratiques",
                ));
            }
            (_, ElemKind::Qua4 | ElemKind::Tri3 | ElemKind::Tri6) | (false, ElemKind::Qua8) => {}
            (true, ElemKind::Qua8) => {
                return Err(Error::unsupported("VOLU en TE10 a partir de QUA8 : mailler la surface en TRI6"));
            }
            _ => {
                return Err(Error::unsupported(
                    "VOLU a partir d'autres elements que TRI3, QUA4, TRI6 et QUA8",
                ));
            }
        }
    }
    if base.element_count() == 0 {
        return Err(mesh_error("VOLU : surface vide"));
    }
    Ok(quadratic)
}

/// `VOLU` with `TRAN` or `ROTA`: the volume swept by a surface. TRI3 and QUA4 give
/// prisms and hexahedra, or tetrahedra when `tetrahedra` is set. TRI6 and QUA8 give
/// PR15 and CU20, or TE10 for TRI6 when it is set; mid-side nodes follow the path.
/// A volume goes on from its second face.
pub fn sweep_surface(
    nodes: &mut NodeStore,
    base: &Mesh,
    path: Path,
    grading: Grading,
    tetrahedra: bool,
    color: &str,
) -> Result<Mesh> {
    if is_solid(base) {
        let added = sweep_surface(nodes, &*face(base, 2)?, path, grading, tetrahedra, color)?;
        return joined(nodes, base, &added);
    }
    let base = &without_empty_zones(base);
    check_swept(base, tetrahedra)?;
    let base_nodes = base.nodes();
    let still = on_axis(nodes, &base_nodes, path)?;
    check_profile(nodes, base, path, &still)?;
    let fractions = grading.fractions(path.length(nodes, &base_nodes)?)?;
    // A full turn ends on the surface it started from.
    let last = path.is_full_turn().then(|| base_nodes.iter().map(|&n| (n, n)).collect());
    if last.is_some() && fractions.len() < 4 {
        return Err(mesh_error("un tour complet demande au moins 3 elements"));
    }
    if let Path::Rotation { angle, .. } = path
        && !still.is_empty()
        && fractions.windows(2).any(|w| (w[1] - w[0]) * angle.abs() >= 180.0 - 1e-9)
    {
        return Err(mesh_error(
            "VOLU ROTA : contre l'axe, chaque couche doit tourner de moins de 180 degres",
        ));
    }
    let style = Solids { tetrahedra, color, checked: false, still: &still };
    let volume = extrude(nodes, base, last, &fractions, &style, |_, xyz, t| path.at(xyz, t))?;
    // The cuts of a layer across its curved sides may fold where the profile is sound.
    if matches!(path, Path::Rotation { .. }) {
        let check = SolidCheck::new(ElemKind::Te10);
        let folded =
            |e: &[NodeId]| check.sign(&e.iter().map(|&n| nodes.xyz(n)).collect::<Vec<_>>()).is_none();
        if volume.zones.iter().any(|z| z.kind == ElemKind::Te10 && z.elements().any(folded)) {
            return Err(mesh_error("VOLU ROTA : cotes trop courbes, un element TE10 serait retourne"));
        }
    }
    Ok(volume)
}

fn is_solid(mesh: &Mesh) -> bool {
    mesh.filled().any(|z| z.kind.dim() == 3)
}

fn without_empty_zones(mesh: &Mesh) -> Mesh {
    Mesh { zones: mesh.filled().cloned().collect(), sides: mesh.sides.clone() }
}

/// The volumes `a` then `b`, which starts from the last face of `a` and must stay
/// outside it.
fn joined(nodes: &NodeStore, a: &Mesh, b: &Mesh) -> Result<Mesh> {
    check_continuation(nodes, a, b)?;
    let mut out = crate::unite(a, b)?;
    out.sides = vec![face(a, 1)?, face(b, 2)?];
    Ok(out)
}

/// `FACE`: face 1 of a swept volume is the surface it started from, face 2 the one it
/// ended on, face 3 all the others, their normals outward.
pub fn face(volume: &Mesh, rank: i64) -> Result<Rc<Mesh>> {
    if volume.element_count() == 0 || volume.filled().any(|z| z.kind.dim() != 3) {
        return Err(mesh_error("FACE : le maillage doit etre un volume"));
    }
    let [first, last] = volume.sides.as_slice() else {
        return Err(mesh_error("FACE : ce volume n'a pas de faces, il ne sort pas directement de VOLU"));
    };
    match rank {
        1 => Ok(first.clone()),
        2 => Ok(last.clone()),
        3 => {
            let [first, last] = [first, last].map(|f| f.nodes().into_iter().collect::<HashSet<_>>());
            let within = |e: &[NodeId], face: &HashSet<NodeId>| e.iter().all(|n| face.contains(n));
            let around = crate::select_elements(&crate::envelope(volume)?, |e| {
                !within(e, &first) && !within(e, &last)
            });
            if around.zones.is_empty() {
                return Err(mesh_error("FACE : ce volume n'a pas de face laterale"));
            }
            Ok(Rc::new(around))
        }
        _ => Err(mesh_error(format!("FACE {rank} : un volume de VOLU a les faces 1, 2 et 3"))),
    }
}

/// Matches the nodes of two surfaces that have the same elements in the same order.
fn homeomorphic(base: &Mesh, top: &Mesh) -> Result<HashMap<NodeId, NodeId>> {
    let refuse =
        |why: &str| Err(mesh_error(format!("VOLU : les deux surfaces ne se correspondent pas, {why}")));
    let kinds = |m: &Mesh| m.zones.iter().map(|z| z.kind).collect::<BTreeSet<_>>();
    if kinds(base) != kinds(top) {
        return refuse("elles n'ont pas les memes types d'elements");
    }
    let mut map = HashMap::new();
    let mut taken = HashSet::new();
    for kind in kinds(base) {
        let conn = |m: &Mesh| -> Vec<NodeId> {
            m.zones.iter().filter(|z| z.kind == kind).flat_map(|z| z.conn.iter().copied()).collect()
        };
        let (from, to) = (conn(base), conn(top));
        if from.len() != to.len() {
            return refuse(&format!("elles n'ont pas le meme nombre de {}", kind.name()));
        }
        for (&a, &b) in from.iter().zip(&to) {
            let new = !map.contains_key(&a);
            if *map.entry(a).or_insert(b) != b || (new && !taken.insert(b)) {
                return refuse("leurs elements ne sont pas relies dans le meme ordre");
            }
            if a == b {
                return refuse("elles ont des noeuds communs");
            }
        }
    }
    if map.values().any(|b| map.contains_key(b)) {
        return refuse("elles ont des noeuds communs");
    }
    Ok(map)
}

/// `VOLU` between two surfaces with the same elements in the same order, along the
/// straight lines that join their nodes. A first volume goes on from its second face,
/// and a second one is reached by its first face. Refused when the surfaces touch,
/// cross or are twisted, however little.
pub fn ruled_volume(
    nodes: &mut NodeStore,
    base: &Mesh,
    top: &Mesh,
    grading: Grading,
    tetrahedra: bool,
    color: &str,
) -> Result<Mesh> {
    if is_solid(base) {
        let added = ruled_volume(nodes, &*face(base, 2)?, top, grading, tetrahedra, color)?;
        return joined(nodes, base, &added);
    }
    if is_solid(top) {
        let added = ruled_volume(nodes, base, &*face(top, 1)?, grading, tetrahedra, color)?;
        return joined(nodes, &added, top);
    }
    let (base, top) = (&without_empty_zones(base), &without_empty_zones(top));
    check_swept(base, tetrahedra)?;
    let last = homeomorphic(base, top)?;
    let start = base.zones[0].conn[0];
    let fractions = grading.fractions(nodes.distance(start, last[&start]))?;
    let ends: HashMap<NodeId, [f64; 3]> = last.iter().map(|(&a, &b)| (a, nodes.xyz(b))).collect();
    let style = Solids { tetrahedra, color, checked: true, still: &HashSet::new() };
    extrude(nodes, base, Some(last), &fractions, &style, |n, xyz, t| {
        Ok(add(xyz, scale(sub(ends[&n], xyz), t)))
    })
}

/// What [`extrude`] builds.
struct Solids<'a> {
    tetrahedra: bool,
    color: &'a str,
    /// Refuse the elements whose Jacobian changes sign, and neighbours of opposite
    /// orientations.
    checked: bool,
    /// Nodes of the base that do not move, those on the axis of a rotation.
    still: &'a HashSet<NodeId>,
}

/// Layers of solids over a surface that [`check_swept`] accepts. `at` places a node of
/// the base, at its position, at a fraction of the way. `last` gives the nodes of the
/// last layer when they exist already.
fn extrude(
    nodes: &mut NodeStore,
    base: &Mesh,
    last: Option<HashMap<NodeId, NodeId>>,
    fractions: &[f64],
    &Solids { tetrahedra, color, checked, still }: &Solids,
    at: impl Fn(NodeId, [f64; 3], f64) -> Result<[f64; 3]>,
) -> Result<Mesh> {
    let quadratic = base.zones.iter().any(|z| z.kind.is_quadratic());
    let base_nodes = base.nodes();
    let layers_count = fractions.len() - 1;
    // Halfway through a quadratic layer, CU20 and PR15 have nodes above their corners and
    // a TE10 above every node of its base.
    let halfway: Vec<NodeId> = if !quadratic {
        Vec::new()
    } else if tetrahedra {
        base_nodes.clone()
    } else {
        let corners: HashSet<NodeId> = base
            .zones
            .iter()
            .flat_map(|z| z.elements().flat_map(|e| z.kind.corners().iter().map(|&i| e[i])))
            .collect();
        base_nodes.iter().copied().filter(|n| corners.contains(n)).collect()
    };
    let new_nodes = base_nodes.len().saturating_mul(layers_count - usize::from(last.is_some()));
    nodes.reserve(new_nodes.saturating_add(halfway.len().saturating_mul(layers_count)))?;
    let sizes = swept_elements(base, layers_count, tetrahedra);
    // Zones of one kind may end up in one connectivity list.
    for &(kind, _) in &sizes {
        let same = sizes.iter().filter(|s| s.0 == kind);
        check_connectivity(kind, same.fold(0, |n, s| n.saturating_add(s.1)))?;
    }
    let identity: HashMap<NodeId, NodeId> = base_nodes.iter().map(|&n| (n, n)).collect();
    let mut lift = |from: &[NodeId], t: f64| -> Result<HashMap<NodeId, NodeId>> {
        from.iter()
            .map(|&n| {
                if still.contains(&n) {
                    return Ok((n, n));
                }
                let (xyz, density) = (at(n, nodes.xyz(n), t)?, nodes.density(n));
                Ok((n, nodes.add(xyz, density)?))
            })
            .collect()
    };
    let mut layers = vec![identity];
    let mut middles = Vec::with_capacity(layers_count);
    for (j, pair) in fractions.windows(2).enumerate() {
        middles.push(lift(&halfway, 0.5 * (pair[0] + pair[1]))?);
        layers.push(match &last {
            Some(last) if j + 1 == layers_count => last.clone(),
            _ => lift(&base_nodes, pair[1])?,
        });
    }
    let rank: HashMap<NodeId, usize> = base_nodes.iter().enumerate().map(|(i, &n)| (n, i)).collect();
    let mut out = Mesh::default();
    // Of the elements over each one of the base, before any is turned.
    let mut signs: Vec<f64> = Vec::new();
    // Solids of the elements with a corner on the axis, which have kinds of their own.
    let mut pointed: Vec<(ElemKind, Vec<NodeId>)> = Vec::new();
    for (zone, (kind, elements)) in base.zones.iter().zip(sizes) {
        let mut conn = connectivity(kind, elements)?;
        // Of each prism cut in three.
        let mut turned_over: Vec<bool> = Vec::new();
        for (pair, middle) in layers.windows(2).zip(&middles) {
            for e in zone.elements() {
                let on: Vec<bool> = e.iter().map(|n| still.contains(n)).collect();
                if !tetrahedra && on.contains(&true) {
                    let level = |i: usize, level: usize| match level {
                        0 => pair[0][&e[i]],
                        2 => pair[1][&e[i]],
                        _ => middle[&e[i]],
                    };
                    pointed.extend(around_axis(zone.kind, &on, level)?);
                    continue;
                }
                if kind == ElemKind::Te10 {
                    // Positions in the prism: corner of the TRI6 and level.
                    let ranks = [0, 2, 4].map(|i| rank[&e[i]]);
                    turned_over.push(split_turns(ranks));
                    let split = split_prism([0, 1, 2, 3, 4, 5], ranks);
                    for corners in split {
                        // A corner on the axis is the same node at both levels.
                        let tops = [0, 1, 2, 3].map(|i| corners[i]);
                        if tops.iter().enumerate().any(|(i, &a)| {
                            tops[..i].iter().any(|&b| a % 3 == b % 3 && (a == b || on[[0, 2, 4][a % 3]]))
                        }) {
                            continue;
                        }
                        conn.extend(TE10_PAIRS.map(|ends| {
                            let [(a, mut low), (b, mut high)] =
                                ends.map(|i| (corners[i] % 3, corners[i] / 3));
                            // An edge from the axis is in the level of its other end.
                            if a != b && on[[0, 2, 4][a]] {
                                low = high;
                            } else if a != b && on[[0, 2, 4][b]] {
                                high = low;
                            }
                            // Two corners of the triangle: 0 1 2 at 0 2 4, middles between.
                            let n = e[if a.abs_diff(b) == 2 { 5 } else { a + b }];
                            [&pair[0], middle, &pair[1]][low + high][&n]
                        }));
                    }
                    continue;
                }
                if !tetrahedra {
                    conn.extend(e.iter().map(|n| pair[0][n]));
                    if quadratic {
                        conn.extend(zone.kind.corners().iter().map(|&i| middle[&e[i]]));
                    }
                    conn.extend(e.iter().map(|n| pair[1][n]));
                    continue;
                }
                // A quadrilateral is cut through its lowest vertex first.
                let low = (0..e.len()).min_by_key(|&i| rank[&e[i]]).unwrap_or(0);
                let turned: Vec<NodeId> = (0..e.len()).map(|i| e[(low + i) % e.len()]).collect();
                for k in 1..turned.len() - 1 {
                    let tri = [turned[0], turned[k], turned[k + 1]];
                    let prism = [0, 1, 2, 3, 4, 5].map(|i| pair[i / 3][&tri[i % 3]]);
                    let ranks = tri.map(|n| rank[&n]);
                    turned_over.push(split_turns(ranks));
                    for tet in split_prism(prism, ranks) {
                        // Against the axis some have the same node twice: they are empty.
                        if (1..4).all(|i| !tet[..i].contains(&tet[i])) {
                            conn.extend(tet);
                        }
                    }
                }
            }
        }
        if checked {
            let check = SolidCheck::new(kind);
            let per = elements / (zone.len() * layers_count);
            let from = signs.len();
            signs.resize(from + zone.len(), 0.0);
            for (i, element) in conn.chunks_exact(kind.nodes()).enumerate() {
                let points: Vec<_> = element.iter().map(|&n| nodes.xyz(n)).collect();
                let known = &mut signs[from + i / per % zone.len()];
                let turned = turned_over.get(i / 3).is_some_and(|&t| t);
                match check.sign(&points).map(|sign| if turned { -sign } else { sign }) {
                    Some(sign) if *known == 0.0 || *known == sign => *known = sign,
                    _ => return Err(twisted()),
                }
            }
        }
        turn_outward(nodes, kind, color, &mut conn);
        out = out.union(&Mesh::single(Zone::new(kind, color, conn)));
    }
    for (kind, mut conn) in pointed {
        turn_outward(nodes, kind, color, &mut conn);
        out = out.union(&Mesh::single(Zone::new(kind, color, conn)));
    }
    out.zones.retain(|z| !z.is_empty());
    if !still.is_empty() {
        for zone in &out.zones {
            if zone.elements().any(|e| {
                signed_volume(nodes, zone.kind, e).partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater)
            }) {
                return Err(mesh_error("VOLU ROTA : element de volume nul"));
            }
        }
    }
    if checked {
        check_same_side(base, &signs)?;
    }
    let first = if tetrahedra { cut_like_solids(base, &rank) } else { cut_at_axis(base, still) };
    let end = &layers[layers_count];
    let image = |z: &Zone| Zone { conn: z.conn.iter().map(|n| end[n]).collect(), ..z.clone() };
    let top = Mesh { zones: first.zones.iter().map(image).collect(), sides: Vec::new() };
    out.sides = vec![Rc::new(Mesh { sides: Vec::new(), ..first }), Rc::new(top)];
    Ok(out)
}

/// Turns the elements of negative volume over.
fn turn_outward(nodes: &NodeStore, kind: ElemKind, color: &str, conn: &mut [NodeId]) {
    for element in conn.chunks_exact_mut(kind.nodes()) {
        if signed_volume(nodes, kind, element) < 0.0 {
            let turned = reverse(&Mesh::single(Zone::new(kind, color, element.to_vec())));
            element.copy_from_slice(&turned.zones[0].conn);
        }
    }
}

/// A quadrilateral with one corner on the axis is the base of two pyramids from that
/// corner: its face is cut in two through it.
fn cut_at_axis(base: &Mesh, still: &HashSet<NodeId>) -> Mesh {
    let mut out = Mesh::default();
    for zone in &base.zones {
        let (mut whole, mut halves) = (Vec::new(), Vec::new());
        for e in zone.elements() {
            let on: Vec<usize> = (0..e.len()).filter(|&i| still.contains(&e[i])).collect();
            match (zone.kind, &on[..]) {
                (ElemKind::Qua4, &[a]) => halves.extend([0, 1, 2, 0, 2, 3].map(|i| e[(a + i) % 4])),
                _ => whole.extend_from_slice(e),
            }
        }
        out.zones.push(Zone { conn: whole, ..zone.clone() });
        if !halves.is_empty() {
            out.zones.push(Zone { kind: ElemKind::Tri3, conn: halves, ..zone.clone() });
        }
    }
    out.zones.retain(|z| !z.is_empty());
    out
}

fn twisted() -> Error {
    mesh_error(
        "VOLU : elements plats ou retournes, les deux surfaces se touchent, se croisent, sont de sens opposes \
         (INVE) ou leurs noeuds ne se font pas face",
    )
}

/// The faces of the tetrahedra on their base: a quadrilateral is cut in two.
fn cut_like_solids(base: &Mesh, rank: &HashMap<NodeId, usize>) -> Mesh {
    let cut = |z: &Zone| {
        if z.kind != ElemKind::Qua4 {
            return z.clone();
        }
        let halves = z.elements().flat_map(|e| {
            let low = (0..4).min_by_key(|&i| rank[&e[i]]).unwrap_or(0);
            [0, 1, 2, 0, 2, 3].map(|i| e[(low + i) % 4])
        });
        Zone { kind: ElemKind::Tri3, conn: halves.collect(), ..z.clone() }
    };
    Mesh { zones: base.zones.iter().map(cut).collect(), sides: Vec::new() }
}

/// Where a surface crosses the other, the solids turn over from one element to the
/// next. Neighbours of the base that turn the same way must give the same sign.
pub(crate) fn check_same_side(base: &Mesh, signs: &[f64]) -> Result<()> {
    // How many elements share each edge, and the sum of their sides.
    let mut edges: HashMap<(NodeId, NodeId), (usize, f64)> = HashMap::new();
    let elements = base.zones.iter().flat_map(|z| z.elements().map(move |e| (z.kind.corners(), e)));
    for ((corners, e), &sign) in elements.zip(signs) {
        for (i, &at) in corners.iter().enumerate() {
            let (a, b) = (e[at], e[corners[(i + 1) % corners.len()]]);
            // Neighbours that turn the same way run along their edge in opposite ways.
            let around = edges.entry((a.min(b), a.max(b))).or_default();
            around.0 += 1;
            around.1 += if a < b { sign } else { -sign };
        }
    }
    // More than two elements around an edge say nothing of each other.
    if edges.values().any(|&(count, sum)| count == 2 && sum != 0.0) { Err(twisted()) } else { Ok(()) }
}

/// Point at normalised arc length `s` of a polyline.
fn along(points: &[[f64; 3]], at: &[f64], s: f64) -> [f64; 3] {
    let i = at.partition_point(|&a| a < s).clamp(1, at.len() - 1);
    let span = at[i] - at[i - 1];
    let w = if span > 0.0 { (s - at[i - 1]) / span } else { 0.0 };
    add(points[i - 1], scale(sub(points[i], points[i - 1]), w))
}

fn arc_fractions(points: &[[f64; 3]]) -> Result<Vec<f64>> {
    let mut s = vec![0.0];
    for p in points.windows(2) {
        s.push(s[s.len() - 1] + norm(sub(p[1], p[0])));
    }
    let total = s[s.len() - 1];
    if total.is_nan() || total <= 0.0 {
        return Err(mesh_error("ligne de longueur nulle"));
    }
    Ok(s.iter().map(|x| x / total).collect())
}

/// Makes the ring `b` start at its node closest to the start of `a`: which segment
/// each of them was described from does not twist the surface. Refuses rings that turn
/// opposite ways.
fn face_ring(nodes: &NodeStore, a: &[NodeId], b: &mut [NodeId]) -> Result<()> {
    let area = |c: &[NodeId]| {
        let origin = nodes.xyz(c[0]);
        area_vector(&c[1..].iter().map(|&n| sub(nodes.xyz(n), origin)).collect::<Vec<_>>())
    };
    if dot(area(a), area(b)) < 0.0 {
        return Err(mesh_error(format!("COUT : {CROSSED}")));
    }
    let gap = |n: NodeId| nodes.distance(a[0], n);
    let count = b.len() - 1;
    // The first of equally close nodes, so that a ring already facing stays.
    let start = (1..count).fold(0, |best, i| if gap(b[i]) < gap(b[best]) { i } else { best });
    b[..count].rotate_left(start);
    b[count] = b[0];
    Ok(())
}

/// `COUT`: triangles between two lines cut differently. The element count
/// varies evenly from one line to the other across the layers.
pub fn transition(
    nodes: &mut NodeStore,
    a: &Mesh,
    b: &Mesh,
    layers: Option<i64>,
    density: f64,
    style: &Style,
) -> Result<Mesh> {
    let linear = Style { elem: Some(ElemKind::Tri3), color: style.color.clone() };
    let (ca, mut cb) = (side_chain(a, &linear)?, side_chain(b, &linear)?);
    let xyz = |nodes: &NodeStore, c: &[NodeId]| c.iter().map(|&n| nodes.xyz(n)).collect::<Vec<_>>();
    let closed = |c: &[NodeId]| c[0] == c[c.len() - 1];
    let rings = closed(&ca) && closed(&cb);
    if rings {
        face_ring(nodes, &ca, &mut cb)?;
    }
    let (pa, pb) = (xyz(nodes, &ca), xyz(nodes, &cb));
    let (sa, sb) = (arc_fractions(&pa)?, arc_fractions(&pb)?);
    let gap = nodes.distance(ca[0], cb[0]);
    let layers = match layers {
        Some(n) if n > 0 => n as usize,
        Some(_) => return Err(mesh_error("COUT : nombre de couches nul ou negatif")),
        None if density > 0.0 => (gap / density).round().max(1.0) as usize,
        None => 1,
    };
    let (na, nb) = (ca.len() - 1, cb.len() - 1);
    // Segments of the row `k` layers away from `a`.
    let segments = |k: usize| {
        let t = k as f64 / layers as f64;
        (na as f64 + (nb as f64 - na as f64) * t).round().max(1.0) as usize
    };
    // Every inner row holds two nodes at least, so more layers than the node cap
    // never fit and need not be counted one by one.
    let new_nodes = if layers > MAX_NODES {
        usize::MAX
    } else {
        (1..layers).try_fold(0usize, |sum, k| sum.checked_add(segments(k) + 1)).unwrap_or(usize::MAX)
    };
    nodes.reserve(new_nodes)?;
    check_connectivity(ElemKind::Tri3, layers.saturating_mul(na.saturating_add(nb)))?;
    let mut rows = vec![(ca.clone(), sa.clone())];
    for k in 1..layers {
        let t = k as f64 / layers as f64;
        let count = segments(k);
        let mut row = Vec::with_capacity(count + 1);
        let s: Vec<f64> = (0..=count).map(|i| i as f64 / count as f64).collect();
        for (i, &s) in s.iter().enumerate() {
            // Lines that share an end keep it, instead of a stack of copies.
            row.push(if rings && i == count {
                // A ring has no seam.
                row[0]
            } else if i == 0 && ca[0] == cb[0] {
                ca[0]
            } else if i == count && ca[na] == cb[nb] {
                ca[na]
            } else {
                let (p, q) = (along(&pa, &sa, s), along(&pb, &sb, s));
                nodes.add(add(p, scale(sub(q, p), t)), density)?
            });
        }
        rows.push((row, s));
    }
    rows.push((cb.clone(), sb));
    let mut conn: Vec<NodeId> = Vec::new();
    // Where the two lines meet, one side of a triangle has no length.
    let mut add_triangle = |t: [NodeId; 3]| {
        if t[0] != t[1] && t[1] != t[2] && t[2] != t[0] {
            conn.extend(t);
        }
    };
    for pair in rows.windows(2) {
        let ((low, ls), (high, hs)) = (&pair[0], &pair[1]);
        let (mut i, mut j) = (0, 0);
        while i + 1 < low.len() || j + 1 < high.len() {
            let advance_low = j + 1 == high.len() || (i + 1 < low.len() && ls[i + 1] <= hs[j + 1]);
            if advance_low {
                add_triangle([low[i], low[i + 1], high[j]]);
                i += 1;
            } else {
                add_triangle([low[i], high[j + 1], high[j]]);
                j += 1;
            }
        }
    }
    if conn.is_empty() {
        return Err(mesh_error("COUT : les deux lignes sont confondues"));
    }
    check_unfolded(nodes, "COUT", CROSSED, ElemKind::Tri3, &conn)?;
    let right: Vec<NodeId> = rows.iter().map(|r| r.0[r.0.len() - 1]).collect();
    let left: Vec<NodeId> = rows.iter().rev().map(|r| r.0[0]).collect();
    let top: Vec<NodeId> = cb.iter().rev().copied().collect();
    Ok(Mesh {
        zones: vec![Zone::new(ElemKind::Tri3, &style.color, conn)],
        sides: [ca, right, top, left]
            .into_iter()
            .map(|mut c| {
                // A side reduced to a point keeps no element.
                c.dedup();
                Rc::new(if c.len() > 1 { line_mesh(&c, &linear) } else { Mesh::points(c, &style.color) })
            })
            .collect(),
    })
}

/// Most interior points a free triangulation inserts.
const MAX_INTERIOR: usize = 20_000;
/// Most nodes of a contour, since ear clipping is quadratic.
const MAX_CONTOUR: usize = 5_000;

/// Halvings of a curved side before it is taken as straight: its chord is then off
/// by 4^-10 of its height.
pub(crate) const HALVINGS: usize = 10;

type P2 = [f64; 2];

fn turn(a: P2, b: P2, c: P2) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// Is `d` inside the circle through the counterclockwise triangle `abc`?
fn in_circle(a: P2, b: P2, c: P2, d: P2) -> bool {
    let [ax, ay] = [a[0] - d[0], a[1] - d[1]];
    let [bx, by] = [b[0] - d[0], b[1] - d[1]];
    let [cx, cy] = [c[0] - d[0], c[1] - d[1]];
    let (a2, b2, c2) = (ax * ax + ay * ay, bx * bx + by * by, cx * cx + cy * cy);
    let det = ax * (by * c2 - b2 * cy) - ay * (bx * c2 - b2 * cx) + a2 * (bx * cy - by * cx);
    det > 1e-10 * (a2 + b2 + c2).powi(2)
}

struct Triangulation {
    points: Vec<P2>,
    triangles: Vec<[usize; 3]>,
    edges: HashMap<(usize, usize), Vec<usize>>,
    fixed: HashSet<(usize, usize)>,
    /// Twice the area under which three points count as aligned.
    flat: f64,
}

fn edge(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

impl Triangulation {
    fn link(&mut self, t: usize) {
        let [a, b, c] = self.triangles[t];
        for key in [edge(a, b), edge(b, c), edge(c, a)] {
            self.edges.entry(key).or_default().push(t);
        }
    }

    fn unlink(&mut self, t: usize) {
        let [a, b, c] = self.triangles[t];
        for key in [edge(a, b), edge(b, c), edge(c, a)] {
            if let Some(list) = self.edges.get_mut(&key) {
                list.retain(|&x| x != t);
            }
        }
    }

    fn set(&mut self, t: usize, corners: [usize; 3]) {
        self.unlink(t);
        self.triangles[t] = corners;
        self.link(t);
    }

    fn push(&mut self, corners: [usize; 3]) {
        self.triangles.push(corners);
        self.link(self.triangles.len() - 1);
    }

    /// Lawson flips until the listed edges are locally Delaunay.
    fn flip(&mut self, mut stack: Vec<(usize, usize)>) {
        let mut budget = 40 * self.triangles.len() + 100;
        while let Some(key) = stack.pop() {
            if budget == 0 || self.fixed.contains(&key) {
                continue;
            }
            let Some(&[s, t]) = self.edges.get(&key).map(Vec::as_slice) else { continue };
            let ts = self.triangles[s];
            let Some(i) = (0..3).find(|&i| edge(ts[i], ts[(i + 1) % 3]) == key) else { continue };
            let (a, b, c) = (ts[i], ts[(i + 1) % 3], ts[(i + 2) % 3]);
            let Some(d) = self.triangles[t].into_iter().find(|&d| d != a && d != b) else { continue };
            let p = |i: usize| self.points[i];
            if !in_circle(p(a), p(b), p(c), p(d))
                || turn(p(c), p(a), p(d)) <= self.flat
                || turn(p(d), p(b), p(c)) <= self.flat
            {
                continue;
            }
            budget -= 1;
            self.unlink(s);
            self.unlink(t);
            self.triangles[s] = [c, a, d];
            self.triangles[t] = [d, b, c];
            self.link(s);
            self.link(t);
            stack.extend([edge(c, a), edge(a, d), edge(d, b), edge(b, c)]);
        }
    }

    /// Splits the triangle strictly containing `p`, if any.
    fn insert(&mut self, p: P2) -> bool {
        let found = self.triangles.iter().position(|t| {
            let [a, b, c] = t.map(|i| self.points[i]);
            let floor = 1e-6 * turn(a, b, c);
            turn(a, b, p) > floor && turn(b, c, p) > floor && turn(c, a, p) > floor
        });
        let Some(t) = found else { return false };
        let [a, b, c] = self.triangles[t];
        let n = self.points.len();
        self.points.push(p);
        self.set(t, [a, b, n]);
        self.push([b, c, n]);
        self.push([c, a, n]);
        self.flip(vec![edge(a, b), edge(b, c), edge(c, a)]);
        true
    }
}

/// Ear clipping of a counterclockwise simple polygon. Points aligned within rounding,
/// as those of a straight side cut in several segments, make no ear: `flat` is
/// twice the area of the smallest triangle.
fn ears(points: &[P2], flat: f64) -> Result<Vec<[usize; 3]>> {
    let mut left: Vec<usize> = (0..points.len()).collect();
    let mut out = Vec::with_capacity(points.len().saturating_sub(2));
    let mut i = 0;
    let mut misses = 0;
    while left.len() > 3 {
        let n = left.len();
        let (a, b, c) = (left[(i + n - 1) % n], left[i % n], left[(i + 1) % n]);
        let (pa, pb, pc) = (points[a], points[b], points[c]);
        let ear = turn(pa, pb, pc) > flat
            && left.iter().filter(|&&v| v != a && v != b && v != c).all(|&v| {
                let p = points[v];
                turn(pa, pb, p) < -flat || turn(pb, pc, p) < -flat || turn(pc, pa, p) < -flat
            });
        if ear {
            out.push([a, b, c]);
            left.remove(i % n);
            misses = 0;
        } else {
            i += 1;
            misses += 1;
            if misses > n {
                return Err(mesh_error("SURF : contour croise ou degenere"));
            }
        }
        i %= left.len();
    }
    if turn(points[left[0]], points[left[1]], points[left[2]]) <= flat {
        return Err(mesh_error("SURF : contour croise ou degenere"));
    }
    out.push([left[0], left[1], left[2]]);
    Ok(out)
}

fn segment_distance(p: P2, a: P2, b: P2) -> f64 {
    let d = [b[0] - a[0], b[1] - a[1]];
    let w = ((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / (d[0] * d[0] + d[1] * d[1]);
    let w = w.clamp(0.0, 1.0);
    (p[0] - a[0] - w * d[0]).hypot(p[1] - a[1] - w * d[1])
}

/// Do two segments that share no end meet?
fn segments_meet([a, b]: [P2; 2], [c, d]: [P2; 2]) -> bool {
    let apart = |k: usize| a[k].max(b[k]) < c[k].min(d[k]) || c[k].max(d[k]) < a[k].min(b[k]);
    !apart(0) && !apart(1) && turn(a, b, c) * turn(a, b, d) <= 0.0 && turn(c, d, a) * turn(c, d, b) <= 0.0
}

/// A side of a contour as a parabola: its ends, and the point where its end tangents meet.
pub(crate) type Side = [P2; 3];

/// The two halves of a side.
fn halves([a, m, b]: Side) -> [Side; 2] {
    let middle = |p: P2, q: P2| [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])];
    let (p, q) = (middle(a, m), middle(m, b));
    let c = middle(p, q);
    [[a, p, c], [c, q, b]]
}

/// Do two sides that share no end meet? `depth` halvings bring each one close to its chord.
pub(crate) fn sides_meet(a: Side, b: Side, depth: usize) -> bool {
    let bounds = |s: Side, k: usize| (s[0][k].min(s[1][k]).min(s[2][k]), s[0][k].max(s[1][k]).max(s[2][k]));
    let apart = |k: usize| {
        let ((a0, a1), (b0, b1)) = (bounds(a, k), bounds(b, k));
        a1 < b0 || b1 < a0
    };
    if apart(0) || apart(1) {
        return false;
    }
    if depth == 0 {
        return segments_meet([a[0], a[2]], [b[0], b[2]]);
    }
    halves(a).iter().any(|&p| halves(b).iter().any(|&q| sides_meet(p, q, depth - 1)))
}

/// Does a side meet the next one elsewhere than at the end they share?
pub(crate) fn neighbours_meet(a: Side, b: Side, depth: usize) -> bool {
    let ([far, near], [next, beyond]) = (halves(a), halves(b));
    depth > 0
        && (sides_meet(far, next, depth)
            || sides_meet(far, beyond, depth)
            || sides_meet(near, beyond, depth)
            || neighbours_meet(near, next, depth - 1))
}

/// `SURF`: triangles filling a closed planar contour, with interior points
/// spaced like the contour. A contour of three-node segments gives TRI6 that
/// keep its middles; it is refused where it bends too much for its elements.
/// Holes are refused.
pub fn triangulate(nodes: &mut NodeStore, contour: &Mesh, style: &Style) -> Result<Mesh> {
    let linear = Style { elem: Some(ElemKind::Tri3), color: style.color.clone() };
    let quadratic = style.elem.is_some_and(ElemKind::is_quadratic);
    let curved = quadratic && contour.filled().all(|z| z.kind == ElemKind::Seg3);
    let parts = polylines(contour)?;
    if parts.len() > 1 && parts.iter().all(|p| p.len() > 1 && p.first() == p.last()) {
        return Err(Error::unsupported("SURF de plusieurs contours (trous)"));
    }
    let (mut chain, mut middles): (Vec<NodeId>, Vec<NodeId>) = if curved {
        let line = polyline(contour)?;
        (line.iter().copied().step_by(2).collect(), line.into_iter().skip(1).step_by(2).collect())
    } else {
        (side_chain(contour, &linear)?, Vec::new())
    };
    if chain.len() < 4 || chain.first() != chain.last() {
        return Err(mesh_error("SURF : il faut un seul contour ferme d'au moins 3 segments"));
    }
    chain.pop();
    if chain.len() > MAX_CONTOUR {
        return Err(mesh_error("SURF : contour trop long"));
    }
    let origin = nodes.xyz(chain[0]);
    let space: Vec<[f64; 3]> = chain.iter().map(|&n| sub(nodes.xyz(n), origin)).collect();
    let mut normal = unit(area_vector(&space))?;
    // Triangles turn counterclockwise about +Z whenever that means something.
    if normal[2] < -1e-9 {
        chain.reverse();
        // The first middle still follows the first node.
        middles.reverse();
        middles.rotate_left(usize::from(curved));
        normal = scale(normal, -1.0);
    }
    let from_origin = |ids: &[NodeId]| ids.iter().map(|&n| sub(nodes.xyz(n), origin)).collect::<Vec<_>>();
    let (space, bends) = (from_origin(&chain), from_origin(&middles));
    let size = space.iter().chain(&bends).map(|&p| norm(p)).fold(0.0, f64::max);
    if space.iter().chain(&bends).any(|&p| dot(p, normal).abs() > 1e-6 * size) {
        return Err(Error::unsupported("SURF d'un contour non plan"));
    }
    let seed = if normal[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = unit(sub(seed, scale(normal, dot(seed, normal))))?;
    let v = cross(normal, u);
    let flatten = |p: &[f64; 3]| [dot(*p, u), dot(*p, v)];
    let points: Vec<P2> = space.iter().map(flatten).collect();
    let count = points.len();
    let sides: Vec<Side> = (0..count)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % count]);
            let straight = [0, 1].map(|k| 0.5 * (a[k] + b[k]));
            let m = bends.get(i).map_or(straight, |p| {
                let p = flatten(p);
                [0, 1].map(|k| 2.0 * p[k] - straight[k])
            });
            [a, m, b]
        })
        .collect();
    let mut mesh = Triangulation {
        flat: 1e-10 * size * size,
        triangles: Vec::new(),
        edges: HashMap::new(),
        fixed: (0..count).map(|i| edge(i, (i + 1) % count)).collect(),
        points,
    };
    for i in 0..count {
        let segment = |i: usize| [mesh.points[i], mesh.points[(i + 1) % count]];
        let last = if i == 0 { count - 1 } else { count };
        // The straight sides lead the triangulation, the curved ones bound the surface.
        if (i + 2..last).any(|j| {
            segments_meet(segment(i), segment(j)) || (curved && sides_meet(sides[i], sides[j], HALVINGS))
        }) || (curved && neighbours_meet(sides[i], sides[(i + 1) % count], HALVINGS))
        {
            return Err(mesh_error("SURF : contour croise ou degenere"));
        }
    }
    for t in ears(&mesh.points, mesh.flat)? {
        mesh.push(t);
    }
    // In a fixed order: that of a HashMap would change the mesh at every run.
    let mut keys: Vec<_> = mesh.edges.keys().copied().collect();
    keys.sort_unstable();
    mesh.flip(keys);
    let boundary = mesh.points.clone();
    let segments = || (0..count).map(|i| (boundary[i], boundary[(i + 1) % count]));
    let h = segments().map(|(a, b)| (b[0] - a[0]).hypot(b[1] - a[1])).sum::<f64>() / count as f64;
    let bounds = |k: usize| {
        let values = boundary.iter().map(|p| p[k]);
        (values.clone().fold(f64::MAX, f64::min), values.fold(f64::MIN, f64::max))
    };
    let ((x0, x1), (y0, y1)) = (bounds(0), bounds(1));
    let row = h * 3f64.sqrt() / 2.0;
    if (x1 - x0) / h * ((y1 - y0) / row) > MAX_INTERIOR as f64 {
        return Err(mesh_error("SURF : contour trop fin pour la taille du domaine"));
    }
    for j in 1..=((y1 - y0) / row) as usize {
        let y = y0 + j as f64 * row;
        let shift = if j % 2 == 0 { 0.0 } else { 0.5 };
        for i in 0..=((x1 - x0) / h) as usize {
            let p = [x0 + (i as f64 + shift) * h, y];
            if segments().all(|(a, b)| segment_distance(p, a, b) > 0.6 * h) {
                mesh.insert(p);
            }
        }
    }
    nodes.reserve(mesh.points.len() - count)?;
    let mut ids = chain;
    for p in &mesh.points[count..] {
        let xyz = add(origin, add(scale(u, p[0]), scale(v, p[1])));
        ids.push(nodes.add(xyz, h)?);
    }
    let conn: Vec<NodeId> = mesh.triangles.iter().flat_map(|t| t.map(|i| ids[i])).collect();
    let out = Mesh::single(Zone::new(ElemKind::Tri3, &style.color, conn));
    if !quadratic {
        return Ok(out);
    }
    // The segments of the contour give the middles of the edges they run along.
    let known = if curved { contour.union(&out) } else { out };
    let mut raised = change_kind(nodes, &known, "QUAD")?;
    raised.zones.retain(|z| z.kind == ElemKind::Tri6);
    raised.sides.clear();
    let bent = raised.zones[0].elements().any(|e| {
        let at: Vec<[f64; 3]> = e.iter().map(|&n| sub(nodes.xyz(n), origin)).collect();
        turns_back(ElemKind::Tri6, &at, normal)
    });
    if bent {
        return Err(mesh_error(
            "SURF : elements TRI6 retournes par la courbure du contour, a decouper plus finement",
        ));
    }
    Ok(raised)
}
