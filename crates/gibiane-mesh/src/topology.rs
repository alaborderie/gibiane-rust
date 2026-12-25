//! Faces, orientation and set operations on existing meshes.

use crate::{mesh_error, reverse};
use gibiane_core::mesh::{add, cross, dot, norm, scale, sub};
use gibiane_core::{ElemKind, Mesh, NodeId, NodeStore, Result, Zone};
use std::collections::{HashMap, HashSet, VecDeque};

fn sorted(nodes: &[NodeId]) -> Vec<NodeId> {
    let mut key = nodes.to_vec();
    key.sort_unstable();
    key
}

/// `ENVE`: the faces that belong to a single solid element, normals outward.
pub fn envelope(mesh: &Mesh) -> Result<Mesh> {
    let mut count: HashMap<Vec<NodeId>, usize> = HashMap::new();
    let mut found: Vec<(Vec<NodeId>, &str)> = Vec::new();
    for zone in &mesh.zones {
        if zone.kind.dim() != 3 {
            return Err(mesh_error("ENVE : le maillage doit etre un volume"));
        }
        for e in zone.elements() {
            for face in zone.kind.faces() {
                let nodes: Vec<NodeId> = face.iter().map(|&i| e[i]).collect();
                *count.entry(sorted(&nodes)).or_insert(0) += 1;
                found.push((nodes, &zone.color));
            }
        }
    }
    found.retain(|f| count[&sorted(&f.0)] == 1);
    let mut out = Mesh::default();
    for (kind, len) in
        [ElemKind::Tri3, ElemKind::Qua4, ElemKind::Tri6, ElemKind::Qua8].map(|k| (k, k.nodes()))
    {
        let conn: Vec<NodeId> =
            found.iter().filter(|f| f.0.len() == len).flat_map(|f| f.0.iter().copied()).collect();
        if let (false, Some(first)) = (conn.is_empty(), found.first()) {
            out.zones.push(Zone::new(kind, first.1, conn));
        }
    }
    Ok(out)
}

/// Signed volume of a solid element, positive when well oriented.
pub fn signed_volume(nodes: &NodeStore, kind: ElemKind, element: &[NodeId]) -> f64 {
    let origin = nodes.xyz(element[0]);
    let mut six = 0.0;
    for face in kind.faces() {
        let p: Vec<[f64; 3]> = face.iter().map(|&i| sub(nodes.xyz(element[i]), origin)).collect();
        let centre = scale(p.iter().copied().fold([0.0; 3], add), 1.0 / p.len() as f64);
        for i in 0..p.len() {
            six += dot(centre, cross(p[i], p[(i + 1) % p.len()]));
        }
    }
    six / 6.0
}

/// Corner nodes of a surface element, in turn.
fn corners(kind: ElemKind, element: &[NodeId]) -> Vec<NodeId> {
    kind.corners().iter().map(|&i| element[i]).collect()
}

/// Area vector (Newell), normal to the element by the right-hand rule.
pub fn area_vector(points: &[[f64; 3]]) -> [f64; 3] {
    let mut sum = [0.0; 3];
    for i in 0..points.len() {
        sum = add(sum, cross(points[i], points[(i + 1) % points.len()]));
    }
    scale(sum, 0.5)
}

/// Does a curved surface element cover some of its area backwards, seen along
/// `normal`? The Jacobian is bounded everywhere, not only at integration points: on
/// the square `u, v` (one side of which a triangle shrinks to a corner) it is a
/// polynomial of degree 3 at most in each variable, and stays between its Bernstein
/// coefficients. An element passes only when all of them are proved positive, beyond
/// what rounding may hide: a flattened corner, such as middle nodes at the quarter of
/// a side give, is refused with the crossed ones.
pub(crate) fn turns_back(kind: ElemKind, points: &[[f64; 3]], normal: [f64; 3]) -> bool {
    let corners: Vec<[f64; 3]> = kind.corners().iter().map(|&i| points[i]).collect();
    let n = corners.len();
    // How far each middle node stands from the middle of its straight side.
    let bulge = |i: usize| match kind.is_quadratic() {
        true => sub(points[2 * i + 1], scale(add(corners[i], corners[(i + 1) % n]), 0.5)),
        false => [0.0; 3],
    };
    let bulges: Vec<[f64; 3]> = (0..n).map(bulge).collect();
    let bent = |straight: [f64; 3], weights: &[f64]| {
        bulges.iter().zip(weights).fold(straight, |sum, (&b, w)| add(sum, scale(b, 4.0 * w)))
    };
    let mixed = |a: [f64; 3], b: [f64; 3], t: f64| add(scale(a, 1.0 - t), scale(b, t));
    let jacobian = |u: f64, v: f64| {
        let (a, b, c) = (corners[0], corners[1], corners[2]);
        let (along, across) = if let Some(&d) = corners.get(3) {
            let (x, y) = (1.0 - u, 1.0 - v);
            (
                bent(mixed(sub(b, a), sub(c, d), v), &[(x - u) * y, v * y, (x - u) * v, -v * y]),
                bent(mixed(sub(d, a), sub(c, b), u), &[-u * x, (y - v) * u, u * x, (y - v) * x]),
            )
        } else {
            let (r, s) = (u, v * (1.0 - u));
            let l = 1.0 - r - s;
            (bent(sub(b, a), &[l - r, s, -s]), bent(sub(c, a), &[-r, r, l - s]))
        };
        dot(cross(along, across), normal)
    };
    // Rounding is relative to the products of lengths, far above the area of a sliver.
    let extent = points.iter().map(|&p| sub(p, points[0])).fold(0.0, |m: f64, d| m.max(dot(d, d)));
    let floor = norm(normal) * (1e-9 * norm(area_vector(points)) + 1e-13 * extent);
    let positive = |j: f64| j > floor;
    // Coefficients of the cubic that takes the values `f` at 0, 1/3, 2/3 and 1.
    let bernstein = |f: [f64; 4]| {
        [
            f[0],
            (-5.0 * f[0] + 18.0 * f[1] - 9.0 * f[2] + 2.0 * f[3]) / 6.0,
            (2.0 * f[0] - 9.0 * f[1] + 18.0 * f[2] - 5.0 * f[3]) / 6.0,
            f[3],
        ]
    };
    let mut squares = vec![(0.0, 0.0, 1.0)];
    while let Some((u, v, size)) = squares.pop() {
        let at = [0.0, size / 3.0, size / 1.5, size];
        let rows = at.map(|dv| bernstein(at.map(|du| jacobian(u + du, v + dv))));
        let bounds = [0, 1, 2, 3].map(|i| bernstein(rows.map(|row| row[i])));
        // The four corner coefficients are values of the Jacobian.
        if ![bounds[0][0], bounds[0][3], bounds[3][0], bounds[3][3]].into_iter().all(positive) {
            return true;
        }
        if !bounds.into_iter().flatten().all(positive) {
            // Still undecided at that size, the Jacobian touches zero or nearly so.
            if size < 1e-4 {
                return true;
            }
            let h = 0.5 * size;
            squares.extend([(u, v, h), (u + h, v, h), (u, v + h, h), (u + h, v + h, h)]);
        }
    }
    false
}

fn flipped(kind: ElemKind, element: &[NodeId]) -> Vec<NodeId> {
    reverse(&Mesh::single(Zone::new(kind, "DEFA", element.to_vec()))).zones[0].conn.clone()
}

/// `ORIE`: makes solids positive and each connected surface consistent. A
/// surface is then turned along `toward`; without it, a closed surface points
/// outward and an open one towards +Z (or -Y, -X when seen edge on).
pub fn orient(nodes: &NodeStore, mesh: &Mesh, toward: Option<[f64; 3]>) -> Result<Mesh> {
    if mesh.zones.iter().any(|z| z.kind.dim() < 2) {
        return Err(mesh_error("ORIE : le maillage doit etre une surface ou un volume"));
    }
    let mut out = mesh.clone();
    out.sides.clear();
    let mut surfaces: Vec<(usize, usize)> = Vec::new();
    for (z, zone) in out.zones.iter_mut().enumerate() {
        if zone.kind.dim() == 2 {
            surfaces.extend((0..zone.len()).map(|e| (z, e)));
            continue;
        }
        let kind = zone.kind;
        for element in zone.conn.chunks_exact_mut(kind.nodes()) {
            if signed_volume(nodes, kind, element) < 0.0 {
                let turned = flipped(kind, element);
                element.copy_from_slice(&turned);
            }
        }
    }
    let element = |m: &Mesh, (z, e): (usize, usize)| {
        let zone = &m.zones[z];
        corners(zone.kind, &zone.conn[e * zone.kind.nodes()..(e + 1) * zone.kind.nodes()])
    };
    let loops: Vec<Vec<NodeId>> = surfaces.iter().map(|&s| element(&out, s)).collect();
    // Elements around each edge, with the direction in which they run along it.
    let mut edges: HashMap<(NodeId, NodeId), Vec<(usize, bool)>> = HashMap::new();
    for (i, c) in loops.iter().enumerate() {
        for k in 0..c.len() {
            let (a, b) = (c[k], c[(k + 1) % c.len()]);
            edges.entry((a.min(b), a.max(b))).or_default().push((i, a < b));
        }
    }
    let mut turn: Vec<Option<bool>> = vec![None; loops.len()];
    for seed in 0..loops.len() {
        if turn[seed].is_some() {
            continue;
        }
        turn[seed] = Some(false);
        let (mut part, mut queue) = (vec![seed], VecDeque::from([seed]));
        let mut closed = true;
        while let Some(i) = queue.pop_front() {
            let c = &loops[i];
            for k in 0..c.len() {
                let (a, b) = (c[k], c[(k + 1) % c.len()]);
                let around = &edges[&(a.min(b), a.max(b))];
                closed &= around.len() == 2;
                let mine = (a < b) != turn[i].unwrap_or(false);
                for &(j, forward) in around {
                    if turn[j].is_none() {
                        // Neighbours must run along the edge in opposite ways.
                        turn[j] = Some(forward == mine);
                        part.push(j);
                        queue.push_back(j);
                    }
                }
            }
        }
        let origin = nodes.xyz(loops[seed][0]);
        let (mut normal, mut volume) = ([0.0; 3], 0.0);
        for &i in &part {
            let sign = if turn[i] == Some(true) { -1.0 } else { 1.0 };
            let p: Vec<_> = loops[i].iter().map(|&n| sub(nodes.xyz(n), origin)).collect();
            let area = scale(area_vector(&p), sign);
            normal = add(normal, area);
            let centre = scale(p.iter().copied().fold([0.0; 3], add), 1.0 / p.len() as f64);
            volume += dot(centre, area) / 3.0;
        }
        let wrong = match toward {
            Some(v) => dot(normal, v) < 0.0,
            None if closed => volume < 0.0,
            None => {
                let tiny = 1e-9 * norm(normal);
                let axis = [normal[2], -normal[1], -normal[0]];
                axis.into_iter().find(|x| x.abs() > tiny).is_some_and(|x| x < 0.0)
            }
        };
        if wrong {
            for &i in &part {
                turn[i] = turn[i].map(|t| !t);
            }
        }
    }
    for (&(z, e), turn) in surfaces.iter().zip(&turn) {
        if *turn == Some(true) {
            let zone = &mut out.zones[z];
            let (kind, n) = (zone.kind, zone.kind.nodes());
            let turned = flipped(kind, &zone.conn[e * n..(e + 1) * n]);
            zone.conn[e * n..(e + 1) * n].copy_from_slice(&turned);
        }
    }
    Ok(out)
}

fn element_keys(mesh: &Mesh) -> HashSet<(ElemKind, Vec<NodeId>)> {
    mesh.zones.iter().flat_map(|z| z.elements().map(|e| (z.kind, sorted(e)))).collect()
}

/// `INTE`: the elements of `a` that are also in `b`, whatever their numbering.
pub fn intersection(a: &Mesh, b: &Mesh) -> Mesh {
    filtered(a, &element_keys(b), true)
}

/// `DIFF`: the elements that are in one mesh and not in the other.
pub fn difference(a: &Mesh, b: &Mesh) -> Mesh {
    filtered(a, &element_keys(b), false).union(&filtered(b, &element_keys(a), false))
}

fn filtered(mesh: &Mesh, other: &HashSet<(ElemKind, Vec<NodeId>)>, keep_common: bool) -> Mesh {
    let zones = mesh
        .zones
        .iter()
        .map(|z| {
            let kept = z.elements().filter(|e| other.contains(&(z.kind, sorted(e))) == keep_common);
            Zone { conn: kept.flatten().copied().collect(), ..z.clone() }
        })
        .filter(|z| !z.is_empty())
        .collect();
    Mesh { zones, sides: Vec::new() }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Middle nodes at the quarter of a side make the Jacobian vanish at one corner,
    /// closer ones make it change sign there, over less area than any sample sees.
    /// Both are refused.
    #[test]
    fn turned_corners_are_found_without_sampling_them() {
        let flat = |x: f64, y: f64| [x, y, 0.0];
        let up = [0.0, 0.0, 1.0];
        let triangle = |q: f64| {
            [flat(0.0, 0.0), flat(q, 0.0), flat(1.0, 0.0), flat(0.5, 0.5), flat(0.0, 1.0), flat(0.0, q)]
        };
        let square = |q: f64| {
            let [a, b, c] = [flat(0.0, 0.0), flat(q, 0.0), flat(1.0, 0.0)];
            [a, b, c, flat(1.0, 0.5), flat(1.0, 1.0), flat(0.5, 1.0), flat(0.0, 1.0), flat(0.0, q)]
        };
        for (q, turned) in
            [(0.5, false), (0.3, false), (0.251, false), (0.25, true), (0.249, true), (0.1, true)]
        {
            // On one side only: on both, the product of two reversals is positive again.
            let (mut t, mut s) = (triangle(q), square(q));
            assert_eq!(
                (turns_back(ElemKind::Tri6, &t, up), turns_back(ElemKind::Qua8, &s, up)),
                (turned, turned),
                "both {q}"
            );
            t[5] = flat(0.0, 0.5);
            s[7] = flat(0.0, 0.5);
            assert_eq!(
                (turns_back(ElemKind::Tri6, &t, up), turns_back(ElemKind::Qua8, &s, up)),
                (turned, turned),
                "one {q}"
            );
        }
        assert!(turns_back(ElemKind::Tri6, &triangle(0.5), scale(up, -1.0)));
    }

    /// A crossing however shallow, at any scale and in any direction, is refused, and
    /// the thinnest sound elements are not.
    #[test]
    fn shallow_crossings_are_refused_at_any_scale() {
        for (scale, angle) in [1e-30, 1e-6, 1.0, 1e10, 1e30].into_iter().flat_map(|s| [(s, 0.0), (s, 0.7)]) {
            let (sin, cos) = f64::sin_cos(angle);
            let at = |x: f64, y: f64| [scale * (x * cos - y * sin), scale * (x * sin + y * cos), 0.0];
            let middle = |a: [f64; 3], b: [f64; 3]| [0, 1, 2].map(|k| 0.5 * (a[k] + b[k]));
            let bent = |corners: &[[f64; 3]]| -> Vec<[f64; 3]> {
                let next = corners.iter().cycle().skip(1);
                corners.iter().zip(next).flat_map(|(&a, &b)| [a, middle(a, b)]).collect()
            };
            // The last side goes from (2, 0) to (2, end).
            let turned = |start: f64, end: f64| {
                let square = [at(0.0, 0.0), at(2.0, 0.0), at(2.0, end), at(0.0, start)];
                let points = bent(&square);
                (
                    turns_back(ElemKind::Qua4, &square, [0.0, 0.0, 1.0]),
                    turns_back(ElemKind::Qua8, &points, [0.0, 0.0, 1.0]),
                )
            };
            for depth in [0.1, 1e-3, 1e-6, 5e-10, 1e-10, 1e-14, 0.0] {
                assert_eq!(turned(1.0, -depth), (true, true), "scale {scale}, angle {angle}, depth {depth}");
                let triangle = bent(&[at(0.0, 0.0), at(2.0, 0.0), at(2.0, -depth)]);
                assert!(turns_back(ElemKind::Tri6, &triangle, [0.0, 0.0, 1.0]), "triangle {depth}");
            }
            for height in [1.0, 1e-3, 1e-6] {
                assert_eq!(
                    turned(1.0, height),
                    (false, false),
                    "scale {scale}, angle {angle}, height {height}"
                );
                assert_eq!(turned(height, height), (false, false), "sliver {height}");
            }
        }
    }

    /// Against the Jacobian of the textbook shape functions, differentiated by
    /// central differences on a fine grid, for elements bent at random.
    #[test]
    fn bent_elements_agree_with_a_dense_sampling() {
        let mut seed = 1u64;
        let mut random = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (seed >> 33) as f64 / (1u64 << 31) as f64 - 0.5
        };
        let triangle = [[0., 0.], [0.5, 0.], [1., 0.], [0.5, 0.5], [0., 1.], [0., 0.5]];
        let square = [[-1., -1.], [0., -1.], [1., -1.], [1., 0.], [1., 1.], [0., 1.], [-1., 1.], [-1., 0.]];
        let shapes6 = |r: f64, s: f64| {
            let l = 1.0 - r - s;
            [l, 0.0, r, 0.0, s, 0.0]
                .iter()
                .zip([4.0 * l * r, 4.0 * r * s, 4.0 * s * l].iter().flat_map(|&m| [0.0, m]))
                .map(|(&c, m)| c * (2.0 * c - 1.0) + m)
                .collect::<Vec<f64>>()
        };
        let shapes8 = |x: f64, y: f64| {
            let shape = |&[a, b]: &[f64; 2]| match (a == 0.0, b == 0.0) {
                (true, _) => 0.5 * (1.0 - x * x) * (1.0 + b * y),
                (_, true) => 0.5 * (1.0 - y * y) * (1.0 + a * x),
                _ => 0.25 * (1.0 + a * x) * (1.0 + b * y) * (a * x + b * y - 1.0),
            };
            square.iter().map(shape).collect::<Vec<f64>>()
        };
        let (mut turned, mut sound) = (0, 0);
        for round in 0..2000 {
            let is_triangle = round % 2 == 0;
            let reference: &[[f64; 2]] = if is_triangle { &triangle } else { &square };
            let points: Vec<[f64; 3]> =
                reference.iter().map(|p| [p[0] + 0.5 * random(), p[1] + 0.5 * random(), 0.0]).collect();
            let place = |r: f64, s: f64| {
                let shapes = if is_triangle { shapes6(r, s) } else { shapes8(r, s) };
                shapes.iter().zip(&points).fold([0.0; 3], |sum, (&n, &p)| add(sum, scale(p, n)))
            };
            let mut least = f64::INFINITY;
            for (i, j) in (0..=40).flat_map(|i| (0..=40).map(move |j| (i, j))) {
                let (u, v) = (f64::from(i) / 40.0, f64::from(j) / 40.0);
                let (r, s) = if is_triangle { (u, v * (1.0 - u)) } else { (2.0 * u - 1.0, 2.0 * v - 1.0) };
                let along = sub(place(r + 0.5, s), place(r - 0.5, s));
                let across = sub(place(r, s + 0.5), place(r, s - 0.5));
                least = least.min(cross(along, across)[2]);
            }
            let kind = if is_triangle { ElemKind::Tri6 } else { ElemKind::Qua8 };
            let found = turns_back(kind, &points, [0.0, 0.0, 1.0]);
            // The grid may miss a reversal shallower than its step.
            if least < -1e-6 {
                assert!(found, "round {round}: {least}");
                turned += 1;
            } else if least > 0.01 {
                assert!(!found, "round {round}: {least}");
                sound += 1;
            }
        }
        assert!(turned > 200 && sound > 200, "{turned} turned, {sound} sound");
    }
}
