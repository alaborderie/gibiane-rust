//! Simplex decomposition, measure, centroid and projection of existing geometry.

use crate::topology::Patch;
use crate::{mesh_error, orient};
use gibiane_core::mesh::{add, cross, dot, norm, scale, sub, unit};
use gibiane_core::{ElemKind, Mesh, NodeId, NodeStore, Result};
use std::collections::{BTreeMap, HashMap, HashSet};

/// Linear simplices covering an element, as local node numbers. Every node is a
/// vertex of one. None for the elements that join two lines or surfaces.
pub fn simplices(kind: ElemKind) -> Vec<Vec<usize>> {
    match kind {
        ElemKind::Tri7 | ElemKind::Qua9 => {
            let (centre, n) = (kind.nodes() - 1, kind.nodes() - 1);
            (0..n).map(|i| vec![centre, i, (i + 1) % n]).collect()
        }
        ElemKind::Te15 | ElemKind::Py19 | ElemKind::Pr21 | ElemKind::Cu27 => around_the_centre(kind),
        ElemKind::Pr15 | ElemKind::Py13 => around_the_middles(kind),
        _ => tabulated(kind).iter().map(|s| s.to_vec()).collect(),
    }
}

/// Tetrahedra from the centre of a complete solid to the triangles that share the
/// centre of each face.
fn around_the_centre(kind: ElemKind) -> Vec<Vec<usize>> {
    let centre = kind.nodes() - 1;
    let mut out = Vec::new();
    for face in kind.faces() {
        let (ring, middle) = face.split_at(face.len() - 1);
        out.extend((0..ring.len()).map(|i| vec![centre, middle[0], ring[i], ring[(i + 1) % ring.len()]]));
    }
    out
}

/// The corners of a solid with middle nodes, each cut off along the middles around
/// it, then the core of these middles cut from one of them.
fn around_the_middles(kind: ElemKind) -> Vec<Vec<usize>> {
    let first = kind.edges()[0][1];
    let mut out = Vec::new();
    let mut fan = |apex: usize, polygon: &[usize]| {
        if !polygon.contains(&apex) {
            out.extend(polygon[1..].windows(2).map(|p| vec![apex, polygon[0], p[0], p[1]]));
        }
    };
    for &corner in kind.corners() {
        // In the order of the edges, which turns around the apex of a pyramid.
        let around: Vec<usize> = kind.edges().iter().filter(|e| e.contains(&corner)).map(|e| e[1]).collect();
        fan(corner, &around);
        fan(first, &around);
    }
    for face in kind.faces() {
        let middles: Vec<usize> = face.iter().skip(1).step_by(2).copied().collect();
        fan(first, &middles);
    }
    out
}

fn tabulated(kind: ElemKind) -> &'static [&'static [usize]] {
    match kind {
        ElemKind::Seg2 => &[&[0, 1]],
        ElemKind::Seg3 => &[&[0, 1], &[1, 2]],
        ElemKind::Tri3 => &[&[0, 1, 2]],
        ElemKind::Tri6 => &[&[0, 1, 5], &[1, 2, 3], &[5, 3, 4], &[1, 3, 5]],
        ElemKind::Qua4 => &[&[0, 1, 2], &[0, 2, 3]],
        ElemKind::Qua8 => &[&[0, 1, 7], &[1, 2, 3], &[3, 4, 5], &[5, 6, 7], &[1, 3, 5], &[1, 5, 7]],
        ElemKind::Tet4 => &[&[0, 1, 2, 3]],
        ElemKind::Pyr5 => &[&[0, 1, 2, 4], &[0, 2, 3, 4]],
        ElemKind::Pri6 => &[&[0, 1, 2, 3], &[1, 2, 3, 4], &[2, 3, 4, 5]],
        ElemKind::Cub8 => {
            &[&[0, 1, 2, 6], &[0, 2, 3, 6], &[0, 3, 7, 6], &[0, 7, 4, 6], &[0, 4, 5, 6], &[0, 5, 1, 6]]
        }
        // Four corners and the octahedron of the mid-side nodes, cut along 1-8.
        ElemKind::Te10 => &[
            &[0, 1, 5, 6],
            &[1, 2, 3, 7],
            &[3, 4, 5, 8],
            &[6, 7, 8, 9],
            &[1, 8, 3, 5],
            &[1, 8, 5, 6],
            &[1, 8, 6, 7],
            &[1, 8, 7, 3],
        ],
        // Eight corners and the cuboctahedron of the mid-side nodes, cut from 1.
        ElemKind::Cu20 => &[
            &[0, 1, 7, 8],
            &[2, 3, 1, 9],
            &[4, 5, 3, 10],
            &[6, 7, 5, 11],
            &[12, 13, 8, 19],
            &[14, 9, 13, 15],
            &[16, 10, 15, 17],
            &[18, 11, 17, 19],
            &[1, 19, 8, 13],
            &[1, 11, 7, 8],
            &[1, 11, 8, 19],
            &[1, 11, 5, 7],
            &[1, 17, 11, 19],
            &[1, 19, 13, 15],
            &[1, 19, 15, 17],
            &[1, 10, 5, 11],
            &[1, 10, 11, 17],
            &[1, 13, 9, 15],
            &[1, 9, 3, 10],
            &[1, 9, 10, 15],
            &[1, 10, 3, 5],
            &[1, 15, 10, 17],
        ],
        // The others are cut above; a joint has no volume of its own.
        _ => &[],
    }
}

/// `BARY`: centre of gravity of the elements of highest dimension, weighted by
/// their length, area or volume. A mesh of points gives their mean.
pub fn centroid(nodes: &NodeStore, mesh: &Mesh) -> Result<[f64; 3]> {
    let dim = mesh.filled().map(|z| z.kind.dim()).max().ok_or_else(|| mesh_error("maillage vide"))?;
    if dim == 0 {
        let points = mesh.nodes();
        if points.is_empty() {
            return Err(mesh_error("maillage vide"));
        }
        let sum = points.iter().fold([0.0; 3], |s, &n| add(s, nodes.xyz(n)));
        return Ok(scale(sum, 1.0 / points.len() as f64));
    }
    // Measured from a node of the mesh so that large coordinates do not cancel.
    let origin = mesh
        .zones
        .iter()
        .find_map(|z| z.conn.first())
        .map(|&n| nodes.xyz(n))
        .ok_or_else(|| mesh_error("maillage vide"))?;
    let (mut total, mut moment) = (0.0, [0.0; 3]);
    for zone in mesh.zones.iter().filter(|z| z.kind.dim() == dim) {
        let pieces = simplices(zone.kind);
        for element in zone.elements() {
            for simplex in &pieces {
                let p: Vec<[f64; 3]> = simplex.iter().map(|&i| sub(nodes.xyz(element[i]), origin)).collect();
                let e: Vec<[f64; 3]> = p[1..].iter().map(|&q| sub(q, p[0])).collect();
                let measure = match dim {
                    1 => norm(e[0]),
                    2 => 0.5 * norm(cross(e[0], e[1])),
                    _ => dot(e[0], cross(e[1], e[2])).abs() / 6.0,
                };
                let sum = p.iter().copied().fold([0.0; 3], add);
                total += measure;
                moment = add(moment, scale(sum, measure / p.len() as f64));
            }
        }
    }
    if total > 0.0 {
        Ok(add(origin, scale(moment, 1.0 / total)))
    } else {
        Err(mesh_error("BARY : maillage de mesure nulle"))
    }
}

/// Where `PROJ` sends points.
#[derive(Clone, Copy, Debug)]
pub enum Target {
    /// Line through two points.
    Line([f64; 3], [f64; 3]),
    /// Plane through three points.
    Plane([f64; 3], [f64; 3], [f64; 3]),
}

/// `PROJ`: the map onto `target`, orthogonal or parallel to `direction`.
pub fn projection(
    target: Target,
    direction: Option<[f64; 3]>,
) -> Result<impl Fn([f64; 3]) -> Result<[f64; 3]>> {
    let direction = direction.map(unit).transpose()?;
    let (origin, axis, plane) = match target {
        Target::Line(a, b) => (a, unit(sub(b, a))?, false),
        Target::Plane(a, b, c) => {
            let (u, v) = (unit(sub(b, a))?, unit(sub(c, a))?);
            let normal = cross(u, v);
            if norm(normal) <= 1e-9 {
                return Err(mesh_error("PROJ : les trois points du plan sont alignes"));
            }
            (a, unit(normal)?, true)
        }
    };
    if let Some(d) = direction {
        let cosine = dot(d, axis).abs();
        if (plane && cosine <= 1e-9) || (!plane && cosine >= 1.0 - 1e-12) {
            return Err(mesh_error("PROJ : la direction est parallele au support"));
        }
    }
    Ok(move |p: [f64; 3]| {
        let r = sub(p, origin);
        Ok(match (plane, direction) {
            // Here `axis` is the normal of the plane.
            (true, None) => sub(p, scale(axis, dot(r, axis))),
            (true, Some(d)) => sub(p, scale(d, dot(r, axis) / dot(d, axis))),
            (false, None) => add(origin, scale(axis, dot(r, axis))),
            (false, Some(d)) => {
                // origin + s axis = p + t d
                let c = dot(axis, d);
                let s = (dot(r, axis) - c * dot(r, d)) / (1.0 - c * c);
                let on_line = add(origin, scale(axis, s));
                let gap = sub(on_line, p);
                let off = norm(sub(gap, scale(d, dot(gap, d))));
                if off > 1e-9 * norm(r).max(norm(gap)) {
                    return Err(mesh_error("PROJ : la direction ne rencontre pas la droite"));
                }
                on_line
            }
        })
    })
}

/// What `MESU` measures.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Measure {
    Length,
    Area,
    Volume,
}

/// Abscissas and weights of the Gauss rules on [0, 1], half of each: the other half
/// is symmetrical. They integrate polynomials of degree 3, 7 and 15.
const GAUSS_2: &[(f64, f64)] = &[(0.577_350_269_189_625_8, 1.0)];
const GAUSS_4: &[(f64, f64)] =
    &[(0.339_981_043_584_856_3, 0.652_145_154_862_546_1), (0.861_136_311_594_052_6, 0.347_854_845_137_453_8)];
const GAUSS_8: &[(f64, f64)] = &[
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
];

fn rule(half: &'static [(f64, f64)]) -> impl Iterator<Item = (f64, f64)> + Clone {
    half.iter().flat_map(|&(x, w)| [(0.5 - 0.5 * x, 0.5 * w), (0.5 + 0.5 * x, 0.5 * w)])
}

/// Length of a segment, or of the parabola through the three nodes of a SEG3.
fn length(points: &[[f64; 3]]) -> f64 {
    let &[a, m, b] = points else { return norm(sub(points[1], points[0])) };
    // The derivative is p + t q for t in [0, 1].
    let p = sub(scale(sub(m, a), 4.0), sub(b, a));
    let q = scale(add(sub(a, m), sub(b, m)), 4.0);
    let (pp, qq) = (dot(p, p), dot(q, q));
    if qq < 0.25 * pp || qq == 0.0 {
        return rule(GAUSS_8).map(|(t, w)| w * norm(add(p, scale(q, t)))).sum();
    }
    // |p + t q| = |q| sqrt(u^2 + h^2) with u = t + p.q / q.q.
    let h = norm(cross(p, q)) / qq;
    let primitive = |u: f64| {
        let bend = if h > 0.0 { h * h * (u / h).asinh() } else { 0.0 };
        0.5 * (u * u.hypot(h) + bend)
    };
    let start = dot(p, q) / qq;
    qq.sqrt() * (primitive(start + 1.0) - primitive(start))
}

/// The position at `u, v` on a surface element, and the vector normal to it as long as
/// the area of a unit of the square `u, v`.
fn surface(kind: ElemKind, points: &[[f64; 3]]) -> impl Fn(f64, f64) -> ([f64; 3], [f64; 3]) {
    let patch = Patch::new(kind, points);
    let triangle = kind.corners().len() == 3;
    // How far the centre node stands from where the outline alone would put it.
    let centre = if triangle { (1.0 / 3.0, 0.5) } else { (0.5, 0.5) };
    let bubble = kind.has_centres().then(|| sub(points[points.len() - 1], patch.at(centre.0, centre.1)));
    move |u, v| {
        let (mut at, (mut along, mut across)) = (patch.at(u, v), patch.tangents(u, v));
        // A triangle is a square with one side shrunk to a corner.
        let shrink = if triangle { 1.0 - u } else { 1.0 };
        if let Some(bubble) = bubble {
            let (value, du, dv) = if triangle {
                let (r, s) = (u, v * (1.0 - u));
                let l = 1.0 - r - s;
                (27.0 * l * r * s, 27.0 * s * (l - r), 27.0 * r * (l - s))
            } else {
                let (x, y) = (1.0 - u, 1.0 - v);
                (16.0 * u * x * v * y, 16.0 * (x - u) * v * y, 16.0 * u * x * (y - v))
            };
            at = add(at, scale(bubble, value));
            along = add(along, scale(bubble, du));
            across = add(across, scale(bubble, dv));
        }
        (at, scale(cross(along, across), shrink))
    }
}

/// A square part of the square `u, v`: its lowest corner and its side.
type Square = (f64, f64, f64);

fn over(square: Square, half: &'static [(f64, f64)], f: &impl Fn(f64, f64) -> f64) -> f64 {
    let (u, v, side) = square;
    let row = |(x, wx)| rule(half).map(|(y, wy)| wx * wy * f(u + side * x, v + side * y)).sum::<f64>();
    side * side * rule(half).map(row).sum::<f64>()
}

/// Halvings of the square `u, v` at most.
const DEPTH: usize = 10;

/// Integral over a square whose Gauss rule gives `coarse`. It is cut in four until that
/// changes nothing beyond `tolerance`.
fn refined(square: Square, coarse: f64, tolerance: f64, depth: usize, f: &impl Fn(f64, f64) -> f64) -> f64 {
    let (u, v, h) = (square.0, square.1, 0.5 * square.2);
    let parts =
        [(u, v, h), (u + h, v, h), (u, v + h, h), (u + h, v + h, h)].map(|s| (s, over(s, GAUSS_8, f)));
    let fine: f64 = parts.iter().map(|p| p.1).sum();
    // An infinite or undefined value ends there too.
    let change = (fine - coarse).abs();
    if depth == 0 || change <= tolerance || !change.is_finite() {
        return fine;
    }
    // Along a fold, each level doubles the squares left to cut.
    parts.iter().map(|&(s, part)| refined(s, part, 0.5 * tolerance, depth - 1, f)).sum()
}

fn area(kind: ElemKind, points: &[[f64; 3]]) -> f64 {
    if kind == ElemKind::Tri3 {
        return 0.5 * norm(cross(sub(points[1], points[0]), sub(points[2], points[0])));
    }
    if let (ElemKind::Qua4, &[a, b, c, d]) = (kind, points) {
        // Flat and convex: half the product of its diagonals.
        let normal = cross(sub(c, a), sub(d, b));
        let flat = dot(sub(b, a), normal).abs() <= 1e-14 * norm(sub(b, a)) * norm(normal);
        let turns = [[d, a, b], [a, b, c], [b, c, d], [c, d, a]];
        if flat && turns.iter().all(|&[p, q, r]| dot(cross(sub(q, p), sub(r, q)), normal) >= 0.0) {
            return 0.5 * norm(normal);
        }
    }
    let at = surface(kind, points);
    let density = |u, v| norm(at(u, v).1);
    let whole = (0.0, 0.0, 1.0);
    let coarse = over(whole, GAUSS_8, &density);
    // On a flattened element, the area itself is but rounding.
    let extent = points.iter().map(|&p| sub(p, points[0])).fold(0.0, |m: f64, d| m.max(dot(d, d)));
    let tolerance = (1e-10 * coarse).max(4.0 * f64::EPSILON * extent);
    // Flat or nearly so, as most elements are: a lesser rule already agrees.
    if (over(whole, GAUSS_4, &density) - coarse).abs() <= tolerance {
        return coarse;
    }
    refined(whole, coarse, tolerance, DEPTH, &density)
}

/// Volume between a surface element and the origin, positive when its normal points
/// away. Exact for every element: what is integrated is a polynomial.
fn cone(kind: ElemKind, points: &[[f64; 3]]) -> f64 {
    if kind == ElemKind::Tri3 {
        return dot(points[0], cross(points[1], points[2])) / 6.0;
    }
    let half = if kind.is_quadratic() { GAUSS_4 } else { GAUSS_2 };
    let place = surface(kind, points);
    let flux = |u, v| {
        let (at, normal) = place(u, v);
        dot(at, normal) / 3.0
    };
    over((0.0, 0.0, 1.0), half, &flux)
}

fn face_kind(nodes: usize) -> ElemKind {
    match nodes {
        3 => ElemKind::Tri3,
        4 => ElemKind::Qua4,
        6 => ElemKind::Tri6,
        7 => ElemKind::Tri7,
        8 => ElemKind::Qua8,
        _ => ElemKind::Qua9,
    }
}

/// Volume of a solid, by the flux through its faces.
fn volume(kind: ElemKind, points: &[[f64; 3]]) -> f64 {
    let local: Vec<[f64; 3]> = points.iter().map(|&p| sub(p, points[0])).collect();
    let face = |f: &&[usize]| {
        let points: Vec<[f64; 3]> = f.iter().map(|&i| local[i]).collect();
        cone(face_kind(f.len()), &points)
    };
    kind.faces().iter().map(face).sum::<f64>().abs()
}

/// The dimension of all the elements of a mesh.
fn dimension(mesh: &Mesh) -> Result<usize> {
    let mut dims = mesh.filled().map(|z| z.kind.dim());
    let dim = dims.next().ok_or_else(|| mesh_error("maillage vide"))?;
    if mesh.filled().any(|z| z.kind.is_interface()) {
        return Err(mesh_error("un element de liaison n'a pas de mesure"));
    }
    if dims.any(|d| d != dim) {
        return Err(mesh_error("le maillage melange des elements de dimensions differentes"));
    }
    if dim == 0 {
        return Err(mesh_error("un maillage de points n'a pas de mesure"));
    }
    Ok(dim)
}

/// `MESU`: length, area or volume of a mesh along the true shape of its elements,
/// what suits their dimension unless `wanted` says otherwise. The area of a line is
/// the one it encloses, seen along the normal of its mean plane, and the volume of a
/// surface the one it encloses.
pub fn measure(nodes: &NodeStore, mesh: &Mesh, wanted: Option<Measure>) -> Result<f64> {
    let dim = dimension(mesh)?;
    let wanted = wanted.unwrap_or(match dim {
        1 => Measure::Length,
        2 => Measure::Area,
        _ => Measure::Volume,
    });
    let own: fn(ElemKind, &[[f64; 3]]) -> f64 = match (wanted, dim) {
        (Measure::Length, 1) => |_, points| length(points),
        (Measure::Area, 2) => area,
        (Measure::Volume, 3) => volume,
        (Measure::Area, 1) => return positive(enclosed_area(nodes, mesh)?),
        (Measure::Volume, 2) => return positive(enclosed_volume(nodes, mesh)?),
        (Measure::Length, _) => return Err(mesh_error("LONG demande une ligne")),
        (Measure::Area, _) => return Err(mesh_error("SURF demande une surface ou une ligne fermee")),
        (Measure::Volume, _) => return Err(mesh_error("VOLU demande un volume ou une surface fermee")),
    };
    let mut sum = 0.0;
    for zone in mesh.filled() {
        for element in zone.elements() {
            sum += own(zone.kind, &placed(nodes, element));
        }
    }
    positive(sum)
}

fn placed(nodes: &NodeStore, element: &[NodeId]) -> Vec<[f64; 3]> {
    element.iter().map(|&n| nodes.xyz(n)).collect()
}

fn positive(measure: f64) -> Result<f64> {
    if measure > 0.0 && measure.is_finite() {
        Ok(measure)
    } else {
        Err(mesh_error("mesure nulle ou infinie : maillage degenere"))
    }
}

fn enclosed_area(nodes: &NodeStore, mesh: &Mesh) -> Result<f64> {
    let elements: Vec<&[NodeId]> = mesh.filled().flat_map(|z| z.elements()).collect();
    let mut around: HashMap<NodeId, Vec<usize>> = HashMap::new();
    for (i, e) in elements.iter().enumerate() {
        around.entry(e[0]).or_default().push(i);
        around.entry(e[e.len() - 1]).or_default().push(i);
    }
    if around.values().any(|a| a.len() != 2) {
        return Err(mesh_error("SURF : la ligne n'est pas fermee"));
    }
    let origin = nodes.xyz(elements[0][0]);
    let (mut at, mut next, mut used, mut sum) = (elements[0][0], 0, 0, [0.0; 3]);
    loop {
        let element = elements[next];
        let mut points: Vec<[f64; 3]> = placed(nodes, element).iter().map(|&p| sub(p, origin)).collect();
        let end = if element[0] == at {
            element[element.len() - 1]
        } else {
            points.reverse();
            element[0]
        };
        // Half the integral of r x dr, a cubic on a parabola.
        sum = add(
            sum,
            match points.as_slice() {
                &[a, m, b] => {
                    let turn = |(t, w): (f64, f64)| {
                        let shape = [(1.0 - t) * (1.0 - 2.0 * t), 4.0 * t * (1.0 - t), t * (2.0 * t - 1.0)];
                        let slope = [4.0 * t - 3.0, 4.0 - 8.0 * t, 4.0 * t - 1.0];
                        let mixed = |k: [f64; 3]| add(add(scale(a, k[0]), scale(m, k[1])), scale(b, k[2]));
                        scale(cross(mixed(shape), mixed(slope)), 0.5 * w)
                    };
                    rule(GAUSS_2).map(turn).fold([0.0; 3], add)
                }
                ends => scale(cross(ends[0], ends[1]), 0.5),
            },
        );
        used += 1;
        at = end;
        let other = around[&at].iter().copied().find(|&i| i != next);
        next = other.ok_or_else(|| mesh_error("SURF : un segment a ses extremites confondues"))?;
        if next == 0 {
            break;
        }
    }
    if used == elements.len() {
        Ok(norm(sum))
    } else {
        Err(mesh_error("SURF : la ligne est en plusieurs morceaux"))
    }
}

fn enclosed_volume(nodes: &NodeStore, mesh: &Mesh) -> Result<f64> {
    let outward = orient(nodes, mesh, None)?;
    let mut sides: HashMap<(NodeId, NodeId), usize> = HashMap::new();
    let mut elements: Vec<Vec<NodeId>> = Vec::new();
    for zone in outward.filled() {
        for e in zone.elements() {
            let corners: Vec<NodeId> = zone.kind.corners().iter().map(|&i| e[i]).collect();
            for (k, &a) in corners.iter().enumerate() {
                if sides.insert((a, corners[(k + 1) % corners.len()]), elements.len()).is_some() {
                    return Err(mesh_error("VOLU : la surface n'est pas fermee simplement"));
                }
            }
            elements.push(corners);
        }
    }
    if sides.keys().any(|&(a, b)| !sides.contains_key(&(b, a))) {
        return Err(mesh_error("VOLU : la surface n'est pas fermee"));
    }
    // One shell inside another would have to be taken off, not added.
    let mut reached = HashSet::from([0]);
    let mut queue = vec![0];
    while let Some(i) = queue.pop() {
        for (k, &a) in elements[i].iter().enumerate() {
            let near = sides[&(elements[i][(k + 1) % elements[i].len()], a)];
            if reached.insert(near) {
                queue.push(near);
            }
        }
    }
    if reached.len() != elements.len() {
        return Err(mesh_error("VOLU : la surface est en plusieurs morceaux"));
    }
    let origin = nodes.xyz(elements[0][0]);
    let mut sum = 0.0;
    for zone in outward.filled() {
        for e in zone.elements() {
            let points: Vec<[f64; 3]> = placed(nodes, e).iter().map(|&p| sub(p, origin)).collect();
            sum += cone(zone.kind, &points);
        }
    }
    Ok(sum.abs())
}

/// `MESU DENS`: mean length of the edges around each node, each edge once. The centre
/// of an element, on no edge, takes the mean over its element.
pub fn edge_sizes(nodes: &NodeStore, mesh: &Mesh) -> Result<BTreeMap<NodeId, f64>> {
    dimension(mesh)?;
    let mut seen = HashSet::new();
    let mut around: BTreeMap<NodeId, (f64, usize)> = BTreeMap::new();
    let mut centres: Vec<(NodeId, f64)> = Vec::new();
    for zone in mesh.filled() {
        let edges = zone.kind.edges();
        let outline = zone.kind.without_centres().nodes();
        for e in zone.elements() {
            let mut total = 0.0;
            for edge in edges {
                let edge: Vec<NodeId> = edge.iter().map(|&i| e[i]).collect();
                let size = length(&placed(nodes, &edge));
                total += size;
                let (a, b) = (edge[0], edge[edge.len() - 1]);
                if seen.insert((a.min(b), a.max(b))) {
                    for n in edge {
                        let sum = around.entry(n).or_insert((0.0, 0));
                        *sum = (sum.0 + size, sum.1 + 1);
                    }
                }
            }
            centres.extend(e[outline..].iter().map(|&n| (n, total / edges.len() as f64)));
        }
    }
    let mut out: BTreeMap<NodeId, f64> =
        around.into_iter().map(|(n, (sum, k))| (n, sum / k as f64)).collect();
    for (n, size) in centres {
        out.entry(n).or_insert(size);
    }
    if out.values().all(|v| v.is_finite()) { Ok(out) } else { Err(mesh_error("arete de longueur infinie")) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[track_caller]
    fn same(got: f64, exact: f64, what: &str) {
        assert!((got / exact - 1.0).abs() < 1e-10, "{what}: {got:.17} instead of {exact:.17}");
    }

    /// Length of y = h x (2 - x) from 0 to 2.
    fn parabola(h: f64) -> f64 {
        (1.0 + 4.0 * h * h).sqrt() + (2.0 * h).asinh() / (2.0 * h)
    }

    #[test]
    fn curved_lines_and_surfaces_are_exact() {
        same(parabola(10.0), 20.20945958795023, "reference");
        // From flat to steep, on both sides of the change of formula in `length`.
        for h in [1e-3, 0.12, 0.13, 0.5, 1.0, 10.0, 100.0, 1e4] {
            let row = |z: f64| [[0.0, 0.0, z], [1.0, h, z], [2.0, 0.0, z]];
            let (a, b, c) = (row(0.0), row(0.5), row(1.0));
            same(length(&a), parabola(h), "SEG3");
            let ring = [a[0], a[1], a[2], b[2], c[2], c[1], c[0], b[0]];
            same(area(ElemKind::Qua8, &ring), parabola(h), "QUA8");
            same(area(ElemKind::Qua9, &[&ring[..], &[b[1]]].concat()), parabola(h), "QUA9");
            let halves = [[a[0], a[1], a[2], b[2], c[2], b[1]], [a[0], b[1], c[2], c[1], c[0], b[0]]];
            same(halves.iter().map(|t| area(ElemKind::Tri6, t)).sum(), parabola(h), "TRI6");
            // The centre where the parabola has it, at the third of the abscissas.
            let complete = halves.map(|t| {
                let x = (t[0][0] + t[2][0] + t[4][0]) / 3.0;
                let z = (t[0][2] + t[2][2] + t[4][2]) / 3.0;
                [&t[..], &[[x, h * x * (2.0 - x), z]]].concat()
            });
            same(complete.iter().map(|t| area(ElemKind::Tri7, t)).sum(), parabola(h), "TRI7");
        }
    }

    #[test]
    fn flattened_elements_end_at_once() {
        // The integral is rounding alone, that no cut makes regular.
        let line = |t: f64| [0.3 * t, 0.7 * t, 0.11 * t];
        for _ in 0..1000 {
            assert!(area(ElemKind::Tri6, &[0.0, 1.0, 2.3, 4.0, 3.0, 2.7].map(line)) < 1e-14);
        }
    }
}
