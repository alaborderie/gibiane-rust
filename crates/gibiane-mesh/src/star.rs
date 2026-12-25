//! `COUT` with a point: the elements that join a mesh to it.

use crate::build::{line_mesh, style_of};
use crate::generate::check_same_side;
use crate::topology::{area_vector, turns_back};
use crate::{mesh_error, polyline, polylines, signed_volume};
use gibiane_core::mesh::{add, check_connectivity, cross, dot, norm, scale, sub, unit};
use gibiane_core::{ElemKind, Error, Mesh, NodeId, NodeStore, Result, Zone};
use std::collections::HashMap;
use std::f64::consts::TAU;
use std::rc::Rc;

/// Two directions closer than this, in radians, are the same.
const SAME_DIRECTION: f64 = 1e-7;

fn flat(kind: ElemKind) -> Error {
    mesh_error(format!(
        "COUT : element {} plat ou retourne, le point est aligne avec un element du maillage ou le voit de biais",
        kind.name()
    ))
}

fn overlapping() -> Error {
    mesh_error("COUT : elements superposes, le point ne voit pas tout le maillage du meme cote")
}

/// `COUT mesh point`: each POI1, SEG2, SEG3, TRI3 or QUA4 of the mesh is joined to
/// the point by a SEG2, TRI3, TRI6, TET4 or PYR5. Elements that already hold the point
/// are left out.
///
/// In the plane the triangles turn counterclockwise. In space they turn like the line.
/// Solids have a positive volume. Nothing is created when an element would be flat,
/// turned back or laid over another one.
pub fn star(nodes: &mut NodeStore, mesh: &Mesh, apex: NodeId, plane: bool, color: &str) -> Result<Mesh> {
    let mut out = Mesh::default();
    for zone in mesh.filled() {
        let kind = match zone.kind {
            ElemKind::Poi1 => ElemKind::Seg2,
            ElemKind::Seg2 => ElemKind::Tri3,
            ElemKind::Seg3 => ElemKind::Tri6,
            ElemKind::Tri3 => ElemKind::Tet4,
            ElemKind::Qua4 => ElemKind::Pyr5,
            other => {
                return Err(Error::operand(format!(
                    "COUT relie a un point des POI1, SEG2, SEG3, TRI3 ou QUA4, pas des {}",
                    other.name()
                )));
            }
        };
        check_connectivity(kind, zone.len())?;
    }
    let away = |zone: &&Zone| zone.elements().any(|e| !e.contains(&apex));
    if !mesh.filled().any(|z| away(&z)) {
        return Err(mesh_error(
            "COUT : aucun element a relier, le maillage est vide ou touche partout le point",
        ));
    }
    let lines = Mesh { zones: mesh.filled().filter(|z| z.kind.dim() == 1).cloned().collect(), sides: vec![] };
    // The segments of a line follow each other, unless it branches.
    let lines = if lines.zones.is_empty() { lines } else { along_one_way(lines) };
    let surfaces: Vec<&Zone> = mesh.filled().filter(|z| z.kind.dim() == 2).collect();
    let mut spokes = Vec::new();
    for zone in mesh.filled().filter(|z| z.kind == ElemKind::Poi1) {
        for &n in zone.conn.iter().filter(|&&n| n != apex) {
            if nodes.distance(n, apex) == 0.0 {
                return Err(flat(ElemKind::Seg2));
            }
            spokes.extend([n, apex]);
        }
    }
    if !spokes.is_empty() {
        out = out.union(&Mesh::single(Zone::new(ElemKind::Seg2, color, spokes)));
    }
    out = out.union(&fan(nodes, &lines, apex, plane, color)?);
    out = out.union(&cone(nodes, &surfaces, apex, color)?);
    out.sides =
        if mesh.filled().all(|z| z.kind.dim() == 1) { fan_sides(&out, mesh, apex, color) } else { vec![] };
    Ok(out)
}

/// The same segments, those of each part of the line all running the same way.
fn along_one_way(lines: Mesh) -> Mesh {
    if polyline(&lines).is_ok() || lines.zones.iter().any(|z| z.kind != lines.zones[0].kind) {
        return lines;
    }
    let Ok(chains) = polylines(&lines) else { return lines };
    let style = style_of(lines.zones[0].kind, &lines.zones[0].color);
    chains.iter().fold(Mesh::default(), |all, chain| all.union(&line_mesh(chain, &style)))
}

/// Triangles between the segments of `lines` and the point.
fn fan(nodes: &mut NodeStore, lines: &Mesh, apex: NodeId, plane: bool, color: &str) -> Result<Mesh> {
    let top = nodes.xyz(apex);
    // Corners and middle node of each segment, seen from the point.
    let mut segments: Vec<(ElemKind, Vec<NodeId>)> = Vec::new();
    for zone in &lines.zones {
        for e in zone.elements().filter(|e| !e.contains(&apex)) {
            segments.push((zone.kind, e.to_vec()));
        }
    }
    if segments.is_empty() {
        return Ok(Mesh::default());
    }
    let relative = |n: NodeId| sub(nodes.xyz(n), top);
    let mut areas = Vec::with_capacity(segments.len());
    for (kind, e) in &mut segments {
        let mut at: Vec<[f64; 3]> = e.iter().map(|&n| relative(n)).collect();
        let quadratic = *kind == ElemKind::Seg3;
        let reached = if quadratic { ElemKind::Tri6 } else { ElemKind::Tri3 };
        let shape = |at: &[[f64; 3]]| {
            let last = at[at.len() - 1];
            if !quadratic {
                return vec![at[0], last, [0.0; 3]];
            }
            vec![at[0], at[1], last, scale(last, 0.5), [0.0; 3], scale(at[0], 0.5)]
        };
        if plane && area_vector(&shape(&at))[2] < 0.0 {
            e.reverse();
            at.reverse();
        }
        let points = shape(&at);
        let area = area_vector(&points);
        let last = at[at.len() - 1];
        let size = [at[0], last, sub(last, at[0])].iter().fold(0.0, |m: f64, &d| m.max(dot(d, d)));
        // The straight triangle on the corners: collinear points give none.
        let straight = 0.5 * norm(cross(at[0], last));
        // Written so that a NaN is refused as well.
        let sound =
            straight > 1e-12 * size && norm(area) > 1e-12 * size && !turns_back(reached, &points, area);
        if !sound {
            return Err(flat(reached));
        }
        areas.push(area);
    }
    check_apart(&segments, &areas, relative)?;
    let quadratic = segments.iter().filter(|s| s.0 == ElemKind::Seg3);
    let mut ends: Vec<NodeId> = quadratic.flat_map(|s| [s.1[0], s.1[2]]).collect();
    ends.sort_unstable();
    ends.dedup();
    nodes.reserve(ends.len())?;
    let mut middles = HashMap::new();
    for n in ends {
        let (at, density) = (nodes.xyz(n), nodes.density(n));
        middles.insert(n, nodes.add(scale(add(at, top), 0.5), density)?);
    }
    let mut out = Mesh::default();
    for wanted in [ElemKind::Seg2, ElemKind::Seg3] {
        let mut conn = Vec::new();
        for (_, e) in segments.iter().filter(|s| s.0 == wanted) {
            conn.extend_from_slice(e);
            if wanted == ElemKind::Seg3 {
                conn.extend([middles[&e[2]], apex, middles[&e[0]]]);
            } else {
                conn.push(apex);
            }
        }
        if !conn.is_empty() {
            let kind = if wanted == ElemKind::Seg3 { ElemKind::Tri6 } else { ElemKind::Tri3 };
            out.zones.push(Zone::new(kind, color, conn));
        }
    }
    Ok(out)
}

/// Refuses triangles laid over each other. All of them hold the point, so in one plane
/// they are apart when the angles they fill there are. In space, two of them may still
/// lie in one plane.
fn check_apart(
    segments: &[(ElemKind, Vec<NodeId>)],
    areas: &[[f64; 3]],
    relative: impl Fn(NodeId) -> [f64; 3],
) -> Result<()> {
    let axis = unit(areas[0])?;
    let ends = |e: &[NodeId]| (relative(e[0]), relative(e[e.len() - 1]));
    let flat = segments.iter().all(|(_, e)| {
        let (a, b) = ends(e);
        [a, b].iter().all(|&p| dot(p, axis).abs() <= SAME_DIRECTION * norm(p))
    });
    if flat {
        let shared = segments.iter().flat_map(|(_, e)| [e[0], e[e.len() - 1]]);
        check_manifold(shared, "un noeud porte plus de deux segments d'un meme plan")?;
        let first = unit(ends(&segments[0].1).0)?;
        let second = cross(axis, first);
        let angle = |p: [f64; 3]| dot(p, second).atan2(dot(p, first)).rem_euclid(TAU);
        let mut filled: Vec<(f64, f64)> = segments
            .iter()
            .zip(areas)
            .map(|((_, e), &area)| {
                let (a, b) = ends(e);
                let (from, to) = if dot(area, axis) > 0.0 { (a, b) } else { (b, a) };
                (angle(from), dot(cross(from, to), axis).atan2(dot(from, to)))
            })
            .collect();
        filled.sort_by(|x, y| x.0.total_cmp(&y.0));
        let turned = filled.iter().map(|f| (f.0 + TAU, f.1)).take(1).collect::<Vec<_>>();
        let next = filled.iter().skip(1).chain(&turned);
        if filled.iter().zip(next).any(|(f, next)| f.0 + f.1 > next.0 + SAME_DIRECTION) {
            return Err(overlapping());
        }
        return Ok(());
    }
    let views = segments
        .iter()
        .map(|(_, e)| {
            let (a, b) = ends(e);
            View::new(&[a, b])
        })
        .collect::<Result<Vec<_>>>()?;
    if any_pair(&views, arcs_overlap) { Err(overlapping()) } else { Ok(()) }
}

/// An element as the point sees it: the directions of its corners. Elements joined to
/// the point overlap when these directions do, however far apart they are.
struct View {
    corners: Vec<[f64; 3]>,
    /// Largest distance from the middle direction to a corner.
    size: f64,
    /// Box around all the directions of the element.
    low: [f64; 3],
    high: [f64; 3],
}

impl View {
    /// `at`: corners relative to the point, those of a convex element.
    fn new(at: &[[f64; 3]]) -> Result<Self> {
        let corners = at.iter().map(|&p| unit(p)).collect::<Result<Vec<_>>>()?;
        let middle = unit(corners.iter().fold([0.0; 3], |sum, &c| add(sum, c)))?;
        let size = corners.iter().fold(0.0, |m: f64, &c| m.max(norm(sub(c, middle))));
        // A cap narrower than half the sphere is convex: it holds the whole element.
        let reach = if size < 1.4 { size + 1e-12 } else { 2.0 };
        Ok(Self { corners, size, low: middle.map(|x| x - reach), high: middle.map(|x| x + reach) })
    }

    /// Depth under which two elements only touch.
    fn slack(&self, other: &Self) -> f64 {
        SAME_DIRECTION * self.size.min(other.size) + 1e-15
    }
}

/// Is `test` true for two elements? Those whose boxes are apart are not tried.
fn any_pair(views: &[View], test: impl Fn(&View, &View) -> bool) -> bool {
    // Along the axis where the elements spread most.
    let spread = |k: usize| {
        let mean = views.iter().map(|v| v.low[k]).sum::<f64>() / views.len() as f64;
        views.iter().map(|v| (v.low[k] - mean).powi(2)).sum::<f64>()
    };
    let axis = (0..3).max_by(|&i, &j| spread(i).total_cmp(&spread(j))).unwrap_or(0);
    let mut sorted: Vec<&View> = views.iter().collect();
    sorted.sort_by(|a, b| a.low[axis].total_cmp(&b.low[axis]));
    sorted.iter().enumerate().any(|(i, a)| {
        let near = sorted[i + 1..].iter().take_while(|b| b.low[axis] <= a.high[axis]);
        near.filter(|b| (0..3).all(|k| a.low[k] <= b.high[k] && b.low[k] <= a.high[k])).any(|b| test(a, b))
    })
}

/// Normal of the plane of two directions, exact to rounding when they are close.
fn normal(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    cross(a, sub(b, a))
}

/// Do two triangles lie in one plane, one over the other?
fn arcs_overlap(a: &View, b: &View) -> bool {
    let slack = a.slack(b);
    let (long, short) = if a.size > b.size { (a, b) } else { (b, a) };
    let Ok(axis) = unit(normal(long.corners[0], long.corners[1])) else { return false };
    if short.corners.iter().any(|&c| dot(c, axis).abs() > slack) {
        return false;
    }
    let angle = |p: [f64; 3], q: [f64; 3]| norm(normal(p, q)).atan2(dot(p, q));
    let half = |v: &View| {
        let middle = unit(add(v.corners[0], v.corners[1]))?;
        Ok::<_, Error>((middle, angle(middle, v.corners[0])))
    };
    let (Ok((p, reach)), Ok((q, other))) = (half(a), half(b)) else { return false };
    angle(p, q) + slack < reach + other
}

/// Do two convex solids that share the point overlap? They are apart when a plane
/// through the point separates them. Such a plane holds a side of one of them, or an
/// edge of each.
fn cones_overlap(a: &View, b: &View) -> bool {
    let slack = a.slack(b);
    let sides = |v: &View| {
        let n = v.corners.len();
        (0..n).map(|i| normal(v.corners[i], v.corners[(i + 1) % n])).collect::<Vec<_>>()
    };
    let separates = |plane: [f64; 3]| {
        let Ok(plane) = unit(plane) else { return false };
        [1.0, -1.0].iter().any(|side| {
            a.corners.iter().all(|&c| side * dot(c, plane) >= -slack)
                && b.corners.iter().all(|&c| side * dot(c, plane) <= slack)
        })
    };
    let across = a.corners.iter().flat_map(|&p| b.corners.iter().map(move |&q| normal(p, q)));
    !sides(a).into_iter().chain(sides(b)).chain(across).any(separates)
}

/// Two elements at most fit around what they share, one on each side: a third one would
/// lie over them.
fn check_manifold<K: Eq + std::hash::Hash>(shared: impl Iterator<Item = K>, what: &str) -> Result<()> {
    let mut count: HashMap<K, usize> = HashMap::new();
    for key in shared {
        let around = count.entry(key).or_default();
        *around += 1;
        if *around > 2 {
            return Err(mesh_error(format!("COUT : maillage non manifold, {what}")));
        }
    }
    Ok(())
}

/// Tetrahedra and pyramids between surface elements and the point.
fn cone(nodes: &NodeStore, surfaces: &[&Zone], apex: NodeId, color: &str) -> Result<Mesh> {
    let mut out = Mesh::default();
    let mut base = Mesh::default();
    let mut signs = Vec::new();
    let mut views = Vec::new();
    for zone in surfaces {
        let kind = if zone.kind == ElemKind::Tri3 { ElemKind::Tet4 } else { ElemKind::Pyr5 };
        let (mut conn, mut kept) = (Vec::new(), Vec::new());
        for e in zone.elements().filter(|e| !e.contains(&apex)) {
            let at: Vec<[f64; 3]> = e.iter().map(|&n| sub(nodes.xyz(n), nodes.xyz(apex))).collect();
            let size = at.iter().fold(0.0, |m: f64, &p| m.max(norm(p)));
            // The Jacobian of a pyramid is, up to a positive factor, bilinear over its
            // base: its values at the corners bound it.
            let count = at.len();
            let corner = |i: usize| -dot(cross(at[(i + count - 1) % count], at[i]), at[(i + 1) % count]);
            let sign = corner(0).signum();
            if !(0..count).all(|i| sign * corner(i) > 1e-12 * size.powi(3)) {
                return Err(flat(kind));
            }
            let mut element = e.to_vec();
            if sign > 0.0 {
                element.push(apex);
            } else {
                element.reverse();
                element.push(apex);
            }
            if signed_volume(nodes, kind, &element) <= 0.0 {
                return Err(flat(kind));
            }
            signs.push(sign);
            views.push(View::new(&at)?);
            kept.extend_from_slice(e);
            conn.extend(element);
        }
        if !conn.is_empty() {
            base.zones.push(Zone::new(zone.kind, color, kept));
            out = out.union(&Mesh::single(Zone::new(kind, color, conn)));
        }
    }
    let edges =
        base.zones.iter().flat_map(|z| z.elements()).flat_map(|e| {
            (0..e.len()).map(|i| (e[i], e[(i + 1) % e.len()])).map(|(a, b)| (a.min(b), a.max(b)))
        });
    check_manifold(edges, "une arete porte plus de deux faces")?;
    check_same_side(&base, &signs).map_err(|_| overlapping())?;
    if any_pair(&views, cones_overlap) { Err(overlapping()) } else { Ok(out) }
}

/// The contour of a fan over one open line: the line, then the two sides that end at
/// the point. A closed line is the whole contour.
fn fan_sides(fan: &Mesh, line: &Mesh, apex: NodeId, color: &str) -> Vec<Rc<Mesh>> {
    let [zone] = fan.zones.as_slice() else { return vec![] };
    let quadratic = zone.kind == ElemKind::Tri6;
    let kind = if quadratic { ElemKind::Seg3 } else { ElemKind::Seg2 };
    // Along the triangles, which may turn the other way than the line.
    let per = kind.nodes();
    let along: Vec<NodeId> = zone.elements().flat_map(|e| e[..per].iter().copied()).collect();
    let whole = Mesh::single(Zone::new(kind, color, along));
    let Ok(chain) = polyline(&whole) else { return vec![] };
    if whole.element_count() != line.element_count() {
        return vec![];
    }
    let style = style_of(kind, color);
    let first = Rc::new(line_mesh(&chain, &style));
    let (start, end) = (chain[0], chain[chain.len() - 1]);
    if start == end {
        return vec![first];
    }
    // The spokes as the triangles have them, middle node included.
    let spoke = |from: NodeId| {
        let e = zone.elements().find(|e| e[0] == from || e[per - 1] == from);
        let middle = e.filter(|_| quadratic).map(|e| if e[0] == from { e[5] } else { e[3] });
        [Some(from), middle, Some(apex)].into_iter().flatten().collect::<Vec<_>>()
    };
    let up = spoke(end);
    let down: Vec<NodeId> = spoke(start).into_iter().rev().collect();
    vec![first, Rc::new(line_mesh(&up, &style)), Rc::new(line_mesh(&down, &style))]
}
