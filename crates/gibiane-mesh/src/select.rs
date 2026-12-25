use crate::mesh_error;
use gibiane_core::mesh::{cross, dot, norm, sub, unit};
use gibiane_core::{ElemKind, Mesh, NodeId, NodeStore, Result, Zone};
use std::collections::{HashMap, HashSet};

/// Nodes of a line in travel order, middle nodes included.
pub fn polyline(mesh: &Mesh) -> Result<Vec<NodeId>> {
    let elements: Vec<&[NodeId]> = mesh.zones.iter().flat_map(Zone::elements).collect();
    if elements.is_empty() {
        return Err(mesh_error("ligne vide"));
    }
    check_line(mesh)?;
    let last = |e: &[NodeId]| e[e.len() - 1];
    let mut from: HashMap<NodeId, usize> = HashMap::new();
    for (i, e) in elements.iter().enumerate() {
        if from.insert(e[0], i).is_some() {
            return Err(mesh_error("ligne ramifiee ou mal orientee"));
        }
    }
    let ends: HashSet<NodeId> = elements.iter().map(|e| last(e)).collect();
    // A closed line has no free start: keep the order it was built in.
    let start = elements.iter().find(|e| !ends.contains(&e[0])).unwrap_or(&elements[0])[0];
    let mut out = vec![start];
    let mut used = 0;
    let mut at = start;
    while let Some(i) = from.remove(&at) {
        out.extend_from_slice(&elements[i][1..]);
        at = last(elements[i]);
        used += 1;
    }
    if used == elements.len() { Ok(out) } else { Err(mesh_error("ligne discontinue ou mal orientee")) }
}

/// An element that joins two lines has no travel order.
fn check_line(mesh: &Mesh) -> Result<()> {
    if mesh.filled().any(|z| z.kind.dim() != 1 || z.kind.is_interface()) {
        return Err(mesh_error("le maillage doit etre une ligne"));
    }
    Ok(())
}

/// Nodes of each connected part of a line, middle nodes included. A line in one
/// piece runs as [`polyline`] says. Otherwise each part runs the way of its first
/// segment, and the segments of the other way are turned round.
pub fn polylines(mesh: &Mesh) -> Result<Vec<Vec<NodeId>>> {
    check_line(mesh)?;
    if let Ok(chain) = polyline(mesh) {
        return Ok(vec![chain]);
    }
    let elements: Vec<&[NodeId]> = mesh.zones.iter().flat_map(Zone::elements).collect();
    if elements.is_empty() {
        return Err(mesh_error("ligne vide"));
    }
    let ends = |i: usize| (elements[i][0], elements[i][elements[i].len() - 1]);
    let mut around: HashMap<NodeId, Vec<usize>> = HashMap::new();
    for i in 0..elements.len() {
        let (a, b) = ends(i);
        if a == b {
            return Err(mesh_error("ligne : un segment a ses deux extremites confondues"));
        }
        for n in [a, b] {
            let near = around.entry(n).or_default();
            near.push(i);
            if near.len() > 2 {
                return Err(mesh_error("ligne ramifiee"));
            }
        }
    }
    let mut used = vec![false; elements.len()];
    // The nodes met after the segment `from` when it is left by the node `at`.
    let follow = |mut from: usize, mut at: NodeId, used: &mut Vec<bool>| {
        let mut met = Vec::new();
        while let Some(&next) = around[&at].iter().find(|&&i| i != from && !used[i]) {
            used[next] = true;
            let inner = &elements[next][1..elements[next].len() - 1];
            let (a, b) = ends(next);
            met.extend_from_slice(inner);
            at = if a == at { b } else { a };
            met.push(at);
            from = next;
        }
        met
    };
    let mut out = Vec::new();
    for first in 0..elements.len() {
        if used[first] {
            continue;
        }
        used[first] = true;
        let (a, b) = ends(first);
        let after = follow(first, b, &mut used);
        let mut chain = follow(first, a, &mut used);
        chain.reverse();
        chain.extend_from_slice(elements[first]);
        chain.extend(after);
        out.push(chain);
    }
    Ok(out)
}

/// First and last point of a line or of a list of points.
pub fn end_points(mesh: &Mesh) -> Result<(NodeId, NodeId)> {
    let chain = if mesh.filled().all(|z| z.kind == ElemKind::Poi1) { mesh.nodes() } else { polyline(mesh)? };
    match (chain.first(), chain.last()) {
        (Some(&a), Some(&b)) => Ok((a, b)),
        _ => Err(mesh_error("maillage vide")),
    }
}

/// `POIN PROC`: node closest to a position.
pub fn closest(nodes: &NodeStore, mesh: &Mesh, target: [f64; 3]) -> Result<NodeId> {
    mesh.nodes()
        .into_iter()
        .min_by(|&a, &b| {
            let d = |n| norm(sub(nodes.xyz(n), target));
            d(a).total_cmp(&d(b))
        })
        .ok_or_else(|| mesh_error("maillage vide"))
}

/// Locus used by `POIN DROI`, `PLAN`, `CYLI` and `SPHE`.
#[derive(Clone, Copy, Debug)]
pub enum Surface {
    Line([f64; 3], [f64; 3]),
    Plane([f64; 3], [f64; 3], [f64; 3]),
    /// Two points of the axis and one point of the cylinder.
    Cylinder([f64; 3], [f64; 3], [f64; 3]),
    /// Centre and one point of the sphere.
    Sphere([f64; 3], [f64; 3]),
}

pub fn on_surface(nodes: &NodeStore, mesh: &Mesh, locus: Surface, tolerance: f64) -> Result<Vec<NodeId>> {
    let to_axis = |p, a, axis| norm(cross(sub(p, a), axis));
    let distance: Box<dyn Fn([f64; 3]) -> f64> = match locus {
        Surface::Line(a, b) => {
            let axis = unit(sub(b, a))?;
            Box::new(move |p| to_axis(p, a, axis))
        }
        Surface::Plane(a, b, c) => {
            let normal = unit(cross(sub(b, a), sub(c, a)))?;
            Box::new(move |p| dot(sub(p, a), normal).abs())
        }
        Surface::Cylinder(a, b, on) => {
            let axis = unit(sub(b, a))?;
            let radius = to_axis(on, a, axis);
            Box::new(move |p| (to_axis(p, a, axis) - radius).abs())
        }
        Surface::Sphere(c, on) => {
            let radius = norm(sub(on, c));
            Box::new(move |p| (norm(sub(p, c)) - radius).abs())
        }
    };
    Ok(mesh.nodes().into_iter().filter(|&n| distance(nodes.xyz(n)) <= tolerance).collect())
}

pub fn elements_of_kind(mesh: &Mesh, kind: ElemKind) -> Mesh {
    keep_zones(mesh, |z| z.kind == kind)
}

pub fn elements_of_color(mesh: &Mesh, color: &str) -> Mesh {
    keep_zones(mesh, |z| z.color == color)
}

fn keep_zones(mesh: &Mesh, keep: impl Fn(&Zone) -> bool) -> Mesh {
    Mesh { zones: mesh.zones.iter().filter(|z| keep(z)).cloned().collect(), sides: Vec::new() }
}

/// Elements accepted by `keep`, empty zones dropped.
pub fn select_elements(mesh: &Mesh, keep: impl Fn(&[NodeId]) -> bool) -> Mesh {
    let zones = mesh
        .zones
        .iter()
        .map(|z| Zone { conn: z.elements().filter(|e| keep(e)).flatten().copied().collect(), ..z.clone() })
        .filter(|z| !z.is_empty())
        .collect();
    Mesh { zones, sides: Vec::new() }
}

/// The `rank`-th element, counted from 1.
pub fn element(mesh: &Mesh, rank: i64) -> Result<Mesh> {
    let found = mesh
        .zones
        .iter()
        .flat_map(|z| z.elements().map(move |e| (z, e)))
        .nth(usize::try_from(rank - 1).unwrap_or(usize::MAX));
    match found {
        Some((z, e)) => Ok(Mesh::single(Zone { conn: e.to_vec(), ..z.clone() })),
        None => {
            Err(mesh_error(format!("element {rank} demande, le maillage en compte {}", mesh.element_count())))
        }
    }
}

/// `ELEM CONT`: elements having `node` among their vertices.
pub fn containing(mesh: &Mesh, node: NodeId) -> Mesh {
    select_elements(mesh, |e| e.contains(&node))
}

/// `ELEM APPU`: elements with all (strict) or at least one node in `support`.
pub fn lying_on(mesh: &Mesh, support: &HashSet<NodeId>, strict: bool) -> Mesh {
    select_elements(mesh, |e| {
        if strict { e.iter().all(|n| support.contains(n)) } else { e.iter().any(|n| support.contains(n)) }
    })
}

/// `ELEM COMP`: part of a line between two of its points, described from `a` to `b`.
///
/// Two paths join the points of a closed line: the one that follows the line from `a` is
/// taken. Swapping the points gives the other one.
pub fn segment_between(mesh: &Mesh, a: NodeId, b: NodeId) -> Result<Mesh> {
    let chain = polyline(mesh)?;
    let find = |n| {
        chain.iter().position(|&c| c == n).ok_or_else(|| mesh_error("ELEM COMP : point hors de la ligne"))
    };
    let (i, j) = (find(a)?, find(b)?);
    if chain[0] == chain[chain.len() - 1] && i != j {
        return follow_ring(mesh, a, b);
    }
    let part: HashSet<NodeId> = chain[i.min(j)..=i.max(j)].iter().copied().collect();
    let out = lying_on(mesh, &part, true);
    Ok(if i <= j { out } else { crate::reverse(&out) })
}

/// Elements met from `a` to `b` along a closed line whose segments all run the same way.
fn follow_ring(mesh: &Mesh, a: NodeId, b: NodeId) -> Result<Mesh> {
    let from: HashMap<NodeId, (&Zone, &[NodeId])> =
        mesh.zones.iter().flat_map(|z| z.elements().map(move |e| (e[0], (z, e)))).collect();
    let mut out = Mesh::default();
    let mut at = a;
    for _ in 0..from.len() {
        let Some(&(zone, e)) = from.get(&at) else { break };
        match out.zones.last_mut() {
            Some(last) if last.kind == zone.kind && last.color == zone.color => {
                last.conn.extend_from_slice(e)
            }
            _ => out.zones.push(Zone::new(zone.kind, &zone.color, e.to_vec())),
        }
        at = e[e.len() - 1];
        if at == b {
            return Ok(out);
        }
    }
    Err(mesh_error("ELEM COMP : les points doivent etre aux bouts des segments de la ligne"))
}

/// `CONT`: edges belonging to a single surface element, chained in order.
pub fn boundary(mesh: &Mesh) -> Result<Mesh> {
    let mut edges: HashMap<(NodeId, NodeId), usize> = HashMap::new();
    let mut all: Vec<Vec<NodeId>> = Vec::new();
    for zone in mesh.filled() {
        if zone.kind.dim() != 2 || zone.kind.is_interface() {
            return Err(mesh_error("CONT : le maillage doit etre une surface"));
        }
        for e in zone.elements() {
            for edge in zone.kind.edges() {
                let nodes: Vec<NodeId> = edge.iter().map(|&i| e[i]).collect();
                let (a, b) = (nodes[0], nodes[nodes.len() - 1]);
                *edges.entry((a.min(b), a.max(b))).or_insert(0) += 1;
                all.push(nodes);
            }
        }
    }
    all.retain(|n| {
        let (a, b) = (n[0], n[n.len() - 1]);
        edges[&(a.min(b), a.max(b))] == 1
    });
    let color = mesh.filled().next().map_or("DEFA", |z| z.color.as_str());
    let mut ordered: Vec<Vec<NodeId>> = Vec::with_capacity(all.len());
    while !all.is_empty() {
        let next = ordered
            .last()
            .and_then(|last| {
                let end = last[last.len() - 1];
                all.iter().position(|n| n[0] == end)
            })
            .unwrap_or(0);
        ordered.push(all.remove(next));
    }
    let mut out = Mesh::default();
    for (kind, len) in [(ElemKind::Seg2, 2), (ElemKind::Seg3, 3)] {
        let conn: Vec<NodeId> = ordered.iter().filter(|n| n.len() == len).flatten().copied().collect();
        if !conn.is_empty() {
            out.zones.push(Zone::new(kind, color, conn));
        }
    }
    Ok(out)
}
