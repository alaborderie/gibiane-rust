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
    if mesh.zones.iter().any(|z| z.kind.dim() != 1) {
        return Err(mesh_error("le maillage doit etre une ligne"));
    }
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

/// First and last point of a line or of a list of points.
pub fn end_points(mesh: &Mesh) -> Result<(NodeId, NodeId)> {
    let chain =
        if mesh.zones.iter().all(|z| z.kind == ElemKind::Poi1) { mesh.nodes() } else { polyline(mesh)? };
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

/// `ELEM COMP`: part of a line between two of its points.
pub fn segment_between(mesh: &Mesh, a: NodeId, b: NodeId) -> Result<Mesh> {
    let chain = polyline(mesh)?;
    let find = |n| {
        chain.iter().position(|&c| c == n).ok_or_else(|| mesh_error("ELEM COMP : point hors de la ligne"))
    };
    let (i, j) = (find(a)?, find(b)?);
    let part: HashSet<NodeId> = chain[i.min(j)..=i.max(j)].iter().copied().collect();
    let out = lying_on(mesh, &part, true);
    Ok(if i <= j { out } else { crate::reverse(&out) })
}

/// `CONT`: edges belonging to a single surface element, chained in order.
pub fn boundary(mesh: &Mesh) -> Result<Mesh> {
    let mut edges: HashMap<(NodeId, NodeId), usize> = HashMap::new();
    let mut all: Vec<Vec<NodeId>> = Vec::new();
    for zone in &mesh.zones {
        if zone.kind.dim() != 2 {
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
    let color = mesh.zones.first().map_or("DEFA", |z| z.color.as_str());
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
