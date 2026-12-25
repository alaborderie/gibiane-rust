//! `ARET`: the sharp edges of a surface or of a solid.

use crate::topology::area_vector;
use crate::{envelope, mesh_error};
use gibiane_core::mesh::{cross, dot, norm, scale, sub};
use gibiane_core::{ElemKind, Error, Mesh, NodeId, NodeStore, Result, Zone};
use std::collections::HashMap;

/// What rounding may add to an angle between facets, in degrees.
const ROUNDING: f64 = 1e-9;

/// An edge between facets, and the normal of each facet as if all of them ran along
/// the edge from its lower node to the other one.
struct Edge {
    nodes: Vec<NodeId>,
    normals: Vec<[f64; 3]>,
}

/// The edges where the normals of two neighbouring facets are more than `degrees`
/// apart. The facets are the elements of a surface, or the faces that bound a solid.
/// The edge of an open surface has one facet only, hence no angle: it is left out.
///
/// The way the facets turn does not count. The result is made of SEG2, as the notice
/// has it; an edge with a middle node gives two.
pub fn sharp_edges(nodes: &NodeStore, mesh: &Mesh, degrees: f64) -> Result<Mesh> {
    if !(degrees > 0.0 && degrees < 180.0) {
        return Err(Error::value(format!("ARET : angle de {degrees} degres hors de l'intervalle ]0, 180[")));
    }
    let dims: Vec<usize> = mesh.filled().map(|z| z.kind.dim()).collect();
    if dims.is_empty() || mesh.filled().any(|z| z.kind.is_interface()) {
        return Err(mesh_error("ARET : le maillage doit etre une surface ou un volume non vide"));
    }
    let surface = match dims[0] {
        _ if dims.iter().any(|d| *d != dims[0]) => {
            return Err(mesh_error("ARET : le maillage melange des elements de dimensions differentes"));
        }
        3 => envelope(mesh)?,
        2 => mesh.clone(),
        _ => return Err(mesh_error("ARET : le maillage doit etre une surface ou un volume")),
    };
    let mut ranks: HashMap<(NodeId, NodeId), usize> = HashMap::new();
    let mut edges: Vec<Edge> = Vec::new();
    for zone in surface.filled() {
        for e in zone.elements() {
            let at: Vec<[f64; 3]> =
                zone.kind.corners().iter().map(|&i| sub(nodes.xyz(e[i]), nodes.xyz(e[0]))).collect();
            let normal = area_vector(&at);
            let size = at.iter().fold(0.0, |m: f64, &p| m.max(dot(p, p)));
            if norm(normal).is_nan() || norm(normal) <= 1e-14 * size {
                return Err(mesh_error(format!("ARET : facette {} de surface nulle", zone.kind.name())));
            }
            for edge in zone.kind.edges() {
                let ends: Vec<NodeId> = edge.iter().map(|&i| e[i]).collect();
                let (a, b) = (ends[0], ends[ends.len() - 1]);
                let rank = *ranks.entry((a.min(b), a.max(b))).or_insert_with(|| {
                    edges.push(Edge { nodes: ends, normals: Vec::new() });
                    edges.len() - 1
                });
                // Neighbours that turn the same way run along their edge in opposite ways.
                edges[rank].normals.push(if a < b { normal } else { scale(normal, -1.0) });
            }
        }
    }
    let angle = |a: [f64; 3], b: [f64; 3]| norm(cross(a, b)).atan2(-dot(a, b)).to_degrees();
    let sharp = edges.iter().filter(|edge| {
        let normals = &edge.normals;
        (1..normals.len()).any(|i| (0..i).any(|j| angle(normals[i], normals[j]) > degrees + ROUNDING))
    });
    let conn: Vec<NodeId> = sharp.flat_map(|edge| edge.nodes.windows(2).flatten().copied()).collect();
    let color = mesh.filled().next().map_or("DEFA", |z| z.color.as_str());
    Ok(if conn.is_empty() { Mesh::default() } else { Mesh::single(Zone::new(ElemKind::Seg2, color, conn)) })
}
