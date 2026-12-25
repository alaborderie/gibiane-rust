//! Simplex decomposition, centroid and projection of existing geometry.

use crate::mesh_error;
use gibiane_core::mesh::{add, cross, dot, norm, scale, sub, unit};
use gibiane_core::{ElemKind, Mesh, NodeStore, Result};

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
