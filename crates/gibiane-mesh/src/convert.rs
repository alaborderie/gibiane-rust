//! `CHAN` cuts of solids into tetrahedra and of eight-node quadrangles into two TRI6.

use crate::area_vector;
use crate::mesh_error;
use crate::topology::{signed_volume, turns_back};
use gibiane_core::mesh::{add, check_connectivity, connectivity, norm, scale, sub};
use gibiane_core::{ElemKind, NodeId, NodeStore, Result, Zone};

/// Places of the nodes of a CU27 in its grid of 3 x 3 x 3, level by level and row by row.
const CU27_GRID: [usize; 27] =
    [0, 1, 2, 7, 20, 3, 6, 5, 4, 8, 22, 9, 25, 26, 23, 11, 24, 10, 12, 13, 14, 19, 21, 15, 18, 17, 16];

/// The tetrahedra of a convex solid: its node of lowest id joined to the faces that
/// do not hold it, each quadrilateral cut through its own lowest node. The diagonal of
/// a face thus depends on its four nodes only, and two elements that share it agree.
fn cone(kind: ElemKind, element: &[NodeId], out: &mut Vec<NodeId>) {
    let Some(&apex) = element.iter().min() else { return };
    for face in kind.faces() {
        let nodes: Vec<NodeId> = face.iter().map(|&i| element[i]).collect();
        if nodes.contains(&apex) {
            continue;
        }
        let low = (0..nodes.len()).min_by_key(|&i| nodes[i]).unwrap_or(0);
        for k in 1..nodes.len() - 1 {
            let [a, b, c] = [0, k, k + 1].map(|i| nodes[(low + i) % nodes.len()]);
            // The face turns outward, away from the apex: a, c, b turns toward it.
            if a != b && b != c && c != a {
                out.extend([a, c, b, apex]);
            }
        }
    }
}

/// `CHAN TET4` of CUB8, PRI6, PYR5, and of CU27 cut into its eight hexahedra first.
/// Faces that are not planar lose or gain the volume between their two cuts.
pub(crate) fn tetrahedra(nodes: &NodeStore, zone: &Zone) -> Result<Vec<NodeId>> {
    let cells = match zone.kind {
        ElemKind::Cu27 => 8 * 6,
        ElemKind::Cub8 => 6,
        ElemKind::Pri6 => 3,
        _ => 2,
    };
    let mut conn = connectivity(ElemKind::Tet4, zone.len().saturating_mul(cells))?;
    for e in zone.elements() {
        let first = conn.len();
        if zone.kind == ElemKind::Cu27 {
            let at = |i: usize, j: usize, k: usize| e[CU27_GRID[9 * k + 3 * j + i]];
            for (i, j, k) in (0..8).map(|n| (n & 1, n >> 1 & 1, n >> 2)) {
                let corner = [(0, 0), (1, 0), (1, 1), (0, 1)];
                let cube: Vec<NodeId> =
                    (0..2).flat_map(|dk| corner.map(|(di, dj)| at(i + di, j + dj, k + dk))).collect();
                cone(ElemKind::Cub8, &cube, &mut conn);
            }
        } else {
            cone(zone.kind, e, &mut conn);
        }
        // All of them must turn the way their element does, and none be empty.
        let own = signed_volume(nodes, zone.kind, e);
        let points: Vec<[f64; 3]> = e.iter().map(|&n| nodes.xyz(n)).collect();
        let size = points.iter().map(|&p| norm(sub(p, points[0]))).fold(0.0, f64::max);
        let floor = 1e-12 * size * size * size;
        if conn[first..].as_chunks::<4>().0.iter().any(|t| {
            (signed_volume(nodes, ElemKind::Tet4, t) * own.signum()).partial_cmp(&floor)
                != Some(std::cmp::Ordering::Greater)
        }) || conn.len() == first
        {
            return Err(mesh_error(format!(
                "CHAN TET4 : element {} plat, non convexe ou trop gauche",
                zone.kind.name()
            )));
        }
    }
    Ok(conn)
}

/// `CHAN TRI6` of QUA8: two triangles along the shorter diagonal that leaves both sound,
/// whose middle node is the middle of the diagonal, carried by the curvature of the
/// sides.
pub(crate) fn halved(nodes: &mut NodeStore, zone: &Zone) -> Result<Vec<NodeId>> {
    check_connectivity(ElemKind::Tri6, zone.len().saturating_mul(2))?;
    nodes.reserve(zone.len())?;
    let mut conn = connectivity(ElemKind::Tri6, zone.len() * 2)?;
    for e in zone.elements() {
        let p: Vec<[f64; 3]> = e.iter().map(|&n| nodes.xyz(n)).collect();
        let bulge = (0..4).fold([0.0; 3], |sum, i| {
            let straight = scale(add(p[2 * i], p[(2 * i + 2) % 8]), 0.5);
            add(sum, scale(sub(p[2 * i + 1], straight), 0.5))
        });
        let normal = area_vector(&p.iter().map(|&q| sub(q, p[0])).collect::<Vec<_>>());
        let mut cuts = [0, 2].map(|a| (norm(sub(p[a + 4], p[a])), a));
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let sound = cuts.iter().find_map(|&(_, a)| {
            let middle = add(scale(add(p[a], p[a + 4]), 0.5), bulge);
            // Local nodes of the two triangles, 8 standing for the new one.
            let halves =
                [a, a + 4].map(|from| [0, 1, 2, 3, 4, 8].map(|i| if i == 8 { 8 } else { (from + i) % 8 }));
            let at = |i: usize| if i == 8 { sub(middle, p[0]) } else { sub(p[i], p[0]) };
            halves
                .iter()
                .all(|h| !turns_back(ElemKind::Tri6, &h.map(at), normal))
                .then_some((a, middle, halves))
        });
        let Some((a, middle, halves)) = sound else {
            return Err(mesh_error("CHAN TRI6 : aucune diagonale ne coupe le QUA8 en deux triangles sains"));
        };
        let density = 0.5 * (nodes.density(e[a]) + nodes.density(e[a + 4]));
        let new = nodes.add(middle, density)?;
        conn.extend(halves.iter().flat_map(|h| h.map(|i| if i == 8 { new } else { e[i] })));
    }
    Ok(conn)
}
