//! Elements between two facing lines (`RACC`) or surfaces (`LIAI`).

use crate::mesh_error;
use crate::topology::area_vector;
use gibiane_core::mesh::{check_connectivity, connectivity, norm, sub};
use gibiane_core::{ElemKind, Mesh, NodeId, NodeStore, Result, Zone};
use std::collections::HashSet;

/// What [`join`] built, and how many elements of each mesh it left alone.
pub struct Joined {
    pub mesh: Mesh,
    pub alone: (usize, usize),
}

/// The orders in which an element of the second side may face one of the first: from
/// each of its corners, both ways round. Middle nodes stay between their corners.
fn facing_orders(kind: ElemKind) -> Vec<Vec<usize>> {
    let n = kind.nodes();
    if kind.dim() == 1 {
        return vec![(0..n).collect(), (0..n).rev().collect()];
    }
    let from = |start: usize| {
        [(0..n).map(|i| (start + i) % n).collect(), (0..n).map(|i| (start + n - i) % n).collect()]
    };
    kind.corners().iter().flat_map(|&start| from(start)).collect()
}

/// Has the element two nodes at one place, or no length or area?
fn is_degenerate(nodes: &NodeStore, kind: ElemKind, element: &[NodeId]) -> bool {
    let at: Vec<[f64; 3]> = element.iter().map(|&n| sub(nodes.xyz(n), nodes.xyz(element[0]))).collect();
    let apart = |i: usize| at[..i].iter().map(move |&p| (i, p));
    let gaps: Vec<f64> = (1..at.len()).flat_map(apart).map(|(i, p)| norm(sub(at[i], p))).collect();
    let size = gaps.iter().copied().fold(0.0, f64::max);
    gaps.iter().any(|&g| g <= 1e-12 * size)
        || (kind.dim() == 2 && norm(area_vector(&at)) <= 1e-12 * size * size)
}

/// One element for each pair of elements of `a` and `b` whose nodes are `tolerance`
/// apart at most, one by one. Each element takes the nearest one of the other side,
/// and is used once. The nodes of `b` are put in front of those of `a`, whichever way
/// `b` runs.
pub fn join(
    nodes: &NodeStore,
    operator: &str,
    a: &Mesh,
    b: &Mesh,
    dim: usize,
    tolerance: f64,
    color: &str,
) -> Result<Joined> {
    let fits = |z: &Zone| z.kind.dim() == dim && z.kind.interface().is_some();
    if a.element_count() == 0 || b.element_count() == 0 {
        return Err(mesh_error(format!("{operator} : maillage vide")));
    }
    if let Some(zone) = a.filled().chain(b.filled()).find(|z| !fits(z)) {
        let wanted = if dim == 1 { "SEG2 ou SEG3" } else { "TRI3, QUA4, TRI6 ou QUA8" };
        return Err(mesh_error(format!("{operator} : elements {wanted} attendus, pas {}", zone.kind.name())));
    }
    let kinds = |m: &Mesh| {
        let mut kinds: Vec<ElemKind> = m.filled().map(|z| z.kind).collect();
        kinds.sort_unstable();
        kinds.dedup();
        kinds
    };
    if kinds(a) != kinds(b) {
        return Err(mesh_error(format!(
            "{operator} : les deux maillages n'ont pas les memes types d'elements"
        )));
    }
    let mut elements = a.filled().chain(b.filled()).flat_map(|z| z.elements().map(|e| (z.kind, e)));
    if let Some((kind, _)) = elements.find(|(kind, e)| is_degenerate(nodes, *kind, e)) {
        return Err(mesh_error(format!(
            "{operator} : un element {} a des noeuds confondus, une longueur ou une aire nulle",
            kind.name()
        )));
    }
    let mut mesh = Mesh::default();
    let mut alone = (0, 0);
    for kind in kinds(a) {
        let Some(joint) = kind.interface() else { continue };
        let elements = |m: &Mesh| -> Vec<NodeId> {
            m.zones.iter().filter(|z| z.kind == kind).flat_map(|z| z.conn.iter().copied()).collect()
        };
        let (conn_a, conn_b) = (elements(a), elements(b));
        let (sides_a, sides_b): (Vec<&[NodeId]>, Vec<&[NodeId]>) =
            (conn_a.chunks_exact(kind.nodes()).collect(), conn_b.chunks_exact(kind.nodes()).collect());
        check_connectivity(joint, sides_a.len())?;
        let orders = facing_orders(kind);
        // Largest gap between facing nodes, and mean one to choose among near orders.
        let gap = |e: &[NodeId], f: &[NodeId], order: &[usize]| {
            let gaps = e.iter().zip(order).map(|(&n, &i)| nodes.distance(n, f[i]));
            gaps.fold((0.0f64, 0.0), |(most, sum), g| (most.max(g), sum + g))
        };
        // Along x, so that only near elements are compared.
        let middle = |e: &[NodeId]| e.iter().fold(0.0, |sum, &n| sum + nodes.xyz(n)[0]) / e.len() as f64;
        let mut along: Vec<(f64, usize)> = sides_b.iter().enumerate().map(|(i, f)| (middle(f), i)).collect();
        along.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
        // The best element of `b` for each of `a`, and the reverse.
        type Best = Option<(f64, usize, usize)>;
        let mut of_a: Vec<Best> = vec![None; sides_a.len()];
        let mut of_b: Vec<Best> = vec![None; sides_b.len()];
        for (i, e) in sides_a.iter().enumerate() {
            let x = middle(e);
            let slack = tolerance + 1e-12 * x.abs();
            let from = along.partition_point(|p| p.0 < x - slack);
            for &(_, j) in along[from..].iter().take_while(|p| p.0 <= x + slack) {
                for (o, order) in orders.iter().enumerate() {
                    let (most, sum) = gap(e, sides_b[j], order);
                    if most > tolerance {
                        continue;
                    }
                    if of_a[i].is_none_or(|best| sum < best.0) {
                        of_a[i] = Some((sum, j, o));
                    }
                    if of_b[j].is_none_or(|best| sum < best.0) {
                        of_b[j] = Some((sum, i, o));
                    }
                }
            }
        }
        let mut conn = connectivity(joint, sides_a.len())?;
        for (i, e) in sides_a.iter().enumerate() {
            let Some((_, j, o)) = of_a[i].filter(|best| of_b[best.1].is_some_and(|back| back.1 == i)) else {
                continue;
            };
            let across: Vec<NodeId> = orders[o].iter().map(|&k| sides_b[j][k]).collect();
            let distinct: HashSet<NodeId> = e.iter().chain(&across).map(|&n| nodes.canonical(n)).collect();
            if distinct.len() != joint.nodes() {
                return Err(mesh_error(format!(
                    "{operator} : deux elements qui se font face ont des noeuds communs, il faut des points \
                     doubles"
                )));
            }
            conn.extend_from_slice(e);
            conn.extend(across);
        }
        let made = conn.len() / joint.nodes();
        alone.0 += sides_a.len() - made;
        alone.1 += sides_b.len() - made;
        if made > 0 {
            mesh.zones.push(Zone::new(joint, color, conn));
        }
    }
    if mesh.zones.is_empty() {
        return Err(mesh_error(format!(
            "{operator} : aucun element ne fait face a un autre a moins de {tolerance:e}"
        )));
    }
    Ok(Joined { mesh, alone })
}
