//! `HOMO`: homothety of several objects at once.

use crate::{mesh_error, reverse};
use gibiane_core::{Exact, Mesh, NodeId, NodeStore, Result};
use std::collections::{HashMap, HashSet};

/// Images of `meshes` under `p -> centre + ratio (p - centre)`. A node shared by
/// several of them keeps one image. With `mirrored`, the map reverses the space,
/// so surface and volume elements are reversed to stay the right way out, as
/// `SYME` does. Nothing is created when the ratio or an image is refused.
pub fn homothety(
    nodes: &mut NodeStore,
    meshes: &[&Mesh],
    centre: [f64; 3],
    ratio: f64,
    mirrored: bool,
) -> Result<Vec<Mesh>> {
    if ratio == 0.0 || !ratio.is_finite() {
        return Err(gibiane_core::Error::value(format!("HOMO : rapport nul ou non fini : {ratio}")));
    }
    let mut seen = HashSet::new();
    let originals: Vec<NodeId> = meshes.iter().flat_map(|m| m.nodes()).filter(|n| seen.insert(*n)).collect();
    nodes.reserve(originals.len())?;
    if originals.iter().flat_map(|&n| nodes.xyz(n)).chain(centre).any(|x| !x.is_finite()) {
        return Err(mesh_error("HOMO : coordonnee infinie ou indefinie"));
    }
    // `ratio p + (1 - ratio) centre`, rounded once: neither a distant centre nor large
    // coordinates that compensate cost any digit.
    let ratio = Exact::from(ratio);
    let still = centre.map(|c| &(Exact::from(1.0) - ratio.clone()) * &Exact::from(c));
    let place = |x: f64, still: &Exact| (&ratio * &Exact::from(x) + still).value();
    let placed: Vec<[f64; 3]> = originals
        .iter()
        .map(|&n| {
            let xyz = nodes.xyz(n);
            [0, 1, 2].map(|i| place(xyz[i], &still[i]))
        })
        .collect();
    if placed.iter().flatten().any(|x| !x.is_finite()) {
        return Err(mesh_error("HOMO : image d'un noeud infinie ou indefinie"));
    }
    let copies: HashMap<NodeId, NodeId> = originals
        .into_iter()
        .zip(placed)
        .map(|(n, xyz)| Ok((n, nodes.add(xyz, nodes.density(n))?)))
        .collect::<Result<_>>()?;
    meshes.iter().map(|m| image(m, &copies, mirrored)).collect()
}

fn image(mesh: &Mesh, copies: &HashMap<NodeId, NodeId>, mirrored: bool) -> Result<Mesh> {
    let mut out = mesh.clone();
    for zone in &mut out.zones {
        for n in &mut zone.conn {
            *n = copies[n];
        }
        // Lines and points keep their order, as with `SYME`.
        if mirrored && zone.kind.dim() > 1 {
            *zone = reverse(&Mesh::single(zone.clone())).zones.remove(0);
        }
    }
    out.sides = mesh
        .sides
        .iter()
        .map(|side| {
            // A side may hold nodes that the elements do not: it is then dropped.
            side.nodes().iter().all(|n| copies.contains_key(n)).then(|| image(side, copies, false))
        })
        .collect::<Option<Result<Vec<_>>>>()
        .transpose()?
        .map_or_else(Vec::new, |sides| sides.into_iter().map(std::rc::Rc::new).collect());
    // The sides of a reversed surface or volume would no longer turn with it.
    if mirrored {
        out.sides.clear();
    }
    Ok(out)
}
