use crate::mesh_error;
use gibiane_core::mesh::{MAX_CONNECTIVITY, connectivity, norm, sub};
use gibiane_core::{ElemKind, Error, Mesh, NodeId, NodeStore, Result, Zone};
use std::collections::hash_map::Entry;
use std::collections::{HashMap, HashSet};
use std::rc::Rc;

pub fn with_color(mesh: &Mesh, color: &str) -> Mesh {
    let mut out = mesh.clone();
    for z in &mut out.zones {
        z.color = color.to_owned();
    }
    out
}

/// `INVE`: reverses the orientation of every element.
pub fn reverse(mesh: &Mesh) -> Mesh {
    let zones = mesh
        .zones
        .iter()
        .map(|z| {
            let mut elements: Vec<Vec<NodeId>> = z.elements().map(<[_]>::to_vec).collect();
            let swap = |elements: &mut [Vec<NodeId>], swaps: &[(usize, usize)]| {
                for e in elements {
                    swaps.iter().for_each(|&(a, b)| e.swap(a, b));
                }
            };
            // No wildcard: a new kind must say how it is reversed.
            match z.kind {
                // A point has no orientation.
                ElemKind::Poi1 => {}
                ElemKind::Seg2 | ElemKind::Seg3 => {
                    elements.reverse();
                    elements.iter_mut().for_each(|e| e.reverse());
                }
                ElemKind::Tri3 | ElemKind::Tri6 | ElemKind::Qua4 | ElemKind::Qua8 => {
                    elements.iter_mut().for_each(|e| e[1..].reverse());
                }
                ElemKind::Tet4 => swap(&mut elements, &[(1, 2)]),
                ElemKind::Pyr5 => swap(&mut elements, &[(1, 3)]),
                ElemKind::Pri6 => swap(&mut elements, &[(1, 2), (4, 5)]),
                ElemKind::Cub8 => swap(&mut elements, &[(1, 3), (5, 7)]),
                ElemKind::Te10 => swap(&mut elements, &[(2, 4), (1, 5), (7, 8)]),
                ElemKind::Cu20 => {
                    let swaps = [(2, 6), (1, 7), (3, 5), (9, 11), (14, 18), (13, 19), (15, 17)];
                    swap(&mut elements, &swaps);
                }
            }
            Zone { conn: elements.concat(), ..z.clone() }
        })
        .collect();
    Mesh { zones, sides: Vec::new() }
}

/// Copy of the mesh with new nodes placed by `map`.
pub fn transformed(nodes: &mut NodeStore, mesh: &Mesh, map: impl Fn([f64; 3]) -> [f64; 3]) -> Result<Mesh> {
    mapped(nodes, mesh, |_, xyz| Ok(map(xyz)))
}

/// Copy of the mesh whose node `n`, at `xyz`, moves to `map(n, xyz)`. Nothing
/// is created when `map` refuses a node.
pub fn mapped(
    nodes: &mut NodeStore,
    mesh: &Mesh,
    map: impl Fn(NodeId, [f64; 3]) -> Result<[f64; 3]>,
) -> Result<Mesh> {
    let originals = mesh.nodes();
    nodes.reserve(originals.len())?;
    let placed: Vec<[f64; 3]> = originals.iter().map(|&n| map(n, nodes.xyz(n))).collect::<Result<_>>()?;
    let copies: HashMap<NodeId, NodeId> = originals
        .into_iter()
        .zip(placed)
        .map(|(n, xyz)| Ok((n, nodes.add(xyz, nodes.density(n))?)))
        .collect::<Result<_>>()?;
    renumbered(mesh, &copies)
}

fn renumbered(mesh: &Mesh, copies: &HashMap<NodeId, NodeId>) -> Result<Mesh> {
    let copy = |n: &NodeId| {
        let found = copies.get(n).copied();
        found.ok_or_else(|| mesh_error(format!("le noeud {} d'un cote n'est pas dans le maillage", n + 1)))
    };
    Ok(Mesh {
        zones: mesh
            .zones
            .iter()
            .map(|z| Ok(Zone { conn: z.conn.iter().map(copy).collect::<Result<_>>()?, ..z.clone() }))
            .collect::<Result<_>>()?,
        sides: mesh.sides.iter().map(|s| Ok(Rc::new(renumbered(s, copies)?))).collect::<Result<_>>()?,
    })
}

/// `ET` on meshes: the elements of both, each once.
pub fn unite(a: &Mesh, b: &Mesh) -> Result<Mesh> {
    let entries: usize = a.zones.iter().chain(&b.zones).map(|z| z.conn.len()).sum();
    if entries > MAX_CONNECTIVITY {
        return Err(mesh_error(format!(
            "maillage trop grand : {} elements a reunir",
            a.element_count() + b.element_count()
        )));
    }
    Ok(a.union(b))
}

pub fn to_points(mesh: &Mesh) -> Mesh {
    let color = mesh.zones.first().map_or("DEFA", |z| z.color.as_str());
    points_of(mesh, mesh.nodes(), color)
}

/// Points on `nodes`, taken from `source`. A node that `source` holds only
/// through loose points stays loose: selecting it does not make it an element.
pub fn points_of(source: &Mesh, nodes: Vec<NodeId>, color: &str) -> Mesh {
    let held = |loose| source.zones.iter().filter(move |z| z.loose == loose).flat_map(|z| &z.conn);
    let mut bare: HashSet<NodeId> = held(true).copied().collect();
    if bare.is_empty() {
        return Mesh::points(nodes, color);
    }
    for n in held(false) {
        bare.remove(n);
    }
    // One zone a run, so that the points keep their order.
    let zones = nodes
        .chunk_by(|a, b| bare.contains(a) == bare.contains(b))
        .map(|run| {
            let mut zone = Zone::new(ElemKind::Poi1, color, run.to_vec());
            zone.loose = bare.contains(&run[0]);
            zone
        })
        .collect();
    Mesh { zones, sides: Vec::new() }
}

/// `CHAN LIGNE`: every edge once.
pub fn to_lines(mesh: &Mesh) -> Mesh {
    let mut seen = HashSet::new();
    let mut out = Mesh::default();
    for zone in &mesh.zones {
        let mut conn = Vec::new();
        let mut kind = ElemKind::Seg2;
        for e in zone.elements() {
            for edge in zone.kind.edges() {
                let nodes: Vec<NodeId> = edge.iter().map(|&i| e[i]).collect();
                let (a, b) = (nodes[0], nodes[nodes.len() - 1]);
                if seen.insert((a.min(b), a.max(b))) {
                    kind = if nodes.len() == 3 { ElemKind::Seg3 } else { ElemKind::Seg2 };
                    conn.extend(nodes);
                }
            }
        }
        if !conn.is_empty() {
            out = out.union(&Mesh::single(Zone::new(kind, &zone.color, conn)));
        }
    }
    out
}

/// Both ends of an edge, whatever way an element runs along it.
type EdgeEnds = (NodeId, NodeId);

fn edge_ends(element: &[NodeId], edge: &[usize]) -> EdgeEnds {
    let (a, b) = (element[edge[0]], element[edge[edge.len() - 1]]);
    (a.min(b), a.max(b))
}

/// The middles that the quadratic elements of `mesh` give to its edges. They
/// are matched by node, never by position. An error when a linear element has
/// an edge whose middle cannot be told, since any choice would open a slit.
fn known_middles(mesh: &Mesh) -> Result<HashMap<EdgeEnds, NodeId>> {
    let (quadratic, linear): (Vec<_>, Vec<_>) = mesh.zones.iter().partition(|z| z.kind.is_quadratic());
    let mut middles = HashMap::new();
    let mut rivals = HashMap::new();
    if linear.is_empty() {
        return Ok(middles);
    }
    for zone in quadratic {
        for e in zone.elements() {
            for edge in zone.kind.edges() {
                let (ends, middle) = (edge_ends(e, edge), e[edge[1]]);
                if *middles.entry(ends).or_insert(middle) != middle {
                    rivals.entry(ends).or_insert(middle);
                }
            }
        }
    }
    for zone in linear {
        for e in zone.elements() {
            for edge in zone.kind.edges() {
                let ends @ (a, b) = edge_ends(e, edge);
                let Some(&middle) = middles.get(&ends) else { continue };
                if let Some(rival) = rivals.get(&ends) {
                    return Err(mesh_error(format!(
                        "CHAN : l'arete {}-{} d'un element lineaire a 2 milieux, {} et {} ; \
                         les confondre par ELIM s'ils coincident",
                        a + 1,
                        b + 1,
                        middle + 1,
                        rival + 1
                    )));
                }
                if a != b && e.contains(&middle) {
                    return Err(mesh_error(format!(
                        "CHAN : le milieu {} de l'arete {}-{} est aussi un sommet de l'element lineaire",
                        middle + 1,
                        a + 1,
                        b + 1
                    )));
                }
            }
        }
    }
    Ok(middles)
}

/// `CHAN` with an element type, `LINE` or `QUAD`. An element raised to
/// quadratic takes the middles, curved or not, of the quadratic elements that
/// share its edges.
pub fn change_kind(nodes: &mut NodeStore, mesh: &Mesh, target: &str) -> Result<Mesh> {
    let raises = target == "QUAD" || ElemKind::from_name(target).is_some_and(ElemKind::is_quadratic);
    let mut middles = if raises { known_middles(mesh)? } else { HashMap::new() };
    let mut out = Mesh::default();
    for zone in &mesh.zones {
        let wanted = match (target, zone.kind) {
            ("LINE", kind) => kind.linear(),
            ("QUAD", kind) => kind.quadratic().ok_or_else(|| {
                Error::unsupported(format!("CHAN QUAD : pas d'element quadratique pour {}", kind.name()))
            })?,
            (name, _) => {
                ElemKind::from_name(name).ok_or_else(|| Error::unsupported(format!("CHAN vers {name}")))?
            }
        };
        let conn = match (zone.kind, wanted) {
            (a, b) if a == b => zone.conn.clone(),
            (ElemKind::Qua4, ElemKind::Tri3) => {
                zone.elements().flat_map(|e| [e[0], e[1], e[2], e[0], e[2], e[3]]).collect()
            }
            (from, to) if to == from.linear() => {
                zone.elements().flat_map(|e| from.corners().iter().map(|&i| e[i])).collect()
            }
            (from, to) if from.quadratic() == Some(to) => {
                let mut conn = connectivity(wanted, zone.len())?;
                for e in zone.elements() {
                    // Edges shared with another element may already have their node.
                    // A degenerate element repeats an edge, which gets one node.
                    let new: HashSet<_> = zone
                        .kind
                        .edges()
                        .iter()
                        .map(|edge| edge_ends(e, edge))
                        .filter(|k| !middles.contains_key(k))
                        .collect();
                    nodes.reserve(new.len())?;
                    let first = conn.len();
                    conn.resize(first + to.nodes(), 0);
                    for (&at, &n) in to.corners().iter().zip(e) {
                        conn[first + at] = n;
                    }
                    for (edge, place) in from.edges().iter().zip(to.edges()) {
                        let ends @ (a, b) = edge_ends(e, edge);
                        conn[first + place[1]] = match middles.entry(ends) {
                            Entry::Occupied(slot) => *slot.get(),
                            Entry::Vacant(slot) => {
                                let (p, q) = (nodes.xyz(a), nodes.xyz(b));
                                let density = 0.5 * (nodes.density(a) + nodes.density(b));
                                *slot.insert(nodes.add([0, 1, 2].map(|i| 0.5 * (p[i] + q[i])), density)?)
                            }
                        };
                    }
                }
                conn
            }
            (from, to) => {
                return Err(Error::unsupported(format!("CHAN de {} vers {}", from.name(), to.name())));
            }
        };
        out = out.union(&Mesh::single(Zone { kind: wanted, conn, ..zone.clone() }));
    }
    Ok(out)
}

/// `ELIM`: merges nodes closer than `tolerance`, either within `first` or only
/// between `first` and `second`. Returns the number of merged nodes.
pub fn eliminate(
    nodes: &mut NodeStore,
    first: &Mesh,
    second: Option<&Mesh>,
    tolerance: f64,
) -> Result<usize> {
    if tolerance.is_nan() || tolerance <= 0.0 {
        return Err(mesh_error("ELIM : critere de distance nul ou negatif"));
    }
    let candidates = second.unwrap_or(first).nodes();
    // Sweep along x so that only nearby nodes are compared.
    let mut sorted: Vec<(f64, NodeId)> = first.nodes().into_iter().map(|n| (nodes.xyz(n)[0], n)).collect();
    sorted.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut merged = 0;
    for n in candidates {
        if nodes.canonical(n) != n {
            continue;
        }
        let p = nodes.xyz(n);
        let from = sorted.partition_point(|s| s.0 < p[0] - tolerance);
        let target = sorted[from..]
            .iter()
            .take_while(|s| s.0 <= p[0] + tolerance)
            .map(|s| s.1)
            .filter(|&m| m != n && nodes.canonical(m) == m && (second.is_some() || m < n))
            .find(|&m| norm(sub(nodes.xyz(m), p)) <= tolerance);
        if let Some(m) = target {
            nodes.merge(n, m);
            merged += 1;
        }
    }
    Ok(merged)
}
