use crate::mesh_error;
use gibiane_core::mesh::{MAX_CONNECTIVITY, add, connectivity, norm, scale, sub};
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
                ElemKind::Py13 => swap(&mut elements, &[(1, 7), (2, 6), (3, 5), (9, 11)]),
                ElemKind::Pr15 => swap(&mut elements, &[(1, 5), (2, 4), (7, 8), (10, 14), (11, 13)]),
                // The centre of a surface stays last.
                ElemKind::Tri7 | ElemKind::Qua9 => {
                    let ring = z.kind.nodes() - 1;
                    elements.iter_mut().for_each(|e| e[1..ring].reverse());
                }
                ElemKind::Te15 => swap(&mut elements, &[(2, 4), (1, 5), (7, 8), (11, 13)]),
                ElemKind::Py19 => {
                    swap(&mut elements, &[(1, 7), (2, 6), (3, 5), (9, 11), (14, 17), (15, 16)]);
                }
                ElemKind::Pr21 => {
                    swap(&mut elements, &[(1, 5), (2, 4), (7, 8), (10, 14), (11, 13), (17, 19)]);
                }
                ElemKind::Cu27 => {
                    let swaps =
                        [(2, 6), (1, 7), (3, 5), (9, 11), (14, 18), (13, 19), (15, 17), (22, 25), (23, 24)];
                    swap(&mut elements, &swaps);
                }
                // Both sides turn, and keep their places.
                ElemKind::Rac2 => swap(&mut elements, &[(0, 1), (2, 3)]),
                ElemKind::Rac3 => swap(&mut elements, &[(0, 2), (3, 5)]),
                ElemKind::Lia3 | ElemKind::Lia4 | ElemKind::Lia6 | ElemKind::Lia8 => {
                    let half = z.kind.nodes() / 2;
                    for e in &mut elements {
                        e[1..half].reverse();
                        e[half + 1..].reverse();
                    }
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

/// `CHAN SURFACE`: every face of the solids once, as triangles and
/// quadrilaterals of their degree; surfaces stay as they are.
pub fn to_faces(mesh: &Mesh) -> Result<Mesh> {
    let mut seen = HashSet::new();
    let mut out = Mesh::default();
    for zone in mesh.filled() {
        if zone.kind.dim() == 2 {
            out = out.union(&Mesh::single(zone.clone()));
            continue;
        }
        if zone.kind.dim() != 3 {
            return Err(mesh_error(format!("CHAN SURFACE : {} n'a pas de facette", zone.kind.name())));
        }
        let mut found: Vec<(ElemKind, Vec<NodeId>)> = Vec::new();
        for e in zone.elements() {
            for face in zone.kind.faces() {
                let nodes: Vec<NodeId> = face.iter().map(|&i| e[i]).collect();
                let mut key = nodes.clone();
                key.sort_unstable();
                if !seen.insert(key) {
                    continue;
                }
                let kind = match nodes.len() {
                    3 => ElemKind::Tri3,
                    4 => ElemKind::Qua4,
                    6 => ElemKind::Tri6,
                    7 => ElemKind::Tri7,
                    8 => ElemKind::Qua8,
                    _ => ElemKind::Qua9,
                };
                match found.iter_mut().find(|f| f.0 == kind) {
                    Some(f) => f.1.extend(nodes),
                    None => found.push((kind, nodes)),
                }
            }
        }
        for (kind, conn) in found {
            out = out.union(&Mesh::single(Zone::new(kind, &zone.color, conn)));
        }
    }
    Ok(out)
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

/// Place of the centre of an element: the weight of each corner, and for each edge
/// how much the centre follows its middle when the middle leaves the straight line.
/// This is where the shape functions send the centre of the reference element, the
/// centre of gravity when the element is straight.
fn centre_weights(kind: ElemKind) -> (Vec<f64>, Vec<f64>) {
    let mixed = |corners: &[(f64, usize)], edges: &[(f64, usize)]| {
        let spread =
            |list: &[(f64, usize)]| list.iter().flat_map(|&(w, n)| std::iter::repeat_n(w, n)).collect();
        (spread(corners), spread(edges))
    };
    match kind.linear() {
        ElemKind::Tri3 => mixed(&[(1.0 / 3.0, 3)], &[(4.0 / 9.0, 3)]),
        ElemKind::Qua4 => mixed(&[(0.25, 4)], &[(0.5, 4)]),
        ElemKind::Tet4 => mixed(&[(0.25, 4)], &[(0.25, 6)]),
        // A quarter of the way up from the base.
        ElemKind::Pyr5 => mixed(&[(3.0 / 16.0, 4), (0.25, 1)], &[(9.0 / 32.0, 4), (3.0 / 16.0, 4)]),
        ElemKind::Pri6 => mixed(&[(1.0 / 6.0, 6)], &[(2.0 / 9.0, 6), (1.0 / 3.0, 3)]),
        _ => mixed(&[(0.125, 8)], &[(0.25, 12)]),
    }
}

/// Adds the centre of an element of `kind`, which has middle nodes and no centre.
fn add_centre(nodes: &mut NodeStore, kind: ElemKind, element: &[NodeId]) -> Result<NodeId> {
    let (corners, edges) = centre_weights(kind);
    let (mut at, mut density) = ([0.0; 3], 0.0);
    for (&i, &w) in kind.corners().iter().zip(&corners) {
        at = add(at, scale(nodes.xyz(element[i]), w));
        density += w * nodes.density(element[i]);
    }
    for (edge, &w) in kind.edges().iter().zip(&edges) {
        let [a, m, b] = [0, 1, 2].map(|i| nodes.xyz(element[edge[i]]));
        at = add(at, scale(sub(m, scale(add(a, b), 0.5)), w));
    }
    nodes.add(at, density)
}

/// Corners of a face or of a surface element, whatever way it turns.
fn face_key(corners: impl Iterator<Item = NodeId>) -> Vec<NodeId> {
    let mut key: Vec<NodeId> = corners.collect();
    key.sort_unstable();
    key
}

/// Local corners and centre of each face with a centre: those of a complete solid,
/// or a complete surface element itself.
fn centred_faces(kind: ElemKind) -> Vec<(Vec<usize>, usize)> {
    if kind.dim() == 2 {
        return vec![(kind.corners().to_vec(), kind.nodes() - 1)];
    }
    kind.faces()
        .iter()
        .map(|f| (f[..f.len() - 1].iter().step_by(2).copied().collect(), f[f.len() - 1]))
        .collect()
}

/// The centres that the complete elements of `mesh` give to its faces.
fn known_centres(mesh: &Mesh) -> Result<HashMap<Vec<NodeId>, NodeId>> {
    let mut centres = HashMap::new();
    let mut rivals = HashSet::new();
    let (complete, others): (Vec<_>, Vec<_>) = mesh.zones.iter().partition(|z| z.kind.has_centres());
    if complete.is_empty() {
        return Ok(centres);
    }
    for zone in complete {
        let faces = centred_faces(zone.kind);
        for e in zone.elements() {
            for (corners, centre) in &faces {
                let key = face_key(corners.iter().map(|&i| e[i]));
                if *centres.entry(key.clone()).or_insert(e[*centre]) != e[*centre] {
                    rivals.insert(key);
                }
            }
        }
    }
    for zone in others {
        let Some(faces) = zone.kind.complete().filter(|k| k.has_centres()).map(centred_faces) else {
            continue;
        };
        // Local corners of the complete element as nodes of this one.
        let places: HashMap<usize, usize> = zone
            .kind
            .complete()
            .into_iter()
            .flat_map(|k| k.corners().iter().copied().zip(zone.kind.corners().iter().copied()))
            .collect();
        for e in zone.elements() {
            for (corners, _) in &faces {
                if rivals.contains(&face_key(corners.iter().map(|i| e[places[i]]))) {
                    return Err(mesh_error(
                        "CHAN : une face d'un element sans centre a deja 2 centres ; les confondre par ELIM",
                    ));
                }
            }
        }
    }
    Ok(centres)
}

/// The elements of `zone` with middle nodes. An edge has one middle in `middles`.
fn raised(
    nodes: &mut NodeStore,
    zone: &Zone,
    to: ElemKind,
    middles: &mut HashMap<EdgeEnds, NodeId>,
) -> Result<Vec<NodeId>> {
    let mut conn = connectivity(to, zone.len())?;
    for e in zone.elements() {
        // Edges shared with another element may already have their node. A
        // degenerate element repeats an edge, which gets one node.
        let edges = zone.kind.edges();
        let new: HashSet<_> =
            edges.iter().map(|edge| edge_ends(e, edge)).filter(|k| !middles.contains_key(k)).collect();
        nodes.reserve(new.len())?;
        let first = conn.len();
        conn.resize(first + to.nodes(), 0);
        for (&at, &n) in to.corners().iter().zip(e) {
            conn[first + at] = n;
        }
        for (edge, place) in edges.iter().zip(to.edges()) {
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
    Ok(conn)
}

/// The elements of `conn`, of kind `from` with middle nodes, with their centres. A
/// face has one centre in `centres`.
fn completed(
    nodes: &mut NodeStore,
    from: ElemKind,
    conn: &[NodeId],
    centres: &mut HashMap<Vec<NodeId>, NodeId>,
) -> Result<Vec<NodeId>> {
    let to = from.complete().ok_or_else(|| mesh_error("CHAN QUAF : element sans forme complete"))?;
    let flat = |corners: usize| if corners == 3 { ElemKind::Tri6 } else { ElemKind::Qua8 };
    let faces = centred_faces(to);
    let mut out = connectivity(to, conn.len() / from.nodes())?;
    for e in conn.chunks_exact(from.nodes()) {
        let first = out.len();
        out.extend_from_slice(e);
        out.resize(first + to.nodes(), 0);
        for (f, (corners, centre)) in faces.iter().enumerate() {
            let entry = centres.entry(face_key(corners.iter().map(|&i| e[i])));
            out[first + centre] = match entry {
                Entry::Occupied(slot) => *slot.get(),
                Entry::Vacant(slot) => {
                    let face: Vec<NodeId> = match from.faces().get(f) {
                        Some(face) => face.iter().map(|&i| e[i]).collect(),
                        None => e.to_vec(),
                    };
                    *slot.insert(add_centre(nodes, flat(corners.len()), &face)?)
                }
            };
        }
        if to.dim() == 3 {
            out[first + to.nodes() - 1] = add_centre(nodes, from, e)?;
        }
    }
    Ok(out)
}

/// `CHAN` with an element type, `LINE`, `QUAD` or `QUAF`. An element raised to
/// quadratic takes the middles, curved or not, of the quadratic elements that
/// share its edges, and a complete one the centres of the complete elements that
/// share its faces.
pub fn change_kind(nodes: &mut NodeStore, mesh: &Mesh, target: &str) -> Result<Mesh> {
    let named = ElemKind::from_name(target);
    let completes = target == "QUAF" || named.is_some_and(ElemKind::has_centres);
    let raises = completes || target == "QUAD" || named.is_some_and(ElemKind::is_quadratic);
    let mut middles = if raises { known_middles(mesh)? } else { HashMap::new() };
    let mut centres = if completes { known_centres(mesh)? } else { HashMap::new() };
    let mut out = Mesh::default();
    for zone in &mesh.zones {
        let family = |found: Option<ElemKind>, what: &str| {
            found.ok_or_else(|| {
                let name = zone.kind.name();
                Error::unsupported(format!("CHAN {target} : pas d'element {what} pour {name}"))
            })
        };
        let from = zone.kind;
        let wanted = match target {
            "LINE" => from.linear(),
            "QUAD" => family(from.quadratic(), "quadratique")?,
            "QUAF" => family(from.complete(), "complet")?,
            name => named.ok_or_else(|| Error::unsupported(format!("CHAN vers {name}")))?,
        };
        let middle = from.quadratic();
        let conn = match (from, wanted) {
            (a, b) if a == b => zone.conn.clone(),
            (ElemKind::Qua4, ElemKind::Tri3) => {
                zone.elements().flat_map(|e| [e[0], e[1], e[2], e[0], e[2], e[3]]).collect()
            }
            (ElemKind::Cub8 | ElemKind::Pri6 | ElemKind::Pyr5 | ElemKind::Cu27, ElemKind::Tet4) => {
                crate::convert::tetrahedra(nodes, zone)?
            }
            (ElemKind::Qua8, ElemKind::Tri6) => crate::convert::halved(nodes, zone)?,
            (_, to) if to == from.linear() => {
                zone.elements().flat_map(|e| from.corners().iter().map(|&i| e[i])).collect()
            }
            (_, to) if from.has_centres() && middle == Some(to) => {
                zone.elements().flat_map(|e| e[..to.nodes()].iter().copied()).collect()
            }
            (_, to) if middle == Some(to) => raised(nodes, zone, to, &mut middles)?,
            (_, to) if from.complete() == Some(to) => match middle {
                Some(middle) if middle != from => {
                    let conn = raised(nodes, zone, middle, &mut middles)?;
                    completed(nodes, middle, &conn, &mut centres)?
                }
                _ => completed(nodes, from, &zone.conn, &mut centres)?,
            },
            (_, to) => {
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
