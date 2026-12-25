//! `SORT 'MED'` and `LIRE 'MED'`: between Gibiane objects and a MED document.

use super::vtk::{Export, export};
use super::{Out, target};
use crate::args::Args;
use crate::eval::Interp;
use crate::med::{Block, Codec, Document, Field, Group, Part, Support, codec};
use gibiane_core::mesh::{MAX_NODES, check_connectivity};
use gibiane_core::{
    ElemField, ElemKind, Error, FieldZone, Key, Mesh, Nature, NodeField, NodeId, Points, Result, Value, Zone,
};
use std::collections::{HashMap, HashSet};
use std::rc::Rc;

/// The mesh name in files written here; Gibiane meshes have none.
const MESH_NAME: &str = "MAILLAGE";

/// The Gibiane local node at each MED position. MED turns the base of a solid
/// the other way round and lists corners before the middles of edges.
fn med_order(kind: ElemKind) -> &'static [usize] {
    match kind {
        ElemKind::Poi1 => &[0],
        ElemKind::Seg2 => &[0, 1],
        ElemKind::Seg3 => &[0, 2, 1],
        ElemKind::Tri3 => &[0, 1, 2],
        ElemKind::Tri6 => &[0, 2, 4, 1, 3, 5],
        ElemKind::Qua4 => &[0, 1, 2, 3],
        ElemKind::Qua8 => &[0, 2, 4, 6, 1, 3, 5, 7],
        ElemKind::Tet4 => &[0, 2, 1, 3],
        ElemKind::Pyr5 => &[0, 3, 2, 1, 4],
        ElemKind::Pri6 => &[0, 2, 1, 3, 5, 4],
        ElemKind::Cub8 => &[0, 3, 2, 1, 4, 7, 6, 5],
        ElemKind::Te10 => &[0, 4, 2, 9, 5, 3, 1, 6, 8, 7],
        ElemKind::Cu20 => &[0, 6, 4, 2, 12, 18, 16, 14, 7, 5, 3, 1, 19, 17, 15, 13, 8, 11, 10, 9],
        // `document` refuses the others.
        _ => &[],
    }
}

/// Values given element by element in Gibiane order, in MED order.
fn to_med<T: Copy>(kind: ElemKind, values: &[T]) -> Vec<T> {
    let order = med_order(kind);
    values.chunks_exact(order.len()).flat_map(|e| order.iter().map(|&i| e[i])).collect()
}

/// The inverse of [`to_med`].
fn from_med<T: Copy>(kind: ElemKind, values: &[T]) -> Vec<T> {
    let order = med_order(kind);
    let mut out = values.to_vec();
    for (to, from) in out.chunks_exact_mut(order.len()).zip(values.chunks_exact(order.len())) {
        for (&i, &v) in order.iter().zip(from) {
            to[i] = v;
        }
    }
    out
}

fn linked() -> Result<&'static dyn Codec> {
    codec().ok_or_else(|| {
        Error::unsupported(
            "MED : cet executable ne lie pas HDF5 ; utiliser gibiane-med (docs/med.md), \
             ou SORT 'GIBI' pour un listing texte",
        )
    })
}

/// `SORT 'MED' mesh field 'name' ...`
pub fn write(it: &mut Interp, args: &mut Args) -> Result<()> {
    let codec = linked()?;
    let path = target(it, ".med")?;
    let (document, lost) = document(it, &export(args)?)?;
    codec.write(&path, &document).map_err(|e| Error::value(format!("fichier {path} : {e}")))?;
    if !lost.is_empty() {
        it.warn(format!("SORT MED : non ecrit dans {path} : {}", lost.join(", ")));
    }
    Ok(())
}

/// The document of an export, and what it leaves out.
fn document(it: &Interp, export: &Export) -> Result<(Document, Vec<&'static str>)> {
    let Export { mesh, nodal, cells, ignored } = export;
    if let Some(word) = ignored.first() {
        return Err(Error::unsupported(format!("SORT MED : '{word}'")));
    }
    let points = mesh.nodes();
    if points.is_empty() {
        return Err(Error::value("SORT MED : maillage vide"));
    }
    if let Some(zone) = mesh.zones.iter().find(|z| med_order(z.kind).is_empty()) {
        return Err(Error::unsupported(format!("SORT MED : elements {}", zone.kind.name())));
    }
    let dim = it.options.dim;
    let mut coords = Vec::with_capacity(points.len() * dim);
    for &n in &points {
        let xyz = it.nodes.xyz(n);
        if xyz[dim..].iter().any(|&c| c != 0.0) {
            return Err(Error::value(format!("SORT MED : un noeud sort de la dimension {dim} (OPTI DIME)")));
        }
        coords.extend_from_slice(&xyz[..dim]);
    }
    let index: HashMap<NodeId, usize> = points.iter().enumerate().map(|(i, &n)| (n, i)).collect();
    let blocks: Vec<(ElemKind, Vec<&[NodeId]>)> = by_kind(mesh);
    let mut names = HashSet::from([MESH_NAME]);
    if let Some(name) =
        nodal.iter().map(|f| &f.0).chain(cells.iter().map(|f| &f.0)).find(|n| !names.insert(n))
    {
        return Err(Error::value(format!("SORT MED : nom '{name}' employe deux fois")));
    }
    let mut fields = Vec::new();
    for (name, field) in nodal {
        fields.push(node_part(field, &index).map_err(|e| in_field(name, e))?.named(name)?);
    }
    for (name, field) in cells {
        fields.push(cell_parts(field, &blocks).map_err(|e| in_field(name, e))?.named(name)?);
    }

    let mut lost = Vec::new();
    let mut note = |when: bool, what| {
        if when {
            lost.push(what);
        }
    };
    note(mesh.zones.iter().any(|z| z.color != "DEFA"), "couleurs");
    note(nodal.iter().any(|f| f.1.nature != Nature::Undetermined), "nature des CHPOINT");
    note(nodal.iter().any(|f| !f.1.title.is_empty()), "titre des CHPOINT");
    note(cells.iter().any(|f| !f.1.subtype.is_empty()), "sous-type des MCHAML");
    let centred = |f: &ElemField| f.zones.iter().any(|z| z.points == Points::Centre);
    note(cells.iter().any(|f| centred(&f.1)), "position au centre (une valeur par element)");

    let blocks = blocks
        .into_iter()
        .map(|(kind, elements)| {
            let conn: Vec<usize> = elements.into_iter().flatten().map(|n| index[n]).collect();
            Block { kind, conn: to_med(kind, &conn), groups: Vec::new() }
        })
        .collect();
    let document =
        Document { mesh: MESH_NAME.to_owned(), dim, coords, blocks, fields, ..Document::default() };
    Ok((document, lost))
}

fn in_field(name: &str, reason: String) -> Error {
    Error::unsupported(format!("SORT MED : champ {name} : {reason}"))
}

/// Elements of each kind, in the order of the zones: MED has one block a kind.
/// Loose points are bare nodes there.
fn by_kind(mesh: &Mesh) -> Vec<(ElemKind, Vec<&[NodeId]>)> {
    let mut out: Vec<(ElemKind, Vec<&[NodeId]>)> = Vec::new();
    for zone in mesh.zones.iter().filter(|z| !z.is_empty() && !z.loose) {
        match out.iter_mut().find(|b| b.0 == zone.kind) {
            Some(block) => block.1.extend(zone.elements()),
            None => out.push((zone.kind, zone.elements().collect())),
        }
    }
    out
}

/// A field without its name.
struct Body {
    components: Vec<String>,
    parts: Vec<Part>,
}

impl Body {
    fn named(self, name: &str) -> Result<Field> {
        let refuse = |what: &str, text: &str, most: usize| {
            Error::value(format!("SORT MED : {what} '{text}' : 1 a {most} caracteres ASCII, sans '/'"))
        };
        let fits = |text: &str, most: usize| {
            (1..=most).contains(&text.len())
                && text.trim() == text
                && text.bytes().all(|c| (b' '..=b'~').contains(&c) && c != b'/')
        };
        if !fits(name, 64) || name.starts_with('.') {
            return Err(refuse("nom de champ", name, 64));
        }
        if let Some(c) = self.components.iter().find(|c| !fits(c, 16)) {
            return Err(refuse("composante", c, 16));
        }
        Ok(Field { name: name.to_owned(), components: self.components, parts: self.parts })
    }
}

fn node_part(field: &NodeField, index: &HashMap<NodeId, usize>) -> std::result::Result<Body, String> {
    let first = &field.comps.first().ok_or("aucune composante")?.1;
    if let Some((name, _)) = field.comps.iter().find(|c| !c.1.keys().eq(first.keys())) {
        return Err(format!("la composante {name} n'est pas definie aux memes noeuds que la premiere"));
    }
    if first.is_empty() {
        return Err("aucune valeur".into());
    }
    let outside = first.keys().filter(|n| !index.contains_key(n)).count();
    if outside > 0 {
        return Err(format!("{outside} noeud(s) hors du maillage ecrit (REDU)"));
    }
    let mut nodes: Vec<(usize, NodeId)> = first.keys().map(|n| (index[n], *n)).collect();
    nodes.sort_unstable();
    let values = field.comps.iter().map(|c| nodes.iter().map(|n| c.1[&n.1]).collect()).collect();
    let profile = (nodes.len() < index.len()).then(|| nodes.iter().map(|n| n.0).collect());
    Ok(Body {
        components: field.comps.iter().map(|c| c.0.clone()).collect(),
        parts: vec![Part { support: Support::Nodes, profile, values }],
    })
}

fn cell_parts(field: &ElemField, blocks: &[(ElemKind, Vec<&[NodeId]>)]) -> std::result::Result<Body, String> {
    let components = field.component_names();
    let zones: Vec<&FieldZone> = field.zones.iter().filter(|z| !z.support.is_empty()).collect();
    if components.is_empty() || zones.is_empty() {
        return Err("aucune valeur".into());
    }
    for zone in &zones {
        if let Some((name, _)) = zone.curves.first() {
            return Err(format!("la composante {name} est une courbe"));
        }
        if let Some(name) = components.iter().find(|c| zone.comp(c).is_none()) {
            return Err(format!("la composante {name} manque sur une zone"));
        }
    }
    let mut parts = Vec::new();
    let mut written = 0;
    for (kind, elements) in blocks {
        let mut rows: HashMap<&[NodeId], (&FieldZone, usize)> = HashMap::new();
        let mut support = None;
        for zone in zones.iter().filter(|z| z.support.kind == *kind) {
            let own = match zone.points {
                Points::Gauss => {
                    return Err("valeurs aux points de GAUSS ; passer aux noeuds (CHAN 'CHPO')".into());
                }
                Points::Nodes if zone.per_elem == kind.nodes() => Support::CellNodes(*kind),
                Points::Constant | Points::Centre if zone.per_elem == 1 => Support::Cells(*kind),
                _ => return Err(format!("{} valeurs par element {}", zone.per_elem, kind.name())),
            };
            if *support.get_or_insert(own) != own {
                return Err(format!("deux supports pour les elements {}", kind.name()));
            }
            for (e, nodes) in zone.support.elements().enumerate() {
                if rows.insert(nodes, (zone, e)).is_some() {
                    return Err(format!("deux valeurs pour un element {}", kind.name()));
                }
            }
        }
        let Some(support) = support else { continue };
        let found: Vec<(&FieldZone, usize)> = elements.iter().filter_map(|e| rows.get(e).copied()).collect();
        if found.len() < elements.len() {
            let missing = elements.len() - found.len();
            return Err(format!("{missing} element(s) {} sans valeur", kind.name()));
        }
        let distinct: HashSet<&[NodeId]> = elements.iter().copied().collect();
        written += distinct.len().min(rows.len());
        let values = components
            .iter()
            .map(|c| {
                let column: Vec<f64> = found
                    .iter()
                    .flat_map(|(zone, e)| {
                        let values = zone.comp(c).expect("checked above");
                        &values[e * zone.per_elem..(e + 1) * zone.per_elem]
                    })
                    .copied()
                    .collect();
                if let Support::CellNodes(_) = support { to_med(*kind, &column) } else { column }
            })
            .collect();
        parts.push(Part { support, profile: None, values });
    }
    let total: usize = zones.iter().map(|z| z.support.len()).sum();
    if written < total {
        return Err(format!("{} element(s) hors du maillage ecrit (REDU)", total - written));
    }
    Ok(Body { components, parts })
}

/// `LIRE 'MED' 'file'`: a TABLE of the mesh, its groups and its fields, indexed
/// by their names in the file.
pub fn read(it: &mut Interp, args: &mut Args) -> Out {
    let codec = linked()?;
    let path = match args.word() {
        Some(path) => path,
        None => super::formats::default_input(it)?,
    };
    if let Some(item) = args.items.first() {
        return Err(Error::unsupported(format!("LIRE MED : {}", item.describe())));
    }
    let in_file = |reason: String| Error::value(format!("fichier {path} : {reason}"));
    let document = codec.read(&path).map_err(in_file)?;
    check(&document).map_err(in_file)?;
    if document.dim != it.options.dim {
        return Err(in_file(format!("maillage de dimension {0} ; donner OPTI DIME {0}", document.dim)));
    }
    let table = objects(it, &document)?;
    for note in &document.notes {
        it.warn(format!("LIRE MED : {path} : {note}"));
    }
    Ok(vec![table])
}

/// Everything [`objects`] relies on. Files come from outside.
fn check(document: &Document) -> std::result::Result<(), String> {
    let Document { dim, coords, blocks, node_groups, fields, .. } = document;
    if !(1..=3).contains(dim) || coords.len() % dim != 0 {
        return Err("coordonnees incoherentes".into());
    }
    let nodes = coords.len() / dim;
    if nodes == 0 || nodes > MAX_NODES {
        return Err(format!("{nodes} noeuds"));
    }
    if coords.iter().any(|c| !c.is_finite()) {
        return Err("coordonnee non finie".into());
    }
    let within = |members: &[usize], count: usize| members.iter().all(|&i| i < count);
    let groups = |groups: &[Group], count| groups.iter().all(|g| within(&g.members, count));
    if !groups(node_groups, nodes) {
        return Err("groupe de noeuds incoherent".into());
    }
    let mut counts = HashMap::new();
    for b in blocks {
        let count = b.conn.len() / b.kind.nodes();
        check_connectivity(b.kind, count).map_err(|e| e.message)?;
        let whole = count * b.kind.nodes() == b.conn.len();
        if !whole || !within(&b.conn, nodes) || !groups(&b.groups, count) {
            return Err(format!("connectivite {} incoherente", b.kind.name()));
        }
        if counts.insert(b.kind, count).is_some() {
            return Err(format!("deux blocs {}", b.kind.name()));
        }
    }
    for f in fields {
        let mut seen = HashSet::new();
        for p in &f.parts {
            let (kind, expected) = match p.support {
                Support::Nodes => (None, p.profile.as_ref().map_or(nodes, Vec::len)),
                Support::Cells(k) => (Some(k), counts.get(&k).copied().unwrap_or(0)),
                Support::CellNodes(k) => (Some(k), counts.get(&k).copied().unwrap_or(0) * k.nodes()),
            };
            let profile = p.profile.as_deref().unwrap_or_default();
            let distinct = profile.iter().collect::<HashSet<_>>().len() == profile.len();
            let sized = p.values.len() == f.components.len() && p.values.iter().all(|v| v.len() == expected);
            if expected == 0 || !sized || !distinct || !within(profile, nodes) {
                return Err(format!("champ {} incoherent", f.name));
            }
            if (kind.is_some() && p.profile.is_some()) || !seen.insert(kind) {
                return Err(format!("champ {} : support non pris en charge", f.name));
            }
        }
        if f.parts.is_empty() || (f.parts.len() > 1 && seen.contains(&None)) {
            return Err(format!("champ {} : support non pris en charge", f.name));
        }
        if f.components.iter().collect::<HashSet<_>>().len() < f.components.len() {
            return Err(format!("champ {} : deux composantes du meme nom", f.name));
        }
    }
    Ok(())
}

fn objects(it: &mut Interp, document: &Document) -> Result<Value> {
    let table = Interp::new_table();
    let Value::Table(entries) = &table else { unreachable!("new_table() makes a table") };
    let insert = |name: &str, value: Value| match entries.borrow_mut().insert(Key::Word(name.into()), value) {
        None => Ok(()),
        Some(_) => Err(Error::value(format!("LIRE MED : deux objets nommes '{name}' dans le fichier"))),
    };
    let color = it.options.color.clone();
    it.nodes.reserve(document.coords.len() / document.dim)?;
    let mut nodes = Vec::with_capacity(document.coords.len() / document.dim);
    for c in document.coords.chunks_exact(document.dim) {
        let mut xyz = [0.0; 3];
        xyz[..document.dim].copy_from_slice(c);
        nodes.push(it.nodes.add(xyz, it.options.density)?);
    }
    let mut zones: Vec<Rc<Zone>> = document
        .blocks
        .iter()
        .map(|b| {
            let conn = from_med(b.kind, &b.conn).into_iter().map(|i| nodes[i]).collect();
            Rc::new(Zone::new(b.kind, &color, conn))
        })
        .collect();
    // A Gibiane mesh holds a node only through an element.
    let mut used = vec![false; nodes.len()];
    document.blocks.iter().flat_map(|b| &b.conn).for_each(|&i| used[i] = true);
    let bare: Vec<NodeId> = nodes.iter().zip(used).filter_map(|(&n, used)| (!used).then_some(n)).collect();
    if !bare.is_empty() {
        let mut zone = Zone::new(ElemKind::Poi1, &color, bare);
        zone.loose = true;
        // After the blocks: fields find their support by the first zone of a kind.
        zones.push(Rc::new(zone));
    }
    let mesh = |zones: Vec<Zone>| Value::Mesh(Rc::new(Mesh { zones, sides: Vec::new() }));
    let whole = Mesh { zones: zones.iter().map(|z| (**z).clone()).collect(), sides: Vec::new() };
    insert(&document.mesh, Value::Mesh(Rc::new(whole.clone())))?;

    for g in &document.node_groups {
        let members = g.members.iter().map(|&i| nodes[i]).collect();
        insert(&g.name, Value::Mesh(Rc::new(gibiane_mesh::points_of(&whole, members, &color))))?;
    }
    // A group may hold elements of several kinds.
    let mut groups: Vec<(&str, Vec<Zone>)> = Vec::new();
    for (block, zone) in document.blocks.iter().zip(&zones) {
        let size = zone.kind.nodes();
        for g in &block.groups {
            let conn = g.members.iter().flat_map(|&e| &zone.conn[e * size..(e + 1) * size]).copied();
            let part = Zone::new(zone.kind, &color, conn.collect());
            match groups.iter_mut().find(|known| known.0 == g.name) {
                Some(known) => known.1.push(part),
                None => groups.push((&g.name, vec![part])),
            }
        }
    }
    for (name, zones) in groups {
        insert(name, mesh(zones))?;
    }

    for f in &document.fields {
        let value = match &f.parts[..] {
            [Part { support: Support::Nodes, profile, values }] => {
                let mut field = NodeField::new(Nature::Undetermined);
                for (name, column) in f.components.iter().zip(values) {
                    let held = match profile {
                        Some(p) => p.iter().map(|&i| nodes[i]).zip(column.iter().copied()).collect(),
                        None => nodes.iter().copied().zip(column.iter().copied()).collect(),
                    };
                    field.comps.push((name.clone(), held));
                }
                Value::NodeField(Rc::new(field))
            }
            parts => {
                let mut field = ElemField::default();
                for p in parts {
                    let (kind, points, per_elem) = match p.support {
                        Support::Cells(k) => (k, Points::Constant, 1),
                        Support::CellNodes(k) => (k, Points::Nodes, k.nodes()),
                        Support::Nodes => unreachable!("refused by check()"),
                    };
                    let support = zones.iter().find(|z| z.kind == kind).expect("checked by check()");
                    let mut zone = FieldZone::new(support.clone(), points, per_elem);
                    for (name, column) in f.components.iter().zip(&p.values) {
                        let values =
                            if points == Points::Nodes { from_med(kind, column) } else { column.clone() };
                        zone.comps.push((name.clone(), values));
                    }
                    field.zones.push(zone);
                }
                Value::ElemField(Rc::new(field))
            }
        };
        insert(&f.name, value)?;
    }
    Ok(table)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Corners at both ends of the edge that holds each mid-side node, from the
    /// tables "Connectivites de reference" of the MED 4.2 documentation.
    fn med_middles(kind: ElemKind) -> &'static [(usize, usize)] {
        match kind {
            ElemKind::Seg3 => &[(1, 2)],
            ElemKind::Tri6 => &[(1, 2), (2, 3), (3, 1)],
            ElemKind::Qua8 => &[(1, 2), (2, 3), (3, 4), (4, 1)],
            ElemKind::Te10 => &[(1, 2), (2, 3), (3, 1), (1, 4), (2, 4), (3, 4)],
            ElemKind::Cu20 => &[
                (1, 2),
                (2, 3),
                (3, 4),
                (4, 1),
                (5, 6),
                (6, 7),
                (7, 8),
                (8, 5),
                (1, 5),
                (2, 6),
                (3, 7),
                (4, 8),
            ],
            _ => &[],
        }
    }

    #[test]
    fn middles_stand_on_the_edges_of_the_med_tables() {
        for kind in [ElemKind::Seg3, ElemKind::Tri6, ElemKind::Qua8, ElemKind::Te10, ElemKind::Cu20] {
            let order = med_order(kind);
            let corners = kind.linear().nodes();
            assert_eq!(order.len(), corners + med_middles(kind).len(), "{kind:?}");
            for (&(a, b), &middle) in med_middles(kind).iter().zip(&order[corners..]) {
                let ends = [order[a - 1], order[b - 1]];
                let edge = kind.edges().iter().find(|e| e[1] == middle).expect("a middle");
                assert!(ends.contains(&edge[0]) && ends.contains(&edge[2]), "{kind:?} {middle}");
            }
        }
    }

    #[test]
    fn orders_are_undone_on_reading() {
        for name in ["POI1", "SEG3", "TRI6", "QUA8", "TET4", "PYR5", "PRI6", "CUB8", "TE10", "CU20"] {
            let kind = ElemKind::from_name(name).unwrap();
            let values: Vec<usize> = (0..2 * kind.nodes()).collect();
            assert_eq!(from_med(kind, &to_med(kind, &values)), values, "{name}");
        }
    }
}
