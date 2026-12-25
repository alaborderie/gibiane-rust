//! Legacy ASCII VTK unstructured grids.

use crate::args::Args;
use crate::eval::Interp;
use gibiane_core::{ElemField, ElemKind, Error, NodeField, NodeId, Result, Value};
use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::rc::Rc;

/// VTK cell type, and the Gibiane local node at each VTK position. Gibiane
/// alternates corners and mid-side nodes; VTK lists the corners first.
fn cell(kind: ElemKind) -> (u8, &'static [usize]) {
    match kind {
        ElemKind::Poi1 => (1, &[0]),
        ElemKind::Seg2 => (3, &[0, 1]),
        ElemKind::Seg3 => (21, &[0, 2, 1]),
        ElemKind::Tri3 => (5, &[0, 1, 2]),
        ElemKind::Tri6 => (22, &[0, 2, 4, 1, 3, 5]),
        ElemKind::Qua4 => (9, &[0, 1, 2, 3]),
        ElemKind::Qua8 => (23, &[0, 2, 4, 6, 1, 3, 5, 7]),
        ElemKind::Tet4 => (10, &[0, 1, 2, 3]),
        ElemKind::Pyr5 => (14, &[0, 1, 2, 3, 4]),
        // Same order as VTK's own parametric wedge. The legacy file-format
        // figure draws the mirror image, which current VTK reads inside out.
        ElemKind::Pri6 => (13, &[0, 1, 2, 3, 4, 5]),
        ElemKind::Cub8 => (12, &[0, 1, 2, 3, 4, 5, 6, 7]),
        ElemKind::Te10 => (24, &[0, 2, 4, 9, 1, 3, 5, 6, 7, 8]),
        // Corners, then the middles of the lower, upper and rising edges.
        ElemKind::Cu20 => (25, &[0, 2, 4, 6, 12, 14, 16, 18, 1, 3, 5, 7, 13, 15, 17, 19, 8, 9, 10, 11]),
        ElemKind::Pr15 => (26, &[0, 2, 4, 9, 11, 13, 1, 3, 5, 10, 12, 14, 6, 7, 8]),
        ElemKind::Py13 => (27, &[0, 2, 4, 6, 12, 1, 3, 5, 7, 8, 9, 10, 11]),
        ElemKind::Tri7 => (34, &[0, 2, 4, 1, 3, 5, 6]),
        ElemKind::Qua9 => (28, &[0, 2, 4, 6, 1, 3, 5, 7, 8]),
        // Like CU20, then the faces x-, x+, y-, y+, z-, z+ of the reference cube.
        ElemKind::Cu27 => (
            29,
            &[
                0, 2, 4, 6, 12, 14, 16, 18, 1, 3, 5, 7, 13, 15, 17, 19, 8, 9, 10, 11, 25, 23, 22, 24, 20, 21,
                26,
            ],
        ),
        // No VTK cell has these nodes: see `without_nodes`.
        ElemKind::Te15 | ElemKind::Py19 | ElemKind::Pr21 => cell(kind.without_centres()),
        // The outline goes round both sides.
        ElemKind::Rac2 => (9, &[0, 1, 3, 2]),
        ElemKind::Rac3 => (30, &[0, 2, 5, 3, 1, 4]),
        ElemKind::Lia3 => (13, &[0, 1, 2, 3, 4, 5]),
        ElemKind::Lia4 => (12, &[0, 1, 2, 3, 4, 5, 6, 7]),
        ElemKind::Lia6 => (31, &[0, 2, 4, 6, 8, 10, 1, 3, 5, 7, 9, 11]),
        ElemKind::Lia8 => (12, kind.corners()),
    }
}

/// Is a node of the element left out of its VTK cell?
fn without_nodes(kind: ElemKind) -> bool {
    cell(kind).1.len() < kind.nodes()
}

/// A data set name without blanks, nor the comma that ends a UCD label.
pub(super) fn label(text: &str) -> String {
    text.trim().replace(|c: char| c.is_whitespace() || c == ',', "_")
}

/// `name`, suffixed `_2`, `_3`... if it is taken. Readers key data sets by
/// name and would keep only one of two namesakes.
pub(crate) fn unique(used: &mut HashSet<String>, name: String) -> String {
    let mut out = name.clone();
    let mut n = 1;
    while !used.insert(out.clone()) {
        n += 1;
        out = format!("{name}_{n}");
    }
    out
}

/// Mesh and named fields written by `SORT VTK`, `AVS`, `GIBI` and `MED`.
pub(super) struct Export {
    pub mesh: Rc<gibiane_core::Mesh>,
    pub nodal: Vec<(String, Rc<NodeField>)>,
    pub cells: Vec<(String, Rc<ElemField>)>,
    /// Words that have no effect on what is written.
    pub ignored: Vec<String>,
}

/// Like [`export`], with names that hold no blank.
pub(super) fn collect(args: &mut Args) -> Result<Export> {
    let mut out = export(args)?;
    let named = |name: &str, default: &str, i: usize| match label(name) {
        n if n.is_empty() => format!("{default}{}", i + 1),
        n => n,
    };
    out.nodal.iter_mut().enumerate().for_each(|(i, f)| f.0 = named(&f.0, "CHPOINT", i));
    out.cells.iter_mut().enumerate().for_each(|(i, f)| f.0 = named(&f.0, "MCHAML", i));
    Ok(out)
}

/// `mesh ['MESH'] field 'name' ... ['TEMPS' n] ['FORMAT']`
pub(super) fn export(args: &mut Args) -> Result<Export> {
    let mesh = args.need_mesh()?;
    let mut nodal: Vec<(String, Rc<NodeField>)> = Vec::new();
    let mut cells: Vec<(String, Rc<ElemField>)> = Vec::new();
    let mut ignored = Vec::new();
    let mut items = args.take_all().into_iter().peekable();
    while let Some(item) = items.next() {
        let name = |items: &mut std::iter::Peekable<std::vec::IntoIter<crate::args::Item>>, default: &str| {
            items
                .next_if(|i| i.as_word().is_some_and(|w| !["TEMPS", "FORMAT"].contains(&w.trim_end())))
                .and_then(|i| i.as_word().map(|w| w.trim().to_owned()))
                .unwrap_or_else(|| default.to_owned())
        };
        match &item.value {
            Value::NodeField(f) => {
                let default = format!("CHPOINT{}", nodal.len() + 1);
                nodal.push((name(&mut items, &default), f.clone()));
            }
            Value::ElemField(f) => {
                let default = format!("MCHAML{}", cells.len() + 1);
                cells.push((name(&mut items, &default), f.clone()));
            }
            Value::Word(w) => {
                if w.trim_end() == "TEMPS" {
                    items.next();
                }
                ignored.push(w.trim_end().to_owned());
            }
            _ => return Err(Error::operand(format!("SORT refuse {}", item.describe()))),
        }
    }
    Ok(Export { mesh, nodal, cells, ignored })
}

/// Mean over the points of each element of one component, in the order of the
/// elements of `mesh`; zero where the field is not defined.
pub(super) fn element_means(mesh: &gibiane_core::Mesh, field: &ElemField, component: &str) -> Vec<f64> {
    element_values(mesh, field, component).into_iter().map(|v| v.unwrap_or(0.0)).collect()
}

/// Like [`element_means`], telling where the field is not defined.
pub(crate) fn element_values(
    mesh: &gibiane_core::Mesh,
    field: &ElemField,
    component: &str,
) -> Vec<Option<f64>> {
    let mut values: HashMap<(ElemKind, &[NodeId]), f64> = HashMap::new();
    for zone in &field.zones {
        let Some(data) = zone.comp(component) else { continue };
        for (e, v) in zone.support.elements().zip(data.chunks_exact(zone.per_elem)) {
            values.insert((zone.support.kind, e), v.iter().sum::<f64>() / v.len() as f64);
        }
    }
    let elements = mesh.zones.iter().flat_map(|z| z.elements().map(move |e| (z.kind, e)));
    elements.map(|key| values.get(&key).copied()).collect()
}

/// `SORT VTK`
pub fn grid(it: &mut Interp, args: &mut Args) -> Result<String> {
    let Export { mesh, nodal, cells, .. } = collect(args)?;
    if let Some(zone) = mesh.zones.iter().find(|z| without_nodes(z.kind)) {
        it.warn(format!(
            "SORT VTK : pas de cellule a tous les noeuds de {}, les autres noeuds ne sont pas relies",
            zone.kind.name()
        ));
    }
    let points = mesh.nodes();
    let index: HashMap<NodeId, usize> = points.iter().enumerate().map(|(i, &n)| (n, i)).collect();
    let mut out = String::from("# vtk DataFile Version 3.0\ngibiane\nASCII\nDATASET UNSTRUCTURED_GRID\n");
    let _ = writeln!(out, "POINTS {} double", points.len());
    for &n in &points {
        let [x, y, z] = it.nodes.xyz(n);
        let _ = writeln!(out, "{x:e} {y:e} {z:e}");
    }
    let count = mesh.element_count();
    let entries: usize = mesh.zones.iter().map(|z| z.len() * (z.kind.nodes() + 1)).sum();
    let _ = writeln!(out, "CELLS {count} {entries}");
    for zone in &mesh.zones {
        for e in zone.elements() {
            let ids: Vec<String> = cell(zone.kind).1.iter().map(|&i| index[&e[i]].to_string()).collect();
            let _ = writeln!(out, "{} {}", ids.len(), ids.join(" "));
        }
    }
    let _ = writeln!(out, "CELL_TYPES {count}");
    for zone in &mesh.zones {
        for _ in 0..zone.len() {
            let _ = writeln!(out, "{}", cell(zone.kind).0);
        }
    }
    if !nodal.is_empty() {
        let _ = writeln!(out, "POINT_DATA {}", points.len());
        let mut used = HashSet::new();
        for (name, field) in &nodal {
            point_data(&mut out, &mut used, name, field, &points);
        }
    }
    if !cells.is_empty() {
        let _ = writeln!(out, "CELL_DATA {count}");
        let mut used = HashSet::new();
        for (name, field) in &cells {
            for component in field.component_names() {
                let full = unique(&mut used, format!("{name}_{}", label(&component)));
                let _ = writeln!(out, "SCALARS {full} double 1\nLOOKUP_TABLE default");
                for value in element_means(&mesh, field, &component) {
                    let _ = writeln!(out, "{value:e}");
                }
            }
        }
    }
    Ok(out)
}

/// Displacement-like components become one vector, the others scalars.
fn point_data(
    out: &mut String,
    used: &mut HashSet<String>,
    name: &str,
    field: &NodeField,
    points: &[NodeId],
) {
    let value = |comp: &str, n: NodeId| field.comp(comp).and_then(|v| v.get(&n)).copied().unwrap_or(0.0);
    // Axisymmetric vectors have two components, along r and z.
    let vector = [["UX", "UY", "UZ"], ["FX", "FY", "FZ"], ["UR", "UZ", ""], ["FR", "FZ", ""]]
        .into_iter()
        .find(|v| field.comp(v[0]).is_some() && field.comp(v[1]).is_some());
    if let Some(v) = vector {
        let _ = writeln!(out, "VECTORS {} double", unique(used, name.to_owned()));
        for &n in points {
            let _ = writeln!(out, "{:e} {:e} {:e}", value(v[0], n), value(v[1], n), value(v[2], n));
        }
    }
    for (component, _) in &field.comps {
        if vector.is_some_and(|v| v.contains(&component.as_str())) {
            continue;
        }
        let full = unique(used, format!("{name}_{}", label(component)));
        let _ = writeln!(out, "SCALARS {full} double 1\nLOOKUP_TABLE default");
        for &n in points {
            let _ = writeln!(out, "{:e}", value(component, n));
        }
    }
}
