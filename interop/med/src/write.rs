//! Writes the layout of MED 3.0, with 32 bit integers.

use crate::{FLOAT64, KINDS, MESH_STEP, NAME, NO_PROFILE};
use gibiane_core::ElemKind;
use gibiane_interp::med::{Document, Field, Support};
use hdf5::plist::group_create::LinkCreationOrder;
use hdf5::types::{FixedAscii, TypeDescriptor};
use hdf5::{Error, File, Group, H5Type, Location, Result};

/// Longest text of an attribute: 255 component names.
const TEXT: usize = 255 * NAME;
const FIELD_STEP: &str = "0000000000000000000100000000000000000001";

pub fn write(path: &str, document: &Document) -> std::result::Result<(), String> {
    if std::fs::symlink_metadata(path).is_ok() {
        return Err("existe deja, rien n'est ecrit".into());
    }
    let file = File::create_excl(path).map_err(|e| e.to_string())?;
    let done = fill(&file, document).and_then(|()| file.flush()).and_then(|()| file.close());
    done.map_err(|e| {
        // Made by this call: a truncated file must not stay.
        let _ = std::fs::remove_file(path);
        e.to_string()
    })
}

fn put<T: H5Type>(at: &Location, name: &str, value: T) -> Result<()> {
    at.new_attr::<T>().create(name)?.write_scalar(&value)
}

fn put_all(at: &Location, values: &[(&str, i32)]) -> Result<()> {
    values.iter().try_for_each(|(name, v)| put(at, name, *v))
}

fn put_text(at: &Location, name: &str, text: &str) -> Result<()> {
    if text.len() > TEXT {
        return Err(Error::from(format!("texte {name} trop long")));
    }
    let value = FixedAscii::<TEXT>::from_ascii(text).map_err(|e| Error::from(e.to_string()))?;
    let stored = TypeDescriptor::FixedAscii(text.len() + 1);
    at.new_attr_builder().empty_as(&stored).create(name)?.write_scalar(&value)
}

/// Names in columns of 16 characters.
fn columns<'a>(names: impl IntoIterator<Item = &'a str>) -> String {
    names.into_iter().map(|n| format!("{n:<NAME$}")).collect()
}

/// Groups whose members MED readers list in creation order.
fn ordered(parent: &Group, name: &str) -> Result<Group> {
    parent
        .create_group_builder()
        .with_gcpl(|g| g.link_creation_order(LinkCreationOrder::Indexed))
        .create(name)
}

fn int(value: usize) -> Result<i32> {
    i32::try_from(value).map_err(|_| Error::from("plus de 2147483647 valeurs"))
}

fn numbers(indices: &[usize]) -> Result<Vec<i32>> {
    indices.iter().map(|&i| int(i + 1)).collect()
}

/// `width` values per entity, given entity by entity and stored one rank after
/// the other.
fn by_rank<T: Copy>(values: &[T], width: usize) -> Vec<T> {
    (0..width).flat_map(|k| values[k..].iter().step_by(width).copied()).collect()
}

fn data<T: H5Type>(at: &Group, name: &str, values: &[T], entities: usize) -> Result<()> {
    let set = at.new_dataset::<T>().shape(values.len()).create(name)?;
    set.write_raw(values)?;
    put_all(&set, &[("CGT", 1), ("NBR", int(entities)?)])
}

fn med_type(kind: ElemKind) -> (&'static str, i32) {
    let row = KINDS.iter().find(|k| k.0 == kind).expect("every kind has a row");
    (row.1, row.2)
}

fn fill(file: &File, document: &Document) -> Result<()> {
    put_all(&*file.create_group("INFOS_GENERALES")?, &[("MAJ", 3), ("MIN", 0), ("REL", 0)])?;
    let mesh = file.create_group("ENS_MAA")?.create_group(&document.mesh)?;
    let cells = document.blocks.iter().map(|b| b.kind.dim()).max().unwrap_or(0);
    let unset = [("NXI", -1), ("NXT", -1)];
    put_all(&mesh, &[("DIM", int(cells)?), ("ESP", int(document.dim)?), ("REP", 0), ("SRT", 0), ("TYP", 0)])?;
    put_all(&mesh, &unset)?;
    put_text(&mesh, "NOM", &columns(["X", "Y", "Z"].into_iter().take(document.dim)))?;
    put_text(&mesh, "UNI", &columns(vec![""; document.dim]))?;
    put_text(&mesh, "UNT", "")?;
    put_text(&mesh, "DES", "gibiane-rust")?;

    let step = mesh.create_group(MESH_STEP)?;
    put_all(&step, &[("CGT", 1), ("NDT", -1), ("NOR", -1), ("PVI", -1), ("PVT", -1)])?;
    put_all(&step, &unset)?;
    put(&step, "PDT", -1.0)?;

    let nodes = step.create_group("NOE")?;
    put_all(&nodes, &[("CGS", 1), ("CGT", 1)])?;
    put_text(&nodes, "PFL", NO_PROFILE)?;
    let count = document.coords.len() / document.dim;
    data(&nodes, "COO", &by_rank(&document.coords, document.dim), count)?;

    let kinds = step.create_group("MAI")?;
    put(&kinds, "CGT", 1)?;
    for block in &document.blocks {
        let (name, number) = med_type(block.kind);
        let at = kinds.create_group(name)?;
        put_all(&at, &[("CGS", 1), ("CGT", 1), ("GEO", number)])?;
        put_text(&at, "PFL", NO_PROFILE)?;
        let width = block.kind.nodes();
        data(&at, "NOD", &by_rank(&numbers(&block.conn)?, width), block.conn.len() / width)?;
    }

    let families = file.create_group("FAS")?.create_group(&document.mesh)?;
    put(&*ordered(&families, "FAMILLE_ZERO")?, "NUM", 0)?;

    if !document.fields.is_empty() {
        let fields = file.create_group("CHA")?;
        for (i, field) in document.fields.iter().enumerate() {
            fill_field(file, &fields, document, field, i + 1)?;
        }
    }
    Ok(())
}

fn fill_field(file: &File, fields: &Group, document: &Document, field: &Field, rank: usize) -> Result<()> {
    let at = ordered(fields, &field.name)?;
    put_text(&at, "MAI", &document.mesh)?;
    put_all(&at, &[("NCO", int(field.components.len())?), ("TYP", FLOAT64 as i32)])?;
    put_text(&at, "NOM", &columns(field.components.iter().map(String::as_str)))?;
    put_text(&at, "UNI", &columns(vec![""; field.components.len()]))?;
    put_text(&at, "UNT", "")?;
    let step = at.create_group(FIELD_STEP)?;
    put_all(&step, &[("NDT", 1), ("NOR", 1), ("RDT", -1), ("ROR", -1)])?;
    put(&step, "PDT", 0.0)?;
    for part in &field.parts {
        let cells = |kind| {
            let block = document.blocks.iter().find(|b| b.kind == kind).expect("a field lies on the mesh");
            block.conn.len() / kind.nodes()
        };
        let (name, entities, points) = match part.support {
            Support::Nodes => ("NOE".to_owned(), document.coords.len() / document.dim, 1),
            Support::Cells(kind) => (format!("MAI.{}", med_type(kind).0), cells(kind), 1),
            Support::CellNodes(kind) => (format!("NOE.{}", med_type(kind).0), cells(kind), kind.nodes()),
        };
        let profile = match &part.profile {
            None => NO_PROFILE.to_owned(),
            Some(held) => {
                let name = format!("PROFIL_{rank}");
                let at = file.create_group(&format!("PROFILS/{name}"))?;
                put(&at, "NBR", int(held.len())?)?;
                at.new_dataset::<i32>().shape(held.len()).create("PFL")?.write_raw(&numbers(held)?)?;
                name
            }
        };
        let support = step.create_group(&name)?;
        put_text(&support, "GAU", "")?;
        put_text(&support, "PFL", &profile)?;
        let at = support.create_group(&profile)?;
        put_text(&at, "GAU", "")?;
        // The number of entities of the mesh, whatever the profile holds.
        put_all(&at, &[("NBR", int(entities)?), ("NGA", int(points)?)])?;
        let values = part.values.concat();
        at.new_dataset::<f64>().shape(values.len()).create("CO")?.write_raw(&values)?;
    }
    Ok(())
}
