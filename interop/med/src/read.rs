//! Reads MED 3 and 4 files. Anything not listed here is refused.

use crate::{FLOAT64, GROUP_NAME, KINDS, NAME, NO_PROFILE};
use gibiane_core::ElemKind;
use gibiane_core::mesh::{MAX_CONNECTIVITY, MAX_NODES};
use gibiane_interp::med::{Block, Document, Field, Group as Named, Part, Support};
use hdf5::types::{FixedAscii, FloatSize, TypeDescriptor};
use hdf5::{Dataset, File, Group, H5Type, LinkType, Location};
use std::collections::HashMap;

type Result<T> = std::result::Result<T, String>;

/// Longest text attribute read.
const TEXT: usize = 1 << 14;

/// Family names of a mesh, by number.
type Families = HashMap<i64, Vec<String>>;

pub fn read(path: &str) -> Result<Document> {
    let file = File::open(path).map_err(|e| e.to_string())?;
    let root = members(&file)?;
    only(&root, &["INFOS_GENERALES", "ENS_MAA", "FAS", "CHA", "PROFILS", "GAUSS"], "/")?;
    let version = group(&file, "INFOS_GENERALES")?;
    datasets(&version, &[], "INFOS_GENERALES")?;
    // Localisations and profiles are checked even when no field names them.
    for (tree, known) in [("GAUSS", &["COO", "GAU", "VAL"][..]), ("PROFILS", &["PFL"][..])] {
        if file.link_exists(tree) {
            let tree_group = group(&file, tree)?;
            for name in members(&tree_group)? {
                datasets(&group(&tree_group, &name)?, known, tree)?;
            }
        }
    }
    let major = integer(&version, "MAJ")?;
    if !(3..=4).contains(&major) {
        return Err(format!("version MED {major}.{} (3 et 4 sont lues)", integer(&version, "MIN")?));
    }
    let meshes = group(&file, "ENS_MAA")?;
    let name = single(&meshes, "maillage")?;
    let mut document = Document { mesh: name.clone(), ..Document::default() };
    let families = if root.iter().any(|n| n == "FAS") { Some(group(&file, "FAS")?) } else { None };
    let families = match families {
        Some(all) => {
            let held = members(&all)?;
            only(&held, &[&name], "FAS")?;
            if held.is_empty() { None } else { Some(group(&all, &name)?) }
        }
        None => None,
    };
    read_mesh(&group(&meshes, &name)?, families.as_ref(), &mut document)?;
    if root.iter().any(|n| n == "CHA") {
        let fields = group(&file, "CHA")?;
        for name in members(&fields)? {
            let field = read_field(&file, &group(&fields, &name)?, &name, &mut document)
                .map_err(|e| format!("champ {name} : {e}"))?;
            document.fields.push(field);
        }
    }
    document.notes.sort();
    document.notes.dedup();
    Ok(document)
}

/// Member names in alphabetical order. Links that leave the tree are refused, not followed.
fn members(at: &Group) -> Result<Vec<String>> {
    let mut names = at.member_names().map_err(|e| e.to_string())?;
    for name in &names {
        let link = at.link_info(name).map_err(|e| e.to_string())?;
        if link.link_type != LinkType::Hard {
            return Err(format!("lien {name} non pris en charge"));
        }
    }
    names.sort();
    Ok(names)
}

fn only(names: &[String], known: &[&str], place: &str) -> Result<()> {
    match names.iter().find(|n| !known.contains(&n.as_str())) {
        Some(name) => Err(format!("contenu non pris en charge : {name} dans {place}")),
        None => Ok(()),
    }
}

/// The members of a group that holds nothing but datasets among `known`.
fn datasets(at: &Group, known: &[&str], place: &str) -> Result<Vec<String>> {
    let held = members(at)?;
    only(&held, known, place)?;
    match held.iter().find(|n| at.dataset(n).is_err()) {
        Some(name) => Err(format!("contenu non pris en charge : {name} dans {place}")),
        None => Ok(held),
    }
}

fn single(at: &Group, what: &str) -> Result<String> {
    match &members(at)?[..] {
        [name] => Ok(name.clone()),
        names => Err(format!("{what} : {} trouves, un seul est lu", names.len())),
    }
}

fn group(at: &Group, name: &str) -> Result<Group> {
    at.group(name).map_err(|_| format!("groupe {name} absent"))
}

fn integer(at: &Location, name: &str) -> Result<i64> {
    let missing = |_| format!("attribut {name} absent ou illisible");
    let attribute = at.attr(name).map_err(missing)?;
    attribute.read_scalar::<i64>().map_err(missing)
}

fn count(at: &Location, name: &str) -> Result<usize> {
    usize::try_from(integer(at, name)?).map_err(|_| format!("attribut {name} negatif"))
}

/// A text attribute without its padding; empty when the attribute is absent.
fn text(at: &Location, name: &str) -> Result<String> {
    if !at.attr_names().map_err(|e| e.to_string())?.iter().any(|n| n == name) {
        return Ok(String::new());
    }
    let unreadable = |_| format!("attribut {name} illisible");
    let attribute = at.attr(name).map_err(unreadable)?;
    match attribute.dtype().and_then(|t| t.to_descriptor()).map_err(unreadable)? {
        TypeDescriptor::FixedAscii(n) | TypeDescriptor::FixedUnicode(n) if n <= TEXT => {}
        _ => return Err(format!("attribut {name} : type de texte non pris en charge")),
    }
    let value = attribute.read_scalar::<FixedAscii<TEXT>>().map_err(unreadable)?;
    ascii(value.as_bytes()).ok_or_else(|| format!("attribut {name} : texte non ASCII"))
}

/// Text up to the first null.
fn ascii(bytes: &[u8]) -> Option<String> {
    let end = bytes.iter().position(|&b| b == 0).unwrap_or(bytes.len());
    let text = std::str::from_utf8(&bytes[..end]).ok()?;
    text.is_ascii().then(|| text.trim_end().to_owned())
}

/// Reads a dataset of exactly `size` values.
fn values<T: H5Type>(
    at: &Group,
    name: &str,
    size: usize,
    fits: fn(&TypeDescriptor) -> bool,
) -> Result<Vec<T>> {
    let set = dataset(at, name)?;
    let stored = set.dtype().and_then(|t| t.to_descriptor()).map_err(|e| e.to_string())?;
    if !fits(&stored) {
        return Err(format!("tableau {name} : type {stored} non pris en charge"));
    }
    if set.size() != size || size > 3 * MAX_CONNECTIVITY {
        return Err(format!("tableau {name} : {} valeurs, {size} attendues", set.size()));
    }
    set.read_raw::<T>().map_err(|e| format!("tableau {name} : {e}"))
}

fn integers(at: &Group, name: &str, size: usize) -> Result<Vec<i64>> {
    values(at, name, size, |t| matches!(t, TypeDescriptor::Integer(_)))
}

fn reals(at: &Group, name: &str, size: usize) -> Result<Vec<f64>> {
    values(at, name, size, |t| matches!(t, TypeDescriptor::Float(FloatSize::U8)))
}

/// Numbers from 1 as indices from 0.
fn indices(numbers: Vec<i64>) -> Result<Vec<usize>> {
    let index = |n: i64| {
        let zero_based = n.checked_sub(1).and_then(|n| usize::try_from(n).ok());
        zero_based.ok_or_else(|| format!("numero {n} invalide"))
    };
    numbers.into_iter().map(index).collect()
}

/// Entity by entity, from values stored one rank after the other.
fn by_entity<T: Copy>(values: &[T], entities: usize) -> Vec<T> {
    (0..entities).flat_map(|e| values[e..].iter().step_by(entities).copied()).collect()
}

fn kind_named(name: &str) -> Result<ElemKind> {
    let row = KINDS.iter().find(|k| k.1 == name);
    row.map(|k| k.0).ok_or_else(|| format!("type d'element MED {name} non pris en charge"))
}

fn read_mesh(mesh: &Group, families: Option<&Group>, document: &mut Document) -> Result<()> {
    if integer(mesh, "TYP")? != 0 {
        return Err("maillage structure non pris en charge".into());
    }
    if integer(mesh, "REP")? != 0 {
        return Err("repere non cartesien non pris en charge".into());
    }
    if !text(mesh, "UNI")?.is_empty() {
        document.notes.push("unites non conservees".into());
    }
    document.dim = count(mesh, "ESP")?;
    if !(1..=3).contains(&document.dim) {
        return Err(format!("espace de dimension {}", document.dim));
    }
    let step = group(mesh, &single(mesh, "pas de calcul du maillage")?)?;
    only(&members(&step)?, &["NOE", "MAI"], "le maillage")?;

    let (node_families, cell_families) = match families {
        None => Default::default(),
        Some(at) => {
            let held = members(at)?;
            only(&held, &["FAMILLE_ZERO", "NOEUD", "ELEME"], "FAS")?;
            if held.iter().any(|n| n == "FAMILLE_ZERO") {
                datasets(&group(at, "FAMILLE_ZERO")?, &[], "FAMILLE_ZERO")?;
            }
            (read_families(at, "NOEUD")?, read_families(at, "ELEME")?)
        }
    };

    let nodes = group(&step, "NOE")?;
    let held = datasets(&nodes, &["COO", "FAM", "NUM", "NOM"], "NOE")?;
    let total = count(&*dataset(&nodes, "COO")?, "NBR")?;
    if total == 0 || total > MAX_NODES {
        return Err(format!("{total} noeuds"));
    }
    document.coords = by_entity(&reals(&nodes, "COO", total * document.dim)?, total);
    document.node_groups = read_groups(&nodes, &held, total, &node_families)?;
    note_numbers(&held, document);

    if !members(&step)?.iter().any(|n| n == "MAI") {
        return Ok(());
    }
    let kinds = group(&step, "MAI")?;
    for name in members(&kinds)? {
        let kind = kind_named(&name)?;
        let at = group(&kinds, &name)?;
        let held = datasets(&at, &["NOD", "FAM", "NUM", "NOM"], &name)?;
        let total = count(&*dataset(&at, "NOD")?, "NBR")?;
        if total == 0 || total > MAX_CONNECTIVITY / kind.nodes() {
            return Err(format!("{total} elements {name}"));
        }
        let conn = indices(integers(&at, "NOD", total * kind.nodes())?)?;
        let groups = read_groups(&at, &held, total, &cell_families)?;
        note_numbers(&held, document);
        document.blocks.push(Block { kind, conn: by_entity(&conn, total), groups });
    }
    Ok(())
}

fn dataset(at: &Group, name: &str) -> Result<Dataset> {
    at.dataset(name).map_err(|_| format!("tableau {name} absent"))
}

fn note_numbers(held: &[String], document: &mut Document) {
    if held.iter().any(|n| n == "NUM" || n == "NOM") {
        document.notes.push("noms et numeros optionnels des noeuds et elements non conserves".into());
    }
}

fn read_families(at: &Group, side: &str) -> Result<Families> {
    let mut out = Families::new();
    if !members(at)?.iter().any(|n| n == side) {
        return Ok(out);
    }
    let side = group(at, side)?;
    for name in members(&side)? {
        let family = group(&side, &name)?;
        let held = members(&family)?;
        only(&held, &["GRO"], &name)?;
        let mut groups = Vec::new();
        if !held.is_empty() {
            let at = group(&family, "GRO")?;
            datasets(&at, &["NOM"], "GRO")?;
            let fits = |t: &TypeDescriptor| matches!(t, TypeDescriptor::FixedArray(of, GROUP_NAME) if matches!(**of, TypeDescriptor::Integer(_)));
            let texts = values::<[i8; GROUP_NAME]>(&at, "NOM", count(&at, "NBR")?, fits)?;
            for t in texts {
                let bytes = t.map(|c| c as u8);
                groups.push(ascii(&bytes).ok_or_else(|| format!("famille {name} : groupe non ASCII"))?);
            }
        }
        if out.insert(integer(&family, "NUM")?, groups).is_some() {
            return Err(format!("famille {name} : numero employe deux fois"));
        }
    }
    Ok(out)
}

/// The members of each group, through the family of each entity.
fn read_groups(at: &Group, held: &[String], total: usize, families: &Families) -> Result<Vec<Named>> {
    let mut out: Vec<Named> = Vec::new();
    if !held.iter().any(|n| n == "FAM") {
        return Ok(out);
    }
    for (i, number) in integers(at, "FAM", total)?.into_iter().enumerate() {
        if number == 0 {
            continue;
        }
        let names = families.get(&number).ok_or_else(|| format!("famille {number} absente"))?;
        for name in names {
            match out.iter_mut().find(|g| g.name == *name) {
                Some(g) => g.members.push(i),
                None => out.push(Named { name: name.clone(), members: vec![i] }),
            }
        }
    }
    Ok(out)
}

fn read_field(file: &File, at: &Group, name: &str, document: &mut Document) -> Result<Field> {
    if text(at, "MAI")? != document.mesh {
        return Err("porte par un autre maillage".into());
    }
    let ty = integer(at, "TYP")?;
    if ty != FLOAT64 {
        return Err(format!("type de valeurs MED {ty} non pris en charge"));
    }
    if !text(at, "UNI")?.is_empty() {
        document.notes.push("unites non conservees".into());
    }
    let components = components(&text(at, "NOM")?, count(at, "NCO")?)?;
    let step = group(at, &single(at, "pas de calcul")?)?;
    let time = step.attr("PDT").and_then(|a| a.read_scalar::<f64>()).map_err(|_| "attribut PDT absent")?;
    if time != 0.0 {
        document.notes.push(format!("champ {name} : instant {time:e} non conserve"));
    }
    let mut parts = Vec::new();
    for support in members(&step)? {
        parts.push(read_part(file, &group(&step, &support)?, &support, components.len(), document)?);
    }
    Ok(Field { name: name.to_owned(), components, parts })
}

fn components(names: &str, count: usize) -> Result<Vec<String>> {
    if count == 0 || names.len() > count.saturating_mul(NAME) {
        return Err(format!("{count} composante(s), noms incoherents"));
    }
    let out: Vec<String> =
        names.as_bytes().chunks(NAME).map(|c| String::from_utf8_lossy(c).trim().to_owned()).collect();
    match (count, out.first()) {
        // MED lets a component go without a name; this is the one of a scalar here.
        (1, None) => Ok(vec!["SCAL".into()]),
        _ if out.len() == count && out.iter().all(|n| !n.is_empty()) => Ok(out),
        _ => Err("composante sans nom".into()),
    }
}

fn read_part(file: &File, at: &Group, name: &str, width: usize, document: &Document) -> Result<Part> {
    let cells = |ty: &str| -> Result<(ElemKind, usize)> {
        let kind = kind_named(ty)?;
        let block = document.blocks.iter().find(|b| b.kind == kind);
        let block = block.ok_or_else(|| format!("aucun element {ty} dans le maillage"))?;
        Ok((kind, block.conn.len() / kind.nodes()))
    };
    let (support, entities, points) = match name.split_once('.') {
        None if name == "NOE" => (Support::Nodes, document.coords.len() / document.dim, 1),
        Some(("MAI", ty)) => cells(ty).map(|(k, n)| (Support::Cells(k), n, 1))?,
        Some(("NOE", ty)) => cells(ty).map(|(k, n)| (Support::CellNodes(k), n, k.nodes()))?,
        _ => return Err(format!("support {name} non pris en charge")),
    };
    let profile = single(at, "profil")?;
    let at = group(at, &profile)?;
    datasets(&at, &["CO"], &profile)?;
    if !text(&at, "GAU")?.is_empty() || (matches!(support, Support::Cells(_)) && count(&at, "NGA")? != 1) {
        return Err("valeurs aux points de Gauss non prises en charge".into());
    }
    if count(&at, "NGA")? != points || count(&at, "NBR")? != entities {
        return Err(format!("support {name} incoherent avec le maillage"));
    }
    let profile = if profile == NO_PROFILE {
        None
    } else if support == Support::Nodes {
        let held = group(&group(file, "PROFILS")?, &profile)?;
        Some(indices(integers(&held, "PFL", count(&held, "NBR")?)?)?)
    } else {
        return Err(format!("profil sur {name} non pris en charge"));
    };
    let each = profile.as_ref().map_or(entities, Vec::len) * points;
    if each == 0 {
        return Err(format!("support {name} vide"));
    }
    let all = reals(&at, "CO", each * width)?;
    Ok(Part { support, profile, values: all.chunks_exact(each).map(<[f64]>::to_vec).collect() })
}
