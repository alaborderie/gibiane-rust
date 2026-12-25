use crate::args::{Args, Item, number, short};
use crate::eval::Interp;
use gibiane_core::mesh::{add, cross, dot, norm as mesh_norm, scale, sub};
use gibiane_core::{
    ElemField, ElemKind, Error, FieldZone, Mesh, Model, ModelZone, Nature, NodeField, NodeId, Physics,
    Points, Result, Space, Value, Zone,
};
use gibiane_fem::Location;
use std::cmp::Ordering;
use std::collections::{BTreeMap, HashSet};
use std::rc::Rc;

type Out = Result<Vec<Value>>;

pub fn manual(it: &mut Interp, args: &mut Args) -> Out {
    if args.keyword(&["CHPO"]).is_some() {
        return manual_field(args);
    }
    if let Some(other) = args.keyword(&["RIGI", "MCHA", "CHML", "MODE", "SOLU"]) {
        return Err(Error::unsupported(format!("MANU {other}")));
    }
    let name = short(&args.need_word()?);
    let kind = ElemKind::from_name(&name)
        .ok_or_else(|| Error::unsupported(format!("MANU {name}{}", super::text::hint(&name))))?;
    let mut nodes: Vec<NodeId> = Vec::new();
    while let Some(m) = args.geometry() {
        nodes.extend(m.zones.iter().flat_map(|z| z.conn.iter()));
    }
    if nodes.is_empty() || (kind != ElemKind::Poi1 && nodes.len() != kind.nodes()) {
        return Err(Error::operand(format!(
            "un element {name} a {} noeud(s), pas {}",
            kind.nodes(),
            nodes.len()
        )));
    }
    let color = args.word().map_or(it.options.color.clone(), |w| short(&w));
    Ok(vec![Value::Mesh(Rc::new(Mesh::single(Zone::new(kind, &color, nodes))))])
}

fn manual_field(args: &mut Args) -> Out {
    let title = args.after("TITR")?;
    let nature = match args.after("NATU")? {
        None => Nature::Undetermined,
        Some(item) => item
            .as_word()
            .and_then(Nature::from_keyword)
            .ok_or_else(|| Error::value(format!("nature inconnue : {}", item.describe())))?,
    };
    let nodes = args.need_geometry()?.nodes();
    let mut out = NodeField::new(nature);
    out.title = title.as_ref().and_then(Item::as_word).unwrap_or_default().to_owned();
    if let Some(names) = args.words() {
        let values = args.need_reals()?;
        if names.len() != values.len() {
            return Err(Error::value("LISTMOTS et LISTREEL de longueurs differentes"));
        }
        for (name, &v) in names.iter().zip(values.iter()) {
            *out.comp_mut(name) = nodes.iter().map(|&n| (n, v)).collect();
        }
        return Ok(vec![Value::NodeField(Rc::new(out))]);
    }
    // The optional component count comes before the first name.
    let count = match args.items.first().map(|i| &i.value) {
        Some(Value::Int(_)) => args.int(),
        _ => None,
    };
    while let Some(name) = args.pop() {
        let name = name.as_word().map(|w| w.trim_end().to_owned()).ok_or_else(|| {
            Error::operand(format!("on attend un nom de composante, pas {}", name.describe()))
        })?;
        let value = args.pop().ok_or_else(|| Error::operand(format!("composante {name} sans valeur")))?;
        let values: BTreeMap<NodeId, f64> = match (&value.value, number(&value)) {
            (_, Some(v)) => nodes.iter().map(|&n| (n, v)).collect(),
            (Value::Reals(list), _) if list.len() == nodes.len() => {
                nodes.iter().copied().zip(list.iter().copied()).collect()
            }
            (Value::Reals(list), _) => {
                return Err(Error::value(format!("{} valeur(s) pour {} noeud(s)", list.len(), nodes.len())));
            }
            _ => return Err(Error::operand(format!("valeur refusee : {}", value.describe()))),
        };
        *out.comp_mut(&name) = values;
    }
    if out.comps.is_empty() {
        return Err(Error::operand("MANU CHPO sans composante"));
    }
    match count {
        Some(n) if n != out.comps.len() as i64 => {
            Err(Error::value(format!("{n} composante(s) annoncee(s), {} donnee(s)", out.comps.len())))
        }
        _ => Ok(vec![Value::NodeField(Rc::new(out))]),
    }
}

/// `EXCO`: keeps some components, optionally renamed.
pub fn component(_: &mut Interp, args: &mut Args) -> Out {
    let optional = args.keyword(&["NOID"]).is_some();
    let nature = match args.after("NATU")? {
        None => None,
        Some(item) => Some(
            item.as_word()
                .and_then(Nature::from_keyword)
                .ok_or_else(|| Error::value(format!("nature inconnue : {}", item.describe())))?,
        ),
    };
    let node_field = args.node_field();
    let elem_field = if node_field.is_none() { Some(args.need_elem_field()?) } else { None };
    let (names, renamed) = match args.words() {
        Some(list) => {
            let new = args.words().map_or_else(|| list.to_vec(), |n| n.to_vec());
            (list.to_vec(), new)
        }
        None => {
            let name = args.need_word()?;
            // A single component of a CHPOINT becomes the anonymous SCAL.
            let default = if node_field.is_some() { "SCAL".to_owned() } else { name.clone() };
            (vec![name], vec![args.word().unwrap_or(default)])
        }
    };
    if names.len() != renamed.len() {
        return Err(Error::value("les deux LISTMOTS n'ont pas la meme longueur"));
    }
    let mut given = HashSet::new();
    if let Some(twice) = renamed.iter().find(|name| !given.insert(*name)) {
        return Err(Error::value(format!("deux composantes s'appelleraient {twice}")));
    }
    let missing = |name: &str| Error::value(format!("composante {name} absente du champ"));
    if let Some(f) = node_field {
        let mut out = NodeField::new(nature.unwrap_or(f.nature));
        for (name, new) in names.iter().zip(&renamed) {
            match f.comp(name) {
                Some(values) => out.comps.push((new.clone(), values.clone())),
                None if optional => {}
                None => return Err(missing(name)),
            }
        }
        return Ok(vec![Value::NodeField(Rc::new(out))]);
    }
    let f = elem_field.ok_or_else(|| args.missing("CHPOINT ou MCHAML"))?;
    let mut out = f.computed();
    for name in &names {
        if !optional && !f.zones.iter().any(|z| z.comp(name).is_some()) {
            return Err(missing(name));
        }
    }
    for zone in &mut out.zones {
        let kept = names.iter().zip(&renamed);
        zone.comps =
            kept.filter_map(|(name, new)| zone.comp(name).map(|v| (new.clone(), v.to_vec()))).collect();
        zone.curves.clear();
    }
    out.zones.retain(|z| !z.comps.is_empty());
    Ok(vec![Value::ElemField(Rc::new(out))])
}

/// `NOMC`: renames components.
pub fn rename(_: &mut Interp, args: &mut Args) -> Out {
    let nature = match args.after("NATU")? {
        None => None,
        Some(item) => Some(
            item.as_word()
                .and_then(Nature::from_keyword)
                .ok_or_else(|| Error::value(format!("nature inconnue : {}", item.describe())))?,
        ),
    };
    let lists = args.words().zip(args.words());
    let rename = |names: &mut dyn Iterator<Item = &mut String>, single: Option<String>| -> Result<()> {
        let mut names: Vec<&mut String> = names.collect();
        match (&lists, single) {
            (Some((old, new)), _) if old.len() == new.len() => {
                let mut given = HashSet::new();
                for name in names {
                    if let Some(i) = old.iter().position(|o| o == name) {
                        name.clone_from(&new[i]);
                    }
                    if !given.insert(name.clone()) {
                        return Err(Error::value(format!("deux composantes s'appelleraient {name}")));
                    }
                }
                Ok(())
            }
            (None, Some(new)) if names.len() == 1 => {
                *names[0] = new;
                Ok(())
            }
            (None, Some(_)) => Err(Error::operand("un seul nom donne pour un champ a plusieurs composantes")),
            _ => Err(Error::operand("il faut un MOT, ou deux LISTMOTS de meme longueur")),
        }
    };
    let single = if lists.is_none() { args.word() } else { None };
    if let Some(f) = args.node_field() {
        let mut out = (*f).clone();
        out.nature = nature.unwrap_or(f.nature);
        rename(&mut out.comps.iter_mut().map(|c| &mut c.0), single)?;
        return Ok(vec![Value::NodeField(Rc::new(out))]);
    }
    let mut out = args.need_elem_field()?.computed();
    for zone in &mut out.zones {
        rename(&mut zone.comps.iter_mut().map(|c| &mut c.0), single.clone())?;
    }
    Ok(vec![Value::ElemField(Rc::new(out))])
}

/// `REDU`: restriction to a mesh or a model, or of a CHPOINT to components.
pub fn restrict(_: &mut Interp, args: &mut Args) -> Out {
    if let Some(f) = args.node_field() {
        if let Some(names) = args.words() {
            let mut out = (*f).clone();
            let names = selected(&f, Some(&names))?;
            out.comps.retain(|c| names.contains(&c.0));
            return Ok(vec![Value::NodeField(Rc::new(out))]);
        }
        let nodes: HashSet<NodeId> = args.need_geometry()?.nodes().into_iter().collect();
        let mut out = (*f).clone();
        for (_, values) in &mut out.comps {
            values.retain(|n, _| nodes.contains(n));
        }
        out.comps.retain(|c| !c.1.is_empty());
        return Ok(vec![Value::NodeField(Rc::new(out))]);
    }
    if let Some(f) = args.elem_field() {
        let supports: Vec<Rc<Zone>> = match args.model() {
            Some(m) => m.zones.iter().map(|z| z.support.clone()).collect(),
            None => args.need_mesh()?.zones.iter().cloned().map(Rc::new).collect(),
        };
        let mut out = (*f).clone();
        out.zones = supports
            .iter()
            .flat_map(|support| f.zones.iter().filter_map(move |z| restrict_zone(z, support)))
            .collect();
        if out.zones.is_empty() {
            return Err(Error::value("REDU : supports disjoints"));
        }
        return Ok(vec![Value::ElemField(Rc::new(out))]);
    }
    let model = args.need_model()?;
    let mesh = args.need_mesh()?;
    let mut out = (*model).clone();
    out.zones.clear();
    for zone in &model.zones {
        let known: HashSet<&[NodeId]> = zone.support.elements().collect();
        for part in mesh.zones.iter().filter(|p| p.kind == zone.support.kind) {
            let conn: Vec<NodeId> =
                part.elements().filter(|e| known.contains(e)).flatten().copied().collect();
            if !conn.is_empty() {
                let mut z = zone.clone();
                z.support = Rc::new(Zone { conn, ..part.clone() });
                out.zones.push(z);
            }
        }
    }
    if out.zones.is_empty() {
        return Err(Error::value("REDU : supports disjoints"));
    }
    Ok(vec![Value::Model(Rc::new(out))])
}

/// Values of `zone` on the elements it shares with `support`, or `None` when they
/// have none in common.
fn restrict_zone(zone: &FieldZone, support: &Rc<Zone>) -> Option<FieldZone> {
    if zone.support.kind != support.kind {
        return None;
    }
    let at: std::collections::HashMap<&[NodeId], usize> =
        zone.support.elements().enumerate().map(|(i, e)| (e, i)).collect();
    let (picked, shared): (Vec<usize>, Vec<&[NodeId]>) =
        support.elements().filter_map(|e| at.get(e).map(|&i| (i, e))).unzip();
    if picked.is_empty() {
        return None;
    }
    let part = if picked.len() == support.len() {
        support.clone()
    } else {
        Rc::new(Zone { conn: shared.concat(), ..(**support).clone() })
    };
    Some(on_elements(zone, part, picked.into_iter()))
}

/// The values of the `picked` elements of `zone`, carried by `support`.
fn on_elements(
    zone: &FieldZone,
    support: Rc<Zone>,
    picked: impl Iterator<Item = usize> + Clone,
) -> FieldZone {
    let mut out = FieldZone::new(support, zone.points, zone.per_elem);
    out.curves.clone_from(&zone.curves);
    out.comps = zone
        .comps
        .iter()
        .map(|(name, values)| {
            let n = zone.per_elem;
            let part = picked.clone().flat_map(|e| values[e * n..(e + 1) * n].iter().copied());
            (name.clone(), part.collect())
        })
        .collect();
    out
}

/// Components of a vector operand: named by a LISTMOTS, or all of them.
fn selected(f: &NodeField, names: Option<&[String]>) -> Result<Vec<String>> {
    let Some(names) = names else {
        return Ok(f.comps.iter().map(|c| c.0.clone()).collect());
    };
    match names.iter().find(|n| f.comp(n).is_none()) {
        Some(n) => Err(Error::value(format!("composante {n} absente du champ"))),
        None => Ok(names.to_vec()),
    }
}

fn value_at(f: &NodeField, name: &str, node: NodeId) -> Result<f64> {
    let found = f.comp(name).and_then(|v| v.get(&node));
    found.copied().ok_or_else(|| Error::value(format!("composante {name} absente au noeud {}", node + 1)))
}

fn scalar_field(values: BTreeMap<NodeId, f64>) -> Value {
    Value::NodeField(Rc::new(NodeField::scalar("SCAL", values, Nature::Diffuse)))
}

/// `NORM`: Euclidean norm of a point or list, or the norm at each node of a
/// field.
pub fn norm(it: &mut Interp, args: &mut Args) -> Out {
    if let Some(p) = args.point() {
        return Ok(vec![Value::real(mesh_norm(it.nodes.xyz(p)))]);
    }
    if let Some(list) = args.reals() {
        return Ok(vec![Value::real(list.iter().fold(0.0, |n, &x| n.hypot(x)))]);
    }
    let f = args.need_node_field()?;
    let names = selected(&f, args.words().as_ref().map(|w| w.as_slice()))?;
    let mut values: BTreeMap<NodeId, f64> = BTreeMap::new();
    for name in &names {
        for (&n, &v) in f.comp(name).into_iter().flatten() {
            let sum = values.entry(n).or_insert(0.0);
            *sum = sum.hypot(v);
        }
    }
    Ok(vec![scalar_field(values)])
}

/// `PSCA`: dot product of two points, two lists, or two fields node by node.
pub fn scalar_product(it: &mut Interp, args: &mut Args) -> Out {
    if let Some(a) = args.point() {
        let b = args.need_point()?;
        return Ok(vec![Value::real(dot(it.nodes.xyz(a), it.nodes.xyz(b)))]);
    }
    if let Some(a) = args.reals() {
        let b = args.need_reals()?;
        if a.len() != b.len() {
            return Err(Error::value("PSCA : listes de longueurs differentes"));
        }
        return Ok(vec![Value::real(a.iter().zip(b.iter()).map(|(a, b)| a * b).sum())]);
    }
    let (a, b) = (args.need_node_field()?, args.need_node_field()?);
    let (left, right) = (args.words(), args.words());
    let left = selected(&a, left.as_ref().map(|w| w.as_slice()))?;
    let right = match right {
        Some(list) => selected(&b, Some(&list))?,
        None => left.clone(),
    };
    if left.len() != right.len() {
        return Err(Error::value("PSCA : les deux champs n'ont pas le meme nombre de composantes"));
    }
    let values = a
        .nodes()
        .into_iter()
        .map(|n| {
            let mut sum = 0.0;
            for (p, q) in left.iter().zip(&right) {
                sum += value_at(&a, p, n)? * value_at(&b, q, n)?;
            }
            Ok((n, sum))
        })
        .collect::<Result<_>>()?;
    Ok(vec![scalar_field(values)])
}

/// `PVEC`: cross product of two points or two fields. In 2D only the Z term
/// exists, given as a number or a `SCAL` field.
pub fn vector_product(it: &mut Interp, args: &mut Args) -> Out {
    let spatial = it.options.dim == 3;
    if let Some(a) = args.point() {
        let b = args.need_point()?;
        let c = cross(it.nodes.xyz(a), it.nodes.xyz(b));
        return Ok(vec![if spatial { it.new_point(&c)? } else { Value::real(c[2]) }]);
    }
    let dim = if spatial { 3 } else { 2 };
    if let Some(a) = args.elem_field() {
        let b = args.need_elem_field()?;
        let (left, right) = (args.words(), args.words());
        return Ok(vec![Value::ElemField(Rc::new(element_product(&a, &b, dim, left, right)?))]);
    }
    let (a, b) = (args.need_node_field()?, args.need_node_field()?);
    let (left, right) = (args.words(), args.words());
    let pick = |f: &NodeField, names: Option<Rc<Vec<String>>>| -> Result<Vec<String>> {
        let default: Vec<String> = ["UX", "UY", "UZ"][..dim].iter().map(|s| (*s).to_owned()).collect();
        let names = names.map_or(default, |n| n.to_vec());
        if names.len() != dim {
            return Err(Error::value(format!("PVEC attend {dim} composantes")));
        }
        selected(f, Some(&names))
    };
    let right = right.or_else(|| left.clone());
    let (p, q) = (pick(&a, left)?, pick(&b, right)?);
    // One support may contain the other, whichever comes first.
    let nodes = [a.nodes(), b.nodes()].into_iter().min_by_key(Vec::len).unwrap_or_default();
    let mut out = [BTreeMap::new(), BTreeMap::new(), BTreeMap::new()];
    for n in nodes {
        let read = |f: &NodeField, names: &[String]| -> Result<[f64; 3]> {
            let mut v = [0.0; 3];
            for (k, name) in names.iter().enumerate() {
                v[k] = value_at(f, name, n)?;
            }
            Ok(v)
        };
        let c = cross(read(&a, &p)?, read(&b, &q)?);
        for (values, v) in out.iter_mut().zip(c) {
            values.insert(n, v);
        }
    }
    if !spatial {
        let [_, _, z] = out;
        return Ok(vec![scalar_field(z)]);
    }
    let mut field = NodeField::new(Nature::Diffuse);
    field.comps = p.into_iter().zip(out).collect();
    Ok(vec![Value::NodeField(Rc::new(field))])
}

/// Cross product of two fields by element, known at the same points of the same
/// elements.
fn element_product(
    a: &ElemField,
    b: &ElemField,
    dim: usize,
    left: Option<Rc<Vec<String>>>,
    right: Option<Rc<Vec<String>>>,
) -> Result<ElemField> {
    let default: Vec<String> = ["UX", "UY", "UZ"][..dim].iter().map(|s| (*s).to_owned()).collect();
    let right = right.or_else(|| left.clone()).map_or_else(|| default.clone(), |n| n.to_vec());
    let left = left.map_or(default, |n| n.to_vec());
    if left.len() != dim || right.len() != dim {
        return Err(Error::value(format!("PVEC attend {dim} composantes")));
    }
    if a.zones.len() != b.zones.len() {
        return Err(Error::value("PVEC : les deux MCHAML n'ont pas les memes supports"));
    }
    let mut out = a.computed();
    out.subtype.clear();
    for zone in &mut out.zones {
        let same = |z: &&FieldZone| {
            z.points == zone.points && z.per_elem == zone.per_elem && z.support.same_support(&zone.support)
        };
        let other = b
            .zones
            .iter()
            .find(same)
            .ok_or_else(|| Error::value("PVEC : les deux MCHAML n'ont pas les memes supports"))?;
        let read = |z: &FieldZone, names: &[String]| -> Result<Vec<Vec<f64>>> {
            let comp = |n: &String| {
                let found = z.comp(n).map(<[f64]>::to_vec);
                found.ok_or_else(|| Error::value(format!("composante {n} absente du champ")))
            };
            names.iter().map(comp).collect()
        };
        let (p, q) = (read(zone, &left)?, read(other, &right)?);
        let at = |v: &[Vec<f64>], i: usize| [0, 1, 2].map(|k| v.get(k).map_or(0.0, |v| v[i]));
        let product: Vec<[f64; 3]> = (0..p[0].len()).map(|i| cross(at(&p, i), at(&q, i))).collect();
        let column = |k: usize| product.iter().map(|v| v[k]).collect::<Vec<f64>>();
        zone.curves.clear();
        zone.comps = if dim == 3 {
            left.iter().enumerate().map(|(k, name)| (name.clone(), column(k))).collect()
        } else {
            vec![("SCAL".to_owned(), column(2))]
        };
    }
    Ok(out)
}

/// Integral of each shape function over one element, from the consistent load of
/// a unit source.
fn shape_integrals(it: &Interp, kind: ElemKind, element: &[NodeId]) -> Result<Vec<f64>> {
    if kind == ElemKind::Poi1 {
        return Ok(vec![1.0]);
    }
    let zone = Rc::new(Zone::new(kind, "DEFA", element.to_vec()));
    let space = match kind.dim() {
        1 => Space::Line,
        2 => Space::PlaneStrain,
        _ => Space::Solid,
    };
    // A surface or line in a larger space is not checked for folding.
    let space = if it.options.dim > kind.dim() { Space::Solid } else { space };
    let model = Model { zones: vec![ModelZone::new(zone.clone(), Physics::Conduction, space)] };
    let mesh = Mesh::single((*zone).clone());
    let load = gibiane_fem::source(&it.nodes, &model, None, 1.0, &mesh)?;
    let values = load.comp("Q");
    Ok(element.iter().map(|n| values.and_then(|v| v.get(n)).copied().unwrap_or(0.0)).collect())
}

/// Integral of every component over every element of a field.
fn element_integrals(it: &Interp, field: &ElemField) -> Result<ElemField> {
    let mut out = field.clone();
    for (zone, target) in field.zones.iter().zip(&mut out.zones) {
        let (kind, per) = (zone.support.kind, zone.per_elem);
        let mut sums: Vec<Vec<f64>> = zone.comps.iter().map(|_| Vec::new()).collect();
        for (e, element) in zone.support.elements().enumerate() {
            if zone.points == Points::Gauss && matches!(kind, ElemKind::Te10 | ElemKind::Cu20) {
                let weights = gibiane_fem::volume_weights(&it.nodes, kind, element)?;
                for ((_, values), sum) in zone.comps.iter().zip(&mut sums) {
                    let values = &values[e * per..(e + 1) * per];
                    sum.push(values.iter().zip(&weights).map(|(v, w)| v * w).sum());
                }
                continue;
            }
            let weights = shape_integrals(it, kind, element)?;
            // Integration point values are carried to the nodes first.
            let nodal = if zone.points == Points::Gauss && per == kind.nodes() && per > 1 {
                let mut one =
                    FieldZone::new(Rc::new(Zone::new(kind, "DEFA", element.to_vec())), Points::Gauss, per);
                one.comps =
                    zone.comps.iter().map(|(n, v)| (n.clone(), v[e * per..(e + 1) * per].to_vec())).collect();
                Some(gibiane_fem::to_nodes(&ElemField { zones: vec![one], subtype: String::new() })?)
            } else {
                None
            };
            for ((name, values), sum) in zone.comps.iter().zip(&mut sums) {
                let values = &values[e * per..(e + 1) * per];
                sum.push(match &nodal {
                    Some(f) => element
                        .iter()
                        .zip(&weights)
                        .map(|(n, w)| w * f.comp(name).and_then(|v| v.get(n)).copied().unwrap_or(0.0))
                        .sum(),
                    None if zone.points == Points::Nodes && per == kind.nodes() => {
                        values.iter().zip(&weights).map(|(v, w)| v * w).sum()
                    }
                    None => average(kind, values) * weights.iter().sum::<f64>(),
                });
            }
        }
        target.points = Points::Constant;
        target.per_elem = 1;
        for ((_, values), sum) in target.comps.iter_mut().zip(sums) {
            *values = sum;
        }
    }
    Ok(out)
}

/// Mean of the values of one element, with the three-point Gauss weights for QUA8
/// and CU20.
fn average(kind: ElemKind, values: &[f64]) -> f64 {
    if kind == ElemKind::Qua8 && values.len() == 9 {
        let w = [25.0, 40.0, 25.0, 40.0, 64.0, 40.0, 25.0, 40.0, 25.0];
        return values.iter().zip(w).map(|(v, w)| v * w).sum::<f64>() / 324.0;
    }
    if kind == ElemKind::Cu20 && values.len() == 27 {
        let w = [5.0, 8.0, 5.0];
        let weight = |i: usize| w[i % 3] * w[i / 3 % 3] * w[i / 9];
        return values.iter().enumerate().map(|(i, v)| v * weight(i)).sum::<f64>() / 5832.0;
    }
    values.iter().sum::<f64>() / values.len() as f64
}

/// The part of `field` on the elements of `model`. Elements correspond when they
/// have the same kind and nodes; the field must cover the whole model.
fn on_model(field: &ElemField, model: &Model) -> Result<ElemField> {
    let key = |kind: ElemKind, element: &[NodeId]| {
        let mut nodes = element.to_vec();
        nodes.sort_unstable();
        (kind, nodes)
    };
    let mut missing: HashSet<_> =
        model.zones.iter().flat_map(|m| m.support.elements().map(move |e| key(m.support.kind, e))).collect();
    let wanted = missing.clone();
    let mut out = field.clone();
    out.zones.clear();
    for zone in &field.zones {
        let kind = zone.support.kind;
        let picked: Vec<(usize, &[NodeId])> = zone
            .support
            .elements()
            .enumerate()
            .filter(|(_, element)| {
                let key = key(kind, element);
                missing.remove(&key);
                wanted.contains(&key)
            })
            .collect();
        if picked.is_empty() {
            continue;
        }
        let conn = picked.iter().flat_map(|p| p.1.iter().copied()).collect();
        let support = Rc::new(Zone { conn, ..(*zone.support).clone() });
        out.zones.push(on_elements(zone, support, picked.iter().map(|p| p.0)));
    }
    if !missing.is_empty() {
        return Err(Error::value(format!(
            "INTG : {} element(s) du modele sans valeur dans le MCHAML",
            missing.len()
        )));
    }
    Ok(out)
}

/// `INTG model field [name]`: one number per component. With `'ELEM'`, the
/// integral over each element instead.
pub fn integrate(it: &mut Interp, args: &mut Args) -> Out {
    let by_element = args.keyword(&["ELEM"]).is_some();
    let model = args.need_model()?;
    let field = match args.node_field() {
        Some(f) => gibiane_fem::to_elements(&f, &model, Location::Nodes)?,
        None => {
            let f = args.need_elem_field()?;
            on_model(&f, &model)?
        }
    };
    let name = args.word();
    let integrals = element_integrals(it, &field)?;
    if by_element {
        return Ok(vec![Value::ElemField(Rc::new(integrals))]);
    }
    let names = name.map_or_else(|| integrals.component_names(), |n| vec![n]);
    names
        .iter()
        .map(|name| {
            let parts: Vec<&[f64]> = integrals.zones.iter().filter_map(|z| z.comp(name)).collect();
            if parts.is_empty() {
                return Err(Error::value(format!("composante {name} absente du champ")));
            }
            Ok(Value::real(parts.iter().flat_map(|p| p.iter()).sum()))
        })
        .collect()
}

/// `CHAN 'GRAVITE'|'NOEUD'|'STRESSES'|'RIGIDITE' model mchaml`
pub fn relocate(field: &ElemField, model: &Model, at: &str) -> Result<ElemField> {
    let location = match at {
        "GRAV" => Location::Centre,
        "NOEU" => Location::Nodes,
        _ => Location::Gauss,
    };
    gibiane_fem::relocate(field, model, location)
}

/// Barycentric coordinates of `p` in the segment, triangle or tetrahedron, and
/// the distance from `p` to the point they give.
fn barycentric(corners: &[[f64; 3]], p: [f64; 3]) -> Option<(Vec<f64>, f64)> {
    let edges: Vec<[f64; 3]> = corners[1..].iter().map(|&c| sub(c, corners[0])).collect();
    let r = sub(p, corners[0]);
    // Least squares, so that points off a line or surface are projected on it.
    // Everything, the residual included, is measured from the first corner so
    // that large coordinates do not cancel.
    let n = edges.len();
    let mut a = vec![vec![0.0; n + 1]; n];
    for i in 0..n {
        for j in 0..n {
            a[i][j] = dot(edges[i], edges[j]);
        }
        a[i][n] = dot(edges[i], r);
    }
    for i in 0..n {
        if a[i][i].abs() < 1e-24 {
            return None;
        }
        for k in i + 1..n {
            let factor = a[k][i] / a[i][i];
            let pivot = a[i].clone();
            for (value, p) in a[k].iter_mut().zip(pivot).skip(i) {
                *value -= factor * p;
            }
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        x[i] = (a[i][n] - (i + 1..n).map(|j| a[i][j] * x[j]).sum::<f64>()) / a[i][i];
    }
    let found = (0..n).fold([0.0; 3], |q, i| add(q, scale(edges[i], x[i])));
    let mut weights = vec![1.0 - x.iter().sum::<f64>()];
    weights.extend(x);
    Some((weights, mesh_norm(sub(r, found))))
}

/// `PROI target source field`: linear interpolation of a field known on the
/// mesh `source` at the nodes of `target`, which must lie on it.
pub fn project(it: &mut Interp, args: &mut Args) -> Out {
    let field = args.need_node_field()?;
    let target = args.need_geometry()?.nodes();
    let source = args.need_mesh()?;
    if target.len().saturating_mul(source.element_count()) > 100_000_000 {
        return Err(Error::value("PROI : maillages trop grands"));
    }
    if source.zones.iter().any(|z| matches!(z.kind, ElemKind::Te10 | ElemKind::Cu20)) {
        it.warn("PROI : interpolation lineaire par morceaux dans les TE10 et CU20");
    }
    let mut pieces: Vec<Vec<NodeId>> = Vec::new();
    for zone in &source.zones {
        for e in zone.elements() {
            pieces
                .extend(gibiane_mesh::simplices(zone.kind).iter().map(|s| s.iter().map(|&i| e[i]).collect()));
        }
    }
    let mut out = NodeField::new(field.nature);
    for n in target {
        let p = it.nodes.xyz(n);
        let found = pieces.iter().find_map(|piece| {
            let corners: Vec<_> = piece.iter().map(|&i| it.nodes.xyz(i)).collect();
            let (weights, distance) = barycentric(&corners, p)?;
            // Longest edge of the piece, not the magnitude of its coordinates.
            let size = corners
                .iter()
                .enumerate()
                .flat_map(|(i, &a)| corners[..i].iter().map(move |&b| mesh_norm(sub(a, b))))
                .fold(0.0, f64::max);
            (distance <= (1e-6 * size).max(1e-12) && weights.iter().all(|&w| w >= -1e-6))
                .then_some((piece, weights))
        });
        let Some((piece, weights)) = found else {
            return Err(Error::value(format!("PROI : le noeud {} est hors du maillage source", n + 1)));
        };
        for (name, _) in &field.comps {
            let mut value = 0.0;
            for (&node, w) in piece.iter().zip(&weights) {
                value += w * value_at(&field, name, node)?;
            }
            out.comp_mut(name).insert(n, value);
        }
    }
    Ok(vec![Value::NodeField(Rc::new(out))])
}

/// A `MASQ` threshold, kept as written so that integers stay exact.
#[derive(Clone, Copy)]
enum Bound {
    Int(i64),
    Real(f64),
}

impl Bound {
    fn read(args: &mut Args) -> Result<Self> {
        let at = args.items.iter().position(|i| matches!(i.value, Value::Int(_) | Value::Real(_)));
        match at.map(|at| args.remove(at).value) {
            Some(Value::Int(v)) => Ok(Self::Int(v)),
            Some(Value::Real(v)) => Ok(Self::Real(v.value())),
            _ => Err(args.missing("FLOTTANT")),
        }
    }

    fn real(self) -> f64 {
        match self {
            Self::Int(v) => v as f64,
            Self::Real(v) => v,
        }
    }

    /// Order of an integer against the bound, without rounding it to `f64`.
    fn order_int(self, v: i64) -> Option<Ordering> {
        match self {
            Self::Int(b) => Some(v.cmp(&b)),
            Self::Real(b) => super::arithmetic::order_int_real(v, b),
        }
    }
}

/// `MASQ object test x [y] ['SOMM']`: 1 where the value passes the test, else 0.
/// With `SOMM`, the number of values that pass.
pub fn mask(_: &mut Interp, args: &mut Args) -> Out {
    let count = args.keyword(&["SOMM"]).is_some();
    let test = args
        .keyword(&["SUPE", "EGSU", "EGAL", "EGIN", "INFE", "DIFF", "COMP"])
        .ok_or_else(|| args.missing("MOT (SUPE, INFE, EGSU, EGIN, EGAL, DIFF, COMP)"))?;
    let at = args
        .items
        .iter()
        .position(|i| {
            matches!(i.value, Value::Reals(_) | Value::Ints(_) | Value::NodeField(_) | Value::ElemField(_))
        })
        .ok_or_else(|| args.missing("CHPOINT, MCHAML, LISTREEL ou LISTENTI"))?;
    let object = args.remove(at).value;
    let first = Bound::read(args)?;
    let second = match test {
        "COMP" => Some(Bound::read(args)?),
        _ => None,
    };
    if let Some(second) = second {
        let inverted = match first {
            Bound::Int(a) => second.order_int(a) == Some(Ordering::Greater),
            Bound::Real(a) => match second {
                Bound::Int(b) => first.order_int(b) == Some(Ordering::Less),
                Bound::Real(b) => a > b,
            },
        };
        if inverted {
            let (a, b) = (first.real(), second.real());
            return Err(Error::value(format!("MASQ COMPRIS : bornes inversees {a} et {b}")));
        }
    }
    // `order` compares the tested value with a bound.
    let passes = move |order: &dyn Fn(Bound) -> Option<Ordering>| {
        let found = order(first);
        match test {
            "SUPE" => found == Some(Ordering::Greater),
            "EGSU" => matches!(found, Some(Ordering::Greater | Ordering::Equal)),
            "EGAL" => found == Some(Ordering::Equal),
            "EGIN" => matches!(found, Some(Ordering::Less | Ordering::Equal)),
            "INFE" => found == Some(Ordering::Less),
            "DIFF" => found != Some(Ordering::Equal),
            _ => {
                matches!(found, Some(Ordering::Greater | Ordering::Equal))
                    && matches!(second.and_then(order), Some(Ordering::Less | Ordering::Equal))
            }
        }
    };
    let keep = move |v: f64| passes(&|b| v.partial_cmp(&b.real()));
    let keep_int = move |v: i64| passes(&|b| b.order_int(v));
    let flag = |v: f64| if keep(v) { 1.0 } else { 0.0 };
    let total =
        |values: &mut dyn Iterator<Item = f64>| Value::Int(values.filter(|&v| keep(v)).count() as i64);
    Ok(vec![match object {
        Value::Reals(list) if count => total(&mut list.iter().copied()),
        Value::Reals(list) => Value::Reals(Rc::new(list.iter().map(|&v| flag(v)).collect())),
        Value::Ints(list) if count => Value::Int(list.iter().filter(|&&v| keep_int(v)).count() as i64),
        Value::Ints(list) => Value::Ints(Rc::new(list.iter().map(|&v| i64::from(keep_int(v))).collect())),
        Value::NodeField(f) if count => total(&mut f.comps.iter().flat_map(|c| c.1.values().copied())),
        Value::NodeField(f) => Value::NodeField(Rc::new(f.map(flag))),
        Value::ElemField(f) if count => {
            total(&mut f.zones.iter().flat_map(|z| &z.comps).flat_map(|c| c.1.iter().copied()))
        }
        Value::ElemField(f) => Value::ElemField(Rc::new(f.map(flag))),
        _ => unreachable!("position() matched"),
    }])
}

/// `COLI c1 X1 c2 X2 ...`: linear combination of fields or lists of reals.
pub fn combination(_: &mut Interp, args: &mut Args) -> Out {
    let mut items = args.take_all().into_iter();
    let mut sum: Option<Value> = None;
    while let Some(item) = items.next() {
        let c = number(&item)
            .ok_or_else(|| Error::operand(format!("COLI attend un coefficient, pas {}", item.describe())))?;
        let object = items.next().ok_or_else(|| Error::operand("COLI : coefficient sans objet"))?;
        sum = Some(match (sum, object.value) {
            (None, Value::Reals(v)) => Value::Reals(Rc::new(v.iter().map(|x| c * x).collect())),
            (None, Value::NodeField(f)) => Value::NodeField(Rc::new(f.map(|x| c * x))),
            (None, Value::ElemField(f)) => Value::ElemField(Rc::new(f.map(|x| c * x))),
            (Some(Value::Reals(a)), Value::Reals(b)) => {
                if a.len() != b.len() {
                    return Err(Error::value("COLI : listes de longueurs differentes"));
                }
                Value::Reals(Rc::new(a.iter().zip(b.iter()).map(|(a, b)| a + c * b).collect()))
            }
            (Some(Value::NodeField(a)), Value::NodeField(b)) => {
                Value::NodeField(Rc::new(a.add_scaled(&b, c)))
            }
            (Some(Value::ElemField(a)), Value::ElemField(b)) => {
                Value::ElemField(Rc::new(a.combine(&b, |x, y| Ok(x + c * y), |y| c * y)?))
            }
            _ => {
                return Err(Error::operand(
                    "COLI : des CHPOINT, des MCHAML ou des LISTREEL, tous du meme type",
                ));
            }
        });
    }
    sum.map(|v| vec![v]).ok_or_else(|| args.missing("coefficient et CHPOINT, MCHAML ou LISTREEL"))
}

/// `DIV model chpoint` or `DIV gradient`: divergence of a vector field, as a
/// `SCAL` MCHAML at the integration points.
pub fn divergence(it: &mut Interp, args: &mut Args) -> Out {
    let gradient = match args.model() {
        Some(model) => gibiane_fem::gradient(&it.nodes, &model, &*args.need_node_field()?)?,
        None => (*args.need_elem_field()?).clone(),
    };
    // Components of a gradient are named `unknown,axis`.
    const DIAGONAL: [&str; 6] = ["UX,X", "UY,Y", "UZ,Z", "UR,R", "UZ,Z", "UT,T"];
    let mut out = gradient.clone();
    out.subtype = "DIVERGENCE".into();
    for zone in &mut out.zones {
        let axisymmetric = zone.comp("UR,R").is_some();
        let names: &[&str] = if axisymmetric { &DIAGONAL[3..] } else { &DIAGONAL[..3] };
        let terms: Vec<&Vec<f64>> =
            names.iter().filter_map(|n| zone.comps.iter().find(|c| c.0 == *n).map(|c| &c.1)).collect();
        // One diagonal term for each space direction, the hoop term included.
        let wanted = if axisymmetric { 3 } else { it.options.dim };
        if terms.len() != wanted {
            return Err(Error::operand(
                "DIV attend un champ de vecteur UX UY (UZ) ou UR UZ, ou son gradient",
            ));
        }
        let sum = (0..terms[0].len()).map(|i| terms.iter().map(|t| t[i]).sum()).collect();
        zone.comps = vec![("SCAL".to_owned(), sum)];
    }
    Ok(vec![Value::ElemField(Rc::new(out))])
}
