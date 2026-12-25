//! `VIDE`: objects without content, to start a union from, and the test for them.

use crate::args::{Args, Item, Origin};
use crate::eval::Interp;
use gibiane_core::{
    ElemField, ElemKind, Error, Evolution, Key, Mesh, Model, Nature, NodeField, Result, Stiffness,
    StiffnessKind, Value, Zone,
};
use std::rc::Rc;

type Out = Result<Vec<Value>>;

/// More objects than any instruction can name.
const MAX_OBJECTS: usize = 1_000_000;

const TYPES: [&str; 17] = [
    "MAILLAGE", "CHPOINT", "MCHAML", "MMODEL", "RIGIDITE", "EVOLUTIO", "LISTENTI", "LISTREEL", "LISTMOTS",
    "LISTCHPO", "TABLE", "DEFORME", "VECTEUR", "CHARGEME", "NUAGE", "ANNOTATI", "LISTOBJE",
];

/// A type by its name, whose first 8 letters count, or by a shorter form that only
/// one type has, of 4 letters at least.
fn type_named(word: &str) -> Option<&'static str> {
    let word: String = word.trim_end().to_uppercase();
    let eight: String = word.chars().take(8).collect();
    if let Some(found) = TYPES.iter().find(|t| **t == eight && (t.len() == 8 || word.len() == t.len())) {
        return Some(found);
    }
    let mut close = TYPES.iter().filter(|t| word.len() >= 4 && t.starts_with(&word));
    close.next().filter(|_| close.next().is_none()).copied()
}

fn symbol(item: Option<&Item>, wanted: &str) -> bool {
    item.is_some_and(|i| {
        i.is_symbol(wanted) || (i.origin == Origin::Source && i.as_word().is_some_and(|w| w == wanted))
    })
}

/// `VIDE ('TABU' (list)) type(/subtype)(*n)...` creates, `VIDE object` tests.
pub fn empty(it: &mut Interp, args: &mut Args) -> Out {
    let first = args.items.first().ok_or_else(|| args.missing("MOT (type d'objet) ou objet"))?;
    if first.as_word().is_none() {
        let object = args.remove(0);
        return Ok(vec![Value::Bool(is_empty(&object)?)]);
    }
    let table = first.as_word().map(|w| w.trim_end().to_uppercase());
    let table = table.is_some_and(|w| w == "TABU" || w == "TABULER");
    let mut keys = Vec::new();
    if table {
        args.pop();
        let list = args.items.first().map(|i| i.value.clone());
        keys = match &list {
            Some(Value::Ints(v)) => v.iter().map(|&i| Key::Int(i)).collect(),
            Some(Value::Reals(v)) => v.iter().map(|&x| Key::Real(x)).collect(),
            Some(Value::Words(v)) => v.iter().map(|w| Key::Word(w.trim_end().to_owned())).collect(),
            _ => Vec::new(),
        };
        if matches!(list, Some(Value::Ints(_) | Value::Reals(_) | Value::Words(_))) {
            args.pop();
        }
    }
    let mut out = Vec::new();
    while let Some(item) = args.items.first() {
        let Some(name) = item.as_word().and_then(type_named) else {
            // What follows may belong to the next operator.
            if !out.is_empty() && it.callable(item).is_some() {
                break;
            }
            return Err(Error::operand(format!("VIDE : type d'objet inconnu : {}", item.describe())));
        };
        args.pop();
        let (mut subtype, mut count) = (None, None);
        loop {
            if subtype.is_none() && symbol(args.items.first(), "/") {
                args.pop();
                let word = args.pop().and_then(|i| i.as_word().map(|w| w.trim_end().to_owned()));
                subtype =
                    Some(word.ok_or_else(|| Error::operand("VIDE : un sous-type est attendu apres /"))?);
            } else if count.is_none() && symbol(args.items.first(), "*") {
                args.pop();
                count = Some(match args.pop().map(|i| i.value) {
                    Some(Value::Int(n)) if n >= 1 && n as usize <= MAX_OBJECTS => n as usize,
                    _ => return Err(Error::operand("VIDE : un ENTIER positif est attendu apres *")),
                });
            } else {
                break;
            }
        }
        let count = count.unwrap_or(1);
        if out.len() + count > MAX_OBJECTS {
            return Err(Error::value("VIDE : trop d'objets"));
        }
        for _ in 0..count {
            // Each time anew: two empty tables are not the same table.
            out.push(create(it, name, subtype.as_deref())?);
        }
    }
    if out.is_empty() {
        return Err(args.missing("MOT (type d'objet)"));
    }
    if !table {
        return Ok(out);
    }
    let made = Interp::new_table();
    if let Value::Table(t) = &made {
        let numbers = (keys.len() as i64 + 1..).map(Key::Int);
        t.borrow_mut().extend(keys.into_iter().chain(numbers).zip(out));
    }
    Ok(vec![made])
}

fn create(it: &Interp, name: &str, subtype: Option<&str>) -> Result<Value> {
    let refused = || {
        Error::value(format!(
            "VIDE : sous-type {} refuse pour {name}",
            subtype.unwrap_or_default().trim_end()
        ))
    };
    let upper = subtype.map(str::to_uppercase);
    let plain = |value: Value| if subtype.is_none() { Ok(value) } else { Err(refused()) };
    match name {
        "MAILLAGE" => {
            let kind = match &upper {
                Some(word) => Some(ElemKind::from_name(word).ok_or_else(refused)?),
                None => it.options.elem,
            };
            let zones = kind.map(|k| Zone::new(k, &it.options.color, Vec::new())).into_iter().collect();
            Ok(Value::Mesh(Rc::new(Mesh { zones, sides: Vec::new() })))
        }
        "CHPOINT" => {
            let nature = match upper.as_deref() {
                None | Some("INDETERMINE") => Nature::Undetermined,
                Some("DIFFUS") => Nature::Diffuse,
                Some("DISCRET") => Nature::Discrete,
                Some(_) => return Err(refused()),
            };
            Ok(Value::NodeField(Rc::new(NodeField::new(nature))))
        }
        "MCHAML" => plain(Value::ElemField(Rc::new(ElemField::default()))),
        "MMODEL" => plain(Value::Model(Rc::new(Model::default()))),
        "RIGIDITE" => {
            let kind = match upper.as_deref() {
                None | Some("RIGIDITE") => StiffnessKind::Stiffness,
                Some("MASSE") => StiffnessKind::Mass,
                Some("CONDUCTIVITE" | "CONDUCTI") => StiffnessKind::Conductivity,
                Some("CAPACITE") => StiffnessKind::Capacity,
                Some("AMORTISSEMENT" | "AMORTISS") => StiffnessKind::Damping,
                Some(other) => {
                    return Err(Error::unsupported(format!("VIDE : RIGIDITE de sous-type {other}")));
                }
            };
            Ok(Value::Stiffness(Rc::new(Stiffness { blocks: Vec::new(), kind })))
        }
        "EVOLUTIO" => match upper.as_deref() {
            None | Some("REEL") => Ok(Value::Evolution(Rc::new(Evolution::default()))),
            Some("COMPLEXE") => Err(Error::unsupported("VIDE : EVOLUTION de sous-type COMPLEXE")),
            Some(_) => Err(refused()),
        },
        "LISTENTI" => plain(Value::Ints(Rc::default())),
        "LISTREEL" => plain(Value::Reals(Rc::default())),
        "LISTMOTS" => plain(Value::Words(Rc::default())),
        "LISTCHPO" => plain(Value::NodeFields(Rc::default())),
        "TABLE" => {
            let table = Interp::new_table();
            if let (Some(subtype), Value::Table(t)) = (subtype, &table) {
                t.borrow_mut().insert(Key::Word("SOUSTYPE".into()), Value::word(subtype));
            }
            Ok(table)
        }
        "DEFORME" => plain(Value::Deformed(Rc::default())),
        "VECTEUR" => plain(Value::Vectors(Rc::default())),
        "CHARGEME" => plain(Value::Loading(Rc::default())),
        "NUAGE" => plain(Value::Cloud(Rc::default())),
        other => Err(Error::unsupported(format!("VIDE : objet de type {other}"))),
    }
}

/// Whether an object holds nothing. A table that only has its subtype is empty.
fn is_empty(object: &Item) -> Result<bool> {
    Ok(match &object.value {
        Value::Mesh(m) => m.element_count() == 0,
        Value::NodeField(f) => f.comps.iter().all(|c| c.1.is_empty()),
        Value::ElemField(f) => f.zones.iter().all(|z| z.comps.is_empty() && z.curves.is_empty()),
        Value::Model(m) => m.zones.is_empty(),
        Value::Stiffness(k) => k.blocks.is_empty(),
        Value::Evolution(e) => e.curves.is_empty(),
        Value::Ints(v) => v.is_empty(),
        Value::Reals(v) => v.is_empty(),
        Value::Words(v) => v.is_empty(),
        Value::NodeFields(v) => v.is_empty(),
        Value::Table(t) => t.borrow().keys().all(|k| matches!(k, Key::Word(w) if w == "SOUSTYPE")),
        Value::Deformed(v) => v.is_empty(),
        Value::Vectors(v) => v.is_empty(),
        Value::Loading(v) => v.is_empty(),
        Value::Cloud(v) => v.is_empty(),
        _ => return Err(Error::operand(format!("VIDE ne teste pas {}", object.describe()))),
    })
}
