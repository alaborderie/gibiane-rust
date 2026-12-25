//! `EVOL`: curves given by lists, read along a line or followed in time.

use super::{Out, absent, component};
use crate::args::{Args, Item, short};
use crate::eval::Interp;
use crate::ops::mesh::is_color;
use crate::ops::procedures::{entry, instants, steps};
use gibiane_core::matrix::MULTIPLIER;
use gibiane_core::{Curve, Error, Evolution, Key, NodeField, NodeId, Result, Value};
use std::rc::Rc;

const OPTIONS: [&str; 7] = ["MANU", "CHPO", "TEMP", "COMP", "SOLU", "RECO", "PJBA"];
const AVAILABLE: &str = "MANU, CHPO et TEMP sont disponibles";

/// `EVOL [colour] option ...`. Only a colour may be named before the option;
/// after it, a word that reads as a colour is a name like any other.
pub fn evolution(it: &mut Interp, args: &mut Args) -> Out {
    let option_of = |item: &Item| {
        let word = short(item.as_word()?);
        OPTIONS.into_iter().find(|o| *o == word)
    };
    let found = args.items.iter().enumerate().find_map(|(at, item)| Some((at, option_of(item)?)));
    let Some((at, option)) = found else {
        return Err(Error::unsupported(format!("cette option de EVOL ({AVAILABLE})")));
    };
    args.remove(at);
    let mut colors: Option<Vec<String>> = None;
    for i in (0..at).rev() {
        let names = match &args.items[i].value {
            Value::Word(w) => vec![short(w)],
            Value::Words(list) if matches!(option, "TEMP" | "PJBA" | "RECO") => {
                list.iter().map(|w| short(w)).collect()
            }
            _ => continue,
        };
        if let Some(wrong) = names.iter().find(|n| !is_color(n)) {
            return Err(Error::value(format!("EVOL : {wrong} avant {option} n'est pas une couleur")));
        }
        if colors.replace(names).is_some() {
            return Err(Error::operand(format!("EVOL : une seule couleur avant {option}")));
        }
        args.remove(i);
    }
    let mut curves = match option {
        "MANU" => vec![by_lists(args)?],
        "CHPO" => along_a_line(it, args)?,
        "TEMP" => in_time(it, args)?,
        _ => return Err(Error::unsupported(format!("EVOL {option} ({AVAILABLE})"))),
    };
    let colors = colors.unwrap_or_else(|| match it.options.color.as_str() {
        "DEFA" => Vec::new(),
        chosen => vec![chosen.to_owned()],
    });
    match colors.as_slice() {
        [] => {}
        [one] => curves.iter_mut().for_each(|c| c.color.clone_from(one)),
        list if list.len() == curves.len() => {
            curves.iter_mut().zip(list).for_each(|(c, color)| c.color.clone_from(color));
        }
        list => {
            return Err(Error::value(format!(
                "EVOL : {} couleurs pour {} courbes",
                list.len(),
                curves.len()
            )));
        }
    }
    Ok(vec![Value::Evolution(Rc::new(Evolution { curves }))])
}

fn nothing_left(args: &Args, option: &str) -> Result<()> {
    match args.items.first() {
        Some(item) => Err(Error::operand(format!("EVOL {option} : operande en trop : {}", item.describe()))),
        None => Ok(()),
    }
}

fn by_lists(args: &mut Args) -> Result<Curve> {
    let mut names = Vec::new();
    let mut lists = Vec::new();
    for item in args.take_all() {
        match &item.value {
            Value::Reals(v) => lists.push(v.to_vec()),
            Value::Word(w) => names.push((lists.len(), w.trim_end().to_owned())),
            _ => return Err(Error::operand(format!("operande refuse : {}", item.describe()))),
        }
    }
    let [x, y] =
        <[Vec<f64>; 2]>::try_from(lists).map_err(|_| Error::operand("EVOL MANU attend deux LISTREEL"))?;
    if x.len() != y.len() {
        return Err(Error::value("EVOL MANU : abscisses et ordonnees de longueurs differentes"));
    }
    // The word just before a list is its name.
    let name = |i: usize| {
        let found = names.iter().rev().find(|n| n.0 == i);
        found.map_or(String::new(), |n| n.1.clone())
    };
    Ok(Curve { x_name: name(0), y_name: name(1), x, y, ..Curve::default() })
}

/// A component of a field against the length along a line; without a name, one
/// curve for each component that the line carries.
fn along_a_line(it: &Interp, args: &mut Args) -> Result<Vec<Curve>> {
    let field = args.need_node_field()?;
    let line = args.need_mesh()?;
    let name = args.word();
    nothing_left(args, "CHPO")?;
    let nodes = gibiane_mesh::polyline(&line)?;
    let names = match name {
        Some(name) => vec![name],
        // Multipliers for instance have nodes of their own.
        None => {
            let met = field.comps.iter().filter(|c| nodes.iter().any(|n| c.1.contains_key(n)));
            met.map(|c| c.0.clone()).collect()
        }
    };
    if names.is_empty() {
        return Err(Error::value("EVOL CHPO : le CHPOINT n'a aucune valeur sur cette ligne"));
    }
    let mut abscissas = Vec::with_capacity(nodes.len());
    let mut s = 0.0;
    for (i, &n) in nodes.iter().enumerate() {
        s += i.checked_sub(1).map_or(0.0, |before| it.nodes.distance(nodes[before], n));
        abscissas.push(s);
    }
    let curve = |name: String| {
        let values = component(&field, &name)?;
        let at = |n: &NodeId| values.get(n).copied().ok_or_else(|| absent(it, &name, *n));
        let y = nodes.iter().map(at).collect::<Result<_>>()?;
        Ok(Curve { x_name: "ABS".into(), y_name: name, x: abscissas.clone(), y, ..Curve::default() })
    };
    names.into_iter().map(curve).collect()
}

/// `(LISTCHPO LISTREEL | table [index]) [steps] [component(s)] (point | mesh)`:
/// one curve for each component, then for each point.
fn in_time(it: &Interp, args: &mut Args) -> Result<Vec<Curve>> {
    let (mut instants, results, quantity) = match args.table() {
        Some(table) => {
            let table = table.borrow().clone();
            if let Some(Value::Word(kind)) = table.get(&Key::Word("SOUSTYPE".into()))
                && kind.trim_end() != "PASAPAS"
            {
                return Err(Error::unsupported(format!("EVOL TEMP d'une TABLE de sous-type {kind}")));
            }
            // An index of the table, else the word is already a component.
            let first = args.items.iter().position(|i| i.as_word().is_some());
            let word = first.and_then(|at| args.items[at].as_word()).map(|w| w.trim_end().to_uppercase());
            let words = args.items.iter().filter(|i| i.as_word().is_some()).count();
            let names = words + usize::from(args.items.iter().any(|i| matches!(i.value, Value::Words(_))));
            let quantity = match (first, word) {
                (Some(at), Some(w)) if names > 1 || table.contains_key(&Key::Word(w.clone())) => {
                    args.remove(at);
                    w
                }
                _ => "DEPLACEMENTS".to_owned(),
            };
            let results = steps(&entry(&table, &quantity)?, &quantity)?;
            (instants(&table)?, results, quantity)
        }
        None => {
            let (fields, times) = (args.node_fields(), args.reals());
            let (Some(fields), Some(times)) = (fields, times) else {
                return Err(args.missing("TABLE, ou LISTCHPO et LISTREEL"));
            };
            if fields.len() != times.len() {
                return Err(Error::value("EVOL TEMP : LISTCHPO et LISTREEL de longueurs differentes"));
            }
            let results = fields.iter().map(|f| Value::NodeField(Rc::new(f.clone())));
            ((1..).zip(times.iter().copied()).collect(), (1..).zip(results).collect(), "LISTCHPO".to_owned())
        }
    };
    if let Some(wanted) = args.ints() {
        let pick = |i: &i64| {
            let found = instants.iter().find(|h| h.0 == *i).copied();
            found.ok_or_else(|| Error::value(format!("EVOL TEMP : pas {i} inconnu")))
        };
        instants = wanted.iter().map(pick).collect::<Result<_>>()?;
    }
    // Only the chosen steps need a result: the others may not have been saved.
    let field_at = |(i, t): (i64, f64)| match results.iter().find(|r| r.0 == i).map(|r| &r.1) {
        Some(Value::NodeField(f)) => Ok((t, f.clone())),
        Some(Value::ElemField(_)) => Err(Error::unsupported(format!("EVOL TEMP : {quantity} est un MCHAML"))),
        Some(v) => Err(Error::operand(format!("EVOL TEMP : {quantity} est de type {}", v.type_name()))),
        None => Err(Error::value(format!("EVOL TEMP : pas de resultat {quantity} au pas {i}"))),
    };
    let history: Vec<(f64, Rc<NodeField>)> = instants.into_iter().map(field_at).collect::<Result<_>>()?;
    let Some((_, sample)) = history.first() else {
        return Err(Error::value("EVOL TEMP : aucun pas a tracer"));
    };
    let names = match (args.words(), args.word()) {
        (Some(_), Some(w)) => return Err(Error::operand(format!("EVOL TEMP : MOT '{w}' en trop"))),
        (Some(list), None) => list.to_vec(),
        (None, Some(name)) => vec![name],
        (None, None) => match sample.comps.iter().filter(|c| c.0 != MULTIPLIER).collect::<Vec<_>>()[..] {
            [only] => vec![only.0.clone()],
            _ => return Err(args.missing("MOT ou LISTMOTS (nom de composante)")),
        },
    };
    let points = args.need_geometry()?.nodes();
    nothing_left(args, "TEMP")?;
    let mut curves = Vec::new();
    for name in &names {
        for &node in &points {
            let value = |(_, f): &(f64, Rc<NodeField>)| {
                component(f, name)?.get(&node).copied().ok_or_else(|| absent(it, name, node))
            };
            curves.push(Curve {
                x_name: "TEMPS".into(),
                y_name: name.clone(),
                x: history.iter().map(|h| h.0).collect(),
                y: history.iter().map(value).collect::<Result<_>>()?,
                ..Curve::default()
            });
        }
    }
    if curves.is_empty() {
        return Err(Error::value("EVOL TEMP : aucune composante ou aucun point"));
    }
    Ok(curves)
}
