//! Loads (`CHARGEMENT`), deformed shapes, vector plots and point clouds.

use crate::args::{Args, short};
use crate::eval::Interp;
use crate::ops::list::interpolation;
use crate::ops::mesh::color_operand;
use gibiane_core::{Arrows, Error, Evolution, Load, Nature, NodeField, Result, Shape, Value};
use std::rc::Rc;

type Out = Result<Vec<Value>>;

/// Follower loads: a pressure, and forces.
pub const FOLLOWERS: [&str; 2] = ["PSUI", "FSUI"];

/// `CHAR ['MECA'|'T'|'DIMP'...] field evolution`,
/// `CHAR 'PSUI' pressure boundary evolution`: a number or a field of one
/// component, or `CHAR 'FSUI' forces segment evolution`.
pub fn loading(_: &mut Interp, args: &mut Args) -> Out {
    let follower = args.keyword(&FOLLOWERS);
    let follows = follower.map(|_| args.need_mesh()).transpose()?;
    let field = match (&follows, args.node_field()) {
        (_, Some(field)) => field,
        (Some(boundary), None) if follower == Some("PSUI") => {
            let p = args.need_real()?;
            let values = boundary.nodes().into_iter().map(|n| (n, p)).collect();
            Rc::new(NodeField::scalar("P", values, Nature::Diffuse))
        }
        _ => return Err(args.missing("CHPOINT")),
    };
    let evolution = args.need_evolution()?;
    check_history("CHAR", &evolution)?;
    let name = match follower.map(str::to_owned).or_else(|| args.word().map(|w| short(&w))) {
        None => "MECA".to_owned(),
        Some(w) if w == "THER" => "T".to_owned(),
        Some(w) => w,
    };
    Ok(vec![Value::Loading(Rc::new(vec![Load { name, field, evolution, follows }]))])
}

/// A load follows one curve, sampled as `TIRE` does.
pub fn check_history(operator: &str, evolution: &Evolution) -> Result<()> {
    let [curve] = evolution.curves.as_slice() else {
        return Err(Error::value(format!(
            "{operator} : l'EVOLUTIO doit avoir une courbe, pas {}",
            evolution.curves.len()
        )));
    };
    interpolation(&curve.x, &curve.y).map(drop)
}

/// `TIRE loading time ['name']`: the field applied at that time.
pub fn sample(_: &mut Interp, args: &mut Args) -> Out {
    let loads = args.need_loading()?;
    let time = args.need_real()?;
    let wanted = args.word().map(|w| match short(&w).as_str() {
        "THER" => "T".to_owned(),
        other => other.to_owned(),
    });
    let mut sum: Option<NodeField> = None;
    for load in loads.iter().filter(|l| wanted.as_ref().is_none_or(|w| *w == l.name)) {
        if load.follows.is_some() {
            return Err(Error::unsupported(format!(
                "TIRE d'un chargement {} : ses forces dependent de la deformee",
                load.name
            )));
        }
        let curve = &load.evolution.curves[0];
        let factor = interpolation(&curve.x, &curve.y)?(time);
        let part = load.field.map(|v| v * factor);
        sum = Some(match sum {
            None => part,
            Some(total) => total.add_scaled(&part, 1.0),
        });
    }
    let sum = sum.ok_or_else(|| Error::value("TIRE : aucun chargement de ce nom"))?;
    Ok(vec![Value::NodeField(Rc::new(sum))])
}

/// `DEFO mesh field [factor] [colour]`. Without a factor the largest
/// displacement is drawn as a tenth of the mesh.
pub fn deformed(it: &mut Interp, args: &mut Args) -> Out {
    let mesh = args.need_mesh()?;
    let field = args.node_field();
    let factor = match args.real() {
        Some(f) => f,
        None => {
            // The diagonal of the box that holds the mesh.
            let nodes = mesh.nodes();
            let span = |k: usize| {
                let values = nodes.iter().map(|&n| it.nodes.xyz(n)[k]);
                let low = values.clone().fold(f64::INFINITY, f64::min);
                (values.fold(f64::NEG_INFINITY, f64::max) - low).max(0.0)
            };
            let size = span(0).hypot(span(1)).hypot(span(2));
            let largest = field
                .iter()
                .flat_map(|f| f.comps.iter().filter(|c| c.0.starts_with('U')))
                .flat_map(|c| c.1.values())
                .fold(0.0f64, |m, v| m.max(v.abs()));
            if largest > 0.0 { 0.1 * size / largest } else { 1.0 }
        }
    };
    let color = color_operand(it, args)?;
    Ok(vec![Value::Deformed(Rc::new(vec![Shape { mesh, field, factor, color }]))])
}

/// `VECT field [factor] [names] [colour]`
pub fn arrows(it: &mut Interp, args: &mut Args) -> Out {
    let field = args.need_node_field()?;
    let factor = args.real().unwrap_or(1.0);
    let dim = it.options.dim.max(1);
    let names = args.words();
    let named = names.is_some();
    let comps: Vec<String> = match names {
        Some(list) => list.to_vec(),
        None => {
            let names: &[&str] = match () {
                () if field.comp("FX").is_some() => &["FX", "FY", "FZ"],
                () if field.comp("FR").is_some() => &["FR", "FZ"],
                () if field.comp("UR").is_some() => &["UR", "UZ"],
                () => &["UX", "UY", "UZ"],
            };
            names.iter().take(dim).map(|s| (*s).to_owned()).collect()
        }
    };
    // An unknown component would draw arrows of zero length.
    let known = |name: &String| field.comp(name).is_some();
    let drawable = if named { comps.iter().all(known) } else { comps.iter().any(known) };
    if !drawable {
        return Err(Error::value(format!("VECT : composantes {} absentes du champ", comps.join(" "))));
    }
    let color = color_operand(it, args)?;
    Ok(vec![Value::Vectors(Rc::new(vec![Arrows { field, factor, comps, color }]))])
}

/// `NUAG name1 values1 name2 values2 ...`
pub fn cloud(_: &mut Interp, args: &mut Args) -> Out {
    let mut items = args.take_all().into_iter();
    let mut columns: Vec<(String, Value)> = Vec::new();
    while let Some(name) = items.next() {
        let name = name
            .as_word()
            .map(|w| w.trim_end().to_owned())
            .ok_or_else(|| Error::operand(format!("NUAG attend un nom, pas {}", name.describe())))?;
        let value = items.next().ok_or_else(|| Error::operand(format!("NUAG : {name} sans valeur")))?;
        columns.push((name, value.value));
    }
    if columns.is_empty() {
        return Err(Error::operand("NUAG sans composante"));
    }
    Ok(vec![Value::Cloud(Rc::new(columns))])
}

/// The nodal field `factor` times the given components, used to move meshes.
pub fn offsets(field: &NodeField, comps: &[String], node: usize) -> [f64; 3] {
    let mut out = [0.0; 3];
    for (k, name) in comps.iter().take(3).enumerate() {
        out[k] = field.comp(name).and_then(|v| v.get(&node)).copied().unwrap_or(0.0);
    }
    out
}
