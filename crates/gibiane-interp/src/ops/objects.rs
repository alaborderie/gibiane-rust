//! Loads (`CHARGEMENT`), deformed shapes, vector plots and point clouds.

use crate::args::{Args, exact_number, short};
use crate::eval::Interp;
use crate::ops::list::interpolation;
use crate::ops::mesh::{color_operand, is_color};
use gibiane_core::{
    Arrows, Curve, Error, Evolution, Key, Load, Nature, NodeField, Real, Result, Shape, Table, Value,
};
use std::rc::Rc;

type Out = Result<Vec<Value>>;

/// Follower loads: a pressure, and forces.
pub const FOLLOWERS: [&str; 2] = ["PSUI", "FSUI"];

/// `CHAR ['MECA'|'T'|'DIMP'...] field evolution ['LIBRE'|'LIE']`, where the
/// field may also be a series in time: two tables (times, fields) or a
/// `LISTREEL` and a `LISTCHPO`. The notice makes the evolution optional; it is
/// required here (`corpus/wave8-ops-procs/neg_char_sans_evolution`).
///
/// Engine extensions: `CHAR 'PSUI' pressure boundary evolution`, a number or a
/// field of one component, and `CHAR 'FSUI' forces segment evolution`.
pub fn loading(_: &mut Interp, args: &mut Args) -> Out {
    if let Some(motion) = args.keyword(&["TRAN", "ROTA", "TRAJ"]) {
        return Err(Error::unsupported(format!("CHAR : {motion} (chargement mobile) NON DISPONIBLE")));
    }
    let libre = args.keyword(&["LIBR", "LIE"]) == Some("LIBR");
    let follower = args.keyword(&FOLLOWERS);
    if libre && follower.is_some() {
        return Err(Error::operand("CHAR : un chargement PSUI ou FSUI suit la structure, pas LIBRE"));
    }
    let follows = follower.map(|_| args.need_mesh()).transpose()?;
    let series = series(args)?;
    if series.is_some() && follower.is_some() {
        return Err(Error::unsupported("CHAR : chargement suiveur en TABLE ou liste NON DISPONIBLE"));
    }
    let fields = match series {
        Some(series) => series,
        None => {
            let field = match (&follows, args.node_field()) {
                (_, Some(field)) => field,
                (Some(boundary), None) if follower == Some("PSUI") => {
                    let p = args.need_real()?;
                    let values = boundary.nodes().into_iter().map(|n| (n, p)).collect();
                    Rc::new(NodeField::scalar("P", values, Nature::Diffuse))
                }
                _ if args.elem_field().is_some() => {
                    return Err(Error::unsupported("CHAR : chargement par MCHAML NON DISPONIBLE"));
                }
                _ => return Err(args.missing("CHPOINT")),
            };
            let evolution = args.need_evolution()?;
            check_history("CHAR", &evolution)?;
            vec![(field, evolution)]
        }
    };
    let name = match follower.map(str::to_owned).or_else(|| args.word().map(|w| short(&w))) {
        None => "MECA".to_owned(),
        Some(w) if w == "THER" => "T".to_owned(),
        Some(w) if ["MODE", "MATE", "MAIL", "RIGI"].contains(&w.as_str()) => {
            return Err(Error::unsupported(format!("CHAR : chargement {w} NON DISPONIBLE")));
        }
        Some(w) => w,
    };
    let load =
        |(field, evolution)| Load { name: name.clone(), field, evolution, follows: follows.clone(), libre };
    Ok(vec![Value::Loading(Rc::new(fields.into_iter().map(load).collect()))])
}

fn curve(x: Vec<f64>, y: Vec<f64>) -> Rc<Evolution> {
    let curve = Curve { x_name: "TEMPS".into(), y_name: "FACTEUR".into(), x, y, ..Curve::default() };
    Rc::new(Evolution { curves: vec![curve] })
}

/// Fields with their factors in time.
type Scaled = Vec<(Rc<NodeField>, Rc<Evolution>)>;

/// A field per instant, linear in between: each one is scaled by the hat
/// function of its instant, so that the loads of one name add up to the series.
fn series(args: &mut Args) -> Result<Option<Scaled>> {
    let has = |wanted: fn(&Value) -> bool| args.items.iter().filter(|i| wanted(&i.value)).count();
    let (times, fields) = if has(|v| matches!(v, Value::NodeFields(_))) > 0 {
        let fields = args.need_node_fields()?;
        let times = args.need_reals()?;
        (times.to_vec(), fields.iter().cloned().map(Rc::new).collect())
    } else if has(|v| matches!(v, Value::Table(_))) >= 2 && has(|v| matches!(v, Value::NodeField(_))) == 0 {
        tables(args)?
    } else {
        return Ok(None);
    };
    let fields: Vec<Rc<NodeField>> = fields;
    if times.len() != fields.len() || times.is_empty() {
        return Err(Error::value("CHAR : il faut autant d'instants que de champs, au moins un"));
    }
    if times.iter().any(|t| !t.is_finite()) || times.windows(2).any(|t| t[0] >= t[1]) {
        return Err(Error::value("CHAR : les instants doivent etre strictement croissants"));
    }
    let hat = |i: usize| {
        let y = (0..times.len()).map(|j| f64::from(u8::from(i == j))).collect();
        curve(times.clone(), y)
    };
    Ok(Some(fields.into_iter().enumerate().map(|(i, f)| (f, hat(i))).collect()))
}

/// The values of a table indexed by the integers 0 to N, in order.
fn ranked(table: &Table) -> Result<Vec<Value>> {
    let expected = (0..).map(Key::Int);
    if !table.keys().cloned().eq(expected.take(table.len())) {
        return Err(Error::value("CHAR : une TABLE de chargement est indicee par les entiers 0 a N"));
    }
    Ok(table.values().cloned().collect())
}

/// Times and fields of `CHAR table table`, whichever is written first.
fn tables(args: &mut Args) -> Result<(Vec<f64>, Vec<Rc<NodeField>>)> {
    let (mut times, mut fields) = (None, None);
    for _ in 0..2 {
        let values = ranked(&args.need_table()?.borrow())?;
        let numbers: Option<Vec<f64>> = values.iter().map(|v| exact_number(v).map(Real::value)).collect();
        match numbers {
            Some(numbers) => times = Some(numbers),
            None => {
                let field = |v| match v {
                    Value::NodeField(f) => Ok(f),
                    other => Err(Error::unsupported(format!(
                        "CHAR : TABLE de {} NON DISPONIBLE (CHPOINT)",
                        other.type_name()
                    ))),
                };
                fields = Some(values.into_iter().map(field).collect::<Result<_>>()?);
            }
        }
    }
    times.zip(fields).ok_or_else(|| Error::operand("CHAR : une TABLE des instants et une TABLE des champs"))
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

/// The factor that draws the largest of the `sizes` as a tenth of the box that
/// holds the nodes.
fn visible(it: &Interp, nodes: &[usize], sizes: impl Iterator<Item = f64>) -> f64 {
    let span = |k: usize| {
        // A quarter of each: neither the spans nor the diagonal can overflow.
        let values = nodes.iter().map(|&n| it.nodes.xyz(n)[k] / 4.0);
        let low = values.clone().fold(f64::INFINITY, f64::min);
        (values.fold(f64::NEG_INFINITY, f64::max) - low).max(0.0)
    };
    let size = span(0).hypot(span(1)).hypot(span(2));
    let largest = sizes.fold(0.0, f64::max);
    let factor = 0.4 * size / largest;
    if largest > 0.0 && factor > 0.0 && factor.is_finite() { factor } else { 1.0 }
}

/// `DEFO mesh field [factor] [colour]`. Without a factor the largest
/// displacement is drawn as a tenth of the mesh.
pub fn deformed(it: &mut Interp, args: &mut Args) -> Out {
    let mesh = args.need_mesh()?;
    let field = args.node_field();
    let factor = args.real().unwrap_or_else(|| {
        let moves = field.iter().flat_map(|f| f.comps.iter().filter(|c| c.0.starts_with('U')));
        visible(it, &mesh.nodes(), moves.flat_map(|c| c.1.values()).map(|v| v.abs()))
    });
    let arrows = std::iter::from_fn(|| args.vectors()).flat_map(|v| (*v).clone()).collect();
    let color = color_operand(it, args)?;
    Ok(vec![Value::Deformed(Rc::new(vec![Shape { mesh, field, factor, color, arrows }]))])
}

/// The field with `comps` divided by the largest absolute value they hold.
fn reduced(mut field: Rc<NodeField>, comps: &[String]) -> Rc<NodeField> {
    let drawn = || field.comps.iter().filter(|c| comps.contains(&c.0));
    let largest = drawn().flat_map(|c| c.1.values()).fold(0.0, |m: f64, v| m.max(v.abs()));
    if largest > 0.0 && largest.is_finite() {
        let scaled = Rc::make_mut(&mut field).comps.iter_mut().filter(|c| comps.contains(&c.0));
        scaled.flat_map(|c| c.1.values_mut()).for_each(|v| *v /= largest);
    }
    field
}

/// `VECT field [factor] ['DEPL' | 'FORC' | names] [colour]`, the names being a
/// `LISTMOTS` or one word per axis. Without a factor the longest arrow is drawn
/// as a tenth of the box that holds the points.
pub fn arrows(it: &mut Interp, args: &mut Args) -> Out {
    let Some(field) = args.node_field() else {
        if args.elem_field().is_some() {
            return Err(Error::unsupported("VECT d'un MCHAML (seul un CHPOINT est accepte)"));
        }
        return Err(args.missing("CHPOINT"));
    };
    let factor = args.real();
    if factor.is_some_and(|f| !f.is_finite()) {
        return Err(Error::value("VECT : coefficient d'amplification infini ou indefini"));
    }
    let list = args.words();
    let mut words = Vec::new();
    for item in args.take_all() {
        match item.as_word() {
            Some(w) => words.push(w.trim_end().to_owned()),
            None => return Err(Error::operand(format!("VECT refuse {}", item.describe()))),
        }
    }
    let mut words = words.into_iter().peekable();
    let dim = it.options.dim.max(1);
    let has = |name: &str| field.comp(name).is_some();
    let displacements = || if has("UR") { ["UR", "UZ", "UT"] } else { ["UX", "UY", "UZ"] };
    let forces = || if has("FR") { ["FR", "FZ", "FT"] } else { ["FX", "FY", "FZ"] };
    let own = |names: [&str; 3]| names.iter().take(dim).map(|s| (*s).to_owned()).collect::<Vec<_>>();
    // A field may lack a direction in which nothing acts, but a name that was
    // written must be there: the arrows would be wrong without a word.
    let (comps, named) = if let Some(list) = list {
        (list.to_vec(), true)
    } else if let Some(group) = words.next_if(|w| !has(w) && matches!(short(w).as_str(), "DEPL" | "FORC")) {
        (own(if short(&group) == "DEPL" { displacements() } else { forces() }), false)
    } else {
        // A component comes before a colour of the same name, up to one an axis.
        let mut names = Vec::new();
        while let Some(name) = words.next_if(|w| !is_color(&short(w)) || (names.len() < dim && has(w))) {
            names.push(name);
        }
        match names.is_empty() {
            true if has("FX") || has("FR") => (own(forces()), false),
            true => (own(displacements()), false),
            false => (names, true),
        }
    };
    let absent: Vec<&str> = comps.iter().map(String::as_str).filter(|c| !has(c)).collect();
    if comps.is_empty() || (named && !absent.is_empty()) || absent.len() == comps.len() {
        return Err(Error::value(format!("VECT : composantes {} absentes du champ", absent.join(" "))));
    }
    if comps.len() > dim {
        return Err(Error::value(format!("VECT : {} composantes en dimension {dim}", comps.len())));
    }
    let color = match words.next() {
        Some(w) if is_color(&short(&w)) => short(&w),
        Some(w) => return Err(Error::value(format!("VECT : couleur inconnue : {w}"))),
        None => it.options.color.clone(),
    };
    if let Some(w) = words.next() {
        return Err(Error::operand(format!("VECT : MOT '{w}' en trop")));
    }
    let (field, factor) = factor.map_or_else(
        || {
            // The field is kept as a fraction of its largest value: the factor of
            // values near the ends of the range of numbers is not itself a number.
            let field = reduced(field.clone(), &comps);
            let nodes: Vec<usize> = field.nodes().into_iter().collect();
            let length = |&n: &usize| {
                let [x, y, z] = offsets(&field, &comps, n);
                x.hypot(y).hypot(z)
            };
            let factor = visible(it, &nodes, nodes.iter().map(length));
            (field, factor)
        },
        |given| (field.clone(), given),
    );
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
