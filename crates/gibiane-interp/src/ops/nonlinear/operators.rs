//! `PRES`, `VMIS`, `PRIN`, `DIAG`, `LUMP`, `HOOK`, `KTAN`, `KSIG`, `ZERO`,
//! `XTX`, `XTY`, `RAYO` and `KRES`.

use super::Settings;
use crate::args::{Args, Item, number, short};
use crate::eval::Interp;
use crate::ops::fem::{Out, matrix_value, model_and_material};
use gibiane_core::matrix::{dual_of, primal_name, primal_of};
use gibiane_core::{ElemField, Error, Mesh, Model, NodeField, Physics, Result, Value, Zone};
use gibiane_fem as gf;
use std::rc::Rc;

fn elem_value(f: ElemField) -> Out {
    Ok(vec![Value::ElemField(Rc::new(f))])
}

/// Takes the MCHAML of pressure, of one component whatever its name, out of `fields`:
/// the one that is not of characteristics.
fn pressure_among(fields: &mut Vec<Rc<ElemField>>) -> Result<Option<Rc<ElemField>>> {
    let is_pressure = |f: &Rc<ElemField>| f.subtype != "CARACTERISTIQUES";
    let found = fields.iter().position(is_pressure).map(|at| fields.remove(at));
    if fields.iter().any(is_pressure) {
        return Err(Error::operand("PRES : plusieurs MCHAML de pression"));
    }
    Ok(found)
}

/// The boundary that a field of pressure loads when no mesh is given: the elements of
/// the contour of the solid where it is known. As the notice warns, a CHPOINT also loads
/// the elements that have one node only under pressure; it counts for zero at the others.
fn loaded_boundary(model: &Model, value: &gf::Pressure) -> Result<(Mesh, Option<NodeField>)> {
    let mut solid = Mesh::default();
    for zone in model.zones.iter().filter(|z| matches!(z.physics, Physics::Elastic | Physics::Porous)) {
        solid = solid.union(&Mesh::single((*zone.support).clone()));
    }
    let around = match solid.zones.first().map(|z| z.kind.dim()) {
        Some(3) => gibiane_mesh::envelope(&solid)?,
        Some(2) => gibiane_mesh::boundary(&solid)?,
        _ => return Err(Error::operand("PRES MASS sans maillage attend un modele MECANIQUE massif")),
    };
    let mut kept = Mesh::default();
    let mut completed = None;
    match value {
        gf::Pressure::Uniform(_) => {
            return Err(Error::operand(
                "PRES MASS : un FLOTTANT demande le maillage sur lequel il s'applique",
            ));
        }
        gf::Pressure::Field(f) => {
            let [(name, values)] = f.comps.as_slice() else {
                return Err(Error::operand("PRES : le CHPOINT de pression doit avoir une composante"));
            };
            // Known there, be it zero: the support tells what is loaded, not the values.
            kept = gibiane_mesh::select_elements(&around, |e| e.iter().any(|n| values.contains_key(n)));
            let all = kept.nodes().into_iter().map(|n| (n, values.get(&n).copied().unwrap_or(0.0)));
            completed = Some(NodeField::scalar(name, all.collect(), f.nature));
        }
        gf::Pressure::Elements(f) => {
            for zone in &around.zones {
                let mut conn = Vec::new();
                for e in zone.elements() {
                    if f.covers(e)? {
                        conn.extend_from_slice(e);
                    }
                }
                if !conn.is_empty() {
                    kept.zones.push(Zone::new(zone.kind, &zone.color, conn));
                }
            }
        }
    }
    if kept.element_count() == 0 {
        return Err(Error::operand("PRES : la pression ne touche pas le contour du modele"));
    }
    Ok((kept, completed))
}

/// Side to which `PRES 'COQU'` pushes: `'NORM'`, a vector, or `'POIN'` and a target.
fn shell_side(it: &Interp, args: &mut Args) -> Result<gf::Direction> {
    let target = match args.after("POIN")? {
        None => None,
        Some(Item { value: Value::Point(p), .. }) => Some(gf::Direction::Toward(it.nodes.xyz(p))),
        Some(item) => {
            return Err(Error::operand(format!("PRES : 'POIN' attend un POINT, pas {}", item.describe())));
        }
    };
    let normal = args.keyword(&["NORM"]).map(|_| gf::Direction::Normal);
    let vector = args.point().map(|p| gf::Direction::Along(it.nodes.xyz(p)));
    let mut given = [target, normal, vector].into_iter().flatten();
    // Without a word, the numbering of the elements: an extension of the notice.
    let side = given.next().unwrap_or(gf::Direction::Normal);
    if given.next().is_some() {
        return Err(Error::operand("PRES COQU : une seule direction parmi 'NORM', un vecteur et 'POIN'"));
    }
    Ok(side)
}

/// `PRES 'MASS' MO P (BORD) (CAR)` or `PRES 'COQU' MO P ('NORM' | VECTEUR | 'POIN' POINT)
/// (CAR)`, with a number, a CHPOINT or a MCHAML for `P`. A number needs `BORD`.
pub fn pressure(it: &mut Interp, args: &mut Args) -> Out {
    let kind = args
        .keyword(&["MASS", "COQU", "FISS", "TUYA", "SHB8"])
        .ok_or_else(|| args.missing("MOT (MASS ou COQU)"))?;
    if !matches!(kind, "MASS" | "COQU") {
        return Err(Error::unsupported(format!("PRES '{kind}' (MASS et COQU sont disponibles)")));
    }
    let model = args.need_model()?;
    let mut others = args.elem_fields();
    let inside = pressure_among(&mut others)?;
    let field = args.node_field();
    let elements = inside.as_deref().map(gf::ElementPressure::new).transpose()?;
    let value = match (&field, &elements) {
        (Some(_), Some(_)) => return Err(Error::operand("PRES : deux champs de pression")),
        (Some(f), None) => gf::Pressure::Field(f),
        (None, Some(f)) => gf::Pressure::Elements(f),
        (None, None) => gf::Pressure::Uniform(args.need_real()?),
    };
    let load = if kind == "MASS" {
        if let Some(word) = args.keyword(&["NORM", "POIN"]) {
            return Err(Error::operand(format!(
                "PRES MASS : '{word}' ne vaut que pour 'COQU', la pression pousse vers l'interieur"
            )));
        }
        let section = gf::merge(&others)?;
        let (boundary, completed) = match args.mesh() {
            Some(boundary) => ((*boundary).clone(), None),
            None => loaded_boundary(&model, &value)?,
        };
        let value = completed.as_ref().map_or(value, gf::Pressure::Field);
        gf::pressure(&it.nodes, &model, &section, &value, &boundary)?
    } else {
        // The pressure acts on the middle surface: the characteristics do not count.
        let side = shell_side(it, args)?;
        gf::shell_pressure(&it.nodes, &model, &value, side)?
    };
    Ok(vec![Value::NodeField(Rc::new(load))])
}

/// Fields given to one operator, told apart by their components.
#[derive(Default)]
struct States {
    stress: Option<Rc<ElemField>>,
    strain: Option<Rc<ElemField>>,
    variables: Option<Rc<ElemField>>,
    material: ElemField,
}

fn states(args: &mut Args) -> Result<States> {
    let mut out = States::default();
    let mut others = Vec::new();
    for field in args.elem_fields() {
        let names = field.component_names();
        let slot = if names.iter().any(|n| n == "EPSE") {
            &mut out.variables
        } else if !gf::is_strain_or_stress(&field) {
            others.push(field);
            continue;
        } else if names.iter().any(|n| ["EP", "GA", "RT"].contains(&n.get(..2).unwrap_or_default())) {
            &mut out.strain
        } else {
            &mut out.stress
        };
        if slot.replace(field).is_some() {
            return Err(Error::operand("deux MCHAML de meme nature"));
        }
    }
    out.material = gf::merge(&others)?;
    Ok(out)
}

fn stresses(args: &mut Args) -> Result<(Rc<Model>, Rc<ElemField>, States)> {
    let model = args.need_model()?;
    let mut states = states(args)?;
    let stress = states.stress.take().ok_or_else(|| Error::operand("on attend un MCHAML de contraintes"))?;
    Ok((model, stress, states))
}

/// `VMIS MO SIG (CAR)`
pub fn von_mises(_: &mut Interp, args: &mut Args) -> Out {
    let (model, stress, states) = stresses(args)?;
    elem_value(gf::von_mises(&model, &stress, &states.material)?)
}

/// `PRIN MO SIG`
pub fn principal(_: &mut Interp, args: &mut Args) -> Out {
    let (model, stress, _) = stresses(args)?;
    elem_value(gf::principal(&model, &stress)?)
}

/// `KSIG MO SIG (CAR)`
pub fn geometric_stiffness(it: &mut Interp, args: &mut Args) -> Out {
    let (model, stress, states) = stresses(args)?;
    matrix_value(gf::geometric_stiffness(&it.nodes, &model, &stress, &states.material)?)
}

/// `KTAN MO SIG (VARI) (DEFI) MAT`
pub fn tangent_stiffness(it: &mut Interp, args: &mut Args) -> Out {
    let (model, stress, states) = stresses(args)?;
    let (variables, strain) = (states.variables.as_deref(), states.strain.as_deref());
    matrix_value(gf::tangent_stiffness(&it.nodes, &model, &states.material, &stress, variables, strain)?)
}

/// `HOOK MO MAT`
pub fn hooke_matrix(_: &mut Interp, args: &mut Args) -> Out {
    let (model, material) = model_and_material(args)?;
    elem_value(gf::hooke_matrix(&model, &material)?)
}

/// `ZERO MO 'CONTRAIN'|'DEFORMAT'|'DEFINELA'|'VARINTER'`
pub fn zero(_: &mut Interp, args: &mut Args) -> Out {
    let model = args.need_model()?;
    let kind = short(&args.need_word()?);
    elem_value(gf::zero(&model, &kind)?)
}

/// `DIAG K`: field of the diagonal terms; `DIAG CHPO`: diagonal matrix;
/// `DIAG 'VALP' K`: eigenvalues and eigenvectors.
pub fn diagonal(it: &mut Interp, args: &mut Args) -> Out {
    if args.keyword(&["VALP"]).is_some() {
        return crate::ops::spectral::eigen(it, args);
    }
    if let Some(k) = args.stiffness() {
        return Ok(vec![Value::NodeField(Rc::new(gf::diagonal(&k)?))]);
    }
    matrix_value(gf::diagonal_matrix(&*args.need_node_field()?)?)
}

/// `DIAGNEG K`: number of negative eigenvalues, those of the multipliers aside.
pub fn negative_eigenvalues(it: &mut Interp, args: &mut Args) -> Out {
    let found = gf::inertia(&it.nodes, &*args.need_stiffness()?)?;
    if found.undetermined > 0 {
        it.warn(format!(
            "DIAGNEG : {} valeur(s) propre(s) nulle(s) a la precision des calculs, non comptee(s)",
            found.undetermined
        ));
    }
    let count = i64::try_from(found.negative).map_err(|_| Error::value("trop de valeurs propres"))?;
    Ok(vec![Value::Int(count)])
}

/// `LUMP M`, or `LUMP MO MAT` for the mass or capacity of a model.
pub fn lumped(it: &mut Interp, args: &mut Args) -> Out {
    if let Some(m) = args.stiffness() {
        return matrix_value(gf::lump(&m)?);
    }
    let (model, material) = model_and_material(args)?;
    let thermal = model.zones.iter().all(|z| z.physics.is_thermal());
    let matrix = if thermal { gf::capacity } else { gf::mass };
    matrix_value(gf::lump(&matrix(&it.nodes, &model, &material)?)?)
}

/// Sum over the nodes of the products of paired components.
fn paired_product(x: &NodeField, y: &NodeField, pairs: &[(String, String)]) -> f64 {
    let mut sum = 0.0;
    for (a, b) in pairs {
        if let (Some(a), Some(b)) = (x.comp(a), y.comp(b)) {
            sum += a.iter().filter_map(|(n, v)| b.get(n).map(|w| v * w)).sum::<f64>();
        }
    }
    sum
}

/// Pairs each component of `x` with the same one of `y`, or with its dual: the
/// product of a displacement and a force is a work.
pub fn work(x: &NodeField, y: &NodeField) -> f64 {
    let partner = |name: &String| {
        let own = Some(name.as_str()).filter(|n| y.comp(n).is_some());
        own.or_else(|| dual_of(name)).or_else(|| primal_of(name)).map(|p| (name.clone(), p.to_owned()))
    };
    let pairs: Vec<_> = x.comps.iter().filter_map(|c| partner(&c.0)).collect();
    paired_product(x, y, &pairs)
}

/// `XTX CHPO`
pub fn scalar_square(_: &mut Interp, args: &mut Args) -> Out {
    let x = args.need_node_field()?;
    let sum = x.comps.iter().flat_map(|c| c.1.values()).map(|v| v * v).sum();
    Ok(vec![Value::real(sum)])
}

/// `XTY CHPO1 CHPO2 (LMOT1 LMOT2)`
pub fn scalar_product(_: &mut Interp, args: &mut Args) -> Out {
    let (x, y) = (args.need_node_field()?, args.need_node_field()?);
    let Some(first) = args.words() else {
        return Ok(vec![Value::real(work(&x, &y))]);
    };
    let second = args.need_words()?;
    if first.len() != second.len() {
        return Err(Error::value("XTY : LISTMOTS de longueurs differentes"));
    }
    let clean = |w: &String| w.trim_end().to_owned();
    let pairs: Vec<_> = first.iter().zip(second.iter()).map(|(a, b)| (clean(a), clean(b))).collect();
    Ok(vec![Value::real(paired_product(&x, &y, &pairs))])
}

/// Absolute temperature of the zero of the Celsius scale.
pub const CELSIUS: f64 = 273.15;

/// `H Q = RAYO MO MAT T (TE) ('CELSIUS')`: exchange matrix and load that a
/// radiating boundary amounts to at the temperature `T`.
pub fn radiation(it: &mut Interp, args: &mut Args) -> Out {
    let zero = if args.keyword(&["CELS"]).is_some() { CELSIUS } else { 0.0 };
    let (model, material) = model_and_material(args)?;
    let temperature = args.need_node_field()?;
    let field = args.node_field();
    let outside = match (&field, args.real()) {
        (Some(f), _) => gf::Outside::Field(f),
        (None, Some(t)) => gf::Outside::Uniform(t),
        (None, None) => gf::Outside::Material,
    };
    let r = gf::radiation(&it.nodes, &model, &material, &temperature, &outside, zero)?;
    Ok(vec![Value::Stiffness(Rc::new(r.secant)), Value::NodeField(Rc::new(r.secant_load))])
}

/// Solver a word or a `TYPINV` stands for; `None` is the direct one.
fn method(name: &str) -> Result<Option<gf::Method>> {
    Ok(match short(name).as_str() {
        "DIRE" | "CROU" | "1" => None,
        "GRAD" | "GC" | "CG" | "PCG" | "2" => Some(gf::Method::ConjugateGradient),
        "BICG" | "3" => Some(gf::Method::BiCgStab),
        "GMRE" | "5" => Some(gf::Method::Gmres),
        "AUTO" => Some(gf::Method::Automatic),
        other => return Err(Error::unsupported(format!("KRES : methode {other}"))),
    })
}

/// `KRES K F ('TYPI' TABLE) ('CLIM' CHPO) (methode) ('PRECISION' eps) ('NITMAX' n)`
pub fn krylov(it: &mut Interp, args: &mut Args) -> Out {
    let mut matrix = args.need_stiffness()?;
    let mut options = gf::Iterative::default();
    let mut chosen = Some(gf::Method::Automatic);
    let imposed = args.after("CLIM")?;
    let source = args.after("SOUR")?;
    let settings = args.after("TYPI")?.map(|i| i.value).or_else(|| args.table().map(Value::Table));
    match settings {
        None => {}
        Some(Value::Table(t)) => {
            let t = Settings(t);
            if let Some(kind) = t.real(it, "TYPINV")? {
                chosen = method(&kind.to_string())?;
            }
            if let Some(name) = t.read(it, "METHODE", "MOT", |v| match v {
                Value::Word(w) => Some(w.to_string()),
                _ => None,
            })? {
                chosen = method(&name)?;
            }
            for name in ["RESID", "PRECISION"] {
                options.tolerance = t.real(it, name)?.unwrap_or(options.tolerance);
            }
            options.max_iterations = t.real(it, "NITMAX")?.map(iterations).transpose()?;
            if t.get(it, "PRECOND")?.is_some() {
                it.warn("KRES : PRECOND ignore, le preconditionneur est diagonal");
            }
        }
        Some(_) => return Err(Error::operand("TYPI attend une TABLE")),
    }
    if let Some(precision) = args.real_after("PREC")? {
        options.tolerance = precision;
    }
    if let Some(n) = args.real_after("NITM")? {
        options.max_iterations = Some(iterations(n)?);
    }
    if let Some(name) = args.word() {
        chosen = method(&name)?;
    }
    let mut load = match source.as_ref().map(|s| (&s.value, number(s))) {
        Some((Value::NodeField(f), _)) => f.clone(),
        Some(_) => return Err(Error::operand("SOUR attend un CHPOINT")),
        None if imposed.is_some() => args.node_field().unwrap_or_default(),
        None => args.need_node_field()?,
    };
    match imposed.map(|i| i.value) {
        None => {}
        Some(Value::NodeField(values)) => {
            let (blocked, forces) = imposed_values(it, &values)?;
            let mut whole = (*matrix).clone();
            whole.blocks.extend(blocked);
            matrix = Rc::new(whole);
            load = Rc::new(load.add_scaled(&forces, 1.0));
        }
        Some(_) => return Err(Error::operand("CLIM attend un CHPOINT")),
    }
    let solution = match chosen {
        None => gf::solve(&it.nodes, &matrix, &[&load], false)?,
        Some(method) => {
            gf::solve_iterative(&it.nodes, &matrix, &[&load], gf::Iterative { method, ..options }, false)?.0
        }
    };
    Ok(solution.into_iter().map(|u| Value::NodeField(Rc::new(u))).collect())
}

fn iterations(n: f64) -> Result<usize> {
    if n >= 1.0 && n.fract() == 0.0 && n < 1e9 {
        Ok(n as usize)
    } else {
        Err(Error::value(format!("nombre d'iterations incorrect : {n}")))
    }
}

type Blocks = Vec<Rc<gibiane_core::StiffBlock>>;

/// Conditions that give the unknowns the values of a field.
fn imposed_values(it: &mut Interp, values: &NodeField) -> Result<(Blocks, NodeField)> {
    let mut load = NodeField::new(gibiane_core::Nature::Discrete);
    let mut blocks = Vec::new();
    for (name, at) in &values.comps {
        let name =
            primal_name(name).ok_or_else(|| Error::value(format!("inconnue non reconnue : {name}")))?;
        let support: Vec<_> = at.keys().copied().collect();
        let blocked = gf::block(&mut it.nodes, &[name], &support)?;
        let mut one = NodeField::new(gibiane_core::Nature::Diffuse);
        one.comps.push((name.to_owned(), at.clone()));
        load = load.add_scaled(&gf::impose(&blocked, gf::ImposedValue::Field(&one))?, 1.0);
        blocks.extend(blocked.blocks);
    }
    Ok((blocks, load))
}
