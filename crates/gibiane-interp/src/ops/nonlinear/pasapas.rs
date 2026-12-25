//! `PASAPAS`: step-by-step conduction, diffusion, statics and dynamics driven by a table.
//!
//! A `POREUX` model consolidates: displacements and pore pressures are solved
//! together, and both are in `DEPLACEMENTS`.
//!
//! The concentrations of a `DIFFUSION` model depend on nothing else: they may be
//! computed beside temperatures, but not with a structure.
//!
//! At each step the temperatures come first, then the structure they expand.
//!
//! In statics the first state (rank 0) balances the loads, imposed values and
//! temperatures of the first time, unless `DEPLACEMENTS . 0` is given.
//!
//! `DYN_NL` runs the same steps as a nonlinear transient of a structure: it
//! follows the impacts on unilateral bounds and returns the energies.

use super::operators::CELSIUS;
use super::{Histories, Settings, absent};
use crate::args::{Args, Item};
use crate::eval::Interp;
use crate::ops::fem::{Out, model_error, table, word};
use crate::ops::objects::FOLLOWERS;
use gibiane_core::matrix::MULTIPLIER_DUAL;
use gibiane_core::{
    ElemField, Error, Key, Load, Model, ModelZone, NodeField, NodeStore, Physics, Result, Species, Stiffness,
    Value,
};
use gibiane_fem as gf;
use std::rc::Rc;

/// Loads on the structure, on the thermal domain, and outside temperatures.
const MECHANICAL: &[&str] = &["MECA", "DIMP"];
const THERMAL: &[&str] = &["TIMP", "FLUX", "Q"];
/// Imposed concentrations, and what enters a domain where species diffuse. The
/// latter may also take the name that `INCO` gives to the dual.
const DIFFUSION: &[&str] = &["CIMP", "QCO"];
/// Loads of a consolidation. `FLUX` holds flow rates `FP` that enter at nodes.
const POROUS: &[&str] = &["MECA", "DIMP", "FLUX"];
const OUTSIDE: &[&str] = &["TE", "TECO", "TERA"];

const RESULTS: &[&str] = &[
    "TEMPS",
    "TEMPERATURES",
    "REACTIONS_THERMIQUES",
    "CONCENTRATIONS",
    "REACTIONS_DIFFUSIONS",
    "DEPLACEMENTS",
    "CONTRAINTES",
    "DEFORMATIONS_INELASTIQUES",
    "VARIABLES_INTERNES",
    "REACTIONS",
    "VITESSES",
    "ACCELERATIONS",
];
const SETTINGS: &[&str] = &[
    "SOUSTYPE",
    "MODELE",
    "CARACTERISTIQUES",
    "BLOCAGES_MECANIQUES",
    "BLOCAGES_THERMIQUES",
    "BLOCAGES_DIFFUSIONS",
    "CHARGEMENT",
    "TEMPS_CALCULES",
    "TEMPS_SAUVES",
    "DYNAMIQUE",
    "AMORTISSEMENT",
    "NEWMARK_BETA",
    "NEWMARK_GAMMA",
    "HHT_ALPHA",
    "GRANDS_DEPLACEMENTS",
    "PRECISION",
    "RELAXATION_THETA",
    "CELSIUS",
    "TALPHA_REFERENCE",
    "PROCEDURE_PERSO1",
    "ESTIMATION",
];
/// Settings that only `DYN_NL` reads.
const DYNAMIC: &[&str] = &["DEPLACEMENT_INITIAL", "VITESSE_INITIALE", "RESTITUTION"];

pub fn pasapas(it: &mut Interp, args: &mut Args) -> Out {
    let settings = Settings(args.need_table()?);
    drive(it, &settings, None)
}

/// `DYN_NL table`: `PASAPAS` in dynamics for a structure, with `DYNAMIQUE`
/// implied, `DEPLACEMENT_INITIAL`, `VITESSE_INITIALE` and `RESTITUTION` (1, an
/// elastic impact, when left out).
pub fn dyn_nl(it: &mut Interp, args: &mut Args) -> Out {
    let settings = Settings(args.need_table()?);
    if settings.get(it, "DYNAMIQUE")?.is_some() && !settings.logical(it, "DYNAMIQUE")? {
        return Err(Error::operand("DYN_NL est une analyse dynamique : DYNAMIQUE ne peut pas etre FAUX"));
    }
    if settings.get(it, "BLOCAGES_THERMIQUES")?.is_some() || settings.get(it, "TEMPERATURES")?.is_some() {
        return Err(Error::unsupported("DYN_NL : thermique (utiliser PASAPAS)"));
    }
    let model = settings.model(it, "MODELE")?.ok_or_else(|| absent("MODELE"))?;
    if model.zones.iter().any(|z| z.physics.is_thermal()) {
        return Err(Error::unsupported("DYN_NL : modele thermique (utiliser PASAPAS)"));
    }
    if model.zones.iter().any(|z| z.physics.species().is_some()) {
        return Err(Error::unsupported("DYN_NL : modele DIFFUSION (utiliser PASAPAS)"));
    }
    if model.zones.iter().any(|z| z.physics == Physics::Porous) {
        return Err(Error::unsupported("DYN_NL : modele POREUX (utiliser PASAPAS)"));
    }
    let material = settings.elem_field(it, "CARACTERISTIQUES")?.ok_or_else(|| absent("CARACTERISTIQUES"))?;
    positive_masses(&material)?;
    let restitution = settings.real(it, "RESTITUTION")?.unwrap_or(1.0);
    drive(it, &settings, Some(restitution))
}

/// A mass that is null or negative gives no motion, damped or not.
fn positive_masses(material: &ElemField) -> Result<()> {
    let densities: Vec<f64> =
        material.zones.iter().filter_map(|z| z.comp("RHO")).flatten().copied().collect();
    if densities.is_empty() {
        return Err(Error::operand("DYN_NL : le materiau doit donner RHO"));
    }
    if densities.iter().any(|r| !(r.is_finite() && *r > 0.0)) {
        return Err(Error::value("DYN_NL : RHO doit etre strictement positif"));
    }
    Ok(())
}

/// `restitution` is that of `DYN_NL`, absent for `PASAPAS`.
fn drive(it: &mut Interp, settings: &Settings, restitution: Option<f64>) -> Out {
    let dynamic = restitution.is_some();
    let name = if dynamic { "DYN_NL" } else { "PASAPAS" };
    // Only `DYN_NL` writes `ENERGIES`: for `PASAPAS` it stays the user's.
    let written: Vec<&str> = RESULTS.iter().copied().chain(dynamic.then_some("ENERGIES")).collect();
    for key in settings.0.borrow().keys() {
        if let Key::Word(key) = key
            && !SETTINGS.contains(&key.as_str())
            && !written.contains(&key.as_str())
            && !(dynamic && DYNAMIC.contains(&key.as_str()))
        {
            it.warn(format!("{name} : indice {key} ignore"));
        }
    }
    let hook = match settings.logical(it, "PROCEDURE_PERSO1")? {
        false => None,
        true => match it.lookup("PERSO1") {
            Some(Value::Procedure(p)) => Some(p.clone()),
            _ => return Err(Error::operand("PROCEDURE_PERSO1 : la procedure PERSO1 n'est pas definie")),
        },
    };
    let start = first_time(it, settings)?;
    let (times, saved) = times(it, settings, start)?;
    let mut analysis = Analysis::new(it, settings, start, restitution)?;
    let first = analysis.results(&it.nodes, start)?;
    for name in &written {
        let kept = first.iter().any(|r| r.0 == *name);
        let old = settings.table(it, name)?;
        match old {
            Some(t) if kept => t.0.borrow_mut().clear(),
            _ if kept => {
                settings.0.borrow_mut().insert(word(name), Interp::new_table());
            }
            _ => {}
        }
    }
    let mut rank = 0;
    store(it, settings, rank, first)?;
    for time in times {
        analysis.advance(&it.nodes, time)?;
        let results = analysis.results(&it.nodes, time)?;
        if hook.is_some() {
            let estimation = results.iter().map(|(name, v)| (word(name), v.clone()));
            settings.0.borrow_mut().insert(word("ESTIMATION"), table(estimation));
        }
        if saved.as_ref().is_none_or(|s| s.iter().any(|t| same_time(*t, time))) {
            rank += 1;
            store(it, settings, rank, results)?;
        }
        if let Some(procedure) = &hook {
            let item = Item::computed(Value::Table(settings.0.clone()));
            it.call(procedure, &mut Args { items: vec![item], split: 0 })?;
            if it.finished {
                return Ok(Vec::new());
            }
            // The procedure may have changed what comes next.
            analysis.loads = match analysis.porous {
                Some(_) => histories(it, settings, POROUS)?,
                None => loads(
                    it,
                    settings,
                    analysis.heat.is_some(),
                    analysis.mechanics.is_some(),
                    analysis.diffusion.as_ref().map_or(&[], |d| &d.species),
                )?,
            };
        }
    }
    Ok(Vec::new())
}

type Results = Vec<(&'static str, Value)>;

fn store(it: &Interp, settings: &Settings, rank: i64, results: Results) -> Result<()> {
    for (name, value) in results {
        let holder = settings.table(it, name)?.ok_or_else(|| absent(name))?;
        holder.0.borrow_mut().insert(Key::Int(rank), value);
    }
    Ok(())
}

fn same_time(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * a.abs().max(b.abs())
}

fn first_time(it: &Interp, settings: &Settings) -> Result<f64> {
    let Some(times) = settings.table(it, "TEMPS")? else { return Ok(0.0) };
    if times.0.borrow().len() > 1 {
        return Err(Error::unsupported("reprise d'un calcul PASAPAS : partir d'une TABLE sans resultats"));
    }
    match settings.initial(it, "TEMPS")? {
        None => Ok(0.0),
        Some(Value::Real(t)) => Ok(t.value()),
        Some(Value::Int(t)) => Ok(t as f64),
        Some(_) => Err(Error::operand("TEMPS . 0 doit etre un FLOTTANT")),
    }
}

type Times = (Vec<f64>, Option<Rc<Vec<f64>>>);

/// Times to compute after the first one, and those to keep if not all.
fn times(it: &Interp, settings: &Settings, start: f64) -> Result<Times> {
    let asked = settings.reals(it, "TEMPS_CALCULES")?.ok_or_else(|| absent("TEMPS_CALCULES"))?;
    if asked.iter().any(|t| !t.is_finite()) || asked.windows(2).any(|t| t[0] >= t[1]) {
        return Err(Error::value("TEMPS_CALCULES doit etre strictement croissant"));
    }
    let saved = settings.reals(it, "TEMPS_SAUVES")?;
    let mut all = asked.to_vec();
    all.extend(saved.iter().flat_map(|s| s.iter().copied()));
    all.retain(|t| *t > start && !same_time(*t, start));
    all.sort_by(f64::total_cmp);
    all.dedup_by(|a, b| same_time(*a, *b));
    if all.is_empty() {
        return Err(Error::value(format!("TEMPS_CALCULES : aucun temps apres {start:E}")));
    }
    Ok((all, saved))
}

fn loads(
    it: &Interp,
    settings: &Settings,
    thermal: bool,
    mechanical: bool,
    species: &[Species],
) -> Result<Histories> {
    let mut known = Vec::new();
    if thermal {
        known.extend(THERMAL.iter().chain(OUTSIDE));
    } else if mechanical {
        // Known temperatures, which the structure undergoes.
        known.push("T");
    }
    if !species.is_empty() {
        known.extend(DIFFUSION.iter().copied().chain(species.iter().map(|s| s.dual)));
    }
    if mechanical {
        known.extend(MECHANICAL);
        known.extend(FOLLOWERS);
    }
    let Some(given) = settings.loading(it, "CHARGEMENT")? else { return Ok(Histories::default()) };
    for load in given.iter() {
        if !species.is_empty() {
            check_diffusion_load(load, species)?;
        }
    }
    let mut out = Histories::new(&given, &known)?;
    for (load, history) in given.iter().zip(&mut out.0) {
        if FOLLOWERS.contains(&load.name.as_str()) {
            history.follower = Some(Rc::new(follower(it, settings, load)?));
        }
    }
    on_the_structure(it, settings, &given)?;
    Ok(out)
}

/// Refuses a load of a species that holds anything but its own component: it
/// would act on another species, or be lost. `QCO` also names what enters the
/// only species of a model, whatever its dual.
fn check_diffusion_load(load: &Load, species: &[Species]) -> Result<()> {
    let name = load.name.as_str();
    let expected = match (name, species.iter().find(|s| s.dual == name), species) {
        ("CIMP", ..) => MULTIPLIER_DUAL,
        (_, Some(own), _) => own.dual,
        ("QCO", None, [only]) => only.dual,
        ("QCO", None, _) => {
            return Err(Error::operand(
                "CHARGEMENT QCO : plusieurs especes, nommer le chargement comme la duale de la sienne",
            ));
        }
        _ => return Ok(()),
    };
    let given = &load.field.comps;
    match given.iter().find(|c| c.0 != expected) {
        Some((other, _)) => Err(Error::operand(format!(
            "CHARGEMENT {name} : composante {other} inattendue, {expected} attendue"
        ))),
        None if given.is_empty() => {
            Err(Error::operand(format!("CHARGEMENT {name} : composante {expected} absente")))
        }
        None => Ok(()),
    }
}

/// A `LIBRE` load stays where it is in space. In small displacements, on the
/// nodes of the structure, it is the nodal load itself. In large displacements,
/// or elsewhere, it would have to be projected onto the structure as it moves,
/// which is not done. Imposed values stand on multipliers, which are nowhere
/// in space: only their blockings say where they act.
fn on_the_structure(it: &Interp, settings: &Settings, loads: &[Load]) -> Result<()> {
    if !loads.iter().any(|l| l.libre) {
        return Ok(());
    }
    if settings.logical(it, "GRANDS_DEPLACEMENTS")? {
        return Err(Error::unsupported(
            "CHARGEMENT LIBRE avec GRANDS_DEPLACEMENTS NON DISPONIBLE : la projection sur la \
             configuration deformee n'est pas faite",
        ));
    }
    let model = settings.model(it, "MODELE")?.ok_or_else(|| absent("MODELE"))?;
    let nodes: std::collections::HashSet<_> =
        model.zones.iter().flat_map(|z| z.nodes().map(|n| it.nodes.canonical(n))).collect();
    let off = |l: &&Load| {
        let placed = l.field.comps.iter().filter(|c| c.0 != MULTIPLIER_DUAL);
        l.libre && placed.flat_map(|c| c.1.keys()).any(|&n| !nodes.contains(&it.nodes.canonical(n)))
    };
    match loads.iter().find(off) {
        Some(load) => Err(Error::unsupported(format!(
            "CHARGEMENT {} LIBRE hors des noeuds du modele NON DISPONIBLE",
            load.name
        ))),
        None => Ok(()),
    }
}

fn follower(it: &Interp, settings: &Settings, load: &Load) -> Result<gf::Follower> {
    let name = &load.name;
    if !settings.logical(it, "GRANDS_DEPLACEMENTS")? {
        return Err(Error::operand(format!(
            "CHARGEMENT {name} : un chargement suiveur demande GRANDS_DEPLACEMENTS = VRAI"
        )));
    }
    if settings.logical(it, "DYNAMIQUE")? {
        return Err(Error::unsupported(format!("CHARGEMENT {name} (suiveur) avec DYNAMIQUE")));
    }
    let support = load.follows.as_ref().ok_or_else(|| {
        Error::operand(format!("CHARGEMENT {name} sans le MAILLAGE suivi : le creer avec CHAR '{name}'"))
    })?;
    let model = settings.model(it, "MODELE")?.ok_or_else(|| absent("MODELE"))?;
    if name == "FSUI" {
        return gf::Follower::forces(&it.nodes, &model, &load.field, support);
    }
    let material = settings.elem_field(it, "CARACTERISTIQUES")?.ok_or_else(|| absent("CARACTERISTIQUES"))?;
    gf::Follower::pressure(&it.nodes, &model, &material, &load.field, support)
}

/// The loads of `CHARGEMENT`, whose names must be `known`.
fn histories(it: &Interp, settings: &Settings, known: &[&str]) -> Result<Histories> {
    settings
        .loading(it, "CHARGEMENT")?
        .map_or_else(|| Ok(Histories::default()), |l| Histories::new(&l, known))
}

struct Analysis {
    loads: Histories,
    heat: Option<Conduction>,
    diffusion: Option<Diffusion>,
    mechanics: Option<(gf::Mechanics, gf::State)>,
    expansion: Option<Expansion>,
    /// `TEMPERATURES . 0` of a structure without thermal model: its temperature
    /// at every time unless `CHARGEMENT 'T'` gives one.
    constant: Option<NodeField>,
    /// The mechanical material, when its tables follow the temperature.
    variable: Option<Variable>,
    porous: Option<(gf::Consolidation, gf::PorousState)>,
    /// Restitution of `DYN_NL`.
    restitution: Option<f64>,
}

struct Conduction {
    solver: gf::Heat,
    blocked: Stiffness,
    state: gf::HeatState,
}

struct Diffusion {
    species: Vec<Species>,
    solver: gf::Heat,
    blocked: Stiffness,
    state: gf::HeatState,
}

/// The zones that expand, and the temperature at which they have no strain.
struct Expansion {
    model: Model,
    material: ElemField,
    reference: Reference,
}

enum Reference {
    Uniform(f64),
    Field(NodeField),
}

/// A material whose tables are read at the temperature of each time.
struct Variable {
    model: Model,
    material: ElemField,
}

impl Variable {
    fn at(&self, temperature: Option<&NodeField>) -> Result<ElemField> {
        let t = temperature.ok_or_else(|| absent("TEMPERATURES . 0"))?;
        covers(t, "T", &self.mechanical(), "la temperature")?;
        gf::at_temperature(&self.model, &self.material, gf::Temperature::Nodes(t), false)
    }

    fn mechanical(&self) -> Model {
        Model { zones: self.model.zones.iter().filter(|z| !z.physics.is_scalar()).cloned().collect() }
    }
}

impl Expansion {
    fn new(model: &Model, material: &ElemField, reference: Reference) -> Result<Option<Self>> {
        let expands = |z: &&gibiane_core::ModelZone| {
            let own = material.zones.iter().filter(|f| f.support.same_support(&z.support));
            let expanding = |f: &gibiane_core::FieldZone| {
                f.comps.iter().any(|c| c.0.starts_with("ALP")) || f.curve("ALPH").is_some()
            };
            !z.physics.is_scalar() && own.into_iter().any(expanding)
        };
        let model = Model { zones: model.zones.iter().filter(expands).cloned().collect() };
        // `TALP` cancels out between two temperatures for a constant expansion;
        // `TREF` would move the stress-free state.
        if !model.zones.is_empty() && material.zones.iter().any(|z| z.comp("TREF").is_some()) {
            return Err(Error::unsupported(
                "PASAPAS : TREF du materiau (donner la temperature de reference par TALPHA_REFERENCE)",
            ));
        }
        if let Reference::Field(f) = &reference {
            covers(f, "T", &model, "la temperature de reference")?;
        }
        Ok((!model.zones.is_empty()).then(|| Self { model, material: material.clone(), reference }))
    }

    fn strain(&self, temperature: &NodeField) -> Result<ElemField> {
        if gf::law_follows(&self.model, &self.material, "ALPH") {
            return self.secant_strain(temperature);
        }
        match &self.reference {
            Reference::Uniform(t) => {
                let temperature = gf::Temperature::Nodes(temperature);
                gf::thermal_strain(&self.model, &self.material, temperature, Some(*t))
            }
            Reference::Field(f) => {
                covers(temperature, "T", &self.model, "la temperature")?;
                let rise = temperature.add_scaled(f, -1.0);
                gf::thermal_strain(&self.model, &self.material, gf::Temperature::Nodes(&rise), Some(0.0))
            }
        }
    }
}

impl Expansion {
    /// Secant coefficients from `TALP`, or from the stress-free temperature
    /// without it: `a(T) (T - TALP) - a(TREF) (TREF - TALP)`.
    fn secant_strain(&self, temperature: &NodeField) -> Result<ElemField> {
        covers(temperature, "T", &self.model, "la temperature")?;
        let free = match &self.reference {
            Reference::Field(f) => f.clone(),
            Reference::Uniform(t) => {
                let nodes = self.model.zones.iter().flat_map(|z| z.support.conn.iter());
                NodeField::scalar("T", nodes.map(|&n| (n, *t)).collect(), temperature.nature)
            }
        };
        let at =
            |t: &NodeField| gf::at_temperature(&self.model, &self.material, gf::Temperature::Nodes(t), false);
        let (now, then) = (at(temperature)?, at(&free)?);
        let mut out = ElemField { zones: Vec::new(), subtype: "DEFORMATIONS".into() };
        for zone in &self.model.zones {
            let one = Model { zones: vec![zone.clone()] };
            let strain = |material: &ElemField, t: &NodeField, from: Option<f64>| {
                gf::thermal_strain(&one, material, gf::Temperature::Nodes(t), from)
            };
            let given = self
                .material
                .zones
                .iter()
                .any(|f| f.support.same_support(&zone.support) && f.comp("TALP").is_some());
            let part = if given {
                let before = strain(&then, &free, None)?;
                strain(&now, temperature, None)?.combine(&before, |a, b| Ok(a - b), |b| -b)?
            } else {
                let rise = temperature.add_scaled(&free, -1.0);
                strain(&now, &rise, Some(0.0))?
            };
            out.zones.extend(part.zones);
        }
        Ok(out)
    }
}

/// Refuses a temperature or a concentration that some nodes of the model lack.
fn covers(field: &NodeField, name: &str, model: &Model, what: &str) -> Result<()> {
    let values = field.comp(name);
    let mut nodes = model.zones.iter().flat_map(|z| z.support.conn.iter());
    if nodes.all(|n| values.is_some_and(|v| v.contains_key(n))) {
        Ok(())
    } else {
        Err(Error::operand(format!("PASAPAS : {what} ne donne pas {name} sur tout le modele")))
    }
}

impl Analysis {
    fn new(it: &mut Interp, settings: &Settings, start: f64, restitution: Option<f64>) -> Result<Self> {
        for name in ["CONTRAINTES", "DEFORMATIONS_INELASTIQUES", "VARIABLES_INTERNES"] {
            if settings.initial(it, name)?.is_some() {
                return Err(Error::unsupported(format!("PASAPAS : etat initial {name} . 0")));
            }
        }
        let model = settings.model(it, "MODELE")?.ok_or_else(|| absent("MODELE"))?;
        let material =
            settings.elem_field(it, "CARACTERISTIQUES")?.ok_or_else(|| absent("CARACTERISTIQUES"))?;
        if model.zones.iter().any(|z| z.physics == Physics::Porous) {
            return Self::new_porous(it, settings, &model, &material, start);
        }
        let thermal = model.zones.iter().any(|z| z.physics.is_thermal());
        let mechanical = model.zones.iter().any(|z| !z.physics.is_scalar());
        // `K` and `C` of `MATE` name a parameter of each.
        let shared = |z: &ModelZone| {
            z.behaviour.time_law() == Some("VISCOPLASTIQUE")
                && model.zones.iter().any(|t| t.physics.is_thermal() && t.support.same_support(&z.support))
        };
        if model.zones.iter().any(shared) {
            return Err(Error::unsupported(
                "PASAPAS : VISCOPLASTIQUE et THERMIQUE sur le meme maillage (K et C y sont ambigus), \
                 donner les temperatures par CHARGEMENT",
            ));
        }
        let mut species: Vec<Species> = Vec::new();
        for one in model.zones.iter().filter_map(|z| z.physics.species()) {
            if !species.contains(&one) {
                species.push(one);
            }
        }
        if mechanical && !species.is_empty() {
            return Err(Error::unsupported("PASAPAS : DIFFUSION couplee a la MECANIQUE"));
        }
        if species.is_empty() && settings.stiffness(it, "BLOCAGES_DIFFUSIONS")?.is_some() {
            return Err(Error::operand("PASAPAS : BLOCAGES_DIFFUSIONS sans modele DIFFUSION"));
        }
        let precision = settings.real(it, "PRECISION")?.unwrap_or(1e-6);
        if !(precision > 0.0 && precision < 1.0) {
            return Err(Error::value(format!("PRECISION {precision} hors de ]0, 1[")));
        }
        let mut out = Self {
            loads: loads(it, settings, thermal, mechanical, &species)?,
            heat: None,
            diffusion: None,
            mechanics: None,
            expansion: None,
            constant: None,
            variable: None,
            porous: None,
            restitution,
        };
        let mut temperature = settings.initial_field(it, "TEMPERATURES")?;
        // `TEMPERATURES . 0` wins over `TINI` of the thermal materials.
        if thermal && temperature.is_none() {
            temperature = gf::initial_temperature(&model, &material)?.map(Rc::new);
        }
        if thermal {
            out.heat = Some(out.new_heat(it, settings, &model, &material, temperature.as_deref(), start)?);
        }
        if !species.is_empty() {
            out.diffusion = Some(out.new_diffusion(it, settings, &model, &material, species, start)?);
        }
        if mechanical {
            if !thermal {
                out.constant = temperature.as_deref().cloned();
            }
            let first = out.temperature(start, None);
            if gf::follows_temperature(&model, &material) {
                if first.is_none() {
                    return Err(Error::operand(
                        "PASAPAS : materiau variable avec la temperature, mais aucune temperature \
                         (MODELE THERMIQUE, CHARGEMENT 'T' ou TEMPERATURES . 0)",
                    ));
                }
                out.variable = Some(Variable { model: (*model).clone(), material: (*material).clone() });
            }
            let given = settings.read(it, "TALPHA_REFERENCE", "FLOTTANT ou CHPOINT", |v| match v {
                Value::Int(t) => Some(Reference::Uniform(*t as f64)),
                Value::Real(t) => Some(Reference::Uniform(t.value())),
                Value::NodeField(f) => Some(Reference::Field((**f).clone())),
                _ => None,
            })?;
            let initial = temperature.as_deref().cloned().or_else(|| first.clone());
            if let Some(reference) = given.or(initial.map(Reference::Field)).filter(|_| first.is_some()) {
                out.expansion = Expansion::new(&model, &material, reference)?;
            }
            out.mechanics = Some(out.new_mechanics(it, settings, &model, &material, precision, start)?);
        }
        if out.heat.is_none() && out.mechanics.is_none() && out.diffusion.is_none() {
            return Err(model_error("MODELE vide"));
        }
        Ok(out)
    }

    fn new_porous(
        it: &Interp,
        settings: &Settings,
        model: &Model,
        material: &ElemField,
        start: f64,
    ) -> Result<Self> {
        for name in ["DYNAMIQUE", "GRANDS_DEPLACEMENTS"] {
            if settings.logical(it, name)? {
                return Err(Error::unsupported(format!("PASAPAS : {name} d'un modele POREUX")));
            }
        }
        if settings.stiffness(it, "BLOCAGES_THERMIQUES")?.is_some() {
            return Err(Error::operand("PASAPAS : mettre les blocages de P dans BLOCAGES_MECANIQUES"));
        }
        let loads = histories(it, settings, POROUS)?;
        let blocked = settings.stiffness(it, "BLOCAGES_MECANIQUES")?;
        let blocked = blocked.as_deref().cloned().unwrap_or_default();
        let theta = settings.real(it, "RELAXATION_THETA")?.unwrap_or(1.0);
        let porous = gf::Consolidation::new(&it.nodes, model, material.clone(), blocked, theta)?;
        let given = settings.initial_field(it, "DEPLACEMENTS")?;
        let load = loads.at(POROUS, start).unwrap_or_default();
        let state = porous.start(&it.nodes, start, given.as_deref(), &load)?;
        let porous = Some((porous, state));
        Ok(Self {
            loads,
            heat: None,
            diffusion: None,
            mechanics: None,
            expansion: None,
            constant: None,
            variable: None,
            porous,
            restitution: None,
        })
    }

    fn new_heat(
        &self,
        it: &mut Interp,
        settings: &Settings,
        model: &Model,
        material: &ElemField,
        initial: Option<&NodeField>,
        start: f64,
    ) -> Result<Conduction> {
        let options = gf::HeatOptions {
            theta: settings.real(it, "RELAXATION_THETA")?.unwrap_or(1.0),
            zero: if settings.logical(it, "CELSIUS")? { CELSIUS } else { 0.0 },
            // The matrices are cheap to reuse: no reason to stop early.
            precision: settings.real(it, "PRECISION")?.unwrap_or(1e-6).min(1e-8),
        };
        let blocked = settings.stiffness(it, "BLOCAGES_THERMIQUES")?;
        let blocked = blocked.as_deref().cloned().unwrap_or_default();
        let heat = gf::Heat::new(&it.nodes, model, material.clone(), blocked.clone(), &options)?;
        if heat.changes_phase() {
            it.warn("PASAPAS : QLAT lue par unite de masse (J/kg), convention non verifiee avec Cast3M");
        }
        if heat.stores_variable_density() {
            it.warn("PASAPAS : RHO(T) stocke RHO(T) C dT a volume fixe, convention non verifiee avec Cast3M");
        }
        let zones = model.zones.iter().filter(|z| z.physics.is_thermal()).cloned().collect();
        let initial = match initial {
            Some(t) => {
                covers(t, "T", &Model { zones }, "TEMPERATURES . 0")?;
                t.clone()
            }
            None if heat.is_transient() => return Err(absent("TEMPERATURES . 0")),
            None => NodeField::default(),
        };
        let state = heat.start(&it.nodes, start, &initial, &self.supply(start))?;
        Ok(Conduction { solver: heat, blocked, state })
    }

    fn new_diffusion(
        &self,
        it: &Interp,
        settings: &Settings,
        model: &Model,
        material: &ElemField,
        species: Vec<Species>,
        start: f64,
    ) -> Result<Diffusion> {
        let options = gf::HeatOptions {
            theta: settings.real(it, "RELAXATION_THETA")?.unwrap_or(1.0),
            zero: 0.0,
            precision: settings.real(it, "PRECISION")?.unwrap_or(1e-6).min(1e-8),
        };
        let blocked = settings.stiffness(it, "BLOCAGES_DIFFUSIONS")?;
        let blocked = blocked.as_deref().cloned().unwrap_or_default();
        let own = |name: &str| species.iter().any(|s| s.primal == name);
        if let Some(term) = blocked.constraints().flat_map(|c| &c.terms).find(|t| !own(t.1)) {
            return Err(Error::operand(format!(
                "BLOCAGES_DIFFUSIONS : {} n'est pas une concentration du modele",
                term.1
            )));
        }
        let solver = gf::Heat::diffusion(&it.nodes, model, material.clone(), blocked.clone(), &options)?;
        let initial = match settings.initial_field(it, "CONCENTRATIONS")? {
            Some(given) => {
                for one in &species {
                    let zones = model.zones.iter().filter(|z| z.physics.species() == Some(*one)).cloned();
                    covers(&given, one.primal, &Model { zones: zones.collect() }, "CONCENTRATIONS . 0")?;
                }
                (*given).clone()
            }
            None if solver.is_transient() => return Err(absent("CONCENTRATIONS . 0")),
            None => NodeField::default(),
        };
        let state = solver.start(&it.nodes, start, &initial, &self.entering(&species, start))?;
        Ok(Diffusion { species, solver, blocked, state })
    }

    /// What enters the domain of the species, and their imposed values.
    fn entering(&self, species: &[Species], time: f64) -> gf::Supply {
        let names: Vec<&str> = DIFFUSION.iter().copied().chain(species.iter().map(|s| s.dual)).collect();
        gf::Supply { power: self.loads.at(&names, time).unwrap_or_default(), ..gf::Supply::default() }
    }

    fn new_mechanics(
        &self,
        it: &Interp,
        settings: &Settings,
        model: &Model,
        material: &ElemField,
        precision: f64,
        start: f64,
    ) -> Result<(gf::Mechanics, gf::State)> {
        let blocked = settings.stiffness(it, "BLOCAGES_MECANIQUES")?;
        let blocked = blocked.as_deref().cloned().unwrap_or_default();
        let large = settings.logical(it, "GRANDS_DEPLACEMENTS")?;
        let body = gf::Body::new(model, material.clone(), large)?;
        let inertia = match self.restitution.is_some() || settings.logical(it, "DYNAMIQUE")? {
            // Statics does not integrate `C du/dt`: ignoring it would answer
            // the elastic state instead of the creeping one.
            false if settings.stiffness(it, "AMORTISSEMENT")?.is_some() => {
                return Err(Error::unsupported(
                    "PASAPAS : AMORTISSEMENT en quasi statique, demander DYNAMIQUE = VRAI",
                ));
            }
            false => None,
            true if body.creeps() => {
                let law = model.zones.iter().find_map(|z| z.behaviour.time_law()).unwrap_or("FLUAGE");
                return Err(Error::unsupported(format!("PASAPAS : {law} avec DYNAMIQUE")));
            }
            true if body.softens() => {
                return Err(Error::unsupported("PASAPAS : ENDOMMAGEMENT avec DYNAMIQUE"));
            }
            true => Some(gf::Inertia {
                mass: gf::mass(&it.nodes, body.model(), material)?,
                damping: settings.stiffness(it, "AMORTISSEMENT")?.map(|c| (*c).clone()),
                scheme: scheme(it, settings)?,
            }),
        };
        let zero = Rc::new(NodeField::default());
        let given = self.first_field(it, settings, "DEPLACEMENTS", "DEPLACEMENT_INITIAL")?;
        // In dynamics the accelerations balance the forces, and a given state
        // is the user's.
        let settles = inertia.is_none() && given.is_none();
        let displacement = given.unwrap_or_else(|| zero.clone());
        let velocity = self.first_field(it, settings, "VITESSES", "VITESSE_INITIALE")?.unwrap_or(zero);
        let mut mechanics = gf::Mechanics::new(gf::Structure::Body(body), blocked, inertia, precision);
        if let Some(e) = self.restitution {
            mechanics = mechanics.with_restitution(e)?;
        }
        let action = self.action(start, self.temperature(start, None))?;
        let rate = self.loads.rate(MECHANICAL, start).unwrap_or_default();
        let mut state = mechanics.start(&it.nodes, start, &displacement, &velocity, &action, &rate)?;
        if settles {
            state = mechanics.settle(&it.nodes, state, &action)?;
        }
        if self.restitution.is_some() {
            let actions = |t: f64| self.action(t, self.temperature(t, None));
            state = mechanics.touch(&it.nodes, state, &actions)?;
        }
        Ok((mechanics, state))
    }

    /// `name . 0`, or the field that `DYN_NL` takes under `initial`.
    fn first_field(
        &self,
        it: &Interp,
        settings: &Settings,
        name: &str,
        initial: &str,
    ) -> Result<Option<Rc<NodeField>>> {
        let history = settings.initial_field(it, name)?;
        if self.restitution.is_none() {
            return Ok(history);
        }
        let given = settings.read(it, initial, "CHPOINT", |v| match v {
            Value::NodeField(f) => Some(f.clone()),
            _ => None,
        })?;
        match (history, given) {
            (Some(_), Some(_)) => {
                Err(Error::operand(format!("donner {initial} ou {name} . 0, pas les deux")))
            }
            (history, given) => Ok(history.or(given)),
        }
    }

    /// Temperature at a time, between those of `from` and the current ones when
    /// they are computed.
    fn temperature(&self, time: f64, from: Option<&gf::HeatState>) -> Option<NodeField> {
        let Some(Conduction { state: now, .. }) = &self.heat else {
            return self.loads.at(&["T"], time).or_else(|| self.constant.clone());
        };
        Some(match from {
            Some(from) if time < now.time => {
                let share = (time - from.time) / (now.time - from.time);
                from.temperature.map(|t| t * (1.0 - share)).add_scaled(&now.temperature, share)
            }
            _ => now.temperature.clone(),
        })
    }

    fn supply(&self, time: f64) -> gf::Supply {
        gf::Supply {
            power: self.loads.at(THERMAL, time).unwrap_or_default(),
            convection: self.loads.at(&["TECO"], time).or_else(|| self.loads.at(&["TE"], time)),
            radiation: self.loads.at(&["TERA"], time).or_else(|| self.loads.at(&["TE"], time)),
        }
    }

    fn action(&self, time: f64, temperature: Option<NodeField>) -> Result<gf::Action> {
        let material = match &self.variable {
            Some(v) => Some(Rc::new(v.at(temperature.as_ref())?)),
            None => None,
        };
        let free_strain = match (&self.expansion, temperature) {
            (Some(e), Some(t)) => Some(e.strain(&t)?),
            _ => None,
        };
        Ok(gf::Action {
            load: self.loads.at(MECHANICAL, time).unwrap_or_default(),
            free_strain,
            material,
            following: self.loads.following(time),
            rate: self.loads.rate(MECHANICAL, time).unwrap_or_default(),
        })
    }

    fn advance(&mut self, nodes: &NodeStore, to: f64) -> Result<()> {
        if let Some((porous, state)) = &mut self.porous {
            *state = porous.advance(nodes, state, to, &self.loads.at(POROUS, to).unwrap_or_default())?;
            return Ok(());
        }
        let supply = self.supply(to);
        let mut before = None;
        if let Some(h) = &mut self.heat {
            let next = h.solver.advance(nodes, &h.state, to, &supply)?;
            before = Some(std::mem::replace(&mut h.state, next));
        }
        if let Some(mut d) = self.diffusion.take() {
            d.state = d.solver.advance(nodes, &d.state, to, &self.entering(&d.species, to))?;
            self.diffusion = Some(d);
        }
        if let Some((mut mechanics, state)) = self.mechanics.take() {
            let actions = |t: f64| self.action(t, self.temperature(t, before.as_ref()));
            let next = mechanics.advance(nodes, &state, to, &actions)?;
            self.mechanics = Some((mechanics, next));
        }
        Ok(())
    }

    fn results(&self, nodes: &NodeStore, time: f64) -> Result<Results> {
        let nodal = |f: NodeField| Value::NodeField(Rc::new(f));
        let mut out = vec![("TEMPS", Value::real(time))];
        if let Some((porous, state)) = &self.porous {
            let solution = state.solution();
            out.push(("REACTIONS", nodal(gf::reactions(porous.blocked(), &solution)?)));
            out.push(("CONTRAINTES", Value::ElemField(Rc::new(porous.stress(nodes, state)?))));
            out.push(("DEPLACEMENTS", nodal(solution)));
            return Ok(out);
        }
        if let Some(h) = &self.heat {
            let solution = h.state.solution();
            out.push(("REACTIONS_THERMIQUES", nodal(gf::reactions(&h.blocked, &solution)?)));
            out.push(("TEMPERATURES", nodal(solution)));
        } else if let Some(t) = self.temperature(time, None) {
            out.push(("TEMPERATURES", nodal(t)));
        }
        if let Some(d) = &self.diffusion {
            let solution = d.state.solution();
            out.push(("REACTIONS_DIFFUSIONS", nodal(gf::reactions(&d.blocked, &solution)?)));
            out.push(("CONCENTRATIONS", nodal(solution)));
        }
        let Some((mechanics, state)) = &self.mechanics else { return Ok(out) };
        let solution = state.solution();
        out.push(("REACTIONS", nodal(gf::reactions(&mechanics.blocked, &solution)?)));
        out.push(("DEPLACEMENTS", nodal(solution)));
        if let Some(stress) = &state.stress {
            out.push(("CONTRAINTES", Value::ElemField(Rc::new(stress.clone()))));
        }
        if let gf::Structure::Body(body) = &mechanics.structure {
            let fields = body.inelastic_fields(&state.memory)?;
            let named = ["DEFORMATIONS_INELASTIQUES", "VARIABLES_INTERNES"].into_iter().zip(fields);
            out.extend(named.filter_map(|(name, f)| Some((name, Value::ElemField(Rc::new(f?))))));
        }
        if mechanics.inertia.is_some() {
            out.push(("VITESSES", nodal(state.velocity.clone())));
            out.push(("ACCELERATIONS", nodal(state.acceleration.clone())));
        }
        if self.restitution.is_some() {
            let e = mechanics.energies(state);
            let entries = [
                ("CINETIQUE", mechanics.kinetic(state)?),
                ("TRAVAIL_EXTERIEUR", e.external),
                ("TRAVAIL_INTERNE", e.internal),
                ("TRAVAIL_AMORTISSEMENT", e.damping),
                ("PERTE_IMPACT", e.impact),
            ];
            out.push(("ENERGIES", table(entries.map(|(k, v)| (word(k), Value::real(v))))));
        }
        Ok(out)
    }
}

fn scheme(it: &Interp, settings: &Settings) -> Result<gf::Newmark> {
    let (beta, gamma) = (settings.real(it, "NEWMARK_BETA")?, settings.real(it, "NEWMARK_GAMMA")?);
    match (settings.real(it, "HHT_ALPHA")?, beta, gamma) {
        (Some(alpha), None, None) => gf::Newmark::hht(alpha),
        (Some(_), ..) => {
            Err(Error::operand("donner HHT_ALPHA ou NEWMARK_BETA et NEWMARK_GAMMA, pas les deux"))
        }
        (None, None, None) => Ok(gf::Newmark::AVERAGE),
        (None, beta, gamma) => gf::Newmark::new(beta.unwrap_or(0.25), gamma.unwrap_or(0.5)),
    }
}
