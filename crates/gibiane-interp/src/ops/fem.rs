use crate::args::{Args, Item, as_geometry, exact_number, number, short};
use crate::eval::Interp;
use gibiane_core::matrix::{MULTIPLIER, dual_of, primal_name, primal_of};
use gibiane_core::{
    Behaviour, Curve, ElemField, ElemKind, Error, ErrorKind, Key, Mesh, Model, ModelZone, NodeField, NodeId,
    Physics, Real, Result, Sense, Space, Species, Stiffness, StiffnessKind, Table, Value,
};
use gibiane_fem as gf;
use std::cell::RefCell;
use std::rc::Rc;

mod soret;

pub use soret::soret;

pub(super) type Out = Result<Vec<Value>>;

pub(super) fn model_error(message: impl Into<String>) -> Error {
    Error::new(ErrorKind::Model, message)
}

/// Some meshes have no finite element to stand on: `CHAN` turns them back into some.
fn check_element(kind: ElemKind) -> Result<()> {
    if kind.has_shape_functions() {
        return Ok(());
    }
    let how = match () {
        () if kind.has_centres() && kind.quadratic().is_some_and(ElemKind::has_shape_functions) => {
            " (CHAN 'QUAD' ou 'LINE' le permet)"
        }
        () if !kind.is_interface() => " (CHAN 'LINE' le permet)",
        () => "",
    };
    Err(Error::unsupported(format!("MODE : pas d'element fini sur {}{how}", kind.name())))
}

/// The calculation mode of a new model, with the support point of `'DPGE' P1`, or
/// else that of `OPTI MODE PLAN GENE P1`.
fn calculation_mode(it: &Interp, args: &mut Args) -> Result<Space> {
    let given = args.after("DPGE")?;
    let Space::GeneralizedPlaneStrain(common) = it.options.space else {
        return match given {
            None => Ok(it.options.space),
            Some(_) => Err(model_error(format!(
                "MODE DPGE demande OPTI MODE PLAN GENE, pas le mode {}",
                it.options.space.name()
            ))),
        };
    };
    let pole = match given.map(|i| (i.describe(), i.value)) {
        None => common,
        Some((_, Value::Point(own))) => Some(own),
        Some((other, _)) => return Err(Error::operand(format!("DPGE attend un POINT, pas {other}"))),
    };
    if args.keyword(&["DPGE"]).is_some() {
        return Err(Error::operand("DPGE donne deux fois"));
    }
    Ok(Space::GeneralizedPlaneStrain(pole.map(|n| it.nodes.canonical(n))))
}

/// The mode of a zone without displacements: no unknown of the whole section.
fn without_pole(space: Space) -> Space {
    if space.is_generalized() { Space::GeneralizedPlaneStrain(None) } else { space }
}

/// Refuses what has no generalized plane strain here, then a missing support point.
fn check_generalized(space: Space, physics: Physics, behaviour: Behaviour, kind: ElemKind) -> Result<()> {
    if !space.is_generalized() {
        return Ok(());
    }
    let solid = matches!(kind, ElemKind::Tri3 | ElemKind::Qua4 | ElemKind::Tri6 | ElemKind::Qua8);
    if physics != Physics::Elastic || !solid {
        return Err(Error::unsupported(format!(
            "{} sur {} en mode PLAN GENE : seuls les massifs TRI3, QUA4, TRI6 et QUA8 sont disponibles",
            physics.name(),
            kind.name()
        )));
    }
    if !matches!(behaviour, Behaviour::Isotropic | Behaviour::Orthotropic) && !behaviour.is_plastic() {
        return Err(Error::unsupported(
            "ENDOMMAGEMENT, FLUAGE et VISCOPLASTIQUE en mode PLAN GENE : seuls ELASTIQUE et PLASTIQUE sont disponibles",
        ));
    }
    if space.pole().is_none() {
        return Err(model_error(
            "le mode PLAN GENE demande un point support : MODE ... 'DPGE' P1, ou OPTI MODE PLAN GENE P1",
        ));
    }
    Ok(())
}

/// The elements that `mode.notice` calls incompressible, and what they stand on.
const INCOMPRESSIBLE: [(&str, ElemKind); 12] = [
    ("ICT3", ElemKind::Tri3),
    ("ICQ4", ElemKind::Qua4),
    ("ICT6", ElemKind::Tri6),
    ("ICQ8", ElemKind::Qua8),
    ("ICC8", ElemKind::Cub8),
    ("ICT4", ElemKind::Tet4),
    ("ICP6", ElemKind::Pri6),
    ("ICY5", ElemKind::Pyr5),
    ("IC20", ElemKind::Cu20),
    ("IC10", ElemKind::Te10),
    ("IC15", ElemKind::Pr15),
    ("IC13", ElemKind::Py13),
];

/// What `MODE` asks of the dilatation of its elements.
#[derive(Default)]
struct Dilatation {
    /// `'BBAR'`: every element not named otherwise.
    generic: bool,
    /// The `IC..` elements named.
    named: Vec<(&'static str, ElemKind)>,
}

impl Dilatation {
    /// Takes `BBAR` or the name of an incompressible element.
    fn take(&mut self, word: &str) -> bool {
        if word == "BBAR" {
            self.generic = true;
            return true;
        }
        let found = INCOMPRESSIBLE.iter().find(|i| i.0 == word);
        self.named.extend(found);
        found.is_some()
    }

    fn is_asked(&self) -> bool {
        self.generic || !self.named.is_empty()
    }

    fn names(&self, kind: ElemKind) -> bool {
        self.named.iter().any(|n| n.1 == kind)
    }

    /// Refuses the names that no element of the mesh can take, and an element asked
    /// for both ways.
    fn check(&self, mesh: &Mesh, standard: &[ElemKind]) -> Result<()> {
        let lacks = |kind: ElemKind| !mesh.zones.iter().any(|z| !z.is_empty() && z.kind == kind);
        if let Some((name, kind)) = self.named.iter().find(|n| lacks(n.1)) {
            return Err(Error::operand(format!(
                "MODE : l'element incompressible {name} s'appuie sur {}, absent du maillage",
                kind.name()
            )));
        }
        match standard.iter().find(|k| self.names(**k)) {
            Some(kind) => Err(Error::operand(format!(
                "MODE : {} demande a la fois standard et incompressible",
                kind.name()
            ))),
            None => Ok(()),
        }
    }

    /// Whether the elements of a zone take their mean dilatation. `standard` lists
    /// the elements asked for by their own name.
    fn of(&self, physics: Physics, space: Space, kind: ElemKind, standard: &[ElemKind]) -> Result<bool> {
        if !self.names(kind) && (!self.generic || standard.contains(&kind)) {
            return Ok(false);
        }
        if physics != Physics::Elastic || matches!(space, Space::Fourier(_)) {
            return Err(Error::unsupported(format!(
                "MODE BBAR (element incompressible) pour {} sur {} en mode {} : seulement les massifs \
                 MECANIQUE, hors FOUR",
                physics.name(),
                kind.name(),
                space.name()
            )));
        }
        Ok(true)
    }
}

/// `MODE geometry formulation behaviour... elements... ('DPGE' P1)`
pub fn model(it: &mut Interp, args: &mut Args) -> Out {
    let named = args.items.iter().filter_map(Item::as_word).any(|w| short(w) == "DPGE");
    let space = calculation_mode(it, args)?;
    let mesh = args.need_mesh()?;
    let mut given = Vec::new();
    while let Some(w) = args.word() {
        given.push(w.trim_end().to_uppercase());
    }
    let words: Vec<String> = given.iter().map(|w| short(w)).collect();
    if named && !words.first().is_some_and(|w| w == "MECA") {
        return Err(model_error("DPGE ne concerne que la formulation MECANIQUE"));
    }
    if words.first().is_some_and(|w| w == "DIFF") {
        return diffusion_model(it, &mesh, &given[1..]);
    }
    if let Some((physics, elements)) = pressure_formulation(&words)? {
        return pressure_model(it, &mesh, physics, elements);
    }
    // Each word cut to four letters, and whole.
    let mut words = words.iter().map(String::as_str).zip(given.iter().map(String::as_str)).peekable();
    let thermal = match words.next().map(|w| w.0) {
        Some("MECA") => false,
        Some("THER") => true,
        Some(other) => return Err(Error::unsupported(format!("formulation {other}"))),
        None => return Err(args.missing("MOT (formulation)")),
    };
    // ELASTIQUE (ISOTROPE) is the default linear behaviour.
    if !thermal {
        words.next_if(|w| w.0 == "ELAS");
    }
    let mut behaviour = Behaviour::Isotropic;
    let mut damage_named = false;
    // `FLUAGE`, awaiting the name of its law.
    let mut creep = false;
    let mut isotropic_named = false;
    let mut line = None;
    let mut shells: Vec<Physics> = Vec::new();
    let mut exchange = None;
    let mut kinds: Vec<ElemKind> = Vec::new();
    let mut dilatation = Dilatation::default();
    while let Some((w, whole)) = words.next() {
        let plastic = behaviour.is_plastic();
        let timed = behaviour.is_viscoelastic() || behaviour.is_viscoplastic();
        match (w, ElemKind::from_name(w)) {
            // Other behaviours share its first letters: `VISCO_EXTERNE`, `VISCOELASTIQUE`.
            ("VISC", _) if !thermal && is_viscoplastic(whole) => {
                if creep || behaviour != Behaviour::Isotropic {
                    return Err(contradiction(w));
                }
                behaviour = viscoplastic_law(words.next())?;
            }
            ("VISC", _) => return Err(Error::unsupported(format!("comportement {whole} dans MODE"))),
            ("ISOT" | "ORTH" | "PLAS" | "ENDO" | "FLUA", _) if creep => return Err(contradiction(w)),
            ("ORTH" | "PLAS" | "ENDO", _) if timed => return Err(contradiction(w)),
            ("FLUA", _) if !thermal && behaviour == Behaviour::Isotropic => creep = true,
            ("FLUA", _) if !thermal => return Err(contradiction(w)),
            ("MAXW", _) if creep && behaviour == Behaviour::Isotropic => behaviour = Behaviour::Maxwell,
            ("KELV", _) if creep && behaviour == Behaviour::Isotropic => behaviour = Behaviour::Kelvin,
            ("NORT", _) if creep && behaviour == Behaviour::Isotropic => behaviour = Behaviour::Norton,
            // Elasticity, damage law or hardening, after the word before it.
            ("ISOT", _) if behaviour != Behaviour::Orthotropic => {
                isotropic_named |= behaviour == Behaviour::Isotropic;
                damage_named |= behaviour == Behaviour::Damage;
            }
            ("ORTH", _)
                if matches!(behaviour, Behaviour::Isotropic | Behaviour::Orthotropic) && !isotropic_named =>
            {
                behaviour = Behaviour::Orthotropic;
            }
            ("PLAS", _) if !thermal && behaviour == Behaviour::Isotropic => {
                behaviour = Behaviour::PlasticIsotropic;
            }
            ("CINE", _) if plastic && behaviour != Behaviour::PlasticPerfect => {
                behaviour = Behaviour::PlasticKinematic;
            }
            ("PARF", _) if plastic && behaviour != Behaviour::PlasticKinematic => {
                behaviour = Behaviour::PlasticPerfect;
            }
            ("CINE" | "PARF", _) if plastic => {
                return Err(model_error("PLASTIQUE : PARFAIT et CINEMATIQUE se contredisent"));
            }
            ("ENDO", _) if !thermal && behaviour == Behaviour::Isotropic => behaviour = Behaviour::Damage,
            ("MAZA", _) if behaviour == Behaviour::Damage => damage_named = true,
            ("COND", _) if thermal => {}
            // A behaviour word that none of the arms above could take.
            ("ISOT" | "ORTH", _) if !thermal => return Err(contradiction(w)),
            ("PLAS" | "ENDO", _) if !thermal && behaviour != Behaviour::Isotropic => {
                return Err(contradiction(w));
            }
            ("PHAS", _) if thermal && behaviour == Behaviour::Isotropic => behaviour = Behaviour::PhaseChange,
            ("CONV", _) if thermal && exchange.is_none() => exchange = Some(Physics::Convection),
            ("RAYO", _) if thermal && exchange.is_none() => exchange = Some(Physics::Radiation),
            ("INFI", _) if exchange == Some(Physics::Radiation) => {}
            ("BARR", _) => line = Some(Physics::Bar),
            ("POUT", _) if !thermal => line = Some(Physics::Beam),
            ("TIMO", _) if !thermal => line = Some(Physics::Timoshenko),
            ("COQ2", _) if !thermal => line = Some(Physics::Coq2),
            ("DKT", _) if !thermal => shells.push(Physics::Dkt),
            ("COQ4", _) if !thermal => shells.push(Physics::Coq4),
            (w, _) if !thermal && dilatation.take(w) => {}
            (_, Some(kind)) => kinds.push(kind),
            _ => return Err(Error::unsupported(format!("comportement ou element {w} dans MODE"))),
        }
    }
    if behaviour == Behaviour::Damage && !damage_named {
        return Err(model_error("ENDOMMAGEMENT : preciser MAZARS (ou ISOTROPE, la meme loi)"));
    }
    if creep && behaviour == Behaviour::Isotropic {
        return Err(Error::unsupported("FLUAGE : seuls NORTON, MAXWELL et KELVIN sont disponibles"));
    }
    dilatation.check(&mesh, &kinds)?;
    let space = if thermal { without_pole(space) } else { space };
    if it.options.dim == 0 {
        return Err(model_error("donner OPTI DIME avant MODE"));
    }
    let mut out = Model::default();
    for zone in mesh.zones.iter().filter(|z| !z.is_empty()) {
        check_element(zone.kind)?;
        let (kind, name) = (zone.kind, zone.kind.name());
        let shell = match kind {
            ElemKind::Tri3 => Some(Physics::Dkt),
            ElemKind::Qua4 => Some(Physics::Coq4),
            _ => None,
        };
        let shell = shell.filter(|p| shells.contains(p));
        let massif = kinds.contains(&kind) || dilatation.names(kind);
        let named = !kinds.is_empty() || !shells.is_empty() || !dilatation.named.is_empty();
        if named && !massif && !dilatation.generic && line.is_none() && shell.is_none() {
            return Err(model_error(format!("aucun element fini demande ne s'appuie sur {name}")));
        }
        // Without this, a surface would silently become a continuum. One whose
        // element is named outright was asked for.
        let surface_asked = massif || shell.is_some();
        if line.is_some() && kind.dim() != 1 && !surface_asked {
            return Err(model_error(format!("une formulation de ligne ne s'appuie pas sur {name}")));
        }
        // Lines in a meridian plane are shells of revolution.
        let line_allowed = !space.is_revolution();
        let physics = match (thermal, kind) {
            (true, _) if exchange.is_some() && kind.dim() + 1 == space.dim() => {
                exchange.unwrap_or(Physics::Convection)
            }
            (true, ElemKind::Seg2 | ElemKind::Seg3) if exchange.is_none() && line_allowed => {
                Physics::Conduction
            }
            (true, _) if exchange.is_none() && kind.dim() == space.dim() => Physics::Conduction,
            (false, _) if shell.is_some() && space == Space::Solid => shell.unwrap_or(Physics::Dkt),
            (false, ElemKind::Seg2) if line == Some(Physics::Coq2) && space.dim() == 2 => Physics::Coq2,
            (false, _) if shell.is_some() || line == Some(Physics::Coq2) => {
                return Err(Error::unsupported(format!("coque sur {name} en mode {}", space.name())));
            }
            (false, ElemKind::Seg2) if line_allowed && (line.is_some() || space != Space::Line) => {
                line.unwrap_or(Physics::Bar)
            }
            (false, ElemKind::Seg3) if line_allowed && line.unwrap_or(Physics::Bar) == Physics::Bar => {
                Physics::Bar
            }
            (false, _) if kind.dim() == space.dim() && kind.dim() > 1 => Physics::Elastic,
            _ => {
                return Err(Error::unsupported(format!("element fini sur {name} en mode {}", space.name())));
            }
        };
        if space == Space::Line && matches!(physics, Physics::Beam | Physics::Timoshenko) {
            return Err(model_error("une poutre demande la dimension 2 ou 3"));
        }
        if matches!(space, Space::Fourier(_))
            && !(physics == Physics::Elastic && behaviour == Behaviour::Isotropic)
        {
            return Err(Error::unsupported(
                "en mode FOUR, seule l'elasticite isotrope des massifs est disponible",
            ));
        }
        let massive = kind.dim() == space.dim() && kind.dim() > 1;
        let known = match behaviour {
            Behaviour::Isotropic => true,
            Behaviour::Orthotropic => massive && matches!(physics, Physics::Elastic | Physics::Conduction),
            Behaviour::PhaseChange => physics == Physics::Conduction,
            _ => matches!(physics, Physics::Elastic | Physics::Bar),
        };
        if !known {
            let law = match behaviour {
                Behaviour::Orthotropic => "ORTHOTROPE",
                Behaviour::PhaseChange => "PHASE",
                Behaviour::Damage => "ENDOMMAGEMENT",
                b => b.time_law().unwrap_or("PLASTIQUE"),
            };
            return Err(Error::unsupported(format!("{law} pour {} sur {name}", physics.name())));
        }
        if !thermal {
            check_generalized(space, physics, behaviour, kind)?;
        }
        let mean_dilatation = dilatation.is_asked() && dilatation.of(physics, space, kind, &kinds)?;
        let one = ModelZone::new(Rc::new(zone.clone()), physics, space);
        out.zones.push(ModelZone { behaviour, mean_dilatation, ..one });
    }
    if out.zones.is_empty() {
        return Err(model_error("maillage vide"));
    }
    Ok(vec![Value::Model(Rc::new(out))])
}

/// `VISCOPLASTIQUE`, whole or cut.
fn is_viscoplastic(word: &str) -> bool {
    word == "VISC" || (word.starts_with("VISCOP") && "VISCOPLASTIQUE".starts_with(word))
}

/// The law named after `VISCOPLASTIQUE`.
fn viscoplastic_law(word: Option<(&str, &str)>) -> Result<Behaviour> {
    match word {
        Some(("PARF", _)) => Ok(Behaviour::ViscoplasticPerfect),
        Some(("CHAB", _)) => Ok(Behaviour::ViscoplasticChaboche),
        other => {
            let law = other.map_or("sans loi", |w| w.1);
            Err(Error::unsupported(format!(
                "VISCOPLASTIQUE {law} : seuls PARFAIT et CHABOCHE sont disponibles"
            )))
        }
    }
}

/// `DIFFUSION (FICK) (ISOTROPE | ORTHOTROPE) (elements) (INCO primal (dual))`.
fn diffusion_model(it: &Interp, mesh: &Mesh, words: &[String]) -> Out {
    if it.options.dim == 0 {
        return Err(model_error("donner OPTI DIME avant MODE"));
    }
    let space = without_pole(it.options.space);
    if matches!(space, Space::Fourier(_)) {
        return Err(Error::unsupported("DIFFUSION en mode FOUR"));
    }
    let mut behaviour = None;
    let mut names: Option<(&str, String)> = None;
    let mut kinds: Vec<ElemKind> = Vec::new();
    let known = |w: &str| {
        let kind = ElemKind::from_name(w);
        kind.is_some() || matches!(w, "FICK" | "ISOT" | "ORTH" | "ANIS" | "ADVE" | "BARR" | "M1D2" | "M1D3")
    };
    let mut words = words.iter().peekable();
    while let Some(word) = words.next() {
        let w = short(word);
        match (w.as_str(), ElemKind::from_name(&w)) {
            ("FICK", _) => {}
            ("ISOT" | "ORTH", _) => {
                let law = if w == "ISOT" { Behaviour::Isotropic } else { Behaviour::Orthotropic };
                if behaviour.replace(law).is_some_and(|old| old != law) {
                    return Err(contradiction(&w));
                }
            }
            ("INCO", _) => {
                let primal =
                    words.next().ok_or_else(|| Error::operand("INCO attend le nom de l'inconnue"))?;
                // An element or a law may come next instead of the dual.
                let dual = words.next_if(|next| !known(&short(next)));
                let dual = dual.map_or_else(|| format!("Q{primal}"), String::clone);
                if names.replace((primal, dual)).is_some() {
                    return Err(Error::operand("INCO donne deux fois"));
                }
            }
            ("BARR", _) => kinds.push(ElemKind::Seg2),
            ("M1D2", _) if space == Space::Line => kinds.push(ElemKind::Seg2),
            ("M1D3", _) if space == Space::Line => kinds.push(ElemKind::Seg3),
            (_, Some(kind)) => kinds.push(kind),
            _ => {
                return Err(Error::unsupported(format!(
                    "comportement ou element {word} dans MODE DIFFUSION"
                )));
            }
        }
    }
    let behaviour = behaviour.unwrap_or_default();
    let mut out = Model::default();
    let default = (Species::DEFAULT.primal, Species::DEFAULT.dual.to_owned());
    let (primal, dual) = names.unwrap_or(default);
    let physics = Physics::Diffusion(Species::declare(primal, &dual)?);
    for zone in mesh.zones.iter().filter(|z| !z.is_empty()) {
        check_element(zone.kind)?;
        let (kind, name) = (zone.kind, zone.kind.name());
        if !kinds.is_empty() && !kinds.contains(&kind) {
            return Err(model_error(format!("aucun element fini demande ne s'appuie sur {name}")));
        }
        let massive = kind.dim() == space.dim();
        // A bar runs through the plane or the space, but not around an axis.
        if !massive && (kind != ElemKind::Seg2 || space.is_revolution()) {
            return Err(Error::unsupported(format!("DIFFUSION sur {name} en mode {}", space.name())));
        }
        if behaviour == Behaviour::Orthotropic && !(massive && kind.dim() > 1) {
            return Err(Error::unsupported(format!("ORTHOTROPE pour DIFFUSION sur {name}")));
        }
        out.zones.push(ModelZone { behaviour, ..ModelZone::new(Rc::new(zone.clone()), physics, space) });
    }
    if out.zones.is_empty() {
        return Err(model_error("maillage vide"));
    }
    Ok(vec![Value::Model(Rc::new(out))])
}

fn contradiction(word: &str) -> Error {
    model_error(format!("MODE : {word} contredit un comportement deja donne"))
}

/// The formulations with a pressure, and the element names that follow:
/// `LIQUIDE`, `LIQUIDE RACCORD`, `POREUX (ELASTIQUE (ISOTROPE))`. `LIQUIDE` also
/// takes `MECANIQUE` on either side.
fn pressure_formulation(words: &[String]) -> Result<Option<(Physics, &[String])>> {
    let words = match words {
        [first, rest @ ..]
            if first == "MECA" && matches!(rest.first(), Some(w) if w == "LIQU" || w == "PORE") =>
        {
            rest
        }
        _ => words,
    };
    // In `LIQUIDE MECANIQUE`, the order of the notice, the second word says nothing
    // more: the rest is read as after `LIQUIDE`.
    if let [first, second, rest @ ..] = words
        && first == "LIQU"
        && second == "MECA"
    {
        return Ok(Some(match rest {
            [third, rest @ ..] if third == "RACC" => (Physics::Interface, rest),
            _ => (Physics::Liquid, rest),
        }));
    }
    let after =
        |rest: &'_ [String], optional: &[&str]| rest.iter().zip(optional).take_while(|(w, o)| w == o).count();
    Ok(match words {
        [first, second, rest @ ..] if first == "LIQU" && second == "RACC" => Some((Physics::Interface, rest)),
        [first, rest @ ..] if first == "LIQU" => Some((Physics::Liquid, rest)),
        [first, rest @ ..] if first == "PORE" => {
            Some((Physics::Porous, &rest[after(rest, &["ELAS", "ISOT"])..]))
        }
        _ => None,
    })
}

fn pressure_model(it: &Interp, mesh: &Mesh, physics: Physics, elements: &[String]) -> Out {
    if it.options.dim == 0 {
        return Err(model_error("donner OPTI DIME avant MODE"));
    }
    let named = |w: &String| {
        let own: &[(&str, ElemKind)] = match physics {
            Physics::Liquid => &[
                ("LSE2", ElemKind::Seg2),
                ("LTR3", ElemKind::Tri3),
                ("LQU4", ElemKind::Qua4),
                ("LTE4", ElemKind::Tet4),
                ("LPY5", ElemKind::Pyr5),
                ("LPR6", ElemKind::Pri6),
                ("LCU8", ElemKind::Cub8),
            ],
            Physics::Interface => {
                &[("RAC2", ElemKind::Seg2), ("LIA3", ElemKind::Tri3), ("LIA4", ElemKind::Qua4)]
            }
            _ => &[],
        };
        let found = own.iter().find(|o| o.0 == w).map(|o| o.1).or_else(|| ElemKind::from_name(w));
        found.ok_or_else(|| {
            Error::unsupported(format!("comportement ou element {w} dans MODE {}", physics.name()))
        })
    };
    let kinds = elements.iter().map(named).collect::<Result<Vec<_>>>()?;
    let space = it.options.space;
    if matches!(space, Space::Fourier(_)) {
        return Err(Error::unsupported(format!("{} en mode FOUR", physics.name())));
    }
    if space.is_generalized() {
        return Err(Error::unsupported(format!("{} en mode PLAN GENE", physics.name())));
    }
    let mut out = Model::default();
    for zone in mesh.zones.iter().filter(|z| !z.is_empty()) {
        check_element(zone.kind)?;
        let (dim, name) = (zone.kind.dim(), zone.kind.name());
        if !kinds.is_empty() && !kinds.contains(&zone.kind) {
            return Err(model_error(format!("aucun element fini demande ne s'appuie sur {name}")));
        }
        // Pipes, and their ends, may run through a space of any dimension.
        let pipe = !space.is_revolution();
        let fits = match physics {
            Physics::Liquid => dim == space.dim() || (dim == 1 && pipe),
            Physics::Interface => dim + 1 == space.dim() || (dim == 0 && pipe),
            _ => dim == space.dim() && space != Space::PlaneStress,
        };
        if !fits {
            return Err(Error::unsupported(format!(
                "{} sur {name} en mode {}",
                physics.name(),
                space.name()
            )));
        }
        out.zones.push(ModelZone::new(Rc::new(zone.clone()), physics, space));
    }
    if out.zones.is_empty() {
        return Err(model_error("maillage vide"));
    }
    Ok(vec![Value::Model(Rc::new(out))])
}

/// Longer names that scripts give to parameters of `MATE`, whose notice has the names
/// of four letters. No other spelling stands for a parameter: cutting any word at four
/// letters would take `YOUNBOGUS` for a modulus.
const HARDENING: [&str; 2] = ["TRAC", "ECRO"];

const FULL_NAMES: &[(&str, &str)] =
    &[("YOUNG", "YOUN"), ("ALPHA", "ALPH"), ("VISCO", "VISC"), ("DIRECTION", "DIRE")];

/// `MATE` and `CARA`: `name value` pairs over a model.
pub fn material(it: &mut Interp, args: &mut Args) -> Out {
    let model = args.need_model()?;
    let mut uniform: Vec<(String, Real)> = Vec::new();
    let mut varying = ElemField::default();
    let mut curves: Vec<(String, Rc<Curve>)> = Vec::new();
    while let Some(name) = args.pop() {
        let name = name.as_word().map(|w| w.trim_end().to_uppercase()).ok_or_else(|| {
            Error::operand(format!("on attend un nom de parametre, pas {}", name.describe()))
        })?;
        let name = match FULL_NAMES.iter().find(|n| n.0 == name) {
            Some((_, parameter)) => (*parameter).to_owned(),
            None => name,
        };
        let value = args.pop().ok_or_else(|| Error::operand(format!("parametre {name} sans valeur")))?;
        if name == "VECT" {
            let Value::Point(p) = value.value else {
                return Err(Error::operand("VECT attend un POINT"));
            };
            gf::check_parameter(&model, "VX")?;
            let v = it.nodes.xyz(p);
            uniform.extend(["VX", "VY", "VZ"].iter().zip(v).map(|(n, v)| ((*n).to_owned(), v.into())));
            continue;
        }
        if name == "DIRE" {
            uniform.extend(directions(it, args, &value)?.into_iter().map(|(n, v)| (n, v.into())));
            gf::check_parameter(&model, "V1X")?;
            continue;
        }
        gf::check_parameter(&model, &name)?;
        // A hardening curve is never a number nor a field.
        if HARDENING.contains(&name.as_str()) && !matches!(value.value, Value::Evolution(_)) {
            return Err(Error::operand(format!("{name} attend une EVOLUTIO, pas {}", value.describe())));
        }
        match (&value.value, exact_number(&value.value)) {
            (_, Some(v)) => {
                gf::check_value(&model, &name, v.value())?;
                uniform.push((name, v));
            }
            (Value::ElemField(f), _) => {
                let field = renamed_parameter(f, &name)?;
                if model.zones.iter().any(|z| z.physics.species().is_some()) {
                    let values = field.zones.iter().flat_map(|z| &z.comps).flat_map(|c| &c.1);
                    values.copied().try_for_each(|v| gf::check_value(&model, &name, v))?;
                }
                varying = varying.union(&field)?;
            }
            (Value::Evolution(e), _) if HARDENING.contains(&name.as_str()) => match e.curves.as_slice() {
                [curve] => curves.push((name, Rc::new(curve.clone()))),
                _ => return Err(Error::operand(format!("{name} attend une EVOLUTIO d'une seule courbe"))),
            },
            (Value::Evolution(e), _) => match e.curves.as_slice() {
                [curve] => {
                    gf::check_temperature_law(&model, &name, curve)?;
                    curves.push((name, Rc::new(curve.clone())));
                }
                _ => return Err(Error::operand(format!("{name} attend une EVOLUTIO d'une seule courbe"))),
            },
            _ => return Err(Error::operand(format!("valeur refusee pour {name} : {}", value.describe()))),
        }
    }
    if uniform.is_empty() && varying.zones.is_empty() && curves.is_empty() {
        return Err(Error::operand("aucun parametre donne"));
    }
    let mut names: Vec<&String> = uniform.iter().map(|p| &p.0).chain(curves.iter().map(|c| &c.0)).collect();
    names.sort();
    if let Some(twice) = names.windows(2).find(|n| n[0] == n[1]) {
        return Err(Error::operand(format!("parametre {} donne deux fois", twice[0])));
    }
    let mut out = gf::characteristics(&model, &uniform);
    for (field, zone) in out.zones.iter_mut().zip(&model.zones) {
        // Hardening curves for plastic zones; laws of the temperature for those
        // that conduct, or those that deform.
        let own = |c: &&(String, Rc<Curve>)| match c.0.as_str() {
            "TRAC" | "ECRO" => zone.behaviour.is_plastic(),
            "YOUN" | "NU" | "ALPH" => !zone.physics.is_scalar(),
            _ => zone.physics == Physics::Conduction,
        };
        field.curves = curves.iter().filter(own).cloned().collect();
    }
    out.zones.retain(|z| !z.comps.is_empty() || !z.curves.is_empty());
    out = out.union(&varying)?;
    out.subtype = "CARACTERISTIQUES".into();
    Ok(vec![Value::ElemField(Rc::new(out))])
}

/// `DIRECTION V1 (V2) ('PARALLELE')`: axes 1 and 2 of an orthotropic material.
fn directions(it: &Interp, args: &mut Args, first: &Item) -> Result<Vec<(String, f64)>> {
    let Value::Point(first) = first.value else {
        return Err(Error::operand("DIRECTION attend un POINT"));
    };
    let mut axes = vec![first];
    if let Some(Value::Point(second)) = args.items.first().map(|i| &i.value) {
        axes.push(*second);
        args.pop();
    }
    match args.items.first().and_then(Item::as_word).map(short).as_deref() {
        Some("PARA") => {
            args.pop();
        }
        Some(option @ ("RADI" | "INCL" | "PERP")) => {
            return Err(Error::unsupported(format!("DIRECTION {option}")));
        }
        _ => {}
    }
    let named = |(i, node): (usize, NodeId)| {
        let named = ["X", "Y", "Z"].iter().zip(it.nodes.xyz(node));
        named.map(|(axis, v)| (format!("V{i}{axis}"), v)).collect::<Vec<_>>()
    };
    Ok((1..).zip(axes).flat_map(named).collect())
}

fn renamed_parameter(f: &ElemField, name: &str) -> Result<ElemField> {
    let mut out = f.computed();
    for zone in &mut out.zones {
        match zone.comps.as_mut_slice() {
            [single] => single.0 = name.to_owned(),
            _ => return Err(Error::operand(format!("le champ donne pour {name} doit avoir une composante"))),
        }
    }
    Ok(out)
}

/// Model and merged characteristics, in any order.
pub(super) fn model_and_material(args: &mut Args) -> Result<(Rc<Model>, ElemField)> {
    let model = args.need_model()?;
    let fields = args.elem_fields();
    if fields.is_empty() {
        return Err(args.missing("MCHAML"));
    }
    Ok((model, gf::merge(&fields)?))
}

pub fn stiffness(it: &mut Interp, args: &mut Args) -> Out {
    matrix_or_nodal(it, args, StiffnessKind::Stiffness)
}

pub fn mass(it: &mut Interp, args: &mut Args) -> Out {
    matrix_or_nodal(it, args, StiffnessKind::Mass)
}

/// Matrix of a model, or `name value support` for isolated nodes.
fn matrix_or_nodal(it: &mut Interp, args: &mut Args, kind: StiffnessKind) -> Out {
    if args.items.iter().any(|i| matches!(i.value, Value::Model(_))) {
        let (model, material) = model_and_material(args)?;
        let matrix = if kind == StiffnessKind::Mass { gf::mass } else { gf::stiffness };
        return matrix_value(matrix(&it.nodes, &model, &material)?);
    }
    // Without a value or a support the words cannot be meant as unknowns: what
    // stands there has the wrong type.
    let nodal = args.items.iter().any(|i| number(i).is_some() || as_geometry(&i.value).is_some());
    let unknown = |w: &str| {
        !matches!(short(w).as_str(), "DEPL" | "ROTA") && primal_name(&w.trim_end().to_uppercase()).is_none()
    };
    if !nodal && args.items.iter().filter_map(Item::as_word).any(unknown) {
        let found = args.missing("MMODEL (ou nom d'inconnue, valeur et support)");
        // The published negative corpus pins VALEUR as the category.
        return Err(Error::value(found.message));
    }
    let names = unknown_names(it, args)?;
    let value = args.number().ok_or_else(|| args.missing("FLOTTANT"))?;
    let support = gibiane_mesh::to_points(&*args.need_geometry()?);
    matrix_value(gf::nodal_matrix(&support, &names, value, kind))
}

pub(super) fn matrix_value(k: Stiffness) -> Out {
    Ok(vec![Value::Stiffness(Rc::new(k))])
}

pub fn conductivity(it: &mut Interp, args: &mut Args) -> Out {
    let (model, material) = model_and_material(args)?;
    matrix_value(gf::conductivity(&it.nodes, &model, &material)?)
}

pub fn capacity(it: &mut Interp, args: &mut Args) -> Out {
    let (model, material) = model_and_material(args)?;
    matrix_value(gf::capacity(&it.nodes, &model, &material)?)
}

/// `CONV MOD MAT ('T' TE)`: power brought by an outside at `TE`, given here or
/// in the material. Without `TE`, the exchange matrix, as `COND` gives it.
pub fn convection(it: &mut Interp, args: &mut Args) -> Out {
    let given = args.after("T")?;
    let outside_field = args.node_field();
    let (model, material) = model_and_material(args)?;
    let outside = match (&given, &outside_field) {
        (Some(item), _) => match (&item.value, number(item)) {
            (_, Some(t)) => gf::Outside::Uniform(t),
            (Value::NodeField(f), _) => gf::Outside::Field(f),
            _ => return Err(Error::operand(format!("temperature refusee : {}", item.describe()))),
        },
        (None, Some(f)) => gf::Outside::Field(f),
        (None, None) if material.component_names().iter().any(|n| n == "TE") => gf::Outside::Material,
        (None, None) => return matrix_value(gf::convection(&it.nodes, &model, &material)?),
    };
    let load = gf::convection_load(&it.nodes, &model, &material, &outside)?;
    Ok(vec![Value::NodeField(Rc::new(load))])
}

/// `AMOR A M B K`, or `AMOR MOD MAT` with the viscous modulus `VISQ`.
pub fn damping(it: &mut Interp, args: &mut Args) -> Out {
    if args.items.iter().any(|i| matches!(i.value, Value::Model(_))) {
        let (model, material) = model_and_material(args)?;
        return matrix_value(gf::damping(&it.nodes, &model, &material)?);
    }
    let mut terms = Vec::new();
    while let Some(k) = args.number() {
        terms.push((k, args.need_stiffness()?));
    }
    if terms.is_empty() || args.stiffness().is_some() {
        return Err(Error::operand("AMOR attend un FLOTTANT devant chaque RIGIDITE"));
    }
    matrix_value(gf::rayleigh_damping(&terms))
}

/// Unknowns named one by one or through `DEPL` and `ROTA`.
fn unknown_names(it: &Interp, args: &mut Args) -> Result<Vec<&'static str>> {
    let space = it.options.space;
    let mut out: Vec<&'static str> = Vec::new();
    while let Some(word) = args.word() {
        let word = word.to_uppercase();
        let names: &[&'static str] = match short(&word).as_str() {
            "DEPL" => space.translations(),
            "ROTA" if space.is_generalized() => {
                return Err(Error::operand(
                    "ROTA en mode PLAN GENE : nommer UZ, RX ou RY, et le point support",
                ));
            }
            "ROTA" => space.rotations(),
            option @ ("RADI" | "ORTH" | "DIRE") => {
                return Err(Error::unsupported(format!("option {option}")));
            }
            _ => &[primal_name(&word)
                .filter(|n| *n != MULTIPLIER)
                .ok_or_else(|| Error::value(format!("inconnue non reconnue : {word}")))?],
        };
        for n in names {
            if !out.contains(n) {
                out.push(n);
            }
        }
    }
    if out.is_empty() {
        return Err(args.missing("MOT (nom d'inconnue)"));
    }
    Ok(out)
}

/// `MAXI` or `MINI`: the value given by `DEPI` is a bound.
fn sense(args: &mut Args) -> Sense {
    match args.keyword(&["MAXI", "MINI"]) {
        Some("MAXI") => Sense::AtMost,
        Some(_) => Sense::AtLeast,
        None => Sense::Equal,
    }
}

pub fn block(it: &mut Interp, args: &mut Args) -> Out {
    let sense = sense(args);
    let names = unknown_names(it, args)?;
    let support = args.need_geometry()?.nodes();
    let k = gf::block(&mut it.nodes, &names, &support)?;
    matrix_value(k.with_sense(sense))
}

/// `RELA ('MAXI'|'MINI') c1 UX G1 + c2 UY G2 ...`, `RELA ENSE UX G` or
/// `RELA CORI DEPL (ROTA) G`.
pub fn relation(it: &mut Interp, args: &mut Args) -> Out {
    let sense = sense(args);
    let k = match args.keyword(&["ENSE", "CORI", "ACCR", "TUYA", "CONV"]) {
        Some(option) if sense != Sense::Equal => {
            return Err(Error::unsupported(format!("RELA {option} unilaterale")));
        }
        None => {
            let terms = relation_terms(args)?;
            gf::linear_relation(&mut it.nodes, &terms)?
        }
        Some("ENSE") => {
            let names = unknown_names(it, args)?;
            let support = args.need_geometry()?.nodes();
            gf::same_value(&mut it.nodes, &names, &support)?
        }
        Some("CORI") => {
            let names = unknown_names(it, args)?;
            let space = it.options.space;
            let has = |list: &[&str]| list.iter().all(|n| names.contains(n));
            let turns = !space.rotations().is_empty() && has(space.rotations());
            let count = space.translations().len() + if turns { space.rotations().len() } else { 0 };
            if !has(space.translations()) || names.len() != count {
                return Err(Error::operand("RELA CORI attend DEPL, ou DEPL ROTA"));
            }
            let support = args.need_geometry()?.nodes();
            gf::rigid_body(&mut it.nodes, space, turns, &support)?
        }
        Some(option) => return Err(Error::unsupported(format!("RELA {option}"))),
    };
    matrix_value(k.with_sense(sense))
}

/// `(coefficient) name support` triplets separated by signs, read from the
/// operator on.
fn relation_terms(args: &mut Args) -> Result<Vec<(f64, &'static str, Vec<NodeId>)>> {
    let from = args.split;
    let sign_of = |item: &Item| match &item.value {
        Value::Word(w) if w.trim_end() == "+" => Some(1.0),
        Value::Word(w) if w.trim_end() == "-" => Some(-1.0),
        _ => None,
    };
    let mut terms: Vec<(f64, &'static str, Vec<NodeId>)> = Vec::new();
    loop {
        let mut coef = 1.0;
        let mut signed = false;
        while let Some(sign) = args.items.get(from).and_then(sign_of) {
            args.remove(from);
            coef *= sign;
            signed = true;
        }
        if !signed && !terms.is_empty() {
            break;
        }
        if let Some(value) = args.items.get(from).and_then(number) {
            args.remove(from);
            coef *= value;
        }
        let name = args.items.get(from).and_then(Item::as_word).map(|w| w.trim_end().to_uppercase());
        let name = name.ok_or_else(|| args.missing("MOT (nom d'inconnue)"))?;
        args.remove(from);
        let name = primal_name(&name)
            .filter(|n| *n != MULTIPLIER)
            .ok_or_else(|| Error::value(format!("inconnue non reconnue : {name}")))?;
        let support = args.items.get(from).and_then(|i| as_geometry(&i.value));
        let support = support.ok_or_else(|| args.missing("POINT ou MAILLAGE"))?;
        args.remove(from);
        terms.push((coef, name, support.nodes()));
    }
    Ok(terms)
}

pub fn impose(_: &mut Interp, args: &mut Args) -> Out {
    let blocked = args.need_stiffness()?;
    let load = match args.node_field() {
        Some(f) => gf::impose(&blocked, gf::ImposedValue::Field(&f))?,
        None => gf::impose(&blocked, gf::ImposedValue::Uniform(args.need_real()?))?,
    };
    Ok(vec![Value::NodeField(Rc::new(load))])
}

pub fn force(it: &mut Interp, args: &mut Args) -> Out {
    let names = it.options.space.translations();
    nodal_load(it, args, names)
}

pub fn moment(it: &mut Interp, args: &mut Args) -> Out {
    let axes: &[&'static str] =
        if it.options.space.is_generalized() { &["RX", "RY"] } else { &["RX", "RY", "RZ"] };
    nodal_load(it, args, axes)
}

/// A vector, or `name value` pairs, then the support.
fn nodal_load(it: &Interp, args: &mut Args, axes: &[&'static str]) -> Out {
    let mut comps: Vec<(&'static str, f64)> = Vec::new();
    while let Some(at) = args.items.iter().position(|i| i.as_word().is_some()) {
        let name = args.remove(at).as_word().unwrap_or_default().trim_end().to_uppercase();
        let value = (at < args.items.len()).then(|| args.remove(at));
        let value = value
            .as_ref()
            .and_then(number)
            .ok_or_else(|| Error::operand(format!("composante {name} sans valeur numerique")))?;
        let dual = primal_of(&name)
            .filter(|p| *p != MULTIPLIER)
            .and_then(dual_of)
            .ok_or_else(|| Error::value(format!("composante de force inconnue : {name}")))?;
        comps.push((dual, value));
    }
    if comps.is_empty() {
        let vector = it.nodes.xyz(args.need_point()?);
        comps.extend(axes.iter().zip(vector).filter_map(|(a, v)| dual_of(a).map(|d| (d, v))));
    }
    let support = args.need_geometry()?.nodes();
    Ok(vec![Value::NodeField(Rc::new(gf::nodal_forces(&support, &comps)?))])
}

pub fn flux(it: &mut Interp, args: &mut Args) -> Out {
    if let Some(option) = args.keyword(&["DIRE", "SUPE", "INFE"]) {
        return Err(Error::unsupported(format!("FLUX {option}")));
    }
    let model = args.need_model()?;
    let density = args.need_real()?;
    let boundary = args.need_geometry()?;
    let section = gf::merge(&args.elem_fields())?;
    let load = gf::flux(&it.nodes, &model, Some(&section), density, &boundary)?;
    Ok(vec![Value::NodeField(Rc::new(load))])
}

pub fn source(it: &mut Interp, args: &mut Args) -> Out {
    let model = args.need_model()?;
    let density = args.need_real()?;
    let region = args.need_mesh()?;
    let section = gf::merge(&args.elem_fields())?;
    let load = gf::source(&it.nodes, &model, Some(&section), density, &region)?;
    Ok(vec![Value::NodeField(Rc::new(load))])
}

pub fn solve(it: &mut Interp, args: &mut Args) -> Out {
    if let Some(option) = args.keyword(&["ENSE", "INIB"]) {
        return Err(Error::unsupported(format!("RESO {option}")));
    }
    let ignore_foreign = args.keyword(&["NOID"]).is_some();
    let two_sided = args.keyword(&["NOUN"]).is_some();
    let iterative = args.keyword(&["ITER"]).is_some() || it.options.iterative;
    let mut matrix = args.need_stiffness()?;
    if two_sided && matrix.is_unilateral() {
        matrix = Rc::new(matrix.with_sense(Sense::Equal));
    }
    let mut loads = vec![args.need_node_field()?];
    loads.extend(std::iter::from_fn(|| args.node_field()));
    let mut options = gf::Iterative::default();
    if let Some(precision) = args.items.first().filter(|i| matches!(i.value, Value::Real(_))).and_then(number)
    {
        args.pop();
        if iterative {
            options.tolerance = precision;
        } else {
            it.warn(format!("RESO : precision FLOTTANT {precision} ignoree, le solveur est direct"));
        }
    }
    let loads: Vec<_> = loads.iter().map(Rc::as_ref).collect();
    let solutions = if iterative {
        gf::solve_iterative(&it.nodes, &matrix, &loads, options, ignore_foreign)?.0
    } else {
        gf::solve(&it.nodes, &matrix, &loads, ignore_foreign)?
    };
    Ok(solutions.into_iter().map(|u| Value::NodeField(Rc::new(u))).collect())
}

pub fn reactions(_: &mut Interp, args: &mut Args) -> Out {
    let matrix: Rc<Stiffness> = args.need_stiffness()?;
    let solution = args.need_node_field()?;
    let r = gf::reactions(&matrix, &solution)?;
    Ok(vec![Value::NodeField(Rc::new(r))])
}

pub fn stress(it: &mut Interp, args: &mut Args) -> Out {
    args.keyword(&["LINE"]);
    let (model, material) = model_and_material(args)?;
    let solution = args.need_node_field()?;
    let s = gf::stress(&it.nodes, &model, &material, &solution)?;
    Ok(vec![Value::ElemField(Rc::new(s))])
}

pub fn strain(it: &mut Interp, args: &mut Args) -> Out {
    if args.keyword(&["LINE", "II"]) == Some("II") {
        return Err(Error::unsupported("EPSI II"));
    }
    let model = args.need_model()?;
    let solution = args.need_node_field()?;
    let material = gf::merge(&args.elem_fields())?;
    let (e, complete) = gf::strain(&it.nodes, &model, Some(&material), &solution)?;
    if !complete {
        it.warn("EPSI : EPZZ mis a 0 en contraintes planes ; donner le materiau (NU) pour le calculer");
    }
    Ok(vec![Value::ElemField(Rc::new(e))])
}

/// The temperature of `EPTH` and `THET`: a `CHPOINT`, or a `MCHAML` with the
/// component `T`, told apart from the materials by its components.
enum Heat {
    Nodes(Rc<NodeField>),
    Elements(Rc<ElemField>),
}

impl Heat {
    fn get(&self) -> gf::Temperature<'_> {
        match self {
            Self::Nodes(f) => gf::Temperature::Nodes(f),
            Self::Elements(f) => gf::Temperature::Elements(f),
        }
    }
}

/// Model, material and temperature, in any order.
fn thermal_operands(args: &mut Args) -> Result<(Rc<Model>, ElemField, Heat)> {
    let model = args.need_model()?;
    let is_temperature = |f: &Rc<ElemField>| {
        let names = f.component_names();
        !names.is_empty() && names.iter().all(|n| matches!(n.as_str(), "T" | "TINF" | "TSUP"))
    };
    let (mut temperatures, materials): (Vec<_>, Vec<_>) =
        args.elem_fields().into_iter().partition(is_temperature);
    if materials.is_empty() {
        return Err(args.missing("MCHAML"));
    }
    let heat = match temperatures.pop() {
        Some(field) if temperatures.is_empty() => Heat::Elements(field),
        Some(_) => return Err(Error::operand("plusieurs MCHAML de temperature")),
        None => Heat::Nodes(args.need_node_field()?),
    };
    Ok((model, gf::merge(&materials)?, heat))
}

/// `EPTH MOD MAT TEMP (TREF)`. The number `TREF` is an extension of this engine:
/// Cast3M takes the reference from the material (`TALP`).
pub fn thermal_strain(_: &mut Interp, args: &mut Args) -> Out {
    let (model, material, heat) = thermal_operands(args)?;
    let reference = args.real();
    let in_material = |n: &str| material.zones.iter().any(|z| z.comp(n).is_some());
    if reference.is_some() && (in_material("TALP") || in_material("TREF")) {
        return Err(Error::operand(
            "EPTH : temperature de reference donnee deux fois (operande et TALP / TREF)",
        ));
    }
    let e = gf::thermal_strain(&model, &material, heat.get(), reference)?;
    Ok(vec![Value::ElemField(Rc::new(e))])
}

/// `THET MOD MAT TEMP`
pub fn thermal_stress(_: &mut Interp, args: &mut Args) -> Out {
    let (model, material, heat) = thermal_operands(args)?;
    let s = gf::thermal_stress(&model, &material, heat.get())?;
    Ok(vec![Value::ElemField(Rc::new(s))])
}

/// Model, strain or stress field, and the other fields merged, in any order.
fn model_state_material(args: &mut Args) -> Result<(Rc<Model>, Rc<ElemField>, ElemField)> {
    let model = args.need_model()?;
    let mut fields = args.elem_fields();
    let at = fields
        .iter()
        .position(|f| gf::is_strain_or_stress(f))
        .ok_or_else(|| Error::operand("on attend un MCHAML de contraintes ou de deformations"))?;
    let state = fields.remove(at);
    Ok((model, state, gf::merge(&fields)?))
}

/// `ELAS MOD EPS MAT`: Hooke's law; from stresses it gives elastic strains.
pub fn hooke_law(_: &mut Interp, args: &mut Args) -> Out {
    let (model, state, material) = model_state_material(args)?;
    let out = gf::hooke_law(&model, &state, &material)?;
    Ok(vec![Value::ElemField(Rc::new(out))])
}

/// `BSIG MOD SIG (MAT)`
pub fn internal_forces(it: &mut Interp, args: &mut Args) -> Out {
    let (model, state, material) = model_state_material(args)?;
    let out = gf::internal_forces(&it.nodes, &model, &state, &material)?;
    Ok(vec![Value::NodeField(Rc::new(out))])
}

/// `VIBR 'PROCHE' LFREQ K M`, `VIBR 'SIMULTANE' F0 N K M` or
/// `VIBR 'INTERVALLE' F1 F2 K M`.
pub fn vibration(it: &mut Interp, args: &mut Args) -> Out {
    const METHODS: &[&str] = &["PROC", "SIMU", "INTE"];
    let method = args.keyword(METHODS).ok_or_else(|| args.missing("MOT (PROCHE, SIMULTANE, INTERVALLE)"))?;
    // The table and the search of multiple modes are what this engine does.
    while args.keyword(&["TBAS", "MULT"]).is_some() {}
    let (first, second) = (args.need_stiffness()?, args.need_stiffness()?);
    // The mass is recognised by its subtype, else it comes second.
    let (stiffness, mass) = if first.kind == StiffnessKind::Mass && second.kind != StiffnessKind::Mass {
        (second, first)
    } else {
        (first, second)
    };
    let wanted: Vec<gf::Wanted> = match method {
        "INTE" => {
            let (low, high) = (args.need_real()?, args.need_real()?);
            if low > high {
                return Err(Error::value(format!("INTERVALLE : bornes inversees {low} et {high}")));
            }
            vec![gf::Wanted::Between(low, high)]
        }
        "SIMU" => {
            let frequency = args.need_real()?;
            let count = args.need_int()?;
            vec![gf::Wanted::Nearest { frequency, count: mode_count(count)? }]
        }
        _ => {
            let targets = match args.reals() {
                Some(list) => list.to_vec(),
                None => vec![args.need_real()?],
            };
            let counts = args.ints().map_or_else(|| vec![1; targets.len()], |n| n.to_vec());
            if counts.len() != targets.len() {
                return Err(Error::value("PROCHE : LISTREEL et LISTENTI de longueurs differentes"));
            }
            let nearest =
                |(&frequency, &n): (&f64, &i64)| Ok(gf::Wanted::Nearest { frequency, count: mode_count(n)? });
            targets.iter().zip(&counts).map(nearest).collect::<Result<_>>()?
        }
    };
    let asked: usize = wanted
        .iter()
        .map(|w| match w {
            gf::Wanted::Nearest { count, .. } => *count,
            gf::Wanted::Between(..) => 0,
        })
        .sum();
    let mut modes: Vec<gf::Mode> = Vec::new();
    for w in wanted {
        for mode in gf::modes(&it.nodes, &stiffness, &mass, w)? {
            if modes.iter().all(|m| m.rank != mode.rank) {
                modes.push(mode);
            }
        }
    }
    modes.sort_by_key(|m| m.rank);
    if modes.is_empty() {
        it.warn("VIBR : aucun mode dans cet intervalle");
    } else if modes.len() < asked {
        it.warn(format!("VIBR : {} mode(s) distinct(s) pour {asked} demande(s)", modes.len()));
    }
    Ok(vec![modal_base(it, &stiffness, modes)?])
}

fn mode_count(n: i64) -> Result<usize> {
    usize::try_from(n)
        .ok()
        .filter(|n| *n > 0)
        .ok_or_else(|| Error::value(format!("nombre de modes incorrect : {n}")))
}

pub(super) fn table(entries: impl IntoIterator<Item = (Key, Value)>) -> Value {
    Value::Table(Rc::new(RefCell::new(entries.into_iter().collect::<Table>())))
}

pub(super) fn word(name: &str) -> Key {
    Key::Word(name.to_owned())
}

/// Table `BASE_MODALE`. Its `MODES` holds the modes from 1, plus the two
/// entries `SOUSTYPE` and `MAILLAGE`.
fn modal_base(it: &mut Interp, stiffness: &Stiffness, modes: Vec<gf::Mode>) -> Result<Value> {
    let mut mesh = Mesh::default();
    for block in stiffness.elements() {
        mesh = mesh.union(&Mesh::single((*block.support).clone()));
    }
    let mut entries = vec![
        (word("SOUSTYPE"), Value::word("BASE_DE_MODES")),
        (word("MAILLAGE"), Value::Mesh(Rc::new(mesh))),
    ];
    for (i, mode) in modes.into_iter().enumerate() {
        let carrier = it.nodes.add([0.0; 3], 0.0)?;
        let participation = (1..).zip(mode.participation).map(|(d, v)| (Key::Int(d), Value::real(v)));
        let one = table([
            (word("SOUSTYPE"), Value::word("MODE")),
            (word("NUMERO_MODE"), Value::Int(mode.rank as i64)),
            (word("POINT_REPERE"), Value::Point(carrier)),
            (word("FREQUENCE"), Value::real(mode.frequency)),
            (word("MASSE_GENERALISEE"), Value::real(mode.generalized_mass)),
            (word("DEFORMEE_MODALE"), Value::NodeField(Rc::new(mode.shape))),
            (word("DEPLACEMENTS_GENERALISES"), table(participation)),
        ]);
        entries.push((Key::Int(i as i64 + 1), one));
    }
    Ok(table([(word("SOUSTYPE"), Value::word("BASE_MODALE")), (word("MODES"), table(entries))]))
}

pub fn gradient(it: &mut Interp, args: &mut Args) -> Out {
    let model = args.need_model()?;
    let solution = args.need_node_field()?;
    args.elem_fields();
    let g = gf::gradient(&it.nodes, &model, &solution)?;
    Ok(vec![Value::ElemField(Rc::new(g))])
}
