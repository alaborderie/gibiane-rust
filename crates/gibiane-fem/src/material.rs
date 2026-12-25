//! Material and section parameters (`MATE`, `CARA`).

use crate::model_error;
use crate::property_law;
use crate::shape::{RulePoint, shape, stiffness_rule};
use gibiane_core::mesh::{cross, unit};
use gibiane_core::{
    Behaviour, Curve, ElemField, ElemKind, Error, FieldZone, Model, ModelZone, Physics, Points, Real, Result,
    Source, Space,
};
use std::borrow::Cow;
use std::cell::RefCell;
use std::collections::BTreeSet;
use std::rc::Rc;

const THERMAL: &[&str] = &["K", "C", "RHO", "TINI"];
const PHASE: &[&str] = &["K", "C", "RHO", "TINI", "TPHA", "QLAT"];
const ELASTIC: &[&str] = &["YOUN", "NU", "RHO", "ALPH", "TREF", "TALP", "VISQ"];
const ORTHOTROPIC: &[&str] = &[
    "YG1", "YG2", "YG3", "NU12", "NU23", "NU13", "G12", "G23", "G13", "ALP1", "ALP2", "ALP3", "TREF", "TALP",
    "RHO",
];
const ORTHOTROPIC_THERMAL: &[&str] = &["K1", "K2", "K3", "C", "RHO", "TINI"];
const DIFFUSION: &[&str] = &["KD", "CDIF"];
const ORTHOTROPIC_DIFFUSION: &[&str] = &["KD1", "KD2", "KD3", "CDIF"];
/// Material axes 1 and 2; the global axes without them.
const DIRECTIONS: [&str; 6] = ["V1X", "V1Y", "V1Z", "V2X", "V2Y", "V2Z"];
const LIQUID: &[&str] = &["RHO", "CSON", "RORF", "CREF"];
const POROUS: &[&str] = &["YOUN", "NU", "COB", "MOB", "PERM", "VISC", "VISQ"];
const PLASTIC: &[&str] = &["SIGY", "H", "TRAC", "ECRO"];
const BEAM: &[&str] =
    &["SECT", "INRY", "INRZ", "TORS", "SECY", "SECZ", "VX", "VY", "VZ", "DX", "DY", "DZ", "OMEG"];

/// Names of the size that completes the elements of a zone to a volume: the
/// section of lines and points, the thickness of surfaces and of their edges.
pub fn section_names(zone: &ModelZone) -> &'static [&'static str] {
    let filled = zone.support.kind.dim() + usize::from(zone.physics.is_exchange());
    match filled {
        _ if zone.space.is_revolution() => &[],
        0 | 1 => &["SECT"],
        2 => &["DIM3", "EPAI"],
        _ => &[],
    }
}

/// Rejects a name that no zone of the model can use.
pub fn check_parameter(model: &Model, name: &str) -> Result<()> {
    let known = |z: &ModelZone| {
        let orthotropic = z.behaviour == Behaviour::Orthotropic;
        let base = match z.physics {
            Physics::Conduction if orthotropic => ORTHOTROPIC_THERMAL,
            Physics::Conduction if z.behaviour == Behaviour::PhaseChange => PHASE,
            Physics::Conduction => THERMAL,
            // A plane has no third direction of diffusion.
            Physics::Diffusion(_) if orthotropic && z.space.dim() < 3 => &["KD1", "KD2", "CDIF"],
            Physics::Diffusion(_) if orthotropic => ORTHOTROPIC_DIFFUSION,
            Physics::Diffusion(_) => DIFFUSION,
            Physics::Convection => &["H", "TE"],
            Physics::Radiation => &["EMIS", "TE"],
            // The size of an interface is that of the fluid behind it.
            Physics::Liquid | Physics::Interface => LIQUID,
            Physics::Porous => POROUS,
            _ if orthotropic => ORTHOTROPIC,
            _ => ELASTIC,
        };
        let section: &[&str] = match z.physics {
            Physics::Beam | Physics::Timoshenko => BEAM,
            Physics::Bar => &["SECT"],
            Physics::Coq2 | Physics::Dkt | Physics::Coq4 => &["EPAI"],
            _ => section_names(z),
        };
        // `VISQ` is another viscosity than that of the laws that depend on time.
        let timed = z.behaviour.is_viscoelastic() || z.behaviour.is_viscoplastic();
        (base.contains(&name) && !(timed && name == "VISQ"))
            || crate::viscoplast::is_parameter(z.behaviour, name)
            || crate::visco::is_parameter(z.behaviour, name)
            || section.contains(&name)
            || (orthotropic && DIRECTIONS.contains(&name))
            || (z.behaviour.is_plastic() && PLASTIC.contains(&name))
            || (z.behaviour == Behaviour::Damage && crate::damage::PARAMETERS.contains(&name))
    };
    if model.zones.iter().any(known) {
        Ok(())
    } else {
        Err(model_error(format!("parametre {name} inconnu pour ce modele")))
    }
}

/// Refuses a uniform value that a law of the model cannot use.
pub fn check_value(model: &Model, name: &str, value: f64) -> Result<()> {
    let damaged = |z: &ModelZone| z.behaviour == Behaviour::Damage;
    if name == "TINI" && !value.is_finite() {
        return Err(Error::value(format!("TINI = {value:E} : la temperature initiale doit etre finie")));
    }
    if model.zones.iter().any(damaged) {
        crate::damage::check(name, value)?;
    }
    if model.zones.iter().any(|z| z.behaviour.is_viscoelastic()) {
        crate::visco::check(name, value)?;
    }
    if model.zones.iter().any(|z| z.behaviour.is_viscoplastic() && z.behaviour != Behaviour::Norton) {
        crate::viscoplast::check(name, value)?;
    }
    if model.zones.iter().any(|z| z.behaviour == Behaviour::Norton) {
        crate::norton::check(name, value)?;
    }
    if model.zones.iter().any(|z| z.physics.species().is_some()) {
        check_diffusion(name, value)?;
    }
    Ok(())
}

/// Refuses a diffusivity or capacity that is not positive, and any value that is
/// not finite. A species that stores nothing is one without `CDIF`.
pub fn check_diffusion(name: &str, value: f64) -> Result<()> {
    let positive = DIFFUSION.contains(&name) || ORTHOTROPIC_DIFFUSION.contains(&name);
    if value.is_finite() && (value > 0.0 || !positive) {
        return Ok(());
    }
    let wanted = if positive { "fini et strictement positif" } else { "fini" };
    Err(Error::value(format!("DIFFUSION : {name} = {value:E} doit etre {wanted}")))
}

/// Uniform parameters over every zone of the model.
pub fn characteristics<V: Into<Real> + Copy>(model: &Model, params: &[(String, V)]) -> ElemField {
    let given: Vec<(String, Real)> = params.iter().map(|(name, v)| (name.clone(), (*v).into())).collect();
    let zones = model
        .zones
        .iter()
        .map(|z| {
            let mut zone = FieldZone::new(z.support.clone(), Points::Constant, 1);
            let uniform = |(name, v): &(String, Real)| (name.clone(), vec![v.value(); z.support.len()]);
            zone.comps = given.iter().map(uniform).collect();
            zone.given.clone_from(&given);
            zone
        })
        .collect();
    ElemField { zones, subtype: "CARACTERISTIQUES".into() }
}

/// Joins the material and section fields given to one operator.
pub fn merge(fields: &[Rc<ElemField>]) -> Result<ElemField> {
    let mut out = ElemField::default();
    for f in fields {
        out = out.union(f)?;
    }
    Ok(out)
}

/// Parameters, or any other element field, on one zone of the model.
pub struct Properties<'a> {
    fields: Vec<&'a FieldZone>,
    zone: &'a ModelZone,
    /// Uniform parameters that replace those of the fields.
    replaced: Vec<(&'static str, f64)>,
    /// Names of the parameters of the fields read so far.
    read: RefCell<BTreeSet<String>>,
}

pub struct Property<'a> {
    values: Cow<'a, [f64]>,
    per_elem: usize,
}

impl Property<'_> {
    /// Value at an integration point; a constant field ignores `gauss`.
    pub fn at(&self, elem: usize, gauss: usize) -> f64 {
        self.values[elem * self.per_elem + if self.per_elem == 1 { 0 } else { gauss }]
    }
}

impl<'a> Properties<'a> {
    pub fn new(field: &'a ElemField, zone: &'a ModelZone) -> Self {
        Self {
            fields: field.zones.iter().filter(|z| z.support.same_support(&zone.support)).collect(),
            zone,
            replaced: Vec::new(),
            read: RefCell::default(),
        }
    }

    pub fn has(&self, name: &str) -> bool {
        self.fields.iter().any(|z| z.comp(name).is_some())
    }

    /// The number given for a uniform parameter.
    pub fn given(&self, name: &str) -> Option<Real> {
        self.fields.iter().find(|z| z.comp(name).is_some())?.given(name)
    }

    pub fn replace(&mut self, name: &'static str, value: f64) {
        self.replaced.push((name, value));
    }

    /// Where the parameters read so far come from, and the sum of their relative errors
    /// beyond round-off. `None` when one is only known by its doubles.
    pub fn origin(&self) -> Option<(Source, f64)> {
        let mut error = 0.0;
        let read = self.read.borrow();
        let parameters = read.iter().map(|name| {
            let given = self.given(name)?;
            let (value, off) = given.estimate();
            if given.base().is_some() && off > 0.0 {
                error += off / value.abs();
            }
            Some((name, given.identity()))
        });
        let source = Source::of(&parameters.collect::<Option<Vec<_>>>()?);
        Some((source, error))
    }

    /// Values of `name` at the points of an integration rule.
    pub fn get(&self, name: &str, rule: &[RulePoint]) -> Result<Option<Property<'a>>> {
        if let Some((_, value)) = self.replaced.iter().find(|r| r.0 == name) {
            let values = Cow::Owned(vec![*value; self.zone.support.len()]);
            return Ok(Some(Property { values, per_elem: 1 }));
        }
        if let Some(curve) = self.curve(name) {
            let constant = property_law::constant(curve).filter(|_| property_law::NAMES.contains(&name));
            let Some(value) = constant else {
                return Err(Error::unsupported(format!(
                    "parametre {name} variable (EVOLUTIO) sans temperature : utiliser PASAPAS, \
                     ou VARI 'NUAG' modele materiau temperature"
                )));
            };
            if self.fields.iter().any(|z| z.comp(name).is_some()) {
                return Err(model_error(format!("parametre {name} donne deux fois")));
            }
            let values = Cow::Owned(vec![value; self.zone.support.len()]);
            return Ok(Some(Property { values, per_elem: 1 }));
        }
        let found = self.fields.iter().find_map(|z| z.comp(name).map(|v| (z, v)));
        let Some((field, values)) = found else {
            return Ok(None);
        };
        self.read.borrow_mut().insert(name.to_owned());
        let per_elem = field.per_elem;
        if per_elem == 1 {
            return Ok(Some(Property { values: Cow::Borrowed(values), per_elem }));
        }
        let kind = self.zone.support.kind;
        let own = stiffness_rule(self.zone);
        let weights: Vec<Vec<f64>> = match field.points {
            Points::Nodes if per_elem == kind.nodes() => {
                rule.iter().map(|p| Ok(shape(kind, p.0)?.0)).collect::<Result<_>>()?
            }
            Points::Gauss if own == rule && per_elem == rule.len() => {
                return Ok(Some(Property { values: Cow::Borrowed(values), per_elem }));
            }
            // Linear function through the three points of a TRI6 or a DKT, or
            // the four of a TE10.
            Points::Gauss
                if matches!(
                    (kind, own.len()),
                    (ElemKind::Tri6 | ElemKind::Tri3, 3) | (ElemKind::Te10, 4)
                ) && per_elem == own.len() =>
            {
                rule.iter()
                    .map(|p| shape(kind.linear(), p.0).map(|s| simplex_fit(&s.0)))
                    .collect::<Result<_>>()?
            }
            _ => {
                return Err(model_error(format!(
                    "composante {name} definie ailleurs qu'aux points d'integration"
                )));
            }
        };
        let sampled = values
            .chunks_exact(per_elem)
            .flat_map(|at| weights.iter().map(move |w| w.iter().zip(at).map(|(a, b)| a * b).sum::<f64>()))
            .collect();
        Ok(Some(Property { values: Cow::Owned(sampled), per_elem: rule.len() }))
    }

    pub fn curve(&self, name: &str) -> Option<&'a Curve> {
        self.fields.iter().find_map(|z| z.curve(name))
    }

    pub fn require(&self, name: &str, rule: &[RulePoint]) -> Result<Property<'a>> {
        self.get(name, rule)?.ok_or_else(|| {
            model_error(format!(
                "parametre {name} absent du materiau pour les elements {}",
                self.zone.support.kind.name()
            ))
        })
    }

    /// First of `names` that is defined.
    pub fn first(&self, names: &[&str], rule: &[RulePoint]) -> Result<Option<Property<'a>>> {
        for name in names {
            if let Some(found) = self.get(name, rule)? {
                return Ok(Some(found));
            }
        }
        Ok(None)
    }
}

/// Weights of the points `1/6, 1/6, 2/3` of a triangle, or of the four points of
/// a tetrahedron, in the linear function they define, at the given barycentric
/// coordinates.
pub fn simplex_fit(barycentric: &[f64]) -> Vec<f64> {
    let (slope, offset) = match barycentric.len() {
        3 => (2.0, 1.0 / 3.0),
        _ => (5f64.sqrt(), (5f64.sqrt() - 1.0) / 4.0),
    };
    barycentric.iter().map(|l| slope * l - offset).collect()
}

fn check_poisson(space: Space, nu: f64) -> Result<()> {
    let limit = if space == Space::PlaneStress { 1.0 } else { 0.5 };
    if nu <= -1.0 || nu >= limit || !nu.is_finite() {
        return Err(model_error(format!("coefficient de Poisson {nu} hors limites")));
    }
    Ok(())
}

/// Out-of-plane elastic strain that cancels `SMZZ` in plane stress.
pub fn free_thickness_strain(nu: f64, xx: f64, yy: f64) -> Result<f64> {
    check_poisson(Space::PlaneStress, nu)?;
    Ok(-nu / (1.0 - nu) * (xx + yy))
}

/// Strain or stress components, normal ones first. Bars use the first only,
/// plane and axisymmetric modes the first four.
pub type Tensor = [f64; 6];
pub type Matrix6 = [[f64; 6]; 6];

pub fn apply(m: &Matrix6, x: &Tensor) -> Tensor {
    m.map(|row| row.iter().zip(x).map(|(a, b)| a * b).sum())
}

/// Linear elasticity at one point, in the global axes.
pub struct Hooke {
    /// Zero third row and column in plane stress.
    pub stiffness: Matrix6,
    /// Out-of-plane strains included.
    pub compliance: Matrix6,
}

/// Elastic constants over a zone.
pub struct Elasticity<'a> {
    space: Space,
    moduli: Moduli<'a>,
}

#[allow(clippy::large_enum_variant)] // One per zone, never stored in bulk.
enum Moduli<'a> {
    Bar(Property<'a>),
    Isotropic {
        young: Property<'a>,
        nu: Property<'a>,
    },
    Orthotropic {
        young: [Option<Property<'a>>; 3],
        /// `NU12`, `NU13` and `NU23`: contraction along the second axis under a
        /// stress along the first.
        nu: [Option<Property<'a>>; 3],
        /// `G12`, `G13` and `G23`.
        shear: [Option<Property<'a>>; 3],
        axes: Axes<'a>,
    },
}

impl<'a> Elasticity<'a> {
    /// `modulus` is `YOUN`, or `VISQ` for viscous stresses.
    pub fn new(
        zone: &'a ModelZone,
        props: &Properties<'a>,
        modulus: &str,
        rule: &[RulePoint],
    ) -> Result<Self> {
        let moduli = if zone.behaviour == Behaviour::Orthotropic {
            if modulus != "YOUN" {
                return Err(gibiane_core::Error::unsupported(format!("{modulus} d'un materiau orthotrope")));
            }
            let planar = zone.space == Space::PlaneStress;
            // What plane stress does without only serves to find EPZZ.
            let get = |name: &str, needed: bool| {
                if needed { props.require(name, rule).map(Some) } else { props.get(name, rule) }
            };
            let solid = zone.space == Space::Solid;
            Moduli::Orthotropic {
                young: [get("YG1", true)?, get("YG2", true)?, get("YG3", !planar)?],
                nu: [get("NU12", true)?, get("NU13", !planar)?, get("NU23", !planar)?],
                shear: [get("G12", true)?, get("G13", solid)?, get("G23", solid)?],
                axes: Axes::new(zone, props, rule)?,
            }
        } else if zone.physics == Physics::Bar {
            Moduli::Bar(props.require(modulus, rule)?)
        } else {
            Moduli::Isotropic { nu: props.require("NU", rule)?, young: props.require(modulus, rule)? }
        };
        Ok(Self { space: zone.space, moduli })
    }

    pub fn at(&self, e: usize, g: usize) -> Result<Hooke> {
        match &self.moduli {
            Moduli::Bar(young) => {
                let young = young.at(e, g);
                let (mut stiffness, mut compliance) = ([[0.0; 6]; 6], [[0.0; 6]; 6]);
                stiffness[0][0] = young;
                compliance[0][0] = 1.0 / young;
                Ok(Hooke { stiffness, compliance })
            }
            Moduli::Isotropic { young, nu } => isotropic(self.space, young.at(e, g), nu.at(e, g)),
            Moduli::Orthotropic { young, nu, shear, axes } => {
                let at = |p: &Option<Property>| p.as_ref().map(|p| p.at(e, g));
                let young = [0, 1, 2].map(|i| at(&young[i]));
                let nu = [0, 1, 2].map(|i| at(&nu[i]).unwrap_or(0.0));
                let shear = [0, 1, 2].map(|i| at(&shear[i]));
                let law = orthotropic(self.space, young, nu, shear)?;
                Ok(law.turned(&axes.at(e, g)?))
            }
        }
    }
}

pub fn isotropic(space: Space, young: f64, nu: f64) -> Result<Hooke> {
    check_poisson(space, nu)?;
    let shear = young / (2.0 * (1.0 + nu));
    let (mut stiffness, mut compliance) = ([[0.0; 6]; 6], [[0.0; 6]; 6]);
    let (own, other) = if space == Space::PlaneStress {
        let c = young / (1.0 - nu * nu);
        (c, c * nu)
    } else {
        let c = young / ((1.0 + nu) * (1.0 - 2.0 * nu));
        (c * (1.0 - nu), c * nu)
    };
    let kept = if space == Space::PlaneStress { 2 } else { 3 };
    for i in 0..3 {
        for j in 0..3 {
            if i < kept && j < kept {
                stiffness[i][j] = if i == j { own } else { other };
            }
            compliance[i][j] = if i == j { 1.0 } else { -nu } / young;
        }
        stiffness[i + 3][i + 3] = shear;
        compliance[i + 3][i + 3] = 1.0 / shear;
    }
    Ok(Hooke { stiffness, compliance })
}

/// Elasticity in the material axes.
fn orthotropic(
    space: Space,
    young: [Option<f64>; 3],
    [nu12, nu13, nu23]: [f64; 3],
    shear: [Option<f64>; 3],
) -> Result<Hooke> {
    let given = young.iter().chain(&shear).flatten();
    if given.clone().any(|v| *v <= 0.0 || !v.is_finite()) {
        return Err(model_error("ORTHOTROPE : module nul ou negatif"));
    }
    let [e1, e2, e3] = young.map(|e| e.map_or(0.0, |e| 1.0 / e));
    let normal = [[e1, -nu12 * e1, -nu13 * e1], [-nu12 * e1, e2, -nu23 * e2], [-nu13 * e1, -nu23 * e2, e3]];
    let size = if space == Space::PlaneStress { 2 } else { 3 };
    let inverse = invert_positive(&normal, size)
        .ok_or_else(|| model_error("ORTHOTROPE : coefficients de Poisson incompatibles avec les modules"))?;
    let (mut stiffness, mut compliance) = ([[0.0; 6]; 6], [[0.0; 6]; 6]);
    for i in 0..3 {
        stiffness[i][..3].copy_from_slice(&inverse[i]);
        compliance[i][..3].copy_from_slice(&normal[i]);
        if let Some(g) = shear[i] {
            stiffness[i + 3][i + 3] = g;
            compliance[i + 3][i + 3] = 1.0 / g;
        }
    }
    Ok(Hooke { stiffness, compliance })
}

/// Inverse of the leading `n x n` part of a symmetric matrix, zero elsewhere, or
/// `None` unless that part is positive definite.
fn invert_positive(m: &[[f64; 3]; 3], n: usize) -> Option<[[f64; 3]; 3]> {
    let mut a = *m;
    let mut out = [[0.0; 3]; 3];
    (0..n).for_each(|i| out[i][i] = 1.0);
    for k in 0..n {
        let pivot = a[k][k];
        if pivot.is_nan() || pivot <= 1e-14 * m[k][k] {
            return None;
        }
        let (row, own) = (a[k], out[k]);
        for i in 0..n {
            let factor = if i == k { 1.0 - 1.0 / pivot } else { a[i][k] / pivot };
            for j in 0..n {
                a[i][j] -= factor * row[j];
                out[i][j] -= factor * own[j];
            }
        }
    }
    Some(out)
}

/// Rows: the material axes in global coordinates.
type Frame = [[f64; 3]; 3];

/// Material axes over a zone, from `V1X`..`V2Z`.
struct Axes<'a> {
    planar: bool,
    given: Option<Vec<Option<Property<'a>>>>,
}

impl<'a> Axes<'a> {
    fn new(zone: &ModelZone, props: &Properties<'a>, rule: &[RulePoint]) -> Result<Self> {
        let given: Vec<_> = DIRECTIONS.iter().map(|n| props.get(n, rule)).collect::<Result<_>>()?;
        let given = given.iter().any(Option::is_some).then_some(given);
        Ok(Self { planar: zone.space != Space::Solid, given })
    }

    fn at(&self, e: usize, g: usize) -> Result<Frame> {
        let Some(given) = &self.given else {
            return Ok([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        };
        let v = |i: usize| given[i].as_ref().map_or(0.0, |p| p.at(e, g));
        let degenerate = |_| model_error("DIRECTION : axes d'orthotropie nuls ou paralleles");
        let first = unit([v(0), v(1), v(2)]).map_err(degenerate)?;
        let third = if self.planar {
            [0.0, 0.0, 1.0]
        } else {
            unit(cross(first, [v(3), v(4), v(5)])).map_err(degenerate)?
        };
        Ok([first, cross(third, first), third])
    }
}

/// Rank of the pairs of axes in the order of [`Tensor`].
const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// Matrix giving the stress components in the axes `frame`.
fn stress_rotation(frame: &Frame) -> Matrix6 {
    PAIRS.map(|(a, b)| {
        PAIRS.map(|(i, j)| {
            let direct = frame[a][i] * frame[b][j];
            if i == j { direct } else { direct + frame[a][j] * frame[b][i] }
        })
    })
}

/// `t^T m t`
fn congruence(t: &Matrix6, m: &Matrix6) -> Matrix6 {
    let mut out = [[0.0; 6]; 6];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            *v = (0..6).map(|k| t[k][i] * (0..6).map(|l| m[k][l] * t[l][j]).sum::<f64>()).sum();
        }
    }
    out
}

impl Hooke {
    pub fn stress(&self, eps: &Tensor) -> Tensor {
        apply(&self.stiffness, eps)
    }

    /// Elastic strain under a stress, out-of-plane components included.
    pub fn strain(&self, sig: &Tensor) -> Tensor {
        apply(&self.compliance, sig)
    }

    /// The same law seen from the global axes.
    fn turned(&self, frame: &Frame) -> Self {
        let stress = stress_rotation(frame);
        // Engineering shears double the terms that couple them to normal strains.
        let mut strain = stress;
        for row in &mut strain[..3] {
            row[3..].iter_mut().for_each(|v| *v *= 0.5);
        }
        for row in &mut strain[3..] {
            row[..3].iter_mut().for_each(|v| *v *= 2.0);
        }
        Self {
            stiffness: congruence(&strain, &self.stiffness),
            compliance: congruence(&stress, &self.compliance),
        }
    }
}

/// Symmetric second-order property in the global axes: conductivity, or
/// expansion under a unit temperature.
pub struct Conduction<'a> {
    uniform: Option<Property<'a>>,
    principal: Vec<Property<'a>>,
    axes: Axes<'a>,
    kind: Tensorial,
}

/// A conductivity or a diffusivity must be positive; an expansion has any sign.
#[derive(Clone, Copy, PartialEq)]
enum Tensorial {
    Conductivity,
    Diffusivity,
    Expansion,
}

impl<'a> Conduction<'a> {
    /// The conductivity of a thermal zone, or the diffusivity of a species.
    pub fn new(zone: &ModelZone, props: &Properties<'a>, rule: &[RulePoint]) -> Result<Self> {
        let kind = if zone.physics.is_thermal() { Tensorial::Conductivity } else { Tensorial::Diffusivity };
        Self::named(zone, props, rule, kind)
    }

    pub fn expansion(zone: &ModelZone, props: &Properties<'a>, rule: &[RulePoint]) -> Result<Self> {
        Self::named(zone, props, rule, Tensorial::Expansion)
    }

    fn named(zone: &ModelZone, props: &Properties<'a>, rule: &[RulePoint], kind: Tensorial) -> Result<Self> {
        let (uniform, principal) = match kind {
            Tensorial::Conductivity => ("K", ["K1", "K2", "K3"]),
            Tensorial::Diffusivity => ("KD", ["KD1", "KD2", "KD3"]),
            Tensorial::Expansion => ("ALPH", ["ALP1", "ALP2", "ALP3"]),
        };
        let axes = Axes::new(zone, props, rule)?;
        if zone.behaviour != Behaviour::Orthotropic {
            let uniform = Some(props.require(uniform, rule)?);
            return Ok(Self { uniform, principal: Vec::new(), axes, kind });
        }
        // Conduction ignores the direction across a plane; expansion does not.
        let mechanical = !zone.physics.is_scalar() && zone.space != Space::PlaneStress;
        let count = if mechanical { 3 } else { zone.space.dim() };
        let principal = principal[..count].iter().map(|n| props.require(n, rule)).collect::<Result<_>>()?;
        Ok(Self { uniform: None, principal, axes, kind })
    }

    pub fn at(&self, e: usize, g: usize) -> Result<[[f64; 3]; 3]> {
        let check = |k: f64| match self.kind {
            Tensorial::Conductivity if !(k > 0.0 && k.is_finite()) => {
                Err(model_error(format!("conductivite {k:E} nulle ou negative")))
            }
            Tensorial::Diffusivity => check_diffusion("KD", k).map(|()| k),
            _ => Ok(k),
        };
        if let Some(k) = &self.uniform {
            let k = check(k.at(e, g))?;
            return Ok([[k, 0.0, 0.0], [0.0, k, 0.0], [0.0, 0.0, k]]);
        }
        let frame = self.axes.at(e, g)?;
        let mut out = [[0.0; 3]; 3];
        for (axis, k) in frame.iter().zip(&self.principal) {
            let k = check(k.at(e, g))?;
            for (i, row) in out.iter_mut().enumerate() {
                row.iter_mut().zip(axis).for_each(|(v, a)| *v += k * axis[i] * a);
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diffusion_parameters_are_finite_and_positive() {
        for name in ["KD", "KD1", "KD2", "KD3", "CDIF"] {
            assert!(check_diffusion(name, 1e-300).is_ok());
            for value in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                let error = check_diffusion(name, value).unwrap_err();
                assert_eq!(error.kind, gibiane_core::ErrorKind::Value, "{name} {value}");
            }
        }
        assert!(check_diffusion("V1X", -1.0).is_ok() && check_diffusion("V1X", f64::NAN).is_err());
    }

    #[test]
    fn an_initial_temperature_is_finite() {
        let model = Model::default();
        assert!(check_value(&model, "TINI", -273.15).is_ok());
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let error = check_value(&model, "TINI", value).unwrap_err();
            assert_eq!(error.kind, gibiane_core::ErrorKind::Value, "{value}");
        }
    }
}
