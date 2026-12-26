//! Finite element models (`MMODEL`).

use crate::{NodeId, NodeStore, Species, Zone, options::Options};
use std::borrow::Cow;
use std::rc::Rc;

/// Calculation mode of the global options, frozen into each model.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Space {
    Line,
    PlaneStress,
    PlaneStrain,
    /// Plane strain whose section also stretches and turns as a whole: `UZ`, `RX`
    /// and `RY` of one support point, which the mesh need not hold. The options
    /// may lack the point, and so do models without these unknowns.
    GeneralizedPlaneStrain(Option<NodeId>),
    /// Radius along X, axis of revolution along Y; integrals cover the full turn.
    Axisymmetric,
    /// Harmonic of that rank around the axis of revolution: `UR`, `UZ` and the
    /// normal stresses vary as `cos(n t)`, `UT` as `sin(n t)`. Unknowns are the
    /// amplitudes. Integrals cover the full turn.
    Fourier(u16),
    Solid,
}

impl Space {
    pub fn dim(self) -> usize {
        match self {
            Self::Line => 1,
            Self::PlaneStress
            | Self::PlaneStrain
            | Self::GeneralizedPlaneStrain(_)
            | Self::Axisymmetric
            | Self::Fourier(_) => 2,
            Self::Solid => 3,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Line => "UNIDPLAN",
            Self::PlaneStress => "PLANCONT",
            Self::PlaneStrain => "PLANDEFO",
            Self::GeneralizedPlaneStrain(_) => "PLANGENE",
            Self::Axisymmetric => "AXIS",
            Self::Fourier(_) => "FOUR",
            Self::Solid => "TRID",
        }
    }

    pub fn translations(self) -> &'static [&'static str] {
        match self {
            Self::Axisymmetric => &["UR", "UZ"],
            Self::Fourier(_) => &["UR", "UZ", "UT"],
            _ => &["UX", "UY", "UZ"][..self.dim()],
        }
    }

    /// Length, or number, that a point of the meshed section stands for: the
    /// integral over the turn of `1` or of `cos(n t)^2` times the radius.
    pub fn turn(self, radius: f64) -> f64 {
        match self {
            Self::Axisymmetric | Self::Fourier(0) => 2.0 * std::f64::consts::PI * radius,
            Self::Fourier(_) => std::f64::consts::PI * radius,
            _ => 1.0,
        }
    }

    pub fn is_revolution(self) -> bool {
        matches!(self, Self::Axisymmetric | Self::Fourier(_))
    }

    pub fn is_generalized(self) -> bool {
        matches!(self, Self::GeneralizedPlaneStrain(_))
    }

    /// Support point of the unknowns of the whole section.
    pub fn pole(self) -> Option<NodeId> {
        if let Self::GeneralizedPlaneStrain(pole) = self { pole } else { None }
    }

    /// The same mode after `ELIM` merged nodes.
    pub fn canonical(self, nodes: &NodeStore) -> Self {
        match self {
            Self::GeneralizedPlaneStrain(pole) => {
                Self::GeneralizedPlaneStrain(pole.map(|n| nodes.canonical(n)))
            }
            other => other,
        }
    }

    pub fn rotations(self) -> &'static [&'static str] {
        match self {
            // Those of the support point are named one by one.
            Self::Line | Self::Fourier(_) | Self::GeneralizedPlaneStrain(_) => &[],
            Self::PlaneStress | Self::PlaneStrain => &["RZ"],
            Self::Axisymmetric => &["RT"],
            Self::Solid => &["RX", "RY", "RZ"],
        }
    }
}

impl From<&Options> for Space {
    fn from(o: &Options) -> Self {
        o.space
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Physics {
    Bar,
    /// Euler-Bernoulli `POUT`.
    Beam,
    /// Shear-flexible `TIMO`.
    Timoshenko,
    /// Continuum elasticity.
    Elastic,
    Conduction,
    /// Exchange `H (TE - T)` through the boundary of a thermal domain.
    Convection,
    /// Exchange `EMIS sigma (TE^4 - T^4)` with a black outside.
    Radiation,
    /// Thin shell of revolution or cylinder on `SEG2`.
    Coq2,
    /// Thin flat shell on `TRI3`, discrete Kirchhoff bending.
    Dkt,
    /// Shear-flexible shell on `QUA4`.
    Coq4,
    /// Compressible fluid at rest, small motions: `P` and the potential `PI`.
    Liquid,
    /// Surface where a fluid pushes a structure (`LIQUIDE RACCORD`).
    Interface,
    /// Saturated porous solid: displacements and the pore pressure `P`.
    Porous,
    /// Fickian diffusion of a species in a solid.
    Diffusion(Species),
}

impl Physics {
    pub fn is_thermal(self) -> bool {
        matches!(self, Self::Conduction | Self::Convection | Self::Radiation)
    }

    pub fn species(self) -> Option<Species> {
        if let Self::Diffusion(s) = self { Some(s) } else { None }
    }

    /// Has a temperature or a concentration for only unknown, and no displacement.
    pub fn is_scalar(self) -> bool {
        self.is_thermal() || self.species().is_some()
    }

    /// Exchange with the outside, carried by the boundary of a domain.
    pub fn is_exchange(self) -> bool {
        matches!(self, Self::Convection | Self::Radiation)
    }

    pub fn is_shell(self) -> bool {
        matches!(self, Self::Coq2 | Self::Dkt | Self::Coq4)
    }

    /// Has a pressure `P` among its unknowns.
    pub fn has_pressure(self) -> bool {
        matches!(self, Self::Liquid | Self::Interface | Self::Porous)
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Bar => "BARR",
            Self::Beam => "POUT",
            Self::Timoshenko => "TIMO",
            Self::Elastic => "MASSIF",
            Self::Conduction => "CONDUCTION",
            Self::Convection => "CONVECTION",
            Self::Radiation => "RAYONNEMENT",
            Self::Coq2 => "COQ2",
            Self::Dkt => "DKT",
            Self::Coq4 => "COQ4",
            Self::Liquid => "LIQUIDE",
            Self::Interface => "RACCORD",
            Self::Porous => "POREUX",
            Self::Diffusion(_) => "DIFFUSION",
        }
    }
}

/// Constitutive behaviour of the material of a zone.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Behaviour {
    #[default]
    Isotropic,
    Orthotropic,
    /// Von Mises plasticity whose yield surface grows.
    PlasticIsotropic,
    /// Von Mises plasticity whose yield surface moves (Prager).
    PlasticKinematic,
    /// Von Mises plasticity whose yield surface never changes.
    PlasticPerfect,
    /// Conduction with the latent heat of a phase change (`PHASE`).
    PhaseChange,
    /// Isotropic scalar damage of Mazars (`ENDOMMAGEMENT`).
    Damage,
    /// Generalised Maxwell viscoelasticity (`FLUAGE MAXWELL`).
    Maxwell,
    /// Kelvin-Voigt chain (`FLUAGE KELVIN`).
    Kelvin,
    /// Perzyna viscoplasticity without hardening (`VISCOPLASTIQUE PARFAIT`).
    ViscoplasticPerfect,
    /// Viscoplasticity with isotropic and recovering kinematic hardening
    /// (`VISCOPLASTIQUE CHABOCHE`).
    ViscoplasticChaboche,
    /// Norton's creep, hardened by the strain (`FLUAGE NORTON`).
    Norton,
}

impl Behaviour {
    pub fn is_viscoelastic(self) -> bool {
        matches!(self, Self::Maxwell | Self::Kelvin)
    }

    /// Flows in time along the stress deviator, by the implicit scheme that
    /// `VISCOPLASTIQUE` and `FLUAGE NORTON` share.
    pub fn is_viscoplastic(self) -> bool {
        matches!(self, Self::ViscoplasticPerfect | Self::ViscoplasticChaboche | Self::Norton)
    }

    /// Word of `MODE` before the name of a law that depends on time.
    pub fn time_law(self) -> Option<&'static str> {
        match self {
            Self::Maxwell | Self::Kelvin | Self::Norton => Some("FLUAGE"),
            Self::ViscoplasticPerfect | Self::ViscoplasticChaboche => Some("VISCOPLASTIQUE"),
            _ => None,
        }
    }

    pub fn is_plastic(self) -> bool {
        matches!(self, Self::PlasticIsotropic | Self::PlasticKinematic | Self::PlasticPerfect)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ModelZone {
    pub support: Rc<Zone>,
    pub physics: Physics,
    pub space: Space,
    pub behaviour: Behaviour,
    /// `'BBAR'` and the `IC..` elements: the dilatation of each element is replaced
    /// by its mean, so that a nearly incompressible material does not lock.
    pub mean_dilatation: bool,
}

impl ModelZone {
    pub fn new(support: Rc<Zone>, physics: Physics, space: Space) -> Self {
        Self { support, physics, space, behaviour: Behaviour::Isotropic, mean_dilatation: false }
    }

    /// Whether strains take the mean dilatation of their element. In plane stress
    /// the thickness is free to balance the dilatation, so nothing locks: the
    /// strains stay those of the displacements.
    pub fn averages_dilatation(&self) -> bool {
        self.mean_dilatation && self.space != Space::PlaneStress
    }

    /// Nodes of each element, then the support point of the unknowns of the whole
    /// section where there is one.
    pub fn elements(&self) -> impl Iterator<Item = Cow<'_, [NodeId]>> {
        with_pole(&self.support, self.space.pole())
    }

    /// Every node that carries an unknown of the zone.
    pub fn nodes(&self) -> impl Iterator<Item = NodeId> + '_ {
        self.support.conn.iter().copied().chain(self.space.pole())
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Model {
    pub zones: Vec<ModelZone>,
}

/// Nodes of each element of `support`, followed by `pole`.
pub(crate) fn with_pole(support: &Zone, pole: Option<NodeId>) -> impl Iterator<Item = Cow<'_, [NodeId]>> {
    support.elements().map(move |elem| match pole {
        None => Cow::Borrowed(elem),
        Some(pole) => Cow::Owned(elem.iter().copied().chain([pole]).collect()),
    })
}
