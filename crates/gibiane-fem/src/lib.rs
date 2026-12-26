//! Linear finite element kernel in double precision.
//!
//! Matrices follow standard theory: isoparametric bars, solids and conduction,
//! Hermite beams, consistent masses. Linear conditions on the unknowns are
//! enforced by Lagrange multipliers and the resulting symmetric indefinite
//! system is factorised directly with numerical pivoting. Plasticity, large
//! displacements, contact and time integration build on the same kernel.

mod absorbing;
mod algebra;
mod balance;
mod body;
mod column;
mod constitutive;
mod constraint;
mod damage;
mod dd;
mod eigen;
mod element;
mod energy;
mod evolution;
mod fluid;
mod follower;
mod harmonic;
mod inertia;
mod invariant;
mod krylov;
mod ldlt;
mod load;
mod lu;
mod material;
mod modal;
mod modular;
mod norton;
mod oscillator;
mod phase;
mod plan_gene;
mod plastic;
mod porous;
mod post;
mod property_law;
mod resonance;
mod shape;
mod shell;
mod skew;
mod solve;
mod soret;
mod sparse;
mod spectral;
mod stability;
mod tendon;
mod thermal;
mod varying;
mod visco;
mod viscoplast;
mod wide;

pub use absorbing::{Dashpots, Ground, GroundLayer};
pub use algebra::{
    bilinear, conditions_of, diagonal, diagonal_matrix, lump, multiply, with_exact_scales,
    without_cancellation,
};
pub use body::{Body, Tangent, geometric_stiffness, tangent_stiffness};
pub use column::{Control, Layer, Motion, Place, Share, deconvolve, rayleigh};
pub use constitutive::integrate;
pub use constraint::{ImposedValue, block, impose, linear_relation, reactions, rigid_body, same_value};
pub use element::{
    capacity, conductivity, convection, damping, mass, nodal_matrix, rayleigh_damping, stiffness,
};
pub use evolution::{Action, Energies, Inertia, Mechanics, Newmark, State, Structure, oscillator};
pub use follower::Follower;
pub use harmonic::{Part, impedance};
pub use inertia::{SignCount, inertia};
pub use invariant::{hooke_matrix, principal, von_mises, zero};
pub use krylov::{Iterative, Method, solve_iterative};
pub use load::{
    Direction, ElementPressure, Outside, Pressure, Radiation, STEFAN, convection_load, flux, nodal_forces,
    pressure, radiation, shell_pressure, source,
};
pub use material::{characteristics, check_parameter, check_value, merge};
pub use modal::{Mode, Wanted, modes};
pub use oscillator::{Oscillator, Response};
pub use phase::Latent;
pub use porous::{Consolidation, PorousState};
pub use post::{
    Location, Temperature, gradient, hooke_law, internal_forces, is_strain_or_stress, relocate, strain,
    stress, thermal_strain, thermal_stress, to_elements, to_nodes,
};
pub use property_law::{at_temperature, follows_temperature, initial_temperature, law_follows};
pub use shape::{stiffness_points, volume_weights};
pub use solve::{Solver, solve};
pub use soret::soret;
pub use spectral::{Dense, Pod, Spectrum, assemble_symmetric, diagonalize, pod, pod_by_unknowns};
pub use stability::check_step;
pub use tendon::{DrawIn, Friction, Stressed, check_cable, distance, stress_tendon, tendon_forces, transfer};
pub use thermal::{Heat, HeatOptions, HeatState, Supply};
pub use varying::{check_temperature_law, varies};

use gibiane_core::{Error, ErrorKind};

pub(crate) fn model_error(message: impl Into<String>) -> Error {
    Error::new(ErrorKind::Model, message)
}
