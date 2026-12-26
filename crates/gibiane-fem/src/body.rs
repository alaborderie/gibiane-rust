//! Forces, stresses and tangent stiffness of a structure for given
//! displacements: elastic, plastic or damaged materials, small or large displacements.
//!
//! Large displacements follow the total Lagrangian formulation: Green-Lagrange
//! strains and second Piola-Kirchhoff stresses on the initial geometry. The
//! small-strain material laws then stay valid for any rotation as long as the
//! strains themselves are small.

use crate::damage::{Damage, Mazars};
use crate::element::{
    add_upper, block, dot, mirror, stiffness, strain_columns, strain_points, thickness, zone_dofs,
};
use crate::material::{Elasticity, Matrix6, Properties, Tensor};
use crate::model_error;
use crate::plan_gene;
use crate::plastic::{Inelastic, Plasticity};
use crate::post::{TensorField, element_values, per_zone, strain_at, stress, tensor_names};
use crate::shape::{GaussPoint, gauss_points, stiffness_rule};
use crate::shell::{self, ShellLaw};
use crate::visco::{self, Viscosity};
use crate::viscoplast::{self, Viscoplasticity};
use gibiane_core::matrix::dual_of;
use gibiane_core::mesh::{norm, scale, unit};
use gibiane_core::{
    Behaviour, ElemField, Error, FieldZone, Model, ModelZone, Nature, NodeField, NodeStore, Physics, Points,
    Result, Space, Stiffness, StiffnessKind,
};

/// Components of `VARIABLES_INTERNES` where matter gets damaged: the damage, and
/// the largest equivalent strain met.
pub const DAMAGE_VARIABLES: &[&str] = &["D", "KAPP"];

/// What the material of one point remembers.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Past {
    Plastic(Inelastic),
    Damaged(Damage),
    Viscous(visco::State),
    Viscoplastic(viscoplast::State),
}

/// State of the integration points of each zone; empty where the material is
/// elastic.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Memory(Vec<Vec<Past>>);

/// Stiffness wanted along with the forces.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Tangent {
    /// Derivative of the forces.
    Consistent,
    /// The same with this share of the elastic stiffness where matter flows.
    Regular(f64),
    /// Without the growth of the damage: positive definite, and less steep.
    Secant,
}

/// Answer of a structure to a displacement.
pub struct Response {
    /// Internal forces.
    pub forces: NodeField,
    pub stress: ElemField,
    pub memory: Memory,
    /// Present when it was asked for.
    pub tangent: Option<Stiffness>,
    /// The tangent is the constant elastic stiffness.
    pub linear: bool,
    /// Matter is crushed or turned inside out at some integration point: these
    /// forces belong to no real configuration.
    pub inverted: bool,
    /// Size of the element forces before they balance at the nodes.
    pub magnitude: f64,
    /// Rounding that the forces of viscoplastic matter carry, by the elastic
    /// stresses that cancel in them. No rigid motion changes it.
    pub rounding: f64,
}

/// Rounding of a force, relative to the elastic ones that cancel in it.
const ROUNDING: f64 = 4.0 * f64::EPSILON;

/// The mechanical zones of a model with their material.
pub struct Body {
    model: Model,
    material: ElemField,
    /// `GRANDS_DEPLACEMENTS`
    large: bool,
}

impl Body {
    pub fn new(model: &Model, material: ElemField, large: bool) -> Result<Self> {
        if let Some(z) = model.zones.iter().find(|z| z.physics.has_pressure()) {
            return Err(Error::unsupported(format!("equilibre pas a pas pour {}", z.physics.name())));
        }
        let model = Model { zones: model.zones.iter().filter(|z| !z.physics.is_scalar()).cloned().collect() };
        let small_only = |z: &&ModelZone| !matches!(z.physics, Physics::Bar | Physics::Elastic);
        if let Some(z) = model.zones.iter().find(small_only).filter(|_| large) {
            return Err(Error::unsupported(format!("GRANDS_DEPLACEMENTS pour {}", z.physics.name())));
        }
        let timed = model.zones.iter().find_map(|z| z.behaviour.time_law());
        if let Some(law) = timed.filter(|_| large) {
            return Err(Error::unsupported(format!("GRANDS_DEPLACEMENTS avec {law}")));
        }
        if large {
            plan_gene::refuse(&model, "GRANDS_DEPLACEMENTS")?;
        }
        if large && model.zones.iter().any(|z| matches!(z.space, Space::Fourier(_))) {
            return Err(Error::unsupported("GRANDS_DEPLACEMENTS en mode FOUR"));
        }
        if large && model.zones.iter().any(|z| z.mean_dilatation) {
            return Err(Error::unsupported("GRANDS_DEPLACEMENTS avec BBAR ou un element incompressible"));
        }
        Ok(Self { model, material, large })
    }

    pub fn model(&self) -> &Model {
        &self.model
    }

    pub fn is_large(&self) -> bool {
        self.large
    }

    /// Whether some material loses its stiffness as it is strained.
    pub fn softens(&self) -> bool {
        self.model.zones.iter().any(|z| z.behaviour == Behaviour::Damage)
    }

    /// Whether some material creeps: its answer depends on the time elapsed.
    pub fn creeps(&self) -> bool {
        self.model.zones.iter().any(|z| z.behaviour.is_viscoelastic() || z.behaviour.is_viscoplastic())
    }

    /// Whether all the matter that flows is viscoplastic: its stiffness vanishes
    /// at rest at most, unlike that of perfect plasticity.
    pub fn only_flows_in_time(&self) -> bool {
        let any = |of: fn(&Behaviour) -> bool| self.model.zones.iter().any(|z| of(&z.behaviour));
        any(|b| b.is_viscoplastic()) && !any(|b| b.is_plastic())
    }

    /// Whether the back stress of some material recovers: its tangent is then
    /// unsymmetric, and derives from no energy.
    pub fn recovers(&self) -> bool {
        self.model.zones.iter().any(|z| {
            let rule = stiffness_rule(z);
            let props = Properties::new(&self.material, z);
            // Without `A` or `C` there is no back stress. A value that cannot be
            // read is left to the law to refuse.
            let present = |name: &str| {
                props.require(name, &rule).map_or(true, |p| {
                    (0..z.support.len()).any(|e| (0..rule.len()).any(|g| p.at(e, g) != 0.0))
                })
            };
            z.behaviour == Behaviour::ViscoplasticChaboche && present("A") && present("C")
        })
    }

    pub fn initial(&self) -> Memory {
        let points = |z: &ModelZone| {
            let fresh = match z.behaviour {
                Behaviour::Damage => Past::Damaged(Damage::default()),
                b if b.is_plastic() => Past::Plastic(Inelastic::default()),
                b if b.is_viscoelastic() => Past::Viscous(visco::State::default()),
                b if b.is_viscoplastic() => Past::Viscoplastic(viscoplast::State::default()),
                _ => return Vec::new(),
            };
            vec![fresh; z.support.len() * stiffness_rule(z).len()]
        };
        Memory(self.model.zones.iter().map(points).collect())
    }

    /// Internal forces for the displacement `u`, from the state `memory` left
    /// by the last converged step. `free` holds the stress-free strains, and
    /// `lapse` the time elapsed since that step. `material` replaces that of the
    /// body where it follows the temperature.
    #[allow(clippy::too_many_arguments)]
    pub fn respond(
        &self,
        nodes: &NodeStore,
        u: &NodeField,
        memory: &Memory,
        free: Option<&ElemField>,
        tangent: Option<Tangent>,
        lapse: f64,
        material: Option<&ElemField>,
    ) -> Result<Response> {
        let material = material.unwrap_or(&self.material);
        let mut total = Total {
            forces: NodeField::new(Nature::Discrete),
            tangent: tangent.map(|_| Stiffness::default()),
            wanted: tangent,
            linear: !self.large,
            inverted: false,
            square: 0.0,
            cancelled: 0.0,
        };
        let mut after = memory.clone();
        let mut ranks = 0..;
        let stress = per_zone(&self.model, "CONTRAINTES", |zone| {
            let rank = ranks.next().unwrap_or(0);
            let props = Properties::new(material, zone);
            match zone.physics {
                Physics::Bar | Physics::Elastic => {
                    let states =
                        after.0.get_mut(rank).ok_or_else(|| Error::value("etat du materiau absent"))?;
                    self.continuum(nodes, zone, &props, u, free, lapse, states, &mut total)
                }
                Physics::Beam | Physics::Timoshenko => {
                    let one = Model { zones: vec![zone.clone()] };
                    let k = stiffness(nodes, &one, material)?;
                    let dofs = zone_dofs(zone);
                    let data: Vec<f64> = k.elements().flat_map(|b| b.data().into_owned()).collect();
                    let matrices = data.chunks_exact(dofs.len() * dofs.len());
                    for (elem, k) in zone.support.elements().zip(matrices) {
                        let at = element_values(&dofs, elem, u)?;
                        let f: Vec<f64> = k
                            .chunks_exact(dofs.len())
                            .map(|row| row.iter().zip(&at).map(|(k, u)| k * u).sum())
                            .collect();
                        total.add_forces(&dofs, elem, &f, 0.0)?;
                    }
                    if let Some(t) = &mut total.tangent {
                        t.blocks.extend(k.blocks);
                    }
                    let mut stress = stress(nodes, &one, material, u)?;
                    Ok(stress.zones.remove(0))
                }
                _ => shell_response(nodes, zone, &props, u, free, &mut total),
            }
        })?;
        Ok(Response {
            forces: total.forces,
            stress,
            memory: after,
            tangent: total.tangent,
            linear: total.linear,
            inverted: total.inverted,
            magnitude: total.square.sqrt(),
            rounding: ROUNDING * total.cancelled.sqrt(),
        })
    }

    #[allow(clippy::too_many_arguments)]
    fn continuum(
        &self,
        nodes: &NodeStore,
        zone: &ModelZone,
        props: &Properties,
        u: &NodeField,
        free: Option<&ElemField>,
        lapse: f64,
        states: &mut [Past],
        total: &mut Total,
    ) -> Result<FieldZone> {
        let rule = stiffness_rule(zone);
        let law = Law::new(zone, props, self.large)?;
        let depth = thickness(zone, props, &rule)?;
        let names = tensor_names(zone)?;
        let free = match free {
            Some(f) => TensorField::new(f, zone, names[0])?,
            None => None,
        };
        let dofs = zone_dofs(zone);
        let mut out = FieldZone::new(zone.support.clone(), Points::Gauss, rule.len());
        out.comps = names[1].iter().map(|n| ((*n).to_owned(), Vec::new())).collect();
        let size = dofs.len();
        let mut matrices =
            vec![0.0; if total.tangent.is_some() { zone.support.len() * size * size } else { 0 }];
        // Its unsymmetric part, from the damage that grows or the back stress
        // that recovers.
        let unsymmetric = matches!(zone.behaviour, Behaviour::Damage | Behaviour::ViscoplasticChaboche);
        let mut growing =
            vec![
                0.0;
                if unsymmetric && total.wanted == Some(Tangent::Consistent) { matrices.len() } else { 0 }
            ];
        for (e, elem) in zone.elements().enumerate() {
            let at = element_values(&dofs, &elem, u)?;
            let (mut f, mut expansion) = (vec![0.0; size], vec![0.0; size]);
            let mut cancelled = vec![0.0; size];
            for (g, p) in strain_points(nodes, zone, &rule, &elem)?.iter().enumerate() {
                let motion = Motion::new(zone, p, &at, self.large)?;
                let free = free.as_ref().map(|f| f.at(e, g));
                let strain = match free {
                    Some(free) => std::array::from_fn(|i| motion.strain[i] - free[i]),
                    None => motion.strain,
                };
                let state = states.get_mut(e * rule.len() + g);
                let update = law.update(e, g, &strain, state.as_deref(), lapse)?;
                total.linear &= update.linear;
                let weight = p.weight * depth(e, g);
                for (i, b) in motion.columns.iter().enumerate() {
                    f[i] += weight * dot(b, &update.stress);
                    if let Some(free) = &free {
                        expansion[i] += weight * dot(b, &crate::material::apply(&update.tangent, free));
                    }
                }
                if let (Law::Viscoplastic(law), Some(Past::Viscoplastic(old))) = (&law, state.as_deref()) {
                    // Not from the displacements: a rigid motion strains nothing,
                    // and must not make an unbalanced force look like rounding.
                    let free = free.unwrap_or_default();
                    let size = std::array::from_fn(|i| motion.strain[i].abs() + free[i].abs());
                    let stress = law.at(e, g)?.cancelled(&size, old);
                    for (c, b) in cancelled.iter_mut().zip(&motion.columns) {
                        *c += weight * dot(&b.map(f64::abs), &stress);
                    }
                }
                if total.tangent.is_some() {
                    let k = &mut matrices[e * size * size..(e + 1) * size * size];
                    let tangent = match (&law, total.wanted) {
                        (Law::Plastic(law), Some(Tangent::Regular(share))) if !update.linear => {
                            mixed(&update.tangent, &law.at(e, g)?.elastic_tangent(), share)
                        }
                        (Law::Viscoplastic(law), Some(Tangent::Regular(share))) if !update.linear => {
                            mixed(&update.tangent, &law.at(e, g)?.elastic_tangent(), share)
                        }
                        _ => update.tangent,
                    };
                    add_upper(k, &motion.columns, &tangent, weight);
                    if self.large {
                        add_geometric(k, zone, p, &update.stress, weight);
                    }
                }
                if let (Some([a, b]), false) = (&update.growth, growing.is_empty()) {
                    let k = &mut growing[e * size * size..(e + 1) * size * size];
                    for (row, left) in k.chunks_exact_mut(size).zip(&motion.columns) {
                        let force = weight * dot(left, a);
                        row.iter_mut()
                            .zip(&motion.columns)
                            .for_each(|(k, right)| *k += force * dot(right, b));
                    }
                }
                let shown = if self.large {
                    let thickness = law.thickness_strain(e, g, &update)? + free.map_or(0.0, |f| f[2]);
                    total.inverted |= !motion.is_admissible(zone, p, thickness);
                    motion.cauchy(zone, &update.stress, thickness)
                } else {
                    update.stress
                };
                // Bars show their section force.
                let area = if zone.physics == Physics::Bar { depth(e, g) } else { 1.0 };
                out.comps.iter_mut().zip(shown).for_each(|(c, s)| c.1.push(s * area));
                if let (Some(state), Some(past)) = (state, update.past) {
                    *state = past;
                }
            }
            let expansion = expansion.iter().map(|f| f * f).sum();
            total.add_forces(&dofs, &elem, &f, expansion)?;
            total.cancelled += cancelled.iter().map(|f| f * f).sum::<f64>();
        }
        if let Some(tangent) = &mut total.tangent {
            matrices.chunks_exact_mut(size * size).for_each(|k| mirror(k, size));
            matrices.iter_mut().zip(&growing).for_each(|(k, g)| *k += g);
            tangent.blocks.push(block(zone, matrices));
        }
        Ok(out)
    }

    /// `DEFORMATIONS_INELASTIQUES` of the plastic zones and `VARIABLES_INTERNES` of
    /// these and of the damaged ones, each `None` when there are none.
    pub fn inelastic_fields(&self, memory: &Memory) -> Result<[Option<ElemField>; 2]> {
        let (mut strains, mut variables) = (Vec::new(), Vec::new());
        for (zone, states) in self.model.zones.iter().zip(&memory.0).filter(|z| !z.1.is_empty()) {
            let per_elem = states.len() / zone.support.len();
            let new = || FieldZone::new(zone.support.clone(), Points::Gauss, per_elem);
            let (mut strain, mut variable) = (new(), new());
            let comp = |name: &str, value: &dyn Fn(&Past) -> f64| {
                (name.to_owned(), states.iter().map(value).collect::<Vec<f64>>())
            };
            if zone.behaviour.is_viscoelastic() {
                creep_fields(zone, states, &mut strain, &mut variable)?;
                strains.push(strain);
                variables.push(variable);
                continue;
            }
            if zone.behaviour.is_viscoplastic() {
                let read = |s: &Past| match s {
                    Past::Viscoplastic(v) => *v,
                    _ => viscoplast::State::default(),
                };
                let names = tensor_names(zone)?[0];
                for (i, name) in names.iter().enumerate() {
                    strain.comps.push(comp(name, &|s| read(s).strain[i]));
                }
                for (i, name) in viscoplast::variable_names(zone.behaviour, names).iter().enumerate() {
                    variable.comps.push(comp(name, &|s| read(s).variable(i, names.len())));
                }
                strains.push(strain);
                variables.push(variable);
                continue;
            }
            if zone.behaviour == Behaviour::Damage {
                let read = |s: &Past, of: fn(&Damage) -> f64| match s {
                    Past::Damaged(d) => of(d),
                    _ => 0.0,
                };
                let of: [fn(&Damage) -> f64; 2] = [|d| 1.0 - d.intact, |d| d.threshold];
                let comps = DAMAGE_VARIABLES.iter().zip(of).map(|(name, of)| comp(name, &|s| read(s, of)));
                variable.comps.extend(comps);
                variables.push(variable);
                continue;
            }
            let read = |s: &Past| match s {
                Past::Plastic(p) => *p,
                _ => Inelastic::default(),
            };
            for (i, name) in tensor_names(zone)?[0].iter().enumerate() {
                strain.comps.push(comp(name, &|s| read(s).strain[i]));
            }
            variable.comps.push(comp("EPSE", &|s| read(s).cumulated));
            strains.push(strain);
            variables.push(variable);
        }
        let field = |zones: Vec<_>, subtype: &str| {
            (!zones.is_empty()).then(|| ElemField { zones, subtype: subtype.to_owned() })
        };
        Ok([field(strains, "DEFORMATIONS INELASTIQUES"), field(variables, "VARIABLES INTERNES")])
    }
}

/// `DEFORMATIONS_INELASTIQUES` (creep strains) and `VARIABLES_INTERNES` of a
/// zone that creeps: `B1XX`... are the branch stresses of a Maxwell model, or
/// the cell strains of a Kelvin chain.
fn creep_fields(
    zone: &ModelZone,
    states: &[Past],
    strain: &mut FieldZone,
    variable: &mut FieldZone,
) -> Result<()> {
    let read = |s: &Past, of: &dyn Fn(&visco::State) -> f64| match s {
        Past::Viscous(v) => of(v),
        _ => 0.0,
    };
    let names = tensor_names(zone)?[0];
    for (i, name) in names.iter().enumerate() {
        let values = states.iter().map(|s| read(s, &|v| v.creep[i])).collect();
        strain.comps.push(((*name).to_owned(), values));
    }
    let count = states.first().map_or(0, |s| match s {
        Past::Viscous(v) => v.branches.len(),
        _ => 0,
    });
    for k in 0..count {
        for (i, name) in names.iter().enumerate() {
            let values =
                states.iter().map(|s| read(s, &|v| v.branches.get(k).map_or(0.0, |b| b[i]))).collect();
            variable.comps.push((format!("B{}{}", k + 1, &name[2..]), values));
        }
    }
    Ok(())
}

fn mixed(a: &Matrix6, b: &Matrix6, share: f64) -> Matrix6 {
    std::array::from_fn(|i| std::array::from_fn(|j| (1.0 - share) * a[i][j] + share * b[i][j]))
}

/// What the zones add up to.
struct Total {
    forces: NodeField,
    tangent: Option<Stiffness>,
    wanted: Option<Tangent>,
    linear: bool,
    inverted: bool,
    /// Sum of the squares of the element forces.
    square: f64,
    /// The same for the elastic forces that cancel in those of viscoplastic matter.
    cancelled: f64,
}

impl Total {
    fn add_forces(
        &mut self,
        dofs: &[(usize, &'static str)],
        elem: &[usize],
        f: &[f64],
        extra_square: f64,
    ) -> Result<()> {
        for (&(n, name), v) in dofs.iter().zip(f) {
            let dual = dual_of(name).ok_or_else(|| Error::value(format!("inconnue {name} sans duale")))?;
            self.forces.accumulate(dual, elem[n], *v);
        }
        self.square += f.iter().map(|v| v * v).sum::<f64>() + extra_square;
        Ok(())
    }
}

/// Shells answer linearly.
fn shell_response(
    nodes: &NodeStore,
    zone: &ModelZone,
    props: &Properties,
    u: &NodeField,
    free: Option<&ElemField>,
    total: &mut Total,
) -> Result<FieldZone> {
    let rule = stiffness_rule(zone);
    let law = ShellLaw::new(zone, props, &rule)?;
    let free = match free {
        Some(f) => TensorField::shell(f, zone, |c| c.1)?,
        None => None,
    };
    let dofs = zone_dofs(zone);
    let components = shell::components(zone);
    let mut out = FieldZone::new(zone.support.clone(), Points::Gauss, rule.len());
    out.comps = components.iter().map(|c| (c.2.to_owned(), Vec::new())).collect();
    for (e, elem) in zone.support.elements().enumerate() {
        let at = element_values(&dofs, elem, u)?;
        let points = shell::points(nodes, zone, elem)?;
        let mut stresses = Vec::with_capacity(points.len());
        let mut expansions = Vec::with_capacity(points.len());
        for (g, p) in points.iter().enumerate() {
            let d = law.at(e, g)?;
            let expansion = free.as_ref().map_or([0.0; shell::ROWS], |f| f.shell_at(zone, e, g));
            let expansion = shell::resultants(&d, &expansion);
            let loaded = shell::resultants(&d, &shell::strain_of(p, &at));
            let s: shell::Strains = std::array::from_fn(|i| loaded[i] - expansion[i]);
            out.comps.iter_mut().zip(components).for_each(|(comp, c)| comp.1.push(s[c.0]));
            stresses.push(s);
            expansions.push(expansion);
        }
        let extra = shell::forces(&points, |g| expansions[g]).iter().map(|f| f * f).sum();
        total.add_forces(&dofs, elem, &shell::forces(&points, |g| stresses[g]), extra)?;
    }
    if let Some(tangent) = &mut total.tangent {
        tangent.blocks.push(block(zone, shell::stiffness(nodes, zone, props)?));
    }
    Ok(out)
}

pub(crate) enum Law<'a> {
    Elastic(Elasticity<'a>),
    Plastic(Plasticity<'a>),
    Damage(Mazars<'a>),
    Viscous(Viscosity<'a>),
    Viscoplastic(Viscoplasticity<'a>),
}

/// Answer of the material of one point to a strain.
pub(crate) struct Answer {
    pub stress: Tensor,
    tangent: Matrix6,
    /// See [`crate::damage::Damaged::growth`].
    growth: Option<[Tensor; 2]>,
    /// The tangent is the elastic stiffness.
    linear: bool,
    pub past: Option<Past>,
}

impl<'a> Law<'a> {
    pub fn new(zone: &'a ModelZone, props: &Properties<'a>, large: bool) -> Result<Self> {
        let rule = stiffness_rule(zone);
        if zone.behaviour.is_plastic() {
            Plasticity::new(zone, props, &rule).map(Self::Plastic)
        } else if zone.behaviour == Behaviour::Damage {
            Mazars::new(zone, props, &rule, large).map(Self::Damage)
        } else if zone.behaviour.is_viscoelastic() {
            Viscosity::new(zone, props, &rule).map(Self::Viscous)
        } else if zone.behaviour.is_viscoplastic() {
            Viscoplasticity::new(zone, props, &rule).map(Self::Viscoplastic)
        } else {
            Elasticity::new(zone, props, "YOUN", &rule).map(Self::Elastic)
        }
    }

    pub fn update(
        &self,
        e: usize,
        g: usize,
        strain: &Tensor,
        old: Option<&Past>,
        lapse: f64,
    ) -> Result<Answer> {
        Ok(match self {
            Self::Elastic(law) => {
                let hooke = law.at(e, g)?;
                let stress = hooke.stress(strain);
                Answer { stress, tangent: hooke.stiffness, growth: None, linear: true, past: None }
            }
            Self::Plastic(law) => {
                let old = if let Some(Past::Plastic(p)) = old { *p } else { Inelastic::default() };
                let u = law.at(e, g)?.update(strain, &old)?;
                let past = Some(Past::Plastic(u.state));
                Answer { stress: u.stress, tangent: u.tangent, growth: None, linear: !u.yielding, past }
            }
            Self::Damage(law) => {
                let old = if let Some(Past::Damaged(d)) = old { *d } else { Damage::default() };
                let u = law.at(e, g)?.update(strain, &old);
                let intact = u.state.intact;
                Answer {
                    stress: u.stress,
                    tangent: u.elastic.stiffness.map(|row| row.map(|v| intact * v)),
                    growth: u.growth,
                    linear: intact == 1.0,
                    past: Some(Past::Damaged(u.state)),
                }
            }
            Self::Viscous(law) => {
                let fresh = visco::State::default();
                let old = if let Some(Past::Viscous(v)) = old { v } else { &fresh };
                let u = law.at(e, g)?.update(strain, old, lapse)?;
                let past = Some(Past::Viscous(u.state));
                Answer { stress: u.stress, tangent: u.tangent, growth: None, linear: true, past }
            }
            Self::Viscoplastic(law) => {
                let old =
                    if let Some(Past::Viscoplastic(v)) = old { *v } else { viscoplast::State::default() };
                let u = law.at(e, g)?.update(strain, &old, lapse)?;
                let past = Some(Past::Viscoplastic(u.state));
                Answer {
                    stress: u.stress,
                    tangent: u.tangent,
                    growth: u.growth,
                    linear: !(u.flowing || u.yielding),
                    past,
                }
            }
        })
    }

    /// Strain across a plane or along the third axis.
    fn thickness_strain(&self, e: usize, g: usize, update: &Answer) -> Result<f64> {
        Ok(match (self, &update.past) {
            (Self::Elastic(law), _) => law.at(e, g)?.strain(&update.stress)[2],
            (Self::Plastic(law), Some(Past::Plastic(p))) => {
                law.at(e, g)?.elastic_strain(&update.stress)[2] + p.strain[2]
            }
            (Self::Damage(law), Some(Past::Damaged(d))) => {
                law.at(e, g)?.elastic_strain(&update.stress.map(|s| s / d.intact))[2]
            }
            _ => 0.0,
        })
    }
}

/// Strain at a point, and the strain each unknown would add.
struct Motion {
    strain: Tensor,
    columns: Vec<Tensor>,
    /// Deformation gradient; the direction of the axis in its first column for
    /// a bar.
    gradient: [[f64; 3]; 3],
}

/// Volume ratio, or stretch, under which matter counts as crushed: rounding on
/// an exact zero falls on either side of it.
pub const CRUSHED: f64 = 1e-12;

const IDENTITY: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

impl Motion {
    fn new(zone: &ModelZone, p: &GaussPoint, u: &[f64], large: bool) -> Result<Self> {
        if !large {
            let strain = strain_at(zone, p, u);
            return Ok(Self { strain, columns: strain_columns(zone, p), gradient: IDENTITY });
        }
        let dim = zone.space.dim();
        // Displacement gradient: rows of displacements, columns of positions.
        let mut h = [[0.0; 3]; 3];
        for (g, at) in p.grad.iter().zip(u.chunks_exact(dim)) {
            for (row, v) in h.iter_mut().zip(at) {
                row.iter_mut().zip(g).for_each(|(h, g)| *h += v * g);
            }
        }
        if zone.physics == Physics::Bar {
            return Self::bar(p, &h, dim);
        }
        let hoop = (zone.space == Space::Axisymmetric).then(|| {
            let radial: f64 = p.n.iter().zip(u.chunks_exact(dim)).map(|(n, u)| n * u[0]).sum();
            h[2][2] = radial / p.radius;
            1.0 + h[2][2]
        });
        let square = |j: usize, k: usize| (0..3).map(|i| h[i][j] * h[i][k]).sum::<f64>();
        let strain = [
            h[0][0] + 0.5 * square(0, 0),
            h[1][1] + 0.5 * square(1, 1),
            h[2][2] + 0.5 * square(2, 2),
            h[0][1] + h[1][0] + square(0, 1),
            h[0][2] + h[2][0] + square(0, 2),
            h[1][2] + h[2][1] + square(1, 2),
        ];
        let mut f = h;
        (0..3).for_each(|i| f[i][i] += 1.0);
        let mut columns = Vec::with_capacity(u.len());
        for (&[x, y, z], n) in p.grad.iter().zip(&p.n) {
            for (i, &[a, b, c]) in f.iter().enumerate().take(dim) {
                let around = match hoop {
                    Some(stretch) if i == 0 => stretch * n / p.radius,
                    _ => c * z,
                };
                columns.push([a * x, b * y, around, a * y + b * x, a * z + c * x, b * z + c * y]);
            }
        }
        Ok(Self { strain, columns, gradient: f })
    }

    fn bar(p: &GaussPoint, h: &[[f64; 3]; 3], dim: usize) -> Result<Self> {
        let axis = unit(p.grad[0])?;
        let slope = h.map(|row| gibiane_core::mesh::dot(row, axis));
        let current = gibiane_core::mesh::add(axis, slope);
        let mut strain = [0.0; 6];
        strain[0] = gibiane_core::mesh::dot(axis, slope) + 0.5 * gibiane_core::mesh::dot(slope, slope);
        let along = p.grad.iter().map(|g| gibiane_core::mesh::dot(*g, axis));
        let columns =
            along.flat_map(|d| (0..dim).map(move |i| [current[i] * d, 0.0, 0.0, 0.0, 0.0, 0.0])).collect();
        Ok(Self { strain, columns, gradient: [current, [0.0; 3], [0.0; 3]] })
    }

    /// Whether the matter keeps its orientation and some volume. `thickness` is
    /// the Green strain across a plane. A strain does not tell: it is zero for a
    /// reflection.
    fn is_admissible(&self, zone: &ModelZone, p: &GaussPoint, thickness: f64) -> bool {
        use gibiane_core::mesh::{cross, dot};
        let f = &self.gradient;
        if zone.physics == Physics::Bar {
            // On a line a bar can only turn over by crossing itself.
            let reversed = zone.space == Space::Line && dot(p.grad[0], f[0]) <= 0.0;
            return norm(f[0]) > CRUSHED && !reversed;
        }
        let in_plane = f[0][0] * f[1][1] - f[0][1] * f[1][0];
        match zone.space {
            Space::PlaneStress => in_plane > CRUSHED && 1.0 + 2.0 * thickness > CRUSHED,
            Space::Axisymmetric => in_plane > CRUSHED && f[2][2] > CRUSHED,
            _ => dot(f[0], cross(f[1], f[2])) > CRUSHED,
        }
    }

    /// Cauchy stress, or for a bar its force over the initial section.
    /// `thickness` is the Green strain across a plane.
    fn cauchy(&self, zone: &ModelZone, s: &Tensor, thickness: f64) -> Tensor {
        if zone.physics == Physics::Bar {
            return [s[0] * norm(self.gradient[0]), 0.0, 0.0, 0.0, 0.0, 0.0];
        }
        let mut f = self.gradient;
        if zone.space == Space::PlaneStress {
            f[2][2] = (1.0 + 2.0 * thickness).max(0.0).sqrt();
        }
        let s = [[s[0], s[3], s[4]], [s[3], s[1], s[5]], [s[4], s[5], s[2]]];
        let volume = gibiane_core::mesh::dot(f[0], gibiane_core::mesh::cross(f[1], f[2]));
        let sigma = |i: usize, j: usize| {
            let row = s.map(|row| gibiane_core::mesh::dot(row, f[j]));
            gibiane_core::mesh::dot(scale(f[i], 1.0 / volume), row)
        };
        [sigma(0, 0), sigma(1, 1), sigma(2, 2), sigma(0, 1), sigma(0, 2), sigma(1, 2)]
    }
}

/// Adds the work of the stresses in the rotations to the upper half of a
/// matrix. A bar rotates about both its ends.
fn add_geometric(k: &mut [f64], zone: &ModelZone, p: &GaussPoint, s: &Tensor, weight: f64) {
    let dim = zone.space.dim();
    let size = dim * p.n.len();
    let bar = zone.physics == Physics::Bar;
    for (a, &[x, y, z]) in p.grad.iter().enumerate() {
        let pull = if bar {
            [s[0] * x, s[0] * y, s[0] * z]
        } else {
            let hoop = if zone.space == Space::Axisymmetric { 0.0 } else { s[2] * z };
            [s[0] * x + s[3] * y + s[4] * z, s[3] * x + s[1] * y + s[5] * z, s[4] * x + s[5] * y + hoop]
        };
        for (b, g) in p.grad.iter().enumerate().skip(a) {
            let c = weight * gibiane_core::mesh::dot(pull, *g);
            for i in 0..dim {
                k[(a * dim + i) * size + b * dim + i] += c;
            }
            if zone.space == Space::Axisymmetric && !bar {
                k[a * dim * size + b * dim] += weight * s[2] * p.n[a] * p.n[b] / (p.radius * p.radius);
            }
        }
    }
}

fn no_stress() -> Error {
    model_error("champ sans contrainte sur ce modele")
}

/// `KSIG`: stiffness due to a stress field on the initial geometry.
pub fn geometric_stiffness(
    nodes: &NodeStore,
    model: &Model,
    state: &ElemField,
    material: &ElemField,
) -> Result<Stiffness> {
    if let Some(z) = model.zones.iter().find(|z| z.physics.has_pressure()) {
        return Err(Error::unsupported(format!("KSIG pour {}", z.physics.name())));
    }
    if model.zones.iter().any(|z| matches!(z.space, Space::Fourier(_))) {
        return Err(Error::unsupported("KSIG en mode FOUR"));
    }
    plan_gene::refuse(model, "KSIG")?;
    let mut out = Stiffness { blocks: Vec::new(), kind: StiffnessKind::Geometric };
    for zone in model.zones.iter().filter(|z| !z.physics.is_scalar()) {
        let props = Properties::new(material, zone);
        let data = match zone.physics {
            Physics::Beam | Physics::Timoshenko => beam_geometric(nodes, zone, state)?,
            Physics::Bar | Physics::Elastic => {
                let rule = stiffness_rule(zone);
                let field = TensorField::new(state, zone, tensor_names(zone)?[1])?.ok_or_else(no_stress)?;
                // The force of a bar already includes its section.
                let depth = match zone.physics {
                    Physics::Bar => None,
                    _ => Some(thickness(zone, &props, &rule)?),
                };
                let size = zone_dofs(zone).len();
                let mut data = vec![0.0; zone.support.len() * size * size];
                let elements = zone.support.elements().zip(data.chunks_exact_mut(size * size));
                for (e, (elem, k)) in elements.enumerate() {
                    let points = gauss_points(zone.support.kind, &rule, nodes, elem, zone.space)?;
                    for (g, p) in points.iter().enumerate() {
                        let weight = p.weight * depth.as_ref().map_or(1.0, |d| d(e, g));
                        add_geometric(k, zone, p, &field.at(e, g), weight);
                    }
                    mirror(k, size);
                }
                data
            }
            _ => {
                let field = TensorField::shell(state, zone, |c| c.2)?.ok_or_else(no_stress)?;
                shell::geometric(nodes, zone, |e, g| {
                    let s = field.shell_at(zone, e, g);
                    [s[0], s[1], s[2]]
                })?
            }
        };
        out.blocks.push(block(zone, data));
    }
    if out.blocks.is_empty() {
        return Err(model_error("un modele MECANIQUE est attendu"));
    }
    Ok(out)
}

/// Mean normal force of each beam times the work of cubic deflections.
fn beam_geometric(nodes: &NodeStore, zone: &ModelZone, state: &ElemField) -> Result<Vec<f64>> {
    let field = state
        .zones
        .iter()
        .find(|z| z.support.same_support(&zone.support) && z.comp("EFFX").is_some())
        .ok_or_else(no_stress)?;
    let force = field.comp("EFFX").ok_or_else(no_stress)?;
    crate::element::geometric_beam(nodes, zone, |e| {
        let at = &force[e * field.per_elem..(e + 1) * field.per_elem];
        at.iter().sum::<f64>() / at.len() as f64
    })
}

/// `KTAN`: tangent stiffness at a known state. `variables` gives `EPSE`, and
/// `plastic` the plastic strains that place a kinematic yield surface.
pub fn tangent_stiffness(
    nodes: &NodeStore,
    model: &Model,
    material: &ElemField,
    state: &ElemField,
    variables: Option<&ElemField>,
    plastic: Option<&ElemField>,
) -> Result<Stiffness> {
    if let Some(z) = model.zones.iter().find(|z| z.physics.has_pressure()) {
        return Err(Error::unsupported(format!("KTAN pour {}", z.physics.name())));
    }
    let mut out = Stiffness::default();
    for zone in model.zones.iter().filter(|z| !z.physics.is_scalar()) {
        if zone.behaviour == Behaviour::Damage {
            return Err(Error::unsupported("KTAN d'un modele ENDOMMAGEMENT"));
        }
        if let Some(law) = zone.behaviour.time_law() {
            return Err(Error::unsupported(format!("KTAN d'un modele {law}")));
        }
        if !zone.behaviour.is_plastic() {
            out.blocks.extend(stiffness(nodes, &Model { zones: vec![zone.clone()] }, material)?.blocks);
            continue;
        }
        let props = Properties::new(material, zone);
        let rule = stiffness_rule(zone);
        let law = Plasticity::new(zone, &props, &rule)?;
        let names = tensor_names(zone)?;
        let stress = TensorField::new(state, zone, names[1])?.ok_or_else(no_stress)?;
        let cumulated = match variables {
            Some(v) => Properties::new(v, zone).get("EPSE", &rule)?,
            None => None,
        };
        let strains = match plastic {
            Some(f) => TensorField::new(f, zone, names[0])?,
            None => None,
        };
        if zone.behaviour == Behaviour::PlasticKinematic && strains.is_none() {
            return Err(Error::operand("KTAN CINEMATIQUE : donner aussi les deformations inelastiques"));
        }
        let area = crate::post::bar_section(zone, &props)?;
        let data = crate::element::material_stiffness(nodes, zone, &props, |e, g| -> Result<Matrix6> {
            let inelastic = Inelastic {
                strain: strains.as_ref().map_or([0.0; 6], |s| s.at(e, g)),
                cumulated: cumulated.as_ref().map_or(0.0, |c| c.at(e, g)),
            };
            let stress = stress.at(e, g).map(|s| s / area(e, g));
            Ok(law.at(e, g)?.continuum_tangent(&stress, &inelastic))
        })?;
        out.blocks.push(block(zone, data));
    }
    if out.blocks.is_empty() {
        return Err(model_error("un modele MECANIQUE est attendu"));
    }
    Ok(out)
}

/// Unknowns of the model and of `matrices` that `field` lacks, set to zero.
pub fn completed(field: &NodeField, model: &Model, matrices: &[&Stiffness]) -> NodeField {
    let mut out = NodeField::new(Nature::Diffuse);
    let mut add = |name: &str, n: usize| {
        let given = field.comp(name).and_then(|c| c.get(&n)).copied();
        out.comp_mut(name).insert(n, given.unwrap_or(0.0));
    };
    for zone in &model.zones {
        let dofs = zone_dofs(zone);
        zone.elements().for_each(|elem| dofs.iter().for_each(|&(n, name)| add(name, elem[n])));
    }
    for block in matrices.iter().flat_map(|m| m.elements()) {
        block.elements().for_each(|elem| block.dofs.iter().for_each(|&(n, name)| add(name, elem[n])));
    }
    for c in matrices.iter().flat_map(|m| m.constraints()) {
        c.terms.iter().for_each(|&(n, name, _)| add(name, n));
    }
    out
}
