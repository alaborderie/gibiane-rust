//! Fields derived from a nodal solution, and forces derived from stresses.

use crate::element::{beam_frame, beam_rows, dot, strain_columns, strain_points, thickness, zone_dofs};
use crate::material::{
    Conduction, Elasticity, Properties, Property, Tensor, free_thickness_strain, simplex_fit,
};
use crate::model_error;
use crate::porous::{Porous, displacements};
use crate::property_law::{at_temperature, follows_temperature, law_follows};
use crate::shape::{GaussPoint, TETRAHEDRON, centre, quadrature, shape, stiffness_rule};
use crate::shell::{self, ShellLaw, Strains};
use gibiane_core::matrix::dual_of;
use gibiane_core::{
    Behaviour, ElemField, ElemKind, Error, FieldZone, Model, ModelZone, Nature, NodeField, NodeId, NodeStore,
    Physics, Points, Result, Space,
};
use std::collections::HashMap;

/// Strain and stress components of a zone, in the order of [`strain_columns`].
pub fn tensor_names(zone: &ModelZone) -> Result<[&'static [&'static str]; 2]> {
    match (zone.physics, zone.space) {
        (Physics::Bar, _) => Ok([&["EPSS"], &["EFFX"]]),
        (Physics::Porous, Space::Line) => Ok([&["EPXX", "EPYY", "EPZZ"], &["SMXX", "SMYY", "SMZZ"]]),
        (Physics::Elastic | Physics::Porous, Space::Solid) => Ok([
            &["EPXX", "EPYY", "EPZZ", "GAXY", "GAXZ", "GAYZ"],
            &["SMXX", "SMYY", "SMZZ", "SMXY", "SMXZ", "SMYZ"],
        ]),
        (Physics::Elastic | Physics::Porous, Space::Axisymmetric) => {
            Ok([&["EPRR", "EPZZ", "EPTT", "GARZ"], &["SMRR", "SMZZ", "SMTT", "SMRZ"]])
        }
        (Physics::Elastic, Space::Fourier(_)) => Ok([
            &["EPRR", "EPZZ", "EPTT", "GARZ", "GART", "GAZT"],
            &["SMRR", "SMZZ", "SMTT", "SMRZ", "SMRT", "SMZT"],
        ]),
        (Physics::Elastic | Physics::Porous, _) => {
            Ok([&["EPXX", "EPYY", "EPZZ", "GAXY"], &["SMXX", "SMYY", "SMZZ", "SMXY"]])
        }
        (other, _) => Err(Error::unsupported(format!("deformations pour {}", other.name()))),
    }
}

/// Names of the two or three axes of a calculation mode.
fn axes(space: Space) -> &'static [&'static str] {
    match space {
        Space::Axisymmetric => &["R", "Z"],
        _ => &["X", "Y", "Z"][..space.dim()],
    }
}

/// `SIGM`: section forces of bars, beams and shells in their local frame,
/// stresses of solids in the global frame, heat flux density `-k grad T` of
/// thermal models. Stresses are elastic whatever the behaviour; those of a porous
/// solid are the total ones, pressure of the fluid included.
pub fn stress(
    nodes: &NodeStore,
    model: &Model,
    material: &ElemField,
    solution: &NodeField,
) -> Result<ElemField> {
    per_zone(model, "CONTRAINTES", |zone| {
        let props = Properties::new(material, zone);
        let rule = stiffness_rule(zone);
        match zone.physics {
            Physics::Beam | Physics::Timoshenko => beam_forces(nodes, zone, &props, solution),
            Physics::Bar | Physics::Elastic => {
                let law = Elasticity::new(zone, &props, "YOUN", &rule)?;
                let area = bar_section(zone, &props)?;
                at_gauss(nodes, zone, solution, tensor_names(zone)?[1], |e, g, p, u, out| {
                    let s = law.at(e, g)?.stress(&strain_at(zone, p, u));
                    out.extend(s.map(|v| v * area(e, g)));
                    Ok(())
                })
            }
            Physics::Porous => {
                let law = Porous::new(zone, &props, &rule)?;
                at_gauss(nodes, zone, solution, tensor_names(zone)?[1], |e, g, p, u, out| {
                    out.extend(law.total_stress(zone, e, g, p, u)?);
                    Ok(())
                })
            }
            Physics::Liquid | Physics::Interface => {
                Err(Error::unsupported(format!("SIGM pour {}", zone.physics.name())))
            }
            Physics::Coq2 | Physics::Dkt | Physics::Coq4 => {
                let law = ShellLaw::new(zone, &props, &rule)?;
                shell_strains(
                    nodes,
                    zone,
                    solution,
                    |c| c.2,
                    |e, g, s| Ok(shell::resultants(&law.at(e, g)?, s)),
                )
            }
            Physics::Conduction | Physics::Convection | Physics::Radiation | Physics::Diffusion(_) => {
                let k = Conduction::new(zone, &props, &rule)?;
                let names: Vec<String> = axes(zone.space).iter().map(|a| format!("Q{a}")).collect();
                let names: Vec<&str> = names.iter().map(String::as_str).collect();
                at_gauss(nodes, zone, solution, &names, |e, g, p, u, out| {
                    let gradient = gradients(p, u)[0];
                    out.extend(k.at(e, g)?.map(|row| -gibiane_core::mesh::dot(row, gradient)));
                    Ok(())
                })
            }
        }
    })
}

/// Bars are described by section forces: stress times section.
pub fn bar_section<'a>(
    zone: &ModelZone,
    props: &Properties<'a>,
) -> Result<impl Fn(usize, usize) -> f64 + use<'a>> {
    let section = match zone.physics {
        Physics::Bar => Some(props.require("SECT", &stiffness_rule(zone))?),
        _ => None,
    };
    Ok(move |e, g| section.as_ref().map_or(1.0, |s| s.at(e, g)))
}

/// `EPSI`: linear strains. In plane stress `EPZZ` does not follow from the
/// displacement: it needs `NU` from `material`. Without it `EPZZ` is 0, as in
/// Cast3M, and the returned flag is false.
pub fn strain(
    nodes: &NodeStore,
    model: &Model,
    material: Option<&ElemField>,
    solution: &NodeField,
) -> Result<(ElemField, bool)> {
    let empty = ElemField::default();
    let material = material.unwrap_or(&empty);
    let mut complete = true;
    let strains = per_zone(model, "DEFORMATIONS", |zone| {
        if zone.physics.is_shell() {
            return shell_strains(nodes, zone, solution, |c| c.1, |_, _, s| Ok(*s));
        }
        let names = tensor_names(zone)?[0];
        let (props, rule) = (Properties::new(material, zone), stiffness_rule(zone));
        let (mut nu, mut law) = (None, None);
        if zone.space == Space::PlaneStress && zone.physics == Physics::Elastic {
            if zone.behaviour != Behaviour::Orthotropic {
                nu = props.get("NU", &rule)?;
            } else if props.get("NU13", &rule)?.is_some() && props.get("NU23", &rule)?.is_some() {
                law = Some(Elasticity::new(zone, &props, "YOUN", &rule)?);
            }
            complete &= nu.is_some() || law.is_some();
        }
        at_gauss(nodes, zone, solution, names, |e, g, p, u, out| {
            let mut eps = strain_at(zone, p, u);
            if let Some(nu) = &nu {
                eps[2] = free_thickness_strain(nu.at(e, g), eps[0], eps[1])?;
            }
            if let Some(law) = &law {
                let hooke = law.at(e, g)?;
                eps[2] = hooke.strain(&hooke.stress(&eps))[2];
            }
            out.extend(eps);
            Ok(())
        })
    })?;
    Ok((strains, complete))
}

/// Temperatures of `EPTH` and `THET`: nodal values, or an element field with a
/// component `T`.
#[derive(Clone, Copy)]
pub enum Temperature<'a> {
    Nodes(&'a NodeField),
    Elements(&'a ElemField),
}

/// `EPTH`: free expansion `ALPH (T - reference)` at the integration points of the
/// mechanical zones. Without an explicit `reference`, it is the parameter `TALP`
/// of the material, else `TREF`, else 0.
pub fn thermal_strain(
    model: &Model,
    material: &ElemField,
    temperature: Temperature,
    reference: Option<f64>,
) -> Result<ElemField> {
    let nodal = match temperature {
        Temperature::Nodes(field) => Some(
            field
                .comp("T")
                .or_else(|| field.comp("SCAL"))
                .ok_or_else(|| Error::operand("EPTH : le CHPOINT n'a pas de composante T"))?,
        ),
        Temperature::Elements(_) => None,
    };
    let layered = |name: &str| match temperature {
        Temperature::Nodes(field) => field.comp(name).is_some(),
        Temperature::Elements(field) => field.zones.iter().any(|z| z.comp(name).is_some()),
    };
    if reference.is_some_and(|r| !r.is_finite()) {
        return Err(Error::value("temperature de reference non finie"));
    }
    let mechanical = mechanical_part(model);
    let evaluated;
    let material = if law_follows(model, material, "ALPH") {
        evaluated = at_temperature(model, material, temperature, false)?;
        &evaluated
    } else {
        material
    };
    per_zone(&mechanical, "DEFORMATIONS", |zone| {
        let shell = zone.physics.is_shell();
        if shell && ["TINF", "TSUP"].iter().any(|n| layered(n)) {
            return Err(Error::unsupported(
                "temperature TINF / TSUP d'une coque (seule T est prise en compte)",
            ));
        }
        let names: Vec<&str> = if shell {
            shell::components(zone).iter().map(|c| c.1).collect()
        } else {
            tensor_names(zone)?[0].to_vec()
        };
        let rule = stiffness_rule(zone);
        let props = Properties::new(material, zone);
        let alpha = Conduction::expansion(zone, &props, &rule)?;
        let material_reference = match reference {
            Some(_) => None,
            None => props.first(&["TALP", "TREF"], &rule)?,
        };
        let element = match temperature {
            Temperature::Elements(field) => {
                Some(Properties::new(field, zone).get("T", &rule)?.ok_or_else(|| {
                    Error::operand("EPTH : le MCHAML de temperature ne couvre pas le modele")
                })?)
            }
            Temperature::Nodes(_) => None,
        };
        let shapes: Vec<Vec<f64>> =
            rule.iter().map(|p| Ok(shape(zone.support.kind, p.0)?.0)).collect::<Result<_>>()?;
        let mut out = FieldZone::new(zone.support.clone(), Points::Gauss, rule.len());
        out.comps = names.iter().map(|n| ((*n).to_owned(), Vec::new())).collect();
        for (e, elem) in zone.support.elements().enumerate() {
            let at: Option<Vec<f64>> = match nodal {
                Some(values) => Some(
                    elem.iter()
                        .map(|n| values.get(n).copied())
                        .collect::<Option<_>>()
                        .ok_or_else(|| Error::operand("EPTH : temperature absente de noeuds du modele"))?,
                ),
                None => None,
            };
            for (g, n) in shapes.iter().enumerate() {
                let t: f64 = match (&at, &element) {
                    (Some(at), _) => n.iter().zip(at).map(|(n, t)| n * t).sum(),
                    (None, Some(field)) => field.at(e, g),
                    (None, None) => return Err(Error::operand("EPTH : temperature absente")),
                };
                let a = alpha.at(e, g)?;
                let from =
                    reference.unwrap_or_else(|| material_reference.as_ref().map_or(0.0, |r| r.at(e, g)));
                // A uniform reference has no part in a harmonic of rank 1 or more.
                if from != 0.0 && matches!(zone.space, Space::Fourier(1..)) {
                    return Err(Error::unsupported(
                        "temperature de reference non nulle avec un harmonique FOUR de rang >= 1",
                    ));
                }
                let rise = t - from;
                if !rise.is_finite() || a.iter().flatten().any(|v| !v.is_finite()) {
                    return Err(Error::value("EPTH : temperature, reference ou dilatation non finie"));
                }
                let unit = if shell {
                    shell::components(zone).iter().map(|c| shell::expansion(a[0][0])[c.0]).collect()
                } else {
                    vec![a[0][0], a[1][1], a[2][2], 2.0 * a[0][1], 2.0 * a[0][2], 2.0 * a[1][2]]
                };
                for (comp, a) in out.comps.iter_mut().zip(unit) {
                    comp.1.push(finite(a * rise, "EPTH : deformation")?);
                }
            }
        }
        Ok(out)
    })
}

fn mechanical_part(model: &Model) -> Model {
    Model { zones: model.zones.iter().filter(|z| !z.physics.is_scalar()).cloned().collect() }
}

/// `THET`: stresses `D ALPH (T - reference)` of the thermal strain, with the
/// reference of [`thermal_strain`]. Positive for a heated material that expands.
pub fn thermal_stress(model: &Model, material: &ElemField, temperature: Temperature) -> Result<ElemField> {
    let evaluated;
    let material = if follows_temperature(model, material) {
        evaluated = at_temperature(model, material, temperature, false)?;
        &evaluated
    } else {
        material
    };
    let strains = thermal_strain(model, material, temperature, None)?;
    let stresses = hooke_law(&mechanical_part(model), &strains, material)?;
    for &v in stresses.zones.iter().flat_map(|z| &z.comps).flat_map(|c| &c.1) {
        finite(v, "THET : contrainte")?;
    }
    Ok(stresses)
}

/// `v`, or the error of a thermal result that left the range of the reals.
fn finite(v: f64, what: &str) -> Result<f64> {
    if v.is_finite() { Ok(v) } else { Err(Error::value(format!("{what} thermique non finie"))) }
}

/// Whether a field holds strains or stresses that `ELAS` and `BSIG` can read.
pub fn is_strain_or_stress(field: &ElemField) -> bool {
    field.component_names().iter().any(|n| {
        SECTION_FORCES.contains(&n.as_str())
            || ["RTSS", "RTTT", "RTST", "N11", "N22", "N12", "M11", "M22", "M12"].contains(&n.as_str())
            || (n.len() == 4
                && ["EP", "GA", "SM"].contains(&&n[..2])
                && !["EPAI", "EPSE", "SMAX"].contains(&n.as_str()))
    })
}

/// Components of a strain or stress field; those left out are zero.
pub struct TensorField<'a> {
    comps: Vec<Option<Property<'a>>>,
}

impl<'a> TensorField<'a> {
    pub fn new(state: &'a ElemField, zone: &'a ModelZone, names: &[&str]) -> Result<Option<Self>> {
        let (props, rule) = (Properties::new(state, zone), stiffness_rule(zone));
        let comps = names.iter().map(|n| props.get(n, &rule)).collect::<Result<Vec<_>>>()?;
        Ok(comps.iter().any(Option::is_some).then_some(Self { comps }))
    }

    pub fn at(&self, e: usize, g: usize) -> Tensor {
        self.values(e, g)
    }

    /// The first `N` components, zero where the zone has fewer.
    fn values<const N: usize>(&self, e: usize, g: usize) -> [f64; N] {
        let mut out = [0.0; N];
        for (o, c) in out.iter_mut().zip(&self.comps) {
            *o = c.as_ref().map_or(0.0, |c| c.at(e, g));
        }
        out
    }

    /// Generalised strains or forces of a shell, `name` choosing which.
    pub fn shell(
        state: &'a ElemField,
        zone: &'a ModelZone,
        name: fn(&(usize, &'static str, &'static str)) -> &'static str,
    ) -> Result<Option<Self>> {
        let names: Vec<&str> = shell::components(zone).iter().map(name).collect();
        Self::new(state, zone, &names)
    }

    pub fn shell_at(&self, zone: &ModelZone, e: usize, g: usize) -> Strains {
        let values: [f64; shell::ROWS] = self.values(e, g);
        let mut out = [0.0; shell::ROWS];
        shell::components(zone).iter().zip(values).for_each(|(c, v)| out[c.0] = v);
        out
    }
}

/// `ELAS`: stresses that follow from elastic strains, or the reverse.
pub fn hooke_law(model: &Model, state: &ElemField, material: &ElemField) -> Result<ElemField> {
    let mut to_stress = true;
    let mut out = per_zone(model, "CONTRAINTES", |zone| {
        if zone.physics.is_shell() {
            return shell_forces(zone, state, material);
        }
        let [strains, stresses] = tensor_names(zone)?;
        let props = Properties::new(material, zone);
        let rule = stiffness_rule(zone);
        let law = Elasticity::new(zone, &props, "YOUN", &rule)?;
        let area = bar_section(zone, &props)?;
        let (from_strain, field) = match TensorField::new(state, zone, strains)? {
            Some(field) => (true, field),
            None => match TensorField::new(state, zone, stresses)? {
                Some(field) => (false, field),
                None => return Err(model_error("ELAS : champ sans deformation ni contrainte sur ce modele")),
            },
        };
        to_stress = from_strain;
        let names = if from_strain { stresses } else { strains };
        let mut out = FieldZone::new(zone.support.clone(), Points::Gauss, rule.len());
        out.comps = names.iter().map(|n| ((*n).to_owned(), Vec::new())).collect();
        for e in 0..zone.support.len() {
            for g in 0..rule.len() {
                let (law, x) = (law.at(e, g)?, field.at(e, g));
                let y = if from_strain {
                    law.stress(&x).map(|s| s * area(e, g))
                } else {
                    law.strain(&x.map(|s| s / area(e, g)))
                };
                out.comps.iter_mut().zip(y).for_each(|(c, v)| c.1.push(v));
            }
        }
        Ok(out)
    })?;
    if !to_stress {
        out.subtype = "DEFORMATIONS".into();
    }
    Ok(out)
}

/// Forces of a shell that follow from its strains.
fn shell_forces(zone: &ModelZone, state: &ElemField, material: &ElemField) -> Result<FieldZone> {
    let rule = stiffness_rule(zone);
    let field = TensorField::shell(state, zone, |c| c.1)?
        .ok_or_else(|| Error::unsupported("ELAS d'une coque a partir des efforts"))?;
    let law = ShellLaw::new(zone, &Properties::new(material, zone), &rule)?;
    let mut out = FieldZone::new(zone.support.clone(), Points::Gauss, rule.len());
    let components = shell::components(zone);
    out.comps = components.iter().map(|c| (c.2.to_owned(), Vec::new())).collect();
    for e in 0..zone.support.len() {
        for g in 0..rule.len() {
            let s = shell::resultants(&law.at(e, g)?, &field.shell_at(zone, e, g));
            out.comps.iter_mut().zip(components).for_each(|(comp, c)| comp.1.push(s[c.0]));
        }
    }
    Ok(out)
}

/// `f` of the generalised strains at each point of a shell zone, under the
/// component names picked by `name`.
fn shell_strains(
    nodes: &NodeStore,
    zone: &ModelZone,
    solution: &NodeField,
    name: fn(&(usize, &'static str, &'static str)) -> &'static str,
    f: impl Fn(usize, usize, &Strains) -> Result<Strains>,
) -> Result<FieldZone> {
    let dofs = zone_dofs(zone);
    let components = shell::components(zone);
    let mut out = FieldZone::new(zone.support.clone(), Points::Gauss, stiffness_rule(zone).len());
    out.comps = components.iter().map(|c| (name(c).to_owned(), Vec::new())).collect();
    for (e, elem) in zone.support.elements().enumerate() {
        let u = element_values(&dofs, elem, solution)?;
        for (g, p) in shell::points(nodes, zone, elem)?.iter().enumerate() {
            let values = f(e, g, &shell::strain_of(p, &u))?;
            out.comps.iter_mut().zip(components).for_each(|(comp, c)| comp.1.push(values[c.0]));
        }
    }
    Ok(out)
}

/// `BSIG`: nodal forces that balance a stress field. The thickness of plane
/// stress elements comes from `material`, 1 without it.
pub fn internal_forces(
    nodes: &NodeStore,
    model: &Model,
    state: &ElemField,
    material: &ElemField,
) -> Result<NodeField> {
    let mut out = NodeField::new(Nature::Discrete);
    if let Some(z) = model.zones.iter().find(|z| z.physics.has_pressure()) {
        return Err(Error::unsupported(format!("BSIG pour {}", z.physics.name())));
    }
    for zone in &model.zones {
        let dofs = zone_dofs(zone);
        let beam = matches!(zone.physics, Physics::Beam | Physics::Timoshenko);
        let forces = if beam {
            beam_end_forces(nodes, zone, state, material)?
        } else if zone.physics.is_shell() {
            let field = TensorField::shell(state, zone, |c| c.2)?.ok_or_else(no_stress)?;
            let mut out = Vec::new();
            for (e, elem) in zone.support.elements().enumerate() {
                out.extend(shell::forces(&shell::points(nodes, zone, elem)?, |g| field.shell_at(zone, e, g)));
            }
            out
        } else {
            solid_forces(nodes, zone, state, material)?
        };
        for (elem, f) in zone.elements().zip(forces.chunks_exact(dofs.len())) {
            for (&(n, name), v) in dofs.iter().zip(f) {
                let dual =
                    dual_of(name).ok_or_else(|| Error::value(format!("inconnue {name} sans duale")))?;
                out.accumulate(dual, elem[n], *v);
            }
        }
    }
    Ok(out)
}

fn no_stress() -> Error {
    model_error("BSIG : champ sans contrainte sur ce modele")
}

fn solid_forces(
    nodes: &NodeStore,
    zone: &ModelZone,
    state: &ElemField,
    material: &ElemField,
) -> Result<Vec<f64>> {
    let rule = stiffness_rule(zone);
    let field = TensorField::new(state, zone, tensor_names(zone)?[1])?.ok_or_else(no_stress)?;
    // EFFX already includes the section of a bar.
    let depth = match zone.physics {
        Physics::Bar => None,
        _ => Some(thickness(zone, &Properties::new(material, zone), &rule)?),
    };
    let size = zone_dofs(zone).len();
    let mut out = Vec::new();
    for (e, elem) in zone.support.elements().enumerate() {
        let mut f = vec![0.0; size];
        for (g, p) in strain_points(nodes, zone, &rule, elem)?.iter().enumerate() {
            let weight = p.weight * depth.as_ref().map_or(1.0, |d| d(e, g));
            let s = field.at(e, g);
            for (f, b) in f.iter_mut().zip(strain_columns(zone, p)) {
                *f += weight * dot(&b, &s);
            }
        }
        out.extend(f);
    }
    Ok(out)
}

const SECTION_FORCES: [&str; 6] = ["EFFX", "EFFY", "EFFZ", "MOMX", "MOMY", "MOMZ"];

/// Reverse of [`beam_forces`].
fn beam_end_forces(
    nodes: &NodeStore,
    zone: &ModelZone,
    state: &ElemField,
    material: &ElemField,
) -> Result<Vec<f64>> {
    let field = state
        .zones
        .iter()
        .find(|z| z.support.same_support(&zone.support) && z.comp("EFFX").is_some())
        .ok_or_else(no_stress)?;
    let centre = zone.physics == Physics::Timoshenko;
    let expected = if centre { (Points::Centre, 1) } else { (Points::Nodes, 2) };
    if (field.points, field.per_elem) != expected {
        return Err(model_error("BSIG : efforts de poutre definis ailleurs que dans le resultat de SIGM"));
    }
    let props = Properties::new(material, zone);
    let rows = beam_rows(zone.space);
    let mut out = Vec::new();
    for e in 0..zone.support.len() {
        let beam = beam_frame(nodes, zone, &props, e)?;
        let mut local = [0.0; 12];
        for (r, name) in SECTION_FORCES.iter().enumerate() {
            let Some(values) = field.comp(name) else { continue };
            let at = &values[e * field.per_elem..(e + 1) * field.per_elem];
            local[r] -= at[0];
            local[r + 6] += at[at.len() - 1];
        }
        if centre {
            // The moments at the ends balance the constant shear forces.
            let (y, z) = (local[7] * beam.length / 2.0, local[8] * beam.length / 2.0);
            for (row, moment) in [(5, -y), (11, -y), (4, z), (10, z)] {
                local[row] += moment;
            }
        }
        let global = beam.to_global(&local);
        out.extend(rows.iter().map(|&r| global[r]));
    }
    Ok(out)
}

/// `GRAD`: gradient of a temperature, concentration or displacement field,
/// components named `T,X`, `CO,X` or `UX,Y`. The hoop term of an axisymmetric displacement is `UT,T`.
pub fn gradient(nodes: &NodeStore, model: &Model, solution: &NodeField) -> Result<ElemField> {
    crate::plan_gene::refuse(model, "GRAD d'un deplacement (utiliser EPSI)")?;
    per_zone(model, "GRADIENT", |zone| {
        if !matches!(zone.physics, Physics::Conduction | Physics::Diffusion(_) | Physics::Elastic) {
            return Err(Error::unsupported(format!("GRAD pour {}", zone.physics.name())));
        }
        if matches!(zone.space, Space::Fourier(_)) {
            return Err(Error::unsupported("GRAD en mode FOUR : utiliser EPSI"));
        }
        let axes = axes(zone.space);
        let mut names: Vec<String> = zone_dofs(zone)
            .iter()
            .take_while(|d| d.0 == 0)
            .flat_map(|d| axes.iter().map(move |a| format!("{},{a}", d.1)))
            .collect();
        let hoop = zone.space == Space::Axisymmetric && zone.physics == Physics::Elastic;
        if hoop {
            names.push("UT,T".into());
        }
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        at_gauss(nodes, zone, solution, &names, |_, _, p, u, out| {
            out.extend(gradients(p, u).iter().flat_map(|g| g[..axes.len()].iter().copied()));
            if hoop {
                // That of the displacement itself, whatever the element does of its dilatation.
                let radial: f64 = p.n.iter().zip(u.iter().step_by(2)).map(|(n, u)| n / p.radius * u).sum();
                out.push(radial);
            }
            Ok(())
        })
    })
}

/// One field zone per zone of the model. Exchange boundaries carry none, unless
/// the model holds nothing else.
pub fn per_zone<'a>(
    model: &'a Model,
    subtype: &str,
    f: impl FnMut(&'a ModelZone) -> Result<FieldZone>,
) -> Result<ElemField> {
    let zones: Vec<&ModelZone> = model.zones.iter().filter(|z| !z.physics.is_exchange()).collect();
    if zones.is_empty() {
        return Err(model_error("ce modele ne porte pas de champ interieur"));
    }
    Ok(ElemField { zones: zones.into_iter().map(f).collect::<Result<_>>()?, subtype: subtype.into() })
}

/// Unknowns of one element in the order of `zone_dofs`.
pub fn element_values(dofs: &[(usize, &str)], elem: &[NodeId], field: &NodeField) -> Result<Vec<f64>> {
    dofs.iter()
        .map(|&(n, name)| {
            field.comp(name).and_then(|c| c.get(&elem[n])).copied().ok_or_else(|| {
                Error::operand(format!("le champ ne donne pas {name} a tous les noeuds du modele"))
            })
        })
        .collect()
}

/// Calls `f(element, rank of the point, point, unknowns of the element, out)`
/// at each integration point and files the pushed values under `names`.
fn at_gauss(
    nodes: &NodeStore,
    zone: &ModelZone,
    field: &NodeField,
    names: &[&str],
    f: impl Fn(usize, usize, &GaussPoint, &[f64], &mut Vec<f64>) -> Result<()>,
) -> Result<FieldZone> {
    let rule = stiffness_rule(zone);
    let dofs = zone_dofs(zone);
    let mut out = FieldZone::new(zone.support.clone(), Points::Gauss, rule.len());
    let count = rule.len() * zone.support.len();
    out.comps = names.iter().map(|n| ((*n).to_owned(), Vec::with_capacity(count))).collect();
    let mut values = Vec::new();
    for (e, elem) in zone.elements().enumerate() {
        let u = element_values(&dofs, &elem, field)?;
        for (g, p) in strain_points(nodes, zone, &rule, &elem)?.iter().enumerate() {
            values.clear();
            f(e, g, p, &u, &mut values)?;
            for (comp, v) in out.comps.iter_mut().zip(&values) {
                comp.1.push(*v);
            }
        }
    }
    Ok(out)
}

/// Gradient of each unknown carried by the nodes.
fn gradients(p: &GaussPoint, u: &[f64]) -> Vec<[f64; 3]> {
    let per_node = u.len() / p.grad.len();
    let mut out = vec![[0.0; 3]; per_node];
    for (shape_grad, at_node) in p.grad.iter().zip(u.chunks_exact(per_node)) {
        for (row, v) in out.iter_mut().zip(at_node) {
            row.iter_mut().zip(shape_grad).for_each(|(r, s)| *r += v * s);
        }
    }
    out
}

pub fn strain_at(zone: &ModelZone, p: &GaussPoint, u: &[f64]) -> Tensor {
    let u = &*displacements(zone, u);
    let mut out = [0.0; 6];
    for (column, v) in strain_columns(zone, p).iter().zip(u) {
        out.iter_mut().zip(column).for_each(|(o, c)| *o += c * v);
    }
    out
}

/// Section forces exerted by the part of the beam on the +x side: `EFFX` is
/// positive in tension. Given at both nodes for `POUT`, at the centre for `TIMO`.
fn beam_forces(
    nodes: &NodeStore,
    zone: &ModelZone,
    props: &Properties,
    field: &NodeField,
) -> Result<FieldZone> {
    let rows = beam_rows(zone.space);
    let kept: Vec<usize> = rows.iter().copied().filter(|r| *r < 6).collect();
    let centre = zone.physics == Physics::Timoshenko;
    let mut out = if centre {
        FieldZone::new(zone.support.clone(), Points::Centre, 1)
    } else {
        FieldZone::new(zone.support.clone(), Points::Nodes, 2)
    };
    out.comps = kept.iter().map(|&r| (SECTION_FORCES[r].to_owned(), Vec::new())).collect();
    let dofs = zone_dofs(zone);
    for (e, elem) in zone.support.elements().enumerate() {
        let u = element_values(&dofs, elem, field)?;
        let mut spatial = [0.0; 12];
        for (&row, v) in rows.iter().zip(&u) {
            spatial[row] = *v;
        }
        let beam = beam_frame(nodes, zone, props, e)?;
        let local = beam.to_local(&spatial);
        let k = beam.local_stiffness(zone.physics);
        let end: Vec<f64> = k.iter().map(|row| row.iter().zip(&local).map(|(a, b)| a * b).sum()).collect();
        for (comp, &r) in out.comps.iter_mut().zip(&kept) {
            let (first, second) = (-end[r], end[r + 6]);
            if centre {
                comp.1.push(0.5 * (first + second));
            } else {
                comp.1.extend([first, second]);
            }
        }
    }
    Ok(out)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Location {
    Nodes,
    Centre,
    Gauss,
}

/// The points of `location` in the elements of a zone, and the matrix that takes
/// the values at the nodes of one element to them.
fn interpolation_weights(zone: &ModelZone, location: Location) -> Result<(Points, Vec<Vec<f64>>)> {
    let kind = zone.support.kind;
    let (points, positions) = match location {
        Location::Nodes => return Ok((Points::Nodes, identity(kind.nodes()))),
        Location::Centre => (Points::Centre, vec![centre(kind)]),
        Location::Gauss => (Points::Gauss, stiffness_rule(zone).iter().map(|q| q.0).collect()),
    };
    Ok((points, positions.iter().map(|&xi| shape(kind, xi).map(|s| s.0)).collect::<Result<_>>()?))
}

fn identity(n: usize) -> Vec<Vec<f64>> {
    (0..n).map(|i| (0..n).map(|j| f64::from(u8::from(i == j))).collect()).collect()
}

fn apply(matrix: &[Vec<f64>], values: &[f64]) -> Vec<f64> {
    matrix.iter().map(|row| row.iter().zip(values).map(|(a, b)| a * b).sum()).collect()
}

/// An element whatever its first node and its orientation.
fn element_key(kind: ElemKind, element: &[NodeId]) -> (ElemKind, Vec<NodeId>) {
    let mut nodes = element.to_vec();
    nodes.sort_unstable();
    (kind, nodes)
}

/// `CHAN 'GRAVITE'|'NOEUD'|'STRESSES'`: the field at other points of the same
/// elements, on the zones of `model`. No value leaves its element, so that a jump
/// between two elements stays one. Zones that overlap must agree where they do.
pub fn relocate(field: &ElemField, model: &Model, location: Location) -> Result<ElemField> {
    // Where each element of each zone of the field is.
    let ranks: Vec<HashMap<_, Vec<usize>>> = field
        .zones
        .iter()
        .map(|z| {
            let mut ranks: HashMap<_, Vec<usize>> = HashMap::new();
            for (i, e) in z.support.elements().enumerate() {
                ranks.entry(element_key(z.support.kind, e)).or_default().push(i);
            }
            ranks
        })
        .collect();
    let names = field.component_names();
    let mut out = per_zone(model, &field.subtype, |zone| {
        let kind = zone.support.kind;
        let keys: Vec<_> = zone.support.elements().map(|e| element_key(kind, e)).collect();
        let (points, weights) = interpolation_weights(zone, location)?;
        let mut out = FieldZone::new(zone.support.clone(), points, weights.len());
        // To the nodes of an element of each zone of the field.
        let extrapolations: Vec<Option<Vec<Vec<f64>>>> = field
            .zones
            .iter()
            .zip(&ranks)
            .map(|(z, ranks)| {
                let used = keys.iter().any(|k| ranks.contains_key(k));
                used.then(|| extrapolation(kind, z.points, z.per_elem)).transpose()
            })
            .collect::<Result<_>>()?;
        let sources: Vec<_> = field
            .zones
            .iter()
            .zip(&ranks)
            .zip(&extrapolations)
            .filter_map(|((z, ranks), e)| e.as_ref().map(|e| (z, ranks, e)))
            .collect();
        for name in &names {
            let given: Vec<_> = sources.iter().filter_map(|s| Some((s, s.0.comp(name)?))).collect();
            if given.is_empty() {
                continue;
            }
            let mut data = Vec::with_capacity(weights.len() * zone.support.len());
            for (element, key) in zone.support.elements().zip(&keys) {
                let mut found = given
                    .iter()
                    .flat_map(|(source, values)| {
                        let ranks = source.1.get(key).into_iter().flatten();
                        ranks.map(move |&e| {
                            (source.0, source.2, &values[e * source.0.per_elem..][..source.0.per_elem], e)
                        })
                    })
                    .map(|(from, extrapolate, values, e)| {
                        let source = &from.support.conn[e * kind.nodes()..(e + 1) * kind.nodes()];
                        if source == element && from.points == points && from.per_elem == weights.len() {
                            return values.to_vec();
                        }
                        let nodal = apply(extrapolate, values);
                        let at: Vec<f64> = element
                            .iter()
                            .map(|n| source.iter().position(|s| s == n).map_or(0.0, |i| nodal[i]))
                            .collect();
                        apply(&weights, &at)
                    });
                let Some(kept) = found.next() else {
                    return Err(Error::value(format!(
                        "CHAN : composante {name} absente d'elements du modele"
                    )));
                };
                if found.any(|other| other != kept) {
                    return Err(Error::value(format!(
                        "CHAN : composante {name} definie deux fois sur un element, avec des valeurs differentes"
                    )));
                }
                data.extend(kept);
            }
            out.comps.push((name.clone(), data));
        }
        for (name, curve) in sources.iter().flat_map(|s| &s.0.curves) {
            match out.curve(name) {
                None => out.curves.push((name.clone(), curve.clone())),
                Some(old) if old == &**curve => {}
                Some(_) => {
                    return Err(Error::value(format!("CHAN : courbe {name} differente dans une meme zone")));
                }
            }
        }
        Ok(out)
    })?;
    out.zones.retain(|z| !(z.comps.is_empty() && z.curves.is_empty()));
    if out.zones.is_empty() {
        return Err(Error::value("CHAN : le MCHAML n'a aucun element du modele"));
    }
    Ok(out)
}

/// `CHAN CHAM`: interpolates a nodal field inside the elements of a model. A component
/// carried by none of its nodes, such as the multipliers of a solution, is left out.
pub fn to_elements(field: &NodeField, model: &Model, location: Location) -> Result<ElemField> {
    let nodes: std::collections::HashSet<NodeId> =
        model.zones.iter().flat_map(|z| z.support.conn.iter().copied()).collect();
    let comps: Vec<_> =
        field.comps.iter().filter(|(_, values)| values.keys().any(|n| nodes.contains(n))).collect();
    if comps.is_empty() {
        return Err(Error::operand("le champ n'a aucune valeur sur les noeuds du modele"));
    }
    per_zone(model, "SCALAIRE", |zone| {
        let (points, weights) = interpolation_weights(zone, location)?;
        let mut out = FieldZone::new(zone.support.clone(), points, weights.len());
        for (name, values) in &comps {
            let mut data = Vec::with_capacity(weights.len() * zone.support.len());
            for elem in zone.support.elements() {
                let at: Vec<f64> =
                    elem.iter().map(|n| values.get(n).copied()).collect::<Option<_>>().ok_or_else(|| {
                        Error::operand(format!("composante {name} absente de noeuds du modele"))
                    })?;
                data.extend(weights.iter().map(|w| w.iter().zip(&at).map(|(a, b)| a * b).sum::<f64>()));
            }
            out.comps.push((name.to_string(), data));
        }
        Ok(out)
    })
}

/// `CHAN CHPO`: extrapolates to the nodes, then averages between elements.
pub fn to_nodes(field: &ElemField) -> Result<NodeField> {
    let mut out = NodeField::new(Nature::Diffuse);
    for name in field.component_names() {
        let mut sums: std::collections::BTreeMap<NodeId, (f64, f64)> = Default::default();
        for zone in &field.zones {
            let Some(values) = zone.comp(&name) else { continue };
            let kind = zone.support.kind;
            let extrapolate = extrapolation(kind, zone.points, zone.per_elem)?;
            for (elem, at) in zone.support.elements().zip(values.chunks_exact(zone.per_elem)) {
                for (&n, row) in elem.iter().zip(&extrapolate) {
                    let s = sums.entry(n).or_insert((0.0, 0.0));
                    s.0 += row.iter().zip(at).map(|(a, b)| a * b).sum::<f64>();
                    s.1 += 1.0;
                }
            }
        }
        *out.comp_mut(&name) = sums.into_iter().map(|(n, (sum, count))| (n, sum / count)).collect();
    }
    Ok(out)
}

/// Corners of the reference triangle.
const CORNERS: [[f64; 2]; 3] = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];

/// Matrix taking the values known in an element to its nodes.
pub(crate) fn extrapolation(kind: ElemKind, points: Points, per_elem: usize) -> Result<Vec<Vec<f64>>> {
    let n = kind.nodes();
    if per_elem == 1 {
        return Ok(vec![vec![1.0]; n]);
    }
    if points == Points::Nodes {
        return Ok(identity(n));
    }
    if points == Points::Gauss && kind == ElemKind::Tri3 && per_elem == 3 {
        return CORNERS.iter().map(|&[r, s]| Ok(simplex_fit(&shape(kind, [r, s, 0.0])?.0))).collect();
    }
    let positions = quadrature(kind);
    if points != Points::Gauss || per_elem != positions.len() {
        return Err(Error::unsupported(format!("extrapolation aux noeuds des elements {}", kind.name())));
    }
    if kind == ElemKind::Tri6 {
        // Three points only define a linear function.
        const NODES: [[f64; 2]; 6] = [[0.0, 0.0], [0.5, 0.0], [1.0, 0.0], [0.5, 0.5], [0.0, 1.0], [0.0, 0.5]];
        return NODES.iter().map(|&[r, s]| Ok(simplex_fit(&shape(ElemKind::Tri3, [r, s, 0.0])?.0))).collect();
    }
    if kind == ElemKind::Te10 {
        // So do four points in space.
        return TETRAHEDRON.iter().map(|&xi| Ok(simplex_fit(&shape(ElemKind::Tet4, xi)?.0))).collect();
    }
    let interpolation: Vec<Vec<f64>> =
        positions.iter().map(|q| Ok(shape(kind, q.0)?.0)).collect::<Result<_>>()?;
    // Nodal values whose interpolation is closest to the known ones: solve the
    // normal equations by Gauss-Jordan.
    let mut a: Vec<Vec<f64>> = (0..n)
        .map(|i| {
            let normal = (0..n).map(|j| interpolation.iter().map(|row| row[i] * row[j]).sum());
            normal.chain(interpolation.iter().map(|row| row[i])).collect()
        })
        .collect();
    for k in 0..n {
        let p = (k..n).max_by(|&x, &y| a[x][k].abs().total_cmp(&a[y][k].abs())).unwrap_or(k);
        a.swap(k, p);
        let pivot = a[k].clone();
        for (i, row) in a.iter_mut().enumerate() {
            let factor = if i == k { 1.0 - 1.0 / pivot[k] } else { row[k] / pivot[k] };
            row.iter_mut().zip(&pivot).for_each(|(v, p)| *v -= factor * p);
        }
    }
    Ok(a.into_iter().map(|row| row[n..].to_vec()).collect())
}
