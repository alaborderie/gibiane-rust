//! Element matrices: stiffness, conductivity, mass, capacity and damping.

use crate::material::{
    Conduction, Elasticity, Matrix6, Properties, Property, Tensor, apply, check_diffusion, section_names,
};
use crate::model_error;
use crate::shape::{GaussPoint, RulePoint, centre, gauss_points, mass_quadrature, stiffness_rule};
use crate::{fluid, plan_gene, porous, shell};
use gibiane_core::mesh::{cross, sub, unit};
use gibiane_core::{
    Behaviour, ElemField, ElementBlock, Error, Mesh, Model, ModelZone, NodeId, NodeStore, Physics, Real,
    Result, Source, Space, StiffBlock, Stiffness, StiffnessKind,
};
use std::rc::Rc;

/// `RIGI`: elastic stiffness of a mechanical model.
pub fn stiffness(nodes: &NodeStore, model: &Model, material: &ElemField) -> Result<Stiffness> {
    fluid::check_units(model, material)?;
    assemble_scaled(model, material, StiffnessKind::Stiffness, Some("YOUN"), |zone, props| {
        match zone.physics {
            Physics::Bar | Physics::Elastic => Some(elastic(nodes, zone, props, "YOUN")),
            Physics::Beam | Physics::Timoshenko => {
                Some(beam(nodes, zone, props, |b| Ok(b.local_stiffness(zone.physics))))
            }
            Physics::Coq2 | Physics::Dkt | Physics::Coq4 => Some(shell::stiffness(nodes, zone, props)),
            Physics::Liquid => Some(fluid::stiffness(nodes, zone, props)),
            Physics::Interface => Some(fluid::interface(nodes, model, material, zone)),
            Physics::Porous => Some(porous::stiffness(nodes, zone, props)),
            Physics::Conduction | Physics::Convection | Physics::Radiation | Physics::Diffusion(_) => None,
        }
    })
}

/// `COND`: conductivity or diffusivity of the domain and exchange matrix of its boundary, or
/// permeability of a porous domain. Radiation is not linear: `RAYO` linearises
/// it.
pub fn conductivity(nodes: &NodeStore, model: &Model, material: &ElemField) -> Result<Stiffness> {
    if model.zones.iter().any(|z| z.physics == Physics::Porous) {
        return porous::permeability(nodes, model, material);
    }
    let linear =
        Model { zones: model.zones.iter().filter(|z| z.physics != Physics::Radiation).cloned().collect() };
    assemble(&linear, material, StiffnessKind::Conductivity, |zone, props| match zone.physics {
        Physics::Conduction | Physics::Diffusion(_) => Some(conduction(nodes, zone, props)),
        Physics::Convection => Some(consistent(nodes, zone, props, &["H"], 1)),
        _ => None,
    })
}

/// `CONV` without an outside temperature: the exchange matrix alone.
pub fn convection(nodes: &NodeStore, model: &Model, material: &ElemField) -> Result<Stiffness> {
    let boundary = convective(model)?;
    conductivity(nodes, &boundary, material)
}

/// The exchange boundaries of a model.
pub fn convective(model: &Model) -> Result<Model> {
    let zones: Vec<ModelZone> =
        model.zones.iter().filter(|z| z.physics == Physics::Convection).cloned().collect();
    if zones.is_empty() {
        return Err(model_error("CONV attend un modele THERMIQUE CONVECTION"));
    }
    Ok(Model { zones })
}

/// `CAPA`: heat capacity `RHO C`, or `CDIF` of a species. Exchange boundaries
/// store nothing.
pub fn capacity(nodes: &NodeStore, model: &Model, material: &ElemField) -> Result<Stiffness> {
    let stores = |z: &&ModelZone| z.physics == Physics::Conduction || z.physics.species().is_some();
    let domain = Model { zones: model.zones.iter().filter(stores).cloned().collect() };
    if domain.zones.is_empty() {
        return Err(model_error("CAPA attend un modele THERMIQUE ou DIFFUSION"));
    }
    assemble(&domain, material, StiffnessKind::Capacity, |zone, props| {
        let density: &[&str] = if zone.physics.species().is_some() { &["CDIF"] } else { &["RHO", "C"] };
        Some(consistent(nodes, zone, props, density, 1))
    })
}

pub fn conducting(model: &Model) -> impl Iterator<Item = &ModelZone> {
    model.zones.iter().filter(|z| z.physics == Physics::Conduction)
}

/// `MASS`: consistent mass, from the shape functions of the stiffness.
pub fn mass(nodes: &NodeStore, model: &Model, material: &ElemField) -> Result<Stiffness> {
    // The coupling of a fluid with a structure holds no mass.
    let massive =
        Model { zones: model.zones.iter().filter(|z| z.physics != Physics::Interface).cloned().collect() };
    if massive.zones.is_empty() {
        return Err(model_error("MASS : un RACCORD seul n'a pas de masse"));
    }
    if massive.zones.iter().any(|z| z.physics == Physics::Porous) {
        return Err(Error::unsupported("MASS d'un modele POREUX (dynamique)"));
    }
    plan_gene::refuse(model, "MASS")?;
    fluid::check_units(&massive, material)?;
    assemble_scaled(&massive, material, StiffnessKind::Mass, Some("RHO"), |zone, props| match zone.physics {
        Physics::Bar | Physics::Elastic => {
            Some(consistent(nodes, zone, props, &["RHO"], zone.space.translations().len()))
        }
        Physics::Beam | Physics::Timoshenko => Some(beam(nodes, zone, props, |b| b.local_mass(zone.physics))),
        Physics::Coq2 | Physics::Dkt | Physics::Coq4 => Some(shell::mass(nodes, zone, props)),
        Physics::Liquid => Some(fluid::mass(nodes, zone, props)),
        _ => None,
    })
}

/// `AMOR` of a model: Kelvin-Voigt solid whose viscous stress follows Hooke's
/// law with the modulus `VISQ`.
pub fn damping(nodes: &NodeStore, model: &Model, material: &ElemField) -> Result<Stiffness> {
    let slender = |p: Physics| matches!(p, Physics::Beam | Physics::Timoshenko) || p.is_shell();
    if model.zones.iter().any(|z| slender(z.physics)) {
        return Err(Error::unsupported("AMOR d'un modele de poutre ou de coque : utiliser AMOR A M B K"));
    }
    if let Some(z) = model.zones.iter().find(|z| z.physics.has_pressure()) {
        return Err(Error::unsupported(format!("AMOR d'un modele {}", z.physics.name())));
    }
    plan_gene::refuse(model, "AMOR d'un modele")?;
    assemble_scaled(model, material, StiffnessKind::Damping, Some("VISQ"), |zone, props| {
        (!zone.physics.is_scalar()).then(|| elastic(nodes, zone, props, "VISQ"))
    })
}

/// `AMOR A M B K`: linear combination of matrices, without their constraints.
pub fn rayleigh_damping(terms: &[(Real, Rc<Stiffness>)]) -> Stiffness {
    let elements = |b: &Rc<StiffBlock>| matches!(**b, StiffBlock::Elements(_));
    let blocks = terms.iter().flat_map(|(k, m)| m.scaled(*k).blocks).filter(elements).collect();
    Stiffness { blocks, kind: StiffnessKind::Damping }
}

/// Matrix of a zone given by its element values.
pub fn block(zone: &ModelZone, data: Vec<f64>) -> Rc<StiffBlock> {
    Rc::new(StiffBlock::Elements(computed(zone, data)))
}

fn computed(zone: &ModelZone, data: Vec<f64>) -> ElementBlock {
    let pole = zone.space.pole();
    ElementBlock { pole, ..ElementBlock::computed(zone.support.clone(), zone_dofs(zone), data) }
}

/// One block per zone; `matrices` gives `None` where the physics does not fit.
pub fn assemble<'a>(
    model: &'a Model,
    material: &'a ElemField,
    kind: StiffnessKind,
    matrices: impl FnMut(&'a ModelZone, &Properties<'a>) -> Option<Result<Vec<f64>>>,
) -> Result<Stiffness> {
    assemble_scaled(model, material, kind, None, matrices)
}

/// `factor` names a modulus or a density to which the matrices are proportional.
/// Where it is uniform they are computed without it, and it is their exact scale.
fn assemble_scaled<'a>(
    model: &'a Model,
    material: &'a ElemField,
    kind: StiffnessKind,
    factor: Option<&'static str>,
    mut matrices: impl FnMut(&'a ModelZone, &Properties<'a>) -> Option<Result<Vec<f64>>>,
) -> Result<Stiffness> {
    let mut out = Stiffness { blocks: Vec::new(), kind };
    for zone in &model.zones {
        let mut props = Properties::new(material, zone);
        let mut scale = Real::from(1);
        for name in proportional(zone, factor, &props) {
            if let Some(given) = props.given(name) {
                scale = scale.times(given);
                props.replace(name, 1.0);
            }
        }
        let data = matrices(zone, &props).ok_or_else(|| {
            let wanted = match kind {
                StiffnessKind::Conductivity | StiffnessKind::Capacity => "THERMIQUE ou DIFFUSION",
                _ => "MECANIQUE",
            };
            model_error(format!("un modele {wanted} est attendu"))
        })??;
        let one = computed(zone, data);
        let one = match props.origin() {
            Some((parameters, error)) => {
                let formula = format!(
                    "{kind:?} {:?} {:?} {:?} {}",
                    zone.physics, zone.space, zone.behaviour, zone.mean_dilatation
                );
                let source = Source::of(&(formula, zone.support.kind, parameters));
                ElementBlock { source, error: one.error + error, ..one }
            }
            None => one,
        };
        out.blocks.push(Rc::new(StiffBlock::Elements(ElementBlock { scale, ..one })));
    }
    Ok(out)
}

/// Parameters to which the matrices of a zone are proportional: the density or
/// a modulus, and the section of bars and plane solids.
fn proportional(zone: &ModelZone, factor: Option<&'static str>, props: &Properties) -> Vec<&'static str> {
    let Some(factor) = factor.filter(|_| !zone.physics.has_pressure()) else { return Vec::new() };
    // The moduli of an orthotropic material are several.
    let mut out = vec![factor];
    if factor != "RHO" && zone.behaviour == Behaviour::Orthotropic {
        out.clear();
    }
    let filled =
        zone.physics == Physics::Bar || (zone.physics == Physics::Elastic && !is_unit_slice(zone.space));
    if filled {
        out.extend(section_names(zone).iter().copied().find(|n| props.has(n)));
    }
    out
}

/// Whether the mode describes a slice of unit thickness, whatever the material says.
fn is_unit_slice(space: Space) -> bool {
    space == Space::PlaneStrain || space.is_generalized()
}

/// Unknowns of one element, node by node, then those of the whole section.
pub fn zone_dofs(zone: &ModelZone) -> Vec<(usize, &'static str)> {
    let names: Vec<&'static str> = match zone.physics {
        Physics::Conduction | Physics::Convection | Physics::Radiation => vec!["T"],
        Physics::Diffusion(species) => vec![species.primal],
        Physics::Bar | Physics::Elastic => zone.space.translations().to_vec(),
        Physics::Beam | Physics::Timoshenko | Physics::Coq2 | Physics::Dkt | Physics::Coq4 => {
            [zone.space.translations(), zone.space.rotations()].concat()
        }
        Physics::Liquid => vec!["P", "PI"],
        Physics::Interface => [zone.space.translations(), &["P"]].concat(),
        Physics::Porous => return porous::dofs(zone),
    };
    let count = zone.support.kind.nodes();
    let mut out: Vec<_> = (0..count).flat_map(|n| names.iter().map(move |&name| (n, name))).collect();
    if zone.space.pole().is_some() {
        out.extend(plan_gene::UNKNOWNS.map(|name| (count, name)));
    }
    out
}

/// `RIGI 'UX' k GEO` and `MASS 'UX' m GEO`: springs to the ground, or point
/// masses, at isolated nodes.
pub fn nodal_matrix(
    points: &Mesh,
    names: &[&'static str],
    value: impl Into<Real>,
    kind: StiffnessKind,
) -> Stiffness {
    let support = Rc::new(points.zones[0].clone());
    let n = names.len();
    let mut one = vec![0.0; n * n];
    (0..n).for_each(|i| one[i * n + i] = 1.0);
    Stiffness::single(
        StiffBlock::Elements(ElementBlock {
            dofs: names.iter().map(|&name| (0, name)).collect(),
            unit: Rc::new(one.repeat(support.len())),
            scale: value.into(),
            error: 0.0,
            source: Source::DATA,
            support,
            pole: None,
        }),
        kind,
    )
}

/// Axis and length of a two-node element.
pub fn axis(nodes: &NodeStore, elem: &[NodeId]) -> Result<([f64; 3], f64)> {
    let length = nodes.distance(elem[0], elem[1]);
    Ok((unit(sub(nodes.xyz(elem[1]), nodes.xyz(elem[0])))?, length))
}

/// Local frame of a beam (rows x, y, z) and its stiffness in that frame.
pub struct BeamFrame {
    pub frame: [[f64; 3]; 3],
    pub length: f64,
    pub section: Section,
}

pub struct Section {
    axial: f64,
    torsion: f64,
    /// `E*INRY`, bending in the local xOz plane.
    bend_y: f64,
    /// `E*INRZ`, bending in the local xOy plane.
    bend_z: f64,
    /// `G*SECY` and `G*SECZ`, infinite when shear strain is neglected.
    shear_y: f64,
    shear_z: f64,
    /// Masses per unit length for `MASS`; absent when `RHO` is not given.
    inertia: Option<Inertia>,
}

/// `RHO` times the section and its second moments.
#[derive(Clone, Copy)]
struct Inertia {
    area: f64,
    about_y: f64,
    about_z: f64,
}

pub fn beam_frame(nodes: &NodeStore, zone: &ModelZone, props: &Properties, e: usize) -> Result<BeamFrame> {
    let elem = &zone.support.conn[2 * e..2 * e + 2];
    let (x, length) = axis(nodes, elem)?;
    let at = [(centre(zone.support.kind), 1.0)];
    let need = |name: &str| props.require(name, &at).map(|p| p.at(e, 0));
    let maybe = |name: &str| props.get(name, &at).map(|p| p.map(|p| p.at(e, 0)));
    let spatial = zone.space.dim() == 3;
    let y = match (spatial, maybe("VX")?, maybe("VY")?, maybe("VZ")?) {
        (true, Some(a), Some(b), Some(c)) => [a, b, c],
        // Without VECT, Oy stays in the global XY plane.
        (true, ..) if x[0].hypot(x[1]) > 1e-9 => cross([0.0, 0.0, 1.0], x),
        (true, ..) => [0.0, 1.0, 0.0],
        (false, ..) => cross([0.0, 0.0, 1.0], x),
    };
    let z = unit(cross(x, y)).map_err(|_| model_error("VECT est parallele a l'axe de la poutre"))?;
    let (young, area, bend) = (need("YOUN")?, need("SECT")?, need("INRZ")?);
    let timoshenko = zone.physics == Physics::Timoshenko;
    let shear_modulus = if spatial || timoshenko || maybe("SECY")?.is_some() {
        young / (2.0 * (1.0 + need("NU")?))
    } else {
        0.0
    };
    let reduced = |given: Option<f64>| match given {
        Some(s) => shear_modulus * s,
        None if timoshenko => shear_modulus * area,
        None => f64::INFINITY,
    };
    let inertia_y = if spatial { need("INRY")? } else { 0.0 };
    let inertia =
        maybe("RHO")?.map(|rho| Inertia { area: rho * area, about_y: rho * inertia_y, about_z: rho * bend });
    Ok(BeamFrame {
        frame: [x, cross(z, x), z],
        length,
        section: Section {
            axial: young * area,
            torsion: if spatial { shear_modulus * need("TORS")? } else { 0.0 },
            bend_y: young * inertia_y,
            bend_z: young * bend,
            shear_y: reduced(maybe("SECY")?),
            shear_z: reduced(maybe("SECZ")?),
            inertia,
        },
    })
}

impl BeamFrame {
    /// 12x12 stiffness in the local frame, unknowns `u v w rx ry rz` per node.
    pub fn local_stiffness(&self, physics: Physics) -> [[f64; 12]; 12] {
        let (l, s) = (self.length, &self.section);
        let mut k = [[0.0; 12]; 12];
        couple(&mut k, 0, s.axial / l, -s.axial / l);
        couple(&mut k, 3, s.torsion / l, -s.torsion / l);
        for (v, r, ei, ga, sign) in [(1, 5, s.bend_z, s.shear_y, 1.0), (2, 4, s.bend_y, s.shear_z, -1.0)] {
            let block = if physics == Physics::Timoshenko {
                linear_bending(ei, ga, l)
            } else {
                hermite_bending(ei, ga, l)
            };
            place_bending(&mut k, (v, r, sign), &block);
        }
        k
    }

    /// Consistent mass. `POUT` follows Euler-Bernoulli theory, whose sections
    /// carry no rotary inertia in bending; `TIMO` sections do. Twisting turns
    /// the section about its axis, with the polar moment `INRY + INRZ`.
    pub fn local_mass(&self, physics: Physics) -> Result<[[f64; 12]; 12]> {
        let i = self.section.inertia.ok_or_else(|| model_error("parametre RHO absent du materiau"))?;
        let l = self.length;
        let mut m = [[0.0; 12]; 12];
        let mut linear = |at: usize, density: f64| {
            couple(&mut m, at, density * l / 3.0, density * l / 6.0);
        };
        linear(0, i.area);
        linear(3, i.about_y + i.about_z);
        if physics == Physics::Timoshenko {
            linear(1, i.area);
            linear(2, i.area);
            linear(4, i.about_y);
            linear(5, i.about_z);
            return Ok(m);
        }
        let c = i.area * l / 420.0;
        let hermite = [
            [156.0, 22.0 * l, 54.0, -13.0 * l],
            [22.0 * l, 4.0 * l * l, 13.0 * l, -3.0 * l * l],
            [54.0, 13.0 * l, 156.0, -22.0 * l],
            [-13.0 * l, -3.0 * l * l, -22.0 * l, 4.0 * l * l],
        ]
        .map(|row| row.map(|v| c * v));
        place_bending(&mut m, (1, 5, 1.0), &hermite);
        place_bending(&mut m, (2, 4, -1.0), &hermite);
        Ok(m)
    }

    /// Local components to global ones for the 12 unknowns.
    pub fn to_global(&self, local: &[f64; 12]) -> [f64; 12] {
        std::array::from_fn(|i| (0..3).map(|a| self.frame[a][i % 3] * local[i - i % 3 + a]).sum())
    }

    /// Global components to local ones for the 12 unknowns.
    pub fn to_local(&self, global: &[f64; 12]) -> [f64; 12] {
        let mut out = [0.0; 12];
        for (g, o) in global.as_chunks::<3>().0.iter().zip(out.as_chunks_mut::<3>().0) {
            for (row, value) in self.frame.iter().zip(o) {
                *value = row.iter().zip(g).map(|(a, b)| a * b).sum();
            }
        }
        out
    }
}

/// Symmetric coupling of one unknown with itself at the two nodes.
fn couple(k: &mut [[f64; 12]; 12], i: usize, own: f64, other: f64) {
    k[i][i] = own;
    k[i + 6][i + 6] = own;
    k[i][i + 6] = other;
    k[i + 6][i] = other;
}

/// Files the matrix of one bending plane, unknowns `deflection rotation` per
/// node; the sign links slope to rotation (`v' = rz` but `w' = -ry`).
fn place_bending(k: &mut [[f64; 12]; 12], (v, r, sign): (usize, usize, f64), block: &[[f64; 4]; 4]) {
    let map = [(v, 1.0), (r, sign), (v + 6, 1.0), (r + 6, sign)];
    for (&(i, si), row) in map.iter().zip(block) {
        for (&(j, sj), value) in map.iter().zip(row) {
            k[i][j] = si * sj * value;
        }
    }
}

/// Cubic deflection, exact for end loads; `ga` infinite gives Euler-Bernoulli.
fn hermite_bending(ei: f64, ga: f64, l: f64) -> [[f64; 4]; 4] {
    let phi = 12.0 * ei / (ga * l * l);
    let c = ei / (l * l * l * (1.0 + phi));
    let (a, b) = ((4.0 + phi) * l * l, (2.0 - phi) * l * l);
    let m = 6.0 * l;
    [[12.0, m, -12.0, m], [m, a, -m, b], [-12.0, -m, 12.0, -m], [m, b, -m, a]].map(|row| row.map(|v| v * c))
}

/// Linear deflection and rotation with one shear integration point.
fn linear_bending(ei: f64, ga: f64, l: f64) -> [[f64; 4]; 4] {
    let shear = [-1.0 / l, -0.5, 1.0 / l, -0.5];
    let curvature = [0.0, -1.0 / l, 0.0, 1.0 / l];
    let mut k = [[0.0; 4]; 4];
    for (i, row) in k.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            *v = l * (ga * shear[i] * shear[j] + ei * curvature[i] * curvature[j]);
        }
    }
    k
}

/// Rows of the 12 spatial unknowns kept in this calculation mode.
pub fn beam_rows(space: Space) -> &'static [usize] {
    if space.dim() == 3 { &[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11] } else { &[0, 1, 5, 6, 7, 11] }
}

/// Local matrices of a beam zone turned into the global frame.
fn beam(
    nodes: &NodeStore,
    zone: &ModelZone,
    props: &Properties,
    local: impl Fn(&BeamFrame) -> Result<[[f64; 12]; 12]>,
) -> Result<Vec<f64>> {
    let rows = beam_rows(zone.space);
    let mut out = Vec::new();
    for e in 0..zone.support.len() {
        let beam = beam_frame(nodes, zone, props, e)?;
        let k = local(&beam)?;
        turn(&beam.frame, &k, rows, &mut out);
    }
    Ok(out)
}

/// Work of a normal force, given for each element, in the slopes of the
/// deflection of beams: cubic for `POUT`, linear for `TIMO`.
pub fn geometric_beam(nodes: &NodeStore, zone: &ModelZone, force: impl Fn(usize) -> f64) -> Result<Vec<f64>> {
    let rows = beam_rows(zone.space);
    let mut out = Vec::with_capacity(zone.support.len() * rows.len() * rows.len());
    for (e, elem) in zone.support.elements().enumerate() {
        let (x, l) = axis(nodes, elem)?;
        // Any transverse axes do: both bending planes are alike.
        let helper = if x[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let y = if zone.space.dim() == 3 { unit(cross(x, helper))? } else { cross([0.0, 0.0, 1.0], x) };
        let c = force(e) / l;
        let block = if zone.physics == Physics::Timoshenko {
            [[c, 0.0, -c, 0.0], [0.0; 4], [-c, 0.0, c, 0.0], [0.0; 4]]
        } else {
            let (a, b, m) = (2.0 * l * l / 15.0, -l * l / 30.0, l / 10.0);
            [[1.2, m, -1.2, m], [m, a, -m, b], [-1.2, -m, 1.2, -m], [m, b, -m, a]].map(|r| r.map(|v| c * v))
        };
        let mut local = [[0.0; 12]; 12];
        place_bending(&mut local, (1, 5, 1.0), &block);
        place_bending(&mut local, (2, 4, -1.0), &block);
        turn(&[x, y, cross(x, y)], &local, rows, &mut out);
    }
    Ok(out)
}

/// Appends the kept rows of a symmetric local beam matrix seen from the global axes,
/// where the rounding of the products would differ between both halves.
fn turn(r: &[[f64; 3]; 3], k: &[[f64; 12]; 12], rows: &[usize], out: &mut Vec<f64>) {
    let start = out.len();
    for &i in rows {
        for &j in rows {
            let (bi, bj) = (i - i % 3, j - j % 3);
            let mut v = 0.0;
            for a in 0..3 {
                for b in 0..3 {
                    v += r[a][i % 3] * k[bi + a][bj + b] * r[b][j % 3];
                }
            }
            out.push(v);
        }
    }
    mirror(&mut out[start..], rows.len());
}

/// Strain of each unknown of an element, in the order of [`zone_dofs`]: `XX YY ZZ XY (XZ YZ)`
/// with engineering shears, `RR ZZ TT RZ (RT ZT)` around an axis, or the axial
/// strain of a bar.
pub fn strain_columns(zone: &ModelZone, p: &GaussPoint) -> Vec<Tensor> {
    let mut out = Vec::with_capacity(p.grad.len() * zone.space.translations().len());
    for (&[x, y, z], n) in p.grad.iter().zip(&p.n) {
        if zone.physics == Physics::Bar {
            out.extend([x, y, z][..zone.space.dim()].iter().map(|&g| [g, 0.0, 0.0, 0.0, 0.0, 0.0]));
        } else if zone.space == Space::Line {
            out.push([x, 0.0, 0.0, 0.0, 0.0, 0.0]);
        } else if zone.space == Space::Solid {
            out.extend([[x, 0.0, 0.0, y, z, 0.0], [0.0, y, 0.0, x, 0.0, z], [0.0, 0.0, z, 0.0, x, y]]);
        } else if let Space::Fourier(rank) = zone.space {
            let (around, turned) = (n / p.radius, f64::from(rank) * n / p.radius);
            out.extend([
                [x, 0.0, around, y, -turned, 0.0],
                [0.0, y, 0.0, x, 0.0, -turned],
                [0.0, 0.0, turned, 0.0, x - around, y],
            ]);
        } else {
            let hoop = if zone.space == Space::Axisymmetric { n / p.radius } else { 0.0 };
            out.extend([[x, 0.0, hoop, y, 0.0, 0.0], [0.0, y, 0.0, x, 0.0, 0.0]]);
        }
    }
    if zone.space.pole().is_some() {
        out.extend(plan_gene::columns(p));
    }
    for (column, change) in out.iter_mut().zip(&p.dilatation) {
        column[..3].iter_mut().for_each(|normal| *normal += change);
    }
    out
}

/// The integration points of an element where its strains are taken.
///
/// For a zone of mean dilatation (Hughes, 1980) the part `1/3 m m^T B` of
/// [`strain_columns`] becomes its mean over the volume of the element. The mean is
/// taken with the points and the weights of the stiffness, circumference included.
pub fn strain_points(
    nodes: &NodeStore,
    zone: &ModelZone,
    rule: &[RulePoint],
    elem: &[NodeId],
) -> Result<Vec<GaussPoint>> {
    let mut points = gauss_points(zone.support.kind, rule, nodes, elem, zone.space)?;
    if !zone.averages_dilatation() {
        return Ok(points);
    }
    let volume: f64 = points.iter().map(|p| p.weight).sum();
    if !(volume > 0.0 && volume.is_finite()) {
        return Err(model_error(format!(
            "BBAR : element {} de volume {volume:E} nul ou non fini",
            zone.support.kind.name()
        )));
    }
    let traces: Vec<Vec<f64>> =
        points.iter().map(|p| strain_columns(zone, p).iter().map(|c| c[0] + c[1] + c[2]).collect()).collect();
    let shares: Vec<f64> = points.iter().map(|p| p.weight / volume / 3.0).collect();
    for (p, own) in points.iter_mut().zip(&traces) {
        // From the differences, so that a uniform dilatation changes nothing.
        let mean = |i: usize| shares.iter().zip(&traces).map(|(w, t)| w * (t[i] - own[i])).sum();
        p.dilatation = (0..own.len()).map(mean).collect();
    }
    Ok(points)
}

/// Cross-section or thickness that completes the dimension of the element.
pub fn thickness<'a>(
    zone: &ModelZone,
    props: &Properties<'a>,
    rule: &[RulePoint],
) -> Result<impl Fn(usize, usize) -> f64 + use<'a>> {
    let found = match zone.physics {
        Physics::Bar => Some(props.require("SECT", rule)?),
        Physics::Elastic | Physics::Porous if is_unit_slice(zone.space) => None,
        Physics::Liquid if zone.space == Space::PlaneStrain && zone.support.kind.dim() == 2 => None,
        _ => props.first(section_names(zone), rule)?,
    };
    Ok(move |e, g| found.as_ref().map_or(1.0, |p| p.at(e, g)))
}

pub fn dot(a: &Tensor, b: &Tensor) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn elastic(nodes: &NodeStore, zone: &ModelZone, props: &Properties, modulus: &str) -> Result<Vec<f64>> {
    let law = Elasticity::new(zone, props, modulus, &stiffness_rule(zone))?;
    material_stiffness(nodes, zone, props, |e, g| Ok(law.at(e, g)?.stiffness))
}

/// Stiffness of bars and solids for a symmetric law given at each point.
pub fn material_stiffness(
    nodes: &NodeStore,
    zone: &ModelZone,
    props: &Properties,
    law: impl Fn(usize, usize) -> Result<Matrix6>,
) -> Result<Vec<f64>> {
    let rule = stiffness_rule(zone);
    let depth = thickness(zone, props, &rule)?;
    let size = zone_dofs(zone).len();
    let mut out = vec![0.0; zone.support.len() * size * size];
    for (e, (elem, k)) in zone.support.elements().zip(out.chunks_exact_mut(size * size)).enumerate() {
        for (g, p) in strain_points(nodes, zone, &rule, elem)?.iter().enumerate() {
            add_upper(k, &strain_columns(zone, p), &law(e, g)?, p.weight * depth(e, g));
        }
        mirror(k, size);
    }
    Ok(out)
}

/// Adds `weight b^T d b` to the upper half of a matrix.
pub fn add_upper(k: &mut [f64], b: &[Tensor], d: &Matrix6, weight: f64) {
    for (i, bi) in b.iter().enumerate() {
        let stress = apply(d, bi);
        for (j, bj) in b.iter().enumerate().skip(i) {
            k[i * b.len() + j] += weight * dot(&stress, bj);
        }
    }
}

/// Copies the upper half of a matrix to the lower one.
pub fn mirror(k: &mut [f64], size: usize) {
    for i in 0..size {
        for j in 0..i {
            k[i * size + j] = k[j * size + i];
        }
    }
}

fn conduction(nodes: &NodeStore, zone: &ModelZone, props: &Properties) -> Result<Vec<f64>> {
    let kind = zone.support.kind;
    let rule = stiffness_rule(zone);
    let k = Conduction::new(zone, props, &rule)?;
    let depth = thickness(zone, props, &rule)?;
    let size = kind.nodes();
    let mut out = Vec::with_capacity(zone.support.len() * size * size);
    for (e, elem) in zone.support.elements().enumerate() {
        let mut matrix = vec![0.0; size * size];
        for (g, GaussPoint { grad, weight, .. }) in
            gauss_points(kind, &rule, nodes, elem, zone.space)?.iter().enumerate()
        {
            let (c, k) = (weight * depth(e, g), k.at(e, g)?);
            for (i, gi) in grad.iter().enumerate() {
                let flux = k.map(|row| gibiane_core::mesh::dot(row, *gi));
                for (j, gj) in grad.iter().enumerate() {
                    matrix[i * size + j] += c * gibiane_core::mesh::dot(flux, *gj);
                }
            }
        }
        mirror(&mut matrix, size);
        out.extend(matrix);
    }
    Ok(out)
}

/// Points that integrate the heat stored in a zone, element by element: their
/// shape functions and `C dV`, for a density still to come.
pub(crate) fn storage_points(
    nodes: &NodeStore,
    zone: &ModelZone,
    material: &ElemField,
) -> Result<Vec<(Vec<f64>, f64)>> {
    let kind = zone.support.kind;
    let rule = mass_quadrature(kind);
    let props = Properties::new(material, zone);
    let (heat, depth) = (props.require("C", &rule)?, thickness(zone, &props, &rule)?);
    let mut out = Vec::with_capacity(zone.support.len() * rule.len());
    for (e, elem) in zone.support.elements().enumerate() {
        let points = gauss_points(kind, &rule, nodes, elem, zone.space)?;
        out.extend(points.into_iter().enumerate().map(|(g, p)| {
            let weight = heat.at(e, g) * p.weight * depth(e, g);
            (p.n, weight)
        }));
    }
    Ok(out)
}

/// Integral of `density N_i N_j` for each of `axes` unknowns per node, the
/// density being the product of the named parameters.
fn consistent(
    nodes: &NodeStore,
    zone: &ModelZone,
    props: &Properties,
    density: &[&str],
    axes: usize,
) -> Result<Vec<f64>> {
    let kind = zone.support.kind;
    let rule = mass_quadrature(kind);
    let diffuses = zone.physics.species().is_some();
    let factors: Vec<Property> = density.iter().map(|n| props.require(n, &rule)).collect::<Result<_>>()?;
    let depth = thickness(zone, props, &rule)?;
    let size = axes * kind.nodes();
    let mut out = vec![0.0; zone.support.len() * size * size];
    for (e, (elem, m)) in zone.support.elements().zip(out.chunks_exact_mut(size * size)).enumerate() {
        for (g, p) in gauss_points(kind, &rule, nodes, elem, zone.space)?.iter().enumerate() {
            let c = factors.iter().map(|f| f.at(e, g)).product::<f64>() * p.weight * depth(e, g);
            if diffuses {
                check_diffusion("CDIF", factors[0].at(e, g))?;
            }
            for (i, ni) in p.n.iter().enumerate() {
                for (j, nj) in p.n.iter().enumerate() {
                    for a in 0..axes {
                        m[(i * axes + a) * size + j * axes + a] += c * ni * nj;
                    }
                }
            }
        }
        mirror(m, size);
    }
    Ok(out)
}
