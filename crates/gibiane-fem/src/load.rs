//! Equivalent nodal loads.

use crate::element::{block, convective, thickness};
use crate::material::Properties;
use crate::post::extrapolation;
use crate::shape::{gauss_points, mass_quadrature, quadrature, shape, stiffness_rule};
use crate::{model_error, shell};
use gibiane_core::matrix::dual_of;
use gibiane_core::mesh::{add, cross, dot, norm, scale, sub};
use gibiane_core::{
    ElemField, ElemKind, Error, Mesh, Model, Nature, NodeField, NodeId, NodeStore, Physics, Result, Space,
    Stiffness, StiffnessKind,
};
use std::collections::{HashMap, HashSet};

/// `FORC`: a resultant shared equally between the nodes.
pub fn nodal_forces(support: &[NodeId], comps: &[(&'static str, f64)]) -> Result<NodeField> {
    if support.is_empty() {
        return Err(Error::operand("support de la force vide"));
    }
    let share = 1.0 / support.len() as f64;
    let mut out = NodeField::new(Nature::Discrete);
    for &(name, value) in comps {
        for &n in support {
            out.accumulate(name, n, value * share);
        }
    }
    Ok(out)
}

/// `FLUX`: density entering the domain through part of its boundary. The
/// boundary of a surface is as thick as the element behind it.
pub fn flux(
    nodes: &NodeStore,
    model: &Model,
    characteristics: Option<&ElemField>,
    density: f64,
    boundary: &Mesh,
) -> Result<NodeField> {
    let (model, dual) = &scalar_domain(model)?;
    let domain: HashSet<NodeId> = model.zones.iter().flat_map(|z| z.support.conn.iter().copied()).collect();
    let (dim, space) = (model.zones[0].support.kind.dim(), model.zones[0].space);
    let depths = match characteristics {
        Some(field) if dim == 2 && space != Space::Axisymmetric => Some(EdgeThickness::new(model, field)?),
        _ => None,
    };
    let mut out = NodeField::new(Nature::Discrete);
    for zone in &boundary.zones {
        if zone.kind.dim() + 1 != dim || zone.kind.dim() == 0 {
            return Err(Error::operand(format!(
                "FLUX : des elements {} ne bordent pas ce modele ; pour un flux ponctuel, donner la puissance avec FORC '{dual}' ou MANU 'CHPO'",
                zone.kind.name()
            )));
        }
        if zone.conn.iter().any(|n| !domain.contains(n)) {
            return Err(Error::operand("FLUX : le bord n'appartient pas au modele"));
        }
        for elem in zone.elements() {
            let density = density * depths.as_ref().map_or(Ok(1.0), |d| d.at(elem))?;
            for p in gauss_points(zone.kind, &quadrature(zone.kind), nodes, elem, space)? {
                for (&n, shape) in elem.iter().zip(&p.n) {
                    out.accumulate(dual, n, density * shape * p.weight);
                }
            }
        }
    }
    Ok(out)
}

/// Finds the element of a model behind an element of its boundary.
pub(crate) struct Behind<'a> {
    model: &'a Model,
    /// (zone, element) pairs around each node.
    around: HashMap<NodeId, Vec<(usize, usize)>>,
}

impl<'a> Behind<'a> {
    pub(crate) fn new(model: &'a Model) -> Self {
        let mut around: HashMap<NodeId, Vec<(usize, usize)>> = HashMap::new();
        for (z, zone) in model.zones.iter().enumerate() {
            for (e, elem) in zone.support.elements().enumerate() {
                elem.iter().for_each(|&n| around.entry(n).or_default().push((z, e)));
            }
        }
        Self { model, around }
    }

    pub(crate) fn nodes(&self, (z, e): (usize, usize)) -> &'a [NodeId] {
        let support = &self.model.zones[z].support;
        let size = support.kind.nodes();
        &support.conn[e * size..(e + 1) * size]
    }

    /// Elements that hold every node of `face`.
    pub(crate) fn find(&self, face: &[NodeId]) -> impl Iterator<Item = (usize, usize)> {
        let found = self.around.get(&face[0]).into_iter().flatten().copied();
        found.filter(|&at| face.iter().all(|n| self.nodes(at).contains(n)))
    }
}

/// Thickness of the surface element behind each edge.
struct EdgeThickness<'a> {
    behind: Behind<'a>,
    values: Vec<Vec<f64>>,
}

impl<'a> EdgeThickness<'a> {
    fn new(model: &'a Model, characteristics: &ElemField) -> Result<Self> {
        let mut values = Vec::with_capacity(model.zones.len());
        for zone in &model.zones {
            let rule = stiffness_rule(zone);
            let depth = thickness(zone, &Properties::new(characteristics, zone), &rule)?;
            let mut per_elem = Vec::with_capacity(zone.support.len());
            for e in 0..zone.support.len() {
                let value = depth(e, 0);
                if (1..rule.len()).any(|g| depth(e, g) != value) {
                    return Err(Error::unsupported("epaisseur variable dans l'element derriere un bord"));
                }
                per_elem.push(value);
            }
            values.push(per_elem);
        }
        Ok(Self { behind: Behind::new(model), values })
    }

    fn at(&self, edge: &[NodeId]) -> Result<f64> {
        self.behind
            .find(edge)
            .find(|&(z, _)| self.behind.model.zones[z].support.kind.dim() == 2)
            .map(|(z, e)| self.values[z][e])
            .ok_or_else(|| Error::operand("le bord ne suit pas les aretes du modele"))
    }
}

/// Pressure given as a number, at the nodes by a field of one component, or inside the
/// elements.
pub enum Pressure<'a> {
    Uniform(f64),
    Field(&'a NodeField),
    Elements(&'a ElementPressure),
}

/// A MCHAML of pressure, at the nodes of each of its elements. They are the loaded
/// elements themselves, or the solids behind them.
pub struct ElementPressure {
    elements: Vec<(Vec<NodeId>, Vec<f64>)>,
    around: HashMap<NodeId, Vec<usize>>,
}

impl ElementPressure {
    pub fn new(field: &ElemField) -> Result<Self> {
        let names = field.component_names();
        let [name] = names.as_slice() else {
            return Err(Error::operand(format!(
                "PRES : le MCHAML de pression doit avoir une composante, pas {}",
                names.len()
            )));
        };
        let mut out = Self { elements: Vec::new(), around: HashMap::new() };
        for zone in &field.zones {
            let Some(values) = zone.comp(name) else { continue };
            if !values.iter().all(|v| v.is_finite()) {
                return Err(not_finite());
            }
            let to_nodes = extrapolation(zone.support.kind, zone.points, zone.per_elem)?;
            for (elem, known) in zone.support.elements().zip(values.chunks_exact(zone.per_elem)) {
                let at = to_nodes.iter().map(|row| row.iter().zip(known).map(|(a, b)| a * b).sum()).collect();
                let rank = out.elements.len();
                elem.iter().for_each(|&n| out.around.entry(n).or_default().push(rank));
                out.elements.push((elem.to_vec(), at));
            }
        }
        Ok(out)
    }

    /// The pressure at the nodes of `elem`, given on it or on the elements that hold it.
    /// Two of these must agree.
    fn find(&self, elem: &[NodeId]) -> Result<Option<Vec<f64>>> {
        let near = self.around.get(&elem[0]).into_iter().flatten().map(|&i| &self.elements[i]);
        let holders: Vec<_> = near.filter(|(nodes, _)| elem.iter().all(|n| nodes.contains(n))).collect();
        // The element itself comes before a solid behind it.
        let least = holders.iter().map(|h| h.0.len()).min().unwrap_or(0);
        let mut found = holders.iter().filter(|h| h.0.len() == least).map(|(nodes, at)| {
            let value = |n: &NodeId| nodes.iter().position(|m| m == n).map_or(0.0, |i| at[i]);
            elem.iter().map(value).collect::<Vec<f64>>()
        });
        let Some(first) = found.next() else { return Ok(None) };
        let size = |v: &[f64]| v.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        for other in found {
            let bound = 1e-10 * size(&first).max(size(&other));
            if first.iter().zip(&other).any(|(a, b)| (a - b).abs() > bound) {
                return Err(Error::value("PRES : deux pressions differentes sur le meme element"));
            }
        }
        Ok(Some(first))
    }

    pub fn covers(&self, elem: &[NodeId]) -> Result<bool> {
        Ok(self.find(elem)?.is_some())
    }
}

fn not_finite() -> Error {
    Error::value("PRES : pression non finie")
}

impl Pressure<'_> {
    fn at_nodes(&self, elem: &[NodeId]) -> Result<Vec<f64>> {
        let values = match self {
            Self::Uniform(p) => Ok(vec![*p; elem.len()]),
            Self::Elements(field) => field.find(elem)?.ok_or_else(|| {
                Error::operand("PRES : le MCHAML de pression n'est pas defini sur un element charge")
            }),
            Self::Field(NodeField { comps, .. }) => match comps.as_slice() {
                [(_, values)] => elem
                    .iter()
                    .map(|n| values.get(n).copied())
                    .collect::<Option<_>>()
                    .ok_or_else(|| Error::operand("PRES : pression absente de noeuds charges")),
                _ => Err(Error::operand("PRES : le CHPOINT de pression doit avoir une composante")),
            },
        }?;
        if values.iter().all(|v| v.is_finite()) { Ok(values) } else { Err(not_finite()) }
    }
}

/// Element of the loaded boundary of a solid.
pub(crate) struct Face {
    pub kind: ElemKind,
    pub nodes: Vec<NodeId>,
    /// Integration points, and what multiplies the area vector there: the pressure
    /// with its sign, the weight and the thickness.
    pub points: Vec<([f64; 3], f64)>,
}

/// `PRES MASS`: consistent forces of a pressure on part of the boundary of a
/// solid. A positive pressure pushes into the domain, whatever the orientation
/// of the boundary elements.
pub fn pressure(
    nodes: &NodeStore,
    model: &Model,
    characteristics: &ElemField,
    pressure: &Pressure,
    boundary: &Mesh,
) -> Result<NodeField> {
    let (space, faces) = faces(nodes, model, characteristics, pressure, boundary)?;
    let mut out = NodeField::new(Nature::Discrete);
    for face in &faces {
        for &(xi, c) in &face.points {
            let (n, area, x) = oriented_area(nodes, face.kind, &face.nodes, xi)?;
            push(&mut out, space, &face.nodes, &n, scale(area, c * space.turn(x[0])))?;
        }
    }
    Ok(out)
}

/// The elements of `boundary`, oriented by the solid behind them.
pub(crate) fn faces(
    nodes: &NodeStore,
    model: &Model,
    characteristics: &ElemField,
    pressure: &Pressure,
    boundary: &Mesh,
) -> Result<(Space, Vec<Face>)> {
    let zones: Vec<_> = model
        .zones
        .iter()
        .filter(|z| matches!(z.physics, Physics::Elastic | Physics::Porous))
        .cloned()
        .collect();
    let Some(space) = zones.first().map(|z| z.space) else {
        return Err(model_error("PRES MASS attend un modele MECANIQUE massif"));
    };
    let solid = Model { zones };
    let depths = EdgeThickness::new(&solid, characteristics)?;
    let mut out = Vec::new();
    for zone in &boundary.zones {
        if zone.kind.dim() + 1 != space.dim() {
            return Err(Error::operand(format!(
                "PRES : des elements {} ne bordent pas ce modele",
                zone.kind.name()
            )));
        }
        let rule = mass_quadrature(zone.kind);
        for elem in zone.elements() {
            let mut behind = depths.behind.find(elem);
            let (Some(owner), None) = (behind.next(), behind.next()) else {
                return Err(Error::operand("PRES : la surface chargee n'est pas un bord du modele"));
            };
            let inside = depths.behind.nodes(owner);
            let centre =
                scale(inside.iter().fold([0.0; 3], |c, &n| add(c, nodes.xyz(n))), 1.0 / inside.len() as f64);
            let depth = if space == Space::PlaneStress { depths.at(elem)? } else { 1.0 };
            let at_nodes = pressure.at_nodes(elem)?;
            let mut points = Vec::with_capacity(rule.len());
            for &(xi, w) in &rule {
                let (n, area, x) = oriented_area(nodes, zone.kind, elem, xi)?;
                let outward = if dot(area, sub(x, centre)) >= 0.0 { 1.0 } else { -1.0 };
                let p: f64 = n.iter().zip(&at_nodes).map(|(n, p)| n * p).sum();
                points.push((xi, -outward * p * w * depth));
            }
            out.push(Face { kind: zone.kind, nodes: elem.to_vec(), points });
        }
    }
    Ok((space, out))
}

/// Which side of a shell a positive pressure pushes to.
#[derive(Clone, Copy, Debug)]
pub enum Direction {
    /// That of the normal given by the numbering of the elements.
    Normal,
    /// The side a vector points to.
    Along([f64; 3]),
    /// The side of a point.
    Toward([f64; 3]),
}

impl Direction {
    /// 1 along `normal`, the unit normal of an element of centre `centre`, else -1.
    fn sign(self, normal: [f64; 3], centre: [f64; 3]) -> Result<f64> {
        let wanted = match self {
            Self::Normal => return Ok(1.0),
            Self::Along(vector) => vector,
            Self::Toward(target) => sub(target, centre),
        };
        let length = norm(wanted);
        if !(length > 0.0 && length.is_finite()) {
            return Err(Error::value("PRES : direction de la pression nulle ou non finie"));
        }
        let rise = dot(wanted, normal) / length;
        // Closer to the element, its side is not clear.
        if rise.abs() <= 1f64.to_radians().sin() {
            return Err(Error::value(
                "PRES : la direction de la pression fait moins de 1 degre avec un element de coque",
            ));
        }
        Ok(rise.signum())
    }
}

/// `PRES COQU`: the pressure pushes shells along their normal, to the side that
/// `direction` tells.
pub fn shell_pressure(
    nodes: &NodeStore,
    model: &Model,
    pressure: &Pressure,
    direction: Direction,
) -> Result<NodeField> {
    let mut out = NodeField::new(Nature::Discrete);
    for zone in model.zones.iter().filter(|z| z.physics.is_shell()) {
        for elem in zone.support.elements() {
            let at_nodes = pressure.at_nodes(elem)?;
            let centre =
                scale(elem.iter().fold([0.0; 3], |c, &n| add(c, nodes.xyz(n))), 1.0 / elem.len() as f64);
            for point in shell::points(nodes, zone, elem)? {
                // One normal for the whole element.
                let sign = direction.sign(point.normal, centre)?;
                let p: f64 = point.n.iter().zip(&at_nodes).map(|(n, p)| n * p).sum();
                let force = scale(point.normal, sign * p * point.weight);
                if point.deflection.is_empty() {
                    push(&mut out, zone.space, elem, &point.n, force)?;
                    continue;
                }
                // `COQ2`: the work of the pressure in the cubic deflection,
                // end moments included.
                let shares: Vec<f64> = point.deflection.iter().map(|h| h[0]).collect();
                push(&mut out, zone.space, elem, &shares, force)?;
                for name in zone.space.rotations() {
                    let dual =
                        dual_of(name).ok_or_else(|| Error::value(format!("inconnue {name} sans duale")))?;
                    for (&node, h) in elem.iter().zip(&point.deflection) {
                        out.accumulate(dual, node, h[1] * sign * p * point.weight);
                    }
                }
            }
        }
    }
    if out.comps.is_empty() {
        return Err(model_error("PRES COQU attend un modele de coque"));
    }
    Ok(out)
}

/// Shares a force between the nodes of an element.
fn push(out: &mut NodeField, space: Space, elem: &[NodeId], n: &[f64], force: [f64; 3]) -> Result<()> {
    for (name, f) in space.translations().iter().zip(force) {
        let dual = dual_of(name).ok_or_else(|| Error::value(format!("inconnue {name} sans duale")))?;
        elem.iter().zip(n).for_each(|(&node, n)| out.accumulate(dual, node, n * f));
    }
    Ok(())
}

/// Shape functions, normal scaled by the length or area measure, and position
/// at a point of a boundary element.
pub(crate) fn oriented_area(
    nodes: &NodeStore,
    kind: ElemKind,
    elem: &[NodeId],
    xi: [f64; 3],
) -> Result<(Vec<f64>, [f64; 3], [f64; 3])> {
    let (n, dn) = shape(kind, xi)?;
    let mut position = [0.0; 3];
    let mut tangents = [[0.0; 3]; 2];
    for ((&node, n), d) in elem.iter().zip(&n).zip(&dn) {
        let x = nodes.xyz(node);
        position = add(position, scale(x, *n));
        tangents = [add(tangents[0], scale(x, d[0])), add(tangents[1], scale(x, d[1]))];
    }
    let second = if kind.dim() == 1 { [0.0, 0.0, 1.0] } else { tangents[1] };
    let area = cross(tangents[0], second);
    if dot(area, area) == 0.0 {
        return Err(model_error(format!("element {} de mesure nulle", kind.name())));
    }
    Ok((n, area, position))
}

/// `SOUR`: volumetric power over the elements of the model inside `region`.
pub fn source(
    nodes: &NodeStore,
    model: &Model,
    characteristics: Option<&ElemField>,
    density: f64,
    region: &Mesh,
) -> Result<NodeField> {
    let (model, dual) = &scalar_domain(model)?;
    let inside: HashSet<NodeId> = region.nodes().into_iter().collect();
    let empty = ElemField::default();
    let mut out = NodeField::new(Nature::Discrete);
    for zone in &model.zones {
        let props = Properties::new(characteristics.unwrap_or(&empty), zone);
        let kind = zone.support.kind;
        let rule = mass_quadrature(kind);
        let depth = thickness(zone, &props, &rule)?;
        for (e, elem) in zone.support.elements().enumerate() {
            if !elem.iter().all(|n| inside.contains(n)) {
                continue;
            }
            for (g, p) in gauss_points(kind, &rule, nodes, elem, zone.space)?.iter().enumerate() {
                let q = density * p.weight * depth(e, g);
                for (&n, shape) in elem.iter().zip(&p.n) {
                    out.accumulate(dual, n, q * shape);
                }
            }
        }
    }
    if out.comps.is_empty() {
        return Err(Error::operand("SOUR : aucun element du modele dans ce maillage"));
    }
    Ok(out)
}

/// Outside temperature of an exchange boundary.
pub enum Outside<'a> {
    /// `TE` of the material.
    Material,
    Uniform(f64),
    Field(&'a NodeField),
}

impl Outside<'_> {
    /// Temperature at the nodes of an element, or none if the material has it.
    fn at_nodes(&self, elem: &[NodeId]) -> Result<Vec<f64>> {
        match self {
            Self::Material => Ok(Vec::new()),
            Self::Uniform(t) => Ok(vec![*t; elem.len()]),
            Self::Field(f) => temperatures(f, elem),
        }
    }
}

fn temperatures(field: &NodeField, elem: &[NodeId]) -> Result<Vec<f64>> {
    let values = field.comp("T");
    elem.iter()
        .map(|n| values.and_then(|c| c.get(n)).copied())
        .collect::<Option<_>>()
        .ok_or_else(|| Error::operand("le champ ne donne pas T sur tout le bord"))
}

/// `CONV`: power `H TE` that the outside brings through the exchange
/// boundaries of a model.
pub fn convection_load(
    nodes: &NodeStore,
    model: &Model,
    material: &ElemField,
    outside: &Outside,
) -> Result<NodeField> {
    let mut out = NodeField::new(Nature::Discrete);
    for zone in &convective(model)?.zones {
        let props = Properties::new(material, zone);
        let kind = zone.support.kind;
        let rule = mass_quadrature(kind);
        let exchange = props.require("H", &rule)?;
        let depth = thickness(zone, &props, &rule)?;
        let given = match outside {
            Outside::Material => Some(props.require("TE", &rule)?),
            _ => None,
        };
        for (e, elem) in zone.support.elements().enumerate() {
            let at_nodes = outside.at_nodes(elem)?;
            for (g, p) in gauss_points(kind, &rule, nodes, elem, zone.space)?.iter().enumerate() {
                let te = match &given {
                    Some(te) => te.at(e, g),
                    None => p.n.iter().zip(&at_nodes).map(|(n, t)| n * t).sum(),
                };
                let q = exchange.at(e, g) * te * p.weight * depth(e, g);
                for (&n, shape) in elem.iter().zip(&p.n) {
                    out.accumulate("Q", n, q * shape);
                }
            }
        }
    }
    Ok(out)
}

/// The conducting zones of a thermal model, or those where one species diffuses,
/// and the name of what enters them.
fn scalar_domain(model: &Model) -> Result<(Model, &'static str)> {
    let zones: Vec<_> = model.zones.iter().filter(|z| !z.physics.is_exchange()).cloned().collect();
    let physics = zones.first().map(|z| z.physics);
    let dual = match physics {
        Some(Physics::Conduction) => "Q",
        Some(Physics::Diffusion(species)) => species.dual,
        _ => return Err(model_error("un modele THERMIQUE ou DIFFUSION est attendu")),
    };
    // Exchange boundaries belong to a thermal domain only.
    let exchanges = model.zones.len() > zones.len();
    if zones.iter().any(|z| Some(z.physics) != physics) || (exchanges && dual != "Q") {
        return Err(model_error("le modele doit porter la THERMIQUE seule ou une seule espece qui diffuse"));
    }
    Ok((Model { zones }, dual))
}

/// Stefan-Boltzmann constant, W/(m2 K4).
pub const STEFAN: f64 = 5.670_374_419e-8;

/// What a radiating boundary does around the temperature `T`.
pub struct Radiation {
    /// Power `EMIS sigma (TE^4 - T^4)` entering the domain.
    pub power: NodeField,
    /// Its derivative with the sign changed, `4 EMIS sigma T^3`.
    pub tangent: Stiffness,
    /// Exchange matrix `h` such that the power is `h (TE - T)` at this `T`.
    pub secant: Stiffness,
    /// `h TE`
    pub secant_load: NodeField,
}

/// Exchange of the `RAYONNEMENT` zones of a model at a given temperature.
/// `zero` is the absolute temperature of the zero of the scale in use.
pub fn radiation(
    nodes: &NodeStore,
    model: &Model,
    material: &ElemField,
    temperature: &NodeField,
    outside: &Outside,
    zero: f64,
) -> Result<Radiation> {
    let mut out = Radiation {
        power: NodeField::new(Nature::Discrete),
        tangent: Stiffness { blocks: Vec::new(), kind: StiffnessKind::Conductivity },
        secant: Stiffness { blocks: Vec::new(), kind: StiffnessKind::Conductivity },
        secant_load: NodeField::new(Nature::Discrete),
    };
    for zone in model.zones.iter().filter(|z| z.physics == Physics::Radiation) {
        let props = Properties::new(material, zone);
        let kind = zone.support.kind;
        let rule = mass_quadrature(kind);
        let emissivity = props.require("EMIS", &rule)?;
        let depth = thickness(zone, &props, &rule)?;
        let given = match outside {
            Outside::Material => Some(props.require("TE", &rule)?),
            _ => None,
        };
        let size = kind.nodes();
        let mut tangent = vec![0.0; zone.support.len() * size * size];
        let mut secant = tangent.clone();
        for (e, elem) in zone.support.elements().enumerate() {
            let (inside, around) = (temperatures(temperature, elem)?, outside.at_nodes(elem)?);
            for (g, p) in gauss_points(kind, &rule, nodes, elem, zone.space)?.iter().enumerate() {
                let mean = |at: &[f64]| p.n.iter().zip(at).map(|(n, t)| n * t).sum::<f64>();
                let t = mean(&inside) + zero;
                let te = given.as_ref().map_or_else(|| mean(&around), |te| te.at(e, g)) + zero;
                if t < 0.0 || te < 0.0 {
                    return Err(Error::value("RAYONNEMENT : temperature absolue negative (CELSIUS ?)"));
                }
                let c = emissivity.at(e, g) * STEFAN * p.weight * depth(e, g);
                let h = c * (t * t + te * te) * (t + te);
                for (i, (&node, ni)) in elem.iter().zip(&p.n).enumerate() {
                    out.power.accumulate("Q", node, h * (te - t) * ni);
                    out.secant_load.accumulate("Q", node, h * (te - zero) * ni);
                    for (j, nj) in p.n.iter().enumerate() {
                        let at = (e * size + i) * size + j;
                        tangent[at] += 4.0 * c * t * t * t * ni * nj;
                        secant[at] += h * ni * nj;
                    }
                }
            }
        }
        out.tangent.blocks.push(block(zone, tangent));
        out.secant.blocks.push(block(zone, secant));
    }
    if out.tangent.blocks.is_empty() {
        return Err(model_error("RAYO attend un modele THERMIQUE RAYONNEMENT"));
    }
    Ok(out)
}
