//! `SYMT`: symmetry conditions on a line (2D) or a plane (3D).

use super::mesh::distance_or_density;
use crate::args::{Args, as_geometry, number};
use crate::eval::Interp;
use gibiane_core::mesh::{cross, unit};
use gibiane_core::{Error, ErrorKind, Exact, NodeId, Result, Stiffness, Value, exact};
use std::rc::Rc;

type Vector = [f64; 3];

/// A vector across the line `a b` in the plane, or across the plane `a b c`, exactly.
fn normal(points: &[Vector]) -> Result<[Exact; 3]> {
    let size = points.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
    let refused = |what: &str| Error::new(ErrorKind::Mesh, format!("SYMT : {what}"));
    if !size.is_finite() {
        return Err(refused("coordonnee infinie ou indefinie"));
    }
    match *points {
        [a, b, c] => exact::normal([a, b, c], [size; 3])
            .ok_or_else(|| refused("les trois points du plan sont confondus ou alignes")),
        [a, b] if !exact::coincide(a, b, size) => {
            let [x, y, _] = exact::between(a, b);
            Ok([-y, x, Exact::default()])
        }
        _ => Err(refused("les deux points de la droite sont confondus")),
    }
}

/// Two unit vectors across `n`, along the axes when `n` is one.
fn tangents(n: Vector) -> Result<[Vector; 2]> {
    let smallest = (0..3).min_by(|&i, &j| n[i].abs().total_cmp(&n[j].abs())).unwrap_or(0);
    let mut axis = [0.0; 3];
    axis[smallest] = 1.0;
    let first = unit(cross(n, axis))?;
    Ok([first, unit(cross(n, first))?])
}

/// One condition `sum(direction . unknowns) = 0` at each node.
fn condition(it: &mut Interp, along: Vector, names: &[&'static str], nodes: &[NodeId]) -> Result<Stiffness> {
    let terms: Vec<_> = names
        .iter()
        .zip(along)
        .filter(|t| t.1 != 0.0)
        .map(|(&name, coef)| (coef, name, nodes.to_vec()))
        .collect();
    gibiane_fem::linear_relation(&mut it.nodes, &terms)
}

/// `SYMT ('DEPL') ('ROTA') P1 P2 (P3 in 3D) GEO1 (FLOT1)`.
pub fn symmetry_conditions(it: &mut Interp, args: &mut Args) -> Result<Vec<Value>> {
    let (mut moves, mut turns) = (false, false);
    while let Some(word) = args.keyword(&["DEPL", "ROTA"]) {
        moves |= word == "DEPL";
        turns |= word == "ROTA";
    }
    if !(moves || turns) {
        return Err(Error::operand("SYMT : donner 'DEPL', 'ROTA' ou les deux"));
    }
    let (dim, space) = (it.options.dim, it.options.space);
    if dim < 2 {
        return Err(Error::operand(format!("SYMT : pas en dimension {dim} (utiliser BLOQUE)")));
    }
    let mut points = Vec::with_capacity(dim);
    while points.len() < dim {
        let at = args.items.iter().position(|i| matches!(i.value, Value::Point(_) | Value::Mesh(_)));
        match at.map(|at| args.remove(at).value) {
            Some(Value::Point(p)) => {
                let mut xyz = it.nodes.xyz(p);
                xyz[dim..].fill(0.0);
                points.push(xyz);
            }
            _ => return Err(Error::operand(format!("SYMT : {dim} points avant le MAILLAGE"))),
        }
    }
    let at = args.items.iter().position(|i| matches!(i.value, Value::Point(_) | Value::Mesh(_)));
    let geometry = at.and_then(|at| as_geometry(&args.remove(at).value));
    let geometry = geometry.ok_or_else(|| args.missing("MAILLAGE ou POINT"))?;
    let given = args.number().map(|v| v.value());
    if let Some(extra) = args.items.iter().find(|i| number(i).is_some() || i.as_word().is_some()) {
        return Err(Error::operand(format!("SYMT : operande en trop : {}", extra.describe())));
    }
    let tolerance = distance_or_density(it, given)?;
    if !tolerance.is_finite() {
        return Err(Error::value("SYMT : critere de distance non fini"));
    }
    let across = normal(&points)?;
    // Exactly: the distance times the length of `across`, against the tolerance times it.
    let square = |x: &Exact| x * x;
    let limit = &square(&tolerance.into()) * &exact::dot(&across, &across);
    let n = exact::unit(&across);
    let held: Vec<NodeId> = geometry
        .nodes()
        .into_iter()
        .filter(|&p| {
            let mut xyz = it.nodes.xyz(p);
            xyz[dim..].fill(0.0);
            let finite = xyz.iter().all(|x| x.is_finite());
            finite && square(&exact::dot(&exact::between(points[0], xyz), &across)) <= limit
        })
        .collect();
    if held.is_empty() {
        let support = if dim == 2 { "la droite" } else { "le plan" };
        return Err(Error::value(format!("SYMT : aucun noeud sur {support} a {tolerance:e} pres")));
    }
    let mut conditions = Vec::new();
    if moves {
        conditions.push(condition(it, n, space.translations(), &held)?);
    }
    if turns {
        match space.rotations() {
            [] => return Err(Error::unsupported(format!("SYMT ROTA en mode {}", space.name()))),
            // In the plane, the rotation out of it.
            [name] => conditions.push(condition(it, [1.0, 0.0, 0.0], &[name], &held)?),
            names => {
                for t in tangents(n)? {
                    conditions.push(condition(it, t, names, &held)?);
                }
            }
        }
    }
    let mut out = conditions.remove(0);
    for more in conditions {
        out.blocks.extend(more.blocks);
    }
    Ok(vec![Value::Stiffness(Rc::new(out))])
}
