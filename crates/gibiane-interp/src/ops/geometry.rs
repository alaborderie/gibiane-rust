//! Operators on the coordinates that every object shares: `DEPL` and `FORME`
//! change them in place, `TASS` numbers the nodes, `MESU` measures.

use super::mesh::{displacement, reflection, rotation_axis};
use crate::args::{Args, Item, as_geometry, short};
use crate::eval::Interp;
use gibiane_core::mesh::{add, cross, dot, norm, scale, sub, unit};
use gibiane_core::{Error, ErrorKind, Mesh, Nature, NodeField, NodeId, Result, Value};
use gibiane_mesh as gm;
use std::collections::{HashMap, HashSet};
use std::rc::Rc;

type Out = Result<Vec<Value>>;
type Vector = [f64; 3];

fn mesh_error(message: impl Into<String>) -> Error {
    Error::new(ErrorKind::Mesh, message)
}

/// `MESU GEO ('LONG' | 'SURF' | 'VOLU')`, or the density map of `'DENS'`.
pub fn measure(it: &mut Interp, args: &mut Args) -> Out {
    let wanted = args.keyword(&["LONG", "SURF", "VOLU", "DENS"]);
    let mesh = args.need_mesh()?;
    let wanted = match wanted {
        None => None,
        Some("LONG") => Some(gm::Measure::Length),
        Some("SURF") => Some(gm::Measure::Area),
        Some("VOLU") => Some(gm::Measure::Volume),
        Some(_) => {
            let sizes = gm::edge_sizes(&it.nodes, &mesh)?;
            return Ok(vec![Value::NodeField(Rc::new(NodeField::scalar("SCAL", sizes, Nature::Diffuse)))]);
        }
    };
    Ok(vec![Value::real(gm::measure(&it.nodes, &mesh, wanted)?)])
}

/// `TASS (GEO1) ('NOOP')`: gives numbers from 1 to the nodes in use, those of `GEO1`
/// first and as they come in it. The result holds the nodes in their former order;
/// `TASS` of this result brings the former numbers back.
///
/// The numbers are those of `NOEU` and `LIST`. No object changes, and the numbering
/// is not optimised for a solver, which has its own.
pub fn compact(it: &mut Interp, args: &mut Args) -> Out {
    args.keyword(&["NOOP"]);
    let first = args.mesh().map(|m| m.nodes()).unwrap_or_default();
    let mut used = vec![false; it.nodes.len()];
    let nodes = &it.nodes;
    let mut see = |n: NodeId| used[nodes.canonical(n)] = true;
    first.iter().for_each(|&n| see(n));
    it.visit_nodes(&mut see);
    let former: Vec<NodeId> = nodes.in_order().into_iter().filter(|&n| used[n]).collect();
    let order: Vec<NodeId> = first.iter().chain(&former).copied().collect();
    it.nodes.renumber(&order);
    Ok(vec![Value::Mesh(Rc::new(Mesh::points(former, "DEFA")))])
}

/// Places of the nodes to move, all known before any of them changes.
type Moves = Vec<(NodeId, Vector)>;

fn apply(it: &mut Interp, moves: Moves) -> Result<()> {
    if moves.iter().flat_map(|m| m.1).any(|x| !x.is_finite()) {
        return Err(mesh_error("deplacement infini ou indefini"));
    }
    moves.into_iter().try_for_each(|(n, xyz)| it.nodes.set_xyz(n, xyz))
}

const DISPLACEMENTS: &[&str] =
    &["PLUS", "MOIN", "TOUR", "HOMO", "AFFI", "SYME", "PROJ", "COOR", "MILI", "BARS", "DEDU"];

/// `DEPL GEO1 how...`: moves the nodes of `GEO1`, hence every object that holds
/// them. The notice only has this directive; scripts also assign it, to `GEO1`.
pub fn displace(it: &mut Interp, args: &mut Args) -> Out {
    let named = |i: &Item| i.as_word().map(short).filter(|w| DISPLACEMENTS.contains(&w.as_str()));
    let at = args
        .items
        .iter()
        .position(|i| named(i).is_some())
        .ok_or_else(|| args.missing("MOT (PLUS MOIN TOUR HOMO AFFI SYME PROJ COOR MILI ou DEDU)"))?;
    let how = named(&args.items[at]).unwrap_or_default();
    // The geometry stands before the word; written after it, a mesh cannot be mistaken
    // for the points that say how to move.
    let is = |i: &Item, point: bool| match i.value {
        Value::Mesh(_) => true,
        Value::Point(_) => point,
        _ => false,
    };
    let target = (args.items[..at].iter().position(|i| is(i, true)))
        .or_else(|| args.items.iter().position(|i| is(i, false)))
        .or_else(|| args.items.iter().position(|i| is(i, true)))
        .ok_or_else(|| args.missing("MAILLAGE ou POINT"))?;
    let object = args.remove(target).value;
    args.remove(if target < at { at - 1 } else { at });
    let mesh = as_geometry(&object).ok_or_else(|| args.missing("MAILLAGE ou POINT"))?;
    let dim = it.options.dim;
    if dim < 2 && ["TOUR", "AFFI", "PROJ", "COOR"].contains(&how.as_str()) {
        return Err(Error::operand(format!("DEPL {how} : pas en dimension {dim}")));
    }
    let old: Moves = mesh.nodes().into_iter().map(|n| (n, it.nodes.xyz(n))).collect();
    if old.is_empty() {
        return Err(mesh_error("DEPL : maillage vide"));
    }
    let everywhere = |map: &dyn Fn(Vector) -> Result<Vector>| -> Result<Moves> {
        old.iter().map(|&(n, p)| Ok((n, map(p)?))).collect()
    };
    let mut turned = false;
    let moves = match how.as_str() {
        "PLUS" | "MOIN" => {
            let sign = if how == "PLUS" { 1.0 } else { -1.0 };
            match args.node_field() {
                Some(field) => {
                    let by = displacement(it, "DEPL", &field)?;
                    let held = within(field.nodes(), &old)?;
                    let moved = held.into_iter().map(|(n, p)| Ok((n, add(p, scale(by(n)?, sign)))));
                    moved.collect::<Result<_>>()?
                }
                None => {
                    let v = args.point().ok_or_else(|| args.missing("POINT (vecteur) ou CHPOINT"))?;
                    let v = scale(it.nodes.xyz(v), sign);
                    everywhere(&|p| Ok(add(p, v)))?
                }
            }
        }
        "TOUR" => match args.node_field() {
            Some(field) => {
                let [(_, angles)] = field.comps.as_slice() else {
                    return Err(Error::operand(
                        "DEPL TOUR : le CHPOINT des angles doit avoir une composante",
                    ));
                };
                let (centre, axis) = rotation_axis(it, args)?;
                within(angles.keys().copied().collect(), &old)?
                    .into_iter()
                    .map(|(n, p)| Ok((n, gm::rotation(centre, axis, angles[&n])?(p))))
                    .collect::<Result<_>>()?
            }
            None => {
                let angle = args.need_real()?;
                let (centre, axis) = rotation_axis(it, args)?;
                let map = gm::rotation(centre, axis, angle)?;
                everywhere(&|p| Ok(map(p)))?
            }
        },
        "HOMO" => {
            let ratio = need_ratio(args, &how)?;
            let centre = it.nodes.xyz(args.need_point()?);
            turned = ratio < 0.0 && dim % 2 == 1;
            everywhere(&|p| Ok(add(centre, scale(sub(p, centre), ratio))))?
        }
        "AFFI" => {
            let ratio = need_ratio(args, &how)?;
            let origin = it.nodes.xyz(args.need_point()?);
            let along = unit(sub(it.nodes.xyz(args.need_point()?), origin))?;
            turned = ratio < 0.0;
            everywhere(&|p| Ok(add(p, scale(along, (ratio - 1.0) * dot(sub(p, origin), along)))))?
        }
        "SYME" => {
            let wanted = args.items.iter().find_map(Item::as_word).map(short).unwrap_or_default();
            if (dim == 1 && wanted != "POIN") || (dim < 3 && wanted == "PLAN") {
                return Err(Error::operand(format!("DEPL SYME {wanted} : pas en dimension {dim}")));
            }
            let (map, mirrors) = reflection(it, args)?;
            turned = mirrors;
            everywhere(&|p| Ok(map(p)))?
        }
        "PROJ" => {
            let onto = projection(it, args)?;
            everywhere(&onto)?
        }
        "COOR" => {
            let map = change_of_coordinates(it, args)?;
            everywhere(&map)?
        }
        "MILI" => middles(it, &mesh)?,
        "DEDU" => {
            let map = affine(it, args)?;
            everywhere(&map)?
        }
        _ => return Err(Error::unsupported("DEPL BARS (elements de Barsoum)")),
    };
    // Nothing moves when an operand is wrong.
    if let Some(extra) = args.items.first().filter(|i| it.callable(i).is_none()) {
        return Err(Error::operand(format!("DEPL {how} : operande en trop : {}", extra.describe())));
    }
    apply(it, moves)?;
    if turned && mesh.filled().any(|z| z.kind.dim() >= 1) {
        it.warn(format!(
            "DEPL {how} : les elements gardent leurs noeuds et changent donc d'orientation (voir ORIE et INVE)"
        ));
    }
    Ok(vec![object])
}

/// The places in `old` that a field on `nodes` moves. As scripts do to shake the inside
/// of a mesh, a field may leave nodes out: they stay. One that has none is a mistake.
fn within(nodes: Vec<NodeId>, old: &Moves) -> Result<Moves> {
    let nodes: HashSet<NodeId> = nodes.into_iter().collect();
    let held: Moves = old.iter().filter(|m| nodes.contains(&m.0)).copied().collect();
    if held.is_empty() {
        return Err(Error::value("DEPL : le CHPOINT n'a aucun noeud du maillage"));
    }
    Ok(held)
}

fn need_ratio(args: &mut Args, how: &str) -> Result<f64> {
    let ratio = args.need_real()?;
    if ratio == 0.0 || !ratio.is_finite() {
        return Err(Error::value(format!("DEPL {how} : rapport nul ou infini")));
    }
    Ok(ratio)
}

/// The points that follow the word at `at`, which are all removed with it.
fn points_after(it: &Interp, args: &mut Args, at: usize) -> Vec<Vector> {
    args.remove(at);
    let mut out = Vec::new();
    while let Some(&Value::Point(p)) = args.items.get(at).map(|i| &i.value) {
        out.push(it.nodes.xyz(p));
        args.remove(at);
    }
    out
}

/// Surface of equation `f(r) = 0`, `r` from `origin`, at most of degree 2.
enum Target {
    Plane {
        normal: Vector,
    },
    /// Sphere, or circle in 2D.
    Sphere {
        radius: f64,
    },
    Cylinder {
        axis: Vector,
        radius: f64,
    },
    /// The nappe on the side of `axis`; `cosine` of the half-angle at the top.
    Cone {
        axis: Vector,
        cosine: f64,
    },
}

/// `'PROJ' ('DIRE') V | 'CONI' TOP` then the surface: where the line through each
/// node, along `V` or from `TOP`, meets it. The nearest point is taken when there
/// are several.
fn projection(it: &Interp, args: &mut Args) -> Result<impl Fn(Vector) -> Result<Vector> + use<>> {
    let dim = it.options.dim;
    let mut direction = None;
    let mut top = None;
    let mut target: Option<(String, Vec<Vector>)> = None;
    while let Some(first) = args.items.first() {
        if let (Value::Point(v), None, None) = (&first.value, direction, top) {
            direction = Some(it.nodes.xyz(*v));
            args.pop();
            continue;
        }
        let Some(word) = first.as_word().map(short) else { break };
        // `CONI` stands for the projection before one point, for the cone before three.
        let known = ["DIRE", "CONI", "PLAN", "SPHE", "CYLI", "TORI", "DROI", "CERC"];
        if !known.contains(&word.as_str()) {
            break;
        }
        let points = points_after(it, args, 0);
        match (word.as_str(), points.as_slice()) {
            ("DIRE", &[v]) if direction.is_none() && top.is_none() => direction = Some(v),
            // The surface may follow its direction without a word between them.
            ("CONI", &[apex]) if direction.is_none() && top.is_none() => top = Some(apex),
            ("DIRE", _) => return Err(Error::operand("DEPL PROJ : DIRE attend un vecteur")),
            ("TORI", _) => return Err(Error::unsupported("DEPL PROJ sur un tore")),
            _ if target.is_none() => target = Some((word, points)),
            _ => return Err(Error::operand("DEPL PROJ : une seule surface est attendue")),
        }
    }
    if direction.is_none() && top.is_none() {
        return Err(Error::operand("DEPL PROJ : il manque la direction (DIRE) ou le sommet (CONI)"));
    }
    let direction = direction.map(unit).transpose()?;
    let (word, points) =
        target.ok_or_else(|| args.missing("MOT (DROI ou CERC en 2D, PLAN SPHE CYLI ou CONI en 3D)"))?;
    let (origin, surface) = match (word.as_str(), points.as_slice(), dim) {
        ("PLAN", &[a, b, c], 3) => {
            let normal = cross(unit(sub(b, a))?, unit(sub(c, a))?);
            if norm(normal) <= 1e-9 {
                return Err(mesh_error("DEPL PROJ : les trois points du plan sont alignes"));
            }
            (a, Target::Plane { normal: unit(normal)? })
        }
        ("DROI", &[a, b], 2) => {
            let [x, y, _] = unit(sub(b, a))?;
            (a, Target::Plane { normal: [-y, x, 0.0] })
        }
        ("SPHE", &[c, p], 3) | ("CERC", &[c, p], 2) => (c, Target::Sphere { radius: norm(sub(p, c)) }),
        ("CYLI", &[a, b, p], 3) => {
            let axis = unit(sub(b, a))?;
            (a, Target::Cylinder { axis, radius: norm(cross(sub(p, a), axis)) })
        }
        ("CONI", &[a, b, p], 3) => {
            let axis = unit(sub(b, a))?;
            let cosine = dot(unit(sub(p, a))?, axis);
            if cosine.abs() <= 1e-9 || cosine.abs() >= 1.0 - 1e-12 {
                return Err(mesh_error("DEPL PROJ : cone degenere"));
            }
            (a, Target::Cone { axis: scale(axis, cosine.signum()), cosine: cosine.abs() })
        }
        _ => {
            return Err(Error::operand(format!(
                "DEPL PROJ {word} : {} point(s) en dimension {dim} ne conviennent pas",
                points.len()
            )));
        }
    };
    if let Target::Sphere { radius } | Target::Cylinder { radius, .. } = surface
        && radius <= 0.0
    {
        return Err(mesh_error("DEPL PROJ : rayon nul"));
    }
    Ok(move |p: Vector| {
        let d = match (direction, top) {
            (Some(d), _) => d,
            (None, Some(top)) => {
                unit(sub(p, top)).map_err(|_| mesh_error("DEPL PROJ : un point est au sommet CONI"))?
            }
            (None, None) => return Err(mesh_error("DEPL PROJ sans direction")),
        };
        let r = sub(p, origin);
        // a t^2 + 2 b t + c = 0 along p + t d.
        let (a, b, c) = match surface {
            Target::Plane { normal } => {
                let slope = dot(d, normal);
                if slope.abs() <= 1e-9 {
                    return Err(mesh_error("DEPL PROJ : la direction est parallele au support"));
                }
                (0.0, 0.5 * slope, dot(r, normal))
            }
            Target::Sphere { radius } => (1.0, dot(r, d), dot(r, r) - radius * radius),
            Target::Cylinder { axis, radius } => {
                let (r, d) = (cross(r, axis), cross(d, axis));
                (dot(d, d), dot(r, d), dot(r, r) - radius * radius)
            }
            Target::Cone { axis, cosine } => {
                let (ra, da, k) = (dot(r, axis), dot(d, axis), cosine * cosine);
                (da * da - k, ra * da - k * dot(r, d), ra * ra - k * dot(r, r))
            }
        };
        let size = norm(r).max(match surface {
            Target::Sphere { radius } | Target::Cylinder { radius, .. } => radius,
            _ => 0.0,
        });
        let mut roots = Vec::new();
        if a.abs() <= 1e-14 {
            if b.abs() > 1e-14 * size {
                roots.push(-0.5 * c / b);
            }
        } else {
            let gap = b * b - a * c;
            // A tangent line may miss by rounding.
            if gap >= -1e-12 * size * size {
                let q = -(b + gap.max(0.0).sqrt().copysign(b));
                roots.push(q / a);
                if q != 0.0 {
                    roots.push(c / q);
                }
            }
        }
        if let Target::Cone { axis, .. } = surface {
            roots.retain(|&t| dot(add(r, scale(d, t)), axis) >= -1e-12 * size);
        }
        // From a top, what is behind it comes last.
        if let Some(top) = top
            && roots.iter().any(|&t| t > -norm(sub(p, top)))
        {
            roots.retain(|&t| t > -norm(sub(p, top)));
        }
        let nearest = roots.into_iter().min_by(|x, y| x.abs().total_cmp(&y.abs()));
        nearest
            .map(|t| add(p, scale(d, t)))
            .ok_or_else(|| mesh_error("DEPL PROJ : une droite de projection ne rencontre pas la surface"))
    })
}

/// `'COOR' 'CYLI' P1 P2 (P3)`: the coordinates become radius, angle in degrees and
/// height; `'COOR' 'CART'` reads such coordinates back.
fn change_of_coordinates(it: &Interp, args: &mut Args) -> Result<Box<dyn Fn(Vector) -> Result<Vector>>> {
    match args.keyword(&["CYLI", "CART"]) {
        Some("CART") => Ok(Box::new(|[r, angle, z]| {
            let (sin, cos) = angle.to_radians().sin_cos();
            Ok([r * cos, r * sin, z])
        })),
        Some(_) => {
            let centre = it.nodes.xyz(args.need_point()?);
            let second = sub(it.nodes.xyz(args.need_point()?), centre);
            let (x, z) = if it.options.dim == 3 {
                let z = unit(second)?;
                let third = sub(it.nodes.xyz(args.need_point()?), centre);
                let across = sub(third, scale(z, dot(third, z)));
                if norm(across) <= 1e-9 * norm(third) {
                    return Err(mesh_error("DEPL COOR : les trois points sont alignes"));
                }
                (unit(across)?, z)
            } else {
                (unit(second)?, [0.0, 0.0, 1.0])
            };
            let y = cross(z, x);
            Ok(Box::new(move |p| {
                let r = sub(p, centre);
                let (a, b) = (dot(r, x), dot(r, y));
                Ok([a.hypot(b), b.atan2(a).to_degrees(), dot(r, z)])
            }))
        }
        None => Err(args.missing("MOT (CYLI ou CART)")),
    }
}

/// `'MILI'`: middle nodes brought to the plane that stands halfway between the ends
/// of their edge.
fn middles(it: &mut Interp, mesh: &Mesh) -> Result<Moves> {
    let mut moves = HashMap::new();
    for zone in mesh.filled().filter(|z| z.kind.is_quadratic()) {
        for e in zone.elements() {
            for edge in zone.kind.edges() {
                let [a, m, b] = [0, 1, 2].map(|i| it.nodes.xyz(e[edge[i]]));
                let along = unit(sub(b, a))?;
                let off = dot(sub(m, scale(add(a, b), 0.5)), along);
                moves.insert(e[edge[1]], sub(m, scale(along, off)));
            }
        }
    }
    if moves.is_empty() {
        it.warn("DEPL MILI : aucun element quadratique, rien ne bouge");
    }
    Ok(moves.into_iter().collect())
}

/// `'DEDU' GEO2 GEO3 | CHP1`: the translation that takes one point to its image, or
/// the affine map that takes `DIME + 1` points to theirs. No single map goes through
/// a number of points in between, and the notice does not say which one Cast3M takes.
fn affine(it: &Interp, args: &mut Args) -> Result<impl Fn(Vector) -> Result<Vector> + use<>> {
    let dim = it.options.dim;
    let (from, to): (Vec<Vector>, Vec<Vector>) = match args.node_field() {
        Some(field) => {
            let by = displacement(it, "DEPL DEDU", &field)?;
            let nodes = field.nodes();
            let moved = nodes.iter().map(|&n| Ok(add(it.nodes.xyz(n), by(n)?))).collect::<Result<_>>()?;
            (nodes.iter().map(|&n| it.nodes.xyz(n)).collect(), moved)
        }
        None => {
            let (from, to) = (args.need_geometry()?, args.need_geometry()?);
            let place = |m: &Mesh| m.nodes().into_iter().map(|n| it.nodes.xyz(n)).collect();
            (place(&from), place(&to))
        }
    };
    if from.len() != to.len() || from.is_empty() {
        return Err(Error::operand(format!(
            "DEPL DEDU : {} point(s) de depart et {} d'arrivee",
            from.len(),
            to.len()
        )));
    }
    if from.len() > dim + 1 {
        return Err(Error::operand(format!("DEPL DEDU : au plus {} points en dimension {dim}", dim + 1)));
    }
    if from.len() > 1 && from.len() <= dim {
        return Err(Error::unsupported(format!(
            "DEPL DEDU sur {} points : donner 1 point (translation) ou {} points, sinon l'application n'est pas unique",
            from.len(),
            dim + 1
        )));
    }
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    // What the points do not say stays as it is.
    let edges = |p: &[Vector]| [0, 1, 2].map(|i| p.get(i + 1).map_or(axes[i], |q| sub(*q, p[0])));
    let (e, f) = (edges(&from), edges(&to));
    let volume = |v: &[Vector; 3]| dot(v[0], cross(v[1], v[2]));
    let flat = |v: &[Vector; 3]| {
        let size: f64 = v.iter().map(|x| norm(*x)).product();
        volume(v).abs() <= 1e-10 * size || !size.is_finite()
    };
    if flat(&e) {
        return Err(mesh_error("DEPL DEDU : les points de depart sont alignes, coplanaires ou confondus"));
    }
    if flat(&f) {
        return Err(mesh_error("DEPL DEDU : les points d'arrivee sont alignes, coplanaires ou confondus"));
    }
    let det = volume(&e);
    let dual = [cross(e[1], e[2]), cross(e[2], e[0]), cross(e[0], e[1])].map(|v| scale(v, 1.0 / det));
    let (start, end) = (from[0], to[0]);
    Ok(move |p: Vector| {
        let r = sub(p, start);
        Ok((0..3).fold(end, |sum, i| add(sum, scale(f[i], dot(r, dual[i])))))
    })
}

/// `(CONF2) = FORME (CONF1) (CHPO1)`: takes the coordinates back to those of `CONF1`,
/// adds the displacement `CHPO1`, and gives the configuration then current.
pub fn configuration(it: &mut Interp, args: &mut Args) -> Out {
    let mut saved = None;
    if let Some(at) = args.items.iter().position(|i| matches!(i.value, Value::Positions(_))) {
        if let Value::Positions(places) = args.remove(at).value {
            saved = Some(places);
        }
    } else if args.items.iter().any(|i| matches!(i.value, Value::Configur(_))) {
        return Err(Error::operand(
            "FORME attend une configuration de coordonnees, pas les options de OPTI CONF",
        ));
    }
    if args.items.iter().any(|i| matches!(i.value, Value::Model(_) | Value::ElemField(_))) {
        return Err(Error::unsupported("FORME avec MMODEL et MCHAML (reperes locaux des caracteristiques)"));
    }
    let field = args.node_field();
    let mut places: HashMap<NodeId, Vector> = HashMap::new();
    if let Some(saved) = &saved {
        // A node merged since then stays where its survivor was.
        places.extend(saved.iter().copied().filter(|p| it.nodes.canonical(p.0) == p.0));
    }
    if let Some(field) = &field {
        let by = displacement(it, "FORME", field)?;
        for n in field.nodes() {
            let from = places.get(&n).copied().unwrap_or_else(|| it.nodes.xyz(n));
            places.insert(n, add(from, by(n)?));
        }
    }
    if let Some(extra) = args.items.first().filter(|i| it.callable(i).is_none()) {
        return Err(Error::operand(format!("FORME refuse {}", extra.describe())));
    }
    apply(it, places.into_iter().collect())?;
    let nodes = it.nodes.in_order();
    Ok(vec![Value::Positions(Rc::new(nodes.into_iter().map(|n| (n, it.nodes.xyz(n))).collect()))])
}
