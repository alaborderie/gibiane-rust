use crate::args::{Args, Item, number, short};
use crate::eval::Interp;
use gibiane_core::mesh::{add, cross, dot, scale, sub, unit};
use gibiane_core::{
    ElemField, ElemKind, Error, FieldZone, Mesh, Nature, NodeField, NodeId, Points, Result, Value, Zone,
};
use gibiane_fem::Location;
use gibiane_mesh as gm;
use gibiane_mesh::{Grading, Style, Surface};
use std::rc::Rc;

type Out = Result<Vec<Value>>;

fn mesh_value(mesh: Mesh) -> Out {
    Ok(vec![Value::Mesh(Rc::new(mesh))])
}

fn point_list(it: &Interp, source: &Mesh, nodes: Vec<NodeId>) -> Out {
    mesh_value(gm::points_of(source, nodes, &it.options.color))
}

fn style(it: &Interp) -> Style {
    Style { elem: it.options.elem, color: it.options.color.clone() }
}

/// Element count and densities; `ends` supplies the densities not overridden by
/// `DINI` and `DFIN`.
fn grading(it: &Interp, args: &mut Args, ends: (Option<NodeId>, Option<NodeId>)) -> Result<Grading> {
    let start = args.real_after("DINI")?;
    let end = args.real_after("DFIN")?;
    let density = |given: Option<f64>, at: Option<NodeId>| {
        given.or_else(|| at.map(|n| it.nodes.density(n)).filter(|d| *d > 0.0)).unwrap_or(it.options.density)
    };
    Ok(Grading { count: args.int(), start: density(start, ends.0), end: density(end, ends.1) })
}

/// Runs `read` on the operands of one operator only. In `A DROI 1 B TRAN 4 V`,
/// `4 V` are those of the next operator, which takes the line as its first one.
fn chained(it: &mut Interp, args: &mut Args, read: impl FnOnce(&mut Interp, &mut Args) -> Out) -> Out {
    let next = args.items.iter().skip(args.split).position(|i| it.callable(i).is_some());
    let rest = next.map(|at| args.items.split_off(args.split + at)).unwrap_or_default();
    let out = read(it, args);
    args.items.extend(rest);
    out
}

/// Rejects numbers that no operand slot consumed, such as a real element count.
fn no_stray_number(args: &Args) -> Result<()> {
    match args.items.iter().find(|i| number(i).is_some()) {
        Some(i) => Err(Error::operand(format!("operande en trop : {}", i.describe()))),
        None => Ok(()),
    }
}

pub fn line(it: &mut Interp, args: &mut Args) -> Out {
    chained(it, args, line_alone)
}

fn line_alone(it: &mut Interp, args: &mut Args) -> Out {
    let mut ends: Vec<Item> = Vec::new();
    while ends.len() < 2 {
        match args.items.iter().position(|i| matches!(i.value, Value::Point(_) | Value::Mesh(_))) {
            Some(at) => ends.push(args.remove(at)),
            None => break,
        }
    }
    let style = style(it);
    let mesh = match (ends.first().map(|i| &i.value), ends.get(1).map(|i| &i.value)) {
        (Some(Value::Point(a)), Some(Value::Point(b))) => {
            let g = grading(it, args, (Some(*a), Some(*b)))?;
            gm::line(&mut it.nodes, *a, *b, g, &style)?
        }
        (Some(Value::Mesh(l)), Some(Value::Point(b))) => {
            let g = grading(it, args, (Some(gm::end_points(l)?.1), Some(*b)))?;
            gm::close_or_extend(&mut it.nodes, l, Some(*b), g, &style)?
        }
        (Some(Value::Mesh(l)), None) => {
            let (first, last) = gm::end_points(l)?;
            let g = grading(it, args, (Some(last), Some(first)))?;
            gm::close_or_extend(&mut it.nodes, l, None, g, &style)?
        }
        (Some(Value::Point(a)), Some(Value::Mesh(l))) => {
            let first = gm::end_points(l)?.0;
            let g = grading(it, args, (Some(*a), Some(first)))?;
            gm::line(&mut it.nodes, *a, first, g, &style)?.union(l)
        }
        _ => return Err(args.missing("POINT ou ligne")),
    };
    no_stray_number(args)?;
    mesh_value(mesh)
}

pub fn arc(it: &mut Interp, args: &mut Args) -> Out {
    if rotation_keyword(args).is_some() { arc_about(it, args) } else { chained(it, args, arc_alone) }
}

/// `CERC (N) ('DINI' d) ('DFIN' d) ('CENTR') P1 C P3 | 'PASS' P1 P2 P3 |
/// 'ROTA' angle P1 C1 (C2) ('ELIM')`. A line may stand for P1 or P3: the arc extends
/// it; alone, it is closed by the arc.
fn arc_alone(it: &mut Interp, args: &mut Args) -> Out {
    let syntax = args.keyword(&["CENT", "PASS"]);
    arc_between(it, args, syntax)
}

/// `CER3 (N1) P1 P2 P3 ('DINI' d) ('DFIN' d)`: the arc from P1 to P3 through P2,
/// which is `CERC 'PASS'`, lines standing for P1 or P3 included.
pub fn arc_three_points(it: &mut Interp, args: &mut Args) -> Out {
    chained(it, args, |it, args| {
        for pair in args.items.windows(2) {
            let density = pair[0].as_word().is_some_and(|w| ["DINI", "DFIN"].contains(&short(w).as_str()));
            if density && number(&pair[1]).is_some_and(|d| !(d > 0.0 && d.is_finite())) {
                return Err(Error::value("CER3 : DINI et DFIN attendent une densite positive et finie"));
            }
        }
        arc_between(it, args, Some("PASS"))
    })
}

fn arc_between(it: &mut Interp, args: &mut Args, syntax: Option<&str>) -> Out {
    let style = style(it);
    let is_end = |i: &Item| matches!(i.value, Value::Point(_) | Value::Mesh(_));
    let start = args.items.iter().position(is_end).ok_or_else(|| args.missing("POINT ou ligne"))?;
    let start = args.remove(start).value;
    let middle = args.need_point()?;
    let end = args.items.iter().position(is_end).map(|at| args.remove(at).value);
    // The points at both ends of the arc, and the lines it extends.
    let (before, a) = match &start {
        Value::Point(p) => (None, *p),
        Value::Mesh(l) => (Some(l.clone()), gm::end_points(l)?.1),
        _ => return Err(args.missing("POINT ou ligne")),
    };
    let (after, b) = match (&end, &before) {
        (Some(Value::Point(p)), _) => (None, *p),
        (Some(Value::Mesh(l)), _) => (Some(l.clone()), gm::end_points(l)?.0),
        (_, Some(l)) => (None, gm::end_points(l)?.0),
        _ => return Err(args.missing("POINT ou ligne")),
    };
    let g = grading(it, args, (Some(a), Some(b)))?;
    no_stray_number(args)?;
    let mut arc = if syntax == Some("PASS") {
        gm::arc_through(&mut it.nodes, (a, middle, b), g, &style)?
    } else {
        let (arc, gap) = gm::arc(&mut it.nodes, (a, middle, b), g, &style)?;
        if let Some(gap) = gap {
            it.warn(format!(
                "CERC : les extremites sont a des distances du centre differentes de {gap:.1e} en relatif, \
                 le rayon passe de l'une a l'autre"
            ));
        }
        arc
    };
    if let Some(line) = before {
        arc = gm::unite(&line, &arc)?;
    }
    if let Some(line) = after {
        arc = gm::unite(&arc, &line)?;
    }
    mesh_value(arc)
}

/// Where `ROTA` stands as the keyword of `CERC`: before any operand but numbers and
/// the densities. Further on, it is the next operator.
fn rotation_keyword(args: &Args) -> Option<usize> {
    args.items
        .iter()
        .enumerate()
        .skip(args.split)
        .take_while(|(_, i)| {
            number(i).is_some()
                || i.as_word().is_some_and(|w| ["DINI", "DFIN", "ROTA"].contains(&short(w).as_str()))
        })
        .find(|(_, i)| i.as_word().is_some_and(|w| short(w) == "ROTA"))
        .map(|(at, _)| at)
}

fn arc_about(it: &mut Interp, args: &mut Args) -> Out {
    let at = rotation_keyword(args).ok_or_else(|| args.missing("MOT (ROTA)"))?;
    args.remove(at);
    // The keyword ELIM is also an operator, which takes operands.
    let word = |i: &Item| i.as_word().is_some_and(|w| short(w) == "ELIM");
    let closing = args
        .items
        .iter()
        .position(word)
        .filter(|&at| args.items.get(at + 1).is_none_or(|next| matches!(next.value, Value::Word(_))));
    if let Some(at) = closing {
        args.remove(at);
    }
    chained(it, args, |it, args| {
        // The angle follows the keyword, or stands anywhere as a FLOTTANT.
        let next = args.items.get(at).filter(|i| number(i).is_some()).map(|_| at);
        let at = next.or_else(|| args.items.iter().position(|i| matches!(i.value, Value::Real(_))));
        let angle = at.map(|at| args.remove(at)).as_ref().and_then(number);
        let angle = angle.ok_or_else(|| args.missing("FLOTTANT (angle)"))?;
        let is_end = |i: &Item| matches!(i.value, Value::Point(_) | Value::Mesh(_));
        let start = args.items.iter().position(is_end).map(|at| args.remove(at).value);
        let (before, start) = match &start {
            Some(Value::Point(p)) => (None, *p),
            Some(Value::Mesh(l)) => (Some(l.clone()), gm::end_points(l)?.1),
            _ => return Err(args.missing("POINT ou ligne")),
        };
        let centre = it.nodes.xyz(args.need_point()?);
        let axis = if it.options.dim == 3 {
            sub(it.nodes.xyz(args.need_point()?), centre)
        } else {
            // The notice allows a second point there, without effect.
            args.point();
            [0.0, 0.0, 1.0]
        };
        let g = grading(it, args, (Some(start), Some(start)))?;
        no_stray_number(args)?;
        let style = style(it);
        let arc = gm::arc_about(&mut it.nodes, start, (centre, axis, angle), closing.is_some(), g, &style)?;
        mesh_value(match before {
            Some(line) => gm::unite(&line, &arc)?,
            None => arc,
        })
    })
}

/// Fails before meshing when `OPTI ELEM` names no surface element.
fn surface_style(it: &Interp) -> Result<Style> {
    match it.options.elem {
        Some(k)
            if (k.dim() == 2 && !k.is_interface())
                || matches!(
                    k,
                    ElemKind::Tet4
                        | ElemKind::Pyr5
                        | ElemKind::Cub8
                        | ElemKind::Pri6
                        | ElemKind::Te10
                        | ElemKind::Py13
                        | ElemKind::Cu20
                        | ElemKind::Pr15
                ) =>
        {
            Ok(style(it))
        }
        Some(k) => Err(Error::operand(format!("OPTI ELEM {} ne permet pas de creer une surface", k.name()))),
        None => Err(Error::operand("donner OPTI ELEM avant de creer une surface")),
    }
}

pub fn surface(it: &mut Interp, args: &mut Args) -> Out {
    let kind = args.keyword(&["PLAN", "QUEL", "SPHE", "CYLI", "CONI", "TORI", "POLY", "PARA"]);
    if let Some(other) = kind.filter(|k| !matches!(*k, "PLAN" | "QUEL")) {
        return Err(Error::unsupported(format!("DALL {other}")));
    }
    let style = surface_style(it)?;
    let s = [args.need_mesh()?, args.need_mesh()?, args.need_mesh()?, args.need_mesh()?];
    mesh_value(gm::surface(&mut it.nodes, [&s[0], &s[1], &s[2], &s[3]], &style)?)
}

pub fn ruled(it: &mut Interp, args: &mut Args) -> Out {
    chained(it, args, ruled_alone)
}

fn ruled_alone(it: &mut Interp, args: &mut Args) -> Out {
    let style = surface_style(it)?;
    let (a, b) = (args.need_mesh()?, args.need_mesh()?);
    let g = grading(it, args, (Some(gm::end_points(&a)?.0), Some(gm::end_points(&b)?.0)))?;
    no_stray_number(args)?;
    mesh_value(gm::ruled(&mut it.nodes, &a, &b, g, &style)?)
}

/// `LINE TRAN (n) VECTOR`: the surface a line sweeps, or `POINT 'LIGNE' TRAN (n)
/// VECTOR`: the line a point draws.
pub fn translation(it: &mut Interp, args: &mut Args) -> Out {
    chained(it, args, translation_alone)
}

fn translation_alone(it: &mut Interp, args: &mut Args) -> Out {
    if args.keyword(&["LIGN"]).is_some() {
        let (start, vector) = (args.need_point()?, args.need_point()?);
        let g = grading(it, args, (Some(start), Some(vector)))?;
        no_stray_number(args)?;
        let end = gibiane_core::mesh::add(it.nodes.xyz(start), it.nodes.xyz(vector));
        let end = it.nodes.add(end, it.nodes.density(vector))?;
        let style = style(it);
        return mesh_value(gm::line(&mut it.nodes, start, end, g, &style)?);
    }
    let style = surface_style(it)?;
    let base = args.need_mesh()?;
    let vector = args.need_point()?;
    let g = grading(it, args, (base.nodes().first().copied(), Some(vector)))?;
    no_stray_number(args)?;
    let vector = it.nodes.xyz(vector);
    mesh_value(gm::translate_line(&mut it.nodes, &base, vector, g, &style)?)
}

/// The centre (2D) or the axis (3D) that follows a rotation angle.
pub(super) fn rotation_axis(it: &Interp, args: &mut Args) -> Result<([f64; 3], [f64; 3])> {
    let count = if it.options.dim == 3 { 2 } else { 1 };
    let mut points = Vec::new();
    for _ in 0..count {
        let at = args
            .items
            .iter()
            .rposition(|i| matches!(i.value, Value::Point(_)))
            .ok_or_else(|| args.missing("POINT (centre ou axe)"))?;
        if let Value::Point(p) = args.remove(at).value {
            points.insert(0, it.nodes.xyz(p));
        }
    }
    let axis = if count == 2 { sub(points[1], points[0]) } else { [0.0, 0.0, 1.0] };
    Ok((points[0], axis))
}

fn swept_rotation(it: &Interp, args: &mut Args) -> Result<gm::Path> {
    let angle = match args.items.iter().position(|i| matches!(i.value, Value::Real(_))) {
        Some(at) => number(&args.remove(at)).unwrap_or_default(),
        // An integer angle follows the element count.
        None => args.int().ok_or_else(|| args.missing("FLOTTANT (angle)"))? as f64,
    };
    let (centre, axis) = rotation_axis(it, args)?;
    Ok(gm::Path::Rotation { centre, axis, angle })
}

/// `VOLU surface (n) ('DINI' d) ('DFIN' d) 'TRAN' vector | 'ROTA' angle axis |
/// surface`: the volume swept by a surface, or between two. `VOLU surface
/// ('VERB')`: the inside of a closed surface.
pub fn volume(it: &mut Interp, args: &mut Args) -> Out {
    // These keywords are also operators: they go before the operands end.
    let mode = args.keyword(&["TRAN", "ROTA"]);
    chained(it, args, |it, args| sweep(it, args, mode))
}

fn sweep(it: &mut Interp, args: &mut Args, mode: Option<&str>) -> Out {
    if let Some(word) = args.keyword(&["GENE", "PROG"]) {
        return Err(Error::unsupported(format!("VOLU '{word}'")));
    }
    let verbose = args.keyword(&["VERB"]).is_some();
    let base = args.need_mesh()?;
    let top = if mode.is_none() { args.mesh() } else { None };
    if mode.is_none() && top.is_none() {
        return fill_envelope(it, args, &base, verbose);
    }
    if verbose {
        return Err(Error::unsupported("VOLU 'VERB' hors de l'interieur d'une enveloppe"));
    }
    let first = |m: &Mesh| m.nodes().first().copied();
    // A volume goes on from its second face.
    let solid = |m: &Mesh| m.filled().any(|z| z.kind.dim() == 3);
    let start = if solid(&base) { gm::face(&base, 2)? } else { base.clone() };
    enum Way {
        Path(gm::Path),
        To(Rc<Mesh>),
    }
    let (grading, way) = match mode {
        Some("TRAN") => {
            let vector = args.need_point()?;
            let g = grading(it, args, (first(&start), Some(vector)))?;
            (g, Way::Path(gm::Path::Translation(it.nodes.xyz(vector))))
        }
        // `VOLU surface 'ROTA' n angle p1 p2`
        Some(_) => {
            let g = grading(it, args, (first(&start), first(&start)))?;
            (g, Way::Path(swept_rotation(it, args)?))
        }
        None => {
            let Some(top) = top else { unreachable!("an envelope is filled above") };
            if args.point().is_some() {
                return Err(Error::unsupported("VOLU entre deux grilles donnees avec leurs coins"));
            }
            let end = if solid(&top) { first(&*gm::face(&top, 1)?) } else { first(&top) };
            (grading(it, args, (first(&start), end))?, Way::To(top))
        }
    };
    no_stray_number(args)?;
    let tetrahedra = matches!(it.options.elem, Some(ElemKind::Tet4 | ElemKind::Te10));
    let quadratic = start.filled().any(|z| z.kind.is_quadratic());
    // A linear surface under a linear or surface element keeps giving CUB8, PRI6
    // or TET4. Any other mismatch would leave out or invent mid-side nodes.
    if let Some(k) = it.options.elem
        && (if quadratic { !k.is_quadratic() } else { k.is_quadratic() && k.dim() == 3 })
    {
        let family = if quadratic { "quadratique" } else { "lineaire" };
        return Err(Error::operand(format!(
            "VOLU : surface {family} alors que OPTI ELEM vaut {} (convertir avec CHAN)",
            k.name()
        )));
    }
    let color = it.options.color.clone();
    mesh_value(match way {
        Way::Path(path) => gm::sweep_surface(&mut it.nodes, &base, path, grading, tetrahedra, &color)?,
        Way::To(top) => gm::ruled_volume(&mut it.nodes, &base, &top, grading, tetrahedra, &color)?,
    })
}

/// The single-surface form of `VOLU`: tetrahedra inside a closed surface.
fn fill_envelope(it: &mut Interp, args: &mut Args, surface: &Mesh, verbose: bool) -> Out {
    if args.number().is_some() || args.point().is_some() {
        return Err(Error::unsupported("VOLU d'une seule surface avec epaisseur, couches ou densites"));
    }
    if let Some(word) = args.word() {
        return Err(Error::unsupported(format!("VOLU '{word}' d'une enveloppe")));
    }
    if it.options.dim != 3 {
        return Err(Error::operand("VOLU d'une enveloppe demande OPTI DIME 3"));
    }
    let curved = surface.filled().any(|z| z.kind.is_quadratic());
    let quadratic = match it.options.elem {
        Some(ElemKind::Te10) => true,
        Some(ElemKind::Tet4) if curved => {
            return Err(Error::operand(
                "VOLU : surface quadratique alors que OPTI ELEM vaut TET4 (convertir avec CHAN)",
            ));
        }
        Some(k) if k != ElemKind::Tet4 && (k.dim() == 3 || k.has_centres() || k.is_interface()) => {
            return Err(Error::unsupported(format!(
                "VOLU d'une enveloppe en {} (OPTI ELEM TET4 ou TE10)",
                k.name()
            )));
        }
        _ => curved,
    };
    let color = it.options.color.clone();
    let filled = gm::fill(&mut it.nodes, surface, quadratic, &color)?;
    if verbose {
        it.warn(format!(
            "VOLU : {} elements {}, {} noeuds",
            filled.element_count(),
            filled.zones[0].kind.name(),
            filled.nodes().len()
        ));
    }
    mesh_value(filled)
}

/// `FACE (n) volume`: a face of a volume built by `VOLU`, or all three.
pub fn face(it: &mut Interp, args: &mut Args) -> Out {
    chained(it, args, |_, args| {
        let rank = args.int();
        let volume = args.need_mesh()?;
        no_stray_number(args)?;
        let ranks = rank.map_or(vec![1, 2, 3], |n| vec![n]);
        ranks.into_iter().map(|n| gm::face(&volume, n).map(Value::Mesh)).collect()
    })
}

/// `RACC (distance) line1 line2`: elements RAC2 or RAC3 between facing segments.
pub fn join_lines(it: &mut Interp, args: &mut Args) -> Out {
    chained(it, args, |it, args| join(it, args, "RACC", 1))
}

/// `LIAI (distance) surface1 surface2`: elements LIA3, LIA4, LIA6 or LIA8.
pub fn join_surfaces(it: &mut Interp, args: &mut Args) -> Out {
    chained(it, args, |it, args| join(it, args, "LIAI", 2))
}

fn join(it: &mut Interp, args: &mut Args, name: &str, dim: usize) -> Out {
    let (a, b) = (args.need_mesh()?, args.need_mesh()?);
    if args.mesh().is_some() {
        return Err(Error::unsupported(format!("{name} de trois maillages (element poreux)")));
    }
    let other = if dim == 1 { ("surfaces", 2, "LIAI") } else { ("lignes", 1, "RACC") };
    if [&a, &b].iter().all(|m| m.zones.iter().all(|z| z.kind.dim() == other.1)) {
        return Err(Error::operand(format!("{name} : pour des {}, employer {}", other.0, other.2)));
    }
    // An ENTIER is no distance: it would be the count of another operator.
    let given = args.items.iter().position(|i| matches!(i.value, Value::Real(_)));
    let given = given.map(|at| args.remove(at)).as_ref().and_then(number);
    let tolerance = distance_or_density(it, given)?;
    no_stray_number(args)?;
    let joined = gm::join(&it.nodes, name, &a, &b, dim, tolerance, &it.options.color)?;
    if joined.alone != (0, 0) {
        let (first, second) = joined.alone;
        it.warn(format!("{name} : {first} et {second} elements des deux maillages restent sans vis-a-vis"));
    }
    mesh_value(joined.mesh)
}

/// `ROTA`: with an element count, the surface swept by a line
/// (`ROTA n angle line centre`); otherwise a rigid rotation, like `TOUR`.
pub fn revolve(it: &mut Interp, args: &mut Args) -> Out {
    chained(it, args, revolve_alone)
}

fn revolve_alone(it: &mut Interp, args: &mut Args) -> Out {
    let sweeps = args.items.iter().filter(|i| number(i).is_some()).count() > 1;
    if !sweeps {
        return rotate(it, args);
    }
    let style = surface_style(it)?;
    let count = args.need_int()?;
    let line = args.need_mesh()?;
    let path = swept_rotation(it, args)?;
    let start = line.nodes().first().copied();
    let mut g = grading(it, args, (start, start))?;
    g.count = Some(count);
    no_stray_number(args)?;
    mesh_value(gm::revolve_line(&mut it.nodes, &line, path, g, &style)?)
}

pub fn envelope(_: &mut Interp, args: &mut Args) -> Out {
    mesh_value(gm::envelope(&*args.need_mesh()?)?)
}

/// `ORIE surface [direction]`
pub fn orient(it: &mut Interp, args: &mut Args) -> Out {
    let mesh = args.need_mesh()?;
    let toward = args.point().map(|p| it.nodes.xyz(p));
    mesh_value(gm::orient(&it.nodes, &mesh, toward)?)
}

/// `SYME geometry 'POINT' p | 'DROI' p1 p2 | 'PLAN' p1 p2 p3`
pub(super) fn reflection(
    it: &Interp,
    args: &mut Args,
) -> Result<(impl Fn([f64; 3]) -> [f64; 3] + use<>, bool)> {
    let at = args
        .items
        .iter()
        .position(|i| i.as_word().is_some_and(|w| ["POIN", "DROI", "PLAN"].contains(&short(w).as_str())))
        .ok_or_else(|| args.missing("MOT (POINT, DROIT ou PLAN)"))?;
    let kind = short(args.remove(at).as_word().unwrap_or_default());
    let count = match kind.as_str() {
        "POIN" => 1,
        "DROI" => 2,
        _ => 3,
    };
    let mut points = Vec::new();
    for _ in 0..count {
        match args.items.get(at).map(|i| &i.value) {
            Some(&Value::Point(p)) => points.push(it.nodes.xyz(p)),
            _ => return Err(Error::operand(format!("SYME {kind} attend {count} point(s)"))),
        }
        args.remove(at);
    }
    let origin = points[0];
    let spatial = it.options.dim == 3;
    let direction = match count {
        1 => [0.0; 3],
        2 => unit(sub(points[1], origin))?,
        _ => unit(cross(sub(points[1], origin), sub(points[2], origin)))?,
    };
    // A reflection with determinant -1 would leave the elements inside out.
    let mirrors = match count {
        1 => spatial,
        2 => !spatial,
        _ => true,
    };
    let map = move |p: [f64; 3]| {
        let r = sub(p, origin);
        let image = match count {
            1 => scale(r, -1.0),
            2 => sub(scale(direction, 2.0 * dot(r, direction)), r),
            _ => sub(r, scale(direction, 2.0 * dot(r, direction))),
        };
        add(origin, image)
    };
    Ok((map, mirrors))
}

pub fn symmetry(it: &mut Interp, args: &mut Args) -> Out {
    let (map, mirrors) = reflection(it, args)?;
    let mut out = move_all(it, args, map)?;
    for value in &mut out {
        if let Value::Mesh(m) = value
            && mirrors
            && m.zones.iter().all(|z| z.kind.dim() != 1)
        {
            *m = Rc::new(gm::reverse(m));
        }
    }
    Ok(out)
}

pub fn difference(_: &mut Interp, args: &mut Args) -> Out {
    mesh_value(gm::difference(&*args.need_geometry()?, &*args.need_geometry()?))
}

pub fn intersection(_: &mut Interp, args: &mut Args) -> Out {
    let found = gm::intersection(&*args.need_geometry()?, &*args.need_geometry()?);
    let unverified = args.keyword(&["NOVE"]).is_some();
    if found.element_count() == 0 && !unverified {
        return Err(Error::value("INTE : aucun element commun"));
    }
    mesh_value(found)
}

/// `SURF contour ['PLAN']`, the contour in one or several lines.
pub fn triangulate(it: &mut Interp, args: &mut Args) -> Out {
    args.keyword(&["PLAN"]);
    chained(it, args, triangulate_alone)
}

fn triangulate_alone(it: &mut Interp, args: &mut Args) -> Out {
    if let Some(word) = args.keyword(&["SPHE", "CYLI", "CONI", "TORI", "POLY"]) {
        return Err(Error::unsupported(format!("SURF '{word}'")));
    }
    if args.node_field().is_some() {
        return Err(Error::unsupported("SURF avec un CHPOINT de tailles de maille"));
    }
    if args.number().is_some() {
        return Err(Error::unsupported("SURF 'PLAN' avec un critere de planeite"));
    }
    let style = surface_style(it)?;
    let mut contour = (*args.need_mesh()?).clone();
    while let Some(line) = args.mesh() {
        contour = contour.union(&line);
    }
    mesh_value(gm::triangulate(&mut it.nodes, &contour, &style)?)
}

/// `COUT [n] line1 line2`: a ruled surface between differently cut lines.
/// `COUT mesh point`: the elements that join a mesh to a point.
pub fn transition(it: &mut Interp, args: &mut Args) -> Out {
    chained(it, args, transition_alone)
}

fn transition_alone(it: &mut Interp, args: &mut Args) -> Out {
    let layers = args.int();
    let a = args.need_mesh()?;
    let Some(b) = args.mesh() else {
        let apex = args.point().ok_or_else(|| args.missing("MAILLAGE ou POINT"))?;
        if layers.is_some() {
            return Err(Error::operand("COUT : un maillage relie a un POINT ne se coupe pas en couches"));
        }
        // The elements follow those of the mesh, not `OPTI ELEM`.
        let plane = it.options.dim == 2;
        return mesh_value(gm::star(&mut it.nodes, &a, apex, plane, &it.options.color)?);
    };
    let style = surface_style(it)?;
    let density = it.options.density;
    mesh_value(gm::transition(&mut it.nodes, &a, &b, layers, density, &style)?)
}

/// `ARET mesh [angle]`: the edges where the facets turn by more than the angle, 20
/// degrees by default.
pub fn sharp_edges(it: &mut Interp, args: &mut Args) -> Out {
    let mesh = args.need_mesh()?;
    if it.options.dim != 3 {
        return Err(Error::operand("ARET attend un maillage tridimensionnel (OPTI DIME 3)"));
    }
    let angle = args.real().unwrap_or(20.0);
    mesh_value(gm::sharp_edges(&it.nodes, &mesh, angle)?)
}

/// `DENS d` sets the current density, `DENS d geometry` the density of its
/// nodes, and `DENS point` reads one.
pub fn density(it: &mut Interp, args: &mut Args) -> Out {
    let Some(d) = args.real() else {
        return Ok(vec![Value::real(it.nodes.density(args.need_point()?))]);
    };
    if d.is_nan() || d <= 0.0 {
        return Err(Error::value("la densite doit etre positive"));
    }
    match args.geometry() {
        Some(mesh) => mesh.nodes().into_iter().for_each(|n| it.nodes.set_density(n, d)),
        None => it.options.density = d,
    }
    Ok(Vec::new())
}

/// `POIN mesh 'SUPE'|'INFE' axis bound` and `'COMPRIS'` with an axis and two
/// bounds, or two opposite corners of a box.
fn within(it: &Interp, args: &mut Args, mesh: &Mesh, test: &str) -> Result<Vec<NodeId>> {
    let mut limits = [(f64::NEG_INFINITY, f64::INFINITY); 3];
    let dim = it.options.dim;
    let axis_at = args.items.iter().position(|i| {
        matches!(i.value, Value::Int(_))
            || i.as_word().is_some_and(|w| ["X", "Y", "Z"].contains(&w.trim_end()))
    });
    if let Some(at) = axis_at {
        let item = args.remove(at);
        let axis = match item.as_word().map(str::trim_end) {
            Some("X") => 0,
            Some("Y") => 1,
            Some(_) => 2,
            None => match item.value {
                Value::Int(n) if n >= 1 && n as usize <= dim => n as usize - 1,
                _ => return Err(Error::value("POIN : numero de coordonnee inconnu")),
            },
        };
        let first = args.need_real()?;
        limits[axis] = match test {
            "SUPE" => (first, f64::INFINITY),
            "INFE" => (f64::NEG_INFINITY, first),
            _ => {
                let second = args.need_real()?;
                (first.min(second), first.max(second))
            }
        };
    } else if test == "COMP" {
        let (a, b) = (it.nodes.xyz(args.need_point()?), it.nodes.xyz(args.need_point()?));
        limits = [0, 1, 2].map(|k| (a[k].min(b[k]), a[k].max(b[k])));
    } else {
        return Err(args.missing("coordonnee (X, Y, Z ou numero)"));
    }
    let size = mesh.nodes().iter().flat_map(|&n| it.nodes.xyz(n)).fold(0.0f64, |m, x| m.max(x.abs()));
    let slack = args.real().unwrap_or(1e-9 * size);
    Ok(mesh
        .nodes()
        .into_iter()
        .filter(|&n| {
            let p = it.nodes.xyz(n);
            (0..3).all(|k| p[k] >= limits[k].0 - slack && p[k] <= limits[k].1 + slack)
        })
        .collect())
}

pub fn side(_: &mut Interp, args: &mut Args) -> Out {
    let mesh = args.need_mesh()?;
    if mesh.zones.iter().any(|z| z.kind.dim() == 3) {
        return Err(Error::operand("COTE attend une surface ; pour un volume, employer FACE"));
    }
    let Some(n) = args.int() else {
        return Ok(mesh.sides.iter().map(|s| Value::Mesh(s.clone())).collect());
    };
    let found = usize::try_from(n - 1).ok().and_then(|i| mesh.sides.get(i));
    found
        .map(|s| vec![Value::Mesh(s.clone())])
        .ok_or_else(|| Error::value(format!("cote {n} inconnu : ce maillage en a {}", mesh.sides.len())))
}

pub fn contour(_: &mut Interp, args: &mut Args) -> Out {
    mesh_value(gm::boundary(&*args.need_mesh()?)?)
}

pub fn reverse(_: &mut Interp, args: &mut Args) -> Out {
    mesh_value(gm::reverse(&*args.need_mesh()?))
}

/// The colour named by the next word, else the current one.
pub fn color_operand(it: &Interp, args: &mut Args) -> Result<String> {
    let color = args.word().map_or(it.options.color.clone(), |w| short(&w));
    if is_color(&color) { Ok(color) } else { Err(Error::value(format!("couleur inconnue : {color}"))) }
}

/// `COUL object colour`: a copy of a mesh, of the support of a MCHAML, of a
/// DEFORME, of a VECTEUR or of an EVOLUTIO in that colour.
pub fn color(it: &mut Interp, args: &mut Args) -> Out {
    let at =
        args.items.iter().position(|i| !matches!(i.value, Value::Word(_)) && !matches!(i.value, Value::Null));
    let object = at.map(|at| args.remove(at)).ok_or_else(|| args.missing("MAILLAGE ou MCHAML"))?;
    let color = color_operand(it, args)?;
    Ok(vec![match &object.value {
        Value::Mesh(m) => Value::Mesh(Rc::new(gm::with_color(m, &color))),
        Value::ElemField(f) => {
            let mut out = (**f).clone();
            for zone in &mut out.zones {
                zone.support = Rc::new(Zone { color: color.clone(), ..(*zone.support).clone() });
            }
            Value::ElemField(Rc::new(out))
        }
        Value::Deformed(shapes) => {
            let mut out = (**shapes).clone();
            out.iter_mut().for_each(|s| s.color.clone_from(&color));
            Value::Deformed(Rc::new(out))
        }
        Value::Vectors(arrows) => {
            let mut out = (**arrows).clone();
            out.iter_mut().for_each(|a| a.color.clone_from(&color));
            Value::Vectors(Rc::new(out))
        }
        Value::Evolution(e) => {
            let mut out = (**e).clone();
            out.curves.iter_mut().for_each(|c| c.color.clone_from(&color));
            Value::Evolution(Rc::new(out))
        }
        Value::NodeField(_) => return Err(Error::unsupported("COUL : un CHPOINT n'a pas de couleur ici")),
        _ => return Err(Error::operand(format!("COUL refuse {}", object.describe()))),
    }])
}

/// Whether a name cut by `short` is a colour of Cast3M 2026.
pub(super) fn is_color(name: &str) -> bool {
    const COLORS: [&str; 31] = [
        "DEFA", "BLEU", "ROUG", "ROSE", "VERT", "TURQ", "JAUN", "BLAN", "NOIR", "VIOL", "ORAN", "AZUR",
        "OCEA", "CYAN", "OLIV", "GRIS", "POUR", "BRUN", "BRIQ", "CORA", "BEIG", "OR", "MARI", "BOUT", "LIME",
        "LAVA", "BRON", "KAKI", "PEAU", "CARA", "INDI",
    ];
    COLORS.contains(&name)
}

pub fn node_count(_: &mut Interp, args: &mut Args) -> Out {
    Ok(vec![Value::Int(args.need_geometry()?.nodes().len() as i64)])
}

pub fn element_count(_: &mut Interp, args: &mut Args) -> Out {
    let mesh = args.need_geometry()?;
    let Some(kinds) = args.words() else {
        return Ok(vec![Value::Int(mesh.element_count() as i64)]);
    };
    let counts = kinds
        .iter()
        .map(|name| {
            let kind =
                ElemKind::from_name(name).ok_or_else(|| Error::value(format!("element inconnu : {name}")))?;
            Ok(gm::elements_of_kind(&mesh, kind).element_count() as i64)
        })
        .collect::<Result<_>>()?;
    Ok(vec![Value::Ints(Rc::new(counts))])
}

pub fn coordinates(it: &mut Interp, args: &mut Args) -> Out {
    let dim = it.options.dim;
    let axes: Vec<usize> = match args.int() {
        None => (0..dim).collect(),
        Some(n) if n >= 1 && n as usize <= dim + 1 => vec![n as usize - 1],
        Some(n) => return Err(Error::value(format!("coordonnee {n} inconnue en dimension {dim}"))),
    };
    // The rank after the last coordinate is the density.
    let read = |it: &Interp, n: NodeId, axis: usize| {
        if axis == dim { it.nodes.density(n) } else { it.nodes.xyz(n)[axis] }
    };
    if let Some(p) = args.point() {
        return Ok(axes.iter().map(|&a| Value::real(read(it, p, a))).collect());
    }
    let nodes = match args.mesh() {
        Some(m) => m.nodes(),
        None => args.need_node_field()?.nodes(),
    };
    Ok(axes
        .iter()
        .map(|&a| {
            let values = nodes.iter().map(|&n| (n, read(it, n, a))).collect();
            Value::NodeField(Rc::new(NodeField::scalar("SCAL", values, Nature::Diffuse)))
        })
        .collect())
}

pub fn node_number(it: &mut Interp, args: &mut Args) -> Out {
    if let Some(p) = args.point() {
        return Ok(vec![Value::Int(it.nodes.number(p) as i64)]);
    }
    let n = args.need_int()?;
    usize::try_from(n)
        .ok()
        .and_then(|n| it.nodes.numbered(n))
        .map(|p| vec![Value::Point(p)])
        .ok_or_else(|| Error::value(format!("noeud {n} inconnu")))
}

/// Tolerance given explicitly, else a tenth of the current density.
fn tolerance(it: &Interp, args: &mut Args) -> Result<f64> {
    let given = args.real();
    distance_or_density(it, given)
}

pub(super) fn distance_or_density(it: &Interp, given: Option<f64>) -> Result<f64> {
    match given {
        Some(t) if t >= 0.0 => Ok(t),
        Some(t) => Err(Error::value(format!("critere de distance negatif : {t}"))),
        None if it.options.density > 0.0 => Ok(0.1 * it.options.density),
        None => Err(Error::operand("donner un critere de distance ou OPTI DENS")),
    }
}

pub fn point(it: &mut Interp, args: &mut Args) -> Out {
    if let Some(f) = args.node_field() {
        let nodes = select_values(args, &f)?;
        // A field holds no mesh: its nodes become plain points.
        return point_list(it, &Mesh::default(), nodes);
    }
    let Some(mesh) = args.mesh() else {
        let coords = match args.reals() {
            Some(list) => list.to_vec(),
            None => std::iter::from_fn(|| args.real()).collect(),
        };
        if coords.is_empty() {
            return Err(args.missing("MAILLAGE, CHPOINT ou coordonnees"));
        }
        return it.new_point(&coords).map(|p| vec![p]);
    };
    let xyz = |it: &Interp, args: &mut Args| args.need_point().map(|p| it.nodes.xyz(p));
    let locus = match args.keyword(&[
        "INIT", "FINA", "PROC", "DROI", "PLAN", "CYLI", "SPHE", "CONE", "TORE", "SUPE", "INFE", "COMP",
    ]) {
        None => {
            let n = args.need_int()?;
            if mesh.zones.iter().any(|z| !matches!(z.kind, ElemKind::Poi1 | ElemKind::Seg2)) {
                return Err(Error::operand("POIN N attend un maillage de POI1 ou de SEG2"));
            }
            let first: Vec<NodeId> = mesh.zones.iter().flat_map(|z| z.elements().map(|e| e[0])).collect();
            let found = usize::try_from(n - 1).ok().and_then(|i| first.get(i).copied());
            return found
                .map(|p| vec![Value::Point(p)])
                .ok_or_else(|| Error::value(format!("point {n} demande, le maillage en a {}", first.len())));
        }
        Some("INIT") => return Ok(vec![Value::Point(gm::end_points(&mesh)?.0)]),
        Some("FINA") => return Ok(vec![Value::Point(gm::end_points(&mesh)?.1)]),
        Some("PROC") => {
            let target = xyz(it, args)?;
            return Ok(vec![Value::Point(gm::closest(&it.nodes, &mesh, target)?)]);
        }
        Some(test @ ("SUPE" | "INFE" | "COMP")) => {
            let nodes = within(it, args, &mesh, test)?;
            if nodes.is_empty() {
                return Err(Error::value("aucun point ne verifie ce critere"));
            }
            return point_list(it, &mesh, nodes);
        }
        Some("DROI") => Surface::Line(xyz(it, args)?, xyz(it, args)?),
        Some("PLAN") => Surface::Plane(xyz(it, args)?, xyz(it, args)?, xyz(it, args)?),
        Some("CYLI") => Surface::Cylinder(xyz(it, args)?, xyz(it, args)?, xyz(it, args)?),
        Some("SPHE") => Surface::Sphere(xyz(it, args)?, xyz(it, args)?),
        Some(other) => return Err(Error::unsupported(format!("POIN {other}"))),
    };
    let tolerance = tolerance(it, args)?;
    let nodes = gm::on_surface(&it.nodes, &mesh, locus, tolerance)?;
    if nodes.is_empty() {
        return Err(Error::value("aucun point ne verifie ce critere"));
    }
    point_list(it, &mesh, nodes)
}

/// Nodes carrying an extremum or satisfying a comparison.
fn select_values(args: &mut Args, f: &NodeField) -> Result<Vec<NodeId>> {
    let absolute = args.keyword(&["ABS"]).is_some();
    let filter = args.keyword(&["AVEC", "SANS"]);
    let test = args
        .keyword(&["MAXI", "MINI", "SUPE", "EGSU", "EGAL", "EGIN", "INFE", "DIFF", "COMP"])
        .ok_or_else(|| args.missing("MOT (MAXI, MINI, SUPE, EGAL...)"))?;
    let names = args.words();
    let values: Vec<(NodeId, f64)> = f
        .comps
        .iter()
        .filter(|c| match (&names, filter) {
            (None, _) => true,
            (Some(list), Some("SANS")) => !list.contains(&c.0),
            (Some(list), _) => list.contains(&c.0),
        })
        .flat_map(|c| c.1.iter().map(|(&n, &v)| (n, if absolute { v.abs() } else { v })))
        .collect();
    let extreme = |pick: fn(f64, f64) -> f64| values.iter().map(|v| v.1).reduce(pick);
    let keep: Box<dyn Fn(f64) -> bool> = match test {
        "MAXI" | "MINI" => {
            let best = extreme(if test == "MAXI" { f64::max } else { f64::min })
                .ok_or_else(|| Error::value("champ vide"))?;
            Box::new(move |v| v == best)
        }
        "COMP" => {
            let (a, b) = (args.need_real()?, args.need_real()?);
            Box::new(move |v| a <= v && v <= b)
        }
        _ => {
            let r = args.need_real()?;
            match test {
                "SUPE" => Box::new(move |v| v > r),
                "EGSU" => Box::new(move |v| v >= r),
                "EGAL" => Box::new(move |v| v == r),
                "EGIN" => Box::new(move |v| v <= r),
                "INFE" => Box::new(move |v| v < r),
                _ => Box::new(move |v| v != r),
            }
        }
    };
    let mut out: Vec<NodeId> = values.iter().filter(|v| keep(v.1)).map(|v| v.0).collect();
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

pub fn elements(_: &mut Interp, args: &mut Args) -> Out {
    let mesh = args.need_mesh()?;
    let unverified = args.keyword(&["NOVE"]).is_some();
    let found = match args.keyword(&["CONT", "APPU", "COMP", "TYPE", "COUL"]) {
        Some("CONT") => {
            let node = args.need_point()?;
            let all = args.keyword(&["TOUS"]).is_some();
            let found = gm::containing(&mesh, node);
            if all || found.zones.is_empty() { found } else { gm::element(&found, 1)? }
        }
        Some("APPU") => {
            let strict = args.keyword(&["STRI", "LARG"]) != Some("LARG");
            let support = args.need_geometry()?.nodes().into_iter().collect();
            gm::lying_on(&mesh, &support, strict)
        }
        Some("COMP") => {
            let (a, b) = (args.need_point()?, args.need_point()?);
            gm::segment_between(&mesh, a, b)?
        }
        Some(what) => {
            let mut names: Vec<String> = Vec::new();
            for z in &mesh.zones {
                let name = if what == "TYPE" { z.kind.name() } else { &z.color };
                if !names.iter().any(|n| n == name) {
                    names.push(name.to_owned());
                }
            }
            return Ok(vec![Value::Words(Rc::new(names))]);
        }
        None => {
            let mut found = (*mesh).clone();
            while let Some(word) = args.word() {
                let name = short(&word);
                found = match ElemKind::from_name(&name) {
                    Some(kind) => gm::elements_of_kind(&found, kind),
                    None if is_color(&name) => gm::elements_of_color(&found, &name),
                    None => return Err(Error::value(format!("ni un element ni une couleur : {word}"))),
                };
            }
            if let Some(ranks) = args.ints() {
                let mut picked = Mesh::default();
                for &n in ranks.iter() {
                    picked = picked.union(&gm::element(&found, n)?);
                }
                found = picked;
            } else if let Some(n) = args.int() {
                found = gm::element(&found, n)?;
            }
            found
        }
    };
    if found.element_count() == 0 && !unverified {
        return Err(Error::value("aucun element ne correspond"));
    }
    mesh_value(found)
}

pub fn change(it: &mut Interp, args: &mut Args) -> Out {
    // CHAN CHAM/CHPO move a field between nodes and elements.
    match args
        .keyword(&["CHAM", "CHPO", "ATTR", "COMP", "TYPE", "MAJU", "MINU", "GRAV", "NOEU", "STRE", "RIGI"])
    {
        Some(at @ ("GRAV" | "NOEU" | "STRE" | "RIGI")) => {
            let model = args.need_model()?;
            let field = args.need_elem_field()?;
            let out = super::field::relocate(&field, &model, at)?;
            return Ok(vec![Value::ElemField(Rc::new(out))]);
        }
        Some("CHAM") => {
            let field = args.need_node_field()?;
            let Some(model) = args.model() else {
                return field_on_mesh(args, &field);
            };
            let location = match args.keyword(&["NOEU", "GRAV", "RIGI", "STRE", "MASS"]) {
                None | Some("NOEU") => Location::Nodes,
                Some("GRAV") => Location::Centre,
                Some("MASS") => return Err(Error::unsupported("CHAN CHAM aux points de MASSE")),
                Some(_) => Location::Gauss,
            };
            let out = gibiane_fem::to_elements(&field, &model, location)?;
            return Ok(vec![Value::ElemField(Rc::new(out))]);
        }
        Some("CHPO") => {
            if args.keyword(&["SOMM"]).is_some() {
                return Err(Error::unsupported("CHAN CHPO SOMM"));
            }
            let model = args.model();
            args.keyword(&["MOYE"]);
            let mut field = args.need_elem_field()?;
            if let Some(model) = model {
                field = Rc::new(gibiane_fem::relocate(&field, &model, Location::Nodes)?);
            }
            return Ok(vec![Value::NodeField(Rc::new(gibiane_fem::to_nodes(&field)?))]);
        }
        Some("ATTR") => {
            args.keyword(&["NATU"]);
            let mut field = (*args.need_node_field()?).clone();
            let word = args.need_word()?;
            field.nature = Nature::from_keyword(&word)
                .ok_or_else(|| Error::value(format!("nature inconnue : {word}")))?;
            return Ok(vec![Value::NodeField(Rc::new(field))]);
        }
        Some("COMP") => return super::field::rename(it, args),
        Some("TYPE") => {
            let mut field = (*args.need_elem_field()?).clone();
            field.subtype = args.need_word()?;
            return Ok(vec![Value::ElemField(Rc::new(field))]);
        }
        Some("MAJU") => return Ok(vec![Value::word(&args.need_word()?.to_uppercase())]),
        Some("MINU") => return Ok(vec![Value::word(&args.need_word()?.to_lowercase())]),
        Some(other) => return Err(Error::unsupported(format!("CHAN {other}"))),
        None => {}
    }
    let mesh = args.need_mesh()?;
    let target = match args.word() {
        Some(word) => short(&word),
        None => it.options.elem.map(|k| k.name().to_owned()).ok_or_else(|| args.missing("MOT"))?,
    };
    mesh_value(match target.as_str() {
        "POI1" => gm::to_points(&mesh),
        "LIGN" => gm::to_lines(&mesh),
        "SURF" => gm::to_faces(&mesh)?,
        "SEG2" if mesh.zones.iter().any(|z| z.kind.dim() > 1 && !z.kind.is_quadratic()) => {
            gm::to_lines(&mesh)
        }
        _ => gm::change_kind(&mut it.nodes, &mesh, &target)?,
    })
}

/// `CHAN CHAM CHPOINT MAILLAGE (TYP1)`: the values of the field at the nodes of
/// every element. The notice gives no other support for a mesh.
fn field_on_mesh(args: &mut Args, field: &NodeField) -> Out {
    let mesh = args.need_mesh()?;
    if args.keyword(&["GRAV", "RIGI", "STRE", "MASS"]).is_some() {
        return Err(Error::unsupported("CHAN CHAM sur un MAILLAGE ailleurs qu'aux noeuds"));
    }
    args.keyword(&["NOEU"]);
    let subtype = args.word().unwrap_or_default();
    let used: std::collections::HashSet<_> = mesh.zones.iter().flat_map(|z| z.conn.iter().copied()).collect();
    let comps: Vec<_> =
        field.comps.iter().filter(|(_, values)| values.keys().any(|n| used.contains(n))).collect();
    if comps.is_empty() {
        return Err(Error::operand("le champ n'a aucune valeur sur les noeuds du maillage"));
    }
    let mut zones = Vec::new();
    for zone in mesh.filled() {
        let mut out = FieldZone::new(Rc::new(zone.clone()), Points::Nodes, zone.kind.nodes());
        for (name, values) in &comps {
            let data =
                zone.conn.iter().map(|n| values.get(n).copied()).collect::<Option<Vec<_>>>().ok_or_else(
                    || Error::operand(format!("composante {name} absente de noeuds du maillage")),
                )?;
            out.comps.push((name.clone(), data));
        }
        zones.push(out);
    }
    Ok(vec![Value::ElemField(Rc::new(ElemField { zones, subtype }))])
}

/// `ELIM geometry (geometry) (distance)`: merges near nodes in every object. The
/// notice only has this directive; scripts also assign it, to the first operand
/// once merged. The distance is a FLOTTANT: an ENTIER is left to the next operator,
/// as in `A ELIM B DROI 4 C`.
pub fn eliminate(it: &mut Interp, args: &mut Args) -> Out {
    chained(it, args, eliminate_alone)
}

fn eliminate_alone(it: &mut Interp, args: &mut Args) -> Out {
    let is_geometry = |i: &Item| matches!(i.value, Value::Mesh(_) | Value::Point(_));
    let given = args.items.iter().find(|i| is_geometry(i)).map(|i| i.value.clone());
    let points = args.items.iter().filter(|i| is_geometry(i)).all(|i| matches!(i.value, Value::Point(_)));
    let first = args.need_geometry()?;
    let second = args.geometry();
    let given_distance = args.items.iter().position(|i| matches!(i.value, Value::Real(_)));
    let distance = match given_distance.map(|at| args.remove(at)) {
        // Two points are one from now on, wherever they are.
        None if points && second.is_some() => f64::INFINITY,
        item => distance_or_density(it, item.as_ref().and_then(number))?,
    };
    gm::eliminate(&mut it.nodes, &first, second.as_deref(), distance)?;
    given.map(|g| g.canonical(&it.nodes)).into_iter().collect()
}

/// Applies a map to every POINT and MAILLAGE operand, in order.
fn move_all(it: &mut Interp, args: &mut Args, map: impl Fn([f64; 3]) -> [f64; 3]) -> Out {
    let items = args.take_all();
    if items.is_empty() {
        return Err(args.missing("POINT ou MAILLAGE"));
    }
    items
        .iter()
        .map(|item| match &item.value {
            Value::Point(p) => {
                let (xyz, density) = (map(it.nodes.xyz(*p)), it.nodes.density(*p));
                Ok(Value::Point(it.nodes.add(xyz, density)?))
            }
            Value::Mesh(m) => Ok(Value::Mesh(Rc::new(gm::transformed(&mut it.nodes, m, &map)?))),
            _ => Err(Error::unsupported(format!("deplacement de {}", item.describe()))),
        })
        .collect()
}

fn shift(it: &mut Interp, args: &mut Args, sign: f64) -> Out {
    // The vector is the last point given.
    let at = args
        .items
        .iter()
        .rposition(|i| matches!(i.value, Value::Point(_)))
        .ok_or_else(|| args.missing("POINT (vecteur)"))?;
    let Value::Point(v) = args.remove(at).value else {
        return Err(args.missing("POINT (vecteur)"));
    };
    let v = scale(it.nodes.xyz(v), sign);
    move_all(it, args, |p| add(p, v))
}

pub fn translate(it: &mut Interp, args: &mut Args) -> Out {
    shift(it, args, 1.0)
}

pub fn translate_back(it: &mut Interp, args: &mut Args) -> Out {
    shift(it, args, -1.0)
}

/// `GEO1 = GEO2 HOMO RAPP1 POIN1`: `O + k (P - O)` of each point. Several
/// objects, all meshes or all points, are moved at once and keep sharing their
/// nodes.
pub fn homothety(it: &mut Interp, args: &mut Args) -> Out {
    chained(it, args, |it, args| {
        let ratio = args.need_real()?;
        let at = args.items.iter().rposition(|i| matches!(i.value, Value::Point(_)));
        let centre = match at.map(|at| args.remove(at).value) {
            Some(Value::Point(p)) => it.nodes.xyz(p),
            _ => return Err(args.missing("POINT (centre)")),
        };
        let items = args.take_all();
        let points = items.iter().filter(|i| matches!(i.value, Value::Point(_))).count();
        let meshes = items.iter().filter(|i| matches!(i.value, Value::Mesh(_))).count();
        if items.is_empty() || (points != items.len() && meshes != items.len()) {
            let found: Vec<String> = items.iter().map(Item::describe).collect();
            return Err(Error::operand(format!(
                "HOMO : les objets doivent etre tous des MAILLAGE ou tous des POINT, on a : {}",
                found.join(", ")
            )));
        }
        let objects: Vec<Rc<Mesh>> =
            items.iter().filter_map(|i| crate::args::as_geometry(&i.value)).collect();
        let objects: Vec<&Mesh> = objects.iter().map(Rc::as_ref).collect();
        // A negative ratio reverses the space in odd dimensions.
        let mirrored = ratio < 0.0 && it.options.dim == 3;
        let images = gm::homothety(&mut it.nodes, &objects, centre, ratio, mirrored)?;
        Ok(images
            .into_iter()
            .map(|m| match points {
                0 => Value::Mesh(Rc::new(m)),
                _ => Value::Point(m.zones[0].conn[0]),
            })
            .collect())
    })
}

/// `TOUR`: rotation in degrees around a point, or an axis in 3D. The operands
/// after the operator are the angle and the centre or axis.
pub fn rotate(it: &mut Interp, args: &mut Args) -> Out {
    let angle = args.need_real()?;
    let (centre, axis) = rotation_axis(it, args)?;
    let map = gm::rotation(centre, axis, angle)?;
    move_all(it, args, map)
}

/// `BARY geometry`: its centre of gravity, a new point.
pub fn barycentre(it: &mut Interp, args: &mut Args) -> Out {
    let mesh = args.need_geometry()?;
    let centre = gm::centroid(&it.nodes, &mesh)?;
    let dim = it.options.dim;
    Ok(vec![it.new_point(&centre[..dim])?])
}

/// `PROJ geometry [direction] 'PLAN' p1 p2 p3 | 'DROI' p1 p2`
pub fn project_geometry(it: &mut Interp, args: &mut Args) -> Out {
    args.keyword(&["CYLI"]);
    let at = args
        .items
        .iter()
        .position(|i| i.as_word().is_some_and(|w| ["DROI", "PLAN"].contains(&short(w).as_str())))
        .ok_or_else(|| args.missing("MOT (DROIT ou PLAN)"))?;
    let plane = short(args.remove(at).as_word().unwrap_or_default()) == "PLAN";
    let mut points = Vec::new();
    for _ in 0..if plane { 3 } else { 2 } {
        match args.items.get(at).map(|i| &i.value) {
            Some(&Value::Point(p)) => points.push(it.nodes.xyz(p)),
            _ => return Err(Error::operand("PROJ : il manque un point du support")),
        }
        args.remove(at);
    }
    let target = if plane {
        gm::Target::Plane(points[0], points[1], points[2])
    } else {
        gm::Target::Line(points[0], points[1])
    };
    // What is left: the object, then the optional direction.
    let object = args.pop().ok_or_else(|| args.missing("MAILLAGE ou POINT"))?;
    let direction = args.point().map(|p| it.nodes.xyz(p));
    let map = gm::projection(target, direction)?;
    Ok(vec![match &object.value {
        Value::Point(p) => {
            let (xyz, density) = (map(it.nodes.xyz(*p))?, it.nodes.density(*p));
            Value::Point(it.nodes.add(xyz, density)?)
        }
        Value::Mesh(m) => Value::Mesh(Rc::new(gm::mapped(&mut it.nodes, m, |_, p| map(p))?)),
        _ => return Err(Error::operand(format!("PROJ refuse {}", object.describe()))),
    }])
}

/// Reads the displacement of a node in the current axes from `UX UY UZ` or `UR UZ`.
/// Every component of the field must be known at the node.
pub(super) fn displacement<'f>(
    it: &Interp,
    who: &'f str,
    field: &'f NodeField,
) -> Result<impl Fn(NodeId) -> Result<[f64; 3]> + use<'f>> {
    let names: &[(&str, usize)] =
        if field.comp("UR").is_some() { &[("UR", 0), ("UZ", 1)] } else { &[("UX", 0), ("UY", 1), ("UZ", 2)] };
    let used: Vec<_> = names.iter().filter_map(|&(n, axis)| Some((n, axis, field.comp(n)?))).collect();
    if used.is_empty() {
        return Err(Error::value(format!(
            "{who} : le CHPOINT ne contient aucun deplacement (UX UY UZ ou UR UZ)"
        )));
    }
    if used.iter().any(|(_, axis, _)| *axis >= it.options.dim) {
        return Err(Error::value(format!("{who} : composante de deplacement hors de la dimension courante")));
    }
    Ok(move |n| {
        let mut out = [0.0; 3];
        for (name, axis, values) in &used {
            out[*axis] = *values
                .get(&n)
                .ok_or_else(|| Error::value(format!("{who} : pas de valeur de {name} au noeud {}", n + 1)))?;
        }
        Ok(out)
    })
}

/// `DEDU mesh displacement [factor]`: the mesh moved by a nodal field.
pub fn deduce(it: &mut Interp, args: &mut Args) -> Out {
    let mesh = args.need_geometry()?;
    let field = args.need_node_field()?;
    let factor = args.real().unwrap_or(1.0);
    let by = displacement(it, "DEDU", &field)?;
    let moved = gm::mapped(&mut it.nodes, &mesh, |n, p| Ok(add(p, scale(by(n)?, factor))))?;
    mesh_value(moved)
}
