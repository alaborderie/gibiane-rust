use crate::topology::{area_vector, turns_back};
use crate::{mesh_error, polyline};
use gibiane_core::mesh::{MAX_NODES, add, connectivity, cross, dot, norm, scale, sub, unit};
use gibiane_core::{ElemKind, Mesh, NodeId, NodeStore, Result, Zone};
use std::rc::Rc;

/// Element family and colour requested by `OPTI`.
#[derive(Clone, Debug)]
pub struct Style {
    pub elem: Option<ElemKind>,
    pub color: String,
}

impl Style {
    fn quadratic(&self) -> bool {
        self.elem.is_some_and(ElemKind::is_quadratic)
    }

    fn line_kind(&self) -> ElemKind {
        if self.quadratic() { ElemKind::Seg3 } else { ElemKind::Seg2 }
    }

    fn triangles(&self) -> bool {
        matches!(self.elem, Some(ElemKind::Tri3 | ElemKind::Tri6 | ElemKind::Te10))
    }
}

/// How a length is cut: an element count, end densities, or both.
#[derive(Clone, Copy, Debug)]
pub struct Grading {
    /// Positive: equal sizes. Negative: that many, graded by the densities.
    pub count: Option<i64>,
    pub start: f64,
    pub end: f64,
}

impl Grading {
    pub fn count(n: i64) -> Self {
        Self { count: Some(n), start: 0.0, end: 0.0 }
    }

    /// Fractions of the length from 0 to 1, element ends only.
    pub(crate) fn fractions(&self, length: f64) -> Result<Vec<f64>> {
        let (n, graded) = match self.count {
            Some(0) => return Err(mesh_error("nombre d'elements nul")),
            Some(n) => (n.unsigned_abs() as usize, n < 0),
            None => (self.elements_for(length)?, true),
        };
        if n > MAX_NODES {
            return Err(mesh_error(format!("nombre d'elements excessif : {n}")));
        }
        if graded && !(self.start > 0.0 && self.end > 0.0) {
            return Err(mesh_error("densite nulle ou negative : donner OPTI DENS, DINI ou DFIN"));
        }
        let ratio = if graded && n > 1 { (self.end / self.start).powf(1.0 / (n - 1) as f64) } else { 1.0 };
        if (ratio - 1.0).abs() < 1e-12 {
            return Ok((0..=n).map(|i| i as f64 / n as f64).collect());
        }
        let total = ratio.powi(n as i32) - 1.0;
        let mut out: Vec<f64> = (0..=n).map(|i| (ratio.powi(i as i32) - 1.0) / total).collect();
        out[n] = 1.0;
        Ok(out)
    }

    /// Count whose geometric progression of sizes best fills the length.
    fn elements_for(&self, length: f64) -> Result<usize> {
        let (a, b) = (self.start, self.end);
        if !(a > 0.0 && b > 0.0) {
            return Err(mesh_error("densite nulle ou negative : donner OPTI DENS, DINI ou DFIN"));
        }
        let mean = if (a - b).abs() < 1e-9 * a { a } else { (b - a) / (b / a).ln() };
        Ok((length / mean).round().max(1.0) as usize)
    }
}

/// Node chain between `a` and `b`; `at` places a point at a fraction.
fn chain(
    nodes: &mut NodeStore,
    (a, b): (NodeId, NodeId),
    length: f64,
    grading: Grading,
    style: &Style,
    at: impl Fn(f64) -> [f64; 3],
) -> Result<Vec<NodeId>> {
    if length.is_nan() || length <= 0.0 {
        return Err(mesh_error("ligne de longueur nulle"));
    }
    let ends = grading.fractions(length)?;
    let per_elem = style.line_kind().nodes() - 1;
    nodes.reserve((ends.len() - 1) * per_elem - 1)?;
    let mut out = vec![a];
    for (i, pair) in ends.windows(2).enumerate() {
        let density = (pair[1] - pair[0]) * length;
        if style.quadratic() {
            out.push(nodes.add(at(0.5 * (pair[0] + pair[1])), density)?);
        }
        out.push(if i + 2 == ends.len() { b } else { nodes.add(at(pair[1]), density)? });
    }
    Ok(out)
}

pub(crate) fn line_mesh(chain: &[NodeId], style: &Style) -> Mesh {
    let kind = style.line_kind();
    let step = kind.nodes() - 1;
    let conn = (0..(chain.len() - 1) / step)
        .flat_map(|e| chain[e * step..=e * step + step].iter().copied())
        .collect::<Vec<_>>();
    // Stored as first, middle, last, which is also the order of SEG3.
    Mesh::single(Zone::new(kind, &style.color, conn))
}

/// `DROI`: straight segment.
pub fn line(nodes: &mut NodeStore, a: NodeId, b: NodeId, grading: Grading, style: &Style) -> Result<Mesh> {
    let (pa, pb) = (nodes.xyz(a), nodes.xyz(b));
    let length = nodes.distance(a, b);
    let chain = chain(nodes, (a, b), length, grading, style, |t| add(pa, scale(sub(pb, pa), t)))?;
    Ok(line_mesh(&chain, style))
}

/// `DROI` applied to an existing line: extends it to `b`, or closes it.
pub fn close_or_extend(
    nodes: &mut NodeStore,
    existing: &Mesh,
    b: Option<NodeId>,
    grading: Grading,
    style: &Style,
) -> Result<Mesh> {
    let chain = polyline(existing)?;
    let b = b.unwrap_or(chain[0]);
    let added = line(nodes, chain[chain.len() - 1], b, grading, style)?;
    Ok(existing.union(&added))
}

/// `CERC`: arc from `a` to `b` around `centre`, the short way round.
pub fn arc(
    nodes: &mut NodeStore,
    (a, centre, b): (NodeId, NodeId, NodeId),
    grading: Grading,
    style: &Style,
) -> Result<Mesh> {
    let c = nodes.xyz(centre);
    let (ra, rb) = (sub(nodes.xyz(a), c), sub(nodes.xyz(b), c));
    let radius = nodes.distance(centre, a);
    if (radius - nodes.distance(centre, b)).abs() > 1e-6 * radius {
        return Err(mesh_error("CERC : les deux points ne sont pas a egale distance du centre"));
    }
    let normal = cross(ra, rb);
    if dot(normal, normal).sqrt() <= 1e-9 * radius * radius {
        return Err(mesh_error("CERC : points alignes avec le centre, arc indetermine"));
    }
    let tangent = unit(cross(normal, ra))?;
    let angle = dot(tangent, rb).atan2(dot(unit(ra)?, rb));
    let chain = chain(nodes, (a, b), radius * angle, grading, style, |t| {
        let (sin, cos) = (t * angle).sin_cos();
        add(c, add(scale(ra, cos), scale(tangent, radius * sin)))
    })?;
    Ok(line_mesh(&chain, style))
}

/// Nodes of a structured patch, `rows[j][i]`.
pub(crate) struct Grid {
    rows: Vec<Vec<NodeId>>,
}

impl Grid {
    fn cells(&self, style: &Style) -> Result<Zone> {
        let step = if style.quadratic() { 2 } else { 1 };
        let (nj, ni) = (self.rows.len() - 1, self.rows[0].len() - 1);
        let kind = match (style.quadratic(), style.triangles()) {
            (false, false) => ElemKind::Qua4,
            (false, true) => ElemKind::Tri3,
            (true, false) => ElemKind::Qua8,
            (true, true) => ElemKind::Tri6,
        };
        let per_cell = if style.triangles() { 2 } else { 1 };
        let mut conn = connectivity(kind, (ni / step).saturating_mul(nj / step).saturating_mul(per_cell))?;
        for j in (0..nj).step_by(step) {
            for i in (0..ni).step_by(step) {
                let at = |di: usize, dj: usize| self.rows[j + dj][i + di];
                match (style.quadratic(), style.triangles()) {
                    (false, false) => conn.extend([at(0, 0), at(1, 0), at(1, 1), at(0, 1)]),
                    (false, true) => {
                        conn.extend([at(0, 0), at(1, 0), at(1, 1), at(0, 0), at(1, 1), at(0, 1)]);
                    }
                    (true, false) => conn.extend([
                        at(0, 0),
                        at(1, 0),
                        at(2, 0),
                        at(2, 1),
                        at(2, 2),
                        at(1, 2),
                        at(0, 2),
                        at(0, 1),
                    ]),
                    (true, true) => {
                        conn.extend([at(0, 0), at(1, 0), at(2, 0), at(2, 1), at(2, 2), at(1, 1)]);
                        conn.extend([at(0, 0), at(1, 1), at(2, 2), at(1, 2), at(0, 2), at(0, 1)]);
                    }
                }
            }
        }
        Ok(Zone::new(kind, &style.color, conn))
    }

    /// Surface with its four sides oriented as one contour.
    pub(crate) fn surface(&self, style: &Style) -> Result<Mesh> {
        let first = &self.rows[0];
        let last = &self.rows[self.rows.len() - 1];
        let column = |i: usize| self.rows.iter().map(|r| r[i]).collect::<Vec<_>>();
        let right = column(first.len() - 1);
        let mut left = column(0);
        left.reverse();
        let top: Vec<_> = last.iter().rev().copied().collect();
        Ok(Mesh {
            zones: vec![self.cells(style)?],
            sides: [first.clone(), right, top, left].iter().map(|c| Rc::new(line_mesh(c, style))).collect(),
        })
    }
}

/// A quadratic patch leaves the centre of each QUA8 without a node.
fn needs_node(style: &Style, i: usize, j: usize) -> bool {
    !style.quadratic() || style.triangles() || i.is_multiple_of(2) || j.is_multiple_of(2)
}

/// Nodes a patch creates in a `columns` by `rows` block of new grid positions
/// spanning `cells` elements: all of them, less one per QUA8 centre.
fn patch_new_nodes(style: &Style, (columns, rows): (usize, usize), cells: (usize, usize)) -> usize {
    let centres = if style.quadratic() && !style.triangles() { cells.0.saturating_mul(cells.1) } else { 0 };
    columns.saturating_mul(rows).saturating_sub(centres)
}

/// Checks that a side was meshed with the family now requested.
pub(crate) fn side_chain(side: &Mesh, style: &Style) -> Result<Vec<NodeId>> {
    if side.zones.iter().any(|z| z.kind != style.line_kind()) {
        return Err(mesh_error(format!(
            "cote non compose de {} alors que OPTI ELEM l'exige",
            style.line_kind().name()
        )));
    }
    polyline(side)
}

/// `DALL`: structured patch inside four sides.
pub fn surface(nodes: &mut NodeStore, sides: [&Mesh; 4], style: &Style) -> Result<Mesh> {
    let mut chains = Vec::with_capacity(4);
    for side in sides {
        chains.push(side_chain(side, style)?);
    }
    orient_contour(&mut chains)?;
    let (ni, nj) = (chains[0].len(), chains[1].len());
    if chains[2].len() != ni || chains[3].len() != nj {
        return Err(gibiane_core::Error::unsupported(
            "DALL avec des cotes opposes de nombres d'elements differents",
        ));
    }
    nodes.reserve(patch_new_nodes(style, (ni - 2, nj - 2), (ni / 2, nj / 2)))?;
    chains[2].reverse();
    chains[3].reverse();
    let (bottom, right, top, left) = (&chains[0], &chains[1], &chains[2], &chains[3]);
    let along = |a: &[NodeId], b: &[NodeId]| -> Vec<f64> {
        let (x, y) = (curvilinear(nodes, a), curvilinear(nodes, b));
        x.iter().zip(&y).map(|(p, q)| 0.5 * (p + q)).collect()
    };
    let (u, v) = (along(bottom, top), along(left, right));
    let mut rows = vec![bottom.clone()];
    for j in 1..nj - 1 {
        let mut row = vec![left[j]];
        for i in 1..ni - 1 {
            row.push(if needs_node(style, i, j) {
                let p = |id: NodeId| nodes.xyz(id);
                let (s, t) = (u[i], v[j]);
                let edges = add(
                    add(scale(p(bottom[i]), 1.0 - t), scale(p(top[i]), t)),
                    add(scale(p(left[j]), 1.0 - s), scale(p(right[j]), s)),
                );
                let corners = add(
                    add(scale(p(bottom[0]), (1.0 - s) * (1.0 - t)), scale(p(bottom[ni - 1]), s * (1.0 - t))),
                    add(scale(p(top[0]), (1.0 - s) * t), scale(p(top[ni - 1]), s * t)),
                );
                let density = 0.5 * (nodes.density(bottom[i]) + nodes.density(left[j]));
                nodes.add(sub(edges, corners), density)?
            } else {
                left[j]
            });
        }
        row.push(right[j]);
        rows.push(row);
    }
    rows.push(top.clone());
    Grid { rows }.surface(style)
}

/// Reverses sides where needed so that each one starts where the last ended.
fn orient_contour(chains: &mut [Vec<NodeId>]) -> Result<()> {
    let ends = |c: &[NodeId]| (c[0], c[c.len() - 1]);
    let (second_start, second_end) = ends(&chains[1]);
    if ![second_start, second_end].contains(&ends(&chains[0]).1) {
        chains[0].reverse();
    }
    for k in 1..chains.len() {
        let from = ends(&chains[k - 1]).1;
        if chains[k][0] != from {
            chains[k].reverse();
        }
        if chains[k][0] != from {
            return Err(mesh_error(format!(
                "contour ouvert : le cote {} ne part pas de l'extremite du precedent",
                k + 1
            )));
        }
    }
    if ends(&chains[chains.len() - 1]).1 != chains[0][0] {
        return Err(mesh_error("contour non ferme"));
    }
    Ok(())
}

/// Normalised arc length at each node of a chain.
fn curvilinear(nodes: &NodeStore, chain: &[NodeId]) -> Vec<f64> {
    let mut s = vec![0.0];
    for p in chain.windows(2) {
        s.push(s[s.len() - 1] + nodes.distance(p[0], p[1]));
    }
    let total = s[s.len() - 1];
    s.iter().map(|x| x / total).collect()
}

/// Sweeps a chain through `layers` positions given by `at(node, fraction)`.
pub(crate) fn sweep(
    nodes: &mut NodeStore,
    base: &[NodeId],
    last: Option<&[NodeId]>,
    fractions: &[f64],
    style: &Style,
    at: impl Fn(usize, f64) -> Result<[f64; 3]>,
) -> Result<Grid> {
    let per_layer = if style.quadratic() { 2 } else { 1 };
    let layers = (fractions.len() - 1) * per_layer - usize::from(last.is_some());
    nodes.reserve(patch_new_nodes(style, (base.len(), layers), (base.len() / 2, fractions.len() - 1)))?;
    let mut stops = vec![0.0];
    for pair in fractions.windows(2) {
        if style.quadratic() {
            stops.push(0.5 * (pair[0] + pair[1]));
        }
        stops.push(pair[1]);
    }
    let mut rows = vec![base.to_vec()];
    for (j, &t) in stops.iter().enumerate().skip(1) {
        if let (Some(last), true) = (last, j + 1 == stops.len()) {
            rows.push(last.to_vec());
            continue;
        }
        let row = base
            .iter()
            .enumerate()
            .map(|(i, &n)| {
                if needs_node(style, i, j) {
                    let density = nodes.density(n);
                    nodes.add(at(i, t)?, density)
                } else {
                    Ok(n)
                }
            })
            .collect::<Result<_>>()?;
        rows.push(row);
    }
    Ok(Grid { rows })
}

/// `TRAN`: surface swept by a line. A surface is continued from its third side.
pub fn translate_line(
    nodes: &mut NodeStore,
    base: &Mesh,
    vector: [f64; 3],
    grading: Grading,
    style: &Style,
) -> Result<Mesh> {
    if base.zones.iter().any(|z| z.kind.dim() == 2) {
        let side = base.sides.get(2).ok_or_else(|| mesh_error("TRAN : cette surface n'a pas de cote 3"))?;
        let added = translate_line(nodes, &crate::reverse(side), vector, grading, style)?;
        let mut out = base.union(&added);
        out.sides = vec![base.sides[0].clone(), added.sides[2].clone()];
        out.sides.insert(1, added.sides[1].clone());
        out.sides.push(added.sides[3].clone());
        return Ok(out);
    }
    let chain = side_chain(base, style)?;
    let length = dot(vector, vector).sqrt();
    if length == 0.0 {
        return Err(mesh_error("vecteur de translation nul"));
    }
    let fractions = grading.fractions(length)?;
    let start: Vec<_> = chain.iter().map(|&n| nodes.xyz(n)).collect();
    let grid = sweep(nodes, &chain, None, &fractions, style, |i, t| Ok(add(start[i], scale(vector, t))))?;
    grid.surface(style)
}

/// Refuses the surface that crossed or coincident lines give: its elements have no
/// area, lose a side or turn back on themselves. On a flat surface they must also
/// all turn the same way.
pub(crate) fn check_unfolded(
    nodes: &NodeStore,
    operator: &str,
    kind: ElemKind,
    conn: &[NodeId],
) -> Result<()> {
    let elements: Vec<Vec<[f64; 3]>> = conn
        .chunks_exact(kind.nodes())
        .map(|e| e.iter().map(|&n| sub(nodes.xyz(n), nodes.xyz(e[0]))).collect())
        .collect();
    let areas: Vec<[f64; 3]> = elements.iter().map(|at| area_vector(at)).collect();
    let size = elements.iter().flatten().fold(0.0, |m: f64, &p| m.max(dot(p, p)));
    let corners = kind.corners();
    let loses_a_side = |at: &[[f64; 3]]| {
        corners
            .iter()
            .zip(corners.iter().cycle().skip(1))
            .any(|(&i, &j)| norm(sub(at[i], at[j])).powi(2) <= 1e-24 * size)
    };
    let flat = areas.iter().all(|&a| norm(cross(a, areas[0])) <= 1e-9 * norm(a) * norm(areas[0]));
    let wrong = elements.iter().zip(&areas).any(|(at, &area)| {
        norm(area) <= 1e-12 * size
            || loses_a_side(at)
            || (flat && dot(area, areas[0]) < 0.0)
            || turns_back(kind, at, area)
    });
    if wrong {
        return Err(mesh_error(format!(
            "{operator} : elements plats ou retournes, les deux lignes se touchent, se croisent ou sont de \
             sens opposes (INVE)"
        )));
    }
    Ok(())
}

/// `REGL`: ruled surface between two lines with the same number of nodes.
pub fn ruled(nodes: &mut NodeStore, a: &Mesh, b: &Mesh, grading: Grading, style: &Style) -> Result<Mesh> {
    let (ca, cb) = (side_chain(a, style)?, side_chain(b, style)?);
    if ca.len() != cb.len() {
        return Err(mesh_error("REGL : les deux lignes n'ont pas le meme nombre de noeuds"));
    }
    let xyz = |c: &[NodeId]| c.iter().map(|&n| nodes.xyz(n)).collect::<Vec<_>>();
    let (pa, pb) = (xyz(&ca), xyz(&cb));
    let fractions = grading.fractions(nodes.distance(ca[0], cb[0]))?;
    let grid =
        sweep(nodes, &ca, Some(&cb), &fractions, style, |i, t| Ok(add(pa[i], scale(sub(pb[i], pa[i]), t))))?;
    let out = grid.surface(style)?;
    check_unfolded(nodes, "REGL", out.zones[0].kind, &out.zones[0].conn)?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A 1200 x 1200 QUA8 patch holds 3 n^2 + 4 n + 1 nodes and fits the session;
    /// counting its cell centres (5 762 400) used to reject it.
    #[test]
    fn large_qua8_patch_counts_no_cell_centres() {
        let style = Style { elem: Some(ElemKind::Qua8), color: "DEFA".into() };
        let n = 1200;
        let side = 2 * n + 1;
        let swept = patch_new_nodes(&style, (side, 2 * n), (n, n));
        assert_eq!(side + swept, 3 * n * n + 4 * n + 1);
        assert!(side + swept <= MAX_NODES);
        let inside = patch_new_nodes(&style, (side - 2, side - 2), (n, n));
        assert_eq!(4 * 2 * n + inside, 3 * n * n + 4 * n + 1);
    }
}
