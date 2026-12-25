//! `PAVE`: hexahedra filling the box bounded by six structured quadrilateral
//! faces, by transfinite (Gordon-Hall) interpolation of their nodes.

use crate::overlap::{OverlapResult, overlaps_itself};
use crate::topology::SolidCheck;
use crate::{mesh_error, reverse};
use gibiane_core::mesh::{add, connectivity, scale, sub};
use gibiane_core::{ElemKind, Error, Mesh, NodeId, NodeStore, Result, Zone};
use std::collections::{HashMap, HashSet};

/// Nodes of a structured face, `(nu + 1) x (nv + 1)` lattice points. A QUA8 face
/// has its middles on the odd points and nothing at the centre of a cell.
struct Face {
    nu: usize,
    nv: usize,
    at: Vec<Option<NodeId>>,
}

impl Face {
    fn get(&self, u: usize, v: usize) -> Option<NodeId> {
        self.at[v * (self.nu + 1) + u]
    }

    fn corners(&self) -> [NodeId; 4] {
        // The four corners of a lattice always hold a node.
        [(0, 0), (self.nu, 0), (self.nu, self.nv), (0, self.nv)].map(|(u, v)| self.get(u, v).unwrap_or(0))
    }

    /// The face seen with `origin` at (0, 0), `first` ending its first axis and
    /// `second` its second one. The three must be corners, the last two the
    /// neighbours of the first.
    fn turned(&self, origin: NodeId, first: NodeId, second: NodeId) -> Result<Self> {
        let places: [[isize; 2]; 4] = {
            let (u, v) = (self.nu as isize, self.nv as isize);
            [[0, 0], [u, 0], [u, v], [0, v]]
        };
        let corners = self.corners();
        let place = |n: NodeId| {
            corners
                .iter()
                .position(|&c| c == n)
                .map(|i| places[i])
                .ok_or_else(|| mesh_error("PAVE : les aretes des faces ne se correspondent pas"))
        };
        let (o, a, b) = (place(origin)?, place(first)?, place(second)?);
        let axis = |to: [isize; 2]| {
            let d = [to[0] - o[0], to[1] - o[1]];
            if d[0] != 0 && d[1] != 0 {
                return Err(mesh_error("PAVE : deux coins voisins sont en diagonale sur une face"));
            }
            Ok(([d[0].signum(), d[1].signum()], (d[0] + d[1]).unsigned_abs()))
        };
        let ((du, nu), (dv, nv)) = (axis(a)?, axis(b)?);
        let mut at = Vec::with_capacity(self.at.len());
        for v in 0..=nv as isize {
            for u in 0..=nu as isize {
                let p = [o[0] + u * du[0] + v * dv[0], o[1] + u * du[1] + v * dv[1]];
                at.push(self.get(p[0] as usize, p[1] as usize));
            }
        }
        Ok(Self { nu, nv, at })
    }
}

/// Corners of a quadrilateral and the middles of its sides, `middle[i]` between
/// corner `i` and the next one.
#[derive(Clone, Copy, PartialEq, Eq)]
struct Quad {
    corner: [NodeId; 4],
    middle: [Option<NodeId>; 4],
}

impl Quad {
    /// Turned (and mirrored) so that `a` stands at corner `ka` and `b` at `kb`.
    fn placed(&self, (ka, a): (usize, NodeId), (kb, b): (usize, NodeId)) -> Option<Self> {
        for start in 0..4 {
            for step in [1usize, 3] {
                let at = |k: usize| (start + step * k) % 4;
                if self.corner[at(ka)] == a && self.corner[at(kb)] == b {
                    let middle = |k: usize| self.middle[if step == 1 { at(k) } else { at((k + 1) % 4) }];
                    return Some(Self {
                        corner: std::array::from_fn(|k| self.corner[at(k)]),
                        middle: std::array::from_fn(middle),
                    });
                }
            }
        }
        None
    }
}

/// The lattice of a face made of `QUA4` or `QUA8` in a structured pattern.
fn lattice(face: &Mesh, step: usize) -> Result<Face> {
    let bad = || mesh_error("PAVE : une face n'est pas une grille structuree de quadrilateres");
    let kind = if step == 1 { ElemKind::Qua4 } else { ElemKind::Qua8 };
    let mut quads = Vec::new();
    for zone in face.filled() {
        if zone.kind != kind {
            return Err(mesh_error("PAVE : les six faces doivent etre toutes en QUA4 ou toutes en QUA8"));
        }
        for e in zone.elements() {
            let corner = std::array::from_fn(|i| e[i * step]);
            let middle = std::array::from_fn(|i| (step == 2).then(|| e[2 * i + 1]));
            quads.push(Quad { corner, middle });
        }
    }
    if quads.is_empty() {
        return Err(bad());
    }
    let ends = |a: NodeId, b: NodeId| (a.min(b), a.max(b));
    let mut sides: HashMap<(NodeId, NodeId), Vec<usize>> = HashMap::new();
    let mut uses: HashMap<NodeId, usize> = HashMap::new();
    for (e, q) in quads.iter().enumerate() {
        for i in 0..4 {
            sides.entry(ends(q.corner[i], q.corner[(i + 1) % 4])).or_default().push(e);
            *uses.entry(q.corner[i]).or_default() += 1;
        }
    }
    if sides.values().any(|s| s.len() > 2) || uses.values().filter(|&&n| n == 1).count() != 4 {
        return Err(bad());
    }
    // Start from the first corner of the face that a single quadrilateral uses.
    let (first, start) = quads
        .iter()
        .enumerate()
        .find_map(|(e, q)| (0..4).find(|&i| uses[&q.corner[i]] == 1).map(|i| (e, i)))
        .ok_or_else(bad)?;
    let from = quads[first];
    let begun = from.placed((0, from.corner[start]), (1, from.corner[(start + 1) % 4])).ok_or_else(bad)?;
    let mut placed: Vec<Option<([isize; 2], Quad)>> = vec![None; quads.len()];
    placed[first] = Some(([0, 0], begun));
    let mut queue = vec![first];
    // Side of a placed quadrilateral, step to the neighbour, and the corners that
    // the neighbour takes on the shared side.
    const MOVES: [([usize; 2], [isize; 2], [usize; 2]); 4] = [
        ([1, 2], [1, 0], [0, 3]),
        ([0, 3], [-1, 0], [1, 2]),
        ([3, 2], [0, 1], [0, 1]),
        ([0, 1], [0, -1], [3, 2]),
    ];
    while let Some(e) = queue.pop() {
        let (at, q) = placed[e].ok_or_else(bad)?;
        for (side, shift, to) in MOVES {
            let (a, b) = (q.corner[side[0]], q.corner[side[1]]);
            let Some(&other) = sides[&ends(a, b)].iter().find(|&&o| o != e) else {
                continue;
            };
            let next = quads[other].placed((to[0], a), (to[1], b)).ok_or_else(bad)?;
            let there = [at[0] + shift[0], at[1] + shift[1]];
            match placed[other] {
                Some((known, quad)) if known == there && quad == next => {}
                Some(_) => return Err(bad()),
                None => {
                    placed[other] = Some((there, next));
                    queue.push(other);
                }
            }
        }
    }
    let placed: Vec<_> = placed.into_iter().collect::<Option<_>>().ok_or_else(bad)?;
    let low: [isize; 2] = std::array::from_fn(|a| placed.iter().map(|p| p.0[a]).min().unwrap_or(0));
    let high: [isize; 2] = std::array::from_fn(|a| placed.iter().map(|p| p.0[a]).max().unwrap_or(0));
    let cells: [usize; 2] = std::array::from_fn(|a| (high[a] - low[a]) as usize + 1);
    if cells[0].saturating_mul(cells[1]) != placed.len() {
        return Err(bad());
    }
    if placed.iter().map(|p| p.0).collect::<HashSet<_>>().len() != placed.len() {
        return Err(bad());
    }
    let (nu, nv) = (cells[0] * step, cells[1] * step);
    let mut at: Vec<Option<NodeId>> = vec![None; (nu + 1) * (nv + 1)];
    let mut set = |u: usize, v: usize, node: NodeId| match at[v * (nu + 1) + u].replace(node) {
        Some(before) if before != node => Err(bad()),
        _ => Ok(()),
    };
    for (cell, q) in &placed {
        let u = (cell[0] - low[0]) as usize * step;
        let v = (cell[1] - low[1]) as usize * step;
        let corners = [(0, 0), (step, 0), (step, step), (0, step)];
        for (k, &(du, dv)) in corners.iter().enumerate() {
            set(u + du, v + dv, q.corner[k])?;
        }
        for (k, &(du, dv)) in [(1, 0), (2, 1), (1, 2), (0, 1)].iter().enumerate() {
            if let Some(node) = q.middle[k] {
                set(u + du, v + dv, node)?;
            }
        }
    }
    let nodes: Vec<NodeId> = at.iter().flatten().copied().collect();
    if nodes.iter().collect::<HashSet<_>>().len() != nodes.len() {
        return Err(bad());
    }
    Ok(Face { nu, nv, at })
}

/// `PAVE`: `faces` are three pairs of opposite faces, in the order of the
/// operands. They must share the nodes of their common edges.
pub fn pave(nodes: &mut NodeStore, faces: [&Mesh; 6], color: &str) -> Result<Mesh> {
    let step = if faces[0].filled().any(|z| z.kind == ElemKind::Qua8) { 2 } else { 1 };
    let mut raw = Vec::with_capacity(6);
    for face in faces {
        raw.push(lattice(face, step)?);
    }
    // Corner (x, y, z) of the box lies on face 5 or 6, 3 or 4, and 1 or 2.
    let mut corner = [[[0; 2]; 2]; 2];
    let mut seen = HashSet::new();
    let sets: Vec<[NodeId; 4]> = raw.iter().map(Face::corners).collect();
    for (x, side) in sets[4..6].iter().enumerate() {
        for (y, front) in sets[2..4].iter().enumerate() {
            for (z, floor) in sets[0..2].iter().enumerate() {
                let mut common = floor.iter().filter(|n| front.contains(n) && side.contains(n));
                match (common.next(), common.next()) {
                    (Some(&n), None) if seen.insert(n) => corner[x][y][z] = n,
                    _ => {
                        return Err(mesh_error(
                            "PAVE : les faces ne ferment pas une boite (les faces opposees se suivent : 1-2, 3-4, \
                             5-6, et les aretes communes ont les memes noeuds, voir ELIM)",
                        ));
                    }
                }
            }
        }
    }
    let c = |x: usize, y: usize, z: usize| corner[x][y][z];
    // Faces 1-2 run in (x, y), 3-4 in (x, z) and 5-6 in (y, z).
    // For each face, the corners at its origin and at the end of each axis.
    let frames = [
        [c(0, 0, 0), c(1, 0, 0), c(0, 1, 0)],
        [c(0, 0, 1), c(1, 0, 1), c(0, 1, 1)],
        [c(0, 0, 0), c(1, 0, 0), c(0, 0, 1)],
        [c(0, 1, 0), c(1, 1, 0), c(0, 1, 1)],
        [c(0, 0, 0), c(0, 1, 0), c(0, 0, 1)],
        [c(1, 0, 0), c(1, 1, 0), c(1, 0, 1)],
    ];
    let mut turned = Vec::with_capacity(6);
    for (face, [origin, first, second]) in raw.iter().zip(frames) {
        turned.push(face.turned(origin, first, second)?);
    }
    let (l, m, n) = (turned[0].nu, turned[0].nv, turned[2].nv);
    let sizes = [(l, m), (l, m), (l, n), (l, n), (m, n), (m, n)];
    if turned.iter().zip(sizes).any(|(f, (u, v))| (f.nu, f.nv) != (u, v)) {
        return Err(mesh_error("PAVE : les faces opposees ou voisines n'ont pas le meme nombre d'elements"));
    }

    // Lattice of the box; its surface takes the nodes of the faces.
    let count = [l + 1, m + 1, n + 1];
    let total = count[0]
        .checked_mul(count[1])
        .and_then(|a| a.checked_mul(count[2]))
        .filter(|&t| t <= gibiane_core::mesh::MAX_NODES)
        .ok_or_else(|| mesh_error("PAVE : trop de noeuds"))?;
    let index = |i: usize, j: usize, k: usize| (k * count[1] + j) * count[0] + i;
    let mut grid: Vec<Option<NodeId>> = vec![None; total];
    for (number, face) in turned.iter().enumerate() {
        for v in 0..=face.nv {
            for u in 0..=face.nu {
                let Some(node) = face.get(u, v) else { continue };
                let side = number % 2;
                let at = match number / 2 {
                    0 => index(u, v, side * n),
                    1 => index(u, side * m, v),
                    _ => index(side * l, u, v),
                };
                if grid[at].replace(node).is_some_and(|before| before != node) {
                    return Err(mesh_error(
                        "PAVE : les aretes communes n'ont pas les memes noeuds (voir ELIM)",
                    ));
                }
            }
        }
    }
    let distinct: Vec<NodeId> = grid.iter().flatten().copied().collect();
    if distinct.iter().collect::<HashSet<_>>().len() != distinct.len() {
        return Err(mesh_error("PAVE : un meme noeud occupe deux places de la surface de la boite"));
    }

    // Parameters: the normalised lengths along the four edges of each direction.
    let xyz =
        |grid: &[Option<NodeId>], nodes: &NodeStore, i, j, k| nodes.xyz(grid[index(i, j, k)].unwrap_or(0));
    let mut params: [Vec<f64>; 3] = Default::default();
    for (axis, out) in params.iter_mut().enumerate() {
        let length = count[axis] - 1;
        let mut sum = vec![0.0; count[axis]];
        let (other, third) = ([1, 0, 0][axis], [2, 2, 1][axis]);
        for a in [0, count[other] - 1] {
            for b in [0, count[third] - 1] {
                let mut s = vec![0.0];
                let mut previous = None;
                for t in 0..=length {
                    let mut p = [0; 3];
                    (p[axis], p[other], p[third]) = (t, a, b);
                    let here = xyz(&grid, nodes, p[0], p[1], p[2]);
                    if let Some(before) = previous {
                        let d = sub(here, before);
                        s.push(s[t - 1] + gibiane_core::mesh::norm(d));
                    }
                    previous = Some(here);
                }
                let total = s[length];
                if total.is_nan() || total <= 0.0 {
                    return Err(mesh_error("PAVE : une arete de longueur nulle"));
                }
                sum.iter_mut().zip(&s).for_each(|(acc, v)| *acc += 0.25 * v / total);
            }
        }
        *out = sum;
    }

    // Lattice points of a quadratic box with two odd indices are face or cell
    // centres and hold no node.
    let needed =
        |i: usize, j: usize, k: usize| step == 1 || [i, j, k].iter().filter(|v| *v % 2 == 1).count() < 2;
    let inner = |i: usize, j: usize, k: usize| i > 0 && i < l && j > 0 && j < m && k > 0 && k < n;
    let new = (0..=n)
        .flat_map(|k| (0..=m).flat_map(move |j| (0..=l).map(move |i| (i, j, k))))
        .filter(|&(i, j, k)| inner(i, j, k) && needed(i, j, k))
        .count();
    nodes.reserve(new)?;
    for k in 1..n {
        for j in 1..m {
            for i in 1..l {
                if !needed(i, j, k) {
                    continue;
                }
                let p = [params[0][i], params[1][j], params[2][k]];
                let ends = [[0, l], [0, m], [0, n]];
                let at = [i, j, k];
                let mut sum = [0.0; 3];
                // Boolean sum: faces (one index fixed), minus edges (two), plus
                // corners (three).
                for fixed in 1u8..8 {
                    let axes: Vec<usize> = (0..3).filter(|a| fixed & (1 << a) != 0).collect();
                    let sign = if axes.len() == 2 { -1.0 } else { 1.0 };
                    for choice in 0..1usize << axes.len() {
                        let mut q = at;
                        let mut weight = sign;
                        for (bit, &a) in axes.iter().enumerate() {
                            let high = choice >> bit & 1;
                            q[a] = ends[a][high];
                            weight *= if high == 1 { p[a] } else { 1.0 - p[a] };
                        }
                        sum = add(sum, scale(xyz(&grid, nodes, q[0], q[1], q[2]), weight));
                    }
                }
                let around = [(i, j, 0), (i, j, n), (i, 0, k), (i, m, k), (0, j, k), (l, j, k)];
                let density = around
                    .iter()
                    .map(|&(a, b, c)| nodes.density(grid[index(a, b, c)].unwrap_or(0)))
                    .sum::<f64>()
                    / 6.0;
                grid[index(i, j, k)] = Some(nodes.add(sum, density)?);
            }
        }
    }

    let kind = if step == 1 { ElemKind::Cub8 } else { ElemKind::Cu20 };
    // Nodes of one cell, in units of the lattice.
    let layout: &[[usize; 3]] = if step == 1 {
        &[[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
    } else {
        &[
            [0, 0, 0],
            [1, 0, 0],
            [2, 0, 0],
            [2, 1, 0],
            [2, 2, 0],
            [1, 2, 0],
            [0, 2, 0],
            [0, 1, 0],
            [0, 0, 1],
            [2, 0, 1],
            [2, 2, 1],
            [0, 2, 1],
            [0, 0, 2],
            [1, 0, 2],
            [2, 0, 2],
            [2, 1, 2],
            [2, 2, 2],
            [1, 2, 2],
            [0, 2, 2],
            [0, 1, 2],
        ]
    };
    let mut conn = connectivity(kind, (l / step) * (m / step) * (n / step))?;
    for k in (0..n).step_by(step) {
        for j in (0..m).step_by(step) {
            for i in (0..l).step_by(step) {
                for d in layout {
                    let node = grid[index(i + d[0], j + d[1], k + d[2])];
                    conn.push(node.ok_or_else(|| mesh_error("PAVE : noeud manquant"))?);
                }
            }
        }
    }
    let check = SolidCheck::new(kind);
    let mut sign = 0.0;
    for element in conn.chunks_exact(kind.nodes()) {
        let points: Vec<_> = element.iter().map(|&n| nodes.xyz(n)).collect();
        match check.sign(&points) {
            Some(s) if sign == 0.0 || s == sign => sign = s,
            _ => return Err(mesh_error("PAVE : elements retournes, plats ou emmeles")),
        }
    }
    let mesh = Mesh::single(Zone::new(kind, color, conn));
    let mesh = if sign < 0.0 { reverse(&mesh) } else { mesh };
    check_overlap(nodes, &mesh, [l / step, m / step, n / step])?;
    Ok(mesh)
}

/// With a Jacobian of one sign everywhere, cells cover a point as many times as the
/// surface of the box winds around it: two of them overlap only where that surface
/// crosses or covers itself, and then two of those that carry it do.
fn check_overlap(nodes: &NodeStore, mesh: &Mesh, cells: [usize; 3]) -> Result<()> {
    let [l, m, n] = cells;
    let outer: Vec<usize> = (0..l * m * n)
        .filter(|&e| {
            let at = [e % l, e / l % m, e / (l * m)];
            (0..3).any(|a| at[a] == 0 || at[a] + 1 == cells[a])
        })
        .collect();
    // Flat cells may overlap as well: every pair is looked at.
    match overlaps_itself(nodes, mesh, &outer, &vec![true; l * m * n], None)? {
        OverlapResult::Disjoint => Ok(()),
        OverlapResult::Overlap => Err(mesh_error("PAVE : des elements se recouvrent, la boite se recoupe")),
        OverlapResult::Inconclusive => Err(Error::unsupported(
            "PAVE : impossible de verifier que les elements ne se recouvrent pas, a decouper autrement",
        )),
    }
}
