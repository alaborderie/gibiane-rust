//! `VOLU` of a closed surface: tetrahedra filling the inside of a single envelope.
//!
//! The surface nodes and triangles are kept as they are; only interior nodes are
//! added. The part still to fill is a front of oriented triangles, from which
//! tetrahedra are taken off one at a time, or all at once by joining the front to
//! one point that sees every triangle of it from inside.
//!
//! Correctness does not rest on the choices made along the way: a set of tetrahedra
//! of positive volume whose boundary, as a sum of oriented triangles, is the
//! envelope covers each point inside it exactly once and no point outside it.
//! [`check`] proves both facts on the result, so a bad choice can only end in a
//! refusal, never in an overlapping or incomplete mesh.

use crate::overlap::{OverlapResult, overlaps_itself};
use crate::topology::SolidCheck;
use crate::{change_kind, mesh_error};
use gibiane_core::mesh::{add, connectivity, cross, dot, norm, scale, sub};
use gibiane_core::{ElemKind, Error, Mesh, NodeId, NodeStore, Result, Zone};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};

/// Most triangles of an envelope (a quadrangle counts for two).
const MAX_FACES: usize = 5_000;

/// Least quality of the tetrahedra for a whole part to be closed on one point
/// before the front has to.
const WELL_SEEN: f64 = 0.2;

/// Spacing of the interior lattice in mean edges of the surface, least distance of
/// its points to the surface in spacings, and whether the newest faces go first.
const ATTEMPTS: [(f64, f64, bool); 7] = [
    (1.0, 0.6, false),
    (0.7, 0.5, false),
    (0.5, 0.4, false),
    (1.0, 0.3, true),
    (1.5, 0.6, false),
    (0.6, 0.3, true),
    (0.35, 0.5, false),
];

/// Most cells of the lattice that seeds the interior.
const MAX_LATTICE: usize = 8_000;

type V = [f64; 3];
type Tri = [usize; 3];
type Tet = [usize; 4];

/// Fills the inside of the closed surface `surface` with TET4, or with TE10 when
/// `quadratic` is set.
pub fn fill(nodes: &mut NodeStore, surface: &Mesh, quadratic: bool, color: &str) -> Result<Mesh> {
    let mut envelope = Envelope::read(nodes, surface)?;
    envelope.validate()?;
    let front = envelope.front()?;
    let known = envelope.points.len();
    let mut tets = envelope.attempts(&front)?;
    check(&envelope.points, &front, &tets)?;
    envelope.compact(known, &mut tets);
    nodes.reserve(envelope.points.len() - known)?;
    let density = envelope.ids.iter().map(|&n| nodes.density(n)).sum::<f64>() / envelope.ids.len() as f64;
    let mut ids = envelope.ids.clone();
    for &p in &envelope.points[known..] {
        ids.push(nodes.add(add(envelope.origin, p), density)?);
    }
    let mut conn = connectivity(ElemKind::Tet4, tets.len())?;
    conn.extend(tets.iter().flat_map(|t| t.map(|i| ids[i])));
    let out = Mesh::single(Zone::new(ElemKind::Tet4, color, conn));
    if !quadratic {
        return Ok(out);
    }
    // The middles of a TRI6 envelope are those of the edges they stand on.
    let curved = surface.filled().all(|z| z.kind == ElemKind::Tri6);
    let known = if curved { surface.union(&out) } else { out };
    let mut raised = change_kind(nodes, &known, "QUAD")?;
    raised.zones.retain(|z| z.kind == ElemKind::Te10);
    raised.sides.clear();
    if curved {
        envelope.check_curved(nodes, &raised)?;
    }
    Ok(raised)
}

struct Envelope {
    origin: V,
    /// Session node of each of the first points.
    ids: Vec<NodeId>,
    /// Coordinates from `origin`: the surface nodes, then the interior ones.
    points: Vec<V>,
    /// Triangles of the surface, as given: not yet oriented.
    triangles: Vec<Tri>,
    /// Extent of the surface.
    size: f64,
    /// Lengths below this are rounding.
    eps: f64,
    /// Spacing of the floating-point numbers at the farthest coordinate.
    quantum: f64,
    /// Tetrahedra found not to lie in what is left to fill, which only shrinks.
    rejected: HashSet<Tet>,
    /// Interior points no tetrahedron has taken yet, in what is left to fill.
    pool: Vec<usize>,
}

fn det(p: &[V], [a, b, c]: Tri, d: V) -> f64 {
    dot(cross(sub(p[b], p[a]), sub(p[c], p[a])), sub(d, p[a]))
}

fn normal(p: &[V], [a, b, c]: Tri) -> V {
    cross(sub(p[b], p[a]), sub(p[c], p[a]))
}

fn sorted(mut t: Tri) -> Tri {
    t.sort_unstable();
    t
}

/// The same triangle with the same orientation, written from its least vertex.
fn turned([a, b, c]: Tri) -> Tri {
    if a < b && a < c {
        [a, b, c]
    } else if b < c {
        [b, c, a]
    } else {
        [c, a, b]
    }
}

fn reversed([a, b, c]: Tri) -> Tri {
    [a, c, b]
}

/// Faces of a tetrahedron of positive volume, normals outward.
fn outward([a, b, c, d]: Tet) -> [Tri; 4] {
    [[a, c, b], [a, b, d], [b, c, d], [c, a, d]]
}

fn edges([a, b, c]: Tri) -> [(usize, usize); 3] {
    [(a, b), (b, c), (c, a)]
}

impl Envelope {
    fn read(nodes: &NodeStore, surface: &Mesh) -> Result<Self> {
        let quadratic = surface.filled().any(|z| z.kind.is_quadratic());
        for zone in surface.filled() {
            match zone.kind {
                ElemKind::Tri3 | ElemKind::Qua4 if !quadratic => {}
                ElemKind::Tri6 => {}
                ElemKind::Tri3 | ElemKind::Qua4 => {
                    return Err(Error::unsupported("VOLU d'une enveloppe melant lineaire et quadratique"));
                }
                kind if kind.dim() == 2 && !kind.is_interface() => {
                    return Err(Error::unsupported(format!(
                        "VOLU d'une enveloppe de {} (TRI3, QUA4 ou TRI6 seulement)",
                        kind.name()
                    )));
                }
                _ => return Err(mesh_error("VOLU : l'enveloppe doit etre une surface")),
            }
        }
        let count: usize = surface.filled().map(|z| z.len() * (z.kind.corners().len() - 2)).sum();
        if count == 0 {
            return Err(mesh_error("VOLU : surface vide"));
        }
        if count > MAX_FACES {
            return Err(Error::unsupported(format!("VOLU d'une enveloppe de plus de {MAX_FACES} triangles")));
        }
        let mut ids = Vec::new();
        let mut index: HashMap<NodeId, usize> = HashMap::new();
        let mut faces: Vec<Vec<usize>> = Vec::new();
        for zone in surface.filled() {
            for e in zone.elements() {
                let face = zone.kind.corners().iter().map(|&i| {
                    *index.entry(e[i]).or_insert_with(|| {
                        ids.push(e[i]);
                        ids.len() - 1
                    })
                });
                faces.push(face.collect());
            }
        }
        let origin = nodes.xyz(ids[0]);
        let points: Vec<V> = ids.iter().map(|&n| sub(nodes.xyz(n), origin)).collect();
        let mut low = [0.0f64; 3];
        let mut high = [0.0f64; 3];
        let mut far = 0.0f64;
        for (p, &n) in points.iter().zip(&ids) {
            for k in 0..3 {
                low[k] = low[k].min(p[k]);
                high[k] = high[k].max(p[k]);
                far = far.max(nodes.xyz(n)[k].abs());
            }
        }
        let size = norm(sub(high, low));
        if !size.is_finite() || size <= 0.0 {
            return Err(mesh_error("VOLU : enveloppe degeneree"));
        }
        // From `origin`, the coordinates of the nodes are exact: how far they are from
        // zero says nothing about lengths here.
        let eps = 1e-9 * size;
        let quantum = f64::EPSILON * far;
        let triangles = Vec::with_capacity(count);
        let (rejected, pool) = (HashSet::new(), Vec::new());
        let mut out = Self { origin, ids, points, triangles, size, eps, quantum, rejected, pool };
        out.coincident()?;
        for face in &faces {
            out.split(face)?;
        }
        Ok(out)
    }

    fn coincident(&self) -> Result<()> {
        let p = &self.points;
        let mut order: Vec<usize> = (0..p.len()).collect();
        order.sort_by(|&a, &b| p[a][0].total_cmp(&p[b][0]));
        for (k, &a) in order.iter().enumerate() {
            for &b in order[k + 1..].iter().take_while(|&&b| p[b][0] - p[a][0] <= self.eps) {
                if norm(sub(p[a], p[b])) <= self.eps {
                    return Err(mesh_error(format!(
                        "VOLU : noeuds {} et {} confondus (ELIM les reunit)",
                        self.ids[a] + 1,
                        self.ids[b] + 1
                    )));
                }
            }
        }
        Ok(())
    }

    /// Is the triangle thinner than rounding?
    fn flat(&self, t: Tri) -> bool {
        let longest =
            edges(t).iter().map(|&(a, b)| norm(sub(self.points[b], self.points[a]))).fold(0.0, f64::max);
        norm(normal(&self.points, t)) <= self.eps * longest
    }

    /// Adds a face as one or two triangles. A quadrangle must be flat: it is cut by
    /// its shorter diagonal that lies inside it.
    fn split(&mut self, face: &[usize]) -> Result<()> {
        let degenerate = || mesh_error("VOLU : l'enveloppe a un element degenere");
        let mut distinct = face.to_vec();
        distinct.sort_unstable();
        distinct.dedup();
        if distinct.len() != face.len() {
            return Err(degenerate());
        }
        let cut: Vec<Tri> = match *face {
            [a, b, c] => vec![[a, b, c]],
            [a, b, c, d] => {
                let p = &self.points;
                let area = cross(sub(p[c], p[a]), sub(p[d], p[b]));
                let length = norm(area);
                if length <= self.eps * self.eps {
                    return Err(degenerate());
                }
                let shortest = [(a, b), (b, c), (c, d), (d, a)]
                    .map(|(i, j)| norm(sub(p[j], p[i])))
                    .into_iter()
                    .fold(f64::INFINITY, f64::min);
                // A warp smaller than the spacing of the stored numbers is rounded away.
                if self.quantum > shortest / 16.0 {
                    return Err(mesh_error(
                        "VOLU : coordonnees trop grandes pour verifier que les quadrangles sont plans \
                         (rapprocher le maillage de l'origine)",
                    ));
                }
                let flatness = self.eps.min(1e-6 * shortest);
                let centre = scale(add(add(p[a], p[b]), add(p[c], p[d])), 0.25);
                if face.iter().any(|&i| dot(sub(p[i], centre), area).abs() > flatness * length) {
                    return Err(mesh_error("VOLU : enveloppe a quadrangles gauches"));
                }
                // Halves that turn the way of the whole.
                let sound = |halves: &[Tri; 2]| {
                    halves.iter().all(|&t| !self.flat(t) && dot(normal(p, t), area) > 0.0)
                };
                let (ac, bd) = ([[a, b, c], [a, c, d]], [[b, c, d], [b, d, a]]);
                let (first, second) = (norm(sub(p[c], p[a])), norm(sub(p[d], p[b])));
                let low = |i: usize, j: usize| self.ids[i].min(self.ids[j]);
                let prefer_ac =
                    if (first - second).abs() <= self.eps { low(a, c) < low(b, d) } else { first < second };
                let order = if prefer_ac { [ac, bd] } else { [bd, ac] };
                order.into_iter().find(sound).ok_or_else(degenerate)?.to_vec()
            }
            _ => return Err(degenerate()),
        };
        if cut.iter().any(|&t| self.flat(t)) {
            return Err(degenerate());
        }
        self.triangles.extend(cut);
        Ok(())
    }

    /// The curvature of a TRI6 envelope neither turns a TE10 back nor makes the
    /// envelope cross itself.
    ///
    /// With a positive Jacobian everywhere, the TE10 cover a point as many times as
    /// their curved boundary winds around it: two of them overlap only where that
    /// boundary crosses itself, and then two of those that carry it do.
    fn check_curved(&self, nodes: &NodeStore, out: &Mesh) -> Result<()> {
        let jacobian = SolidCheck::new(ElemKind::Te10);
        let skin: HashSet<[NodeId; 3]> = self
            .triangles
            .iter()
            .map(|t| {
                let mut face = t.map(|i| self.ids[i]);
                face.sort_unstable();
                face
            })
            .collect();
        let kind = ElemKind::Te10;
        let (mut chosen, mut bent, mut faces) = (Vec::new(), Vec::new(), Vec::new());
        for (k, e) in out.zones[0].elements().enumerate() {
            let points: Vec<V> = e.iter().map(|&n| nodes.xyz(n)).collect();
            if jacobian.sign(&points).is_none_or(|s| s < 0.0) {
                return Err(mesh_error(
                    "VOLU : TE10 retournes par la courbure de l'enveloppe, a decouper plus finement",
                ));
            }
            let on_skin: Vec<[NodeId; 6]> = kind
                .faces()
                .iter()
                .filter(|face| {
                    let mut corners = [0, 2, 4].map(|i| e[face[i]]);
                    corners.sort_unstable();
                    skin.contains(&corners)
                })
                .map(|face| std::array::from_fn(|i| e[face[i]]))
                .collect();
            if !on_skin.is_empty() {
                chosen.push(k);
            }
            faces.push(on_skin);
            bent.push(kind.edges().iter().any(|edge| {
                let [a, middle, b] = [0, 1, 2].map(|i| points[edge[i]]);
                norm(add(sub(middle, a), sub(middle, b))) > self.eps
            }));
        }
        match overlaps_itself(nodes, out, &chosen, &bent, Some(&faces))? {
            OverlapResult::Disjoint => Ok(()),
            OverlapResult::Overlap => {
                Err(mesh_error("VOLU : l'enveloppe courbe se recoupe, a decouper plus finement"))
            }
            OverlapResult::Inconclusive => Err(Error::unsupported(
                "VOLU : impossible de verifier que l'enveloppe courbe ne se recoupe pas, a decouper \
                 autrement",
            )),
        }
    }

    /// Closed, manifold, in one piece and free of self-intersection.
    fn validate(&self) -> Result<()> {
        let mut around: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
        for (f, &t) in self.triangles.iter().enumerate() {
            for (a, b) in edges(t) {
                around.entry((a.min(b), a.max(b))).or_default().push(f);
            }
        }
        if around.values().any(|f| f.len() == 1) {
            return Err(mesh_error("VOLU : la surface n'est pas fermee"));
        }
        if around.values().any(|f| f.len() > 2) {
            return Err(mesh_error("VOLU : surface non variete (une arete a plus de 2 faces)"));
        }
        if self.triangles.iter().map(|&t| sorted(t)).collect::<BTreeSet<_>>().len() != self.triangles.len() {
            return Err(mesh_error("VOLU : la surface repete une face"));
        }
        // The faces around each node form one fan.
        let mut at: Vec<Vec<usize>> = vec![Vec::new(); self.points.len()];
        for (f, t) in self.triangles.iter().enumerate() {
            t.iter().for_each(|&i| at[i].push(f));
        }
        for (i, faces) in at.iter().enumerate() {
            let mut fan = BTreeSet::from([faces[0]]);
            let mut queue = vec![faces[0]];
            while let Some(f) = queue.pop() {
                for (a, b) in edges(self.triangles[f]) {
                    if a == i || b == i {
                        for &g in &around[&(a.min(b), a.max(b))] {
                            if fan.insert(g) {
                                queue.push(g);
                            }
                        }
                    }
                }
            }
            if fan.len() != faces.len() {
                return Err(mesh_error(format!("VOLU : surface pincee au noeud {}", self.ids[i] + 1)));
            }
        }
        self.apart()
    }

    /// No two triangles meet elsewhere than at the nodes and edges they share.
    fn apart(&self) -> Result<()> {
        let boxes: Vec<(V, V)> = self.triangles.iter().map(|t| bounds(&self.points, t)).collect();
        let mut order: Vec<usize> = (0..boxes.len()).collect();
        order.sort_by(|&a, &b| boxes[a].0[0].total_cmp(&boxes[b].0[0]));
        for (k, &f) in order.iter().enumerate() {
            let later = order[k + 1..].iter().take_while(|&&g| boxes[g].0[0] <= boxes[f].1[0] + self.eps);
            for &g in later {
                if !overlap(boxes[f], boxes[g], self.eps) {
                    continue;
                }
                let t = self.triangles[g];
                let n = unit_normal(&self.points, t);
                let mut sides = vec![half(n, self.points[t[0]]), half(scale(n, -1.0), self.points[t[0]])];
                for (a, b) in edges(t) {
                    let out = cross(sub(self.points[b], self.points[a]), n);
                    sides.push(half(scale(out, 1.0 / norm(out)), self.points[a]));
                }
                if self.meets(self.triangles[f], &t, &sides) {
                    return Err(mesh_error("VOLU : l'enveloppe se recoupe ou se touche"));
                }
            }
        }
        Ok(())
    }

    /// Does the triangle `face` reach the convex set bounded by `sides` elsewhere than
    /// on the hull of the vertices it shares with `others`?
    fn meets(&self, face: Tri, others: &[usize], sides: &[(V, f64)]) -> bool {
        let mut polygon: Vec<V> = face.iter().map(|&i| self.points[i]).collect();
        for &(n, offset) in sides {
            let over = |p: V| dot(n, p) - offset - self.eps;
            let mut kept = Vec::with_capacity(polygon.len() + 1);
            for (i, &p) in polygon.iter().enumerate() {
                let q = polygon[(i + 1) % polygon.len()];
                let (a, b) = (over(p), over(q));
                if a <= 0.0 {
                    kept.push(p);
                }
                if (a <= 0.0) != (b <= 0.0) {
                    kept.push(add(p, scale(sub(q, p), a / (a - b))));
                }
            }
            polygon = kept;
            if polygon.is_empty() {
                return false;
            }
        }
        let shared: Vec<V> = face.iter().filter(|i| others.contains(i)).map(|&i| self.points[i]).collect();
        // Widened sides reach a little past what is shared, the more so at sharp angles.
        let near = 1000.0 * self.eps;
        polygon.iter().any(|&p| match *shared.as_slice() {
            [a] => norm(sub(p, a)) > near,
            [a, b] => {
                let d = sub(b, a);
                let w = (dot(sub(p, a), d) / dot(d, d)).clamp(0.0, 1.0);
                norm(sub(p, add(a, scale(d, w)))) > near
            }
            _ => true,
        })
    }

    /// The triangles of the surface turned to face inward.
    fn front(&self) -> Result<Vec<Tri>> {
        let mut around: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
        for (f, &t) in self.triangles.iter().enumerate() {
            for (a, b) in edges(t) {
                around.entry((a.min(b), a.max(b))).or_default().push(f);
            }
        }
        let mut front = self.triangles.clone();
        let mut seen = vec![false; front.len()];
        seen[0] = true;
        let mut queue = vec![0];
        while let Some(f) = queue.pop() {
            for (a, b) in edges(front[f]) {
                for &g in &around[&(a.min(b), a.max(b))] {
                    if g == f {
                        continue;
                    }
                    // Neighbours run along their edge in opposite ways.
                    let same = edges(front[g]).contains(&(a, b));
                    if !seen[g] {
                        seen[g] = true;
                        if same {
                            front[g] = reversed(front[g]);
                        }
                        queue.push(g);
                    } else if same {
                        return Err(mesh_error("VOLU : surface non orientable"));
                    }
                }
            }
        }
        if seen.contains(&false) {
            return Err(Error::unsupported("VOLU d'une enveloppe en plusieurs morceaux (cavites)"));
        }
        let six: f64 = front.iter().map(|&t| det(&self.points, t, [0.0; 3])).sum();
        if six.abs() <= self.eps * self.size * self.size {
            return Err(mesh_error("VOLU : l'enveloppe n'enferme aucun volume"));
        }
        // `six` is minus six times the volume seen by triangles facing inward.
        if six < 0.0 {
            front.iter_mut().for_each(|t| *t = reversed(*t));
        }
        Ok(front)
    }

    /// Fills the front, again with other interior points while that fails.
    fn attempts(&mut self, front: &[Tri]) -> Result<Vec<Tet>> {
        let known = self.points.len();
        let mut failure = None;
        for (spacing, margin, newest_first) in ATTEMPTS {
            self.points.truncate(known);
            self.rejected.clear();
            self.seed(front, spacing, margin);
            match self.tetrahedra(front, newest_first) {
                Ok(tets) => return Ok(tets),
                Err(e) => failure = Some(e),
            }
        }
        Err(failure.unwrap_or_else(|| mesh_error("VOLU : aucun essai de remplissage")))
    }

    /// Puts interior points on a centred cubic lattice spaced like the surface,
    /// away enough from it for its triangles to stay Delaunay, and moved a little so
    /// that no five of them lie on a sphere.
    fn seed(&mut self, front: &[Tri], spacing: f64, margin: f64) {
        let p = &self.points;
        let mut total = 0.0;
        for &t in front {
            total += edges(t).iter().map(|&(a, b)| norm(sub(p[b], p[a]))).sum::<f64>() / 3.0;
        }
        let mut step = spacing * total / front.len() as f64;
        let mut low = p[0];
        let mut high = p[0];
        for q in p {
            for k in 0..3 {
                low[k] = low[k].min(q[k]);
                high[k] = high[k].max(q[k]);
            }
        }
        // Coarser rather than more points than the surface can use.
        let cells = |h: f64| (0..3).map(|k| ((high[k] - low[k]) / h).max(1.0)).product::<f64>();
        while cells(step) > MAX_LATTICE as f64 {
            step *= 1.25;
        }
        let count = [0, 1, 2].map(|k| ((high[k] - low[k]) / step).ceil() as usize);
        let mut found = Vec::new();
        for centred in [0.0, 0.5] {
            for i in 0..count[0] {
                for j in 0..count[1] {
                    for k in 0..count[2] {
                        let at = [i, j, k].map(|n| n as f64 + 0.5 + centred);
                        let shift = jitter(found.len() + 7);
                        let q = [0, 1, 2].map(|d| low[d] + step * (at[d] + 0.02 * shift[d]));
                        if self.inside(front, q, margin * step) {
                            found.push(sub(add(self.origin, q), self.origin));
                        }
                    }
                }
            }
        }
        self.pool = (self.points.len()..self.points.len() + found.len()).collect();
        self.points.extend(found);
    }

    /// Is `q` inside the surface, farther than `margin` from it?
    fn inside(&self, front: &[Tri], q: V, margin: f64) -> bool {
        // Sum of the solid angles, 4 pi inside and 0 outside.
        let mut angle = 0.0;
        for &t in front {
            let [a, b, c] = t.map(|i| sub(self.points[i], q));
            let (la, lb, lc) = (norm(a), norm(b), norm(c));
            let volume = dot(a, cross(b, c));
            let flat = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
            angle += 2.0 * volume.atan2(flat);
            if distance(q, t.map(|i| self.points[i])) <= margin {
                return false;
            }
        }
        angle.abs() > 2.0 * std::f64::consts::PI
    }

    /// Drops the interior points that no tetrahedron took.
    fn compact(&mut self, known: usize, tets: &mut [Tet]) {
        let mut place = vec![usize::MAX; self.points.len()];
        (0..known).for_each(|i| place[i] = i);
        for &i in tets.iter().flatten() {
            place[i] = 0;
        }
        let mut next = known;
        for (i, place) in place.iter_mut().enumerate().skip(known) {
            if *place != usize::MAX {
                *place = next;
                self.points[next] = self.points[i];
                next += 1;
            }
        }
        self.points.truncate(next);
        for t in tets.iter_mut() {
            for i in t.iter_mut().filter(|i| **i >= known) {
                *i = place[*i];
            }
        }
    }

    /// The pool points that a tetrahedron covers are no longer free.
    fn taken(&mut self, tet: Tet) {
        let points = &self.points;
        let faces = outward(tet);
        self.pool.retain(|&i| faces.iter().any(|&f| det(points, f, points[i]) > 0.0));
    }

    /// Takes tetrahedra off the front until nothing is left: each face in turn gets
    /// the node that a Delaunay mesh would give it. A part that one point sees
    /// well is closed at once, and a new node is added only where a face has none.
    fn tetrahedra(&mut self, inward: &[Tri], newest_first: bool) -> Result<Vec<Tet>> {
        let mut front: Front = inward.iter().map(|&t| (sorted(t), t)).collect();
        let mut tets = Vec::new();
        let budget = 4 * inward.len() + 8 * self.pool.len() + 100;
        // Nodes added for faces that found none.
        let mut added = inward.len() / 2 + 20;
        let failed =
            || Error::unsupported("VOLU de cette enveloppe : le remplissage en tetraedres n'aboutit pas");
        let mut queue: VecDeque<Tri> = inward.iter().copied().collect();
        // Faces that found no node.
        let mut alone: Vec<Tri> = Vec::new();
        // Looking for a point that sees a whole part costs more than one tetrahedron:
        // it is done again only once the front has shrunk by a tenth, or when stuck.
        let mut look = front.len();
        let mut stuck = false;
        while !front.is_empty() {
            if tets.len() > budget {
                return Err(failed());
            }
            if stuck || front.len() <= look {
                look = front.len() - front.len().div_ceil(10);
                let least = if stuck { 0.0 } else { WELL_SEEN };
                let before = tets.len();
                for part in parts(&front) {
                    if let Some(cone) = self.cone(&part, least) {
                        part.iter().for_each(|&t| {
                            front.remove(&sorted(t));
                        });
                        cone.iter().for_each(|&t| self.taken(t));
                        tets.extend(cone);
                    }
                }
                if tets.len() > before {
                    look = front.len().min(look);
                    stuck = false;
                    queue.extend(alone.drain(..));
                    continue;
                }
            }
            let next = if newest_first { queue.pop_back() } else { queue.pop_front() };
            let tet = if let Some(face) = next {
                if front.get(&sorted(face)) != Some(&face) {
                    continue;
                }
                match self.advance(&front, face) {
                    Some(tet) => tet,
                    None => {
                        alone.push(face);
                        continue;
                    }
                }
            } else if !stuck {
                stuck = true;
                continue;
            } else {
                alone.retain(|t| front.get(&sorted(*t)) == Some(t));
                added = added.checked_sub(1).ok_or_else(failed)?;
                self.inner(&front, &alone).ok_or_else(failed)?
            };
            stuck = false;
            self.taken(tet);
            for face in outward(tet) {
                if front.remove(&sorted(face)).is_none() {
                    front.insert(sorted(face), face);
                    queue.push_back(face);
                }
            }
            tets.push(tet);
            if queue.is_empty() {
                queue.extend(alone.drain(..));
            }
        }
        Ok(tets)
    }

    /// The least quality of the tetrahedra that join `apex` to the faces that do not
    /// hold it, if all of them are sound.
    fn worst(&self, part: &[Tri], apex: V, own: Option<usize>, beat: f64) -> Option<f64> {
        let mut worst = f64::INFINITY;
        for &t in part.iter().filter(|t| own.is_none_or(|i| !t.contains(&i))) {
            let q = self.quality(t, apex)?;
            worst = worst.min(q);
            if worst <= beat {
                return None;
            }
        }
        Some(worst)
    }

    /// 1 for a regular tetrahedron, `None` when it is flat or inverted.
    fn quality(&self, t: Tri, d: V) -> Option<f64> {
        let six = det(&self.points, t, d);
        // The height over the face must be more than rounding.
        if six <= self.eps * norm(normal(&self.points, t)) {
            return None;
        }
        let [a, b, c] = t.map(|i| self.points[i]);
        let sum: f64 = [(a, b), (b, c), (c, a), (a, d), (b, d), (c, d)]
            .iter()
            .map(|&(p, q)| dot(sub(q, p), sub(q, p)))
            .sum();
        let q = 12.0 * (0.5 * six).powf(2.0 / 3.0) / sum;
        (q > 1e-5).then_some(q)
    }

    /// All of a closed part at once, joined to one of its nodes or to a new one.
    /// Only if every tetrahedron is of quality `least` at least.
    fn cone(&mut self, part: &[Tri], least: f64) -> Option<Vec<Tet>> {
        let mut vertices: Vec<usize> = part.iter().flatten().copied().collect();
        vertices.sort_unstable();
        vertices.dedup();
        // A node of its own saves adding one.
        let mut best: Option<(f64, usize)> = None;
        for &v in &vertices {
            let beat = best.map_or(least, |b| b.0 + 1e-9);
            if let Some(q) = self.worst(part, self.points[v], Some(v), beat) {
                best = Some((q, v));
            }
        }
        if best.is_none_or(|b| b.0 < WELL_SEEN)
            && let Some(centre) = deepest_point(&self.points, part)
        {
            // As rounding will leave it.
            let centre = sub(add(self.origin, centre), self.origin);
            let beat = best.map_or(least, |b| b.0);
            if self.worst(part, centre, None, beat).is_some() {
                self.points.push(centre);
                let apex = self.points.len() - 1;
                return Some(part.iter().map(|&[a, b, c]| [a, b, c, apex]).collect());
            }
        }
        best.map(|(_, v)| part.iter().filter(|t| !t.contains(&v)).map(|&[a, b, c]| [a, b, c, v]).collect())
    }

    /// May this tetrahedron be taken off the front? Nothing of the front may enter it
    /// or touch it, except along what they share.
    fn free(&mut self, front: &Front, tet: Tet) -> bool {
        let mut key = tet;
        key.sort_unstable();
        if self.rejected.contains(&key) {
            return false;
        }
        let faces = outward(tet);
        let keys = faces.map(sorted);
        let apex = self.points[tet[3]];
        let mut low = apex;
        let mut high = apex;
        for &i in &tet[..3] {
            for k in 0..3 {
                low[k] = low[k].min(self.points[i][k]);
                high[k] = high[k].max(self.points[i][k]);
            }
        }
        let sides: Vec<(V, f64)> =
            faces.iter().map(|&f| half(unit_normal(&self.points, f), self.points[f[0]])).collect();
        let free = front.iter().all(|(key, &t)| {
            if let Some(i) = keys.iter().position(|k| k == key) {
                // The front faces the other way, or this side is already outside.
                return turned(t) != turned(faces[i]);
            }
            !overlap((low, high), bounds(&self.points, &t), self.eps) || !self.meets(t, &tet, &sides)
        });
        // The last node may be a new one, tried elsewhere next.
        if !free && tet[3] + 1 < self.points.len() {
            self.rejected.insert(key);
        }
        free
    }

    /// The tetrahedron from a face to the node whose sphere through it holds no
    /// other (the Delaunay one), or the next such that can be taken off.
    fn advance(&mut self, front: &Front, t: Tri) -> Option<Tet> {
        let [a, b, c] = t.map(|i| self.points[i]);
        let (u, v) = (sub(b, a), sub(c, a));
        let n = cross(u, v);
        let twice = 2.0 * dot(n, n);
        let turn = add(scale(cross(v, n), dot(u, u)), scale(cross(n, u), dot(v, v)));
        // Centre and radius of the circle through the face.
        let centre = add(a, scale(turn, 1.0 / twice));
        let radius = norm(sub(a, centre));
        let n = unit_normal(&self.points, t);
        let mut nodes: Vec<usize> =
            front.values().flatten().copied().chain(self.pool.iter().copied()).collect();
        nodes.sort_unstable();
        nodes.dedup();
        // How far along `n` the centre of the sphere through the face and `d` lies.
        let grain = 1e-6 * radius.max(self.eps);
        let mut found: Vec<(f64, usize, f64, usize)> = Vec::new();
        for &d in nodes.iter().filter(|d| !t.contains(d)) {
            if let Some(q) = self.quality(t, self.points[d]) {
                let w = sub(self.points[d], centre);
                let along = (dot(w, w) - radius * radius) / (2.0 * dot(n, w));
                let tet = [t[0], t[1], t[2], d];
                let closed = outward(tet).iter().filter(|&&f| front.contains_key(&sorted(f))).count();
                found.push(((along / grain).round(), 4 - closed, q, d));
            }
        }
        // Spheres that differ by rounding go to the tetrahedron that closes the most
        // of the front, then to the best shaped.
        found.sort_by(|a, b| {
            a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(b.2.total_cmp(&a.2)).then(a.3.cmp(&b.3))
        });
        found.into_iter().map(|f| [t[0], t[1], t[2], f.3]).find(|&tet| self.free(front, tet))
    }

    /// A tetrahedron from a face to a new node just inside it.
    fn inner(&mut self, front: &Front, alone: &[Tri]) -> Option<Tet> {
        let mut faces = alone.to_vec();
        faces.sort_by(|&a, &b| {
            norm(normal(&self.points, b)).total_cmp(&norm(normal(&self.points, a))).then(a.cmp(&b))
        });
        let apex = self.points.len();
        self.points.push([0.0; 3]);
        for depth in 0..6 {
            for &t in &faces {
                let [a, b, c] = t.map(|i| self.points[i]);
                let mean = (norm(sub(b, a)) + norm(sub(c, b)) + norm(sub(a, c))) / 3.0;
                let centre = scale(add(add(a, b), c), 1.0 / 3.0);
                let inward = unit_normal(&self.points, t);
                // No farther than half way to what lies across.
                let across = front
                    .values()
                    .filter(|&&f| f != t)
                    .filter_map(|&f| hit(centre, inward, f.map(|i| self.points[i])));
                let reach = across.fold(1.6 * mean, f64::min);
                let p = add(centre, scale(inward, 0.5 * reach * 0.5f64.powi(depth)));
                self.points[apex] = sub(add(self.origin, p), self.origin);
                let tet = [t[0], t[1], t[2], apex];
                if self.quality(t, self.points[apex]).is_some() && self.free(front, tet) {
                    return Some(tet);
                }
            }
        }
        self.points.pop();
        None
    }
}

/// A small vector that depends on `i` only, each coordinate within one half.
fn jitter(i: usize) -> V {
    [1u64, 2, 3].map(|k| {
        let mixed = (i as u64 * 3 + k).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        ((mixed ^ (mixed >> 29)).wrapping_mul(0xBF58_476D_1CE4_E5B9) >> 40) as f64 / f64::from(1u32 << 24)
            - 0.5
    })
}

/// How far along the direction `d` from `q` the triangle is met, if it is.
fn hit(q: V, d: V, [a, b, c]: [V; 3]) -> Option<f64> {
    let n = cross(sub(b, a), sub(c, a));
    let slope = dot(n, d);
    if slope == 0.0 {
        return None;
    }
    let far = dot(n, sub(a, q)) / slope;
    let at = add(q, scale(d, far));
    let within = [(a, b), (b, c), (c, a)].iter().all(|&(p, e)| dot(cross(sub(e, p), sub(at, p)), n) >= 0.0);
    (far > 0.0 && within).then_some(far)
}

/// Distance from `q` to a triangle.
fn distance(q: V, [a, b, c]: [V; 3]) -> f64 {
    let n = cross(sub(b, a), sub(c, a));
    let sides = [(a, b), (b, c), (c, a)];
    if sides.iter().all(|&(p, e)| dot(cross(sub(e, p), sub(q, p)), n) >= 0.0) {
        return dot(sub(q, a), n).abs() / norm(n);
    }
    let segment = |(p, e): (V, V)| {
        let d = sub(e, p);
        let w = (dot(sub(q, p), d) / dot(d, d)).clamp(0.0, 1.0);
        norm(sub(q, add(p, scale(d, w))))
    };
    sides.into_iter().map(segment).fold(f64::INFINITY, f64::min)
}

/// Triangles still bounding what is left to fill, facing into it, by their nodes.
type Front = BTreeMap<Tri, Tri>;

/// The pieces of the front joined by edges.
fn parts(front: &Front) -> Vec<Vec<Tri>> {
    let faces: Vec<Tri> = front.values().copied().collect();
    let mut around: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (f, &t) in faces.iter().enumerate() {
        for (a, b) in edges(t) {
            around.entry((a.min(b), a.max(b))).or_default().push(f);
        }
    }
    let mut seen = vec![false; faces.len()];
    let mut out = Vec::new();
    for seed in 0..faces.len() {
        if seen[seed] {
            continue;
        }
        seen[seed] = true;
        let mut part = vec![seed];
        let mut next = 0;
        while let Some(&f) = part.get(next) {
            next += 1;
            for (a, b) in edges(faces[f]) {
                for &g in &around[&(a.min(b), a.max(b))] {
                    if !seen[g] {
                        seen[g] = true;
                        part.push(g);
                    }
                }
            }
        }
        out.push(part.into_iter().map(|f| faces[f]).collect());
    }
    out
}

fn unit_normal(p: &[V], t: Tri) -> V {
    let n = normal(p, t);
    scale(n, 1.0 / norm(n))
}

/// The half space behind the plane of normal `n` through `p`.
fn half(n: V, p: V) -> (V, f64) {
    (n, dot(n, p))
}

fn bounds(p: &[V], t: &Tri) -> (V, V) {
    let [a, b, c] = t.map(|i| p[i]);
    let low = [0, 1, 2].map(|k| a[k].min(b[k]).min(c[k]));
    let high = [0, 1, 2].map(|k| a[k].max(b[k]).max(c[k]));
    (low, high)
}

fn overlap(a: (V, V), b: (V, V), eps: f64) -> bool {
    (0..3).all(|k| a.0[k] <= b.1[k] + eps && b.0[k] <= a.1[k] + eps)
}

/// The point farthest inside every plane of a closed part (the centre of the
/// largest ball of its kernel), when the part is star shaped.
///
/// It maximises `t` with `n . (x - a) >= t` for each face of inward unit normal `n`,
/// through the dual problem, which has four rows only: minimise `sum l (-n . a)`
/// with `sum l n = 0`, `sum l = 1`, `l >= 0`, by the simplex method.
fn deepest_point(points: &[V], part: &[Tri]) -> Option<V> {
    // Columns relative to a point of the part, to keep the numbers small.
    let base = points[part[0][0]];
    let columns: Vec<([f64; 4], f64)> = part
        .iter()
        .map(|&t| {
            let n = unit_normal(points, t);
            ([-n[0], -n[1], -n[2], 1.0], -dot(n, sub(points[t[0]], base)))
        })
        .collect();
    let real = columns.len();
    let column = |j: usize| -> [f64; 4] {
        if j < real { columns[j].0 } else { [0, 1, 2, 3].map(|r| f64::from(u8::from(r == j - real))) }
    };
    let mut basis = [real, real + 1, real + 2, real + 3];
    let mut budget = 20 * real + 200;
    for phase in [1, 2] {
        let cost = |j: usize| match (phase, j < real) {
            (1, true) => 0.0,
            (1, false) => 1.0,
            (_, true) => columns[j].1,
            (_, false) => 0.0,
        };
        loop {
            budget = budget.checked_sub(1)?;
            let matrix = [0, 1, 2, 3].map(|r| basis.map(|j| column(j)[r]));
            let transposed = basis.map(column);
            let y = solve(transposed, basis.map(cost))?;
            let reduced = |j: usize| cost(j) - column(j).iter().zip(&y).map(|(a, b)| a * b).sum::<f64>();
            let mut wanted = (0..real).filter(|j| !basis.contains(j)).map(|j| (reduced(j), j));
            // The steepest column, then Bland's rule, which cannot cycle, if that lasts.
            let entering = if budget > 19 * real {
                wanted.min_by(|a, b| a.0.total_cmp(&b.0)).filter(|c| c.0 < -1e-11)
            } else {
                wanted.find(|c| c.0 < -1e-11)
            }
            .map(|c| c.1);
            let Some(entering) = entering else {
                if phase == 1 {
                    break;
                }
                let x = [y[0], y[1], y[2]];
                return (y[3] > 0.0).then(|| add(base, x));
            };
            let value = solve(matrix, [0.0, 0.0, 0.0, 1.0])?;
            let step = solve(matrix, column(entering))?;
            let mut leaving: Option<(f64, usize)> = None;
            for r in 0..4 {
                // An artificial column left at zero goes out as soon as it would move.
                let artificial = phase == 2 && basis[r] >= real && step[r].abs() > 1e-11;
                if step[r] > 1e-11 || artificial {
                    let ratio = if artificial { 0.0 } else { value[r].max(0.0) / step[r] };
                    let better = leaving.is_none_or(|(best, at)| {
                        ratio < best - 1e-12 || (ratio <= best + 1e-12 && basis[r] < basis[at])
                    });
                    if better {
                        leaving = Some((ratio, r));
                    }
                }
            }
            basis[leaving?.1] = entering;
        }
    }
    None
}

/// Solves a system of four equations, `None` when it is singular.
fn solve(mut a: [[f64; 4]; 4], mut b: [f64; 4]) -> Option<[f64; 4]> {
    for k in 0..4 {
        let p = (k..4).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))?;
        if a[p][k].abs() < 1e-12 {
            return None;
        }
        a.swap(k, p);
        b.swap(k, p);
        for i in 0..4 {
            if i != k {
                let factor = a[i][k] / a[k][k];
                let pivot = a[k];
                a[i].iter_mut().zip(pivot).skip(k).for_each(|(v, p)| *v -= factor * p);
                b[i] -= factor * b[k];
            }
        }
    }
    Some([0, 1, 2, 3].map(|i| b[i] / a[i][i]))
}

/// Proves the result: every tetrahedron has a positive volume, and their faces
/// cancel two by two except those of the envelope, each met once.
fn check(points: &[V], inward: &[Tri], tets: &[Tet]) -> Result<()> {
    let wrong = || mesh_error("VOLU : remplissage incoherent, enveloppe refusee");
    let mut left: HashMap<Tri, i32> = HashMap::new();
    for &t in tets {
        if det(points, [t[0], t[1], t[2]], points[t[3]]) <= 0.0 {
            return Err(wrong());
        }
        for face in outward(t) {
            let face = turned(face);
            match left.get_mut(&turned(reversed(face))) {
                Some(count) if *count > 0 => *count -= 1,
                _ => *left.entry(face).or_insert(0) += 1,
            }
        }
    }
    left.retain(|_, count| *count != 0);
    let surface = inward.iter().all(|&t| left.remove(&turned(reversed(t))) == Some(1));
    if surface && left.is_empty() { Ok(()) } else { Err(wrong()) }
}
