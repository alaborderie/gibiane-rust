//! `TRIA`: Delaunay triangulation of a cloud of points, and constrained Delaunay
//! triangulation of a planar domain given by its contour. Every decision of topology
//! rests on the exact predicates of `gibiane_core::exact`.

use crate::generate::{HALVINGS, Side, neighbours_meet, sides_meet};
use crate::mesh_error;
use crate::topology::turns_back;
use gibiane_core::exact::{coincide, incircle, normal, orient2d};
use gibiane_core::mesh::{add, check_connectivity, cross, dot, norm, scale, sub, unit};
use gibiane_core::{ElemKind, Error, Mesh, NodeId, NodeStore, Result, Zone};
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap, HashSet};

/// Most nodes of a contour: its segments are all compared with each other.
const MAX_CONTOUR: usize = 5_000;
/// Most points of a cloud.
const MAX_CLOUD: usize = 20_000;
/// Most interior nodes the refinement inserts.
const MAX_INTERIOR: usize = 20_000;
/// A triangle is refined while its circumradius exceeds this many times its shortest
/// side: its smallest angle is then below 20.7 degrees.
const WORST: f64 = std::f64::consts::SQRT_2;

type P2 = [f64; 2];
type Edge = (usize, usize);

fn edge(a: usize, b: usize) -> Edge {
    (a.min(b), a.max(b))
}

/// What `TRIA` is asked for.
pub struct Tria<'a> {
    /// Most nodes the result may hold (`N1`).
    pub max_nodes: Option<usize>,
    /// TRI6 even over a contour of two-node segments.
    pub quadratic: bool,
    /// Density of the new nodes.
    pub density: f64,
    pub color: &'a str,
}

/// A triangulation whose triangles all turn counterclockwise.
struct Delaunay {
    points: Vec<P2>,
    triangles: Vec<[usize; 3]>,
    alive: Vec<bool>,
    edges: HashMap<Edge, Vec<usize>>,
    fixed: HashSet<Edge>,
    /// Triangles made or changed since the list was last emptied.
    changed: Vec<usize>,
}

impl Delaunay {
    fn turn(&self, a: usize, b: usize, c: usize) -> Ordering {
        orient2d(self.points[a], self.points[b], self.points[c])
    }

    /// Aligned, or could be but for the rounding of the coordinates.
    fn flat(&self, t: [usize; 3]) -> bool {
        let at = t.map(|i| [self.points[i][0], self.points[i][1], 0.0]);
        let size = [0, 1, 2].map(|k| at.iter().fold(0.0_f64, |m, p| m.max(p[k].abs())));
        normal(at, size).is_none()
    }

    fn link(&mut self, t: usize) {
        let [a, b, c] = self.triangles[t];
        for key in [edge(a, b), edge(b, c), edge(c, a)] {
            self.edges.entry(key).or_default().push(t);
        }
        self.changed.push(t);
    }

    fn unlink(&mut self, t: usize) {
        let [a, b, c] = self.triangles[t];
        for key in [edge(a, b), edge(b, c), edge(c, a)] {
            if let Some(list) = self.edges.get_mut(&key) {
                list.retain(|&x| x != t);
                if list.is_empty() {
                    self.edges.remove(&key);
                }
            }
        }
    }

    fn set(&mut self, t: usize, corners: [usize; 3]) {
        self.unlink(t);
        self.triangles[t] = corners;
        self.link(t);
    }

    fn push(&mut self, corners: [usize; 3]) {
        self.triangles.push(corners);
        self.alive.push(true);
        self.link(self.triangles.len() - 1);
    }

    fn remove(&mut self, t: usize) {
        self.unlink(t);
        self.alive[t] = false;
    }

    /// The two triangles of an inner edge, as `[c, a, b]` turning counterclockwise on
    /// one side and the node `d` across `ab`.
    fn quad(&self, key: Edge) -> Option<(usize, usize, [usize; 4])> {
        let &[s, t] = self.edges.get(&key)?.as_slice() else { return None };
        let ts = self.triangles[s];
        let i = (0..3).find(|&i| edge(ts[i], ts[(i + 1) % 3]) == key)?;
        let (a, b, c) = (ts[i], ts[(i + 1) % 3], ts[(i + 2) % 3]);
        let d = self.triangles[t].into_iter().find(|&d| d != a && d != b)?;
        Some((s, t, [a, b, c, d]))
    }

    /// Replaces the diagonal `ab` by `cd`.
    fn swap(&mut self, s: usize, t: usize, [a, b, c, d]: [usize; 4]) {
        self.unlink(s);
        self.unlink(t);
        self.triangles[s] = [c, a, d];
        self.triangles[t] = [d, b, c];
        self.link(s);
        self.link(t);
    }

    /// Lawson flips until the listed edges, and those they disturb, are locally
    /// Delaunay. A node on the circle of its neighbours is left as it is.
    fn flip(&mut self, mut stack: Vec<Edge>) {
        while let Some(key) = stack.pop() {
            if self.fixed.contains(&key) {
                continue;
            }
            let Some((s, t, [a, b, c, d])) = self.quad(key) else { continue };
            let p = |i: usize| self.points[i];
            if incircle(p(a), p(b), p(c), p(d)) != Ordering::Greater {
                continue;
            }
            self.swap(s, t, [a, b, c, d]);
            stack.extend([edge(c, a), edge(a, d), edge(d, b), edge(b, c)]);
        }
    }

    /// Delaunay triangulation of distinct points. They are taken from left to right,
    /// so that each one lies outside the hull of those before it.
    fn new(mut points: Vec<P2>) -> Result<Self> {
        // `total_cmp` puts -0 before 0, out of order for points on one vertical line.
        // Adding 0 turns -0 into 0.
        points.iter_mut().flatten().for_each(|x| *x += 0.0);
        let count = points.len();
        let mut order: Vec<usize> = (0..count).collect();
        order.sort_by(|&i, &j| {
            let (p, q) = (points[i], points[j]);
            p[0].total_cmp(&q[0]).then(p[1].total_cmp(&q[1]))
        });
        let mut mesh = Self {
            points,
            triangles: Vec::new(),
            alive: Vec::new(),
            edges: HashMap::new(),
            fixed: HashSet::new(),
            changed: Vec::new(),
        };
        let aligned = || mesh_error("TRIA : points tous alignes ou moins de 3 points");
        if count < 3 {
            return Err(aligned());
        }
        let apex = (2..count)
            .find(|&i| mesh.turn(order[0], order[1], order[i]) != Ordering::Equal)
            .ok_or_else(aligned)?;
        // A fan from the first point off the line of the first ones.
        let top = order[apex];
        let left = mesh.turn(order[0], order[1], top) == Ordering::Greater;
        for i in 0..apex - 1 {
            let (a, b) = (order[i], order[i + 1]);
            mesh.push(if left { [a, b, top] } else { [b, a, top] });
        }
        // The hull, counterclockwise.
        let mut hull: Vec<usize> = order[..apex].to_vec();
        if !left {
            hull.reverse();
        }
        hull.push(top);
        let mut keys: Vec<Edge> = mesh.edges.keys().copied().collect();
        keys.sort_unstable();
        mesh.flip(keys);
        for &p in &order[apex + 1..] {
            let n = hull.len();
            let seen: Vec<bool> =
                (0..n).map(|i| mesh.turn(hull[i], hull[(i + 1) % n], p) == Ordering::Less).collect();
            // The sides seen from `p` follow each other.
            let first = (0..n)
                .find(|&i| seen[i] && !seen[(i + n - 1) % n])
                .ok_or_else(|| mesh_error("TRIA : enveloppe convexe incoherente"))?;
            let run = (0..n).take_while(|&k| seen[(first + k) % n]).count();
            let mut stale = Vec::new();
            for k in 0..run {
                let (a, b) = (hull[(first + k) % n], hull[(first + k + 1) % n]);
                mesh.push([b, a, p]);
                stale.push(edge(a, b));
            }
            hull.rotate_left(first);
            hull.splice(1..run, [p]);
            mesh.flip(stale);
        }
        Ok(mesh)
    }

    /// Makes `ab` an edge, by flipping those that cross it.
    fn impose(&mut self, a: usize, b: usize) -> Result<()> {
        let key = edge(a, b);
        if !self.edges.contains_key(&key) {
            let mut crossing: Vec<Edge> = self
                .edges
                .keys()
                .copied()
                .filter(|&(c, d)| {
                    c != a && c != b && d != a && d != b && {
                        let (s, t) = (self.turn(a, b, c), self.turn(a, b, d));
                        let (u, v) = (self.turn(c, d, a), self.turn(c, d, b));
                        s != t && u != v && ![s, t, u, v].contains(&Ordering::Equal)
                    }
                })
                .collect();
            crossing.sort_unstable();
            let mut queue: std::collections::VecDeque<Edge> = crossing.into();
            let mut made = Vec::new();
            let mut budget = 4 * queue.len() * queue.len() + 100;
            while let Some(old) = queue.pop_front() {
                budget -= 1;
                let quad = self.quad(old);
                let Some((s, t, [p, q, c, d])) = quad.filter(|_| budget > 0) else {
                    return Err(mesh_error("TRIA : impossible d'imposer un segment du contour"));
                };
                if self.turn(c, p, d) != Ordering::Greater || self.turn(d, q, c) != Ordering::Greater {
                    queue.push_back(old);
                    continue;
                }
                self.swap(s, t, [p, q, c, d]);
                let sides = [self.turn(a, b, c), self.turn(a, b, d)];
                let ends = [self.turn(c, d, a), self.turn(c, d, b)];
                let shares = [c, d].iter().any(|&n| n == a || n == b);
                if !shares
                    && sides[0] != sides[1]
                    && ends[0] != ends[1]
                    && !sides.contains(&Ordering::Equal)
                    && !ends.contains(&Ordering::Equal)
                {
                    queue.push_back(edge(c, d));
                } else {
                    made.push(edge(c, d));
                }
            }
            if !self.edges.contains_key(&key) {
                return Err(mesh_error("TRIA : impossible d'imposer un segment du contour"));
            }
            self.fixed.insert(key);
            self.flip(made);
        }
        self.fixed.insert(key);
        Ok(())
    }

    /// Takes out the triangles outside the contour made of `boundary` edges, by the
    /// even-odd rule, and checks that the other imposed edges are inside.
    fn carve(&mut self, boundary: &HashSet<Edge>) -> Result<()> {
        let mut side: Vec<Option<bool>> = vec![None; self.triangles.len()];
        let mut stack: Vec<(usize, bool)> = Vec::new();
        for (key, list) in &self.edges {
            if let &[t] = list.as_slice() {
                stack.push((t, boundary.contains(key)));
            }
        }
        while let Some((t, inside)) = stack.pop() {
            match side[t] {
                Some(known) if known != inside => return Err(mesh_error("TRIA : contour incoherent")),
                Some(_) => continue,
                None => side[t] = Some(inside),
            }
            let [a, b, c] = self.triangles[t];
            for key in [edge(a, b), edge(b, c), edge(c, a)] {
                for &n in self.edges[&key].iter().filter(|&&n| n != t) {
                    stack.push((n, inside ^ boundary.contains(&key)));
                }
            }
        }
        for key in &self.fixed {
            if !self.edges[key].iter().any(|&t| side[t] == Some(true)) {
                return Err(mesh_error("TRIA : une ligne ouverte sort du domaine"));
            }
        }
        for (t, &inside) in side.iter().enumerate() {
            if self.alive[t] && inside != Some(true) {
                self.remove(t);
            }
        }
        Ok(())
    }

    /// Removes the triangles that are flat but for rounding, which the exact
    /// predicates keep: nodes of a straight side are seldom exactly aligned.
    fn unflatten(&mut self) -> Result<()> {
        let stuck = || mesh_error("TRIA : noeuds presque alignes, aucun triangle sain n'est possible");
        let mut budget = 10 * self.triangles.len() + 10;
        let mut todo: Vec<usize> = (0..self.triangles.len()).rev().collect();
        // Those with a neighbour across their longest side wait until no other can be
        // taken off the hull, which may leave that side on it.
        let mut inner: Vec<usize> = Vec::new();
        while let Some(t) = todo.pop().or_else(|| inner.pop()) {
            if !self.alive[t] || !self.flat(self.triangles[t]) {
                continue;
            }
            let [a, b, c] = self.triangles[t];
            let sides = [edge(a, b), edge(b, c), edge(c, a)];
            let length = |&(p, q): &Edge| {
                let (p, q) = (self.points[p], self.points[q]);
                (q[0] - p[0]).hypot(q[1] - p[1])
            };
            let longest =
                sides.into_iter().max_by(|x, y| length(x).total_cmp(&length(y))).unwrap_or(sides[0]);
            if self.fixed.contains(&longest) {
                return Err(stuck());
            }
            match self.quad(longest) {
                // On the hull the middle node stays on the border without the triangle.
                None => {
                    let near: Vec<usize> = sides
                        .iter()
                        .flat_map(|k| self.edges[k].iter().copied())
                        .filter(|&n| n != t)
                        .collect();
                    self.remove(t);
                    todo.extend(near);
                }
                Some(_) if !todo.is_empty() => inner.push(t),
                Some((s, other, [p, q, c, d])) => {
                    budget -= 1;
                    let convex =
                        self.turn(c, p, d) == Ordering::Greater && self.turn(d, q, c) == Ordering::Greater;
                    if budget == 0 || !convex {
                        return Err(stuck());
                    }
                    self.swap(s, other, [p, q, c, d]);
                    todo.extend([s, other]);
                }
            }
        }
        Ok(())
    }

    /// How bad a triangle is, its circumcentre when it can be told.
    fn quality(&self, t: usize) -> Option<(f64, P2)> {
        let [a, b, c] = self.triangles[t].map(|i| self.points[i]);
        let (u, v) = ([b[0] - a[0], b[1] - a[1]], [c[0] - a[0], c[1] - a[1]]);
        let d = 2.0 * (u[0] * v[1] - u[1] * v[0]);
        let (uu, vv) = (u[0] * u[0] + u[1] * u[1], v[0] * v[0] + v[1] * v[1]);
        let o = [(v[1] * uu - u[1] * vv) / d, (u[0] * vv - v[0] * uu) / d];
        let w = [c[0] - b[0], c[1] - b[1]];
        let shortest = uu.min(vv).min(w[0] * w[0] + w[1] * w[1]).sqrt();
        let ratio = o[0].hypot(o[1]) / shortest;
        ratio.is_finite().then_some((ratio, [a[0] + o[0], a[1] + o[1]]))
    }

    /// The triangle, from `t` on, that holds `p`, and the side `p` lies on if any.
    /// None when the straight way to it leaves the domain or crosses an imposed edge.
    fn locate(&self, mut t: usize, p: P2) -> Option<(usize, Option<Edge>)> {
        for step in 0..self.triangles.len() {
            let corners = self.triangles[t];
            let mut on = None;
            let mut next = None;
            for i in 0..3 {
                // Starting from another side each time keeps the walk out of cycles.
                let j = (i + step) % 3;
                let (a, b) = (corners[j], corners[(j + 1) % 3]);
                match orient2d(self.points[a], self.points[b], p) {
                    Ordering::Less => {
                        next = Some(edge(a, b));
                        break;
                    }
                    Ordering::Equal if on.is_some() => return None,
                    Ordering::Equal => on = Some(edge(a, b)),
                    Ordering::Greater => {}
                }
            }
            let Some(key) = next else {
                return (on.is_none_or(|key| !self.fixed.contains(&key))).then_some((t, on));
            };
            if self.fixed.contains(&key) {
                return None;
            }
            t = *self.edges.get(&key)?.iter().find(|&&n| n != t)?;
        }
        None
    }

    fn insert(&mut self, p: P2, t: usize, on: Option<Edge>) {
        let n = self.points.len();
        self.points.push(p);
        let split: Vec<usize> = match on {
            Some(key) => self.edges[&key].clone(),
            None => vec![t],
        };
        let mut around = Vec::new();
        for s in split {
            let corners = self.triangles[s];
            // The sides that do not hold `p` make a triangle with it.
            let sides: Vec<(usize, usize)> = (0..3)
                .map(|i| (corners[i], corners[(i + 1) % 3]))
                .filter(|&(a, b)| Some(edge(a, b)) != on)
                .collect();
            self.set(s, [sides[0].0, sides[0].1, n]);
            for &(a, b) in &sides[1..] {
                self.push([a, b, n]);
            }
            around.extend(sides.iter().map(|&(a, b)| edge(a, b)));
        }
        self.flip(around);
    }

    /// Inserts circumcentres of the worst triangles first, at most `most`. None is
    /// put within the circle of an imposed edge, which keeps the contour as it is.
    fn refine(&mut self, most: usize) {
        #[derive(PartialEq, Eq, PartialOrd, Ord)]
        struct Bad(u64, std::cmp::Reverse<usize>, [usize; 3]);
        let fixed: Vec<Edge> = {
            let mut list: Vec<Edge> = self.fixed.iter().copied().collect();
            list.sort_unstable();
            list
        };
        let mut queue = BinaryHeap::new();
        self.changed = (0..self.triangles.len()).collect();
        let mut added = 0;
        loop {
            for t in std::mem::take(&mut self.changed) {
                if let Some((ratio, _)) = self.alive[t].then(|| self.quality(t)).flatten()
                    && ratio > WORST * (1.0 + 1e-9)
                {
                    queue.push(Bad(ratio.to_bits(), std::cmp::Reverse(t), self.triangles[t]));
                }
            }
            if added == most {
                return;
            }
            let Some(Bad(_, std::cmp::Reverse(t), corners)) = queue.pop() else { return };
            if !self.alive[t] || self.triangles[t] != corners {
                continue;
            }
            let Some((_, p)) = self.quality(t) else { continue };
            let encroaches = fixed.iter().any(|&(a, b)| {
                let (a, b) = (self.points[a], self.points[b]);
                (a[0] - p[0]) * (b[0] - p[0]) + (a[1] - p[1]) * (b[1] - p[1]) <= 0.0
            });
            if encroaches {
                continue;
            }
            let Some((found, on)) = self.locate(t, p) else { continue };
            if self.triangles[found].iter().any(|&i| self.points[i] == p) {
                continue;
            }
            self.insert(p, found, on);
            added += 1;
        }
    }

    fn kept(&self) -> impl Iterator<Item = [usize; 3]> + '_ {
        self.triangles.iter().zip(&self.alive).filter(|(_, alive)| **alive).map(|(&t, _)| t)
    }
}

/// Two nodes at the same place would make a slit or a triangle without area.
fn check_apart(nodes: &NodeStore, ids: &[NodeId]) -> Result<()> {
    let size = ids.iter().flat_map(|&n| nodes.xyz(n)).fold(0.0_f64, |m, x| m.max(x.abs()));
    // Adding 0 turns -0, which `total_cmp` puts before 0, into 0.
    let mut along: Vec<(f64, NodeId)> = ids.iter().map(|&n| (nodes.xyz(n)[0] + 0.0, n)).collect();
    along.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let reach = 16.0 * f64::EPSILON * size;
    for (i, &(x, n)) in along.iter().enumerate() {
        let near = along[i + 1..].iter().take_while(|(y, _)| y - x <= reach);
        if let Some(&(_, m)) = near.into_iter().find(|&&(_, m)| coincide(nodes.xyz(n), nodes.xyz(m), size)) {
            return Err(mesh_error(format!(
                "TRIA : les noeuds {} et {} sont confondus (ELIM)",
                nodes.number(n),
                nodes.number(m)
            )));
        }
    }
    Ok(())
}

/// The plane of a contour and coordinates in it.
struct Frame {
    origin: [f64; 3],
    /// The axis the plane is normal to: coordinates are then the two others, as they
    /// are.
    axis: Option<usize>,
    u: [f64; 3],
    v: [f64; 3],
    normal: [f64; 3],
}

impl Frame {
    fn of(points: &[[f64; 3]]) -> Result<Self> {
        let flat = || mesh_error("TRIA : contour aligne ou degenere");
        let origin = points[0];
        let far = |score: &dyn Fn([f64; 3]) -> f64| {
            points.iter().map(|&p| sub(p, origin)).max_by(|&a, &b| score(a).total_cmp(&score(b)))
        };
        let first = far(&norm).ok_or_else(flat)?;
        let size = norm(first);
        let second = far(&|p| norm(cross(first, p))).ok_or_else(flat)?;
        let across = cross(first, second);
        if !size.is_finite() || norm(across).partial_cmp(&(1e-12 * size * size)) != Some(Ordering::Greater) {
            return Err(flat());
        }
        let mut n = unit(across)?;
        if points.iter().any(|&p| dot(sub(p, origin), n).abs() > 1e-6 * size) {
            return Err(Error::unsupported("TRIA d'un contour non plan"));
        }
        let axis = (0..3).find(|&k| points.iter().all(|p| p[k] == origin[k]));
        // Toward +Z when that means something, else toward the largest component.
        let lead = (0..3).max_by(|&a, &b| n[a].abs().total_cmp(&n[b].abs())).unwrap_or(2);
        let toward = if n[2].abs() > 1e-9 { n[2] } else { n[lead] };
        if toward < 0.0 {
            n = scale(n, -1.0);
        }
        if let Some(k) = axis {
            n = [0.0; 3];
            n[k] = 1.0;
        }
        let seed = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let u = unit(sub(seed, scale(n, dot(seed, n))))?;
        Ok(Self { origin, axis, u, v: cross(n, u), normal: n })
    }

    fn flatten(&self, p: [f64; 3]) -> P2 {
        match self.axis {
            Some(k) => [p[(k + 1) % 3], p[(k + 2) % 3]],
            None => {
                let d = sub(p, self.origin);
                [dot(d, self.u), dot(d, self.v)]
            }
        }
    }

    fn lift(&self, [x, y]: P2) -> [f64; 3] {
        match self.axis {
            Some(k) => {
                let mut p = self.origin;
                p[(k + 1) % 3] = x;
                p[(k + 2) % 3] = y;
                p
            }
            None => add(self.origin, add(scale(self.u, x), scale(self.v, y))),
        }
    }
}

/// The edges of a graph whose removal would cut it: they belong to no closed line.
fn bridges(count: usize, edges: &[Edge]) -> HashSet<Edge> {
    let mut near = vec![Vec::new(); count];
    for (i, &(a, b)) in edges.iter().enumerate() {
        near[a].push((b, i));
        near[b].push((a, i));
    }
    let (mut order, mut low) = (vec![0; count], vec![0; count]);
    let mut clock = 0;
    let mut out = HashSet::new();
    for root in 0..count {
        if order[root] != 0 {
            continue;
        }
        clock += 1;
        (order[root], low[root]) = (clock, clock);
        // Node, edge it was reached by, next neighbour to see.
        let mut stack = vec![(root, usize::MAX, 0)];
        while let Some(top) = stack.last_mut() {
            let (at, by, next) = *top;
            if let Some(&(to, e)) = near[at].get(next) {
                top.2 += 1;
                if e == by {
                } else if order[to] == 0 {
                    clock += 1;
                    (order[to], low[to]) = (clock, clock);
                    stack.push((to, e, 0));
                } else {
                    low[at] = low[at].min(order[to]);
                }
                continue;
            }
            stack.pop();
            if let Some(&(parent, ..)) = stack.last() {
                low[parent] = low[parent].min(low[at]);
                if low[at] > order[parent] {
                    out.insert(edge(parent, at));
                }
            }
        }
    }
    out
}

/// Refuses segments that cross, touch or run along each other.
fn check_simple(mesh_points: &[P2], edges: &[Edge]) -> Result<()> {
    let crossed = || mesh_error("TRIA : contour croise, qui se touche ou se recouvre");
    let turn = |a: usize, b: usize, c: usize| orient2d(mesh_points[a], mesh_points[b], mesh_points[c]);
    let bounds: Vec<[P2; 2]> = edges
        .iter()
        .map(|&(a, b)| {
            let (p, q) = (mesh_points[a], mesh_points[b]);
            [[p[0].min(q[0]), p[1].min(q[1])], [p[0].max(q[0]), p[1].max(q[1])]]
        })
        .collect();
    let slack = 16.0 * f64::EPSILON * mesh_points.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
    for (i, &(a, b)) in edges.iter().enumerate() {
        let [low, high] = bounds[i];
        // A node on a segment it does not end.
        for (n, p) in mesh_points.iter().enumerate() {
            if n == a || n == b || (0..2).any(|k| p[k] < low[k] - slack || p[k] > high[k] + slack) {
                continue;
            }
            let at = [a, b, n].map(|i| [mesh_points[i][0], mesh_points[i][1], 0.0]);
            let size = [0, 1, 2].map(|k| at.iter().fold(0.0_f64, |m, p| m.max(p[k].abs())));
            if normal(at, size).is_none() {
                return Err(crossed());
            }
        }
        for (j, &(c, d)) in edges.iter().enumerate().skip(i + 1) {
            let apart = |k: usize| high[k] < bounds[j][0][k] || bounds[j][1][k] < low[k];
            if [c, d].contains(&a) || [c, d].contains(&b) || apart(0) || apart(1) {
                continue;
            }
            let (s, t, u, v) = (turn(a, b, c), turn(a, b, d), turn(c, d, a), turn(c, d, b));
            if s != t && u != v && ![s, t, u, v].contains(&Ordering::Equal) {
                return Err(crossed());
            }
        }
    }
    Ok(())
}

/// `TRIA` of a mesh of points: their Delaunay triangulation, all in one plane `z`
/// constant.
pub fn triangulate_points(nodes: &mut NodeStore, points: &Mesh, color: &str) -> Result<Mesh> {
    let ids = points.nodes();
    if ids.len() > MAX_CLOUD {
        return Err(mesh_error(format!("TRIA : {MAX_CLOUD} points au plus")));
    }
    check_apart(nodes, &ids)?;
    let z = ids.first().map_or(0.0, |&n| nodes.xyz(n)[2]);
    if ids.iter().any(|&n| nodes.xyz(n)[2] != z) {
        return Err(Error::unsupported("TRIA d'un nuage de points non plan (TET4)"));
    }
    let flat: Vec<P2> = ids.iter().map(|&n| [nodes.xyz(n)[0], nodes.xyz(n)[1]]).collect();
    let mut mesh = Delaunay::new(flat)?;
    mesh.unflatten()?;
    let conn: Vec<NodeId> = mesh.kept().flat_map(|t| t.map(|i| ids[i])).collect();
    let used: HashSet<NodeId> = conn.iter().copied().collect();
    if used.len() != ids.len() {
        return Err(mesh_error("TRIA : points presque alignes, ils ne portent aucun triangle sain"));
    }
    Ok(Mesh::single(Zone::new(ElemKind::Tri3, color, conn)))
}

/// `TRIA` of a contour of segments: closed lines bound the domain, holes included by
/// the even-odd rule, open lines inside it are kept as edges. No node is added on
/// them; nodes are added inside to improve the triangles.
pub fn triangulate_contour(nodes: &mut NodeStore, contour: &Mesh, asked: &Tria) -> Result<Mesh> {
    if contour.filled().any(|z| !matches!(z.kind, ElemKind::Seg2 | ElemKind::Seg3)) {
        return Err(Error::unsupported("TRIA d'autres elements que SEG2, SEG3 ou POI1"));
    }
    let quadratic = asked.quadratic || contour.filled().any(|z| z.kind == ElemKind::Seg3);
    // The nodes at the ends of the segments, and the segments between them.
    let mut ids: Vec<NodeId> = Vec::new();
    let mut rank: HashMap<NodeId, usize> = HashMap::new();
    let mut edges: Vec<Edge> = Vec::new();
    let mut middles: HashMap<Edge, NodeId> = HashMap::new();
    let mut seen: HashSet<Edge> = HashSet::new();
    for zone in contour.filled() {
        for e in zone.elements() {
            let [a, b] = [e[0], e[e.len() - 1]].map(|n| {
                *rank.entry(n).or_insert_with(|| {
                    ids.push(n);
                    ids.len() - 1
                })
            });
            if a == b {
                return Err(mesh_error("TRIA : un segment a ses deux extremites confondues"));
            }
            let key = edge(a, b);
            let middle = (e.len() == 3).then(|| e[1]);
            if seen.insert(key) {
                edges.push(key);
                middles.extend(middle.map(|m| (key, m)));
            } else if middles.get(&key).copied() != middle {
                return Err(mesh_error(
                    "TRIA : deux segments joignent les memes noeuds par des milieux differents",
                ));
            }
        }
    }
    if edges.is_empty() {
        return Err(mesh_error("TRIA : contour vide"));
    }
    if middles.values().any(|n| rank.contains_key(n)) {
        return Err(mesh_error("TRIA : un milieu de segment est aussi une extremite"));
    }
    let mut all = ids.clone();
    all.extend(edges.iter().filter_map(|key| middles.get(key)));
    if all.len() > MAX_CONTOUR {
        return Err(mesh_error(format!("TRIA : contour de {MAX_CONTOUR} noeuds au plus")));
    }
    check_apart(nodes, &all)?;
    let open = bridges(ids.len(), &edges);
    let boundary: HashSet<Edge> = edges.iter().copied().filter(|e| !open.contains(e)).collect();
    if boundary.is_empty() {
        return Err(mesh_error("TRIA : le contour n'est pas ferme"));
    }
    let mut degree = vec![0; ids.len()];
    for &(a, b) in &boundary {
        degree[a] += 1;
        degree[b] += 1;
    }
    if degree.iter().any(|&d| d != 0 && d != 2) {
        return Err(Error::unsupported(
            "TRIA : lignes fermees qui se touchent ou se ramifient (cloison entre deux bords)",
        ));
    }
    let xyz: Vec<[f64; 3]> = all.iter().map(|&n| nodes.xyz(n)).collect();
    let frame = Frame::of(&xyz)?;
    let points: Vec<P2> = xyz[..ids.len()].iter().map(|&p| frame.flatten(p)).collect();
    check_simple(&points, &edges)?;
    if !middles.is_empty() {
        check_curves(&frame, nodes, &points, &edges, &middles)?;
    }
    let mut mesh = Delaunay::new(points)?;
    for &(a, b) in &edges {
        mesh.impose(a, b)?;
    }
    mesh.carve(&boundary)?;
    mesh.unflatten()?;
    // Every node added inside adds one node to a TRI3 mesh, four to a TRI6 one.
    let initial = if quadratic {
        let inner = mesh.edges.keys().filter(|k| !mesh.fixed.contains(k)).count();
        all.len() + inner + edges.iter().filter(|k| !middles.contains_key(k)).count()
    } else {
        all.len()
    };
    let most = match asked.max_nodes {
        Some(n) if n < initial => {
            return Err(mesh_error(format!(
                "TRIA : N1 = {n} alors que le maillage a au moins {initial} noeuds"
            )));
        }
        Some(n) => ((n - initial) / if quadratic { 4 } else { 1 }).min(MAX_INTERIOR),
        None => MAX_INTERIOR,
    };
    let count = ids.len();
    mesh.refine(most);
    mesh.unflatten()?;
    if asked.max_nodes.is_none() && mesh.points.len() - count >= MAX_INTERIOR {
        return Err(mesh_error("TRIA : trop de noeuds interieurs, contour trop irregulier (donner N1)"));
    }
    nodes.reserve(mesh.points.len() - count)?;
    for &p in &mesh.points[count..] {
        ids.push(nodes.add(frame.lift(p), asked.density)?);
    }
    let triangles: Vec<[usize; 3]> = mesh.kept().collect();
    let kind = if quadratic { ElemKind::Tri6 } else { ElemKind::Tri3 };
    check_connectivity(kind, triangles.len())?;
    let mut conn = Vec::new();
    for t in &triangles {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            conn.push(ids[a]);
            if quadratic {
                let key = edge(a, b);
                let middle = match middles.get(&key) {
                    Some(&m) => m,
                    None => {
                        let (p, q) = (nodes.xyz(ids[a]), nodes.xyz(ids[b]));
                        let m = nodes.add(scale(add(p, q), 0.5), asked.density)?;
                        middles.insert(key, m);
                        m
                    }
                };
                conn.push(middle);
            }
        }
    }
    if quadratic {
        let bent = conn.as_chunks::<6>().0.iter().any(|e| {
            let at: Vec<[f64; 3]> = e.iter().map(|&n| sub(nodes.xyz(n), frame.origin)).collect();
            turns_back(ElemKind::Tri6, &at, frame.normal)
        });
        if bent {
            return Err(mesh_error(
                "TRIA : elements TRI6 retournes par la courbure du contour, a decouper plus finement",
            ));
        }
    }
    Ok(Mesh::single(Zone::new(kind, asked.color, conn)))
}

/// Refuses curved segments that cross each other where their chords do not.
fn check_curves(
    frame: &Frame,
    nodes: &NodeStore,
    points: &[P2],
    edges: &[Edge],
    middles: &HashMap<Edge, NodeId>,
) -> Result<()> {
    let sides: Vec<Side> = edges
        .iter()
        .map(|&(a, b)| {
            let (p, q) = (points[a], points[b]);
            let straight = [0, 1].map(|k| 0.5 * (p[k] + q[k]));
            let control = middles.get(&(a, b)).map_or(straight, |&m| {
                let m = frame.flatten(nodes.xyz(m));
                [0, 1].map(|k| 2.0 * m[k] - straight[k])
            });
            [p, control, q]
        })
        .collect();
    let crossed = || mesh_error("TRIA : contour croise par la courbure de ses segments");
    for (i, &(a, b)) in edges.iter().enumerate() {
        for (j, &(c, d)) in edges.iter().enumerate().skip(i + 1) {
            let meet = match [a == c, a == d, b == c, b == d] {
                [false, false, false, false] => sides_meet(sides[i], sides[j], HALVINGS),
                [a_c, a_d, b_c, _] => {
                    let back = |[p, m, q]: Side| [q, m, p];
                    // Both sides are turned so that the first ends where the second starts.
                    let first = if a_c || a_d { back(sides[i]) } else { sides[i] };
                    let second = if a_d || (!a_c && !b_c) { back(sides[j]) } else { sides[j] };
                    neighbours_meet(first, second, HALVINGS)
                }
            };
            if meet {
                return Err(crossed());
            }
        }
    }
    Ok(())
}
