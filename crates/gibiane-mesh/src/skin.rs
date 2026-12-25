//! Proofs that two curved triangles of a surface do not cross.
//!
//! Each `TRI6` is a quadratic Bezier triangle: it lies within the hull of its control
//! points. A proof may fail on faces that are apart; it never holds for faces that
//! cross.

use gibiane_core::mesh::{add, cross, dot, norm, scale, sub};
use gibiane_core::{NodeId, NodeStore};

type P3 = [f64; 3];

/// Corners and middles in turn: `[a, ab, b, bc, c, ca]`.
pub(crate) type Face = [NodeId; 6];

/// Least cosine, and least determinant of a derivative, taken as positive.
const MARGIN: f64 = 1e-6;

/// Do `f` and `g`, both turned the way of the surface, meet nowhere but on the corner or
/// the edge they share?
pub(crate) fn apart(nodes: &NodeStore, f: &Face, g: &Face) -> bool {
    // Control points from the first node: how far it is from zero does not count.
    let origin = nodes.xyz(f[0]);
    let control = |face: &Face| {
        let mut p = face.map(|n| sub(nodes.xyz(n), origin));
        for i in [1, 3, 5] {
            p[i] = sub(scale(p[i], 2.0), scale(add(p[i - 1], p[(i + 1) % 6]), 0.5));
        }
        p
    };
    let (p, q) = (control(f), control(g));
    let shared: Vec<usize> = [0, 2, 4].into_iter().filter(|&i| [g[0], g[2], g[4]].contains(&f[i])).collect();
    match *shared.as_slice() {
        [] => on_one_side(p.iter().flat_map(|&a| q.iter().map(move |&b| sub(a, b))).collect()),
        // A plane through the shared corner: one face on each side of it.
        [v] => {
            let other = (0..6).filter(|&i| g[i] != f[v]).map(|i| sub(p[v], q[i]));
            on_one_side((0..6).filter(|&i| i != v).map(|i| sub(p[i], p[v])).chain(other).collect())
        }
        // The middle of the shared edge must be shared too.
        [a, b] => {
            let middle = if b - a == 2 { a + 1 } else { 5 };
            g.contains(&f[middle]) && one_sheet((f, &p), (g, &q))
        }
        _ => false,
    }
}

/// Is there a direction that all these vectors go along? Then a plane parts what they
/// were taken between.
fn on_one_side(mut vectors: Vec<P3>) -> bool {
    for v in &mut vectors {
        let length = norm(*v);
        if length <= 0.0 {
            return false;
        }
        *v = scale(*v, 1.0 / length);
    }
    let mut direction = vectors.iter().copied().fold([0.0; 3], add);
    for _ in 0..256 {
        let along = |v: &P3| dot(direction, *v);
        let Some(&worst) = vectors.iter().min_by(|a, b| along(a).total_cmp(&along(b))) else { break };
        if along(&worst) > MARGIN * norm(direction) {
            return true;
        }
        direction = add(direction, worst);
    }
    false
}

/// Two faces with a common edge, seen along their mean normal. Over the two flat
/// triangles of their corners, which must make a convex quadrangle, the map to the
/// curved faces is one to one if its derivative has a positive definite symmetric part.
/// That derivative is affine over each face, so its three corners tell.
fn one_sheet((f, p): (&Face, &[P3; 6]), (g, q): (&Face, &[P3; 6])) -> bool {
    let normal = |p: &[P3; 6]| {
        let n = cross(sub(p[2], p[0]), sub(p[4], p[0]));
        scale(n, 1.0 / norm(n))
    };
    let n = add(normal(p), normal(q));
    let along = sub(p[2], p[0]);
    let first = sub(along, scale(n, dot(along, n) / dot(n, n)));
    let second = cross(n, first);
    let flat = |p: &[P3; 6]| p.map(|v| [dot(v, first) / norm(first), dot(v, second) / norm(second)]);
    let (p, q) = (flat(p), flat(q));
    let minus = |a: [f64; 2], b: [f64; 2]| [a[0] - b[0], a[1] - b[1]];
    let turn = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
    // Convex: the line through the two apexes parts the ends of the shared edge.
    let apex = |face: &Face, other: &Face| [0, 2, 4].into_iter().find(|&i| !other.contains(&face[i]));
    let (Some(c), Some(d)) = (apex(f, g), apex(g, f)) else { return false };
    let [a, b] = [(c + 2) % 6, (c + 4) % 6].map(|i| p[i]);
    let parts = |from: [f64; 2], to: [f64; 2], x: [f64; 2], y: [f64; 2]| {
        turn(minus(to, from), minus(x, from)) * turn(minus(to, from), minus(y, from)) < 0.0
    };
    if !parts(p[c], q[d], a, b) || !parts(a, b, p[c], q[d]) {
        return false;
    }
    [p, q].iter().all(|p| {
        let (u, v) = (minus(p[2], p[0]), minus(p[4], p[0]));
        let area = turn(u, v);
        // Derivatives along the two barycentric coordinates, at each corner.
        let corners = [
            [minus(p[1], p[0]), minus(p[5], p[0])],
            [minus(p[2], p[1]), minus(p[3], p[1])],
            [minus(p[3], p[5]), minus(p[4], p[5])],
        ];
        area > 0.0
            && corners.iter().all(|&[s, t]| {
                // Times the inverse of the flat triangle: the identity if it is straight.
                let column = |x: f64, y: f64| [0, 1].map(|k| 2.0 * (x * s[k] + y * t[k]) / area);
                let (x, y) = (column(v[1], -u[1]), column(-v[0], u[0]));
                let mixed = 0.5 * (x[1] + y[0]);
                x[0] > MARGIN && x[0] * y[1] - mixed * mixed > MARGIN
            })
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `[a, b, c]` with straight sides, the middle of `c a` moved by `bulge`.
    fn face(nodes: &mut NodeStore, ids: &mut Vec<(P3, NodeId)>, corners: [P3; 3], bulge: P3) -> Face {
        let mut node = |p: P3| match ids.iter().find(|i| i.0 == p) {
            Some(i) => i.1,
            None => {
                ids.push((p, nodes.add(p, 0.0).unwrap()));
                ids[ids.len() - 1].1
            }
        };
        let [a, b, c] = corners;
        let middle = |p: P3, q: P3| scale(add(p, q), 0.5);
        [a, middle(a, b), b, middle(b, c), c, add(middle(c, a), bulge)].map(&mut node)
    }

    #[test]
    fn faces_that_cross_are_never_proven_apart() {
        let [o, x, y] = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let down = [1.0, -1.0, 0.0];
        for far in [0.0, 1e14] {
            let proven = |f: [P3; 3], g: [P3; 3], bulge: P3| {
                let (mut nodes, mut ids) = (NodeStore::default(), Vec::new());
                let [f, g] = [(f, [0.0; 3]), (g, bulge)]
                    .map(|(t, b)| face(&mut nodes, &mut ids, t.map(|p| add(p, [far; 3])), b));
                apart(&nodes, &f, &g)
            };
            // Along an edge, at a corner, and away from each other.
            assert!(proven([o, x, y], [x, o, down], [0.0; 3]));
            assert!(proven([o, x, y], [o, [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]], [0.0; 3]));
            let above = [o, x, y].map(|p| add(p, [0.0, 0.0, 1.0]));
            assert!(proven([o, x, y], above, [0.0; 3]));
            // Folded back onto the first face, and curved back over it.
            assert!(!proven([o, x, y], [x, o, [0.2, 0.5, 0.0]], [0.0; 3]));
            assert!(!proven([o, x, y], [x, o, down], [0.0, 2.0, 0.0]));
            // Through the first face, from a shared corner and from nowhere.
            let through = [[0.3, 0.3, -1.0], [0.3, 0.3, 1.0]];
            assert!(!proven([o, x, y], [o, through[0], through[1]], [0.0; 3]));
            assert!(!proven([o, x, y], [[1.0, 1.0, 0.0], through[0], through[1]], [0.0; 3]));
        }
    }
}
