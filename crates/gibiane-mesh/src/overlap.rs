//! Checks that a volume goes on outside another one.

use crate::skin;
use crate::topology::{signed_volume, sorted};
use crate::{area_vector, mesh_error, simplices};
use gibiane_core::mesh::{add, cross, dot, norm, scale, sub, unit};
use gibiane_core::{ElemKind, Error, Mesh, NodeId, NodeStore, Result};
use std::cell::OnceCell;
use std::collections::hash_map::Entry;
use std::collections::{HashMap, HashSet};
use std::rc::Rc;

type P3 = [f64; 3];

/// What cutting two solids, or looking at many, tells of a shared volume.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum OverlapResult {
    Disjoint,
    /// Proven: a point of one is inside the other.
    Overlap,
    /// Not settled within the budget: nothing is known.
    Inconclusive,
}

struct Solid<'a> {
    kind: ElemKind,
    nodes: &'a [NodeId],
    low: P3,
    high: P3,
}

fn solids<'a>(nodes: &NodeStore, mesh: &'a Mesh) -> Vec<Solid<'a>> {
    let of_zone = |kind: ElemKind, e: &'a [NodeId]| {
        let corners: Vec<P3> = kind.corners().iter().map(|&k| nodes.xyz(e[k])).collect();
        let (mut low, mut high) = bounds(&corners);
        // An edge leaves its chord by its bulge times a function from 0 to 1. Over the
        // edges of an element, these functions add up to 3 at most.
        let (mut inward, mut outward) = ([0.0_f64; 3], [0.0_f64; 3]);
        for edge in kind.edges().iter().filter(|_| kind.is_quadratic()) {
            let [a, middle, b] = [0, 1, 2].map(|k| nodes.xyz(e[edge[k]]));
            for k in 0..3 {
                let bulge = 0.5 * ((middle[k] - a[k]) + (middle[k] - b[k]));
                (inward[k], outward[k]) = (inward[k].min(bulge), outward[k].max(bulge));
            }
        }
        for k in 0..3 {
            (low[k], high[k]) = (low[k] + 3.0 * inward[k], high[k] + 3.0 * outward[k]);
        }
        Solid { kind, nodes: e, low, high }
    };
    mesh.filled().flat_map(|z| z.elements().map(move |e| of_zone(z.kind, e))).collect()
}

fn bounds(points: &[P3]) -> (P3, P3) {
    points.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(low, high), p| {
        ([0, 1, 2].map(|k| low[k].min(p[k])), [0, 1, 2].map(|k| high[k].max(p[k])))
    })
}

/// A face of a solid: the solid, and the way its outline turns seen from outside.
type Face = (usize, bool);

/// The faces whose nodes are all in `shared`.
fn faces_within(
    nodes: &NodeStore,
    solids: &[Solid],
    shared: &HashSet<NodeId>,
) -> Result<HashMap<Vec<NodeId>, Vec<Face>>> {
    let mut out: HashMap<Vec<NodeId>, Vec<Face>> = HashMap::new();
    for (i, solid) in solids.iter().enumerate() {
        let mut volume = None;
        for face in solid.kind.faces() {
            let face: Vec<NodeId> = face.iter().map(|&k| solid.nodes[k]).collect();
            if !face.iter().all(|n| shared.contains(n)) {
                continue;
            }
            let volume = *volume.get_or_insert_with(|| signed_volume(nodes, solid.kind, solid.nodes));
            if volume.abs() <= 1e-12 * norm(sub(solid.high, solid.low)).powi(3) {
                return Err(mesh_error("VOLU : elements plats le long du volume a prolonger"));
            }
            let first = (0..face.len()).min_by_key(|&k| face[k]).unwrap_or(0);
            let (next, previous) =
                (face[(first + 1) % face.len()], face[(first + face.len() - 1) % face.len()]);
            out.entry(sorted(&face)).or_default().push((i, (next < previous) == (volume > 0.0)));
        }
    }
    Ok(out)
}

/// Refuses two swept volumes that do not meet along whole faces, one on each side, or
/// that share more than these faces.
pub(crate) fn check_continuation(nodes: &NodeStore, a: &Mesh, b: &Mesh) -> Result<()> {
    let [in_a, in_b] = [a, b].map(|m| m.nodes().into_iter().collect::<HashSet<_>>());
    let shared: HashSet<NodeId> = in_a.intersection(&in_b).copied().collect();
    let (solids_a, solids_b) = (solids(nodes, a), solids(nodes, b));
    let faces_a = faces_within(nodes, &solids_a, &shared)?;
    let faces_b = faces_within(nodes, &solids_b, &shared)?;
    // Both ends: a volume may also close on the first face of the other one.
    for e in a.sides.iter().chain(&b.sides).flat_map(|s| s.filled()).flat_map(|z| z.elements()) {
        let key = sorted(e);
        let joins = faces_a.contains_key(&key) && faces_b.contains_key(&key);
        if !joins && e.iter().all(|n| shared.contains(n)) {
            return Err(mesh_error(
                "VOLU : les elements ajoutes n'ont pas les memes faces que le volume a prolonger (tetraedres \
                 contre CUB8 ou CU20) : garder la meme famille dans OPTI ELEM",
            ));
        }
    }
    let overlap =
        || mesh_error("VOLU : le prolongement revient dans le volume deja construit ou le recouvre");
    for (key, of_a) in &faces_a {
        let Some(of_b) = faces_b.get(key) else { continue };
        let ([(_, out_a)], [(_, out_b)]) = (of_a.as_slice(), of_b.as_slice()) else { return Err(overlap()) };
        if out_a == out_b {
            return Err(overlap());
        }
    }
    let [mut left, mut right] = [solids_a.len(), solids_b.len()].map(|n| (0..n).collect::<Vec<_>>());
    let mut cuts = HashMap::new();
    for solid in solids_a.iter().chain(&solids_b) {
        if let Entry::Vacant(place) = cuts.entry(solid.kind) {
            place.insert(Cut::new(solid.kind)?);
        }
    }
    let shapes = |solids: &[Solid]| solids.iter().map(|_| OnceCell::new()).collect::<Vec<OnceCell<Shape>>>();
    let (shapes_a, shapes_b) = (shapes(&solids_a), shapes(&solids_b));
    // Neighbours too: curved ones may meet again away from their common face.
    let meet = &mut |i: usize, j: usize| {
        let [p, q] = [(&solids_a[i], &shapes_a[i]), (&solids_b[j], &shapes_b[j])]
            .map(|(solid, shape)| shape.get_or_init(|| cuts[&solid.kind].shape(nodes, solid, false)));
        let met =
            solids_meet((&cuts[&solids_a[i].kind].basis, p), (&cuts[&solids_b[j].kind].basis, q), BUDGET);
        // Too close to tell is refused here, like an overlap.
        met != OverlapResult::Disjoint
    };
    if any_pair((&solids_a, &mut left), (&solids_b, &mut right), meet) { Err(overlap()) } else { Ok(()) }
}

/// Do two of the solids `chosen` of `mesh`, all of one kind, share some volume? Only
/// pairs where one of the two is `bent` are looked at: the nodes are taken as they are
/// stored, and these solids are not made smaller by their rounding.
///
/// The caller makes sure that solids overlap only where the surface of `chosen` crosses
/// itself. `skin`, when given, has for each solid its faces on that surface: a pair
/// whose faces are proven apart is not cut.
pub(crate) fn overlaps_itself(
    nodes: &NodeStore,
    mesh: &Mesh,
    chosen: &[usize],
    bent: &[bool],
    skin: Option<&[Vec<skin::Face>]>,
) -> Result<OverlapResult> {
    let solids = solids(nodes, mesh);
    let Some(kind) = chosen.first().map(|&i| solids[i].kind) else { return Ok(OverlapResult::Disjoint) };
    let cut = Cut::new(kind)?;
    let shapes: Vec<OnceCell<Shape>> = solids.iter().map(|_| OnceCell::new()).collect();
    let shape = |i: usize| shapes[i].get_or_init(|| cut.shape(nodes, &solids[i], true));
    let mut unsettled = false;
    // The search goes on past a pair that is not settled: another may be proven.
    let meet = &mut |i: usize, j: usize| {
        if i >= j
            || !(bent[i] || bent[j])
            || skin.is_some_and(|s| s[i].iter().all(|f| s[j].iter().all(|g| skin::apart(nodes, f, g))))
        {
            return false;
        }
        let met = solids_meet((&cut.basis, shape(i)), (&cut.basis, shape(j)), BUDGET);
        unsettled |= met == OverlapResult::Inconclusive;
        met == OverlapResult::Overlap
    };
    let found = any_pair((&solids, &mut chosen.to_vec()), (&solids, &mut chosen.to_vec()), meet);
    Ok(match (found, unsettled) {
        (true, _) => OverlapResult::Overlap,
        (false, true) => OverlapResult::Inconclusive,
        (false, false) => OverlapResult::Disjoint,
    })
}

/// Does `meet` hold for a solid of each list whose boxes overlap? The longer list is
/// halved until few pairs are left, so that lists apart cost nothing.
fn any_pair(
    (a, left): (&[Solid], &mut [usize]),
    (b, right): (&[Solid], &mut [usize]),
    meet: &mut impl FnMut(usize, usize) -> bool,
) -> bool {
    let around = |s: &[Solid], of: &[usize]| {
        of.iter().fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(low, high), &i| {
            ([0, 1, 2].map(|k| low[k].min(s[i].low[k])), [0, 1, 2].map(|k| high[k].max(s[i].high[k])))
        })
    };
    let ((low_a, high_a), (low_b, high_b)) = (around(a, left), around(b, right));
    if (0..3).any(|k| high_a[k] <= low_b[k] || high_b[k] <= low_a[k]) {
        return false;
    }
    if left.len() <= 4 && right.len() <= 4 {
        return left.iter().any(|&i| {
            right.iter().any(|&j| {
                (0..3).all(|k| a[i].low[k] < b[j].high[k] && b[j].low[k] < a[i].high[k]) && meet(i, j)
            })
        });
    }
    let halve = |s: &[Solid], of: &mut [usize], low: P3, high: P3| {
        let longest = (0..3).max_by(|&i, &j| (high[i] - low[i]).total_cmp(&(high[j] - low[j]))).unwrap_or(0);
        let middle = of.len() / 2;
        let centre = |i: usize| s[i].low[longest] + s[i].high[longest];
        of.select_nth_unstable_by(middle, |&i, &j| centre(i).total_cmp(&centre(j)));
        middle
    };
    if left.len() >= right.len() {
        let middle = halve(a, left, low_a, high_a);
        let (first, second) = left.split_at_mut(middle);
        any_pair((a, first), (b, right), meet) || any_pair((a, second), (b, right), meet)
    } else {
        let middle = halve(b, right, low_b, high_b);
        let (first, second) = right.split_at_mut(middle);
        any_pair((a, left), (b, first), meet) || any_pair((a, left), (b, second), meet)
    }
}

/// Bernstein polynomials of one degree on a tetrahedron.
struct Basis {
    degree: usize,
    /// Exponent of each barycentric coordinate.
    powers: Vec<[usize; 4]>,
    /// How many ways there are to order the factors of each.
    ways: Vec<f64>,
    places: [[[usize; 5]; 5]; 5],
}

impl Basis {
    fn new(degree: usize) -> Self {
        let mut out = Self { degree, powers: Vec::new(), ways: Vec::new(), places: [[[0; 5]; 5]; 5] };
        let factorial = |n: usize| (1..=n).product::<usize>() as f64;
        for a in 0..=degree {
            for b in 0..=degree - a {
                for c in 0..=degree - a - b {
                    let powers = [degree - a - b - c, a, b, c];
                    out.places[a][b][c] = out.powers.len();
                    out.powers.push(powers);
                    out.ways.push(factorial(degree) / powers.map(factorial).iter().product::<f64>());
                }
            }
        }
        out
    }

    fn place(&self, [_, a, b, c]: [usize; 4]) -> usize {
        self.places[a][b][c]
    }

    /// The control points of the same polynomial on another tetrahedron, whose corners
    /// have these barycentric coordinates.
    fn on(&self, points: &[P3], corners: &[[f64; 4]; 4]) -> Vec<P3> {
        let control = |powers: &[usize; 4]| {
            let mut left = points.to_vec();
            let picked = (0..4).flat_map(|i| std::iter::repeat_n(corners[i], powers[i]));
            for (used, weights) in picked.enumerate() {
                // One degree less each time. What is read comes after what is written.
                for &from in self.powers.iter().filter(|p| p[0] > used) {
                    left[self.place(from)] = (0..4).fold([0.0; 3], |sum, i| {
                        let mut next = from;
                        next[i] += 1;
                        add(sum, scale(left[self.place(next)], weights[i]))
                    });
                }
            }
            left[0]
        };
        self.powers.iter().map(control).collect()
    }
}

/// How the solids of one kind are cut in tetrahedra of their reference element, where
/// their shape functions are polynomials.
struct Cut {
    basis: Rc<Basis>,
    pieces: Vec<Piece>,
    /// Of each corner, for each of its edges, the middle node if there is one and the
    /// corner at the other end.
    edges: Vec<[(Option<usize>, usize); 3]>,
}

struct Piece {
    /// For each control point, the weights of the nodes.
    weights: Vec<Vec<f64>>,
    /// Which corners of the element are its own.
    corners: [usize; 4],
    /// Barycentric coordinates, in this tetrahedron, of the corners of the element.
    places: Vec<[f64; 4]>,
}

/// A solid cut in curved tetrahedra, as seen from its first node, and made smaller by
/// the rounding of its coordinates.
struct Shape {
    origin: P3,
    size: f64,
    /// Normals of the flat faces through the corners.
    normals: Vec<P3>,
    pieces: Vec<Vec<P3>>,
}

impl Cut {
    fn new(kind: ElemKind) -> Result<Self> {
        // The shape function of a corner of the linear element is a product of affine
        // functions, 0 or 1 at every corner: these are the bits set for the corner. That
        // of a middle node is 4 times the product of those of the two ends of its edge.
        let factors: &[u8] = match kind.linear() {
            ElemKind::Tet4 => &[1, 2, 4, 8],
            ElemKind::Pri6 => &[0b01001, 0b01010, 0b01100, 0b10001, 0b10010, 0b10100],
            ElemKind::Cub8 => {
                &[0b010101, 0b010110, 0b011010, 0b011001, 0b100101, 0b100110, 0b101010, 0b101001]
            }
            _ => return Err(Error::unsupported(format!("VOLU a partir d'un volume de {}", kind.name()))),
        };
        if kind.has_centres() {
            return Err(Error::unsupported(format!("VOLU a partir d'un volume de {}", kind.name())));
        }
        // At the points of `slots`, the symmetric multilinear form of a product.
        fn blossom(product: u8, slots: &[u8]) -> f64 {
            if product == 0 {
                return 1.0;
            }
            let (first, rest) = (product.isolate_lowest_one(), product & (product - 1));
            let with = |i: usize| {
                let others = [&slots[..i], &slots[i + 1..]].concat();
                if slots[i] & first == 0 { 0.0 } else { blossom(rest, &others) }
            };
            (0..slots.len()).map(with).sum::<f64>() / slots.len() as f64
        }
        let corners = kind.corners();
        let mut functions: Vec<(usize, u8)> = corners.iter().copied().zip(factors.iter().copied()).collect();
        let mut middles = Vec::new();
        for edge in kind.edges().iter().filter(|_| kind.is_quadratic()) {
            let of = |node: usize| functions.iter().find(|f| f.0 == node).map_or(0, |f| f.1);
            middles.push((edge[0], edge[1], edge[2], of(edge[0]) | of(edge[2])));
        }
        functions.extend(middles.iter().map(|m| (m.1, m.3)));
        let degree = functions.iter().map(|f| f.1.count_ones() as usize).max().unwrap_or(1);
        let basis = Basis::new(degree);
        let weights = |piece: &Vec<usize>, powers: &[usize; 4]| {
            let slots: Vec<u8> = (0..4).flat_map(|i| vec![factors[piece[i]]; powers[i]]).collect();
            let mut out = vec![0.0; kind.nodes()];
            for &(node, product) in &functions[..corners.len()] {
                out[node] = blossom(product, &slots);
            }
            for &(a, middle, b, product) in &middles {
                out[middle] = 4.0 * blossom(product, &slots);
                out[a] -= 0.5 * out[middle];
                out[b] -= 0.5 * out[middle];
            }
            out
        };
        // Three of the affine functions, as coordinates of the reference element.
        let axes: [u8; 3] = match kind.linear() {
            ElemKind::Tet4 => [1, 2, 4],
            ElemKind::Pri6 => [1, 2, 8],
            _ => [1, 4, 16],
        };
        let place = |corner: usize| axes.map(|bit| f64::from(u8::from(factors[corner] & bit != 0)));
        let pieces = simplices(kind.linear())
            .iter()
            .map(|piece| {
                let own = [0, 1, 2, 3].map(|i| piece[i]);
                let first = place(own[0]);
                let gradients = inverse([1, 2, 3].map(|i| sub(place(own[i]), first)))
                    .ok_or_else(|| mesh_error("VOLU : tetraedre de reference plat"))?;
                let within = |corner: usize| {
                    let [b, c, d] = gradients.map(|g| dot(g, sub(place(corner), first)));
                    [1.0 - b - c - d, b, c, d]
                };
                Ok(Piece {
                    weights: basis.powers.iter().map(|powers| weights(piece, powers)).collect(),
                    corners: own,
                    places: (0..corners.len()).map(within).collect(),
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let edges = corners
            .iter()
            .map(|&node| {
                let mut from = kind.edges().iter().filter_map(|edge| {
                    let (a, b) = (edge[0], edge[edge.len() - 1]);
                    let end = if a == node { b } else { a };
                    let middle = kind.is_quadratic().then(|| edge[1]);
                    (a == node || b == node).then(|| (middle, corners.iter().position(|&c| c == end)))
                });
                // Three faces, so three edges, at each corner of these elements.
                [(); 3].map(|()| from.next().map_or((None, 0), |(m, end)| (m, end.unwrap_or(0))))
            })
            .collect();
        Ok(Self { basis: Rc::new(basis), pieces, edges })
    }

    /// For each corner of an element, how far it goes along each of its edges, as a part
    /// of the edge, for the faces to go inwards by the rounding of the nodes.
    ///
    /// Along an edge, the coordinate that is zero on the face of the two others goes from
    /// 0 to 1: its gradient tells how thick the element is there. No face goes further
    /// than an eighth of that.
    ///
    /// A node is off its place by `rounding` at most along each axis, so a face of normal
    /// `n` by the sum of `|n| rounding`. The volume may start from nodes rounded by an
    /// earlier sweep, and turned since: that error has any direction. The two faces that
    /// close a ring share the sum of both. More sweeps add more: four times that is left
    /// where it is less than `little`.
    fn steps(&self, kind: ElemKind, points: &[P3], rounding: P3, little: f64) -> Vec<P3> {
        let corners = kind.corners();
        // Between its nodes, a parabola may be off by up to 1.25 times what they are. The
        // worst never came up in thousands of rings, and would hide overlaps as deep: this
        // was enough for all those of two sweeps.
        let between = if kind.is_quadratic() { 1.08 } else { 1.0 };
        let part = |gradient: P3| {
            let own: f64 = (0..3).map(|k| gradient[k].abs() * rounding[k]).sum();
            let once = 0.5 * between * (own + norm(gradient) * norm(rounding));
            (4.0 * once).min(little * norm(gradient)).max(once).min(0.125)
        };
        let step = |(&node, edges): (&usize, &[(Option<usize>, usize); 3])| {
            let slopes = edges.map(|(middle, end)| {
                let chord = sub(points[corners[end]], points[node]);
                middle.map_or(chord, |m| sub(scale(sub(points[m], points[node]), 4.0), chord))
            });
            inverse(slopes).map_or([0.125; 3], |g| g.map(part))
        };
        corners.iter().zip(&self.edges).map(step).collect()
    }

    /// `exact` when the nodes are where the solid is meant to be, however far.
    fn shape(&self, nodes: &NodeStore, solid: &Solid, exact: bool) -> Shape {
        let origin = nodes.xyz(solid.nodes[0]);
        let points: Vec<P3> = solid.nodes.iter().map(|&n| sub(nodes.xyz(n), origin)).collect();
        let (low, high) = bounds(&points);
        let control = |weights: &Vec<f64>| {
            weights.iter().zip(&points).fold([0.0; 3], |sum, (&w, &p)| add(sum, scale(p, w)))
        };
        // Half of the last digit along each axis.
        let rounding = [0, 1, 2].map(|k| {
            let far = solid.nodes.iter().fold(0.0, |far: f64, &n| far.max(nodes.xyz(n)[k].abs()));
            0.5 * (far.next_up() - far)
        });
        let size = norm(sub(high, low));
        // Not when that is lost in the slack of `solids_meet`.
        let steps = (!exact && norm(rounding) > 1e-11 * size)
            .then(|| self.steps(solid.kind, &points, rounding, size / 256.0));
        // The image of a smaller element of reference, that is within this one whatever
        // the shape.
        let piece = |piece: &Piece| {
            let whole: Vec<P3> = piece.weights.iter().map(control).collect();
            let Some(steps) = &steps else { return whole };
            let smaller = piece.corners.map(|corner| {
                let from = piece.places[corner];
                [0, 1, 2, 3].map(|i| {
                    let along = |k: usize| piece.places[self.edges[corner][k].1][i] - from[i];
                    from[i] + (0..3).map(|k| steps[corner][k] * along(k)).sum::<f64>()
                })
            });
            self.basis.on(&whole, &smaller)
        };
        let corners = solid.kind.corners();
        let normal = |face: &&[usize]| {
            unit(area_vector(&face.iter().map(|&k| points[corners[k]]).collect::<Vec<_>>())).ok()
        };
        Shape {
            origin,
            size,
            normals: solid.kind.linear().faces().iter().filter_map(normal).collect(),
            pieces: self.pieces.iter().map(piece).collect(),
        }
    }
}

/// A part of a solid: the image of a tetrahedron by a polynomial, given by its control
/// points. It lies within their convex hull.
struct Cell {
    basis: Rc<Basis>,
    points: Vec<P3>,
    low: P3,
    high: P3,
    /// Its longest edge, by the numbers of its ends, and the length of that edge: at the
    /// fastest pace that the cell has anywhere in that direction. The chord would not do,
    /// for it may grow when a bent edge is cut.
    longest: ([usize; 2], f64),
    frame: OnceCell<Option<Frame>>,
    halves: OnceCell<[Rc<Cell>; 2]>,
}

/// The tetrahedron that the derivative of a cell at its centre makes of the reference
/// one. A cell of nearly constant derivative is seen as this tetrahedron, by a change
/// of coordinates of the space around it.
struct Frame {
    centre: P3,
    slopes: [P3; 3],
    /// Gradients of the last three barycentric coordinates.
    gradients: [P3; 3],
    corners: [P3; 4],
    /// Does the derivative stay near that of the centre all over the cell?
    steady: bool,
}

const EDGES: [[usize; 2]; 6] = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];

/// Gradients of coordinates that have these derivatives, unless they are flat.
fn inverse([a, b, c]: [P3; 3]) -> Option<[P3; 3]> {
    let volume = dot(a, cross(b, c));
    let flat = volume.abs() <= 1e-12 * norm(a) * norm(b) * norm(c);
    (!flat && volume.is_finite())
        .then(|| [cross(b, c), cross(c, a), cross(a, b)].map(|g| scale(g, 1.0 / volume)))
}

impl Frame {
    fn new(cell: &Cell) -> Option<Self> {
        let (centre, slopes) = cell.at([0.25; 3]);
        let gradients = inverse(slopes)?;
        let place = |l: P3| (0..3).fold([0.0; 3], |sum, i| add(sum, scale(slopes[i], l[i] - 0.25)));
        let corners = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(place);
        let mut out = Self { centre, slopes, gradients, corners, steady: true };
        out.steady = cell.derivative().all(|d| out.near([1, 2, 3].map(|i| sub(d[i], d[0]))));
        Some(out)
    }

    /// Is a derivative within a half, in norm, of that of the centre? Then the cell
    /// neither folds nor meets itself where this holds.
    fn near(&self, slopes: [P3; 3]) -> bool {
        let off: [P3; 3] = [0, 1, 2].map(|i| sub(slopes[i], self.slopes[i]));
        let entry = |r: usize, c: usize| (0..3).map(|i| off[i][r] * self.gradients[i][c]).sum::<f64>();
        (0..9).map(|k| entry(k / 3, k % 3).powi(2)).sum::<f64>() <= 0.25
    }

    fn coordinates(&self, from_centre: P3) -> P3 {
        self.gradients.map(|g| dot(g, from_centre) + 0.25)
    }

    /// How far a point is inside the tetrahedron; negative outside.
    fn depth(&self, p: P3) -> f64 {
        let l = self.coordinates(p);
        let last = scale(self.gradients.into_iter().fold([0.0; 3], add), -1.0);
        let depths = [(1.0 - l[0] - l[1] - l[2], last), (l[0], self.gradients[0]), (l[1], self.gradients[1])];
        let last = l[2] / norm(self.gradients[2]);
        depths.into_iter().map(|(l, g)| l / norm(g)).fold(last, f64::min)
    }
}

impl Cell {
    fn new(basis: Rc<Basis>, points: Vec<P3>) -> Rc<Self> {
        let (low, high) = bounds(&points);
        let mut out = Self {
            basis,
            points,
            low,
            high,
            longest: ([0, 1], 0.0),
            frame: OnceCell::new(),
            halves: OnceCell::new(),
        };
        for [i, j] in EDGES {
            let length = out.derivative().fold(0.0, |m: f64, d| m.max(norm(sub(d[j], d[i]))));
            if length > out.longest.1 {
                out.longest = ([i, j], length);
            }
        }
        Rc::new(out)
    }

    /// The control points of the derivatives along the four barycentric coordinates.
    fn derivative(&self) -> impl Iterator<Item = [P3; 4]> {
        self.basis.powers.iter().filter(|p| p[0] > 0).map(|&powers| {
            [0, 1, 2, 3].map(|i| {
                let mut next = powers;
                next[0] -= 1;
                next[i] += 1;
                scale(self.points[self.basis.place(next)], self.basis.degree as f64)
            })
        })
    }

    /// The point of barycentric coordinates `l`, the first one left out, and the
    /// derivatives there. The polynomial goes on outside the cell.
    fn at(&self, l: P3) -> (P3, [P3; 3]) {
        let mut table = [[1.0; 5]; 4];
        for (row, l) in table.iter_mut().zip([1.0 - l[0] - l[1] - l[2], l[0], l[1], l[2]]) {
            (1..5).for_each(|k| row[k] = row[k - 1] * l);
        }
        let (mut value, mut slopes) = ([0.0; 3], [[0.0; 3]; 4]);
        for ((powers, &ways), &point) in self.basis.powers.iter().zip(&self.basis.ways).zip(&self.points) {
            let term = [0, 1, 2, 3].map(|i| table[i][powers[i]]);
            value = add(value, scale(point, ways * term.iter().product::<f64>()));
            for i in (0..4).filter(|&i| powers[i] > 0) {
                let others: f64 = (0..4).filter(|&k| k != i).map(|k| term[k]).product();
                let slope = powers[i] as f64 * table[i][powers[i] - 1] * others;
                slopes[i] = add(slopes[i], scale(point, ways * slope));
            }
        }
        (value, [1, 2, 3].map(|i| sub(slopes[i], slopes[0])))
    }

    fn frame(&self) -> Option<&Frame> {
        self.frame.get_or_init(|| Frame::new(self)).as_ref()
    }

    /// Both halves, cut at the middle of the longest edge.
    fn halves(&self) -> &[Rc<Self>; 2] {
        self.halves.get_or_init(|| {
            let [i, j] = self.longest.0;
            [(i, j), (j, i)].map(|(kept, moved)| {
                let control = |powers: &[usize; 4]| {
                    // The moved corner is half of each: a binomial.
                    let n = powers[moved];
                    let (mut sum, mut choose) = ([0.0; 3], 0.5_f64.powi(n as i32));
                    for k in 0..=n {
                        let mut from = *powers;
                        (from[kept], from[moved]) = (from[kept] + k, n - k);
                        sum = add(sum, scale(self.points[self.basis.place(from)], choose));
                        choose *= (n - k) as f64 / (k + 1) as f64;
                    }
                    sum
                };
                Self::new(self.basis.clone(), self.basis.powers.iter().map(control).collect())
            })
        })
    }

    /// Where a point of space stands in the frame, by Newton's method.
    fn locate(&self, frame: &Frame, p: P3, exact: f64) -> Option<P3> {
        let mut l = frame.coordinates(sub(p, frame.centre));
        for _ in 0..12 {
            let (at, slopes) = self.at(l);
            let left = sub(p, at);
            if norm(left) <= exact {
                let place = |sum, i: usize| add(sum, scale(frame.slopes[i], l[i] - 0.25));
                return frame.near(slopes).then(|| (0..3).fold([0.0; 3], place));
            }
            let step = inverse(slopes)?.map(|g| dot(g, left));
            l = add(l, step);
        }
        None
    }

    /// Is this cell clear of `other`, by the box or a face of either?
    fn clear_of(&self, other: &Self, slack: f64) -> bool {
        if (0..3).any(|k| self.high[k] - other.low[k] <= slack || other.high[k] - self.low[k] <= slack) {
            return true;
        }
        let range = |points: &[P3], g: P3| {
            points.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &p| {
                let d = dot(g, p);
                (a.min(d), b.max(d))
            })
        };
        [self, other].into_iter().filter_map(|c| c.frame()).any(|frame| {
            let [a, b, c] = frame.gradients;
            [a, b, c, add(add(a, b), c)].into_iter().any(|g| {
                let ((a, b), (c, d)) = (range(&self.points, g), range(&other.points, g));
                b.min(d) - a.max(c) <= slack * norm(g)
            })
        })
    }

    /// Does this cell enter `other` by more than `slack`? None when that is not settled
    /// without cutting them further.
    ///
    /// This cell is brought back to the frame of `other`, through the inverse of its
    /// polynomial: `other` is a true tetrahedron there, and a curved face common to
    /// both is flat.
    fn enters(&self, other: &Self, slack: f64) -> Option<bool> {
        let frame = other.frame().filter(|f| f.steady)?;
        let locate = |l: [f64; 4]| other.locate(frame, self.at([l[1], l[2], l[3]]).0, 1e-3 * slack);
        let mix = |parts: &[(usize, f64)]| {
            let mut l = [0.0; 4];
            parts.iter().for_each(|&(i, part)| l[i] = part);
            l
        };
        let mut corners = [[0.0; 3]; 4];
        for (i, corner) in corners.iter_mut().enumerate() {
            *corner = locate(mix(&[(i, 1.0)]))?;
            if frame.depth(*corner) > slack {
                return Some(true);
            }
        }
        // The quadratic through the corners and the middles of the edges, and how far it
        // is from the tetrahedron of the corners.
        let (mut hull, mut bend) = (corners.to_vec(), 0.0_f64);
        for [i, j] in EDGES {
            let middle = locate(mix(&[(i, 0.5), (j, 0.5)]))?;
            if frame.depth(middle) > slack {
                return Some(true);
            }
            let chord = scale(add(corners[i], corners[j]), 0.5);
            hull.push(sub(scale(middle, 2.0), chord));
            bend = bend.max(2.0 * norm(sub(middle, chord)));
        }
        let third = 1.0 / 3.0;
        let quarters = EDGES.map(|[i, j]| mix(&[(i, 0.75), (j, 0.25)]));
        let faces = [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]].map(|f| mix(&f.map(|i| (i, third))));
        // Elsewhere, the cell and that quadratic.
        let mut others = Vec::with_capacity(11);
        for l in quarters.into_iter().chain(faces).chain([[0.25; 4]]) {
            let p = locate(l)?;
            if frame.depth(p) > slack {
                return Some(true);
            }
            let ends = (0..4).fold([0.0; 3], |sum, i| add(sum, scale(corners[i], l[i] * l[i])));
            let quadratic = EDGES
                .iter()
                .zip(&hull[4..])
                .fold(ends, |sum, (&[i, j], &c)| add(sum, scale(c, 2.0 * l[i] * l[j])));
            others.push((p, quadratic));
        }
        if let Some((corner, normal)) = plane_between(&frame.corners, &hull, slack) {
            // What the quadratic leaves out must be small against the gap: it is nothing
            // on a common face or edge.
            let behind = |p: &P3| dot(normal, sub(*p, corner)) < -2.0 * slack;
            let settled = !hull.iter().any(behind)
                && others.iter().all(|&(p, quadratic)| {
                    let gap = dot(normal, sub(quadratic, corner));
                    dot(normal, sub(p, quadratic)).abs() <= 0.25 * gap.max(0.0) + slack
                });
            return settled.then_some(false);
        }
        let error = others.iter().fold(0.0, |m: f64, &(p, quadratic)| m.max(norm(sub(p, quadratic))));
        plane_between(&frame.corners, &corners, slack + 2.0 * (bend + 2.0 * error)).is_none().then_some(true)
    }
}

/// A plane that leaves a tetrahedron on one side and the hull of `points` on the other,
/// less than `slack` across: a corner of the tetrahedron on it, and its normal towards
/// the points.
///
/// If there is one, there is one through a corner. The normals of the planes that
/// leave the tetrahedron behind there form a cone, that every point cuts. A plane within
/// `slack` is always found, but the one given may be beyond it: normals between those of
/// the edges of the cone are not of unit length.
fn plane_between(tetrahedron: &[P3; 4], points: &[P3], slack: f64) -> Option<(P3, P3)> {
    let unit = |v: P3| scale(v, 1.0 / norm(v).max(f64::MIN_POSITIVE));
    let outward = |i: usize| {
        let [a, b, c] = [1, 2, 3].map(|k| tetrahedron[(i + k) % 4]);
        let normal = unit(cross(sub(b, a), sub(c, a)));
        if dot(normal, sub(tetrahedron[i], a)) > 0.0 { scale(normal, -1.0) } else { normal }
    };
    let normals = [0, 1, 2, 3].map(outward);
    (0..4).find_map(|i| {
        let corner = tetrahedron[i];
        let mut cone = [1, 2, 3].map(|k| normals[(i + k) % 4]).to_vec();
        for &p in points {
            let away = sub(p, corner);
            let sides: Vec<f64> = cone.iter().map(|&n| dot(n, away) + slack).collect();
            if sides.iter().all(|&s| s >= 0.0) {
                continue;
            }
            let mut kept = Vec::with_capacity(cone.len() + 1);
            for k in 0..cone.len() {
                let next = (k + 1) % cone.len();
                let (s, t) = (sides[k], sides[next]);
                if s >= 0.0 {
                    kept.push(cone[k]);
                }
                if (s > 0.0 && t < 0.0) || (s < 0.0 && t > 0.0) {
                    kept.push(unit(add(scale(cone[k], t / (t - s)), scale(cone[next], s / (s - t)))));
                }
            }
            cone = kept;
            if cone.is_empty() {
                return None;
            }
        }
        Some((corner, unit(cone.into_iter().fold([0.0; 3], add))))
    })
}

/// Pairs of cells looked at before two solids are given up as too close to tell.
const BUDGET: usize = 200_000;

/// Do two solids share some volume?
///
/// Both are cut until each pair of cells is seen to overlap or not. Cells that only
/// touch, but not along a face or an edge of the elements, are left when they are
/// `FINEST` times smaller than the elements: curved faces that enter each other by some
/// 1e-6 of the size may pass.
fn solids_meet(
    (basis_p, p): (&Rc<Basis>, &Shape),
    (basis_q, q): (&Rc<Basis>, &Shape),
    budget: usize,
) -> OverlapResult {
    const FINEST: f64 = 1.0 / 4096.0;
    // All is measured from the first node of `p`. The coordinates were rounded when they
    // were stored, though: at 1e14 the two ends of a closed ring are 0.016 off each other.
    // The shapes were made smaller for that. It must have no part in the slack: cells are
    // cut down to less than the rounding, and would then all seem to clear each other.
    let shift = sub(q.origin, p.origin);
    let size = p.size.min(q.size);
    let slack = 1e-9 * size;
    let shifted: Vec<Vec<P3>> =
        q.pieces.iter().map(|piece| piece.iter().map(|&c| add(c, shift)).collect()).collect();
    // The plane of a face between them, when they are straight enough.
    let range = |pieces: &[Vec<P3>], n: P3| {
        pieces.iter().flatten().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &c| {
            let d = dot(n, c);
            (a.min(d), b.max(d))
        })
    };
    if p.normals.iter().chain(&q.normals).any(|&n| {
        let ((a, b), (c, d)) = (range(&p.pieces, n), range(&shifted, n));
        b.min(d) - a.max(c) <= slack
    }) {
        return OverlapResult::Disjoint;
    }
    let cells = |basis: &Rc<Basis>, pieces: &[Vec<P3>]| -> Vec<Rc<Cell>> {
        pieces.iter().map(|c| Cell::new(basis.clone(), c.clone())).collect()
    };
    let (cells_p, cells_q) = (cells(basis_p, &p.pieces), cells(basis_q, &shifted));
    let mut pairs: Vec<(Rc<Cell>, Rc<Cell>)> =
        cells_p.iter().flat_map(|c| cells_q.iter().map(move |d| (c.clone(), d.clone()))).collect();
    let mut seen = 0;
    while let Some((c, d)) = pairs.pop() {
        seen += 1;
        if seen > budget {
            return OverlapResult::Inconclusive;
        }
        if c.clear_of(&d, slack) {
            continue;
        }
        match c.enters(&d, slack) {
            Some(true) => return OverlapResult::Overlap,
            Some(false) => continue,
            None => {}
        }
        let (long_c, long_d) = (c.longest.1, d.longest.1);
        if long_c.max(long_d) <= FINEST * size {
            continue;
        }
        if long_c >= long_d {
            pairs.extend(c.halves().iter().map(|half| (half.clone(), d.clone())));
        } else {
            pairs.extend(d.halves().iter().map(|half| (c.clone(), half.clone())));
        }
    }
    OverlapResult::Disjoint
}

#[cfg(test)]
mod tests {
    use super::*;

    const KINDS: [ElemKind; 6] =
        [ElemKind::Tet4, ElemKind::Te10, ElemKind::Pri6, ElemKind::Pr15, ElemKind::Cub8, ElemKind::Cu20];

    /// Whatever the place of the nodes, the pieces go through all of them, as the
    /// element does, and halves are parts of the whole.
    #[test]
    fn pieces_follow_the_nodes_of_their_solid() {
        for kind in KINDS {
            let mut nodes = NodeStore::default();
            let place = |i: usize, k: usize| ((i * 7 + k * 5 + i * i * k) % 11) as f64;
            let element: Vec<NodeId> =
                (0..kind.nodes()).map(|i| nodes.add([0, 1, 2].map(|k| place(i, k)), 0.0).unwrap()).collect();
            let cut = Cut::new(kind).unwrap();
            let solid = Solid { kind, nodes: &element, low: [0.0; 3], high: [0.0; 3] };
            let shape = cut.shape(&nodes, &solid, false);
            let mut found: HashSet<NodeId> = HashSet::new();
            for piece in &shape.pieces {
                let cell = Cell::new(cut.basis.clone(), piece.clone());
                let ends = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
                let middles = EDGES.map(|[i, j]| scale(add(ends[i], ends[j]), 0.5));
                for l in ends.into_iter().chain(middles) {
                    let p = add(cell.at(l).0, shape.origin);
                    let same = |&&n: &&NodeId| norm(sub(p, nodes.xyz(n))) < 1e-12;
                    found.extend(element.iter().filter(same));
                }
                let [i, j] = cell.longest.0;
                let middle = scale(add(ends[i], ends[j]), 0.5);
                for (half, moved) in cell.halves().iter().zip([j, i]) {
                    assert!(norm(sub(half.at(ends[moved]).0, cell.at(middle).0)) < 1e-12);
                }
            }
            assert_eq!(found.len(), kind.nodes(), "{kind:?}");
        }
    }

    /// On another tetrahedron, a polynomial goes through the same points of space.
    #[test]
    fn a_smaller_tetrahedron_is_part_of_the_whole() {
        let corners =
            [[0.9, 0.1, 0.0, 0.0], [0.1, 0.7, 0.3, -0.1], [0.0, 0.2, 0.8, 0.0], [0.1, 0.1, 0.1, 0.7]];
        for degree in 1..=4 {
            let basis = Rc::new(Basis::new(degree));
            let points: Vec<P3> = (0..basis.powers.len())
                .map(|i| [0, 1, 2].map(|k| ((i * 7 + k * 5 + i * i * k) % 11) as f64))
                .collect();
            let part = Cell::new(basis.clone(), basis.on(&points, &corners));
            let whole = Cell::new(basis, points);
            for l in [[0.0; 3], [1.0, 0.0, 0.0], [0.2, 0.3, 0.1], [0.25; 3]] {
                let weights = [1.0 - l[0] - l[1] - l[2], l[0], l[1], l[2]];
                let place = [1, 2, 3].map(|k| (0..4).map(|i| weights[i] * corners[i][k]).sum());
                assert!(norm(sub(part.at(l).0, whole.at(place).0)) < 1e-11, "{degree} {l:?}");
            }
        }
    }

    /// Bricks of side 1 at 1e14 along `z`, where the last digit is 1/64: each face goes
    /// in by what its direction may be off, and near zero by nothing.
    #[test]
    fn solids_far_away_are_made_smaller_by_the_rounding() {
        for (kind, more) in [(ElemKind::Cub8, 1.0), (ElemKind::Cu20, 1.08)] {
            for (far, [side, top]) in [(0.0, [0.0; 2]), (1e14, [1.0 / 256.0, 1.0 / 128.0])] {
                let mut nodes = NodeStore::default();
                let corner = |k: usize| {
                    [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]].map(|[x, y]| [x, y, (k / 4) as f64])
                        [k % 4]
                };
                let mut points = vec![[0.0; 3]; kind.nodes()];
                kind.corners().iter().enumerate().for_each(|(k, &node)| points[node] = corner(k));
                for edge in kind.edges().iter().filter(|_| kind.is_quadratic()) {
                    points[edge[1]] = scale(add(points[edge[0]], points[edge[2]]), 0.5);
                }
                let element: Vec<NodeId> =
                    points.iter().map(|p| nodes.add([p[0], p[1], p[2] + far], 0.0).unwrap()).collect();
                let solid = Solid { kind, nodes: &element, low: [0.0; 3], high: [0.0; 3] };
                let (low, high) =
                    bounds(&Cut::new(kind).unwrap().shape(&nodes, &solid, false).pieces.concat());
                // Four times that is left, but for what is more than 1/256 of the size.
                for (k, once) in [side, side, top].map(|once| more * once).into_iter().enumerate() {
                    let off = f64::min(4.0 * once, 3.0_f64.sqrt() / 256.0).max(once);
                    assert!(
                        (low[k] - off).abs() < 1e-12 && (high[k] - 1.0 + off).abs() < 1e-12,
                        "{kind:?} {k}"
                    );
                }
            }
        }
    }

    /// The box of an element that bulges between its nodes holds all of it.
    #[test]
    fn boxes_hold_what_bulges_between_nodes() {
        let mut nodes = NodeStore::default();
        // One edge follows `x = 1 + y - 2 y y`, up to 1.125 at a quarter of its length.
        let side = [[1.0, 0.0], [1.0, 0.5], [0.0, 1.0]];
        let face = |z: f64| {
            [[0.0, 0.0], [0.5, 0.0], side[0], side[1], side[2], [-0.5, 1.0], [-1.0, 1.0], [-0.5, 0.5]]
                .map(|[x, y]| [x, y, z])
        };
        let rising = [[0.0, 0.0], side[0], side[2], [-1.0, 1.0]].map(|[x, y]| [x, y, 0.5]);
        let points = [face(0.0).to_vec(), rising.to_vec(), face(1.0).to_vec()].concat();
        let element: Vec<NodeId> = points.into_iter().map(|p| nodes.add(p, 0.0).unwrap()).collect();
        let mesh = Mesh::single(gibiane_core::Zone::new(ElemKind::Cu20, "DEFA", element));
        assert!(solids(&nodes, &mesh)[0].high[0] >= 1.125);
    }

    /// Running out of budget is not a proof of overlap.
    #[test]
    fn a_spent_budget_proves_nothing() {
        let mut nodes = NodeStore::default();
        let cut = Cut::new(ElemKind::Tet4).unwrap();
        let shapes = [0.0, 0.2].map(|by| {
            let element: Vec<NodeId> = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
                .iter()
                .map(|&p| nodes.add(add(p, [by; 3]), 0.0).unwrap())
                .collect();
            let solid = Solid { kind: ElemKind::Tet4, nodes: &element, low: [0.0; 3], high: [0.0; 3] };
            cut.shape(&nodes, &solid, true)
        });
        let [p, q] = [&shapes[0], &shapes[1]].map(|s| (&cut.basis, s));
        assert_eq!(solids_meet(p, q, 0), OverlapResult::Inconclusive);
        assert_eq!(solids_meet(p, q, BUDGET), OverlapResult::Overlap);
    }

    #[test]
    fn planes_pass_between_tetrahedra_that_touch() {
        let corner = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let moved = |by: P3| corner.map(|p| add(p, by));
        let between = |by: P3, slack: f64| plane_between(&corner, &moved(by), slack).is_some();
        // By a corner, along an edge, away.
        for by in [[1.0, 0.0, 0.0], [0.5, 0.5, 0.0], [2.0, 2.0, 2.0]] {
            assert!(between(by, 1e-9), "{by:?}");
        }
        assert!(!between([0.0; 3], 1e-9));
        assert!(!between([0.9, 0.0, 0.0], 1e-9));
        // Slack enough for the depth, measured across the slanted face.
        assert!(between([0.9, 0.0, 0.0], 1.01 * 0.1 / 3.0_f64.sqrt()));
    }
}
