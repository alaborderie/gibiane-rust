//! `TRIA` checked on random and degenerate data: triangles turn counterclockwise, meet
//! side to side, fill the domain exactly and keep the imposed segments.

use gibiane_core::exact::{incircle, orient2d};
use gibiane_core::{ElemKind, Mesh, NodeId, NodeStore, Zone};
use gibiane_mesh::{Tria, triangulate_contour, triangulate_points};
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::f64::consts::TAU;

struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) as f64 / f64::from(1u32 << 31)
    }
}

fn xy(nodes: &NodeStore, n: NodeId) -> [f64; 2] {
    [nodes.xyz(n)[0], nodes.xyz(n)[1]]
}

/// Area of the mesh, after checking that its triangles turn counterclockwise and that
/// each side is run once each way at most; returns also the sides of the border.
#[track_caller]
fn survey(nodes: &NodeStore, mesh: &Mesh) -> (f64, HashSet<(NodeId, NodeId)>) {
    let origin = xy(nodes, mesh.zones[0].conn[0]);
    let mut area = 0.0;
    let mut sides = HashSet::new();
    for e in mesh.zones.iter().flat_map(Zone::elements) {
        let p = [0, 1, 2].map(|i| xy(nodes, e[i]));
        assert_eq!(orient2d(p[0], p[1], p[2]), Ordering::Greater, "{p:?}");
        let [a, b, c] = p.map(|p| [p[0] - origin[0], p[1] - origin[1]]);
        area += 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
        for i in 0..3 {
            assert!(sides.insert((e[i], e[(i + 1) % 3])), "overlapping triangles");
        }
    }
    let border = sides.iter().copied().filter(|&(a, b)| !sides.contains(&(b, a))).collect();
    (area, border)
}

#[test]
fn random_and_gridded_clouds_are_delaunay() {
    let mut random = Random(3);
    for (round, offset) in [0.0, 1e12, 0.0, -1e12].into_iter().cycle().take(40).enumerate() {
        let mut nodes = NodeStore::default();
        // Half of the clouds sit on a coarse grid: collinear and cocircular points.
        let grid = round % 2 == 0;
        let mut taken = HashSet::new();
        let mut ids = Vec::new();
        for _ in 0..3 + round * 5 {
            let p = [0; 2].map(|_| if grid { (random.next() * 8.0).floor() } else { 8.0 * random.next() });
            if taken.insert(p.map(f64::to_bits)) {
                ids.push(nodes.add([offset + p[0], offset + p[1], 0.0], 1.0).unwrap());
            }
        }
        let Ok(mesh) = triangulate_points(&mut nodes, &Mesh::points(ids.clone(), "DEFA"), "DEFA") else {
            assert!(ids.len() < 4, "{}", ids.len());
            continue;
        };
        let (_, border) = survey(&nodes, &mesh);
        let used: HashSet<NodeId> = mesh.zones[0].conn.iter().copied().collect();
        assert_eq!(used.len(), ids.len());
        // Convex and Delaunay where coordinates are exact: elsewhere the slivers within
        // their rounding are flipped or left out of the hull.
        for &(a, b) in border.iter().filter(|_| grid || offset == 0.0) {
            for &n in &ids {
                let side = orient2d(xy(&nodes, a), xy(&nodes, b), xy(&nodes, n));
                assert_ne!(side, Ordering::Less, "{round}");
            }
        }
        for e in mesh.zones[0].elements().filter(|_| grid || offset == 0.0) {
            let p = [0, 1, 2].map(|i| xy(&nodes, e[i]));
            for &n in &ids {
                assert_ne!(
                    incircle(p[0], p[1], p[2], xy(&nodes, n)),
                    Ordering::Greater,
                    "{round} {p:?} {:?}",
                    xy(&nodes, n)
                );
            }
        }
    }
}

#[test]
fn random_stars_with_holes_and_open_lines_are_filled_exactly() {
    let mut random = Random(11);
    for round in 0..60 {
        let offset = [0.0, 1e12][round % 2];
        let mut nodes = NodeStore::default();
        let mut segments = Vec::new();
        let mut chain = |nodes: &mut NodeStore, points: &[[f64; 2]], closed: bool| -> Vec<NodeId> {
            let ids: Vec<NodeId> =
                points.iter().map(|p| nodes.add([offset + p[0], offset + p[1], 0.0], 1.0).unwrap()).collect();
            for i in 0..ids.len() - usize::from(!closed) {
                segments.extend([ids[i], ids[(i + 1) % ids.len()]]);
            }
            ids
        };
        let count = 8 + round;
        let star: Vec<[f64; 2]> = (0..count)
            .map(|i| {
                let (angle, r) = (TAU * i as f64 / count as f64, 40.0 + 60.0 * random.next());
                // Whole numbers: many exact alignments.
                [(r * angle.cos()).round(), (r * angle.sin()).round()]
            })
            .collect();
        chain(&mut nodes, &star, true);
        // A square hole, clockwise or not, and an open line that crosses no side.
        let mut hole = vec![[-8.0, -8.0], [0.0, -8.0], [8.0, -8.0], [8.0, 8.0], [-8.0, 8.0]];
        if round % 3 == 0 {
            hole.reverse();
        }
        chain(&mut nodes, &hole, true);
        let wire = chain(&mut nodes, &[[-9.0, 12.0], [0.0, 12.0], [9.0, 12.0]], false);
        let contour = Mesh::single(Zone::new(ElemKind::Seg2, "DEFA", segments.clone()));
        let asked = Tria { max_nodes: None, quadratic: false, density: 1.0, color: "DEFA" };
        let mesh =
            triangulate_contour(&mut nodes, &contour, &asked).unwrap_or_else(|e| panic!("{round}: {e}"));
        let (area, border) = survey(&nodes, &mesh);
        let shoelace = |ring: &[[f64; 2]]| {
            (0..ring.len())
                .map(|i| {
                    let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
                    0.5 * (a[0] * b[1] - a[1] * b[0])
                })
                .sum::<f64>()
        };
        let expected = shoelace(&star).abs() - 256.0;
        assert!((area / expected - 1.0).abs() < 1e-12, "{round}: {area} for {expected}");
        // The border is the two contours, nothing added on them.
        assert_eq!(border.len(), count + hole.len());
        let sides: HashMap<(NodeId, NodeId), usize> = mesh.zones[0]
            .elements()
            .flat_map(|e| (0..3).map(move |i| (e[i], e[(i + 1) % 3])))
            .map(|s| (s, 1))
            .collect();
        for pair in segments.as_chunks::<2>().0 {
            assert!(sides.contains_key(&(pair[0], pair[1])) || sides.contains_key(&(pair[1], pair[0])));
        }
        assert!(sides.contains_key(&(wire[0], wire[1])));
    }
}

/// Both signs of every zero coordinate, on a square of side 2 with a corner at the
/// origin.
#[test]
fn signed_zeros_do_not_change_the_order_of_the_points() {
    let ring = [[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [2.0, 2.0], [0.0, 2.0], [0.0, 1.0]];
    let zeros = ring.iter().flatten().filter(|x| **x == 0.0).count();
    for signs in 0..1_u32 << zeros {
        for mirror in [1.0, -1.0] {
            let mut nodes = NodeStore::default();
            let mut zero = 0;
            let ids: Vec<NodeId> = ring
                .iter()
                .map(|p| {
                    let [x, y] = p.map(|x| {
                        if x != 0.0 {
                            return mirror * x;
                        }
                        zero += 1;
                        if signs >> (zero - 1) & 1 == 1 { -0.0 } else { 0.0 }
                    });
                    nodes.add([x, y, 0.0], 1.0).unwrap()
                })
                .collect();
            let cloud = triangulate_points(&mut nodes, &Mesh::points(ids.clone(), "DEFA"), "DEFA").unwrap();
            let (area, border) = survey(&nodes, &cloud);
            assert_eq!((area, cloud.element_count(), border.len()), (4.0, 5, 7), "{signs:b}");
            let sides = (0..ids.len()).flat_map(|i| [ids[i], ids[(i + 1) % ids.len()]]).collect();
            let contour = Mesh::single(Zone::new(ElemKind::Seg2, "DEFA", sides));
            let asked = Tria { max_nodes: Some(7), quadratic: false, density: 1.0, color: "DEFA" };
            let filled = triangulate_contour(&mut nodes, &contour, &asked).unwrap();
            let (area, border) = survey(&nodes, &filled);
            assert_eq!((area, filled.element_count(), border.len()), (4.0, 5, 7), "{signs:b}");
        }
    }
}
