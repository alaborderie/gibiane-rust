//! `SURF` against areas worked out by the shoelace formula: every triangle turns the
//! same way, the areas add up, and the boundary is the contour.

use gibiane_core::{ElemKind, Mesh, NodeStore, Zone};
use gibiane_mesh::{Style, triangulate};
use std::collections::{BTreeSet, HashMap};
use std::f64::consts::TAU;

type P = [f64; 2];

struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) as f64 / f64::from(1u32 << 31)
    }
}

fn turn(a: P, b: P, c: P) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// Meshes the closed polygon, its sides cut in `cuts` segments, at `offset`.
#[track_caller]
fn check(polygon: &[P], cuts: impl Fn(usize) -> usize, scale: f64, offset: f64) {
    let mut nodes = NodeStore::default();
    let mut ring = Vec::new();
    for (i, &a) in polygon.iter().enumerate() {
        let b = polygon[(i + 1) % polygon.len()];
        for k in 0..cuts(i) {
            let t = k as f64 / cuts(i) as f64;
            let p = [0, 1].map(|d| offset + scale * (a[d] + t * (b[d] - a[d])));
            ring.push((nodes.add([p[0], p[1], 0.0], scale).unwrap(), p));
        }
    }
    let n = ring.len();
    let segments: Vec<usize> = (0..n).flat_map(|i| [ring[i].0, ring[(i + 1) % n].0]).collect();
    let contour = Mesh::single(Zone::new(ElemKind::Seg2, "DEFA", segments));
    let style = Style { elem: Some(ElemKind::Tri3), color: "DEFA".to_owned() };
    let mesh = triangulate(&mut nodes, &contour, &style).unwrap_or_else(|e| panic!("{e}: {polygon:?}"));
    let local = |id: usize| [nodes.xyz(id)[0] - offset, nodes.xyz(id)[1] - offset];
    let first = local(ring[0].0);
    let expected =
        0.5 * (0..n).map(|i| turn(first, local(ring[i].0), local(ring[(i + 1) % n].0))).sum::<f64>();
    let mut total = 0.0;
    let mut sides: HashMap<(usize, usize), usize> = HashMap::new();
    let mut used = BTreeSet::new();
    for e in mesh.zones.iter().flat_map(Zone::elements) {
        let area = 0.5 * turn(local(e[0]), local(e[1]), local(e[2]));
        assert!(area.abs() > 1e-7 * scale * scale, "degenerate triangle {area:e}: {polygon:?}");
        assert!(area > 0.0, "inverted triangle: {polygon:?}");
        total += area;
        for k in 0..3 {
            let (a, b) = (e[k], e[(k + 1) % 3]);
            *sides.entry((a.min(b), a.max(b))).or_default() += 1;
        }
        used.extend(e.iter().copied());
    }
    assert!((total / expected.abs() - 1.0).abs() < 1e-9, "{total} for {expected}: {polygon:?}");
    let boundary: BTreeSet<(usize, usize)> = sides.iter().filter(|s| *s.1 == 1).map(|s| *s.0).collect();
    let given: BTreeSet<(usize, usize)> = (0..n)
        .map(|i| {
            let (a, b) = (ring[i].0, ring[(i + 1) % n].0);
            (a.min(b), a.max(b))
        })
        .collect();
    assert_eq!(boundary, given, "{polygon:?}");
    assert!(sides.values().all(|&c| c <= 2));
    assert!(ring.iter().all(|r| used.contains(&r.0)));
}

const PLACES: [(f64, f64); 4] = [(1.0, 0.0), (1.0, 1e6), (1e-6, 0.0), (1e5, -3e7)];

#[test]
fn notched_and_toothed_contours() {
    let l = [[0., 0.], [2., 0.], [2., 1.], [1., 1.], [1., 2.], [0., 2.]];
    let u = [[0., 0.], [3., 0.], [3., 2.], [2., 2.], [2., 1.], [1., 1.], [1., 2.], [0., 2.]];
    let comb = [
        [0., 0.],
        [7., 0.],
        [7., 3.],
        [6., 3.],
        [6., 1.],
        [5., 1.],
        [5., 3.],
        [4., 3.],
        [4., 1.],
        [3., 1.],
        [3., 3.],
        [2., 3.],
        [2., 1.],
        [1., 1.],
        [1., 3.],
        [0., 3.],
    ];
    let strip = [[0., 0.], [40., 0.], [40., 1.], [0., 1.]];
    for polygon in [&l[..], &u, &comb, &strip] {
        for (scale, offset) in PLACES {
            for cuts in [1, 2, 3, 7] {
                check(polygon, |_| cuts, scale, offset);
            }
            // Sides cut very unevenly.
            check(polygon, |i| if i % 3 == 0 { 17 } else { 1 }, scale, offset);
        }
    }
}

#[test]
fn random_star_shaped_contours() {
    let mut random = Random(3);
    for round in 0..200 {
        let count = 3 + round % 14;
        let polygon: Vec<P> = (0..count)
            .map(|i| {
                let a = TAU * (i as f64 + 0.8 * random.next()) / count as f64;
                let r = 0.3 + random.next();
                [r * a.cos(), r * a.sin()]
            })
            .collect();
        let (scale, offset) = PLACES[round % 4];
        check(&polygon, |i| 1 + (i + round) % 4, scale, offset);
    }
}
