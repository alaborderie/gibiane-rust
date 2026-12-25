//! `VOLU` of a closed surface, checked without trusting the code that fills it:
//! positive volumes, the enclosed volume, the given triangles as envelope, and
//! sample points that lie in one tetrahedron inside and in none outside.

use gibiane_core::{ElemKind, ErrorKind, Mesh, NodeStore, Result, Zone};
use gibiane_mesh::{envelope, fill, measure, orient};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::{PI, TAU};

type V = [f64; 3];

struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) as f64 / f64::from(1u32 << 31)
    }
}

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn six_volume(p: [V; 4]) -> f64 {
    dot(cross(sub(p[1], p[0]), sub(p[2], p[0])), sub(p[3], p[0]))
}

fn surface(points: &[V], zones: &[(ElemKind, &[usize])]) -> (NodeStore, Mesh) {
    let mut nodes = NodeStore::default();
    let ids: Vec<usize> = points.iter().map(|&p| nodes.add(p, 1.0).unwrap()).collect();
    let zones = zones
        .iter()
        .map(|&(kind, conn)| Zone::new(kind, "DEFA", conn.iter().map(|&i| ids[i]).collect()))
        .collect();
    (nodes, Mesh { zones, sides: Vec::new() })
}

fn triangles(points: &[V], conn: &[[usize; 3]]) -> (NodeStore, Mesh) {
    surface(points, &[(ElemKind::Tri3, conn.as_flattened())])
}

fn tets(mesh: &Mesh) -> Vec<[usize; 4]> {
    assert!(mesh.zones.iter().all(|z| z.kind == ElemKind::Tet4));
    mesh.zones.iter().flat_map(Zone::elements).map(|e| [e[0], e[1], e[2], e[3]]).collect()
}

fn sorted(mesh: &Mesh) -> BTreeSet<Vec<usize>> {
    mesh.zones
        .iter()
        .flat_map(Zone::elements)
        .map(|e| {
            let mut e = e.to_vec();
            e.sort_unstable();
            e
        })
        .collect()
}

/// Fills a TRI3 surface and proves the result on its own terms.
fn filled(nodes: &mut NodeStore, skin: &Mesh, samples: usize) -> Result<Mesh> {
    let out = fill(nodes, skin, false, "DEFA")?;
    let tets = tets(&out);
    let corners: Vec<[V; 4]> = tets.iter().map(|t| t.map(|n| nodes.xyz(n))).collect();
    assert!(corners.iter().all(|&p| six_volume(p) > 0.0), "a tetrahedron is flat or inverted");
    let total: f64 = corners.iter().map(|&p| six_volume(p) / 6.0).sum();
    let enclosed = measure(nodes, skin, Some(gibiane_mesh::Measure::Volume))?;
    assert!((total / enclosed - 1.0).abs() < 1e-12, "{total} for {enclosed}");
    let measured = measure(nodes, &out, None)?;
    assert!((measured / enclosed - 1.0).abs() < 1e-12, "MESU {measured} for {enclosed}");
    // Faces shared by two elements at most, and those of one are the surface.
    let mut uses: HashMap<Vec<usize>, usize> = HashMap::new();
    for t in &tets {
        for skip in 0..4 {
            let mut face: Vec<usize> = (0..4).filter(|&i| i != skip).map(|i| t[i]).collect();
            face.sort_unstable();
            *uses.entry(face).or_default() += 1;
        }
    }
    assert!(uses.values().all(|&n| n <= 2));
    assert_eq!(sorted(&envelope(&out)?), sorted(skin));
    // Every point of the box lies in as many tetrahedra as the surface winds around it.
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for n in skin.nodes() {
        for k in 0..3 {
            low[k] = low[k].min(nodes.xyz(n)[k]);
            high[k] = high[k].max(nodes.xyz(n)[k]);
        }
    }
    let mut random = Random(11);
    let turned = orient(nodes, skin, None)?;
    for _ in 0..samples {
        let q = [0, 1, 2].map(|k| low[k] + (high[k] - low[k]) * random.next());
        let angle: f64 = turned
            .zones
            .iter()
            .flat_map(Zone::elements)
            .map(|e| {
                let [a, b, c] = [0, 1, 2].map(|i| sub(nodes.xyz(e[i]), q));
                let [la, lb, lc] = [a, b, c].map(|v| dot(v, v).sqrt());
                let flat = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb;
                2.0 * dot(a, cross(b, c)).atan2(flat)
            })
            .sum();
        let inside = usize::from(angle.abs() > TAU);
        let holding = corners
            .iter()
            .filter(|p| {
                (0..4).all(|i| {
                    let mut moved = **p;
                    moved[i] = q;
                    six_volume(moved) > 0.0
                })
            })
            .count();
        assert_eq!(holding, inside, "{q:?}");
    }
    Ok(out)
}

/// The boundary of a set of unit cubes, each square cut into two triangles.
fn polycube(cells: &BTreeSet<[i32; 3]>) -> (Vec<[i32; 3]>, Vec<[usize; 3]>) {
    let mut index: BTreeMap<[i32; 3], usize> = BTreeMap::new();
    let mut points = Vec::new();
    let mut faces = Vec::new();
    for &cell in cells {
        for axis in 0..3 {
            for side in 0..2 {
                let mut next = cell;
                next[axis] += 2 * side - 1;
                if cells.contains(&next) {
                    continue;
                }
                let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
                let quad = [[0, 0], [1, 0], [1, 1], [0, 1]].map(|[du, dv]| {
                    let mut p = cell;
                    p[axis] += side;
                    p[u] += du;
                    p[v] += dv;
                    *index.entry(p).or_insert_with(|| {
                        points.push(p);
                        points.len() - 1
                    })
                });
                // Outward.
                let [a, b, c, d] = if side == 1 { quad } else { [quad[0], quad[3], quad[2], quad[1]] };
                faces.push([a, b, c]);
                faces.push([a, c, d]);
            }
        }
    }
    (points, faces)
}

fn floats(points: &[[i32; 3]]) -> Vec<V> {
    points.iter().map(|p| p.map(f64::from)).collect()
}

#[test]
fn random_crooked_polycubes_are_filled_exactly() {
    let mut random = Random(5);
    let mut done = 0;
    for round in 0..120 {
        let mut cells = BTreeSet::from([[0, 0, 0]]);
        let wanted = 2 + round % 17;
        while cells.len() < wanted {
            let from = *cells.iter().nth((random.next() * cells.len() as f64) as usize).unwrap();
            let mut next = from;
            next[(random.next() * 3.0) as usize] += if random.next() < 0.5 { -1 } else { 1 };
            cells.insert(next);
        }
        let (points, faces) = polycube(&cells);
        // Straight, then every node moved: skew faces and arbitrary diagonals.
        let spread = if round % 3 == 0 { 0.0 } else { 0.3 };
        let moved: Vec<V> =
            floats(&points).iter().map(|p| p.map(|x| x + spread * (random.next() - 0.5))).collect();
        let (mut nodes, skin) = triangles(&moved, &faces);
        match filled(&mut nodes, &skin, 60) {
            Ok(_) => done += 1,
            // Cubes that touch by an edge or a corner, or close a cavity.
            Err(e) => {
                assert!(
                    ["non variete", "pincee", "plusieurs morceaux", "recoupe"]
                        .iter()
                        .any(|why| e.message.contains(why)),
                    "round {round}: {e}"
                );
            }
        }
    }
    assert!(done >= 60, "only {done} shapes filled");
}

/// A ring of `n` by `m` quadrangles around the z axis: genus one.
fn torus(n: usize, m: usize) -> (Vec<V>, Vec<[usize; 3]>) {
    let mut points = Vec::new();
    let mut faces = Vec::new();
    for i in 0..n {
        for j in 0..m {
            let (a, b) = (TAU * i as f64 / n as f64, TAU * j as f64 / m as f64);
            let r = 3.0 + b.cos();
            points.push([r * a.cos(), r * a.sin(), b.sin()]);
            let at = |i: usize, j: usize| (i % n) * m + j % m;
            faces.push([at(i, j), at(i + 1, j), at(i + 1, j + 1)]);
            faces.push([at(i, j), at(i + 1, j + 1), at(i, j + 1)]);
        }
    }
    (points, faces)
}

#[test]
fn a_torus_and_a_sphere_are_filled() {
    for (n, m) in [(5, 3), (12, 6), (30, 12)] {
        let (points, faces) = torus(n, m);
        let (mut nodes, skin) = triangles(&points, &faces);
        filled(&mut nodes, &skin, 100).unwrap_or_else(|e| panic!("torus {n} {m}: {e}"));
    }
    // A sphere of latitude rings and two poles.
    for (n, m) in [(8, 6), (24, 16)] {
        let mut points = vec![[0.0, 0.0, -1.0], [0.0, 0.0, 1.0]];
        for j in 1..m {
            let t = PI * j as f64 / m as f64;
            for i in 0..n {
                let a = TAU * i as f64 / n as f64;
                points.push([t.sin() * a.cos(), t.sin() * a.sin(), -t.cos()]);
            }
        }
        let at = |i: usize, j: usize| 2 + (j - 1) * n + i % n;
        let mut faces = Vec::new();
        for i in 0..n {
            faces.push([0, at(i + 1, 1), at(i, 1)]);
            faces.push([1, at(i, m - 1), at(i + 1, m - 1)]);
            for j in 1..m - 1 {
                faces.push([at(i, j), at(i + 1, j), at(i + 1, j + 1)]);
                faces.push([at(i, j), at(i + 1, j + 1), at(i, j + 1)]);
            }
        }
        let (mut nodes, skin) = triangles(&points, &faces);
        filled(&mut nodes, &skin, 100).unwrap_or_else(|e| panic!("sphere {n} {m}: {e}"));
    }
}

/// A twisted prism whose side diagonals are reflex: no tetrahedron of its six nodes
/// fits inside, so it needs a node of its own.
#[test]
fn the_schonhardt_polyhedron_takes_an_interior_node() {
    for twist in [10.0f64, 30.0, 50.0] {
        let ring = |z: f64, turn: f64| {
            [0.0, 120.0, 240.0].map(|a: f64| {
                let a = (a + turn).to_radians();
                [a.cos(), a.sin(), z]
            })
        };
        let points = [ring(0.0, 0.0), ring(1.0, twist)].concat();
        let mut faces = vec![[0, 2, 1], [3, 4, 5]];
        for i in 0..3 {
            let j = (i + 1) % 3;
            faces.push([i, j, 3 + j]);
            faces.push([i, 3 + j, 3 + i]);
        }
        let (mut nodes, skin) = triangles(&points, &faces);
        let out = filled(&mut nodes, &skin, 300).unwrap();
        assert!(out.nodes().len() > 6);
    }
}

#[test]
fn a_tetrahedron_is_itself_however_it_is_turned() {
    let points = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for faces in [
        [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]],
        // Turned inside out, and with faces that do not agree.
        [[0, 1, 2], [0, 3, 1], [1, 3, 2], [2, 3, 0]],
        [[0, 1, 2], [0, 1, 3], [1, 3, 2], [2, 0, 3]],
    ] {
        let (mut nodes, skin) = triangles(&points, &faces);
        let out = filled(&mut nodes, &skin, 50).unwrap();
        assert_eq!((out.element_count(), out.nodes().len()), (1, 4));
    }
}

#[test]
fn quadrangles_are_cut_inside_themselves() {
    // An arrowhead prism: its ends are quadrangles with a reflex corner.
    let end = |z: f64| [[0.0, 0.0, z], [2.0, 1.0, z], [0.0, 2.0, z], [0.6, 1.0, z]];
    let points = [end(0.0), end(1.0)].concat();
    let quads = [0, 3, 2, 1, 4, 5, 6, 7, 0, 1, 5, 4, 1, 2, 6, 5, 2, 3, 7, 6, 3, 0, 4, 7];
    let (mut nodes, skin) = surface(&points, &[(ElemKind::Qua4, &quads)]);
    let out = fill(&mut nodes, &skin, false, "DEFA").unwrap();
    let volume = measure(&nodes, &out, None).unwrap();
    assert!((volume / 1.4 - 1.0).abs() < 1e-12, "{volume}");
    assert!(tets(&out).iter().all(|t| six_volume(t.map(|n| nodes.xyz(n))) > 0.0));
    assert_eq!(envelope(&out).unwrap().element_count(), 12);
}

#[track_caller]
fn refused(points: &[V], zones: &[(ElemKind, &[usize])], kind: ErrorKind, why: &str) {
    let (mut nodes, skin) = surface(points, zones);
    let before = nodes.len();
    let e = fill(&mut nodes, &skin, false, "DEFA").unwrap_err();
    assert_eq!(e.kind, kind, "{e}");
    assert!(e.message.contains(why), "{e} instead of {why}");
    assert_eq!(nodes.len(), before, "a refused mesh leaves no node");
}

#[test]
fn unsound_envelopes_are_refused() {
    let tet = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let sides: &[usize] = &[0, 2, 1, 0, 1, 3, 1, 2, 3, 2, 0, 3];
    let tri = ElemKind::Tri3;
    let mesh = ErrorKind::Mesh;
    let unsupported = ErrorKind::Unsupported;
    refused(&tet, &[(tri, &sides[..9])], mesh, "pas fermee");
    refused(&tet, &[(tri, &[sides, &sides[..3]].concat())], mesh, "plus de 2 faces");
    // The same face again in the place of another one.
    refused(&tet, &[(tri, &[0, 1, 2, 0, 2, 1])], mesh, "repete une face");
    refused(&tet, &[(tri, &[0, 0, 1])], mesh, "degenere");
    let thin = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    refused(&thin, &[(tri, sides)], mesh, "degenere");
    let twice = [tet[0], tet[1], tet[2], tet[3], tet[0]];
    refused(&twice, &[(tri, &[0, 2, 1, 4, 1, 3, 1, 2, 3, 2, 4, 3])], mesh, "confondus");
    // Flat: the apex on the base, so that the faces cover one another.
    let flat = [tet[0], tet[1], tet[2], [0.25, 0.25, 0.0]];
    refused(&flat, &[(tri, sides)], mesh, "recoupe");
    // Two tetrahedra: apart, sharing a node, sharing an edge, one through the other,
    // and one inside the other.
    let pair = |shift: V, scale: f64, joined: &[(usize, usize)]| {
        let second = tet.map(|p| [0, 1, 2].map(|k| scale * p[k] + shift[k]));
        let points = [tet, second].concat();
        let other: Vec<usize> =
            sides.iter().map(|&i| joined.iter().find(|j| j.0 == i).map_or(i + 4, |j| j.1)).collect();
        (points, [sides, &other].concat())
    };
    let (points, conn) = pair([5.0, 0.0, 0.0], 1.0, &[]);
    refused(&points, &[(tri, &conn)], unsupported, "plusieurs morceaux");
    let (points, conn) = pair([0.1, 0.1, 0.1], 0.2, &[]);
    refused(&points, &[(tri, &conn)], unsupported, "plusieurs morceaux");
    let (points, conn) = pair([-1.0, 0.0, 0.0], 1.0, &[(1, 0)]);
    let points: Vec<V> =
        points.iter().map(|&p| if p == [-1.0, 0.0, 0.0] { [-1.0, -0.1, 0.0] } else { p }).collect();
    refused(&points, &[(tri, &conn)], mesh, "");
    // An octahedron whose top is pushed through its bottom.
    let spikes = [[1., 0., 0.], [0., 1., 0.], [-1., 0., 0.], [0., -1., 0.], [0.9, 0.9, -1.5], [0., 0., -1.]];
    let eight = [0, 1, 4, 1, 2, 4, 2, 3, 4, 3, 0, 4, 1, 0, 5, 2, 1, 5, 3, 2, 5, 0, 3, 5];
    refused(&spikes, &[(tri, &eight)], mesh, "recoupe");
    // A projective plane on six nodes: closed, but it has no inside, and in space it
    // cannot help crossing itself.
    let plane = [
        [0, 1, 4],
        [0, 4, 3],
        [0, 3, 2],
        [0, 2, 5],
        [0, 5, 1],
        [1, 5, 3],
        [1, 3, 2],
        [1, 2, 4],
        [2, 5, 4],
        [3, 4, 5],
    ];
    let six = [tet[0], tet[1], tet[2], tet[3], [1.0, 1.0, 1.0], [2.0, 0.3, 0.7]];
    refused(&six, &[(tri, plane.as_flattened())], mesh, "recoupe");
    // A warped quadrangle, and kinds that no envelope is made of.
    let cube: Vec<V> =
        (0..8).map(|i| [f64::from((i + 1) / 2 % 2), f64::from(i / 2 % 2), f64::from(i / 4)]).collect();
    let quads: &[usize] = &[0, 3, 2, 1, 4, 5, 6, 7, 0, 1, 5, 4, 1, 2, 6, 5, 2, 3, 7, 6, 3, 0, 4, 7];
    let mut warped = cube.clone();
    warped[6] = [1.0, 1.0, 1.2];
    refused(&warped, &[(ElemKind::Qua4, quads)], mesh, "gauches");
    refused(&cube, &[(ElemKind::Cub8, &[0, 1, 2, 3, 4, 5, 6, 7])], mesh, "surface");
    refused(&cube, &[(ElemKind::Seg2, &[0, 1])], mesh, "surface");
    refused(&cube, &[(ElemKind::Qua8, &[0, 1, 2, 3, 4, 5, 6, 7])], unsupported, "QUA8");
    refused(&cube, &[(tri, &[])], mesh, "vide");
}

#[test]
fn too_large_an_envelope_is_refused_at_once() {
    let (points, faces) = torus(60, 50);
    let (mut nodes, skin) = triangles(&points, &faces);
    let e = fill(&mut nodes, &skin, false, "DEFA").unwrap_err();
    assert_eq!(e.kind, ErrorKind::Unsupported, "{e}");
}

/// The unit cube of quadrangles, one corner at height `top`, moved by `shift`.
fn quad_cube(top: f64, shift: V, along: usize) -> (NodeStore, Mesh) {
    let points: Vec<V> = (0..8)
        .map(|i| {
            let mut p = [f64::from((i + 1) / 2 % 2), f64::from(i / 2 % 2), f64::from(i / 4)];
            if i == 6 {
                p[2] = top;
            }
            // `along` takes the warped direction to another axis.
            let p = [0, 1, 2].map(|k| p[(k + along) % 3]);
            [0, 1, 2].map(|k| p[k] + shift[k])
        })
        .collect();
    let quads = [0, 3, 2, 1, 4, 5, 6, 7, 0, 1, 5, 4, 1, 2, 6, 5, 2, 3, 7, 6, 3, 0, 4, 7];
    surface(&points, &[(ElemKind::Qua4, &quads)])
}

#[test]
fn warped_quadrangles_are_refused_wherever_they_are() {
    let mut shifts = vec![[0.0; 3], [1e14; 3], [-1e14; 3]];
    for far in [1e6, 1e10, 1e14] {
        for axis in 0..3 {
            let mut shift = [0.0; 3];
            shift[axis] = far;
            shifts.push(shift);
        }
    }
    // The last two would hide the warp in the rounding of the coordinates.
    shifts.extend([[1e15, 0.0, 0.0], [0.0, 0.0, 1e16]]);
    for &shift in &shifts {
        for along in 0..3 {
            for quadratic in [false, true] {
                let (mut nodes, skin) = quad_cube(1.5, shift, along);
                let e = fill(&mut nodes, &skin, quadratic, "DEFA").unwrap_err();
                assert_eq!(e.kind, ErrorKind::Mesh, "{shift:?} {along}: {e}");
            }
        }
    }
    for shift in [[0.0; 3], [1e6; 3], [1e14, 0.0, 0.0], [1e14; 3]] {
        for quadratic in [false, true] {
            let (mut nodes, skin) = quad_cube(1.0, shift, 0);
            let out = fill(&mut nodes, &skin, quadratic, "DEFA").unwrap();
            let volume = measure(&nodes, &out, None).unwrap();
            assert!((volume - 1.0).abs() < 1e-12, "{shift:?} {quadratic}: {volume}");
        }
    }
}

/// A U of two walls around a slot 0.125 wide, in TRI6, the middles of one diagonal on
/// each wall of the slot moved `bulge` towards the other wall.
fn u_block(bulge: f64, shift: V) -> (NodeStore, Mesh) {
    let cells: BTreeSet<[i32; 3]> =
        [[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 0], [2, 1, 0]].into_iter().collect();
    let (grid, faces) = polycube(&cells);
    let at = |p: [i32; 3]| {
        let x = [0.0, 1.0, 1.125, 2.125][p[0] as usize];
        [x, f64::from(p[1]), 2.0 * f64::from(p[2])]
    };
    let mut points: Vec<V> = grid.iter().map(|&p| at(p)).collect();
    let mut middles: HashMap<(usize, usize), usize> = HashMap::new();
    let mut conn = Vec::new();
    for t in faces {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            let middle = *middles.entry((a.min(b), a.max(b))).or_insert_with(|| {
                let mut p = [0, 1, 2].map(|k| 0.5 * (points[a][k] + points[b][k]));
                let (u, v) = (points[a], points[b]);
                // A diagonal of a wall of the slot, above the bottom of the U.
                if u[1] != v[1] && u[2] != v[2] && u[0] == v[0] && p[1] == 1.5 {
                    if p[0] == 1.0 {
                        p[0] += bulge;
                    } else if p[0] == 1.125 {
                        p[0] -= bulge;
                    }
                }
                points.push(p);
                points.len() - 1
            });
            conn.extend([a, middle]);
        }
    }
    let points: Vec<V> = points.iter().map(|p| [0, 1, 2].map(|k| p[k] + shift[k])).collect();
    surface(&points, &[(ElemKind::Tri6, &conn)])
}

#[test]
fn curved_walls_that_cross_are_refused() {
    let shifts = [[0.0; 3], [1e6; 3], [1e14, 0.0, 0.0], [0.0, 0.0, 1e14]];
    for shift in shifts {
        let (mut nodes, skin) = u_block(0.075, shift);
        let e = fill(&mut nodes, &skin, true, "DEFA").unwrap_err();
        assert_eq!(e.kind, ErrorKind::Mesh, "{shift:?}: {e}");
        assert!(e.message.contains("recoupe"), "{shift:?}: {e}");
        // 0.025 of room is left between the walls.
        let (mut nodes, skin) = u_block(0.05, shift);
        let enclosed = measure(&nodes, &skin, Some(gibiane_mesh::Measure::Volume)).unwrap();
        let out = fill(&mut nodes, &skin, true, "DEFA").unwrap_or_else(|e| panic!("{shift:?}: {e}"));
        let volume = measure(&nodes, &out, None).unwrap();
        assert!((volume / enclosed - 1.0).abs() < 1e-12, "{shift:?}: {volume} for {enclosed}");
        for e in out.zones[0].elements() {
            let corners = [0, 2, 4, 9].map(|i| nodes.xyz(e[i]));
            assert!(six_volume(corners) > 0.0, "{shift:?}");
        }
    }
}

/// TRI6 of these triangles, corners and middles of the edges moved by `onto`.
fn curved(mut points: Vec<V>, faces: &[[usize; 3]], onto: impl Fn(V) -> V) -> (NodeStore, Mesh) {
    let mut middles = HashMap::new();
    let mut conn = Vec::new();
    for t in faces {
        for i in 0..3 {
            let (a, b) = (t[i], t[(i + 1) % 3]);
            let middle = *middles.entry((a.min(b), a.max(b))).or_insert_with(|| {
                points.push(onto([0, 1, 2].map(|k| 0.5 * (points[a][k] + points[b][k]))));
                points.len() - 1
            });
            conn.extend([a, middle]);
        }
    }
    surface(&points, &[(ElemKind::Tri6, &conn)])
}

fn unit(p: V) -> V {
    let n = dot(p, p).sqrt();
    p.map(|c| c / n)
}

/// The unit octahedron, each triangle cut in four `levels` times, on the unit sphere.
fn octasphere(levels: usize) -> (NodeStore, Mesh) {
    let mut points: Vec<V> =
        vec![[1., 0., 0.], [-1., 0., 0.], [0., 1., 0.], [0., -1., 0.], [0., 0., 1.], [0., 0., -1.]];
    let octahedron = [0, 2, 4, 2, 1, 4, 1, 3, 4, 3, 0, 4, 2, 0, 5, 1, 2, 5, 3, 1, 5, 0, 3, 5];
    let mut faces: Vec<[usize; 3]> = octahedron.chunks(3).map(|t| [t[0], t[1], t[2]]).collect();
    for _ in 0..levels {
        let mut middles = HashMap::new();
        let mut cut = Vec::new();
        for [a, b, c] in faces {
            let [ab, bc, ca] = [(a, b), (b, c), (c, a)].map(|(i, j)| {
                *middles.entry((i.min(j), i.max(j))).or_insert_with(|| {
                    points.push(unit([0, 1, 2].map(|k| points[i][k] + points[j][k])));
                    points.len() - 1
                })
            });
            cut.extend([[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]);
        }
        faces = cut;
    }
    curved(points, &faces, unit)
}

/// Fills with TE10, all turned the right way, of the volume of the curved surface.
#[track_caller]
fn curved_filled((mut nodes, skin): (NodeStore, Mesh)) -> f64 {
    let enclosed = measure(&nodes, &skin, Some(gibiane_mesh::Measure::Volume)).unwrap();
    let out = fill(&mut nodes, &skin, true, "DEFA").unwrap_or_else(|e| panic!("{e}"));
    let volume = measure(&nodes, &out, None).unwrap();
    assert!((volume / enclosed - 1.0).abs() < 1e-12, "{volume} for {enclosed}");
    for e in out.zones[0].elements() {
        assert!(six_volume([0, 2, 4, 9].map(|i| nodes.xyz(e[i]))) > 0.0);
    }
    volume
}

#[test]
fn curved_spheres_and_a_torus_are_filled() {
    for levels in 0..3 {
        let volume = curved_filled(octasphere(levels));
        if levels == 2 {
            assert!((volume / (4.0 * PI / 3.0) - 1.0).abs() < 2e-3, "{volume}");
        }
    }
    let (points, faces) = torus(20, 10);
    assert_eq!(faces.len(), 400);
    curved_filled(curved(points, &faces, |p| {
        let around = (p[0] * p[0] + p[1] * p[1]).sqrt();
        let centre = [3.0 * p[0] / around, 3.0 * p[1] / around, 0.0];
        let out = unit(sub(p, centre));
        [0, 1, 2].map(|k| centre[k] + out[k])
    }));
}
