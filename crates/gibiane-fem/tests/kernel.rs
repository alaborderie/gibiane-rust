//! Kernel checks that do not go through the language: patch tests, rigid body
//! modes, and closed-form solutions.

use gibiane_core::*;
use gibiane_fem::*;
use std::rc::Rc;

fn model(kind: ElemKind, conn: Vec<NodeId>, physics: Physics, space: Space) -> Model {
    Model { zones: vec![ModelZone::new(Rc::new(Zone::new(kind, "DEFA", conn)), physics, space)] }
}

fn params(model: &Model, list: &[(&str, f64)]) -> ElemField {
    let list: Vec<(String, f64)> = list.iter().map(|(n, v)| ((*n).to_owned(), *v)).collect();
    characteristics(model, &list)
}

fn join(a: &Stiffness, b: &Stiffness) -> Stiffness {
    Stiffness { blocks: a.blocks.iter().chain(&b.blocks).cloned().collect(), kind: a.kind }
}

fn close(a: f64, b: f64, rtol: f64) {
    assert!((a - b).abs() <= rtol * a.abs().max(b.abs()).max(1e-30), "{a} != {b}");
}

/// Two distorted quadrilaterals (or their split into triangles) around an
/// interior node must reproduce a linear displacement exactly.
#[test]
fn elasticity_patch_test() {
    let xy = [
        [0.0, 0.0],
        [2.0, 0.1],
        [4.2, -0.2],
        [0.3, 1.9],
        [2.4, 2.3],
        [4.0, 2.0],
        [-0.1, 4.0],
        [1.8, 4.1],
        [4.1, 3.9],
    ];
    let quads = [[0, 1, 4, 3], [1, 2, 5, 4], [3, 4, 7, 6], [4, 5, 8, 7]];
    let triangles: Vec<usize> = quads.iter().flat_map(|q| [q[0], q[1], q[2], q[0], q[2], q[3]]).collect();
    for (kind, conn) in [(ElemKind::Qua4, quads.concat()), (ElemKind::Tri3, triangles)] {
        for space in [Space::PlaneStress, Space::PlaneStrain] {
            let mut nodes = NodeStore::default();
            for [x, y] in xy {
                nodes.add([x, y, 0.0], 0.0).unwrap();
            }
            let m = model(kind, conn.clone(), Physics::Elastic, space);
            let mat = params(&m, &[("YOUN", 2e11), ("NU", 0.3)]);
            let k = stiffness(&nodes, &m, &mat).unwrap();
            let border = [0, 1, 2, 3, 5, 6, 7, 8];
            let blocked = block(&mut nodes, &["UX", "UY"], &border).unwrap();
            let exact = |n: usize| {
                let [x, y, _] = nodes.xyz(n);
                (1e-3 * x + 2e-3 * y, -5e-4 * x + 3e-3 * y)
            };
            let mut imposed = NodeField::new(Nature::Diffuse);
            for n in border {
                imposed.accumulate("UX", n, exact(n).0);
                imposed.accumulate("UY", n, exact(n).1);
            }
            let load = impose(&blocked, ImposedValue::Field(&imposed)).unwrap();
            let u = &solve(&nodes, &join(&k, &blocked), &[&load], false).unwrap()[0];
            close(u.comp("UX").unwrap()[&4], exact(4).0, 1e-12);
            close(u.comp("UY").unwrap()[&4], exact(4).1, 1e-12);
            let s = stress(&nodes, &m, &mat, u).unwrap();
            let (ex, ey, gxy) = (1e-3, 3e-3, 1.5e-3);
            let shear = 2e11 / 2.6;
            for v in s.zones[0].comp("SMXY").unwrap() {
                close(*v, shear * gxy, 1e-10);
            }
            let sxx = match space {
                Space::PlaneStress => 2e11 / 0.91 * (ex + 0.3 * ey),
                _ => 2e11 / (1.3 * 0.4) * (0.7 * ex + 0.3 * ey),
            };
            for v in s.zones[0].comp("SMXX").unwrap() {
                close(*v, sxx, 1e-10);
            }
            // Supports balance each other.
            let r = reactions(&blocked, u).unwrap();
            let sum: f64 = r.comp("FX").unwrap().values().sum();
            assert!(sum.abs() < 1e-3);
        }
    }
}

/// A cube pulled along x, for every solid element.
#[test]
fn solid_uniaxial_tension() {
    let corners = [
        [0., 0., 0.],
        [1., 0., 0.],
        [1., 1., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [1., 0., 1.],
        [1., 1., 1.],
        [0., 1., 1.],
    ];
    let prisms = vec![0, 1, 2, 4, 5, 6, 0, 2, 3, 4, 6, 7];
    let tets = vec![0, 1, 3, 4, 1, 2, 3, 6, 1, 3, 4, 6, 4, 6, 7, 3, 4, 5, 6, 1];
    for (kind, conn) in [(ElemKind::Cub8, (0..8).collect()), (ElemKind::Pri6, prisms), (ElemKind::Tet4, tets)]
    {
        let mut nodes = NodeStore::default();
        for c in corners {
            nodes.add(c, 0.0).unwrap();
        }
        let m = model(kind, conn, Physics::Elastic, Space::Solid);
        let mat = params(&m, &[("YOUN", 100.0), ("NU", 0.25)]);
        let k = stiffness(&nodes, &m, &mat).unwrap();
        let mut all = join(&k, &block(&mut nodes, &["UX"], &[0, 3, 4, 7]).unwrap());
        all = join(&all, &block(&mut nodes, &["UY"], &[0, 1, 4, 5]).unwrap());
        all = join(&all, &block(&mut nodes, &["UZ"], &[0, 1, 2, 3]).unwrap());
        let pull = block(&mut nodes, &["UX"], &[1, 2, 5, 6]).unwrap();
        let load = impose(&pull, ImposedValue::Uniform(0.01)).unwrap();
        let u = &solve(&nodes, &join(&all, &pull), &[&load], false).unwrap()[0];
        close(u.comp("UY").unwrap()[&6], -0.0025, 1e-12);
        let total: f64 = reactions(&pull, u).unwrap().comp("FX").unwrap().values().sum();
        close(total, 1.0, 1e-12);
    }
}

/// Rigid motions of an oblique beam produce no force, and its stiffness is
/// symmetric.
#[test]
fn beam_rigid_modes_in_any_direction() {
    for physics in [Physics::Beam, Physics::Timoshenko] {
        let mut nodes = NodeStore::default();
        nodes.add([0.5, -1.0, 2.0], 0.0).unwrap();
        nodes.add([1.7, 0.4, 2.9], 0.0).unwrap();
        let m = model(ElemKind::Seg2, vec![0, 1], physics, Space::Solid);
        let mat = params(
            &m,
            &[("YOUN", 2e11), ("NU", 0.3), ("SECT", 1e-2), ("INRY", 3e-6), ("INRZ", 8e-6), ("TORS", 5e-6)],
        );
        let k = stiffness(&nodes, &m, &mat).unwrap();
        let data = &k.elements().next().unwrap().data();
        let largest = data.iter().fold(0.0f64, |a, v| a.max(v.abs()));
        for i in 0..12 {
            for j in 0..12 {
                assert!((data[12 * i + j] - data[12 * j + i]).abs() <= 1e-12 * largest);
            }
        }
        for mode in 0..6 {
            let mut u = [0.0; 12];
            for (n, slot) in u.as_chunks_mut::<6>().0.iter_mut().enumerate() {
                if mode < 3 {
                    slot[mode] = 1.0;
                } else {
                    let mut w = [0.0; 3];
                    w[mode - 3] = 1.0;
                    let v = gibiane_core::mesh::cross(w, nodes.xyz(n));
                    slot[..3].copy_from_slice(&v);
                    slot[mode] = 1.0;
                }
            }
            for row in data.as_chunks::<12>().0 {
                let f: f64 = row.iter().zip(&u).map(|(a, b)| a * b).sum();
                assert!(f.abs() <= 1e-10 * largest, "{physics:?} mode {mode}: {f}");
            }
        }
    }
}

/// Bending in each principal plane uses the matching inertia, whatever the
/// direction of the beam.
#[test]
fn beam_inertias_follow_the_local_frame() {
    let (e, l, f) = (2e11, 1.5, 100.0);
    let (iy, iz) = (2e-6, 9e-6);
    for (tip, vect, load, inertia) in [
        // Beam along X, Oy = Y: a load along Y bends about z.
        ([l, 0.0, 0.0], [0.0, 1.0, 0.0], "FY", iz),
        ([l, 0.0, 0.0], [0.0, 1.0, 0.0], "FZ", iy),
        ([l, 0.0, 0.0], [0.0, 0.0, 1.0], "FY", iy),
        // Beam along Z, Oy = X.
        ([0.0, 0.0, l], [1.0, 0.0, 0.0], "FX", iz),
        ([0.0, 0.0, l], [1.0, 0.0, 0.0], "FY", iy),
    ] {
        let mut nodes = NodeStore::default();
        nodes.add([0.0; 3], 0.0).unwrap();
        nodes.add(tip, 0.0).unwrap();
        let m = model(ElemKind::Seg2, vec![0, 1], Physics::Beam, Space::Solid);
        let mat = params(
            &m,
            &[
                ("YOUN", e),
                ("NU", 0.3),
                ("SECT", 1e-2),
                ("INRY", iy),
                ("INRZ", iz),
                ("TORS", 5e-6),
                ("VX", vect[0]),
                ("VY", vect[1]),
                ("VZ", vect[2]),
            ],
        );
        let k = stiffness(&nodes, &m, &mat).unwrap();
        let clamp = block(&mut nodes, &["UX", "UY", "UZ", "RX", "RY", "RZ"], &[0]).unwrap();
        let mut force = NodeField::new(Nature::Discrete);
        force.accumulate(load, 1, f);
        let u = &solve(&nodes, &join(&k, &clamp), &[&force], false).unwrap()[0];
        let moved = u.comp(gibiane_core::matrix::primal_of(load).unwrap()).unwrap()[&1];
        close(moved, f * l.powi(3) / (3.0 * e * inertia), 1e-10);
    }
}

/// One Hermite element with reduced sections adds the shear deflection
/// `FL/(GAs)`; many linear elements converge to the same value.
#[test]
fn shear_flexible_beams() {
    let (e, nu, l, f, inertia, area) = (2e11, 0.3, 1.0f64, 1e3, 1e-5, 1e-3);
    let g = e / (2.0 * (1.0 + nu));
    let exact = f * l.powi(3) / (3.0 * e * inertia) + f * l / (g * area);
    for (physics, n, tolerance) in [(Physics::Beam, 1, 1e-10), (Physics::Timoshenko, 100, 1e-4)] {
        let mut nodes = NodeStore::default();
        for i in 0..=n {
            nodes.add([l * i as f64 / n as f64, 0.0, 0.0], 0.0).unwrap();
        }
        let conn = (0..n).flat_map(|i| [i, i + 1]).collect();
        let m = model(ElemKind::Seg2, conn, physics, Space::PlaneStress);
        let mat = params(&m, &[("YOUN", e), ("NU", nu), ("SECT", area), ("SECY", area), ("INRZ", inertia)]);
        let k = stiffness(&nodes, &m, &mat).unwrap();
        let clamp = block(&mut nodes, &["UX", "UY", "RZ"], &[0]).unwrap();
        let mut force = NodeField::new(Nature::Discrete);
        force.accumulate("FY", n, f);
        let u = &solve(&nodes, &join(&k, &clamp), &[&force], false).unwrap()[0];
        close(u.comp("UY").unwrap()[&n], exact, tolerance);
    }
}

/// Exact nodal temperatures of a wall with a uniform source.
#[test]
fn conduction_with_source() {
    let (k, q, l, n) = (15.0, 2000.0, 0.4, 8);
    for (kind, space) in
        [(ElemKind::Seg2, Space::Line), (ElemKind::Seg2, Space::Solid), (ElemKind::Seg3, Space::Line)]
    {
        let step = kind.nodes() - 1;
        let mut nodes = NodeStore::default();
        for i in 0..=n * step {
            nodes.add([l * i as f64 / (n * step) as f64, 0.0, 0.0], 0.0).unwrap();
        }
        let conn: Vec<usize> = (0..n).flat_map(|e| e * step..=e * step + step).collect();
        let m = model(kind, conn, Physics::Conduction, space);
        let mat = params(&m, &[("K", k), ("SECT", 0.02)]);
        let c = conductivity(&nodes, &m, &mat).unwrap();
        let region = Mesh::single((*m.zones[0].support).clone());
        let load = source(&nodes, &m, Some(&mat), q, &region).unwrap();
        close(load.comp("Q").unwrap().values().sum(), q * l * 0.02, 1e-12);
        let ends = block(&mut nodes, &["T"], &[0, n * step]).unwrap();
        let t = &solve(&nodes, &join(&c, &ends), &[&load], false).unwrap()[0];
        for i in 1..n * step {
            let x = nodes.xyz(i)[0];
            close(t.comp("T").unwrap()[&i], q * x * (l - x) / (2.0 * k), 1e-10);
        }
    }
}

#[test]
fn repeated_and_contradictory_conditions() {
    let mut nodes = NodeStore::default();
    nodes.add([0.0; 3], 0.0).unwrap();
    nodes.add([2.0, 0.0, 0.0], 0.0).unwrap();
    let m = model(ElemKind::Seg2, vec![0, 1], Physics::Bar, Space::Line);
    let mat = params(&m, &[("YOUN", 10.0), ("SECT", 1.0)]);
    let k = stiffness(&nodes, &m, &mat).unwrap();
    let a = block(&mut nodes, &["UX"], &[0]).unwrap();
    let b = block(&mut nodes, &["UX"], &[0]).unwrap();
    let all = join(&join(&k, &a), &b);
    let mut force = NodeField::new(Nature::Discrete);
    force.accumulate("FX", 1, 5.0);
    let u = &solve(&nodes, &all, &[&force], false).unwrap()[0];
    close(u.comp("UX").unwrap()[&1], 1.0, 1e-12);
    close(reactions(&join(&a, &b), u).unwrap().comp("FX").unwrap()[&0], -5.0, 1e-12);
    let conflict = impose(&b, ImposedValue::Uniform(0.3)).unwrap();
    let e = solve(&nodes, &all, &[&conflict], false).unwrap_err();
    assert_eq!(e.kind, ErrorKind::IncompatibleConstraints);
    let free = solve(&nodes, &k, &[&force], false).unwrap_err();
    assert_eq!(free.kind, ErrorKind::SingularMatrix);
}

/// Free beams of any refinement are recognised as singular, and clamped ones of
/// the same refinement are not.
#[test]
fn singularity_detection_scales_with_refinement() {
    for n in [1usize, 16, 300, 1000] {
        let mut nodes = NodeStore::default();
        for i in 0..=n {
            nodes.add([2.0 * i as f64 / n as f64, 0.0, 0.0], 0.0).unwrap();
        }
        let conn = (0..n).flat_map(|i| [i, i + 1]).collect();
        let m = model(ElemKind::Seg2, conn, Physics::Beam, Space::PlaneStress);
        let mat = params(&m, &[("YOUN", 2.1e11), ("NU", 0.3), ("SECT", 1e-2), ("INRZ", 8e-6)]);
        let k = stiffness(&nodes, &m, &mat).unwrap();
        let mut force = NodeField::new(Nature::Discrete);
        force.accumulate("FY", n, 1e3);
        let free = solve(&nodes, &k, &[&force], false).unwrap_err();
        assert_eq!(free.kind, ErrorKind::SingularMatrix, "n = {n}");
        let clamp = block(&mut nodes, &["UX", "UY", "RZ"], &[0]).unwrap();
        let u = &solve(&nodes, &join(&k, &clamp), &[&force], false).unwrap()[0];
        // Conditioning grows like n^4: about 1e12 for the finest mesh.
        close(
            u.comp("UY").unwrap()[&n],
            1e3 * 8.0 / (3.0 * 2.1e11 * 8e-6),
            if n < 300 { 1e-9 } else { 1e-5 },
        );
        let hinge = block(&mut nodes, &["UX", "UY"], &[0]).unwrap();
        assert!(solve(&nodes, &join(&k, &hinge), &[&force], false).is_err(), "mechanism, n = {n}");
    }
}

#[test]
fn folded_and_flat_elements_are_rejected() {
    let mut nodes = NodeStore::default();
    for [x, y] in [[0.0, 0.0], [1.0, 0.0], [0.2, 0.2], [0.0, 1.0], [2.0, 0.0]] {
        nodes.add([x, y, 0.0], 0.0).unwrap();
    }
    for (kind, conn) in [(ElemKind::Qua4, vec![0, 1, 2, 3]), (ElemKind::Tri3, vec![0, 1, 4])] {
        let m = model(kind, conn, Physics::Elastic, Space::PlaneStrain);
        let mat = params(&m, &[("YOUN", 1.0), ("NU", 0.3)]);
        let e = stiffness(&nodes, &m, &mat).unwrap_err();
        assert!(matches!(e.kind, ErrorKind::Model | ErrorKind::Mesh), "{e}");
    }
}

#[test]
fn inconsistent_matrix_blocks_are_errors() {
    let mut nodes = NodeStore::default();
    nodes.add([0.0; 3], 0.0).unwrap();
    let support = Rc::new(Zone::new(ElemKind::Poi1, "DEFA", vec![0]));
    let mut force = NodeField::new(Nature::Discrete);
    force.accumulate("FX", 0, 1.0);
    let matrix = |dofs: Vec<(usize, &'static str)>, data: Vec<f64>| {
        let block = StiffBlock::Elements(ElementBlock::computed(support.clone(), dofs, data));
        Stiffness::single(block, StiffnessKind::Stiffness)
    };
    let good = matrix(vec![(0, "UX")], vec![4.0]);
    assert!(solve(&nodes, &good, &[&force], false).is_ok());
    for bad in [
        matrix(vec![], vec![]),
        matrix(vec![(0, "UX")], vec![]),
        matrix(vec![(0, "UX")], vec![1.0, 2.0]),
        matrix(vec![(1, "UX")], vec![1.0]),
    ] {
        assert_eq!(solve(&nodes, &bad, &[&force], false).unwrap_err().kind, ErrorKind::Value);
        let wanted = Wanted::Nearest { frequency: 0.0, count: 1 };
        let e = modes(&nodes, &good, &bad, wanted).err().expect("bad mass");
        assert_eq!(e.kind, ErrorKind::Value);
    }
}

/// The tangent of a response is the derivative of its forces, in every plane
/// mode, for each plastic law, with small and large displacements.
#[test]
fn tangent_is_the_derivative_of_the_forces() {
    use gibiane_core::{Behaviour, matrix::dual_of};
    let mut nodes = NodeStore::default();
    let corners = [[1.0, 0.0], [2.1, 0.1], [2.0, 1.2], [0.9, 1.0]];
    let conn = corners.iter().map(|c| nodes.add([c[0], c[1], 0.0], 0.0).unwrap()).collect::<Vec<_>>();
    let shape = [[0.0, 0.01], [0.09, -0.02], [0.12, 0.05], [-0.01, 0.03]];
    let params = [("YOUN", 1000.0), ("NU", 0.3), ("SIGY", 10.0), ("H", 80.0)];
    let params: Vec<_> = params.iter().map(|p| (p.0.to_owned(), p.1)).collect();
    for space in [Space::PlaneStress, Space::PlaneStrain, Space::Axisymmetric] {
        for behaviour in [Behaviour::Isotropic, Behaviour::PlasticIsotropic, Behaviour::PlasticKinematic] {
            for large in [false, true] {
                let support = Rc::new(Zone::new(ElemKind::Qua4, "DEFA", conn.clone()));
                let zone = ModelZone { behaviour, ..ModelZone::new(support, Physics::Elastic, space) };
                let model = Model { zones: vec![zone] };
                let material = characteristics(&model, &params);
                let body = gibiane_fem::Body::new(&model, material, large).unwrap();
                let names = space.translations();
                let field = |change: Option<(usize, usize, f64)>| {
                    let mut u = NodeField::default();
                    for (n, values) in shape.iter().enumerate() {
                        for (i, v) in values.iter().enumerate() {
                            let extra = change.filter(|c| (c.0, c.1) == (n, i)).map_or(0.0, |c| c.2);
                            u.accumulate(names[i], conn[n], v + extra);
                        }
                    }
                    u
                };
                let memory = body.initial();
                let at = |u: &NodeField| {
                    body.respond(&nodes, u, &memory, None, Some(Tangent::Consistent), 0.0, None).unwrap()
                };
                let tangent = at(&field(None)).tangent.unwrap();
                let block = tangent.elements().next().unwrap();
                let data = block.data();
                let largest = data.iter().fold(0.0f64, |m, v| m.max(v.abs()));
                let step = 1e-6;
                for (column, &(n, name)) in block.dofs.iter().enumerate() {
                    let i = names.iter().position(|x| *x == name).unwrap();
                    let sides = [step, -step].map(|h| at(&field(Some((n, i, h)))).forces);
                    for (row, &(m, other)) in block.dofs.iter().enumerate() {
                        let f = |s: &NodeField| s.comp(dual_of(other).unwrap()).unwrap()[&conn[m]];
                        let slope = (f(&sides[0]) - f(&sides[1])) / (2.0 * step);
                        let given = data[row * block.dofs.len() + column];
                        assert!(
                            (slope - given).abs() < 1e-6 * largest,
                            "{space:?} {behaviour:?} {large} ({row}, {column}): {slope} {given}"
                        );
                    }
                }
            }
        }
    }
}

/// Distorted, inclined shells: no force under a rigid motion, and an exact
/// constant bending moment from the displacements of the border.
#[test]
fn shell_patch_tests() {
    let xy = [
        [0.0, 0.0],
        [2.0, 0.1],
        [4.2, -0.2],
        [0.3, 1.9],
        [2.4, 2.3],
        [4.0, 2.0],
        [-0.1, 4.0],
        [1.8, 4.1],
        [4.1, 3.9],
    ];
    let quads = [[0, 1, 4, 3], [1, 2, 5, 4], [3, 4, 7, 6], [4, 5, 8, 7]];
    let triangles: Vec<usize> = quads.iter().flat_map(|q| [q[0], q[1], q[2], q[0], q[2], q[3]]).collect();
    // Orthonormal axes of the plane; the third one is its normal.
    let axes = [[2.0, 1.0, 2.0], [-2.0, 2.0, 1.0], [-1.0, -2.0, 2.0]].map(|a: [f64; 3]| a.map(|v| v / 3.0));
    let place = |v: [f64; 3]| -> [f64; 3] {
        std::array::from_fn(|i| axes[0][i] * v[0] + axes[1][i] * v[1] + axes[2][i] * v[2])
    };
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    };
    let names = ["UX", "UY", "UZ", "RX", "RY", "RZ"];
    for (kind, conn, physics) in
        [(ElemKind::Tri3, triangles, Physics::Dkt), (ElemKind::Qua4, quads.concat(), Physics::Coq4)]
    {
        for warp in [0.0, 0.1] {
            let mut nodes = NodeStore::default();
            for (i, [x, y]) in xy.into_iter().enumerate() {
                nodes.add(place([x, y, if i % 2 == 0 { warp } else { 0.0 }]), 0.0).unwrap();
            }
            let m = model(kind, conn.clone(), physics, Space::Solid);
            let mat = params(&m, &[("YOUN", 2e11), ("NU", 0.3), ("EPAI", 0.05)]);
            let k = stiffness(&nodes, &m, &mat).unwrap();
            let largest = diagonal(&k).unwrap().comps[0].1.values().fold(0.0f64, |m, v| m.max(*v));
            let (shift, turn) = ([1.0, -2.0, 0.5], [0.3, 0.2, -0.4]);
            let field = |at: &dyn Fn(usize) -> [f64; 6], over: &[usize]| {
                let mut u = NodeField::new(Nature::Diffuse);
                over.iter().for_each(|&n| names.iter().zip(at(n)).for_each(|(c, v)| u.accumulate(c, n, v)));
                u
            };
            let every: Vec<usize> = (0..9).collect();
            let rigid = field(
                &|n| {
                    let r = cross(turn, nodes.xyz(n));
                    std::array::from_fn(|i| if i < 3 { shift[i] + r[i] } else { turn[i - 3] })
                },
                &every,
            );
            let forces =
                internal_forces(&nodes, &m, &stress(&nodes, &m, &mat, &rigid).unwrap(), &mat).unwrap();
            let worst = forces.comps.iter().flat_map(|c| c.1.values()).fold(0.0f64, |m, v| m.max(v.abs()));
            assert!(worst < 1e-9 * largest, "{physics:?} {warp}: {worst:e} / {largest:e}");
            if warp > 0.0 {
                continue;
            }
            // w = c x^2 / 2 has slopes w,x = c x: the normal turns by -c x about y.
            let c = 1e-3;
            let bent = |n: usize| {
                let [x, _] = xy[n];
                let (w, r) = (place([0.0, 0.0, 0.5 * c * x * x]), place([0.0, -c * x, 0.0]));
                [w[0], w[1], w[2], r[0], r[1], r[2]]
            };
            let border = [0, 1, 2, 3, 5, 6, 7, 8];
            let blocked = block(&mut nodes, &names, &border).unwrap();
            let load = impose(&blocked, ImposedValue::Field(&field(&bent, &border))).unwrap();
            let u = solve(&nodes, &join(&k, &blocked), &[&load], false).unwrap().remove(0);
            for (name, v) in names.iter().zip(bent(4)) {
                let got = u.comp(name).unwrap()[&4];
                assert!((got - v).abs() < 1e-9 * c * 16.0, "{physics:?} {name}: {got:e} {v:e}");
            }
            // The trace and the energy of the moments do not depend on the axes.
            let d = 2e11 * 0.05f64.powi(3) / (12.0 * 0.91) * c;
            let s = stress(&nodes, &m, &mat, &u).unwrap();
            let comp = |name: &str| s.zones[0].comp(name).unwrap().to_vec();
            let (m11, m22, m12) = (comp("M11"), comp("M22"), comp("M12"));
            for ((a, b), t) in m11.iter().zip(&m22).zip(&m12) {
                close((a + b).abs(), 1.3 * d, 1e-6);
                close(a * a + b * b + 2.0 * t * t, 1.09 * d * d, 1e-6);
            }
        }
    }
}

/// `KSIG`, `RIGI` and `MASS` of every mechanical element are symmetric to the last
/// bit. The stress leaves some rows of `KSIG` with nothing but rounding: a pull along
/// an axis that the facets, whose own axes are oblique, do not follow.
#[test]
fn element_matrices_are_exactly_symmetric() {
    let square = [[0.0, 0.0, 0.0], [0.083, 0.0, 0.0], [0.083, 0.1, 0.0], [0.0, 0.1, 0.0]];
    let top = square.map(|[x, y, _]| [x, y, 0.07]);
    let triangles = vec![0, 1, 2, 0, 2, 3, 1, 2, 3, 2, 0, 1];
    let sides = vec![0, 1, 1, 2, 0, 2, 3, 1];
    let round = Space::Axisymmetric;
    let cases = [
        (ElemKind::Tri3, triangles.clone(), Physics::Dkt, Space::Solid),
        (ElemKind::Qua4, vec![0, 1, 2, 3], Physics::Coq4, Space::Solid),
        (ElemKind::Seg2, sides.clone(), Physics::Coq2, round),
        (ElemKind::Seg2, sides.clone(), Physics::Coq2, Space::PlaneStrain),
        (ElemKind::Seg2, sides.clone(), Physics::Beam, Space::Solid),
        (ElemKind::Seg2, sides.clone(), Physics::Beam, Space::PlaneStress),
        (ElemKind::Seg2, sides.clone(), Physics::Timoshenko, Space::Solid),
        (ElemKind::Seg2, sides.clone(), Physics::Timoshenko, Space::PlaneStress),
        (ElemKind::Seg2, sides, Physics::Bar, Space::Solid),
        (ElemKind::Tri3, triangles, Physics::Elastic, Space::PlaneStress),
        (ElemKind::Qua4, vec![0, 1, 2, 3], Physics::Elastic, round),
        (ElemKind::Cub8, (0..8).collect(), Physics::Elastic, Space::Solid),
    ];
    // As they are, then turned about every axis of space, or in the plane.
    for turn in [0.0, 0.7] {
        for (kind, conn, physics, space) in &cases {
            let (s, c) = f64::sin_cos(turn);
            let flat = space.dim() == 2;
            let mut nodes = NodeStore::default();
            for [x, y, z] in square.into_iter().chain(top) {
                let [x, y] = [c * x - s * y, s * x + c * y];
                let [y, z] = if flat { [y, 0.0] } else { [c * y - s * z, s * y + c * z] };
                // Away from the axis of revolution.
                nodes.add([x + 0.5, y, z], 0.0).unwrap();
            }
            let m = model(*kind, conn.clone(), *physics, *space);
            let list = [("YOUN", 2e11), ("NU", 0.3), ("RHO", 7800.0), ("EPAI", 0.02), ("SECT", 1e-2)];
            let inertias = [("INRY", 3e-6), ("INRZ", 8e-6), ("TORS", 5e-6)];
            let mat = params(&m, &[&list[..], &inertias[..]].concat());
            let mut u = NodeField::new(Nature::Diffuse);
            for (n, name) in m.zones[0]
                .support
                .conn
                .iter()
                .flat_map(|n| ["UX", "UY", "UZ", "UR", "RX", "RY", "RZ", "RT"].map(|name| (*n, name)))
            {
                let [x, y, _] = nodes.xyz(n);
                let pull = 1e-6 * (c * (x - 0.5) + s * y);
                let value = match name {
                    "UX" | "UR" => c * pull,
                    "UY" => s * c * pull,
                    "UZ" if flat => s * pull,
                    "UZ" => s * s * pull,
                    _ => 0.0,
                };
                u.comp_mut(name).insert(n, value);
            }
            let state = stress(&nodes, &m, &mat, &u).unwrap();
            for (what, k) in [
                ("KSIG", geometric_stiffness(&nodes, &m, &state, &mat)),
                ("RIGI", stiffness(&nodes, &m, &mat)),
                ("MASS", mass(&nodes, &m, &mat)),
            ] {
                let k = k.unwrap();
                assert!(element_data(&k).iter().any(|v| *v != 0.0), "{what} {physics:?} {space:?}");
                let symmetric = k.elements().all(|b| b.is_symmetric(|_| 1.0));
                assert!(symmetric, "{what} {physics:?} {space:?} {turn}");
            }
        }
    }
}

/// One TE10 or CU20 under an affine map of the reference element.
fn quadratic_solid(kind: ElemKind) -> (NodeStore, Vec<NodeId>, f64) {
    let corners: Vec<[f64; 3]> = if kind == ElemKind::Te10 {
        vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
    } else {
        [-1.0, 1.0]
            .iter()
            .flat_map(|&t| [[-1., -1.], [1., -1.], [1., 1.], [-1., 1.]].map(|[r, s]| [r, s, t]))
            .collect()
    };
    let affine = |[r, s, t]: [f64; 3]| [2.0 * r + 0.3 * s, 1.5 * s - 0.2 * t, 0.4 * r + t];
    let mut xyz = vec![[0.0; 3]; kind.nodes()];
    for (&at, c) in kind.corners().iter().zip(corners) {
        xyz[at] = affine(c);
    }
    for edge in kind.edges() {
        xyz[edge[1]] = [0, 1, 2].map(|k| 0.5 * (xyz[edge[0]][k] + xyz[edge[2]][k]));
    }
    let mut nodes = NodeStore::default();
    let ids = xyz.into_iter().map(|p| nodes.add(p, 0.0).unwrap()).collect();
    // 2 (1.5 + 0) - 0.3 (0 + 0.2 * 0.4)
    let det = 3.0 - 0.3 * 0.08;
    (nodes, ids, det * if kind == ElemKind::Te10 { 1.0 / 6.0 } else { 8.0 })
}

fn element_data(k: &Stiffness) -> Vec<f64> {
    match &*k.blocks[0] {
        StiffBlock::Elements(b) => b.data().into_owned(),
        StiffBlock::Constraints(_) => panic!("no element matrix"),
    }
}

/// `x^T K y` for nodal vectors.
fn form(k: &[f64], x: &[f64], y: &[f64]) -> f64 {
    k.chunks_exact(y.len())
        .zip(x)
        .map(|(row, xi)| xi * row.iter().zip(y).map(|(a, b)| a * b).sum::<f64>())
        .sum()
}

/// Mass, conduction and elastic energy of fields known in closed form.
#[test]
fn quadratic_solid_matrices_hold_exact_integrals() {
    for kind in [ElemKind::Te10, ElemKind::Cu20] {
        let (nodes, ids, volume) = quadratic_solid(kind);
        let n = kind.nodes();
        let xyz: Vec<[f64; 3]> = ids.iter().map(|&i| nodes.xyz(i)).collect();
        let heat = model(kind, ids.clone(), Physics::Conduction, Space::Solid);
        let list = params(&heat, &[("K", 3.0), ("RHO", 7.0), ("C", 2.0)]);
        let capacity = element_data(&capacity(&nodes, &heat, &list).unwrap());
        let conduction = element_data(&conductivity(&nodes, &heat, &list).unwrap());
        let one = vec![1.0; n];
        close(form(&capacity, &one, &one), 14.0 * volume, 1e-12);
        let linear: Vec<f64> = xyz.iter().map(|p| 1.0 + 2.0 * p[0] - p[1] + 0.5 * p[2]).collect();
        close(form(&conduction, &linear, &linear), 3.0 * 5.25 * volume, 1e-12);
        assert!(form(&conduction, &linear, &one).abs() < 1e-11);
        // Reference coordinate squared: integral of r^4 is 24 / 7! or 8 / 5.
        let r2: Vec<f64> = {
            let (mut r, corners) = (vec![0.0; n], kind.corners());
            for (i, &at) in corners.iter().enumerate() {
                r[at] = match kind {
                    ElemKind::Te10 => f64::from(u8::from(i == 1)),
                    _ => [-1.0, 1.0, 1.0, -1.0][i % 4],
                };
            }
            for edge in kind.edges() {
                r[edge[1]] = 0.5 * (r[edge[0]] + r[edge[2]]);
            }
            r.iter().map(|v| v * v).collect()
        };
        let exact = if kind == ElemKind::Te10 { 24.0 / 5040.0 * 6.0 } else { 0.2 };
        close(form(&capacity, &r2, &r2), 14.0 * volume * exact, 1e-12);

        let solid = model(kind, ids.clone(), Physics::Elastic, Space::Solid);
        let list = params(&solid, &[("YOUN", 100.0), ("NU", 0.25), ("RHO", 7.0)]);
        let k = element_data(&stiffness(&nodes, &solid, &list).unwrap());
        let m = element_data(&mass(&nodes, &solid, &list).unwrap());
        let field = |f: &dyn Fn([f64; 3]) -> [f64; 3]| xyz.iter().flat_map(|&p| f(p)).collect::<Vec<f64>>();
        let along = field(&|_| [0.0, 1.0, 0.0]);
        close(form(&m, &along, &along), 7.0 * volume, 1e-12);
        let rigid = field(&|[x, y, z]| [1.0 - 2.0 * y + z, 2.0 * x - 3.0 * z, 3.0 * y - x]);
        assert!(
            k.chunks_exact(3 * n)
                .all(|row| row.iter().zip(&rigid).map(|(a, b)| a * b).sum::<f64>().abs() < 1e-9)
        );
        let pull = field(&|[x, y, z]| [0.01 * x, -0.0025 * y, -0.0025 * z]);
        close(form(&k, &pull, &pull), 100.0 * 1e-4 * volume, 1e-11);

        // Turned inside out, an element keeps its matrices: measures are absolute.
        let turned: Vec<NodeId> = mirrored(kind).iter().map(|&i| ids[i]).collect();
        let other = model(kind, turned, Physics::Conduction, Space::Solid);
        let list = params(&other, &[("K", 3.0)]);
        let sum = |k: &[f64]| (0..n).map(|i| k[i * n + i]).sum::<f64>();
        close(sum(&element_data(&conductivity(&nodes, &other, &list).unwrap())), sum(&conduction), 1e-12);
    }
}

/// The mirror image of the numbering: lower and upper corners 1 and 3 (or 1 and
/// 2) swapped, with the middles that follow.
fn mirrored(kind: ElemKind) -> Vec<usize> {
    match kind {
        ElemKind::Te10 => vec![0, 5, 4, 3, 2, 1, 6, 8, 7, 9],
        _ => vec![0, 7, 6, 5, 4, 3, 2, 1, 8, 11, 10, 9, 12, 19, 18, 17, 16, 15, 14, 13],
    }
}

/// A folded element is refused, even when only its corners show it; a
/// quarter-point element, singular at its corner alone, is not.
#[test]
fn folded_quadratic_solids_are_refused() {
    for kind in [ElemKind::Te10, ElemKind::Cu20] {
        let edge = kind.edges()[0];
        for (fraction, valid) in [(0.5, true), (0.25, true), (0.2, false), (-0.5, false)] {
            let (nodes, ids, _) = quadratic_solid(kind);
            let (a, b) = (nodes.xyz(ids[edge[0]]), nodes.xyz(ids[edge[2]]));
            let mut moved = NodeStore::default();
            for (i, &n) in ids.iter().enumerate() {
                let p = if i == edge[1] {
                    [0, 1, 2].map(|k| a[k] + fraction * (b[k] - a[k]))
                } else {
                    nodes.xyz(n)
                };
                moved.add(p, 0.0).unwrap();
            }
            let m = model(kind, ids, Physics::Elastic, Space::Solid);
            let list = params(&m, &[("YOUN", 100.0), ("NU", 0.25)]);
            let k = stiffness(&moved, &m, &list);
            assert_eq!(k.is_ok(), valid, "{kind:?} {fraction}");
            if let Err(e) = k {
                assert!(e.to_string().contains("retourne ou trop distordu"), "{e}");
            }
        }
        // Two corners exchanged without their middles.
        let (nodes, mut ids, _) = quadratic_solid(kind);
        ids.swap(kind.corners()[1], kind.corners()[2]);
        let m = model(kind, ids, Physics::Conduction, Space::Solid);
        assert!(conductivity(&nodes, &m, &params(&m, &[("K", 1.0)])).is_err());
    }
}

/// Integrals of the coupled matrices, for fields whose products are known.
#[test]
fn fluid_and_porous_matrices_hold_exact_integrals() {
    for kind in [ElemKind::Te10, ElemKind::Cu20] {
        let (nodes, ids, volume) = quadratic_solid(kind);
        let xyz: Vec<[f64; 3]> = ids.iter().map(|&i| nodes.xyz(i)).collect();
        let slope = [2.0, -1.0, 0.5];
        let linear = |p: &[f64; 3]| 1.0 + slope[0] * p[0] + slope[1] * p[1] + slope[2] * p[2];
        let square: f64 = slope.iter().map(|g| g * g).sum();

        let water = model(kind, ids.clone(), Physics::Liquid, Space::Solid);
        let list = params(&water, &[("RHO", 4.0), ("CSON", 3.0), ("RORF", 5.0), ("CREF", 2.0)]);
        let k = element_data(&stiffness(&nodes, &water, &list).unwrap());
        let m = element_data(&mass(&nodes, &water, &list).unwrap());
        // Unknowns `P` and `PI` at each node.
        let fields = |p: &dyn Fn(&[f64; 3]) -> f64, potential: &dyn Fn(&[f64; 3]) -> f64| -> Vec<f64> {
            xyz.iter().flat_map(|x| [p(x), potential(x)]).collect()
        };
        let (one, zero) = (|_: &[f64; 3]| 1.0, |_: &[f64; 3]| 0.0);
        let (uniform, sloped, potential) =
            (fields(&one, &zero), fields(&linear, &zero), fields(&zero, &linear));
        close(form(&k, &uniform, &uniform), -volume / 36.0, 1e-12);
        close(form(&k, &sloped, &potential), 20.0 * square * volume / 4.0, 1e-12);
        close(form(&m, &potential, &potential), 400.0 * square * volume / 4.0, 1e-12);
        assert!(form(&k, &uniform, &potential).abs() < 1e-10);
        assert!(form(&k, &potential, &potential).abs() + form(&m, &sloped, &sloped).abs() == 0.0);

        let soil = model(kind, ids.clone(), Physics::Porous, Space::Solid);
        let list = [("YOUN", 100.0), ("NU", 0.25), ("COB", 0.8), ("MOB", 50.0), ("PERM", 3.0), ("VISQ", 2.0)];
        let list = params(&soil, &list);
        let k = element_data(&stiffness(&nodes, &soil, &list).unwrap());
        let h = element_data(&conductivity(&nodes, &soil, &list).unwrap());
        // Displacements at each node, `P` at the corners.
        let mixed = |u: &dyn Fn(&[f64; 3]) -> [f64; 3], p: &dyn Fn(&[f64; 3]) -> f64| -> Vec<f64> {
            let at = |(n, x): (usize, &[f64; 3])| {
                let corner = kind.corners().contains(&n).then(|| p(x));
                u(x).into_iter().chain(corner).collect::<Vec<_>>()
            };
            xyz.iter().enumerate().flat_map(at).collect()
        };
        let swelling = mixed(&|x| [0.3 * x[0] + x[1], 0.1 * x[1], 0.2 * x[2] - x[0]], &zero);
        let still = |_: &[f64; 3]| [0.0; 3];
        let corners: Vec<f64> = kind.corners().iter().map(|&c| linear(&xyz[c])).collect();
        let mean = corners.iter().sum::<f64>() / corners.len() as f64;
        close(form(&k, &swelling, &mixed(&still, &linear)), -0.8 * 0.6 * mean * volume, 1e-12);
        close(form(&k, &mixed(&still, &one), &mixed(&still, &linear)), -mean * volume / 50.0, 1e-12);
        close(form(&h, &corners, &corners), 1.5 * square * volume, 1e-12);
    }
}

/// `SORET` of a uniform potential is made of exact zeros on skewed elements of every
/// shape, however large the potential: rounding would leave a transport, and an
/// unsymmetric matrix. A shift changes nothing either.
#[test]
fn a_uniform_potential_drives_no_thermodiffusion() {
    use ElemKind::*;
    let triangle = [[0.1, 0.0, 0.0], [1.3, 0.2, 0.0], [0.3, 1.1, 0.0]];
    let square = [[0.1, 0.0, 0.0], [1.3, 0.2, 0.0], [1.1, 1.3, 0.0], [-0.1, 0.9, 0.0]];
    let raised = |face: &[[f64; 3]]| {
        let top = face.iter().map(|[x, y, _]| [0.9 * x + 0.1, y + 0.2, 1.1 + 0.1 * x]);
        face.iter().copied().chain(top).collect::<Vec<_>>()
    };
    let tip = |face: &[[f64; 3]]| [face, &[[0.4, 0.3, 1.2]]].concat();
    for kind in [Seg2, Seg3, Tri3, Tri6, Qua4, Qua8, Tet4, Pyr5, Pri6, Cub8, Te10, Cu20] {
        let (space, corners) = match kind.linear() {
            Seg2 => (Space::Line, vec![[0.1, 0.0, 0.0], [0.8, 0.0, 0.0]]),
            Tri3 => (Space::PlaneStrain, triangle.to_vec()),
            Qua4 => (Space::PlaneStrain, square.to_vec()),
            Tet4 => (Space::Solid, tip(&triangle)),
            Pyr5 => (Space::Solid, tip(&square)),
            Pri6 => (Space::Solid, raised(&triangle)),
            _ => (Space::Solid, raised(&square)),
        };
        let mut at = vec![[0.0; 3]; kind.nodes()];
        kind.corners().iter().zip(&corners).for_each(|(&i, x)| at[i] = *x);
        for edge in kind.edges().iter().filter(|e| e.len() == 3) {
            at[edge[1]] = std::array::from_fn(|i| 0.5 * (at[edge[0]][i] + at[edge[2]][i]));
        }
        let mut nodes = NodeStore::default();
        let ids: Vec<NodeId> = at.iter().map(|x| nodes.add(*x, 0.0).unwrap()).collect();
        let m = model(kind, ids.clone(), Physics::Conduction, space);
        let (mat, factor) = (params(&m, &[("K", 0.7)]), params(&m, &[("F", 2.0)]));
        let terms = |h: &dyn Fn([f64; 3]) -> f64| {
            let mut potential = NodeField::new(Nature::Diffuse);
            ids.iter().zip(&at).for_each(|(n, x)| potential.accumulate("H", *n, h(*x)));
            let k = soret(&nodes, &m, &mat, &factor, &potential).unwrap();
            k.elements().flat_map(|b| b.unit.to_vec()).collect::<Vec<f64>>()
        };
        for level in [1.0, 1e16, -3.7e12, 1e300] {
            assert!(terms(&|_| level).iter().all(|v| *v == 0.0), "{kind:?} {level:e}");
        }
        let slope = terms(&|[x, ..]| x);
        assert!(slope.iter().any(|v| v.abs() > 1e-3), "{kind:?}");
        let shifted = terms(&|[x, ..]| 1024.0 + x);
        assert!(slope.iter().zip(&shifted).all(|(a, b)| (a - b).abs() < 1e-11), "{kind:?}");
    }
}

/// Potentials and multipliers at both ends of the reals: the matrix is that of
/// `H = -1, 1` times their product, and only a term beyond the reals is refused.
#[test]
fn thermodiffusion_survives_extreme_potentials_and_multipliers() {
    let mut nodes = NodeStore::default();
    let square = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0], [0.0, 10.0, 0.0]];
    let ids: Vec<NodeId> = square.iter().map(|x| nodes.add(*x, 0.0).unwrap()).collect();
    let m = model(ElemKind::Qua4, ids.clone(), Physics::Conduction, Space::PlaneStrain);
    let mat = params(&m, &[("K", 0.7)]);
    let terms = |h: [f64; 4], k: f64| {
        let mut potential = NodeField::new(Nature::Diffuse);
        ids.iter().zip(h).for_each(|(n, v)| potential.accumulate("H", *n, v));
        soret(&nodes, &m, &mat, &params(&m, &[("F", k)]), &potential)
            .map(|k| k.elements().flat_map(|b| b.unit.to_vec()).collect::<Vec<f64>>())
    };
    let ramp = |a: f64| [-a, a, a, -a];
    let unit = terms(ramp(1.0), 1.0).unwrap();
    assert!(unit.iter().any(|v| v.abs() > 0.1));
    for (a, k) in [(1e308, 1e-307), (1e-307, 1e308), (1.7e308, 1e-308), (f64::MAX, 1e-308), (5e-324, 1e308)] {
        let product = a * k;
        for (got, one) in terms(ramp(a), k).unwrap().iter().zip(&unit) {
            assert!((got - product * one).abs() <= 1e-14 * product, "{a:e} {k:e}: {got:e} {one:e}");
        }
    }
    for level in [1.0, 1e16, 1e300, 1e308, f64::MAX, -f64::MAX, 5e-324, -5e-324] {
        assert!(terms([level; 4], 1e308).unwrap().iter().all(|v| *v == 0.0), "{level:e}");
    }
    let refused = terms(ramp(1e308), 1e10).unwrap_err();
    assert_eq!(refused.kind, gibiane_core::ErrorKind::Value);
}
