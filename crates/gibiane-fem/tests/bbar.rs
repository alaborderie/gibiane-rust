//! Elements of mean dilatation (`MODE ... 'BBAR'`), one at a time: what the mean
//! changes and what it leaves, the tangent of every law, and Newton's method.

use gibiane_core::matrix::dual_of;
use gibiane_core::{
    Behaviour, ElemField, ElemKind, Model, ModelZone, NodeField, NodeId, NodeStore, Physics, Space, Zone,
};
use gibiane_fem::{Body, Tangent, characteristics, internal_forces, stiffness, strain, stress};
use std::rc::Rc;

const SOLIDS: [ElemKind; 6] =
    [ElemKind::Tet4, ElemKind::Pyr5, ElemKind::Pri6, ElemKind::Cub8, ElemKind::Te10, ElemKind::Cu20];
const PLANES: [ElemKind; 4] = [ElemKind::Tri3, ElemKind::Tri6, ElemKind::Qua4, ElemKind::Qua8];

/// Nodes of a slightly distorted element of unit size, away from the axis.
fn corners(kind: ElemKind) -> Vec<[f64; 3]> {
    let square = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]];
    let triangle = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]];
    let up = |base: &[[f64; 3]]| [base, &base.iter().map(|p| [p[0], p[1], 1.]).collect::<Vec<_>>()].concat();
    let linear = match kind {
        ElemKind::Tri3 | ElemKind::Tri6 => triangle.to_vec(),
        ElemKind::Qua4 | ElemKind::Qua8 => square.to_vec(),
        ElemKind::Tet4 | ElemKind::Te10 => [&triangle[..], &[[0., 0., 1.]]].concat(),
        ElemKind::Pyr5 => [&square[..], &[[0.5, 0.5, 1.]]].concat(),
        ElemKind::Pri6 => up(&triangle),
        _ => up(&square),
    };
    let moved = |[x, y, z]: [f64; 3]| {
        let z = if kind.dim() == 3 { z + 0.08 * x * y - 0.05 * x } else { 0.0 };
        [1.5 + x + 0.12 * x * y - 0.1 * y, y + 0.09 * x - 0.07 * x * y, z]
    };
    let linear: Vec<[f64; 3]> = linear.into_iter().map(moved).collect();
    if kind.linear() == kind {
        return linear;
    }
    // Middles on straight sides, where the edges say they are.
    let mut out = vec![[f64::NAN; 3]; kind.nodes()];
    let ends: Vec<usize> = {
        let mut ends: Vec<usize> = kind.edges().iter().flat_map(|e| [e[0], e[2]]).collect();
        ends.sort_unstable();
        ends.dedup();
        ends
    };
    for (&i, p) in ends.iter().zip(&linear) {
        out[i] = *p;
    }
    for e in kind.edges() {
        out[e[1]] = [0, 1, 2].map(|k| 0.5 * (out[e[0]][k] + out[e[2]][k]));
    }
    out
}

struct Element {
    nodes: NodeStore,
    conn: Vec<NodeId>,
    standard: Model,
    averaged: Model,
}

fn element(kind: ElemKind, space: Space, behaviour: Behaviour) -> Element {
    let mut nodes = NodeStore::default();
    let conn: Vec<NodeId> = corners(kind).into_iter().map(|p| nodes.add(p, 0.0).unwrap()).collect();
    let space = match space {
        Space::GeneralizedPlaneStrain(_) => {
            Space::GeneralizedPlaneStrain(Some(nodes.add([0.3, -0.2, 0.0], 0.0).unwrap()))
        }
        other => other,
    };
    let support = Rc::new(Zone::new(kind, "DEFA", conn.clone()));
    let zone = ModelZone { behaviour, ..ModelZone::new(support, Physics::Elastic, space) };
    let averaged = Model { zones: vec![ModelZone { mean_dilatation: true, ..zone.clone() }] };
    Element { nodes, conn, standard: Model { zones: vec![zone] }, averaged }
}

fn cases() -> Vec<(ElemKind, Space)> {
    let generalized = Space::GeneralizedPlaneStrain(None);
    let planes = PLANES
        .iter()
        .flat_map(|k| [Space::PlaneStrain, generalized, Space::Axisymmetric].map(|s| (*k, s)))
        .collect::<Vec<_>>();
    planes.into_iter().chain(SOLIDS.map(|k| (k, Space::Solid))).collect()
}

fn material(model: &Model, given: &[(&str, f64)]) -> ElemField {
    let given: Vec<(String, f64)> = given.iter().map(|p| (p.0.to_owned(), p.1)).collect();
    characteristics(model, &given)
}

/// A displacement of some size that no polynomial of the element makes simple.
fn wavy(e: &Element, dofs: &[(usize, &'static str)], size: f64) -> Vec<f64> {
    let count = e.conn.len();
    let value = |(i, d): (usize, &(usize, &str))| {
        let damped = if d.0 == count { 0.3 } else { 1.0 };
        size * damped * (1.7 * i as f64 + 0.6).sin()
    };
    dofs.iter().enumerate().map(value).collect()
}

fn field(e: &Element, dofs: &[(usize, &'static str)], values: &[f64]) -> NodeField {
    let pole = e.averaged.zones[0].space.pole();
    let mut out = NodeField::default();
    for (&(n, name), v) in dofs.iter().zip(values) {
        out.comp_mut(name).insert(e.conn.get(n).copied().or(pole).unwrap(), *v);
    }
    out
}

fn forces(e: &Element, dofs: &[(usize, &'static str)], f: &NodeField) -> Vec<f64> {
    let pole = e.averaged.zones[0].space.pole();
    let at = |&(n, name): &(usize, &str)| {
        f.comp(dual_of(name).unwrap()).unwrap()[&e.conn.get(n).copied().or(pole).unwrap()]
    };
    dofs.iter().map(at).collect()
}

fn largest(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |m, v| m.max(v.abs()))
}

/// Strains (or stresses) of the first zone, point by point.
fn tensors(f: &ElemField) -> Vec<Vec<f64>> {
    let z = &f.zones[0];
    (0..z.per_elem).map(|g| z.comps.iter().map(|c| c.1[g]).collect()).collect()
}

/// `BSIG SIGM U = RIGI U`, with an exactly symmetric matrix. The deviator is that
/// of the standard element, and the dilatation its mean.
#[test]
fn only_the_dilatation_is_averaged() {
    let mut changed = 0;
    for (kind, space) in cases() {
        for (behaviour, given) in [
            (Behaviour::Isotropic, vec![("YOUN", 1000.0), ("NU", 0.4999)]),
            (
                Behaviour::Orthotropic,
                vec![
                    ("YG1", 1000.0),
                    ("YG2", 400.0),
                    ("YG3", 700.0),
                    ("NU12", 0.3),
                    ("NU13", 0.2),
                    ("NU23", 0.25),
                    ("G12", 150.0),
                    ("G13", 200.0),
                    ("G23", 170.0),
                    ("V1X", 0.8),
                    ("V1Y", 0.6),
                    ("V2X", -0.6),
                    ("V2Y", 0.8),
                ],
            ),
        ] {
            let e = element(kind, space, behaviour);
            let what = format!("{kind:?} {space:?} {behaviour:?}");
            let mat = material(&e.averaged, &given);
            let k = stiffness(&e.nodes, &e.averaged, &mat).unwrap();
            let block = k.elements().next().unwrap();
            let (dofs, data) = (block.dofs.clone(), block.data());
            let n = dofs.len();
            for i in 0..n {
                for j in 0..i {
                    assert_eq!(data[i * n + j], data[j * n + i], "{what}");
                }
            }
            let u = wavy(&e, &dofs, 1e-3);
            let solution = field(&e, &dofs, &u);
            let own = stress(&e.nodes, &e.averaged, &mat, &solution).unwrap();
            let f = internal_forces(&e.nodes, &e.averaged, &own, &mat).unwrap();
            let f = forces(&e, &dofs, &f);
            for (row, f) in data.chunks_exact(n).zip(&f) {
                let product: f64 = row.iter().zip(&u).map(|(k, u)| k * u).sum();
                assert!((product - f).abs() < 1e-12 * largest(&data) * largest(&u), "{what}");
            }
            let [with, without] =
                [&e.averaged, &e.standard].map(|m| tensors(&strain(&e.nodes, m, None, &solution).unwrap().0));
            let trace = |t: &[f64]| t[0] + t[1] + t[2];
            let mean = trace(&with[0]);
            for (a, b) in with.iter().zip(&without) {
                assert!((trace(a) - mean).abs() < 1e-15, "{what}");
                changed += usize::from((trace(b) - mean).abs() > 1e-6);
                for i in 0..a.len() {
                    let third = if i < 3 { 1.0 / 3.0 } else { 0.0 };
                    let gap = (a[i] - third * trace(a)) - (b[i] - third * trace(b));
                    assert!(gap.abs() < 1e-15, "{what}");
                }
            }
            // The mean lies between the values it is that of.
            let traces: Vec<f64> = without.iter().map(|t| trace(t)).collect();
            let (low, high) = traces.iter().fold((mean, mean), |(l, h), t| (l.min(*t), h.max(*t)));
            assert!(traces.len() == 1 || (low < mean && mean < high) || high - low < 1e-15, "{what}");
        }
    }
    assert!(changed > 100, "{changed}");
}

/// A uniform strain is exact, and a rigid motion strains nothing.
#[test]
fn uniform_strains_are_exact() {
    for (kind, space) in cases() {
        if space == Space::Axisymmetric {
            continue;
        }
        let e = element(kind, space, Behaviour::Isotropic);
        let g = [[2e-3, -1e-3, 5e-4], [3e-3, 1e-3, -7e-4], [-4e-4, 9e-4, -2e-3]];
        let mut u = NodeField::default();
        for (&n, p) in e.conn.iter().zip(corners(kind)) {
            for (row, name) in g.iter().zip(space.translations()) {
                let count = space.dim();
                let v = (0..count).map(|k| row[k] * p[k]).sum();
                u.comp_mut(name).insert(n, v);
            }
        }
        if let Some(pole) = e.averaged.zones[0].space.pole() {
            [("UZ", 6e-4), ("RX", 0.0), ("RY", 0.0)].iter().for_each(|(n, v)| {
                u.comp_mut(n).insert(pole, *v);
            });
        }
        let zz = match space {
            Space::Solid => g[2][2],
            Space::GeneralizedPlaneStrain(_) => 6e-4,
            _ => 0.0,
        };
        let expected = [g[0][0], g[1][1], zz, g[0][1] + g[1][0], g[0][2] + g[2][0], g[1][2] + g[2][1]];
        for t in tensors(&strain(&e.nodes, &e.averaged, None, &u).unwrap().0) {
            for (got, wanted) in t.iter().zip(expected) {
                assert!((got - wanted).abs() < 1e-13 * 3e-3 * 10.0, "{kind:?} {space:?}: {got} {wanted}");
            }
        }
    }
}

/// In plane stress the thickness is free: the element stays the standard one.
#[test]
fn plane_stress_keeps_the_standard_element() {
    for kind in PLANES {
        let e = element(kind, Space::PlaneStress, Behaviour::Isotropic);
        let mat = material(&e.averaged, &[("YOUN", 1000.0), ("NU", 0.4999)]);
        let [a, b] = [&e.averaged, &e.standard].map(|m| {
            let k = stiffness(&e.nodes, m, &mat).unwrap();
            k.elements().next().unwrap().data().into_owned()
        });
        assert_eq!(a, b);
    }
}

#[test]
fn elements_without_volume_are_refused() {
    let mut nodes = NodeStore::default();
    let flat = [[0., 0.], [1., 0.], [2., 0.], [3., 0.]].map(|[x, y]| nodes.add([x, y, 0.0], 0.0).unwrap());
    let support = Rc::new(Zone::new(ElemKind::Qua4, "DEFA", flat.to_vec()));
    let zone = ModelZone::new(support, Physics::Elastic, Space::PlaneStrain);
    let model = Model { zones: vec![ModelZone { mean_dilatation: true, ..zone }] };
    let mat = material(&model, &[("YOUN", 1000.0), ("NU", 0.4999)]);
    assert_eq!(stiffness(&nodes, &model, &mat).unwrap_err().kind, gibiane_core::ErrorKind::Mesh);
    // So thin that only its volume vanishes.
    let tiny = [[0., 0.], [1e-170, 0.], [1e-170, 1e-170], [0., 1e-170]]
        .map(|[x, y]| nodes.add([x, y, 0.0], 0.0).unwrap());
    let support = Rc::new(Zone::new(ElemKind::Qua4, "DEFA", tiny.to_vec()));
    let model = Model { zones: vec![ModelZone { support, ..model.zones[0].clone() }] };
    assert!(stiffness(&nodes, &model, &material(&model, &[("YOUN", 1.0), ("NU", 0.3)])).is_err());
    let body = Body::new(&model, ElemField::default(), true);
    assert!(body.err().unwrap().message.contains("BBAR"));
}

const LAWS: [(Behaviour, &[(&str, f64)]); 8] = [
    (Behaviour::Isotropic, &[]),
    (Behaviour::PlasticPerfect, &[("SIGY", 1.0)]),
    (Behaviour::PlasticIsotropic, &[("SIGY", 1.0), ("H", 80.0)]),
    (Behaviour::PlasticKinematic, &[("SIGY", 1.0), ("H", 80.0)]),
    (Behaviour::ViscoplasticPerfect, &[("SIGY", 1.0), ("K", 2.0), ("N", 5.0)]),
    (
        Behaviour::ViscoplasticChaboche,
        &[("SIGY", 1.0), ("K", 2.0), ("N", 5.0), ("A", 1.5), ("C", 400.0), ("B", 100.0), ("Q", 0.5)],
    ),
    (Behaviour::Norton, &[("AF1", 1e-4), ("AF2", 4.0), ("AF3", 0.5), ("SMAX", 1.0)]),
    (Behaviour::Maxwell, &[("EM0", 700.0), ("EM1", 300.0), ("TR1", 0.7)]),
];

const LAPSE: f64 = 0.5;

/// From a state that has already flowed, against central differences of order 4.
#[test]
fn tangent_is_the_derivative_of_the_forces() {
    let mut flowed = 0;
    for (kind, space) in cases() {
        for (behaviour, own) in LAWS {
            let e = element(kind, space, behaviour);
            let what = format!("{kind:?} {space:?} {behaviour:?}");
            let given = [&[("YOUN", 1000.0), ("NU", 0.4999)], own].concat();
            let body = Body::new(&e.averaged, material(&e.averaged, &given), false).unwrap();
            let mut memory = body.initial();
            let k = stiffness(&e.nodes, &e.averaged, &material(&e.averaged, &given)).unwrap();
            let dofs = k.elements().next().unwrap().dofs.clone();
            let first = field(&e, &dofs, &wavy(&e, &dofs, 6e-3));
            let wanted = Some(Tangent::Consistent);
            memory = body.respond(&e.nodes, &first, &memory, None, wanted, LAPSE, None).unwrap().memory;
            let mut u = wavy(&e, &dofs, 9e-3);
            u.reverse();
            let at = |u: &[f64]| {
                let u = field(&e, &dofs, u);
                body.respond(&e.nodes, &u, &memory, None, wanted, LAPSE, None).unwrap()
            };
            let response = at(&u);
            flowed += usize::from(!response.linear);
            let tangent = response.tangent.unwrap();
            let data = tangent.elements().next().unwrap().data().into_owned();
            let (n, h) = (dofs.len(), 2e-6);
            for j in 0..n {
                let moved = |by: f64| {
                    let mut u = u.clone();
                    u[j] += by * h;
                    forces(&e, &dofs, &at(&u).forces)
                };
                let [a, b, c, d] = [-2.0, -1.0, 1.0, 2.0].map(moved);
                for i in 0..n {
                    let slope = (a[i] - 8.0 * b[i] + 8.0 * c[i] - d[i]) / (12.0 * h);
                    let gap = (slope - data[i * n + j]).abs() / largest(&data);
                    assert!(gap < 1e-7, "{what} ({i}, {j}): {gap:e}");
                }
            }
        }
    }
    assert!(flowed > 80, "{flowed}");
}

/// Dense solution of `a x = b` by elimination with pivoting.
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for k in 0..n {
        let p = (k..n).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs())).unwrap();
        a.swap(k, p);
        b.swap(k, p);
        for i in k + 1..n {
            let factor = a[i][k] / a[k][k];
            let pivot = a[k].clone();
            a[i].iter_mut().zip(&pivot).for_each(|(v, p)| *v -= factor * p);
            b[i] -= factor * b[k];
        }
    }
    for k in (0..n).rev() {
        let done: f64 = (k + 1..n).map(|j| a[k][j] * b[j]).sum();
        b[k] = (b[k] - done) / a[k][k];
    }
    b
}

/// Newton's method on a nearly incompressible block: half its nodes are moved and
/// the others free. Each residual is about the square of the one before.
#[test]
fn newton_converges_quadratically() {
    for (kind, space) in [
        (ElemKind::Qua4, Space::PlaneStrain),
        (ElemKind::Qua4, Space::Axisymmetric),
        (ElemKind::Qua8, Space::PlaneStrain),
        (ElemKind::Cub8, Space::Solid),
    ] {
        for (behaviour, own) in &LAWS[2..7] {
            let what = format!("{kind:?} {space:?} {behaviour:?}");
            let e = element(kind, space, *behaviour);
            let given = [&[("YOUN", 1000.0), ("NU", 0.4999)], *own].concat();
            let mat = material(&e.averaged, &given);
            let body = Body::new(&e.averaged, mat.clone(), false).unwrap();
            let k = stiffness(&e.nodes, &e.averaged, &mat).unwrap();
            let dofs = k.elements().next().unwrap().dofs.clone();
            let n = dofs.len();
            // Those of the second half of the nodes.
            let free: Vec<usize> = (0..n).filter(|&i| dofs[i].0 >= e.conn.len() / 2).collect();
            let end = wavy(&e, &dofs, 3e-3);
            let (mut u, mut memory) = (vec![0.0; n], body.initial());
            let mut flowed = false;
            for step in 1..=10 {
                (0..n).filter(|i| !free.contains(i)).for_each(|i| u[i] = end[i] * f64::from(step) / 10.0);
                let mut history = Vec::new();
                loop {
                    let (at, wanted) = (field(&e, &dofs, &u), Some(Tangent::Consistent));
                    let r = body.respond(&e.nodes, &at, &memory, None, wanted, LAPSE, None).unwrap();
                    let f = forces(&e, &dofs, &r.forces);
                    let out: Vec<f64> = free.iter().map(|&i| -f[i]).collect();
                    history.push(largest(&out) / largest(&f));
                    if history[history.len() - 1] < 1e-11 {
                        memory = r.memory;
                        flowed |= !r.linear;
                        break;
                    }
                    assert!(history.len() < 15, "{what}: {history:?}");
                    let t = r.tangent.unwrap();
                    let data = t.elements().next().unwrap().data().into_owned();
                    let a = free.iter().map(|&i| free.iter().map(|&j| data[i * n + j]).collect()).collect();
                    free.iter().zip(solve(a, out)).for_each(|(&i, d)| u[i] += d);
                }
                // Once near the root, down to rounding.
                let near = history.windows(2).filter(|h| h[0] < 1e-2).collect::<Vec<_>>();
                assert!(near.iter().all(|h| h[1] < 100.0 * h[0] * h[0] + 1e-11), "{what}: {history:?}");
            }
            assert!(flowed, "{what}");
        }
    }
}
