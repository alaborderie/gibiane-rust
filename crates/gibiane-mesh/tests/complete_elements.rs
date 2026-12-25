//! Every solid and surface raised to its quadratic and complete forms, and the ruled
//! volumes and joints whose nodes are placed by hand.

use gibiane_core::{ElemKind, Mesh, NodeId, NodeStore, Zone};
use gibiane_mesh::*;

/// Corners of a skewed, positively oriented element of each linear kind.
fn corners(kind: ElemKind) -> Vec<[f64; 3]> {
    let flat: &[[f64; 3]] = match kind {
        ElemKind::Tri3 => &[[0., 0., 0.], [2., 0., 0.], [0., 3., 0.]],
        ElemKind::Qua4 => &[[0., 0., 0.], [2., 0., 0.], [2., 3., 0.], [0., 3., 0.]],
        ElemKind::Tet4 => &[[0., 0., 0.], [2., 0., 0.], [0., 3., 0.], [0., 0., 4.]],
        ElemKind::Pyr5 => &[[0., 0., 0.], [2., 0., 0.], [2., 3., 0.], [0., 3., 0.], [1., 1., 4.]],
        ElemKind::Pri6 => {
            &[[0., 0., 0.], [2., 0., 0.], [0., 3., 0.], [0., 0., 4.], [2., 0., 4.], [0., 3., 4.]]
        }
        ElemKind::Cub8 => &[
            [0., 0., 0.],
            [2., 0., 0.],
            [2., 3., 0.],
            [0., 3., 0.],
            [0., 0., 4.],
            [2., 0., 4.],
            [2., 3., 4.],
            [0., 3., 4.],
        ],
        _ => unreachable!(),
    };
    flat.iter().map(|p| [p[0] + 0.1 * p[2], p[1] - 0.2 * p[2], p[2] + 0.3 * p[0]]).collect()
}

fn single(nodes: &mut NodeStore, kind: ElemKind, at: &[[f64; 3]]) -> Mesh {
    Mesh::single(Zone::new(kind, "DEFA", at.iter().map(|&p| nodes.add(p, 0.0).unwrap()).collect()))
}

fn mean(points: &[[f64; 3]]) -> [f64; 3] {
    [0, 1, 2].map(|k| points.iter().map(|p| p[k]).sum::<f64>() / points.len() as f64)
}

#[track_caller]
fn same(a: [f64; 3], b: [f64; 3]) {
    assert!((0..3).all(|k| (a[k] - b[k]).abs() < 1e-12), "{a:?} != {b:?}");
}

/// linear, quadratic, complete, nodes of the last one.
const FAMILIES: [(ElemKind, ElemKind, ElemKind); 6] = [
    (ElemKind::Tri3, ElemKind::Tri6, ElemKind::Tri7),
    (ElemKind::Qua4, ElemKind::Qua8, ElemKind::Qua9),
    (ElemKind::Tet4, ElemKind::Te10, ElemKind::Te15),
    (ElemKind::Pyr5, ElemKind::Py13, ElemKind::Py19),
    (ElemKind::Pri6, ElemKind::Pr15, ElemKind::Pr21),
    (ElemKind::Cub8, ElemKind::Cu20, ElemKind::Cu27),
];

/// The faces of a flat element are centred on the mean of their corners (a triangle or
/// a parallelogram), and all the middle nodes on that of their ends.
#[test]
fn middles_and_centres_are_where_the_corners_put_them() {
    for (linear, quadratic, complete) in FAMILIES {
        let mut nodes = NodeStore::default();
        let at = corners(linear);
        let base = single(&mut nodes, linear, &at);
        let full = change_kind(&mut nodes, &base, "QUAF").unwrap();
        assert_eq!((full.zones.len(), full.zones[0].kind), (1, complete));
        let e = full.zones[0].conn.clone();
        let xyz = |i: usize| nodes.xyz(e[i]);
        let corner = complete.corners();
        for (k, &p) in at.iter().enumerate() {
            assert_eq!(e[corner[k]], base.zones[0].conn[k], "{}", complete.name());
            same(xyz(corner[k]), p);
        }
        for edge in complete.edges() {
            same(xyz(edge[1]), mean(&[xyz(edge[0]), xyz(edge[2])]));
        }
        for face in complete.faces() {
            let of_face: Vec<[f64; 3]> =
                face.iter().filter(|i| corner.contains(i)).map(|&i| xyz(i)).collect();
            same(xyz(face[face.len() - 1]), mean(&of_face));
        }
        // Mean of the corners for all of them: the pyramid has its shape functions
        // centre at the fifth of the height, and is only asked to be inside.
        if linear != ElemKind::Pyr5 {
            same(xyz(e.len() - 1), mean(&at));
        } else {
            assert!(xyz(e.len() - 1)[2] > 0.3 && xyz(e.len() - 1)[2] < 2.5);
        }
        // The other ways up, and back down with the same corners.
        let half = change_kind(&mut nodes, &base, "QUAD").unwrap();
        assert_eq!(half.zones[0].kind, quadratic);
        let again = change_kind(&mut nodes, &half, "QUAF").unwrap();
        assert_eq!(again.zones[0].kind, complete);
        assert_eq!(again.zones[0].conn[..quadratic.nodes()], half.zones[0].conn[..]);
        let down = change_kind(&mut nodes, &full, "QUAD").unwrap();
        assert_eq!((down.zones[0].kind, &down.zones[0].conn[..]), (quadratic, &e[..quadratic.nodes()]));
        for m in [&half, &full] {
            assert_eq!(change_kind(&mut nodes, m, "LINE").unwrap().zones[0].conn, base.zones[0].conn);
        }
        assert_eq!(change_kind(&mut nodes, &full, "QUAF").unwrap().zones[0].conn, e);
    }
}

/// Turning an element over then raising it gives the nodes of the element raised then
/// turned over, face centres included.
#[test]
fn reversal_and_raising_commute() {
    for (linear, _, _) in FAMILIES {
        for goal in ["QUAD", "QUAF"] {
            let mut nodes = NodeStore::default();
            let base = single(&mut nodes, linear, &corners(linear));
            let raised = change_kind(&mut nodes, &base, goal).unwrap();
            let one = reverse(&raised);
            let turned = reverse(&base);
            let other = change_kind(&mut nodes, &turned, goal).unwrap();
            assert_eq!(one.zones[0].kind, other.zones[0].kind);
            for (&a, &b) in one.zones[0].conn.iter().zip(&other.zones[0].conn) {
                same(nodes.xyz(a), nodes.xyz(b));
            }
            if linear.dim() == 3 {
                let kind = raised.zones[0].kind;
                let v = signed_volume(&nodes, kind, &raised.zones[0].conn);
                let w = signed_volume(&nodes, kind, &one.zones[0].conn);
                assert!(v > 0.0 && (v + w).abs() < 1e-12 * v, "{} {v} {w}", kind.name());
                let faces = envelope(&raised).unwrap();
                assert_eq!(faces.element_count(), kind.faces().len());
            }
        }
    }
}

/// Two squares, the upper one placed by `at`, joined by one layer.
fn between(at: impl Fn([f64; 3]) -> [f64; 3], kind: ElemKind) -> gibiane_core::Result<f64> {
    let mut nodes = NodeStore::default();
    let linear = kind.linear();
    let low = single(&mut nodes, linear, &corners_flat(linear));
    let low = if kind == linear { low } else { change_kind(&mut nodes, &low, "QUAD").unwrap() };
    let high: Vec<NodeId> =
        low.zones[0].conn.clone().into_iter().map(|n| nodes.add(at(nodes.xyz(n)), 0.0).unwrap()).collect();
    let high = Mesh::single(Zone::new(kind, "DEFA", high));
    let v = ruled_volume(&mut nodes, &low, &high, Grading::count(2), false, "DEFA")?;
    let zone = &v.zones[0];
    assert_eq!(v.element_count(), 2);
    let each: Vec<f64> = zone.elements().map(|e| signed_volume(&nodes, zone.kind, e)).collect();
    assert!(each.iter().all(|&v| v > 0.0), "{each:?}");
    Ok(each.iter().sum())
}

fn corners_flat(kind: ElemKind) -> Vec<[f64; 3]> {
    let square = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]];
    square[..kind.nodes()].to_vec()
}

#[test]
fn ruled_volumes_are_exact_and_twisted_ones_refused() {
    for (kind, area) in
        [(ElemKind::Qua4, 1.0), (ElemKind::Tri3, 0.5), (ElemKind::Qua8, 1.0), (ElemKind::Tri6, 0.5)]
    {
        // Frustum of similar bases: h (A + B + sqrt(A B)) / 3, whichever side is up.
        for h in [3.0, -3.0] {
            let v = between(|p| [2.0 * p[0], 2.0 * p[1], h], kind).unwrap();
            assert!((v - 3.0 * area * (1.0 + 4.0 + 2.0) / 3.0).abs() < 1e-12, "{} {v}", kind.name());
        }
        let twisted: [fn([f64; 3]) -> [f64; 3]; 4] = [
            // Half a turn, a mirror, the same plane, a corner pushed through the base.
            |p| [1.0 - p[0], 1.0 - p[1], 1.0],
            |p| [1.0 - p[0], p[1], 1.0],
            |p| [p[0] + 3.0, p[1], 0.0],
            |p| [p[0], p[1], if p[0] + p[1] < 0.1 { -0.2 } else { 1.0 }],
        ];
        for at in twisted {
            let e = between(at, kind).unwrap_err().to_string();
            assert!(e.contains("plats ou retournes"), "{} {e}", kind.name());
        }
    }
}

/// A corner angle turned inside out is seen although the volume stays positive.
#[test]
fn a_local_inversion_is_refused() {
    let dented = |p: [f64; 3]| if p[0] + p[1] > 1.9 { [0.3, 0.3, 1.0] } else { [p[0], p[1], 1.0] };
    assert!(between(dented, ElemKind::Qua4).is_err());
    let slight = |p: [f64; 3]| if p[0] + p[1] > 1.9 { [0.7, 0.7, 1.0] } else { [p[0], p[1], 1.0] };
    assert!(between(slight, ElemKind::Qua4).is_ok());
}

/// A joint faces its first side whatever the start and the way of the second one.
#[test]
fn joints_put_facing_nodes_in_front_of_each_other() {
    for (kind, joint) in [
        (ElemKind::Tri3, ElemKind::Lia3),
        (ElemKind::Qua4, ElemKind::Lia4),
        (ElemKind::Tri6, ElemKind::Lia6),
        (ElemKind::Qua8, ElemKind::Lia8),
    ] {
        let mut nodes = NodeStore::default();
        let linear = kind.linear();
        let low = single(&mut nodes, linear, &corners_flat(linear));
        let step = if kind == linear { 1 } else { 2 };
        let low = if step == 1 { low } else { change_kind(&mut nodes, &low, "QUAD").unwrap() };
        let copy: Vec<NodeId> = low.zones[0]
            .conn
            .clone()
            .into_iter()
            .map(|n| nodes.add([nodes.xyz(n)[0], nodes.xyz(n)[1], 0.01], 0.0).unwrap())
            .collect();
        let n = copy.len();
        for start in (0..n).step_by(step) {
            for back in [false, true] {
                let order = (0..n).map(|i| copy[(start + if back { n - i } else { i }) % n]);
                let high = Mesh::single(Zone::new(kind, "DEFA", order.collect()));
                let made = join(&nodes, "LIAI", &low, &high, 2, 0.02, "DEFA").unwrap();
                assert_eq!((made.mesh.zones[0].kind, made.alone), (joint, (0, 0)));
                assert_eq!(made.mesh.zones[0].conn, [&low.zones[0].conn[..], &copy[..]].concat());
                assert!(join(&nodes, "LIAI", &low, &high, 2, 0.009, "DEFA").is_err());
            }
        }
        assert!(join(&nodes, "LIAI", &low, &low, 2, 0.02, "DEFA").is_err());
    }
}
