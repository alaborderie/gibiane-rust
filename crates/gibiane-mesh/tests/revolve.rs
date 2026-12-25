//! Quadratic solids swept from surfaces that touch the axis: every mid-side node stands
//! by the middle of its own edge.

use gibiane_core::{ElemKind, Mesh, NodeStore, Zone};
use gibiane_mesh::{Grading, Path, sweep_surface};

#[test]
fn quadratic_solids_against_the_axis_have_their_middles_in_place() {
    // Profiles in the half plane y = 0: a triangle with a corner on the axis, one with a
    // side on it, and an eight-node quadrangle with a side on it.
    type Profile = (ElemKind, &'static [[f64; 2]], &'static [ElemKind]);
    let profiles: [Profile; 4] = [
        (ElemKind::Tri6, &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]], &[ElemKind::Py13]),
        (ElemKind::Tri6, &[[0.0, 0.0], [1.0, 0.5], [0.0, 1.0]], &[ElemKind::Te10]),
        (ElemKind::Qua8, &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], &[ElemKind::Pr15]),
        (ElemKind::Tri6, &[[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]], &[ElemKind::Te10]),
    ];
    for (kind, corners, made) in profiles {
        for tetrahedra in [false, true] {
            // Each local corner comes first in turn.
            for first in 0..corners.len() {
                if tetrahedra && kind == ElemKind::Qua8 {
                    continue;
                }
                let mut nodes = NodeStore::default();
                let mut element = Vec::new();
                for i in 0..corners.len() {
                    let (a, b) =
                        (corners[(first + i) % corners.len()], corners[(first + i + 1) % corners.len()]);
                    for p in [a, [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]] {
                        element.push(nodes.add([p[0], 0.0, p[1]], 1.0).unwrap());
                    }
                }
                let base = Mesh::single(Zone::new(kind, "DEFA", element));
                let path = Path::Rotation { centre: [0.0; 3], axis: [0.0, 0.0, 1.0], angle: 90.0 };
                let grading = Grading { count: Some(3), start: 0.0, end: 0.0 };
                let out = sweep_surface(&mut nodes, &base, path, grading, tetrahedra, "DEFA").unwrap();
                let kinds: Vec<ElemKind> = out.zones.iter().map(|z| z.kind).collect();
                assert_eq!(kinds, if tetrahedra { &[ElemKind::Te10][..] } else { made }, "{first}");
                for zone in &out.zones {
                    for e in zone.elements() {
                        for side in zone.kind.edges() {
                            let [a, m, b] = [0, 1, 2].map(|i| nodes.xyz(e[side[i]]));
                            let length = (0..3).map(|k| (b[k] - a[k]).powi(2)).sum::<f64>().sqrt();
                            let off =
                                (0..3).map(|k| (m[k] - 0.5 * (a[k] + b[k])).powi(2)).sum::<f64>().sqrt();
                            // At most the rise of an arc of 30 degrees.
                            assert!(off < 0.1 * length, "{:?} {side:?} {a:?} {m:?} {b:?}", zone.kind);
                        }
                    }
                }
            }
        }
    }
}
