use gibiane_core::{ElemKind, Mesh, NodeId, NodeStore, Zone};
use gibiane_mesh::*;

fn style(elem: ElemKind) -> Style {
    Style { elem: Some(elem), color: "DEFA".into() }
}

fn point(nodes: &mut NodeStore, x: f64, y: f64, z: f64) -> NodeId {
    nodes.add([x, y, z], 0.0).unwrap()
}

fn segment(nodes: &mut NodeStore, a: NodeId, b: NodeId, n: i64) -> Mesh {
    line(nodes, a, b, Grading::count(n), &style(ElemKind::Seg2)).unwrap()
}

/// Closed counterclockwise rectangle contour, `n` segments per side.
fn rectangle(nodes: &mut NodeStore, w: f64, h: f64, n: i64) -> Mesh {
    let corners = [(0.0, 0.0), (w, 0.0), (w, h), (0.0, h)].map(|(x, y)| point(nodes, x, y, 0.0));
    (0..4).fold(Mesh::default(), |m, i| m.union(&segment(nodes, corners[i], corners[(i + 1) % 4], n)))
}

fn area(nodes: &NodeStore, mesh: &Mesh) -> f64 {
    mesh.zones
        .iter()
        .flat_map(Zone::elements)
        .map(|e| area_vector(&e.iter().map(|&n| nodes.xyz(n)).collect::<Vec<_>>())[2])
        .sum()
}

fn volume(nodes: &NodeStore, mesh: &Mesh) -> f64 {
    let each: Vec<f64> =
        mesh.zones.iter().flat_map(|z| z.elements().map(|e| signed_volume(nodes, z.kind, e))).collect();
    assert!(each.iter().all(|&v| v > 0.0), "inverted element: {each:?}");
    each.iter().sum()
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// A 1 x 1 x 1 box in 2 x 2 x 2 cells.
fn cube(nodes: &mut NodeStore, tetrahedra: bool) -> Mesh {
    let (a, b) = (point(nodes, 0.0, 0.0, 0.0), point(nodes, 1.0, 0.0, 0.0));
    let base = segment(nodes, a, b, 2);
    let face =
        translate_line(nodes, &base, [0.0, 1.0, 0.0], Grading::count(2), &style(ElemKind::Qua4)).unwrap();
    sweep_surface(nodes, &face, Path::Translation([0.0, 0.0, 1.0]), Grading::count(2), tetrahedra, "DEFA")
        .unwrap()
}

#[test]
fn contour_of_a_surface_is_its_outline() {
    let mut nodes = NodeStore::default();
    let contour = rectangle(&mut nodes, 2.0, 1.0, 4);
    let surface = triangulate(&mut nodes, &contour, &style(ElemKind::Tri3)).unwrap();
    let outline = boundary(&surface).unwrap();
    assert_eq!(outline.element_count(), 16);
    assert_eq!(outline.nodes().len(), 16);
}

#[test]
fn envelope_is_closed_and_points_outwards() {
    for tetrahedra in [false, true] {
        let mut nodes = NodeStore::default();
        let cube = cube(&mut nodes, tetrahedra);
        close(volume(&nodes, &cube), 1.0);
        let skin = envelope(&cube).unwrap();
        assert_eq!(skin.element_count(), if tetrahedra { 48 } else { 24 });
        // The volume enclosed by outward faces is positive.
        let enclosed: f64 = skin
            .zones
            .iter()
            .flat_map(Zone::elements)
            .map(|e| {
                let p: Vec<_> = e.iter().map(|&n| nodes.xyz(n)).collect();
                let normal = area_vector(&p);
                (0..3).map(|k| p[0][k] * normal[k]).sum::<f64>() / 3.0
            })
            .sum();
        close(enclosed, 1.0);
    }
}

#[test]
fn inversion_and_orientation() {
    let mut nodes = NodeStore::default();
    let block = cube(&mut nodes, false);
    let inside_out = reverse(&block);
    assert!(inside_out.zones[0].elements().all(|e| signed_volume(&nodes, ElemKind::Cub8, e) < 0.0));
    close(volume(&nodes, &orient(&nodes, &inside_out, None).unwrap()), 1.0);

    // One face of the skin turned round, then the whole skin.
    let skin = envelope(&block).unwrap();
    let mut mixed = skin.clone();
    mixed.zones[0].conn[0..4].reverse();
    assert_eq!(orient(&nodes, &mixed, None).unwrap().zones[0].conn.len(), skin.zones[0].conn.len());
    for start in [mixed, reverse(&skin)] {
        let fixed = orient(&nodes, &start, None).unwrap();
        for (a, b) in fixed.zones[0].elements().zip(skin.zones[0].elements()) {
            let normal = |e: &[NodeId]| area_vector(&e.iter().map(|&n| nodes.xyz(n)).collect::<Vec<_>>());
            assert_eq!(normal(a), normal(b));
        }
    }

    let contour = rectangle(&mut nodes, 1.0, 1.0, 2);
    let surface = triangulate(&mut nodes, &contour, &style(ElemKind::Tri3)).unwrap();
    close(area(&nodes, &orient(&nodes, &reverse(&surface), None).unwrap()), 1.0);
    close(area(&nodes, &orient(&nodes, &surface, Some([0.0, 0.0, -1.0])).unwrap()), -1.0);
}

#[test]
fn set_operations_compare_elements_by_their_nodes() {
    let mut nodes = NodeStore::default();
    let (a, b) = (point(&mut nodes, 0.0, 0.0, 0.0), point(&mut nodes, 4.0, 0.0, 0.0));
    let whole = segment(&mut nodes, a, b, 4);
    let part = |ids: &[usize]| {
        let conn = ids.iter().flat_map(|&i| whole.zones[0].elements().nth(i).unwrap().to_vec()).collect();
        Mesh::single(Zone::new(ElemKind::Seg2, "DEFA", conn))
    };
    let (left, right) = (part(&[0, 1, 2]), reverse(&part(&[1, 2, 3])));
    assert_eq!(intersection(&left, &right).element_count(), 2);
    assert_eq!(difference(&left, &right).element_count(), 2);
    assert_eq!(difference(&whole, &left).element_count(), 1);
}

#[test]
fn a_swept_line_fills_an_annulus_and_a_disc_sector() {
    let mut nodes = NodeStore::default();
    let (a, b) = (point(&mut nodes, 1.0, 0.0, 0.0), point(&mut nodes, 2.0, 0.0, 0.0));
    let radius = segment(&mut nodes, a, b, 2);
    let path = |angle| Path::Rotation { centre: [0.0; 3], axis: [0.0, 0.0, 1.0], angle };
    let full =
        revolve_line(&mut nodes, &radius, path(360.0), Grading::count(12), &style(ElemKind::Qua4)).unwrap();
    assert_eq!(full.element_count(), 24);
    assert_eq!(full.nodes().len(), 36, "the last row is the first one");
    // A polygon of 12 sides between radii 1 and 2.
    close(area(&nodes, &full), 0.5 * 12.0 * (std::f64::consts::PI / 6.0).sin() * 3.0);
    let o = point(&mut nodes, 0.0, 0.0, 0.0);
    let through_axis = segment(&mut nodes, o, b, 2);
    let e = revolve_line(&mut nodes, &through_axis, path(90.0), Grading::count(3), &style(ElemKind::Qua4));
    assert!(e.unwrap_err().message.contains("axe"));
}

#[test]
fn a_rotated_surface_makes_a_ring_of_solids() {
    for tetrahedra in [false, true] {
        let mut nodes = NodeStore::default();
        let (a, b) = (point(&mut nodes, 1.0, 0.0, 0.0), point(&mut nodes, 2.0, 0.0, 0.0));
        let base = segment(&mut nodes, a, b, 1);
        let section =
            translate_line(&mut nodes, &base, [0.0, 0.0, 1.0], Grading::count(1), &style(ElemKind::Qua4))
                .unwrap();
        let path = Path::Rotation { centre: [0.0; 3], axis: [0.0, 0.0, 1.0], angle: 360.0 };
        let ring = sweep_surface(&mut nodes, &section, path, Grading::count(8), tetrahedra, "DEFA").unwrap();
        close(volume(&nodes, &ring), 0.5 * 8.0 * (std::f64::consts::PI / 4.0).sin() * 3.0);
        // Conforming: the skin of a torus-like ring has no inner face.
        assert_eq!(envelope(&ring).unwrap().element_count(), if tetrahedra { 64 } else { 32 });
    }
}

#[test]
fn free_triangulation_covers_a_concave_contour() {
    let mut nodes = NodeStore::default();
    let corners = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 2.0), (0.0, 2.0)]
        .map(|(x, y)| point(&mut nodes, x, y, 0.0));
    let sides = [4, 2, 2, 2, 2, 4];
    let contour = (0..6).fold(Mesh::default(), |m, i| {
        m.union(&segment(&mut nodes, corners[i], corners[(i + 1) % 6], sides[i]))
    });
    let surface = triangulate(&mut nodes, &contour, &style(ElemKind::Tri3)).unwrap();
    close(area(&nodes, &surface), 3.0);
    assert!(surface.nodes().len() > contour.nodes().len(), "interior points");
    assert!(
        surface.zones[0]
            .elements()
            .all(|e| { area_vector(&e.iter().map(|&n| nodes.xyz(n)).collect::<Vec<_>>())[2] > 1e-4 })
    );
    assert_eq!(boundary(&surface).unwrap().element_count(), 16);
    let (a, b) = (point(&mut nodes, 0.0, 0.0, 0.0), point(&mut nodes, 1.0, 0.0, 0.0));
    let open = segment(&mut nodes, a, b, 3);
    assert!(triangulate(&mut nodes, &open, &style(ElemKind::Tri3)).is_err());
}

#[test]
fn transition_joins_lines_with_different_counts() {
    let mut nodes = NodeStore::default();
    let p = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)].map(|(x, y)| point(&mut nodes, x, y, 0.0));
    let (low, high) = (segment(&mut nodes, p[0], p[1], 6), segment(&mut nodes, p[2], p[3], 2));
    let mesh = transition(&mut nodes, &low, &high, Some(2), 0.0, &style(ElemKind::Tri3)).unwrap();
    assert_eq!(mesh.element_count(), (6 + 4) + (4 + 2));
    close(area(&nodes, &mesh), 1.0);
    assert!(
        mesh.zones[0]
            .elements()
            .all(|e| { area_vector(&e.iter().map(|&n| nodes.xyz(n)).collect::<Vec<_>>())[2] > 0.0 })
    );
    assert_eq!(mesh.sides.len(), 4);
}

#[test]
fn degenerate_triangle_reserves_one_node_per_edge() {
    let mut nodes = NodeStore::default();
    let (a, b) = (point(&mut nodes, 0.0, 0.0, 0.0), point(&mut nodes, 1.0, 0.0, 0.0));
    // Fill the session so that exactly the two new mid nodes still fit.
    let room = gibiane_core::mesh::MAX_NODES - nodes.len() - 2;
    nodes.reserve(room).unwrap();
    for _ in 0..room {
        point(&mut nodes, 0.0, 0.0, 0.0);
    }
    let flat = Mesh::single(Zone::new(ElemKind::Tri3, "DEFA", vec![a, b, a]));
    let out = change_kind(&mut nodes, &flat, "QUAD").unwrap();
    assert_eq!(out.zones[0].kind, ElemKind::Tri6);
    assert_eq!(nodes.len(), gibiane_core::mesh::MAX_NODES);
}

#[test]
fn every_element_kind_reverses_to_a_permutation_and_back() {
    use ElemKind::*;
    for kind in [Poi1, Seg2, Seg3, Tri3, Tri6, Qua4, Qua8, Tet4, Pyr5, Pri6, Cub8, Te10, Cu20] {
        let conn: Vec<NodeId> = (0..kind.nodes()).collect();
        let once = reverse(&Mesh::single(Zone::new(kind, "DEFA", conn.clone())));
        let mut sorted = once.zones[0].conn.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, conn, "{}", kind.name());
        assert_eq!(once.zones[0].conn == conn, kind == Poi1, "{}", kind.name());
        assert_eq!(reverse(&once).zones[0].conn, conn, "{}", kind.name());
    }
}

#[test]
fn moving_a_mesh_with_a_foreign_side_is_an_error() {
    let mut nodes = NodeStore::default();
    let (a, b) = (point(&mut nodes, 0.0, 0.0, 0.0), point(&mut nodes, 1.0, 0.0, 0.0));
    let mut mesh = Mesh::points(vec![a], "DEFA");
    mesh.sides.push(std::rc::Rc::new(Mesh::points(vec![b], "DEFA")));
    assert!(transformed(&mut nodes, &mesh, |p| p).is_err());
}

#[test]
fn swept_volumes_are_counted_exactly() {
    for (face, tetrahedra, kind, count) in [
        (ElemKind::Qua4, false, ElemKind::Cub8, 2),
        (ElemKind::Tri3, false, ElemKind::Pri6, 2),
        (ElemKind::Qua4, true, ElemKind::Tet4, 12),
        (ElemKind::Tri3, true, ElemKind::Tet4, 6),
    ] {
        let mut nodes = NodeStore::default();
        let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        let ids: Vec<NodeId> =
            corners[..face.nodes()].iter().map(|&(x, y)| point(&mut nodes, x, y, 0.0)).collect();
        let base = Mesh::single(Zone::new(face, "DEFA", ids));
        assert_eq!(swept_elements(&base, 2, tetrahedra), [(kind, count)]);
        let path = Path::Translation([0.0, 0.0, 1.0]);
        let volume = sweep_surface(&mut nodes, &base, path, Grading::count(2), tetrahedra, "DEFA").unwrap();
        assert_eq!(volume.zones.len(), 1);
        assert_eq!((volume.zones[0].kind, volume.zones[0].conn.len()), (kind, count * kind.nodes()));
    }
}

#[test]
fn swept_volumes_over_the_connectivity_cap_are_refused() {
    let mut nodes = NodeStore::default();
    let (a, b) = (point(&mut nodes, 0.0, 0.0, 0.0), point(&mut nodes, 1.0, 0.0, 0.0));
    let base = segment(&mut nodes, a, b, 100);
    let style = style(ElemKind::Qua4);
    let face = translate_line(&mut nodes, &base, [0.0, 1.0, 0.0], Grading::count(100), &style).unwrap();
    // 4 million hexahedra hold 32 million entries, over the cap of 30 million.
    let path = Path::Translation([0.0, 0.0, 1.0]);
    let error = sweep_surface(&mut nodes, &face, path, Grading::count(400), false, "DEFA").unwrap_err();
    assert_eq!(error.message, "maillage trop grand : 4000000 elements CUB8");
}

/// A 1 x 1 x 1 box of `n` cells a side, in CU20 or TE10.
fn quadratic_cube(nodes: &mut NodeStore, kind: ElemKind, n: i64) -> Mesh {
    let (a, b) = (point(nodes, 0.0, 0.0, 0.0), point(nodes, 1.0, 0.0, 0.0));
    let base = line(nodes, a, b, Grading::count(n), &style(kind)).unwrap();
    let face = translate_line(nodes, &base, [0.0, 1.0, 0.0], Grading::count(n), &style(kind)).unwrap();
    let path = Path::Translation([0.0, 0.0, 1.0]);
    sweep_surface(nodes, &face, path, Grading::count(n), kind == ElemKind::Te10, "DEFA").unwrap()
}

/// Every mid-side node sits in the middle of its edge, and elements that share
/// an edge share its node.
#[test]
fn swept_quadratic_solids_share_their_mid_side_nodes() {
    let n = 3;
    // Grid of half steps; a CU20 has no node at the centre of faces and cells.
    let grid = (2 * n + 1usize).pow(3);
    let cu20 = grid - 3 * n * n * (n + 1) - n.pow(3);
    for (kind, elements, count) in [(ElemKind::Cu20, 27, cu20), (ElemKind::Te10, 162, grid)] {
        let mut nodes = NodeStore::default();
        let mesh = quadratic_cube(&mut nodes, kind, n as i64);
        assert_eq!((mesh.zones.len(), mesh.zones[0].kind), (1, kind));
        assert_eq!((mesh.element_count(), mesh.nodes().len()), (elements, count));
        // Nothing is created that the mesh does not use.
        assert_eq!(nodes.len(), count);
        close(volume(&nodes, &mesh), 1.0);
        let mut middles = std::collections::HashMap::new();
        for e in mesh.zones[0].elements() {
            for edge in kind.edges() {
                let [a, m, b] = [edge[0], edge[1], edge[2]].map(|i| e[i]);
                let (p, q, r) = (nodes.xyz(a), nodes.xyz(m), nodes.xyz(b));
                (0..3).for_each(|k| close(q[k], 0.5 * (p[k] + r[k])));
                assert_eq!(*middles.entry((a.min(b), a.max(b))).or_insert(m), m);
            }
            let split: f64 = simplices(kind)
                .iter()
                .map(|s| {
                    let p = [0, 1, 2, 3].map(|i| nodes.xyz(e[s[i]]));
                    let v = [1, 2, 3].map(|i| gibiane_core::mesh::sub(p[i], p[0]));
                    gibiane_core::mesh::dot(v[0], gibiane_core::mesh::cross(v[1], v[2])).abs() / 6.0
                })
                .sum();
            close(split, signed_volume(&nodes, kind, e));
        }
        let skin = envelope(&mesh).unwrap();
        let face = if kind == ElemKind::Cu20 { ElemKind::Qua8 } else { ElemKind::Tri6 };
        assert_eq!((skin.zones.len(), skin.zones[0].kind), (1, face));
        assert_eq!(skin.element_count(), 6 * n * n * if kind == ElemKind::Cu20 { 1 } else { 2 });
        // Outward faces: the divergence theorem gives the volume back.
        let flux: f64 = skin.zones[0]
            .elements()
            .map(|e| {
                let p: Vec<_> = face.corners().iter().map(|&i| nodes.xyz(e[i])).collect();
                gibiane_core::mesh::dot(area_vector(&p), p[0]) / 3.0
            })
            .sum();
        close(flux, 1.0);
        let turned = orient(&nodes, &reverse(&mesh), None).unwrap();
        close(volume(&nodes, &turned), 1.0);
        for k in centroid(&nodes, &mesh).unwrap() {
            close(k, 0.5);
        }
    }
}

#[test]
fn changing_solids_between_linear_and_quadratic() {
    for (tetrahedra, kind) in [(false, ElemKind::Cu20), (true, ElemKind::Te10)] {
        let mut nodes = NodeStore::default();
        let linear = cube(&mut nodes, tetrahedra);
        let before = nodes.len();
        let up = change_kind(&mut nodes, &linear, "QUAD").unwrap();
        assert_eq!(up.zones[0].kind, kind);
        assert_eq!(nodes.len() - before, to_lines(&linear).element_count(), "one new node per edge");
        close(volume(&nodes, &up), 1.0);
        assert_eq!(change_kind(&mut nodes, &up, "LINE").unwrap(), linear);
        assert_eq!(change_kind(&mut nodes, &up, kind.name()).unwrap(), up);
        assert_eq!(
            change_kind(&mut nodes, &linear, kind.name()).unwrap().element_count(),
            up.element_count()
        );
        assert!(to_lines(&up).zones.iter().all(|z| z.kind == ElemKind::Seg3));
        // Two copies glued by their common face.
        let copy = transformed(&mut nodes, &up, |[x, y, z]| [x + 1.0, y, z]).unwrap();
        let merged = eliminate(&mut nodes, &up, Some(&copy), 1e-6).unwrap();
        let glued = nodes.canonical_mesh(&up.union(&copy));
        assert_eq!(glued.nodes().len(), 2 * up.nodes().len() - merged);
        let (one, both) = (envelope(&up).unwrap(), envelope(&glued).unwrap());
        assert_eq!(both.element_count() * 6, one.element_count() * 10);
    }
}

/// Raising a mesh that is already partly quadratic gives the mesh that raising
/// it all at once gives, whichever part comes first.
#[test]
fn mixed_orders_are_raised_without_doubling_their_interface() {
    for (tetrahedra, kind) in [(false, ElemKind::Cu20), (true, ElemKind::Te10)] {
        let mut nodes = NodeStore::default();
        let solid = cube(&mut nodes, tetrahedra);
        for linear in [envelope(&solid).unwrap(), to_lines(&solid), solid] {
            let witness = change_kind(&mut nodes, &linear, "QUAD").unwrap();
            let zone = &linear.zones[0];
            let part = |odd: usize| {
                let some = zone.elements().enumerate().filter(|(i, _)| i % 2 == odd);
                Mesh::single(Zone::new(zone.kind, "DEFA", some.flat_map(|(_, e)| e.to_vec()).collect()))
            };
            let raised = change_kind(&mut nodes, &part(0), "QUAD").unwrap();
            for mixed in [raised.union(&part(1)), part(1).union(&raised)] {
                for target in ["QUAD", witness.zones[0].kind.name()] {
                    let out = change_kind(&mut nodes, &mixed, target).unwrap();
                    assert_eq!(out.element_count(), witness.element_count());
                    assert_eq!(out.nodes().len(), witness.nodes().len(), "{} {target}", zone.kind.name());
                    assert_eq!(difference(&raised, &out).element_count(), part(1).element_count());
                    if zone.kind.dim() == 3 {
                        let (skin, expected) = (envelope(&out).unwrap(), envelope(&witness).unwrap());
                        assert_eq!(skin.element_count(), expected.element_count());
                        close(volume(&nodes, &out), 1.0);
                    }
                }
            }
        }
        // A quadratic skin gives its middles to the linear solid it wraps.
        let solid = cube(&mut nodes, tetrahedra);
        let skin = change_kind(&mut nodes, &envelope(&solid).unwrap(), "QUAD").unwrap();
        for mixed in [skin.union(&solid), solid.union(&skin)] {
            let out = change_kind(&mut nodes, &mixed, "QUAD").unwrap();
            let volume = Mesh::single(out.zones.iter().find(|z| z.kind == kind).unwrap().clone());
            assert_eq!(difference(&envelope(&volume).unwrap(), &skin).element_count(), 0);
        }
    }
}

/// `TRI6` a-b-c whose edge a-b has the middle `m`, and `TRI3` b-a-d.
fn curved_pair(nodes: &mut NodeStore) -> (Mesh, Mesh, NodeId) {
    let [a, b, c, d] =
        [(0.0, 0.0), (2.0, 0.0), (1.0, 2.0), (1.0, -2.0)].map(|(x, y)| point(nodes, x, y, 0.0));
    let [m, n, o] = [(1.1, -0.3), (1.5, 1.0), (0.5, 1.0)].map(|(x, y)| point(nodes, x, y, 0.0));
    let curved = Mesh::single(Zone::new(ElemKind::Tri6, "DEFA", vec![a, m, b, n, c, o]));
    (curved, Mesh::single(Zone::new(ElemKind::Tri3, "DEFA", vec![b, a, d])), m)
}

#[test]
fn raising_a_neighbour_keeps_the_curved_interface() {
    for quadratic_first in [true, false] {
        let mut nodes = NodeStore::default();
        let (curved, flat, m) = curved_pair(&mut nodes);
        let mixed = if quadratic_first { curved.union(&flat) } else { flat.union(&curved) };
        let before = nodes.len();
        let out = change_kind(&mut nodes, &mixed, "QUAD").unwrap();
        assert_eq!(nodes.len() - before, 2, "only the two free edges of the linear triangle");
        assert_eq!(nodes.xyz(m), [1.1, -0.3, 0.0]);
        let raised = difference(&out, &curved);
        assert_eq!((raised.element_count(), raised.zones[0].conn[1]), (1, m));
        assert_eq!(boundary(&out).unwrap().element_count(), 4);
    }
}

/// Two quadratic elements may leave a slit between them. A linear element on
/// that edge could follow either lip: nothing is welded and nothing created.
#[test]
fn an_edge_with_two_middles_is_refused_to_linear_elements_only() {
    let mut nodes = NodeStore::default();
    let (curved, flat, m) = curved_pair(&mut nodes);
    let e = curved.zones[0].conn.clone();
    let [x, y, z] = nodes.xyz(m);
    let twin = point(&mut nodes, x, y, z);
    let other = Mesh::single(Zone::new(ElemKind::Tri6, "DEFA", vec![e[0], twin, e[2], e[3], e[4], e[5]]));
    let slit = curved.union(&other);
    let far = [5.0, 6.0, 7.0].map(|x| point(&mut nodes, x, x * x, 0.0));
    let far = Mesh::single(Zone::new(ElemKind::Tri3, "DEFA", far.to_vec()));
    let before = nodes.len();
    for mixed in [slit.union(&far).union(&flat), far.union(&flat).union(&slit)] {
        for target in ["QUAD", "TRI6"] {
            let error = change_kind(&mut nodes, &mixed, target).unwrap_err().to_string();
            assert!(error.contains("2 milieux"), "{error}");
            assert_eq!(nodes.len(), before);
        }
        for target in ["LINE", "TRI3"] {
            assert_eq!(change_kind(&mut nodes, &mixed, target).unwrap().nodes().len(), 7);
        }
    }
    assert_eq!(change_kind(&mut nodes, &slit, "QUAD").unwrap(), slit);
    let out = change_kind(&mut nodes, &slit.union(&far), "QUAD").unwrap();
    assert_eq!(difference(&out, &slit).nodes().len(), 6);
    // Once the user has merged the middles, the edge has one.
    nodes.merge(twin, m);
    let merged = nodes.canonical_mesh(&slit.union(&flat));
    let out = change_kind(&mut nodes, &merged, "QUAD").unwrap();
    assert!(out.zones[0].elements().all(|e| e[1] == m));
}

#[test]
fn a_middle_that_is_a_corner_of_the_neighbour_is_refused() {
    let mut nodes = NodeStore::default();
    let (curved, _, m) = curved_pair(&mut nodes);
    let e = &curved.zones[0].conn;
    let sliver = Mesh::single(Zone::new(ElemKind::Tri3, "DEFA", vec![e[0], m, e[2]]));
    let before = nodes.len();
    for mixed in [curved.union(&sliver), sliver.union(&curved)] {
        let error = change_kind(&mut nodes, &mixed, "QUAD").unwrap_err().to_string();
        assert!(error.contains("sommet"), "{error}");
        assert_eq!(nodes.len(), before);
    }
}

#[test]
fn quadratic_sweeps_that_do_not_exist_are_refused() {
    let mut nodes = NodeStore::default();
    let p = Path::Translation([0.0, 0.0, 1.0]);
    let mut face = |kind: ElemKind, x: f64| {
        let ids = (0..kind.nodes()).map(|i| point(&mut nodes, x + (i as f64).cos(), (i as f64).sin(), 0.0));
        Mesh::single(Zone::new(kind, "DEFA", ids.collect()))
    };
    let (tri, quad, flat) = (face(ElemKind::Tri6, 0.0), face(ElemKind::Qua8, 3.0), face(ElemKind::Qua4, 6.0));
    for (base, tetrahedra, word) in
        [(&tri, false, "PR15"), (&quad, true, "TRI6"), (&quad.union(&flat), false, "melant")]
    {
        let e = sweep_surface(&mut nodes, base, p, Grading::count(1), tetrahedra, "DEFA").unwrap_err();
        assert!(e.to_string().contains(word), "{e}");
    }
    let prism = Mesh::single(Zone::new(ElemKind::Pri6, "DEFA", (0..6).collect()));
    assert!(change_kind(&mut nodes, &prism, "QUAD").is_err());
}
