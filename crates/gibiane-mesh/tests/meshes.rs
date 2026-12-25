use gibiane_core::mesh::MAX_NODES;
use gibiane_core::{ElemKind, Mesh, NodeStore};
use gibiane_mesh::*;

fn style(elem: ElemKind) -> Style {
    Style { elem: Some(elem), color: "DEFA".into() }
}

/// Unit-height rectangle of width 2 cut in `n` by `m`.
fn rectangle(nodes: &mut NodeStore, elem: ElemKind, n: i64, m: i64) -> Mesh {
    let s = style(elem);
    let p =
        [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]].map(|[x, y]| nodes.add([x, y, 0.0], 0.0).unwrap());
    let sides: Vec<Mesh> = [(0, 1, n), (1, 2, m), (2, 3, n), (3, 0, m)]
        .iter()
        .map(|&(a, b, k)| line(nodes, p[a], p[b], Grading::count(k), &s).unwrap())
        .collect();
    surface(nodes, [&sides[0], &sides[1], &sides[2], &sides[3]], &s).unwrap()
}

fn area(nodes: &NodeStore, mesh: &Mesh) -> f64 {
    mesh.zones
        .iter()
        .flat_map(|z| z.elements())
        .map(|e| {
            (0..e.len())
                .map(|i| {
                    let (a, b) = (nodes.xyz(e[i]), nodes.xyz(e[(i + 1) % e.len()]));
                    0.5 * (a[0] * b[1] - a[1] * b[0])
                })
                .sum::<f64>()
        })
        .sum()
}

#[test]
fn line_has_equal_elements_and_exact_ends() {
    let mut nodes = NodeStore::default();
    let (a, b) = (nodes.add([0.0; 3], 0.0).unwrap(), nodes.add([3.0, 4.0, 0.0], 0.0).unwrap());
    let mesh = line(&mut nodes, a, b, Grading::count(4), &style(ElemKind::Seg2)).unwrap();
    assert_eq!((mesh.element_count(), mesh.nodes().len()), (4, 5));
    assert_eq!(end_points(&mesh).unwrap(), (a, b));
    for e in mesh.zones[0].elements() {
        assert!((nodes.distance(e[0], e[1]) - 1.25).abs() < 1e-12);
    }
}

#[test]
fn densities_choose_count_and_grading() {
    let mut nodes = NodeStore::default();
    let (a, b) = (nodes.add([0.0; 3], 0.1).unwrap(), nodes.add([1.0, 0.0, 0.0], 0.3).unwrap());
    let grading = Grading { count: None, start: 0.1, end: 0.3 };
    let mesh = line(&mut nodes, a, b, grading, &style(ElemKind::Seg2)).unwrap();
    let sizes: Vec<f64> = mesh.zones[0].elements().map(|e| nodes.distance(e[0], e[1])).collect();
    assert!((sizes.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    assert!((sizes[sizes.len() - 1] / sizes[0] - 3.0).abs() < 1e-9);
    assert!(line(&mut nodes, a, b, Grading::count(0), &style(ElemKind::Seg2)).is_err());
    assert!(line(&mut nodes, a, a, Grading::count(2), &style(ElemKind::Seg2)).is_err());
}

#[test]
fn surfaces_of_every_family() {
    for (elem, elements, node_count) in
        [(ElemKind::Qua4, 6, 12), (ElemKind::Tri3, 12, 12), (ElemKind::Qua8, 6, 29), (ElemKind::Tri6, 12, 35)]
    {
        let mut nodes = NodeStore::default();
        let mesh = rectangle(&mut nodes, elem, 3, 2);
        assert_eq!(mesh.zones[0].kind, elem);
        assert_eq!(mesh.element_count(), elements, "{elem:?}");
        assert_eq!(mesh.nodes().len(), node_count, "{elem:?}");
        assert!((area(&nodes, &mesh) - 2.0).abs() < 1e-12, "{elem:?}");
        let border = boundary(&mesh).unwrap();
        assert_eq!(border.element_count(), 10);
        polyline(&border).unwrap();
    }
}

#[test]
fn translation_continues_from_third_side() {
    let mut nodes = NodeStore::default();
    let s = style(ElemKind::Qua4);
    let (a, b) = (nodes.add([0.0; 3], 0.0).unwrap(), nodes.add([2.0, 0.0, 0.0], 0.0).unwrap());
    let base = line(&mut nodes, a, b, Grading::count(4), &s).unwrap();
    let once = translate_line(&mut nodes, &base, [0.0, 1.0, 0.0], Grading::count(2), &s).unwrap();
    assert!((area(&nodes, &once) - 2.0).abs() < 1e-12);
    let twice = translate_line(&mut nodes, &once, [0.0, 1.0, 0.0], Grading::count(1), &s).unwrap();
    assert_eq!((twice.element_count(), twice.nodes().len()), (12, 20));
    assert!((area(&nodes, &twice) - 4.0).abs() < 1e-12);
}

#[test]
fn extrusion_makes_hexahedra() {
    let mut nodes = NodeStore::default();
    let base = rectangle(&mut nodes, ElemKind::Qua4, 3, 2);
    let volume = sweep_surface(
        &mut nodes,
        &base,
        Path::Translation([0.0, 0.0, 1.0]),
        Grading::count(2),
        false,
        "DEFA",
    )
    .unwrap();
    assert_eq!(volume.zones[0].kind, ElemKind::Cub8);
    assert_eq!((volume.element_count(), volume.nodes().len()), (12, 36));
}

#[test]
fn elimination_joins_coincident_nodes() {
    let mut nodes = NodeStore::default();
    let left = rectangle(&mut nodes, ElemKind::Qua4, 2, 2);
    let right = transformed(&mut nodes, &left, |p| [p[0] + 2.0, p[1], p[2]]).unwrap();
    let both = left.union(&right);
    assert_eq!(both.nodes().len(), 18);
    assert_eq!(eliminate(&mut nodes, &both, None, 1e-6).unwrap(), 3);
    let joined = nodes.canonical_mesh(&both);
    assert_eq!(joined.nodes().len(), 15);
    assert_eq!(boundary(&joined).unwrap().element_count(), 12);
    assert!(eliminate(&mut nodes, &both, None, 0.0).is_err());
}

#[test]
fn selections() {
    let mut nodes = NodeStore::default();
    let mesh = rectangle(&mut nodes, ElemKind::Qua4, 4, 2);
    let near = closest(&nodes, &mesh, [1.1, 0.4, 0.0]).unwrap();
    assert_eq!(nodes.xyz(near), [1.0, 0.5, 0.0]);
    let edge = Surface::Line([0.0; 3], [0.0, 1.0, 0.0]);
    assert_eq!(on_surface(&nodes, &mesh, edge, 1e-9).unwrap().len(), 3);
    assert_eq!(containing(&mesh, near).element_count(), 4);
    assert!(element(&mesh, 9).is_err());
    assert_eq!(element(&mesh, 8).unwrap().element_count(), 1);
}

#[test]
fn arc_keeps_radius() {
    let mut nodes = NodeStore::default();
    let c = nodes.add([1.0, 1.0, 0.0], 0.0).unwrap();
    let a = nodes.add([3.0, 1.0, 0.0], 0.0).unwrap();
    let b = nodes.add([1.0, 3.0, 0.0], 0.0).unwrap();
    let (mesh, gap) = arc(&mut nodes, (a, c, b), Grading::count(6), &style(ElemKind::Seg2)).unwrap();
    assert_eq!(gap, None);
    for n in mesh.nodes() {
        assert!((nodes.distance(c, n) - 2.0).abs() < 1e-12);
    }
    let bad = nodes.add([9.0, 9.0, 0.0], 0.0).unwrap();
    assert!(arc(&mut nodes, (a, c, bad), Grading::count(6), &style(ElemKind::Seg2)).is_err());
}

/// Four million quadrangles each: together more than one connectivity may hold.
#[test]
fn unions_are_bounded() {
    let zone =
        |color: &str| Mesh::single(gibiane_core::Zone::new(ElemKind::Qua4, color, vec![0; 16_000_000]));
    assert!(unite(&zone("ROUG"), &zone("BLEU")).is_err());
}

/// Near the cap, `DALL` and `TRAN` accept exactly the nodes they create.
#[test]
fn patches_reserve_only_the_nodes_they_create() {
    for elem in [ElemKind::Qua4, ElemKind::Tri3, ElemKind::Qua8, ElemKind::Tri6] {
        let style = Style { elem: Some(elem), color: "DEFA".into() };
        let (n, m) = (3usize, 2usize);
        let total = match elem {
            ElemKind::Qua8 => 3 * n * m + 2 * n + 2 * m + 1,
            ElemKind::Tri6 => (2 * n + 1) * (2 * m + 1),
            _ => (n + 1) * (m + 1),
        };
        let columns = if matches!(elem, ElemKind::Qua8 | ElemKind::Tri6) { 2 * n + 1 } else { n + 1 };

        for dall in [true, false] {
            let mut nodes = NodeStore::default();
            let corners = [[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]];
            let p = corners.map(|[x, y]| nodes.add([x, y, 0.0], 0.0).unwrap());
            let count = |k: usize| Grading::count([n, m][k % 2] as i64);
            let sides: Vec<Mesh> = (0..if dall { 4 } else { 1 })
                .map(|k| line(&mut nodes, p[k], p[(k + 1) % 4], count(k), &style).unwrap())
                .collect();
            // Fill the session so that only the patch's own nodes still fit.
            let new = total - if dall { nodes.len() } else { columns };
            while nodes.len() < MAX_NODES - new {
                nodes.add([0.0; 3], 0.0).unwrap();
            }
            if dall {
                surface(&mut nodes, [&sides[0], &sides[1], &sides[2], &sides[3]], &style).unwrap();
            } else {
                translate_line(&mut nodes, &sides[0], [0.0, 2.0, 0.0], count(1), &style).unwrap();
            }
            assert_eq!(nodes.len(), MAX_NODES, "{elem:?} dall={dall}");
            assert!(nodes.add([0.0; 3], 0.0).is_err());
        }
    }
}
