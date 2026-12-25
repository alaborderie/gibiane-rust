//! Meshes that used to overlap, collapse or panic: each is refused, and its sound
//! neighbour is not.

use gibiane_core::{ElemKind, ErrorKind, Mesh, NodeStore, Zone};
use gibiane_mesh::*;

fn style(elem: ElemKind) -> Style {
    Style { elem: Some(elem), color: "DEFA".into() }
}

#[track_caller]
fn refused<T: std::fmt::Debug>(result: gibiane_core::Result<T>, words: &str) {
    let e = result.unwrap_err();
    assert_eq!(e.kind, ErrorKind::Mesh);
    assert!(e.to_string().contains(words), "{e}");
}

/// A unit square of 2 by 2 elements in the plane `z`.
fn square(nodes: &mut NodeStore, elem: ElemKind, z: f64) -> Mesh {
    let [a, b] = [0.0, 1.0].map(|x| nodes.add([x, 0.0, z], 0.0).unwrap());
    let base = line(nodes, a, b, Grading::count(2), &style(elem)).unwrap();
    translate_line(nodes, &base, [0.0, 1.0, 0.0], Grading::count(2), &style(elem)).unwrap()
}

fn lifted(nodes: &mut NodeStore, mesh: &Mesh, dz: f64) -> Mesh {
    transformed(nodes, mesh, |p| [p[0], p[1], p[2] + dz]).unwrap()
}

fn along_z(length: f64) -> Path {
    Path::Translation([0.0, 0.0, length])
}

#[test]
fn a_volume_goes_on_outside_itself_only() {
    let one = Grading::count(1);
    for (elem, tetrahedra) in [
        (ElemKind::Qua4, false),
        (ElemKind::Tri3, false),
        (ElemKind::Qua8, false),
        (ElemKind::Tri6, false),
        (ElemKind::Tri3, true),
        (ElemKind::Tri6, true),
    ] {
        let nodes = &mut NodeStore::default();
        let base = square(nodes, elem, 0.0);
        let volume =
            sweep_surface(nodes, &base, along_z(1.0), Grading::count(2), tetrahedra, "DEFA").unwrap();
        let to =
            |nodes: &mut NodeStore, top: &Mesh| ruled_volume(nodes, &volume, top, one, tetrahedra, "DEFA");
        refused(to(nodes, &base), "recouvre");
        for z in [0.75, 0.25, -0.5] {
            let top = lifted(nodes, &base, z);
            refused(to(nodes, &top), "recouvre");
        }
        for length in [-0.25, -3.0] {
            refused(sweep_surface(nodes, &volume, along_z(length), one, tetrahedra, "DEFA"), "recouvre");
        }
        // A surface under the first face, or on the wrong side of it.
        let inside = lifted(nodes, &base, 0.5);
        refused(ruled_volume(nodes, &inside, &volume, one, tetrahedra, "DEFA"), "recouvre");
        let under = lifted(nodes, &base, -0.5);
        let longer = ruled_volume(nodes, &under, &volume, one, tetrahedra, "DEFA").unwrap();
        let top = lifted(nodes, &base, 1.5);
        let longer = ruled_volume(nodes, &longer, &top, one, tetrahedra, "DEFA").unwrap();
        assert_eq!(longer.element_count(), 2 * volume.element_count());
        // Two ends of 1 by 1 and four sides of 1 by 2, seen from outside.
        let skin = envelope(&longer).unwrap();
        assert_eq!(
            face(&longer, 3).unwrap().element_count() + 2 * base.element_count(),
            skin.element_count()
        );
    }
}

/// Each layer leaves its face outward, but the ring comes round to its start.
#[test]
fn a_ring_may_close_but_not_run_into_itself() {
    let nodes = &mut NodeStore::default();
    let base = square(nodes, ElemKind::Qua4, 0.0);
    let turn = |angle: f64| Path::Rotation { centre: [3.0, 0.0, 0.0], axis: [0.0, 1.0, 0.0], angle };
    let sweep = |nodes: &mut NodeStore, from: &Mesh, angle: f64| {
        sweep_surface(nodes, from, turn(angle), Grading::count(6), false, "DEFA")
    };
    let most = sweep(nodes, &base, 270.0).unwrap();
    // Up to the first face, on it with nodes of its own, or on its very nodes.
    assert!(sweep(nodes, &most, 80.0).is_ok());
    assert!(sweep(nodes, &most, 90.0).is_ok());
    let closed = ruled_volume(nodes, &most, &base, Grading::count(2), false, "DEFA").unwrap();
    assert_eq!(envelope(&closed).unwrap().element_count(), 8 * 8);
    refused(sweep(nodes, &most, 100.0), "recouvre");
    refused(sweep(nodes, &most, 360.0), "recouvre");
}

/// Far from zero, where neighbouring doubles are 0.016 apart, as near it.
#[test]
fn rings_are_judged_alike_wherever_they_are() {
    let turns = [([0.0, 0.0, 1.0], 0.0), ([1.0, 2.0, -0.5], 77.0), ([0.3, -1.0, 2.0], 200.0)];
    let moves = [[0.0; 3], [0.0, 0.0, 1e8], [0.0, 0.0, 1e14], [1e14, -1e14, 1e14]];
    for (elem, tetrahedra) in [
        (ElemKind::Qua4, false),
        (ElemKind::Qua8, false),
        (ElemKind::Tri3, false),
        (ElemKind::Tri6, false),
        (ElemKind::Tri3, true),
        (ElemKind::Tri6, true),
    ] {
        for ((axis, tilt), by) in turns.into_iter().flat_map(|t| moves.map(|by| (t, by))) {
            let turned = rotation([0.0; 3], axis, tilt).unwrap();
            let place = |p: [f64; 3]| {
                let q = turned(p);
                [0, 1, 2].map(|k| q[k] + by[k])
            };
            let nodes = &mut NodeStore::default();
            let base = square(nodes, elem, 0.0);
            let base = transformed(nodes, &base, place).unwrap();
            let (centre, along) = (place([3.0, 0.0, 0.0]), turned([0.0, 1.0, 0.0]));
            let sweep = |nodes: &mut NodeStore, from: &Mesh, angle: f64| {
                let path = Path::Rotation { centre, axis: along, angle };
                sweep_surface(nodes, from, path, Grading::count(6), tetrahedra, "DEFA")
            };
            let most = sweep(nodes, &base, 270.0).unwrap();
            for angle in [80.0, 90.0] {
                assert!(sweep(nodes, &most, angle).is_ok(), "{elem:?} {tetrahedra} {tilt} {by:?} {angle}");
            }
            for angle in [92.0, 180.0] {
                refused(sweep(nodes, &most, angle), "recouvre");
            }
            let first = face(&most, 1).unwrap();
            let closed = ruled_volume(nodes, &most, &first, Grading::count(2), tetrahedra, "DEFA");
            assert!(closed.is_ok(), "{elem:?} {tetrahedra} {tilt} {by:?}");
        }
    }
}

/// A side of the first volume follows a parabola, 0.125 beyond its nodes or short of
/// them, and a second volume comes near. The nodes alone tell neither from the other.
#[test]
fn curved_sides_are_followed_between_nodes() {
    let one = Grading::count(1);
    for (elem, tetrahedra) in [(ElemKind::Qua8, false), (ElemKind::Tri6, false), (ElemKind::Tri6, true)] {
        // Bulge of the side, extent of the second volume along it, where they touch.
        for (bulge, [low, high], touch) in [(2.0, [0.0, 1.0], 1.125), (-2.0, [0.2, 0.3], 0.88)] {
            for (angle, gap) in [0.0, 77.0]
                .into_iter()
                .flat_map(|a| [0.1, 0.07, 0.01, 1e-3, 1e-4, -1e-4, -1e-3, -0.01, -0.075].map(|g| (a, g)))
            {
                let place = rotation([0.0; 3], [1.0, 2.0, -0.5], angle).unwrap();
                let nodes = &mut NodeStore::default();
                let [a, b] = [0.0, 1.0].map(|x| nodes.add([x, 0.0, 0.0], 0.0).unwrap());
                let side = line(nodes, a, b, one, &style(elem)).unwrap();
                let flat = translate_line(nodes, &side, [0.0, 1.0, 0.0], one, &style(elem)).unwrap();
                let curved =
                    transformed(nodes, &flat, |[x, y, z]| place([x + bulge * y * (0.5 - y), y, z])).unwrap();
                let other =
                    transformed(nodes, &flat, |[x, y, z]| place([x + 2.0, low + (high - low) * y, z - 1.0]))
                        .unwrap();
                let sweep = |nodes: &mut NodeStore, from: &Mesh, by: [f64; 3]| {
                    sweep_surface(nodes, from, Path::Translation(place(by)), one, tetrahedra, "DEFA")
                };
                let volume = sweep(nodes, &curved.union(&other), [0.0, 0.0, 1.0]).unwrap();
                let longer = sweep(nodes, &volume, [touch + gap - 2.0, 0.0, 0.5]);
                if gap > 0.0 {
                    assert!(longer.is_ok(), "{elem:?} {tetrahedra} {bulge} {angle} {gap}");
                } else {
                    refused(longer, "recouvre");
                }
            }
        }
    }
}

/// Two solids that share a face may meet again by the other end.
#[test]
fn a_ring_of_two_curved_solids_does_not_run_into_itself() {
    for (elem, tetrahedra) in [(ElemKind::Qua8, false), (ElemKind::Tri6, false), (ElemKind::Tri6, true)] {
        for (first, second, sound) in [
            (170.0, 170.0, true),
            (180.0, 180.0, true),
            (180.0, 200.0, false),
            // Bent so far that chords of its parts are longer than its own.
            (120.0, 250.0, false),
        ] {
            let nodes = &mut NodeStore::default();
            let base = square(nodes, elem, 0.0);
            let sweep = |nodes: &mut NodeStore, from: &Mesh, angle: f64| {
                let path = Path::Rotation { centre: [3.0, 0.0, 0.0], axis: [0.0, 1.0, 0.0], angle };
                sweep_surface(nodes, from, path, Grading::count(1), tetrahedra, "DEFA")
            };
            let half = sweep(nodes, &base, first).unwrap();
            let ring = sweep(nodes, &half, second);
            if sound {
                assert!(ring.is_ok(), "{elem:?} {tetrahedra} {first} {second}");
            } else {
                refused(ring, "recouvre");
            }
        }
    }
}

/// The same bulging side and thin neighbour, turned and far away. The gaps are kept open
/// although the middle nodes of the thin one are rounded by a tenth of its width.
#[test]
fn curved_sides_are_followed_far_from_zero() {
    let one = Grading::count(1);
    let far = 1e14;
    for (elem, tetrahedra) in [(ElemKind::Qua8, false), (ElemKind::Tri6, false), (ElemKind::Tri6, true)] {
        for (turn, by) in [0, 34, 35, 39, 70]
            .into_iter()
            .flat_map(|turn| [[0.0, 0.0, far], [far, 0.0, 0.0], [far; 3], [1e10; 3]].map(|by| (turn, by)))
        {
            let axis = [1.0, f64::from(turn % 7) - 3.0, -0.7];
            let turned = rotation([0.0; 3], axis, f64::from(turn) * 7.3).unwrap();
            let place = |p: [f64; 3]| {
                let q = turned(p);
                [0, 1, 2].map(|k| q[k] + by[k])
            };
            for (bulge, [low, high], touch) in [(2.0, [0.0, 1.0], 1.125), (-2.0, [0.2, 0.3], 0.88)] {
                for gap in [0.1, 0.04, -0.1875, -0.25] {
                    let nodes = &mut NodeStore::default();
                    let [a, b] = [0.0, 1.0].map(|x| nodes.add([x, 0.0, 0.0], 0.0).unwrap());
                    let side = line(nodes, a, b, one, &style(elem)).unwrap();
                    let flat = translate_line(nodes, &side, [0.0, 1.0, 0.0], one, &style(elem)).unwrap();
                    let curved =
                        transformed(nodes, &flat, |[x, y, z]| place([x + bulge * y * (0.5 - y), y, z]))
                            .unwrap();
                    let other = transformed(nodes, &flat, |[x, y, z]| {
                        place([x + 2.0, low + (high - low) * y, z - 1.0])
                    })
                    .unwrap();
                    let sweep = |nodes: &mut NodeStore, from: &Mesh, by: [f64; 3]| {
                        sweep_surface(nodes, from, Path::Translation(turned(by)), one, tetrahedra, "DEFA")
                    };
                    let volume = sweep(nodes, &curved.union(&other), [0.0, 0.0, 1.0]).unwrap();
                    let longer = sweep(nodes, &volume, [touch + gap - 2.0, 0.0, 0.5]);
                    if gap > 0.0 {
                        assert!(longer.is_ok(), "{elem:?} {tetrahedra} {turn} {by:?} {bulge} {gap}");
                    } else {
                        refused(longer, "recouvre");
                    }
                }
            }
        }
    }
}

#[test]
fn volumes_meet_along_the_same_faces_only() {
    let one = Grading::count(1);
    let nodes = &mut NodeStore::default();
    let base = square(nodes, ElemKind::Qua4, 0.0);
    let volume = sweep_surface(nodes, &base, along_z(1.0), one, false, "DEFA").unwrap();
    let top = lifted(nodes, &base, 2.0);
    refused(ruled_volume(nodes, &volume, &top, one, true, "DEFA"), "memes faces");
    refused(sweep_surface(nodes, &volume, along_z(1.0), one, true, "DEFA"), "memes faces");
    let under = lifted(nodes, &base, -1.0);
    refused(ruled_volume(nodes, &under, &volume, one, true, "DEFA"), "memes faces");
    // Tetrahedra under prisms do meet: both have triangles there.
    let cut = sweep_surface(nodes, &base, along_z(1.0), one, true, "DEFA").unwrap();
    let both = sweep_surface(nodes, &cut, along_z(1.0), one, false, "DEFA").unwrap();
    assert_eq!(both.element_count(), 4 * 6 + 4 * 2);
    assert_eq!(face(&both, 3).unwrap().element_count(), 8 * 2 + 8);
}

/// An empty zone of any kind, first or last, changes nothing.
#[test]
fn empty_zones_are_ignored() {
    let empty = [ElemKind::Tri3, ElemKind::Qua8, ElemKind::Cub8, ElemKind::Seg3, ElemKind::Poi1];
    let with = |mesh: &Mesh, kind: ElemKind, first: bool| {
        let mut out = mesh.clone();
        out.zones.insert(if first { 0 } else { mesh.zones.len() }, Zone::new(kind, "RED", Vec::new()));
        out
    };
    for (kind, first) in empty.into_iter().flat_map(|k| [(k, true), (k, false)]) {
        let nodes = &mut NodeStore::default();
        let (one, linear) = (Grading::count(1), style(ElemKind::Qua4));
        let plain = square(nodes, ElemKind::Qua4, 0.0);
        let top = lifted(nodes, &plain, 1.0);
        let (base, end) = (with(&plain, kind, first), with(&top, kind, !first));
        for tetrahedra in [false, true] {
            let per = if tetrahedra { 6 } else { 1 };
            let ruled = ruled_volume(nodes, &base, &end, one, tetrahedra, "DEFA").unwrap();
            let swept = sweep_surface(nodes, &base, along_z(1.0), one, tetrahedra, "DEFA").unwrap();
            assert_eq!((ruled.element_count(), swept.element_count()), (4 * per, 4 * per));
            let longer = with(&ruled, kind, first);
            assert!(face(&longer, 3).is_ok() && envelope(&longer).is_ok());
            let longer = sweep_surface(nodes, &longer, along_z(1.0), one, tetrahedra, "DEFA").unwrap();
            assert_eq!(longer.element_count(), 8 * per);
        }
        let edge = with(&boundary(&base).unwrap(), kind, first);
        assert_eq!(edge.element_count(), 8);
        assert_eq!(translate_line(nodes, &edge, [0.0, 0.0, 1.0], one, &linear).unwrap().element_count(), 8);
        assert!(triangulate(nodes, &edge, &style(ElemKind::Tri3)).is_ok());
        assert_eq!(join(nodes, "LIAI", &base, &end, 2, 1.1, "DEFA").unwrap().mesh.element_count(), 4);
        assert!(orient(nodes, &base, None).is_ok());
        assert!(
            centroid(nodes, &base).unwrap().iter().zip([0.5, 0.5, 0.0]).all(|(x, y)| (x - y).abs() < 1e-12)
        );

        let nothing = Mesh::single(Zone::new(kind, "RED", Vec::new()));
        for tetrahedra in [false, true] {
            refused(ruled_volume(nodes, &nothing, &nothing, one, tetrahedra, "DEFA"), "vide");
            refused(
                ruled_volume(nodes, &plain, &nothing, one, tetrahedra, "DEFA"),
                "ne se correspondent pas",
            );
            refused(sweep_surface(nodes, &nothing, along_z(1.0), one, tetrahedra, "DEFA"), "vide");
        }
        refused(translate_line(nodes, &nothing, [0.0, 0.0, 1.0], one, &linear), "vide");
        refused(triangulate(nodes, &nothing, &linear), "vide");
        refused(join(nodes, "LIAI", &base, &nothing, 2, 1.0, "DEFA").map(|j| j.mesh), "vide");
        refused(face(&nothing, 1), "volume");
        refused(centroid(nodes, &nothing), "vide");
    }
}

/// `A B`, then `C B` or `B C` turned back over it, then away in space.
#[test]
fn a_line_folded_back_is_refused_in_space_too() {
    for elem in [ElemKind::Qua4, ElemKind::Tri3, ElemKind::Qua8, ElemKind::Tri6] {
        let s = &style(elem);
        let swept = |c: [f64; 3], turned: bool| {
            let nodes = &mut NodeStore::default();
            let points = [[0.0; 3], [1.0, 0.0, 0.0], c, [0.2, 0.0, 1.0]].map(|p| nodes.add(p, 0.0).unwrap());
            let [a, b, c, d] = points;
            let mut part = |from, to| line(nodes, from, to, Grading::count(2), s).unwrap();
            let middle = if turned { part(c, b) } else { part(b, c) };
            let whole = part(a, b).union(&middle).union(&part(c, d));
            translate_line(nodes, &whole, [0.0, 1.0, 0.0], Grading::count(2), s)
        };
        for turned in [true, false] {
            refused(swept([0.2, 0.0, 0.0], turned), "retournes");
            refused(swept([-0.5, 0.0, 0.0], turned), "retournes");
            // As sharp as it may be, a fold that leaves a gap is sound.
            assert!(swept([0.2, 0.0, 0.01], turned).is_ok(), "{elem:?} {turned}");
            assert!(swept([2.0, 0.0, 0.0], turned).is_ok(), "{elem:?} {turned}");
        }
    }
}

#[test]
fn an_arc_has_enough_segments_to_turn() {
    let nodes = &mut NodeStore::default();
    let [o, a, b, half] =
        [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]].map(|p| nodes.add(p, 0.1).unwrap());
    let axis = [0.0, 0.0, 1.0];
    for (elem, angle, least) in [
        (ElemKind::Seg2, 360.0_f64, 3),
        (ElemKind::Seg3, 360.0, 2),
        (ElemKind::Seg2, -360.0, 3),
        (ElemKind::Seg2, 180.0, 2),
        (ElemKind::Seg2, 270.0, 2),
        (ElemKind::Seg2, 179.0, 1),
        (ElemKind::Seg3, 180.0, 1),
    ] {
        for (closed, n) in [false, angle.abs() == 360.0].into_iter().flat_map(|c| (1..5).map(move |n| (c, n)))
        {
            let made = arc_about(nodes, a, ([0.0; 3], axis, angle), closed, Grading::count(n), &style(elem));
            if n >= least {
                assert_eq!(made.unwrap().element_count(), n as usize);
            } else {
                refused(made, "demi-tour");
            }
        }
    }
    let seg2 = &style(ElemKind::Seg2);
    // The long way round, from `a` to `b`.
    refused(arc_through(nodes, (a, half, b), Grading::count(1), seg2), "demi-tour");
    assert!(arc_through(nodes, (a, half, b), Grading::count(2), seg2).is_ok());
    assert!(arc(nodes, (a, o, b), Grading::count(1), seg2).is_ok());
    // One long segment among many, and segments too short to have two ends.
    let uneven = Grading { count: Some(-3), start: 0.01, end: 10.0 };
    refused(arc_about(nodes, a, ([0.0; 3], axis, 360.0), false, uneven, seg2), "demi-tour");
    refused(arc_about(nodes, a, ([0.0; 3], axis, 1e-13), false, Grading::count(1), seg2), "nulle");
}

/// The smallest full circle of SEG3 is round enough to be swept.
#[test]
fn two_curved_segments_make_a_cylinder() {
    for (elem, n) in [(ElemKind::Qua8, 2), (ElemKind::Tri6, 3), (ElemKind::Qua4, 3)] {
        let nodes = &mut NodeStore::default();
        let a = nodes.add([1.0, 0.0, 0.0], 0.0).unwrap();
        let about = ([0.0; 3], [0.0, 0.0, 1.0], 360.0);
        let circle = arc_about(nodes, a, about, true, Grading::count(n), &style(elem)).unwrap();
        assert!(translate_line(nodes, &circle, [0.0, 0.0, 1.0], Grading::count(1), &style(elem)).is_ok());
    }
}

#[test]
fn joints_need_sound_supports_and_nodes_of_their_own() {
    let nodes = &mut NodeStore::default();
    let mut p = |x: f64, y: f64, z: f64| nodes.add([x, y, z], 0.0).unwrap();
    let (a, b, c, d) = (p(0., 0., 0.), p(1., 0., 0.), p(1., 1., 0.), p(0., 1., 0.));
    let (a2, b2, c2, d2) = (p(0., 0., 0.01), p(1., 0., 0.01), p(1., 1., 0.01), p(0., 1., 0.01));
    let (on_a, half, half2) = (p(0., 0., 0.), p(0.5, 0., 0.), p(0.5, 0., 0.01));
    use ElemKind::{Qua4, Seg2, Seg3, Tri3};
    let join = |kind: ElemKind, e: &[usize], f: &[usize]| {
        let of = |conn: &[usize]| Mesh::single(Zone::new(kind, "DEFA", conn.to_vec()));
        join(nodes, "JOINT", &of(e), &of(f), kind.dim(), 0.1, "DEFA").map(|j| j.mesh.element_count())
    };
    for (kind, sound, facing, bad) in [
        (Seg2, vec![a, b], vec![a2, b2], vec![vec![a, a], vec![a, on_a]]),
        (
            Seg3,
            vec![a, half, b],
            vec![a2, half2, b2],
            vec![vec![a, half, a], vec![a, on_a, b], vec![a, b, b]],
        ),
        (Tri3, vec![a, b, c], vec![a2, b2, c2], vec![vec![a, b, b], vec![a, b, on_a], vec![a, half, b]]),
        (Qua4, vec![a, b, c, d], vec![a2, b2, c2, d2], vec![vec![a, b, c, c], vec![a, b, on_a, d]]),
    ] {
        assert_eq!(join(kind, &sound, &facing).unwrap(), 1);
        for bad in bad {
            refused(join(kind, &bad, &facing), "confondus");
            refused(join(kind, &facing, &bad), "confondus");
            // Even beside a sound one.
            refused(join(kind, &[sound.clone(), bad].concat(), &facing), "confondus");
        }
        // One node on both sides, then all.
        let mut hinged = facing.clone();
        hinged[0] = sound[0];
        refused(join(kind, &sound, &hinged), "noeuds communs");
        refused(join(kind, &sound, &sound), "noeuds communs");
    }
}

#[test]
fn prisms_stand_on_triangles() {
    for (elem, surface) in [(ElemKind::Pr15, ElemKind::Tri6), (ElemKind::Pri6, ElemKind::Tri3)] {
        let nodes = &mut NodeStore::default();
        let base = square(nodes, elem, 0.0);
        let volume = sweep_surface(nodes, &base, along_z(1.0), Grading::count(1), false, "DEFA").unwrap();
        assert_eq!((base.zones[0].kind, base.element_count()), (surface, 8));
        assert_eq!((volume.zones[0].kind, volume.element_count()), (elem, 8));
    }
}

/// Arcs below, at and above half a turn, nearly closed ones and flat ones: every node
/// is on the circle, at equal steps, and one of them is the point given.
#[test]
fn an_arc_through_three_points_stays_on_its_circle() {
    for degrees in [0.001_f64, 1.0, 60.0, 179.0, 180.0, 181.0, 270.0, 359.0, 359.999] {
        // In a tilted plane, about a point that is not the origin.
        let (u, v, o) = ([0.8, 0.0, 0.6], [-0.36, 0.8, 0.48], [2.0, -1.0, 0.5]);
        let at = |part: f64| {
            let (sin, cos) = (part * degrees.to_radians()).sin_cos();
            [0, 1, 2].map(|i| o[i] + cos * u[i] + sin * v[i])
        };
        for elem in [ElemKind::Seg2, ElemKind::Seg3] {
            let nodes = &mut NodeStore::default();
            let [a, middle, b] = [0.0, 0.25, 1.0].map(|part| nodes.add(at(part), 0.1).unwrap());
            let line = arc_through(nodes, (a, middle, b), Grading::count(8), &style(elem)).unwrap();
            let steps = 8 * (elem.nodes() - 1);
            let chain = polyline(&line).unwrap();
            assert_eq!(chain.len(), steps + 1);
            // The points are known to a few last digits, and so is the circle: the less
            // so the smaller the triangle they make.
            let small = (0.25 * degrees.min(360.0 - degrees).to_radians()).min(0.5);
            for (i, &n) in chain.iter().enumerate() {
                let (got, wanted) = (nodes.xyz(n), at(i as f64 / steps as f64));
                let off = (0..3).fold(0.0_f64, |m, k| m.max((got[k] - wanted[k]).abs()));
                assert!(off <= 1e-15 / small, "{degrees} {elem:?} {i}: {off:e}");
            }
        }
    }
}
