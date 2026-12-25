//! Forms of the Cast3M 2026 notices: `COUT` with a point, `ARET`, the element pressures
//! and directions of `PRES`, the official calls of `POD`, `SUIT`, `ENLE` and `INSE`.
//! Every reference is a closed form.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::ErrorKind;
use std::f64::consts::PI;

#[track_caller]
fn all_true(source: &str, names: &[&str]) {
    let r = ok(source);
    for name in names {
        assert!(r.logical(name), "{name} is false in {source}");
    }
}

// --- COUT ------------------------------------------------------------------

const AREA: &str = "I = INTG (MODE S THERMIQUE) (MANU CHPO S 1 'T' 1.) ;";
/// The same on triangles in space, carried by a shell.
const AREA_3D: &str =
    "MM = MODE S MECANIQUE ELASTIQUE DKT ; ME = MASS MM (MATE MM YOUN 1. NU 0. RHO 1. EPAI 1.) ;
    UN = MANU CHPO S 1 UX 1. ; I = XTY (DIAG (LUMP ME)) UN (MOTS UX) (MOTS UX) ;";
const SQUARE: &str = "A = 0. 0. ; B = 2. 0. ; C = 2. 1. ; D = 0. 1. ;";

#[test]
fn a_line_is_joined_to_a_point() {
    // Whatever the order of the operands, the way of the line and `OPTI ELEM`.
    for elem in ["SEG2", "TRI3", "QUA4"] {
        for call in ["COUT L D", "COUT D L", "COUT (INVE L) D", "L COUT D", "COUTURE L D"] {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM {elem} ; {SQUARE} L = DROI 5 A B ; S = {call} ; N = NBNO S ; E = NBEL S ;
                 T = NBEL (S ELEM 'TRI3') ; {AREA} CO = NBEL (CONT S) ;
                 S1 = NBEL (COTE 1 S) ; S2 = NBEL (COTE 2 S) ; S3 = NBEL (COTE 3 S) ;"
            ));
            assert_eq!([r.int("N"), r.int("E"), r.int("T"), r.int("CO")], [7, 5, 5, 7], "{elem} {call}");
            assert_eq!([r.int("S1"), r.int("S2"), r.int("S3")], [5, 1, 1]);
            close(r.real("I"), 1.0, 1e-14);
        }
    }
}

/// Orientation read back from the order of the nodes: twice the signed area.
#[test]
fn plane_fans_turn_counterclockwise() {
    for line in ["DROI 3 A B", "DROI 3 B A"] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM TRI3 ; {SQUARE} S = COUT ({line}) D ; M = 9. ;
             REPE BE (NBEL S) ; E = CHAN (S ELEM &BE) 'POI1' ; P = E POIN 1 ; Q = E POIN 2 ; R = E POIN 3 ;
             PX PY = COOR P ; QX QY = COOR Q ; RX RY = COOR R ;
             J = ((QX - PX) * (RY - PY)) - ((QY - PY) * (RX - PX)) ; M = MINI (PROG M J) ; FIN BE ;"
        ));
        close(r.real("M"), 2.0 / 3.0, 1e-13);
    }
}

#[test]
fn quadratic_fans_follow_the_curve() {
    let r = ok(&format!(
        "OPTI DIME 2 ELEM TRI6 ; O = 0. 0. ; A = 1. 0. ; B = 0. 1. ; S = COUT (CERC 8 A O B) O ;
         N = NBNO S ; E = NBEL (S ELEM 'TRI6') ; {AREA} S2 = COTE 2 S ; N2 = NBNO S2 ;"
    ));
    // 17 nodes on the arc, 9 middles of the spokes, the centre.
    assert_eq!([r.int("N"), r.int("E"), r.int("N2")], [27, 8, 3]);
    close(r.real("I"), PI / 4.0, 1e-5);
    // The arc swells beyond the point: the element would turn back.
    fails(
        "OPTI DIME 2 ELEM TRI6 ; O = 0. 0. ; A = 1. 0. ; B = 0. 1. ; P = 0.6 0.6 ; S = COUT (CERC 1 A O B) P ;",
        ErrorKind::Mesh,
    );
}

#[test]
fn a_closed_line_is_joined_to_a_point_inside() {
    let ring = format!(
        "OPTI DIME 2 ELEM QUA4 ; {SQUARE} L = (DROI 4 A B) ET (DROI 2 B C) ET (DROI 4 C D) ET (DROI 2 D A) ;"
    );
    let r =
        ok(&format!("{ring} S = COUT L (0.7 0.4) ; N = NBNO S ; E = NBEL S ; {AREA} CO = NBEL (CONT S) ;"));
    assert_eq!([r.int("N"), r.int("E"), r.int("CO")], [13, 12, 12]);
    close(r.real("I"), 2.0, 1e-14);
    // From outside, the near side covers the far one.
    for point in ["3. 0.4", "-1. 3.", "3. 3."] {
        fails(&format!("{ring} S = COUT L ({point}) ;"), ErrorKind::Mesh);
    }
}

#[test]
fn flat_and_overlapping_fans_are_refused() {
    for (point, line) in [
        ("5. 0.", "DROI 3 A B"),
        ("1. 0.", "DROI 1 A B"),
        ("0.3 0.", "DROI 4 A B"),
        ("0. 0.", "DROI 4 A B"),
        ("1. 1.E-14", "DROI 1 A B"),
        // One segment in line with the point is enough, then a fold over the line.
        ("4. 0.", "(DROI 2 A B) ET (DROI 1 B C)"),
        ("3. 0.2", "(DROI 2 A B) ET (DROI 1 B C)"),
    ] {
        fails(
            &format!("OPTI DIME 2 ELEM TRI3 ; {SQUARE} P = {point} ; S = COUT ({line}) P ;"),
            ErrorKind::Mesh,
        );
    }
    // Two lines apart, one behind the other.
    let two = format!("OPTI DIME 2 ELEM TRI3 ; {SQUARE} L = (DROI 2 A B) ET (DROI 3 D C) ;");
    fails(&format!("{two} S = COUT L (1. 3.) ;"), ErrorKind::Mesh);
    let r = ok(&format!("{two} S = COUT L (1. 0.4) ; {AREA}"));
    close(r.real("I"), 0.4 + 0.6, 1e-14);
    // Slightly off the line of the segments, and at any scale.
    for k in ["1.E-9", "1.", "1.E9"] {
        ok(&format!("OPTI DIME 2 ELEM TRI3 ; S = COUT (DROI 3 (0. 0.) ({k} 0.)) ({k} ({k} * 1.E-6)) ;"));
    }
}

#[test]
fn elements_that_hold_the_point_are_left_out() {
    let r = ok(&format!(
        "OPTI DIME 2 ELEM TRI3 ; {SQUARE} L = (DROI 1 A B) ET (DROI 2 B C) ; S = COUT L A ; E = NBEL S ; {AREA}"
    ));
    assert_eq!(r.int("E"), 2);
    close(r.real("I"), 1.0, 1e-14);
    fails(&format!("OPTI DIME 2 ELEM TRI3 ; {SQUARE} S = COUT (DROI 1 A B) A ;"), ErrorKind::Mesh);
}

#[test]
fn points_and_surfaces_are_joined_to_a_point() {
    let r = ok(&format!(
        "OPTI DIME 2 ELEM SEG2 ; {SQUARE} P = A ET B ET C ; S = COUT P D ; E = NBEL (S ELEM 'SEG2') ; N = NBNO S ;"
    ));
    assert_eq!([r.int("E"), r.int("N")], [3, 4]);
    for (elem, solid, count) in [("TRI3", "TET4", 12), ("QUA4", "PYR5", 6)] {
        for (apex, sound) in
            [("0. 0. 3.", true), ("5. 5. -3.", true), ("9. 9. 0.", false), ("1. 1. 0.", false)]
        {
            let source = format!(
                "OPTI DIME 3 ELEM {elem} ; S0 = (DROI 3 (0. 0. 0.) (1. 0. 0.)) TRAN 2 (0. 1. 0.) ;
                 S = COUT S0 ({apex}) ; E = NBEL (S ELEM '{solid}') ; {AREA}"
            );
            if sound {
                let r = ok(&source);
                assert_eq!(r.int("E"), count);
                close(r.real("I"), 1.0, 1e-13);
            } else {
                fails(&source, ErrorKind::Mesh);
            }
        }
        // The faces of a cube, triangles among them, from inside, then from outside.
        let cube = format!(
            "OPTI DIME 3 ELEM {elem} ; V = ((DROI 2 (0. 0. 0.) (1. 0. 0.)) TRAN 2 (0. 1. 0.)) VOLU 2 TRAN (0. 0. 1.) ;
             F = ENVE V ;"
        );
        close(ok(&format!("{cube} S = COUT F (0.5 0.4 0.6) ; {AREA}")).real("I"), 1.0, 1e-13);
        fails(&format!("{cube} S = COUT F (0.5 0.4 1.6) ;"), ErrorKind::Mesh);
    }
}

/// Three faces around one edge: two of the tetrahedra lie one inside the other.
#[test]
fn branching_surfaces_are_refused() {
    let base = "OPTI DIME 3 ; A = 0. 0. 0. ; B = 1. 0. 0. ; P = 0. 0. 1. ; F1 = MANU TRI3 A B (0. 1. 0.) ;
         F2 = MANU TRI3 A B (0. -1. 0.) ; F3 = MANU TRI3 A B (0. 0.25 0.25) ;
         Q3 = MANU QUA4 A B (1. 0.25 0.25) (0. 0.25 0.25) ;";
    for faces in ["F1 ET F2 ET F3", "F3 ET F1 ET F2", "F1 ET F2 ET Q3"] {
        let e = fails(&format!("{base} S = COUT ({faces}) P ;"), ErrorKind::Mesh);
        assert!(e.message.contains("non manifold"), "{faces}: {}", e.message);
    }
    // Two by two: on both sides of the edge, then one over the other.
    let r = ok(&format!("{base} S = COUT (F1 ET F2) P ; {AREA}"));
    close(r.real("I"), 1.0 / 3.0, 1e-14);
    fails(&format!("{base} S = COUT (F1 ET F3) P ;"), ErrorKind::Mesh);
    // A third face that holds the point makes no solid.
    let r = ok(&format!("{base} S = COUT (F1 ET F2 ET (MANU TRI3 A B P)) P ; {AREA}"));
    close(r.real("I"), 1.0 / 3.0, 1e-14);
}

/// Surfaces that share no edge: one behind the other, then side by side.
#[test]
fn surfaces_apart_are_compared() {
    for elem in ["TRI3", "QUA4"] {
        let two = |x: &str, z: &str| {
            format!(
                "OPTI DIME 3 ELEM {elem} ; S1 = (DROI 3 (0. 0. 0.) (1. 0. 0.)) TRAN 3 (0. 1. 0.) ;
                 S2 = (DROI 2 ({x} 0. {z}) (({x} + 1.) 0. {z})) TRAN 2 (0. 1. 0.) ; S = COUT (S1 ET S2) (0.5 0.4 3.) ; {AREA}"
            )
        };
        // Behind, wholly or in part, and at the same height with other nodes.
        for (x, z) in [("0.", "-1."), ("0.9", "-1."), ("0.", "1."), ("0.9", "0.")] {
            fails(&two(x, z), ErrorKind::Mesh);
        }
        // Beside, apart or touching along a side cut differently, and behind the point.
        for (x, z, height) in [("2.", "0.", 3.0), ("1.", "0.", 3.0), ("0.", "5.", 2.0)] {
            close(ok(&two(x, z)).real("I"), 1.0 + height / 3.0, 1e-13);
        }
    }
    // Two small faces far within a large one, which share no direction of a corner.
    fails(
        "OPTI DIME 3 ; F = MANU TRI3 (-9. -9. -1.) (9. -9. -1.) (0. 9. -1.) ;
         G = MANU TRI3 (0. 0. -0.5) (0.01 0. -0.5) (0. 0.01 -0.5) ; S = COUT (F ET G) (0. 0. 0.) ;",
        ErrorKind::Mesh,
    );
}

#[test]
fn branching_lines_are_refused_in_a_plane() {
    let base = "OPTI DIME 2 ELEM SEG2 ; O = 0. 0. ; L1 = DROI 1 O (1. 0.) ; L2 = DROI 1 O (-1. 0.) ;
         L3 = DROI 1 O (0.5 0.5) ;";
    let e = fails(&format!("{base} S = COUT (L1 ET L2 ET L3) (0. 2.) ;"), ErrorKind::Mesh);
    assert!(e.message.contains("non manifold"), "{}", e.message);
    close(ok(&format!("{base} S = COUT (L1 ET L2) (0. 2.) ; {AREA}")).real("I"), 2.0, 1e-14);
    // The same plane fan in space is refused; three triangles like the pages of a book are not.
    let space = |c: &str| {
        format!(
            "OPTI DIME 3 ELEM SEG2 ; O = 0. 0. 0. ; L = (DROI 1 O (1. 0. 0.)) ET (DROI 1 O (-1. 0. 0.)) ET (DROI 1 O ({c})) ;
             S = COUT L (0. 0. 2.) ; E = NBEL S ;"
        )
    };
    let e = fails(&space("0.5 0. 0.5"), ErrorKind::Mesh);
    assert!(e.message.contains("non manifold"), "{}", e.message);
    assert_eq!(ok(&space("0. 1. 0.")).int("E"), 3);
}

/// Two triangles of one plane that share no node, beside a third one out of it.
#[test]
fn triangles_apart_in_space_are_compared() {
    let source = |x: &str| {
        format!(
            "OPTI DIME 3 ELEM SEG2 ; L = (DROI 2 (0. 0. 0.) (1. 0. 0.)) ET (DROI 3 ({x} 0. -1.) (({x} + 1.) 0. -1.))
                 ET (DROI 1 (0. 3. 0.) (1. 3. 0.)) ; S = COUT L (0.5 0. 2.) ; E = NBEL S ;"
        )
    };
    fails(&source("0.2"), ErrorKind::Mesh);
    fails(&source("1.2"), ErrorKind::Mesh);
    assert_eq!(ok(&source("1.3")).int("E"), 6);
}

#[test]
fn a_line_in_space_gives_a_cone() {
    // A closed ring seen from above: each triangle has the same area.
    let r = ok(&format!(
        "OPTI DIME 3 ELEM TRI3 ; O = 0. 0. 0. ; A = 1. 0. 0. ; B = -0.5 (3. ** 0.5 / 2.) 0. ; C = -0.5 (3. ** 0.5 / -2.) 0. ;
         L = (CERC 6 A O B) ET (CERC 6 B O C) ET (CERC 6 C O A) ; S = COUT L (0. 0. 2.) ; E = NBEL S ; {AREA_3D}"
    ));
    assert_eq!(r.int("E"), 18);
    let chord = (PI / 18.0).sin();
    close(r.real("I"), 18.0 * chord * (4.0 + (PI / 18.0).cos().powi(2)).sqrt(), 1e-12);
    // Two segments of one plane folded onto each other, beside a third one out of it.
    fails(
        "OPTI DIME 3 ELEM TRI3 ; A = 0. 0. 0. ; B = 1. 0. 0. ; C = 0.5 0.2 0. ; D = 0. 0. 1. ;
         S = COUT ((DROI 1 A B) ET (DROI 1 B C) ET (DROI 1 C D)) (0. 1. 0.) ;",
        ErrorKind::Mesh,
    );
}

#[test]
fn cout_refuses_other_operands() {
    let base = format!("OPTI DIME 2 ELEM TRI3 ; {SQUARE} L = DROI 3 A B ;");
    for call in ["COUT L", "COUT 2 L D", "COUT L 2. D", "COUT A B", "COUT L D C"] {
        fails(&format!("{base} S = {call} ;"), ErrorKind::Operand);
    }
    fails(
        "OPTI DIME 2 ELEM QUA8 ; S0 = (DROI 1 (0. 0.) (1. 0.)) TRAN 1 (0. 1.) ; S = COUT S0 (3. 3.) ;",
        ErrorKind::Operand,
    );
}

/// Regular polygons of `n` sides; `start` turns the first node of the ring.
fn ring(name: &str, n: usize, radius: f64, start: usize, z: Option<f64>) -> String {
    let corner = |i: usize| {
        let t = 2.0 * PI * ((i + start) % n) as f64 / n as f64;
        format!(
            "({:.17} {:.17}{})",
            radius * t.cos(),
            radius * t.sin(),
            z.map_or(String::new(), |z| format!(" {z:.3}"))
        )
    };
    let points: String =
        (0..n).map(|i| format!("{name}{i} = {} ;\n", &corner(i)[1..corner(i).len() - 1])).collect();
    let sides: Vec<String> = (0..n).map(|i| format!("(DROI 1 {name}{i} {name}{})", (i + 1) % n)).collect();
    format!("{points} {name} = {} ;\n", sides.join(" ET "))
}

#[test]
fn closed_lines_are_sewn_without_a_seam() {
    let polygon = |n: f64, r: f64| 0.5 * n * r * r * (2.0 * PI / n).sin();
    for start in [0, 3] {
        for layers in ["", "1", "4"] {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM TRI3 DENS 100. ; {} {} S = COUT {layers} X Y ; {AREA} CO = NBEL (CONT S) ;
                 N = NBNO S ; E = NBEL S ; A = NBEL (CHAN S 'LIGNE') ;",
                ring("X", 12, 1.0, 0, None),
                ring("Y", 12, 2.0, start, None)
            ));
            close(r.real("I"), polygon(12.0, 2.0) - polygon(12.0, 1.0), 1e-12);
            assert_eq!(r.int("CO"), 24, "seam in {layers} layers from {start}");
            // Euler: a ring has none.
            assert_eq!(r.int("N") - r.int("A") + r.int("E"), 0);
        }
    }
    // Different counts, then a tube.
    let r = ok(&format!(
        "OPTI DIME 2 ELEM TRI3 ; {} {} S = COUT 3 X Y ; {AREA} CO = NBEL (CONT S) ;",
        ring("X", 8, 1.0, 0, None),
        ring("Y", 16, 3.0, 5, None)
    ));
    close(r.real("I"), polygon(16.0, 3.0) - polygon(8.0, 1.0), 1e-12);
    assert_eq!(r.int("CO"), 24);
    let r = ok(&format!(
        "OPTI DIME 3 ELEM TRI3 ; {} {} S = COUT 2 X Y ; {AREA_3D} CO = NBEL (CONT S) ;",
        ring("X", 12, 1.0, 0, Some(0.0)),
        ring("Y", 12, 1.0, 7, Some(2.0))
    ));
    close(r.real("I"), 24.0 * (PI / 12.0).sin() * 2.0, 1e-12);
    assert_eq!(r.int("CO"), 24);
    for dim in [None, Some(0.0)] {
        fails(
            &format!(
                "OPTI DIME {} ELEM TRI3 ; {} {} S = COUT 2 X (INVE Y) ;",
                if dim.is_some() { 3 } else { 2 },
                ring("X", 12, 1.0, 0, dim),
                ring("Y", 12, 2.0, 0, dim.map(|z| z + 1.0))
            ),
            ErrorKind::Mesh,
        );
    }
}

// --- ARET ------------------------------------------------------------------

#[test]
fn edges_of_a_cube() {
    for elem in ["CUB8", "CU20"] {
        let cube = format!(
            "OPTI DIME 3 ELEM {elem} ; V = ((DROI 2 (0. 0. 0.) (1. 0. 0.)) TRAN 2 (0. 1. 0.)) VOLU 2 TRAN (0. 0. 1.) ;"
        );
        let per_edge = if elem == "CU20" { 4 } else { 2 };
        for call in ["ARET V", "ARETE V 20.", "ARET V 45", "ARET V 89.99", "ARET (ENVE V)", "V ARET 30."] {
            let r = ok(&format!("{cube} R = {call} ; N = NBEL R ; K = NBEL (R ELEM 'SEG2') ; Q = NBNO R ;"));
            assert_eq!([r.int("N"), r.int("K")], [12 * per_edge; 2], "{elem} {call}");
            // Eight corners, and what lies inside each edge.
            assert_eq!(r.int("Q"), 8 + 12 * (per_edge - 1));
        }
        // A right angle is not above 90 degrees.
        assert_eq!(ok(&format!("{cube} R = ARET V 90. ; N = NBEL R ;")).int("N"), 0);
    }
}

#[test]
fn edges_of_a_cylinder_and_of_a_tetrahedron() {
    // Facets 30 degrees apart, then 10.
    for (n, angle, expected) in [(12, "", 36), (12, "31.", 24), (36, "", 72), (36, "9.9", 108), (18, "", 36)]
    {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM TRI3 ; {} S = COUT X (0. 0. 0.) ; V = S VOLU 1 TRAN (0. 0. 2.) ;
             R = ARET V {angle} ; N = NBEL R ;",
            ring("X", n, 1.0, 0, Some(0.0))
        ));
        assert_eq!(r.int("N"), expected, "{n} facets, angle {angle}");
    }
    let tetra = "OPTI DIME 3 ; V = MANU TET4 (0. 0. 0.) (1. 0. 0.) (0. 1. 0.) (0. 0. 1.) ;";
    let count = |angle: &str| ok(&format!("{tetra} R = ARET V {angle} ; N = NBEL R ;")).int("N");
    // Normals 90 degrees apart at three edges, 180 - 54.74 at the others.
    assert_eq!([count(""), count("100."), count("126.")], [6, 3, 0]);
}

#[test]
fn edges_of_an_open_surface() {
    let fold = "OPTI DIME 3 ELEM QUA4 ; A = 0. 0. 0. ; B = 1. 0. 0. ; L = DROI 3 A B ;
        S1 = L TRAN 2 (0. 1. 0.) ; S2 = L TRAN 2 (0. 0. 1.) ; S3 = L TRAN 2 (0. -1. 0.) ;";
    // Only the fold: the notice wants two facets around an edge, so not the rim. The way
    // each half turns does not count.
    for s in ["S1 ET S2", "S1 ET (INVE S2)", "(INVE S1) ET S2", "S1 ET S3 ET S2"] {
        assert_eq!(ok(&format!("{fold} R = ARET ({s}) ; N = NBEL R ;")).int("N"), 3, "{s}");
    }
    for s in ["S1", "S1 ET S3", "S1 ET (INVE S3)"] {
        assert_eq!(ok(&format!("{fold} R = ARET ({s}) ; N = NBEL R ;")).int("N"), 0, "{s}");
    }
    let r = ok(&format!(
        "{fold} R = ARET (S1 ET S2) ; N = NBEL R ; K = NBEL (R ELEM 'SEG2') ;
         I = MAXI (COOR 1 R) ; J = MAXI 'ABS' (COOR 2 R) ;"
    ));
    assert_eq!([r.int("N"), r.int("K")], [3, 3]);
    assert_eq!([r.real("I"), r.real("J")], [1.0, 0.0]);
}

#[test]
fn edges_refuse_wrong_operands() {
    let base = "OPTI DIME 3 ELEM CUB8 ; A = 0. 0. 0. ; L = DROI 2 A (1. 0. 0.) ; S = L TRAN 2 (0. 1. 0.) ;
        V = S VOLU 2 TRAN (0. 0. 1.) ;";
    for angle in ["0.", "180.", "(-5.)", "1.E30", "0"] {
        fails(&format!("{base} R = ARET V {angle} ;"), ErrorKind::Value);
    }
    fails(&format!("{base} R = ARET L ;"), ErrorKind::Mesh);
    fails(&format!("{base} R = ARET (V ET S) ;"), ErrorKind::Mesh);
    for call in ["ARET", "ARET A", "ARET V 'X'", "ARET V 20. 30."] {
        fails(&format!("{base} R = {call} ;"), ErrorKind::Operand);
    }
    fails(
        "OPTI DIME 2 ELEM QUA4 ; S = (DROI 1 (0. 0.) (1. 0.)) TRAN 1 (0. 1.) ; R = ARET S ;",
        ErrorKind::Operand,
    );
    fails("OPTI DIME 3 ; S = MANU TRI3 (0. 0. 0.) (1. 0. 0.) (2. 0. 0.) ; R = ARET S ;", ErrorKind::Mesh);
}

// --- PRES ------------------------------------------------------------------

/// `[0, 2] x [0, 1]`, its upper side `L3`.
const SHEET: &str = "A = 0. 0. ; B = 2. 0. ; L = DROI 4 A B ; S = L TRAN 2 (0. 1.) ; L3 = COTE 3 S ;
    MO = MODE S MECANIQUE ELASTIQUE ; X = COOR 1 S ;";

/// A pressure `3 x + 1`, given in the solid or on its side, equals the same CHPOINT.
#[test]
fn element_pressures_load_solids() {
    for elem in ["TRI3", "QUA4", "QUA8"] {
        let base =
            format!("OPTI DIME 2 ELEM {elem} MODE PLAN DEFO ; {SHEET} P = NOMC 'SCAL' ((3. * X) + 1.) ;");
        for field in ["CHAN 'CHAM' P MO 'NOEUD'", "CHAN 'CHAM' P MO 'STRESSES'"] {
            // The one integration point of a TRI3 does not hold a slope.
            if elem == "TRI3" && field.contains("STRESSES") {
                continue;
            }
            let r = ok(&format!(
                "{base} F = PRES 'MASS' MO ({field}) L3 ; Y = MINI (EXCO FY (RESU F)) ; Z = MAXI 'ABS' (EXCO FX (RESU F)) ;
                 G = PRES 'MASS' MO P L3 ; E = MAXI 'ABS' (EXCO FY (F - G)) ;"
            ));
            close(r.real("Y"), -(3.0 * 2.0 + 2.0), 1e-12);
            assert!(r.real("Z") < 1e-12 && r.real("E") < 1e-12, "{elem} {field}");
        }
        // Known on the elements of the side themselves, whatever the name.
        let r = ok(&format!(
            "{base} Q = MANU 'CHML' L3 'PIMP' 5. ; F = PRES MASS MO Q L3 ; Y = MINI (EXCO FY (RESU F)) ;
             G = PRES MASS MO Q ; E = MAXI 'ABS' (EXCO FY (F - G)) ;"
        ));
        close(r.real("Y"), -10.0, 1e-12);
        assert!(r.real("E") < 1e-12);
    }
}

/// A uniform pressure all around: `SMXX = SMYY = -p` and no resultant.
#[test]
fn a_solid_under_an_element_pressure_is_in_equilibrium() {
    for (elem, base) in [
        ("QUA8", format!("OPTI DIME 2 ELEM QUA8 MODE PLAN CONT ; {SHEET} CL = (BLOQ UX A) ET (BLOQ UY A) ET (BLOQ UY B) ;")),
        (
            "CUB8",
            "OPTI DIME 3 ELEM CUB8 ; A = 0. 0. 0. ; B = 2. 0. 0. ; L = DROI 2 A B ; S0 = L TRAN 2 (0. 1. 0.) ;
             S = S0 VOLU 2 TRAN (0. 0. 1.) ; MO = MODE S MECANIQUE ELASTIQUE ; D = POIN S PROC (0. 1. 0.) ;
             CL = (BLOQ UX UY UZ A) ET (BLOQ UY UZ B) ET (BLOQ UZ D) ;"
                .to_owned(),
        ),
    ] {
        let r = ok(&format!(
            "{base} MA = MATE MO YOUN 2.E5 NU 0.3 ; F = PRES 'MASS' MO (MANU CHML MO 'P' 7.) ;
             R1 = MAXI 'ABS' (RESU F) ; U = RESO ((RIGI MO MA) ET CL) F ; SG = SIGM MO MA U ;
             X1 = MAXI (EXCO SMXX SG) ; X2 = MINI (EXCO SMXX SG) ; Y1 = MAXI (EXCO SMYY SG) ; Y2 = MINI (EXCO SMYY SG) ;"
        ));
        assert!(r.real("R1") < 1e-12, "{elem}");
        for name in ["X1", "X2", "Y1", "Y2"] {
            close(r.real(name), -7.0, 1e-9);
        }
    }
}

/// Without a mesh a CHPOINT loads the contour it touches; beside a node under pressure,
/// the other end counts for zero.
#[test]
fn nodal_pressures_need_no_mesh() {
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 ; {SHEET} F = PRES 'MASS' MO (MANU CHPO L3 1 'SCAL' 3.) ; R = RESU F ;
         Y = MINI (EXCO FY R) ; X1 = MAXI 'ABS' (EXCO FX R) ; C = EXTR F 'FX' (POIN L3 PROC (0. 1.)) ;"
    ));
    close(r.real("Y"), -6.0, 1e-13);
    // Each upright side: a ramp from 3 to 0 over the element of height 0.5.
    assert!(r.real("X1") < 1e-13);
    close(r.real("C"), 3.0 * 0.5 / 3.0, 1e-13);
}

/// The support of the CHPOINT tells what is loaded: a zero there is a pressure.
#[test]
fn a_null_nodal_pressure_loads_the_contour_it_touches() {
    let solid = "OPTI DIME 3 ELEM CUB8 ; S0 = (DROI 2 (0. 0. 0.) (2. 0. 0.)) TRAN 2 (0. 1. 0.) ;
         S = S0 VOLU 2 TRAN (0. 0. 1.) ; MO = MODE S MECANIQUE ELASTIQUE ; L3 = FACE 2 S ;";
    for base in [format!("OPTI DIME 2 ELEM QUA4 ; {SHEET}"), solid.to_owned()] {
        let r = ok(&format!(
            "{base} Z = MANU CHPO L3 1 'P' 0. ; F = PRES MASS MO Z ; G = PRES MASS MO Z L3 ;
             R1 = MAXI 'ABS' (RESU F) ; R2 = MAXI 'ABS' (RESU G) ; M = MAXI 'ABS' F ; D = MAXI 'ABS' (F - G) ;"
        ));
        for name in ["R1", "R2", "M", "D"] {
            assert_eq!(r.real(name), 0.0, "{name} in {base}");
        }
    }
    // Zero at one end only: the ramp from 0 to 6 of the side, as with the mesh.
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 ; {SHEET} P = NOMC 'P' (3. * (COOR 1 L3)) ; Y = MINI (EXCO FY (RESU (PRES MASS MO P))) ;
         Y2 = MINI (EXCO FY (RESU (PRES MASS MO P L3))) ;"
    ));
    close(r.real("Y"), -6.0, 1e-13);
    close(r.real("Y2"), -6.0, 1e-13);
    // Off the contour, zero or not, nothing is loaded.
    for value in ["0.", "3."] {
        for support in ["(POIN S PROC (1. 0.5))", "((DROI 1 (5. 5.) (6. 5.)))"] {
            fails(
                &format!(
                    "OPTI DIME 2 ELEM QUA4 ; {SHEET} F = PRES MASS MO (MANU CHPO {support} 1 'P' {value}) ;"
                ),
                ErrorKind::Operand,
            );
        }
    }
}

#[test]
fn pres_refuses_wrong_pressures() {
    let base = format!(
        "OPTI DIME 2 ELEM QUA4 ; {SHEET} Q = MANU CHML MO 'P' 7. ; T = (DROI 1 (5. 5.) (6. 5.)) TRAN 1 (0. 1.) ;
         MT = MODE T MECANIQUE ELASTIQUE ; EP = MATE MO DIM3 0.5 ; N = MANU CHPO L3 1 'P' 3. ;"
    );
    for (call, kind) in [
        ("PRES MASS MO 3.", ErrorKind::Operand),
        ("PRES MASS MO L3", ErrorKind::Operand),
        ("PRES MASS MO EP L3", ErrorKind::Operand),
        ("PRES MASS MO Q N L3", ErrorKind::Operand),
        ("PRES MASS MO Q 3. L3", ErrorKind::Operand),
        ("PRES MASS MO Q (MANU CHML MO 'R' 1.) L3", ErrorKind::Operand),
        ("PRES MASS MO (MANU CHML MO 'P' 7. 'R' 1.) L3", ErrorKind::Operand),
        // Pressures of another support.
        ("PRES MASS MO (MANU CHML MT 'P' 7.) L3", ErrorKind::Operand),
        ("PRES MASS MO (MANU CHML MT 'P' 7.)", ErrorKind::Operand),
        ("PRES MASS MO (MANU CHPO T 1 'P' 7.)", ErrorKind::Operand),
        ("PRES MASS MO Q L3 'NORM'", ErrorKind::Operand),
        ("PRES COQU MO Q", ErrorKind::Model),
        ("PRES FISS MO 3. A B", ErrorKind::Unsupported),
        ("PRES TUYA MO EP", ErrorKind::Unsupported),
        ("PRES SHB8 MO 3. 'INTERNE'", ErrorKind::Unsupported),
        ("PRES MO 3.", ErrorKind::Operand),
    ] {
        fails(&format!("{base} F = {call} ;"), kind);
    }
}

/// A roof of two slopes: `NORM` follows the numbering, a vector or a point does not.
#[test]
fn shell_pressures_follow_the_direction() {
    for (elem, shell) in [("TRI3", "DKT"), ("QUA4", "COQ4")] {
        let base = format!(
            "OPTI DIME 3 ELEM {elem} ; A = 0. 0. 0. ; B = 2. 0. 0. ; S = (DROI 4 A B) TRAN 3 (0. 1.5 0.) ;
             MO = MODE S MECANIQUE ELASTIQUE {shell} ; MI = MODE (INVE S) MECANIQUE ELASTIQUE {shell} ;
             CA = CARA MO EPAI 0.1 ; HA = 0.3 0.2 5. ; BA = 0.3 0.2 -5. ; Q = MANU CHML MO 'P' 4. ;"
        );
        for (call, expected) in [
            ("PRES 'COQU' MO 4. 'NORM'", 12.0),
            ("PRES 'COQU' MO 4.", 12.0),
            ("PRES 'COQU' MI 4. 'NORM'", -12.0),
            ("PRES 'COQU' MO Q 'NORM' CA", 12.0),
            ("PRES 'COQU' MO (MANU CHPO S 1 'P' 4.) 'NORM'", 12.0),
            ("PRES 'COQU' MO 4. (0. 3. 1.)", 12.0),
            ("PRES 'COQU' MO 4. (0. 3. -1.)", -12.0),
            ("PRES 'COQU' MI 4. (0. 0. 2.)", 12.0),
            ("PRES 'COQU' MO Q (0. 0. -1.)", -12.0),
            ("PRES 'COQU' MO 4. 'POIN' HA", 12.0),
            ("PRES 'COQU' MI 4. 'POIN' HA", 12.0),
            ("PRES 'COQU' MO Q 'POIN' BA CA", -12.0),
            ("PRES 'COQU' MO (-4.) 'POIN' BA", 12.0),
        ] {
            let r =
                ok(&format!("{base} F = {call} ; R = EXCO FZ (RESU F) ; Z = 0.5 * ((MAXI R) + (MINI R)) ;"));
            close(r.real("Z"), expected, 1e-12);
        }
        for (call, kind) in [
            ("PRES COQU MO 4. (0. 0. 0.)", ErrorKind::Value),
            // Along the plate, then under a degree from it.
            ("PRES COQU MO 4. (1. 0. 0.)", ErrorKind::Value),
            ("PRES COQU MO 4. (1. 0. 0.017)", ErrorKind::Value),
            ("PRES COQU MO 4. 'POIN' (9. 9. 0.)", ErrorKind::Value),
            ("PRES COQU MO 4. 'POIN'", ErrorKind::Operand),
            ("PRES COQU MO 4. 'POIN' 3.", ErrorKind::Operand),
            ("PRES COQU MO 4. 'NORM' HA", ErrorKind::Operand),
            ("PRES COQU MO 4. 'NORM' 'POIN' HA", ErrorKind::Operand),
            ("PRES COQU MO CA 'NORM'", ErrorKind::Operand),
            ("PRES COQU MO Q 4. 'NORM'", ErrorKind::Operand),
            ("PRES COQU MO (MANU CHML (S ELEM 1) 'P' 4.) 'NORM'", ErrorKind::Operand),
        ] {
            fails(&format!("{base} F = {call} ;"), kind);
        }
        ok(&format!("{base} F = PRES COQU MO 4. (1. 0. 0.018) ;"));
    }
}

/// A quarter of a tube pushed away from its axis or towards it: the resultant is `p r h`
/// along both axes of its section, by projection.
#[test]
fn a_target_point_turns_with_a_curved_shell() {
    for (elem, shell) in [("TRI3", "DKT"), ("QUA4", "COQ4")] {
        let base = format!(
            "OPTI DIME 3 ELEM {elem} ; O = 0. 0. 0. ; A = 1. 0. 0. ; B = 0. 1. 0. ; S = (CERC 10 A O B) TRAN 1 (0. 0. 0.2) ;
             MO = MODE S MECANIQUE ELASTIQUE {shell} ; C = 0. 0. 0.1 ; F = PRES 'COQU' MO 6. 'POIN' C ;
             R = RESU F ; X = MINI (EXCO FX R) ; Y = MINI (EXCO FY R) ;"
        );
        let r = ok(&base);
        close(r.real("X"), -6.0 * 0.2, 1e-12);
        close(r.real("Y"), -6.0 * 0.2, 1e-12);
    }
    // In the plane, a shell of revolution takes the same words.
    let r = ok("OPTI DIME 2 ELEM SEG2 MODE AXIS ; A = 1. 0. ; B = 1. 1. ; L = DROI 4 A B ;
        MO = MODE L MECANIQUE ELASTIQUE COQ2 ; P = MANU CHML MO 'P' 3. ;
        X = MAXI (EXCO FR (RESU (PRES COQU MO P (1. 0.)))) ; Y = MINI (EXCO FR (RESU (PRES COQU MO P 'NORM'))) ;
        Z = MAXI (EXCO FR (RESU (PRES COQU MO P 'POIN' (9. 0.5)))) ;");
    close(r.real("X"), 3.0 * 2.0 * PI, 1e-12);
    // The normal is 90 degrees from the segment, counterclockwise: towards the axis here.
    close(r.real("Y"), -3.0 * 2.0 * PI, 1e-12);
    close(r.real("Z"), 3.0 * 2.0 * PI, 1e-12);
}

// --- SUIT and POD ----------------------------------------------------------

/// Two orthogonal shapes with amplitudes `(3, 0, 3, 0)` and `(0, 2, 0, -2)`: eigenvalues
/// `18 * 5` and `8 * 5` for shapes of squared norm 5.
const SIGNAL: &str = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ;
    F1 = (MANU CHPO A 1 'UX' 1.) ET (MANU CHPO B 1 'UX' 2.) ; F2 = (MANU CHPO A 1 'UX' -2.) ET (MANU CHPO B 1 'UX' 1.) ;
    X = SUIT (3. * F1) (2. * F2) (3. * F1) (-2. * F2) ;";

#[test]
fn lists_of_fields() {
    let r = ok(&format!(
        "{SIGNAL} N = DIME X ; T = TYPE X ; V = EXTR (EXTR X 2) 'UX' A ; Y = SUIT F1 ; Y = Y ET X ; N2 = DIME Y ;
         E = ENLE X (LECT 1 1 4) ; N3 = DIME E ; W = EXTR (EXTR E 1) 'UX' B ; K = INSE E 3 F1 ; N4 = DIME K ;
         Z = EXTR (EXTR K 3) 'UX' B ; N5 = DIME (SUIT) ; N6 = DIME (EXTR X (LECT 2 3)) ;"
    ));
    assert_eq!(
        [r.int("N"), r.int("N2"), r.int("N3"), r.int("N4"), r.int("N5"), r.int("N6")],
        [4, 5, 2, 3, 0, 2]
    );
    assert_eq!(r.word("T"), "LISTCHPO");
    assert_eq!([r.real("V"), r.real("W"), r.real("Z")], [-4.0, 2.0, 2.0]);
    let (_, lines) = listing(&format!("{SIGNAL} LIST X ;"));
    assert!(lines.iter().any(|l| l.contains("LISTCHPO") && l.contains('4')), "{lines:?}");
    for (call, kind) in [
        ("EXTR X 5", ErrorKind::Value),
        ("ENLE X 0", ErrorKind::Value),
        ("INSE X 6 F1", ErrorKind::Value),
        ("INSE X 1 2.", ErrorKind::Operand),
        ("SUIT F1 3.", ErrorKind::Operand),
    ] {
        fails(&format!("{SIGNAL} R = {call} ;"), kind);
    }
}

#[test]
fn a_list_of_fields_is_saved_and_restored() {
    let file = std::env::temp_dir().join(format!("gibiane-listchpo-{}.sauv", std::process::id()));
    let path = file.display();
    let r = ok(&format!(
        "{SIGNAL} OPTI SAUV '{path}' ; SAUV X ; OUBL X ; OPTI REST '{path}' ; REST ; N = DIME X ;
         F = EXTR X 4 ; V = MAXI (EXCO F 'UX') ;"
    ));
    std::fs::remove_file(&file).unwrap();
    assert_eq!((r.int("N"), r.real("V")), (4, 4.0));
}

#[test]
fn official_pod_gives_modes_and_eigenvalues() {
    for method in ["SNAPSHOTS", "CLASSIQUE"] {
        for signal in ["X", "T", "P 'DEPLACEMENTS'", "P", "Q"] {
            let r = ok(&format!(
                "{SIGNAL} T = TABL ; REPE BI 4 ; T . (&BI - 1) = EXTR X &BI ; FIN BI ;
                 P = TABL 'PASAPAS' ; P . 'DEPLACEMENTS' = T ; Q = TABL 'EXEC' ; Q . 'UN' = T ;
                 M V = POD {signal} '{method}' 2 ; N = DIME M ; TM = TYPE M ; V1 = EXTR V 1 ; V2 = EXTR V 2 ;
                 M1 = EXTR M 1 ; M2 = EXTR M 2 ; A1 = EXTR M1 'UX' A ; B1 = EXTR M1 'UX' B ;
                 A2 = EXTR M2 'UX' A ; B2 = EXTR M2 'UX' B ;"
            ));
            assert_eq!((r.int("N"), r.word("TM")), (2, "LISTCHPO"), "{method} {signal}");
            close(r.real("V1"), 90.0, 1e-13);
            close(r.real("V2"), 40.0, 1e-13);
            // The largest component is 1.
            for (name, value) in [("A1", 0.5), ("B1", 1.0), ("A2", 1.0), ("B2", -0.5)] {
                close(r.real(name), value, 1e-13);
            }
        }
    }
}

/// Fields under integers are the signal, whatever the subtype of their table.
#[test]
fn a_table_of_fields_needs_no_name() {
    for subtype in ["DYNAMIC", "PASAPAS", "RESULTAT_DYNE", "EXEC", "AUTRE"] {
        let r = ok(&format!(
            "{SIGNAL} T = TABL '{subtype}' ; T . 1 = 3. * F1 ; R = POD T ; N = R . RANG ; W = POD T 'NBMO' 1 ;
             T . 2 = 2. * F2 ; M V = POD T 'SNAPSHOTS' 2 ; N2 = DIME M ; V1 = EXTR V 1 ;
             U = TABL '{subtype}' ; U . 1 = PROG 3. 4. ; Q = POD U ; N3 = Q . RANG ;"
        ));
        assert_eq!([r.int("N"), r.int("N2"), r.int("N3")], [1, 2, 1], "{subtype}");
        close(r.real("V1"), 45.0, 1e-13);
    }
    // Results under a name: the default one of the subtype, or the one asked for, even
    // beside fields under integers.
    let r = ok(&format!(
        "{SIGNAL} T = TABL ; T . 1 = 3. * F1 ; T . 2 = 2. * F2 ; D = TABL 'DYNAMIC' ; D . 'DEPL' = T ; D . 'VITE' = T ;
         R = POD D ; N = R . RANG ; R = POD D 'VITE' ; N2 = R . RANG ; D . 1 = F1 ; R = POD D 'DEPL' ; N3 = R . RANG ;"
    ));
    assert_eq!([r.int("N"), r.int("N2"), r.int("N3")], [2, 2, 2]);
    fails(&format!("{SIGNAL} T = TABL 'DYNAMIC' ; T . 1 = F1 ; R = POD T 'DEPL' ;"), ErrorKind::Value);
    fails(&format!("{SIGNAL} T = TABL 'DYNAMIC' ; T . 'VITE' = TABL ; R = POD T ;"), ErrorKind::Value);
}

#[test]
fn official_pod_selects_steps_and_components() {
    let fields = format!(
        "{SIGNAL} G = MANU CHPO (A ET B) 1 'UY' 7. ; L = MANU CHPO A 1 'LX' 1.E6 ;
         Y = SUIT ((3. * F1) ET G) ((2. * F2) ET G) ((3. * F1) ET G ET L) ;"
    );
    // Steps 1 and 3 hold one shape, `LX` never counts.
    let r = ok(&format!(
        "{fields} M V = POD Y (LECT 1 3) (MOTS 'UX') 'SNAPSHOTS' 2 ; N = DIME M ; V1 = EXTR V 1 ;
         NC = DIME (EXTR (EXTR M 1) 'COMP') ;"
    ));
    assert_eq!([r.int("N"), r.int("NC")], [1, 1]);
    close(r.real("V1"), 90.0, 1e-13);
    let r = ok(&format!(
        "{fields} M V = POD Y (LECT 1 3) 'CLASSIQUE' 1 ; V1 = EXTR V 1 ; NC = DIME (EXTR (EXTR M 1) 'COMP') ;"
    ));
    close(r.real("V1"), 90.0 + 4.0 * 49.0, 1e-13);
    assert_eq!(r.int("NC"), 2);
}

#[test]
fn official_pod_gives_a_modal_table() {
    // The metric doubles the weight of `B`: one snapshot of value `(1, 2)` times 3.
    for method in ["'SNAPSHOTS'", "'CLASSIQUE'"] {
        let r = ok(&format!(
            "{SIGNAL} K = (RIGI 'UX' 1. A) ET (RIGI 'UX' 2. B) ; L = DROI 1 A B ;
             T = POD (SUIT (3. * F1)) {method} K 1 'TBAS' L ; S = T . SOUSTYPE ; NE = NBEL (T . MAILLAGE) ;
             NM = NBEL (T . MODES . MAILLAGE) ; M = T . MODES . 1 ; V = M . VALEUR_PROPRE ; G = M . MASSE_GENERALISEE ;
             I = M . NUMERO_MODE ; A1 = EXTR (M . DEFORMEE_MODALE) 'UX' A ; B1 = EXTR (M . DEFORMEE_MODALE) 'UX' B ;"
        ));
        assert_eq!((r.word("S"), r.int("NE"), r.int("NM"), r.int("I")), ("BASE_MODALE", 1, 1, 1));
        close(r.real("V"), 9.0 * (1.0 + 2.0 * 4.0), 1e-13);
        close(r.real("A1"), 0.5, 1e-13);
        close(r.real("B1"), 1.0, 1e-13);
        close(r.real("G"), 0.25 + 2.0, 1e-13);
    }
    // Without a mesh there is no such index, and the method may be left out.
    let r = ok(&format!(
        "{SIGNAL} T = POD X 2 'TBAS' ; E = EXIS T 'MAILLAGE' ; V = T . MODES . 2 . VALEUR_PROPRE ;"
    ));
    assert!(!r.logical("E"));
    close(r.real("V"), 40.0, 1e-13);
}

/// More steps than the snapshots method takes.
#[test]
fn the_classical_method_takes_many_steps() {
    let source = |method: &str| {
        format!(
            "{SIGNAL} T = TABL ; REPE BI 1200 ; T . &BI = (FLOT &BI) * F1 ; FIN BI ; M V = POD T '{method}' 1 ; V1 = EXTR V 1 ;"
        )
    };
    let n = 1200.0;
    close(ok(&source("CLASSIQUE")).real("V1"), 5.0 * n * (n + 1.0) * (2.0 * n + 1.0) / 6.0, 1e-12);
    fails(&source("SNAPSHOTS"), ErrorKind::Unsupported);
}

#[test]
fn a_number_of_modes_alone_keeps_our_table() {
    let r = ok(&format!(
        "{SIGNAL} P = POD X 1 ; S = P . SOUSTYPE ; N = P . NOMBRE_MODES ; Q = POD X 'NBMO' 1 ; NQ = Q . NOMBRE_MODES ;
         T = TABL ; T . 1 = PROG 3. 4. ; R = POD T 1 ; NR = R . RANG ;"
    ));
    assert_eq!((r.word("S"), r.int("N"), r.int("NQ"), r.int("NR")), ("POD", 1, 1, 1));
}

#[test]
fn pod_refuses_wrong_requests() {
    for (call, kind) in [
        ("POD X 'SNAPSHOTS' 0", ErrorKind::Value),
        ("POD X 'SNAPSHOTS' -1", ErrorKind::Value),
        ("POD X 'SNAPSHOTS' 5", ErrorKind::Value),
        ("POD X 'CLASSIQUE' 3", ErrorKind::Value),
        ("POD X 'SNAPSHOTS'", ErrorKind::Operand),
        ("POD X 'TBAS'", ErrorKind::Operand),
        ("POD X 'SNAPSHOTS' 1.", ErrorKind::Operand),
        ("POD X 'SNAPSHOTS' 1 2", ErrorKind::Operand),
        ("POD X 'SNAPSHOTS' 'CLASSIQUE' 1", ErrorKind::Operand),
        ("POD X 'SNAPSHOTS' 1 'ENER' 0.5", ErrorKind::Operand),
        ("POD X 'DEPL' 'SNAPSHOTS' 1", ErrorKind::Operand),
        ("POD X (LECT 1 9) 'SNAPSHOTS' 1", ErrorKind::Value),
        ("POD X (MOTS 'UZ') 'SNAPSHOTS' 1", ErrorKind::Value),
        ("POD (SUIT) 'SNAPSHOTS' 1", ErrorKind::Value),
        ("POD (SUIT F1 (MANU CHPO A 1 'UX' 1.)) 'SNAPSHOTS' 1", ErrorKind::Value),
        ("POD (SUIT (0. * F1)) 'CLASSIQUE' 1", ErrorKind::Value),
        ("POD R 'SNAPSHOTS' 1", ErrorKind::Operand),
        ("POD P 'VITESSES' 'SNAPSHOTS' 1", ErrorKind::Value),
        ("POD P 'SNAPSHOTS' 1", ErrorKind::Value),
        ("POD X 'CLASSIQUE' (RIGI 'UX' -1. A) 1", ErrorKind::Value),
        ("POD F1 'SNAPSHOTS' 1", ErrorKind::Operand),
        // A mesh only goes with 'TBAS'.
        ("POD X 'SNAPSHOTS' 1 (A ET B)", ErrorKind::Operand),
    ] {
        fails(&format!("{SIGNAL} R = TABL ; R . 1 = PROG 1. 2. ; P = TABL 'PASAPAS' ; M = {call} ;"), kind);
    }
}

/// A thermal calculation: the only shape of a decay to zero is its first field.
#[test]
fn pod_reads_the_results_of_pasapas() {
    let r = ok(
        "OPTI DIME 2 ELEM QUA4 ; S = (DROI 3 (0. 0.) (1. 0.)) TRAN 1 (0. 1.) ; MO = MODE S THERMIQUE ;
         MA = MATE MO 'K' 1. 'RHO' 1. 'C' 1. ; T = TABL ; T . MODELE = MO ; T . CARACTERISTIQUES = MA ;
         T . TEMPS_CALCULES = PROG 0. 1. 2. ; T . TEMPERATURES = TABL ; T . TEMPERATURES . 0 = MANU CHPO S 1 'T' 4. ;
         PASAPAS T ; M V = POD T 'TEMPERATURES' 'SNAPSHOTS' 1 ; V1 = EXTR V 1 ; X = MINI (EXTR M 1) ; N = NBNO S ;",
    );
    close(r.real("V1"), 3.0 * 16.0 * r.int("N") as f64, 1e-10);
    close(r.real("X"), 1.0, 1e-10);
}

// --- ENLE and INSE ---------------------------------------------------------

#[test]
fn lists_lose_and_gain_ranks() {
    all_true(
        "L = PROG 1. 2. 3. 4. ; N = LECT 5 6 7 ; W = MOTS 'AA' 'BB' 'CC' ;
         A = (ENLE L 1) EGA (PROG 2. 3. 4.) ; B = (ENLE L (LECT 4 1 4)) EGA (PROG 2. 3.) ;
         C = (ENLE N (LECT 2 3)) EGA (LECT 5) ; D = (ENLE N 3) EGA (LECT 5 6) ;
         E = (ENLE W (LECT 1 3)) EGA (MOTS 'BB') ; F = (ENLEVER W 2) EGA (MOTS 'AA' 'CC') ;
         G = (INSE L 2 9) EGA (PROG 1. 9. 2. 3. 4.) ; H = (INSE N 4 8) EGA (LECT 5 6 7 8) ;
         I = (INSERER W 1 'ZZ') EGA (MOTS 'ZZ' 'AA' 'BB' 'CC') ; J = (ENLE (INSE N 2 0) 2) EGA N ;
         K = (ENLE L (LECT)) EGA L ; M = (DIME (ENLE (PROG 1.) 1)) EGA 0 ;",
        &["A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "M"],
    );
    for (call, kind) in [
        ("ENLE L 5", ErrorKind::Value),
        ("ENLE N (LECT 1 0)", ErrorKind::Value),
        ("ENLE W -1", ErrorKind::Value),
        ("ENLE W 'AA'", ErrorKind::Operand),
        ("ENLE L 1.", ErrorKind::Operand),
        ("ENLE L", ErrorKind::Operand),
        ("INSE L 6 1.", ErrorKind::Value),
        ("INSE N 0 1", ErrorKind::Value),
        ("INSE N 1 1.", ErrorKind::Operand),
        ("INSE W 1 3", ErrorKind::Operand),
        ("INSE L 1 VRAI", ErrorKind::Operand),
        ("INSE L 1.5 2.", ErrorKind::Operand),
        ("INSE L 1", ErrorKind::Operand),
    ] {
        fails(&format!("L = PROG 1. 2. 3. 4. ; N = LECT 5 6 7 ; W = MOTS 'AA' 'BB' ; R = {call} ;"), kind);
    }
}

#[test]
fn a_table_loses_a_key_in_a_copy() {
    let base = "OPTI DIME 2 ; P = 0. 0. ; T = TABL ; T . 1 = 5 ; T . 'K' = 6 ; T . 2.5 = 7 ; T . P = 8 ; T . VRAI = 9 ;";
    for key in ["1", "'K'", "2.5", "P", "VRAI"] {
        let r = ok(&format!(
            "{base} R = ENLE T {key} ; N = DIME R ; M = DIME T ; E = EXIS R {key} ; F = EXIS T {key} ;"
        ));
        assert_eq!((r.int("N"), r.int("M"), r.logical("E"), r.logical("F")), (4, 5, false, true), "{key}");
    }
    for key in ["2", "'ABSENT'", "1.", "FAUX", "(1. 1.)"] {
        fails(&format!("{base} R = ENLE T {key} ;"), ErrorKind::Value);
    }
    fails(&format!("{base} R = ENLE T ;"), ErrorKind::Operand);
    fails(&format!("{base} R = ENLE T (PROG 1.) ;"), ErrorKind::Unsupported);
}

#[test]
fn fields_lose_components() {
    let base = "OPTI DIME 2 ELEM QUA4 ; S = (DROI 1 (0. 0.) (1. 0.)) TRAN 1 (0. 1.) ;
        F = MANU CHPO S 3 'UX' 1. 'UY' 2. 'UZ' 3. ; G = MANU CHML S 'AA' 1. 'BB' 2. 'CC' 3. ;
        MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 2. NU 0.3 RHO 5. ;";
    let r = ok(&format!(
        "{base} A = DIME (EXTR (ENLE F 'UX') 'COMP') ; H = ENLE F (MOTS 'UX' 'UZ') ; B = EXTR (EXTR H 'COMP') 1 ;
         C = DIME (EXTR (ENLE G 'AA') 'COMP') ; I = ENLE G (MOTS 'CC' 'AA') ; D = EXTR (EXTR I 'COMP') 1 ;
         V = MAXI I ; N = DIME (EXTR F 'COMP') ; K = EXIS (ENLE MA 'RHO') 'RHO' ; Z = RIGI MO (ENLE MA 'RHO') ;"
    ));
    assert_eq!([r.int("A"), r.int("C"), r.int("N")], [2, 2, 3]);
    assert_eq!((r.word("B"), r.word("D"), r.real("V"), r.logical("K")), ("UY", "BB", 2.0, false));
    fails(&format!("{base} Z = MASS MO (ENLE MA 'RHO') ;"), ErrorKind::Model);
    for call in ["ENLE F 'UT'", "ENLE F (MOTS 'UX' 'UT')", "ENLE G 'ZZ'", "ENLE G (MOTS 'AA' 'ZZ')"] {
        fails(&format!("{base} R = {call} ;"), ErrorKind::Value);
    }
    // The notice gives ranks to lists only.
    for call in
        ["ENLE F 1", "ENLE G 1", "INSE F 1 2.", "INSE G 1 2.", "INSE (TABL) 1 2.", "INSE F 1 (PROG 1. 2.)"]
    {
        fails(&format!("{base} R = {call} ;"), ErrorKind::Operand);
    }
}
