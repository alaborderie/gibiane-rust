//! Wave 20-B: `TRIA`, `VOLU ROTA` of surfaces that touch the axis, and `CHAN` cuts of
//! solids and quadrilaterals. All checked against areas and volumes worked out here,
//! and by patch tests.

mod common;

use common::{Scalars, close, fails, ok};
use gibiane_core::ErrorKind::{Mesh, Operand, Unsupported};

/// A linear temperature imposed on the envelope of `v` comes back at every node.
const THERMAL: &str = "DEBP PATCH V*MAILLAGE SK*MAILLAGE ;
     MO = MODE V THERMIQUE ; MA = MATE MO 'K' 2. ; K = COND MO MA ;
     X = COOR 1 SK ; Y = COOR 2 SK ; Z = X ;
     SI ((VALE DIME) EGA 3) ; Z = COOR 3 SK ; FINSI ;
     BT = BLOQ SK 'T' ; FT = DEPI BT (NOMC 'T' ((X + (2. * Y)) + (3. * Z))) ;
     T = RESO (K ET BT) FT ;
     X = COOR 1 V ; Y = COOR 2 V ; Z = X ;
     SI ((VALE DIME) EGA 3) ; Z = COOR 3 V ; FINSI ;
     E = MAXI ((EXCO 'T' T 'SCAL') - ((X + (2. * Y)) + (3. * Z))) 'ABS' ;
     FINP E ;";

/// Square of side 1 from (`x`, `y`), `n` segments a side.
fn square(x: f64, y: f64, n: usize, names: &str) -> String {
    let [a, b, c, d, l] = [0, 1, 2, 3, 4].map(|i| format!("{names}{i}"));
    let (x1, y1) = (x + 1.0, y + 1.0);
    format!(
        "{a} = {x:?} {y:?} ; {b} = {x1:?} {y:?} ; {c} = {x1:?} {y1:?} ; {d} = {x:?} {y1:?} ;
         {l} = DROI {n} {a} {b} DROI {n} {c} DROI {n} {d} DROI {n} {a} ;"
    )
}

const PLANE: &str = "OPTI DIME 2 ELEM SEG2 MODE PLAN DEFO ;";

/// Area of `s`, its number of nodes and of those of its border, and whether every
/// triangle turns counterclockwise (`INTG` of 1 would hide it).
const SURVEY: &str = "A = MESU S 'SURF' ; N = NBNO S ; E = NBEL S ; C = CONT S ; NC = NBNO C ;";

#[test]
fn tria_fills_a_square_and_keeps_its_border() {
    for offset in [0.0, 1e12] {
        let r = ok(&format!(
            "{THERMAL} {PLANE} {} S = TRIA A4 ; {SURVEY} NL = NBNO A4 ; P = PATCH S C ;",
            square(offset, -offset, 8, "A")
        ));
        close(r.real("A"), 1.0, 1e-12);
        // Nothing is added on the border, something inside.
        assert_eq!((r.int("NL"), r.int("NC")), (32, 32));
        assert!(r.int("N") > 32, "{}", r.int("N"));
        // Euler: a triangulated disc has 2 (inside) + border - 2 triangles.
        assert_eq!(r.int("E"), 2 * (r.int("N") - 32) + 30);
        if offset == 0.0 {
            assert!(r.real("P") < 1e-9, "{}", r.real("P"));
        }
    }
}

#[test]
fn tria_limits_the_nodes_to_n1() {
    let base = format!("{PLANE} {}", square(0.0, 0.0, 8, "A"));
    for n1 in [32, 33, 37] {
        let r = ok(&format!("{base} S = TRIA A4 {n1} ; {SURVEY}"));
        assert_eq!(r.int("N"), n1);
        close(r.real("A"), 1.0, 1e-12);
    }
    fails(&format!("{base} S = TRIA A4 31 ;"), Mesh);
}

#[test]
fn tria_follows_a_concave_contour_with_a_hole() {
    // An L of area 3 with a square hole of side 1/2, contours in any sense.
    let r = ok(&format!(
        "{PLANE} A = 0. 0. ; B = 2. 0. ; C = 2. 1. ; D = 1. 1. ; E = 1. 2. ; F = 0. 2. ;
         L = DROI 4 A B DROI 2 C DROI 2 D DROI 2 E DROI 2 F DROI 4 A ;
         G = 0.25 0.25 ; H = 0.75 0.25 ; I = 0.75 0.75 ; J = 0.25 0.75 ;
         T = DROI 1 G H DROI 1 I DROI 1 J DROI 1 G ;
         S = TRIA (L ET T) ; {SURVEY}"
    ));
    close(r.real("A"), 3.0 - 0.25, 1e-12);
    assert_eq!(r.int("NC"), 16 + 4);
}

#[test]
fn tria_keeps_the_open_lines_inside() {
    let r = ok(&format!(
        "{PLANE} {} P = 0.2 0.5 ; Q = 0.8 0.5 ; M = DROI 3 P Q ;
         S = TRIA (A4 ET M) ; {SURVEY} NM = NBNO (S ET M) ;",
        square(0.0, 0.0, 2, "A")
    ));
    close(r.real("A"), 1.0, 1e-12);
    assert_eq!(r.int("NM"), r.int("N"));
}

#[test]
fn tria_gives_quadratic_triangles_on_curved_sides() {
    let r = ok("OPTI DIME 2 ELEM SEG3 MODE PLAN DEFO ; O = 0. 0. ; A = 1. 0. ; B = 0. 1. ;
         L = DROI 4 O A CERC 6 O B DROI 4 O ; OPTI ELEM TRI6 ; S = TRIA L ; A = MESU S 'SURF' ;
         T = EXTR (ELEM S TYPE) 1 ; NL = NBNO L ; NC = NBNO (CONT S) ;");
    assert_eq!(r.word("T"), "TRI6");
    assert_eq!(r.int("NL"), r.int("NC"));
    close(r.real("A"), std::f64::consts::PI / 4.0, 1e-4);
}

#[test]
fn tria_of_points_is_delaunay_on_cocircular_and_distant_points() {
    for offset in ["0.", "1.E12"] {
        // A 4 by 4 grid: every cell is cocircular, every side of the hull collinear.
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; O = {offset} {offset} ; P = O PLUS (0. 0.) ; M = MANU POI1 P ;
             REPE I 4 ; REPE J 4 ; SI (((&I + &J) EGA 2) NON) ;
               M = M ET (MANU POI1 (O PLUS ((FLOT (&I - 1)) (FLOT (&J - 1))))) ;
             FINSI ; FIN J ; FIN I ;
             S = TRIA M ; {SURVEY}"
        ));
        assert_eq!((r.int("N"), r.int("E")), (16, 18), "{offset}");
        close(r.real("A"), 9.0, 1e-12);
    }
}

#[test]
fn tria_takes_minus_zero_as_zero() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. -0. ; B = -0. 1. ; C = 0. 2. ; D = 1. 0. ; E = 0.5 -0. ;
         P = (MANU POI1 A) ET (MANU POI1 B) ET (MANU POI1 C) ET (MANU POI1 D) ;
         MP = MESU (TRIA P) 'SURF' ; NP = NBEL (TRIA P) ;
         L = DROI 1 A B DROI 1 C DROI 1 D DROI 1 E DROI 1 A ;
         ML = MESU (TRIA L 5) 'SURF' ; NL = NBEL (TRIA L 5) ;");
    assert_eq!((r.real("MP"), r.int("NP")), (1.0, 2));
    assert_eq!((r.real("ML"), r.int("NL")), (1.0, 3));
}

#[test]
fn tria_refuses_what_has_no_triangulation() {
    let base = format!("{PLANE} {}", square(0.0, 0.0, 2, "A"));
    let points = "A = 0. 0. ; B = 1. 1. ; C = 2. 2. ; D = 1. 0. ;";
    let p = |of: &str| format!("OPTI DIME 2 ; {points} S = TRIA ({of}) ;");
    fails(&p("(MANU POI1 A) ET (MANU POI1 B)"), Mesh);
    fails(&p("(MANU POI1 A) ET (MANU POI1 B) ET (MANU POI1 C)"), Mesh);
    fails(&p("(MANU POI1 A) ET (MANU POI1 B) ET (MANU POI1 D) ET (MANU POI1 (1. 1.))"), Mesh);
    fails("OPTI DIME 3 ; A = 0. 0. 0. ; S = TRIA (MANU POI1 A) ;", Unsupported);
    let lines = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 1. 1. ; D = 0. 1. ;";
    for (contour, kind) in [
        ("DROI 2 A B DROI 2 C", Mesh),
        ("DROI 2 A C DROI 2 B DROI 2 D DROI 2 A", Mesh),
        ("DROI 2 A B DROI 2 A", Mesh),
        // A wall from one side to the other.
        ("DROI 1 A B DROI 1 C DROI 1 D DROI 1 A DROI 1 C", Unsupported),
        // An open line outside.
        ("(DROI 1 A B DROI 1 C DROI 1 D DROI 1 A) ET (DROI 1 (2. 0.) (2. 1.))", Mesh),
    ] {
        fails(&format!("{lines} L = {contour} ; S = TRIA L ;"), kind);
    }
    fails(&format!("{base} S = TRIA A4 0.1 ;"), Unsupported);
    fails(&format!("{base} S = TRIA 'TOPO' A4 ;"), Unsupported);
    fails(&format!("{base} S = TRIA A4 'CONV' ;"), Operand);
    fails(
        "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 0. 0. ; C = 1. 1. 0. ; D = 0. 1. 1. ;
         S = TRIA (DROI 2 A B DROI 2 C DROI 2 D DROI 2 A) ;",
        Unsupported,
    );
}

#[test]
fn tria_of_a_tilted_contour_in_space() {
    let r = ok("OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 0. 1. ; C = 1. 1. 1. ; D = 0. 1. 0. ;
         S = TRIA (DROI 7 A B DROI 7 C DROI 7 D DROI 7 A) ; A = MESU S 'SURF' ; NC = NBNO (CONT S) ;");
    close(r.real("A"), 2.0_f64.sqrt(), 1e-12);
    assert_eq!(r.int("NC"), 28);
}

/// Profiles in the half plane `y = 0`, swept about the z axis.
const AXIS: &str = "O = 0. 0. 0. ; UP = 0. 0. 1. ;";

fn degree(angle: f64) -> f64 {
    angle * std::f64::consts::PI / 180.0
}

/// The volume swept in `n` layers by a profile of first moment `moment` about the axis:
/// that of the flat faces, which tends to the theorem of Pappus.
fn swept(angle: f64, n: usize, moment: f64) -> f64 {
    n as f64 * degree(angle / n as f64).sin() * moment
}

#[test]
fn volu_rota_of_a_rectangle_on_the_axis_is_a_cylinder() {
    // Radius 2, height 3: first moment 6.
    for (surface, elem) in [("QUA4", "CUB8"), ("TRI3", "PRI6"), ("QUA4", "TET4"), ("TRI3", "TET4")] {
        for (angle, n) in [(90.0, 3), (-135.0, 4), (360.0, 12)] {
            let r = ok(&format!(
                "{THERMAL} OPTI DIME 3 ELEM {surface} ; {AXIS} A = 2. 0. 0. ; B = 2. 0. 3. ; C = 0. 0. 3. ;
                 S = DALL (DROI 2 O A) (DROI 3 A B) (DROI 2 B C) (DROI 3 C O) ;
                 OPTI ELEM {elem} ; V = S VOLU {n} 'ROTA' {angle:?} O UP ; M = MESU V 'VOLU' ;
                 SK = ENVE V ; P = PATCH V SK ; MF = MESU (FACE 1 V) 'SURF' ;
                 NI = (NBNO V) - (NBNO SK) ;"
            ));
            close(r.real("M"), swept(angle, n, 6.0).abs(), 1e-12);
            close(r.real("MF"), 6.0, 1e-12);
            assert!(r.int("NI") > 0);
            assert!(r.real("P") < 1e-9, "{surface} {elem} {angle}: {}", r.real("P"));
        }
    }
}

#[test]
fn volu_rota_cuts_a_corner_on_the_axis_and_leaves_no_slit() {
    // A kite in the meridian plane: one corner of one quadrangle on the axis, and
    // triangles around. The envelope of a conforming mesh of a full turn has a volume.
    for (elem, angle) in [("CUB8", 360.0), ("CUB8", 120.0), ("TET4", 360.0)] {
        let r = ok(&format!(
            "{THERMAL} OPTI DIME 3 ELEM QUA4 ; {AXIS} A = 1. 0. -1. ; B = 2. 0. 0. ; C = 1. 0. 1. ;
             S = MANU QUA4 O A B C ;
             OPTI ELEM {elem} ; V = S VOLU 6 'ROTA' {angle:?} O UP ; M = MESU V 'VOLU' ;
             SK = ENVE V ; NF = NBEL SK ; P = PATCH V SK ;"
        ));
        // Area 2, centre of gravity at radius 1.
        close(r.real("M"), swept(angle, 6, 2.0), 1e-12);
        assert!(r.real("P") < 1e-9, "{elem} {angle}: {}", r.real("P"));
        if (elem, angle) == ("CUB8", 360.0) {
            // Four sides a layer, two of them triangles from the axis.
            assert_eq!(r.int("NF"), 24);
        }
    }
}

#[test]
fn volu_rota_of_triangles_gives_cones_and_spheres() {
    // Cone of radius 2 and height 3: first moment 2.
    let r = ok(&format!(
        "OPTI DIME 3 ELEM TRI3 ; {AXIS} A = 2. 0. 0. ; C = 0. 0. 3. ; S = MANU TRI3 O A C ;
         OPTI ELEM PYR5 ; V = S VOLU 8 'ROTA' 360. O UP ; M = MESU V 'VOLU' ;"
    ));
    close(r.real("M"), swept(360.0, 8, 2.0), 1e-12);
    // The half disc of radius 1 turned about its diameter tends to the sphere.
    let mut errors = Vec::new();
    for n in [8, 16, 32] {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM SEG2 ; {AXIS} S0 = 0. 0. -1. ; N0 = 0. 0. 1. ;
             L = CERC {n} 'PASS' S0 (1. 0. 0.) N0 DROI {n} S0 ;
             OPTI ELEM TRI3 ; S = SURF L ; OPTI ELEM PRI6 ;
             V = S VOLU {m} 'ROTA' 360. O UP ; M = MESU V 'VOLU' ;",
            m = 2 * n
        ));
        errors.push(4.0 / 3.0 * std::f64::consts::PI - r.real("M"));
    }
    assert!(errors[0] > 0.0 && errors[1] < errors[0] / 3.0 && errors[2] < errors[1] / 3.0, "{errors:?}");
}

#[test]
fn volu_rota_of_quadratic_surfaces_on_the_axis() {
    // Unit cylinder in quadratic elements; a full turn of their curved edges.
    for (surface, elem) in [("QUA8", "CU20"), ("TRI6", "PR15"), ("TRI6", "TE10")] {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM SEG3 ; {AXIS} A = 1. 0. 0. ; B = 1. 0. 1. ; C = UP PLUS O ;
             OPTI ELEM {surface} ;
             S = DALL (DROI 2 O A) (DROI 2 A B) (DROI 2 B C) (DROI 2 C O) ;
             OPTI ELEM {elem} ; V = S VOLU 8 'ROTA' 360. O UP ; M = MESU (CHAN 'LINE' V) 'VOLU' ;"
        ));
        // Its linear mesh turns in 8 layers.
        close(r.real("M"), swept(360.0, 8, 0.5), 1e-12);
    }
    let r = ok(&format!(
        "{THERMAL} OPTI DIME 3 ELEM SEG3 ; {AXIS} A = 1. 0. 0. ; C = 0. 0. 1. ; OPTI ELEM TRI6 ;
         S = SURF (DROI 2 O A DROI 2 C DROI 2 O) ;
         OPTI ELEM TE10 ; V = S VOLU 6 'ROTA' 180. O UP ; SK = ENVE V ; M = MESU V 'VOLU' ; P = PATCH V SK ;"
    ));
    assert!(r.real("P") < 1e-9, "{}", r.real("P"));
    // Curved sides: much closer to the half cone than its flat faces.
    close(r.real("M"), std::f64::consts::PI / 6.0, 3e-3);
}

#[test]
fn volu_rota_in_te10_joins_its_layers_along_the_axis() {
    let head = format!("OPTI DIME 3 ELEM TE10 ; {AXIS} A = 1. 0. 0. ; C = 0. 0. 1. ;");
    // Starting from each corner in turn.
    for surface in [
        "O (0.5 0. 0.) A (0.5 0. 0.5) C (0. 0. 0.5)",
        "A (0.5 0. 0.5) C (0. 0. 0.5) O (0.5 0. 0.)",
        "C (0. 0. 0.5) O (0.5 0. 0.) A (0.5 0. 0.5)",
    ] {
        let r = ok(&format!(
            "{head} S = MANU TRI6 {surface} ; V = S VOLU 8 'ROTA' 360. O UP ; SK = ENVE V ;
             NV = NBEL V ; NF = NBEL SK ; NN = NBNO V ; M = MESU V 'VOLU' ;
             ML = MESU (CHAN 'LINE' V) 'VOLU' ;"
        ));
        // Two outer faces a layer. Three nodes on the axis, then in each of the 8 planes
        // two middles and a corner, and between two planes the middle of an arc.
        assert_eq!((r.int("NV"), r.int("NF"), r.int("NN")), (8, 16, 3 + 8 * 4));
        close(r.real("ML"), swept(360.0, 8, 1.0 / 6.0), 1e-12);
        // At a fraction h of the way from the apex, the parabola over the chord 2 sin(a)
        // rises by h^2 (1 - cos(a)).
        let (sin, cos) = degree(22.5).sin_cos();
        let bulge = 8.0 * (2.0 / 3.0) * (2.0 * sin) * (1.0 - cos) / 4.0;
        close(r.real("M"), swept(360.0, 8, 1.0 / 6.0) + bulge, 1e-12);
    }
}

#[test]
fn volu_rota_refuses_curved_sides_against_the_axis() {
    let head = format!("OPTI DIME 3 ELEM SEG3 ; {AXIS} A = 1. 0. 0. ; B = 1. 0. 1. ; C = 0. 0. 1. ;");
    let bent = [
        // The middle of the side on the axis is off it.
        ("TRI6", "O (0.5 0. 0.) A (0.5 0. 0.5) C (0.1 0. 0.5)"),
        ("TRI6", "O (0.5 0. 0.) A (0.5 0. 0.5) C (1.E-6 0. 0.5)"),
        // A side with one corner on the axis has its middle there.
        ("TRI6", "O (0. 0. 0.2) A (1. 0. 0.5) B (0.5 0. 0.5)"),
        // A side with no corner on the axis has its middle there.
        ("TRI6", "A (2. 0. 0.) (3. 0. 0.5) (2. 0. 1.) B (0. 0. 0.5)"),
        ("QUA8", "O (0.5 0. 0.) A (1. 0. 0.5) B (0.5 0. 1.) C (0.1 0. 0.5)"),
    ];
    for (surface, places) in bent {
        for elem in ["TE10", "PR15"] {
            for angle in [90.0, 360.0] {
                fails(
                    &format!(
                        "{head} S = MANU {surface} {places} ; OPTI ELEM {elem} ;
                         V = S VOLU 8 'ROTA' {angle:?} O UP ;"
                    ),
                    Unsupported,
                );
            }
        }
    }
}

/// A TRI6 or QUA8 turned about the axis, and the conductivity of the solids: it refuses
/// a Jacobian that is not positive. PR15 and PY13 have one only once made linear.
fn conducting(surface: &str, elem: &str) -> String {
    let solids = if elem == "PR15" { "(CHAN 'LINE' V)" } else { "V" };
    format!(
        "OPTI DIME 3 ELEM SEG3 ; {AXIS} S = MANU {surface} ; OPTI ELEM {elem} ;
         V = S VOLU 8 'ROTA' 360. O UP ; M = MESU V 'VOLU' ;
         W = {solids} ; MO = MODE W THERMIQUE ; K = COND MO (MATE MO 'K' 2.) ;"
    )
}

#[test]
fn volu_rota_refuses_triangles_that_cross_the_axis_between_nodes() {
    // From the corner (1, 1) to the origin: r'(0) = 4 m - 1 on the side of middle m.
    let apex = |m: f64| format!("O (0.5 0. 0.) (1. 0. 0.) (1. 0. 0.5) (1. 0. 1.) ({m:?} 0. 0.5)");
    // Off the axis, between corners at 0.1 and `end`.
    let bowed = |m: f64, end: f64| {
        format!("(0.1 0. 0.) (0.55 0. 0.) (1. 0. 0.5) (0.55 0. 1.) ({end:?} 0. 1.) ({m:?} 0. 0.5)")
    };
    // Every side is sound, but the centre is at (4 x 0.6 - 4) / 9.
    let hollow = "(1. 0. 0.) (0.2 0. 0.25) (2. 0. 0.5) (0.2 0. 0.75) (1. 0. 1.) (0.2 0. 0.5)";
    // The first bowed side, on the other side of the axis.
    let across = "(-0.1 0. 0.) (-0.5 0. 0.) (-1. 0. 0.5) (-0.5 0. 1.) (-0.3 0. 1.) (-0.01 0. 0.5)";
    for elem in ["TE10", "PR15"] {
        for places in [&apex(0.05), &apex(0.1), &apex(0.24), &bowed(0.01, 0.3), hollow, across] {
            fails(&conducting(&format!("TRI6 {places}"), elem), Mesh);
        }
        for places in [apex(0.26), apex(0.5), bowed(0.06, 0.1)] {
            assert!(ok(&conducting(&format!("TRI6 {places}"), elem)).real("M") > 0.0, "{places} {elem}");
        }
    }
    // Never closer to the axis than 0.01, so PR15 are sound, but the cuts into TE10 fold.
    let close_by = format!("TRI6 {}", bowed(0.01, 0.1));
    fails(&conducting(&close_by, "TE10"), Mesh);
    assert!(ok(&conducting(&close_by, "PR15")).real("M") > 0.0);
}

#[test]
fn volu_rota_refuses_quadrangles_that_cross_the_axis_between_nodes() {
    // Unit height, outer radius 1: radii of the lower middle, and of the left side.
    let square = |low: f64, [a, b, c]: [f64; 3]| {
        format!(
            "QUA8 ({a:?} 0. 0.) ({low:?} 0. 0.) (1. 0. 0.) (1. 0. 0.5) (1. 0. 1.) (0.5 0. 1.)
             ({c:?} 0. 1.) ({b:?} 0. 0.5)"
        )
    };
    // The left side dips, or the lower one as it leaves the axis.
    for surface in [square(0.5, [0.1, 0.01, 0.3]), square(0.1, [0.0; 3]), square(0.24, [0.0; 3])] {
        fails(&conducting(&surface, "CU20"), Mesh);
        fails(&conducting(&surface, "PR15"), Mesh);
    }
    // Every side is sound, but the centre is at 2 x 0.4 - 1.
    fails(
        &conducting(
            "QUA8 (1. 0. 0.) (0.4 0. 0.3) (1. 0. 1.) (0.4 0. 1.3) (1. 0. 2.) (0.4 0. 1.7) (1. 0. 3.) (0.4 0. 1.)",
            "CU20",
        ),
        Mesh,
    );
    for middle in [0.01, 0.08] {
        assert!(ok(&conducting(&square(0.55, [0.1, middle, 0.1]), "CU20")).real("M") > 0.0, "{middle}");
    }
    // Against the axis the solids are PR15.
    for low in [0.26, 0.5] {
        assert!(ok(&conducting(&square(low, [0.0; 3]), "PR15")).real("M") > 0.0, "{low}");
    }
}

/// A profile about the axis along (1, 1, 1) through (t, t, t), turned in full. `place`
/// is the point at radius `r` and height `z` of the half plane along (1, -1, 0), moved
/// `out` of it.
fn skewed_rotation(t: f64, kind: &str, nodes: &[[f64; 3]], extra: &str, elem: &str) -> String {
    let place = |[r, z, out]: [f64; 3]| {
        format!("{:?} {:?} {:?}", t + (z + r + out), t + (z - r + out), t + (z - 2.0 * out))
    };
    let profile: Vec<String> = nodes.iter().map(|&n| format!("({})", place(n))).collect();
    format!(
        "OPTI DIME 3 ELEM SEG3 ; O = {} ; UP = {} ; S = MANU {kind} {} ; {extra}
         OPTI ELEM {elem} ; V = S VOLU 8 'ROTA' 360. O UP ; M = MESU V 'VOLU' ;",
        place([0.0, 0.0, 0.0]),
        place([0.0, 1.0, 0.0]),
        profile.join(" ")
    )
}

/// A triangle in another meridian half plane, apart from the profile.
const APART: &str = "B = MANU TRI6 (3. 4. 2.) (3. 4.5 1.5) (3. 5. 1.)
    (3.5 5.5 1.5) (4. 6. 2.) (3.5 5. 2.) ; S = S ET B ;";

#[test]
fn volu_rota_judges_each_curved_element_in_its_own_half_plane() {
    let triangle = |m: f64| {
        [[0.05, 0.0], [0.275, 0.13], [0.5, 0.25], [0.275, 0.38], [0.15, 0.5], [m, 0.25]]
            .map(|[r, z]| [r, z, 0.0])
    };
    // With `m` past 0.1 the side bends inwards so much that the cuts into TE10 fold.
    for (elem, sound) in [("TE10", &[0.1][..]), ("PR15", &[0.1, 0.26, 0.5])] {
        for (t, extra) in [(0.0, ""), (1e10, ""), (0.0, APART)] {
            fails(&skewed_rotation(t, "TRI6", &triangle(0.005), extra, elem), Mesh);
            for &m in sound {
                let source = skewed_rotation(t, "TRI6", &triangle(m), extra, elem);
                assert!(ok(&source).real("M") > 0.0, "{t} {m} {extra} {elem}");
            }
        }
    }
}

#[test]
fn volu_rota_refuses_crossings_by_elements_out_of_any_half_plane() {
    let mut triangle = [[0.05, 0.0], [0.275, 0.13], [0.5, 0.25], [0.275, 0.38], [0.15, 0.5], [0.005, 0.25]]
        .map(|[r, z]| [r, z, 0.0]);
    let mut square =
        [[0.1, 0.0], [0.5, 0.0], [1.0, 0.0], [1.0, 0.5], [1.0, 1.0], [0.5, 1.0], [0.3, 1.0], [0.01, 0.5]]
            .map(|[r, z]| [r, z, 0.0]);
    triangle[1][2] = 0.01;
    square[1][2] = 0.01;
    for elem in ["TE10", "PR15"] {
        fails(&skewed_rotation(0.0, "TRI6", &triangle, "", elem), Mesh);
    }
    for elem in ["CU20", "PR15"] {
        fails(&skewed_rotation(0.0, "QUA8", &square, "", elem), Mesh);
    }
}

/// A TRI6 of the given points, the axis along z through (t, t, t), turned in full.
fn beside_the_axis(t: f64, nodes: [[f64; 3]; 6], elem: &str) -> String {
    let place = |[x, y, z]: [f64; 3]| format!("({:?} {:?} {:?})", t + x, t + y, t + z);
    format!(
        "OPTI DIME 3 ELEM SEG3 ; O = {} ; UP = {} ; S = MANU TRI6 {} ;
         OPTI ELEM {elem} ; V = S VOLU 32 'ROTA' 360. O UP ; M = MESU V 'VOLU' ;",
        place([0.0; 3]),
        place([0.0, 0.0, 1.0]),
        nodes.map(place).join(" ")
    )
}

#[test]
fn volu_rota_accepts_skewed_elements_that_stay_beside_the_axis() {
    // In the half space x >= 1, however far it reaches along y: the volume is that of
    // its projection on y = 0. The side at x = 1 may bend, but not across the axis.
    let skewed = |y: f64, x: f64| {
        [[1.0, -y, 0.0], [1.5, -y, 0.0], [2.0, -y, 0.0], [1.5, 0.0, 0.5], [1.0, y, 1.0], [x, 0.0, 0.5]]
    };
    for t in [0.0, 1e10] {
        for y in [2.0, 50.0, 100.0] {
            let volume = ok(&beside_the_axis(t, skewed(y, 1.0), "PR15")).real("M");
            close(volume, 4.0 / 3.0 * std::f64::consts::PI, 1e-5);
            fails(&beside_the_axis(t, skewed(y, -0.01), "PR15"), Mesh);
        }
    }
}

#[test]
fn volu_rota_refuses_flat_elements_that_sweep_back_over_themselves() {
    // In the plane y = 0.01, on both sides of x = 0: off the axis, but the solids of one
    // side would be turned the other way.
    for left in [-1.0, -0.5] {
        let corners = [[left, 0.0], [1.0, 0.0], [0.0, 1.0]];
        let nodes = [0, 1, 2, 3, 4, 5].map(|i| {
            let ([x, z], [u, w]) = (corners[i / 2], corners[i.div_ceil(2) % 3]);
            [0.5 * (x + u), 0.01, 0.5 * (z + w)]
        });
        for elem in ["PR15", "TE10"] {
            fails(&beside_the_axis(0.0, nodes, elem), Mesh);
        }
    }
}

#[test]
fn volu_rota_refuses_unsound_profiles() {
    let head = "OPTI DIME 3 ELEM QUA4 ; O = 0. 0. 0. ; UP = 0. 0. 1. ; A = -1. 0. 0. ; B = 1. 0. 0. ;
                C = 1. 0. 1. ; D = -1. 0. 1. ; E = 0. 0. 1. ; F = 1. 0. 2. ;";
    let sweep = |surface: &str, angle: f64| {
        format!("{head} S = {surface} ; OPTI ELEM CUB8 ; V = S VOLU 4 'ROTA' {angle:?} O UP ;")
    };
    for (surface, angle) in [
        // Across the axis, with and without a node on it.
        ("MANU QUA4 A B C D", 90.0),
        ("(MANU QUA4 A O E D) ET (MANU QUA4 O B C E)", 90.0),
        // All on the axis, and more than a turn.
        ("MANU TRI3 O E UP", 90.0),
        ("MANU QUA4 O B C E", 370.0),
    ] {
        fails(&sweep(surface, angle), Mesh);
    }
    // Touching the axis out of a meridian plane.
    fails(&sweep("MANU TRI3 O B (1. 1. 1.)", 90.0), Unsupported);
}

#[test]
fn chan_tet4_cuts_solids_that_still_fit_together() {
    // A sheared, stretched block: all faces stay planar.
    let block = "OPTI DIME 3 ELEM QUA4 ; A = 0. 0. 0. ; B = 3. 0. 0. ;
         S = (DROI 3 A B) TRAN 3 (0.5 2. 0.) ; H = S VOLU 3 TRAN (0.25 0.5 1.5) ;";
    let prisms = "OPTI DIME 3 ELEM TRI3 ; A = 0. 0. 0. ; B = 3. 0. 0. ; OPTI ELEM QUA4 ;
         G = (DROI 3 A B) TRAN 3 (0.5 2. 0.) ; S = CHAN TRI3 G ; H = S VOLU 3 TRAN (0.25 0.5 1.5) ;";
    // Cubes of pyramids, apexes at their centres.
    let pyramids = format!("{} H = V ;", common::block("PYR5"));
    for (source, per, volume) in [(block, 6, 9.0), (prisms, 3, 9.0), (pyramids.as_str(), 2, 6.0)] {
        let r = ok(&format!(
            "{THERMAL} {source} V = CHAN 'TET4' H ; N = NBEL H ; NT = NBEL V ; T = EXTR (ELEM V TYPE) 1 ;
             M0 = MESU H 'VOLU' ; M = MESU V 'VOLU' ; NN = (NBNO V) - (NBNO H) ;
             SK = ENVE V ; SM = MESU SK 'SURF' ; SM0 = MESU (ENVE H) 'SURF' ; P = PATCH V SK ;"
        ));
        assert_eq!((r.word("T"), r.int("NT"), r.int("NN")), ("TET4", per * r.int("N"), 0));
        close(r.real("M0"), volume, 1e-12);
        close(r.real("M"), volume, 1e-13);
        // A face left open inside would add twice its area to the envelope.
        close(r.real("SM"), r.real("SM0"), 1e-12);
        assert!(r.real("P") < 1e-9, "{per}: {}", r.real("P"));
    }
}

#[test]
fn chan_tet4_cuts_a_complete_hexahedron_in_48() {
    let r = ok(&format!(
        "{THERMAL} OPTI DIME 3 ELEM SEG3 ; A = 0. 0. 0. ; B = 2. 0. 0. ; OPTI ELEM QUA8 ;
         S = (DROI 2 A B) TRAN 1 (0. 1. 0.) ; OPTI ELEM CU20 ; H = S VOLU 1 TRAN (0. 0. 1.) ;
         Q = CHAN 'QUAF' H ; V = CHAN 'TET4' Q ; NT = NBEL V ; NN = (NBNO V) - (NBNO Q) ;
         M = MESU V 'VOLU' ; SK = ENVE V ; SM = MESU SK 'SURF' ; P = PATCH V SK ;"
    ));
    assert_eq!((r.int("NT"), r.int("NN")), (2 * 48, 0));
    close(r.real("M"), 2.0, 1e-13);
    close(r.real("SM"), 10.0, 1e-12);
    assert!(r.real("P") < 1e-9, "{}", r.real("P"));
}

#[test]
fn chan_tri6_halves_eight_node_quadrangles() {
    // A quarter annulus, curved sides, and a plain square grid.
    let r = ok("OPTI DIME 2 ELEM SEG3 ; O = 0. 0. ; A = 1. 0. ; B = 2. 0. ; C = 0. 2. ; D = 0. 1. ;
         OPTI ELEM QUA8 ; S = DALL (DROI 2 A B) (CERC 4 B O C) (DROI 2 C D) (CERC 4 D O A) ;
         T = CHAN 'TRI6' S ; NE = NBEL S ; NT = NBEL T ; NN = (NBNO T) - (NBNO S) ;
         M0 = MESU S 'SURF' ; M = MESU T 'SURF' ; K = EXTR (ELEM T TYPE) 1 ;
         NC = NBNO (CONT T) ; NC0 = NBNO (CONT S) ;");
    let count = r.int("NE");
    assert_eq!((r.word("K"), r.int("NT"), r.int("NN")), ("TRI6", 2 * count, count));
    assert_eq!(r.int("NC"), r.int("NC0"));
    close(r.real("M"), r.real("M0"), 1e-13);
}

#[test]
fn chan_refuses_cells_it_cannot_cut() {
    // A hexahedron with a corner pushed through the middle.
    fails(
        "OPTI DIME 3 ELEM CUB8 ; A = 0. 0. 0. ; B = 1. 0. 0. ; C = 1. 1. 0. ; D = 0. 1. 0. ;
         E = 0. 0. 1. ; F = 1. 0. 1. ; G = -0.5 -0.5 -0.5 ; H = 0. 1. 1. ;
         V = CHAN 'TET4' (MANU CUB8 A B C D E F G H) ;",
        Mesh,
    );
}
