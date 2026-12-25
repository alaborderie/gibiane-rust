//! Wave 19-C: `ENTI` modes, `ECRO`, `PAVE`, surfaces under a solid `OPTI ELEM`,
//! `OPTI INCO`, `CHAN CHAM` on a mesh and `CHAN SURFACE`.

mod common;

use common::{Scalars, close, fails, ok};
use gibiane_core::ErrorKind::{Arithmetic, Mesh, Operand, Value};

#[test]
fn enti_rounds_the_table_of_the_notice() {
    let r = ok("L = PROG 8. 0.5 -3.5 5.21 -4.9 -2.05 ;
         T = ENTI L ; T2 = ENTI 'TRONCATURE' L ; I = ENTI 'INFE' L ; S = ENTI L 'SUPERIEUR' ; P = ENTI 'PROCHE' L ;
         A = EXTR T 3 ; B = EXTR I 3 ; C = EXTR S 3 ; D = EXTR P 3 ; E = EXTR P 2 ; F = EXTR I 5 ;
         G = EXTR P 4 ; H = EXTR T2 5 ; J = EXTR P 6 ; K = EXTR S 4 ;
         Z = ENTI 'PROCHE' 0.49999999999999994 ; MZ = ENTI 'PROC' -0.49999999999999994 ;
         H1 = ENTI 'PROCHE' 2.5 ; H2 = ENTI 'PROCHE' -2.5 ;
         N = ENTI -7 ; W = ENTI 'SUPE' '-2.05' ; X = ENTI '9223372036854775807' ;
         LM = ENTI 'PROCHE' (MOTS '1.5' '-3' '2e1') ; LM1 = EXTR LM 1 ; LM3 = EXTR LM 3 ;
         Y = ENTI (-9223372036854775808.) ;");
    let want = [
        ("A", -3),
        ("B", -4),
        ("C", -3),
        ("D", -4),
        ("E", 1),
        ("F", -5),
        ("G", 5),
        ("H", -4),
        ("J", -2),
        ("K", 6),
        ("Z", 0),
        ("MZ", 0),
        ("H1", 3),
        ("H2", -3),
        ("N", -7),
        ("W", -2),
        ("X", i64::MAX),
        ("LM1", 2),
        ("LM3", 20),
        ("Y", i64::MIN),
    ];
    for (name, value) in want {
        assert_eq!(r.int(name), value, "{name}");
    }
}

#[test]
fn enti_rounds_every_component_of_a_point_field() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 4 A B ;
         X = COOR 1 L ; F = ENTI 'SUPE' (X * 4.5) ; S = MAXI F ; M = MINI F ; T = TYPE F ;
         G = ENTI (X * -4.5) ; GM = MINI G ;");
    assert_eq!(r.word("T"), "CHPOINT");
    assert_eq!((r.real("S"), r.real("M"), r.real("GM")), (5.0, 0.0, -4.0));
}

#[test]
fn enti_refuses_what_is_not_an_integer() {
    fails("X = ENTI 9223372036854775808. ;", Arithmetic);
    fails("X = ENTI -1.E19 ;", Arithmetic);
    fails("X = ENTI 'DEUX' ;", Value);
    fails("X = ENTI 'PLAFOND' 2.5 ;", Value);
    fails("OPTI DIME 2 ; P = 0. 0. ; X = ENTI P ;", Operand);
}

#[test]
fn ecro_gives_the_hardening_curve_and_the_modulus() {
    let base = "C = EVOL MANU 'EPSI' (PROG 0. 0.001 0.011) 'SIGM' (PROG 0. 200. 250.) ;";
    let r = ok(&format!(
        "{base} H Y = ECRO 'HPP' C ; T YT = ECRO 'TOTAL' C ; U YU = ECRO 'REACTUALISE' C ;
         HX = EXTR H 'ABSC' ; HY = EXTR H 'ORDO' ; TX = EXTR T 'ABSC' ; TY = EXTR T 'ORDO' ;
         UX = EXTR U 'ABSC' ; UY = EXTR U 'ORDO' ;
         H0 = EXTR HX 1 ; H1 = EXTR HX 2 ; S0 = EXTR HY 1 ; T1 = EXTR TX 2 ; TS = EXTR TY 2 ;
         U1 = EXTR UX 2 ; US = EXTR UY 2 ; T0 = EXTR TY 1 ; U0 = EXTR UY 1 ;"
    ));
    let young = 200_000.0;
    for name in ["Y", "YT", "YU"] {
        close(r.real(name), young, 1e-12);
    }
    assert_eq!((r.real("H0"), r.real("S0")), (0.0, 200.0));
    close(r.real("H1"), 0.011 - 250.0 / young, 1e-12);
    close(r.real("T0"), 200.0 / 1.001, 1e-12);
    close(r.real("TS"), 250.0 / 1.011, 1e-12);
    close(r.real("T1"), 0.011 + 0.5 * 0.011 * 0.011 - 250.0 / 1.011 / young, 1e-12);
    close(r.real("U0"), 200.0 * 1.001, 1e-12);
    close(r.real("US"), 250.0 * 1.011, 1e-12);
    close(r.real("U1"), 1.011_f64.ln() - 250.0 * 1.011 / young, 1e-12);
}

#[test]
fn ecro_refuses_a_curve_that_breaks_the_notice() {
    for (curve, kind) in [
        ("(PROG 0.001 0.002) 'S' (PROG 1. 2.)", Value),
        ("(PROG 0. 0.001 0.002) 'S' (PROG 0. 200. 400.)", Value),
        ("(PROG 0.) 'S' (PROG 0.)", Value),
    ] {
        fails(&format!("C = EVOL MANU 'E' {curve} ; H Y = ECRO 'HPP' C ;"), kind);
    }
    fails("C = EVOL MANU 'E' (PROG 0. 1.) 'S' (PROG 0. 1.) ; H Y = ECRO C ;", Operand);
}

/// The 8 corners `A..H`, the 12 edges and the 6 faces of a box whose top face is
/// given by `top`, with `n` by `m` by `l` elements.
fn hexahedron(elem: &str, top: [&str; 4], (n, m, l): (usize, usize, usize)) -> String {
    let line = if elem == "QUA8" { "SEG3" } else { "SEG2" };
    let [e, f, g, h] = top;
    format!(
        "OPTI DIME 3 ELEM {line} ;
         A = 0. 0. 0. ; B = 1. 0. 0. ; C = 1. 2. 0. ; D = 0. 2. 0. ; E = {e} ; F = {f} ; G = {g} ; H = {h} ;
         AB = DROI {n} A B ; DC = DROI {n} D C ; EF = DROI {n} E F ; HG = DROI {n} H G ;
         AD = DROI {m} A D ; BC = DROI {m} B C ; EH = DROI {m} E H ; FG = DROI {m} F G ;
         AE = DROI {l} A E ; BF = DROI {l} B F ; CG = DROI {l} C G ; DH = DROI {l} D H ;
         OPTI ELEM {elem} ;
         S1 = DALL AB BC (INVE DC) (INVE AD) ; S2 = DALL EF FG (INVE HG) (INVE EH) ;
         S3 = DALL AB BF (INVE EF) (INVE AE) ; S4 = DALL (INVE DC) DH HG (INVE CG) ;
         S5 = DALL AE EH (INVE DH) (INVE AD) ; S6 = DALL BC CG (INVE FG) (INVE BF) ;"
    )
}

const BOX: [&str; 4] = ["0. 0. 3.", "1. 0. 3.", "1. 2. 3.", "0. 2. 3."];
/// A truncated pyramid, with a slanted top: 1 x 2 base, 0.5 x 1 top, height 3.
const FRUSTUM: [&str; 4] = ["0.25 0.5 3.", "0.75 0.5 3.", "0.75 1.5 3.", "0.25 1.5 3."];

#[test]
fn pave_fills_boxes_with_hexahedra_of_the_degree_of_the_faces() {
    for (elem, solid, nodes) in [("QUA4", "CUB8", 4 * 3 * 5), ("QUA8", "CU20", 0)] {
        let r = ok(&format!(
            "{} V = PAVE S1 S2 S3 S4 S5 S6 ; M = MESU V 'VOLU' ; N = NBEL V ; NN = NBNO V ;
             T = EXTR (ELEM V TYPE) 1 ; W = PAVE (INVE S2) (INVE S1) S4 S3 (INVE S6) S5 ;
             MW = MESU W 'VOLU' ; NW = NBEL W ;",
            hexahedron(elem, BOX, (3, 2, 4))
        ));
        assert_eq!((r.word("T"), r.int("N"), r.int("NW")), (solid, 24, 24));
        close(r.real("M"), 6.0, 1e-12);
        close(r.real("MW"), 6.0, 1e-12);
        if nodes > 0 {
            assert_eq!(r.int("NN"), nodes);
        } else {
            // Corners and middles of the edges of the lattice.
            assert_eq!(r.int("NN"), 60 + 3 * 3 * 5 + 4 * 2 * 5 + 4 * 3 * 4);
        }
    }
}

#[test]
fn pave_takes_faces_started_anywhere_and_in_any_pair_order() {
    for n in [(1, 1, 1), (2, 3, 4)] {
        // Faces 1, 4 and 6 are described from another corner, or the other way round.
        let r = ok(&format!(
            "{} T1 = DALL BC (INVE DC) (INVE AD) AB ; T4 = DALL (INVE CG) (INVE DC) DH HG ;
             T6 = INVE (DALL CG (INVE FG) (INVE BF) BC) ;
             V = PAVE T1 S2 S3 T4 S5 T6 ; W = PAVE S5 T6 T1 S2 T4 S3 ;
             M = MESU V 'VOLU' ; MW = MESU W 'VOLU' ; N = NBEL V ; NW = NBEL W ;",
            hexahedron("QUA4", BOX, n)
        ));
        let count = (n.0 * n.1 * n.2) as i64;
        assert_eq!((r.int("N"), r.int("NW")), (count, count));
        close(r.real("M"), 6.0, 1e-12);
        close(r.real("MW"), 6.0, 1e-12);
    }
}

#[test]
fn pave_frustum_has_the_analytical_volume_and_passes_the_patch_test() {
    // Sections linear in z: V = h/6 (A0 + 4 Am + A1).
    let volume = 3.0 / 6.0 * (2.0 + 4.0 * 0.75 * 1.5 + 0.5);
    for elem in ["QUA4", "QUA8"] {
        let r = ok(&format!(
            "{} V = PAVE S1 S2 S3 S4 S5 S6 ; M = MESU V 'VOLU' ;
             SK = ENVE V ;
             MO = MODE V THERMIQUE ; MA = MATE MO 'K' 1. ; K = COND MO MA ;
             BT = BLOQ SK 'T' ; FT = DEPI BT (NOMC 'T' (COOR 1 SK)) ;
             T = RESO (K ET BT) FT ; TERR = MAXI ((EXCO 'T' T 'SCAL') - (COOR 1 V)) 'ABS' ;
             MM = MODE V MECANIQUE ELASTIQUE ; AA = MATE MM 'YOUN' 210000. 'NU' 0.3 ; KM = RIGI MM AA ;
             BX = BLOQ SK 'UX' ; BY = BLOQ SK 'UY' ; BZ = BLOQ SK 'UZ' ;
             FU = DEPI BX (NOMC 'UX' ((COOR 3 SK) * 0.001)) ;
             BL = BX ET BY ET BZ ;
             U = RESO (KM ET BL) FU ; EU = MAXI ((EXCO 'UX' U 'SCAL') - ((COOR 3 V) * 0.001)) 'ABS' ;",
            hexahedron(elem, FRUSTUM, (3, 3, 3))
        ));
        close(r.real("M"), volume, 1e-12);
        assert!(r.real("TERR") < 1e-10, "{elem} thermal {}", r.real("TERR"));
        assert!(r.real("EU") < 1e-12, "{elem} elastic {}", r.real("EU"));
    }
}

#[test]
fn pave_follows_curved_faces() {
    // Quarter of an annulus, radii 1 and 2, height 1, meshed with arcs.
    let r = ok("OPTI DIME 3 ELEM SEG3 ;
         O = 0. 0. 0. ; O1 = 0. 0. 1. ;
         A = 1. 0. 0. ; B = 2. 0. 0. ; C = 0. 2. 0. ; D = 0. 1. 0. ;
         E = 1. 0. 1. ; F = 2. 0. 1. ; G = 0. 2. 1. ; H = 0. 1. 1. ;
         AB = DROI 2 A B ; DC = DROI 2 D C ; EF = DROI 2 E F ; HG = DROI 2 H G ;
         AD = CERC 6 A O D ; BC = CERC 6 B O C ; EH = CERC 6 E O1 H ; FG = CERC 6 F O1 G ;
         AE = DROI 2 A E ; BF = DROI 2 B F ; CG = DROI 2 C G ; DH = DROI 2 D H ;
         OPTI ELEM QUA8 ;
         S1 = DALL AB BC (INVE DC) (INVE AD) ; S2 = DALL EF FG (INVE HG) (INVE EH) ;
         S3 = DALL AB BF (INVE EF) (INVE AE) ; S4 = DALL (INVE DC) DH HG (INVE CG) ;
         S5 = DALL AE EH (INVE DH) (INVE AD) ; S6 = DALL BC CG (INVE FG) (INVE BF) ;
         V = PAVE S1 S2 S3 S4 S5 S6 ; M = MESU V 'VOLU' ; N = NBEL V ;");
    assert_eq!(r.int("N"), 2 * 6 * 2);
    close(r.real("M"), 3.0 * std::f64::consts::PI / 4.0, 1e-4);
}

#[test]
fn pave_refuses_faces_that_make_no_box() {
    let faces = hexahedron("QUA4", BOX, (2, 2, 2));
    for (program, words) in [
        // Opposite faces must follow each other.
        ("V = PAVE S1 S3 S2 S4 S5 S6 ;", "boite"),
        ("V = PAVE S1 S2 S3 S4 S5 S5 ;", "boite"),
        ("X = S6 PLUS (0. 0. 0.) ; V = PAVE S1 S2 S3 S4 S5 X ;", "boite"),
        ("X = CHAN TRI3 S6 ; V = PAVE S1 S2 S3 S4 S5 X ;", "QUA4"),
        ("X = DALL (DROI 3 B C) CG (INVE (DROI 3 F G)) (INVE BF) ; V = PAVE S1 S2 S3 S4 S5 X ;", ""),
    ] {
        let e = fails(&format!("{faces} {program}"), Mesh);
        assert!(e.to_string().contains(words), "{e}");
    }
    let top = ["0. 0. -3.", "1. 0. -3.", "1. 2. -3.", "0. 2. -3."];
    let r = ok(&format!(
        "{} V = PAVE S1 S2 S3 S4 S5 S6 ; M = MESU V 'VOLU' ;",
        hexahedron("QUA4", top, (2, 2, 2))
    ));
    close(r.real("M"), 6.0, 1e-12);
    // A corner pulled across the box tangles the cells.
    let top = ["1.5 2.5 -0.5", "1. 0. 3.", "1. 2. 3.", "0. 2. 3."];
    fails(&format!("{} V = PAVE S1 S2 S3 S4 S5 S6 ;", hexahedron("QUA4", top, (2, 2, 2))), Mesh);
}

#[test]
fn surfaces_are_made_of_quadrilaterals_under_a_solid_opti_elem() {
    for (solid, surface, line) in [
        ("TET4", "QUA4", "SEG2"),
        ("CUB8", "QUA4", "SEG2"),
        ("PYR5", "QUA4", "SEG2"),
        ("CU20", "QUA8", "SEG3"),
        ("PY13", "QUA8", "SEG3"),
    ] {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM {line} ; A = 0. 0. 0. ; B = 1. 0. 0. ; C = 1. 1. 0. ; D = 0. 1. 0. ;
             AB = DROI 2 A B ; BC = DROI 2 B C ; CD = DROI 2 C D ; DA = DROI 2 D A ; OPTI ELEM {solid} ;
             S = DALL AB BC CD DA ; T = EXTR (ELEM S TYPE) 1 ; N = NBEL S ;"
        ));
        assert_eq!((r.word("T"), r.int("N")), (surface, 4), "{solid}");
    }
    // The line degree must still match.
    fails(
        "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 0. 0. ; C = 1. 1. 0. ; D = 0. 1. 0. ;
         AB = DROI 2 A B ; BC = DROI 2 B C ; CD = DROI 2 C D ; DA = DROI 2 D A ; OPTI ELEM PY13 ;
         S = DALL AB BC CD DA ;",
        Mesh,
    );
}

#[test]
fn opti_inco_takes_the_primal_and_dual_names() {
    let r = ok("OPTI DIME 2 INCO (MOTS 'CA' 'CB') (MOTS 'QA' 'QB') INCO 'CC' 'QC' ECHO 0 ; X = VALE DIME ;");
    assert_eq!(r.int("X"), 2);
    fails("OPTI INCO (MOTS 'CA' 'CB') (MOTS 'QA') ;", Operand);
    fails("OPTI INCO (MOTS 'CA') ;", Operand);
}

#[test]
fn chan_cham_takes_a_mesh_and_chan_surface_gives_the_facets() {
    let cube = "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 2. 0. 0. ;
         OPTI ELEM CUB8 ; V = (DROI 2 A B) TRAN 2 (0. 1. 0.) VOLU 2 TRAN (0. 0. 1.) ;";
    let r = ok(&format!(
        "{cube} F = COOR 1 V ; E = CHAN 'CHAM' F V ; T = TYPE E ; G = CHAN 'CHPO' E ;
         ER = MAXI (G - F) 'ABS' ; E2 = CHAN 'CHAM' V F 'ESSAI' ; T2 = EXTR E2 'TYPE' ;
         S = CHAN 'SURFACE' V ; TS = EXTR (ELEM S TYPE) 1 ; NS = NBEL S ; NE = NBEL (ENVE V) ;
         S2 = CHAN V 'SURF' ; NS2 = NBEL S2 ; Q = CHAN 'SURFACE' S ; NQ = NBEL Q ;"
    ));
    assert_eq!((r.word("T"), r.word("T2"), r.word("TS")), ("MCHAML", "ESSAI", "QUA4"));
    assert!(r.real("ER") < 1e-14);
    // 2 x 2 x 2 cells: 36 distinct facets, 24 of them outside.
    assert_eq!((r.int("NS"), r.int("NE"), r.int("NS2"), r.int("NQ")), (36, 24, 36, 36));
    fails(&format!("{cube} E = CHAN 'CHAM' (COOR 1 (FACE 1 V)) V ;"), Operand);
    fails("OPTI DIME 2 ELEM SEG2 ; L = DROI 2 (0. 0.) (1. 0.) ; S = CHAN 'SURFACE' L ;", Mesh);
}

#[test]
fn enti_reads_the_digits_of_a_word_at_the_bounds() {
    let modes = ["'TRONCATURE'", "'INFERIEUR'", "'SUPERIEUR'", "'PROCHE'"];
    // For each word, what each mode gives; `None` for an overflow.
    let min = Some(i64::MIN);
    let max = Some(i64::MAX);
    let cases: [(&str, [Option<i64>; 4]); 10] = [
        ("-9223372036854775809", [None; 4]),
        ("-9223372036854775809.0", [None; 4]),
        ("9223372036854775808", [None; 4]),
        ("-9223372036854775808.0", [min; 4]),
        ("-9223372036854775808.4", [min, None, min, min]),
        ("-9223372036854775808.5", [min, None, min, None]),
        ("-92233720368547758.085D2", [min, None, min, None]),
        ("9223372036854775807.4", [max, max, None, max]),
        ("9223372036854775807.5", [max, max, None, None]),
        ("-1E999", [None; 4]),
    ];
    for (word, wanted) in cases {
        for (mode, wanted) in modes.iter().zip(wanted) {
            for program in [
                format!("X = ENTI {mode} '{word}' ;"),
                format!("L = ENTI {mode} (MOTS '{word}') ; X = EXTR L 1 ;"),
            ] {
                match wanted {
                    Some(v) => assert_eq!(ok(&program).int("X"), v, "{program}"),
                    None => {
                        let e = fails(&program, Value);
                        assert!(e.to_string().contains("debordement"), "{e}");
                    }
                }
            }
        }
    }
    let r = ok("A = ENTI '9007199254740993.' ; B = ENTI 'PROC' '0.49999999999999999999' ;
         C = ENTI 'SUPE' '1E-999999999' ; D = ENTI '.0E999999999' ; E = ENTI 'INFE' ' -5.0D-1 ' ;");
    for (name, value) in [("A", 9_007_199_254_740_993), ("B", 0), ("C", 1), ("D", 0), ("E", -1)] {
        assert_eq!(r.int(name), value, "{name}");
    }
    for word in ["", ".", "1E", "INF", "NAN", "1.2.3", "--1"] {
        fails(&format!("X = ENTI '{word}' ;"), Value);
    }
}

#[test]
fn ecro_keeps_a_tiny_plastic_increment() {
    let base = "C = EVOL MANU 'E' (PROG 0. 0.015625 0.01562500000001) 'S' (PROG 0. 1. 1.) ;";
    for mode in ["HPP", "TOTAL"] {
        let r = ok(&format!(
            "{base} H Y = ECRO '{mode}' C ; X = EXTR H 'ABSC' ; X1 = EXTR X 1 ; X2 = EXTR X 2 ;"
        ));
        assert_eq!(r.real("Y"), 64.0);
        assert!(r.real("X1") == 0.0 && r.real("X2") > 0.0, "{mode}");
    }
    // In the updated measure this plastic strain is negative.
    fails(&format!("{base} H Y = ECRO 'REACTUALISE' C ;"), Value);
}

#[test]
fn opti_inco_refuses_empty_and_repeated_names() {
    for names in [
        "(MOTS 'CA' 'CA') (MOTS 'QA' 'QB')",
        "(MOTS 'CA' 'CB') (MOTS 'QA' 'QA')",
        "(MOTS 'CA' ' ') (MOTS 'QA' 'QB')",
        "'' 'QA'",
        "'CA' '  '",
    ] {
        fails(&format!("OPTI INCO {names} ;"), Value);
    }
}

/// `turns` quarter turns of the ring of radii 1 and 2 and height 1, one cell each,
/// with `radial` cells across and `high` cells up.
fn ring(elem: &str, turns: usize, (radial, high): (usize, usize)) -> String {
    let line = if elem == "QUA8" { "SEG3" } else { "SEG2" };
    let angle = 90 * turns;
    format!(
        "OPTI DIME 3 ELEM {line} ;
         O = 0. 0. 0. ; Z = 0. 0. 1. ;
         A = 1. 0. 0. ; B = 2. 0. 0. ; E = 1. 0. 1. ; F = 2. 0. 1. ;
         D = A TOUR {angle}. O Z ; C = B TOUR {angle}. O Z ; H = E TOUR {angle}. O Z ; G = F TOUR {angle}. O Z ;
         AB = DROI {radial} A B ; EF = DROI {radial} E F ; DC = DROI {radial} D C ; HG = DROI {radial} H G ;
         AE = DROI {high} A E ; BF = DROI {high} B F ; DH = DROI {high} D H ; CG = DROI {high} C G ;
         AD = AB ; BC = AB ;
         {arcs}
         OPTI ELEM {elem} ;
         S1 = DALL AB BC (INVE DC) (INVE AD) ; S2 = DALL EF FG (INVE HG) (INVE EH) ;
         S3 = DALL AB BF (INVE EF) (INVE AE) ; S4 = DALL (INVE DC) DH HG (INVE CG) ;
         S5 = DALL AE EH (INVE DH) (INVE AD) ; S6 = DALL BC CG (INVE FG) (INVE BF) ;",
        arcs = arcs(turns),
    )
}

/// The four arcs of a ring, a quarter turn at a time.
fn arcs(turns: usize) -> String {
    let mut out = String::new();
    for (name, from, to, centre) in
        [("AD", "A", "D", "O"), ("BC", "B", "C", "O"), ("EH", "E", "H", "Z"), ("FG", "F", "G", "Z")]
    {
        let mut previous = from.to_owned();
        let mut parts = Vec::new();
        for k in 1..=turns {
            let next = if k == turns { to.to_owned() } else { format!("{from}{k}") };
            if k < turns {
                out += &format!("{next} = {from} TOUR {}. O Z ; ", 90 * k);
            }
            parts.push(format!("(CERC 1 {previous} {centre} {next})"));
            previous = next;
        }
        out += &format!("{name} = {} ; ", parts.join(" ET "));
    }
    out
}

#[test]
fn pave_takes_rings_that_do_not_overlap() {
    for elem in ["QUA4", "QUA8"] {
        for turns in [1, 3, 4] {
            for cells in [(1, 1), (3, 3)] {
                let r = ok(&format!(
                    "{} V = PAVE S1 S2 S3 S4 S5 S6 ; M = MESU V 'VOLU' ; N = NBEL V ;",
                    ring(elem, turns, cells)
                ));
                assert_eq!(r.int("N"), (turns * cells.0 * cells.1) as i64, "{elem} {turns}");
                assert!(r.real("M") > 1.4 * turns as f64, "{elem} {turns}");
            }
        }
    }
}

#[test]
fn pave_refuses_a_ring_that_covers_itself() {
    for elem in ["QUA4", "QUA8"] {
        for turns in [5, 6, 8] {
            for cells in [(1, 1), (3, 3)] {
                let program = format!("{} V = PAVE S1 S2 S3 S4 S5 S6 ;", ring(elem, turns, cells));
                let e = fails(&program, Mesh);
                assert!(e.to_string().contains("recouvrent"), "{elem} {turns} {e}");
            }
        }
    }
}

#[test]
fn pave_takes_a_twisted_box() {
    // The top square turned by 40 degrees.
    let top = ["0.409 -0.233 3.", "1.233 0.409 3.", "0.591 1.233 3.", "-0.233 0.591 3."];
    for elem in ["QUA4", "QUA8"] {
        let r = ok(&format!(
            "{} V = PAVE S1 S2 S3 S4 S5 S6 ; N = NBEL V ;",
            hexahedron(elem, top, (3, 3, 3))
                .replace("C = 1. 2. 0. ; D = 0. 2. 0.", "C = 1. 1. 0. ; D = 0. 1. 0.")
        ));
        assert_eq!(r.int("N"), 27, "{elem}");
    }
}
