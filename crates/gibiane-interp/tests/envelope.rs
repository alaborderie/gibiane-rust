//! `VOLU` of one closed surface and `SURF` in whole programs: areas, volumes,
//! envelopes and uniform stress states worked out here.

mod common;

use common::{Scalars, close, fails, ok};
use gibiane_core::ErrorKind;

/// An L of three unit squares, swept up to `z = 2`: volume 6, boundary area 22.
/// `E` is its envelope, in triangles or quadrangles as `skin` says.
fn l_block(skin: &str, origin: &str) -> String {
    let (flat, swept) = match skin {
        "TRI3" => ("TRI3", "PRI6"),
        "QUA4" => ("QUA4", "CUB8"),
        "TRI6" => ("TRI6", "TE10"),
        other => panic!("{other}"),
    };
    // The envelope of a swept TRI6 is quadratic only if the sweep is.
    let solid = if skin == "TRI6" {
        "OPTI ELEM TE10 ; V = S VOLU 2 TRAN (0. 0. 2.) ;".to_owned()
    } else {
        format!("OPTI ELEM {swept} ; V = S VOLU 2 TRAN (0. 0. 2.) ;")
    };
    let line = if skin == "TRI6" { "SEG3" } else { "SEG2" };
    let surface = match flat {
        "QUA4" => "S = ((DROI 2 A B) TRAN 1 (0. 1. 0.)) ET ((DROI 1 A F) TRAN 1 (0. 1. 0.)) ;".to_owned(),
        _ => format!(
            "OPTI ELEM {line} ; L = (DROI 2 A B) ET (DROI 1 B C) ET (DROI 1 C D) ET (DROI 1 D G)
             ET (DROI 1 G H) ET (DROI 2 H A) ; OPTI ELEM {flat} ; S = SURF L 'PLAN' ;"
        ),
    };
    let points = match flat {
        // Two patches sharing the edge x = 0 .. 1 at y = 1.
        "QUA4" => {
            "A = 0. 0. 0. ; B = 2. 0. 0. ; F = 0. 1. 0. ; H0 = 1. 1. 0. ;
                   S1 = (DROI 2 A B) TRAN 1 (0. 1. 0.) ; S2 = (DROI 1 F H0) TRAN 1 (0. 1. 0.) ;
                   S = S1 ET S2 ; ELIM 1.E-6 S ;"
        }
        _ => "A = 0. 0. 0. ; B = 2. 0. 0. ; C = 2. 1. 0. ; D = 1. 1. 0. ; G = 1. 2. 0. ; H = 0. 2. 0. ;",
    };
    let surface = if flat == "QUA4" { String::new() } else { surface };
    // The sides of swept triangles are quadrangles.
    let envelope = if skin == "TRI3" { "CHAN TRI3 (ENVE V)" } else { "ENVE V" };
    format!(
        "OPTI DIME 3 ELEM {flat} ; {points} {surface} {solid} E = {envelope} ; ELIM 1.E-6 E ;
         {origin}"
    )
}

/// Uniform tension of 100 MPa-like units along z on a filled L block, held so that
/// the exact displacement is linear: the errors on it and on the stresses.
const PATCH: &str = "MO = MODE W MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 100. NU 0.25 ;
    X0 = COOR 1 O ; Y0 = COOR 2 O ; Z0 = COOR 3 O ;
    BAS = POIN W PLAN O (O PLUS (1. 0. 0.)) (O PLUS (0. 1. 0.)) 1.E-5 ;
    HAUT = POIN W PLAN (O PLUS (0. 0. 2.)) (O PLUS (1. 0. 2.)) (O PLUS (0. 1. 2.)) 1.E-5 ;
    WEST = POIN W PLAN O (O PLUS (0. 1. 0.)) (O PLUS (0. 0. 1.)) 1.E-5 ;
    SUD = POIN W PLAN O (O PLUS (1. 0. 0.)) (O PLUS (0. 0. 1.)) 1.E-5 ;
    CB = BLOQ UZ BAS ; CH = BLOQ UZ HAUT ; CX = BLOQ UX WEST ; CY = BLOQ UY SUD ;
    U = RESO ((RIGI MO MA) ET CB ET CH ET CX ET CY) (DEPI CH 0.02) ;
    SG = SIGM MO MA U ;
    EZ = MAXI ((EXCO U UZ) - (0.01 * ((COOR 3 W) - Z0))) ABS ;
    EX = MAXI ((EXCO U UX) + (0.0025 * ((COOR 1 W) - X0))) ABS ;
    EY = MAXI ((EXCO U UY) + (0.0025 * ((COOR 2 W) - Y0))) ABS ;
    SZ = MAXI ((EXCO SG SMZZ) - 1.) ABS ; SX = MAXI (EXCO SG SMXX) ABS ; SY = MAXI (EXCO SG SMYY) ABS ;
    SS = MAXI (EXCO SG SMXY) ABS ; R = MAXI (EXCO (RESU (REAC CH U)) FZ) ;";

#[track_caller]
fn patch_holds(r: &gibiane_interp::Report, tol: f64) {
    for name in ["EZ", "EX", "EY"] {
        assert!(r.real(name) < 0.02 * tol, "{name} = {:e}", r.real(name));
    }
    for name in ["SZ", "SX", "SY", "SS"] {
        assert!(r.real(name) < tol, "{name} = {:e}", r.real(name));
    }
    // Stress times the area of the L.
    close(r.real("R"), 3.0, tol);
}

#[test]
fn a_filled_envelope_keeps_its_boundary_and_carries_uniform_stress() {
    for (skin, elem) in [("TRI3", "TET4"), ("QUA4", "TET4"), ("TRI3", "TE10"), ("TRI6", "TE10")] {
        let r = ok(&format!(
            "{} O = 0. 0. 0. ; OPTI ELEM {elem} ; W = VOLU E ; T = EXTR (ELEM W TYPE) 1 ;
             MW = MESU W ; ME = MESU E 'VOLU' ; F = ENVE W ; MF = MESU F ; MS = MESU E ;
             NE = NBEL E ; NF = NBEL F ; NP = NBNO E ; NQ = NBNO (E ET F) ; NB = NBNO F ;
             {PATCH}",
            l_block(skin, "")
        ));
        assert_eq!(r.word("T"), elem, "{skin}");
        for name in ["MW", "ME"] {
            close(r.real(name), 6.0, 1e-12);
        }
        close(r.real("MF"), 22.0, 1e-12);
        close(r.real("MS"), 22.0, 1e-12);
        let triangles = if skin == "QUA4" { 2 * r.int("NE") } else { r.int("NE") };
        assert_eq!(r.int("NF"), triangles, "{skin} {elem}");
        if skin == "TRI3" && elem == "TET4" || skin == "TRI6" {
            // The boundary stands on the nodes of the surface.
            assert_eq!((r.int("NB"), r.int("NQ")), (r.int("NP"), r.int("NP")), "{skin}");
        }
        patch_holds(&r, 1e-10);
    }
}

/// The filled L block also carries `DIFFUSION`: held at 0 and 1 on its two ends,
/// the concentration is `z / 2` and the flux `KD` times the gradient times the area.
#[test]
fn a_filled_envelope_carries_steady_diffusion() {
    for elem in ["TET4", "TE10"] {
        let r = ok(&format!(
            "{} O = 0. 0. 0. ; OPTI ELEM {elem} ; W = VOLU E ;
             MO = MODE W DIFFUSION ; MA = MATE MO KD 2. ;
             BAS = POIN W PLAN O (O PLUS (1. 0. 0.)) (O PLUS (0. 1. 0.)) 1.E-5 ;
             HAUT = POIN W PLAN (O PLUS (0. 0. 2.)) (O PLUS (1. 0. 2.)) (O PLUS (0. 1. 2.)) 1.E-5 ;
             CB = BLOQ 'CO' BAS ; CH = BLOQ 'CO' HAUT ;
             C = RESO ((COND MO MA) ET CB ET CH) (DEPI CH 1.) ;
             EC = MAXI ((EXCO C 'CO') - (0.5 * (COOR 3 W))) ABS ;
             Q = MAXI (EXCO (RESU (REAC CH C)) 'QCO') ;",
            l_block("TRI3", "")
        ));
        assert!(r.real("EC") < 1e-10, "{elem}: {:e}", r.real("EC"));
        close(r.real("Q"), 3.0, 1e-10);
    }
}

#[test]
fn filling_does_not_depend_on_where_the_envelope_is() {
    for shift in ["(1000000. 0. 0.)", "(-1000000. 2000000. 3000000.)"] {
        let r = ok(&format!(
            "{} DEPL E PLUS {shift} ; O = (0. 0. 0.) PLUS {shift} ; OPTI ELEM TET4 ; W = VOLU E ;
             MW = MESU W ; F = ENVE W ; MF = MESU F ; {PATCH}",
            l_block("TRI3", "")
        ));
        close(r.real("MW"), 6.0, 1e-9);
        close(r.real("MF"), 22.0, 1e-9);
        patch_holds(&r, 1e-6);
    }
}

/// A U and a square tube: neither has a point that sees all of its faces.
#[test]
fn envelopes_without_a_kernel_are_filled() {
    let cube = |n: &str, at: &str| {
        format!(
            "OPTI ELEM QUA4 ; {n} = ((DROI 2 {at} ({at} PLUS (1. 0. 0.))) TRAN 2 (0. 1. 0.)) ;
             OPTI ELEM CUB8 ; V{n} = {n} VOLU 2 TRAN (0. 0. 1.) ; "
        )
    };
    let ring = [(0, 0), (1, 0), (2, 0), (0, 1), (2, 1), (0, 2), (1, 2), (2, 2)];
    for (cells, volume, area) in [(&ring[..5], 5.0, 22.0), (&ring[..], 8.0, 32.0)] {
        let mut source = "OPTI DIME 3 ELEM QUA4 ; ".to_owned();
        for (k, (i, j)) in cells.iter().enumerate() {
            source += &format!("P{k} = {i}. {j}. 0. ; {}", cube(&format!("S{k}"), &format!("P{k}")));
        }
        let union: Vec<String> = (0..cells.len()).map(|k| format!("VS{k}")).collect();
        let r = ok(&format!(
            "{source} V = {} ; ELIM 1.E-6 V ; E = ENVE V ; OPTI ELEM TET4 ; W = VOLU E ;
             MW = MESU W ; MF = MESU (ENVE W) ; NF = NBEL (ENVE W) ; NE = NBEL E ;",
            union.join(" ET ")
        ));
        close(r.real("MW"), volume, 1e-12);
        close(r.real("MF"), area, 1e-12);
        assert_eq!(r.int("NF"), 2 * r.int("NE"));
    }
}

/// A disc meshed by `SURF` on arcs and swept: the curved envelope gives TE10 whose
/// volume is that of the swept quadratic prism, not of its chords.
#[test]
fn a_curved_envelope_gives_curved_te10() {
    let r = ok("OPTI DIME 3 ELEM SEG3 ; O = 0. 0. 0. ; A = 1. 0. 0. ; B = 0. 1. 0. ;
        C = -1. 0. 0. ; D = 0. -1. 0. ;
        L = (CERC 3 A O B) ET (CERC 3 B O C) ET (CERC 3 C O D) ET (CERC 3 D O A) ;
        OPTI ELEM TRI6 ; S = SURF L 'PLAN' ; OPTI ELEM TE10 ; V = S VOLU 2 TRAN (0. 0. 1.) ;
        E = ENVE V ; W = VOLU E ; MW = MESU W ; MV = MESU V ; MF = MESU (ENVE W) ; MS = MESU E ;
        T = EXTR (ELEM W TYPE) 1 ;");
    assert_eq!(r.word("T"), "TE10");
    close(r.real("MW"), r.real("MV"), 1e-12);
    close(r.real("MF"), r.real("MS"), 1e-12);
    assert!((r.real("MW") - std::f64::consts::PI).abs() < 1e-2, "{}", r.real("MW"));
}

/// The unit cube of quadrangles.
const CUBE: &str = "OPTI DIME 3 ELEM QUA4 ; A = 0. 0. 0. ; B = 1. 0. 0. ;
    OPTI ELEM CUB8 ; V = ((DROI 1 A B) TRAN 1 (0. 1. 0.)) VOLU 1 TRAN (0. 0. 1.) ; E = ENVE V ;";

#[track_caller]
fn refused(source: &str, kind: ErrorKind, words: &str) {
    let e = fails(source, kind).to_string();
    assert!(e.contains(words), "{e}\n--- in ---\n{source}");
}

#[test]
fn volu_of_one_surface_takes_its_keyword_and_both_word_orders() {
    for call in ["W = VOLU E", "W = E VOLU", "W = VOLU E 'VERB'", "W = E VOLU VERB", "W = VOLU 'VERB' E"] {
        let r = ok(&format!("{CUBE} OPTI ELEM TET4 ; {call} ; M = MESU W ; N = NBNO W ;"));
        close(r.real("M"), 1.0, 1e-12);
        assert_eq!(r.int("N"), 8);
    }
    // With the surface element still current, and as the operand of the next operator.
    let r = ok(&format!("{CUBE} OPTI ELEM QUA4 ; M = MESU (VOLU E) ;"));
    close(r.real("M"), 1.0, 1e-12);
}

#[test]
fn volu_of_one_surface_refuses_what_it_cannot_do() {
    let unsupported = ErrorKind::Unsupported;
    for elem in ["CUB8", "PRI6", "PYR5", "CU20"] {
        refused(&format!("{CUBE} OPTI ELEM {elem} ; W = VOLU E ;"), unsupported, "OPTI ELEM TET4 ou TE10");
    }
    let tet = format!("{CUBE} OPTI ELEM TET4 ;");
    for (call, words) in [
        ("VOLU E 'TET4'", "VOLU 'TET4'"),
        ("VOLU 'TE10' E", "VOLU 'TE10'"),
        ("VOLU E 2", "epaisseur"),
        ("VOLU E 0.5 A", "epaisseur"),
        ("VOLU E 'DINI' 0.1", "VOLU"),
        ("VOLU E 'GENE'", "GENE"),
    ] {
        refused(&format!("{tet} W = {call} ;"), unsupported, words);
    }
    refused(
        &format!("{CUBE} O = (DROI 1 A B) TRAN 1 (0. 1. 0.) ; OPTI ELEM TET4 ; W = VOLU O ;"),
        ErrorKind::Mesh,
        "pas fermee",
    );
    refused(&format!("{tet} W = VOLU V ;"), ErrorKind::Mesh, "surface");
    refused(
        &format!("{CUBE} E2 = E PLUS (3. 0. 0.) ; OPTI ELEM TET4 ; W = VOLU (E ET E2) ;"),
        unsupported,
        "plusieurs morceaux",
    );
    refused(
        &format!("{CUBE} E2 = E PLUS (0.5 0.5 0.5) ; OPTI ELEM TET4 ; W = VOLU (E ET E2) ;"),
        ErrorKind::Mesh,
        "recoupe",
    );
    let quadratic = l_block("TRI6", "");
    refused(&format!("{quadratic} OPTI ELEM TET4 ; W = VOLU E ;"), ErrorKind::Operand, "CHAN");
    refused(
        "OPTI DIME 2 ELEM TRI3 ; A = 0. 0. ; B = 1. 0. ; C = 0. 1. ;
         S = SURF ((DROI 1 A B) ET (DROI 1 B C) ET (DROI 1 C A)) ; OPTI ELEM TET4 ; W = VOLU S ;",
        ErrorKind::Operand,
        "DIME 3",
    );
}

/// Points of an L in the plane `z = x / 2 + y / 4`, tilted in space.
const TILTED: &str = "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 2. 0. 1. ; C = 2. 1. 1.25 ;
    D = 1. 1. 0.75 ; G = 1. 2. 1. ; H = 0. 2. 0.5 ;
    L = (DROI 4 A B) ET (DROI 2 B C) ET (DROI 2 C D) ET (DROI 2 D G) ET (DROI 2 G H) ET (DROI 4 H A) ;";

#[test]
fn surf_fills_a_non_convex_contour_exactly() {
    // The L projects onto an area of 3, which the tilt stretches.
    let area = 3.0 * (1.0f64 + 0.25 + 0.0625).sqrt();
    for elem in ["TRI3", "TRI6", "QUA4", "QUA8"] {
        let r = ok(&format!(
            "{TILTED} OPTI ELEM {elem} ; S = SURF L 'PLAN' ; M = MESU S ; K = CONT S ; LK = MESU K ;
             LL = MESU L ; NL = NBEL L ; NK = NBEL K ; T = EXTR (ELEM S TYPE) 1 ;"
        ));
        close(r.real("M"), area, 1e-12);
        // The boundary of the surface is the contour.
        close(r.real("LK"), r.real("LL"), 1e-12);
        assert_eq!(r.int("NK"), r.int("NL"));
        assert_eq!(r.word("T"), if elem.ends_with('4') || elem == "TRI3" { "TRI3" } else { "TRI6" });
    }
    // A five pointed star, far from the origin.
    let mut star = "OPTI DIME 2 ELEM SEG2 ; ".to_owned();
    for i in 0..10 {
        let (r, a) = (if i % 2 == 0 { 2.0 } else { 0.8 }, i as f64 * std::f64::consts::PI / 5.0);
        star += &format!("P{i} = {:.15} {:.15} ; ", 1e6 + r * a.cos(), 1e6 + r * a.sin());
    }
    let sides: Vec<String> = (0..10).map(|i| format!("(DROI 3 P{i} P{})", (i + 1) % 10)).collect();
    let r = ok(&format!("{star} OPTI ELEM TRI3 ; S = SURF ({}) ; M = MESU S ;", sides.join(" ET ")));
    close(r.real("M"), 10.0 * 0.5 * 2.0 * 0.8 * (std::f64::consts::PI / 5.0).sin(), 1e-9);
}

#[test]
fn surf_carries_uniform_stress_on_a_non_convex_shape() {
    for elem in ["TRI3", "TRI6"] {
        // Plane stress with a linear displacement held on the whole boundary.
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; C = 2. 1. ; D = 1. 1. ; G = 1. 2. ; H = 0. 2. ;
             L = (DROI 4 A B) ET (DROI 2 B C) ET (DROI 2 C D) ET (DROI 2 D G) ET (DROI 2 G H) ET (DROI 4 H A) ;
             OPTI ELEM {elem} MODE PLAN CONT ; S = SURF L ;
             MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 100. NU 0.25 ;
             K = CHAN POI1 (CONT S) ; CK = BLOQ DEPL K ;
             UK = (NOMC UX (0.01 * (COOR 1 K))) ET (NOMC UY (0.02 * (COOR 2 K))) ;
             U = RESO ((RIGI MO MA) ET CK) (DEPI CK UK) ; SG = SIGM MO MA U ;
             NI = (NBNO S) - (NBNO K) ;
             EX = MAXI ((EXCO U UX) - (0.01 * (COOR 1 S))) ABS ;
             EY = MAXI ((EXCO U UY) - (0.02 * (COOR 2 S))) ABS ;
             SX = MAXI ((EXCO SG SMXX) - 1.6) ABS ; SY = MAXI ((EXCO SG SMYY) - 2.4) ABS ;
             SS = MAXI (EXCO SG SMXY) ABS ;"
        ));
        assert!(r.int("NI") > 0, "no interior node, nothing is tested");
        for name in ["EX", "EY", "SX", "SY", "SS"] {
            assert!(r.real(name) < 1e-10, "{elem} {name} = {:e}", r.real(name));
        }
    }
}

#[test]
fn surf_refuses_what_it_cannot_do() {
    let head = "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 3. 0. 0. ; C = 3. 3. 0. ; D = 0. 3. 0. ;
        L = (DROI 3 A B) ET (DROI 3 B C) ET (DROI 3 C D) ET (DROI 3 D A) ; OPTI ELEM TRI3 ;";
    let open = "M = (DROI 3 A B) ET (DROI 3 B C) ET (DROI 3 C D)";
    refused(&format!("{head} {open} ; S = SURF M ;"), ErrorKind::Mesh, "contour ferme");
    refused(
        &format!("{head} M = (DROI 1 A C) ET (DROI 1 C B) ET (DROI 1 B D) ET (DROI 1 D A) ; S = SURF M ;"),
        ErrorKind::Mesh,
        "SURF",
    );
    // A hole.
    refused(
        &format!(
            "{head} E = 1. 1. 0. ; F = 1. 2. 0. ; G = 2. 2. 0. ; H = 2. 1. 0. ;
             I = (DROI 1 E F) ET (DROI 1 F G) ET (DROI 1 G H) ET (DROI 1 H E) ; S = SURF (L ET I) ;"
        ),
        ErrorKind::Unsupported,
        "trous",
    );
    for keyword in
        ["'SPHERIQUE' A", "'CYLINDRIQUE' A B", "'CONIQUE' A B", "'TORIQUE' A B C", "'POLYNOME' 2 2 A B C D"]
    {
        refused(&format!("{head} S = SURF L {keyword} ;"), ErrorKind::Unsupported, "SURF '");
    }
    // The planeity criterion of the notice and a size field are not read.
    refused(&format!("{head} S = SURF L 'PLAN' 0.9 ;"), ErrorKind::Unsupported, "critere");
    refused(&format!("{head} F = MANU CHPO L 'H' 1. ; S = SURF F L ;"), ErrorKind::Unsupported, "CHPOINT");
    // Out of its plane.
    refused(
        &format!(
            "{head} E = 0. 3. 1. ; M = (DROI 1 A B) ET (DROI 1 B C) ET (DROI 1 C E) ET (DROI 1 E A) ; S = SURF M ;"
        ),
        ErrorKind::Unsupported,
        "non plan",
    );
}
