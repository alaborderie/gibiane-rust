//! TE10 and CU20 through whole programs, against closed forms written here.

mod common;

use common::*;
use gibiane_core::ErrorKind;

const QUADRATIC: [&str; 2] = ["CU20", "TE10"];

fn beam(elem: &str) -> String {
    format!(
        "OPTI DIME 3 ELEM {elem} ; A = 0. (-0.1) (-0.25) ; B = 4. (-0.1) (-0.25) ;
         S = (DROI 3 A B) TRAN 1 (0. 0.2 0.) ; V = S VOLU 2 TRAN (0. 0. 0.5) ;"
    )
}

/// Pure bending in space: `ux = -k x z`, `uy = nu k y z`,
/// `uz = k (x^2 + nu (z^2 - y^2)) / 2` gives `sxx = -E k z` and nothing else.
#[test]
fn quadratic_solids_hold_pure_bending() {
    let (e, nu, k) = (7e10, 0.33, 1e-3);
    for elem in QUADRATIC {
        let r = ok(&format!(
            "{} MO = MODE V MECANIQUE ELASTIQUE {elem} ; MA = MATE MO YOUN {e:E} NU {nu} RHO 10. ;
             CO = ENVE V ; X = COOR 1 CO ; Y = COOR 2 CO ; Z = COOR 3 CO ;
             UI = (NOMC UX (X * Z * (-1. * {k:E}))) + (NOMC UY (Y * Z * {:E})) +
                  (NOMC UZ ((X * X * {:E}) + (((Z * Z) - (Y * Y)) * {:E}))) ;
             C1 = BLOQ DEPL CO ; U = RESO ((RIGI MO MA) ET C1) (DEPI C1 UI) ; SG = SIGM MO MA U ;
             ZG = CHAN CHAM (COOR 3 V) MO RIGIDITE ; SX = EXCO SG SMXX SCAL ;
             ER = MAXI (SX + (ZG * {:E})) ABS ; SO = MAXI SG ABS SANS (MOTS SMXX) ;
             SN = CHAN CHPO MO SX ; TOP = EXTR SN SCAL (POIN V PROC (4. 0.1 0.25)) ;
             W = 0.5 * (INTG MO (SX * (EXCO (EPSI MO U) EPXX SCAL))) ;
             FB = BSIG MO SG ; RF = MAXI (RESU FB) ABS ; VOL = INTG MO ((SX * 0.) + 1.) ;
             G = BARY V ; GX = COOR 1 G ; GZ = COOR 3 G ;",
            beam(elem),
            nu * k,
            k / 2.0,
            nu * k / 2.0,
            e * k,
        ));
        let top = e * k * 0.25;
        assert!(r.real("ER") < 1e-9 * top, "{elem} {}", r.real("ER"));
        assert!(r.real("SO") < 1e-9 * top, "{elem} {}", r.real("SO"));
        assert!(r.real("RF") < 1e-9 * top, "{elem} {}", r.real("RF"));
        close(r.real("TOP"), -top, 1e-9);
        // E I k^2 L / 2
        close(r.real("W"), 0.5 * e * (0.2 * 0.125 / 12.0) * k * k * 4.0, 1e-9);
        close(r.real("VOL"), 0.4, 1e-12);
        close(r.real("GX"), 2.0, 1e-12);
        assert!(r.real("GZ").abs() < 1e-12);
    }
}

/// Slab heated in its volume between two faces at 20 degrees: the parabola
/// `T = 20 + q x (L - x) / 2k` is held exactly, and the supports drain `q V`.
#[test]
fn heated_slab_is_exact_at_the_nodes() {
    let (q, k, l) = (500.0, 15.0, 4.0);
    for elem in QUADRATIC {
        let r = ok(&format!(
            "{} MT = MODE V THERMIQUE {elem} ; MA = MATE MT 'K' {k} ;
             F0 = POIN V PLAN A (0. 1. 0.) (0. 0. 1.) 1.E-6 ; F1 = POIN V PLAN B (4. 1. 0.) (4. 0. 1.) 1.E-6 ;
             BL = BLOQ 'T' (F0 ET F1) ; F = SOUR MT {q} V ;
             TT = RESO ((COND MT MA) ET BL) (F ET (DEPI BL 20.)) ;
             X = COOR 1 V ; ER = MAXI ((EXCO TT T) - 20. - (X * ((-1. * X) + {l}) * {:E})) ABS ;
             QS = MAXI (EXCO (RESU F) Q) ; QR = MAXI (EXCO (RESU (REAC BL TT)) Q) ;",
            beam(elem),
            q / (2.0 * k),
        ));
        assert!(r.real("ER") < 1e-9, "{elem} {}", r.real("ER"));
        close(r.real("QS"), q * 0.4, 1e-12);
        close(r.real("QR"), -q * 0.4, 1e-10);
    }
}

/// Quarter of a thick cylinder, curved elements: Lame under internal pressure
/// in plane strain, and the logarithmic temperature.
#[test]
fn quarter_cylinder_with_curved_elements() {
    let (a, b, h, e, nu, p) = (1.0f64, 2.0f64, 0.2, 2e11, 0.3, 1e8);
    for elem in QUADRATIC {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM {elem} ; A = {a} 0. 0. ; B = {b} 0. 0. ; O = 0. 0. 0. ; O1 = 0. 0. 1. ;
             S = (DROI 6 A B) TRAN 1 (0. 0. {h}) ; V = S VOLU 6 'ROTA' 90. O O1 ;
             MO = MODE V MECANIQUE ELASTIQUE ; MA = MATE MO YOUN {e:E} NU {nu} ;
             VO = INTG MO (MANU CHPO V 'SCAL' 1. NATURE DIFFUS) ;
             EN = ENVE V ; R2 = ((COOR 1 V) ** 2) + ((COOR 2 V) ** 2) ;
             IN = EN ELEM APPU STRI (R2 POIN 'INFE' 1.000001) ; EX = R2 POIN 'SUPE' 3.99999 ;
             CL = (BLOQ UZ V) ET (BLOQ UY S) ET (BLOQ UX (POIN V PLAN O (0. 1. 0.) O1 1.E-6)) ;
             F = PRES MASS MO MA {p:E} IN ; U = RESO ((RIGI MO MA) ET CL) F ;
             UA = EXTR U UX A ; UB = EXTR U UX B ;
             SN = CHAN CHPO MO (SIGM MO MA U) ; SA = EXTR SN SMYY A ; SR = EXTR SN SMXX A ;
             FX = MAXI (EXCO (RESU F) FX) ;
             MT = MODE V THERMIQUE ; B0 = BLOQ 'T' (IN CHAN POI1) ; B1 = BLOQ 'T' EX ;
             TT = RESO ((COND MT (MATE MT 'K' 15.)) ET B0 ET B1) ((DEPI B0 100.) ET (DEPI B1 0.)) ;
             M = POIN V PROC (1.5 0. 0.) ; TM = EXTR TT T M ; RM = COOR 1 M ;
             QA = MAXI (EXCO (RESU (REAC B0 TT)) Q) ;",
        ));
        let c = p * a * a / (b * b - a * a);
        let ur = |r: f64| (1.0 + nu) / e * c * ((1.0 - 2.0 * nu) * r + b * b / r);
        close(r.real("VO"), std::f64::consts::PI * (b * b - a * a) * h / 4.0, 1e-4);
        close(r.real("FX"), p * a * h, 1e-4);
        close(r.real("UA"), ur(a), 1e-3);
        close(r.real("UB"), ur(b), 1e-3);
        close(r.real("SA"), c * (1.0 + b * b / (a * a)), 3e-2);
        close(r.real("SR"), -p, 5e-2);
        close(r.real("RM"), 1.5, 1e-12);
        close(r.real("TM"), 100.0 * (b / 1.5).ln() / (b / a).ln(), 1e-3);
        close(r.real("QA"), 15.0 * 100.0 * std::f64::consts::FRAC_PI_2 * h / (b / a).ln(), 1e-3);
    }
}

/// Two blocks meshed apart and merged behave as one, whatever side is turned.
#[test]
fn adjacent_blocks_transmit_forces() {
    for elem in QUADRATIC {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM {elem} ; A = 0. 0. 0. ; B = 1. 0. 0. ; S = (DROI 2 A B) TRAN 2 (0. 1. 0.) ;
             V1 = S VOLU 1 TRAN (0. 0. 1.) ; V2 = INVE (V1 PLUS (0. 0. 1.)) ;
             N1 = NBNO V1 ; ELIM 1.E-6 (V1 ET V2) ; V = V1 ET V2 ; N = NBNO V ; F = NBNO S ;
             NE = NBEL (ENVE (ORIE V)) ;
             MO = MODE V MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 200. NU 0.3 RHO 3. ;
             H = POIN V PLAN (0. 0. 2.) (1. 0. 2.) (0. 1. 2.) 1.E-6 ;
             C0 = BLOQ UZ S ; CX = BLOQ UX (POIN V PLAN A (0. 1. 0.) (0. 0. 1.) 1.E-6) ;
             CY = BLOQ UY (POIN V PLAN A B (0. 0. 1.) 1.E-6) ; CH = BLOQ UZ H ;
             U = RESO ((RIGI MO MA) ET C0 ET CX ET CY ET CH) (DEPI CH 0.02) ;
             ER = MAXI ((EXCO U UZ) - (0.01 * (COOR 3 V))) ABS ; R = MAXI (EXCO (RESU (REAC CH U)) FZ) ;"
        ));
        assert_eq!(r.int("N"), 2 * r.int("N1") - r.int("F"));
        assert_eq!(r.int("NE"), if elem == "CU20" { 24 } else { 48 });
        assert!(r.real("ER") < 1e-14, "{elem}");
        close(r.real("R"), 200.0 * 0.01, 1e-10);
    }
}

/// Uniaxial plasticity hardening by `H` per unit of plastic strain, hence with the
/// tangent modulus `E H / (E + H)`; and
/// the modulus of an orthotropic block along its third axis.
#[test]
fn quadratic_solids_in_plasticity_and_orthotropy() {
    let (e, h, sy, d) = (2e11, 2e10, 2e8, 4e-3);
    for elem in QUADRATIC {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM {elem} ; A = 0. 0. 0. ; B = 1. 0. 0. ; S = (DROI 1 A B) TRAN 1 (0. 1. 0.) ;
             V = S VOLU 1 TRAN (0. 0. 1.) ; HAUT = POIN V PLAN (0. 0. 1.) (1. 0. 1.) (0. 1. 1.) 1.E-6 ;
             CX = BLOQ UX (POIN V PLAN A (0. 1. 0.) (0. 0. 1.) 1.E-6) ; CY = BLOQ UY (POIN V PLAN A B (0. 0. 1.) 1.E-6) ;
             C0 = BLOQ UZ S ; CH = BLOQ UZ HAUT ;
             MO = MODE V MECANIQUE ELASTIQUE PLASTIQUE ISOTROPE ; MA = MATE MO YOUN {e:E} NU 0.3 SIGY {sy:E} H {h:E} ;
             CC = CHAR 'DIMP' (DEPI CH {d:E}) (EVOL MANU (PROG 0. 1.) (PROG 0. 1.)) ;
             T = TABL ; T . MODELE = MO ; T . CARACTERISTIQUES = MA ; T . BLOCAGES_MECANIQUES = CX ET CY ET C0 ET CH ;
             T . CHARGEMENT = CC ; T . TEMPS_CALCULES = PROG 0. 0.25 0.5 0.75 1. ; PASAPAS T ;
             SG = T . CONTRAINTES . 4 ; SZ = MAXI (EXCO SG SMZZ) ; SN = MINI (EXCO SG SMZZ) ;
             MB = MODE V MECANIQUE ELASTIQUE ORTHOTROPE ;
             MC = MATE MB YG1 100. YG2 200. YG3 400. NU12 0.1 NU23 0.1 NU13 0.1 G12 50. G23 50. G13 50. ;
             UO = RESO ((RIGI MB MC) ET CX ET CY ET C0 ET CH) (DEPI CH 0.01) ;
             SO = MAXI (EXCO (SIGM MB MC UO) SMZZ) ;"
        ));
        let expected = sy + e * h / (e + h) * (d - sy / e);
        close(r.real("SZ"), expected, 1e-6);
        close(r.real("SN"), expected, 1e-6);
        close(r.real("SO"), 4.0, 1e-10);
    }
}

/// Two blocks stacked along z, one raised to quadratic before the other. The
/// heat and the traction cross their interface as if both were raised at once.
#[test]
fn blocks_raised_one_after_the_other_stay_joined() {
    for (face, solid) in [("QUA4", "CUB8"), ("TRI3", "TET4")] {
        for mixed in ["Q1 ET V2", "V2 ET Q1", "V1 ET Q2", "Q2 ET V1"] {
            let r = ok(&format!(
                "OPTI DIME 3 ELEM {face} ; A = 0. 0. 0. ; B = 1. 0. 0. ; S = (DROI 2 A B) TRAN 2 (0. 1. 0.) ;
                 OPTI ELEM {solid} ; V1 = S VOLU 1 TRAN (0. 0. 1.) ;
             V2 = V1 SYME PLAN (0. 0. 1.) (1. 0. 1.) (0. 1. 1.) ; ELIM 1.E-6 (V1 ET V2) ;
                 Q1 = CHAN QUAD V1 ; Q2 = CHAN QUAD V2 ; V = CHAN QUAD ({mixed}) ; W = CHAN QUAD (V1 ET V2) ;
                 N = NBNO V ; NW = NBNO W ; F = NBEL (ENVE V) ; FW = NBEL (ENVE W) ;
                 BAS = POIN V PLAN A B (0. 1. 0.) 1.E-6 ;
                 HAUT = POIN V PLAN (0. 0. 2.) (1. 0. 2.) (0. 1. 2.) 1.E-6 ;
                 MT = MODE V THERMIQUE ; C0 = BLOQ 'T' BAS ; C1 = BLOQ 'T' HAUT ;
                 T1 = RESO ((COND MT (MATE MT 'K' 1.)) ET C0 ET C1) ((DEPI C0 0.) ET (DEPI C1 2.)) ;
                 ET1 = MAXI ((EXCO T1 T) - (COOR 3 V)) ABS ; FLUX = MAXI (EXCO (RESU (REAC C1 T1)) Q) ;
                 MO = MODE V MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 200. NU 0.3 ;
                 CX = BLOQ UX (POIN V PLAN A (0. 1. 0.) (0. 0. 1.) 1.E-6) ;
                 CY = BLOQ UY (POIN V PLAN A B (0. 0. 1.) 1.E-6) ; CB = BLOQ UZ BAS ; CH = BLOQ UZ HAUT ;
                 U = RESO ((RIGI MO MA) ET CX ET CY ET CB ET CH) (DEPI CH 0.02) ;
                 EU = MAXI ((EXCO U UZ) - (0.01 * (COOR 3 V))) ABS ; R = MAXI (EXCO (RESU (REAC CH U)) FZ) ;"
            ));
            assert_eq!((r.int("N"), r.int("F")), (r.int("NW"), r.int("FW")), "{solid} {mixed}");
            assert!(r.real("ET1") < 1e-12 && r.real("EU") < 1e-14, "{solid} {mixed}");
            close(r.real("FLUX"), 1.0, 1e-10);
            close(r.real("R"), 2.0, 1e-10);
        }
        // Both raised apart: a slit that only the user may close.
        let slit = format!(
            "OPTI DIME 3 ELEM {face} ; A = 0. 0. 0. ; B = 1. 0. 0. ; S = (DROI 1 A B) TRAN 1 (0. 1. 0.) ;
             OPTI ELEM {solid} ; V1 = S VOLU 1 TRAN (0. 0. 1.) ;
             V2 = V1 SYME PLAN (0. 0. 1.) (1. 0. 1.) (0. 1. 1.) ; ELIM 1.E-6 (V1 ET V2) ;
             Q = (CHAN QUAD V1) ET (CHAN QUAD V2) ;"
        );
        let error = fails(&format!("{slit} V = CHAN QUAD (Q ET V2) ;"), ErrorKind::Mesh);
        assert!(error.to_string().contains("2 milieux"), "{error}");
        let r = ok(&format!(
            "{slit} ELIM 1.E-6 Q ; V = CHAN QUAD (Q ET V2) ; N = NBNO V ; W = NBNO (CHAN QUAD (V1 ET V2)) ;"
        ));
        assert_eq!(r.int("N"), r.int("W"));
    }
}

#[test]
fn names_and_limits_of_quadratic_solids() {
    let r = ok("OPTI DIME 3 ELEM TE10 ; E1 = VALE ELEM ; A = 0. 0. 0. ; B = 1. 0. 0. ;
         S = (DROI 1 A B) TRAN 1 (0. 1. 0.) ; V = S VOLU 1 TRAN (0. 0. 1.) ; T1 = EXTR (ELEM V TYPE) 1 ;
         W = CHAN LINE V ; T2 = EXTR (ELEM W TYPE) 1 ; X = CHAN QUAD W ; T3 = EXTR (ELEM X TYPE) 1 ;
         N = EXTR (NBEL V (MOTS TE10 CU20)) 1 ; T4 = EXTR (ELEM S TYPE) 1 ;");
    assert_eq!((r.word("E1"), r.word("T1"), r.word("T2"), r.word("T3")), ("TE10", "TE10", "TET4", "TE10"));
    assert_eq!((r.int("N"), r.word("T4")), (6, "TRI6"));
    let base = |elem: &str| {
        format!(
            "OPTI DIME 3 ELEM {elem} ; A = 0. 0. 0. ; B = 1. 0. 0. ; S = (DROI 1 A B) TRAN 1 (0. 1. 0.) ;"
        )
    };
    let sweep = "V = S VOLU 1 TRAN (0. 0. 1.) ;";
    for (source, kind, word) in [
        ("OPTI DIME 3 ELEM TET10 ;".to_owned(), ErrorKind::Unsupported, "TE10"),
        ("OPTI DIME 3 ELEM CUB20 ;".to_owned(), ErrorKind::Unsupported, "CU20"),
        ("OPTI DIME 3 ; M = MANU TE10 (0. 0. 0.) ;".to_owned(), ErrorKind::Operand, "10 noeud"),
        (
            format!("{} {sweep} MO = MODE V MECANIQUE ELASTIQUE ;", base("TRI6")),
            ErrorKind::Unsupported,
            "pas d'element fini sur PR15",
        ),
        (format!("{} OPTI ELEM TE10 ; {sweep}", base("QUA8")), ErrorKind::Unsupported, "TRI6"),
        (format!("{} OPTI ELEM CU20 ; {sweep}", base("QUA4")), ErrorKind::Operand, "lineaire"),
        (format!("{} OPTI ELEM CUB8 ; {sweep}", base("QUA8")), ErrorKind::Operand, "quadratique"),
        (
            format!("{} {sweep} MO = MODE V MECANIQUE ELASTIQUE CUB8 ;", base("CU20")),
            ErrorKind::Model,
            "CU20",
        ),
    ] {
        let error = fails(&source, kind);
        assert!(error.to_string().contains(word), "{error}");
    }
    // A contour of SEG2 is filled with TRI6, like OPTI ELEM TRI6 does.
    let r = ok("OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 0. 0. ; C = 0. 1. 0. ;
         L = (DROI 2 A B) ET (DROI 2 B C) ET (DROI 2 C A) ; OPTI ELEM TE10 ; S = SURF L PLAN ;
         V = S VOLU 1 TRAN (0. 0. 1.) ; T = EXTR (ELEM V TYPE) 1 ;
         MO = MODE V THERMIQUE ; X = INTG MO (MANU CHPO V 'SCAL' 1. NATURE DIFFUS) ;");
    assert_eq!(r.word("T"), "TE10");
    close(r.real("X"), 0.5, 1e-12);
}
