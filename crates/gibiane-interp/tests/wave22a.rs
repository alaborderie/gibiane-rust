//! Wave 22-A: `MODE ... 'BBAR'` and `COMP`. The element itself is checked in
//! `crates/gibiane-fem/tests/bbar.rs`; here whole parts against closed forms, the
//! words of `MODE`, the archive, and `COMP` against `PASAPAS`.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::ErrorKind::{Operand, Unsupported, Value};

/// Ratio of the end deflection of a beam in pure bending, in plane strain, to
/// `s L^2 (1 - NU^2) / (E h)` for an end traction `s 2 y / h`.
fn bending(elem: &str, word: &str, cells: usize, nu: f64) -> f64 {
    let mesh = if elem == "CUB8" {
        format!(
            "OPTI DIME 3 ELEM CUB8 ; A = 0. -0.5 0. ; B = 10. -0.5 0. ;
             S = (DROI {n} A B) TRAN {m} (0. 1. 0.) ; V = S VOLU TRAN 1 (0. 0. 1.) ;
             G = POIN V PLAN A (0. 0.5 0.) (0. 0. 1.) 1.E-6 ; O = POIN V DROI (0. 0. 0.) (0. 0. 1.) 1.E-6 ;
             D = ENVE V ; D = D ELEM APPUYE STRICT (POIN V PLAN B (10. 0.5 0.) (10. 0. 1.) 1.E-6) ;
             CZ = BLOQ UZ V ; ",
            n = 5 * cells / 2,
            m = cells
        )
    } else {
        format!(
            "OPTI DIME 2 ELEM {elem} MODE PLAN DEFO ; A = 0. -0.5 ; B = 10. -0.5 ;
             V = (DROI {n} A B) TRAN {m} (0. 1.) ; G = COTE 4 V ; D = COTE 2 V ; O = V POIN PROC (0. 0.) ;",
            n = 5 * cells / 2,
            m = cells
        )
    };
    let (held, far) = if elem == "CUB8" { ("ET CZ", "(10. 0. 0.)") } else { ("", "(10. 0.)") };
    ok(&format!(
        "{mesh} CL = (BLOQ UX G) ET (BLOQ UY O) {held} ; MO = MODE V MECANIQUE ELASTIQUE {word} ;
         MA = MATE MO YOUN 1000. NU {nu:?} ; P = NOMC 'SCAL' (-1. * (COOR 2 D)) ;
         U = RESO ((RIGI MO MA) ET CL) (PRES 'MASS' MO P D) ;
         W = ABS ((EXTR U UY (V POIN PROC {far})) / ((1. - ({nu:?} ** 2)) / 1000. * 50.)) ;"
    ))
    .real("W")
}

#[test]
fn nearly_incompressible_beams_bend() {
    for elem in ["QUA4", "CUB8"] {
        for nu in [0.4999, 0.49999] {
            let (standard, averaged) = (bending(elem, "", 8, nu), bending(elem, "'BBAR'", 8, nu));
            println!("{elem} NU {nu}: standard {standard:.5}, BBAR {averaged:.5}");
            assert!(standard < 0.1, "{elem} {nu}: {standard}");
            assert!((averaged - 1.0).abs() < 0.06, "{elem} {nu}: {averaged}");
        }
    }
    // What is left comes from the shear of the bilinear shape, and is of second order.
    let [a, b] = [8, 16].map(|n| 1.0 - bending("QUA4", "'BBAR'", n, 0.4999));
    assert!((3.5..4.5).contains(&(a / b)), "{a} {b}");
    // One dilatation per element cannot follow the pressure of bending, linear across
    // the beam: quadratic elements are too soft by a term of the same order.
    let [a, b] = [4, 8].map(|n| bending("QUA8", "ICQ8", n, 0.4999) - 1.0);
    println!("QUA8: {a:.5} {b:.5}");
    assert!(a < 0.06 && (3.5..4.5).contains(&(a / b)), "{a} {b}");
}

/// Thick cylinder held along its axis: `UR = (1 + NU) / E p a^2 / (b^2 - a^2)
/// ((1 - 2 NU) r + b^2 / r)`.
#[test]
fn a_thick_cylinder_follows_lame() {
    let error = |elem: &str, word: &str, cells: usize, nu: f64| {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM {elem} MODE AXIS ; L = DROI {cells} (1. 0.) (2. 0.) ; V = L TRAN 1 (0. 0.2) ;
             MO = MODE V MECANIQUE ELASTIQUE {word} ; MA = MATE MO YOUN 1000. NU {nu:?} ;
             U = RESO ((RIGI MO MA) ET (BLOQ UZ V)) (PRES 'MASS' MO 1. (COTE 4 V)) ;
             R = COOR 1 V ; W = (1. + {nu:?}) / 1000. / 3. * (((1. - (2. * {nu:?})) * R) + (4. / R)) ;
             D = (MAXI ABS ((NOMC 'SCAL' (EXCO U UR)) - W)) / (MAXI W) ;
             RG = CHAN 'CHAM' (NOMC 'SCAL' R) MO 'STRESSES' ;
             SG = NOMC 'SCAL' (EXCO (SIGM MO MA U) SMRR) ;
             DS = MAXI (ABS (SG - ((1. - (4. / (RG * RG))) / 3.))) ;"
        ));
        assert!(word.is_empty() || r.real("DS") < 0.05, "{elem} {nu}: {}", r.real("DS"));
        r.real("D")
    };
    for nu in [0.3, 0.4999, 0.49999] {
        for (elem, word, cells, most) in
            [("QUA4", "'BBAR'", 16, 2e-3), ("TRI6", "ICT6", 8, 2e-4), ("QUA8", "'BBAR'", 8, 2e-4)]
        {
            let gap = error(elem, word, cells, nu);
            println!("{elem} {word} NU {nu}: {gap:.3e}");
            assert!(gap < most, "{elem} {nu}: {gap}");
        }
        let gap = error("QUA4", "", 16, nu);
        println!("QUA4 standard NU {nu}: {gap:.3e}");
        assert!(nu == 0.3 || gap > 0.05, "{gap}");
    }
    let [a, b] = [16, 32].map(|n| error("QUA4", "'BBAR'", n, 0.49999));
    assert!((3.5..4.5).contains(&(a / b)), "{a} {b}");
}

/// A distorted patch under a uniform strain imposed on its contour.
#[test]
fn patches_are_exact() {
    for (elem, mode, word) in [
        ("QUA4", "PLAN DEFO", "ICQ4"),
        ("QUA8", "PLAN DEFO", "ICQ8"),
        ("TRI3", "PLAN DEFO", "ICT3"),
        ("TRI6", "PLAN DEFO", "ICT6"),
        ("QUA4", "PLAN CONT", "'BBAR'"),
        ("QUA4", "PLAN GENE", "'BBAR'"),
    ] {
        let pole = if mode == "PLAN GENE" { "'DPGE' P1" } else { "" };
        let held = if mode == "PLAN GENE" { "ET (BLOQ UZ RX RY P1)" } else { "" };
        let r = ok(&format!(
            "OPTI DIME 2 ELEM {elem} MODE {mode} ; P1 = 0. 0. ; A = 0. 0. ; B = 3. 0.4 ; C = 2.6 2.9 ; D = -0.3 2.1 ;
             V = DALL (DROI 3 A B) (DROI 3 B C) (DROI 3 C D) (DROI 3 D A) ; F = CONT V ;
             MO = MODE V MECANIQUE ELASTIQUE {word} {pole} ; MA = MATE MO YOUN 1000. NU 0.49 ;
             X Y = COOR V ; UU = (NOMC UX ((2.E-3 * X) - (1.E-3 * Y))) ET (NOMC UY ((3.E-3 * X) + (1.E-3 * Y))) ;
             CX = BLOQ UX F ; CY = BLOQ UY F ; CL = CX ET CY {held} ;
             U = RESO ((RIGI MO MA) ET CL) ((DEPI CX (REDU UU F)) ET (DEPI CY (REDU UU F))) ;
             E = EPSI MO U MA ;
             A1 = MAXI (ABS ((EXCO E EPXX) - 2.E-3)) ; A2 = MAXI (ABS ((EXCO E EPYY) - 1.E-3)) ;
             A3 = MAXI (ABS ((EXCO E GAXY) - 2.E-3)) ;"
        ));
        for name in ["A1", "A2", "A3"] {
            assert!(r.real(name) < 1e-13 * 3e-3 * 10.0, "{elem} {mode} {name}: {:e}", r.real(name));
        }
    }
}

#[test]
fn words_of_mode() {
    let two = "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ; L = DROI 2 (1. 0.) (3. 0.) ; V = L TRAN 2 (0. 1.) ;
               T = (DROI 2 (1. 5.) (3. 5.)) ; OPTI ELEM TRI3 ; W = T TRAN 1 (0. 1.) ; VW = V ET W ;";
    let stiff = |words: &str, mesh: &str| {
        ok(&format!(
            "{two} MO = MODE {mesh} MECANIQUE ELASTIQUE {words} ; MA = MATE MO YOUN 1. NU 0.49 ;
             K = MAXI (DIAG (RIGI MO MA)) ;"
        ))
        .real("K")
    };
    // The generic word and the explicit name are one element, which is not the standard one.
    assert_eq!(stiff("'BBAR'", "V"), stiff("'ICQ4'", "V"));
    assert!(stiff("'BBAR'", "V") < stiff("", "V"));
    // Each element of a mesh by its name.
    assert_eq!(stiff("'ICQ4' 'TRI3'", "VW"), stiff("'BBAR'", "VW"));
    assert_eq!(stiff("'ICT3' 'ICQ4'", "VW"), stiff("'BBAR'", "VW"));
    assert_eq!(stiff("'QUA4' 'ICT3'", "VW"), stiff("", "VW"));

    let (_, lines) = listing(&format!("{two} MO = MODE V MECANIQUE ELASTIQUE 'BBAR' ; LIST MO ;"));
    assert!(lines.iter().any(|l| l.contains("MASSIF BBAR PLANDEFO")), "{lines:?}");

    for (words, mesh, kind) in [
        ("MECANIQUE ELASTIQUE 'BBAR'", "L", Unsupported),
        ("MECANIQUE ELASTIQUE POUT 'BBAR'", "L", Unsupported),
        ("MECANIQUE ELASTIQUE COQ2 'BBAR'", "L", Unsupported),
        ("MECANIQUE ELASTIQUE 'ICQ8'", "V", Operand),
        ("MECANIQUE ELASTIQUE 'ICC8'", "V", Operand),
        ("MECANIQUE ELASTIQUE 'ICQ4' 'QUA4'", "V", Operand),
        ("THERMIQUE 'BBAR'", "V", Unsupported),
        ("THERMIQUE 'ICQ4'", "V", Unsupported),
        ("DIFFUSION FICK 'BBAR'", "V", Unsupported),
        ("LIQUIDE 'BBAR'", "V", Unsupported),
        ("POREUX ELASTIQUE 'BBAR'", "V", Unsupported),
    ] {
        fails(&format!("{two} MO = MODE {mesh} {words} ;"), kind);
    }
    fails(&format!("{two} OPTI MODE FOUR 1 ; MO = MODE V MECANIQUE ELASTIQUE 'BBAR' ;"), Unsupported);
    fails(
        "OPTI DIME 3 ELEM QUA4 ; S = (DROI 1 (0. 0. 0.) (1. 0. 0.)) TRAN 1 (0. 1. 0.) ;
         MO = MODE S MECANIQUE ELASTIQUE COQ4 'BBAR' ;",
        Unsupported,
    );
    let large = format!(
        "{two} MO = MODE V MECANIQUE ELASTIQUE 'BBAR' ; TAB = TABL ; TAB.MODELE = MO ;
         TAB.CARACTERISTIQUES = MATE MO YOUN 1. NU 0.3 ; TAB.BLOCAGES_MECANIQUES = BLOQ UX UY L ;
         TAB.GRANDS_DEPLACEMENTS = VRAI ; TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;"
    );
    assert!(fails(&large, Unsupported).message.contains("BBAR"));
}

/// Every solid element of the notice that has shape functions here; the others say so.
#[test]
fn every_solid_has_its_incompressible_element() {
    for (elem, word) in [
        ("CUB8", "ICC8"),
        ("PRI6", "ICP6"),
        ("PYR5", "ICY5"),
        ("TET4", "ICT4"),
        ("CU20", "IC20"),
        ("TE10", "IC10"),
    ] {
        let source =
            format!("{} MA = MATE MO YOUN 1. NU 0.49 ; K = XTX (DIAG (RIGI MO MA)) ;", common::block(elem));
        let source = |w: &str| {
            source.replace("MA = MATE", &format!("MO = MODE V MECANIQUE ELASTIQUE {w} ; MA = MATE"))
        };
        let [a, b, c] = [word, "'BBAR'", ""].map(|w| ok(&source(w)).real("K"));
        assert_eq!(a, b, "{elem}");
        assert!(if elem == "TET4" { a == c } else { a < c }, "{elem}: {a} {c}");
    }
    let quadratic = "OPTI DIME 3 ELEM CU20 ; S = (DROI 1 (0. 0. 0.) (1. 0. 0.)) TRAN 1 (0. 1. 0.) ;";
    let prism = format!(
        "{} V = (CHAN 'TRI6' S) VOLU TRAN 1 (0. 0. 1.) ; MO = MODE V MECANIQUE ELASTIQUE 'IC15' ;",
        quadratic.replace("CU20", "QUA8")
    );
    fails(&prism, Unsupported);
}

const LAWS: [(&str, &str); 10] = [
    ("", ""),
    ("ORTHOTROPE", ""),
    ("PLASTIQUE PARFAIT", "SIGY 1."),
    ("PLASTIQUE ISOTROPE", "SIGY 1. H 80."),
    ("PLASTIQUE CINEMATIQUE", "SIGY 1. H 80."),
    ("PLASTIQUE ISOTROPE", "ECRO CE"),
    ("PLASTIQUE ISOTROPE", "TRAC CT"),
    ("VISCOPLASTIQUE PARFAIT", "SIGY 1. K 2. N 5."),
    ("VISCOPLASTIQUE CHABOCHE", "SIGY 1. K 2. N 5. A 1.5 C 400. B 100. Q 0.5"),
    ("FLUAGE NORTON", "AF1 1.E-4 AF2 4. AF3 0.5 SMAX 1."),
];

const STEPS: usize = 5;

/// One or a few distorted elements pushed back and forth by `PASAPAS`, for each law.
/// `variable` makes the modulus follow the temperature.
fn history(mode: &str, word: &str, (law, own): (&str, &str), nu: f64, heat: bool, variable: bool) -> String {
    let (x, y) = if mode == "AXIS" { ("UR", "UZ") } else { ("UX", "UY") };
    let mesh = if mode == "TRID" {
        "OPTI DIME 3 ELEM CUB8 ; PA = 1. 0. 0. ; PB = 2.2 0.1 0. ; PC = 2. 1.2 0.1 ; PD = 0.9 1. 0. ;
         S = DALL (DROI 1 PA PB) (DROI 1 PB PC) (DROI 1 PC PD) (DROI 1 PD PA) ; V = S VOLU TRAN 1 (0.1 0. 1.) ;
         CL = BLOQ UX UY UZ (POIN V PLAN PA PD (1.1 0. 1.) 1.E-6) ; CB = BLOQ UY PC ;"
            .to_owned()
    } else {
        format!(
            "OPTI DIME 2 ELEM QUA4 MODE {mode} ; PA = 1. 0. ; PB = 2.2 0.1 ; PC = 2. 1.2 ; PD = 0.9 1. ;
             V = DALL (DROI 1 PA PB) (DROI 1 PB PC) (DROI 1 PC PD) (DROI 1 PD PA) ;
             CL = BLOQ {x} {y} (PA ET PD) ; CB = BLOQ {y} PC ;"
        )
    };
    let young = if variable { "(EVOL MANU 'T' (PROG 0. 100.) 'YOUN' (PROG 1000. 700.))" } else { "1000." };
    let moduli = if law == "ORTHOTROPE" {
        "YG1 1000. YG2 400. YG3 700. NU12 0.3 NU13 0.2 NU23 0.25 G12 150. G13 200. G23 170.
         DIRECTION (0.8 0.6) PARALLELE"
            .to_owned()
    } else {
        format!("YOUN {young} NU {nu:?} {own}")
    };
    let moduli = if law == "ORTHOTROPE" && mode == "TRID" {
        moduli.replace("(0.8 0.6)", "(0.8 0.6 0.) (-0.6 0.8 0.)")
    } else {
        moduli
    };
    let expansion = match (heat, law == "ORTHOTROPE") {
        (false, _) => "",
        (true, false) => "ALPH 1.E-5",
        (true, true) => "ALP1 1.E-5 ALP2 2.E-5 ALP3 3.E-5",
    };
    let elastic = if law == "ORTHOTROPE" { "" } else { "ISOTROPE" };
    let temperature = if heat || variable {
        "+ (CHAR 'T' (MANU CHPO V 1 T 100.) (EVOL MANU (PROG 0. 5.) (PROG 0.2 0.9)))".replace('+', "ET")
    } else {
        String::new()
    };
    format!(
        "{mesh} CE = EVOL MANU (PROG 0. 0.002 0.01) (PROG 1. 1.3 1.6) ;
         CT = EVOL MANU (PROG 0. 0.001 0.004 0.02) (PROG 0. 1. 1.4 1.8) ;
         MO = MODE V MECANIQUE ELASTIQUE {elastic} {law} {word} ; MA = MATE MO {moduli} {expansion} ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = CL ET CB ;
         TAB.CHARGEMENT = (CHAR DIMP (DEPI CB 1.) (EVOL MANU (PROG 0. 1. 3. 5.) (PROG 0. 0.004 -0.004 0.008)))
         {temperature} ;
         TAB.TEMPS_CALCULES = PROG 0. PAS 1. 5. ; TAB.PRECISION = 1.E-11 ; PASAPAS TAB ;"
    )
}

/// Gaps of `COMP` to each step of `PASAPAS`, step by step (`D`) and fed with its own
/// results (`F`), relative to the largest stress; `G` is that of the internal
/// variables and inelastic strains, `P` the flow reached.
fn follow(mode: &str, law: &str, heat: bool) -> String {
    let names = match mode {
        "TRID" => "EIXX EIYY EIZZ EIXY EIXZ EIYZ",
        "AXIS" => "EIRR EIZZ EITT EIRZ",
        _ => "EIXX EIYY EIZZ EIXY",
    };
    let flows = !law.is_empty() && law != "ORTHOTROPE";
    let state = |i: &str| {
        let inner = format!("(EPSI MO (TAB.DEPLACEMENTS. {i}) MA) ET (MANU CHML MO 'TEMP' (FLOT {i}))");
        let heated = format!("ET (CHAN CHAM (EXCO (TAB.TEMPERATURES. {i}) T T) MO 'STRESSES')");
        format!("{inner} {}", if heat { heated.as_str() } else { "" })
    };
    let chaboche = law == "VISCOPLASTIQUE CHABOCHE";
    let kept = |i: &str| match (flows, chaboche) {
        (false, _) => String::new(),
        (true, true) => format!("ET (TAB.VARIABLES_INTERNES. {i})"),
        (true, false) => {
            format!("ET (TAB.VARIABLES_INTERNES. {i}) ET (NOMC NE NI (TAB.DEFORMATIONS_INELASTIQUES. {i}))")
        }
    };
    let gaps = if flows {
        "ZI = TAB.VARIABLES_INTERNES. &I ; G = MAXI (PROG G (MAXI (ABS ((EXCO CH1 (EXTR ZI COMP)) - ZI)))) ;
         YI = NOMC NE NI (TAB.DEFORMATIONS_INELASTIQUES. &I) ;
         G = MAXI (PROG G (MAXI (ABS ((EXCO CH1 NI) - YI)))) ; P = MAXI (EXCO ZI EPSE) ;"
    } else {
        ""
    };
    format!(
        "NE = EXTR (ZERO MO DEFO) COMP ; NI = MOTS {names} ;
         NS = EXTR (ZERO MO CONT) COMP ; D = 0. ; F = 0. ; G = 0. ; P = 0. ; S = 0. ;
         CF = (TAB.CONTRAINTES. 0) ET MA ET {zero} {kept0} ;
         REPE I {STEPS} ; J = &I - 1 ; SI1 = TAB.CONTRAINTES. &I ; S = MAXI (PROG S (MAXI (ABS SI1))) ;
          CH2 = (TAB.CONTRAINTES. J) ET MA ET {before} {keptj} ; CH3 = MA ET {after} ;
          CH1 = COMP MO CH2 CH3 ; CF = COMP MO CF CH3 ; {gaps}
          D = MAXI (PROG D (MAXI (ABS ((EXCO CH1 NS) - SI1)))) ;
          F = MAXI (PROG F (MAXI (ABS ((EXCO CF NS) - SI1)))) ;
         FIN I ; D = D / S ; F = F / S ;",
        zero = state("0"),
        kept0 = kept("0"),
        before = state("J"),
        keptj = kept("J"),
        after = state("&I"),
    )
}

/// The same integration as `PASAPAS`, for every law, mode and element, with and
/// without heat, from given states and from its own.
#[test]
fn comp_integrates_as_pasapas_does() {
    let mut worst = [0.0f64; 3];
    for mode in ["PLAN DEFO", "PLAN CONT", "AXIS", "TRID"] {
        for law in LAWS {
            for (word, heat, nu) in
                [("", false, 0.3), ("'BBAR'", false, 0.3), ("'BBAR'", true, 0.3), ("'BBAR'", false, 0.49)]
            {
                let source =
                    format!("{} {}", history(mode, word, law, nu, heat, false), follow(mode, law.0, heat));
                let r = ok(&source);
                let gaps = ["D", "F", "G"].map(|n| r.real(n));
                let what = format!("{mode} {law:?} {word} T {heat} NU {nu}: {gaps:?}");
                assert!(gaps.iter().all(|g| *g < 1e-13), "{what}");
                assert!(r.real("P") > 1e-4 || !law.0.contains(' '), "{what}");
                (0..3).for_each(|i| worst[i] = worst[i].max(gaps[i]));
            }
        }
    }
    println!("largest gaps: given {:.1e}, chained {:.1e}, state {:.1e}", worst[0], worst[1], worst[2]);
}

/// Tables of the temperature are read at the temperature of each state.
#[test]
fn comp_reads_tables_of_the_temperature() {
    for law in [LAWS[0], LAWS[5], LAWS[8], LAWS[9]] {
        let r = ok(&format!(
            "{} {}",
            history("PLAN DEFO", "'BBAR'", law, 0.3, true, true),
            follow("PLAN DEFO", law.0, true)
        ));
        for name in ["D", "F", "G"] {
            assert!(r.real(name) < 1e-13, "{law:?} {name}: {:e}", r.real(name));
        }
    }
}

const POINT: &str = "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ; V = (DROI 1 (0. 0.) (1. 0.)) TRAN 1 (0. 1.) ;";

/// A state of `MANU`, all null but `given`.
fn state(given: &str) -> String {
    let names = "SMXX SMYY SMZZ SMXY EPXX EPYY EPZZ GAXY EPSE EIXX EIYY EIZZ EIXY";
    let zeros: Vec<String> =
        names.split(' ').filter(|n| !given.contains(n)).map(|n| format!("'{n}' 0.")).collect();
    format!("(MANU CHML MO {} {given})", zeros.join(" "))
}

/// Closed forms: heat on held matter, an initial stress that no strain explains,
/// and Perzyna's law under a constant strain rate of shear.
#[test]
fn comp_against_closed_forms() {
    let end = "'EPXX' 0. 'EPYY' 0. 'EPZZ' 0. 'GAXY' 0.";
    let elastic = |start: &str, end: &str| {
        let start = state(start);
        let start = ["'EPSE' 0.", "'EIXX' 0.", "'EIYY' 0.", "'EIZZ' 0.", "'EIXY' 0."]
            .iter()
            .fold(start, |s, n| s.replace(n, ""));
        ok(&format!(
            "{POINT} MO = MODE V MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 1000. NU 0.25 ALPH 1.E-4 ;
             R = COMP MO (MA ET {start}) (MA ET (MANU CHML MO {end})) ;
             SX = MAXI (EXCO R SMXX) ; SZ = MAXI (EXCO R SMZZ) ; TX = MAXI (EXCO R SMXY) ;"
        ))
    };
    // Held while it heats from 20, where it had no stress: - E ALPH dT / (1 - 2 NU).
    let r = elastic("'T' 20.", &format!("{end} 'T' 50."));
    close(r.real("SX"), -1000.0 * 1e-4 * 30.0 / 0.5, 1e-13);
    close(r.real("SZ"), r.real("SX"), 1e-13);
    // The initial stress stays, the strain adds to it.
    let r = elastic("'SMXY' 7. 'SMXX' 3.", "'EPXX' 0. 'EPYY' 0. 'EPZZ' 0. 'GAXY' 1.E-2");
    close(r.real("TX"), 7.0 + 400.0 * 1e-2, 1e-13);
    close(r.real("SX"), 3.0, 1e-13);
    // N = 1: the overstress of J = sqrt(3) t solves J - J0 = K dp / h, J + 3 G dp = 3 G g / sqrt(3).
    let (shear, h, k) = (400.0, 2.0, 50.0);
    let r = ok(&format!(
        "{POINT} MO = MODE V MECANIQUE ELASTIQUE VISCOPLASTIQUE PARFAIT ;
         MA = MATE MO YOUN 1000. NU 0.25 SIGY 1. K {k:?} N 1. ;
         R = COMP MO ({} ET MA) (MA ET (MANU CHML MO 'EPXX' 0. 'EPYY' 0. 'EPZZ' 0. 'GAXY' 1.E-2 'TEMP' {h:?})) ;
         TX = MAXI (EXCO R SMXY) ; P = MAXI (EXCO R EPSE) ; G = MAXI (EXCO R EIXY) ;",
        state("'TEMP' 0.")
    ));
    let p = (3f64.sqrt() * shear * 1e-2 - 1.0) / (3.0 * shear + k / h);
    close(r.real("P"), p, 1e-12);
    close(r.real("TX"), (1.0 + k * p / h) / 3f64.sqrt(), 1e-12);
    close(r.real("G"), 3f64.sqrt() * p, 1e-12);
}

#[test]
fn comp_refuses_what_it_cannot_integrate() {
    let end = "'EPXX' 0. 'EPYY' 0. 'EPZZ' 0. 'GAXY' 1.E-2";
    let run = |law: &str, own: &str, before: &str, after: &str| {
        format!(
            "{POINT} MO = MODE V MECANIQUE ELASTIQUE {law} ; MA = MATE MO YOUN 1000. NU 0.25 {own} ;
             R = COMP MO {before} {after} ;"
        )
    };
    let (creep, own) = ("VISCOPLASTIQUE PARFAIT", "SIGY 1. K 2. N 5.");
    let start = state("'TEMP' 0.");
    let full = format!("(MA ET (MANU CHML MO {end} 'TEMP' 1.))");
    ok(&run(creep, own, &start, &full));
    let same = |what: &str, by: &str| start.replace(what, by);
    let last = |what: &str, by: &str| full.replace(what, by);
    for (before, after, kind, said) in [
        (same("'EPSE' 0.", ""), full.clone(), Operand, "EPSE"),
        (same("'EIZZ' 0.", ""), full.clone(), Operand, "EIZZ"),
        (same("'SMXY' 0.", ""), full.clone(), Operand, "SMXY"),
        (same("'GAXY' 0.", ""), full.clone(), Operand, "GAXY"),
        (same("'TEMP' 0.", ""), full.clone(), Operand, "TEMP"),
        (start.clone(), last("'TEMP' 1.", ""), Operand, "TEMP"),
        (start.clone(), last("'EPYY' 0.", ""), Operand, "EPYY"),
        (start.clone(), last("MA ET", ""), Operand, "YOUN"),
        (start.clone(), last("'TEMP' 1.", "'TEMP' -1."), Value, "TEMP"),
        (start.clone(), last("'TEMP' 1.", "'TEMP' 1. 'T' 20."), Operand, "pas T"),
        (start.clone(), last("'TEMP' 1.", "'TEMP' 1. 'BIDO' 20."), Unsupported, "BIDO"),
        (same("'EPSE' 0.", "'EPSE' -1."), full.clone(), Value, "EPSE"),
        (same("'SMXX' 0.", "'SMXX' 1."), full.clone(), Operand, "CHE2"),
        (start.clone(), String::new(), Operand, "deux MCHAML"),
        (start.clone(), format!("{full} {full}"), Operand, "deux MCHAML"),
        (start.clone(), format!("({full} ET (MANU CHML MO 'TEMP' 1. 'RIGIDITE'))"), Operand, "deux fois"),
    ] {
        let e = fails(&run(creep, own, &before, &after), kind);
        assert!(e.message.contains(said), "{said}: {e}");
    }
    let maxwell = run("FLUAGE MAXWELL", "EM0 700. EM1 300. TR1 1.", &start, &full);
    assert!(fails(&maxwell, Unsupported).message.contains("MAXWELL"));
    let mazars = "KTR0 1.E-4 ATRA 1. BTRA 1.E4 ACOM 1.2 BCOM 2000.";
    assert!(fails(&run("ENDOMMAGEMENT MAZARS", mazars, &start, &full), Unsupported).message.contains("ENDO"));
    fails(&format!("{POINT} MO = MODE V THERMIQUE ; MA = MATE MO K 1. ; R = COMP MO MA MA ;"), Unsupported);
    fails(
        "OPTI DIME 2 ELEM SEG2 ; L = DROI 1 (0. 0.) (1. 0.) ; MO = MODE L MECANIQUE ELASTIQUE POUT ;
         MA = MATE MO YOUN 1. NU 0. SECT 1. INRZ 1. ; R = COMP MO MA MA ;",
        Unsupported,
    );
}

/// A bar shows its force, in `COMP` as in `PASAPAS`.
#[test]
fn comp_of_a_bar() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; L = DROI 1 (0. 0.) (1. 0.) ;
         MO = MODE L MECANIQUE ELASTIQUE PLASTIQUE ISOTROPE BARR ; MA = MATE MO YOUN 1000. SIGY 1. H 100. SECT 3. ;
         A = MANU CHML MO 'EPSS' 0. 'EFFX' 0. 'EPSE' 0. 'EISS' 0. ;
         B = COMP MO A (MA ET (MANU CHML MO 'EPSS' 0.0121)) ; C = COMP MO B (MA ET (MANU CHML MO 'EPSS' 0.0111)) ;
         N1 = MAXI (EXCO B EFFX) ; P1 = MAXI (EXCO B EPSE) ; N2 = MAXI (EXCO C EFFX) ;");
    let p = (12.1 - 1.0) / 1100.0;
    close(r.real("P1"), p, 1e-12);
    close(r.real("N1"), 3.0 * (1.0 + 100.0 * p), 1e-12);
    close(r.real("N2"), 3.0 * (100.0 * p), 1e-11);
}

/// A model of incompressible elements comes back from the archive as it was, and
/// gives the same bits.
#[test]
fn an_archive_keeps_the_element() {
    let law = LAWS[8];
    let file = std::env::temp_dir().join(format!("gibiane-bbar-{}.sauv", std::process::id()));
    let path = file.display();
    let made = history("PLAN DEFO", "'BBAR'", law, 0.4999, false, false);
    let (setup, run) = made.split_at(made.find("TAB = TABL").unwrap());
    let last = "R = MAXI (ABS (TAB.CONTRAINTES. 5)) ; K = MAXI (DIAG (RIGI MO MA)) ;";
    let direct = ok(&format!("{setup} {run} {last}"));
    ok(&format!("{setup} OPTI SAUV '{path}' ; SAUV MO MA CL CB V ;"));
    let back = ok(&format!("OPTI REST '{path}' ; REST ; {run} {last}"));
    std::fs::remove_file(&file).unwrap();
    let standard = ok(&format!("{} {last}", history("PLAN DEFO", "", law, 0.4999, false, false)));
    for name in ["R", "K"] {
        assert_eq!(back.real(name), direct.real(name));
        assert!(standard.real(name) != direct.real(name));
    }
}

/// A plate of nearly incompressible matter bent far past its elastic limit: the
/// standard elements lock, and refining both shows which is right.
#[test]
fn inelastic_parts_do_not_lock() {
    for (law, own) in [LAWS[3], LAWS[8]] {
        let force = |word: &str, n: usize| {
            ok(&format!(
                "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ; V = (DROI {} (0. 0.) (4. 0.)) TRAN {n} (0. 1.) ;
                 MO = MODE V MECANIQUE ELASTIQUE {law} {word} ; MA = MATE MO YOUN 1000. NU 0.4999 {own} ;
                 CL = BLOQ UX UY (COTE 4 V) ; CB = BLOQ UY (COTE 2 V) ; TAB = TABL ; TAB.MODELE = MO ;
                 TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = CL ET CB ;
                 TAB.CHARGEMENT = CHAR DIMP (DEPI CB 0.1) (EVOL MANU (PROG 0. 5.) (PROG 0. 1.)) ;
                 TAB.TEMPS_CALCULES = PROG 0. PAS 0.5 5. ; PASAPAS TAB ;
                 R = MAXI ABS (RESU (REAC CB (TAB.DEPLACEMENTS. 10))) ;
                 P = MAXI (EXCO (TAB.VARIABLES_INTERNES. 10) EPSE) ;",
                2 * n
            ))
        };
        let fine = force("'BBAR'", 16).real("R");
        let (averaged, standard) = (force("'BBAR'", 4), force("", 4).real("R"));
        println!("{law}: BBAR {:.4} standard {standard:.4} fine {fine:.4}", averaged.real("R"));
        assert!(averaged.real("P") > 1e-3);
        assert!((averaged.real("R") / fine - 1.0).abs() < 0.1, "{law}");
        assert!(standard > 1.5 * fine, "{law}: {standard} {fine}");
    }
}
