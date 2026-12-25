//! `THET`, `EPTH`, the material and model words of Cast3M, and `MANU CHML` /
//! `MANU RIGI`, against closed forms computed here.

mod common;

use common::*;
use gibiane_core::ErrorKind;

const E: f64 = 2.1e11;
const NU: f64 = 0.3;
const ALPHA: f64 = 1.2e-5;
const RISE: f64 = 100.0;

/// One element per direction, nodes free, the temperature `TALP + RISE`.
fn solid(mode: &str) -> String {
    let (options, mesh) = match mode {
        "AXIS" => ("DIME 2 ELEM QUA4 MODE AXIS", "A = 1. 0. ; B = 2. 0. ; V = (DROI 1 A B) TRAN 1 (0. 1.)"),
        "TRID" => (
            "DIME 3 ELEM QUA4",
            "A = 0. 0. 0. ; B = 1. 0. 0. ; V = ((DROI 1 A B) TRAN 1 (0. 1. 0.)) VOLU 1 TRAN (0. 0. 1.)",
        ),
        "CONT" => {
            ("DIME 2 ELEM QUA4 MODE PLAN CONT", "A = 0. 0. ; B = 1. 0. ; V = (DROI 1 A B) TRAN 1 (0. 1.)")
        }
        _ => ("DIME 2 ELEM QUA4 MODE PLAN DEFO", "A = 0. 0. ; B = 1. 0. ; V = (DROI 1 A B) TRAN 1 (0. 1.)"),
    };
    format!(
        "OPTI {options} ; {mesh} ; MO = MODE V MECANIQUE ;
         MA = MATE MO YOUN {E:E} NU {NU} ALPH {ALPHA:E} TALP 20. ;
         TE = MANU CHML MO 'T' 120. ; TN = MANU CHPO V 1 'T' 120. ; "
    )
}

fn extremes(field: &str, comps: &[&str]) -> String {
    comps
        .iter()
        .map(|c| format!("{field}{c}A = MAXI (EXCO {field} {c}) ; {field}{c}I = MINI (EXCO {field} {c}) ; "))
        .collect()
}

#[test]
fn thermal_stresses_of_every_solid_mode() {
    let three = E * ALPHA * RISE / (1.0 - 2.0 * NU);
    let plane = E * ALPHA * RISE / (1.0 - NU);
    for (mode, normals, expected) in [
        ("DEFO", vec!["SMXX", "SMYY", "SMZZ"], three),
        ("CONT", vec!["SMXX", "SMYY"], plane),
        ("AXIS", vec!["SMRR", "SMZZ", "SMTT"], three),
        // The hydrostatic 3 K alpha dT.
        ("TRID", vec!["SMXX", "SMYY", "SMZZ"], 3.0 * (E / (3.0 * (1.0 - 2.0 * NU))) * ALPHA * RISE),
    ] {
        for temperature in ["TE", "TN"] {
            let r = ok(&format!(
                "{} S = THET MO MA {temperature} ; {} {}",
                solid(mode),
                extremes("S", &normals),
                if mode == "CONT" { "Z = MAXI (EXCO S SMZZ) ABS ;" } else { "" }
            ));
            for c in &normals {
                close(r.real(&format!("S{c}A")), expected, 1e-12);
                close(r.real(&format!("S{c}I")), expected, 1e-12);
            }
            if mode == "CONT" {
                assert_eq!(r.real("Z"), 0.0);
            }
        }
    }
}

/// `THET` is `ELAS` of `EPTH`, and `BSIG` of it lets a free body expand unstressed.
#[test]
fn thet_equals_elas_of_epth_and_frees_an_unheld_solid() {
    for mode in ["DEFO", "CONT", "AXIS"] {
        let held = match mode {
            "AXIS" => "BLOQ UZ (COTE 1 V)",
            _ => "(BLOQ UX (COTE 4 V)) ET (BLOQ UY (COTE 1 V))",
        };
        let normal = if mode == "AXIS" { "SMRR" } else { "SMXX" };
        let r = ok(&format!(
            "{} S = THET MO MA TE ; D = S - (ELAS MO (EPTH MO MA TN) MA) ; G = MAXI D ABS ;
             F = BSIG MO S MA ; U = RESO ((RIGI MO MA) ET ({held})) F ;
             T = (SIGM MO MA U) - S ; Z = MAXI (EXCO T {normal}) ABS ; UB = EXTR U {} B ;",
            solid(mode),
            if mode == "AXIS" { "UR" } else { "UX" }
        ));
        assert!(r.real("G") < 1e-6, "{}", r.real("G"));
        assert!(r.real("Z") < 1e-3, "{}", r.real("Z"));
        let grown = match mode {
            "DEFO" => (1.0 + NU) * ALPHA * RISE,
            // The hoop strain of a free expansion is alpha dT too.
            "AXIS" => ALPHA * RISE * 2.0,
            _ => ALPHA * RISE,
        };
        close(r.real("UB"), grown, 1e-10);
    }
}

#[test]
fn a_bar_free_or_held_at_both_ends() {
    let r = ok(&format!(
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 3. 0. ; L = DROI 4 A B ; MO = MODE L MECANIQUE BARR ;
         MA = MATE MO YOUN {E:E} NU {NU} ALPH {ALPHA:E} SECT 0.5 ; TE = MANU CHML MO 'T' {RISE} ;
         S = THET MO MA TE ; N = MAXI S ; F = BSIG MO S MA ; Y = BLOQ UY L ;
         K = RIGI MO MA ; U = RESO (K ET (BLOQ UX A) ET Y) F ; UB = EXTR U UX B ;
         FREE = (SIGM MO MA U) - S ; Z = MAXI FREE ABS ;
         H = (BLOQ UX A) ET (BLOQ UX B) ET Y ; V = RESO (K ET H) F ;
         W = (SIGM MO MA V) - S ; WA = MAXI W ; WI = MINI W ; R = EXTR (REAC H V) FX A ;"
    ));
    close(r.real("N"), E * ALPHA * RISE * 0.5, 1e-12);
    close(r.real("UB"), ALPHA * RISE * 3.0, 1e-11);
    assert!(r.real("Z") < 1e-6);
    close(r.real("WA"), -E * ALPHA * RISE * 0.5, 1e-12);
    close(r.real("WI"), -E * ALPHA * RISE * 0.5, 1e-12);
    close(r.real("R"), E * ALPHA * RISE * 0.5, 1e-11);
}

#[test]
fn orthotropic_thermal_stresses() {
    let (e1, e2, e3, nu12, a1, a2, a3) = (2e11_f64, 5e10, 8e10, 0.25, 1e-5, 3e-5, 2e-5);
    let material = format!(
        "YG1 {e1:E} YG2 {e2:E} YG3 {e3:E} NU12 {nu12} NU23 0. NU13 0. G12 1.E10 G23 1.E10 G13 1.E10
         ALP1 {a1:E} ALP2 {a2:E} ALP3 {a3:E} TALP 0."
    );
    // Inverse of the in-plane compliance applied to the free strains.
    let (s11, s22, s12) = (1.0 / e1, 1.0 / e2, -nu12 / e1);
    let det = s11 * s22 - s12 * s12;
    let want = [(s22 * a1 - s12 * a2) / det * RISE, (s11 * a2 - s12 * a1) / det * RISE];
    for (mode, third) in [("CONT", 0.0), ("DEFO", e3 * a3 * RISE)] {
        let program = solid(mode).replace("MECANIQUE ;", "MECANIQUE ORTHOTROPE ;");
        let start = program.find("MA = MATE").unwrap();
        let end = program.find("TE = MANU").unwrap();
        let program = format!("{}MA = MATE MO {material} ; {}", &program[..start], &program[end..]);
        let program = program.replace("'T' 120.", &format!("'T' {RISE}"));
        let r = ok(&format!(
            "{program} S = THET MO MA TE ; {}",
            extremes("S", &["SMXX", "SMYY", "SMZZ", "SMXY"])
        ));
        close(r.real("SSMXXA"), want[0], 1e-12);
        close(r.real("SSMYYI"), want[1], 1e-12);
        close(r.real("SSMZZA"), third, 1e-12);
        assert!(r.real("SSMXYA").abs() < 1e-3);
    }
}

/// The reference is `TALP`, else `TREF`, else the operand, else 0.
#[test]
fn references_of_the_expansion() {
    let bar = |material: &str, call: &str| {
        format!(
            "OPTI DIME 2 ELEM SEG2 ; L = DROI 2 (0. 0.) (1. 0.) ; MO = MODE L MECANIQUE BARR ;
             MA = MATE MO YOUN 1. ALPH 1.E-3 SECT 1. {material} ; T = MANU CHPO L 1 'T' 100. ;
             V = MAXI (EPTH MO MA T {call}) ;"
        )
    };
    for (material, call, rise) in [
        ("", "", 100.0),
        ("", "30.", 70.0),
        ("TALP 20.", "", 80.0),
        ("TREF 40.", "", 60.0),
        ("TALP 20. TREF 40.", "", 80.0),
    ] {
        close(ok(&bar(material, call)).real("V"), rise * 1e-3, 1e-13);
    }
    for material in ["TALP 20.", "TREF 20."] {
        assert!(fails(&bar(material, "30."), ErrorKind::Operand).message.contains("deux fois"));
    }
    // A field of temperatures that varies along the bar, at its Gauss points.
    let r = ok("OPTI DIME 2 ELEM SEG2 ; L = DROI 2 (0. 0.) (1. 0.) ; MO = MODE L MECANIQUE BARR ;
         MA = MATE MO YOUN 1. ALPH 1.E-3 SECT 1. ; T = NOMC T ((COOR 1 L) * 100.) ;
         V = MAXI (EPTH MO MA T) ; W = MINI (EPTH MO MA T) ;");
    close(r.real("V") + r.real("W"), 0.1, 1e-13);
    assert!(r.real("V") > r.real("W"));
}

#[test]
fn thermal_operands_are_checked() {
    let start = "OPTI DIME 2 ELEM SEG2 ; L = DROI 2 (0. 0.) (1. 0.) ; O = DROI 2 (2. 0.) (3. 0.) ;
                 MO = MODE L MECANIQUE BARR ; MA = MATE MO YOUN 1. ALPH 1.E-3 SECT 1. ;";
    let case = |tail: &str, kind| fails(&format!("{start} {tail}"), kind).message;
    for op in ["THET", "EPTH"] {
        let e = case(&format!("S = {op} MO MA (MANU CHPO L 1 'SIGY' 1.) ;"), ErrorKind::Operand);
        assert!(e.contains('T'), "{e}");
        // A temperature on another mesh.
        let other = "MB = MODE O MECANIQUE BARR ;";
        case(&format!("{other} S = {op} MO MA (MANU CHML MB 'T' 1.) ;"), ErrorKind::Operand);
        case(&format!("S = {op} MO MA (MANU CHPO O 1 'T' 1.) ;"), ErrorKind::Operand);
        case(&format!("T = MANU CHML MO 'T' 1. ; S = {op} MO MA T T ;"), ErrorKind::Operand);
        // A rise beyond the largest number.
        let e = case(
            &format!(
                "M2 = MATE MO YOUN 1. ALPH 1. SECT 1. TALP -1.7E308 ; S = {op} MO M2 (MANU CHML MO 'T' 1.7E308) ;"
            ),
            ErrorKind::Value,
        );
        assert!(e.contains("non finie"), "{e}");
    }
    case("M2 = MATE MO YOUN 1. SECT 1. ; S = THET MO M2 (MANU CHML MO 'T' 1.) ;", ErrorKind::Model);
    // Shells only take a uniform temperature through the thickness.
    let shell = "OPTI DIME 3 ELEM QUA4 ; V = (DROI 1 (0. 0. 0.) (1. 0. 0.)) TRAN 1 (0. 1. 0.) ;
         MO = MODE V MECANIQUE COQ4 ; MA = MATE MO YOUN 1. NU 0. ALPH 1. EPAI 0.1 ;";
    let e =
        fails(&format!("{shell} S = THET MO MA (MANU CHML MO 'T' 1. 'TSUP' 2.) ;"), ErrorKind::Unsupported);
    assert!(e.message.contains("TSUP"), "{e}");
}

/// `TREF` would move the stress-free state of `PASAPAS`: refused. `TALP` cancels out.
#[test]
fn pasapas_and_the_material_references() {
    let program = |material: &str| {
        format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ; MO = MODE L MECANIQUE BARR ;
             MA = MATE MO YOUN 1. NU 0. ALPH 1.E-3 SECT 1. {material} ;
             TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
             TAB.BLOCAGES_MECANIQUES = (BLOQ UX A) ET (BLOQ UY L) ;
             TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES . 0 = MANU CHPO L 1 'T' 10. ;
             TAB.CHARGEMENT = CHAR 'T' (MANU CHPO L 1 'T' 1.) (EVOL MANU (PROG 0. 1.) (PROG 10. 110.)) ;
             TAB.TEMPS_CALCULES = PROG 1. ; PASAPAS TAB ; U = EXTR (TAB.DEPLACEMENTS . 1) UX B ;"
        )
    };
    close(ok(&program("TALP 500.")).real("U"), 0.1, 1e-10);
    let e = fails(&program("TREF 0."), ErrorKind::Unsupported);
    assert!(e.message.contains("TREF"), "{e}");
}

#[test]
fn chml_supports_values_and_refusals() {
    let start =
        "OPTI DIME 2 ELEM QUA4 ; V = (DROI 3 (0. 0.) (3. 0.)) TRAN 1 (0. 1.) ; MO = MODE V MECANIQUE ;";
    let r = ok(&format!(
        "{start} C = MANU CHML MO 'YOUN' 7. 'NU' 0 'TYPE' 'CARACTERISTIQUES' ;
         A = MAXI (EXCO C YOUN) ; B = MAXI (EXCO C NU) ;
         D = MANU CHML V 'H' 2 ; H = MAXI D ;
         G = MANU CHML MO 'VAL' 1. 'GRAVITE' ; I = MANU CHML MO 'VAL' 1. 'RIGIDITE' ;
         S = MANU CHML MO 'VAL' 1. 'STRESSES' ; N = MANU CHML MO 'VAL' 1. 'NOEUD' ;
         GG = MAXI G ; II = MAXI I ; SS = MAXI S ; NN = MAXI N ;
         P = MANU CHML MO 'REPA' 'VAL' (PROG 1. 2.) 'GRAVITE' ; PA = MAXI P ; PI = MINI P ;"
    ));
    assert_eq!((r.real("A"), r.real("B"), r.real("H")), (7.0, 0.0, 2.0));
    for name in ["GG", "II", "SS", "NN"] {
        assert_eq!(r.real(name), 1.0, "{name}");
    }
    assert_eq!((r.real("PA"), r.real("PI")), (2.0, 1.0));
    // One value per element in turn: 1, 2, 1 as Young moduli, wherever they stand.
    let r = ok(&format!(
        "{start} M = (MANU CHML MO 'REPA' 'YOUN' (PROG 1. 2.) 'GRAVITE') ET (MATE MO NU 0.) ;
         S = ELAS MO (MANU CHML MO 'EPXX' 1. 'RIGIDITE') M ; A = MAXI (EXCO S SMXX) ; I = MINI (EXCO S SMXX) ;"
    ));
    assert_eq!((r.real("A"), r.real("I")), (2.0, 1.0));
    // A uniform value serves as a material.
    let r = ok(&format!(
        "{start} M = (MANU CHML MO 'YOUN' 10.) ET (MATE MO NU 0.) ; A = 0. 0. ;
         S = ELAS MO (MANU CHML MO 'EPXX' 0.5 'RIGIDITE') M ; X = MAXI (EXCO S SMXX) ;"
    ));
    close(r.real("X"), 5.0, 1e-13);
    for (tail, kind) in [
        ("C = MANU CHML MO 'LONGUE' 1. ;", ErrorKind::Value),
        ("C = MANU CHML MO 'A' 1. 'A' 2. ;", ErrorKind::Operand),
        ("C = MANU CHML MO ;", ErrorKind::Operand),
        ("C = MANU CHML MO 'A' ;", ErrorKind::Operand),
        ("C = MANU CHML MO 'A' (PROG 1. 2.) ;", ErrorKind::Unsupported),
        ("C = MANU CHML MO 'REPA' 'A' (PROG 1. 2. 3. 4.) ;", ErrorKind::Value),
        ("C = MANU CHML MO 'A' 1. 'MASSE' ;", ErrorKind::Unsupported),
        ("C = MANU CHML V 'A' 1. 'GRAVITE' ;", ErrorKind::Operand),
        ("C = MANU CHML MO 'A' 1. 'NOEUD' 'GRAVITE' ;", ErrorKind::Operand),
        ("C = MANU CHML MO 'A' (1.E200 * 1.E200) ;", ErrorKind::Value),
    ] {
        let (report, _) = listing(&format!("{start} {tail}"));
        let e = report.error.unwrap_or_else(|| panic!("accepted: {tail}"));
        // An overflow may be refused by the arithmetic itself.
        assert!(e.kind == kind || tail.contains("E200"), "{tail}: {e}");
    }
}

/// Two springs `k` in series, held at `A`, pulled by `F` at `C`.
#[test]
fn given_springs_are_solved_and_react() {
    for matrix in [
        "(PROG 1000. -1000. 1000.)",
        "(PROG 1000. -1000. -1000. 1000.)",
        "(PROG 1000.) (PROG -1000. 1000.)",
        "(PROG 1000. -1000.) (PROG -1000. 1000.)",
    ] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 2. 0. ;
             L = (MANU SEG2 A B) ET (MANU SEG2 B C) ;
             K = MANU 'RIGIDITE' L (MOTS 'UX') 'DUAL' (MOTS 'FX') {matrix} ;
             H = BLOQ 'UX' A ; U = RESO (K ET H) (FORC FX 5. C) ;
             UB = EXTR U UX B ; UC = EXTR U UX C ; R = EXTR (REAC H U) FX A ;
"
        ));
        close(r.real("UB"), 0.005, 1e-12);
        close(r.real("UC"), 0.01, 1e-12);
        close(r.real("R"), -5.0, 1e-12);
    }
    // Different unknowns on each node of an element, and a spring on a point.
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = MANU SEG2 A B ;
         K = MANU 'RIGI' 'TYPE' 'RIGIDITE' L (MOTS 'UX') (MOTS 'UY') (PROG 4. -2. 3.) ;
         G = MANU 'RIGI' A (MOTS 'UX') (PROG 6.) ;
         U = RESO (K ET G) (FORC FY 8. B) ; UA = EXTR U UX A ; UB = EXTR U UY B ;");
    // 10 ua - 2 ub = 0 and -2 ua + 3 ub = 8.
    close(r.real("UA"), 16.0 / 26.0, 1e-12);
    close(r.real("UB"), 80.0 / 26.0, 1e-12);
}

#[test]
fn unsymmetric_matrices_are_not_solved() {
    let start = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = MANU SEG2 A B ; H = BLOQ UX A ;
                 F = MANU CHPO B 1 'FX' 1. ;";
    for matrix in ["'QUEL' (PROG 1. 2. 3. 4.)", "'ANTI' (PROG 0. 7. 0.)"] {
        // Scaled or united, the matrix stays unsymmetric.
        for solve in ["RESO (K ET H) F", "RESO 'ITER' (K ET H) F", "RESO ((2. * K) ET H) F"] {
            let e = fails(
                &format!("{start} K = MANU 'RIGI' L (MOTS 'UX') {matrix} ; U = {solve} ;"),
                ErrorKind::Unsupported,
            );
            assert!(e.message.contains("non symetrique"), "{e}");
        }
    }
    // 'QUEL' with symmetric terms is an ordinary matrix.
    let r = ok(&format!(
        "{start} K = MANU 'RIGI' L (MOTS 'UX') 'QUEL' (PROG 2. -1. -1. 2.) ; U = RESO (K ET H) F ;
         UB = EXTR U UX B ;"
    ));
    close(r.real("UB"), 0.5, 1e-13);
}

#[test]
fn given_matrices_are_checked() {
    let start = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = MANU SEG2 A B ;";
    for (tail, kind) in [
        ("K = MANU 'RIGI' L (MOTS 'UX') (PROG 1. 2. 3. 4.) ;", ErrorKind::Value),
        ("K = MANU 'RIGI' L (MOTS 'UX') 'ANTI' (PROG 1. 2. 0.) ;", ErrorKind::Value),
        ("K = MANU 'RIGI' L (MOTS 'UX') 'QUEL' (PROG 1. 2. 3.) ;", ErrorKind::Value),
        ("K = MANU 'RIGI' L (MOTS 'UX') (PROG 1. 2.) ;", ErrorKind::Value),
        ("K = MANU 'RIGI' L (MOTS 'ZZ') (PROG 1. 2. 3.) ;", ErrorKind::Unsupported),
        ("K = MANU 'RIGI' L (MOTS 'LX') (PROG 1. 2. 3.) ;", ErrorKind::Unsupported),
        ("K = MANU 'RIGI' L (MOTS 'UX') 'DUAL' (MOTS 'FY') (PROG 1. 2. 3.) ;", ErrorKind::Unsupported),
        ("K = MANU 'RIGI' L (MOTS 'UX' 'UX') (PROG 1. 2. 3. 4. 5. 6. 7. 8. 9. 10.) ;", ErrorKind::Operand),
        ("K = MANU 'RIGI' L (MOTS 'UX') (MOTS 'UX') (MOTS 'UX') (PROG 1. 2. 3.) ;", ErrorKind::Value),
        ("K = MANU 'RIGI' L (MOTS 'UX') ;", ErrorKind::Operand),
        ("K = MANU 'RIGI' 'TYPE' 'TRUC' L (MOTS 'UX') (PROG 1. 2. 3.) ;", ErrorKind::Unsupported),
        ("K = MANU 'RIGI' (MANU CHPO L 1 'UX' 1.) ;", ErrorKind::Unsupported),
    ] {
        fails(&format!("{start} {tail}"), kind);
    }
}

#[test]
fn mode_words_of_the_notice() {
    let square = "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ; V = (DROI 1 (0. 0.) (1. 0.)) TRAN 1 (0. 1.) ;";
    for words in [
        "MECANIQUE",
        "MECANIQUE QUA4",
        "MECANIQUE ISOTROPE",
        "MECANIQUE ORTHOTROPE",
        "MECANIQUE PLASTIQUE ISOTROPE",
        "MECANIQUE ENDOMMAGEMENT MAZARS",
        "LIQUIDE MECANIQUE",
        "MECANIQUE LIQUIDE",
        "LIQUIDE",
    ] {
        ok(&format!("{square} MO = MODE V {words} ;"));
    }
    ok("OPTI DIME 2 ELEM SEG2 ; L = DROI 2 (0. 0.) (1. 0.) ; MO = MODE L LIQUIDE MECANIQUE RACCORD RAC2 ;");
    for words in [
        "MECANIQUE VISCOPLASTIQUE",
        "MECANIQUE VISCOELASTIQUE MAXWELL",
        "MECANIQUE NON_LINEAIRE",
        "MECANIQUE ELASTIQUE NON_LINEAIRE",
        "MECANIQUE FLUAGE",
        "EULER",
        "DIFFUSION ADVECTION",
        "MECANIQUE MECANIQUE",
        "LIQUIDE MECANIQUE VISCOPLASTIQUE",
    ] {
        fails(&format!("{square} MO = MODE V {words} ;"), ErrorKind::Unsupported);
    }
}

/// `VISC` is the viscosity of the fluid in the pores; `VISQ`, its former name, is
/// still read. Steady flow: `p` varies linearly whatever the mobility, and the
/// flux is `PERM / VISC` times the gradient.
#[test]
fn porous_viscosity() {
    let flux = |viscosity: &str| {
        format!(
            "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 2. ; L = DROI 2 A B ; MO = MODE L POREUX ;
             MA = MATE MO YOUN 1.E7 NU 0.25 COB 0.9 MOB 5.E7 PERM 1.E-12 {viscosity} ;
             BU = BLOQ UX B ; BP = BLOQ P A ; BB = BLOQ P B ; HH = COND MO MA ;
             U = RESO (HH ET BP ET BB) (DEPI BB 3.E4) ; Q = EXTR (REAC BB U) FP B ;"
        )
    };
    let expected = 1e-12 / 1e-3 * 3e4 / 2.0;
    for name in ["VISC", "VISQ"] {
        close(ok(&flux(&format!("{name} 1.E-3"))).real("Q"), expected, 1e-10);
    }
    fails(&flux("VISC 1.E-3 VISQ 1.E-3"), ErrorKind::Model);
    assert!(fails(&flux("VISC -1."), ErrorKind::Value).message.contains("VISC"));
    fails(&flux("VISC 0."), ErrorKind::Value);
}

/// Uniaxial tension of a bar. With `ATRA` negative, `1 - D` is
/// `KTR0 / e exp(BTRA (KTR0 - e))`, or below -10 `KTR0 (BTRA - e) / e / (BTRA - KTR0)`.
#[test]
fn mazars_regularised_tension() {
    const YOUNG: f64 = 3e10;
    const K0: f64 = 1e-4;
    let bar = |atra: f64, btra: f64, strains: &[f64]| {
        let list = |v: &[f64]| v.iter().map(|x| format!("{x:?}")).collect::<Vec<_>>().join(" ");
        let times: Vec<f64> = (0..=strains.len()).map(|i| i as f64).collect();
        let reads: String = (1..=strains.len())
            .map(|k| format!("S{k} = MAXI (EXCO EFFX (TAB.CONTRAINTES. {k})) ; "))
            .collect();
        format!(
            "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 0. 0. ; L = DROI 1 A B ;
             MO = MODE L MECANIQUE ENDOMMAGEMENT MAZARS BARR ;
             TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO YOUN {YOUNG:E} NU 0.2 KTR0 {K0:E}
             ATRA {atra:?} BTRA {btra:?} ACOM 1.2 BCOM 2000. BETA 1.06 SECT 1. ;
             CB = BLOQ UX B ; TAB.BLOCAGES_MECANIQUES = (BLOQ UX A) ET (BLOQ UY L) ET (BLOQ UZ L) ET CB ;
             TAB.PRECISION = 1.E-10 ; TAB.TEMPS_CALCULES = PROG {} ;
             TAB.CHARGEMENT = CHAR DIMP (DEPI CB 1.) (EVOL MANU (PROG {}) (PROG 0. {})) ;
             PASAPAS TAB ; {reads}",
            list(&times[1..]),
            list(&times),
            list(strains)
        )
    };
    // Below the threshold, two points of softening, unloading along the secant.
    let strains = [0.5e-4, 1.5e-4, 4e-4, 2e-4];
    let largest = [0.5e-4, 1.5e-4, 4e-4, 4e-4];
    let exponential = |y: f64| if y <= K0 { 1.0 } else { K0 / y * (-5e3 * (y - K0)).exp() };
    let r = ok(&bar(-0.5, 5e3, &strains));
    for (k, (&e, &y)) in (1..).zip(strains.iter().zip(&largest)) {
        close(r.real(&format!("S{k}")), exponential(y) * YOUNG * e, 1e-8);
    }
    let linear = |y: f64| if y <= K0 { 1.0 } else { K0 * (1e-3 - y) / y / (1e-3 - K0) };
    let r = ok(&bar(-20.0, 1e-3, &strains));
    for (k, (&e, &y)) in (1..).zip(strains.iter().zip(&largest)) {
        close(r.real(&format!("S{k}")), linear(y) * YOUNG * e, 1e-8);
    }
    // Past the strain of complete damage, next to nothing is left.
    let r = ok(&bar(-20.0, 1e-3, &[2e-3]));
    assert!(r.real("S1").abs() < 2e-6 * YOUNG * K0, "{}", r.real("S1"));
    for (atra, btra) in [(-10.0, 1e-3), (-20.0, K0), (-20.0, 5e-5), (-0.5, -1.0)] {
        let e = fails(&bar(atra, btra, &[1e-4]), ErrorKind::Model);
        assert!(e.message.contains("ENDOMMAGEMENT"), "{e}");
    }
}

/// What needs symmetry refuses given terms that lack it, names where they come from,
/// and does not blame `SORET`.
#[test]
fn unsymmetric_matrices_have_no_modes() {
    let start = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = MANU SEG2 A B ; H = BLOQ UX A ;
                 S = MANU 'RIGI' L (MOTS 'UX') (PROG 4. 1. 3.) ; F = MANU CHPO B 1 'FX' 1. ;";
    for given in ["'QUEL' (PROG 4. 1. 2. 3.)", "'ANTI' (PROG 0. 7. 0.)"] {
        for used in [
            "T = VIBR PROCHE 0.1 K S ;",
            "T = VIBR PROCHE 0.1 S K ;",
            "T = VIBR PROCHE 0.1 (2. * K) S ;",
            "U = KRES (K ET H) F 'CG' ;",
            "KI = IMPE K RAIDEUR ;",
            "C = BLOQ MAXI UX B ; U = RESO (K ET H ET C) (F ET (DEPI C 1.)) ;",
        ] {
            let e = fails(
                &format!("{start} K = MANU 'RIGI' L (MOTS 'UX') {given} ; {used}"),
                ErrorKind::Unsupported,
            );
            assert!(e.message.contains("non symetrique (MANU RIGI ANTI ou QUEL)"), "{used}: {e}");
        }
    }
    // The same operators take the sound one.
    ok(&format!("{start} T = VIBR PROCHE 0.1 S S ; U = KRES (S ET H) F 'CG' ; KI = IMPE S RAIDEUR ;"));
}

/// `REST` and `IMPE` build new matrices: an unsymmetric one stays refused, and a
/// symmetric one is still solved.
#[test]
fn given_matrices_keep_their_symmetry_through_archives_and_impedance() {
    let start = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = MANU SEG2 A B ;
                 F = MANU CHPO B 1 'FX' 1. ;";
    let file = std::env::temp_dir().join(format!("gibiane-unsym-{}.sauv", std::process::id()));
    let file = file.display();
    let stored = format!("OPTI SAUV '{file}' ; SAUV K F B ; OUBL K ; OPTI REST '{file}' ; REST ;");
    let routes = [
        ("", "K"),
        (stored.as_str(), "K"),
        ("", "(IMPE K RAIDEUR)"),
        (stored.as_str(), "(IMPE K RAIDEUR)"),
        ("Z = IMPE K RAIDEUR ;", "(2. * Z)"),
    ];
    let solvers = ["RESO", "KRES", "RESO 'ITER'"];
    for (prepare, matrix) in routes {
        for solve in solvers {
            for given in ["'QUEL' (PROG 4. 1. 2. 3.)", "'ANTI' (PROG 0. 7. 0.)"] {
                let e = fails(
                    &format!(
                        "{start} K = MANU 'RIGI' L (MOTS 'UX') {given} ; {prepare} U = {solve} {matrix} F ;"
                    ),
                    ErrorKind::Unsupported,
                );
                assert!(e.message.contains("non symetrique"), "{matrix} {solve} {given}: {e}");
            }
            // [4 1; 1 3] u = [0; 1].
            let r = ok(&format!(
                "{start} K = MANU 'RIGI' L (MOTS 'UX') (PROG 4. 1. 3.) ; {prepare} U = {solve} {matrix} F ;
                 UB = EXTR U UX B ;"
            ));
            let twice = if matrix.contains('*') { 0.5 } else { 1.0 };
            close(r.real("UB"), twice * 4.0 / 11.0, 1e-10);
        }
    }
    // Mass and damping given unsymmetric, beside a sound stiffness.
    for part in ["MASSE", "AMORTISSEMENT"] {
        let harmonic = |given: &str| {
            format!(
                "{start} K = MANU 'RIGI' L (MOTS 'UX') (PROG 40. 1. 30.) ;
                 M = MANU 'RIGI' L (MOTS 'UX') {given} ;
                 U = RESO ((IMPE K RAIDEUR) ET (IMPE M 2. {part})) F ;"
            )
        };
        let e = fails(&harmonic("'QUEL' (PROG 4. 1. 2. 3.)"), ErrorKind::Unsupported);
        assert!(e.message.contains("non symetrique"), "{part}: {e}");
        ok(&harmonic("(PROG 4. 1. 3.)"));
    }
    std::fs::remove_file(file.to_string()).unwrap();
}

/// A scale that rounds every term to zero does not make an unsymmetric matrix
/// symmetric.
#[test]
fn vanishing_scales_keep_unsymmetric_matrices_refused() {
    let start = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = MANU SEG2 A B ;
                 F = MANU CHPO B 1 'FX' 1. ; H = MANU 'RIGI' L (MOTS 'UX') (PROG 4. 1. 3.) ;";
    let file = std::env::temp_dir().join(format!("gibiane-vanishing-{}.sauv", std::process::id()));
    let file = file.display();
    let stored = format!("OPTI SAUV '{file}' ; SAUV Z F B H ; OUBL Z ; OPTI REST '{file}' ; REST ;");
    let routes = [
        "K",
        "(K ET H)",
        "(IMPE K RAIDEUR)",
        "((IMPE K RAIDEUR) ET (IMPE H RAIDEUR))",
        "((IMPE K 0. MASSE) ET (IMPE H RAIDEUR))",
        "((IMPE K 0. AMORTISSEMENT) ET (IMPE H RAIDEUR))",
    ];
    for given in ["'QUEL' (PROG 4. 1. 2. 3.)", "'ANTI' (PROG 0. 7. 0.)"] {
        // Zero, and two factors whose product is below the smallest real.
        for scale in ["0. * K0", "1.E-200 * (1.E-200 * K0)"] {
            for route in routes {
                for archive in ["", stored.as_str()] {
                    for solve in ["RESO", "KRES"] {
                        let e = fails(
                            &format!(
                                "{start} K0 = MANU 'RIGI' L (MOTS 'UX') {given} ; K = {scale} ;
                                 Z = {route} ; {archive} U = {solve} Z F ;"
                            ),
                            ErrorKind::Unsupported,
                        );
                        assert!(e.message.contains("non symetrique"), "{given} {scale} {route} {solve}: {e}");
                    }
                }
            }
        }
    }
    // The symmetric matrix that vanishes beside `H` leaves its solution.
    for matrix in ["(K ET H)", "((IMPE K RAIDEUR) ET (IMPE H RAIDEUR))"] {
        let r = ok(&format!("{start} K = 0. * H ; U = RESO {matrix} F ; UB = EXTR U UX B ;"));
        close(r.real("UB"), 4.0 / 11.0, 1e-10);
    }
    std::fs::remove_file(file.to_string()).unwrap();
}

#[test]
fn thermal_results_beyond_the_reals_are_refused() {
    let case = |op: &str, mode: &str, material: &str| {
        let program = solid(mode).replace(&format!("YOUN {E:E} NU {NU} ALPH {ALPHA:E}"), material);
        let e = fails(&format!("{program} S = {op} MO MA TE ;"), ErrorKind::Value);
        assert!(e.message.contains("non finie"), "{op} {mode}: {e}");
    };
    for mode in ["DEFO", "CONT", "AXIS", "TRID"] {
        for op in ["EPTH", "THET"] {
            case(op, mode, "YOUN 1. NU 0. ALPH 1.E308");
        }
        case("THET", mode, "YOUN 1.E308 NU 0. ALPH 1.");
    }
    let bar = "OPTI DIME 2 ELEM SEG2 ; L = DROI 1 (0. 0.) (1. 0.) ; MO = MODE L MECANIQUE BARR ;
               TE = MANU CHML MO 'T' 10. ;";
    for (op, material) in [("EPTH", "YOUN 1. ALPH 1.E308"), ("THET", "YOUN 1.E308 ALPH 1.")] {
        fails(&format!("{bar} S = {op} MO (MATE MO {material} SECT 1.) TE ;"), ErrorKind::Value);
    }
}

#[test]
fn contradictory_behaviours_are_refused() {
    let square = "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ; V = (DROI 1 (0. 0.) (1. 0.)) TRAN 1 (0. 1.) ;";
    for words in [
        "MECANIQUE ENDOMMAGEMENT MAZARS ORTHOTROPE",
        "MECANIQUE ORTHOTROPE ENDOMMAGEMENT MAZARS",
        "MECANIQUE PLASTIQUE PARFAIT ORTHOTROPE",
        "MECANIQUE ORTHOTROPE PLASTIQUE PARFAIT",
        "MECANIQUE ENDOMMAGEMENT MAZARS PLASTIQUE",
        "MECANIQUE PLASTIQUE ENDOMMAGEMENT MAZARS",
        "MECANIQUE ELASTIQUE ISOTROPE ORTHOTROPE",
        "MECANIQUE ORTHOTROPE ISOTROPE",
    ] {
        let e = fails(&format!("{square} MO = MODE V {words} ;"), ErrorKind::Model);
        assert!(e.message.contains("contredit"), "{words}: {e}");
    }
}

/// `DIAGNEG` reads a given matrix as the solvers do: by its stored terms, not by
/// its scale.
#[test]
fn diagneg_counts_given_matrices() {
    let start = "OPTI DIME 2 ; A = 0. 0. ; D = MOTS 'UX' 'UY' ;";
    let file = std::env::temp_dir().join(format!("gibiane-diagneg-{}.sauv", std::process::id()));
    let file = file.display();
    let stored = format!("OPTI SAUV '{file}' ; SAUV K A ; OUBL K ; OPTI REST '{file}' ; REST ;");
    for archive in ["", stored.as_str()] {
        // Eigenvalues 4 and -2; -1 and -1; and the two of the second on y alone.
        for (given, matrix, negative) in [
            ("(PROG 1. 3. 1.)", "K", 1),
            ("'QUEL' (PROG 1. 3. 3. 1.)", "K", 1),
            ("'QUEL' (PROG 1. 3. 3. 1.)", "(-1. * K)", 1),
            ("(PROG -1. 0. -1.)", "K", 2),
            ("(PROG -1. 0. -1.)", "(K ET (BLOQ UX A))", 1),
            ("(PROG -1. 0. -1.)", "(-1. * K)", 0),
        ] {
            let r = ok(&format!("{start} K = MANU 'RIGI' A D {given} ; {archive} N = DIAGNEG {matrix} ;"));
            assert_eq!(r.int("N"), negative, "{given} {matrix} {archive}");
        }
        for given in ["'QUEL' (PROG 1. 2. 3. 4.)", "'ANTI' (PROG 0. 7. 0.)"] {
            for matrix in ["K", "(K ET (BLOQ UX A))", "(0. * K)", "(1.E-200 * (1.E-200 * K))"] {
                let e = fails(
                    &format!("{start} K = MANU 'RIGI' A D {given} ; {archive} N = DIAGNEG {matrix} ;"),
                    ErrorKind::Unsupported,
                );
                assert!(e.message.contains("non symetrique"), "{given} {matrix} {archive}: {e}");
            }
        }
    }
    std::fs::remove_file(file.to_string()).unwrap();
}
