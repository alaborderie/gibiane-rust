//! Wave 20-C: `YOUN`, `NU` and `ALPH` as `EVOLUTION` of the temperature, `TINI`,
//! and the hardening curves `TRAC` and `ECRO`. Every expected value is a closed
//! form, or the same program with a constant material.

mod common;

use common::{Scalars, fails, ok};
use gibiane_core::ErrorKind::{self, Model, Operand, Unsupported, Value};

#[track_caller]
fn refused(source: &str, kind: ErrorKind, word: &str) {
    let e = fails(source, kind);
    assert!(e.to_string().contains(word), "{e}");
}

#[track_caller]
fn close(got: f64, expected: f64, tolerance: f64) {
    assert!((got - expected).abs() <= tolerance * expected.abs().max(1e-30), "{got} != {expected}");
}

/// `E` falls from 1000 at T = 0 to 250 at T = 100.
const YOUNG: &str = "EY = EVOL MANU 'T' (PROG 0. 100.) 'YOUN' (PROG 1000. 250.) ;";

/// `(sigma L / (E1 - E0)) ln(E1 / E0)`, the lengthening of a bar whose `E` goes
/// linearly from `E0` to `E1`.
fn log_compliance(stress: f64, length: f64) -> f64 {
    stress * length / (250.0 - 1000.0) * (250.0f64 / 1000.0).ln()
}

/// A bar of length 2 with `T = 50 x`, pulled by a stress of 6.
fn graded_bar(elements: usize) -> String {
    format!(
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; L = DROI {elements} A B ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; {YOUNG}
         MA = MATE MO 'YOUN' EY 'SECT' 0.5 ;
         T = NOMC 'T' ((COOR 1 L) * 50.) ;
         BL = (BLOQ UX A) ET (BLOQ UY L) ; F = FORC FX 3. B ;"
    )
}

#[test]
fn a_graded_bar_has_the_logarithmic_compliance() {
    let exact = log_compliance(6.0, 2.0);
    let mut errors = Vec::new();
    for n in [8, 64] {
        let r = ok(&format!(
            "{} MT = VARI 'NUAG' MO T MA ; U = RESO ((RIGI MO MT) ET BL) F ; UB = EXTR U UX B ;
             TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = BL ;
             ONE = EVOL MANU (PROG 0. 1.) (PROG 1. 1.) ;
             TAB.CHARGEMENT = (CHAR 'MECA' F ONE) ET (CHAR 'T' T ONE) ;
             TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ; UP = EXTR (TAB.DEPLACEMENTS. 1) UX B ;",
            graded_bar(n)
        ));
        close(r.real("UP"), r.real("UB"), 1e-10);
        errors.push((r.real("UB") - exact).abs() / exact);
    }
    // Second order: eight times smaller elements, 64 times smaller error.
    assert!(errors[1] < 1e-4 && errors[0] / errors[1] > 50.0, "{errors:?}");
}

/// The same bar as a strip of solids with `NU = 0`, in plane stress and in 3D.
#[test]
fn a_graded_strip_and_block_have_the_logarithmic_compliance() {
    let strip = "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; A = 0. 0. ; B = 2. 0. ;
         L = DROI 64 A B ; S = L TRAN 1 (0. 0.5) ; MO = MODE S MECANIQUE ELASTIQUE ;
         END = POIN S DROI (2. 0.) (2. 0.5) 1.E-6 ; START = POIN S DROI (0. 0.) (0. 0.5) 1.E-6 ;
         BL = (BLOQ UX START) ET (BLOQ UY S) ; F = FORC FX 3. END ; C = END POIN 1 ;";
    let block = "OPTI DIME 3 ELEM CUB8 ; A = 0. 0. 0. ; B = 2. 0. 0. ; L = DROI 64 A B ;
         S = L TRAN 1 (0. 1. 0.) ; V = S VOLU 1 TRAN (0. 0. 0.5) ; MO = MODE V MECANIQUE ELASTIQUE ;
         END = POIN V PLAN (2. 0. 0.) (2. 1. 0.) (2. 0. 1.) 1.E-6 ;
         START = POIN V PLAN (0. 0. 0.) (0. 1. 0.) (0. 0. 1.) 1.E-6 ;
         BL = (BLOQ UX START) ET (BLOQ UY V) ET (BLOQ UZ V) ; F = FORC FX 3. END ; C = END POIN 1 ;";
    for mesh in [strip, block] {
        let r = ok(&format!(
            "{mesh} {YOUNG} MA = MATE MO 'YOUN' EY 'NU' 0. ;
             T = NOMC 'T' ((COOR 1 (EXTR MO 'MAIL')) * 50.) ;
             U = RESO ((RIGI MO (VARI 'NUAG' MO T MA)) ET BL) F ; UB = EXTR U UX C ;"
        ));
        close(r.real("UB"), log_compliance(6.0, 2.0), 1e-4);
    }
}

/// Under a uniform temperature, tables of `E` and `NU` give what the constants
/// read in them give, in every mode and for the laws that keep a state.
#[test]
fn a_uniform_temperature_gives_the_constant_material() {
    let meshes = [
        ("PLAN CONT", "MODE S MECANIQUE ELASTIQUE", ""),
        ("PLAN DEFO", "MODE S MECANIQUE ELASTIQUE", ""),
        ("AXIS", "MODE S MECANIQUE ELASTIQUE", ""),
        ("PLAN CONT", "MODE S MECANIQUE ELASTIQUE PLASTIQUE ISOTROPE", "'SIGY' 1. 'H' 50."),
        ("PLAN DEFO", "MODE S MECANIQUE ELASTIQUE PLASTIQUE CINEMATIQUE", "'SIGY' 1. 'H' 50."),
        ("AXIS", "MODE S MECANIQUE ELASTIQUE FLUAGE NORTON", "'AF1' 1.E-3 'AF2' 2. 'AF3' 1. 'SMAX' 100."),
        (
            "PLAN DEFO",
            "MODE S MECANIQUE ELASTIQUE VISCOPLASTIQUE CHABOCHE",
            "'SIGY' 1. 'K' 10. 'N' 3. 'A' 1. 'C' 100. 'B' 5. 'Q' 1.",
        ),
    ];
    let tables = "EY = EVOL MANU 'T' (PROG 0. 100.) 'YOUN' (PROG 1000. 250.) ;
                  EN = EVOL MANU 'T' (PROG 0. 100.) 'NU' (PROG 0.2 0.4) ;";
    for (mode, model, law) in meshes {
        let [down, across] = if mode == "AXIS" { ["UZ", "UR"] } else { ["UY", "UX"] };
        let [sy, sx] = if mode == "AXIS" { ["SMZZ", "SMRR"] } else { ["SMYY", "SMXX"] };
        let run = |elastic: &str| {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM QUA4 MODE {mode} ; A = 1. 0. ; B = 2. 0. ; L = DROI 1 A B ;
                 S = L TRAN 1 (0. 1.) ; MO = {model} ; {tables}
                 MA = MATE MO {elastic} {law} ;
                 BL = (BLOQ {down} L) ET (BLOQ {across} A) ; TOP = POIN S DROI (1. 1.) (2. 1.) 1.E-6 ;
                 BT = BLOQ {down} TOP ; T = MANU CHPO S 1 T 40. ; ONE = EVOL MANU (PROG 0. 1.) (PROG 1. 1.) ;
                 UP = EVOL MANU (PROG 0. 1.) (PROG 0. 1.) ;
                 TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
                 TAB.BLOCAGES_MECANIQUES = BL ET BT ;
                 TAB.CHARGEMENT = (CHAR 'DIMP' (DEPI BT 0.01) UP) ET (CHAR 'T' T ONE) ;
                 TAB.TEMPS_CALCULES = PROG 0. PAS 0.25 1. ; TAB.PRECISION = 1.E-10 ; PASAPAS TAB ;
                 S4 = TAB.CONTRAINTES. 4 ; SY = MAXI (EXCO S4 {sy}) ; SX = MAXI (EXCO S4 {sx}) 'ABS' ;"
            ));
            (r.real("SY"), r.real("SX"))
        };
        // At T = 40: E = 700, NU = 0.28.
        let (table, constant) = (run("'YOUN' EY 'NU' EN"), run("'YOUN' 700. 'NU' 0.28"));
        assert!(constant.0.abs() > 0.5, "{mode} {model}: {constant:?}");
        close(table.0, constant.0, 1e-9);
        assert!((table.1 - constant.1).abs() < 1e-7 * constant.0.abs(), "{mode} {model}: {table:?}");
    }
}

/// A bar under a constant force that is heated: the stiffness of each time is
/// used, including by the steps that would reuse a factorised matrix.
#[test]
fn the_stiffness_follows_the_temperature_in_time() {
    let r = ok(&format!(
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; L = DROI 4 A B ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; {YOUNG} MA = MATE MO 'YOUN' EY 'SECT' 0.5 ;
         T = MANU CHPO L 1 T 100. ; BL = (BLOQ UX A) ET (BLOQ UY L) ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = BL ;
         TAB.CHARGEMENT = (CHAR 'MECA' (FORC FX 3. B) (EVOL MANU (PROG 0. 1.) (PROG 1. 1.)))
                          ET (CHAR 'T' T (EVOL MANU (PROG 0. 2.) (PROG 0. 1.))) ;
         TAB.TEMPS_CALCULES = PROG 0. 1. 2. ; PASAPAS TAB ;
         U0 = EXTR (TAB.DEPLACEMENTS. 0) UX B ; U1 = EXTR (TAB.DEPLACEMENTS. 1) UX B ;
         U2 = EXTR (TAB.DEPLACEMENTS. 2) UX B ;"
    ));
    for (name, young) in [("U0", 1000.0), ("U1", 625.0), ("U2", 250.0)] {
        close(r.real(name), 6.0 * 2.0 / young, 1e-10);
    }
}

/// Heated thermo-mechanically: a thermal model gives the temperatures, and both
/// `E(T)` and the expansion follow them.
#[test]
fn a_computed_temperature_drives_the_moduli_and_the_expansion() {
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
         S = L TRAN 1 (0. 1.) ; {YOUNG} AL = EVOL MANU 'T' (PROG 0. 100.) 'ALPH' (PROG 1.E-5 3.E-5) ;
         MT = MODE S THERMIQUE ; MM = MODE S MECANIQUE ELASTIQUE ;
         MA = (MATE MT 'K' 1. 'RHO' 1. 'C' 1. 'TINI' 0.) ET (MATE MM 'YOUN' EY 'NU' 0.3 'ALPH' AL) ;
         BL = (BLOQ UY L) ET (BLOQ UX A) ; BT = BLOQ T S ;
         TAB = TABL ; TAB.MODELE = MT ET MM ; TAB.CARACTERISTIQUES = MA ;
         TAB.BLOCAGES_MECANIQUES = BL ; TAB.BLOCAGES_THERMIQUES = BT ;
         TAB.CHARGEMENT = CHAR 'TIMP' (DEPI BT 50.) (EVOL MANU (PROG 0. 1.) (PROG 1. 1.)) ;
         TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;
         U = EXTR (TAB.DEPLACEMENTS. 1) UX B ; T = EXTR (TAB.TEMPERATURES. 1) T B ;"
    ));
    close(r.real("T"), 50.0, 1e-10);
    // Free expansion: a(50) * 50.
    close(r.real("U"), 2e-5 * 50.0, 1e-10);
}

/// `a(T) (T - TALP) - a(TREF) (TREF - TALP)` with and without `TALP`, and
/// `EPTH` / `THET` at their own temperature.
#[test]
fn secant_expansion_is_taken_from_talp() {
    let alpha = |t: f64| 1e-5 + 2e-7 * t;
    let base = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; EY = EVOL MANU 'T' (PROG 0. 100.) 'YOUN' (PROG 1000. 250.) ;
         AL = EVOL MANU 'T' (PROG 0. 100.) 'ALPH' (PROG 1.E-5 3.E-5) ;";
    for (talp, given) in [("", None), ("'TALP' -20.", Some(-20.0))] {
        let r = ok(&format!(
            "{base} MA = MATE MO 'YOUN' 1. 'ALPH' AL 'SECT' 1. {talp} ;
             BL = (BLOQ UX A) ET (BLOQ UY L) ;
             T0 = MANU CHPO L 1 T 20. ; T1 = MANU CHPO L 1 T 80. ;
             TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = BL ;
             TAB.CHARGEMENT = CHAR 'T' T1 (EVOL MANU (PROG 0. 1.) (PROG 1. 1.)) ;
             TAB.TALPHA_REFERENCE = T0 ; TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;
             U = EXTR (TAB.DEPLACEMENTS. 1) UX B ;"
        ));
        let from = given.unwrap_or(20.0);
        close(r.real("U"), alpha(80.0) * (80.0 - from) - alpha(20.0) * (20.0 - from), 1e-10);
    }
    let r = ok(&format!(
        "{base} MA = MATE MO 'YOUN' EY 'ALPH' AL 'SECT' 2. 'TALP' 10. ;
         T1 = MANU CHPO L 1 T 80. ; E = EPTH MO MA T1 ; X = MAXI E 'ABS' ;
         S = THET MO MA T1 ; F = MAXI S 'ABS' ;"
    ));
    let strain = alpha(80.0) * 70.0;
    close(r.real("X"), strain, 1e-12);
    close(r.real("F"), strain * 400.0 * 2.0, 1e-12);
}

#[test]
fn constant_tables_need_no_temperature_and_archives_keep_tables() {
    let file = std::env::temp_dir().join(format!("gibiane-wave20c-{}.sauv", std::process::id()));
    let path = file.display();
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; C = EVOL MANU (PROG 0.) (PROG 500.) ;
         MA = MATE MO 'YOUN' C 'SECT' 1. ; BL = (BLOQ UX A) ET (BLOQ UY L) ;
         U = RESO ((RIGI MO MA) ET BL) (FORC FX 2. B) ; UB = EXTR U UX B ;");
    close(r.real("UB"), 2.0 / 500.0, 1e-14);
    let solve = "MT = VARI 'NUAG' MO T MA ; U = RESO ((RIGI MO MT) ET BL) F ; UB = EXTR U UX B ;";
    let direct = ok(&format!("{} {solve}", graded_bar(4)));
    ok(&format!("{} OPTI SAUV '{path}' ; SAUV MO MA T BL F B ;", graded_bar(4)));
    let restored = ok(&format!("OPTI REST '{path}' ; REST ; {solve}"));
    std::fs::remove_file(&file).unwrap();
    assert_eq!(direct.real("UB"), restored.real("UB"));
}

#[test]
fn variable_materials_refuse_what_they_cannot_do() {
    let bar = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ;";
    let mate = |law: &str, material: &str| format!("{bar} C = EVOL MANU {law} ; MA = MATE MO {material} ;");
    refused(&mate("'T' (PROG 0. 1.) 'YOUN' (PROG 1. -1.)", "'YOUN' C"), Value, "hors limites");
    refused(&mate("'T' (PROG 0. 1.) 'YOUN' (PROG 1. 0.)", "'YOUN' C"), Value, "hors limites");
    refused(&mate("'T' (PROG 0. 1.) 'NU' (PROG 0.3 0.5)", "'NU' C"), Value, "hors limites");
    refused(&mate("'T' (PROG 0. 1.) 'NU' (PROG -1. 0.)", "'NU' C"), Value, "hors limites");
    refused(&mate("'T' (PROG 1. 0.) 'ALPH' (PROG 1. 2.)", "'ALPH' C"), Value, "croissantes");
    refused(&mate("'X' (PROG 0. 1.) 'YOUN' (PROG 1. 2.)", "'YOUN' C"), Operand, "temperature T");
    refused(&mate("'T' (PROG 0. 1.) 'NU' (PROG 0.1 0.2)", "'YOUN' C"), Operand, "'YOUN'");
    refused(&mate("'T' (PROG 0. 1.) 'YOUN' (PROG 1. 2.)", "'YOUN' C 'YOUN' 3."), Operand, "deux fois");
    refused(&mate("'T' (PROG 0. 1.) 'SECT' (PROG 1. 2.)", "'SECT' C"), Unsupported, "SECT");
    let varying = "'T' (PROG 0. 1.) 'YOUN' (PROG 1. 2.)";
    let held = "'YOUN' C 'SECT' 1. ; BL = (BLOQ UX A) ET (BLOQ UY L)";
    refused(&format!("{} K = RIGI MO MA ;", mate(varying, held)), Unsupported, "sans temperature");
    refused(
        &format!(
            "{} TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = BL ;
             TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;",
            mate(varying, held)
        ),
        Operand,
        "aucune temperature",
    );
    let beam = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
         MO = MODE L MECANIQUE ELASTIQUE POUT ; C = EVOL MANU 'T' (PROG 0. 1.) 'YOUN' (PROG 1. 2.) ;";
    refused(&format!("{beam} MA = MATE MO 'YOUN' C ;"), Unsupported, "parametre YOUN variable");
    let ortho = "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ; S = L TRAN 1 (0. 1.) ;
         MO = MODE S MECANIQUE ELASTIQUE ORTHOTROPE ; C = EVOL MANU 'T' (PROG 0. 1.) 'ALPH' (PROG 1. 2.) ;";
    fails(&format!("{ortho} MA = MATE MO 'ALPH' C ;"), Model);
}

/// A bar heated at one end; `start` gives the initial temperatures, if any.
fn heating(material: &str, start: &str) -> String {
    format!(
        "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 1. ; L = DROI 4 A B ;
         MO = MODE L THERMIQUE ; MA = {material} ; BL = BLOQ T A ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_THERMIQUES = BL ;
         TAB.CHARGEMENT = CHAR 'TIMP' (DEPI BL 100.) (EVOL MANU (PROG 0. 1.) (PROG 1. 1.)) ;
         {start} TAB.TEMPS_CALCULES = PROG 0. PAS 0.1 0.5 ; PASAPAS TAB ;
         X = EXTR (TAB.TEMPERATURES. 5) T B ;"
    )
}

#[test]
fn tini_starts_a_transient_and_temperatures_0_wins() {
    let at = |t: f64| format!("TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO L 1 T {t:?} ;");
    let plain = "MATE MO 'K' 1. 'RHO' 1. 'C' 1.";
    let tini = "MATE MO 'K' 1. 'RHO' 1. 'C' 1. 'TINI' 20.";
    let explicit = ok(&heating(plain, &at(20.0))).real("X");
    assert_eq!(ok(&heating(tini, "")).real("X"), explicit);
    let cold = ok(&heating(plain, &at(0.0))).real("X");
    assert_eq!(ok(&heating(tini, &at(0.0))).real("X"), cold);
    assert!(explicit - cold > 1.0);
    refused(&heating(plain, ""), Operand, "TEMPERATURES . 0");
    refused(&heating("MATE MO 'K' 1. 'RHO' 1. 'C' 1. 'TINI' 'CHAUD'", ""), Operand, "TINI");

    let file = std::env::temp_dir().join(format!("gibiane-tini-{}.sauv", std::process::id()));
    let path = file.display();
    let program = heating(tini, "");
    let (before, after) = program.split_once("TAB = TABL ;").unwrap();
    ok(&format!("{before} OPTI SAUV '{path}' ; SAUV MO MA BL L B ;"));
    let restored = ok(&format!("OPTI REST '{path}' ; REST ; TAB = TABL ; {after}"));
    std::fs::remove_file(&file).unwrap();
    assert_eq!(restored.real("X"), explicit);
}

#[test]
fn two_tini_at_one_node_are_refused() {
    let two = "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; M = POIN 1. ; B = POIN 2. ;
         L1 = DROI 1 A M ; L2 = DROI 1 M B ; M1 = MODE L1 THERMIQUE ; M2 = MODE L2 THERMIQUE ;
         MA = (MATE M1 'K' 1. 'RHO' 1. 'C' 1. 'TINI' 1.) ET (MATE M2 'K' 1. 'RHO' 1. 'C' 1. 'TINI' 2.) ;
         TAB = TABL ; TAB.MODELE = M1 ET M2 ; TAB.CARACTERISTIQUES = MA ;
         TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;";
    refused(two, Value, "deux valeurs");
}

/// The traction curve of `ECRO` in small strains, the yield stress against the
/// cumulated plastic strain: (0, 200), (0.0097, 260), (0.0295, 300), then flat.
const TRACTION: &str = "C = EVOL MANU 'E' (PROG 0. 0.001 0.011 0.031) 'S' (PROG 0. 200. 260. 300.) ;
     H Y = ECRO 'HPP' C ;";
const YOUNG_STEEL: f64 = 200_000.0;
const YIELD: [(f64, f64); 3] = [(0.0, 200.0), (0.0097, 260.0), (0.0295, 300.0)];

fn yield_stress(p: f64) -> f64 {
    let i = YIELD.iter().position(|q| q.0 > p).unwrap_or(YIELD.len());
    let (a, b) = (YIELD[i - 1], *YIELD.get(i).unwrap_or(&(f64::INFINITY, YIELD[i - 1].1)));
    if b.0.is_finite() { a.1 + (b.1 - a.1) * (p - a.0) / (b.0 - a.0) } else { a.1 }
}

/// Stress after a strain history of one component, `strain = stress / modulus +
/// factor p`, the yield in that stress being `R(p) / weight`.
fn follow(history: &[f64], modulus: f64, factor: f64, weight: f64) -> Vec<f64> {
    let (mut plastic, mut p) = (0.0, 0.0);
    history
        .iter()
        .map(|&strain| {
            let trial = modulus * (strain - plastic);
            if trial.abs() <= yield_stress(p) / weight * (1.0 + 1e-12) {
                return trial;
            }
            let (mut low, mut high) = (0.0, 1.0);
            for _ in 0..200 {
                let d = 0.5 * (low + high);
                let gap = trial.abs() - modulus * factor * d - yield_stress(p + d) / weight;
                if gap > 0.0 { low = d } else { high = d }
            }
            plastic += factor * low * trial.signum();
            p += low;
            modulus * (strain - plastic)
        })
        .collect()
}

/// Loading over every segment, onto the flat end, unloading into compression and
/// reloading.
const HISTORY: [f64; 9] = [0.0008, 0.004, 0.009, 0.016, 0.04, 0.05, 0.047, 0.02, 0.055];

#[derive(Clone, Copy)]
enum Given {
    Ecro,
    /// The same hardening as total strains: `e = s / E + p`.
    Trac,
}

impl Given {
    fn material(self) -> (String, &'static str) {
        match self {
            Self::Ecro => (TRACTION.to_owned(), "'ECRO' H"),
            Self::Trac => (
                "H = EVOL MANU 'E' (PROG 0. 0.001 0.011 0.031) 'S' (PROG 0. 200. 260. 300.) ; Y = 200000. ;"
                    .to_owned(),
                "'TRAC' H",
            ),
        }
    }
}

/// Runs a unit element with one component of the displacement of one side
/// imposed along `HISTORY`, and returns the named stress at each time.
fn driven(mesh: &str, model: &str, extra: &str, given: Given, component: &str) -> Vec<f64> {
    let (setup, hardening) = given.material();
    let times: Vec<String> = (0..=HISTORY.len()).map(|t| format!("{t}.")).collect();
    let values: Vec<String> = std::iter::once(0.0).chain(HISTORY).map(|v| format!("{v:?}")).collect();
    let (times, values) = (times.join(" "), values.join(" "));
    let r = ok(&format!(
        "{mesh} MO = MODE S MECANIQUE ELASTIQUE {model} PLASTIQUE ISOTROPE ; {setup}
         MA = MATE MO 'YOUN' Y 'NU' 0.3 {hardening} {extra} ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
         TAB.BLOCAGES_MECANIQUES = BL ET BD ;
         TAB.CHARGEMENT = CHAR 'DIMP' (DEPI BD 1.) (EVOL MANU (PROG {times}) (PROG {values})) ;
         TAB.TEMPS_CALCULES = PROG {times} ; TAB.PRECISION = 1.E-10 ; PASAPAS TAB ;
         I = 0 ; OUT = PROG 0. ;
         REPE LOOP {n} ; I = I + 1 ;
           S1 = TAB.CONTRAINTES. I ; OUT = OUT ET (PROG (MAXI (EXCO S1 {component}))) ;
         FIN LOOP ;
         X1 = EXTR OUT 2 ; X2 = EXTR OUT 3 ; X3 = EXTR OUT 4 ; X4 = EXTR OUT 5 ; X5 = EXTR OUT 6 ;
         X6 = EXTR OUT 7 ; X7 = EXTR OUT 8 ; X8 = EXTR OUT 9 ; X9 = EXTR OUT 10 ;",
        n = HISTORY.len()
    ));
    (1..=HISTORY.len()).map(|i| r.real(&format!("X{i}"))).collect()
}

#[track_caller]
fn same(got: &[f64], expected: &[f64]) {
    for (i, (a, b)) in got.iter().zip(expected).enumerate() {
        assert!((a - b).abs() < 1e-5, "step {i}: {got:?} != {expected:?}");
    }
}

/// Uniaxial stress: bar, plane stress, axisymmetry (stretched along the axis)
/// and solid, on every segment and through unloading and reloading.
#[test]
fn a_hardening_curve_is_followed_in_uniaxial_stress() {
    let expected = follow(&HISTORY, YOUNG_STEEL, 1.0, 1.0);
    assert!(expected.iter().any(|s| *s < -200.0) && expected.iter().any(|s| *s >= 299.999));
    let bar = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; S = DROI 1 A B ;
               BL = (BLOQ UX A) ET (BLOQ UY S) ; BD = BLOQ UX B ;";
    let plane = "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
               S = L TRAN 1 (0. 1.) ; BL = (BLOQ UX (POIN S DROI (0. 0.) (0. 1.) 1.E-6)) ET (BLOQ UY A) ;
               BD = BLOQ UX (POIN S DROI (1. 0.) (1. 1.) 1.E-6) ;";
    let axis = "OPTI DIME 2 ELEM QUA4 MODE AXIS ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
               S = L TRAN 1 (0. 1.) ; BL = (BLOQ UZ L) ET (BLOQ UR (POIN S DROI (0. 0.) (0. 1.) 1.E-6)) ;
               BD = BLOQ UZ (POIN S DROI (0. 1.) (1. 1.) 1.E-6) ;";
    let solid = "OPTI DIME 3 ELEM CUB8 ; A = 0. 0. 0. ; B = 1. 0. 0. ; L = DROI 1 A B ;
               F = L TRAN 1 (0. 1. 0.) ; S = F VOLU 1 TRAN (0. 0. 1.) ;
               BL = (BLOQ UX (POIN S PLAN (0. 0. 0.) (0. 1. 0.) (0. 0. 1.) 1.E-6))
                    ET (BLOQ UY (POIN S PLAN (0. 0. 0.) (1. 0. 0.) (0. 0. 1.) 1.E-6))
                    ET (BLOQ UZ (POIN S PLAN (0. 0. 0.) (1. 0. 0.) (0. 1. 0.) 1.E-6)) ;
               BD = BLOQ UX (POIN S PLAN (1. 0. 0.) (1. 1. 0.) (1. 0. 1.) 1.E-6) ;";
    for given in [Given::Ecro, Given::Trac] {
        same(&driven(plane, "", "", given, "SMXX"), &expected);
        same(&driven(axis, "", "", given, "SMZZ"), &expected);
        same(&driven(solid, "", "", given, "SMXX"), &expected);
    }
    let (setup, hardening) = Given::Ecro.material();
    let r = ok(&format!(
        "{bar} MO = MODE S MECANIQUE ELASTIQUE PLASTIQUE ISOTROPE BARR ; {setup}
         MA = MATE MO 'YOUN' Y {hardening} 'SECT' 2. ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = BL ET BD ;
         TAB.CHARGEMENT = CHAR 'DIMP' (DEPI BD 1.)
             (EVOL MANU (PROG 0. 1. 2. 3.) (PROG 0. 0.016 0.05 0.047)) ;
         TAB.TEMPS_CALCULES = PROG 0. 1. 2. 3. ; TAB.PRECISION = 1.E-10 ; PASAPAS TAB ;
         X1 = MAXI (EXCO (TAB.CONTRAINTES. 1) EFFX) ; X2 = MAXI (EXCO (TAB.CONTRAINTES. 2) EFFX) ;
         X3 = MAXI (EXCO (TAB.CONTRAINTES. 3) EFFX) ;"
    ));
    let bar = follow(&[0.016, 0.05, 0.047], YOUNG_STEEL, 1.0, 1.0);
    same(&[r.real("X1") / 2.0, r.real("X2") / 2.0, r.real("X3") / 2.0], &bar);
}

/// Simple shear in plane strain: `gamma = tau / G + sqrt(3) p` and
/// `sqrt(3) |tau| = R(p)`.
#[test]
fn a_hardening_curve_is_followed_in_plane_strain_shear() {
    let shear = YOUNG_STEEL / 2.6;
    let root = 3f64.sqrt();
    let expected = follow(&HISTORY, shear, root, root);
    let mesh = "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
               S = L TRAN 1 (0. 1.) ; BL = (BLOQ UX L) ET (BLOQ UY S) ;
               BD = BLOQ UX (POIN S DROI (0. 1.) (1. 1.) 1.E-6) ;";
    for given in [Given::Ecro, Given::Trac] {
        same(&driven(mesh, "", "", given, "SMXY"), &expected);
    }
}

/// With `E(T)` under strain control the stress keeps the plastic strain:
/// `E(T) (e - ep)`.
#[test]
fn plasticity_with_a_modulus_that_changes_keeps_its_plastic_strain() {
    let r = ok(&format!(
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
         MO = MODE L MECANIQUE ELASTIQUE PLASTIQUE PARFAIT BARR ; {YOUNG}
         MA = MATE MO 'YOUN' EY 'SIGY' 2. 'SECT' 1. ; BL = (BLOQ UX A) ET (BLOQ UY L) ; BD = BLOQ UX B ;
         T = MANU CHPO L 1 T 100. ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = BL ET BD ;
         TAB.CHARGEMENT = (CHAR 'DIMP' (DEPI BD 1.) (EVOL MANU (PROG 0. 1. 2.) (PROG 0. 0.003 0.003)))
                          ET (CHAR 'T' T (EVOL MANU (PROG 0. 1. 2.) (PROG 0. 0. 1.))) ;
         TAB.TEMPS_CALCULES = PROG 0. 1. 2. ; PASAPAS TAB ;
         X1 = MAXI (EXCO (TAB.CONTRAINTES. 1) EFFX) ; X2 = MAXI (EXCO (TAB.CONTRAINTES. 2) EFFX) ;"
    ));
    close(r.real("X1"), 2.0, 1e-10);
    // ep = 0.003 - 2/1000, then E = 250.
    close(r.real("X2"), 250.0 * 0.002, 1e-10);
}

#[test]
fn hardening_curves_are_validated_and_archived() {
    let base = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
         MO = MODE L MECANIQUE ELASTIQUE PLASTIQUE ISOTROPE BARR ; BL = (BLOQ UX A) ET (BLOQ UY L) ;
         BD = BLOQ UX B ;";
    let solve =
        "TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = BL ET BD ;
         TAB.CHARGEMENT = CHAR 'DIMP' (DEPI BD 0.02) (EVOL MANU (PROG 0. 1.) (PROG 0. 1.)) ;
         TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ; S = MAXI (EXCO (TAB.CONTRAINTES. 1) EFFX) ;";
    let program = |curve: &str, material: &str| {
        format!("{base} C = EVOL MANU {curve} ; MA = MATE MO 'YOUN' 1000. 'SECT' 1. {material} ; {solve}")
    };
    let good = "(PROG 0. 0.001 0.011) (PROG 0. 1. 2.)";
    let trac = |curve: &str| program(curve, "'TRAC' C");
    let ecro = |curve: &str| program(curve, "'ECRO' C");
    refused(&trac("(PROG 0.001 0.011) (PROG 1. 2.)"), Model, "TRAC");
    refused(&trac("(PROG 0. 0.001 0.011) (PROG 0. 2. 3.)"), Model, "YOUN");
    refused(&trac("(PROG 0. 0.001 0.011) (PROG 0. 1. 0.5)"), Model, "TRAC");
    refused(&trac("(PROG 0. 0.001 0.011) (PROG 0. 1. 20.)"), Model, "YOUN");
    refused(&trac("(PROG 0.) (PROG 0.)"), Model, "TRAC");
    refused(&ecro("(PROG 0.001 0.011) (PROG 1. 2.)"), Model, "ECRO");
    refused(&ecro("(PROG 0. 0.01) (PROG 1. 0.5)"), Model, "ECRO");
    refused(&ecro("(PROG 0. 0.) (PROG 1. 2.)"), Model, "ECRO");
    refused(&ecro("(PROG 0. 0.01) (PROG 0. 2.)"), Model, "ECRO");
    refused(&program(good, "'ECRO' C 'SIGY' 1."), Model, "ECRO exclut");
    refused(&program(good, "'ECRO' C 'TRAC' C"), Model, "ECRO exclut");
    refused(&program(good, "'ECRO' 3."), Operand, "EVOLUTIO");

    let file = std::env::temp_dir().join(format!("gibiane-ecro-{}.sauv", std::process::id()));
    let path = file.display();
    let curve = "C = EVOL MANU (PROG 0. 0.01) (PROG 1. 2.) ; MA = MATE MO 'YOUN' 1000. 'SECT' 1. 'ECRO' C ;";
    let direct = ok(&format!("{base} {curve} {solve}")).real("S");
    ok(&format!("{base} {curve} OPTI SAUV '{path}' ; SAUV MO MA BL BD A B ;"));
    let restored = ok(&format!("OPTI REST '{path}' ; REST ; {solve}")).real("S");
    std::fs::remove_file(&file).unwrap();
    assert_eq!(direct, restored);
}

/// Start and end elongations of a unit bar held at 80, by `TEMPERATURES . 0` or
/// by a constant `CHAR 'T'`.
fn heated_bar(material: &str, reference: &str, by_load: bool) -> (f64, f64) {
    let heat = if by_load {
        "TAB.CHARGEMENT = CHAR 'T' T8 (EVOL MANU (PROG 0. 1.) (PROG 1. 1.)) ;"
    } else {
        "TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = T8 ;"
    };
    let r = ok(&format!(
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ;
         AL = EVOL MANU 'T' (PROG 0. 100.) 'ALPH' (PROG 1.E-5 3.E-5) ;
         MA = MATE MO 'YOUN' 1000. 'SECT' 1. {material} ;
         BL = (BLOQ UX A) ET (BLOQ UY L) ; T8 = MANU CHPO L 1 T 80. ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = BL ;
         {heat} {reference} TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;
         U0 = EXTR (TAB.DEPLACEMENTS. 0) UX B ; U1 = EXTR (TAB.DEPLACEMENTS. 1) UX B ;
         TB = EXTR (TAB.TEMPERATURES. 1) T B ;"
    ));
    assert_eq!(r.real("TB"), 80.0);
    (r.real("U0"), r.real("U1"))
}

#[test]
fn temperatures_0_alone_expands_like_a_constant_temperature_load() {
    let from_20 = "TAB.TALPHA_REFERENCE = 20. ;";
    for (material, expansion) in [
        ("'ALPH' 1.E-5", 1e-5 * 60.0),
        ("'ALPH' 1.E-5 'TALP' -20.", 1e-5 * 60.0),
        ("'ALPH' AL", 2.6e-5 * 60.0),
        ("'ALPH' AL 'TALP' -20.", 2.6e-5 * 100.0 - 1.4e-5 * 40.0),
    ] {
        // Without `TALPHA_REFERENCE`, the given temperature is stress free.
        for (reference, expected) in [(from_20, expansion), ("", 0.0), ("TAB.TALPHA_REFERENCE = 80. ;", 0.0)]
        {
            let (first, last) = heated_bar(material, reference, false);
            assert_eq!((first, last), heated_bar(material, reference, true), "{material} {reference}");
            assert!((first - expected).abs() < 1e-15 && (last - expected).abs() < 1e-15, "{first} {last}");
        }
    }
}

/// Stress of a unit element of the hardening curve `(0, 2), (1e-310, 3)`, whose
/// slope is beyond the largest double.
const STEEP: &str = "C = EVOL MANU (PROG 0. 1.E-310) (PROG 2. 3.) ;";

#[test]
fn a_step_in_a_hardening_curve_still_yields() {
    let bar = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; S = DROI 1 A B ;
               BL = (BLOQ UX A) ET (BLOQ UY S) ; BD = BLOQ UX B ;";
    let square = "A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ; S = L TRAN 1 (0. 1.) ;";
    let plane = format!(
        "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; {square}
         BL = (BLOQ UX (POIN S DROI (0. 0.) (0. 1.) 1.E-6)) ET (BLOQ UY A) ;
         BD = BLOQ UX (POIN S DROI (1. 0.) (1. 1.) 1.E-6) ;"
    );
    let axis = format!(
        "OPTI DIME 2 ELEM QUA4 MODE AXIS ; {square}
         BL = (BLOQ UZ L) ET (BLOQ UR (POIN S DROI (0. 0.) (0. 1.) 1.E-6)) ;
         BD = BLOQ UZ (POIN S DROI (0. 1.) (1. 1.) 1.E-6) ;"
    );
    let shear = format!(
        "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ; {square}
         BL = (BLOQ UX L) ET (BLOQ UY S) ; BD = BLOQ UX (POIN S DROI (0. 1.) (1. 1.) 1.E-6) ;"
    );
    let solid = "OPTI DIME 3 ELEM CUB8 ; A = 0. 0. 0. ; B = 1. 0. 0. ; L = DROI 1 A B ;
               F = L TRAN 1 (0. 1. 0.) ; S = F VOLU 1 TRAN (0. 0. 1.) ;
               BL = (BLOQ UX (POIN S PLAN (0. 0. 0.) (0. 1. 0.) (0. 0. 1.) 1.E-6))
                    ET (BLOQ UY (POIN S PLAN (0. 0. 0.) (1. 0. 0.) (0. 0. 1.) 1.E-6))
                    ET (BLOQ UZ (POIN S PLAN (0. 0. 0.) (1. 0. 0.) (0. 1. 0.) 1.E-6)) ;
               BD = BLOQ UX (POIN S PLAN (1. 0. 0.) (1. 1. 0.) (1. 0. 1.) 1.E-6) ;";
    let stress = |mesh: &str, model: &str, material: &str, strain: f64, component: &str| {
        ok(&format!(
            "{mesh} MO = MODE S MECANIQUE ELASTIQUE {model} PLASTIQUE ISOTROPE ; {STEEP}
             MA = MATE MO 'YOUN' 1000. {material} 'ECRO' C ;
             TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = BL ET BD ;
             TAB.CHARGEMENT = CHAR 'DIMP' (DEPI BD {strain:?}) (EVOL MANU (PROG 0. 1.) (PROG 0. 1.)) ;
             TAB.TEMPS_CALCULES = PROG 0. 1. ; TAB.PRECISION = 1.E-10 ; PASAPAS TAB ;
             X = MAXI (EXCO (TAB.CONTRAINTES. 1) {component}) ;"
        ))
        .real("X")
    };
    // Below the step, on it, and on the flat after it.
    for (strain, expected) in [(0.0015, 1.5), (0.0025, 2.5), (0.02, 3.0)] {
        close(stress(bar, "BARR", "'SECT' 1.", strain, "EFFX"), expected, 1e-9);
        close(stress(&plane, "", "'NU' 0.3", strain, "SMXX"), expected, 1e-9);
        close(stress(&axis, "", "'NU' 0.3", strain, "SMZZ"), expected, 1e-9);
        close(stress(solid, "", "'NU' 0.3", strain, "SMXX"), expected, 1e-9);
        // Von Mises in simple shear is `sqrt(3) tau`.
        let gamma = strain * 2.6 / 3f64.sqrt();
        close(stress(&shear, "", "'NU' 0.3", gamma, "SMXY"), expected / 3f64.sqrt(), 1e-9);
    }
}

#[test]
fn hardening_curves_refuse_fields_numbers_and_doubles() {
    let base = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
         MO = MODE L MECANIQUE ELASTIQUE PLASTIQUE ISOTROPE BARR ; BL = (BLOQ UX A) ET (BLOQ UY L) ;
         C = EVOL MANU (PROG 0. 0.01) (PROG 1. 2.) ;";
    let mate = |material: &str| format!("{base} MA = MATE MO 'YOUN' 1000. 'SECT' 1. {material} ;");
    for name in ["ECRO", "TRAC"] {
        let values = ["MANU CHML MO 'X' 2.", "MANU CHPO L 1 T 2.", "3.", "3", "'MOT'"];
        for value in values {
            let source = mate(&format!("'{name}' ({value}) 'SIGY' 5."));
            let source = source.replace("(3.)", "3.").replace("(3)", "3").replace("('MOT')", "'MOT'");
            refused(&source, Operand, "attend une EVOLUTIO");
        }
        refused(&mate(&format!("'{name}' C '{name}' C")), Operand, "deux fois");
        // A field built aside does not slip past `MATE` either.
        let source = format!(
            "{} MA = MA ET (MANU CHML MO '{name}' 2.) ; TAB = TABL ; TAB.MODELE = MO ;
             TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = BL ;
             TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;",
            mate("'SIGY' 5.")
        );
        refused(&source, Model, "attendent une EVOLUTIO");
    }
}
