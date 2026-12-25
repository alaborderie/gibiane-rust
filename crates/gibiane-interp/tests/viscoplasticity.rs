//! `VISCOPLASTIQUE PARFAIT` and `VISCOPLASTIQUE CHABOCHE` in `PASAPAS`.
//! `corpus/viscoplasticity` holds the closed forms on homogeneous states; here
//! parts that bend, the order of the scheme, the archive and the words of `MODE`.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::ErrorKind;

const PERFECT: (&str, &str) = ("PARFAIT", "SIGY 1. K 2. N 5.");
const CHABOCHE: (&str, &str) = ("CHABOCHE", "SIGY 1. K 2. N 5. A 1.5 C 400. B 100. Q 0.5");

fn prog(values: impl Iterator<Item = f64>) -> String {
    let words: Vec<String> = values.map(|v| format!("{v:?}")).collect();
    format!("(PROG {})", words.chunks(8).map(|c| c.join(" ")).collect::<Vec<_>>().join("\n"))
}

/// A unit square, ring or cube held on one side, `MO`, `MA` and `CL` ready.
fn part(mode: &str, (law, material): (&str, &str), cells: usize) -> String {
    let words = format!("MECANIQUE ELASTIQUE ISOTROPE VISCOPLASTIQUE {law}");
    let mesh = if mode == "TRID" {
        format!(
            "OPTI DIME 3 ELEM CUB8 ; L = DROI {cells} (0. 0. 0.) (3. 0. 0.) ; S = L TRAN 1 (0. 1. 0.) ;
             V = S VOLU TRAN 1 (0. 0. 1.) ; P0 = 0. 0. 0. ;
             H0 = POIN V PLAN P0 (0. 1. 0.) (0. 0. 1.) 1.E-6 ;
             H1 = POIN V PLAN (3. 0. 0.) (3. 1. 0.) (3. 0. 1.) 1.E-6 ; CL = BLOQ UX UY UZ H0 ; CB = BLOQ UY H1 ;"
        )
    } else {
        let (radial, axial) = if mode == "AXIS" { ("UR", "UZ") } else { ("UX", "UY") };
        format!(
            "OPTI DIME 2 ELEM QUA4 MODE {mode} ; L = DROI {cells} (1. 0.) (4. 0.) ; V = L TRAN 2 (0. 1.) ;
             CL = BLOQ {radial} {axial} (COTE 4 V) ; CB = BLOQ {axial} (COTE 2 V) ;"
        )
    };
    format!("{mesh} MO = MODE V {words} ; MA = MATE MO YOUN 1000. NU 0.3 {material} ;")
}

/// `PASAPAS` with the end moved sideways along `history`.
fn bend(history: &[(f64, f64)], steps: usize) -> String {
    let end = history[history.len() - 1].0;
    format!(
        "TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = CL ET CB ;
         TAB.CHARGEMENT = CHAR DIMP (DEPI CB 1.) (EVOL MANU {} {}) ;
         TAB.TEMPS_CALCULES = {} ; TAB.PRECISION = 1.E-9 ; PASAPAS TAB ;",
        prog(history.iter().map(|h| h.0)),
        prog(history.iter().map(|h| h.1)),
        prog((0..=steps).map(|i| end * i as f64 / steps as f64)),
    )
}

/// Bent back and forth then held, parts find their balance at each step in every
/// mode, for both laws and for exponents at both ends. They flow far past the elastic limit, 1e-3.
#[test]
fn bent_parts_balance_in_every_mode() {
    let path = [(0.0, 0.0), (5.0, 0.3), (15.0, -0.3), (20.0, 0.0), (40.0, 0.0)];
    for mode in ["PLAN CONT", "PLAN DEFO", "AXIS", "TRID"] {
        for law in [PERFECT, CHABOCHE, ("PARFAIT", "SIGY 0. K 3. N 24."), ("PARFAIT", "SIGY 1. K 2. N 0.5")] {
            let run = bend(&path, 200);
            let source = format!(
                "{} {run} P = MAXI (EXCO (TAB.VARIABLES_INTERNES.200) EPSE) ;
                 M = MAXI (VMIS MO (TAB.CONTRAINTES.200)) ;",
                part(mode, law, 4)
            );
            let (report, lines) = listing(&source);
            assert!(report.error.is_none(), "{mode} {law:?}: {:?}", report.error);
            assert!(!lines.iter().any(|l| l.contains("ATTENTION")), "{mode} {law:?}: {lines:?}");
            assert!(report.real("P") > 3e-2, "{mode} {law:?} flows: {}", report.real("P"));
            assert!(report.real("M") < 12.0, "{mode} {law:?} relaxes: {}", report.real("M"));
        }
    }
}

/// Backward Euler: half the step, half the error.
#[test]
fn relaxation_is_first_order_in_the_step() {
    let exact = 1.0 + (2f64.powi(-4) + 4.0 * 1000.0 * 4e-3 / 32.0).powf(-0.25);
    let error = |steps| {
        let times = prog((0..=steps).map(|i| 4e-3 * f64::from(i) / f64::from(steps)));
        let source = format!(
            "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 0. 0. ; V = DROI 1 A B ;
             MO = MODE V MECANIQUE ELASTIQUE VISCOPLASTIQUE PARFAIT BARR ;
             MA = MATE MO YOUN 1000. NU 0.3 SIGY 1. K 2. N 5. SECT 1. ;
             CL = (BLOQ UX V) ET (BLOQ UY V) ET (BLOQ UZ V) ; CB = BLOQ UX B ;
             TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
             TAB.BLOCAGES_MECANIQUES = (BLOQ UX A) ET (BLOQ UY V) ET (BLOQ UZ V) ET CB ;
             TAB.CHARGEMENT = CHAR DIMP (DEPI CB 3.E-3) (EVOL MANU (PROG 0. 1.) (PROG 1. 1.)) ;
             TAB.TEMPS_CALCULES = {times} ; TAB.PRECISION = 1.E-10 ; PASAPAS TAB ;
             S = MAXI (EXCO (TAB.CONTRAINTES.{steps}) EFFX) ;"
        );
        ok(&source).real("S") - exact
    };
    let (coarse, fine) = (error(100), error(200));
    assert!((coarse / fine - 2.0).abs() < 0.03, "{coarse:e} {fine:e}");
}

/// The restored model flows as the first, with its hardening.
#[test]
fn saved_models_keep_their_law() {
    for law in [PERFECT, CHABOCHE] {
        let file = std::env::temp_dir().join(format!("gibiane-vp-{}-{}.sauv", std::process::id(), law.0));
        let path = file.display();
        let run = format!(
            "{} P = MAXI (EXCO (TAB.VARIABLES_INTERNES.20) EPSE) ;",
            bend(&[(0.0, 0.0), (1.0, 0.05)], 20)
        );
        let first =
            ok(&format!("{} OPTI SAUV '{path}' ; SAUV MO MA CL CB ; {run}", part("PLAN CONT", law, 4)));
        let second = ok(&format!("OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; OPTI REST '{path}' ; REST ; {run}"));
        std::fs::remove_file(&file).unwrap();
        assert!(first.real("P") > 3e-3, "{}", first.real("P"));
        close(second.real("P"), first.real("P"), 1e-12);
    }
}

const SQUARE: &str = "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ; V = (DROI 1 (0. 0.) (1. 0.)) TRAN 1 (0. 1.) ;";

/// The first letters are enough, but not to take one law for another.
#[test]
fn words_of_mode() {
    for words in ["VISCOPLASTIQUE PARFAIT", "VISC PARF", "VISCOPLAS CHAB QUA4", "VISCOPLASTIQUE CHABOCHE"] {
        ok(&format!("{SQUARE} MO = MODE V MECANIQUE ELASTIQUE ISOTROPE {words} ;"));
    }
    for (words, named) in [
        ("VISCOPLASTIQUE NOUAILHAS_B", "VISCOPLASTIQUE NOUAILHAS_B"),
        ("VISCOPLASTIQUE VISCODD", "VISCOPLASTIQUE VISCODD"),
        ("VISCOPLASTIQUE QUA4", "VISCOPLASTIQUE QUA4"),
        ("VISCO_EXTERNE", "VISCO_EXTERNE"),
        ("VISCO", "VISCO"),
        ("VISCOELASTIQUE", "VISCOELASTIQUE"),
    ] {
        let e = fails(
            &format!("{SQUARE} MO = MODE V MECANIQUE ELASTIQUE ISOTROPE {words} ;"),
            ErrorKind::Unsupported,
        );
        assert!(e.message.contains(named), "{e}");
    }
    fails(&format!("{SQUARE} MO = MODE V THERMIQUE VISCOPLASTIQUE PARFAIT ;"), ErrorKind::Unsupported);
}

/// `ZERO` and `PASAPAS` give the same internal variables, those of the notice.
#[test]
fn names_of_the_internal_variables() {
    let count = |law: (&str, &str), names: &[&str]| {
        let reads: String =
            names.iter().map(|n| format!("X = MAXI (EXCO Z {n}) + (MAXI (EXCO W {n})) ;")).collect();
        ok(&format!(
            "{} {} Z = ZERO MO VARINTER ; W = TAB.VARIABLES_INTERNES.0 ; {reads}",
            part("PLAN DEFO", law, 1),
            bend(&[(0.0, 0.0), (1.0, 0.0)], 1)
        ))
        .real("X")
    };
    assert_eq!(count(PERFECT, &["EPSE"]), 0.0);
    let all = ["EPSE", "QQ", "AXX", "AYY", "AZZ", "AXY", "EIXX", "EIYY", "EIZZ", "EIXY"];
    assert_eq!(count(CHABOCHE, &all), 0.0);
}

/// A parameter given by a field is checked where it is used.
#[test]
fn parameters_of_a_field_are_checked() {
    let run = bend(&[(0.0, 0.0), (1.0, 0.05)], 2);
    let material = |k: &str| {
        format!(
            "{} KF = MANU CHML MO 'SCAL' {k} ; MA = MATE MO YOUN 1000. NU 0.3 SIGY 1. N 5. K KF ; {run}",
            part("PLAN DEFO", PERFECT, 1)
        )
    };
    ok(&material("2."));
    let e = fails(&material("(-2.)"), ErrorKind::Value);
    assert!(e.message.contains("VISCOPLASTIQUE : K"), "{e}");
}

/// A porous model beside a viscoplastic one would take the latter for elastic.
#[test]
fn porous_analyses_refuse_it() {
    let e = fails(
        &format!(
            "{SQUARE} MO = MODE V MECANIQUE VISCOPLASTIQUE PARFAIT ; W = V PLUS (5. 0.) ; MP = MODE W POREUX ;
             MA = (MATE MO YOUN 1000. NU 0.3 SIGY 1. K 2. N 5.)
                  ET (MATE MP YOUN 1000. NU 0.3 COB 1. MOB 1.E3 PERM 1.) ;
             TAB = TABL ; TAB.MODELE = MO ET MP ; TAB.CARACTERISTIQUES = MA ;
             TAB.BLOCAGES_MECANIQUES = BLOQ UX UY (V ET W) ; TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;"
        ),
        ErrorKind::Unsupported,
    );
    assert!(e.message.contains("VISCOPLASTIQUE"), "{e}");
}
