//! `PASAPAS` against `RESO` on values imposed by `DEPI`: the same loads are
//! taken with the same results, or refused with the same diagnostic.

mod common;

use common::{Scalars, close, listing, ok};
use gibiane_core::{Error, ErrorKind};

/// Unit bar of stiffness 1000 held at `P1`, and three separate conditions on
/// `UX` at `P2`.
const BAR: &str = "OPTI DIME 2 ELEM SEG2 ; P1 = 0. 0. ; P2 = 1. 0. ; LIG = DROI 1 P1 P2 ;
    MO = MODE LIG MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 1000. SECT 1. RHO 3. ;
    BASE = (BLOQ UX P1) ET (BLOQ UY LIG) ; A = BLOQ UX P2 ; B = BLOQ UX P2 ; C = BLOQ UX P2 ;";

/// The same in conduction.
const WALL: &str = "OPTI DIME 2 ELEM SEG2 ; P1 = 0. 0. ; P2 = 1. 0. ; LIG = DROI 1 P1 P2 ;
    MO = MODE LIG THERMIQUE ISOTROPE BARR ; MA = MATE MO K 1000. SECT 1. RHO 1. C 1. ;
    BASE = BLOQ T P1 ; A = BLOQ T P2 ; B = BLOQ T P2 ; C = BLOQ T P2 ;";

struct Physics {
    domain: &'static str,
    matrix: &'static str,
    blocks: &'static str,
    load: &'static str,
    more: &'static str,
    results: &'static str,
    unknown: &'static str,
}

const MECHANICAL: Physics = Physics {
    domain: BAR,
    matrix: "RIGI MO MA",
    blocks: "BLOCAGES_MECANIQUES",
    load: "DIMP",
    more: "",
    results: "DEPLACEMENTS",
    unknown: "UX",
};
const DYNAMIC: Physics = Physics { more: "TAB.DYNAMIQUE = VRAI ;", ..MECHANICAL };
const STEADY: Physics = Physics {
    domain: "",
    matrix: "COND MO MA",
    blocks: "BLOCAGES_THERMIQUES",
    load: "TIMP",
    more: "",
    results: "TEMPERATURES",
    unknown: "T",
};
const TRANSIENT: Physics = Physics {
    domain: WALL,
    more: "TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO LIG 1 T 0. ;",
    ..STEADY
};

impl Physics {
    fn domain(&self) -> String {
        // Without capacity, conduction is a succession of steady states.
        if self.domain.is_empty() { WALL.replace("RHO 1. C 1.", "") } else { self.domain.to_owned() }
    }

    fn reso(&self, held: &str, value: &str) -> String {
        format!(
            "{} U = RESO (({}) ET BASE ET ({held})) ({value}) ; V = EXTR U {} P2 ;",
            self.domain(),
            self.matrix,
            self.unknown
        )
    }

    /// `value` times a function of time, whose values at 0, 1, 2... are given.
    fn pasapas(&self, held: &str, value: &str, factors: &[f64]) -> String {
        let list = |v: Vec<f64>| v.iter().map(|x| format!("{x:?}")).collect::<Vec<_>>().join(" ");
        let times: Vec<f64> = (0..factors.len()).map(|i| i as f64).collect();
        format!(
            "{} TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; {} TAB.{} = BASE ET ({held}) ;
             TAB.CHARGEMENT = CHAR {} ({value}) (EVOL MANU T (PROG {}) F (PROG {})) ;
             TAB.TEMPS_CALCULES = PROG {} ; PASAPAS TAB ; V = EXTR (TAB.{}. 1) {} P2 ;",
            self.domain(),
            self.more,
            self.blocks,
            self.load,
            list(times.clone()),
            list(factors.to_vec()),
            list(times[1..].to_vec()),
            self.results,
            self.unknown
        )
    }
}

fn error(source: &str) -> Error {
    listing(source).0.error.unwrap_or_else(|| panic!("no error in: {source}"))
}

fn assert_refused_as_foreign(source: &str) {
    let e = error(source);
    assert_eq!(e.kind, ErrorKind::Operand, "{e}\n{source}");
    assert!(e.message.contains("second membre FLX applique a un noeud sans inconnue LX"), "{e}\n{source}");
}

#[test]
fn values_of_conditions_that_are_not_held_are_refused_as_by_reso() {
    for physics in [MECHANICAL, DYNAMIC, STEADY, TRANSIENT] {
        for (held, value) in [
            ("A", "DEPI B 2."),
            ("A", "DEPI (A ET B) 2."),
            ("A", "(DEPI A 1.) ET (DEPI B 2.)"),
            ("A ET A", "DEPI B 2."),
            ("A ET B", "(DEPI (A ET B) 2.) ET (DEPI C 1.E-9)"),
        ] {
            assert_refused_as_foreign(&physics.reso(held, value));
            for factors in [&[0.0, 1.0][..], &[1.0, 0.0], &[1.0, 1.0], &[0.0, 0.0, 1.0]] {
                assert_refused_as_foreign(&physics.pasapas(held, value, factors));
            }
        }
    }
}

#[test]
fn values_of_held_conditions_act_as_in_reso() {
    for physics in [MECHANICAL, DYNAMIC, STEADY, TRANSIENT] {
        for (held, value, reached) in [
            ("A", "DEPI A 2.", 2.0),
            ("A ET A", "DEPI A 2.", 2.0),
            ("A ET (A ET A)", "DEPI (A ET A) 2.", 2.0),
            ("A", "(DEPI A 2.) ET (DEPI A 3.)", 5.0),
            ("A ET B", "DEPI (A ET B) 2.", 2.0),
            ("A", "(DEPI A 2.) ET (DEPI B 0.)", 2.0),
            ("A", "(DEPI A 2.) ET (DEPI B 3.) ET (DEPI B -3.)", 2.0),
        ] {
            close(ok(&physics.reso(held, value)).real("V"), reached, 1e-12);
            close(ok(&physics.pasapas(held, value, &[0.0, 1.0])).real("V"), reached, 1e-12);
            assert_eq!(ok(&physics.pasapas(held, value, &[0.0, 0.0])).real("V"), 0.0);
        }
    }
}

/// Two conditions on one unknown, given different values.
#[test]
fn contradictory_duplicates_fail_as_in_reso() {
    for physics in [MECHANICAL, STEADY] {
        let (a, b) = (
            error(&physics.reso("A ET B", "DEPI B 2.")),
            error(&physics.pasapas("A ET B", "DEPI B 2.", &[0.0, 1.0])),
        );
        assert_eq!((a.kind, &a.message), (b.kind, &b.message));
    }
}

/// The value of a condition held for the other physics is foreign too.
#[test]
fn each_physics_holds_its_own_conditions() {
    let program = |name: &str, own: &str| {
        format!(
            "OPTI DIME 2 ELEM SEG2 ; P1 = 0. 0. ; P2 = 1. 0. ; LIG = DROI 1 P1 P2 ;
             MM = MODE LIG MECANIQUE ELASTIQUE BARR ; MT = MODE LIG THERMIQUE ISOTROPE BARR ;
             BM = (BLOQ UX P1) ET (BLOQ UY LIG) ; BU = BLOQ UX P2 ; BT = BLOQ T LIG ;
             TAB = TABL ; TAB.MODELE = MM ET MT ; TAB.TEMPS_CALCULES = PROG 1. ;
             TAB.CARACTERISTIQUES = (MATE MM YOUN 1. SECT 1. ALPH 0.) ET (MATE MT K 1. SECT 1.) ;
             TAB.BLOCAGES_MECANIQUES = BM ET BU ; TAB.BLOCAGES_THERMIQUES = BT ;
             TAB.CHARGEMENT = CHAR {name} (DEPI {own} 2.) (EVOL MANU T (PROG 0. 1.) F (PROG 0. 1.)) ;
             PASAPAS TAB ; U = EXTR (TAB.DEPLACEMENTS. 1) UX P2 ; T = EXTR (TAB.TEMPERATURES. 1) T P2 ;"
        )
    };
    close(ok(&program("DIMP", "BU")).real("U"), 2.0, 1e-12);
    close(ok(&program("TIMP", "BT")).real("T"), 2.0, 1e-12);
    assert_refused_as_foreign(&program("DIMP", "BT"));
    assert_refused_as_foreign(&program("TIMP", "BU"));
}

/// A procedure called between the steps may load another condition.
#[test]
fn a_load_changed_between_the_steps_is_checked() {
    let program = |other: &str| {
        let run = MECHANICAL.pasapas("A", "DEPI A 2.", &[0.0, 1.0, 1.0]);
        run.replace(
            "PASAPAS TAB",
            &format!(
                "DEBP PERSO1 TT*TABLE ; TT.CHARGEMENT = CHAR DIMP TT.AUTRE (EVOL MANU T (PROG 0. 2.) F (PROG 1. 1.)) ;
                 FINP ; TAB.AUTRE = DEPI {other} 3. ; TAB.PROCEDURE_PERSO1 = VRAI ; PASAPAS TAB"
            ),
        ) + "W = EXTR (TAB.DEPLACEMENTS. 2) UX P2 ;"
    };
    close(ok(&program("A")).real("W"), 3.0, 1e-12);
    assert_refused_as_foreign(&program("B"));
}

/// Direct `DYNE` steps through the same equations.
#[test]
fn direct_dyne_refuses_them_too() {
    let program = |value: &str| {
        format!(
            "{BAR} TB = TABL ; TB.SOUSTYPE = RAIDEUR_ET_MASSE ; TB.RAIDEUR = (RIGI MO MA) ET BASE ET A ; TB.MASSE = MASS MO MA ;
             CH = CHAR MECA ({value}) (EVOL MANU T (PROG 0. 1.) F (PROG 0. 1.)) ;
             T = DYNE TB CH 4 0.25 ; V = EXTR (T.DEPLACEMENTS. 4) UX P2 ;"
        )
    };
    close(ok(&program("DEPI A 2.")).real("V"), 2.0, 1e-9);
    assert_refused_as_foreign(&program("DEPI B 2."));
}

/// A value of 5e-14 on a segment of 1e-6 in a mesh of 1e6 pulls with 100 N.
/// It is far below the rounding allowed to a solved state on such a mesh: it
/// must be applied all the same, at the first state as at a later one.
#[test]
fn a_tiny_value_on_a_large_mesh_is_applied() {
    for values in [[5e-14, 5e-14, 5e-14], [0., 5e-14, 5e-14], [0., 0., 5e-14], [5e-14, 1e-13, 5e-14]] {
        for plastic in ["", "PLASTIQUE PARFAIT"] {
            let yields = if plastic.is_empty() { "" } else { "SIGY 1.5E8" };
            let [a, b, c] = values;
            let r = ok(&format!(
                "OPTI DIME 3 ELEM SEG2 ; P1 = 0. 0. 0. ; P2 = 1.E6 0. 0. ; P3 = 1.E-6 0. 0. ;
                 LIG = (DROI 1 P1 P3) ET (DROI 1 P3 P2) ;
                 MO = MODE LIG MECANIQUE ELASTIQUE {plastic} BARR ;
                 TAB = TABL ; TAB.MODELE = MO ;
                 TAB.CARACTERISTIQUES = MATE MO YOUN 2.E11 NU 0.3 SECT 0.01 {yields} ;
                 CL = BLOQ UX P3 ;
                 TAB.BLOCAGES_MECANIQUES = (BLOQ UX P1) ET CL ET (BLOQ UY LIG) ET (BLOQ UZ LIG) ;
                 TAB.CHARGEMENT = CHAR DIMP (DEPI CL 1.) (EVOL MANU (PROG 0. 1. 2.) (PROG {a:?} {b:?} {c:?})) ;
                 TAB.TEMPS_CALCULES = PROG 1. 2. ; TAB.PRECISION = 1.E-10 ; PASAPAS TAB ;
                 U0 = EXTR (TAB.DEPLACEMENTS. 0) UX P3 ; R0 = EXTR (TAB.REACTIONS. 0) FX P3 ;
                 U1 = EXTR (TAB.DEPLACEMENTS. 1) UX P3 ; R1 = EXTR (TAB.REACTIONS. 1) FX P3 ;
                 U2 = EXTR (TAB.DEPLACEMENTS. 2) UX P3 ; R2 = EXTR (TAB.REACTIONS. 2) FX P3 ;"
            ));
            for (rank, value) in values.into_iter().enumerate() {
                close(r.real(&format!("U{rank}")), value, 1e-9);
                close(r.real(&format!("R{rank}")), 2e15 * value, 1e-9);
            }
        }
    }
}

/// Thermal strains, then a value pulling the yielded bar back.
#[test]
fn heated_plastic_bars_then_pulled_follow_the_return_mapping() {
    for n in [1, 2, 4] {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM SEG2 ; P1 = 0. 0. 0. ; P2 = 1. 0. 0. ; LIG = DROI {n} P1 P2 ;
             MO = MODE LIG MECANIQUE ELASTIQUE PLASTIQUE PARFAIT BARR ; TAB = TABL ; TAB.MODELE = MO ;
             TAB.CARACTERISTIQUES = MATE MO YOUN 2.E11 NU 0.3 ALPH 1.2E-5 SECT 0.01 SIGY 1.5E8 ;
             CL = BLOQ UX P2 ;
             TAB.BLOCAGES_MECANIQUES = (BLOQ UX P1) ET CL ET (BLOQ UY LIG) ET (BLOQ UZ LIG) ;
             TAB.CHARGEMENT = (CHAR T (MANU CHPO LIG 1 T 1.) (EVOL MANU (PROG 0. 1. 2.) (PROG 0. 150. 200.)))
               ET (CHAR DIMP (DEPI CL 1.) (EVOL MANU (PROG 0. 1. 2.) (PROG 0. 0. 1.E-3))) ;
             TAB.TALPHA_REFERENCE = 0. ; TAB.TEMPS_CALCULES = PROG 1. 2. ; TAB.PRECISION = 1.E-10 ;
             PASAPAS TAB ;
             U1 = EXTR (TAB.DEPLACEMENTS. 1) UX P2 ; R1 = EXTR (TAB.REACTIONS. 1) FX P2 ;
             U2 = EXTR (TAB.DEPLACEMENTS. 2) UX P2 ; R2 = EXTR (TAB.REACTIONS. 2) FX P2 ;"
        ));
        assert!(r.real("U1").abs() <= 1e-20, "{:e}", r.real("U1"));
        close(r.real("R1"), -1.5e6, 1e-9);
        close(r.real("U2"), 1e-3, 1e-9);
        close(r.real("R2"), -0.7e6, 1e-9);
    }
}

/// Held everywhere it matters, a heated bar only moves by the rounding of the
/// solves, which a state that has been solved may keep.
#[test]
fn a_held_heated_bar_accepts_the_rounding_of_its_solves() {
    for (n, law) in [(1, ""), (2, "PLASTIQUE PARFAIT"), (4, "PLASTIQUE PARFAIT"), (8, ""), (16, "")] {
        let yields = if law.is_empty() { "" } else { "SIGY 1.5E8" };
        let r = ok(&format!(
            "OPTI DIME 3 ELEM SEG2 ; P1 = 0. 0. 0. ; P2 = 1. 0. 0. ; LIG = DROI {n} P1 P2 ;
             MO = MODE LIG MECANIQUE ELASTIQUE {law} BARR ; TAB = TABL ; TAB.MODELE = MO ;
             TAB.CARACTERISTIQUES = MATE MO YOUN 2.E11 NU 0.3 ALPH 1.2E-5 SECT 0.01 {yields} ;
             TAB.BLOCAGES_MECANIQUES = (BLOQ UX P1) ET (BLOQ UX P2) ET (BLOQ UY LIG) ET (BLOQ UZ LIG) ;
             TAB.CHARGEMENT = CHAR T (MANU CHPO LIG 1 T 1.) (EVOL MANU (PROG 0. 1. 2.) (PROG 37. 150. 200.)) ;
             TAB.TALPHA_REFERENCE = 0. ; TAB.TEMPS_CALCULES = PROG 1. 2. ; TAB.PRECISION = 1.E-10 ;
             PASAPAS TAB ;
             R0 = EXTR (TAB.REACTIONS. 0) FX P2 ; R2 = EXTR (TAB.REACTIONS. 2) FX P2 ;
             U = MAXI ABS (EXCO UX (TAB.DEPLACEMENTS. 2)) ;"
        ));
        let elastic = |t: f64| -2e11 * 1.2e-5 * t * 0.01;
        let held = |t: f64| if law.is_empty() { elastic(t) } else { elastic(t).max(-1.5e6) };
        close(r.real("R0"), held(37.), 1e-9);
        close(r.real("R2"), held(200.), 1e-9);
        assert!(r.real("U") <= 1e-18, "{:e}", r.real("U"));
    }
}
