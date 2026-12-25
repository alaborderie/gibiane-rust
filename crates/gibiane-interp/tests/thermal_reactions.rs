//! `REACTIONS_THERMIQUES` of `PASAPAS`: the heat that imposed temperatures bring to
//! each node closes the balance of every step.

mod common;

use common::{Scalars, close, ok};
use gibiane_interp::Report;

/// Bar of length 2 with `K = 3`.
const BAR: &str = "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 2. ; V = DROI 8 A B ;
     MO = MODE V THERMIQUE ; CA = BLOQ T A ; CB = BLOQ T B ; ONE = EVOL MANU (PROG 0. 100.) (PROG 1. 1.) ;";
/// Length of the 4 elements of the transient bar, and its `K` and `RHO C`.
const H: f64 = 0.5;
const K: f64 = 3.0;
const RHO_C: f64 = 10.0;
const SOURCE: f64 = 7.0;
const TIMES: [f64; 5] = [0.0, 0.1, 0.3, 0.6, 1.0];

const LINE: &str = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; V = DROI 4 A B ;
     MO = MODE V THERMIQUE ; MA = MATE MO K 3. RHO 2. C 5. ; CL = BLOQ T A ;
     EV = EVOL MANU (PROG 0. 1.) (PROG 1. 3.) ;";

/// A bar heated at `A` and in its volume, both growing in time.
fn transient(theta: f64) -> String {
    format!(
        "TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_THERMIQUES = CL ;
         TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO V 1 T 10. ;
         TAB.CHARGEMENT = (CHAR TIMP (DEPI CL 10.) EV) ET (CHAR Q (SOUR MO 7. V) EV) ;
         TAB.TEMPS_CALCULES = PROG 0. 0.1 0.3 0.6 1. ; TAB.RELAXATION_THETA = {theta:?} ;"
    )
}

/// The temperature of each node at each step, and the reaction at `A`.
fn reading() -> String {
    let mut out = String::from("ZERO = MAXI (TAB.REACTIONS_THERMIQUES. 0) ABS ;");
    for n in 0..TIMES.len() {
        for i in 0..5 {
            out += &format!(
                "T{i}N{n} = EXTR (TAB.TEMPERATURES. {n}) T (POIN V PROC ({:?} 0.)) ;",
                H * f64::from(i)
            );
        }
        out += &format!("Q{n} = EXTR (TAB.REACTIONS_THERMIQUES. {n}) Q A ;");
    }
    out
}

/// `C (T1 - T0) / dt + K T_theta = F_theta + Q` at each node of each step, with
/// matrices of linear elements written here.
#[track_caller]
fn balanced(r: &Report, theta: f64) {
    assert_eq!(r.real("ZERO"), 0.0);
    for (n, dt) in TIMES.windows(2).map(|t| t[1] - t[0]).enumerate() {
        let at = |i: usize, n: usize| r.real(&format!("T{i}N{n}"));
        let mean = |f: &dyn Fn(usize) -> f64| theta * f(n + 1) + (1.0 - theta) * f(n);
        let source = SOURCE * H / 2.0 * mean(&|n| 1.0 + 2.0 * TIMES[n]);
        let reaction = r.real(&format!("Q{}", n + 1));
        assert!(reaction.abs() > 1.0);
        let mut left = [0.0; 5];
        left[0] -= reaction;
        for e in 0..4 {
            let rate = [e, e + 1].map(|i| (at(i, n + 1) - at(i, n)) / dt);
            let flux = K / H * mean(&|n| at(e, n) - at(e + 1, n));
            let stored = |own: f64, other: f64| RHO_C * H / 6.0 * (2.0 * own + other);
            left[e] += stored(rate[0], rate[1]) + flux - source;
            left[e + 1] += stored(rate[1], rate[0]) - flux - source;
        }
        let worst = left.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        assert!(worst < 1e-12 * reaction.abs(), "theta {theta}, step {n}: {worst:e} of {reaction:e}");
    }
}

fn steady(blocked: &str, load: &str) -> String {
    format!(
        "TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO K 3. ;
         TAB.BLOCAGES_THERMIQUES = {blocked} ; TAB.CHARGEMENT = {load} ;
         TAB.TEMPS_CALCULES = PROG 0. 1. 2. ; PASAPAS TAB ;
         R0 = MAXI (TAB.REACTIONS_THERMIQUES. 0) ABS ; NB = DIME (TAB.REACTIONS_THERMIQUES) ;
         QR = TAB.REACTIONS_THERMIQUES. 2 ; QA = EXTR QR Q A ; TOT = MAXI (RESU QR) ;"
    )
}

#[test]
fn two_imposed_temperatures_exchange_the_conducted_flux() {
    let load = "(CHAR TIMP (DEPI CA 10.) ONE) ET (CHAR TIMP (DEPI CB 4.) ONE)";
    let r = ok(&format!("{BAR} {} QB = EXTR QR Q B ;", steady("CA ET CB", load)));
    // K dT / L = 9 enters at the hot end and leaves at the other one.
    close(r.real("QA"), 9.0, 1e-12);
    close(r.real("QB"), -9.0, 1e-12);
    assert!(r.real("TOT").abs() < 1e-12);
    assert_eq!((r.real("R0"), r.int("NB")), (0.0, 3));
}

#[test]
fn a_support_returns_the_flux_and_the_source() {
    let imposed = "(CHAR TIMP (DEPI CA 10.) ONE)";
    for (load, entering) in [
        ("(CHAR Q (MANU CHPO B 1 Q 5.) ONE)", 5.0),
        ("(CHAR Q (SOUR MO 7. V) ONE)", 14.0),
        ("(CHAR Q (SOUR MO 7. V) ONE) ET (CHAR Q (MANU CHPO B 1 Q 5.) ONE)", 19.0),
    ] {
        let r = ok(&format!("{BAR} {}", steady("CA", &format!("{imposed} ET {load}"))));
        assert!((r.real("QA") + entering).abs() < 1e-12, "{load}: {}", r.real("QA"));
        assert!((r.real("TOT") + entering).abs() < 1e-12);
        assert_eq!(r.real("R0"), 0.0);
    }
}

#[test]
fn every_step_of_a_transient_is_balanced() {
    for theta in [0.5, 0.75, 1.0] {
        balanced(&ok(&format!("{LINE} {} PASAPAS TAB ; {}", transient(theta), reading())), theta);
    }
}

#[test]
fn reactions_only_act_where_the_temperature_is_imposed() {
    let r = ok(&format!(
        "{LINE} {} TAB.TEMPS_SAUVES = PROG 0. 0.3 1. ; PASAPAS TAB ; NB = DIME (TAB.REACTIONS_THERMIQUES) ;
         NP = NBNO (EXTR (TAB.REACTIONS_THERMIQUES. 2) MAIL) ;",
        transient(1.0)
    ));
    assert_eq!((r.int("NB"), r.int("NP")), (3, 1));
}

/// The structure and the species leave the heat as it is.
#[test]
fn coupled_runs_have_the_same_thermal_reactions() {
    let mechanics = "MM = MODE V MECANIQUE ELASTIQUE BARRE ;
         TAB.MODELE = MO ET MM ; TAB.CARACTERISTIQUES = MA ET (MATE MM YOUN 2.E11 NU 0.3 ALPH 1.E-5 SECT 1.) ;
         TAB.BLOCAGES_MECANIQUES = (BLOQ UX (A ET B)) ET (BLOQ UY V) ;";
    let species = "MD = MODE V DIFFUSION ; CD = BLOQ CO B ;
         TAB.MODELE = MO ET MD ; TAB.CARACTERISTIQUES = MA ET (MATE MD KD 0.5 CDIF 1.) ;
         TAB.BLOCAGES_DIFFUSIONS = CD ; TAB.CONCENTRATIONS = TABL ;
         TAB.CONCENTRATIONS. 0 = MANU CHPO V 1 CO 1. ;";
    let alone = ok(&format!("{LINE} {} PASAPAS TAB ; {}", transient(0.5), reading()));
    for (setup, other) in [(mechanics, "REACTIONS"), (species, "REACTIONS_DIFFUSIONS")] {
        let r = ok(&format!(
            "{LINE} {} {setup} PASAPAS TAB ; {} OTHER = MAXI (TAB.{other}. 4) ABS ;",
            transient(0.5),
            reading()
        ));
        balanced(&r, 0.5);
        for n in 1..TIMES.len() {
            assert_eq!(r.real(&format!("Q{n}")), alone.real(&format!("Q{n}")));
        }
        assert!(r.real("OTHER") > 0.0);
    }
}
