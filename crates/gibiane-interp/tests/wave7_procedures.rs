//! `DYN_NL` and `PRECONT` against closed-form solutions.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::ErrorKind;
use std::f64::consts::PI;

/// A bar of unit length, fixed at `A`: stiffness 100, mass 1 at `B`.
const BAR: &str = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
    CL = (BLOQ UX A) ET (BLOQ UY L) ; ONE = EVOL MANU T (PROG 0. 100.) F (PROG 1. 1.) ;";
const ELASTIC: &str = "MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 100. SECT 1. RHO 3. ;
    TAB = TABLE ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;";

/// Error on the displacement at `t = 1` of a step response computed with `dt`.
fn step_error(dt: f64) -> f64 {
    let r = ok(&format!(
        "{BAR} {ELASTIC} TAB.BLOCAGES_MECANIQUES = CL ;
         TAB.CHARGEMENT = CHAR 'MECA' (FORC FX 1. B) ONE ;
         TAB.TEMPS_CALCULES = PROG {dt} PAS {dt} 1. ; DYN_NL TAB ;
         U = EXTR (EXTR_RESU TAB 'DEPLACEMENTS' 1.) UX B ;"
    ));
    (r.real("U") - 0.01 * (1.0 - 10f64.cos())).abs()
}

#[test]
fn the_time_step_converges_at_second_order() {
    let (coarse, fine) = (step_error(0.01), step_error(0.005));
    assert!(coarse / fine > 3.8 && coarse / fine < 4.2, "{coarse} {fine}");
}

/// A stop above the mass, approached from below, and a damped approach.
#[test]
fn an_upper_stop_bounces_the_mass_back() {
    let r = ok(&format!(
        "{BAR} {ELASTIC} W = BLOQ UX MAXI B ; TAB.BLOCAGES_MECANIQUES = CL ET W ;
         TAB.DEPLACEMENT_INITIAL = MANU CHPO B 1 UX -0.5 ;
         TAB.CHARGEMENT = CHAR 'DIMP' (DEPI W 0.2) ONE ;
         TAB.TEMPS_CALCULES = PROG 0.001 PAS 0.001 0.3 ; DYN_NL TAB ;
         U = EXTR (EXTR_RESU TAB 'DEPLACEMENTS' 0.3) UX B ;
         H = MAXI (EXTR (EXTR_RESU TAB 'DEPLACEMENTS' 'UX' B) ORDO) ;"
    ));
    let impact = (-0.4f64).acos() / 10.0;
    close(r.real("U"), -0.5 * (10.0 * (2.0 * impact - 0.3)).cos(), 1e-3);
    assert!(r.real("H") <= 0.2 + 1e-12);
}

/// Pushed onto a stop by a constant force, the mass comes to rest on it
/// whatever the restitution, and leaves it when the force turns.
#[test]
fn a_mass_rests_on_a_stop_and_leaves_it() {
    for restitution in ["0.", "0.5"] {
        let r = ok(&format!(
            "{BAR} {ELASTIC} W = BLOQ UX MINI B ; TAB.BLOCAGES_MECANIQUES = CL ET W ;
             TURN = EVOL MANU T (PROG 0. 2. 2.01 100.) F (PROG -1. -1. 1. 1.) ;
             TAB.CHARGEMENT = (CHAR 'DIMP' (DEPI W -0.2) ONE) ET (CHAR 'MECA' (FORC FX 50. B) TURN) ;
             TAB.RESTITUTION = {restitution} ;
             TAB.TEMPS_CALCULES = PROG 0.01 PAS 0.01 2.3 ; DYN_NL TAB ;
             U = EXTR (EXTR_RESU TAB 'DEPLACEMENTS' 2.) UX B ;
             V = EXTR (EXTR_RESU TAB 'VITESSES' 2.) UX B ;
             Z = EXTR (EXTR_RESU TAB 'DEPLACEMENTS' 2.3) UX B ;"
        ));
        close(r.real("U"), -0.2, 1e-12);
        assert!(r.real("V").abs() < 1e-9);
        assert!(r.real("Z") > 0.0);
    }
}

/// A free bar thrown into a stop keeps its energy when the impacts are elastic.
#[test]
fn a_bar_with_many_nodes_keeps_its_energy() {
    for (restitution, kept) in [("1.", true), ("0.", false)] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 10 A B ;
             MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 100. SECT 1. RHO 1. ;
             W = BLOQ UX MAXI B ; TAB = TABLE ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
             TAB.BLOCAGES_MECANIQUES = (BLOQ UY L) ET W ;
             TAB.VITESSE_INITIALE = MANU CHPO L 1 UX 1. ; TAB.RESTITUTION = {restitution} ;
             TAB.CHARGEMENT = CHAR 'DIMP' (DEPI W 0.05) (EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.)) ;
             TAB.TEMPS_CALCULES = PROG 0.002 PAS 0.002 0.5 ; DYN_NL TAB ;
             E = TAB.ENERGIES.250 ; MECA = E.CINETIQUE + E.TRAVAIL_INTERNE - E.TRAVAIL_EXTERIEUR ;
             PERTE = E.PERTE_IMPACT ;"
        ));
        // The bound does a little work in the step where it lets go.
        close(r.real("MECA") + r.real("PERTE"), 0.5, 1e-6);
        assert_eq!(r.real("PERTE").abs() < 1e-9, kept);
    }
}

#[test]
fn a_user_procedure_replaces_dyn_nl() {
    let r = ok("DEBPROC DYN_NL X*'ENTIER' ; RESPRO (X + 1) ; FINPROC ; Y = DYN_NL 1 ;");
    assert_eq!(r.int("Y"), 2);
}

#[test]
fn what_dyn_nl_cannot_run_is_refused() {
    let base = format!("{BAR} {ELASTIC} TAB.BLOCAGES_MECANIQUES = CL ; TAB.TEMPS_CALCULES = PROG 0.1 ;");
    for (setting, kind) in [
        ("TAB.DYNAMIQUE = FAUX ;", ErrorKind::Operand),
        ("TAB.RESTITUTION = 1.5 ;", ErrorKind::Value),
        ("TAB.HHT_ALPHA = 0.2 ;", ErrorKind::Value),
    ] {
        fails(&format!("{base} {setting} DYN_NL TAB ;"), kind);
    }
    // `PASAPAS` stays as it was: it does not read the settings of `DYN_NL`.
    let (report, _) =
        listing(&format!("{base} TAB.DEPLACEMENT_INITIAL = MANU CHPO B 1 UX 1. ; PASAPAS TAB ;"));
    assert!(report.error.is_none());
    assert!(report.warnings.iter().any(|w| w.contains("DEPLACEMENT_INITIAL")), "{:?}", report.warnings);
}

/// The tendon in space over a beam: forces and moments on its axis balance.
#[test]
fn a_tendon_off_the_axis_of_a_beam_in_space() {
    let r = ok("OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 4. 0. 0. ; L = DROI 4 A B ;
         C = 0. 0.1 -0.2 ; D = 4. 0.1 -0.2 ; CAB = DROI 4 C D ;
         R = PRECONT CAB 'TENS' 1000. 'ANCR' C 'AXE' L ;
         MO = MODE L MECANIQUE ELASTIQUE POUT ;
         MA = MATE MO YOUN 1.E6 NU 0. SECT 1. INRY 0.1 INRZ 0.2 TORS 0.3 ;
         K = (RIGI MO MA) ET (BLOQ DEPL ROTA A) ; U = RESO K R.FORCES ;
         UX = EXTR U UX B ; UY = EXTR U UY B ; UZ = EXTR U UZ B ;");
    close(r.real("UX"), -1000.0 * 4.0 / 1e6, 1e-9);
    // The couples of the end forces curl the cantilever towards the tendon.
    close(r.real("UY"), 1000.0 * 0.1 * 16.0 / (2.0 * 1e6 * 0.2), 1e-9);
    close(r.real("UZ"), -1000.0 * 0.2 * 16.0 / (2.0 * 1e6 * 0.1), 1e-9);
}

#[test]
fn precont_keeps_the_tendon_and_precision_stays_free() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; L = DROI 4 A B ;
         R = PRECONT L 'TENS' 10. 'FROT' 0.2 'ANCR' B ; T = EXTR R.TENSION TENS A ;
         M = MOT 'PRECISION' ; PRECISION = 2. ;");
    close(r.real("T"), 10.0, 1e-12);
    assert_eq!(r.word("M"), "PRECISION");
    close(r.real("PRECISION"), 2.0, 1e-12);
    // The former alias: `PREC` is now the operator of the notice.
    let e = fails(
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; L = DROI 4 A B ;
         R = PREC L 'TENS' 10. 'ANCR' B ;",
        ErrorKind::Operand,
    );
    assert!(e.message.contains("PRECONT"), "{e}");
}

#[test]
fn an_arc_stressed_from_both_ends() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; O = 0. 0. ; A = 10. 0. ; B = 0. 10. ; L = CERC 8 A O B ;
         R = PRECONT L 'TENS' 1. 'FROT' 0.5 'ANCR' B 'ANCR' A ;
         X = 10. * (COS 45.) ; M = POIN L PROC (X X) ; T = EXTR R.TENSION TENS M ;");
    close(r.real("T"), (-0.5 * PI / 4.0).exp(), 1e-12);
}

#[test]
fn bad_cables_are_refused() {
    let base = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 1. 1. ; L = DROI 2 A B ;";
    for (call, kind) in [
        ("R = PRECONT L 'ANCR' A ;", ErrorKind::Operand),
        ("R = PRECONT L 'TENS' 1. ;", ErrorKind::Operand),
        ("R = PRECONT L 'TENS' 1. 'ANCR' A 'ANCR' A ;", ErrorKind::Value),
        ("R = PRECONT L 'TENS' 1. 'ANCR' A 'YOUN' 1. ;", ErrorKind::Operand),
        ("R = PRECONT L 'TENS' 1. 'ANCR' A 'RECU' -1. ;", ErrorKind::Value),
        ("R = PRECONT ((DROI 1 A B) ET (DROI 1 B C)) 'TENS' 1. 'ANCR' A ;", ErrorKind::Value),
    ] {
        fails(&format!("{base} {call}"), kind);
    }
}

/// Within `atol`, for values that may vanish: `close` is relative.
fn near(got: f64, expected: f64, atol: f64) {
    assert!((got - expected).abs() <= atol, "got {got:e}, expected {expected:e}");
}

/// A free bar of mass 3 thrown at speed 1 into stops at `u = 0.05`.
const THROWN: &str = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
    MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 100. SECT 1. RHO 3. ;
    TAB = TABLE ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
    W = BLOQ UX MAXI L ; TAB.BLOCAGES_MECANIQUES = (BLOQ UY L) ET W ;
    TAB.VITESSE_INITIALE = MANU CHPO L 1 UX 1. ;
    TAB.CHARGEMENT = CHAR 'DIMP' (DEPI W 0.05) (EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.)) ;";
const LAST: &str = "N = (DIME TAB.DEPLACEMENTS) - 1 ; E = TAB.ENERGIES . N ;
    U = EXTR (TAB.DEPLACEMENTS . N) UX B ; V = EXTR (TAB.VITESSES . N) UX B ;
    AC = EXTR (TAB.ACCELERATIONS . N) UX B ;
    PERTE = E.PERTE_IMPACT ; W = E.TRAVAIL_EXTERIEUR ;";

/// A step that ends just after the impact leaves next to no time: the travel
/// past the stop must not be turned back into speed.
#[test]
fn a_short_step_after_an_impact_does_not_blow_up() {
    for (restitution, speed, lost) in [(0.0f64, 0.0, 1.5), (0.5, -0.5, 1.125), (1.0, -1.0, 0.0)] {
        for times in ["0.0500000001 0.06", "0.05000000001 0.06", "0.05 0.0500000001 0.06", "0.06"] {
            let r = ok(&format!(
                "{THROWN} TAB.RESTITUTION = {restitution} ; TAB.TEMPS_CALCULES = PROG {times} ;
                 DYN_NL TAB ; {LAST}"
            ));
            near(r.real("U"), 0.05 + 0.01 * speed, 1e-8);
            near(r.real("V"), speed, 1e-7);
            near(r.real("AC"), 0.0, 1e-3);
            near(r.real("PERTE"), lost, 1e-7);
            near(r.real("W"), 0.0, 1e-7);
        }
    }
}

/// The free bar thrown at `u = 0.05` into a stop on `a UX(A) + b UX(B)`, with
/// `a + b = 1`, that itself moves at `pace` and is met at `t = 0.05`.
fn thrown_into(a: f64, b: f64, pace: f64, restitution: f64, times: &str) -> impl Scalars {
    let first = 0.05 * (1.0 - pace);
    let last = 1.0 + pace / first;
    ok(&format!(
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ; {ELASTIC}
         W = RELA MAXI {a} UX A + {b} UX B ; TAB.BLOCAGES_MECANIQUES = (BLOQ UY L) ET W ;
         TAB.VITESSE_INITIALE = MANU CHPO L 1 UX 1. ;
         TAB.CHARGEMENT = CHAR 'DIMP' (DEPI W {first}) (EVOL MANU T (PROG 0. 1.) F (PROG 1. {last})) ;
         TAB.RESTITUTION = {restitution} ; TAB.TEMPS_CALCULES = PROG {times} ; DYN_NL TAB ; {LAST}
         UA = EXTR (TAB.DEPLACEMENTS . N) UX A ; VA = EXTR (TAB.VITESSES . N) UX A ;
         K = E.CINETIQUE ; WI = E.TRAVAIL_INTERNE ;"
    ))
}

/// Steps that end or begin within a hair of an impact at `t = 0.05`.
const AROUND: [&str; 10] = [
    "0.06",
    "0.05 0.06",
    "0.05000000000001 0.06",
    "0.05000000002 0.06",
    "0.050000000060 0.06",
    "0.05000000009 0.06",
    "0.049999999999 0.06",
    "0.04999999 0.06",
    "0.05 0.0500000000001 0.06",
    "0.05 0.05000000001 0.05000000006 0.0500000001 0.06",
];

/// Mass `[1 0.5 ; 0.5 1]` and stiffness `100 [1 -1 ; -1 1]`. The impact is an
/// impulse along `(a, b)`. The bar then vibrates freely, or along `(b, -a)`
/// carried by the stop. In one step `dt` the average acceleration scheme turns
/// a mode by `2 atan(w dt / 2)`.
#[test]
fn moving_and_weighted_stops_do_not_depend_on_steps_near_the_impact() {
    let dt = 0.01;
    for (a, b) in [(0.5f64, 0.5f64), (0.3, 0.7), (0.9, 0.1)] {
        for pace in [0.0f64, 0.2, 0.7, -0.3] {
            for restitution in [0.0, 0.5, 1.0] {
                let light = [(a - 0.5 * b) / 0.75, (b - 0.5 * a) / 0.75];
                let compliance = a * light[0] + b * light[1];
                let impulse = (1.0 + restitution) * (1.0 - pace) / compliance;
                let after = light.map(|x| 1.0 - impulse * x);
                let lost = 1.5 - 0.5 * (after[0].powi(2) + after[1].powi(2) + after[0] * after[1]);
                // Speed `carried` of the whole, and `along` a mode.
                let (carried, mode, stiffness, mass) = if restitution > 0.0 {
                    (0.5 * (after[0] + after[1]), [1.0, -1.0], 400.0, 1.0)
                } else {
                    (pace, [b, -a], 100.0 * (a + b).powi(2), a * a + b * b - a * b)
                };
                let along = (after[0] - carried) / mode[0];
                let w = f64::sqrt(stiffness / mass);
                let angle = 2.0 * (0.5 * w * dt).atan();
                let speed = mode.map(|m| carried + along * angle.cos() * m);
                let place = mode.map(|m| 0.05 + carried * dt + along * angle.sin() / w * m);
                // The stop works by its push, which changes the momentum.
                let worked = pace * 1.5 * (speed[0] + speed[1] - after[0] - after[1]);
                for times in AROUND {
                    let r = thrown_into(a, b, pace, restitution, times);
                    near(r.real("UA"), place[0], 1e-7);
                    near(r.real("U"), place[1], 1e-7);
                    near(r.real("VA"), speed[0], 1e-6);
                    near(r.real("V"), speed[1], 1e-6);
                    near(r.real("PERTE"), lost, 1e-7);
                    near(r.real("W"), if restitution > 0.0 { 0.0 } else { worked }, 1e-6);
                    let balance = r.real("K") - 1.5 + r.real("WI") + r.real("PERTE") - r.real("W");
                    near(balance, 0.0, 1e-7);
                }
            }
        }
    }
}

/// Both ends meet their stops at once, but for the rounding, when a force has
/// begun to pull on one: a single impact, whatever the steps.
#[test]
fn stops_reached_together_are_struck_together() {
    let pull = "ET (CHAR 'MECA' (FORC FX 20. B) (EVOL MANU T (PROG 0. 0.05 1.) F (PROG 0. 0. 1.)))";
    let thrown = THROWN.replace("F (PROG 1. 1.)) ;", &format!("F (PROG 1. 1.)) {pull} ;"));
    assert_ne!(thrown, THROWN);
    for times in ["0.05 0.052", "0.0500000000001 0.052", "0.05000000001 0.052", "0.0500000001 0.052"] {
        let r = ok(&format!(
            "{thrown} TAB.RESTITUTION = 0.5 ; TAB.TEMPS_CALCULES = PROG {times} ; DYN_NL TAB ; {LAST}"
        ));
        near(r.real("PERTE"), 1.125, 1e-7);
        near(r.real("V"), -0.5, 1e-3);
    }
}

/// On a stop at the first time, but leaving it: by its velocity, or without one
/// by its forces. The bar then comes back and bounces.
#[test]
fn a_mass_that_leaves_a_stop_at_the_start_is_not_held() {
    let base = THROWN.replace("MAXI", "MINI");
    let base = base.split("TAB.CHARGEMENT").next().unwrap();
    let force = |f: f64| {
        format!("TAB.CHARGEMENT = CHAR 'MECA' (FORC FX {f} (L)) (EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.)) ;")
    };
    // `a = -100`: back at t = 0.02, then up again, at its top at t = 0.03.
    for times in ["0.03", "0.001 PAS 0.001 0.03"] {
        let r =
            ok(&format!("{base} {} TAB.TEMPS_CALCULES = PROG {times} ; DYN_NL TAB ; {LAST}", force(-300.0)));
        near(r.real("U"), 0.005, 1e-9);
        near(r.real("V"), 0.0, 1e-8);
    }
    let r = ok(&format!(
        "{base} TAB.VITESSE_INITIALE = MANU CHPO L 1 UX 0. ; {} TAB.TEMPS_CALCULES = PROG 0.03 ;
         DYN_NL TAB ; {LAST}",
        force(300.0)
    ));
    near(r.real("U"), 0.045, 1e-9);
}

#[test]
fn an_unstressed_tendon_pulls_nothing() {
    for draw in ["", "'RECU' 0.01 'YOUN' 2.E11 'SECT' 1.E-4"] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 2 A B ;
             R = PRECONT L 'TENS' 0. 'FROT' 0.2 'ANCR' A {draw} ;
             TA = EXTR R.TENSION TENS A ; FA = EXTR R.FORCES FX A ; FB = EXTR R.FORCES FX B ;"
        ));
        assert_eq!([r.real("TA"), r.real("FA"), r.real("FB")], [0.0; 3]);
    }
}

#[test]
fn young_and_section_are_positive_one_by_one() {
    for values in ["'YOUN' -1. 'SECT' -1.", "'YOUN' 0. 'SECT' 1.", "'YOUN' 1. 'SECT' -1."] {
        for slip in ["0.", "0.1"] {
            fails(
                &format!(
                    "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
                     R = PRECONT L 'TENS' 1. 'ANCR' A 'RECU' {slip} {values} ;"
                ),
                ErrorKind::Value,
            );
        }
    }
}

/// `ENERGIES` is a result of `DYN_NL` only.
#[test]
fn pasapas_leaves_an_energies_entry_of_the_user_alone() {
    let r = ok(&format!(
        "{BAR} {ELASTIC} TAB.BLOCAGES_MECANIQUES = CL ; TAB.ENERGIES = 42 ;
         TAB.DYNAMIQUE = VRAI ; TAB.TEMPS_CALCULES = PROG 0.01 ; PASAPAS TAB ; K = TAB.ENERGIES ;"
    ));
    assert_eq!(r.int("K"), 42);
}
