//! `MODE ... THERMIQUE PHASE` through `PASAPAS`: limits and refusals. The closed
//! forms are in `corpus/phase-change` and `gibiane-fem/tests/phase.rs`.

mod common;

use common::{Scalars, fails, ok};
use gibiane_core::ErrorKind::{self, Model, Unsupported, Value};

/// A bar of two elements under a uniform source, `rho c = 1`, `rho L = 10`,
/// transition at 0.
fn bar(extra: &str, material: &str, initial: &str, table: &str) -> String {
    format!(
        "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; M = POIN 0.5 ; B = POIN 1. ;
         L1 = DROI 1 A M ; L2 = DROI 1 M B ; L = L1 ET L2 ;
         MO = MODE L THERMIQUE PHASE ; {extra}
         MA = {material} ; TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
         EV = EVOL MANU (PROG 0. 100.) (PROG 1. 1.) ;
         TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO L 1 T {initial} ;
         TAB.TEMPS_CALCULES = PROG 0. PAS 1. 8. ; {table} PASAPAS TAB ;
         TA = EXTR (TAB.TEMPERATURES. 8) T A ; TB = EXTR (TAB.TEMPERATURES. 8) T B ;"
    )
}

const MATERIAL: &str = "MATE MO K 1. RHO 1. 'C' 1. TPHA 0. QLAT 10.";
const SOURCE: &str = "TAB.CHARGEMENT = CHAR 'Q' (SOUR MO 2. L MA) EV ;";

#[track_caller]
fn refused(source: &str, kind: ErrorKind, word: &str) {
    let e = fails(source, kind);
    assert!(e.to_string().contains(word), "{e}");
}

fn close(a: f64, b: f64, tolerance: f64) {
    assert!((a - b).abs() <= tolerance, "{a} != {b}");
}

#[test]
fn latent_heat_delays_the_temperature() {
    // From -4: 4 to reach the transition, 10 to cross it, 16 given.
    let r = ok(&bar("", MATERIAL, "-4.", SOURCE));
    close(r.real("TA"), 2.0, 1e-9);
    close(r.real("TB"), 2.0, 1e-9);
}

/// Without latent heat the phase zone is ordinary conduction.
#[test]
fn zero_latent_heat() {
    let r = ok(&bar("", "MATE MO K 1. RHO 1. 'C' 1. TPHA 0. QLAT 0.", "-4.", SOURCE));
    close(r.real("TA"), 12.0, 1e-9);
}

/// A wall held at the transition exchanges heat without moving the far end
/// above it, and a wall held below it freezes a liquid bar.
#[test]
fn imposed_temperature_at_and_below_the_transition() {
    let held = |wall: &str| {
        format!(
            "BL = BLOQ T A ; TAB.BLOCAGES_THERMIQUES = BL ; TAB.CHARGEMENT = CHAR 'TIMP' (DEPI BL {wall}) EV ;"
        )
    };
    let r = ok(&bar("", MATERIAL, "3.", &held("0.")));
    assert!(r.real("TB") >= -1e-9 && r.real("TB") < 3.0, "{}", r.real("TB"));
    let r = ok(&bar("", MATERIAL, "3.", &held("-5.")));
    close(r.real("TA"), -5.0, 1e-12);
    assert!(r.real("TB") < 3.0);
}

#[test]
fn phase_data_are_checked() {
    refused(&bar("", MATERIAL, "0.", SOURCE), Value, "fraction liquide indeterminee");
    refused(&bar("", "MATE MO K 1. RHO 1. 'C' 1. QLAT 10.", "-4.", SOURCE), Model, "TPHA absent");
    refused(&bar("", "MATE MO K 1. RHO 1. 'C' 1. TPHA 0.", "-4.", SOURCE), Model, "QLAT absent");
    let negative = "MATE MO K 1. RHO 1. 'C' 1. TPHA 0. QLAT -1.";
    refused(&bar("", negative, "-4.", SOURCE), Value, "QLAT");
    let empty = "MATE MO K 1. RHO 0. 'C' 1. TPHA 0. QLAT 1.";
    refused(&bar("", empty, "-4.", SOURCE), Value, "RHO");
    refused(&bar("", "MATE MO K 1. TPHA 0. QLAT 1.", "-4.", SOURCE), Model, "RHO absent");
    let tied = "RE = RELA 1. T A - 1. T B ; TAB.BLOCAGES_THERMIQUES = RE ;";
    refused(&bar("", MATERIAL, "-4.", tied), Unsupported, "blocage simple");
}

#[test]
fn phase_is_a_conduction_model() {
    let mesh = "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ; S = L TRAN 1 (0. 1.) ;";
    for words in ["MECANIQUE ELASTIQUE PHASE", "THERMIQUE ORTHOTROPE PHASE", "THERMIQUE PHASE ORTHOTROPE"] {
        fails(&format!("{mesh} MO = MODE S {words} ;"), Unsupported);
    }
    refused(&format!("{mesh} MO = MODE L THERMIQUE PHASE CONVECTION ;"), Unsupported, "PHASE");
    refused(&format!("{mesh} MO = MODE S THERMIQUE ; MA = MATE MO K 1. TPHA 0. ;"), Model, "TPHA inconnu");
}

/// Two elements of unit length on `A M B`, `K = 1`, each with its own material:
/// `rho c = 3` on `A M` (`rho = 2`) and `rho c = 2` on `M B` (`rho = 4`). A
/// zone given `TPHA` and `QLAT` is a `PHASE` one.
fn mixed(phase: [Option<&str>; 2], setup: &str, after: &str) -> String {
    let model = |i: usize| if phase[i].is_some() { "THERMIQUE PHASE" } else { "THERMIQUE" };
    format!(
        "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; M = POIN 1. ; B = POIN 2. ;
         L1 = DROI 1 A M ; L2 = DROI 1 M B ; L = L1 ET L2 ;
         M1 = MODE L1 {} ; M2 = MODE L2 {} ; MO = M1 ET M2 ;
         MA = (MATE M1 K 1. RHO 2. 'C' 1.5 {}) ET (MATE M2 K 1. RHO 4. 'C' 0.5 {}) ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
         TAB.TEMPERATURES = TABL ; {setup} PASAPAS TAB ; {after}",
        model(0),
        model(1),
        phase[0].unwrap_or(""),
        phase[1].unwrap_or(""),
    )
}

/// One implicit Euler step of 1 s from 0, the wall `A` held at 1. By hand, with
/// the consistent capacity: `11/3 TM - 2/3 TB = 1/2` and `5/3 TB = 2/3 TM`.
/// With the lumped one: `5/2 TM + (TM - 1) + (TM - TB) = 0` and
/// `TB + TB - TM = 0`. Only a positive latent energy, anywhere in the model,
/// lumps the capacity; `QLAT = 0` everywhere is ordinary conduction, even from
/// a temperature equal to `TPHA`.
#[test]
fn capacity_is_lumped_only_with_latent_energy() {
    let wall = "BL = BLOQ T A ; TAB.BLOCAGES_THERMIQUES = BL ;
        EV = EVOL MANU (PROG 0. 100.) (PROG 1. 1.) ; TAB.CHARGEMENT = CHAR 'TIMP' (DEPI BL 1.) EV ;
        TAB.TEMPERATURES. 0 = MANU CHPO L 1 T 0. ; TAB.TEMPS_CALCULES = PROG 0. 1. ;";
    let read = "TM = EXTR (TAB.TEMPERATURES. 1) T M ; TB = EXTR (TAB.TEMPERATURES. 1) T B ;";
    let none = Some("TPHA 0. QLAT 0.");
    // Far above the temperatures reached: no node melts.
    let latent = Some("TPHA 10. QLAT 3.");
    let consistent = (5.0 / 34.0, 1.0 / 17.0);
    let lumped = (0.25, 0.125);
    for (phase, (tm, tb)) in [
        ([None, None], consistent),
        ([None, none], consistent),
        ([none, none], consistent),
        // Two `TPHA` at the shared node, without latent heat.
        ([Some("TPHA 0. QLAT 0."), Some("TPHA 1. QLAT 0.")], consistent),
        ([Some("TPHA 10. QLAT 0."), Some("TPHA 20. QLAT 3.")], lumped),
        ([Some("TPHA 20. QLAT 3."), Some("TPHA 10. QLAT 0.")], lumped),
        ([None, latent], lumped),
        ([latent, None], lumped),
        // Same `TPHA` as its neighbour, whose node it shares.
        ([Some("TPHA 10. QLAT 0."), latent], lumped),
    ] {
        let r = ok(&mixed(phase, wall, read));
        close(r.real("TM"), tm, 1e-12);
        close(r.real("TB"), tb, 1e-12);
    }
}

/// Adiabatic bar, `PHASE` on `A M` (`rho QLAT = 2 * 10`, `TPHA = 0`), ordinary
/// conduction on `M B`, from `-2, -2, x`. Lumped capacities are 1.5, 2.5 and 1,
/// so the enthalpy is `H = -8 + x`, the latent energy of the zone is 20, and the
/// bar ends uniform: `H / 5` if solid, 0 while melting, `(H - 20) / 5` if
/// liquid. A `QLAT` per unit volume would hold 10.
#[test]
fn mixed_model_ends_at_the_equilibrium_of_its_enthalpy() {
    for (hot, end) in [(3.0, -1.0), (23.0, 0.0), (38.0, 2.0)] {
        let setup = format!(
            "TAB.TEMPERATURES. 0 = (MANU CHPO L1 1 T -2.) ET (MANU CHPO (MANU POI1 B) 1 T {hot:?}) ;
             TAB.TEMPS_CALCULES = PROG 0. PAS 5. 500. ;"
        );
        let read = "TA = EXTR (TAB.TEMPERATURES. 100) T A ; TM = EXTR (TAB.TEMPERATURES. 100) T M ;
                    TB = EXTR (TAB.TEMPERATURES. 100) T B ;";
        let r = ok(&mixed([Some("TPHA 0. QLAT 10."), None], &setup, read));
        for node in ["TA", "TM", "TB"] {
            close(r.real(node), end, 1e-7);
        }
    }
}

/// Two zones of different `TPHA` share `M`: `rho c = 3` and 2, `rho QLAT = 2 q1`
/// and `4 q2`, `TPHA` 0 and 1. A large conductivity keeps the bar uniform, so
/// that the enthalpy `H = 5 T + 2 q1 [T > 0] + 4 q2 [T > 1]` follows the power
/// given at `M`.
fn two_transitions(latent: [f64; 2], reversed: bool, initial: f64, power: f64, times: &str) -> String {
    let [q1, q2] = latent;
    let (model, material) = if reversed { ("M2 ET M1", "MB ET MA") } else { ("M1 ET M2", "MA ET MB") };
    format!(
        "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; M = POIN 1. ; B = POIN 2. ;
         L1 = DROI 1 A M ; L2 = DROI 1 M B ; L = L1 ET L2 ;
         M1 = MODE L1 THERMIQUE PHASE ; M2 = MODE L2 THERMIQUE PHASE ;
         MA = MATE M1 K 1.E8 RHO 2. 'C' 1.5 TPHA 0. QLAT {q1:?} ;
         MB = MATE M2 K 1.E8 RHO 4. 'C' 0.5 TPHA 1. QLAT {q2:?} ;
         TAB = TABL ; TAB.MODELE = {model} ; TAB.CARACTERISTIQUES = {material} ;
         EV = EVOL MANU (PROG 0. 100.) (PROG 1. 1.) ;
         TAB.CHARGEMENT = CHAR 'Q' (MANU CHPO (MANU POI1 M) 1 'Q' {power:?}) EV ;
         TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO L 1 T {initial:?} ;
         TAB.TEMPS_CALCULES = {times} ; PASAPAS TAB ;"
    )
}

/// Temperature of the enthalpy `h`, latent energies `l1` at 0 and `l2` at 1.
fn at_enthalpy(h: f64, l1: f64, l2: f64) -> f64 {
    if h < 0.0 {
        h / 5.0
    } else if h <= l1 {
        0.0
    } else if h <= l1 + 5.0 {
        (h - l1) / 5.0
    } else if h <= l1 + l2 + 5.0 {
        1.0
    } else {
        (h - l1 - l2) / 5.0
    }
}

/// `QLAT` null or positive in each zone, heating and cooling, in one step
/// across everything or in several, in both orders of `ET`.
#[test]
fn two_transitions_at_a_shared_node() {
    for latent in [[0.0, 0.0], [0.0, 5.0], [5.0, 0.0], [5.0, 5.0]] {
        let (l1, l2) = (2.0 * latent[0], 4.0 * latent[1]);
        for (initial, power) in [(-2.0, 8.0), (3.0, -8.0)] {
            let h0: f64 = 5.0 * initial + if initial > 1.0 { l1 + l2 } else { 0.0 };
            for (times, steps, length) in [("PROG 0. 6.", 1, 6.0), ("PROG 0. PAS 1. 6.", 6, 1.0)] {
                for reversed in [false, true] {
                    let source = two_transitions(latent, reversed, initial, power, times);
                    let read: String =
                        (1..=steps).map(|i| format!("T{i} = EXTR (TAB.TEMPERATURES. {i}) T M ;")).collect();
                    let r = ok(&format!("{source} {read}"));
                    for i in 1..=steps {
                        let t = at_enthalpy(h0 + power * length * f64::from(i), l1, l2);
                        close(r.real(&format!("T{i}")), t, 1e-6);
                    }
                }
            }
        }
    }
}

/// A `TPHA` without latent heat is no plateau: a temperature equal to it is
/// accepted, one equal to a plateau of a shared node is not.
#[test]
fn initial_temperature_on_a_plateau_of_a_shared_node() {
    let times = "PROG 0. 1.";
    ok(&two_transitions([5.0, 0.0], false, 1.0, 8.0, times));
    ok(&two_transitions([0.0, 5.0], false, 0.0, 8.0, times));
    for (latent, initial) in [([5.0, 5.0], 0.0), ([5.0, 5.0], 1.0), ([0.0, 5.0], 1.0)] {
        refused(&two_transitions(latent, false, initial, 8.0, times), Value, "fraction liquide indeterminee");
    }
}
