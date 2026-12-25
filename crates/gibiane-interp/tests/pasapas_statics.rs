//! Statics of `PASAPAS`: balance of the first state, and perfect plasticity
//! where whole parts of the structure flow.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::ErrorKind;

const E: f64 = 2e11;
const ALPH: f64 = 1.2e-5;
const SECT: f64 = 0.01;

/// A bar of length 2 along X, `P1` to `P2`, in `n` elements, with its
/// conditions `CL1`, `CL2`, `CYZ` and the table `TAB`.
fn bar(n: usize, law: &str, more: &str) -> String {
    format!(
        "OPTI DIME 3 ELEM SEG2 ; P1 = 0. 0. 0. ; P2 = 2. 0. 0. ; LIG = DROI {n} P1 P2 ;
         MOM = MODE LIG MECANIQUE ELASTIQUE {law} BARR ; TAB = TABL ; TAB.MODELE = MOM ;
         TAB.CARACTERISTIQUES = MATE MOM YOUN {E:?} NU 0.3 ALPH {ALPH:?} SECT {SECT} {more} ;
         CL1 = BLOQ UX P1 ; CL2 = BLOQ UX P2 ; CYZ = (BLOQ UY LIG) ET (BLOQ UZ LIG) ;
         TAB.PRECISION = 1.E-10 ;"
    )
}

/// Uniform temperature through the values `t` at the times 0, 1, 2...
fn uniform(support: &str, t: &[f64]) -> String {
    let list = |v: Vec<f64>| v.iter().map(|x| format!("{x:?}")).collect::<Vec<_>>().join(" ");
    let times = list((0..t.len()).map(|i| i as f64).collect());
    format!(
        "CHT = CHAR T (MANU CHPO {support} 1 T 1.) (EVOL MANU T (PROG {times}) F (PROG {})) ;",
        list(t.to_vec())
    )
}

/// Constant loading.
const HELD: &str = "EC = EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.) ;";

#[test]
fn the_first_state_balances_the_thermal_strains() {
    for n in [1, 2, 5] {
        for (first, reference) in [(20.0, 50.0), (90.0, 50.0), (-10.0, 0.0), (50.0, 50.0)] {
            let strain = ALPH * (first - reference);
            for (held, clamped) in [("CL1", false), ("CL1 ET CL2", true)] {
                let r = ok(&format!(
                    "{} {} TAB.BLOCAGES_MECANIQUES = {held} ET CYZ ; TAB.CHARGEMENT = CHT ;
                     TAB.TALPHA_REFERENCE = {reference:?} ; TAB.TEMPS_CALCULES = PROG 1. ; PASAPAS TAB ;
                     U = EXTR (TAB.DEPLACEMENTS. 0) UX P2 ; R2 = EXTR (TAB.REACTIONS. 0) FX P1 ;
                     N1 = MINI (EXCO EFFX (TAB.CONTRAINTES. 0)) ; N2 = MAXI (EXCO EFFX (TAB.CONTRAINTES. 0)) ;
                     V = EXTR (TAB.DEPLACEMENTS. 1) UX P2 ;",
                    bar(n, "", ""),
                    uniform("LIG", &[first, 120.0])
                ));
                let near = |got: f64, want: f64, scale: f64| {
                    assert!((got - want).abs() <= 1e-9 * scale, "{got:e} for {want:e}")
                };
                let force = if clamped { -E * SECT * strain } else { 0.0 };
                near(r.real("U"), if clamped { 0.0 } else { 2.0 * strain }, 1e-3);
                near(r.real("N1"), force, 1e6);
                near(r.real("N2"), force, 1e6);
                near(r.real("R2"), -force, 1e6);
                near(r.real("V"), if clamped { 0.0 } else { 2.0 * ALPH * (120.0 - reference) }, 1e-3);
            }
        }
    }
}

/// Forces, imposed displacements and stops of the first time act on rank 0.
#[test]
fn the_first_state_balances_the_loads() {
    let run = |held: &str, load: &str| {
        let r = ok(&format!(
            "{} {HELD} CS = BLOQ UX MAXI P2 ; TAB.BLOCAGES_MECANIQUES = CL1 ET CYZ {held} ;
             TAB.CHARGEMENT = {load} ; TAB.TEMPS_CALCULES = PROG 1. ; PASAPAS TAB ;
             U0 = EXTR (TAB.DEPLACEMENTS. 0) UX P2 ; U1 = EXTR (TAB.DEPLACEMENTS. 1) UX P2 ;
             R0 = EXTR (TAB.REACTIONS. 0) FX P1 ; R1 = EXTR (TAB.REACTIONS. 1) FX P1 ;",
            bar(3, "", "")
        ));
        // The loading is constant: so is the state.
        close(r.real("U0"), r.real("U1"), 1e-9);
        close(r.real("R0"), r.real("R1"), 1e-9);
        (r.real("U0"), r.real("R0"))
    };
    let k = E * SECT / 2.0;
    let (u, r) = run("", "CHAR MECA (FORC FX 2.E5 P2) EC");
    close(u, 2e5 / k, 1e-9);
    close(r, -2e5, 1e-9);
    let (u, r) = run("ET CL2", "CHAR DIMP (DEPI CL2 1.E-4) EC");
    close(u, 1e-4, 1e-9);
    close(r, -1e-4 * k, 1e-9);
    // A stop on the way, then one out of reach.
    let stop = |gap: &str| format!("(CHAR MECA (FORC FX 2.E5 P2) EC) ET (CHAR DIMP (DEPI CS {gap}) EC)");
    let (u, r) = run("ET CS", &stop("1.E-4"));
    close(u, 1e-4, 1e-9);
    close(r, -1e-4 * k, 1e-9);
    close(run("ET CS", &stop("1.E-3")).0, 2e5 / k, 1e-9);
}

/// A plate held on two sides across X, free along Y.
#[test]
fn the_first_state_of_a_plate_is_balanced() {
    for elem in ["TRI3", "QUA4", "QUA8"] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM {elem} MODE PLAN CONT ; A = 0. 0. ; B = 2. 0. ; L = DROI 4 A B ;
             S = L TRAN 3 (0. 1.) ; MOM = MODE S MECANIQUE ELASTIQUE ; TAB = TABL ; TAB.MODELE = MOM ;
             TAB.CARACTERISTIQUES = MATE MOM YOUN {E:?} NU 0.3 ALPH {ALPH:?} ; {}
             CR = BLOQ UX (COTE 2 S) ; TAB.BLOCAGES_MECANIQUES = (BLOQ UX (COTE 4 S)) ET (BLOQ UY L) ET CR ;
             TAB.CHARGEMENT = CHT ; TAB.TALPHA_REFERENCE = 50. ; TAB.TEMPS_CALCULES = PROG 1. ; PASAPAS TAB ;
             U = EXTR (TAB.DEPLACEMENTS. 0) UY (POIN S PROC (2. 1.)) ; SG = TAB.CONTRAINTES. 0 ;
             S1 = MINI (EXCO SMXX SG) ; S2 = MAXI (EXCO SMXX SG) ; S3 = MAXI ABS (EXCO SMYY SG) ;
             RX = MAXI (EXCO FX (RESU (REAC CR (TAB.DEPLACEMENTS. 0)))) ;",
            uniform("S", &[20.0, 50.0])
        ));
        let stress = E * ALPH * 30.0;
        close(r.real("U"), -1.3 * ALPH * 30.0, 1e-9);
        close(r.real("S1"), stress, 1e-9);
        close(r.real("S2"), stress, 1e-9);
        assert!(r.real("S3") < 1e-9 * stress);
        close(r.real("RX"), stress, 1e-9);
    }
}

/// A given first state is not touched, and in dynamics the accelerations, not
/// the displacements, balance the forces.
#[test]
fn given_and_dynamic_first_states_stay() {
    let r = ok(&format!(
        "{} {} TAB.BLOCAGES_MECANIQUES = CL1 ET CYZ ; TAB.CHARGEMENT = CHT ; TAB.TALPHA_REFERENCE = 50. ;
         TAB.DEPLACEMENTS = TABL ; TAB.DEPLACEMENTS. 0 = MANU CHPO P2 1 UX 1.E-4 ;
         TAB.TEMPS_CALCULES = PROG 1. ; PASAPAS TAB ;
         U = EXTR (TAB.DEPLACEMENTS. 0) UX P2 ; N = MAXI (EXCO EFFX (TAB.CONTRAINTES. 0)) ;
         V = EXTR (TAB.DEPLACEMENTS. 1) UX P2 ;",
        bar(1, "", ""),
        uniform("LIG", &[20.0, 60.0])
    ));
    assert_eq!(r.real("U"), 1e-4);
    close(r.real("N"), E * SECT * (0.5e-4 + ALPH * 30.0), 1e-12);
    close(r.real("V"), 2.0 * ALPH * 10.0, 1e-9);
    let r = ok(&format!(
        "{} {} TAB.BLOCAGES_MECANIQUES = CL1 ET CYZ ; TAB.CHARGEMENT = CHT ; TAB.TALPHA_REFERENCE = 50. ;
         TAB.DYNAMIQUE = VRAI ; TAB.TEMPS_CALCULES = PROG 1.E-5 ; PASAPAS TAB ;
         U = MAXI ABS (EXCO UX (TAB.DEPLACEMENTS. 0)) ; V = MAXI ABS (EXCO UX (TAB.VITESSES. 0)) ;
         A = EXTR (TAB.ACCELERATIONS. 0) UX P2 ;",
        bar(1, "", "RHO 7800."),
        uniform("LIG", &[20.0, 20.0])
    ));
    assert_eq!((r.real("U"), r.real("V")), (0.0, 0.0));
    // Consistent mass of the free end: a third of the bar.
    close(r.real("A"), -E * SECT * ALPH * 30.0 / (7800.0 * SECT * 2.0 / 3.0), 1e-9);
}

/// No balance at the first time is an error, not a state.
#[test]
fn a_first_state_without_balance_is_refused() {
    let first = |law: &str, more: &str, held: &str, force: &str| {
        format!(
            "{} {HELD} TAB.BLOCAGES_MECANIQUES = {held} ; TAB.TEMPS_CALCULES = PROG 1. ;
             TAB.CHARGEMENT = CHAR MECA (FORC FX {force} P2) EC ; PASAPAS TAB ;",
            bar(1, law, more)
        )
    };
    let e = fails(&first("", "", "CYZ", "1."), ErrorKind::SingularMatrix);
    assert!(e.message.contains("premier instant"), "{e}");
    let (law, limit) = ("PLASTIQUE PARFAIT", "SIGY 1.5E8");
    let e = fails(&first(law, limit, "CL1 ET CYZ", "1.51E6"), ErrorKind::Value);
    assert!(e.message.contains("premier instant") && e.message.contains("convergence"), "{e}");
    let (r, _) = listing(&first(law, limit, "CL1 ET CYZ", "1.49E6"));
    assert!(r.error.is_none());
}

const SIGY: f64 = 1.5e8;
const PERFECT: &str = "PLASTIQUE PARFAIT";
const LIMIT: f64 = SIGY * SECT;

/// Force of a clamped bar whose mean temperature goes through `t`, by the
/// return mapping in one dimension: the parts share one force, and only the
/// sum of their plastic strains matters.
fn clamped_force(t: &[f64], per_step: usize) -> Vec<f64> {
    let held: Vec<(f64, f64)> = t.iter().map(|&t| (t, 0.0)).collect();
    driven_force(&held, per_step)
}

/// The same with its end moved: mean temperature and elongation over the length.
fn driven_force(path: &[(f64, f64)], per_step: usize) -> Vec<f64> {
    let mut plastic = 0.0;
    let mut out = Vec::new();
    for (step, ends) in path.windows(2).enumerate() {
        for i in usize::from(step > 0)..=per_step {
            let share = i as f64 / per_step as f64;
            let between = |a: f64, b: f64| a + (b - a) * share;
            let trial = E * (between(ends[0].1, ends[1].1) - ALPH * between(ends[0].0, ends[1].0) - plastic);
            let stress = trial.clamp(-SIGY, SIGY);
            plastic += (trial - stress) / E;
            out.push(stress * SECT);
        }
    }
    out
}

/// Extreme forces of the bar and reaction at `P2` in the states `0..count`, as
/// the scalars `N0`, `X0`, `R0`, `N1`...
fn forces(count: usize) -> String {
    let one = |k| {
        format!(
            "SG = EXCO EFFX (TAB.CONTRAINTES. {k}) ; N{k} = MINI SG ; X{k} = MAXI SG ;
             R{k} = EXTR (TAB.REACTIONS. {k}) FX P2 ;"
        )
    };
    (0..count).map(one).collect()
}

#[track_caller]
fn near_limit(got: f64, force: f64, what: &str) {
    assert!((got - force).abs() <= 1e-8 * LIMIT, "{what}: {got:e} for {force:e}");
}

/// Heating beyond yield, cooling beyond it the other way, and large jumps. The
/// temperature is uniform or not: then some parts flow while others do not.
#[test]
fn clamped_perfectly_plastic_bars_follow_the_return_mapping() {
    let history = [0.0, 50.0, 100.0, 150.0, 50.0, -50.0, -100.0, 0.0, 400.0, -400.0];
    for n in [1, 2, 3, 8, 40] {
        for shape in ["uniform", "gradient", "spot", "wave"] {
            let nodal = |i: usize| match shape {
                "uniform" => 1.0,
                "gradient" => 2.0 * i as f64 / n as f64,
                // Two elements only are heated.
                "spot" => {
                    if i == n / 2 {
                        n as f64 / 2.0
                    } else {
                        0.0
                    }
                }
                _ => [5.0, 5.0, -3.0, -3.0][i % 4],
            };
            let mean = (0..n).map(|i| 0.5 * (nodal(i) + nodal(i + 1))).sum::<f64>() / n as f64;
            let value = |i: usize| {
                let x = 2.0 * i as f64 / n as f64;
                format!("(MANU CHPO (POIN LIG PROC ({x:?} 0. 0.)) 1 T {:?})", nodal(i))
            };
            let field = (0..=n).map(value).collect::<Vec<_>>().join(" ET\n");
            for per_step in [1, 4] {
                let expected = clamped_force(&history.map(|t| t * mean), per_step);
                let r = ok(&format!(
                    "{} ZF = {field} ; TAB.BLOCAGES_MECANIQUES = CL1 ET CL2 ET CYZ ;
                     TAB.CHARGEMENT = CHAR T ZF (EVOL MANU T (PROG 0. PAS 1. 9.)
                         F (PROG 0. 50. 100. 150. 50. -50. -100. 0. 400. -400.)) ;
                     TAB.TEMPS_CALCULES = PROG 0. PAS {:?} 9. ; PASAPAS TAB ; {}",
                    bar(n, PERFECT, "SIGY 1.5E8"),
                    1.0 / per_step as f64,
                    forces(expected.len())
                ));
                for (k, force) in expected.into_iter().enumerate() {
                    for of in ["N", "X", "R"] {
                        let what = format!("{of}{k}, {shape}, {n} elements, {per_step} per step");
                        near_limit(r.real(&format!("{of}{k}")), force, &what);
                    }
                }
            }
        }
    }
}

/// Imposed stretching of a bar, a stop met by a bar that flows, a first state
/// beyond yield, and a hardening curve that ends flat.
#[test]
fn bars_flow_under_conditions() {
    for n in [1, 2, 7] {
        let r = ok(&format!(
            "{} {HELD} TAB.BLOCAGES_MECANIQUES = CL1 ET CL2 ET CYZ ; TAB.TEMPS_CALCULES = PROG 1. 2. 3. ;
             TAB.CHARGEMENT = CHAR DIMP (DEPI CL2 1.) (EVOL MANU T (PROG 0. 1. 2. 3.)
                 F (PROG 0. 1.E-2 9.E-3 -1.E-2)) ; PASAPAS TAB ; {}",
            bar(n, PERFECT, "SIGY 1.5E8"),
            forces(4)
        ));
        // Unloading by 1E-3 over the length 2.
        for (k, force) in [(1, LIMIT), (2, LIMIT - E * SECT * 0.5e-3), (3, -LIMIT)] {
            near_limit(r.real(&format!("N{k}")), force, "stretched bar");
            near_limit(r.real(&format!("X{k}")), force, "stretched bar");
            near_limit(r.real(&format!("R{k}")), force, "stretched bar");
        }
        let r = ok(&format!(
            "{} {HELD} {} CS = BLOQ UX MAXI P2 ; TAB.BLOCAGES_MECANIQUES = CL1 ET CYZ ET CS ;
             TAB.CHARGEMENT = CHT ET (CHAR DIMP (DEPI CS 1.2E-3) EC) ; TAB.TEMPS_CALCULES = PROG 1. 2. 3. ;
             PASAPAS TAB ; {} U1 = EXTR (TAB.DEPLACEMENTS. 1) UX P2 ; U3 = EXTR (TAB.DEPLACEMENTS. 3) UX P2 ;",
            bar(n, PERFECT, "SIGY 1.5E8"),
            uniform("LIG", &[0.0, 25.0, 200.0, 0.0]),
            forces(4)
        ));
        close(r.real("U1"), 2.0 * ALPH * 25.0, 1e-9);
        // The stop takes 50 K of the 200, yielding 62.5: the rest has flowed.
        close(r.real("U3"), -2.0 * ALPH * (200.0 - 50.0 - 62.5), 1e-7);
        for (k, force) in [(1, 0.0), (2, -LIMIT), (3, 0.0)] {
            near_limit(r.real(&format!("N{k}")), force, "stopped bar");
            near_limit(r.real(&format!("R{k}")), force, "stopped bar");
        }
        let r = ok(&format!(
            "{} {} TAB.BLOCAGES_MECANIQUES = CL1 ET CL2 ET CYZ ; TAB.TEMPS_CALCULES = PROG 1. ;
             TAB.CHARGEMENT = CHT ; TAB.TALPHA_REFERENCE = 50. ; PASAPAS TAB ; {}",
            bar(n, PERFECT, "SIGY 1.5E8"),
            uniform("LIG", &[200.0, 150.0]),
            forces(2)
        ));
        for (k, force) in [(0, -LIMIT), (1, -LIMIT + E * SECT * ALPH * 50.0)] {
            near_limit(r.real(&format!("X{k}")), force, "first state");
            near_limit(r.real(&format!("R{k}")), force, "first state");
        }
        let r = ok(&format!(
            "{} {} TAB.BLOCAGES_MECANIQUES = CL1 ET CL2 ET CYZ ; TAB.TEMPS_CALCULES = PROG 1. 2. ;
             TAB.CHARGEMENT = CHT ; PASAPAS TAB ; {}",
            bar(n, "PLASTIQUE", "TRAC (EVOL MANU EPSI (PROG 0. 0.5E-3 1.5E-3) SIGM (PROG 0. 1.E8 1.5E8))"),
            uniform("LIG", &[0.0, -100.0, -300.0]),
            forces(3)
        ));
        near_limit(r.real("N1"), SECT * (1e8 + 0.5e11 * (1.2e-3 - 0.5e-3)), "hardening");
        near_limit(r.real("N2"), LIMIT, "flat end");
        near_limit(r.real("R2"), LIMIT, "flat end");
    }
}

/// A force beyond what the bar can carry has no balance, however close, with
/// any number of parts that flow. Just below, there is one.
#[test]
fn collapse_is_not_a_state() {
    let pulled = |n: usize, held: &str, at: &str, force: f64, then: &str| {
        format!(
            "{} PM = POIN LIG PROC (1. 0. 0.) ; TAB.BLOCAGES_MECANIQUES = {held} ET CYZ ;
             TAB.CHARGEMENT = CHAR MECA (FORC FX {force:?} {at}) (EVOL MANU T (PROG 0. 1.) F (PROG 0. 1.)) ;
             TAB.TEMPS_CALCULES = PROG 1. ; PASAPAS TAB ; {then}",
            bar(n, PERFECT, "SIGY 1.5E8")
        )
    };
    let extremes = "SG = EXCO EFFX (TAB.CONTRAINTES. 1) ; N1 = MINI SG ; X1 = MAXI SG ;";
    for n in [2, 4, 8] {
        for (held, at, limit) in [("CL1", "P2", LIMIT), ("CL1 ET CL2", "PM", 2.0 * LIMIT)] {
            for sign in [1.0, -1.0] {
                for excess in [1e-6, 1e-2, 1.0, 1e3] {
                    let e = fails(&pulled(n, held, at, sign * limit * (1.0 + excess), ""), ErrorKind::Value);
                    assert!(e.message.contains("convergence"), "{e}");
                }
                let r = ok(&pulled(n, held, at, sign * limit * (1.0 - 1e-6), extremes));
                let (low, high) = (r.real("N1").abs(), r.real("X1").abs());
                near_limit(low.max(high), LIMIT * (1.0 - 1e-6), "just below collapse");
            }
        }
    }
    // A bar that flows everywhere, then pushed in its middle: one half unloads.
    for n in [2, 4, 8] {
        let pushed = |force: f64, then: &str| {
            format!(
                "{} {} PM = POIN LIG PROC (1. 0. 0.) ; TAB.BLOCAGES_MECANIQUES = CL1 ET CL2 ET CYZ ;
                 TAB.CHARGEMENT = CHT ET (CHAR MECA (FORC FX {force:?} PM)
                     (EVOL MANU T (PROG 0. 1. 2.) F (PROG 0. 0. 1.))) ;
                 TAB.TEMPS_CALCULES = PROG 1. 2. ; PASAPAS TAB ; {then}",
                bar(n, PERFECT, "SIGY 1.5E8"),
                uniform("LIG", &[0.0, 150.0, 150.0])
            )
        };
        let r = ok(&pushed(0.8 * LIMIT, &forces(3)));
        near_limit(r.real("N2"), -LIMIT, "flowing half");
        near_limit(r.real("R2"), -LIMIT, "flowing half");
        near_limit(r.real("X2"), -0.2 * LIMIT, "unloaded half");
        let e = fails(&pushed(2.01 * LIMIT, ""), ErrorKind::Value);
        assert!(e.message.contains("convergence"), "{e}");
    }
    // A part held by nothing stays an error when the other one flows.
    let loose = format!(
        "{} {} TAB.BLOCAGES_MECANIQUES = CL1 ET CL2 ET (BLOQ UY LIG) ; TAB.TEMPS_CALCULES = PROG 1. ;
         TAB.CHARGEMENT = CHT ; PASAPAS TAB ;",
        bar(2, PERFECT, "SIGY 1.5E8"),
        uniform("LIG", &[0.0, 100.0])
    );
    assert!(listing(&loose).0.error.is_some());
}

/// Temperature and imposed end displacement together. Where every element
/// flows the tangent is singular and the unbalanced forces are null: the step
/// must still move the end. Histories: the end moved after the bar yields, the
/// end moved alone while it flows, unloading and reloading.
#[test]
fn imposed_ends_of_yielded_bars_are_reached() {
    // Mean temperature, then elongation over the length.
    let histories: [&[(f64, f64)]; 4] = [
        &[(0.0, 0.0), (150.0, 0.0), (200.0, 1e-3)],
        // Beyond yield from the first state on, then the end alone moves.
        &[(150.0, 0.0), (150.0, -5e-4), (150.0, -1e-3), (150.0, 1e-3)],
        &[(0.0, 0.0), (0.0, 2e-3), (0.0, 1.5e-3), (0.0, 2.5e-3), (0.0, -2e-3), (0.0, 0.0)],
        &[(0.0, 0.0), (100.0, 1e-3), (200.0, 1e-3), (300.0, 5e-3), (-100.0, -3e-3), (-100.0, -3e-3)],
    ];
    for n in [1, 2, 4, 8] {
        for spot in [false, true] {
            let nodal = |i: usize| match spot {
                false => 1.0,
                true if i == n / 2 => n as f64 / 2.0,
                true => 0.0,
            };
            let mean = (0..n).map(|i| 0.5 * (nodal(i) + nodal(i + 1))).sum::<f64>() / n as f64;
            let value = |i: usize| {
                let x = 2.0 * i as f64 / n as f64;
                format!("(MANU CHPO (POIN LIG PROC ({x:?} 0. 0.)) 1 T {:?})", nodal(i))
            };
            let field = (0..=n).map(value).collect::<Vec<_>>().join(" ET\n");
            for (which, history) in histories.into_iter().enumerate() {
                for per_step in [1, 4] {
                    let path: Vec<_> = history.iter().map(|&(t, d)| (t * mean, d)).collect();
                    let expected = driven_force(&path, per_step);
                    let list = |f: fn(&(f64, f64)) -> f64| {
                        history.iter().map(|p| format!("{:?}", f(p))).collect::<Vec<_>>().join(" ")
                    };
                    let times = (0..history.len()).map(|i| format!("{i}.")).collect::<Vec<_>>().join(" ");
                    let last = history.len() - 1;
                    let end = (0..expected.len())
                        .map(|k| format!("U{k} = EXTR (TAB.DEPLACEMENTS. {k}) UX P2 ;"))
                        .collect::<String>();
                    let r = ok(&format!(
                        "{} ZF = {field} ; TAB.BLOCAGES_MECANIQUES = CL1 ET CL2 ET CYZ ;
                         TAB.CHARGEMENT = (CHAR T ZF (EVOL MANU T (PROG {times}) F (PROG {})))
                             ET (CHAR DIMP (DEPI CL2 2.) (EVOL MANU T (PROG {times}) F (PROG {}))) ;
                         TAB.TALPHA_REFERENCE = 0. ;
                         TAB.TEMPS_CALCULES = PROG 0. PAS {:?} {last}. ; PASAPAS TAB ; {}{end}",
                        bar(n, PERFECT, "SIGY 1.5E8"),
                        list(|p| p.0),
                        list(|p| p.1),
                        1.0 / per_step as f64,
                        forces(expected.len())
                    ));
                    for (k, force) in expected.into_iter().enumerate() {
                        let what =
                            format!("history {which}, {n} elements, spot {spot}, {per_step}/step, {k}");
                        for of in ["N", "X", "R"] {
                            near_limit(r.real(&format!("{of}{k}")), force, &what);
                        }
                        let at = k as f64 / per_step as f64;
                        let (low, share) =
                            ((at as usize).min(last - 1), at - (at as usize).min(last - 1) as f64);
                        let moved = 2.0 * (history[low].1 + share * (history[low + 1].1 - history[low].1));
                        let got = r.real(&format!("U{k}"));
                        assert!((got - moved).abs() <= 1e-12, "{what}: {got:e} for {moved:e}");
                    }
                }
            }
        }
    }
}

/// One half follows its imposed middle, the other carries a force: it may reach
/// the limit, not pass it. An imposed end may also stop exactly at yield.
#[test]
fn imposed_values_meet_the_yield_limit() {
    let run = |n: usize, move_to: f64, force: f64, then: &str| {
        format!(
            "{} {} PM = POIN LIG PROC (1. 0. 0.) ; CM = BLOQ UX PM ;
             TAB.BLOCAGES_MECANIQUES = CL1 ET CM ET CYZ ;
             TAB.CHARGEMENT = CHT ET (CHAR MECA (FORC FX {force:?} P2) (EVOL MANU T (PROG 0. 1. 2.) F (PROG 0. 0. 1.)))
                 ET (CHAR DIMP (DEPI CM 1.) (EVOL MANU T (PROG 0. 1. 2.) F (PROG 0. 0. {move_to:?}))) ;
             TAB.TEMPS_CALCULES = PROG 1. 2. ; PASAPAS TAB ; {then}",
            bar(n, PERFECT, "SIGY 1.5E8"),
            uniform("LIG", &[0.0, 150.0, 200.0])
        )
    };
    let read = "U = EXTR (TAB.DEPLACEMENTS. 2) UX PM ; SG = EXCO EFFX (TAB.CONTRAINTES. 2) ;
                N = MINI SG ; X = MAXI SG ;";
    for n in [2, 4, 8] {
        for force in [LIMIT, -LIMIT] {
            let r = ok(&run(n, 1e-3, force, read));
            assert!((r.real("U") - 1e-3).abs() <= 1e-12);
            near_limit(r.real(if force > 0.0 { "X" } else { "N" }), force, "force at the limit");
            let e = fails(&run(n, 1e-3, force * (1.0 + 1e-6), ""), ErrorKind::Value);
            assert!(e.message.contains("convergence"), "{e}");
        }
        let yield_end = 2.0 * SIGY / E;
        let r = ok(&format!(
            "{} {HELD} TAB.BLOCAGES_MECANIQUES = CL1 ET CL2 ET CYZ ; TAB.TEMPS_CALCULES = PROG 1. 2. ;
             TAB.CHARGEMENT = CHAR DIMP (DEPI CL2 {yield_end:?}) EC ; PASAPAS TAB ; {}",
            bar(n, PERFECT, "SIGY 1.5E8"),
            forces(3)
        ));
        near_limit(r.real("N2"), LIMIT, "end at yield");
        near_limit(r.real("R2"), LIMIT, "end at yield");
    }
}
