//! States an analysis starts from or must refuse: contacts and plastic strains
//! present at the first time, matter turned inside out, contradictory materials
//! and impossible modal bases.

mod common;

use common::{Scalars, close, fails, ok};
use gibiane_core::ErrorKind;

const BAR: &str = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;";
const RAMP: &str = "EV = EVOL MANU T (PROG 0. 1.) F (PROG 0. 1.) ;";

#[track_caller]
fn near(got: f64, expected: f64) {
    assert!((got - expected).abs() < 1e-9, "got {got:e}, expected {expected:e}");
}

/// Unit mass at B against a stop. A stop acts on the first acceleration when it
/// is reached, not being left, and pushed against.
#[test]
fn a_stop_already_reached_holds_the_first_acceleration() {
    // Side of the stop, its place at t = 0 and 1, displacement and velocity of
    // B, force; then the first acceleration and reaction.
    for (side, stop, u, v, force, acceleration, reaction) in [
        ("MAXI", [0.0, 0.0], 0.0, 0.0, 10.0, 0.0, -10.0),
        ("MINI", [0.0, 0.0], 0.0, 0.0, -10.0, 0.0, 10.0),
        // Reached away from the origin: the spring of stiffness 1000 pulls too.
        ("MAXI", [0.001, 0.001], 0.001, 0.0, 10.0, 0.0, -9.0),
        // Pulled away, or not reached yet.
        ("MAXI", [0.0, 0.0], 0.0, 0.0, -10.0, -10.0, 0.0),
        ("MAXI", [0.5, 0.5], 0.0, 0.0, 10.0, 10.0, 0.0),
        ("MINI", [-0.5, -0.5], 0.0, 0.0, -10.0, -10.0, 0.0),
        // Left by the mass, then hit by it.
        ("MAXI", [0.0, 0.0], 0.0, -1.0, 10.0, 10.0, 0.0),
        ("MAXI", [0.0, 0.0], 0.0, 1.0, 10.0, 0.0, -10.0),
        // The stop itself goes away, or follows the mass.
        ("MAXI", [0.0, 1.0], 0.0, 0.0, 10.0, 10.0, 0.0),
        ("MAXI", [0.0, -1.0], 0.0, -1.0, 10.0, 0.0, -10.0),
    ] {
        let r = ok(&format!(
            "{BAR} MO = MODE L MECANIQUE ELASTIQUE BARR ; CS = BLOQ {side} UX B ;
             TAB = TABL ; TAB.MODELE = MO ; TAB.DYNAMIQUE = VRAI ;
             TAB.CARACTERISTIQUES = MATE MO YOUN 1000. SECT 1. RHO 3. ;
             TAB.BLOCAGES_MECANIQUES = (BLOQ UX A) ET (BLOQ UY L) ET CS ;
             TAB.CHARGEMENT = (CHAR MECA (FORC FX {force:?} B) (EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.)))
               ET (CHAR DIMP (DEPI CS 1.) (EVOL MANU T (PROG 0. 1.) F (PROG {:?} {:?}))) ;
             TAB.DEPLACEMENTS = TABL ; TAB.DEPLACEMENTS. 0 = MANU CHPO B 1 UX {u:?} ;
             TAB.VITESSES = TABL ; TAB.VITESSES. 0 = MANU CHPO B 1 UX {v:?} ;
             TAB.TEMPS_CALCULES = PROG 1.E-3 ; PASAPAS TAB ;
             A0 = EXTR (TAB.ACCELERATIONS. 0) UX B ; R0 = EXTR (TAB.REACTIONS. 0) FX B ;",
            stop[0], stop[1]
        ));
        near(r.real("A0"), acceleration);
        near(r.real("R0"), reaction);
    }
}

/// The balance that holds at the start holds at every step, for each scheme.
#[test]
fn a_mass_pushed_on_its_stop_stays_there() {
    let bar = format!(
        "{BAR} MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 1000. SECT 1. RHO 3. ;
         CL = (BLOQ UX A) ET (BLOQ UY L) ET (BLOQ MAXI UX B) ;
         CH = CHAR MECA (FORC FX 10. B) (EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.)) ;"
    );
    for scheme in ["", "TAB.HHT_ALPHA = -0.1 ;", "TAB.NEWMARK_BETA = 0.3025 ; TAB.NEWMARK_GAMMA = 0.6 ;"] {
        let r = ok(&format!(
            "{bar} TAB = TABL ; TAB.MODELE = MO ; TAB.DYNAMIQUE = VRAI ; TAB.CARACTERISTIQUES = MA ; {scheme}
             TAB.BLOCAGES_MECANIQUES = CL ; TAB.CHARGEMENT = CH ; TAB.TEMPS_CALCULES = PROG 0.01 0.02 0.05 ;
             PASAPAS TAB ;
             A0 = EXTR (TAB.ACCELERATIONS.0) UX B ; A1 = EXTR (TAB.ACCELERATIONS.1) UX B ;
             A2 = EXTR (TAB.ACCELERATIONS.2) UX B ; A3 = EXTR (TAB.ACCELERATIONS.3) UX B ;
             R0 = EXTR (TAB.REACTIONS.0) FX B ; R1 = EXTR (TAB.REACTIONS.1) FX B ;
             R2 = EXTR (TAB.REACTIONS.2) FX B ; R3 = EXTR (TAB.REACTIONS.3) FX B ;"
        ));
        for i in 0..4 {
            near(r.real(&format!("A{i}")), 0.0);
            near(r.real(&format!("R{i}")), -10.0);
        }
    }
    let r = ok(&format!(
        "{bar} TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.RAIDEUR = (RIGI MO MA) ET CL ;
         TM.MASSE = MASS MO MA ; T = DYNE TM CH 2 0.01 ;
         A0 = EXTR (T.ACCELERATIONS. 0) UX B ; A2 = EXTR (T.ACCELERATIONS. 2) UX B ;"
    ));
    near(r.real("A0"), 0.0);
    near(r.real("A2"), 0.0);
}

/// Masses `[[2, 1/2], [1/2, 1]]`, both against a stop. Pulling C away would
/// throw B through its stop: B alone stays held.
#[test]
fn first_contacts_depend_on_each_other() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 2. 0. ;
         L = (DROI 1 A B) ET (DROI 1 B C) ; MO = MODE L MECANIQUE ELASTIQUE BARR ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.DYNAMIQUE = VRAI ;
         TAB.CARACTERISTIQUES = MATE MO YOUN 1000. SECT 1. RHO 3. ;
         TAB.BLOCAGES_MECANIQUES = (BLOQ UX A) ET (BLOQ UY L) ET (BLOQ MAXI UX (B ET C)) ;
         TAB.CHARGEMENT = CHAR MECA (FORC FX -10. C) (EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.)) ;
         TAB.TEMPS_CALCULES = PROG 1.E-3 ; PASAPAS TAB ; AC = TAB.ACCELERATIONS. 0 ; RE = TAB.REACTIONS. 0 ;
         AB = EXTR AC UX B ; A1 = EXTR AC UX C ; RB = EXTR RE FX B ; RC = EXTR RE FX C ;");
    near(r.real("AB"), 0.0);
    near(r.real("A1"), -10.0);
    near(r.real("RB"), -5.0);
    near(r.real("RC"), 0.0);
}

/// Stretched by 0.021, a bar of yield strain 0.01 keeps a plastic strain of 0.01
/// when `H = 100` and of 0.011 without hardening. It then unloads elastically,
/// with a displacement or a force imposed.
#[test]
fn initial_displacements_leave_plastic_strains() {
    for (law, hardening, plastic) in [
        ("ISOTROPE", "SIGY 10. H 100.", 0.01),
        ("ISOTROPE", "TRAC (EVOL MANU E (PROG 0. 0.01 0.12) S (PROG 0. 10. 20.))", 0.01),
        ("CINEMATIQUE", "SIGY 10. H 100.", 0.01),
        ("PARFAIT", "SIGY 10.", 0.011),
    ] {
        let head = format!(
            "{BAR} MO = MODE L MECANIQUE ELASTIQUE PLASTIQUE {law} ; CL = (BLOQ UX A) ET (BLOQ UY L) ;
             TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO YOUN 1000. SECT 1. {hardening} ;
             TAB.DEPLACEMENTS = TABL ; TAB.DEPLACEMENTS. 0 = MANU CHPO B 1 UX 0.021 ;
             TAB.TEMPS_CALCULES = PROG 1. ;"
        );
        let read = "P0 = MAXI (EXCO EPSE (TAB.VARIABLES_INTERNES. 0)) ;
             P1 = MAXI (EXCO EPSE (TAB.VARIABLES_INTERNES. 1)) ;
             E0 = MAXI (EXCO EPSS (TAB.DEFORMATIONS_INELASTIQUES. 0)) ;
             N0 = MAXI (EXCO EFFX (TAB.CONTRAINTES. 0)) ; U1 = EXTR (TAB.DEPLACEMENTS. 1) UX B ;";
        let held = ok(&format!(
            "{head} CB = BLOQ UX B ; TAB.BLOCAGES_MECANIQUES = CB ET CL ;
             TAB.CHARGEMENT = CHAR DIMP (DEPI CB 1.) (EVOL MANU T (PROG 0. 1.) F (PROG 0.021 0.015)) ;
             PASAPAS TAB ; {read} R1 = EXTR (TAB.REACTIONS. 1) FX B ;"
        ));
        near(held.real("R1"), 1000.0 * (0.015 - plastic));
        let free = ok(&format!("{head} TAB.BLOCAGES_MECANIQUES = CL ; PASAPAS TAB ; {read}"));
        near(free.real("U1"), plastic);
        for r in [held, free] {
            near(r.real("P0"), plastic);
            near(r.real("E0"), plastic);
            near(r.real("P1"), plastic);
            near(r.real("N0"), 1000.0 * (0.021 - plastic));
        }
    }
}

/// Starting from a displacement or reaching it in one step is the same, in
/// solids too.
#[test]
fn an_initial_state_equals_the_step_that_leads_to_it() {
    for (mode, large) in [("CONT", ""), ("DEFO", ""), ("CONT", "TAB.GRANDS_DEPLACEMENTS = VRAI ;")] {
        for law in ["ISOTROPE", "CINEMATIQUE"] {
            let run = |initial: &str, times: &str, curve: &str, last: usize| {
                let r = ok(&format!(
                    "OPTI DIME 2 ELEM QUA4 MODE PLAN {mode} ; A = 0. 0. ; B = 1. 0. ; L = DROI 2 A B ;
                     S = L TRAN 2 (0. 1.) ; MO = MODE S MECANIQUE ELASTIQUE PLASTIQUE {law} ; X Y = COOR S ;
                     U0 = (NOMC UX ((0.03 * X) + (0.01 * Y))) ET (NOMC UY (0.004 * X)) ;
                     CB = BLOQ DEPL S ; TAB = TABL ; TAB.MODELE = MO ; {large}
                     TAB.CARACTERISTIQUES = MATE MO YOUN 1000. NU 0.3 SIGY 10. H 100. ;
                     TAB.BLOCAGES_MECANIQUES = CB ; {initial}
                     TAB.CHARGEMENT = CHAR DIMP (DEPI CB U0) (EVOL MANU T (PROG 0. 1. 2.) F (PROG {curve})) ;
                     TAB.TEMPS_CALCULES = PROG {times} ; PASAPAS TAB ; SG = TAB.CONTRAINTES.{last} ;
                     SX = MAXI (EXCO SMXX SG) ; XY = MAXI (EXCO SMXY SG) ;
                     P = MAXI (EXCO EPSE (TAB.VARIABLES_INTERNES.{last})) ;"
                ));
                ["SX", "XY", "P"].map(|name| r.real(name))
            };
            let loaded = run("", "1. 2.", "0. 1. 0.8", 2);
            let started = run(
                "TAB.TEMPS = TABL ; TAB.TEMPS. 0 = 1. ; TAB.DEPLACEMENTS = TABL ; TAB.DEPLACEMENTS. 0 = U0 ;",
                "2.",
                "0. 1. 0.8",
                1,
            );
            assert!(loaded[2] > 1e-3);
            loaded.iter().zip(started).for_each(|(a, b)| near(b, *a));
        }
    }
}

/// Options, mesh of `S`, displacement along its first axis, other ones.
const BLOCKS: &[[&str; 4]] = &[
    ["DIME 2 ELEM QUA4 MODE PLAN DEFO", SQUARE, "UX", "UY"],
    ["DIME 2 ELEM QUA4 MODE PLAN CONT", SQUARE, "UX", "UY"],
    ["DIME 2 ELEM TRI3 MODE PLAN DEFO", SQUARE, "UX", "UY"],
    ["DIME 2 ELEM QUA8 MODE PLAN DEFO", SQUARE, "UX", "UY"],
    // Section and hoops turn over together: their product stays positive.
    ["DIME 2 ELEM QUA4 MODE AXIS", "B = 1. 0. ; L = DROI 1 B (2. 0.) ; S = L TRAN 1 (0. 1.) ;", "UR", "UZ"],
    [
        "DIME 3 ELEM CUB8",
        "B = 1. 0. 0. ; L = DROI 1 (0. 0. 0.) B ; S = (L TRAN 1 (0. 1. 0.)) VOLU 1 TRAN (0. 0. 1.) ;",
        "UX",
        "UY UZ",
    ],
    ["DIME 1 ELEM SEG2", "B = POIN 1. ; S = DROI 1 (POIN 0.) B ;", "UX", ""],
];
const SQUARE: &str = "B = 1. 0. ; L = DROI 1 (0. 0.) B ; S = L TRAN 1 (0. 1.) ;";

fn large(options: &str, mesh: &str, blocked: &str, rest: &str) -> String {
    let (bar, section) = if options.contains("SEG2") { ("BARR", "SECT 1.") } else { ("", "") };
    format!(
        "OPTI {options} ; {mesh} MO = MODE S MECANIQUE ELASTIQUE {bar} ; X = COOR 1 S ; {RAMP}
         TAB = TABL ; TAB.MODELE = MO ; TAB.GRANDS_DEPLACEMENTS = VRAI ; TAB.TEMPS_CALCULES = PROG 1. ;
         TAB.CARACTERISTIQUES = MATE MO YOUN 1000. NU 0.3 {section} ; {blocked} {rest} PASAPAS TAB ;"
    )
}

/// `U = k X` flattens matter for `k = -1` and reflects it for `k = -2`, which
/// leaves no strain.
#[test]
fn matter_is_never_turned_inside_out() {
    for &[options, mesh, along, others] in BLOCKS {
        let blocked = match others {
            "" => format!("CX = BLOQ {along} S ; TAB.BLOCAGES_MECANIQUES = CX ;"),
            _ => format!("CX = BLOQ {along} S ; TAB.BLOCAGES_MECANIQUES = CX ET (BLOQ {others} S) ;"),
        };
        let imposed =
            |k: f64| format!("TAB.CHARGEMENT = CHAR DIMP (DEPI CX (NOMC {along} ({k:?} * X))) EV ;");
        for k in [-1.0, -2.0, -3.0] {
            let e = fails(&large(options, mesh, &blocked, &imposed(k)), ErrorKind::Value);
            assert!(e.message.contains("det F"), "{options} {k}: {e}");
            let initial =
                format!("TAB.DEPLACEMENTS = TABL ; TAB.DEPLACEMENTS. 0 = NOMC {along} ({k:?} * X) ;");
            let e = fails(&large(options, mesh, &blocked, &initial), ErrorKind::Value);
            assert!(e.message.contains("det F"), "{options} {k}: {e}");
        }
        // Large, but possible.
        for k in [-0.9, 0.2] {
            let r = ok(&format!(
                "{} U = EXTR (TAB.DEPLACEMENTS. 1) {along} B ;",
                large(options, mesh, &blocked, &imposed(k))
            ));
            near(r.real("U"), k);
        }
        // Small displacements know no orientation.
        let small = large(options, mesh, &blocked, &imposed(-2.0)).replace("= VRAI", "= FAUX");
        ok(&small);
    }
}

/// Half a turn has the same strains as a reflection, but is a real motion.
#[test]
fn half_a_turn_is_allowed() {
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ; {SQUARE} MO = MODE S MECANIQUE ELASTIQUE ; X Y = COOR S ;
         U0 = (NOMC UX (-2. * X)) ET (NOMC UY (-2. * Y)) ; CB = BLOQ DEPL S ; TAB = TABL ; TAB.MODELE = MO ;
         TAB.GRANDS_DEPLACEMENTS = VRAI ; TAB.CARACTERISTIQUES = MATE MO YOUN 1000. NU 0.3 ;
         TAB.BLOCAGES_MECANIQUES = CB ; TAB.TEMPS_CALCULES = PROG 1. ; TAB.DEPLACEMENTS = TABL ;
         TAB.DEPLACEMENTS. 0 = U0 ;
         TAB.CHARGEMENT = CHAR DIMP (DEPI CB U0) (EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.)) ;
         PASAPAS TAB ; V = MAXI (EXCO SCAL (VMIS MO (TAB.CONTRAINTES. 1))) ;"
    ));
    near(r.real("V"), 0.0);
}

/// Along one axis the force is `E/2 (l^3 - l)`, least at `l = 1/sqrt(3)`. A
/// larger compression is only balanced by `l < -1`, inside out.
#[test]
fn no_reflection_balances_a_compression() {
    let [options, mesh, along, _] = BLOCKS[6];
    let blocked = format!("TAB.BLOCAGES_MECANIQUES = BLOQ {along} (S POIN PROC (POIN 0.)) ;");
    let press = |force: f64| {
        let load = format!("TAB.CHARGEMENT = CHAR MECA (FORC FX {force:?} B) EV ;");
        large(options, mesh, &blocked, &load)
    };
    let limit = 1000.0 / (3.0 * 3f64.sqrt());
    let r = ok(&format!("{} U = EXTR (TAB.DEPLACEMENTS. 1) UX B ;", press(-0.95 * limit)));
    let l = 1.0 + r.real("U");
    assert!(l > 1.0 / 3f64.sqrt(), "{l}");
    close(500.0 * (l.powi(3) - l), -0.95 * limit, 1e-5);
    for factor in [1.05, 1.5, 3.0] {
        fails(&press(-factor * limit), ErrorKind::Value);
    }
}

#[test]
fn modal_bases_need_a_positive_mass() {
    let head = format!(
        "{BAR} MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 400. RHO 3. SECT 1. ;
         K = (RIGI MO MA) ET (BLOQ UX A) ET (BLOQ UY L) ; TB = VIBR PROCHE 3. K (MASS MO MA) ;
         CH = CHAR MECA (FORC FX 10. B) (EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.)) ;"
    );
    let run = "T1 = DYNE TB CH 4 1.E-3 ;";
    close(ok(&format!("{head} {run} G = EXTR (T1.ACCELERATIONS. 0) UX B ;")).real("G"), 10.0, 1e-9);
    // The last one is positive, but the accelerations overflow.
    for mass in ["0.", "-0.", "-1.", "1.E-310"] {
        fails(&format!("{head} TB.MODES. 1 .MASSE_GENERALISEE = {mass} ; {run}"), ErrorKind::Value);
    }
}

#[test]
fn perfect_plasticity_refuses_a_hardening() {
    let run = |law: &str, material: &str| {
        format!(
            "{BAR} {RAMP} MO = MODE L MECANIQUE ELASTIQUE PLASTIQUE {law} ; TAB = TABL ; TAB.MODELE = MO ;
             CB = BLOQ UX B ; TAB.CARACTERISTIQUES = MATE MO YOUN 1000. SECT 1. {material} ;
             TAB.BLOCAGES_MECANIQUES = CB ET (BLOQ UX A) ET (BLOQ UY L) ;
             TAB.CHARGEMENT = CHAR DIMP (DEPI CB 0.021) EV ; TAB.TEMPS_CALCULES = PROG 1. ; PASAPAS TAB ;
             R = EXTR (TAB.REACTIONS. 1) FX B ;"
        )
    };
    let hardens = "TRAC (EVOL MANU E (PROG 0. 0.01 0.12) S (PROG 0. 10. 20.))";
    for material in ["SIGY 10. H 100.", hardens] {
        fails(&run("PARFAIT", material), ErrorKind::Model);
        close(ok(&run("ISOTROPE", material)).real("R"), 11.0, 1e-9);
    }
    let flat = "TRAC (EVOL MANU E (PROG 0. 0.01 0.12) S (PROG 0. 10. 10.))";
    for material in ["SIGY 10.", "SIGY 10. H 0.", flat] {
        close(ok(&run("PARFAIT", material)).real("R"), 10.0, 1e-9);
    }
    for law in ["PARFAIT CINEMATIQUE", "CINEMATIQUE PARFAIT"] {
        fails(&run(law, "SIGY 10."), ErrorKind::Model);
    }
    // The operators read the same law.
    let ktan = "SG = SIGM MO MA (MANU CHPO L 2 UX 0. UY 0.) ; K = KTAN MO SG MA ;";
    fails(
        &format!(
            "{BAR} MO = MODE L MECANIQUE ELASTIQUE PLASTIQUE PARFAIT ;
             MA = MATE MO YOUN 1000. SECT 1. SIGY 10. H 100. ; {}",
            ktan
        ),
        ErrorKind::Model,
    );
}

/// The limit load of a sheet is still reported as such.
#[test]
fn a_limit_load_is_not_an_invalid_configuration() {
    let e = fails(
        &format!(
            "OPTI DIME 2 ELEM QUA8 MODE PLAN CONT ; B = 2. 0. ; L = DROI 4 (0. 0.) B ; S = L TRAN 2 (0. 1.) ;
             MO = MODE S MECANIQUE ELASTIQUE PLASTIQUE PARFAIT ; {RAMP} TAB = TABL ; TAB.MODELE = MO ;
             TAB.CARACTERISTIQUES = MATE MO YOUN 1.E5 NU 0.3 SIGY 100. ;
             TAB.BLOCAGES_MECANIQUES = (BLOQ UX (COTE 4 S)) ET (BLOQ UY (S POIN PROC (0. 0.))) ;
             TAB.TEMPS_CALCULES = PROG 0.9 1. ;
             TAB.CHARGEMENT = CHAR MECA (PRES MASS MO -101. (COTE 2 S)) EV ; PASAPAS TAB ;"
        ),
        ErrorKind::Value,
    );
    assert!(e.message.contains("charge limite"), "{e}");
}
