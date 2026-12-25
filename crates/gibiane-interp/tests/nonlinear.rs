//! Pressure, shells, contact, plasticity, large displacements, transient
//! analyses and iterative solvers against closed-form solutions.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::ErrorKind;
use std::f64::consts::PI;

const STEFAN: f64 = 5.670_374_419e-8;

/// A rectangle 2 x 1 and its sides, meshed with 4 x 2 elements.
const SHEET: &str = "A = 0. 0. ; B = 2. 0. ; C = 2. 1. ; D1 = 0. 1. ;
    L1 = DROI 4 A B ; L2 = DROI 2 B C ; L3 = DROI 4 C D1 ; L4 = DROI 2 D1 A ; S = DALL L1 L2 L3 L4 ;";
/// A bar of unit length and section along X in the plane.
const BAR: &str = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
    MO = MODE L MECANIQUE ELASTIQUE BARR ; CL = (BLOQ UX A) ET (BLOQ UY L) ;";
const RAMP: &str = "EV = EVOL MANU T (PROG 0. 1.) F (PROG 0. 1.) ;";

#[test]
fn pressure_pushes_into_the_domain() {
    for mode in ["CONT", "DEFO"] {
        for elem in ["TRI3", "QUA4", "QUA8"] {
            // The second side runs backwards: the sign must not follow it.
            let r = ok(&format!(
                "OPTI DIME 2 ELEM {elem} MODE PLAN {mode} ; {SHEET}
                 MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 2.E5 NU 0.3 ;
                 G = PRES MASS MO 3. L2 ; X2 = MINI (EXCO FX (RESU G)) ;
                 X4 = MAXI (EXCO FX (RESU (PRES MASS MO 3. (INVE L4)))) ;
                 K = (RIGI MO MA) ET (BLOQ UX L4) ET (BLOQ UY A) ;
                 U = RESO K G ; SG = SIGM MO MA U ; S1 = MAXI (EXCO SMXX SG) ; S2 = MINI (EXCO SMXX SG) ;"
            ));
            close(r.real("X2"), -3.0, 1e-12);
            close(r.real("X4"), 3.0, 1e-12);
            close(r.real("S1"), -3.0, 1e-9);
            close(r.real("S2"), -3.0, 1e-9);
        }
    }
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; {SHEET} MO = MODE S MECANIQUE ELASTIQUE ;
         EP = MATE MO DIM3 0.5 ; F = PRES MASS MO 3. L2 EP ; X = MINI (EXCO FX (RESU F)) ;
         P = MANU CHPO L2 1 SCAL 3. ; G = PRES MASS MO P L2 ; Y = MINI (EXCO FX (RESU G)) ;"
    ));
    close(r.real("X"), -1.5, 1e-12);
    close(r.real("Y"), -3.0, 1e-12);
    // Over the full turn: 2 pi r h p on the outside, towards the axis.
    let r = ok("OPTI DIME 2 ELEM QUA8 MODE AXIS ; A = 1. 0. ; B = 3. 0. ; L = DROI 2 A B ;
         S = L TRAN 2 (0. 0.5) ; MO = MODE S MECANIQUE ELASTIQUE ;
         F = PRES MASS MO 7. (COTE 2 S) ; X = MINI (EXCO FR (RESU F)) ;");
    close(r.real("X"), -7.0 * 2.0 * PI * 3.0 * 0.5, 1e-12);
    let r = ok("OPTI DIME 3 ELEM CUB8 ; A = 0. 0. 0. ; B = 1. 0. 0. ; L = DROI 2 A B ;
         S = L TRAN 2 (0. 1. 0.) ; V = S VOLU 2 TRAN (0. 0. 2.) ; MO = MODE V MECANIQUE ELASTIQUE ;
         F = PRES MASS MO 5. S ; Z = MAXI (EXCO FZ (RESU F)) ;");
    close(r.real("Z"), 5.0, 1e-12);
    // An inner line bears no pressure.
    fails(
        &format!(
            "OPTI DIME 2 ELEM QUA4 ; {SHEET} T = S ET (L2 TRAN 1 (1. 0.)) ;
             MO = MODE T MECANIQUE ELASTIQUE ; F = PRES MASS MO 1. L2 ;"
        ),
        ErrorKind::Operand,
    );
}

/// Series solution of a simply supported square plate under a pressure.
#[test]
fn plates_bend() {
    for (elem, shell) in [("TRI3", "DKT"), ("QUA4", "COQ4")] {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM {elem} ; A = 0. 0. 0. ; B = 1. 0. 0. ; L = DROI 12 A B ;
             S = L TRAN 12 (0. 1. 0.) ; E = 2.E11 ; H = 0.01 ; Q = 1000. ;
             MO = MODE S MECANIQUE ELASTIQUE {shell} ; MA = MATE MO YOUN E NU 0.3 RHO 7800. EPAI H ;
             CO = CONT S ; K = (RIGI MO MA) ET (BLOQ UZ CO) ET (BLOQ UX UY RZ S) ;
             F = PRES COQU MO Q (0. 0. 1.) ; U = RESO K F ; W = EXTR U UZ (POIN S PROC (0.5 0.5 0.)) ;
             R = MINI (EXCO FZ (RESU (REAC K U))) ;
             SG = SIGM MO MA U ; MX = MAXI ABS (EXCO SG M11) ;"
        ));
        let d = 2e11 * 1e-6 / (12.0 * (1.0 - 0.09));
        close(r.real("W"), 0.004_062 * 1000.0 / d, 0.02);
        close(r.real("R"), -1000.0, 1e-9);
        close(r.real("MX"), 0.0479 * 1000.0, 0.03);
    }
}

#[test]
fn shells_carry_membrane_forces_and_moments_in_any_plane() {
    for (elem, shell) in [("TRI3", "DKT"), ("QUA4", "COQ4")] {
        // Cantilever strip in the plane x = 0, pulled along Z and bent about Y.
        let r = ok(&format!(
            "OPTI DIME 3 ELEM {elem} ; A = 0. 0. 0. ; B = 0. 0. 2. ; L = DROI 10 A B ;
             S = L TRAN 1 (0. 0.4 0.) ; MO = MODE S MECANIQUE ELASTIQUE {shell} ;
             MA = (MATE MO YOUN 2.E11 NU 0. RHO 1000.) ET (CARA MO EPAI 0.05) ;
             BA = COTE 4 S ; TO = COTE 2 S ;
             K = (RIGI MO MA) ET (BLOQ DEPL ROTA BA) ; M = MASS MO MA ;
             F = (FORC FZ 1.E5 TO) ET (MOME MY 200. TO) ; U = RESO K F ;
             P = POIN TO PROC (0. 0. 2.) ; DZ = EXTR U UZ P ; DX = EXTR U UX P ; TY = EXTR U RY P ;
             UN = MANU CHPO S 1 UX 1. ; TM = XTY (DIAG (LUMP M)) UN (MOTS UX) (MOTS UX) ;"
        ));
        let inertia = 0.4 * 0.05f64.powi(3) / 12.0;
        close(r.real("DZ"), 1e5 * 2.0 / (2e11 * 0.4 * 0.05), 1e-9);
        close(r.real("DX"), 200.0 * 4.0 / (2.0 * 2e11 * inertia), 1e-3);
        close(r.real("TY"), 200.0 * 2.0 / (2e11 * inertia), 1e-3);
        close(r.real("TM"), 1000.0 * 2.0 * 0.4 * 0.05, 1e-12);
    }
}

/// A long tube: hoop stretching under pressure, and the local bending of an
/// edge pushed by a radial force, `w = Q / (2 b^3 D)` per unit length.
#[test]
fn shells_of_revolution() {
    let tube = "OPTI DIME 2 ELEM SEG2 MODE AXIS ; A = 1. 0. ; B = 1. 1. ; L = DROI 100 A B ;
         MO = MODE L MECANIQUE ELASTIQUE COQ2 ; MA = MATE MO YOUN 2.E11 NU 0.3 EPAI 0.01 ;";
    let r = ok(&format!(
        "{tube} K = (RIGI MO MA) ET (BLOQ UZ A) ; P = PRES COQU MO 1.E5 (1. 0.) ;
         U = RESO K P ; UA = EXTR U UR A ; UB = EXTR U UR (POIN L PROC (1. 0.5)) ;
         Q = FORC FR 1000. A ; V = RESO K Q ; W = EXTR V UR A ;"
    ));
    let (e, h, nu): (f64, f64, f64) = (2e11, 0.01, 0.3);
    close(r.real("UA"), 1e5 / (e * h), 5e-3);
    close(r.real("UB"), 1e5 / (e * h), 1e-4);
    let d = e * h.powi(3) / (12.0 * (1.0 - nu * nu));
    let b = (3.0 * (1.0 - nu * nu)).powf(0.25) / h.sqrt();
    close(r.real("W"), 1000.0 / (2.0 * PI) / (2.0 * b.powi(3) * d), 5e-3);
}

/// An active stop pushes back only; an idle one does nothing.
#[test]
fn unilateral_supports() {
    let r = ok(&format!(
        "{BAR} MA = MATE MO YOUN 1000. SECT 1. ; K = (RIGI MO MA) ET CL ;
         C1 = BLOQ UX MAXI B ; C2 = BLOQ UX MINI B ;
         U = RESO (K ET C1 ET C2) ((FORC FX 10. B) ET (DEPI C1 4.E-3) ET (DEPI C2 -2.E-3)) ;
         V = RESO (K ET C1 ET C2) ((FORC FX -10. B) ET (DEPI C1 4.E-3) ET (DEPI C2 -2.E-3)) ;
         W = RESO (K ET C1 ET C2) ((FORC FX 1. B) ET (DEPI C1 4.E-3) ET (DEPI C2 -2.E-3)) ;
         X = RESO (K ET C1) (FORC FX -10. B) 'NOUNIL' ;
         UB = EXTR U UX B ; VB = EXTR V UX B ; WB = EXTR W UX B ; XB = EXTR X UX B ;
         R1 = EXTR (REAC C1 U) FX B ; R2 = EXTR (REAC C2 U) FX B ;
         Q1 = EXTR (REAC C1 V) FX B ; Q2 = EXTR (REAC C2 V) FX B ;"
    ));
    close(r.real("UB"), 4e-3, 1e-12);
    close(r.real("VB"), -2e-3, 1e-12);
    close(r.real("WB"), 1e-3, 1e-12);
    assert!(r.real("XB").abs() < 1e-15);
    close(r.real("R1"), -6.0, 1e-12);
    close(r.real("Q2"), 8.0, 1e-12);
    assert_eq!((r.real("R2"), r.real("Q1")), (0.0, 0.0));
    // A stop reached, then left, while the load goes up and down.
    let r = ok(&format!(
        "{BAR} CS = BLOQ UX MAXI B ; TAB = TABL ; TAB.MODELE = MO ;
         TAB.CARACTERISTIQUES = MATE MO YOUN 1000. SECT 1. ; TAB.BLOCAGES_MECANIQUES = CL ET CS ;
         E1 = EVOL MANU T (PROG 0. 1. 2.) F (PROG 0. 1. 0.1) ; E2 = EVOL MANU T (PROG 0. 2.) F (PROG 1. 1.) ;
         TAB.CHARGEMENT = (CHAR MECA (FORC FX 10. B) E1) ET (CHAR DIMP (DEPI CS 4.E-3) E2) ;
         TAB.TEMPS_CALCULES = PROG 0. 0.2 1. 2. ; PASAPAS TAB ;
         U1 = EXTR (TAB.DEPLACEMENTS.1) UX B ; U2 = EXTR (TAB.DEPLACEMENTS.2) UX B ;
         U3 = EXTR (TAB.DEPLACEMENTS.3) UX B ; R2 = EXTR (REAC CS (TAB.DEPLACEMENTS.2)) FX B ;
         R3 = EXTR (REAC CS (TAB.DEPLACEMENTS.3)) FX B ;"
    ));
    for (name, value) in [("U1", 2e-3), ("U2", 4e-3), ("U3", 1e-3), ("R2", -6.0)] {
        close(r.real(name), value, 1e-9);
    }
    assert_eq!(r.real("R3"), 0.0);
}

/// Pulled to 300, then pushed to -300, with a yield stress of 200, E = 1000 and
/// H = 100. The surface grows to 300 or moves by 100.
#[test]
fn reversed_yielding_tells_the_hardenings_apart() {
    for (law, last) in [("ISOTROPE", 1.0), ("CINEMATIQUE", -1.0)] {
        for (space, support, extra) in [
            ("OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ;", "S", ""),
            ("OPTI DIME 2 ELEM QUA8 MODE PLAN CONT ;", "S", ""),
            ("OPTI DIME 2 ELEM QUA4 ;", "L1", "SECT 1."),
        ] {
            let conditions =
                if support == "S" { "(BLOQ UX L4) ET (BLOQ UY A)" } else { "(BLOQ UX A) ET (BLOQ UY L1)" };
            let load = if support == "S" { "PRES MASS MO -300. L2" } else { "FORC FX 300. B" };
            let along = if support == "S" { "EPXX" } else { "EPSS" };
            for hardening in ["SIGY 200. H 100.", "TRAC TR"] {
                let r = ok(&format!(
                    "{space} {SHEET} MO = MODE {support} MECANIQUE ELASTIQUE ISOTROPE PLASTIQUE {law} ;
                     TR = EVOL MANU EPSI (PROG 0. 0.2 5.5) SIGM (PROG 0. 200. 681.8181818181818) ;
                     TAB = TABL ; TAB.MODELE = MO ;
                     TAB.CARACTERISTIQUES = MATE MO YOUN 1000. NU 0.3 {hardening} {extra} ;
                     TAB.BLOCAGES_MECANIQUES = {conditions} ;
                     EV = EVOL MANU T (PROG 0. 1. 3.) F (PROG 0. 1. -1.) ;
                     TAB.CHARGEMENT = CHAR MECA ({load}) EV ;
                     TAB.TEMPS_CALCULES = PROG 0. PAS 0.25 3. ; PASAPAS TAB ;
                     E1 = MAXI (EXCO {along} (TAB.DEFORMATIONS_INELASTIQUES.4)) ;
                     E3 = MINI (EXCO {along} (TAB.DEFORMATIONS_INELASTIQUES.12)) ;
                     P3 = MAXI (EXCO EPSE (TAB.VARIABLES_INTERNES.12)) ;
                     U3 = EXTR (TAB.DEPLACEMENTS.12) UX B ; RX = MAXI (EXCO FX (RESU (TAB.REACTIONS.12))) ;"
                ));
                close(r.real("E1"), 1.0, 1e-5);
                close(r.real("E3"), last, 1e-5);
                close(r.real("P3"), if last > 0.0 { 1.0 } else { 3.0 }, 1e-5);
                close(r.real("U3"), 2.0 * (last - 0.3), 1e-5);
                close(r.real("RX"), 300.0, 1e-5);
            }
        }
    }
}

/// Thick tube of a perfectly plastic material. Beyond the elastic limit the
/// plastic front `c` obeys `p = 2 k ln(c/a) + k (1 - c^2/b^2)`.
#[test]
fn plastic_front_in_a_thick_tube() {
    let (a, b, c, k) = (1.0f64, 2.0f64, 1.5f64, 100.0 / 3f64.sqrt());
    let p = 2.0 * k * (c / a).ln() + k * (1.0 - c * c / (b * b));
    let tube = "OPTI DIME 2 ELEM QUA8 MODE AXIS ; A = 1. 0. ; B = 2. 0. ; L = DROI 20 A B ;
         S = L TRAN 1 (0. 0.05) ; MO = MODE S MECANIQUE ELASTIQUE PLASTIQUE PARFAIT ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO YOUN 1.E5 NU 0.4999 SIGY 100. ;
         TAB.BLOCAGES_MECANIQUES = BLOQ UZ S ; EV = EVOL MANU T (PROG 0. 1.) F (PROG 0. 1.) ;
         TAB.TEMPS_CALCULES = PROG 0. PAS 0.1 1. ;";
    let r = ok(&format!(
        "{tube} TAB.CHARGEMENT = CHAR MECA (PRES MASS MO {p} (COTE 4 S)) EV ; PASAPAS TAB ;
         U = EXTR (TAB.DEPLACEMENTS.10) UR B ; V = MAXI (EXCO SCAL (VMIS MO (TAB.CONTRAINTES.10))) ;"
    ));
    // The outer elastic ring is incompressible: u = 3 k c^2 / (2 E b).
    close(r.real("U"), 1.5 * k * c * c / (1e5 * b), 5e-3);
    close(r.real("V"), 100.0, 1e-6);
    // Above the limit load there is no equilibrium.
    let e = fails(
        &format!(
            "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; {SHEET} {RAMP}
             MO = MODE S MECANIQUE ELASTIQUE PLASTIQUE PARFAIT ; TAB = TABL ; TAB.MODELE = MO ;
             TAB.CARACTERISTIQUES = MATE MO YOUN 1.E5 NU 0.3 SIGY 100. ;
             TAB.BLOCAGES_MECANIQUES = (BLOQ UX L4) ET (BLOQ UY A) ; TAB.TEMPS_CALCULES = PROG 0.9 1. ;
             TAB.CHARGEMENT = CHAR MECA (PRES MASS MO -102. L2) EV ; PASAPAS TAB ;"
        ),
        ErrorKind::Value,
    );
    assert!(e.message.contains("convergence"), "{e}");
}

/// Symmetric two-bar truss, with Green strains:
/// `P = 2 E A (l^2 - l0^2) / (2 l0^2) (y / l0)`.
#[test]
fn large_displacements_of_a_truss() {
    let truss = "OPTI DIME 2 ELEM SEG2 ; A = -1. 0. ; B = 0. 0.5 ; C = 1. 0. ;
         L = (DROI 1 A B) ET (DROI 1 B C) ; MO = MODE L MECANIQUE ELASTIQUE BARR ;
         CS = BLOQ UY B ; TAB = TABL ; TAB.MODELE = MO ; TAB.GRANDS_DEPLACEMENTS = VRAI ;
         TAB.CARACTERISTIQUES = MATE MO YOUN 1000. SECT 1. ;
         TAB.BLOCAGES_MECANIQUES = (BLOQ DEPL (A ET C)) ET CS ;
         EV = EVOL MANU T (PROG 0. 1.) F (PROG 0. 1.) ;
         TAB.CHARGEMENT = CHAR DIMP (DEPI CS -0.8) EV ; TAB.TEMPS_CALCULES = PROG 0. PAS 0.1 1. ;
         PASAPAS TAB ; R2 = EXTR (TAB.REACTIONS.2) FY B ; R9 = EXTR (TAB.REACTIONS.9) FY B ;";
    let r = ok(truss);
    for (name, down) in [("R2", 0.16), ("R9", 0.72)] {
        let (y, l0) = (0.5 - down, 1.25f64.sqrt());
        let force = 2.0 * 1000.0 * ((1.0 + y * y - 1.25) / 2.5) * (y / l0);
        close(r.real(name), force, 1e-6);
    }
    // A rigid turn of a solid leaves no stress.
    let (c, s) = (0.5f64.sqrt() - 1.0, 0.5f64.sqrt());
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ; {SHEET} MO = MODE S MECANIQUE ELASTIQUE ;
         X Y = COOR S ; CX = BLOQ UX S ; CY = BLOQ UY S ;
         UX = NOMC UX (({c} * X) - ({s} * Y)) ; UY = NOMC UY (({s} * X) + ({c} * Y)) ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.GRANDS_DEPLACEMENTS = VRAI ;
         TAB.CARACTERISTIQUES = MATE MO YOUN 1000. NU 0.3 ; TAB.BLOCAGES_MECANIQUES = CX ET CY ;
         EV = EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.) ;
         TAB.CHARGEMENT = CHAR DIMP ((DEPI CX UX) ET (DEPI CY UY)) EV ; TAB.TEMPS_CALCULES = PROG 0. 1. ;
         PASAPAS TAB ; V = MAXI (EXCO SCAL (VMIS MO (TAB.CONTRAINTES.1))) ;"
    ));
    assert!(r.real("V") < 1e-9, "{}", r.real("V"));
}

/// Critical loads as the eigenvalues of `K` and `-KSIG` for a unit
/// compression: `pi^2 E I / (4 L^2)` for a cantilever.
#[test]
fn euler_buckling() {
    let r = ok(
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; L = DROI 8 A B ;
         MO = MODE L MECANIQUE ELASTIQUE POUT ; MA = MATE MO YOUN 2.E11 NU 0.3 SECT 1.E-2 INRZ 1.E-6 ;
         K = (RIGI MO MA) ET (BLOQ DEPL ROTA A) ; U = RESO K (FORC FX -1. B) ; SG = SIGM MO MA U ;
         KS = KSIG MO SG MA ; T = VIBR PROCHE 1. (K ET (BLOQ UX L)) (KS * -1.) ; F = T.MODES. 1 .FREQUENCE ;",
    );
    let critical = (2.0 * PI * r.real("F")).powi(2);
    close(critical, PI * PI * 2e11 * 1e-6 / 16.0, 1e-4);
    let r = ok("OPTI DIME 2 ELEM QUA8 MODE PLAN CONT ; A = 0. 0. ; B = 0. 0.1 ; L = DROI 2 A B ;
         S = L TRAN 40 (4. 0.) ; MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 2.E11 NU 0. ;
         K = (RIGI MO MA) ET (BLOQ UX UY L) ; F = PRES MASS MO 10. (COTE 3 S) ;
         U = RESO K F ; KS = KSIG MO (SIGM MO MA U) MA ;
         T = VIBR PROCHE 100. K (KS * -1.) ; F = T.MODES. 1 .FREQUENCE ;");
    let critical = (2.0 * PI * r.real("F")).powi(2);
    close(critical, PI * PI * 2e11 * (0.1f64.powi(3) / 12.0) / 64.0, 3e-3);
}

/// The buckling loads of `DKT` plates and columns, whose `KSIG` holds rows of mere
/// rounding: `VIBR` must not take it for an unsymmetric matrix.
#[test]
fn dkt_buckling() {
    let column = PI * PI * 2e11 * (0.1 * 0.02f64.powi(3) / 12.0) / 4.0;
    let plate = 4.0 * PI * PI * 2e11 * 0.01f64.powi(3) / (12.0 * (1.0 - 0.09));
    for (source, name, critical, rtol) in [
        (include_str!("../../../corpus/wave8-fem-verify/ksig_dkt_plate.dgibi"), "NC", plate, 4e-3),
        (
            include_str!("../../../corpus/wave8-fem-verify/ksig_dkt_column_cantilever.dgibi"),
            "PC",
            column / 4.0,
            3e-3,
        ),
        (include_str!("../../../corpus/wave8-fem-verify/ksig_dkt_column_pinned.dgibi"), "PC", column, 3e-3),
    ] {
        // A comment starts its line, where `ok` puts an option.
        let (_, program) = source.split_once('\n').unwrap();
        close(ok(program).real(name), critical, rtol);
    }
}

/// A tight string gets the transverse stiffness `4 N / L` at its middle.
#[test]
fn tension_stiffens() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 2. 0. ; L = (DROI 1 A B) ET (DROI 1 B C) ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 1.E6 SECT 1. ; CX = BLOQ UX C ;
         CL = (BLOQ DEPL A) ET (BLOQ UY C) ET CX ; K = (RIGI MO MA) ET CL ;
         U = RESO (K ET (BLOQ UY B)) (DEPI CX 2.E-4) ; KT = K ET (KSIG MO (SIGM MO MA U)) ;
         V = EXTR (RESO KT (FORC FY 1.E-3 B)) UY B ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.GRANDS_DEPLACEMENTS = VRAI ;
         TAB.BLOCAGES_MECANIQUES = CL ; TAB.TEMPS_CALCULES = PROG 1. ;
         TAB.DEPLACEMENTS = TABL ; TAB.DEPLACEMENTS. 0 = U ;
         TAB.CHARGEMENT = CHAR MECA ((FORC FY 1.E-3 B) ET (DEPI CX 2.E-4)) (EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.)) ;
         PASAPAS TAB ; W = EXTR (TAB.DEPLACEMENTS.1) UY B ;");
    close(r.real("V"), 1e-3 / (2.0 * 100.0), 1e-9);
    close(r.real("W"), 1e-3 / (2.0 * 100.0), 1e-3);
}

/// Free expansion, then full restraint, while the temperature is computed.
#[test]
fn heating_expands_the_structure() {
    for (held, moved, stress) in [("BLOQ UX L4", 2.0 * 1e-5 * 80.0, 0.0), ("BLOQ UX (L4 ET L2)", 0.0, -160.0)]
    {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; {SHEET}
             MT = MODE S THERMIQUE ; MM = MODE S MECANIQUE ELASTIQUE ;
             CT = BLOQ T L4 ; TAB = TABL ; TAB.MODELE = MT ET MM ;
             TAB.CARACTERISTIQUES = (MATE MT K 50. RHO 1. 'C' 1.) ET (MATE MM YOUN 2.E5 NU 0.3 ALPH 1.E-5) ;
             TAB.BLOCAGES_THERMIQUES = CT ; TAB.BLOCAGES_MECANIQUES = ({held}) ET (BLOQ UY A) ;
             TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO S 1 T 20. ;
             EV = EVOL MANU T (PROG 0. 0.5 1.) F (PROG 0.2 1. 1.) ;
             TAB.CHARGEMENT = CHAR TIMP (DEPI CT 100.) EV ;
             TAB.TEMPS_CALCULES = PROG 0. PAS 0.5 10. ; PASAPAS TAB ;
             N = (DIME TAB.TEMPS) - 1 ; TB = EXTR (TAB.TEMPERATURES.N) T B ;
             UB = EXTR (TAB.DEPLACEMENTS.N) UX B ; SX = MINI (EXCO SMXX (TAB.CONTRAINTES.N)) ;"
        ));
        close(r.real("TB"), 100.0, 1e-6);
        assert!((r.real("UB") - moved).abs() < 1e-9, "{}", r.real("UB"));
        assert!((r.real("SX") - stress).abs() < 1e-3, "{}", r.real("SX"));
    }
    // Known temperatures, strain-free at 50.
    let r = ok(&format!(
        "{BAR} {RAMP} TAB = TABL ; TAB.MODELE = MO ;
         TAB.CARACTERISTIQUES = MATE MO YOUN 1000. SECT 2. ALPH 1.E-3 ; TAB.TALPHA_REFERENCE = 50. ;
         TAB.BLOCAGES_MECANIQUES = CL ET (BLOQ UX B) ; TAB.CHARGEMENT = CHAR T (MANU CHPO L 1 T 80.) EV ;
         TAB.TEMPS_CALCULES = PROG 1. ; PASAPAS TAB ; N = MAXI (EXCO EFFX (TAB.CONTRAINTES. 1)) ;"
    ));
    close(r.real("N"), -1000.0 * 2.0 * 1e-3 * 30.0, 1e-9);
}

/// Theta scheme on one unknown: `C dT/dt = -H T`, amplification
/// `(1 - (1 - theta) x) / (1 + theta x)` per step.
#[test]
fn theta_scheme() {
    for (theta, name) in [(1.0, "1."), (0.5, "0.5")] {
        let r = ok(&format!(
            "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 1.E-3 ; L = DROI 1 A B ;
             MT = MODE L THERMIQUE ; MC = MODE (MANU POI1 B) THERMIQUE CONVECTION ; TAB = TABL ;
             TAB.MODELE = MT ET MC ; TAB.CARACTERISTIQUES = (MATE MT K 1.E6 RHO 1. 'C' 1000.) ET (MATE MC H 2.) ;
             TAB.RELAXATION_THETA = {name} ; TAB.TEMPERATURES = TABL ;
             TAB.TEMPERATURES. 0 = MANU CHPO L 1 T 100. ; TAB.TEMPS_CALCULES = PROG 0. PAS 0.05 1. ;
             PASAPAS TAB ; TB = EXTR (TAB.TEMPERATURES. 20) T B ;"
        ));
        let x: f64 = 2.0 * 0.05;
        close(r.real("TB"), 100.0 * ((1.0 - (1.0 - theta) * x) / (1.0 + theta * x)).powi(20), 1e-5);
    }
}

/// `k (T0 - T) / L = eps sigma (T^4 - TE^4)` at the radiating end of a wall,
/// from `PASAPAS` and from a fixed point on `RAYO`.
#[test]
fn radiating_wall() {
    let wall = |shift: f64| {
        format!(
            "OPTI DIME 2 ELEM QUA4 ; {SHEET} MT = MODE S THERMIQUE ;
             MR = MODE L2 THERMIQUE RAYONNEMENT INFINI ; MO = MT ET MR ;
             MA = (MATE MT K 10.) ET (MATE MR EMIS 0.8) ; CT = BLOQ T L4 ; TI = DEPI CT {} ; TE = {} ;",
            1000.0 - shift,
            300.0 - shift
        )
    };
    let mut results = Vec::new();
    for (shift, scale) in [(0.0, ""), (273.15, "TAB.CELSIUS = VRAI ;")] {
        let r = ok(&format!(
            "{} TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_THERMIQUES = CT ; {scale}
             EV = EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.) ;
             TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO S 1 T 500. ;
             TAB.CHARGEMENT = (CHAR TIMP TI EV) ET (CHAR TERA (MANU CHPO L2 1 T TE) EV) ;
             TAB.TEMPS_CALCULES = PROG 1. ; PASAPAS TAB ; TB = EXTR (TAB.TEMPERATURES. 1) T B ;",
            wall(shift)
        ));
        results.push(r.real("TB") + shift);
    }
    let r = ok(&format!(
        "{} K = (COND MT (MATE MT K 10.)) ET CT ; TT = MANU CHPO S 1 T 500. ;
         REPE B1 60 ; HR QR = RAYO MR (MATE MR EMIS 0.8) TT TE ; TT = RESO (K ET HR) (TI ET QR) ; FIN B1 ;
         TB = EXTR TT T B ;",
        wall(0.0)
    ));
    results.push(r.real("TB"));
    for t in results {
        close(10.0 * (1000.0 - t) / 2.0, 0.8 * STEFAN * (t.powi(4) - 300f64.powi(4)), 1e-6);
    }
}

/// A spring and a mass: one bar whose far end moves, with a lumped mass.
const OSCILLATOR: &str = "MA = MATE MO YOUN 400. SECT 1. ; K = (RIGI MO MA) ET CL ; M = MASS UX 1. B ;
    EV = EVOL MANU T (PROG 0. 100.) F (PROG 1. 1.) ; CH = CHAR MECA (FORC FX 400. B) EV ;";

/// Step load on a unit mass at 20 rad/s, undamped or damped at 5 %.
#[test]
fn modal_and_direct_responses() {
    let r = ok(&format!(
        "{BAR} {OSCILLATOR} TB = VIBR PROCHE 3. K M ; T1 = DYNE TB CH 400 1.E-3 ;
         T2 = DYNE NEWMARK TB CH 400 1.E-3 4 (PROG 0.05) ;
         TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.RAIDEUR = K ; TM.MASSE = M ;
         T3 = DYNE TM CH 400 1.E-3 ; TM.AMORTISSEMENT = AMOR 2. M ; T4 = DYNE TM CH 400 1.E-3 4 ;
         U1 = EXTR (T1.DEPLACEMENTS. 400) UX B ; U2 = EXTR (T2.DEPLACEMENTS. 100) UX B ;
         U3 = EXTR (T3.DEPLACEMENTS. 400) UX B ; U4 = EXTR (T4.DEPLACEMENTS. 100) UX B ;
         V1 = EXTR (T1.VITESSES. 400) UX B ; G1 = EXTR (T1.ACCELERATIONS. 0) UX B ;
         NT = DIME (T2.TEMPS_DE_SORTIE) ;"
    ));
    let (w, t, z): (f64, f64, f64) = (20.0, 0.4, 0.05);
    let wd = w * (1.0 - z * z).sqrt();
    let damped = 1.0 - (-z * w * t).exp() * ((wd * t).cos() + z * w / wd * (wd * t).sin());
    close(r.real("U1"), 1.0 - (w * t).cos(), 1e-3);
    close(r.real("U3"), r.real("U1"), 1e-9);
    close(r.real("U2"), damped, 1e-3);
    close(r.real("U4"), r.real("U2"), 1e-9);
    close(r.real("V1"), w * (w * t).sin(), 1e-3);
    close(r.real("G1"), 400.0, 1e-9);
    assert_eq!(r.int("NT"), 101);
    fails(&format!("{BAR} {OSCILLATOR} T = DYNE DIFF_CENTREES TABL CH 1 1. ;"), ErrorKind::Unsupported);
}

/// Response of a unit mass to a unit step force after `n` steps of `dt`, on a
/// mode whose frequency is written as such.
fn step_response(frequency: f64, damping: &str, n: usize, dt: f64) -> [f64; 3] {
    let r = ok(&format!(
        "{BAR} {OSCILLATOR} TB = VIBR PROCHE 3. K M ; TB.MODES. 1 .FREQUENCE = {frequency:?} ;
         T = DYNE TB CH {n} {dt:?} {damping} ; X = EXTR (T.DEPLACEMENTS. {n}) UX B ;
         V = EXTR (T.VITESSES. {n}) UX B ; G = EXTR (T.ACCELERATIONS. {n}) UX B ;"
    ));
    ["X", "V", "G"].map(|name| r.real(name) / 400.0)
}

/// Closed forms of `x'' + 2 z w x' + s w^2 x = 1` from rest, for either sign,
/// with an error divided by four when the step is halved.
#[test]
fn modal_responses_follow_the_sign_of_the_eigenvalue() {
    let (f, t): (f64, f64) = (3.0, 0.4);
    let w = 2.0 * PI * f;
    let stable = [(1.0 - (w * t).cos()) / (w * w), (w * t).sin() / w, (w * t).cos()];
    let unstable = [((w * t).cosh() - 1.0) / (w * w), (w * t).sinh() / w, (w * t).cosh()];
    let (z, wd) = (0.05, w * (1.0 - 0.05f64 * 0.05).sqrt());
    let decay = (-z * w * t).exp();
    let damped = [
        (1.0 - decay * ((wd * t).cos() + z * w / wd * (wd * t).sin())) / (w * w),
        decay * (wd * t).sin() / wd,
        decay * ((wd * t).cos() - z * w / wd * (wd * t).sin()),
    ];
    for (frequency, damping, exact) in
        [(f, "", stable), (-f, "", unstable), (-f, "(PROG 0.)", unstable), (f, "(PROG 0.05)", damped)]
    {
        let errors = [100, 200, 400].map(|n| {
            let found = step_response(frequency, damping, n, t / n as f64);
            [0, 1, 2].map(|i| found[i] - exact[i])
        });
        for i in 0..3 {
            assert!(errors[2][i].abs() < 2e-3 * exact[i].abs(), "{frequency} {damping} {errors:?}");
            for (coarse, fine) in [(errors[0][i], errors[1][i]), (errors[1][i], errors[2][i])] {
                assert!((3.8..4.2).contains(&(coarse / fine)), "{frequency} {damping} {errors:?}");
            }
        }
    }
    // A rigid mode has no stiffness, hence no reduced damping either.
    for (frequency, damping) in [(0.0, ""), (-0.0, ""), (0.0, "(PROG 0.05)"), (-0.0, "(PROG 0.05)")] {
        let found = step_response(frequency, damping, 7, 0.1);
        for (x, exact) in found.into_iter().zip([0.5 * 0.7 * 0.7, 0.7, 1.0]) {
            close(x, exact, 1e-12);
        }
    }
}

/// Whatever the step, the average acceleration scheme multiplies the two
/// exponentials of an unstable mode by `(1 + h / 2) / (1 - h / 2)` and its
/// inverse, with `h = |w| dt < 2`.
#[test]
fn unstable_modes_limit_the_step() {
    let limit = 1.0 / (3.0 * PI);
    for part in [1e-3, 0.1, 0.5, 0.9, 0.99f64] {
        let (h, w) = (2.0 * part, 6.0 * PI);
        let growth = ((1.0 + part) / (1.0 - part)).powi(5);
        let [x, v, a] = step_response(-3.0, "", 5, h / w);
        // Rounding shows in 1 - part, and in the cosh - 1 of small steps.
        close(x * w * w, 0.5 * (growth + 1.0 / growth) - 1.0, 1e-9);
        close(v * w, 0.5 * (growth - 1.0 / growth), 1e-9);
        close(a, 0.5 * (growth + 1.0 / growth), 1e-9);
    }
    let base = format!("{BAR} {OSCILLATOR} TB = VIBR PROCHE 3. K M ;");
    let run = |frequency: &str, end: &str| {
        fails(
            &format!("{base} TB.MODES. 1 .FREQUENCE = {frequency} ; T = DYNE TB CH {end} ;"),
            ErrorKind::Value,
        )
    };
    for part in [1.0, 1.01, 2.0, 1e3] {
        let e = run("-3.", &format!("4 {:?}", part * limit));
        assert!(e.message.contains("pas de temps inferieur"), "{e}");
    }
    for ratio in ["0.05", "1.", "2."] {
        let e = run("-3.", &format!("4 1.E-3 (PROG {ratio})"));
        assert!(e.message.contains("amortissement reduit"), "{e}");
    }
    // The growth goes past the largest number, and so does this eigenvalue.
    run("-3.", "8000 0.01");
    run("-1.E200", "4 1.E-3");
    run("1.E200", "4 1.E-3");
    for mass in ["0.", "-1."] {
        fails(
            &format!(
                "{base} TB.MODES. 1 .FREQUENCE = -3. ; TB.MODES. 1 .MASSE_GENERALISEE = {mass} ;
                 T = DYNE TB CH 4 1.E-3 ;"
            ),
            ErrorKind::Value,
        );
    }
}

/// `VIBR` gives an unstable structure a negative frequency, which `DYNE` reads
/// back: the modal response is that of the matrices, next to a stable mode.
#[test]
fn unstable_modes_of_vibr_diverge() {
    let r = ok(&format!(
        "{BAR} MA = MATE MO YOUN 400. SECT 1. ; EV = EVOL MANU T (PROG 0. 1.) F (PROG 1. 1.) ;
         C = 0. 1. ; L2 = DROI 1 A C ; M2 = MODE L2 MECANIQUE ELASTIQUE BARR ;
         K = ((RIGI MO MA) * -1.) ET (RIGI M2 (MATE M2 YOUN 100. SECT 1.)) ET (BLOQ UX L2) ET (BLOQ UY L) ;
         M = (MASS UX 1. B) ET (MASS UY 1. C) ;
         CH = (CHAR MECA (FORC FX 400. B) EV) ET (CHAR MECA (FORC FY 100. C) EV) ;
         TB = VIBR SIMULTANE 0. 2 K M ; F1 = TB.MODES. 1 .FREQUENCE ; F2 = TB.MODES. 2 .FREQUENCE ;
         TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.RAIDEUR = K ; TM.MASSE = M ;
         T1 = DYNE TB CH 200 1.E-3 ; T2 = DYNE TM CH 200 1.E-3 ; T3 = DYNE TB CH 200 1.E-3 (PROG 0. 0.1) ;
         X1 = EXTR (T1.DEPLACEMENTS. 200) UX B ; X2 = EXTR (T2.DEPLACEMENTS. 200) UX B ;
         X3 = EXTR (T3.DEPLACEMENTS. 200) UX B ; Y1 = EXTR (T1.DEPLACEMENTS. 200) UY C ;
         Y2 = EXTR (T2.DEPLACEMENTS. 200) UY C ; Y3 = EXTR (T3.DEPLACEMENTS. 200) UY C ;"
    ));
    close(r.real("F1"), -20.0 / (2.0 * PI), 1e-9);
    close(r.real("F2"), 10.0 / (2.0 * PI), 1e-9);
    close(r.real("X1"), 4f64.cosh() - 1.0, 1e-3);
    close(r.real("X2"), r.real("X1"), 1e-8);
    close(r.real("X3"), r.real("X1"), 1e-12);
    close(r.real("Y1"), 1.0 - 2f64.cos(), 1e-3);
    close(r.real("Y2"), r.real("Y1"), 1e-8);
    let wd = 10.0 * 0.99f64.sqrt();
    let damped = 1.0 - (-0.2f64).exp() * ((0.2 * wd).cos() + 1.0 / wd * (0.2 * wd).sin());
    close(r.real("Y3"), damped, 1e-3);
}

/// Two bars from the origin, to B and to C, with unit and double masses at their
/// ends: `x'' - 400 x` in B, `2 y'' + 100 y` in C, and a force of 100 on each.
const PAIR: &str = "MA = MATE MO YOUN 400. SECT 1. ; C = 0. 1. ; L2 = DROI 1 A C ;
    M2 = MODE L2 MECANIQUE ELASTIQUE BARR ; K2 = RIGI M2 (MATE M2 YOUN 100. SECT 1.) ;
    K = ((RIGI MO MA) * -1.) ET K2 ET CL ET (BLOQ UX L2) ; M = (MASS UX 1. B) ET (MASS UY 2. C) ;
    EV = EVOL MANU T (PROG 0. 1.E6) F (PROG 1. 1.) ;
    CH = (CHAR MECA (FORC FX 100. B) EV) ET (CHAR MECA (FORC FY 100. C) EV) ;
    TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.RAIDEUR = K ; TM.MASSE = M ;";

/// `DYNE` on the matrices of `setup` refuses the step, for a growth it misses.
fn too_coarse(setup: &str, dt: f64) {
    let e = fails(&format!("{setup} T = DYNE TM CH 3 {dt:?} ;"), ErrorKind::Value);
    assert!(e.message.contains("structure instable"), "{dt} : {e}");
}

/// `u(n)` of `m u'' + c u' + k u = f` from rest: the scheme turns `l dt` of each
/// exponential into `(1 + l dt / 2) / (1 - l dt / 2)`.
fn scheme([m, c, k]: [f64; 3], f: f64, dt: f64, n: i32) -> f64 {
    let root = (c * c - 4.0 * m * k).sqrt();
    let [p, q] = [root, -root].map(|r| (r - c) / (2.0 * m));
    let power = |l: f64| ((1.0 + 0.5 * l * dt) / (1.0 - 0.5 * l * dt)).powi(n);
    f / k * (1.0 + (q * power(p) - p * power(q)) / (p - q))
}

/// The matrices follow the rule of the modes: under `dt = 2 / |w|` an unstable
/// structure diverges as the scheme says, from there on the step is refused.
#[test]
fn unstable_matrices_limit_the_step() {
    let base = format!(
        "{BAR} {OSCILLATOR} K = ((RIGI MO MA) * -1.) ET CL ; TB = VIBR PROCHE -3. K M ;
         TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.RAIDEUR = K ; TM.MASSE = M ;"
    );
    for dt in [1e-4, 0.01, 0.05, 0.09, 0.0999, 0.099999] {
        let r = ok(&format!(
            "{base} T1 = DYNE TB CH 3 {dt:?} ; T2 = DYNE TM CH 3 {dt:?} ;
             X1 = EXTR (T1.DEPLACEMENTS. 3) UX B ; X2 = EXTR (T2.DEPLACEMENTS. 3) UX B ;"
        ));
        // Few digits are left near the limit, and in the cosh - 1 of small steps.
        close(r.real("X2"), scheme([1.0, 0.0, -400.0], 400.0, dt, 3), 1e-6);
        close(r.real("X2"), r.real("X1"), 1e-6);
    }
    for dt in [0.1, 0.1 + 1e-15, 0.1001, 0.2, 1.0, 1e3] {
        too_coarse(&base, dt);
        fails(&format!("{base} T = DYNE TB CH 3 {dt:?} ;"), ErrorKind::Value);
    }
    // The opposite stiffness takes any step, and so does none at all.
    for (stiffness, k) in [("RIGI MO MA", 400.0), ("(RIGI MO MA) * 1.E-12", 0.0)] {
        for dt in [0.1, 0.2, 1e3f64] {
            let r = ok(&format!(
                "{base} TM.RAIDEUR = ({stiffness}) ET CL ; T = DYNE TM CH 1 {dt:?} ;
                 X = EXTR (T.DEPLACEMENTS. 1) UX B ;"
            ));
            close(r.real("X"), 2.0 * 400.0 / (4.0 / (dt * dt) + k), 1e-3);
        }
    }
}

/// Damping slows the growth: `l^2 + 30 l - 400 = 0` gives a rate of 10 instead
/// of 20, hence a limit of 0.2. A negative one makes a stable spring grow.
#[test]
fn damping_moves_the_limit_step() {
    let base = |k: f64, c: f64| {
        format!(
            "{BAR} {OSCILLATOR} TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.MASSE = M ;
             TM.RAIDEUR = ((RIGI MO MA) * {:?}) ET CL ; TM.AMORTISSEMENT = AMOR {c:?} M ;",
            k / 400.0
        )
    };
    let runs = |k: f64, c: f64, dt: f64| {
        let r = ok(&format!("{} T = DYNE TM CH 4 {dt:?} ; X = EXTR (T.DEPLACEMENTS. 4) UX B ;", base(k, c)));
        close(r.real("X"), scheme([1.0, c, k], 400.0, dt, 4), 1e-6);
    };
    for dt in [0.05, 0.15, 0.199] {
        runs(-400.0, 30.0, dt);
    }
    for dt in [0.2, 0.201, 5.0] {
        too_coarse(&base(-400.0, 30.0), dt);
    }
    // Heavy damping, no growth: any step.
    for dt in [0.05, 0.3, 100.0] {
        runs(400.0, 50.0, dt);
    }
    // Rates 5 and 20: a step beyond both limits leaves the matrix of the step
    // positive, though every exponential alternates.
    for dt in [0.02, 0.099] {
        runs(100.0, -25.0, dt);
    }
    for dt in [0.101, 0.3, 0.401, 10.0] {
        too_coarse(&base(100.0, -25.0), dt);
    }
    // Growing oscillations, of rate 5.
    ok(&format!("{} T = DYNE TM CH 4 0.399 ;", base(400.0, -10.0)));
    too_coarse(&base(400.0, -10.0), 0.401);
}

/// Only what the conditions allow can grow: a support or a relation takes the
/// instability away or slows it, even when written twice.
#[test]
fn conditions_decide_which_modes_grow() {
    let pair = format!("{BAR} {PAIR}");
    too_coarse(&pair, 0.1);
    let r = ok(&format!(
        "{pair} TM.RAIDEUR = K ET (BLOQ UX B) ; T = DYNE TM CH 3 10. ; U = T.DEPLACEMENTS. 1 ;
         X = EXTR U UX B ; Y = EXTR U UY C ;"
    ));
    assert!(r.real("X").abs() < 1e-12);
    close(r.real("Y"), 2.0 * 100.0 / (4.0 * 2.0 / 100.0 + 100.0), 1e-9);
    // `x = y` leaves 3 x'' - 300 x = 200: a rate of 10 and a limit of 0.2.
    for relation in ["(RELA UX B - UY C)", "(RELA UX B - UY C) ET (RELA 2. UX B - 2. UY C)"] {
        let tied = format!("{pair} TM.RAIDEUR = K ET {relation} ;");
        for dt in [0.1, 0.15, 0.199] {
            let r = ok(&format!(
                "{tied} T = DYNE TM CH 3 {dt:?} ; U = T.DEPLACEMENTS. 3 ; X = EXTR U UX B ; Y = EXTR U UY C ;"
            ));
            close(r.real("X"), scheme([3.0, 0.0, -300.0], 200.0, dt, 3), 1e-6);
            close(r.real("Y"), r.real("X"), 1e-9);
        }
        too_coarse(&tied, 0.2);
        too_coarse(&tied, 0.21);
    }
    // `x = y / 2` leaves (1/4 + 2) y'' + (100 - 100) y: neutral, then stable.
    for (relation, k) in [("RELA 2. UX B - UY C", 0.0), ("RELA 4. UX B - UY C", 75.0)] {
        let r = ok(&format!(
            "{pair} TM.RAIDEUR = K ET ({relation}) ; T = DYNE TM CH 1 0.5 ; U = T.DEPLACEMENTS. 1 ;
             X = EXTR U UX B ; Y = EXTR U UY C ;"
        ));
        let ratio = r.real("X") / r.real("Y");
        close(ratio, if k == 0.0 { 0.5 } else { 0.25 }, 1e-9);
        close(r.real("Y"), 2.0 * 100.0 * (1.0 + ratio) / (16.0 * (2.0 + ratio * ratio) + k), 1e-9);
    }
}

/// A clamped bar of opposite stiffness with its consistent mass: the rates are
/// `sqrt(6 k (1 - cos a) / (m (2 + cos a)))`, with `a = (2 j - 1) pi / 10`. The
/// largest one sets the step, and `VIBR` finds the same.
#[test]
fn the_fastest_growth_sets_the_step() {
    let base = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 5. 0. ; L = DROI 5 A B ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 100. SECT 1. RHO 1. ;
         K = ((RIGI MO MA) * -1.) ET (BLOQ UX A) ET (BLOQ UY L) ; M = MASS MO MA ;
         CH = CHAR MECA (FORC FX 1. B) (EVOL MANU T (PROG 0. 1.E3) F (PROG 1. 1.)) ;
         TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.RAIDEUR = K ; TM.MASSE = M ;";
    let rate = |j: f64| {
        let a = (2.0 * j - 1.0) * PI / 10.0;
        (600.0 * (1.0 - a.cos()) / (2.0 + a.cos())).sqrt()
    };
    let r = ok(&format!(
        "{base} TB = VIBR SIMULTANE -10. 5 K M ; F = TB.MODES. 1 .FREQUENCE ;
         T1 = DYNE TB CH 20 0.05 ; T2 = DYNE TM CH 20 0.05 ;
         X1 = EXTR (T1.DEPLACEMENTS. 20) UX B ; X2 = EXTR (T2.DEPLACEMENTS. 20) UX B ;"
    ));
    close(r.real("F"), -rate(5.0) / (2.0 * PI), 1e-9);
    close(r.real("X2"), r.real("X1"), 1e-7);
    for j in 1..=5 {
        // Between two limits, the message counts the rates that are beyond.
        let dt = 2.0 / rate(f64::from(j)) * 1.0001;
        let e = fails(&format!("{base} T = DYNE TM CH 2 {dt:?} ;"), ErrorKind::Value);
        assert!(e.message.contains(&format!("{} mode(s)", 6 - j)), "{e}");
    }
    ok(&format!("{base} T = DYNE TM CH 2 {:?} ;", 2.0 / rate(5.0) * 0.9999));
}

/// A stop hides an instability only while it is pushed: a coarse step would
/// choose between contact and flight. A finer one keeps the mass at rest.
#[test]
fn a_stop_does_not_excuse_a_coarse_step() {
    let base = format!(
        "{BAR} {OSCILLATOR} TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.MASSE = M ;
         TM.RAIDEUR = ((RIGI MO MA) * -1.) ET CL ET (BLOQ MAXI UX B) ;"
    );
    too_coarse(&base, 0.2);
    let r = ok(&format!(
        "{base} T = DYNE TM CH 3 0.05 ; U = T.DEPLACEMENTS. 3 ; X = EXTR U UX B ;
         CH = CHAR MECA (FORC FX -400. B) EV ; T = DYNE TM CH 3 0.05 ; Y = EXTR (T.DEPLACEMENTS. 3) UX B ;"
    ));
    assert!(r.real("X").abs() < 1e-12);
    close(r.real("Y"), -scheme([1.0, 0.0, -400.0], 400.0, 0.05, 3), 1e-6);
}

/// Without a positive mass no step tells what grows, as for a mode.
#[test]
fn negative_masses_are_refused() {
    for mass in ["MASS UX -1. B", "(MASS UX 1. B) ET (MASS UX -3. B)"] {
        let e = fails(
            &format!(
                "{BAR} {OSCILLATOR} TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.RAIDEUR = K ;
                 TM.MASSE = {mass} ; T = DYNE TM CH 3 0.2 ;"
            ),
            ErrorKind::Value,
        );
        assert!(e.message.contains("masse"), "{e}");
    }
}

/// `PASAPAS` shares the scheme but not the check: its linear answer to a step
/// far beyond the period is still that of `DYNE`.
#[test]
fn pasapas_and_dyne_agree_on_coarse_steps() {
    let r = ok(&format!(
        "{BAR} MA = MATE MO YOUN 400. SECT 1. RHO 3. ; EV = EVOL MANU T (PROG 0. 100.) F (PROG 1. 1.) ;
         CH = CHAR MECA (FORC FX 400. B) EV ; TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ;
         TM.RAIDEUR = (RIGI MO MA) ET CL ; TM.MASSE = MASS MO MA ; T = DYNE TM CH 5 2. ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = CL ;
         TAB.DYNAMIQUE = VRAI ; TAB.CHARGEMENT = CH ; TAB.TEMPS_CALCULES = PROG 0. PAS 2. 10. ; PASAPAS TAB ;
         X1 = EXTR (T.DEPLACEMENTS. 5) UX B ; X2 = EXTR (TAB.DEPLACEMENTS. 5) UX B ;"
    ));
    let turn = 5.0 * 2.0 * 20f64.atan();
    close(r.real("X1"), 1.0 - turn.cos(), 1e-6);
    close(r.real("X2"), r.real("X1"), 1e-6);
}

/// Unit masses in B along X and in C along Y, on springs `k` that pull them to
/// the origin, with dampings `[[d, -2], [-2, d]]` and a force of 100 on each.
fn coupled(k: [f64; 2], d: f64) -> String {
    format!(
        "{BAR} C = 0. 1. ; L2 = DROI 1 A C ; M2 = MODE L2 MECANIQUE ELASTIQUE BARR ;
         L3 = DROI 1 B C ; M3 = MODE L3 MECANIQUE ELASTIQUE BARR ; K3 = RIGI M3 (MATE M3 YOUN (4. * (2. ** 0.5)) SECT 1.) ;
         ALL = CL ET (BLOQ UX L2) ; M = (MASS UX 1. B) ET (MASS UY 1. C) ;
         K = (RIGI MO (MATE MO YOUN {:?} SECT 1.)) ET (RIGI M2 (MATE M2 YOUN {:?} SECT 1.)) ET ALL ;
         EV = EVOL MANU T (PROG 0. 1.E6) F (PROG 1. 1.) ;
         CH = (CHAR MECA (FORC FX 100. B) EV) ET (CHAR MECA (FORC FY 100. C) EV) ;
         TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.RAIDEUR = K ; TM.MASSE = M ;
         TM.AMORTISSEMENT = (AMOR {:?} M) ET (AMOR -1. K3) ;",
        k[0],
        k[1],
        d + 2.0
    )
}

/// `u(n)` of both masses of `coupled`, by the average acceleration scheme.
fn coupled_scheme(k: [f64; 2], d: f64, dt: f64, n: usize) -> [f64; 2] {
    let (mut u, mut v, mut a) = ([0.0; 2], [0.0; 2], [100.0; 2]);
    let h = 0.5 * dt;
    for _ in 0..n {
        // Known parts of the next speeds and displacements.
        let w = [0, 1].map(|i| v[i] + h * a[i]);
        let x = [0, 1].map(|i| u[i] + h * (v[i] + w[i]));
        let own = [0, 1].map(|i| 1.0 + h * d + h * h * k[i]);
        let f = [0, 1].map(|i| 100.0 - d * w[i] + 2.0 * w[1 - i] - k[i] * x[i]);
        let det = own[0] * own[1] - 4.0 * h * h;
        a = [0, 1].map(|i| (own[1 - i] * f[i] + 2.0 * h * f[1 - i]) / det);
        v = [0, 1].map(|i| w[i] + h * a[i]);
        u = [0, 1].map(|i| x[i] + h * h * a[i]);
    }
    u
}

/// A damping matrix with a negative eigenvalue may still hold every motion back:
/// `l^4 + 2 l^3 + 497 l^2 + 500 l + 40000` has no root of positive real part, so
/// any step goes. Two equal springs, or a little less damping, let one grow.
#[test]
fn a_negative_damping_may_be_held_back() {
    let matches = |k: [f64; 2], d: f64, dt: f64| {
        let r = ok(&format!(
            "{} T = DYNE TM CH 3 {dt:?} ; U = T.DEPLACEMENTS. 3 ; X = EXTR U UX B ; Y = EXTR U UY C ;",
            coupled(k, d)
        ));
        let [x, y] = coupled_scheme(k, d, dt, 3);
        close(r.real("X"), x, 1e-6);
        close(r.real("Y"), y, 1e-6);
    };
    let r = ok(&format!(
        "{} T = DYNE TM CH 3 5. ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;",
        coupled([400.0, 100.0], 1.0)
    ));
    close(r.real("X"), 0.503281, 1e-5);
    for dt in [0.05, 1.9, 2.1, 5.0, 100.0] {
        matches([400.0, 100.0], 1.0, dt);
        matches([400.0, 100.0], 0.01, dt);
    }
    // `x + y` alone has the damping 1 - 2: a rate of 1/2 and a limit of 4.
    for dt in [0.05, 2.1, 3.99] {
        matches([100.0, 100.0], 1.0, dt);
    }
    for dt in [4.01, 5.0, 100.0] {
        too_coarse(&coupled([100.0, 100.0], 1.0), dt);
    }
    // Rates near 1/4, from the roots of `l^4 - l^3 + 496.25 l^2 - 250 l + 40000`.
    matches([400.0, 100.0], -0.5, 7.0);
    too_coarse(&coupled([400.0, 100.0], -0.5), 9.0);
    // A stop left open changes nothing, nor does a condition written twice.
    for more in ["(BLOQ MINI UX B)", "(BLOQ UX L2)", "(BLOQ MINI UX B) ET (BLOQ UX L2)"] {
        let r = ok(&format!(
            "{} TM.RAIDEUR = K ET {more} ; T = DYNE TM CH 1 5. ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;",
            coupled([400.0, 100.0], 1.0)
        ));
        close(r.real("X"), 0.503281, 1e-5);
        too_coarse(&format!("{} TM.RAIDEUR = K ET {more} ;", coupled([100.0, 100.0], 1.0)), 5.0);
    }
    // The condition `x = 2 y` leaves `5 y'' - 3 y' + 500 y`, a rate of 0.3, and
    // `x = -y` leaves `2 y'' + 6 y' + 200 y`, for which both forces cancel.
    let tied = |relation: &str| {
        format!("{} TM.RAIDEUR = K ET (RELA UX B {relation} UY C) ;", coupled([100.0, 100.0], 1.0))
    };
    let r = ok(&format!("{} T = DYNE TM CH 1 5. ; Y = EXTR (T.DEPLACEMENTS. 1) UY C ;", tied("+")));
    assert!(r.real("Y").abs() < 1e-12);
    let r = ok(&format!("{} T = DYNE TM CH 1 6. ; Y = EXTR (T.DEPLACEMENTS. 1) UY C ;", tied("- 2.")));
    close(r.real("Y"), 600.0 / (5.0 * 4.0 / 36.0 - 3.0 * 2.0 / 6.0 + 500.0), 1e-9);
    too_coarse(&tied("- 2."), 7.0);
}

/// Free masses beside a massless unknown, with dampers of both signs: several
/// rates are nearly equal, and none reaches 2 / dt.
#[test]
fn close_rates_are_told_apart() {
    let bar = |i: usize, j: usize| {
        format!(
            "L{i}{j} = DROI 1 P{i} P{j} ; O{i}{j} = MODE L{i}{j} MECANIQUE ELASTIQUE BARR ;
             R{i}{j} = RIGI O{i}{j} (MATE O{i}{j} YOUN {}. SECT 1.) ;",
            j - i
        )
    };
    let bars: String = [(0, 1), (1, 2), (0, 3), (1, 3), (0, 4), (2, 4)].map(|(i, j)| bar(i, j)).concat();
    let r = ok(&format!(
        "OPTI DIME 2 ELEM SEG2 ; P0 = 0. 0. ; P1 = 1. 0. ; P2 = 2. 0. ; P3 = 3. 0. ; P4 = 4. 0. ; {bars}
         TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ;
         TM.RAIDEUR = (R12 * 100.) ET (BLOQ UX P0) ET (BLOQ UY P0) ET (BLOQ UY P1) ET (BLOQ UY P2)
             ET (BLOQ UY P3) ET (BLOQ UY P4) ;
         TM.MASSE = (MASS UX 5. P1) ET (MASS UX 1. P3) ET (MASS UX 2. P4) ;
         TM.AMORTISSEMENT = (AMOR 10. R01) ET (AMOR 40. R12) ET (AMOR -10. R03) ET (AMOR -40. R13)
             ET (AMOR 10. R04) ET (AMOR -40. R24) ;
         CH = CHAR MECA (FORC FX 100. P1) (EVOL MANU T (PROG 0. 1.E9) F (PROG 1. 1.)) ;
         T = DYNE TM CH 1 0.01106216908285224 ; X = EXTR (T.DEPLACEMENTS. 1) UX P1 ;"
    ));
    // From the matrices, by an independent dense solution.
    close(r.real("X"), 8.59361E-4, 1e-5);
}

/// `PASAPAS`, which has no such check, gives the same answer.
#[test]
fn pasapas_and_dyne_agree_with_a_negative_damping() {
    let r = ok(&format!(
        "{} MT = MO ET M2 ; MA = (MATE MO YOUN 400. SECT 1. RHO 3.) ET (MATE M2 YOUN 100. SECT 1. RHO 3.) ;
         TM.MASSE = MASS MT MA ; T = DYNE TM CH 3 5. ;
         TAB = TABL ; TAB.MODELE = MT ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = ALL ;
         TAB.AMORTISSEMENT = TM.AMORTISSEMENT ; TAB.DYNAMIQUE = VRAI ; TAB.CHARGEMENT = CH ;
         TAB.TEMPS_CALCULES = PROG 0. PAS 5. 15. ; PASAPAS TAB ;
         X1 = EXTR (T.DEPLACEMENTS. 3) UX B ; X2 = EXTR (TAB.DEPLACEMENTS. 3) UX B ;",
        coupled([400.0, 100.0], 1.0)
    ));
    close(r.real("X1"), coupled_scheme([400.0, 100.0], 1.0, 5.0, 3)[0], 1e-6);
    close(r.real("X2"), r.real("X1"), 1e-6);
}

/// Without mass nor damping, `-100 y = 0` keeps `y` at zero whatever the step:
/// only what moves can grow, once the other unknowns have followed.
#[test]
fn unknowns_without_mass_do_not_grow() {
    let base = |k: f64| {
        format!(
            "{BAR} {PAIR} M = MASS UX 1. B ; TM.MASSE = M ; CH = CHAR MECA (FORC FX 100. B) EV ;
             K = ((RIGI MO MA) * {:?}) ET (K2 * -1.) ET CL ET (BLOQ UX L2) ; TM.RAIDEUR = K ;",
            k / 400.0
        )
    };
    let x = |setup: &str, dt: f64, [m, k]: [f64; 2]| {
        let r = ok(&format!("{setup} T = DYNE TM CH 1 {dt:?} ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;"));
        close(r.real("X"), 200.0 / (4.0 * m / (dt * dt) + k), 1e-6);
    };
    for dt in [1e-3, 0.01, 0.1, 5.0, 1e3] {
        x(&base(400.0), dt, [1.0, 400.0]);
    }
    let r = ok(&format!("{} T = DYNE TM CH 3 0.01 ; Y = EXTR (T.DEPLACEMENTS. 3) UY C ;", base(400.0)));
    assert!(r.real("Y").abs() < 1e-12);
    // The mass itself on a negative spring still grows, and is counted alone.
    x(&base(-400.0), 0.0999, [1.0, -400.0]);
    for dt in [0.1, 0.2] {
        let e = fails(&format!("{} T = DYNE TM CH 3 {dt:?} ;", base(-400.0)), ErrorKind::Value);
        assert!(e.message.contains(" 1 mode(s)"), "{e}");
    }
    // A bar from B to C, of terms 50 and -50, ties `y = x`: the stiffness
    // becomes 400 + 50 - 50^2 / (50 - 100) = 500, or -300 with a spring of -400.
    let bar = "L3 = DROI 1 B C ; M3 = MODE L3 MECANIQUE ELASTIQUE BARR ;
         K3 = RIGI M3 (MATE M3 YOUN (100. * (2. ** 0.5)) SECT 1.) ; TM.RAIDEUR = K ET K3 ;";
    x(&format!("{} {bar}", base(400.0)), 5.0, [1.0, 500.0]);
    let limit = 2.0 / 300f64.sqrt();
    x(&format!("{} {bar}", base(-400.0)), 0.999 * limit, [1.0, -300.0]);
    too_coarse(&format!("{} {bar}", base(-400.0)), 1.001 * limit);
    // A relation gives the massless unknown the mass of the other one.
    let tied = |k: f64| format!("{} TM.RAIDEUR = K ET (RELA UX B - UY C) ;", base(k));
    x(&tied(400.0), 5.0, [1.0, 300.0]);
    x(&tied(0.0), 0.199, [1.0, -100.0]);
    too_coarse(&tied(0.0), 0.2);
    // A stop on it, open or not, does not make it grow either.
    x(&format!("{} TM.RAIDEUR = K ET (BLOQ MAXI UY C) ;", base(400.0)), 5.0, [1.0, 400.0]);
    // With a damper, `10 y' - 100 y = 0` grows at a rate of 10.
    let damped = format!("{} TM.AMORTISSEMENT = AMOR 0.1 K2 ;", base(400.0));
    x(&damped, 0.199, [1.0, 400.0]);
    too_coarse(&damped, 0.201);
}

/// Rates 2 and 2.01 in B, 2.1 and 3 in C, by negative dampings. All steps from
/// `2 / 3` on miss some of them, whatever the distances at which these rates are
/// looked for.
#[test]
fn several_real_rates_beyond_the_step_are_refused() {
    let base =
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 0. 1. ; L = DROI 1 A B ; L2 = DROI 1 A C ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; M2 = MODE L2 MECANIQUE ELASTIQUE BARR ;
         K = (RIGI MO (MATE MO YOUN 4.02 SECT 1.)) ET (RIGI M2 (MATE M2 YOUN 6.3 SECT 1.))
             ET (BLOQ UX A) ET (BLOQ UY L) ET (BLOQ UX L2) ;
         TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.RAIDEUR = K ;
         TM.MASSE = (MASS UX 1. B) ET (MASS UY 1. C) ;
         TM.AMORTISSEMENT = (AMOR -4.01 (MASS UX 1. B)) ET (AMOR -5.1 (MASS UY 1. C)) ;
         CH = CHAR MECA (FORC FX 100. B) (EVOL MANU T (PROG 0. 1.E6) F (PROG 1. 1.)) ;";
    for dt in [0.05, 0.3, 0.666] {
        let r = ok(&format!("{base} T = DYNE TM CH 3 {dt:?} ; X = EXTR (T.DEPLACEMENTS. 3) UX B ;"));
        close(r.real("X"), scheme([1.0, -4.01, 4.02], 100.0, dt, 3), 1e-6);
    }
    for dt in [0.667, 0.8, 0.96, 0.9975, 1.0, 1.5, 1.9, 1.99, 2.0, 2.001, 2.01, 2.5, 4.0, 10.0, 1e3] {
        too_coarse(base, dt);
    }
}

/// `l^2 - 2 l + k = 0` has the growth rate 1 for any `k` above 1, so the limit
/// is 2, even when the oscillations are far too fast for the step.
#[test]
fn a_fast_oscillation_does_not_hide_its_growth() {
    for k in ["1.E4", "1.E12", "1.E16", "1.E20", "1.E24"] {
        let base = format!(
            "{BAR} {OSCILLATOR} TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.MASSE = M ;
             TM.RAIDEUR = (RIGI MO (MATE MO YOUN {k} SECT 1.)) ET CL ; TM.AMORTISSEMENT = AMOR -2. M ;"
        );
        for dt in [2.0 + 1e-8, 2.00001, 4.0, 1e3] {
            too_coarse(&base, dt);
        }
        for dt in [1.0, 1.99999, 2.0 - 1e-8] {
            let r = ok(&format!("{base} T = DYNE TM CH 1 {dt:?} ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;"));
            let k: f64 = k.parse().unwrap();
            close(r.real("X"), 800.0 / (4.0 / (dt * dt) - 4.0 / dt + k), 1e-6);
        }
    }
    // Two masses of the same frequency share a rate of 1/2, others hold it back.
    let r = ok(&format!(
        "{} T = DYNE TM CH 1 1.E3 ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;",
        coupled([4e16, 1e16], 1.0)
    ));
    close(r.real("X"), 200.0 / 4e16, 1e-6);
    ok(&format!("{} T = DYNE TM CH 1 3.9999 ;", coupled([1e16, 1e16], 1.0)));
    too_coarse(&coupled([1e16, 1e16], 1.0), 4.0001);
}

/// What does not touch the negative damping has no say in it, however large and
/// even on the same support. All coupled, a structure of this size stays refused.
#[test]
fn independent_parts_are_judged_apart() {
    let beside = |k: [f64; 2], from: &str, to: &str, n: usize| {
        format!(
            "{} P = {from} ; LL = DROI {n} P ({to}) ; MM = MODE LL MECANIQUE ELASTIQUE BARR ;
             MAT = MATE MM YOUN 1. SECT 1. RHO 1. ; TM.MASSE = M ET (MASS MM MAT) ;
             TM.RAIDEUR = K ET (RIGI MM MAT) ET (BLOQ UX P) ET (BLOQ UY LL) ;",
            coupled(k, 1.0)
        )
    };
    for (from, to, n) in [("10. 0.", "608. 0.", 598), ("10. 0.", "609. 0.", 599), ("A", "-2000. 0.", 2000)] {
        let stable = beside([400.0, 100.0], from, to, n);
        let r = ok(&format!("{stable} T = DYNE TM CH 1 5. ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;"));
        close(r.real("X"), 0.503281, 1e-5);
        too_coarse(&beside([100.0, 100.0], from, to, n), 5.0);
    }
    let e = fails(
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 700. 0. ; Q = 701. 0. ; L = DROI 700 A B ; L2 = DROI 1 B Q ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 1.E4 SECT 1. RHO 1. ;
         M2 = MODE L2 MECANIQUE ELASTIQUE BARR ; M = MASS MO MA ; TM = TABL ;
         TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.MASSE = M ;
         TM.RAIDEUR = (RIGI MO MA) ET (BLOQ UX A) ET (BLOQ UY L) ET (BLOQ UX Q) ET (BLOQ UY Q) ;
         TM.AMORTISSEMENT = (AMOR 0.5 M) ET (AMOR -1.6 (RIGI M2 (MATE M2 YOUN 1. SECT 1.))) ;
         CH = CHAR MECA (FORC FX 1. B) (EVOL MANU T (PROG 0. 1.E6) F (PROG 1. 1.)) ; T = DYNE TM CH 1 5. ;",
        ErrorKind::Unsupported,
    );
    assert!(e.message.contains("non verifiable"), "{e}");
}

/// A bar without mass that only a stop holds makes the matrix singular while the
/// stop is open. That says nothing about the mass at its other end.
#[test]
fn a_loose_part_does_not_hide_a_growth() {
    let base = |k: f64, c: f64| {
        format!(
            "{BAR} {OSCILLATOR} C = 2. 1. ; L2 = DROI 1 B C ; M2 = MODE L2 MECANIQUE ELASTIQUE BARR ;
             TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.MASSE = M ; TM.AMORTISSEMENT = AMOR {c:?} M ;
             TM.RAIDEUR = ((RIGI MO MA) * {:?}) ET (RIGI M2 (MATE M2 YOUN 100. SECT 1.)) ET CL
                 ET (BLOQ MAXI UY C) ;",
            k / 400.0
        )
    };
    for (k, c, dt) in [(400.0, 0.0, 0.2), (-400.0, 0.0, 0.09), (400.0, -2.0, 1.9)] {
        let r = ok(&format!("{} T = DYNE TM CH 1 {dt:?} ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;", base(k, c)));
        close(r.real("X"), 800.0 / (4.0 / (dt * dt) + 2.0 * c / dt + k), 1e-6);
    }
    too_coarse(&base(-400.0, 0.0), 0.2);
    too_coarse(&base(400.0, -2.0), 2.1);
}

/// Close to the limit the step is taken: the answer only loses the digits that the
/// distance to the limit costs, as long as the round-off of the bar leaves six.
#[test]
fn steps_just_under_the_limit_are_taken() {
    let base = format!(
        "{BAR} {OSCILLATOR} TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.MASSE = M ;
         TM.RAIDEUR = ((RIGI MO MA) * -1.) ET CL ;"
    );
    for under in [1e-6, 1e-8, 2e-9] {
        let dt = 0.1 * (1.0 - under);
        let r = ok(&format!("{base} T = DYNE TM CH 2 {dt:?} ; X = EXTR (T.DEPLACEMENTS. 2) UX B ;"));
        close(r.real("X"), scheme([1.0, 0.0, -400.0], 400.0, dt, 2), 1e-6);
    }
    for under in [1e-10, 1e-11] {
        let e = fails(&format!("{base} T = DYNE TM CH 2 {:?} ;", 0.1 * (1.0 - under)), ErrorKind::Value);
        assert!(e.message.contains("ne se distingue pas de l'arrondi"), "{e}");
    }
    for dt in [0.1, 0.1 * (1.0 + 1e-11)] {
        too_coarse(&base, dt);
    }
}

/// Unknowns `x` in B and `y` in C without mass, on the springs `k`, joined by a
/// damper whose terms are all 2. `more` completes the damping, and a force `100 t`
/// pulls `x`. The damper lets `x = -y` move freely: that motion only has the
/// damping of `more`, so its rate has nothing to do with the terms of the damper.
fn joined(k: [f64; 2], more: &str) -> String {
    format!(
        "{BAR} C = 0. 1. ; L2 = DROI 1 A C ; M2 = MODE L2 MECANIQUE ELASTIQUE BARR ;
         L3 = DROI 1 B C ; M3 = MODE L3 MECANIQUE ELASTIQUE BARR ;
         K3 = RIGI M3 (MATE M3 YOUN 5.65685424949238 SECT 1.) ;
         K1 = RIGI MO (MATE MO YOUN 1. SECT 1.) ; K2 = RIGI M2 (MATE M2 YOUN 1. SECT 1.) ;
         UN = (MASS UX 1. B) ET (MASS UY 1. C) ;
         K = (K1 * {:?}) ET (K2 * {:?}) ET CL ET (BLOQ UX L2) ;
         CH = CHAR MECA (FORC FX 100. B) (EVOL MANU T (PROG 0. 1.E6) F (PROG 0. 1.E6)) ;
         TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.RAIDEUR = K ; TM.MASSE = MASS UX 1. A ;
         TM.AMORTISSEMENT = (AMOR 1. K3) {more} ;",
        k[0], k[1]
    )
}

/// `DYNE` on the matrices of `setup` refuses the step, for a growth that it
/// proves or that rounding hides. It never takes the structure for a stable one.
fn never_stable(setup: &str, dt: f64) {
    let (report, _) = common::listing(&format!("{setup} T = DYNE TM CH 3 {dt:?} ;"));
    let e = report.error.unwrap_or_else(|| panic!("{dt} is accepted in: {setup}"));
    let known = match e.kind {
        ErrorKind::Value => e.message.contains("structure instable"),
        ErrorKind::Unsupported => e.message.contains("non verifiable"),
        _ => false,
    };
    assert!(known, "{dt} : {e}");
}

/// Rates 40 and `250 / e`, with `e` the damping of `x = -y`: however far apart
/// they are, the fast one is a growth, at any scale of the matrices.
#[test]
fn a_far_faster_growth_is_not_taken_for_an_equilibrium() {
    let unstable = |e: f64| joined([-400.0, -100.0], &format!("ET (AMOR {e:?} UN)"));
    for e in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10] {
        for dt in [0.01, 0.049, 1.0, 0.0081 * e] {
            too_coarse(&unstable(e), dt);
        }
        // A shorter step still loses the digits that its solution needs.
        if e > 1e-9 {
            ok(&format!("{} T = DYNE TM CH 1 {:?} ;", unstable(e), 0.0079 * e));
        }
    }
    // From there on, the damper may hide `e` in its own rounding.
    for e in [1e-12, 1e-14, 1e-16, 1e-17, 1e-20, 1e-40] {
        never_stable(&unstable(e), 0.01);
    }
    for scale in ["1.E-9", "1.E-3", "1.E4", "1.E12"] {
        let scaled = format!(
            "{} TM.RAIDEUR = ((K1 * -400.) ET (K2 * -100.)) * {scale} ET CL ET (BLOQ UX L2) ;
             TM.AMORTISSEMENT = ((AMOR 1. K3) ET (AMOR 1.E-8 UN)) * {scale} ;",
            unstable(1e-8)
        );
        too_coarse(&scaled, 0.01);
    }
    // A mass instead of a damping, or a damping that feeds the motion.
    let massive = |m: f64, k: [f64; 2]| format!("{} TM.MASSE = UN * {m:?} ;", joined(k, ""));
    for m in [1e-6, 1e-12, 1e-16, 1e-20, 1e-40] {
        never_stable(&massive(m, [-400.0, -100.0]), 0.01);
        ok(&format!("{} T = DYNE TM CH 1 0.01 ;", massive(m, [400.0, 100.0])));
    }
    for e in [-1e-8, -1e-12, -1e-16, -1e-20] {
        never_stable(&joined([400.0, 100.0], &format!("ET (AMOR {e:?} UN)")), 0.01);
    }
}

/// The same fast motion under conditions: they keep it or take it away.
#[test]
fn conditions_decide_on_a_far_faster_growth() {
    let massless = joined([-400.0, -100.0], "ET (AMOR 1.E-8 UN)");
    let base = format!("{massless} TM.MASSE = UN * 1.E-6 ;");
    let with = |more: &str| format!("{base} TM.RAIDEUR = K ET {more} ;");
    // `x = -y` keeps the fast growth alone, even said twice.
    for more in [
        "(RELA UX B + UY C)",
        "(RELA UX B + UY C) ET (RELA 2. UX B + 2. UY C)",
        "(BLOQ MAXI UX B)",
        "(BLOQ UX L2)",
    ] {
        too_coarse(&with(more), 0.01);
        too_coarse(&format!("{massless} TM.RAIDEUR = K ET {more} ;"), 0.01);
    }
    // `x = y` leaves `8 x' - 500 x`, of rate 62.5, and `y = 0` leaves
    // `2 x' - 400 x`, of rate 200, up to the masses.
    for (more, [m, c, k], limit) in [
        ("(RELA UX B - UY C)", [2e-6, 8.0, -500.0], 2.0 / 62.5),
        ("(BLOQ UY C)", [1e-6, 2.0, -400.0], 2.0 / 200.0),
    ] {
        let dt = 0.9 * limit;
        let r = ok(&format!("{} T = DYNE TM CH 1 {dt:?} ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;", with(more)));
        close(r.real("X"), 100.0 * dt / (4.0 * m / (dt * dt) + 2.0 * c / dt + k), 1e-6);
        too_coarse(&with(more), 1.01 * limit);
    }
}

/// What the damper leaves without any damping does follow the rest at once, and
/// positive springs need no limit whatever the size of the damping.
#[test]
fn widely_separated_rates_that_decay_take_any_step() {
    let first = |setup: &str, dt: f64| {
        ok(&format!("{setup} T = DYNE TM CH 1 {dt:?} ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;")).real("X")
    };
    // `u = 100 t (c + k) / det`, for the terms of `2 C / dt + K`.
    let exact = |k: [f64; 2], e: f64, dt: f64| {
        let [a, b] = k.map(|k| 2.0 * (2.0 + e) / dt + k);
        100.0 * dt * b / (a * b - (4.0 / dt).powi(2))
    };
    for e in [1e-2, 1e-8, 1e-16, 1e-30] {
        for dt in [1e-3, 0.01, 10.0] {
            let setup = joined([400.0, 100.0], &format!("ET (AMOR {e:?} UN)"));
            close(first(&setup, dt), exact([400.0, 100.0], e, dt), 1e-9);
        }
    }
    // Without `e`, the rate 40 stays alone.
    for dt in [1e-3, 0.01, 0.049] {
        close(first(&joined([-400.0, -100.0], ""), dt), exact([-400.0, -100.0], 0.0, dt), 1e-6);
    }
    too_coarse(&joined([-400.0, -100.0], ""), 0.051);
    // A skew damper whose terms are rounded, between points without mass.
    let skew = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 1.3 0.7 ; L = DROI 1 A B ; L2 = DROI 1 A C ;
         L3 = DROI 1 B C ; MO = MODE L MECANIQUE ELASTIQUE BARR ; M2 = MODE L2 MECANIQUE ELASTIQUE BARR ;
         M3 = MODE L3 MECANIQUE ELASTIQUE BARR ; UN = (MASS UX 1. L3) ET (MASS UY 1. L3) ;
         K = (UN * 100.) ET (BLOQ UX A) ET (BLOQ UY A) ; TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ;
         TM.RAIDEUR = K ; TM.MASSE = MASS UX 1. A ;
         TM.AMORTISSEMENT = (AMOR 3. (RIGI M2 (MATE M2 YOUN 7. SECT 1.))) ET (AMOR 1. (RIGI M3 (MATE M3 YOUN 5. SECT 1.))) ;
         CH = CHAR MECA (FORC FX 100. B) (EVOL MANU T (PROG 0. 1.E6) F (PROG 0. 1.E6)) ;";
    for dt in [1e-3, 0.1, 100.0] {
        ok(&format!("{skew} T = DYNE TM CH 2 {dt:?} ;"));
    }
}

/// `2^k - 2^(k - 61)` as two positive terms: a multiple of the prime `2^61 - 1`
/// by a power of two, which is zero modulo this prime only.
fn hidden(k: i32) -> [f64; 2] {
    [2f64.powi(k) - 2f64.powi(k - 31), 2f64.powi(k - 31) - 2f64.powi(k - 61)]
}

/// Masses add up to what they are, whatever their sum is a multiple of: here
/// `m x'' - 400 x` has the limit `0.1 sqrt(m)`.
#[test]
fn masses_never_vanish_for_their_divisors() {
    let base = |masses: &[f64]| {
        let all: Vec<String> = masses.iter().map(|m| format!("(MASS UX {m:?} B)")).collect();
        format!(
            "{BAR} {OSCILLATOR} TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ;
             TM.RAIDEUR = ((RIGI MO MA) * -1.) ET CL ; TM.MASSE = {} ;",
            all.join(" ET ")
        )
    };
    let [a, b] = hidden(0);
    for masses in
        [vec![a, b], vec![b, a], vec![a, 0.5 * b, 0.5 * b], vec![0.5 * a, 0.5 * b, 0.5 * a, 0.5 * b]]
    {
        for dt in [0.1001, 0.2, 10.0] {
            too_coarse(&base(&masses), dt);
        }
        let r = ok(&format!("{} T = DYNE TM CH 3 0.09 ; X = EXTR (T.DEPLACEMENTS. 3) UX B ;", base(&masses)));
        close(r.real("X"), scheme([1.0, 0.0, -400.0], 400.0, 0.09, 3), 1e-6);
    }
    too_coarse(&base(&hidden(-8)), 0.0063);
    ok(&format!("{} T = DYNE TM CH 1 0.0062 ;", base(&hidden(-8))));
    // Beyond the digits of any sum of floats, what is left is still a mass.
    never_stable(&base(&[1.0, 1e-20, 1e-40, -1.0, -1e-20]), 0.2);
}

/// `y'' - 2048 y' + 1e8 y = 0` grows at a rate of 1024. Its mass and its damping
/// are both zero modulo `2^61 - 1`, and a slow oscillator is joined to it.
#[test]
fn a_growing_oscillation_is_counted_whatever_its_terms_divide() {
    let [a, b] = hidden(0);
    let base = format!(
        "{BAR} C = 0. 1. ; L2 = DROI 1 A C ; M2 = MODE L2 MECANIQUE ELASTIQUE BARR ;
         L3 = DROI 1 B C ; M3 = MODE L3 MECANIQUE ELASTIQUE BARR ; MY = (MASS UY {a:?} C) ET (MASS UY {b:?} C) ;
         K = (RIGI MO (MATE MO YOUN 400. SECT 1.)) ET (RIGI M2 (MATE M2 YOUN 1.E8 SECT 1.))
             ET (RIGI M3 (MATE M3 YOUN 1. SECT 1.)) ET CL ET (BLOQ UX L2) ;
         CH = CHAR MECA (FORC FX 100. B) (EVOL MANU T (PROG 0. 1.E6) F (PROG 1. 1.)) ;
         TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ; TM.RAIDEUR = K ;
         TM.MASSE = (MASS UX 1. B) ET MY ; TM.AMORTISSEMENT = AMOR -2048. MY ;"
    );
    for dt in [2.0 / 1023.0, 0.02, 1.0] {
        too_coarse(&base, dt);
    }
    ok(&format!("{base} T = DYNE TM CH 1 {:?} ;", 2.0 / 1025.0));
}

/// Energy of a free oscillation: kept by the average acceleration scheme, lost
/// by HHT when the step is coarse.
#[test]
fn numerical_damping() {
    let energy = |scheme: &str| {
        let r = ok(&format!(
            "{BAR} MA = MATE MO YOUN 400. SECT 1. RHO 3. ; TAB = TABL ; TAB.MODELE = MO ;
             TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = CL ; TAB.DYNAMIQUE = VRAI ; {scheme}
             TAB.VITESSES = TABL ; TAB.VITESSES. 0 = MANU CHPO B 1 UX 20. ;
             TAB.TEMPS_CALCULES = PROG 0. PAS 0.1 10. ; PASAPAS TAB ;
             U = EXTR (TAB.DEPLACEMENTS. 100) UX B ; V = EXTR (TAB.VITESSES. 100) UX B ;"
        ));
        0.5 * r.real("V").powi(2) + 200.0 * r.real("U").powi(2)
    };
    close(energy(""), 200.0, 1e-6);
    assert!(energy("TAB.HHT_ALPHA = -0.1 ;") < 100.0);
    fails(
        &format!(
            "{BAR} TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO YOUN 1. SECT 1. RHO 1. ;
             TAB.BLOCAGES_MECANIQUES = CL ; TAB.DYNAMIQUE = VRAI ; TAB.NEWMARK_GAMMA = 0.4 ;
             TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;"
        ),
        ErrorKind::Value,
    );
}

/// Displacements at B after 1, 2, 3 and 1000 steps of 0.25 under a sudden force
/// of 400, on a spring of 400, for matrices given in Gibiane.
fn sudden(setup: &str) -> [f64; 4] {
    let r = ok(&format!(
        "{BAR} {OSCILLATOR} UN = MASS UX 1. B ; TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ;
         TM.RAIDEUR = K ; {setup} U = T.DEPLACEMENTS ; X1 = EXTR (U. 1) UX B ; X2 = EXTR (U. 2) UX B ;
         X3 = EXTR (U. 3) UX B ; X4 = EXTR (U. 1000) UX B ;"
    ));
    ["X1", "X2", "X3", "X4"].map(|x| r.real(x))
}

/// Without mass, the scheme multiplies the distance to the equilibrium by
/// `-(k dt - 2 c) / (k dt + 2 c)` at each step. A mass whose accelerations are
/// 1e14 times the displacements must not hide it, whether other masses cancel
/// next to it or not, on the matrices as on a mode.
#[test]
fn light_masses_keep_their_displacements() {
    for power in [-40, -60] {
        let m = 2f64.powi(power);
        for c in [0.125, 8.0, 50.0, 1e3] {
            let ratio = -(100.0 - 2.0 * c) / (100.0 + 2.0 * c);
            let expected = [1, 2, 3, 1000].map(|n| 1.0 - f64::powi(ratio, n));
            let direct = format!("TM.AMORTISSEMENT = AMOR {c:?} UN ; T = DYNE TM CH 1000 0.25 ;");
            let modal = format!(
                "M1 = TABL ; M1.FREQUENCE = {:?} ; M1.MASSE_GENERALISEE = {m:?} ;
                 M1.DEFORMEE_MODALE = MANU CHPO B 1 UX 1. ; TB = TABL ; TB.SOUSTYPE = MOT BASE_MODALE ;
                 TB.MODES = TABL ; TB.MODES. 1 = M1 ; T = DYNE TB CH 1000 0.25 (PROG {:?}) ;",
                (400.0 / m).sqrt() / (2.0 * PI),
                c / (2.0 * (400.0 * m).sqrt())
            );
            for setup in [
                format!("TM.MASSE = MASS UX {m:?} B ; {direct}"),
                format!("TM.MASSE = (MASS UX 1.E20 B) ET (MASS UX {m:?} B) ET (MASS UX -1.E20 B) ; {direct}"),
                modal,
            ] {
                for (x, y) in sudden(&setup).into_iter().zip(expected) {
                    assert!((x - y).abs() < 1e-7, "{m:E} {c} : {x} au lieu de {y}");
                }
            }
        }
    }
}

/// The HHT scheme on an undamped light mass, with `q = m v / dt` and `p = m a`:
/// both keep a limit when the mass vanishes.
#[test]
fn numerical_damping_of_a_light_mass() {
    let alpha: f64 = -0.1;
    let (beta, gamma) = (0.25 * (1.0 - alpha).powi(2), 0.5 - alpha);
    let r = ok(&format!(
        "{BAR} MA = MATE MO YOUN 400. SECT 1. RHO {:?} ; EV = EVOL MANU T (PROG 0. 10.) F (PROG 1. 1.) ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = CL ;
         TAB.DYNAMIQUE = VRAI ; TAB.HHT_ALPHA = {alpha:?} ; TAB.CHARGEMENT = CHAR MECA (FORC FX 400. B) EV ;
         TAB.TEMPS_CALCULES = PROG 0. PAS 0.25 0.75 ; PASAPAS TAB ; U = TAB.DEPLACEMENTS ;
         X1 = EXTR (U. 1) UX B ; X2 = EXTR (U. 2) UX B ; X3 = EXTR (U. 3) UX B ;",
        3.0 * 2f64.powi(-40)
    ));
    let (mut u, mut q, mut p) = (0.0, 0.0, 400.0);
    for name in ["X1", "X2", "X3"] {
        let next = -q / beta - (0.5 / beta - 1.0) * p;
        q = (1.0 - gamma / beta) * q + (1.0 - 0.5 * gamma / beta) * p;
        p = next;
        u = (400.0 - p + alpha * 400.0 * u) / ((1.0 + alpha) * 400.0);
        close(r.real(name), u, 1e-7);
    }
}

/// A pressure on `COQ2` brings the end moments of its cubic deflection: without
/// them a free edge bends and this short mesh is 30 % off.
#[test]
fn pressure_on_free_ended_shell_of_revolution_is_a_membrane_state() {
    let r = ok("OPTI DIME 2 ELEM SEG2 MODE AXIS ; A = 2. 0. ; B = 2. 1.5 ; L = DROI 10 A B ;
         MO = MODE L MECANIQUE ELASTIQUE COQ2 ; MA = MATE MO YOUN 2.E11 NU 0.3 EPAI 0.01 ;
         U = RESO ((RIGI MO MA) ET (BLOQ UZ A)) (PRES COQU MO 1.E5 (1. 0.)) ; W = EXTR U UR B ;");
    close(r.real("W"), 1e5 * 4.0 / (2e11 * 0.01), 1e-9);
}

#[test]
fn conductivities_must_be_positive() {
    let head = format!("OPTI DIME 2 ELEM QUA4 ; {SHEET}");
    for (law, values) in
        [("", "K 0."), ("", "K -1."), ("ORTHOTROPE", "K1 1. K2 -2."), ("ORTHOTROPE", "K1 0. K2 1.")]
    {
        fails(
            &format!("{head} MO = MODE S THERMIQUE {law} ; K = COND MO (MATE MO {values}) ;"),
            ErrorKind::Model,
        );
    }
}

/// Statics does not integrate the viscous term: it says so instead of answering
/// the elastic state.
#[test]
fn static_pasapas_refuses_a_damping_matrix() {
    fails(
        &format!(
            "{BAR} MA = MATE MO YOUN 1000. SECT 1. ; TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
             TAB.BLOCAGES_MECANIQUES = CL ; TAB.AMORTISSEMENT = AMOR MO (MATE MO VISQ 1. SECT 1.) ;
             TAB.TEMPS_CALCULES = PROG 1. ; PASAPAS TAB ;"
        ),
        ErrorKind::Unsupported,
    );
}

/// Material turned by 30 degrees and pulled along X:
/// `1/Ex = c^4/E1 + s^4/E2 + c^2 s^2 (1/G12 - 2 NU12/E1)`.
#[test]
fn orthotropic_laws() {
    let (c, s) = (30f64.to_radians().cos(), 30f64.to_radians().sin());
    let (e1, e2, nu, g) = (1000.0, 200.0, 0.25, 90.0);
    let shear = 1.0 / g - 2.0 * nu / e1;
    let along = c.powi(4) / e1 + s.powi(4) / e2 + c * c * s * s * shear;
    let across = c * c * s * s * (1.0 / e1 + 1.0 / e2 - 1.0 / g) - nu / e1 * (c.powi(4) + s.powi(4));
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA8 MODE PLAN CONT ; {SHEET} MO = MODE S MECANIQUE ELASTIQUE ORTHOTROPE ;
         MA = MATE MO DIRECTION ({c} {s}) PARALLELE YG1 1000. YG2 200. NU12 0.25 G12 90. ALP1 1.E-3 ALP2 0. ;
         K = (RIGI MO MA) ET (BLOQ DEPL A) ET (BLOQ UX D1) ;
         U = RESO K ((PRES MASS MO -1. L2) ET (PRES MASS MO -1. L4)) ; E = EPSI MO U ;
         EX = MAXI (EXCO EPXX E) ; EY = MAXI (EXCO EPYY E) ; SX = MINI (EXCO SMXX (SIGM MO MA U)) ;
         ET1 = EPTH MO MA (MANU CHPO S 1 T 10.) ; TX = MAXI (EXCO EPXX ET1) ; TY = MAXI (EXCO EPYY ET1) ;
         TG = MAXI (EXCO GAXY ET1) ;"
    ));
    close(r.real("EX"), along, 1e-9);
    close(r.real("EY"), across, 1e-9);
    close(r.real("SX"), 1.0, 1e-9);
    close(r.real("TX"), 1e-2 * c * c, 1e-12);
    close(r.real("TY"), 1e-2 * s * s, 1e-12);
    close(r.real("TG"), 2e-2 * s * c, 1e-12);
    let r = ok("OPTI DIME 3 ELEM CUB8 ; A = 0. 0. 0. ; B = 1. 0. 0. ; L = DROI 1 A B ;
         F1 = L TRAN 1 (0. 1. 0.) ; V = F1 VOLU 1 TRAN (0. 0. 1.) ;
         MO = MODE V MECANIQUE ELASTIQUE ORTHOTROPE ;
         MA = MATE MO YG1 100. YG2 200. YG3 400. NU12 0.1 NU23 0.2 NU13 0.05 G12 50. G23 60. G13 70. ;
         K = (RIGI MO MA) ET (BLOQ UZ F1) ET (BLOQ UX (A ET (POIN V PROC (0. 1. 0.)))) ET (BLOQ UY A) ;
         TOP = F1 PLUS (0. 0. 1.) ; ELIM 1.E-6 (V ET TOP) ;
         U = RESO K (PRES MASS MO -1. TOP) ; E = EPSI MO U ;
         EX = MINI (EXCO EPXX E) ; EY = MINI (EXCO EPYY E) ; EZ = MAXI (EXCO EPZZ E) ;");
    close(r.real("EZ"), 1.0 / 400.0, 1e-9);
    close(r.real("EX"), -0.05 / 100.0, 1e-9);
    close(r.real("EY"), -0.2 / 200.0, 1e-9);
    // Heat across a turned conductor: flux of a uniform gradient.
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 ; {SHEET} MT = MODE S THERMIQUE ORTHOTROPE ;
         MA = MATE MT DIRECTION ({c} {s}) K1 10. K2 2. ; CT = BLOQ T S ; X Y = COOR S ;
         K = (COND MT MA) ET CT ; U = RESO K (DEPI CT (NOMC T X)) ; RT = REAC CT U ;
         QX = XTY RT X (MOTS Q) (MOTS SCAL) ; QY = XTY RT Y (MOTS Q) (MOTS SCAL) ;"
    ));
    close(r.real("QX"), 2.0 * (10.0 * c * c + 2.0 * s * s), 1e-9);
    close(r.real("QY"), 2.0 * 8.0 * c * s, 1e-9);
    fails(
        "OPTI DIME 2 ELEM SEG2 ; L = DROI 1 (0. 0.) (1. 0.) ; MO = MODE L MECANIQUE ELASTIQUE ORTHOTROPE POUT ;",
        ErrorKind::Unsupported,
    );
}

#[test]
fn krylov_solvers_match_the_factorisation() {
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; {SHEET} MO = MODE S MECANIQUE ELASTIQUE ;
         MA = MATE MO YOUN 2.E5 NU 0.3 ; CL = BLOQ DEPL L4 ; RE = RELA 1. UX B - 1. UX C ;
         K = (RIGI MO MA) ET CL ; KR = K ET RE ; F = FORC (1. 2.) C ;
         UD = RESO K F ; VD = RESO KR F ; N0 = XTX (EXCO UD (MOTS UX UY)) ;
         T5 = TABL ; T5.TYPINV = 5 ; T5.RESID = 1.E-13 ; T5.NITMAX = 500 ;
         D1 = XTX (EXCO (UD - (KRES K F GRADIENT)) (MOTS UX UY)) ;
         D2 = XTX (EXCO (UD - (KRES K F GMRES)) (MOTS UX UY)) ;
         D3 = XTX (EXCO (UD - (KRES K F BICGSTAB PRECISION 1.E-13)) (MOTS UX UY)) ;
         D4 = XTX (EXCO (UD - (RESO K F ITER)) (MOTS UX UY)) ;
         D5 = XTX (EXCO (VD - (KRES KR F TYPI T5)) (MOTS UX UY)) ;
         D6 = XTX (EXCO (VD - (RESO KR F ITER)) (MOTS UX UY)) ;
         D7 = XTX (EXCO (UD - (KRES (RIGI MO MA) SOUR F CLIM (MANU CHPO L4 2 UX 0. UY 0.))) (MOTS UX UY)) ;"
    ));
    for i in 1..=7 {
        let gap = (r.real(&format!("D{i}")) / r.real("N0")).sqrt();
        assert!(gap < 1e-9, "D{i}: {gap:e}");
    }
    let head = format!(
        "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; {SHEET} MO = MODE S MECANIQUE ELASTIQUE ;
         K = RIGI MO (MATE MO YOUN 1. NU 0.3) ; F = FORC FX 1. C ; CL = BLOQ DEPL L4 ;"
    );
    fails(&format!("{head} U = KRES (K ET CL) F GRADIENT NITMAX 2 ;"), ErrorKind::Value);
    fails(&format!("{head} U = KRES (K ET CL ET (RELA UX B - UX C)) F GRADIENT ;"), ErrorKind::Value);
    fails(&format!("{head} U = KRES (K ET CL) F INCONNUE ;"), ErrorKind::Unsupported);
}

#[test]
fn invariants_and_matrix_operators() {
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; {SHEET} MO = MODE S MECANIQUE ELASTIQUE ;
         MA = MATE MO YOUN 1000. NU 0.25 RHO 3. ; CX = BLOQ UX S ; CY = BLOQ UY S ; X Y = COOR S ;
         U = RESO ((RIGI MO MA) ET CX ET CY) ((DEPI CX (NOMC UX ((3. * X) + (2. * Y)))) ET (DEPI CY (NOMC UY Y))) ;
         SG = SIGM MO MA U ; SX = MAXI (EXCO SMXX SG) ; SY = MAXI (EXCO SMYY SG) ; XY = MAXI (EXCO SMXY SG) ;
         VM = MINI (EXCO SCAL (VMIS MO SG)) ; PR = PRIN MO SG ; P1 = MINI (EXCO SI11 PR) ;
         P2 = MINI (EXCO SI22 PR) ; P3 = MAXI (EXCO SI33 PR) ;
         HO = HOOK MO MA ; H1 = MAXI (EXCO D11 HO) ; H2 = MAXI (EXCO D12 HO) ; H4 = MAXI (EXCO D44 HO) ;
         Z0 = ZERO MO CONTRAIN ; Z = MAXI ABS (EXCO SMXY Z0) ; ZV = MAXI (EXCO EPSE (ZERO MO VARINTER)) ;
         M = MASS MO MA ; ML = LUMP M ; MM = LUMP MO MA ; UN = MANU CHPO S 1 UX 1. ;
         M1 = XTY (DIAG ML) UN (MOTS UX) (MOTS UX) ; M2 = XTY (DIAG MM) UN (MOTS UX) (MOTS UX) ;
         MT = XTY (DIAG M) UN (MOTS UX) (MOTS UX) ;
         DI = DIAG (MANU CHPO B 1 UX 4.) ; V = EXTR (RESO DI (FORC FX 8. B)) UX B ;
         XX = XTX (MANU CHPO L1 2 UX 2. UY 1.) ; W = XTY (MANU CHPO B 1 UX 2.) (FORC FX 3. B) ;"
    ));
    let (sx, sy, xy) = (r.real("SX"), r.real("SY"), r.real("XY"));
    let k = 1000.0 / (1.0 - 0.0625);
    close(sx, k * 3.25, 1e-9);
    close(xy, 400.0 * 2.0, 1e-9);
    close(r.real("VM"), (sx * sx + sy * sy - sx * sy + 3.0 * xy * xy).sqrt(), 1e-12);
    let radius = (0.25 * (sx - sy).powi(2) + xy * xy).sqrt();
    close(r.real("P1"), 0.5 * (sx + sy) + radius, 1e-12);
    close(r.real("P2"), 0.5 * (sx + sy) - radius, 1e-9);
    assert!(r.real("P3").abs() < 1e-9 * sx);
    close(r.real("H1"), k, 1e-12);
    close(r.real("H2"), 0.25 * k, 1e-12);
    close(r.real("H4"), 400.0, 1e-12);
    assert_eq!((r.real("Z"), r.real("ZV")), (0.0, 0.0));
    close(r.real("M1"), 6.0, 1e-12);
    close(r.real("M2"), 6.0, 1e-12);
    close(r.real("MT"), 6.0 * 4.0 / 9.0, 1e-12);
    close(r.real("V"), 2.0, 1e-12);
    close(r.real("XX"), 25.0, 1e-12);
    close(r.real("W"), 6.0, 1e-12);
}

/// Tangent of a yielded bar: `E H / (E + H)`; it stays elastic below.
#[test]
fn tangent_stiffness() {
    let r = ok(&format!(
        "{} {RAMP} MO = MODE L MECANIQUE ELASTIQUE PLASTIQUE BARR ; TAB = TABL ; TAB.MODELE = MO ;
         MA = MATE MO YOUN 1000. SECT 2. SIGY 10. H 250. ; TAB.CARACTERISTIQUES = MA ;
         TAB.BLOCAGES_MECANIQUES = CL ; TAB.CHARGEMENT = CHAR MECA (FORC FX 40. B) EV ;
         TAB.TEMPS_CALCULES = PROG 0.25 1. ; PASAPAS TAB ; F = FORC FX 1. B ;
         K1 = KTAN MO (TAB.CONTRAINTES. 1) (TAB.VARIABLES_INTERNES. 1) MA ;
         K2 = KTAN MO (TAB.CONTRAINTES. 2) (TAB.VARIABLES_INTERNES. 2) MA ;
         U1 = EXTR (RESO (K1 ET CL) F) UX B ; U2 = EXTR (RESO (K2 ET CL) F) UX B ;",
        BAR.replace("MO = MODE L MECANIQUE ELASTIQUE BARR ;", "")
    ));
    close(r.real("U1"), 1.0 / 2000.0, 1e-9);
    close(r.real("U2"), 1.0 / 400.0, 1e-6);
}

/// `PERSO1` sees each step and may change the loads that follow.
#[test]
fn user_procedure_after_each_step() {
    let body = format!(
        "{BAR} {RAMP} TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO YOUN 1000. SECT 1. ;
         TAB.BLOCAGES_MECANIQUES = CL ; TAB.CHARGEMENT = CHAR MECA (FORC FX 10. B) EV ;
         TAB.TEMPS_CALCULES = PROG 0. 0.5 1. ; TAB.TEMPS_SAUVES = PROG 1. ; TAB.NAPPEL = 0 ;"
    );
    let r = ok(&format!(
        "DEBP PERSO1 T1*TABLE ; T1.NAPPEL = T1.NAPPEL + 1 ;
           SI ((T1.ESTIMATION.TEMPS) < 0.7) ;
             T1.CHARGEMENT = CHAR MECA (FORC FX 30. (T1.BOUT)) (T1.LOI) ; FINSI ; FINP ;
         {body} TAB.BOUT = B ; TAB.LOI = EV ; TAB.PROCEDURE_PERSO1 = VRAI ; PASAPAS TAB ;
         N = TAB.NAPPEL ; U = EXTR (TAB.DEPLACEMENTS. 1) UX B ; NT = DIME (TAB.TEMPS) ;"
    ));
    assert_eq!((r.int("N"), r.int("NT")), (2, 2));
    close(r.real("U"), 0.03, 1e-9);
    fails(&format!("{body} TAB.PROCEDURE_PERSO1 = VRAI ; PASAPAS TAB ;"), ErrorKind::Operand);
}

#[test]
fn extr_resu_reads_the_histories_of_pasapas() {
    let r = ok(&format!(
        "{BAR} {RAMP} DEBP PERSO1 T1*TABLE ; FINP ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO YOUN 1000. SECT 1. ;
         TAB.BLOCAGES_MECANIQUES = CL ; TAB.CHARGEMENT = CHAR MECA (FORC FX 10. B) EV ;
         TAB.TEMPS_CALCULES = PROG 0. 0.5 1. ; TAB.PROCEDURE_PERSO1 = VRAI ; PASAPAS TAB ;
         S = EXTR_RESU TAB ; NG = DIME (S.GRANDEURS) ;
         U = EXTR (EXTR_RESU TAB 'DEPLACEMENTS' 0.75) UX B ;"
    ));
    // Stresses, displacements and reactions; not the `ESTIMATION` of `PERSO1`.
    assert_eq!(r.int("NG"), 3);
    close(r.real("U"), 0.0075, 1e-9);
}

#[test]
fn energy_release_refuses_a_plastic_model() {
    fails(
        "OPTI DIME 2 ELEM QUA4 ; A = -1. 0. ; B = 1. 0. ; L = DROI 4 A B ; S = L TRAN 4 (0. 1.) ;
         MO = MODE S MECANIQUE ELASTIQUE PLASTIQUE PARFAIT ; MA = MATE MO YOUN 2.E5 NU 0.3 SIGY 1. ;
         U = (NOMC 'UX' (COOR S 1)) ET (NOMC 'UY' (COOR S 2)) ;
         J = G_THETA MO MA U (0. 0.) 0.2 0.7 'SYME' ;",
        ErrorKind::Model,
    );
}

#[test]
fn misuse_of_analyses_is_reported() {
    let head = format!(
        "{BAR} {RAMP} F = FORC FX 1. B ; TAB = TABL ; TAB.MODELE = MO ;
         TAB.CARACTERISTIQUES = MATE MO YOUN 1. SECT 1. ; TAB.BLOCAGES_MECANIQUES = CL ;"
    );
    fails(&format!("{head} PASAPAS TAB ;"), ErrorKind::Operand);
    let ready = format!("{head} TAB.TEMPS_CALCULES = PROG 0. 1. ;");
    fails(&format!("{ready} TAB.CHARGEMENT = CHAR PRESS F EV ; PASAPAS TAB ;"), ErrorKind::Unsupported);
    fails(&format!("{ready} TAB.TEMPS_CALCULES = PROG 0. 1. 0.5 ; PASAPAS TAB ;"), ErrorKind::Value);
    fails(
        &format!("{ready} TAB.CHARGEMENT = CHAR F EV ; PASAPAS TAB ; PASAPAS TAB ;"),
        ErrorKind::Unsupported,
    );
    fails(&format!("{ready} TAB.DYNAMIQUE = 1 ; PASAPAS TAB ;"), ErrorKind::Operand);
    // Softening, a curve that contradicts YOUN, two hardenings.
    for law in ["SIGY 1. H -1.", "TRAC (EVOL MANU E (PROG 0. 1.) S (PROG 0. 2.))", "SIGY 1. TRAC EV"] {
        fails(
            &format!(
                "{BAR} {RAMP} MO = MODE L MECANIQUE ELASTIQUE PLASTIQUE BARR ; TAB = TABL ; TAB.MODELE = MO ;
                 TAB.CARACTERISTIQUES = MATE MO YOUN 1. SECT 1. {law} ; TAB.BLOCAGES_MECANIQUES = CL ;
                 TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;"
            ),
            ErrorKind::Model,
        );
    }
}

/// `values` in several orders, as matrices joined by `ET`.
fn orders(values: &[f64], matrix: impl Fn(f64) -> String) -> Vec<String> {
    let mut all = Vec::new();
    for turn in 0..values.len() {
        let mut turned = values.to_vec();
        turned.rotate_left(turn);
        for reversed in [false, true] {
            if reversed {
                turned.reverse();
            }
            all.push(turned.iter().map(|&v| format!("({})", matrix(v))).collect::<Vec<_>>().join(" ET "));
        }
    }
    all
}

/// Terms that cancel leave their exact sum, in any order: the check and the
/// scheme both take `m`, `c` and `k`, whatever `f64` sums would give. The load
/// may act on another part, which tells nothing about the growth.
#[test]
fn terms_that_cancel_leave_their_exact_sum() {
    let big = 2f64.powi(56);
    let far = 2f64.powi(59);
    let base = format!(
        "{BAR} {OSCILLATOR} RU = RIGI MO (MATE MO YOUN 1. SECT 1.) ; UN = MASS UX 1. B ; TM = TABL ;
         C = 0. 1. ; L2 = DROI 1 A C ; M2 = MODE L2 MECANIQUE ELASTIQUE BARR ;
         K2 = (RIGI M2 (MATE M2 YOUN 100. SECT 1.)) ET (BLOQ UX L2) ; CH2 = CHAR MECA (FORC FY 100. C) EV ;
         TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ;"
    );
    let one = [big, 9.0, -big, -8.0, -2f64.powi(-61)];
    let eight = [far, 72.0, -far, -64.0, -2f64.powi(-58)];
    let (push, pull) = ([1e20, -400.0, -1e20], [1e20, 400.0, -1e20]);
    // Growth rates 16, of an oscillation, and `sqrt(416) - 4`, then no growth.
    let real = 416f64.sqrt() - 4.0;
    for (masses, dampings, springs, [m, c, k], rate) in [
        (&one[..], &[-32.0][..], &[400.0][..], [1.0, -32.0, 400.0], 16.0),
        (&[1.0], &eight, &[-400.0], [1.0, 8.0, -400.0], real),
        (&one, &eight, &push, [1.0, 8.0, -400.0], real),
        (&one, &eight, &[400.0], [1.0, 8.0, 400.0], 0.0),
        (&one, &[0.0], &pull, [1.0, 0.0, 400.0], 0.0),
    ] {
        let masses = orders(masses, |v| format!("MASS UX {v:?} B"));
        let dampings = orders(dampings, |v| format!("AMOR {v:?} UN"));
        let springs = orders(springs, |v| format!("RU * {v:?}"));
        for turn in 0..10 {
            let of = |all: &[String]| all[turn % all.len()].clone();
            let alone = format!(
                "{base} TM.MASSE = {} ; TM.AMORTISSEMENT = {} ; TM.RAIDEUR = {} ET CL ;",
                of(&masses),
                of(&dampings),
                of(&springs)
            );
            let beside = format!(
                "{alone} CH = CH2 ; TM.MASSE = TM.MASSE ET (MASS UY 1. C) ; TM.RAIDEUR = TM.RAIDEUR ET K2 ;"
            );
            let steps = if rate > 0.0 { [0.1, 1.0, 1.99].map(|x| x / rate) } else { [0.01, 0.25, 100.0] };
            for dt in steps {
                let r = ok(&format!("{alone} T = DYNE TM CH 1 {dt:?} ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;"));
                close(r.real("X"), 800.0 / (4.0 * m / (dt * dt) + 2.0 * c / dt + k), 1e-6);
                ok(&format!("{beside} T = DYNE TM CH 3 {dt:?} ;"));
            }
            for dt in [2.01 / rate, 0.25, 10.0].into_iter().filter(|_| rate > 0.0) {
                too_coarse(&alone, dt);
                too_coarse(&beside, dt);
            }
        }
    }
}

/// Elements that cancel on a skew bar, next to others, leave the coupling of the
/// directions and of the points as it is without them.
#[test]
fn cancelled_elements_leave_the_others_as_they_are() {
    let base =
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 1.3 0.7 ; L1 = DROI 1 A B ; L2 = DROI 1 A C ;
         L3 = DROI 1 B C ; M1 = MODE L1 MECANIQUE ELASTIQUE BARR ; M2 = MODE L2 MECANIQUE ELASTIQUE BARR ;
         M3 = MODE L3 MECANIQUE ELASTIQUE BARR ; UN = (MASS UX 1. L3) ET (MASS UY 1. L3) ;
         K = (RIGI M1 (MATE M1 YOUN 100. SECT 1.)) ET (RIGI M2 (MATE M2 YOUN 70. SECT 1.))
             ET (BLOQ UX A) ET (BLOQ UY A) ;
         K3 = RIGI M3 (MATE M3 YOUN 50. SECT 1.) ; TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ;
         CH = CHAR MECA (FORC FX 100. B) (EVOL MANU T (PROG 0. 1.E6) F (PROG 1. 1.)) ;";
    let run = |more: &str| {
        let r = ok(&format!(
            "{base} TM.RAIDEUR = K ET K3 {more} ; TM.MASSE = UN {more} ; TM.AMORTISSEMENT = K3 {more} ;
             T = DYNE TM CH 5 0.1 ; U = T.DEPLACEMENTS. 5 ;
             X1 = EXTR U UX B ; X2 = EXTR U UY B ; X3 = EXTR U UX C ; X4 = EXTR U UY C ;"
        ));
        ["X1", "X2", "X3", "X4"].map(|x| r.real(x))
    };
    let expected = run("");
    let found = run("ET (K3 * 1.E20) ET (UN * 1.E22) ET (K3 * -1.E20) ET (UN * -1.E22)");
    for (x, y) in found.into_iter().zip(expected) {
        assert!(y.abs() > 1e-3);
        close(x, y, 1e-7);
    }
}

/// Spring of 400 at B, with the matrices of `setup`, under a sudden force of 400.
fn written(setup: &str) -> String {
    format!(
        "{BAR} {OSCILLATOR} UN = MASS UX 1. B ; RU = RIGI MO (MATE MO YOUN 1. SECT 1.) ; R = (1.E32 + 1.) ** 0.5 ;
         A16 = 1.E16 ; B16 = -9999999999999997. ; TM = TABL ; TM.SOUSTYPE = MOT RAIDEUR_ET_MASSE ;
         TM.RAIDEUR = K ; TM.MASSE = UN ; {setup}"
    )
}

/// Terms written in Gibiane, in several orders, each put in `matrix` for `@`.
fn sums(terms: &[&str], matrix: &str) -> Vec<String> {
    let ranks: Vec<f64> = (0..terms.len()).map(|i| i as f64).collect();
    orders(&ranks, |i| matrix.replace('@', &format!("({})", terms[i as usize])))
}

/// Displacement after one step of 0.25.
fn first_step([m, c, k]: [f64; 3]) -> f64 {
    800.0 / (64.0 * m + 8.0 * c + k)
}

/// `1e16 - 9999999999999997` is 3, for the check of the step as for the scheme, in
/// any order and unit and through any operator: it was 4, the doubles of both.
#[test]
fn written_terms_cancel_with_all_their_digits() {
    let three: [&[&str]; 9] = [
        &["1.E16", "-9999999999999997."],
        &["A16", "B16"],
        &["1.E13 * 1000.", "-9.999999999999997E15"],
        &["10. ** 16", "B16", "0.1 * 3.", "-0.3"],
        &["1.E22", "-9999999999999999999997."],
        &["1.E30", "5.E29", "-1.499999999999999999999999999997E30"],
        &["1.E300", "3.", "-1.E300"],
        // One computed number, taken away as often as it is given.
        &["R", "3.", "R * -1."],
        &["R / 4.", "R / 4.", "3.", "R / -2."],
    ];
    let forms = [
        ("TM.MASSE", "(MASS UX @ B)", [3.0, 0.0, 400.0]),
        ("TM.MASSE", "(UN * @)", [3.0, 0.0, 400.0]),
        // A bar whose lumped mass is half of the whole one at each end.
        ("TM.MASSE", "(LUMP (MASS MO (MATE MO RHO @ SECT 2.)))", [3.0, 0.0, 400.0]),
        ("TM.AMORTISSEMENT", "(AMOR @ UN)", [1.0, 3.0, 400.0]),
        ("TM.AMORTISSEMENT", "(AMOR MO (MATE MO VISQ @ SECT 1.))", [1.0, 3.0, 400.0]),
        ("TM.RAIDEUR", "(RIGI UX @ B)", [1.0, 0.0, 403.0]),
        ("TM.RAIDEUR", "(RIGI MO (MATE MO YOUN @ SECT 1.))", [1.0, 0.0, 403.0]),
    ];
    for (name, matrix, expected) in forms {
        let own = if name == "TM.RAIDEUR" { "K ET " } else { "" };
        for terms in three {
            for sum in sums(terms, matrix) {
                let r = ok(&written(&format!(
                    "{name} = {own}{sum} ; T = DYNE TM CH 1 0.25 ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;"
                )));
                close(r.real("X"), first_step(expected), 1e-12);
            }
        }
    }
    // The neighbours of the lost digit, and the same data in other units.
    for (last, m) in [("9", 1.0), ("8", 2.0), ("7", 3.0), ("5", 5.0)] {
        for unit in [-30, -16, 0, 7, 30] {
            let k = 10f64.powi(unit);
            for mass in sums(
                &[&format!("1.E{}", 16 + unit), &format!("-999999999999999{last}.E{unit}")],
                "(MASS UX @ B)",
            ) {
                let r = ok(&written(&format!(
                    "TM.MASSE = {mass} ; TM.RAIDEUR = (RIGI MO (MATE MO YOUN {:E} SECT 1.)) ET CL ;
                     CH = CHAR MECA (FORC FX {:E} B) EV ;
                     T = DYNE TM CH 1 0.25 ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;",
                    400.0 * k,
                    400.0 * k
                )));
                close(r.real("X"), first_step([m, 0.0, 400.0]), 1e-12);
            }
        }
    }
}

/// `3 x'' = 400 x` has the limit `0.1 sqrt(3)`, `4 x''` had `0.2`.
#[test]
fn written_terms_decide_which_steps_are_stable() {
    for mass in sums(&["1.E16", "-9999999999999997."], "(MASS UX @ B)") {
        for spring in sums(&["1.E19", "-10000000000000000400."], "(RIGI MO (MATE MO YOUN @ SECT 1.))") {
            let base = written(&format!("TM.MASSE = {mass} ; TM.RAIDEUR = {spring} ET CL ;"));
            for dt in [0.1733, 0.19, 0.25] {
                too_coarse(&base, dt);
            }
            let r = ok(&format!("{base} T = DYNE TM CH 3 0.17 ; X = EXTR (T.DEPLACEMENTS. 3) UX B ;"));
            close(r.real("X"), scheme([3.0, 0.0, -400.0], 400.0, 0.17, 3), 1e-9);
        }
    }
    // Less than nothing by one digit, or nothing at all.
    for mass in sums(&["1.E16", "-10000000000000001."], "(MASS UX @ B)") {
        let e = fails(&written(&format!("TM.MASSE = {mass} ; T = DYNE TM CH 1 0.25 ;")), ErrorKind::Value);
        assert!(e.message.contains("n'est pas positive"), "{e}");
    }
    let zero = |mass: &str| {
        let (report, _) = listing(&written(&format!("TM.MASSE = {mass} ; T = DYNE TM CH 1 0.25 ;")));
        report.error.expect("a loaded unknown without mass").message
    };
    for terms in [&["0.1", "0.2", "-0.3"][..], &["1.E16", "-1.E16"], &["R", "R * -1."]] {
        for mass in sums(terms, "(MASS UX @ B)") {
            assert_eq!(zero(&mass), zero("(MASS UX 0. B)"), "{mass}");
        }
    }
}

/// Where the round-off of computed terms decides on what is left, `DYNE` says so.
#[test]
fn terms_lost_in_round_off_are_refused() {
    let refused = |setup: &str| {
        let e = fails(&written(&format!("{setup} T = DYNE TM CH 1 0.25 ;")), ErrorKind::Value);
        assert!(e.message.contains("ne se distingue pas de l'arrondi"), "{setup}: {e}");
    };
    let forty = "10000000000000000000000000000000000000003.";
    for terms in [["R", "B16"], ["1. / 3. * 3.E16", "B16"], [forty, "-1.E40"]] {
        for sum in sums(&terms, "(MASS UX @ B)") {
            refused(&format!("TM.MASSE = {sum} ;"));
            refused(&format!("TM.MASSE = {sum} ET (MASS UX 1. B) ;"));
        }
        for sum in sums(&terms, "(RIGI UX @ B)") {
            refused(&format!("TM.RAIDEUR = {sum} ET K ;"));
        }
        for sum in sums(&terms, "(AMOR @ UN)") {
            refused(&format!("TM.AMORTISSEMENT = {sum} ;"));
        }
    }
    // The matrix of a bar is computed. Its other end is held, by a stop or not.
    let bar = "(RIGI MO (MATE MO YOUN 1.E16 SECT 1.)) ET (RIGI UX B16 B)";
    refused(&format!("TM.RAIDEUR = {bar} ET CL ;"));
    refused(&format!("TM.RAIDEUR = {bar} ET (BLOQ UX MAXI A) ET (BLOQ UY L) ;"));
}

/// An exact square root is a datum, under `SQRT` as under `** 0.5`.
#[test]
fn exact_roots_cancel_under_sqrt_and_power() {
    // Each root leaves 1e-6 of `64 m + k`, and each neighbour, which has a
    // round-off, is refused.
    for (square, neighbour, rest) in [
        ("1.E14", "(1.E14 + 1.)", "-10000064."),
        ("100000020000001.", "100000020000002.", "-10000065."),
        ("4.E16", "(4.E16 + 1.)", "-200000064."),
    ] {
        for (root, other) in [
            (format!("{square} ** 0.5"), format!("{neighbour} ** 0.5")),
            (format!("SQRT {square}"), format!("SQRT {neighbour}")),
        ] {
            nearly_free(&[&root, rest, "1.E-6"], 1e-6, 1e-7);
            let program = written(&format!(
                "TM.RAIDEUR = CL ET (RIGI UX ({other}) B) ET (RIGI UX {rest} B) ET (RIGI UX 1.E-6 B) ;
                 T = DYNE TM CH 1 0.25 ;"
            ));
            let e = fails(&program, ErrorKind::Value);
            assert!(e.message.contains("ne se distingue pas de l'arrondi"), "{other}: {e}");
        }
    }
    for root in ["0.000100000020000001 ** 0.5", "SQRT 0.000100000020000001"] {
        nearly_free(&[root, "-64.010000001", "1.E-6"], 1e-6, 1e-7);
    }
    let r = ok("Z = SQRT 0. ; N = SQRT 16 ; L = SQRT (PROG 4. 9.) ; T = EXTR L 2 ;");
    assert_eq!((r.real("Z"), r.real("N"), r.real("T")), (0.0, 4.0, 3.0));
    for negative in ["SQRT -1.E14", "SQRT -4", "-4. ** 0.5"] {
        fails(&format!("X = {negative} ;"), ErrorKind::Arithmetic);
    }
}

/// As for `VIBR`, copies of one computation cancel, and equal doubles of two do not.
#[test]
fn equal_doubles_of_different_computations_are_refused() {
    let near = "(1.0000000000000002 ** 0.5)";
    for (terms, known) in [
        (["(2. ** 0.5)", "-1. * (SQRT 2.)", "3."], true),
        (["(1. / 3.)", "-20. / 60.", "3."], true),
        ([near, "-1. * (1. ** 0.5)", "1.E-12"], false),
        (["(1.E32 + 1.) ** 0.5", "-1. * ((1.E32 + 2.) ** 0.5)", "3."], false),
    ] {
        for matrix in ["(MASS UX @ B)", "(LUMP (MASS MO (MATE MO RHO @ SECT 2.)))"] {
            for mass in sums(&terms, matrix) {
                let program = written(&format!(
                    "TM.MASSE = {mass} ; T = DYNE TM CH 1 0.25 ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;"
                ));
                if known {
                    close(ok(&program).real("X"), first_step([3.0, 0.0, 400.0]), 1e-12);
                } else {
                    let e = fails(&program, ErrorKind::Value);
                    assert!(e.message.contains("ne se distingue pas de l'arrondi"), "{mass}: {e}");
                }
            }
        }
    }
    // Their difference has a double of zero, but is no missing mass; nor is an error without bound small.
    for mass in [&format!("{near} - (1. ** 0.5)"), "4. + (-2. ** (27. ** (1. / 3.)))", "1.E-1001"] {
        let program = written(&format!("TM.MASSE = (MASS UX ({mass}) B) ; T = DYNE TM CH 1 0.25 ;"));
        let e = fails(&program, ErrorKind::Value);
        assert!(e.message.contains("une masse ne se distingue pas de l'arrondi"), "{mass}: {e}");
    }
}

/// Points that share a matrix with one where terms cancel keep their own.
#[test]
fn a_cancelled_point_leaves_the_others_of_its_matrix() {
    for root in ["1.", "(2. ** 0.5)"] {
        let program = |mass: &str| {
            written(&format!(
                "C = 2. 0. ; TM.RAIDEUR = K ET (RIGI UX 100. C) ; TM.MASSE = {mass} ;
                 CH = CHAR MECA ((FORC FX 400. B) ET (FORC FX 400. C)) EV ; T = DYNE TM CH 1 0.25 ;
                 X = EXTR (T.DEPLACEMENTS. 1) UX B ; Y = EXTR (T.DEPLACEMENTS. 1) UX C ;"
            ))
        };
        let m = if root == "1." { 1.0 } else { 2f64.sqrt() };
        for mass in orders(&[0.0, 1.0], |i| {
            [format!("(MASS UX (5. * {root}) (B ET C))"), format!("(MASS UX (-2. * {root}) B)")][i as usize]
                .clone()
        }) {
            let r = ok(&program(&mass));
            close(r.real("X"), first_step([3.0 * m, 0.0, 400.0]), 1e-12);
            close(r.real("Y"), first_step([5.0 * m, 0.0, 100.0]), 1e-12);
        }
    }
}

/// Computed numbers stay the doubles that they are.
#[test]
fn computed_terms_keep_their_doubles() {
    for (mass, m) in [
        ("(MASS UX (2. ** 0.5) B)", 2f64.sqrt()),
        ("(MASS UX (1. / 3.) B) ET (MASS UX 1. B)", 1.0 / 3.0 + 1.0),
        ("(MASS UX (2. ** 0.5) B) ET (MASS UX -1. B)", 2f64.sqrt() - 1.0),
        ("(MASS UX R B)", 1e16),
    ] {
        let read = |mass: &str| {
            ok(&written(&format!(
                "TM.MASSE = {mass} ; T = DYNE TM CH 1 0.25 ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;"
            )))
            .real("X")
        };
        assert_eq!(read(mass), read(&format!("(MASS UX {m:?} B)")), "{mass}");
        close(read(mass), first_step([m, 0.0, 400.0]), 1e-12);
    }
    // Opposite bars in series leave nothing at the point between them, but for
    // the round-off of their matrices: the mass there is far larger.
    let r = ok(&written(
        "C = 2. 0. ; L2 = DROI 1 B C ; M2 = MODE L2 MECANIQUE ELASTIQUE BARR ;
         TM.RAIDEUR = K ET (RIGI M2 (MATE M2 YOUN -400. SECT 1.)) ET (BLOQ UX C) ET (BLOQ UY L2) ;
         T = DYNE TM CH 1 0.25 ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;",
    ));
    close(r.real("X"), 800.0 / 64.0, 1e-12);
}

/// One step of a mass of 1 whose stiffness, added to 64, leaves `left`.
fn nearly_free(terms: &[&str], left: f64, tolerance: f64) {
    for sum in sums(terms, "(RIGI UX @ B)") {
        let r = ok(&written(&format!(
            "TM.RAIDEUR = CL ET {sum} ; T = DYNE TM CH 1 0.25 ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;"
        )));
        close(r.real("X") * left / 800.0, 1.0, tolerance);
    }
}

/// The step solves `64 M + K`: written and computed terms cancel in it together.
#[test]
fn written_and_computed_terms_cancel_together() {
    // `1.E14 ** 0.5` has no round-off. Its sum with `-10000064.` is not a rounded one.
    nearly_free(&["1.E14 ** 0.5", "-10000064.", "1.E-6"], 1e-6, 1e-7);
    nearly_free(&["1.E14 ** 0.5", "-10000063.999999"], 1e-6, 1e-7);
    nearly_free(&["-1. * (1.E14 ** 0.5)", "9999936.", "1.E-6"], 1e-6, 1e-7);
    nearly_free(&["1.E14 ** 0.5", "4.E14 ** 0.5", "-30000064.", "1.E-6"], 1e-6, 1e-7);
    // A computed number stays its double, and the written ones keep their digits.
    let root = 1e7 * 2f64.sqrt();
    let left = (root - 14142135.0) - 0.52373;
    nearly_free(&["1.E7 * (2. ** 0.5)", "-14142200.", "0.47627"], left, 1e-12);
    nearly_free(&["-1.E7 * (2. ** 0.5)", "14142072.", "-0.27627"], 0.72373 - (root - 14142135.0), 1e-12);
    let twice = 2.0 * (root - 14142135.0) - 0.14746;
    nearly_free(&["1.E7 * (2. ** 0.5)", "1.E7 * (2. ** 0.5)", "-28284335.", "0.85254"], twice, 1e-12);
}

/// What rounding may change is compared with what `64 M + 8 C + K` leaves, and
/// neither with `K` nor with `M`: the limit is a millionth of it.
#[test]
fn a_step_that_rounding_decides_is_refused() {
    let steps = |setup: &str| {
        let program =
            written(&format!("{setup} T = DYNE TM CH 1 0.25 ; X = EXTR (T.DEPLACEMENTS. 1) UX B ;"));
        let (report, _) = listing(&program);
        report.error.map(|e| {
            assert!(e.message.contains("la matrice d'un pas ne se distingue pas"), "{setup}: {e}");
        })
    };
    let spring = |k: &str| format!("TM.RAIDEUR = CL ET (RIGI UX ({k}) B) ;");
    // The error of a computed 64 is taken as 1.2e-13: enough above 1.2e-7.
    for (square, accepted) in
        [("4095.999999872", false), ("4095.9999872", false), ("4095.99998", true), ("4095.9999", true)]
    {
        assert_eq!(steps(&spring(&format!("-1. * ({square} ** 0.5)"))).is_none(), accepted, "{square}");
    }
    // A written one is only rounded to its double.
    for (k, accepted) in [("-63.999999999", false), ("-63.9999999", true), ("-63.999999", true)] {
        assert_eq!(steps(&spring(k)).is_none(), accepted, "{k}");
    }
    // With a damping, and with a mass, as the computed part.
    let root = "(1.E7 * (2. ** 0.5))";
    for (rest, accepted) in [("-14142199.6237", false), ("-14142199.5", true)] {
        let k = format!("(RIGI UX {root} B) ET (RIGI UX ({rest}) B)");
        assert_eq!(steps(&format!("TM.RAIDEUR = CL ET {k} ;")).is_none(), accepted, "{rest}");
    }
    let damped = |c: &str| format!("TM.RAIDEUR = CL ; TM.AMORTISSEMENT = AMOR ({c}) UN ;");
    assert!(steps(&damped("-1. * (63.9999999999 ** 0.5)")).is_some());
    assert!(steps(&damped("-1. * (63.99 ** 0.5)")).is_none());
    // Large terms that leave as much as the round-off asks for.
    let base = |k: &str| format!("TM.RAIDEUR = CL ET (RIGI UX (1.E7 * (2. ** 0.5)) B) ET (RIGI UX {k} B) ;");
    assert!(steps(&base("-14142000.")).is_none());
}
