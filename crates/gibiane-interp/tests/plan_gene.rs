//! Generalized plane strain, against beam theory on a rectangular section.
//! `corpus/plan-gene` holds the wider set of exact cases and refusals.

mod common;

use common::{Scalars, close, fails, ok};
use gibiane_core::ErrorKind;

/// Section `[1, 3] x [2, 3]`, support point `(-1, 4)`, `2 n x n` elements.
fn section(kind: &str, n: usize) -> String {
    format!(
        "OPTI DIME 2 ELEM {kind} MODE PLAN GENE ;
         A = 1. 2. ; B = 3. 2. ; C = 3. 3. ; D = 1. 3. ; PG = -1. 4. ;
         DAB = DROI {m} A B ; DBC = DROI {n} B C ; DCD = DROI {m} C D ; DDA = DROI {n} D A ;
         S = DALL DAB DBC DCD DDA PLAN ;
         MO = MODE S MECANIQUE ELASTIQUE DPGE PG ;
         MA = MATE MO YOUN 200. NU 0.3 ALPH 1.E-3 ;
         CL = (BLOQ UX UY A) ET (BLOQ UY B) ; K = (RIGI MO MA) ET CL ;",
        m = 2 * n
    )
}

const LOADS: &str = "F = (FORC FZ 10. PG) ET (MOME MX 2. MY -4. PG) ; U = RESO K F ;
    UZ = EXTR U 'UZ' PG ; RX = EXTR U RX PG ; RY = EXTR U RY PG ; ";

/// With `A = 2`, `Ix = 1/6`, `Iy = 2/3` and the centroid at `(3, -1.5)` from the
/// support point: `Mx = 2 + 15 = 17` and `My = -4 + 30 = 26` about the centroid.
fn expected() -> [f64; 3] {
    let (rx, ry) = (17.0 * 6.0 / 200.0, 26.0 * 1.5 / 200.0);
    [10.0 / 400.0 + 1.5 * rx + 3.0 * ry, rx, ry]
}

#[test]
fn an_offset_support_point_carries_the_force_and_both_moments() {
    for kind in ["TRI6", "QUA8"] {
        let r = ok(&(section(kind, 2)
            + LOADS
            + "SI = SIGM MO MA U ; IN = MAXI (ABS (EXCO SI SMXX)) ;
               BS = BSIG MO SI ; FZ = EXTR BS FZ PG ; MX = EXTR BS MX PG ; MY = EXTR BS MY PG ;"));
        for (name, value) in ["UZ", "RX", "RY"].into_iter().zip(expected()) {
            close(r.real(name), value, 1e-11);
        }
        for (name, value) in [("FZ", 10.0), ("MX", 2.0), ("MY", -4.0)] {
            close(r.real(name), value, 1e-10);
        }
        assert!(r.real("IN") < 1e-10);
    }
}

#[test]
fn linear_elements_converge_in_bending() {
    for kind in ["TRI3", "QUA4"] {
        let error = |n| {
            let r = ok(&(section(kind, n) + LOADS));
            let e = |(name, value): (_, f64)| (r.real(name) / value - 1.0).abs();
            ["UZ", "RX", "RY"].into_iter().zip(expected()).map(e).fold(0.0, f64::max)
        };
        let (coarse, fine) = (error(4), error(8));
        // At least the second order.
        assert!(fine < 0.02 && coarse / fine > 3.5, "{kind} {coarse} {fine}");
    }
}

/// Two `TRI3` over the whole section, with the support point at its centroid.
fn two_triangles() -> String {
    section("TRI3", 1).replace("DROI 2", "DROI 1").replace("PG = -1. 4.", "PG = 2. 2.5")
}

#[test]
fn two_triangles_hold_both_curvatures() {
    let r = ok(&(two_triangles()
        + "U = RESO K (FORC FZ 10. PG) ; UZ = EXTR U 'UZ' PG ; RX = EXTR U RX PG ; RY = EXTR U RY PG ;"));
    close(r.real("UZ"), 10.0 / 400.0, 1e-13);
    assert!(r.real("RX").abs() < 1e-13 && r.real("RY").abs() < 1e-13);
}

#[test]
fn two_triangles_integrate_an_imposed_curvature() {
    let r = ok(&(two_triangles().replace("NU 0.3", "NU 0.")
        + "CZ = BLOQ UZ RY PG ; CX = BLOQ RX PG ; U = RESO (K ET CZ ET CX) (DEPI CX 1.E-3) ;
           R = REAC (CZ ET CX) U ; FZ = EXTR R FZ PG ; MX = EXTR R MX PG ; MY = EXTR R MY PG ;"));
    // `E k Ix`, with `Ix = 1/6` about the centroid.
    close(r.real("MX"), 1.0 / 30.0, 1e-13);
    assert!(r.real("FZ").abs() < 1e-13 && r.real("MY").abs() < 1e-13);
}

/// `PASAPAS` of the two triangles with isotropic hardening, `SIGY` 1 and `H` 20.
fn yielding(load: &str, held: &str) -> String {
    two_triangles()
        .replace("ELASTIQUE DPGE", "ELASTIQUE PLASTIQUE ISOTROPE DPGE")
        .replace("ALPH 1.E-3 ;", "SIGY 1. H 20. ;")
        + &format!(
            "CL = CL {held} ; EV = EVOL MANU T (PROG 0. 1.) F (PROG 0. 1.) ;
         TAB = TABL ; TAB . 'MODELE' = MO ; TAB . 'CARACTERISTIQUES' = MA ;
         TAB . 'BLOCAGES_MECANIQUES' = CL ; TAB . 'CHARGEMENT' = CHAR 'MECA' ({load}) EV ;
         TAB . 'TEMPS_CALCULES' = PROG 1. ; TAB . 'PRECISION' = 1.E-10 ; PASAPAS TAB ;
         U = TAB . 'DEPLACEMENTS' . 1 ; SI = TAB . 'CONTRAINTES' . 1 ; UZ = EXTR U 'UZ' PG ;"
        )
}

#[test]
fn two_triangles_yield_under_an_axial_force() {
    let r = ok(&yielding("FORC FZ 4. PG", "ET (BLOQ RX RY PG)"));
    // A stress of 2 leaves a plastic strain of 0.05.
    close(r.real("UZ"), 2.0 / 200.0 + 0.05, 1e-9);
}

#[test]
fn two_triangles_yield_in_bending() {
    let r = ok(&(yielding("(FORC FZ 1. PG) ET (MOME MX 0.45 MY 0. PG)", "")
        + "BS = BSIG MO SI ; AFZ = EXTR BS FZ PG ; AMX = EXTR BS MX PG ; AMY = EXTR BS MY PG ;
           TOP = MAXI (EXCO SI SMZZ) ; RX = EXTR U RX PG ;
           V = RESO K ((FORC FZ 1. PG) ET (MOME MX 0.45 MY 0. PG)) ; ELASTIC = EXTR V 'RX' PG ;"));
    close(r.real("AFZ"), 1.0, 1e-9);
    close(r.real("AMX"), 0.45, 1e-9);
    assert!(r.real("AMY").abs() < 1e-9);
    // Past yield at the top, so the section turns further than the elastic one.
    assert!(r.real("TOP") > 1.0 && r.real("RX") > 1.01 * r.real("ELASTIC"));
}

#[test]
fn a_held_section_is_plane_strain() {
    for kind in ["TRI3", "QUA4", "TRI6", "QUA8"] {
        let r = ok(&(section(kind, 2)
            + "P = FORC FX 3. FY -1. C ; CP = BLOQ UZ RX RY PG ; U = RESO (K ET CP) P ; SI = SIGM MO MA U ;
               OPTI MODE PLAN DEFO ; MD = MODE S MECANIQUE ; V = RESO ((RIGI MD MA) ET CL) P ;
               DX = MAXI (ABS ((EXCO U UX) - (EXCO V UX))) ;
               DS = MAXI (ABS (SI - (CHAN 'STRESSES' MO (SIGM MD MA V)))) ;
               R = REAC CP U ; FZ = EXTR R FZ PG ; SZ = INTG MO SI SMZZ ;"));
        assert_eq!(r.real("DX"), 0.0, "{kind}");
        // A `TRI3` carries three points here and one in `PLAN DEFO`: rounding
        // of the temperature at them.
        let bound = if kind == "TRI3" { 1e-14 } else { 0.0 };
        assert!(r.real("DS") <= bound, "{kind} {}", r.real("DS"));
        close(r.real("FZ"), r.real("SZ"), 1e-10);
    }
}

#[test]
fn free_expansion_has_no_stress() {
    let r = ok(&(section("QUA8", 1)
        + "T = NOMC T (5. + (3. * (COOR 1 S)) - (2. * (COOR 2 S))) ; TH = THET MO MA T ;
           U = RESO K (BSIG MO TH) ; UZ = EXTR U 'UZ' PG ; RX = EXTR U RX PG ; RY = EXTR U RY PG ;
           S0 = MAXI (ABS ((SIGM MO MA U) - TH)) ;"));
    // T(-1, 4) = -6, dT/dx = 3 and dT/dy = -2.
    for (name, value) in [("UZ", -6e-3), ("RX", -2e-3), ("RY", -3e-3)] {
        close(r.real(name), value, 1e-10);
    }
    assert!(r.real("S0") < 1e-11);
}

#[test]
fn an_archive_keeps_the_support_point() {
    let path = std::env::temp_dir().join(format!("gibiane-plan-gene-{}.sauv", std::process::id()));
    let r = ok(&(section("QUA8", 1)
        + LOADS
        + &format!(
            "OPTI MODE PLAN GENE PG ; CF = OPTI CONF ; OPTI SAUV '{0}' ; SAUV ;
             MO = 0 ; K = 0 ; PG = 0 ; CF = 0 ; OPTI MODE PLAN DEFO ; OPTI REST '{0}' ; REST ;
             D1 = MAXI (ABS ((RESO K F) - U)) ; OPTI CONF CF ; M2 = MODE S MECANIQUE ;
             D2 = MAXI (ABS ((SIGM M2 MA U) - (SIGM MO MA U))) ; Z = EXTR U 'UZ' PG ;",
            path.display()
        )));
    std::fs::remove_file(&path).unwrap();
    assert_eq!((r.real("D1"), r.real("D2")), (0.0, 0.0));
    assert_eq!(r.real("Z"), r.real("UZ"));
}

#[test]
fn what_the_mode_does_not_cover_is_refused() {
    use ErrorKind::{Model, Operand, Unsupported};
    let after = |lines: &str, kind| fails(&(section("QUA4", 1) + LOADS + lines), kind).message;
    assert!(after("M = MODE S MECANIQUE ;", Model).contains("point support"));
    assert!(after("OPTI MODE PLAN DEFO ; M = MODE S MECANIQUE DPGE PG ;", Model).contains("PLANDEFO"));
    after("M = MODE S MECANIQUE DPGE PG DPGE PG ;", Operand);
    after("M = MODE DAB MECANIQUE BARR DPGE PG ;", Unsupported);
    after("M = MODE S MECANIQUE ELASTIQUE ENDOMMAGEMENT MAZARS DPGE PG ;", Unsupported);
    after("M = MASS MO (MA ET (MATE MO RHO 1.)) ;", Unsupported);
    after("G = KSIG MO (SIGM MO MA U) ;", Unsupported);
    after("C = BLOQ ROTA PG ;", Operand);
    // The three unknowns exist at the support point only.
    after("V = RESO K (FORC FZ 1. A) ;", Operand);
}
