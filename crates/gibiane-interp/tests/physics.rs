//! Whole programs compared with closed-form solutions. The expected values are
//! computed here from the formulas, never read back from the engine.

mod common;

use common::*;
use gibiane_core::ErrorKind;

const REFINEMENTS: [usize; 4] = [1, 4, 16, 64];

fn bar(n: usize, dim: usize, (l, a, e, f): (f64, f64, f64, f64), tail: &str) -> String {
    let (tip, origin, cross) = if dim == 3 {
        (format!("{l:E} 0. 0."), "0. 0. 0.", "BLOQ UY UZ LIG")
    } else {
        (format!("{l:E} 0."), "0. 0.", "BLOQ UY LIG")
    };
    format!(
        "OPTI DIME {dim} ELEM SEG2 ; P1 = {origin} ; P2 = {tip} ; LIG = DROI {n} P1 P2 ;
         MO = MODE LIG MECANIQUE ELASTIQUE ISOTROPE BARR ; MA = MATE MO YOUN {e:E} NU 0.3 SECT {a:E} ;
         CL = BLOQ UX P1 ; KT = (RIGI MO MA) ET CL ET ({cross}) ;
         U = RESO KT (FORC FX {f:E} P2) ; UT = EXTR U UX P2 ;
         RX = EXTR (REAC CL U) FX P1 ; S = SIGM MO MA U ; SMAX = MAXI S ; SMIN = MINI S ; {tail}"
    )
}

#[test]
fn axial_bar() {
    for case in [(2.0, 0.01, 210e9, 1e4), (0.35, 2.5e-4, 70e9, -820.0)] {
        let (l, a, e, f) = case;
        for n in REFINEMENTS {
            for dim in [2, 3] {
                let r = ok(&bar(n, dim, case, ""));
                close(r.real("UT"), f * l / (e * a), 1e-11);
                close(r.real("RX"), -f, 1e-11);
                close(r.real("SMAX"), f, 1e-10);
                close(r.real("SMIN"), f, 1e-10);
            }
        }
    }
}

/// `f` is applied along Y, or along Z when `axis` is `Z`.
fn beam(n: usize, dim: usize, (l, e, iy, iz, f): (f64, f64, f64, f64, f64), axis: &str) -> String {
    let (origin, tip, section) = if dim == 3 {
        ("0. 0. 0.", format!("{l:E} 0. 0."), format!("INRY {iy:E} INRZ {iz:E} TORS 1.E-5 VECT (0. 1. 0.)"))
    } else {
        ("0. 0.", format!("{l:E} 0."), format!("INRZ {iz:E}"))
    };
    let turn = if axis == "Y" { "Z" } else { "Y" };
    format!(
        "OPTI DIME {dim} ELEM SEG2 ; P1 = {origin} ; P2 = {tip} ; LIG = DROI {n} P1 P2 ;
         MO = MODE LIG MECANIQUE ELASTIQUE POUT ; MA = MATE MO YOUN {e:E} NU 0.3 SECT 0.01 {section} ;
         CL = BLOQ DEPL ROTA P1 ; U = RESO ((RIGI MO MA) ET CL) (FORC F{axis} {f:E} P2) ;
         WT = EXTR U U{axis} P2 ; TT = EXTR U R{turn} P2 ; R = REAC CL U ;
         RF = EXTR R F{axis} P1 ; RM = EXTR R M{turn} P1 ; S = SIGM MO MA U ;
         MR = MAXI S ABS AVEC (MOTS MOM{turn}) ; MT = EXTR S MOM{turn} 1 {n} 2 ;"
    )
}

#[test]
fn euler_bernoulli_cantilever() {
    for case in [(2.0, 210e9, 8e-6, 8e-6, 1e3), (1.2, 70e9, 3e-6, 5e-7, -450.0)] {
        let (l, e, iy, iz, f) = case;
        for n in REFINEMENTS {
            for (dim, axis, inertia, sign) in [(2, "Y", iz, 1.0), (3, "Y", iz, 1.0), (3, "Z", iy, -1.0)] {
                let r = ok(&beam(n, dim, case, axis));
                // Round-off grows with the fourth power of the refinement.
                let tolerance = 1e-8;
                close(r.real("WT"), f * l.powi(3) / (3.0 * e * inertia), tolerance);
                close(r.real("TT"), sign * f * l * l / (2.0 * e * inertia), tolerance);
                close(r.real("RF"), -f, tolerance);
                close(r.real("RM"), -sign * f * l, tolerance);
                close(r.real("MR"), (f * l).abs(), tolerance);
                assert!(r.real("MT").abs() < 1e-6 * (f * l).abs(), "free end moment");
            }
        }
    }
}

#[test]
fn torsion_and_inclined_beam() {
    let (e, nu, tors, l) = (2e11, 0.3, 1.6e-5, 1.5);
    let r = ok(&format!(
        "OPTI DIME 3 ELEM SEG2 ; P1 = 0. 0. 0. ; P2 = 0.9 0. 1.2 ; L = DROI 5 P1 P2 ;
         MO = MODE L MECANIQUE ELASTIQUE POUT ;
         MA = (MATE MO YOUN {e:E} NU {nu}) ET (CARA MO SECT 1.E-2 INRY 8.E-6 INRZ 8.E-6 TORS {tors:E}) ;
         CL = BLOQ DEPL ROTA P1 ; K = (RIGI MO MA) ET CL ;
         U V = RESO K (MOME (60. 0. 80.) P2) (FORC (0. 500. 0.) P2) ;
         RX = EXTR U RX P2 ; RZ = EXTR U RZ P2 ; MT = MAXI (EXCO (SIGM MO MA U) MOMX) ;
         W = EXTR V UY P2 ;"
    ));
    let twist = 100.0 * l * 2.0 * (1.0 + nu) / (e * tors);
    close(r.real("RX"), 0.6 * twist, 1e-9);
    close(r.real("RZ"), 0.8 * twist, 1e-9);
    close(r.real("MT"), 100.0, 1e-9);
    close(r.real("W"), 500.0 * l.powi(3) / (3.0 * e * 8e-6), 1e-9);
}

fn wall(n: usize, elem: &str, (l, k, t0, t1): (f64, f64, f64, f64)) -> String {
    format!(
        "OPTI DIME 2 ELEM {elem} ; A = 0. 0. ; B = {l:E} 0. ; BAS = DROI {n} A B ; S = BAS TRAN 1 (0. 0.1) ;
         MO = MODE S THERMIQUE ISOTROPE ; MA = MATE MO 'K' {k:E} ;
         B0 = BLOQ 'T' (COTE 4 S) ; B1 = BLOQ 'T' (COTE 2 S) ;
         TE = RESO ((COND MO MA) ET B0 ET B1) ((DEPI B0 {t0:E}) ET (DEPI B1 {t1:E})) ;
         TX = EXCO TE 'T' ; X = COOR 1 S ; EC = TX - (X * ({slope:E})) - {t0:E} ; EMAX = MAXI EC ABS ;
         G = GRAD MO TE ; GX = MAXI (EXCO G 'T,X') ; GN = MINI (EXCO G 'T,X') ; GY = MAXI (EXCO G 'T,Y') ABS ;
         Q0 = MAXI (RESU (EXCO (REAC B0 TE) 'Q')) ; QS = MAXI (EXCO (SIGM MO MA TE) 'QX') ;",
        slope = (t1 - t0) / l
    )
}

#[test]
fn steady_conduction_between_two_temperatures() {
    for case in [(1.0, 10.0, 300.0, 400.0), (0.25, 205.0, 350.0, 290.0)] {
        let (l, k, t0, t1) = case;
        for n in REFINEMENTS {
            for elem in ["QUA4", "TRI3", "QUA8", "TRI6"] {
                let r = ok(&wall(n, elem, case));
                let slope = (t1 - t0) / l;
                assert!(r.real("EMAX") < 1e-9 * t0, "{elem} {n}: {}", r.real("EMAX"));
                close(r.real("GX"), slope, 1e-9);
                close(r.real("GN"), slope, 1e-9);
                assert!(r.real("GY") < 1e-7 * slope.abs());
                close(r.real("QS"), -k * slope, 1e-9);
                // Power entering at x = 0 through a section of 0.1 by 1.
                close(r.real("Q0"), -k * slope * 0.1, 1e-9);
            }
        }
    }
}

#[test]
fn conduction_along_a_line_with_flux_and_source() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 0.6 0.8 ; L = DROI 7 A B ;
         MO = MODE L THERMIQUE ; MA = MATE MO K 4. SECT 0.5 ; BL = BLOQ T A ;
         TE = RESO ((COND MO MA) ET BL) ((DEPI BL 20.) ET (SOUR MO 100. L MA) ET (FORC 'Q' 3. B)) ;
         TB = EXTR TE T B ; QA = EXTR (REAC BL TE) Q A ;");
    // -k T'' = q with T(0) = 20 and k S T'(1) = 3.
    close(r.real("TB"), 20.0 + 100.0 / (2.0 * 4.0) + 3.0 / (4.0 * 0.5), 1e-12);
    close(r.real("QA"), -53.0, 1e-12);
    let r = ok("OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; S = (DROI 3 A B) TRAN 2 (0. 0.5) ;
         MO = MODE S THERMIQUE ; MA = MATE MO K 2. ; BL = BLOQ T (COTE 4 S) ;
         TE = RESO ((COND MO MA) ET BL) ((DEPI BL 10.) ET (FLUX MO 6. (COTE 2 S))) ; TB = EXTR TE T B ;");
    close(r.real("TB"), 13.0, 1e-12);
}

#[test]
fn imposed_field_follows_coordinates() {
    let r = ok("OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; S = (DROI 4 A B) TRAN 4 (0. 1.) ;
         MO = MODE S THERMIQUE ; C = CONT S ; BL = BLOQ T C ;
         F = NOMC T (3. * (COOR 1 C) + (COOR 2 C)) ;
         TE = RESO ((COND MO (MATE MO K 1.)) ET BL) (DEPI BL F) ;
         TC = EXTR TE T (POIN S PROC (0.5 0.5)) ;");
    close(r.real("TC"), 2.0, 1e-12);
}

#[test]
fn plane_tension_with_free_contraction() {
    for (mode, sxx, eyy, szz) in [
        ("CONT", 2e11 * 1e-3, -0.3e-3, 0.0),
        ("DEFO", 2e11 * 1e-3 / 0.91, -0.3e-3 / 0.7, 0.3 * 2e11 * 1e-3 / 0.91),
    ] {
        for elem in ["TRI3", "QUA4", "TRI6", "QUA8"] {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM {elem} MODE PLAN {mode} ; A = 0. 0. ; B = 2. 0. ; S = (DROI 4 A B) TRAN 2 (0. 1.) ;
                 MO = MODE S MECANIQUE ELASTIQUE ISOTROPE ; MA = MATE MO YOUN 2.E11 NU 0.3 ;
                 C1 = BLOQ UX (COTE 4 S) ; C2 = BLOQ UX (COTE 2 S) ; C3 = BLOQ UY (COTE 1 S) ;
                 U = RESO ((RIGI MO MA) ET C1 ET C2 ET C3) (DEPI C2 2.E-3) ; SG = SIGM MO MA U ;
                 SX = MAXI (EXCO SG SMXX) ; SN = MINI (EXCO SG SMXX) ; SZ = MAXI (EXCO SG SMZZ) ABS ;
                 V = EXTR U UY (POIN S PROC (2. 1.)) ; F = MAXI (EXCO (RESU (REAC C2 U)) FX) ;
                 E = MINI (EXCO (EPSI MO U) EPYY) ;"
            ));
            close(r.real("SX"), sxx, 1e-9);
            close(r.real("SN"), sxx, 1e-9);
            close(r.real("V"), eyy, 1e-9);
            close(r.real("E"), eyy, 1e-9);
            close(r.real("F"), sxx, 1e-9);
            assert!((r.real("SZ") - szz).abs() < 1e-6 * sxx, "{elem} {mode}");
        }
    }
}

#[test]
fn solid_block_under_tension() {
    let r = ok("OPTI DIME 3 ELEM CUB8 ; A = 0. 0. 0. ; B = 1. 0. 0. ;
         S = (DROI 2 A B) TRAN 2 (0. 1. 0.) ; V = S VOLU 3 TRAN (0. 0. 2.) ;
         MO = MODE V MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 100. NU 0.25 ;
         H = POIN V PLAN (0. 0. 2.) (1. 0. 2.) (0. 1. 2.) 1.E-6 ;
         CZ = BLOQ UZ S ; CH = BLOQ UZ H ; CX = BLOQ UX (0. 0. 0.) ;
         CX = BLOQ UX A ; CY = BLOQ UY A ; CR = BLOQ UY B ;
         U = RESO ((RIGI MO MA) ET CZ ET CH ET CX ET CY ET CR) (DEPI CH 0.02) ;
         SZ = MAXI (EXCO (SIGM MO MA U) SMZZ) ; F = MAXI (EXCO (RESU (REAC CH U)) FZ) ;
         UX = EXTR U UX B ;");
    close(r.real("SZ"), 1.0, 1e-9);
    close(r.real("F"), 1.0, 1e-9);
    close(r.real("UX"), -0.0025, 1e-9);
}

#[test]
fn two_materials_in_series() {
    let r =
        ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 3. 0. ; L1 = DROI 2 A B ; L2 = DROI 3 B C ;
         M1 = MODE L1 MECANIQUE ELASTIQUE BARR ; M2 = MODE L2 MECANIQUE ELASTIQUE BARR ; MO = M1 ET M2 ;
         MA = (MATE M1 YOUN 100. SECT 1.) ET (MATE M2 YOUN 50. SECT 2.) ;
         K = (RIGI MO MA) ET (BLOQ UX A) ET (BLOQ UY (L1 ET L2)) ;
         U = RESO K (FORC (10. 0.) C) ; UC = EXTR U UX C ;");
    close(r.real("UC"), 10.0 / 100.0 + 10.0 * 2.0 / 100.0, 1e-12);
}

#[test]
fn unusable_systems_are_refused() {
    let head = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 4 A B ;
        MO = MODE L MECANIQUE ELASTIQUE POUT ; MA = MATE MO YOUN 1.E9 NU 0.3 SECT 1. INRZ 1. ; K = RIGI MO MA ;
        F = FORC FY 1. B ;";
    let e = fails(&format!("{head}\nU = RESO K F ;"), ErrorKind::SingularMatrix);
    assert_eq!((e.operator.as_deref(), e.line), (Some("RESO"), Some(4)));
    // A hinge leaves the rotation free.
    fails(&format!("{head} U = RESO (K ET (BLOQ DEPL A)) F ;"), ErrorKind::SingularMatrix);
    // Two different values on the same unknown.
    fails(
        &format!("{head} C = BLOQ DEPL ROTA A ; D1 = BLOQ UX A ; U = RESO (K ET C ET D1) (DEPI D1 1.) ;"),
        ErrorKind::IncompatibleConstraints,
    );
    fails(&format!("{head} C = BLOQ DEPL ROTA A ; U = RESO (K ET C) (FORC FZ 1. B) ;"), ErrorKind::Operand);
    fails(&format!("{head} X = MATE MO YOUN 1. BIDO 2. ;"), ErrorKind::Model);
    fails(&format!("{head} X = RIGI MO (MATE MO YOUN 1.) ;"), ErrorKind::Model);
    fails(&format!("{head} X = COND MO MA ;"), ErrorKind::Model);
    fails(&format!("{head} X = MODE L MECANIQUE ELASTIQUE PLASTIQUE POUT ;"), ErrorKind::Unsupported);
    fails(&format!("{head} X = BLOQ RADI UX A ;"), ErrorKind::Unsupported);
    fails(&format!("{head} X = RESO F F ;"), ErrorKind::Operand);
}

/// The same support stated twice, as one object or as two, reacts once.
#[test]
fn duplicate_blockings_do_not_double_reactions() {
    let bar = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; L = DROI 4 A B ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 210.E9 NU 0.3 SECT 0.01 ;
         C1 = BLOQ UX A ; C3 = BLOQ UX A ;
         K = (RIGI MO MA) ET (BLOQ UY L) ;";
    for (blocked, imposed) in
        [("C1 ET C1", "C1"), ("C1 ET C3", "C1 ET C3"), ("C3 ET C1 ET C3 ET C1", "C1 ET C3")]
    {
        let r = ok(&format!(
            "{bar} CL = {blocked} ; F = FORC FX 1.E4 B ; U = RESO (K ET CL) F ;
             RX = EXTR (REAC CL U) FX A ; RK = EXTR (REAC (K ET CL) U) FX A ; UB = EXTR U UX B ;
             V = RESO (K ET CL) (DEPI ({imposed}) 1.E-3) ; VA = EXTR V UX A ;
             W = RESO (K ET CL) (DEPI CL 1.E-3) ; WA = EXTR W UX A ;"
        ));
        close(r.real("RX"), -1e4, 1e-12);
        close(r.real("RK"), -1e4, 1e-12);
        close(r.real("UB"), 1e4 * 2.0 / (210e9 * 0.01), 1e-11);
        close(r.real("VA"), 1e-3, 1e-12);
        close(r.real("WA"), 1e-3, 1e-12);
    }
    // A node named several times inside one BLOQ is blocked once.
    let r = ok("OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 2. ; L = DROI 4 A B ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; C1 = BLOQ UX UX DEPL (A ET A ET A) ;
         U = RESO ((RIGI MO (MATE MO YOUN 1.E9 SECT 1.)) ET C1) (FORC FX 1.E4 B) ;
         RX = EXTR (REAC C1 U) FX A ;");
    close(r.real("RX"), -1e4, 1e-12);
    let e = fails(
        &format!("{bar} U = RESO (K ET C1 ET C3) ((DEPI C1 1.E-3) ET (DEPI C3 2.E-3)) ;"),
        ErrorKind::IncompatibleConstraints,
    );
    assert_eq!(e.operator.as_deref(), Some("RESO"));
}

/// Conductivity, source and flux scale together, so the temperature does not
/// depend on the thickness while the power does.
#[test]
fn thermal_loads_follow_the_thickness() {
    for (section, thickness) in [("", 1.0), ("EPAI 2.", 2.0), ("DIM3 2.", 2.0)] {
        for elem in ["TRI3", "QUA4", "TRI6", "QUA8"] {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM {elem} ; A = 0. 0. ; B = 1. 0. ; S = (DROI 4 A B) TRAN 2 (0. 0.5) ;
                 MO = MODE S THERMIQUE ; MA = MATE MO K 1. {section} ; BL = BLOQ T (COTE 4 S) ;
                 K = (COND MO MA) ET BL ; Q = SOUR MO 4. S MA ; F = FLUX MO 3. (COTE 2 S) MA ;
                 QT = MAXI (RESU Q) ; FT = MAXI (RESU F) ;
                 TQ = EXTR (RESO K Q) T B ; TF = EXTR (RESO K F) T B ;"
            ));
            close(r.real("QT"), 4.0 * 0.5 * thickness, 1e-12);
            close(r.real("FT"), 3.0 * 0.5 * thickness, 1e-12);
            // TRI3 cannot follow the parabola exactly at a corner.
            close(r.real("TQ"), 4.0 / 2.0, if elem == "TRI3" { 0.02 } else { 1e-11 });
            close(r.real("TF"), 3.0, 1e-11);
        }
    }
    // Material and section may come as two fields; each edge takes the
    // thickness of its own element.
    let r = ok("OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; C = 2. 0. ;
         S1 = (DROI 2 A B) TRAN 1 (0. 1.) ; S2 = (DROI 2 B C) TRAN 1 (0. 1.) ;
         M1 = MODE S1 THERMIQUE ; M2 = MODE S2 THERMIQUE ; MO = M1 ET M2 ; MA = MATE MO K 1. ;
         E1 = (CARA M1 EPAI 2.) ET (CARA M2 EPAI 5.) ;
         QT = MAXI (RESU (SOUR MO 1. (S1 ET S2) MA E1)) ;
         FT = MAXI (RESU (FLUX MO 1. ((COTE 1 S1) ET (COTE 1 S2)) MA E1)) ;");
    close(r.real("QT"), 7.0, 1e-12);
    close(r.real("FT"), 7.0, 1e-12);
}

#[test]
fn plane_stress_strain_includes_the_free_thickness() {
    let patch = |mode: &str, operands: &str| {
        ok(&format!(
            "OPTI DIME 2 ELEM QUA4 MODE PLAN {mode} ; A = 0. 0. ; B = 1. 0. ; S = (DROI 2 A B) TRAN 2 (0. 1.) ;
             MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 210.E9 NU 0.3 ;
             CL = (BLOQ UX (COTE 4 S)) ET (BLOQ UY A) ; D2 = COTE 2 S ;
             F = MANU 'CHPO' D2 'FX' (PROG 5.E3 1.E4 5.E3) 'NATURE' 'DISCRET' ;
             U = RESO ((RIGI MO MA) ET CL) F ; E = EPSI {operands} ;
             ZX = MAXI (EXCO E EPZZ) ; ZN = MINI (EXCO E EPZZ) ; XX = MAXI (EXCO E EPXX) ;"
        ))
    };
    for operands in ["MO U MA", "MO MA U", "'LINE' MO U MA"] {
        let r = patch("CONT", operands);
        // -nu * sigma / E with sigma = 2e4.
        close(r.real("ZX"), -0.3 * 2e4 / 210e9, 1e-10);
        close(r.real("ZX"), -2.857142857e-8, 1e-9);
        close(r.real("ZN"), r.real("ZX"), 1e-10);
        close(r.real("XX"), 2e4 / 210e9, 1e-10);
        assert!(r.warnings.is_empty());
    }
    // Without a material Cast3M documents 0; the run says so.
    let r = patch("CONT", "MO U");
    assert_eq!((r.real("ZX"), r.real("ZN")), (0.0, 0.0));
    assert!(r.warnings.iter().any(|w| w.contains("EPZZ")));
    for operands in ["MO U", "MO U MA"] {
        let r = patch("DEFO", operands);
        assert_eq!((r.real("ZX"), r.real("ZN")), (0.0, 0.0));
        assert!(r.warnings.is_empty());
    }
}

#[test]
fn solid_elements_under_traction_and_conduction() {
    let (e, nu, d) = (2.1e11, 0.3, 3e-3);
    for elem in SOLIDS {
        let r = ok(&format!(
            "{} VK = EXTR (ELEM V TYPE) 1 ; MO = MODE V MECANIQUE ELASTIQUE ISOTROPE ;
             MA = MATE MO YOUN {e:E} NU {nu} ALPH 1.E-5 RHO 10. ; K = RIGI MO MA ;
             C0 = BLOQ UZ S ; CH = BLOQ UZ H ; CX = BLOQ UX FX ; CY = BLOQ UY FY ;
             U = RESO (K ET C0 ET CH ET CX ET CY) (DEPI CH {d:E}) ; SG = SIGM MO MA U ;
             SZ = MAXI (EXCO SG SMZZ) ; SN = MINI (EXCO SG SMZZ) ; SO = MAXI SG ABS SANS (MOTS SMZZ) ;
             UX = EXTR U UX B ; FH = MAXI (EXCO (RESU (REAC CH U)) FZ) ;
             FB = BSIG MO SG ; FD = EXCO (REAC (C0 ET CH ET CX ET CY) U) FZ FZ ;
             EQ = MAXI ((EXCO FB FZ FZ) - FD) ABS ;
             MT = 'MASS' MO MA ;
             TB = VIBR SIMULTANE 0. 7 K MT ; F6 = TB . MODES . 6 . FREQUENCE ; F7 = TB . MODES . 7 . FREQUENCE ;
             G1 = TB . MODES . 1 . NUMERO_MODE ;
             TH = EPTH MO MA (MANU CHPO V 'T' 50.) 20. ; UT = RESO (K ET C0 ET CX ET CY) (BSIG MO (ELAS MO TH MA)) ;
             UE = EXTR UT 'UX' B ; UZ = MAXI (EXCO UT UZ) ; S0 = MAXI ((SIGM MO MA UT) - (ELAS MO TH MA)) ABS ;
             MT2 = MODE V THERMIQUE ; MK = MATE MT2 'K' 15. RHO 4. C 2.5 ; B0 = BLOQ 'T' S ; B1 = BLOQ 'T' H ;
             TE = RESO ((COND MT2 MK) ET B0 ET B1) ((DEPI B0 300.) ET (DEPI B1 390.)) ;
             ZC = COOR 3 V ; ER = MAXI ((EXCO TE T) - (30. * ZC) - 300.) ABS ;
             QZ = MAXI (EXCO (SIGM MT2 MK TE) QZ) ; Q0 = MAXI (EXCO (RESU (REAC B0 TE)) Q) ;
             FQ = MAXI (EXCO (RESU (FLUX MT2 7. S)) Q) ; SQ = MAXI (EXCO (RESU (SOUR MT2 5. V)) Q) ;",
            block(elem)
        ));
        assert_eq!(r.word("VK"), elem);
        let szz = e * d / 3.0;
        close(r.real("SZ"), szz, 1e-10);
        close(r.real("SN"), szz, 1e-10);
        assert!(r.real("SO") < 1e-9 * szz, "{elem} {}", r.real("SO"));
        close(r.real("UX"), -nu * d / 3.0, 1e-10);
        close(r.real("FH"), szz * 2.0, 1e-10);
        assert!(r.real("EQ") < 1e-9 * szz, "{elem}: internal forces balance the supports");
        // Six rigid modes, then flexible ones.
        assert_eq!(r.int("G1"), 1);
        assert!(r.real("F6").abs() < 1e-3 * r.real("F7"), "{elem} {} {}", r.real("F6"), r.real("F7"));
        close(r.real("UE"), 1e-5 * 30.0, 1e-10);
        close(r.real("UZ"), 1e-5 * 30.0 * 3.0, 1e-10);
        assert!(r.real("S0") < 1e-9 * e * 3e-4, "{elem}");
        assert!(r.real("ER") < 1e-9);
        close(r.real("QZ"), -15.0 * 30.0, 1e-10);
        close(r.real("Q0"), -15.0 * 30.0 * 2.0, 1e-10);
        close(r.real("FQ"), 7.0 * 2.0, 1e-12);
        close(r.real("SQ"), 5.0 * 6.0, 1e-12);
    }
}

/// A cantilever strip in pure bending: quadratic elements hold the exact
/// solution `sxx = -E y / R`, whatever the slenderness.
#[test]
fn quadratic_elements_in_pure_bending() {
    let (e, nu, l, h, curvature) = (7e10, 0.33, 4.0, 0.5, 1e-3);
    for elem in ["QUA8", "TRI6"] {
        for (mode, modulus, ratio) in [("CONT", e, nu), ("DEFO", e / (1.0 - nu * nu), nu / (1.0 - nu))] {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM {elem} MODE PLAN {mode} ; A = 0. (-0.25) ; B = {l} (-0.25) ;
                 S = (DROI 3 A B) TRAN 1 (0. {h}) ; MO = MODE S MECANIQUE ELASTIQUE ;
                 MA = MATE MO YOUN {e:E} NU {nu} ; CO = CONT S ; X = COOR 1 CO ; Y = COOR 2 CO ;
                 UI = (NOMC UX (X * Y * ({:E}))) + (NOMC UY ((X * X * {:E}) + (Y * Y * {:E}))) ;
                 C1 = BLOQ UX UY CO ; U = RESO ((RIGI MO MA) ET C1) (DEPI C1 UI) ; SG = SIGM MO MA U ;
                 YG = CHAN CHAM (COOR 2 S) MO RIGIDITE ; SX = EXCO SG SMXX SCAL ;
                 ER = MAXI (SX + (YG * {:E})) ABS ; EY = MAXI (EXCO SG SMYY) ABS ; EXY = MAXI (EXCO SG SMXY) ABS ;
                 RX = REAC C1 U ; FT = MAXI (EXCO (RESU (EXCO RX FX FX)) FX) ABS ;
                 SN = CHAN CHPO MO SX ; TOP = EXTR SN SCAL (POIN S PROC ({l} 0.25)) ;",
                -curvature,
                curvature / 2.0,
                ratio * curvature / 2.0,
                modulus * curvature,
            ));
            let top = modulus * curvature * h / 2.0;
            for name in ["ER", "EY", "EXY"] {
                assert!(r.real(name) < 1e-9 * top, "{elem} {mode} {name}: {}", r.real(name));
            }
            assert!(r.real("FT") < 1e-8 * top);
            close(r.real("TOP"), -top, 1e-9);
        }
    }
    // Loaded cantilever against beam theory with shear: 1 % on a slender strip.
    for elem in ["QUA8", "TRI6"] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM {elem} MODE PLAN CONT ; A = 0. 0. ; B = 10. 0. ; S = (DROI 10 A B) TRAN 1 (0. 1.) ;
             MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 1.E6 NU 0. ; CL = BLOQ DEPL (COTE 4 S) ;
             U = RESO ((RIGI MO MA) ET CL) (FORC FY 1. (POIN S PROC (10. 0.5))) ;
             V = EXTR U UY (POIN S PROC (10. 0.)) ; RY = MAXI (EXCO (RESU (REAC CL U)) FY) ;"
        ));
        let (inertia, shear) = (1.0 / 12.0, 1e6 / 2.0 * 5.0 / 6.0);
        close(r.real("V"), 1000.0 / (3.0 * 1e6 * inertia) + 10.0 / shear, 1e-2);
        close(r.real("RY"), -1.0, 1e-9);
    }
}

/// Thick cylinder under internal pressure in plane strain (Lamé), and the
/// logarithmic temperature between its two faces.
#[test]
fn axisymmetric_thick_cylinder() {
    let (a, b, h, e, nu, p) = (1.0f64, 2.0f64, 0.1, 2e11, 0.3, 1e8);
    let c = p * a * a / (b * b - a * a);
    for (elem, n, tolerance) in
        [("QUA4", 80, 1e-3), ("TRI3", 80, 2e-2), ("QUA8", 20, 1e-5), ("TRI6", 20, 2e-4)]
    {
        // Consistent shares of the pressure along the height, at r = a.
        let load = if n == 20 {
            "(FORC FR (F / 3.) (A ET D)) ET (FORC FR (2. * F / 3.) (POIN S PROC (1. 0.05)))"
        } else {
            "FORC FR F (A ET D)"
        };
        let r = ok(&format!(
            "OPTI DIME 2 ELEM {elem} MODE AXIS ; A = {a} 0. ; B = {b} 0. ; S = (DROI {n} A B) TRAN 1 (0. {h}) ;
             D = POIN S PROC ({a} {h}) ; MO = MODE S MECANIQUE ELASTIQUE ISOTROPE ;
             MA = MATE MO YOUN {e:E} NU {nu} ALPH 1.E-5 RHO 100. ; F = 2. * PI * {a} * {h} * {p:E} ;
             CZ = BLOQ UZ S ; K = RIGI MO MA ; U = RESO (K ET CZ) ({load}) ;
             UA = EXTR U UR A ; UB = EXTR U UR B ; SG = SIGM MO MA U ;
             RG = CHAN CHAM (COOR 1 S) MO RIGIDITE ; R2 = {b2:E} / (RG * RG) ;
             ET1 = MAXI ((EXCO SG SMTT SCAL) - (({c:E}) * (R2 + 1.))) ABS ;
             ER1 = MAXI ((EXCO SG SMRR SCAL) - (({c:E}) * (1. - R2))) ABS ;
             EZ1 = MAXI ((EXCO SG SMZZ SCAL) - {szz:E}) ABS ; ERZ = MAXI (EXCO SG SMRZ) ABS ;
             EPT = MAXI (EXCO (EPSI MO U) EPTT) ; FB = MAXI (EXCO (RESU (BSIG MO SG)) FR) ; F0 = F ;
             TH = EPTH MO MA (MANU CHPO S 'T' 100.) ;
             UT = RESO (K ET (BLOQ UZ (COTE 1 S))) (BSIG MO (ELAS MO TH MA)) ; TB = EXTR UT UR B ;
             MT = MODE S THERMIQUE ; KT = MATE MT 'K' 3. RHO 100. C 2. ; B1 = BLOQ 'T' (COTE 4 S) ; B2 = BLOQ 'T' (COTE 2 S) ;
             TE = RESO ((COND MT KT) ET B1 ET B2) ((DEPI B1 100.) ET (DEPI B2 20.)) ;
             TM = EXTR TE T (POIN S PROC (1.5 0.)) ; QT = MAXI (EXCO (RESU (REAC B1 TE)) Q) ;
             FL = MAXI (EXCO (RESU (FLUX MT 7. (COTE 2 S))) Q) ; SO = MAXI (EXCO (RESU (SOUR MT 5. S)) Q) ;",
            b2 = b * b,
            szz = 2.0 * nu * c,
        ));
        let u = |r: f64| (1.0 + nu) / e * c * ((1.0 - 2.0 * nu) * r + b * b / r);
        close(r.real("UA"), u(a), tolerance);
        close(r.real("UB"), u(b), tolerance);
        // Stresses lose one order: first for linear elements, second for others.
        let coarse = if n == 80 { 0.03 } else { 5e-3 };
        for name in ["ET1", "ER1", "EZ1", "ERZ"] {
            assert!(r.real(name) < coarse * p, "{elem} {name}: {}", r.real(name) / p);
        }
        close(r.real("EPT"), u(a) / a, 0.03);
        close(r.real("TB"), 1e-3 * b, 1e-9);
        let pi = std::f64::consts::PI;
        close(r.real("TM"), 100.0 - 80.0 * 1.5f64.ln() / 2f64.ln(), tolerance);
        close(r.real("QT"), 2.0 * pi * h * 3.0 * 80.0 / 2f64.ln(), tolerance);
        close(r.real("FL"), 7.0 * 2.0 * pi * b * h, 1e-12);
        close(r.real("SO"), 5.0 * pi * (b * b - a * a) * h, 1e-12);
    }
}

/// The mass matrix carries `RHO` times the volume in every direction, and the
/// capacity `RHO C` times the volume.
#[test]
fn total_mass_and_heat_capacity() {
    let check = |head: &str, element: &str, names: &str, volume: f64, wanted: f64| {
        // The inertia force of a unit acceleration comes out of the reactions
        // of a system whose matrix is the mass itself.
        let r = ok(&format!(
            "{head} MM = {element} ; BL = BLOQ {names} G ; U = RESO (MM ET BL ET BO) (DEPI BL 1.) ;
             R = RESU (REAC BL U) ; M1 = MAXI (EXCO R (EXTR (EXTR R COMP) 1)) ;"
        ));
        close(r.real("M1"), wanted * volume, 1e-12);
    };
    let solid = "MO = MODE G MECANIQUE ELASTIQUE ; MA = MATE MO RHO 7.8";
    let heat = "MO = MODE G THERMIQUE ; MA = MATE MO RHO 7.8 C 2.";
    for elem in ["TRI3", "QUA4", "TRI6", "QUA8"] {
        for (mode, section, depth) in [
            ("PLAN CONT", "EPAI 0.2", 0.2),
            ("PLAN DEFO", "", 1.0),
            ("AXIS", "", 2.0 * std::f64::consts::PI * 1.5),
        ] {
            let head = format!(
                "OPTI DIME 2 ELEM {elem} MODE {mode} ; A = 1. 0. ; B = 2. 0.1 ; G = (DROI 3 A B) TRAN 2 (0. 0.5) ;"
            );
            let (first, other) = if mode == "AXIS" { ("UR", "UZ") } else { ("UX", "UY") };
            check(
                &format!("{head} {solid} {section} ; BO = BLOQ {other} G ;"),
                "'MASS' MO MA",
                first,
                0.5 * depth,
                7.8,
            );
            let section = if mode == "AXIS" { "" } else { section };
            let depth = if mode == "PLAN DEFO" { 1.0 } else { depth };
            check(
                &format!("{head} {heat} {section} ; BO = BLOQ RX A ;"),
                "CAPA MO MA",
                "T",
                0.5 * depth,
                15.6,
            );
        }
    }
    for elem in SOLIDS {
        let head = format!("{} G = V ;", block(elem));
        check(&format!("{head} {solid} ; BO = BLOQ UX UY G ;"), "'MASS' MO MA", "UZ", 6.0, 7.8);
        check(&format!("{head} {heat} ; BO = BLOQ RX A ;"), "CAPA MO MA", "T", 6.0, 15.6);
    }
    for (elem, behaviour) in [("SEG2", "BARR"), ("SEG3", "BARR"), ("SEG2", "POUT"), ("SEG2", "TIMO")] {
        let head = format!(
            "OPTI DIME 3 ELEM {elem} ; A = 0. 0. 0. ; B = 1. 2. 2. ; G = DROI 4 A B ;
             MO = MODE G MECANIQUE ELASTIQUE {behaviour} ;"
        );
        let section = if behaviour == "BARR" { "" } else { "INRY 1.E-4 INRZ 2.E-4 TORS 3.E-4" };
        check(
            &format!(
                "{head} MA = MATE MO YOUN 1. NU 0.3 RHO 7.8 SECT 0.01 {section} ; BO = BLOQ UY UZ ROTA G ;"
            ),
            "'MASS' MO MA",
            "UX",
            0.03,
            7.8,
        );
    }
}

/// `f = (beta L)^2 / (2 pi L^2) sqrt(EI / (rho S))`
#[test]
fn cantilever_beam_frequencies() {
    let (l, e, rho, s, iy, iz) = (2.0f64, 2.1e11, 7800.0, 1e-3, 4e-7, 9e-7);
    let exact = |beta: f64, inertia: f64| {
        beta * beta / (2.0 * std::f64::consts::PI * l * l) * (e * inertia / (rho * s)).sqrt()
    };
    let betas = [1.875_104_068_711_961, 4.694_091_132_974_175, 7.854_757_438_237_613];
    let r = ok(&format!(
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = {l} 0. ; L = DROI 20 A B ; MO = MODE L MECANIQUE ELASTIQUE POUT ;
         MA = MATE MO YOUN {e:E} NU 0.3 RHO {rho} SECT {s:E} INRZ {iz:E} ; K = RIGI MO MA ; M = 'MASS' MO MA ;
         KT = K ET (BLOQ DEPL ROTA A) ; TB = VIBR SIMULTANE 0. 3 KT M ; TM = TB . MODES ;
         F1 = TM . 1 . FREQUENCE ; F2 = TM . 2 . FREQUENCE ; F3 = TM . 3 . FREQUENCE ;
         T1 = TB . SOUSTYPE ; T2 = TM . 1 . SOUSTYPE ; NM = (DIME TM) - 2 ;
         M1 = TM . 1 . MASSE_GENERALISEE ; D1 = TM . 1 . DEFORMEE_MODALE ; VB = EXTR D1 UY B ; VA = EXTR D1 UY A ;
         G1 = TM . 1 . DEPLACEMENTS_GENERALISES . 2 ;
         TI = VIBR INTERVALLE (F1 + 1.) (F3 + 1.) M KT ; N1 = TI . MODES . 1 . NUMERO_MODE ; NI = (DIME (TI . MODES)) - 2 ;
         TP = VIBR PROCHE (PROG (F2 * 1.01) (F1 * 0.9)) KT M ; P1 = TP . MODES . 1 . FREQUENCE ;
         P2 = TP . MODES . 2 . FREQUENCE ;"
    ));
    for (name, beta) in ["F1", "F2", "F3"].iter().zip(betas) {
        close(r.real(name), exact(beta, iz), 2e-5);
    }
    assert_eq!((r.word("T1"), r.word("T2"), r.int("NM")), ("BASE_MODALE", "MODE", 3));
    assert_eq!((r.int("N1"), r.int("NI")), (2, 2));
    close(r.real("P1"), r.real("F1"), 1e-9);
    close(r.real("P2"), r.real("F2"), 1e-9);
    // Shape 1 at the tip: modal mass M/4 and participation 0.3915 M.
    close(r.real("VB"), 1.0, 1e-12);
    assert!(r.real("VA").abs() < 1e-12);
    close(r.real("M1"), rho * s * l / 4.0, 1e-5);
    close(r.real("G1"), 0.391_496 * rho * s * l, 1e-4);
    // In space: both bending planes, torsion and extension.
    let tors = 6e-7;
    let r = ok(&format!(
        "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = {l} 0. 0. ; L = DROI 30 A B ; MO = MODE L MECANIQUE ELASTIQUE POUT ;
         MA = MATE MO YOUN {e:E} NU 0.3 RHO {rho} SECT {s:E} INRY {iy:E} INRZ {iz:E} TORS {tors:E} ;
         KT = (RIGI MO MA) ET (BLOQ DEPL ROTA A) ; M = 'MASS' MO MA ; TM = (VIBR INTERVALLE 0. 700. KT M) . MODES ;
         N = (DIME TM) - 2 ; LF = PROG ; REPE B1 N ; LF = LF ET (PROG (TM . &B1 . FREQUENCE)) ; FIN B1 ;
         F1 = EXTR LF 1 ; F2 = EXTR LF 2 ; F3 = EXTR LF 3 ; F4 = EXTR LF 4 ; FB = 0. ; FT = 0. ;
         REPE B2 N ; D = TM . &B2 . DEFORMEE_MODALE ;
         SI ((ABS (EXTR D UX B)) > 0.9) ; FB = EXTR LF &B2 ; FINSI ;
         SI ((ABS (EXTR D RX B)) > 0.9) ; FT = EXTR LF &B2 ; FINSI ; FIN B2 ;"
    ));
    for (name, beta, inertia) in
        [("F1", betas[0], iy), ("F2", betas[0], iz), ("F3", betas[1], iy), ("F4", betas[1], iz)]
    {
        close(r.real(name), exact(beta, inertia), 2e-5);
    }
    close(r.real("FB"), (e / rho).sqrt() / (4.0 * l), 2e-4);
    close(r.real("FT"), (e / 2.6 * tors / (rho * (iy + iz))).sqrt() / (4.0 * l), 2e-4);
}

/// Equal inertias give every bending frequency twice; none may be lost.
#[test]
fn double_and_rigid_modes() {
    let r = ok(
        "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 0. 0. ; L = DROI 12 A B ; MO = MODE L MECANIQUE ELASTIQUE POUT ;
         MA = MATE MO YOUN 2.E11 NU 0.3 RHO 8000. SECT 1.E-4 INRY 1.E-9 INRZ 1.E-9 TORS 2.E-9 ;
         K = RIGI MO MA ; M = 'MASS' MO MA ; KT = K ET (BLOQ DEPL ROTA A) ;
         T1 = (VIBR SIMULTANE 0. 5 KT M) . MODES ;
         A1 = T1 . 1 . FREQUENCE ; A2 = T1 . 2 . FREQUENCE ; A3 = T1 . 3 . FREQUENCE ; A4 = T1 . 4 . FREQUENCE ;
         T2 = (VIBR INTERVALLE 0. (A4 * 1.001) KT M) . MODES ; N2 = (DIME T2) - 2 ;
         T3 = (VIBR INTERVALLE 0. 50. K M) . MODES ; N3 = (DIME T3) - 2 ; F3 = T3 . 6 . FREQUENCE ;
         T4 = (VIBR SIMULTANE 0. 8 K M) . MODES ; F6 = T4 . 6 . FREQUENCE ; F7 = T4 . 7 . FREQUENCE ;
         F8 = T4 . 8 . FREQUENCE ;",
    );
    close(r.real("A1"), r.real("A2"), 1e-9);
    close(r.real("A3"), r.real("A4"), 1e-9);
    assert_eq!((r.int("N2"), r.int("N3")), (4, 6));
    let free =
        4.730_040_744_862_704f64.powi(2) / (2.0 * std::f64::consts::PI) * (2e11 * 1e-9 / 0.8f64).sqrt();
    close(r.real("F7"), free, 1e-4);
    close(r.real("F8"), free, 1e-4);
    assert!(r.real("F3").abs() < 1e-3 * free && r.real("F6").abs() < 1e-3 * free);
}

#[test]
fn oscillators_with_point_masses_and_damping() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 2. 0. ;
         K = (RIGI UX 400. A) ET (RIGI UX 900. B) ET (RIGI UX 100. C) ; M = 'MASS' UX 4. (A ET B ET C) ;
         TM = (VIBR SIMULTANE 0. 9 K M) . MODES ; N = (DIME TM) - 2 ; F2 = TM . 2 . FREQUENCE ;
         CA = AMOR 0.5 M 0.01 K ; BL = BLOQ UX A ; U = RESO (CA ET BL) (DEPI BL 1.) ; R1 = EXTR (REAC BL U) FX A ;
         MO = MODE (DROI 2 A B) MECANIQUE ELASTIQUE BARR ; MV = MATE MO VISQ 30. SECT 2. ;
         B2 = (BLOQ DEPL A) ET (BLOQ UY (DROI 2 A B)) ;");
    assert_eq!(r.int("N"), 3);
    close(r.real("F2"), 100f64.sqrt() / (2.0 * std::f64::consts::PI), 1e-10);
    close(r.real("R1"), 0.5 * 4.0 + 0.01 * 400.0, 1e-12);
    assert!(r.warnings.iter().any(|w| w.contains("3 mode(s)")));
    let r = ok("OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 1.5 ; L = DROI 3 A B ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; C = AMOR MO (MATE MO VISQ 30. SECT 2.) ;
         V = RESO (C ET (BLOQ UX A)) (FORC FX 8. B) ; VB = EXTR V UX B ;");
    close(r.real("VB"), 8.0 * 1.5 / 60.0, 1e-12);
}

/// Wall held at `T0` on one side and cooled by an outside at `TE` on the other.
#[test]
fn convection_on_a_wall() {
    let (l, k, h, t0, te) = (0.4, 2.5, 12.0, 90.0, 15.0);
    let q = (t0 - te) / (l / k + 1.0 / h);
    for elem in ["TRI3", "QUA4", "TRI6", "QUA8"] {
        for (given, load) in [
            ("", format!("CONV MC MH 'T' {te}")),
            ("", format!("CONV MC MH (MANU CHPO BO 'T' {te})")),
            ("TE 15.", "CONV MC MH".into()),
        ] {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM {elem} ; A = 0. 0. ; B = {l} 0. ; S = (DROI 3 A B) TRAN 2 (0. 0.5) ; BO = COTE 2 S ;
                 MT = MODE S THERMIQUE CONDUCTION ; MA = MATE MT 'K' {k} EPAI 0.2 ; MC = MODE BO THERMIQUE CONVECTION ;
                 MH = MATE MC 'H' {h} EPAI 0.2 {given} ; BL = BLOQ 'T' (COTE 4 S) ;
                 MX = MT ET MC ; KX = COND MX (MA ET MH) ;
                 TT = RESO (KX ET BL) ((DEPI BL {t0}) ET ({load})) ; T1 = EXTR TT T B ;
                 QR = MAXI (EXCO (RESU (REAC BL TT)) Q) ; QX = MAXI (EXCO (SIGM MX (MA ET MH) TT) QX) ;"
            ));
            close(r.real("T1"), te + q / h, 1e-11);
            close(r.real("QR"), q * 0.5 * 0.2, 1e-11);
            close(r.real("QX"), q, 1e-10);
        }
    }
    // One dimension, exchange at the end point, and a cylinder in air.
    let r = ok(&format!(
        "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN {l} ; L = DROI 5 A B ; MT = MODE L THERMIQUE ;
         MC = MODE (MANU POI1 B) THERMIQUE CONVECTION ; MH = MATE MC 'H' {h} ; BL = BLOQ 'T' A ;
         TT = RESO ((COND MT (MATE MT 'K' {k})) ET (CONV MC MH) ET BL) ((DEPI BL {t0}) ET (CONV MC MH 'T' {te})) ;
         T1 = EXTR TT T B ;"
    ));
    close(r.real("T1"), te + q / h, 1e-12);
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA8 MODE AXIS ; A = 1. 0. ; B = 2. 0. ; S = (DROI 20 A B) TRAN 1 (0. 0.3) ; BO = COTE 2 S ;
         MT = MODE S THERMIQUE ; MC = MODE BO THERMIQUE CONVECTION ; MH = MATE MC 'H' {h} ; BL = BLOQ 'T' (COTE 4 S) ;
         TT = RESO ((COND MT (MATE MT 'K' {k})) ET (COND MC MH) ET BL) ((DEPI BL {t0}) ET (CONV MC MH 'T' {te})) ;
         QR = MAXI (EXCO (RESU (REAC BL TT)) Q) ;"
    ));
    let resistance = 2f64.ln() / k + 1.0 / (h * 2.0);
    close(r.real("QR"), 2.0 * std::f64::consts::PI * 0.3 * (t0 - te) / resistance, 1e-6);
    // Faces of a solid.
    let r = ok(&format!(
        "{} MT = MODE V THERMIQUE ; MC = MODE S THERMIQUE CONVECTION ; MH = MATE MC 'H' {h} ; BL = BLOQ 'T' H ;
         TT = RESO ((COND MT (MATE MT 'K' {k})) ET (COND MC MH) ET BL) ((DEPI BL {t0}) ET (CONV MC MH 'T' {te})) ;
         T1 = EXTR TT T A ;",
        block("CUB8")
    ));
    close(r.real("T1"), te + (t0 - te) / (3.0 / k + 1.0 / h) / h, 1e-11);
}

/// Implicit Euler on a lumped body: `RHO C V T' = H S (TE - T)`.
#[test]
fn transient_cooling_step() {
    let r = ok("OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; S = (DROI 2 A B) TRAN 2 (0. 1.) ;
         MT = MODE S THERMIQUE ; MA = MATE MT 'K' 1.E8 RHO 5. C 4. ; MC = MODE (COTE 2 S) THERMIQUE CONVECTION ;
         MH = MATE MC 'H' 10. ; DT = 0.5 ; CD = (CAPA MT MA) * (1. / DT) ;
         KT = (COND MT MA) ET (COND MC MH) ET CD ; F = CONV MC MH 'T' 20. ; T0 = MANU CHPO S 'T' 100. NATURE DIFFUS ;
         BL = BLOQ 'T' S ; QC = REAC BL (RESO (CD ET BL) (DEPI BL T0)) ;
         T1 = RESO KT ((CHAN ATTRIBUT F NATURE DISCRET) + QC) ; TA = EXTR T1 T A ;");
    // 20 / dt (T1 - 100) = 10 (20 - T1)
    close(r.real("TA"), (40.0 * 100.0 + 200.0) / 50.0, 1e-6);
}

const PAIR: &str = "OPTI DIME 1 ELEM SEG2 ; O = POIN 0. ; A = POIN 1. ; B = POIN 2. ;
     K = (RIGI UX 300. A) ET (RIGI UX 100. B) ; F = (FORC FX 40. A) ET (FORC FX 20. B) ;";

/// Two springs `k1 = 300` and `k2 = 100` tied by a linear relation.
#[test]
fn linear_relations_between_two_unknowns() {
    let read = "UA = EXTR U UX A ; UB = EXTR U UX B ; R = REAC RL U ; RA = EXTR R FX A ; RB = EXTR R FX B ;";
    // u1 = u2 = (F1 + F2) / (k1 + k2), written three ways.
    for relation in ["RELA 1. UX A - 1. UX B", "RELA UX A '-' UX B", "RELA ENSE UX (A ET B)"] {
        let r = ok(&format!("{PAIR} RL = {relation} ; U = RESO (K ET RL) F ; {read}"));
        close(r.real("UA"), 60.0 / 400.0, 1e-13);
        close(r.real("UB"), 60.0 / 400.0, 1e-13);
        close(r.real("RA"), 300.0 * 0.15 - 40.0, 1e-12);
        close(r.real("RB"), 100.0 * 0.15 - 20.0, 1e-12);
    }
    // u1 + 2 u2 = d: minimise the energy with multiplier m, k1 u1 = F1 + m,
    // k2 u2 = F2 + 2 m.
    let d = 0.7;
    let m = (d - 40.0 / 300.0 - 2.0 * 20.0 / 100.0) / (1.0 / 300.0 + 4.0 / 100.0);
    let r =
        ok(&format!("{PAIR} RL = RELA 1. UX A + 2. UX B ; U = RESO (K ET RL) (F ET (DEPI RL {d})) ; {read}"));
    close(r.real("UA"), (40.0 + m) / 300.0, 1e-13);
    close(r.real("UB"), (20.0 + 2.0 * m) / 100.0, 1e-13);
    close(r.real("UA") + 2.0 * r.real("UB"), d, 1e-13);
    close(r.real("RA"), m, 1e-12);
    close(r.real("RB"), 2.0 * m, 1e-12);
    // A blocking and a relation that already imply another relation.
    let r = ok(&format!(
        "{PAIR} RL = RELA UX A - UX B ; BA = BLOQ UX A ; BB = BLOQ UX B ;
         KT = K ET RL ET BA ET BB ; U = RESO KT ((DEPI BA 0.2) ET (DEPI BB 0.2)) ; UB = EXTR U UX B ;
         RT = REAC (RL ET BA ET BB) U ; RA = EXTR RT FX A ; RB = EXTR RT FX B ;"
    ));
    close(r.real("UB"), 0.2, 1e-13);
    close(r.real("RA"), 60.0, 1e-12);
    close(r.real("RB"), 20.0, 1e-12);
    fails(
        &format!(
            "{PAIR} RL = RELA UX A - UX B ; BA = BLOQ UX A ; BB = BLOQ UX B ;
             U = RESO (K ET RL ET BA ET BB) ((DEPI BA 0.2) ET (DEPI BB 0.3)) ;"
        ),
        ErrorKind::IncompatibleConstraints,
    );
    fails(&format!("{PAIR} RL = RELA UX A - UX A ;"), ErrorKind::Value);
    fails(&format!("{PAIR} RL = RELA UX A - UX (O ET B) ;"), ErrorKind::Operand);
    fails(&format!("{PAIR} RL = RELA 1. UX A + 1. ;"), ErrorKind::Operand);
    fails(&format!("{PAIR} RL = RELA MAXI ENSE UX (A ET B) ;"), ErrorKind::Unsupported);
}

/// A rigid set may translate and turn without strain, and nothing else.
#[test]
fn rigid_body_relation() {
    let plane =
        "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; A = 0. 0. ; B = 1. 0. ; S = (DROI 3 A B) TRAN 2 (0. 0.5) ;
         MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 100. NU 0.3 RHO 1. ; K = RIGI MO MA ;";
    let solid = format!(
        "{} MO = MODE V MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 100. NU 0.3 RHO 1. ; K = RIGI MO MA ; S = V ;",
        block("CUB8")
    );
    for (head, rigid, total) in [(plane.to_owned(), 3, 0.5), (solid, 6, 6.0)] {
        let r = ok(&format!(
            "{head} RL = RELA CORI DEPL S ; M = 'MASS' MO MA ; TM = (VIBR SIMULTANE 0. 20 (K ET RL) M) . MODES ;
             N = (DIME TM) - 2 ; FMAX = TM . {rigid} . FREQUENCE ;
             U = RESO (K ET RL ET (RIGI UX 2. A) ET (RIGI DEPL 5. S)) (FORC FX 3. B) ;
             E = MAXI (EPSI MO U) ABS ; UB = MAXI U ABS AVEC (MOTS UX) ;"
        ));
        assert_eq!(r.int("N"), rigid);
        assert!(r.real("FMAX").abs() < 1e-3 * total);
        assert!(r.real("E") < 1e-12 * r.real("UB"), "{}", r.real("E"));
    }
    // Lever: the end of a beam carries a point through an offset.
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; C = 2. 0.5 ; L = DROI 4 A B ;
         MO = MODE L MECANIQUE ELASTIQUE POUT ; MA = MATE MO YOUN 1.E6 NU 0.3 SECT 1. INRZ 1. ;
         CL = BLOQ DEPL ROTA A ; RL = RELA CORI DEPL ROTA (B ET C) ;
         U = RESO ((RIGI MO MA) ET CL ET RL) (FORC FX 10. C) ; RZ = EXTR U RZ B ; UC = EXTR U UX C ;
         MZ = EXTR (REAC CL U) MZ A ;");
    close(r.real("RZ"), -5.0 * 2.0 / 1e6, 1e-10);
    close(r.real("UC"), 10.0 * 2.0 / 1e6 + 5e-6, 1e-10);
    close(r.real("MZ"), 5.0, 1e-10);
}

/// Restrained and free expansion, one and two dimensional.
#[test]
fn thermal_stresses() {
    let (e, nu, alpha) = (2.1e11, 0.3, 1.2e-5);
    for (mode, restrained) in
        [("CONT", -e * alpha * 80.0 / (1.0 - nu)), ("DEFO", -e * alpha * 80.0 / (1.0 - 2.0 * nu))]
    {
        for elem in ["TRI3", "QUA4", "TRI6", "QUA8"] {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM {elem} MODE PLAN {mode} ; A = 0. 0. ; B = 2. 0. ; S = (DROI 3 A B) TRAN 2 (0. 1.) ;
                 MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN {e:E} NU {nu} ALPH {alpha:E} ;
                 TE = MANU CHPO S 1 'T' 100. ; ETH = EPTH MO TE MA 20. ; STH = ELAS MO ETH MA ; F = BSIG MO STH MA ;
                 K = RIGI MO MA ; U0 = RESO (K ET (BLOQ DEPL S)) F ; S0 = (SIGM MO MA U0) - STH ;
                 SX = MAXI (EXCO S0 SMXX) ; SY = MINI (EXCO S0 SMYY) ;
                 U1 = RESO (K ET (BLOQ UX (COTE 4 S)) ET (BLOQ UY (COTE 1 S))) F ; UB = EXTR U1 UX B ;
                 S1 = (SIGM MO MA U1) - STH ; SA = MAXI (EXCO S1 SMXX) ABS ;
                 EB = MAXI ((ELAS MO (ELAS MO ETH MA) MA) - ETH) ABS AVEC (MOTS {plane}) ;",
                plane = if mode == "CONT" { "EPXX EPYY GAXY" } else { "EPXX EPYY EPZZ GAXY" }
            ));
            close(r.real("SX"), restrained, 1e-10);
            close(r.real("SY"), restrained, 1e-10);
            let free = if mode == "CONT" { 1.0 } else { 1.0 + nu };
            close(r.real("UB"), free * alpha * 80.0 * 2.0, 1e-10);
            assert!(r.real("SA") < 1e-9 * restrained.abs());
            assert!(r.real("EB") < 1e-12 * alpha * 80.0 * 1e3, "{}", r.real("EB"));
        }
    }
    // Temperature linear along a quadratic bar: u(L) = alpha (T0 + T1) L / 2.
    for elem in ["SEG2", "SEG3"] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM {elem} ; A = 0. 0. ; B = 3. 0. ; L = DROI 4 A B ; MO = MODE L MECANIQUE ELASTIQUE BARR ;
             MA = MATE MO YOUN {e:E} ALPH {alpha:E} SECT 0.5 ; TE = NOMC T ((COOR 1 L) * 10.) ;
             F = BSIG MO (ELAS MO (EPTH MO MA TE) MA) ;
             U = RESO ((RIGI MO MA) ET (BLOQ UX A) ET (BLOQ UY L)) F ; UB = EXTR U UX B ;"
        ));
        close(r.real("UB"), alpha * 15.0 * 3.0, 1e-11);
    }
}

/// `BSIG` of the stresses of a solution gives back the loads and reactions.
#[test]
fn internal_forces_of_beams_balance_the_loads() {
    for behaviour in ["POUT", "TIMO"] {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 2. 2. ; L = DROI 3 A B ;
             MO = MODE L MECANIQUE ELASTIQUE {behaviour} ;
             MA = MATE MO YOUN 1.E9 NU 0.3 SECT 0.01 INRY 1.E-4 INRZ 2.E-4 TORS 3.E-4 ; CL = BLOQ DEPL ROTA A ;
             F = (FORC (10. 20. (-5.)) B) ET (MOME (3. 1. 2.) B) ; U = RESO ((RIGI MO MA) ET CL) F ;
             FB = BSIG MO (SIGM MO MA U) MA ; FE = F ET (REAC CL U) ; E = MAXI (FB - FE) ABS ;"
        ));
        assert!(r.real("E") < 1e-6, "{behaviour} {}", r.real("E"));
    }
}

#[test]
fn misuse_of_the_new_operators() {
    let head = "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; S = (DROI 1 A B) TRAN 1 (0. 1.) ;
        MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 1. NU 0.3 RHO 1. ; K = RIGI MO MA ; M = 'MASS' MO MA ;";
    fails(&format!("{head} X = 'MASS' MO (MATE MO YOUN 1. NU 0.3) ;"), ErrorKind::Model);
    fails(&format!("{head} X = CAPA MO MA ;"), ErrorKind::Model);
    fails(&format!("{head} X = CONV MO MA 'T' 3. ;"), ErrorKind::Model);
    fails(&format!("{head} X = MODE S THERMIQUE CONVECTION ;"), ErrorKind::Unsupported);
    fails(&format!("{head} X = EPTH MO MA (MANU CHPO S 'T' 1.) ;"), ErrorKind::Model);
    fails(&format!("{head} X = ELAS MO MA ;"), ErrorKind::Operand);
    fails(&format!("{head} X = VIBR INTERVALLE 5. 1. K M ;"), ErrorKind::Value);
    fails(&format!("{head} X = VIBR SIMULTANE 0. 0 K M ;"), ErrorKind::Value);
    fails(&format!("{head} X = AMOR 1. K M ;"), ErrorKind::Operand);
    fails(
        "OPTI DIME 2 ELEM QUA4 MODE AXIS ; A = (-1.) 0. ; B = 1. 0. ; S = (DROI 1 A B) TRAN 1 (0. 1.) ;
         MO = MODE S MECANIQUE ELASTIQUE ; K = RIGI MO (MATE MO YOUN 1. NU 0.3) ;",
        ErrorKind::Model,
    );
    fails(
        "OPTI DIME 2 ELEM SEG2 MODE AXIS ; A = 1. 0. ; B = 1. 1. ; MO = MODE (DROI 1 A B) MECANIQUE ELASTIQUE POUT ;",
        ErrorKind::Unsupported,
    );
}

/// A clamped bar of `n` elements has `n` modes, all known in closed form.
#[test]
fn modes_are_never_missed() {
    let (n, h) = (60usize, 3.0 / 60.0);
    let f = |j: usize| {
        let c = ((2 * j - 1) as f64 * std::f64::consts::PI / (2 * n) as f64).cos();
        (6.0 / (h * h) * (1.0 - c) / (2.0 + c)).sqrt() / (2.0 * std::f64::consts::PI)
    };
    // One target falls on a mode to the last digits, the other very near it.
    for (target, margin) in [(f(7), 1e-9), (f(7) * (1.0 + 1e-9), 1e-7)] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 3. 0. ; L = DROI {n} A B ;
             MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 1. RHO 1. SECT 1. ;
             KT = (RIGI MO MA) ET (BLOQ UX A) ET (BLOQ UY L) ; M = 'MASS' MO MA ;
             T1 = (VIBR INTERVALLE 0. 1000. KT M) . MODES ; N1 = (DIME T1) - 2 ;
             F1 = T1 . 1 . FREQUENCE ; F41 = T1 . 41 . FREQUENCE ; F60 = T1 . {n} . FREQUENCE ;
             T2 = (VIBR SIMULTANE {target:.16E} 3 KT M) . MODES ; N2 = (DIME T2) - 2 ;
             R1 = T2 . 1 . NUMERO_MODE ; R3 = T2 . 3 . NUMERO_MODE ; F7 = T2 . 2 . FREQUENCE ;
             T3 = (VIBR INTERVALLE {:.16E} {:.16E} KT M) . MODES ; N3 = (DIME T3) - 2 ;
             T4 = (VIBR SIMULTANE 0. {n} KT M) . MODES ; N4 = (DIME T4) - 2 ;",
            f(7) * (1.0 - margin),
            f(8) * (1.0 + margin),
        ));
        assert_eq!((r.int("N1"), r.int("N2"), r.int("N3"), r.int("N4")), (60, 3, 2, 60));
        assert_eq!((r.int("R1"), r.int("R3")), (6, 8));
        close(r.real("F1"), f(1), 1e-9);
        close(r.real("F7"), f(7), 1e-9);
        close(r.real("F41"), f(41), 1e-9);
        close(r.real("F60"), f(60), 1e-9);
    }
}

#[test]
fn degenerate_spectra() {
    let pi = std::f64::consts::PI;
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 3. 0. ; L = DROI 60 A B ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 1. SECT 1. ;
         KT = (RIGI MO MA) ET (BLOQ UX A) ET (BLOQ UY L) ;
         T1 = (VIBR SIMULTANE 0. 3 KT ('MASS' UX 2. B)) . MODES ; N1 = (DIME T1) - 2 ; F1 = T1 . 1 . FREQUENCE ;
         KS = RIGI UX 4. L ; MS = 'MASS' UX 1. L ;
         T2 = (VIBR INTERVALLE 0. 10. KS MS) . MODES ; N2 = (DIME T2) - 2 ; F2 = T2 . 61 . FREQUENCE ;
         MN = 'MASS' UX 1. (A ET B) ; KN = (RIGI UX (-4.) A) ET (RIGI UX 9. B) ;
         T3 = (VIBR SIMULTANE 0. 2 KN MN) . MODES ; F3 = T3 . 1 . FREQUENCE ; F4 = T3 . 2 . FREQUENCE ;");
    // A massless bar with a mass at its tip has a single mode.
    assert_eq!(r.int("N1"), 1);
    close(r.real("F1"), (1.0f64 / 6.0).sqrt() / (2.0 * pi), 1e-10);
    assert_eq!(r.int("N2"), 61);
    close(r.real("F2"), 1.0 / pi, 1e-10);
    // An unstable spring gives a negative frequency, first in order.
    close(r.real("F3"), -1.0 / pi, 1e-10);
    close(r.real("F4"), 1.5 / pi, 1e-10);
}

const HERTZ: f64 = 1.0 / (2.0 * std::f64::consts::PI);

/// Frequencies given by `VIBR` for unit masses on independent springs.
fn spring_frequencies(springs: &[f64], request: &str) -> Vec<f64> {
    let mut source = "OPTI DIME 1 ELEM SEG2 ;".to_owned();
    for (i, k) in springs.iter().enumerate() {
        source += &format!("P{i} = POIN {i}. ; K{i} = RIGI UX ({k:E}) P{i} ; M{i} = 'MASS' UX 1. P{i} ;");
    }
    let sum = |name: &str| (0..springs.len()).map(|i| format!("{name}{i}")).collect::<Vec<_>>().join(" ET ");
    source += &format!("K = {} ; M = {} ; TM = (VIBR {request} K M) . MODES ;", sum("K"), sum("M"));
    let n = ok(&format!("{source} N = (DIME TM) - 2 ;")).int("N");
    let reads: String = (1..=n).map(|i| format!("F{i} = TM . {i} . FREQUENCE ;")).collect();
    let r = ok(&format!("{source} {reads}"));
    (1..=n).map(|i| r.real(&format!("F{i}"))).collect()
}

#[track_caller]
fn check_springs(springs: &[f64], request: &str, expected: &[f64]) {
    let got = spring_frequencies(springs, request);
    assert_eq!(got.len(), expected.len(), "{springs:?} {request}: {got:?}");
    for (g, e) in got.iter().zip(expected) {
        assert!((g - e).abs() <= 1e-9 * e.abs(), "{springs:?} {request}: {got:?}, expected {expected:?}");
    }
}

#[test]
fn an_interval_from_zero_holds_rigid_modes_and_no_negative_one() {
    for stiff in [4.0, 1e4, 1e11, 1e15] {
        check_springs(&[-1.0, stiff], "INTERVALLE 0. 0.1", &[]);
        check_springs(&[-1.0, 1.0, stiff], "INTERVALLE 0. 0.2", &[HERTZ]);
        check_springs(&[-1.0, 0.0, 1.0, stiff], "INTERVALLE 0. 0.2", &[0.0, HERTZ]);
        check_springs(&[-1.0, 0.0, 1.0, stiff], "INTERVALLE 0. 0.", &[0.0]);
        check_springs(&[-1.0, 0.0, 1.0, stiff], "INTERVALLE (-1.) 0.", &[-HERTZ, 0.0]);
        check_springs(&[-1.0, 0.0, 1.0, stiff], "INTERVALLE (-1.) 0.2", &[-HERTZ, 0.0, HERTZ]);
        check_springs(&[-1.0, 0.0, 1.0, stiff], "INTERVALLE 1.E-9 0.2", &[HERTZ]);
        check_springs(&[-1.0, 1.0, stiff], "INTERVALLE 0. 0.", &[]);
    }
    check_springs(&[-1.0, 4.0], "INTERVALLE 0. 1.", &[2.0 * HERTZ]);
    // Six rigid modes of a free solid beam, stiff in every direction.
    let r = ok("OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 2. 2. ; L = DROI 12 A B ;
         MO = MODE L MECANIQUE ELASTIQUE POUT ;
         MA = MATE MO YOUN 2.E11 NU 0.3 RHO 8000. SECT 1.E-4 INRY 1.E-9 INRZ 1.E-9 TORS 2.E-9 ;
         K = RIGI MO MA ; M = 'MASS' MO MA ; T0 = (VIBR INTERVALLE 0. 0. K M) . MODES ; N0 = (DIME T0) - 2 ;
         F1 = T0 . 1 . FREQUENCE ; F6 = T0 . 6 . FREQUENCE ;
         T1 = (VIBR INTERVALLE 0.001 5. K M) . MODES ; N1 = (DIME T1) - 2 ;");
    assert_eq!((r.int("N0"), r.int("N1")), (6, 0));
    assert_eq!((r.real("F1"), r.real("F6")), (0.0, 0.0));
}

/// First frequency of one unknown whose stiffness and mass are sums of terms,
/// united in the given order.
fn first_frequency(stiffness: &[f64], mass: &[f64], request: &str) -> f64 {
    let sum = |op: &str, terms: &[f64]| {
        let terms: Vec<_> = terms.iter().map(|v| format!("({op} UX ({v:E}) P)")).collect();
        terms.join(" ET ")
    };
    let (k, m) = (sum("RIGI", stiffness), sum("'MASS'", mass));
    ok(&format!(
        "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; K = {k} ; M = {m} ;
         TM = (VIBR {request} K M) . MODES ; F = TM . 1 . FREQUENCE ;"
    ))
    .real("F")
}

fn orders<T: Copy>(terms: &[T]) -> Vec<Vec<T>> {
    if terms.is_empty() {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for i in 0..terms.len() {
        let mut rest = terms.to_vec();
        let first = rest.remove(i);
        out.extend(orders(&rest).into_iter().map(|o| [vec![first], o].concat()));
    }
    out
}

/// Springs that cancel leave the others intact: `K = 1e16 + 4 - 1e16` was 0 Hz.
#[test]
fn opposite_springs_leave_no_round_off() {
    let f = |k: f64| k.abs().sqrt().copysign(k) * HERTZ;
    for request in ["SIMULTANE 0. 1", "PROCHE 0.3", "INTERVALLE (-1.) 1."] {
        for big in [1.0, 1e8, 1e16, 1e25, 1e300] {
            for small in [4.0, 1.0, 1e-3, -4.0] {
                for k in orders(&[big, small, -big]) {
                    close(first_frequency(&k, &[1.0], request), f(small), 1e-9);
                }
            }
            for k in orders(&[big, -big]) {
                assert_eq!(first_frequency(&k, &[1.0], request), 0.0, "{k:?}");
            }
            for m in orders(&[big, 1.0, -big]) {
                close(first_frequency(&[4.0], &m, request), f(4.0), 1e-9);
            }
        }
        // Several sizes at once, and terms that appear twice.
        for k in orders(&[1e30, 1e16, 4.0, -1e16, -1e30]) {
            close(first_frequency(&k, &[1.0], request), f(4.0), 1e-9);
        }
        for k in orders(&[1e16, 1e16, 4.0, -1e16, -1e16]) {
            close(first_frequency(&k, &[1.0], request), f(4.0), 1e-9);
        }
    }
}

/// Rounded data that cancel but for their last digits are still a rigid mode.
#[test]
fn rounded_springs_that_cancel_are_a_rigid_mode() {
    for scale in [1.0, 1e-12, 1e16] {
        for k in orders(&[0.1 * scale, 0.2 * scale, -0.3 * scale]) {
            assert_eq!(first_frequency(&k, &[1.0], "SIMULTANE 0. 1"), 0.0, "{k:?}");
        }
    }
    // The large ones cancel exactly, the small ones are still rounded data.
    for k in orders(&[1e16, 1e16, -2e16, 0.1, 0.2, -0.3]).iter().step_by(7) {
        assert_eq!(first_frequency(k, &[1.0], "SIMULTANE 0. 1"), 0.0, "{k:?}");
    }
    // A spring well above the last digits of the others is not lost with them.
    for k in orders(&[0.1, 0.2, -0.3, 1e-10]) {
        close(first_frequency(&k, &[1.0], "SIMULTANE 0. 1"), 1e-5 * HERTZ, 1e-6);
    }
}

/// Terms that cancel together, none being the opposite of another. The result
/// was 0 Hz, a singular matrix or the right one, depending on the order.
#[test]
fn springs_that_cancel_together_leave_no_round_off() {
    let f = |k: f64, m: f64| (k / m).abs().sqrt().copysign(k / m) * HERTZ;
    for request in ["SIMULTANE 0. 1", "PROCHE 0.3", "INTERVALLE (-1.) 1."] {
        for big in [[1e16, 1e16, -2e16], [1e16, 2e16, -3e16], [1.5e300, 0.5e300, -2e300], [-0.5, 0.25, 0.25]]
        {
            for small in [4.0, 3.0, -4.0] {
                for terms in orders(&[big[0], big[1], big[2], small]) {
                    close(first_frequency(&terms, &[1.0], request), f(small, 1.0), 1e-9);
                    if small > 0.0 {
                        close(first_frequency(&[4.0], &terms, request), f(4.0, small), 1e-9);
                    }
                }
            }
            for k in orders(&big) {
                assert_eq!(first_frequency(&k, &[1.0], request), 0.0, "{k:?}");
            }
        }
    }
    close(first_frequency(&[1e16, 1e16, 4e-20, -2e16], &[1.0], "SIMULTANE 0. 1"), 2e-10 * HERTZ, 1e-9);
    let huge = [1.7e308, 1.7e308, 4.0, -1.7e308, -1.7e308];
    close(first_frequency(&huge, &[1.0], "SIMULTANE 0. 1"), 2.0 * HERTZ, 1e-9);
}

/// The round-off of one unknown is judged on its own terms, next to a stiffer or
/// a softer one.
#[test]
fn rounded_springs_next_to_others() {
    for other in [1e-6_f64, 4.0, 1e6, 1e12] {
        for k in orders(&[0.1, 0.2, -0.3]) {
            let k: Vec<_> = k.iter().map(|v| format!("(RIGI UX ({v:E}) A)")).collect();
            let r = ok(&format!(
                "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; K = {} ET (RIGI UX {other:E} B) ;
                 T = (VIBR SIMULTANE 0. 2 K ('MASS' UX 1. (A ET B))) . MODES ;
                 F1 = T . 1 . FREQUENCE ; F2 = T . 2 . FREQUENCE ;",
                k.join(" ET ")
            ));
            assert_eq!(r.real("F1"), 0.0, "{other:E} {k:?}");
            close(r.real("F2"), other.sqrt() * HERTZ, 1e-9);
        }
    }
}

/// A mass made of rounded data that cancel is no mass, whatever their order.
#[test]
fn a_mass_that_cancels_is_refused() {
    for m in [[0.1, 0.2, -0.3], [1e16, 1e16, -2e16]] {
        for m in orders(&m) {
            let m: Vec<_> = m.iter().map(|v| format!("('MASS' UX ({v:E}) P)")).collect();
            let m = m.join(" ET ");
            let source = format!(
                "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; K = RIGI UX 4. P ; M = {m} ; T = VIBR SIMULTANE 0. 1 K M ;"
            );
            let e = fails(&source, ErrorKind::Value);
            assert!(e.to_string().contains("masse nulle"), "{e}");
        }
    }
}

/// `VIBR` source for independent unknowns, each with the terms of its stiffness
/// and of its mass.
fn separate_unknowns(unknowns: &[(&[f64], &[f64])], request: &str) -> String {
    let (mut points, mut k, mut m) = (String::new(), Vec::new(), Vec::new());
    for (i, (stiffness, mass)) in unknowns.iter().enumerate() {
        points += &format!("P{i} = {i}. 0. ; ");
        k.extend(stiffness.iter().map(|v| format!("(RIGI UX ({v:E}) P{i})")));
        m.extend(mass.iter().map(|v| format!("('MASS' UX ({v:E}) P{i})")));
    }
    let (k, m) = (k.join(" ET "), m.join(" ET "));
    format!("OPTI DIME 2 ELEM SEG2 ; {points} K = {k} ; M = {m} ; T = (VIBR {request} K M) . MODES ;")
}

fn check_unknowns(unknowns: &[(&[f64], &[f64])], request: &str, expected: &[f64]) {
    let read: String = (1..=expected.len()).map(|i| format!(" F{i} = T . {i} . FREQUENCE ;")).collect();
    let r = ok(&(separate_unknowns(unknowns, request) + &read));
    for (i, f) in expected.iter().enumerate() {
        close(r.real(&format!("F{}", i + 1)), *f, 1e-9);
    }
}

/// `1e16 - 9999999999999990` is 10, as a mass or as a spring and in any unit:
/// the mode was dropped, and the next one given in its place.
#[test]
fn decimal_terms_leave_their_exact_difference() {
    let f = |k: f64, m: f64| (k / m).sqrt() * HERTZ;
    for [one, big, less] in [
        [1.0, 1e16, -9999999999999990.0],
        [1e-16, 1.0, -0.999999999999999],
        [1e-3, 1e13, -9999999999999.99],
        [1e30, 1e46, -9.99999999999999e45],
    ] {
        let (four, nine, far) = (4.0 * one, 9.0 * one, 900.0 * one);
        for ten in [[big, less], [less, big]] {
            for request in ["SIMULTANE 0. 2", "INTERVALLE (-1.) 100."] {
                check_unknowns(&[(&[four], &ten), (&[nine], &[one])], request, &[f(4.0, 10.0), f(9.0, 1.0)]);
                check_unknowns(&[(&[far], &[one]), (&ten, &[one])], request, &[f(10.0, 1.0), f(900.0, 1.0)]);
            }
            let all: [(&[f64], &[f64]); 3] = [(&[four], &ten), (&ten, &[one]), (&[far], &ten)];
            check_unknowns(&all, "SIMULTANE 0. 3", &[f(4.0, 10.0), f(10.0, 1.0), f(900.0, 10.0)]);
        }
    }
    for terms in orders(&[3e30, -1e30, -2e30, 4.0]) {
        close(first_frequency(&terms, &[1.0], "SIMULTANE 0. 1"), f(4.0, 1.0), 1e-9);
        close(first_frequency(&[4.0], &terms, "SIMULTANE 0. 1"), f(4.0, 4.0), 1e-9);
    }
    for terms in orders(&[3e30, -1e30, -2e30]) {
        assert_eq!(first_frequency(&terms, &[1.0], "SIMULTANE 0. 1"), 0.0, "{terms:?}");
    }
}

/// Masses of very different sizes, without any cancellation.
#[test]
fn a_small_mass_next_to_a_huge_one_keeps_its_mode() {
    for huge in [1e10_f64, 1e16, 1e20] {
        let expected = [(4.0 / huge).sqrt() * HERTZ, 3.0 * HERTZ];
        check_unknowns(&[(&[4.0], &[huge]), (&[9.0], &[1.0])], "SIMULTANE 0. 2", &expected);
    }
}

/// `VIBR` source for one unknown, its terms written as they are.
fn written(stiffness: &[&str], mass: &[&str], request: &str) -> String {
    let sum = |op: &str, terms: &[&str]| {
        let terms: Vec<_> = terms.iter().map(|v| format!("({op} UX ({v}) P)")).collect();
        terms.join(" ET ")
    };
    let (k, m) = (sum("RIGI", stiffness), sum("'MASS'", mass));
    format!(
        "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; A = 1.E16 ; B = -9999999999999998. ; R = (1.E32 + 1.) ** 0.5 ;
         K = {k} ; M = {m} ; T = (VIBR {request} K M) . MODES ; F = T . 1 . FREQUENCE ;"
    )
}

/// All the digits written count, whatever their number, the unit, the order and
/// the names or operations they go through.
#[test]
fn written_terms_keep_all_their_digits() {
    let f = |k: f64, m: f64| (k / m).sqrt() * HERTZ;
    let cases: [(&[&str], &[&str], f64); 13] = [
        (&["4."], &["1.E16", "-9999999999999998."], f(4.0, 2.0)),
        (&["4.E-3"], &["1.E13", "-9999999999999.998"], f(4.0, 2.0)),
        (&["4.E30"], &["1.E46", "-9.999999999999998E45"], f(4.0, 2.0)),
        (&["2.E16", "-19999999999999980."], &["2."], f(20.0, 2.0)),
        (&["1.E22", "-9999999999999999999998."], &["1."], f(2.0, 1.0)),
        (&["3.E30", "-1.E30", "-2.E30", "281474976710656."], &["281474976710656."], f(1.0, 1.0)),
        (&["3.E27", "-1.E27", "-2.E27", "281474976710.656"], &["281474976710.656"], f(1.0, 1.0)),
        (
            &["3.E30 / 1000.", "-1.E30 / 1000.", "-2.E30 * 0.001", "281474976710656. / 1000."],
            &["281474976710.656"],
            f(1.0, 1.0),
        ),
        (&["A", "B"], &["1."], f(2.0, 1.0)),
        (&["1.E16", "(-1.E16) + 10.5"], &["1."], f(10.5, 1.0)),
        (&["10. ** 16", "B", "0.1 * 3.", "-0.3"], &["1."], f(2.0, 1.0)),
        // The same computed number, twice then taken away.
        (&["R", "R", "-2. * R", "4."], &["1."], f(4.0, 1.0)),
        (&["R", "4.", "-1. * R"], &["1."], f(4.0, 1.0)),
    ];
    for (stiffness, mass, expected) in cases {
        for k in orders(stiffness) {
            for m in orders(mass) {
                for request in ["SIMULTANE 0. 1", "PROCHE 0.3", "INTERVALLE 0. 1."] {
                    close(ok(&written(&k, &m, request)).real("F"), expected, 1e-9);
                }
            }
        }
    }
    for k in [["0.1 * 3.", "-0.3"], ["R", "-1. * R"], ["A / 3.", "A / (-3.)"]] {
        assert_eq!(ok(&written(&k, &["1."], "SIMULTANE 0. 1")).real("F"), 0.0, "{k:?}");
    }
}

/// Computed terms that cancel up to their round-off may leave a zero or not:
/// no mode is dropped or made rigid without a word.
#[test]
fn a_difference_lost_in_round_off_is_refused() {
    for lost in [["R", "B"], ["R", "-1.E16"], ["1. / 3.", "-0.3333333333333333"]] {
        for lost in orders(&lost) {
            let e = fails(&written(&["4."], &lost, "SIMULTANE 0. 1"), ErrorKind::Value);
            assert!(e.to_string().contains("une masse"), "{e}");
            for request in ["SIMULTANE 0. 1", "INTERVALLE 0. 1."] {
                let e = fails(&written(&lost, &["1."], request), ErrorKind::Value);
                assert!(e.to_string().contains("la rigidite d'un mode"), "{e}");
            }
        }
    }
    // The other modes do not depend on it.
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; R = (1.E32 + 1.) ** 0.5 ;
         K = (RIGI UX R A) ET (RIGI UX (-9999999999999998.) A) ET (RIGI UX 9.E4 B) ;
         T = (VIBR PROCHE 47. K ('MASS' UX 1. (A ET B))) . MODES ; F = T . 1 . FREQUENCE ;");
    close(r.real("F"), 300.0 * HERTZ, 1e-9);
}

/// Equal doubles from different computations are not equal numbers: the root of
/// 1.0000000000000002 less that of 1 is 1e-16, not a rigid mode.
#[test]
fn equal_doubles_of_different_numbers_are_refused() {
    let long = "1000000000000000000000000000000000000000";
    let long = [format!("{long}3."), format!("-{long}1.")];
    let refused = |k: &[&str], m: &[&str], request: &str, what: &str| {
        let e = fails(&written(k, m, request), ErrorKind::Value).to_string();
        assert!(e.contains(what) && e.contains("arrondi"), "{k:?} {m:?} {request}: {e}");
    };
    let small = "1.E-16";
    let cases: [(&[&str], &str); 9] = [
        (&["1.0000000000000002 ** 0.5", "-1. * (1. ** 0.5)"], small),
        (&["(1.0000000000000002 ** 0.5) - (1. ** 0.5)"], small),
        (&["SQRT 1.0000000000000002", "-1. * (SQRT 1.)"], small),
        (&["1. / 3.", "-1.0000000000000000000001 / 3."], "1.E-22"),
        (&["R + 0.3", "-1. * R - 0.4"], "1."),
        (&["R * R", "-1. * (R * (R + 0.1))"], "1."),
        (&[&long[0], &long[1]], "1."),
        (&["1.E-2147483648"], "1."),
        (&["EXP (-1000.)"], "1."),
    ];
    for (terms, mass) in cases {
        for k in orders(terms) {
            for request in ["SIMULTANE 0. 1", "PROCHE 0.2", "INTERVALLE 0. 1."] {
                refused(&k, &[mass], request, "la rigidite d'un mode");
            }
            refused(&["4."], &k, "SIMULTANE 0. 1", "une masse");
        }
    }
    // The mode may be in the interval, though its double is not.
    refused(cases[0].0, &[small], "INTERVALLE 0.1 0.2", "la rigidite d'un mode");
    // Nothing is in doubt where nothing cancels, nor beyond its reach.
    close(ok(&written(&[&long[0], "4."], &["1.E40"], "SIMULTANE 0. 1")).real("F"), HERTZ, 1e-9);
    close(ok(&written(&["1.E-2147483648", "4."], &["1."], "SIMULTANE 0. 1")).real("F"), 2.0 * HERTZ, 1e-9);
}

/// The same computation of the same numbers is the same number.
#[test]
fn equal_computations_cancel_exactly() {
    let long = "1000000000000000000000000000000000000000003.";
    let minus = format!("-{long}00");
    for k in [
        ["(1.E32 + 1.) ** 0.5", "-1. * R"],
        ["SQRT 2.", "-1. * (2. ** 0.5)"],
        ["((4. ** 0.5) ** 0.) - 1.", "0."],
        ["((4. ** 0.5) ** (LOG 1.)) - 1.", "0."],
        ["SQRT 2.", "-1. * (SQRT 2.)"],
        ["1. / 3.", "-20. / 60."],
        ["R + 0.3", "-0.3 - R"],
        ["R * (SQRT 2.)", "(SQRT 2.) * (-1. * R)"],
        ["R - R", "0."],
        ["SIN 180.", "0. * R"],
        [long, &minus],
    ] {
        for k in orders(&k) {
            assert_eq!(ok(&written(&k, &["1."], "SIMULTANE 0. 1")).real("F"), 0.0, "{k:?}");
            let k = [&k[..], &["4."]].concat();
            close(ok(&written(&k, &["1."], "SIMULTANE 0. 1")).real("F"), 2.0 * HERTZ, 1e-9);
        }
    }
}

/// `ATG 1.` is 45 and `ATG 1. 0.` is 90: their difference was 0 Hz, as if one
/// operand and a second one of zero were the same computation.
#[test]
fn functions_of_one_and_of_two_numbers_are_not_the_same() {
    for (k, truth) in [
        (vec!["ATG 1. 0.", "-1. * (ATG 1.)"], 45.0),
        (vec!["(ATG 1. 0.) - (ATG 1.)"], 45.0),
        (vec!["ATG 1. 0", "-1. * (ATG 1)"], 45.0),
        (vec!["ATG 1. 0.", "-1. * (ATG 1. 0.)", "45."], 45.0),
        (vec!["ATG 1.", "-1. * (ATG 1.)", "45."], 45.0),
    ] {
        for k in orders(&k) {
            let f = ok(&written(&k, &["1."], "SIMULTANE 0. 1")).real("F");
            close(f, f64::sqrt(truth) * HERTZ, 1e-9);
        }
    }
    // Equal, but nothing here proves it.
    fails(&written(&["ATG 1. 1.", "-1. * (ATG 1.)"], &["1."], "SIMULTANE 0. 1"), ErrorKind::Value);
}

/// `9999999999999999. - 1.E16` is -1 but its double is 0: the sign and the exponent of a power are those of the numbers.
#[test]
fn powers_of_differences_lost_in_round_off_keep_their_sign_and_exponent() {
    let (less, more) = ("(9999999999999999. - 1.E16)", "((1.E16 + 1.) - 1.E16)");
    for (k, truth) in [
        (format!("(1. ** 65) - ({less} ** 65)"), 2.0),
        (format!("3. - ({less} ** 65)"), 4.0),
        (format!("3. - ({less} ** 63)"), 4.0),
        (format!("3. - ({less} ** 66)"), 2.0),
        (format!("3. - ({less} ** 64)"), 2.0),
        (format!("(2. ** {more}) - 1."), 1.0),
        (format!("(2. ** ({more} * 70.)) / (2. ** 69.)"), 2.0),
        (format!("(4. ** ({more} / 2.)) - 1."), 1.0),
        // An exact root is a whole exponent.
        ("20. + (-2. ** (9. ** 0.5))".to_owned(), 12.0),
    ] {
        close(ok(&written(&[&k], &["1."], "SIMULTANE 0. 1")).real("F"), f64::sqrt(truth) * HERTZ, 1e-9);
    }
    for k in [
        // The last digits of the exponent are not known, so neither is the sign.
        "20. + (-2. ** (27. ** (1. / 3.)))",
        "2. + (-1. ** 9007199254740993.5)",
        // Too large an exponent for the error of a double.
        "3. - (-1. ** 9007199254740993.)",
        // Different numbers that underflow.
        "(1.E-200 ** 65) - (-1.E-200 ** 65)",
        // Angles without a meaningful last turn, and the jump of ATG.
        "1. + (SIN (R * 1800.))",
        "200. + (ATG ((1.0000000000000002 ** 0.5) - (1. ** 0.5)) (-1.))",
    ] {
        let e = fails(&written(&[k], &["1."], "SIMULTANE 0. 1"), ErrorKind::Value).to_string();
        assert!(e.contains("arrondi"), "{k}: {e}");
    }
}

/// `SIN 180.` is computed, but is zero: so are its positive powers, computed or not.
#[test]
fn powers_of_computed_zeros_are_zero() {
    for zero in ["(SIN 180.)", "(SIN 0.)", "(COS 90.)", "(LOG 1.)", "(SQRT 0.)", "0.", "(-0.)"] {
        for n in ["(16. ** 0.25)", "(0.0625 ** 0.25)", "(4. ** 0.5)", "2.", "3", "0.5"] {
            let k = format!("{zero} ** {n}");
            assert_eq!(ok(&written(&[&k], &["1."], "SIMULTANE 0. 1")).real("F"), 0.0, "{k}");
            close(ok(&written(&[&k, "4."], &["1."], "SIMULTANE 0. 1")).real("F"), 2.0 * HERTZ, 1e-9);
        }
        for k in [format!("{zero} ** {zero}"), format!("-2. ** {zero}")] {
            close(ok(&written(&[&k], &["1."], "SIMULTANE 0. 1")).real("F"), HERTZ, 1e-9);
        }
        for n in ["(-2.)", "(0. - (16. ** 0.25))"] {
            fails(&written(&[&format!("{zero} ** {n}")], &["1."], "SIMULTANE 0. 1"), ErrorKind::Arithmetic);
        }
    }
    // This one may be negative, and the exponent not whole.
    let unsure = "4. + (((1.0000000000000002 ** 0.5) - (1. ** 0.5)) ** (16. ** 0.25))";
    fails(&written(&[unsure], &["1."], "SIMULTANE 0. 1"), ErrorKind::Value);
}

/// `2. ** (-1075)` is half the smallest double, and is rounded to zero.
#[test]
fn powers_that_underflow_are_not_rigid_modes() {
    for k in ["2. ** (-1075)", "2. ** (-1076)", "0.5 ** 1075", "4. ** (-537.5)", "EXP (-746.)"] {
        for k in [k.to_owned(), format!("({k}) * 1.E300"), format!("0. - ({k})")] {
            let e = fails(&written(&[&k], &["1."], "SIMULTANE 0. 1"), ErrorKind::Value).to_string();
            assert!(e.contains("arrondi"), "{k}: {e}");
        }
        close(ok(&written(&[k, "4."], &["1."], "SIMULTANE 0. 1")).real("F"), 2.0 * HERTZ, 1e-9);
    }
}

/// `ATG (-0.) (-1.)` is -180 for `MESS`, so it is for `VIBR`.
#[test]
fn angles_follow_the_sign_of_zeros() {
    for zero in ["0.", "(-0.)", "(0. * (-1.))", "(SIN 180.)"] {
        for x in ["1.", "-1.", "0.", "(-0.)", "(4. ** 0.5)", "(0. - (4. ** 0.5))"] {
            let angle = format!("ATG {zero} ({x})");
            let shown = ok(&format!("X = {angle} ;")).real("X");
            // In a sum, whatever the sign of the angle.
            let f = ok(&written(&["400.", &angle], &["1."], "SIMULTANE 0. 1")).real("F");
            close(f, (400.0 + shown).sqrt() * HERTZ, 1e-9);
            let gone = format!("({angle}) - ({angle})");
            assert_eq!(ok(&written(&[&gone], &["1."], "SIMULTANE 0. 1")).real("F"), 0.0, "{angle}");
        }
    }
    for (k, truth) in [
        ("(ATG 0. (-1.)) - (ATG (-0.) (-1.))", 360.0),
        ("(ATG 0. (-0.)) - (ATG 0. 0.)", 180.0),
        ("(ATG 0. (-0.)) - (ATG (-0.) (-0.))", 360.0),
        ("(ATG 0. (-1.)) + (ATG (-0.) (-1.))", 0.0),
        ("(ATG 0. 1.) - (ATG (-0.) 1.)", 0.0),
        ("(ATG 0. 0.) - (ATG (-0.) 0.)", 0.0),
        // Exact zeros whose doubles are not, on the side of the exact angle.
        ("ATG (0.1 + 0.2 - 0.3) (-1.)", 180.0),
        ("4. + (ATG (0.3 - 0.1 - 0.2) 1.)", 4.0),
    ] {
        let f = ok(&written(&[k], &["1."], "SIMULTANE 0. 1")).real("F");
        close(f, f64::sqrt(truth) * HERTZ, 1e-9);
    }
    // On the other side.
    for k in ["ATG (0.3 - 0.1 - 0.2) (-1.)", "ATG (0.1 + 0.2 - 0.3) 0.", "ATG 0. (0.3 - 0.1 - 0.2)"] {
        let k = format!("400. + ({k})");
        let e = fails(&written(&[&k], &["1."], "SIMULTANE 0. 1"), ErrorKind::Value).to_string();
        assert!(e.contains("arrondi"), "{k}: {e}");
    }
}

/// Moduli, sections and inertias are judged as springs are.
#[test]
fn materials_of_equal_doubles_are_not_the_same() {
    let start = "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; Q = 1. 2. ; L = DROI 1 P Q ; BL = BLOQ UY L ;
         A = 1.0000000000000002 ** 0.5 ; B = 1. ** 0.5 ;";
    let bars = format!("{start} MO = MODE L MECANIQUE ELASTIQUE BARR ;");
    let end = "T = (VIBR SIMULTANE 0. 2 K ('MASS' UX 1.E-16 L)) . MODES ; F = T . 2 . FREQUENCE ;";
    let bar = |young: &str, section: &str| format!("(RIGI MO (MATE MO YOUN ({young}) SECT ({section})))");
    for k in [
        bar("A - B", "1."),
        bar("A", "1.") + " ET " + &bar("-1. * B", "1."),
        bar("1.", "A") + " ET " + &bar("-1.", "B"),
        format!(
            "(RIGI MO ((MATE MO YOUN A) ET (MATE MO YOUN B) ET (MATE MO SECT 1.))) ET {}",
            bar("-1. * A", "1.")
        ),
    ] {
        let e = fails(&format!("{bars} K = {k} ET BL ; {end}"), ErrorKind::Value).to_string();
        assert!(e.contains("la rigidite d'un mode"), "{k}: {e}");
    }
    let same = [bar("A", "1."), bar("-1. * A", "1."), bar("4.E-16", "1.")].join(" ET ");
    let r = ok(&format!("{bars} K = {same} ET BL ; {end}"));
    close(r.real("F"), (2.0 * 4.0 / 5f64.powf(1.5)).sqrt() * HERTZ, 1e-9);
    // A parameter the matrix is not proportional to, whose value is all error.
    let e = fails(
        &format!(
            "{start} MO = MODE L MECANIQUE ELASTIQUE POUT ;
             K = RIGI MO (MATE MO YOUN 1. NU 0.3 SECT 1. INRZ (A - B)) ;
             T = VIBR SIMULTANE 0. 2 K ('MASS' UX UY RZ 1. L) ;"
        ),
        ErrorKind::Value,
    );
    assert!(e.to_string().contains("une rigidite"), "{e}");
}

/// A file keeps which numbers come from the same computation.
#[test]
fn saved_computations_stay_told_apart() {
    let file = std::env::temp_dir().join(format!("gibiane-source-{}.sauv", std::process::id()));
    let path = file.display();
    let saved = format!(
        "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; A = 1.0000000000000002 ** 0.5 ; B = 1. ** 0.5 ;
         KA = RIGI UX A P ; KB = RIGI UX B P ; OPTI SAUV '{path}' ; SAUV P A B KA KB ;
         OUBL A ; OUBL B ; OUBL KA ; OUBL KB ; OPTI REST '{path}' ; REST ; M = 'MASS' UX 1.E-16 P ;"
    );
    let first =
        |k: &str| format!("{saved} T = (VIBR SIMULTANE 0. 1 ({k}) M) . MODES ; F = T . 1 . FREQUENCE ;");
    assert_eq!(ok(&first("KA ET (RIGI UX (-1. * A) P)")).real("F"), 0.0);
    for k in ["KA ET (KB * (-1.))", "KA ET (RIGI UX (-1. * B) P)", "RIGI UX (A - B) P"] {
        let e = fails(&first(k), ErrorKind::Value).to_string();
        assert!(e.contains("la rigidite d'un mode"), "{k}: {e}");
    }
    std::fs::remove_file(&file).unwrap();
}

/// What `SAUV` writes, `REST` reads with all its digits.
#[test]
fn saved_terms_keep_all_their_digits() {
    let file = std::env::temp_dir().join(format!("gibiane-exact-{}.sauv", std::process::id()));
    let path = file.display();
    let r = ok(&format!(
        "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; Q = 1. 2. ; L = DROI 1 P Q ; B = -9999999999999998. ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 1.E16 SECT 1. ; MB = MATE MO YOUN B SECT 1. ;
         K = (RIGI UX 1.E16 P) ET (RIGI UX 1.E16 Q) ; BL = BLOQ UY L ;
         OPTI SAUV '{path}' ; SAUV P Q L B MO MA MB K BL ;
         OUBL B ; OUBL MA ; OUBL MB ; OUBL K ; OPTI REST '{path}' ; REST ;
         K1 = K ET (RIGI UX B L) ; T = (VIBR SIMULTANE 0. 1 K1 ('MASS' UX 1. L)) . MODES ; F = T . 1 . FREQUENCE ;
         K2 = (RIGI MO MA) ET (RIGI MO MB) ET BL ;
         T = (VIBR SIMULTANE 0. 2 K2 ('MASS' UX 1. L)) . MODES ; G = T . 2 . FREQUENCE ;"
    ));
    std::fs::remove_file(&file).unwrap();
    close(r.real("F"), 2f64.sqrt() * HERTZ, 1e-9);
    // Modulus 2, squared cosine 1/5, two masses of 1.
    close(r.real("G"), (4.0 / 5f64.powf(1.5)).sqrt() * HERTZ, 1e-9);
}

/// Bars whose moduli cancel leave the bar of what remains, inclined or not.
#[test]
fn moduli_that_cancel_leave_their_exact_difference() {
    for (end, cosine, length) in
        [("1. 0.", 1.0, 1.0), ("1. 2.", 0.2, 5f64.sqrt()), ("0.3 0.7", 9.0 / 58.0, 0.58f64.sqrt())]
    {
        let expected = (2.0 * 4.0 * cosine / length).sqrt() * HERTZ;
        for (moduli, mass) in [
            (["1.E16", "2.E16", "4.", "-3.E16"], "1."),
            (["1.E13", "2.E13", "4.E-3", "-3.E13"], "1.E-3"),
            (["1.E30", "2.E30", "4.", "-3.E30"], "1."),
        ] {
            for moduli in orders(&moduli) {
                let bars: Vec<_> =
                    moduli.iter().map(|y| format!("(RIGI MO (MATE MO YOUN {y} SECT 1.))")).collect();
                let r = ok(&format!(
                    "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = {end} ; L = DROI 1 A B ;
                     MO = MODE L MECANIQUE ELASTIQUE BARR ; K = {} ET (BLOQ UY L) ;
                     T = (VIBR SIMULTANE 0. 2 K ('MASS' UX {mass} L)) . MODES ;
                     F1 = T . 1 . FREQUENCE ; F2 = T . 2 . FREQUENCE ;",
                    bars.join(" ET ")
                ));
                assert_eq!(r.real("F1"), 0.0, "{moduli:?}");
                close(r.real("F2"), expected, 1e-9);
            }
        }
    }
}

/// The product of the modulus and of the section counts, not each of them.
#[test]
fn sections_and_densities_that_cancel_leave_their_exact_difference() {
    let two = |k: &str, m: &str| {
        ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 2. ; L = DROI 1 A B ; MO = MODE L MECANIQUE ELASTIQUE BARR ;
             T = (VIBR SIMULTANE 0. 2 ({k} ET (BLOQ UY L)) {m}) . MODES ; F = T . 2 . FREQUENCE ;"
        ))
        .real("F")
    };
    let expected = (2.0 * 4.0 / 5f64.powf(1.5)).sqrt() * HERTZ;
    let bar = |young: &str, section: &str| format!("(RIGI MO (MATE MO YOUN {young} SECT {section}))");
    let k = [bar("1.E16", "2."), bar("4.", "1."), bar("-2.E16", "1.")];
    for k in orders(&[&k[0], &k[1], &k[2]]) {
        let k: Vec<&str> = k.iter().map(|k| k.as_str()).collect();
        close(two(&k.join(" ET "), "('MASS' UX 1. L)"), expected, 1e-9);
    }
    // Consistent mass of one bar: its second mode only stretches it.
    let one = |rho: &str, section: &str| format!("(MASS MO (MATE MO RHO {rho} SECT {section}))");
    let light = two(&bar("4.", "1."), &one("2.", "1."));
    let m = [one("1.E16", "1."), one("-4999999999999999.", "2.")].join(" ET ");
    let m = format!("({m})");
    close(two(&bar("4.", "1."), &m), light, 1e-9);
}

/// The round-off of a stiff structure does not hide the soft springs that hold
/// it: a spring of 4 on a bar of 1e16 was 0 Hz.
#[test]
fn soft_springs_hold_stiff_structures() {
    let f = |k: f64| k.abs().sqrt().copysign(k) * HERTZ;
    for young in ["1.E10", "1.E16", "1.E20", "1.E22"] {
        for end in ["1. 0.", "1. 2.", "0.3 0.7"] {
            for (k, m, spring) in [(4.0, 1.0, "A"), (4e-3, 1e-3, "B"), (-4.0, 1.0, "A")] {
                for request in ["SIMULTANE 0. 1", "PROCHE 0.2", "INTERVALLE (-0.3) 0.3"] {
                    let r = ok(&format!(
                        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = {end} ; L = DROI 1 A B ;
                         MO = MODE L MECANIQUE ELASTIQUE BARR ;
                         K = (RIGI MO (MATE MO YOUN {young} SECT 1.)) ET (RIGI UX ({k:E}) {spring}) ET (BLOQ UY L) ;
                         T = (VIBR {request} K ('MASS' UX {m:E} L)) . MODES ; F = T . 1 . FREQUENCE ;"
                    ));
                    close(r.real("F"), f(k / (2.0 * m)), 1e-7);
                }
            }
        }
        // Two structures whose modes were both lost, and rotations.
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 5. 0. ; D = 6. 0. ; L = (DROI 3 A B) ET (DROI 1 C D) ;
             MO = MODE L MECANIQUE ELASTIQUE BARR ;
             K = (RIGI MO (MATE MO YOUN {young} SECT 1.)) ET (RIGI UX 4. A) ET (RIGI UX 9. D) ET (BLOQ UY L) ;
             T = (VIBR SIMULTANE 0. 2 K ('MASS' UX 1. L)) . MODES ; F1 = T . 1 . FREQUENCE ; F2 = T . 2 . FREQUENCE ;
             T = (VIBR SIMULTANE 0.35 1 K ('MASS' UX 1. L)) . MODES ; F3 = T . 1 . FREQUENCE ; N3 = T . 1 . NUMERO_MODE ;"
        ));
        close(r.real("F1"), f(1.0), 1e-7);
        close(r.real("F2"), f(4.5), 1e-7);
        close(r.real("F3"), f(4.5), 1e-7);
        assert_eq!(r.int("N3"), 2);
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 0.3 0.7 ;
             L = (DROI 1 A B) ET (DROI 1 B C) ET (DROI 1 C A) ; MO = MODE L MECANIQUE ELASTIQUE BARR ;
             K = (RIGI MO (MATE MO YOUN {young} SECT 1.)) ET (RIGI UX UY 4. L) ;
             T = (VIBR SIMULTANE 0. 3 K ('MASS' UX UY 1. L)) . MODES ;
             F1 = T . 1 . FREQUENCE ; F2 = T . 2 . FREQUENCE ; F3 = T . 3 . FREQUENCE ;"
        ));
        for name in ["F1", "F2", "F3"] {
            close(r.real(name), f(4.0), 1e-7);
        }
    }
}

/// A spring too soft even for the energies, next to a bar 1e25 times stiffer, is in doubt, not forgotten.
#[test]
fn a_spring_beyond_reach_is_never_a_rigid_mode() {
    for spring in [1e-4_f64, 1e-10, 1e-14, 1e-17, 1e-20, 1e-30] {
        for end in ["1. 0.", "1. 2.", "0.3 0.7"] {
            let (report, _) = listing(&format!(
                "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = {end} ; L = DROI 1 A B ; MO = MODE L MECANIQUE ELASTIQUE BARR ;
                 K = (RIGI MO (MATE MO YOUN 1.E16 SECT 1.)) ET (RIGI UX {spring:E} A) ET (BLOQ UY L) ;
                 T = (VIBR SIMULTANE 0. 1 K ('MASS' UX 1. L)) . MODES ; F = T . 1 . FREQUENCE ;"
            ));
            match &report.error {
                Some(e) => assert!(e.to_string().contains("se perd dans l'arrondi"), "{e}"),
                None => close(report.real("F"), (spring / 2.0).sqrt() * HERTZ, 1e-6),
            }
        }
    }
}

/// Free solids, beams and shells keep exactly six rigid modes, far from the
/// origin and in any direction.
#[test]
fn free_structures_have_exact_rigid_modes() {
    let solid = "MECANIQUE ELASTIQUE ISOTROPE";
    let cases = [
        ("CUB8", "((DROI 4 A B) TRAN 3 (-0.4 0.9 0.1)) VOLU TRAN 2 (0.1 0.2 1.3)", solid, ""),
        ("SEG2", "DROI 60 A B", "MECANIQUE ELASTIQUE POUT", "SECT 1.E-2 INRY 3.E-6 INRZ 8.E-6 TORS 5.E-6"),
        ("SEG2", "DROI 60 A B", "MECANIQUE ELASTIQUE TIMO", "SECT 1.E-2 INRY 3.E-6 INRZ 8.E-6 TORS 5.E-6"),
        ("TRI3", "(DROI 6 A B) TRAN 4 (-0.4 0.9 0.1)", "MECANIQUE ELASTIQUE DKT", "EPAI 0.01"),
        ("QUA4", "(DROI 6 A B) TRAN 4 (-0.4 0.9 0.1)", "MECANIQUE ELASTIQUE COQ4", "EPAI 0.01"),
    ];
    for (element, mesh, law, section) in cases {
        for (a, b) in [("0. 0. 0.", "1.8 0. 0."), ("1000.3 -400.1 77.", "1002.1 -399.2 77.7")] {
            let read: String = (1..=7).map(|i| format!(" F{i} = T . {i} . FREQUENCE ;")).collect();
            let r = ok(&format!(
                "OPTI DIME 3 ELEM {element} ; A = {a} ; B = {b} ; S = {mesh} ; MO = MODE S {law} ;
                 MA = MATE MO YOUN 2.1E11 NU 0.3 RHO 7800. {section} ;
                 T = (VIBR SIMULTANE 0. 7 (RIGI MO MA) (MASS MO MA)) . MODES ;{read}"
            ));
            (1..=6).for_each(|i| assert_eq!(r.real(&format!("F{i}")), 0.0, "{element} {law} {a}"));
            assert!(r.real("F7") > 1.0, "{element} {law} {a}");
        }
    }
}

/// Two unknowns joined by a spring, and a third one free of any: large springs
/// that cancel together change neither the rigid modes nor the others.
#[test]
fn springs_that_cancel_together_between_several_unknowns() {
    let bar = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ; C = 5. 0. ;
         MO = MODE L MECANIQUE ELASTIQUE BARR ; K = RIGI MO (MATE MO YOUN 2. SECT 1.) ;
         KG = RIGI MO (MATE MO YOUN 3.E17 SECT 1.) ; KD = KG * (-2.) ; KC = RIGI UX 0. C ;
         BL = BLOQ UY L ; PT = L ET (MANU POI1 C) ; M = 'MASS' UX 1. PT ;
         MG = 'MASS' UX 1.E16 PT ; MD = MG * (-2.) ;";
    for (k, m) in
        [("KG ET K ET KG ET KD", "MG ET M ET MD ET MG"), ("KD ET KG ET KG ET K", "MD ET M ET MG ET MG")]
    {
        let r = ok(&format!(
            "{bar} T = (VIBR SIMULTANE 0. 3 ({k} ET KC ET BL) ({m})) . MODES ;
             F1 = T . 1 . FREQUENCE ; F2 = T . 2 . FREQUENCE ; F3 = T . 3 . FREQUENCE ;"
        ));
        assert_eq!((r.real("F1"), r.real("F2")), (0.0, 0.0), "{k}");
        close(r.real("F3"), 2.0 * HERTZ, 1e-9);
    }
}

/// A stiff bar and its opposite around a soft one, free then held by a spring.
#[test]
fn opposite_bars_keep_rigid_and_small_modes() {
    for order in [
        "KG ET K ET KD",
        "KG ET KD ET K",
        "KD ET K ET KG",
        "KG ET K ET KG ET KD ET KD",
        "KG ET KG ET K ET KE",
    ] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 2. ; L = DROI 6 A B ; MO = MODE L MECANIQUE ELASTIQUE BARR ;
             K = RIGI MO (MATE MO YOUN 3. SECT 1.) ; KG = RIGI MO (MATE MO YOUN 3.E17 SECT 1.) ; KD = KG * (-1.) ; KE = KG * (-2.) ;
             M = 'MASS' UX 1. L ; BL = BLOQ UY L ; KS = {order} ;
             T1 = (VIBR SIMULTANE 0. 2 (KS ET BL) M) . MODES ; F1 = T1 . 1 . FREQUENCE ; F2 = T1 . 2 . FREQUENCE ;
             T0 = (VIBR SIMULTANE 0. 2 (K ET BL) M) . MODES ; G2 = T0 . 2 . FREQUENCE ;
             T3 = (VIBR SIMULTANE 0. 1 (KS ET BL ET (RIGI UX 1.E-6 L)) M) . MODES ; F3 = T3 . 1 . FREQUENCE ;"
        ));
        assert_eq!(r.real("F1"), 0.0, "{order}");
        close(r.real("F2"), r.real("G2"), 1e-9);
        close(r.real("F3"), 1e-3 * HERTZ, 1e-7);
    }
}

#[test]
fn a_small_eigenvalue_survives_next_to_a_huge_one() {
    for stiff in [1e9, 1e15, 1e20, 1e25] {
        let high = f64::sqrt(stiff) * HERTZ;
        let wide = format!("{:E}", 2.0 * high);
        check_springs(&[1.0, stiff], "PROCHE 0.", &[HERTZ]);
        check_springs(&[1.0, stiff], "SIMULTANE 0. 1", &[HERTZ]);
        check_springs(&[1.0, stiff], "SIMULTANE 0. 2", &[HERTZ, high]);
        check_springs(&[1.0, stiff], &format!("SIMULTANE {wide} 2"), &[HERTZ, high]);
        check_springs(&[1.0, stiff], "INTERVALLE 0. 1.", &[HERTZ]);
        check_springs(&[1.0, stiff], &format!("INTERVALLE 0. {wide}"), &[HERTZ, high]);
        check_springs(&[1.0, stiff], &format!("INTERVALLE 0.5 {wide}"), &[high]);
        check_springs(&[-1.0, 0.0, 1.0, stiff], &format!("INTERVALLE 0. {wide}"), &[0.0, HERTZ, high]);
        check_springs(
            &[-1.0, 0.0, 1.0, stiff],
            &format!("INTERVALLE (-1.) {wide}"),
            &[-HERTZ, 0.0, HERTZ, high],
        );
        check_springs(&[0.0, 1.0, stiff], "SIMULTANE 0. 3", &[0.0, HERTZ, high]);
    }
}

/// `RELA` with a tiny coefficient still binds its unknown once the large one is
/// blocked.
#[test]
fn small_relation_coefficients_are_kept() {
    let head = "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; K = RIGI DEPL 1. P ; BL = BLOQ UX P ; F = FORC FY 1. P ;";
    for tiny in ["1.", "1.E-6", "1.E-12", "1.E-15", "(-1.E-12)", "1.E-30"] {
        let r = ok(&format!(
            "{head} RL = RELA 1. UX P + {tiny} UY P ; U = RESO (K ET BL ET RL) F ;
             HX = EXTR U UX P ; HY = EXTR U UY P ; V = RESO (K ET BL ET RL) (F ET (DEPI RL (3. * {tiny}))) ;
             WY = EXTR V UY P ; SY = EXTR (REAC RL V) FY P ;"
        ));
        assert!(r.real("HX").abs() < 1e-14 && r.real("HY").abs() < 1e-14, "{tiny}: {}", r.real("HY"));
        close(r.real("WY"), 3.0, 1e-12);
        close(r.real("SY"), 3.0 - 1.0, 1e-12);
    }
    // Two relations that differ by a tiny coefficient only.
    let r = ok(&format!(
        "{head} R1 = RELA UX P + 1.E-12 UY P ; R2 = RELA UX P + 2.E-12 UY P ; U = RESO (K ET R1 ET R2) F ;
         HY = EXTR U UY P ;"
    ));
    assert!(r.real("HY").abs() < 1e-3, "{}", r.real("HY"));
}

/// Cancellation is judged column by column: the unit `UX` terms must not hide
/// the 5 % difference between two tiny `UY` coefficients.
#[test]
fn close_tiny_relation_coefficients_stay_independent() {
    let head = "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; K = RIGI DEPL 1. P ; F = FORC FY 1. P ;
         R1 = RELA UX P + 1.E-12 UY P ;";
    let read = "HX = EXTR U UX P ; HY = EXTR U UY P ;";
    let r = ok(&format!("{head} R2 = RELA UX P + 1.05E-12 UY P ; U = RESO (K ET R1 ET R2) F ; {read}"));
    assert!(r.real("HX").abs() < 1e-12 && r.real("HY").abs() < 1e-12, "{}", r.real("HY"));
    // A multiple of the first relation is the same condition.
    for k in ["2.", "3."] {
        let twice = format!("{head} R2 = RELA {k} UX P + ({k} * 1.E-12) UY P ; KT = K ET R1 ET R2 ;");
        let r = ok(&format!("{twice} U = RESO KT F ; {read}"));
        close(r.real("HY"), 1.0, 1e-12);
        close(r.real("HX"), -1e-12, 1e-12);
        let values = format!("(DEPI R1 0.5) ET (DEPI R2 ({k} * 0.5))");
        let r = ok(&format!("{twice} U = RESO KT (F ET {values}) ; {read}"));
        close(r.real("HX") + 1e-12 * r.real("HY"), 0.5, 1e-12);
        fails(
            &format!("{twice} U = RESO KT (F ET (DEPI R1 0.5) ET (DEPI R2 0.5)) ;"),
            ErrorKind::IncompatibleConstraints,
        );
    }
}

/// `R2 - R1 = d R3`: which two of the three relations come first, and the
/// rounding of `15 / 22`, must not change what they impose.
#[test]
fn redundant_relations_do_not_depend_on_their_order() {
    let head = "OPTI DIME 3 ELEM SEG2 ; P = 0. 0. 0. ; K = RIGI DEPL 1. P ; F = FORC FZ 1. P ;";
    let read = "HX = EXTR U UX P ; HY = EXTR U UY P ; HZ = EXTR U UZ P ;";
    let orders = [[1, 2, 3], [1, 3, 2], [2, 1, 3], [2, 3, 1], [3, 1, 2], [3, 2, 1]];
    for exponent in [4, 20, 26, 44] {
        let d = 0.5_f64.powi(exponent);
        let relations = |last: f64| {
            format!(
                "{head} R1 = RELA 22. UX P + 15. UY P ;
                 R2 = RELA 22. UX P + {:E} UY P + {:E} UZ P ; R3 = RELA 1. UY P + {last:E} UZ P ;",
                15.0 + d,
                d * d
            )
        };
        for [a, b, c] in orders {
            let system = format!("KT = K ET R{a} ET R{b} ET R{c} ;");
            // UY = -d UZ and UX = 15 d UZ / 22: one free unknown.
            let r = ok(&format!("{} {system} U = RESO KT F ; {read}", relations(d)));
            let z = 1.0 / (1.0 + d * d * (1.0 + (15.0_f64 / 22.0).powi(2)));
            close(r.real("HZ"), z, 1e-12);
            close(r.real("HY"), -d * z, 1e-12);
            close(r.real("HX"), 15.0 * d * z / 22.0, 1e-12);
            // Values satisfied by UX = 0, UY = 1, UZ = 0, then R3 off by one.
            let values = format!("(DEPI R1 15.) ET (DEPI R2 {:E})", 15.0 + d);
            let r = ok(&format!(
                "{} {system} U = RESO KT (F ET {values} ET (DEPI R3 1.)) ; {read}",
                relations(d)
            ));
            close(r.real("HY") + d * r.real("HZ"), 1.0, 1e-12);
            close(22.0 * r.real("HX") + 15.0 * r.real("HY"), 15.0, 1e-12);
            if exponent <= 20 {
                fails(
                    &format!("{} {system} U = RESO KT (F ET {values} ET (DEPI R3 2.)) ;", relations(d)),
                    ErrorKind::IncompatibleConstraints,
                );
                // A third relation that is not implied leaves nothing free.
                let r = ok(&format!("{} {system} U = RESO KT F ; {read}", relations(2.0 * d)));
                assert!(r.real("HZ").abs() < 1e-9, "{a}{b}{c}: {}", r.real("HZ"));
            }
        }
    }
}

/// Rigid links around closed loops repeat each other up to the rounding of the
/// distances between points.
#[test]
fn rounded_redundant_links_are_accepted() {
    let links = ["A ET B", "B ET C", "C ET D", "A ET C", "B ET D", "A ET D"];
    let displacement = |relations: &[&str]| {
        let relations: String =
            relations.iter().map(|l| format!(" ET (RELA CORI DEPL ROTA ({l}))")).collect();
        ok(&format!(
            "OPTI DIME 3 ELEM SEG2 ; A = 0.1 0.7 0.3 ; B = 1.3 0.013 0.6 ; C = 0.37 2.9 0.011 ; D = 7.7 0.9 3.1 ;
             S = A ET B ET C ET D ; KT = (RIGI DEPL 1. S) ET (RIGI ROTA 1. S){relations} ;
             U = RESO KT (FORC FX 1. B) ; HD = EXTR U UY D ;"
        ))
        .real("HD")
    };
    let expected = displacement(&["A ET B", "A ET C", "A ET D"]);
    assert!(expected.abs() > 1e-3);
    for shift in 0..links.len() {
        let mut order = links;
        order.rotate_left(shift);
        close(displacement(&order), expected, 1e-10);
    }
}
