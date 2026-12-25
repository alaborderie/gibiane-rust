//! `PREC` on bar models, against closed-form losses.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::ErrorKind;

/// A straight cable of 10 m in five bars, `SECT` 1.E-3.
const CABLE: &str = "OPTI DIME 2 MODE PLAN CONT ELEM SEG2 ; A = 0. 0. ; B = 10. 0. ; L = DROI 5 A B ;
    MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 2.E11 NU 0.3 SECT 1.E-3 ;";

/// Mean of `p0 exp(-k s)` over `[a, b]`.
fn mean(p0: f64, k: f64, a: f64, b: f64) -> f64 {
    p0 * ((-k * a).exp() - (-k * b).exp()) / (k * (b - a))
}

/// Largest and smallest force, and largest stress, of the field `P`.
const READ: &str = "HI = MAXI (EXCO EFFX P) ; LO = MINI (EXCO EFFX P) ; SM = MAXI (EXCO SMXX P) ;";

#[test]
fn without_a_table_nothing_is_lost() {
    let r = ok(&format!("{CABLE} P = PREC MO MA 1.E6 ; {READ}"));
    close(r.real("HI"), 1e6, 1e-12);
    close(r.real("LO"), 1e6, 1e-12);
    close(r.real("SM"), 1e9, 1e-12);
}

/// `F0 exp(-PHIF s)`, `s` from the stressed end: the last point of the line,
/// unless `POIN1` names the first.
#[test]
fn wobble_on_a_straight_cable() {
    let table = "T = TABL ; T.'PHIF' = 0.05 ; T.'RH10' = 0. ;";
    for anchor in ["", "A", "B"] {
        let r = ok(&format!(
            "{CABLE} {table} P = PREC MO MA 1.E6 T {anchor} ; {READ}
             F = BSIG MO P MA ; FA = EXTR F FX A ; FB = EXTR F FX B ; S = MAXI (RESU F) ;"
        ));
        let (near, far) = (mean(1e6, 0.05, 0.0, 2.0), mean(1e6, 0.05, 8.0, 10.0));
        close(r.real("HI"), near, 1e-12);
        close(r.real("LO"), far, 1e-12);
        close(r.real("SM"), near / 1e-3, 1e-12);
        // Each end holds the tension of its element: the cable is in equilibrium.
        let (at_a, at_b) = if anchor == "A" { (near, far) } else { (far, near) };
        close(r.real("FA"), -at_a, 1e-12);
        close(r.real("FB"), at_b, 1e-12);
        assert!(r.real("S").abs() < 1e-6);
    }
}

/// Angle and length together: `F0 exp(-FF alpha - PHIF s)` on an arc of radius R,
/// with the defaults of the notice for the coefficients left out.
#[test]
fn friction_on_an_arc_with_the_default_coefficients() {
    let r = ok(&format!(
        "OPTI DIME 2 MODE PLAN CONT ELEM SEG2 ; O = 0. 0. ; A = 10. 0. ; B = 0. 10. ;
         L = CERC 8 A O B ; MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 2.E11 SECT 1.E-3 ;
         T = TABL ; T.'RH10' = 0. ; P = PREC MO MA 1.E6 T A ; {READ}"
    ));
    let k = 0.18 / 10.0 + 0.002;
    let arc = 10.0 * std::f64::consts::FRAC_PI_2 / 8.0;
    close(r.real("HI"), mean(1e6, k, 0.0, arc), 1e-12);
    close(r.real("LO"), mean(1e6, k, 7.0 * arc, 8.0 * arc), 1e-12);
}

#[test]
fn draw_in_without_friction_and_with_it() {
    // `g E A / L` everywhere.
    let r = ok(&format!(
        "{CABLE} T = TABL ; T.'FF' = 0. ; T.'PHIF' = 0. ; T.'RH10' = 0. ; T.'GANC' = 0.002 ;
         P = PREC MO MA 1.E6 T ; {READ}"
    ));
    let loss = 0.002 * 2e11 * 1e-3 / 10.0;
    close(r.real("HI"), 1e6 - loss, 1e-12);
    close(r.real("LO"), 1e6 - loss, 1e-12);
    // A short slip is taken up within `lp`, where the friction is reversed:
    // `F0 (1 - exp(-phi lp))^2 / phi = g E A`, here `lp = 2`, an element end.
    let phi: f64 = 0.05;
    let slip = 1e6 * (1.0 - (-phi * 2.0).exp()).powi(2) / phi / 2e8;
    let r = ok(&format!(
        "{CABLE} T = TABL ; T.'PHIF' = 0.05 ; T.'RH10' = 0. ; T.'GANC' = {slip:?} ;
         P = PREC MO MA 1.E6 T A ; {READ} F = BSIG MO P MA ; FA = EXTR F FX A ; FB = EXTR F FX B ;"
    ));
    // Behind `lp`: `F0 exp(-phi (2 lp - s))`.
    close(r.real("FA"), -mean(1e6 * (-phi * 4.0).exp(), -phi, 0.0, 2.0), 1e-9);
    close(r.real("FB"), mean(1e6, phi, 8.0, 10.0), 1e-9);
    close(r.real("HI"), mean(1e6, phi, 2.0, 4.0), 1e-9);
}

/// `0.06 RH10 (sigma / FPRG - RMU0)`, nothing below `RMU0`.
#[test]
fn relaxation_of_the_steel() {
    let base = format!("{CABLE} T = TABL ; T.'FF' = 0. ; T.'PHIF' = 0. ;");
    let r = ok(&format!("{base} P = PREC MO MA 1.E6 T ; {READ}"));
    let relaxed = |f: f64| f * (1.0 - 0.15 * (f / 1e-3 / 1700e6 - 0.43).max(0.0));
    close(r.real("HI"), relaxed(1e6), 1e-12);
    let r = ok(&format!("{base} P = PREC MO MA 5.E5 T ; {READ}"));
    close(r.real("HI"), 5e5, 1e-12);
    let r = ok(&format!(
        "{base} T.'RMU0' = 0.5 ; T.'FPRG' = 1.5E9 ; T.'RH10' = 8. ; P = PREC MO MA 1.E6 T ; {READ}"
    ));
    close(r.real("HI"), 1e6 * (1.0 - 0.48 * (1e9 / 1.5e9 - 0.5)), 1e-12);
    // After the draw-in, on the force it leaves.
    let r = ok(&format!("{base} T.'GANC' = 0.002 ; P = PREC MO MA 1.E6 T ; {READ}"));
    close(r.real("HI"), relaxed(1e6 - 0.002 * 2e8 / 10.0), 1e-12);
}

#[test]
fn two_ends_two_cables_and_initial_stresses() {
    let table = "T = TABL ; T.'PHIF' = 0.05 ; T.'RH10' = 0. ;";
    // From both ends, symmetric about the middle.
    let r = ok(&format!(
        "{CABLE} {table} P = PREC MO MA 1.E6 T (A ET B) ; {READ}
         F = BSIG MO P MA ; FA = EXTR F FX A ; FB = EXTR F FX B ;"
    ));
    close(r.real("FA"), -mean(1e6, 0.05, 0.0, 2.0), 1e-12);
    close(r.real("FB"), mean(1e6, 0.05, 0.0, 2.0), 1e-12);
    // The middle element is symmetric about the meeting point.
    close(r.real("LO"), mean(1e6, 0.05, 4.0, 5.0), 1e-12);
    // Two cables of one model, each from its last point.
    let r = ok(&format!(
        "{CABLE} C = 0. 1. ; D = 4. 1. ; L2 = DROI 2 C D ; M2 = MODE (L ET L2) MECANIQUE ELASTIQUE BARR ;
         N2 = MATE M2 YOUN 2.E11 SECT 1.E-3 ; {table} P = PREC M2 N2 1.E6 T ;
         F = BSIG M2 P N2 ; FB = EXTR F FX B ; FD = EXTR F FX D ; FC = EXTR F FX C ;"
    ));
    close(r.real("FB"), mean(1e6, 0.05, 0.0, 2.0), 1e-12);
    close(r.real("FD"), mean(1e6, 0.05, 0.0, 2.0), 1e-12);
    close(r.real("FC"), -mean(1e6, 0.05, 2.0, 4.0), 1e-12);
    // `PRE0` is added, and said so.
    let (report, _) = listing(&format!("{CABLE} Q = PREC MO MA 2.E5 ; P = PREC MO MA 1.E6 Q ; {READ}"));
    assert!(report.error.is_none(), "{:?}", report.error);
    assert!(report.warnings.iter().any(|w| w.contains("PRE0")), "{:?}", report.warnings);
    close(report.real("HI"), 1.2e6, 1e-12);
    close(report.real("SM"), 1.2e9, 1e-12);
}

#[test]
fn bad_operands_are_refused() {
    use ErrorKind::{Operand, Unsupported, Value};
    let cases = [
        ("P = PREC MO MA -1. ;", Value, "F1"),
        ("P = PREC MO MA ;", Operand, "FLOTTANT"),
        ("P = PREC MA 1. ;", Operand, "MMODEL"),
        ("P = PREC MO 1. ;", Operand, "MATARM"),
        ("P = PREC MO (MATE MO YOUN 1.) 1. ;", Operand, "SECT"),
        ("P = PREC MO (MATE MO SECT -1.) 1. ;", Value, "SECT"),
        ("T = TABL ; T.'GANC' = 0.001 ; P = PREC MO (MATE MO SECT 1.) 1. T ;", Operand, "YOUN"),
        ("T = TABL ; T.'GANC' = 1. ; P = PREC MO MA 1.E6 T ;", Value, "allongement"),
        ("T = TABL ; T.'GANC' = 0.0001 ; T.'PHIF' = 0.05 ; P = PREC MO MA 1.E6 T (A ET B) ; T.'GANC' = 1. ;
          P = PREC MO MA 1.E6 T (A ET B) ;", Unsupported, "deux ancrages"),
        ("T = TABL ; T.'FF' = -0.1 ; P = PREC MO MA 1. T ;", Value, "FF"),
        ("T = TABL ; T.'FPRG' = 0. ; P = PREC MO MA 1. T ;", Value, "FPRG"),
        ("T = TABL ; T.'RH10' = 'A' ; P = PREC MO MA 1. T ;", Operand, "RH10"),
        ("T = TABL ; T.'FROT' = 0.1 ; P = PREC MO MA 1. T ;", Unsupported, "NON DISPONIBLE"),
        ("P = PREC MO MA 1. 'ANCR' A ;", Operand, "PRECONT"),
        ("M = POIN L PROC (4. 0.) ; P = PREC MO MA 1. M ;", Value, "extremites"),
        ("C = 0. 1. ; D = 1. 1. ; L2 = DROI 1 C D ; M2 = MODE (L ET L2) MECANIQUE ELASTIQUE BARR ;
          P = PREC M2 (MATE M2 SECT 1.) 1. A ;", Operand, "un seul cable"),
        ("C = 0. 1. ; D = 1. 1. ; L2 = DROI 1 C D ; M2 = MODE (L ET L2) MECANIQUE ELASTIQUE BARR ;
          P = PREC M2 (MATE M2 SECT 1.) 1. (A ET B) ;", Value, "sans point"),
        ("P = PREC MO MA 1. L ;", Operand, "POI1"),
        ("C = 5. 5. ; M2 = MODE (L ET (DROI 1 (POIN L PROC (4. 0.)) C)) MECANIQUE ELASTIQUE BARR ;
          P = PREC M2 (MATE M2 SECT 1.) 1. ;", Value, "bifurque"),
        ("C = 10. 5. ; M2 = MODE (L ET (DROI 1 B C) ET (DROI 1 C A)) MECANIQUE ELASTIQUE BARR ;
          P = PREC M2 (MATE M2 SECT 1.) 1. ;", Value, "ferme"),
        ("C = 0. 1. ; D = 1. 1. ; M2 = MODE (DROI 1 C D) MECANIQUE ELASTIQUE BARR ;
          Q = PREC M2 (MATE M2 SECT 1.) 1. ; P = PREC MO MA 1. Q ;", Value, "PRE0"),
        ("M2 = MODE (DROI 1 A B) MECANIQUE ELASTIQUE POUT ; P = PREC M2 (MATE M2 SECT 1.) 1. ;",
         Unsupported, "NON DISPONIBLE"),
    ];
    for (call, kind, part) in cases {
        let e = fails(&format!("{CABLE} {call}"), kind);
        assert!(e.message.contains(part), "{call}: {e}");
    }
}

/// Two distinct points at one place make no cable, with or without a table.
#[test]
fn a_degenerate_cable_is_refused_with_or_without_a_table() {
    let base = "OPTI DIME 2 MODE PLAN CONT ELEM SEG2 ; A = 0. 0. ; B = 0. 0. ; L = MANU SEG2 A B ;
        MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 2.E11 SECT 1.E-3 ; T = TABL ;";
    for call in ["P = PREC MO MA 1.E6 ;", "P = PREC MO MA 1.E6 T ;", "P = PREC MO MA 0. ;"] {
        let e = fails(&format!("{base} {call}"), ErrorKind::Value);
        assert!(e.message.contains("longueur nulle"), "{call}: {e}");
    }
}

/// No result holds a non-finite number: it is a `VALEUR` error.
#[test]
fn results_beyond_f64_are_refused() {
    for (call, part) in [
        ("T = TABL ; T.'PHIF' = 1.E308 ; T.'RH10' = 0. ; P = PREC MO MA 1.E6 T ;", "exposant"),
        ("P = PREC MO MA 1.E308 ;", "representables"),
        ("T = TABL ; T.'RH10' = 0. ; P = PREC MO MA 1.E308 T ;", "representables"),
        ("T = TABL ; P = PREC MO MA 1.E308 T ;", "representables"),
        ("Q = PREC MO MA 1.E305 ; P = PREC MO MA 1.797E308 Q ;", "representables"),
    ] {
        let e = fails(&format!("{CABLE} {call}"), ErrorKind::Value);
        assert!(e.message.contains(part), "{call}: {e}");
    }
}

/// Friction so strong that the far elements keep nothing: zero, not `0 / 0`,
/// with a draw-in too, where `exp(K)` overflows.
#[test]
fn a_friction_that_underflows_leaves_no_tension() {
    for slip in ["", "T.'GANC' = 1.E-6 ;"] {
        let r = ok(&format!(
            "{CABLE} T = TABL ; T.'PHIF' = 500. ; T.'RH10' = 0. ; {slip} P = PREC MO MA 1.E6 T ; {READ}"
        ));
        assert!(r.real("LO") == 0.0, "{}", r.real("LO"));
        // `F0 / (PHIF s)` on the first element, 2 m long, though its far end
        // holds nothing.
        if slip.is_empty() {
            close(r.real("HI"), 1e6 / 1000.0, 1e-12);
        }
        assert!(r.real("HI") > 0.0 && r.real("HI") <= 1e3, "{}", r.real("HI"));
    }
}

/// BPEL 91 does not say what a steel stressed past rupture relaxes.
#[test]
fn a_stress_beyond_fprg_is_refused() {
    let e = fails(&format!("{CABLE} T = TABL ; P = PREC MO MA 2.E6 T ;"), ErrorKind::Value);
    assert!(e.message.contains("FPRG"), "{e}");
    ok(&format!("{CABLE} T = TABL ; P = PREC MO MA 1.7E6 T ;"));
}

/// `F1 L / (E S) = GANC`: a draw-in that takes the whole elongation is refused,
/// one just short of it is not.
#[test]
fn a_draw_in_of_the_whole_elongation_is_refused() {
    let base = format!("{CABLE} T = TABL ; T.'FF' = 0. ; T.'PHIF' = 0. ; T.'RH10' = 0. ;");
    for slip in ["0.05", "0.06"] {
        let e = fails(&format!("{base} T.'GANC' = {slip} ; P = PREC MO MA 1.E6 T ;"), ErrorKind::Value);
        assert!(e.message.contains("atteint ou depasse l'allongement"), "{slip}: {e}");
    }
    let r = ok(&format!("{base} T.'GANC' = 0.0499 ; P = PREC MO MA 1.E6 T ; {READ}"));
    close(r.real("HI"), 1e6 - 0.0499 * 2e8 / 10.0, 1e-9);
}

#[test]
fn initial_stresses_must_go_with_the_section() {
    let e = fails(
        &format!("{CABLE} Q = PREC MO MA 1.E6 ; M2 = MATE MO YOUN 2.E11 SECT 2.E-3 ; P = PREC MO M2 0. Q ;"),
        ErrorKind::Value,
    );
    assert!(e.message.contains("PRE0 ne va pas avec MATARM"), "{e}");
    let r = ok(&format!("{CABLE} Q = PREC MO MA 1.E6 ; P = PREC MO MA 0. Q ; {READ}"));
    for name in ["HI", "LO"] {
        close(r.real(name), 1e6, 1e-12);
    }
    close(r.real("SM"), 1e9, 1e-12);
    // A force without its stress cannot be checked.
    let e = fails(
        &format!("{CABLE} Q = EXCO 'EFFX' (PREC MO MA 1.E6) 'EFFX' ; P = PREC MO MA 0. Q ;"),
        ErrorKind::Operand,
    );
    assert!(e.message.contains("SMXX"), "{e}");
}
