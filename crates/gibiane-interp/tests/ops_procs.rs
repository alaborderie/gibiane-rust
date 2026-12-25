//! Defects found while checking `corpus/wave8-ops-procs`, one test each.
mod common;
use common::*;
use gibiane_core::ErrorKind;

/// `[0, 2] x [0, 1]` in two thermal zones, `S1` for `x < 1` and `S2`.
const PLATE: &str = "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; C = 2. 0. ; V = 0. 1. ;
    S1 = (DROI 1 A B) TRAN 1 V ; S2 = (DROI 1 B C) TRAN 1 V ; ELIM 1.E-6 (S1 ET S2) ; S = S1 ET S2 ;
    MO = MODE S THERMIQUE ; M1 = MODE S1 THERMIQUE ; M2 = MODE S2 THERMIQUE ; X = COOR S 1 ;
    K = (MATE M1 'K' 1.) ET (MATE M2 'K' 3.) ;";

#[track_caller]
fn all_true(source: &str, names: &[&str]) {
    let r = ok(source);
    for name in names {
        assert!(r.logical(name), "{name} is false");
    }
}

#[test]
fn integers_compare_exactly_with_reals() {
    all_true(
        "N = 9007199254740993 ; R = 9007199254740992. ; A = N > R ; B = R < N ; C = NON (N EGA R) ;
         D = 9223372036854775807 < 1.E30 ; E = (2 EGA 2.) ET (2 < 2.5) ET (-3 > -3.5) ;",
        &["A", "B", "C", "D", "E"],
    );
}

#[test]
fn powers_of_an_integer_list() {
    all_true("A = ((LECT 1 2 3) ** 2) EGA (LECT 1 4 9) ;", &["A"]);
}

/// 2^53 + 1 is not a double: rounding it would make it 2^53.
#[test]
fn a_tolerance_does_not_round_integers() {
    all_true(
        "N = 9007199254740993 ; M = 9007199254740992 ; R = 9007199254740992. ;
         A = (R NEG N 0.) ET (N NEG M 0.) ET (N NEG R 0.) ET (R EGA M 0.) ;
         B = (R NEG N 0.5) ET (N NEG M 0.5) ET (N NEG R 0.5) ;
         C = (R EGA N 1.) ET (N EGA M 1.) ET (N EGA R 1.) ;
         BIG = 9223372036854775807 ; LOW = 0 - BIG - 1 ;
         D = (BIG NEG LOW 1.8E19) ET (BIG EGA LOW 1.9E19) ET (1.E30 NEG BIG 1.E29) ;
         E = (2.5 EGA 2 0.5) ET (2.5 NEG 2 0.4) ET (-2.5 EGA -3 0.5) ET (1.0 EGA 1.1 0.2) ET (3 NEG 3 (-1.)) ;",
        &["A", "B", "C", "D", "E"],
    );
}

/// Checks `a EGA b tol` and `NEG`, both ways round and with both signs.
#[track_caller]
fn within(a: &str, b: &str, tolerance: &str, expected: bool) {
    let r = ok(&format!(
        "BIG = 9223372036854775807 ; LOW = 0 - BIG - 1 ; MAX = 1.7976931348623157E308 ; A = {a} ; B = {b} ; T = {tolerance} ;
         P = A EGA B T ; Q = B EGA A T ; R = A NEG B T ; S = B NEG A T ;"
    ));
    let got = ["P", "Q", "R", "S"].map(|n| r.logical(n));
    assert_eq!(got, [expected, expected, !expected, !expected], "{a} EGA {b} {tolerance}");
}

/// `|a - b| <= t` on the values themselves: neither a rounded integer, nor a rounded
/// difference, nor a real cut to the range of integers.
#[test]
fn a_tolerance_compares_exact_distances() {
    for (a, b, t, expected) in [
        // 2^53 + 1 - (2^52 - 0.5) = 2^52 + 1.5
        ("4503599627370495.5", "9007199254740993", "4503599627370496.", false),
        ("4503599627370495.5", "9007199254740993", "4503599627370497.", false),
        ("4503599627370495.5", "9007199254740993", "4503599627370498.", true),
        ("-4503599627370495.5", "-9007199254740993", "4503599627370497.", false),
        ("1.E40", "1", "1.E39", false),
        ("1.E40", "1", "1.E40", true),
        ("1.E40", "0", "1.E40", true),
        ("1.E40", "-1", "1.E40", false),
        ("-1.E40", "1", "1.E40", false),
        ("1.E40", "BIG", "1.E40", true),
        ("1.E40", "LOW", "1.E40", false),
        ("MAX", "1", "1.E308", false),
        ("MAX", "1", "MAX", true),
        ("MAX", "-1", "MAX", false),
        ("MAX", "-1. * MAX", "MAX", false),
        ("MAX", "MAX", "5.E-324", true),
        // 2^63 is a FLOTTANT, not an ENTIER.
        ("BIG", "9223372036854775808.", "0.", false),
        ("BIG", "9223372036854775808.", "0.5", false),
        ("BIG", "9223372036854775808.", "1.", true),
        ("LOW", "-9223372036854775808.", "0.", true),
        ("LOW", "-9223372036854775808.", "5.E-324", true),
        ("LOW", "9223372036854775808.", "18446744073709551616.", true),
        ("LOW", "BIG", "18446744073709549568.", false),
        ("LOW", "BIG", "18446744073709551616.", true),
        ("BIG", "BIG - 1", "0.9999999999999999", false),
        ("BIG", "BIG - 1", "1.", true),
        ("9007199254740992.", "-1", "9007199254740992.", false),
        ("9007199254740992.", "-1.", "9007199254740992.", false),
        ("5.E-324", "0", "5.E-324", true),
        ("1.E-323", "0", "5.E-324", false),
        ("5.E-324", "0", "0.", false),
        ("1.0000000000000002", "1", "2.E-16", false),
        ("1.0000000000000002", "1", "2.220446049250313E-16", true),
        ("2.5", "2", "0.5", true),
        ("2.5", "2", "0.4999999999999999", false),
        ("2.5", "3", "0.5", true),
        ("-2.5", "-3", "0.5", true),
        ("3", "3", "0.", true),
        ("3", "3", "-1.", false),
        ("3.", "3", "-5.E-324", false),
        ("3.", "3.", "-1.", false),
    ] {
        within(a, b, t, expected);
    }
}

#[test]
fn orders_do_not_round_nor_saturate() {
    all_true(
        "BIG = 9223372036854775807 ; LOW = 0 - BIG - 1 ; P = 9223372036854775808. ; M = -9223372036854775808. ;
         A = (BIG < P) ET (BIG <EG P) ET (NON (BIG >EG P)) ET (P > BIG) ET (NON (P <EG BIG)) ;
         B = (LOW <EG M) ET (LOW >EG M) ET (NON (LOW < M)) ET (NON (M > LOW)) ;
         C = (BIG < 1.E40) ET (LOW > -1.E40) ET (1.7976931348623157E308 > BIG) ET (-1.7976931348623157E308 < LOW) ;
         D = (0 < 5.E-324) ET (0 > -5.E-324) ET (NON (0 >EG 5.E-324)) ;
         E = (4503599627370495 < 4503599627370495.5) ET (4503599627370496 > 4503599627370495.5) ;
         F = (9007199254740993 >EG 9007199254740992.) ET (NON (9007199254740993 <EG 9007199254740992.)) ;",
        &["A", "B", "C", "D", "E", "F"],
    );
}

/// The absolute value of the least ENTIER is none, which matters only if it is asked for.
#[test]
fn magnitudes_of_the_least_integer_compare() {
    let r = ok("LOW = 0 - 9223372036854775807 - 1 ; A = MINI 'ABS' LOW 1 ; B = MINI 'ABS' -1 LOW ;
                C = MAXI 'ABS' LOW -1.E30 ; D = MINI 'ABS' LOW -2.5 ; E = MINI 'ABS' (LECT LOW 1) ;
                F = MAXI 'ABS' -7 2 ; G = MINI LOW 1 ;");
    assert_eq!([r.int("A"), r.int("B"), r.int("E"), r.int("F"), r.int("G")], [1, 1, 1, 7, i64::MIN]);
    assert_eq!([r.real("C"), r.real("D")], [1e30, 2.5]);
    for call in ["MAXI 'ABS' LOW 1", "MAXI 'ABS' 1 LOW", "MAXI 'ABS' (LECT LOW 1)", "MINI 'ABS' LOW 1.E30"] {
        fails(&format!("LOW = 0 - 9223372036854775807 - 1 ; R = {call} ;"), ErrorKind::Arithmetic);
    }
}

#[test]
fn extrema_of_pairs() {
    let r = ok("A = MINI 3 1 2 ; B = MAXI (MAXI (PROG 1. -8.) (PROG -2. 3.) 'ABS') ;
                C = (MINI (LECT 4 -9) (LECT 5 -1)) EGA (LECT 4 -9) ;");
    assert_eq!(r.int("A"), 1);
    close(r.real("B"), 8.0, 0.0);
    assert!(r.logical("C"));
}

#[test]
fn list_ranks_are_strict() {
    all_true(
        "L = PROG 1. 2. 3. ; A = (ENLE L (LECT 3 1)) EGA (PROG 2.) ; B = (INSE L 4 (PROG 4. 5.)) EGA (PROG 1. 2. 3. 4. 5.) ;
         C = (INSE L 1 0.) EGA (PROG 0. 1. 2. 3.) ;",
        &["A", "B", "C"],
    );
    for call in ["ENLE L 4", "ENLE L 4 9.", "ENLE L 0", "INSE L 5 1.", "INSE L 0 1."] {
        fails(&format!("L = PROG 1. 2. 3. ; R = {call} ;"), ErrorKind::Value);
    }
}

#[test]
fn moving_a_field_inside_its_elements_keeps_the_jump() {
    let r = ok(&format!(
        "{PLATE} N = CHAN 'NOEUD' MO K ; G = CHAN 'GRAVITE' MO N ;
         A = MAXI (REDU N S1) ; B = MINI (REDU N S2) ; C = MAXI (REDU G S1) ;"
    ));
    for (name, value) in [("A", 1.0), ("B", 3.0), ("C", 1.0)] {
        close(r.real(name), value, 1e-14);
    }
    let r = ok(&format!("{PLATE} D = EXTR (CHAN 'CHPO' M1 K) 'K' B ;"));
    close(r.real("D"), 1.0, 1e-14);
}

/// The first zone given used to win, so that `A ET B` and `B ET A` differed.
#[test]
fn overlapping_zones_of_a_field_must_agree() {
    let two = format!("{PLATE} KA = MATE M1 'K' 1. ;");
    for sum in ["KA ET (MATE MO 'K' 3.)", "(MATE MO 'K' 3.) ET KA"] {
        for place in ["NOEUD", "GRAVITE", "STRESSES"] {
            fails(&format!("{two} R = CHAN '{place}' MO ({sum}) ;"), ErrorKind::Value);
        }
        fails(&format!("{two} R = CHAN 'CHPO' MO ({sum}) ;"), ErrorKind::Value);
        // Where nothing overlaps, nothing is ambiguous.
        close(ok(&format!("{two} R = MAXI (CHAN 'NOEUD' M2 ({sum})) ;")).real("R"), 3.0, 1e-14);
    }
    let r = ok(&format!("{two} N = CHAN 'NOEUD' MO (KA ET (MATE MO 'K' 1.)) ; A = MINI N ; B = MAXI N ;"));
    assert_eq!([r.real("A"), r.real("B")], [1.0, 1.0]);
}

#[test]
fn a_solved_temperature_goes_to_the_elements() {
    let r = ok(&format!(
        "{PLATE} BL = BLOQ 'T' (S1 COTE 4) ; T = RESO ((COND (M1 ET M2) K) ET BL) (DEPI BL 5.) ;
         I = INTG MO (CHAN 'CHAM' T MO 'STRESSES') 'T' ;"
    ));
    close(r.real("I"), 10.0, 1e-12);
    fails(&format!("{PLATE} R = CHAN 'CHAM' (REDU X S1) MO ;"), ErrorKind::Operand);
}

#[test]
fn reduction_keeps_the_common_elements() {
    let r = ok(&format!("{PLATE} A = INTG MO (REDU K S) ; B = INTG M2 (REDU (MATE MO 'K' 5.) S2) ;"));
    close(r.real("A"), 4.0, 1e-14);
    close(r.real("B"), 5.0, 1e-14);
    fails(&format!("{PLATE} R = REDU (MATE M1 'K' 5.) S2 ;"), ErrorKind::Value);
}

#[test]
fn component_names_stay_distinct() {
    let two = format!("{PLATE} F = X ET (NOMC 'T' X) ;");
    fails(&format!("{two} R = EXCO F (MOTS 'SCAL' 'T') (MOTS 'A' 'A') ;"), ErrorKind::Value);
    fails(&format!("{two} R = NOMC (MOTS 'SCAL') (MOTS 'T') F ;"), ErrorKind::Value);
}

#[test]
fn vector_product_of_element_fields() {
    let r = ok("OPTI DIME 3 ELEM CUB8 ; S = (DROI 1 (0. 0. 0.) (1. 0. 0.)) TRAN 1 (0. 1. 0.) ;
                V = VOLU S TRAN 1 (0. 0. 1.) ; MO = MODE V MECANIQUE ELASTIQUE ;
                F = CHAN 'CHAM' (MANU CHPO V 3 'UX' 1. 'UY' 2. 'UZ' 3.) MO 'STRESSES' ;
                G = CHAN 'CHAM' (MANU CHPO V 3 'UX' -4. 'UY' 5. 'UZ' 0.5) MO 'STRESSES' ; P = PVEC F G ;
                A = INTG MO P 'UX' ; B = INTG MO P 'UY' ; C = INTG MO P 'UZ' ;");
    for (name, value) in [("A", -14.0), ("B", -12.5), ("C", 13.0)] {
        close(r.real(name), value, 1e-13);
    }
}

#[test]
fn one_history_a_load() {
    let base = "OPTI DIME 1 ; P = POIN 0. ; Q = MANU CHPO P 1 'Q' 1. ; T = PROG 0. 1. ; E = EVOL MANU T T ;";
    for call in
        ["CHAR Q (E ET E)", "CHARTHER Q (E ET E)", "CHAR Q (EVOL MANU (PROG 0. 2. 1.) (PROG 1. 1. 1.))"]
    {
        fails(&format!("{base} C = {call} ;"), ErrorKind::Value);
    }
    let r = ok(&format!(
        "{base} C = CHARTHER 'TECO' (MANU CHPO P 1 'T' 300.) E ; A = EXTR (TIRE C 0.5 'TECO') 'T' P ;"
    ));
    close(r.real("A"), 150.0, 1e-15);
}

#[test]
fn unknown_names_of_arrows_and_colours() {
    let base = format!("{PLATE} F = MANU CHPO S 2 'UX' 1. 'UY' 2. ;");
    for call in ["VECT F (MOTS 'QX' 'QY')", "VECT F 'BIDON'", "S COUL 'BIDON'"] {
        fails(&format!("{base} R = {call} ;"), ErrorKind::Value);
    }
    fails(&format!("{base} R = F COUL 'ROUGE' ;"), ErrorKind::Unsupported);
}

const SIDES: &str = "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 2. 0. ; C = 2. 1. ; D = 0. 1. ;";

#[test]
fn lines_are_joined_without_folds() {
    let r = ok(&format!(
        "{SIDES} S = COUT 3 (DROI 4 A B) (DROI 7 A C) ; N = NBNO S ; E = NBEL S ; I = INTG (MODE S THERMIQUE) (MANU CHPO S 1 'T' 1.) ;"
    ));
    assert_eq!((r.int("N"), r.int("E")), (23, 30));
    close(r.real("I"), 1.0, 1e-14);
    for call in [
        "COUT 3 (DROI 4 A B) (DROI 7 C D)",
        "COUT 1 (DROI 4 A B) (DROI 7 A B)",
        "REGL 3 (DROI 4 A B) (DROI 4 C D)",
    ] {
        fails(&format!("{SIDES} S = {call} ;"), ErrorKind::Mesh);
    }
}

#[test]
fn surfaces_are_repeatable_and_refuse_crossed_contours() {
    let program =
        "OPTI DIME 2 ELEM TRI3 ; A = 0. 0. ; B = 3. 0. ; C = 3. 1. ; D = 1. 1. ; E = 1. 2. ; F = 0. 2. ;
        S = SURF (DROI 9 A B) (DROI 3 B C) (DROI 6 C D) (DROI 3 D E) (DROI 3 E F) (DROI 6 F A) ; LIST S ;";
    let first = listing(program).1;
    assert!(first.len() > 20 && (0..8).all(|_| listing(program).1 == first));
    fails(
        "OPTI DIME 2 ELEM TRI3 ; A = 6.52 0.4 ; B = 0.11 9.83 ; C = 2.96 5.97 ; D = 4.5 3.13 ; E = 0.63 9.13 ;
         S = SURF (DROI 3 A B) (DROI 3 B C) (DROI 3 C D) (DROI 3 D E) (DROI 3 E A) ;",
        ErrorKind::Mesh,
    );
}

#[test]
fn quadratic_contours_keep_their_middles() {
    let r = ok("OPTI DIME 2 ELEM TRI6 ; O = 0. 0. ; A = 1. 0. ; B = -1. 0. ; D = 0. 1. ;
                S = SURF (CERC 10 A O D) (CERC 10 D O B) (DROI 10 B A) ; I = INTG (MODE S THERMIQUE) (MANU CHPO S 1 'T' 1.) ;");
    close(r.real("I"), std::f64::consts::FRAC_PI_2, 1e-4);
}

const AREA: &str = "I = INTG (MODE S THERMIQUE) (MANU CHPO S 1 'T' 1.) ;";

#[test]
fn ruled_surfaces_do_not_fold() {
    // One element, whose area of 0.9 hid that it was crossed.
    let crossed = "A = 0. 0. ; B = 2. 0. ; C = 0. 1. ; D = 2. -0.1 ;";
    for elem in ["QUA4", "TRI3", "QUA8", "TRI6"] {
        for call in [
            "REGL 1 (DROI 1 A B) (DROI 1 C D)",
            "REGL 3 (DROI 5 A B) (DROI 5 C D)",
            "REGL 1 (DROI 1 C D) (DROI 1 A B)",
        ] {
            fails(&format!("OPTI DIME 2 ELEM {elem} ; {crossed} S = {call} ;"), ErrorKind::Mesh);
        }
        // The same lines, not crossed.
        let r = ok(&format!(
            "OPTI DIME 2 ELEM {elem} ; {} S = REGL 1 (DROI 1 A B) (DROI 1 C D) ; {AREA}",
            crossed.replace("-0.1", "0.1")
        ));
        close(r.real("I"), 1.1, 1e-12);
    }
    for call in [
        "COUT 1 (DROI 1 A B) (DROI 1 C D)",
        "COUT 1 (DROI 1 A B) (DROI 3 C D)",
        "COUT 3 (DROI 5 A B) (DROI 2 C D)",
    ] {
        fails(&format!("OPTI DIME 2 ELEM TRI3 ; {crossed} S = {call} ;"), ErrorKind::Mesh);
    }
    // However shallow the crossing, and whatever the size.
    for (points, sound) in [
        ("A = 0. 0. ; B = 2.E10 0. ; C = 0. 1.E10 ; D = 2.E10 -1. ;", false),
        ("A = 0. 0. ; B = 2.E10 0. ; C = 0. 1.E10 ; D = 2.E10 1000. ;", true),
        ("A = 0. 0. ; B = 2. 0. ; C = 0. 1. ; D = 2. -1.E-10 ;", false),
        ("A = 0. 0. ; B = 2. 0. ; C = 0. 1. ; D = 2. -1.E-14 ;", false),
        ("A = 0. 0. ; B = 2. 0. ; C = 0. 1. ; D = 2. 1.E-6 ;", true),
    ] {
        for (elem, call) in
            [("QUA4", "REGL"), ("TRI3", "REGL"), ("QUA8", "REGL"), ("TRI6", "REGL"), ("TRI3", "COUT")]
        {
            let source =
                format!("OPTI DIME 2 ELEM {elem} ; {points} S = {call} 1 (DROI 1 A B) (DROI 1 C D) ;");
            if sound {
                ok(&source);
            } else {
                fails(&source, ErrorKind::Mesh);
            }
        }
    }
    // One crossed element on a surface that is not flat.
    fails(
        "OPTI DIME 3 ELEM QUA4 ; A = 0. 0. 1. ; B = 1. 0. 0. ; C = 3. 0. 0. ; D = 0. 1. 1. ; E = 1. 1. 0. ; F = 3. -0.1 0. ;
         S = REGL 1 ((DROI 1 A B) ET (DROI 1 B C)) ((DROI 1 D E) ET (DROI 1 E F)) ;",
        ErrorKind::Mesh,
    );
    // A quarter turn between two lines in space is warped, not crossed.
    ok(
        "OPTI DIME 3 ELEM QUA4 ; S = REGL 1 (DROI 1 (-1. 0. 0.) (1. 0. 0.)) (DROI 1 (0. -1. 2.) (0. 1. 2.)) ;",
    );
    // Two lines that share an end leave an element without one of its sides.
    fails(
        &format!("OPTI DIME 2 ELEM QUA4 ; {crossed} S = REGL 1 (DROI 1 A B) (DROI 1 A C) ;"),
        ErrorKind::Mesh,
    );
}

/// The arc from `A` to `B` rises to 0.905, its chord stays at 0.
#[test]
fn ruled_surfaces_follow_curved_lines() {
    for elem in ["QUA8", "TRI6"] {
        let ruled = |height: f64| {
            format!(
                "OPTI DIME 2 ELEM {elem} ; A = 0. 0. ; B = 2. 0. ; O = 1. -0.1 ;
                 S = REGL 1 (CERC 1 A O B) (DROI 1 (0. {height}) (2. {height})) ; {AREA}"
            )
        };
        fails(&ruled(0.5), ErrorKind::Mesh);
        // A parabola covers two thirds of its box.
        let rise = 1.01f64.sqrt() - 0.1;
        close(ok(&ruled(4.0)).real("I"), 8.0 - 4.0 / 3.0 * rise, 1e-12);
    }
}

#[test]
fn curved_contours_do_not_turn_elements_back() {
    let arc = "OPTI DIME 2 ELEM TRI6 ; O = 0. 0. ; A = 1. 0. ; B = 0. 1. ; D = 0.6 0.6 ; E = 1. 1. ;";
    // The middle of the arc, (0.707, 0.707), lies beyond D.
    for contour in ["(CERC 1 A O B) (DROI 1 B D) (DROI 1 D A)", "(DROI 1 A D) (DROI 1 D B) (CERC 1 B O A)"] {
        fails(&format!("{arc} S = SURF {contour} ;"), ErrorKind::Mesh);
    }
    fails(
        &format!("{arc} S = SURF (CERC 1 A O B) (DROI 1 B D) (DROI 1 D E) (DROI 1 E A) ;"),
        ErrorKind::Mesh,
    );
    // Both sides of the same arc, in both directions.
    let third = 2.0 / 3.0 * (std::f64::consts::SQRT_2 - 1.0);
    for (contour, area) in [
        ("(CERC 1 A O B) (DROI 1 B O) (DROI 1 O A)", 0.5 + third),
        ("(DROI 1 A O) (DROI 1 O B) (CERC 1 B O A)", 0.5 + third),
        ("(CERC 1 A O B) (DROI 1 B E) (DROI 1 E A)", 0.5 - third),
        ("(DROI 1 A E) (DROI 1 E B) (CERC 1 B O A)", 0.5 - third),
    ] {
        close(ok(&format!("{arc} S = SURF {contour} ; {AREA}")).real("I"), area, 1e-12);
    }
}

/// An arc that swells out of the lower arm of a C, by 0.414 at `x = 2`.
#[test]
fn curved_contours_do_not_cross() {
    let c = |points: &str, upper: &str| {
        format!(
            "OPTI DIME 2 ELEM TRI6 ; O = 2. 0. ; A = 0. 0. ; B = 3. 0. ; C = 3. 1. ; D = 1. 1. ; G = 3. 3. ; H = 0. 3. ;
             {points} S = SURF (DROI 3 A B) (DROI 1 B C) (CERC 1 C O D) {upper} (DROI 3 G H) (DROI 3 H A) ; {AREA}"
        )
    };
    let refused = |source: &str| {
        let e = fails(source, ErrorKind::Mesh);
        assert!(e.message.contains("contour croise"), "{e}");
    };
    let swell = 4.0 / 3.0 * (std::f64::consts::SQRT_2 - 1.0);
    // Two sides with no common end, then two that share D.
    let over = |y: f64| c(&format!("E = 1. {y} ; F = 3. {y} ;"), "(DROI 1 D E) (DROI 1 E F) (DROI 1 F G)");
    refused(&over(1.3));
    close(ok(&over(1.6)).real("I"), 9.0 - 1.2 + swell, 1e-12);
    let slope = |y: f64| c(&format!("F = 3. {y} ;"), "(DROI 1 D F) (DROI 1 F G)");
    refused(&slope(1.5));
    close(ok(&slope(2.8)).real("I"), 9.0 - 1.8 + swell, 1e-12);
}

#[test]
fn blank_cells_need_another_separator() {
    fails("E = (PROG 1. 2.) ; L = PROG 1. ; @EXCEL1 E L 'SEPA' 'ESPA' 'never.csv' ;", ErrorKind::Value);
}
