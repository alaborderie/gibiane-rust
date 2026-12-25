mod common;

use common::*;
use gibiane_core::ErrorKind;
use gibiane_interp::Scalar;

#[test]
fn operators_run_left_to_right_without_precedence() {
    let r = ok("A = 1+2*3 ; B = 1 + (2*3) ; C = 2 ** 3 / 4. ; D = 10 - 2 - 3 ; E1 = -2 ** 2 ;");
    assert_eq!((r.int("A"), r.int("B"), r.int("D"), r.int("E1")), (9, 7, 5, 4));
    assert_eq!(r.real("C"), 2.0);
}

#[test]
fn integer_and_real_arithmetic() {
    let r = ok("A = 7 / 2 ; B = 7. / 2 ; C = -7 / 2 ; D = ENTI 3.9 ; E1 = FLOT 3 ; F = 2.D0 * 210.E9 ;");
    assert_eq!((r.int("A"), r.int("C"), r.int("D")), (3, -3, 3));
    assert_eq!((r.real("B"), r.real("E1"), r.real("F")), (3.5, 3.0, 420e9));
    fails("X = 1 / 0 ;", ErrorKind::Arithmetic);
    fails("X = 1. / 0. ;", ErrorKind::Arithmetic);
    fails("X = -1. ** 0.5 ;", ErrorKind::Arithmetic);
    fails("X = LOG -1. ;", ErrorKind::Arithmetic);
    fails("X = 9223372036854775807 + 1 ;", ErrorKind::Arithmetic);
}

#[test]
fn an_operator_may_stand_anywhere_and_be_quoted() {
    let r = ok("OPTI 'DIME' 2 'ELEM' SEG2 ; P1 = 0. 0. ; P2 = 1. 0. ;
         L1 = 'DROI' 3 P1 P2 ; L2 = P1 DROITE 4 P2 ; L3 = P1 P2 d 5 ;
         N1 = NBEL L1 ; N2 = L2 NBEL ; N3 = NBEL L3 ; S = 3 '+' 4 ; T = SIN 30 + 1. ;");
    assert_eq!((r.int("N1"), r.int("N2"), r.int("N3"), r.int("S")), (3, 4, 5, 7));
    close(r.real("T"), 1.5, 1e-15);
}

#[test]
fn variables_hide_operators_until_quoted() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; P1 = 0. 0. ; P2 = 1. 0. ;
         D = 2.5 ; X = D * 2. ; L = 'D' 3 P1 P2 ; N = NBEL L ;
         OP = MOT 'DROI' ; L = OP 6 P1 P2 ; M = NBEL L ;");
    assert_eq!((r.real("X"), r.int("N"), r.int("M")), (5.0, 3, 6));
}

#[test]
fn trigonometry_uses_degrees() {
    let r = ok("A = SIN 30. ; B = COS 180 ; C = TAN 45. ; D1 = ATG 1. ; E1 = ATG 1. -1. ; F = COS 90. ;");
    close(r.real("A"), 0.5, 1e-15);
    close(r.real("C"), 1.0, 1e-15);
    close(r.real("D1"), 45.0, 1e-15);
    close(r.real("E1"), 135.0, 1e-15);
    assert_eq!((r.real("B"), r.real("F")), (-1.0, 0.0));
}

#[test]
fn comparisons_and_logic() {
    let r = ok("A = 3 EGA 3 ; B = 3. NEG 4 ; C = (2 < 3) ET (3 <EG 3) ; D1 = NON (2 > 1) ;
         E1 = (1 > 2) OU VRAI ; F = EGA 'AA' 'AA  ' ; G = 1. EGA 1.05 0.1 ; H = 2 EGA 2.7 ;");
    for name in ["A", "B", "C", "E1", "F", "G", "H"] {
        assert!(r.logical(name), "{name}");
    }
    assert!(!r.logical("D1"));
    // Without parentheses the connector takes the number next to it.
    fails("X = 1 EGA 1 ET 2 EGA 2 ;", ErrorKind::Operand);
}

#[test]
fn conditionals_and_nested_loops() {
    let r = ok("S = 0 ; REPE B1 4 ; I = &B1 ;
           REPE B2 ; J = &B2 ; SI (J > I) ; QUIT B2 ; FINSI ; S = S + J ; FIN B2 ;
           SI (I EGA 2) ; ITER B1 ; SINON ; S = S + 100 ; FINSI ;
         FIN B1 ;
         K = 0 ; 'REPETER' B3 ; K = K + 1 ; 'REPETER' B4 ; 'SI' (K 'EGA' 3) ; 'QUITTER' B3 ; 'FINSI' ;
         'QUITTER' B4 ; 'FIN' B4 ; 'FIN' B3 ;");
    assert_eq!((r.int("S"), r.int("K")), (1 + 3 + 6 + 10 + 300, 3));
}

#[test]
fn procedures_read_arguments_by_type() {
    let r = ok("DEBP MODULO I*ENTIER J*ENTIER ; K*ENTIER = I / J ; M = I - (K * J) ; FINP M ;
         A = 8 MODULO 3 ;
         DEBP MIX N*ENTIER X*FLOTTANT T/MOT ; SI (EXIS T) ; S = 1 ; SINON ; S = 0 ; FINSI ; FINP N X S ;
         N1 X1 S1 = MIX 2.5 4 ; N2 X2 S2 = MIX 'mot' 7 1.5 ;
         DEBP SOMTOUT ; ARGU T*ENTIER ; REPE B ; ARGU L/ENTIER ; SI (NON (EXIS L)) ; QUIT B ; FINSI ;
           T = T + L ; FIN B ; FINP T ;
         Z = SOMTOUT 2 5 4 ;");
    assert_eq!((r.int("A"), r.int("Z")), (2, 11));
    assert_eq!((r.int("N1"), r.real("X1"), r.int("S1")), (4, 2.5, 0));
    assert_eq!((r.int("N2"), r.real("X2"), r.int("S2")), (7, 1.5, 1));
    let e = fails("DEBP P N*ENTIER ; FINP N ;\nX = P 'a' ;", ErrorKind::Operand);
    assert_eq!((e.operator.as_deref(), e.line), (Some("P"), Some(2)));
}

/// The examples of the RESPRO and QUITTER manual pages.
#[test]
fn responses_early_exit_and_leftover_arguments() {
    let r = ok("DEBP PUISSANC ; ARGU X*FLOTTANT N*ENTIER ; SI (N <EG 0) ; QUIT PUISSANC ; FINSI ;
           B = 1. ; RESP B ; NN = N - 1 ; SI (NN EGA 0) ; QUIT PUISSANC ; FINSI ;
           REPE PU NN ; B = B * X ; RESP B ; FIN PU ; FINP ;
         A B C = PUISSANC 4 3 ;
         AA = PUISSANC 2 20 PROG ; NB = DIME AA ; LAST = EXTR AA 20 ;");
    // The first number is read as FLOTTANT, the next as ENTIER.
    assert_eq!((r.real("A"), r.real("B"), r.real("C")), (1.0, 4.0, 16.0));
    assert_eq!((r.int("NB"), r.real("LAST")), (20, 524288.0));
}

#[test]
fn procedure_scope() {
    let r = ok("A = 1 ; T = TABLE ;
         DEBP P ; B = A + 10 ; A = 5 ; T . 'K' = A ; FINP B ;
         R = P ; TK = T . 'K' ;
         DEBP Q ; X = !A ; Y = TYPE X ; FINP Y ;
         W = Q ;
         DEBP FACT N*ENTIER ; SI (N <EG 1) ; F = 1 ; SINON ; F = N * (FACT (N - 1)) ; FINSI ; FINP F ;
         F5 = FACT 10 ;");
    assert_eq!((r.int("A"), r.int("R"), r.int("TK"), r.int("F5")), (1, 11, 5, 3628800));
    // `!A` ignores the A of the caller and reads as a plain word.
    assert_eq!(r.word("W"), "MOT");
}

#[test]
fn runaway_recursion_is_an_error() {
    fails("DEBP P ; X = (((1 + (P)))) ; FINP X ; Y = P ;", ErrorKind::Value);
}

#[test]
fn endless_loops_are_an_error() {
    for body in ["", "X = &B ;", "ITER B ;", "REPE C 2 ; FIN C ;"] {
        for count in ["", "0"] {
            let e = fails(&format!("REPE B {count} ;\n{body} FIN B ;"), ErrorKind::Value);
            assert!(e.message.contains("limite") && e.line.is_some(), "{e}");
        }
    }
    // No statement at all, but an exponential number of calls.
    fails("DEBP P N*ENTIER ; FINP (P (N + 1)) (P (N + 1)) ; X = P 0 ;", ErrorKind::Value);
    assert_eq!(ok("REPE B ; SI (&B EGA 200000) ; QUIT B ; FINSI ; FIN B ; N = &B ;").int("N"), 200_000);
    let limited = |n| gibiane_interp::run_with_limit("REPE B 3 ; X = 1 ; FIN B ;", n, |_| {}).error;
    assert!(limited(7).is_none() && limited(6).is_some());
}

/// The smallest ENTIER has no opposite.
#[test]
fn smallest_integer_never_wraps() {
    let r = ok("N = -9223372036854775808 ; L = LECT N 1 -7 ; A = MAXI L ; B = MINI L ; C = MINI L ABS ;
         D1 = MAXI (LECT -9223372036854775807 5) ABS ; E1 = MAXI (LECT 9007199254740992 9007199254740993) ;
         F = ABS (FLOT N) ;");
    assert_eq!((r.int("A"), r.int("B"), r.int("C")), (1, i64::MIN, 1));
    assert_eq!((r.int("D1"), r.int("E1")), (i64::MAX, 9007199254740993));
    assert_eq!(r.real("F"), 9223372036854775808.0);
    for expression in [
        "MAXI (LECT N 1) ABS",
        "MINI (LECT N) ABS",
        "ABS N",
        "-N",
        "N * -1",
        "N / -1",
        "N - 1",
        "0 - N",
        "(LECT N 1) / -1",
        "N ** 2",
        "RESU (LECT N -1)",
        "ENTI 1.E19",
    ] {
        fails(&format!("N = -9223372036854775808 ; X = {expression} ;"), ErrorKind::Arithmetic);
    }
}

#[test]
fn tables() {
    let r = ok("T = TABLE 'VECTEUR' ; T . 1 = 5 ; J = MOT 'ESS' ; T . J = 2.732 ; T . 2 = TABLE ;
         T.2.'X' = 7 ; K = 2 ; A = T.K.X ; B = T . J ; C = T . 'SOUSTYPE' ; N = DIME T ;
         D1 = EXIS T 1 ; E1 = EXIS T 99 ; U = TABLE T ; U . 1 = 6 ; F = T . 1 ;
         I = INDE T ; NI = DIME I ; T . 3.5 = 'r' ; G = T . 3.5 ;");
    assert_eq!((r.int("A"), r.real("B"), r.word("C"), r.int("N")), (7, 2.732, "VECTEUR", 4));
    assert_eq!((r.logical("D1"), r.logical("E1"), r.int("F"), r.int("NI")), (true, false, 6, 4));
    assert_eq!(r.word("G"), "r");
    fails("T = TABLE ; X = T . 'NO' ;", ErrorKind::Value);
    fails("T . 1 = 3 ;", ErrorKind::Operand);
    assert_eq!(ok("T = 'TABL' ; T . 1 = 3 ; X = T . 1 ;").int("X"), 3);
}

#[test]
fn lists() {
    let r = ok(
        "L = PROG 1. 2. PAS -2. -6. 2. 3. * 9. PAS 2. 3. * 13. ; N = DIME L ;
         REF = PROG 1. 2. 0. -2. -4. -6. 2. 9. 9. 9. 11. 13. 13. 13. ; DIF = MAXI (ABS (L - REF)) ;
         L2 = PROG 1. 2. PAS -2. NPAS 4 2. 3 * 9. PAS 2. 3 * 13. ; DI2 = MAXI (ABS (L2 - REF)) ; A = EXTR L 6 ; S = RESU L ;
         I = LECT 1 PAS 2 NPAS 3 ; B = EXTR I 4 ; M = MOTS 2*'BLEU' 'VERT' ; C = EXTR M 3 ;
         K = PROG 0. PAS 0.1 1. ; NK = DIME K ; X = MAXI (ABS (PROG -5. 3.)) ;
         Y = IPOL 1.5 (PROG 1. 2.) (PROG 10. 20.) ; Z = MINI (LECT 4 2 8) ;
         W = RESU ((PROG 1. 2.) * (PROG 3. 4.)) ; V = EXTR (INSE (PROG 1. 3.) 2 2.) 2 ;",
    );
    assert_eq!((r.int("N"), r.real("A"), r.int("B"), r.word("C")), (14, -6.0, 7, "VERT"));
    assert_eq!((r.real("DIF"), r.real("DI2")), (0.0, 0.0));
    assert_eq!((r.int("NK"), r.real("X"), r.real("Y"), r.int("Z")), (11, 5.0, 15.0, 2));
    assert_eq!((r.real("W"), r.real("V")), (11.0, 2.0));
    fails("L = LECT 1 PAS 2 6 ;", ErrorKind::Value);
    fails("X = EXTR (PROG 1. 2.) 3 ;", ErrorKind::Value);
    fails("X = (PROG 1. 2.) + (PROG 1.) ;", ErrorKind::Value);
}

/// Expected strings come from the CHAINE manual page.
#[test]
fn text_and_formats() {
    let r = ok("PRESS = 25.86 ; ICAS = 2 ; A = CHAI ' CASE:' ICAS ' PRESSURE :' PRESS ;
         B = CHAI ' CASE:' ICAS 'FORMAT' '(F6.2)' ' PRESSURE :' PRESS ;
         C = CHAI 'P=' FORMAT '(SP,1PE10.3)' PRESS ; IJK = 321 ; D1 = CHAI IJK*10 IJK*20 ;
         E1 = CHAI IJK/10 IJK/20 ; F = EXTR 'ABCDEF' 2 4 ;");
    assert_eq!(r.word("A"), " CASE:2 PRESSURE : 2.58600E+01");
    assert_eq!(r.word("B"), " CASE:2 PRESSURE : 25.86");
    assert_eq!(r.word("C"), "P=+2.586E+01");
    assert_eq!(r.word("D1"), "       321       321");
    assert_eq!(r.word("E1"), "         321       321");
    assert_eq!(r.word("F"), "BCD");
    let (_, lines) = listing("MESS 'X =' 3 0.25 VRAI ; SAUT 1 LIGN ; LIST 4 ;");
    assert_eq!(lines, [" X = 3 2.50000E-01 VRAI", "", " ENTIER valant : 4"]);
}

#[test]
fn output_before_an_error_is_kept_and_text_after_fin_is_ignored() {
    let (report, lines) = listing("MESS 'avant' ;\nMESS 'x' ; X = (1 ;");
    assert_eq!(lines, [" avant", " x"]);
    let e = report.error.unwrap();
    assert_eq!((e.kind, e.line), (ErrorKind::Syntax, Some(2)));
    let (report, _) = listing("DEBP P ; FIN ; FINP ; X = 1 ; P ; X = 2 ; ' (");
    assert!(report.error.is_none() && report.finished);
    assert_eq!(report.int("X"), 1);
}

#[test]
fn echo_follows_the_option() {
    let mut lines = Vec::new();
    gibiane_interp::run("X = 1 ;\nOPTI ECHO 0 ;\nY = 2 ;\n", |l| lines.push(l.to_owned()));
    assert_eq!(lines, [" $ X = 1 ;", " $ OPTI ECHO 0 ;"]);
}

#[test]
fn misuse_is_reported() {
    let e = fails("A = 1 ;\nB = A + NOPE ;", ErrorKind::Operand);
    assert!(e.message.contains("NOPE (nom non defini)"), "{e}");
    assert_eq!((e.operator.as_deref(), e.line), (Some("+"), Some(2)));
    fails("BIDON 1 2 ;", ErrorKind::UndefinedOperator);
    fails("X = 'a' + 1 ;", ErrorKind::Operand);
    fails("SI 1 ; FINSI ;", ErrorKind::Operand);
    fails("QUIT RIEN ;", ErrorKind::Syntax);
    fails("ERRE 'stop' ;", ErrorKind::User);
    fails("X = 1 2 ;", ErrorKind::Operand);
    fails("A B = 1 ;", ErrorKind::Operand);
    fails("X*ENTIER = 1.5 ;", ErrorKind::Operand);
    fails("X = SIN 1. 2. ;", ErrorKind::Operand);
    fails("TAB = SYMT 1 ;", ErrorKind::Unsupported);
    let e = fails("TAB = 'VIBR' 'INTERVALLE' 1. 2. ;", ErrorKind::Operand);
    assert_eq!(e.operator.as_deref(), Some("VIBR"));
    fails("OPTI DIME 2 MODE PLAN GENE ;", ErrorKind::Unsupported);
    fails("OPTI DIME 4 ;", ErrorKind::Value);
}

#[test]
fn an_assignment_without_any_operator_names_the_unknown_one() {
    for source in ["X = 'ZZNOOPER' 1.0 ;", "X = ZZNOOPER 1.0 ;", "X = 1.0 ZZNOOPER 2.0 ;"] {
        let e = fails(source, ErrorKind::UndefinedOperator);
        assert!(e.message.contains("ZZNOOPER"), "{e}");
    }
    // No word, or an operator that did run: the operands are at fault.
    fails("X = 1 2 ;", ErrorKind::Operand);
    fails("X = 1. + 1. 'ZZNOOPER' ;", ErrorKind::Operand);
    // Words stay ordinary values wherever one result is expected per name.
    let r = ok("A = 'ZZNOOPER' ; B = ZZAUTRE ; C D = 'un' 'deux' ; M = MOT 'DROI' ;");
    assert_eq!((r.word("A"), r.word("B")), ("ZZNOOPER", "ZZAUTRE"));
    assert_eq!((r.word("C"), r.word("D"), r.word("M")), ("un", "deux", "DROI"));
}

/// Two procedures used below: one gives two results, the other none.
const CALLS: &str = "DEBP DEUX A*FLOTTANT ; FINP 'r' (A * 2.) ; DEBP SANS A*FLOTTANT ; FINP ; ";

#[test]
fn a_value_no_name_receives_is_never_dropped() {
    // The word stands where the operator should, whatever its operands cost.
    for phrase in [
        "'QXV' 1. + 1.",
        "QXV 1. + 1.",
        "'QXV' (1. + 1.)",
        "'QXV' (DEUX 3.)",
        "'QXV' 2 * 3 EGA 6",
        "'QXV' 'a' EGA 'a'",
    ] {
        for source in [format!("{CALLS} X = {phrase} ;"), format!("{CALLS} {phrase} ;")] {
            let e = fails(&source, ErrorKind::UndefinedOperator);
            assert!(e.message.contains("QXV"), "{e}");
        }
    }
    // An operator is there: what it leaves behind is an operand too many.
    for (phrase, extra) in [
        ("DEUX 3. 'mot'", "MOT 'mot'"),
        ("'mot' DEUX 3.", "MOT 'mot'"),
        ("DEUX 3. (1 EGA 1)", "LOGIQUE"),
        ("DEUX (3. + 1.) (2. + 2.)", "FLOTTANT 4"),
        ("VRAI (1 EGA 1)", "LOGIQUE"),
        ("(1 EGA 1) (2 EGA 2)", "LOGIQUE"),
        ("('QXV') 1. + 1.", "FLOTTANT 2"),
        ("(1. 'mot')", "MOT 'mot'"),
    ] {
        let e = fails(&format!("{CALLS} X = {phrase} ;"), ErrorKind::Operand);
        assert!(e.message.contains(&format!("operande en trop : {extra}")), "{phrase}: {e}");
    }
    for phrase in ["SANS 3. (1. + 1.)", "SANS 3. (DEUX 1.)", "(1 EGA 1) (2 EGA 2)", "('QXV')"] {
        let e = fails(&format!("{CALLS} {phrase} ;"), ErrorKind::Operand);
        assert!(e.message.contains("operande en trop"), "{phrase}: {e}");
    }
}

#[test]
fn an_operand_does_not_stand_for_a_missing_result() {
    for phrase in ["'mot' SANS 3.", "SANS 3. 'mot'", "VRAI SANS 3.", "SANS 3."] {
        fails(&format!("{CALLS} X = {phrase} ;"), ErrorKind::Operand);
    }
    let e = fails(&format!("{CALLS} X = 'mot' SANS 3. ;"), ErrorKind::Operand);
    assert_eq!(e.operator.as_deref(), Some("SANS"));
}

#[test]
fn procedure_results_are_values_not_expressions() {
    for results in ["A + 1.", "1. '+' 1. +"] {
        let e = fails(&format!("DEBP P A*FLOTTANT ; FINP {results} ; X Y Z = P 1. ;"), ErrorKind::Operand);
        assert!(e.message.contains("symbole +"), "{e}");
    }
    fails("DEBP P A*FLOTTANT ; RESP A + 1. ; FINP ; X = P 1. ;", ErrorKind::Operand);
    let r = ok("DEBP P A*FLOTTANT ; RESP A ; FINP (A + 1.) '+' ; X Y Z = P 1. ;");
    assert_eq!((r.real("X"), r.real("Y"), r.word("Z")), (1.0, 2.0, "+"));
}

#[test]
fn legitimate_values_and_calls_still_assign() {
    let r = ok(&format!(
        "{CALLS} A = 'QXV' ; B = QXV ; C = ('QXV') ; D1 E1 = 'un' 1. + 1. ; F G = 'un' (2 * 3) ;
         H = DEUX 3. ; I J = DEUX 4. ; K = (DEUX 3.) ; L = DEUX (1. + 2.) ;
         M N = DEUX 5. ; O P Q = 'un' 'deux' VRAI ; R = A ; S = A EGA 'QXV' ; T = 1. + 1. ;
         U = MOT 'DROI' ; V1 = 'DEUX' 3. ; W = 3. DEUX ; DEUX 3. ; (DEUX 3.) ; SANS 3. ; 1. + 1. ;"
    ));
    for name in ["A", "B", "C", "R"] {
        assert_eq!(r.word(name), "QXV", "{name}");
    }
    // Results beyond the names given are the caller's to ignore.
    for name in ["H", "I", "K", "L", "M", "V1", "W"] {
        assert_eq!(r.word(name), "r", "{name}");
    }
    assert_eq!((r.word("D1"), r.real("E1"), r.word("F"), r.int("G")), ("un", 2.0, "un", 6));
    assert_eq!((r.real("J"), r.real("N"), r.real("T")), (8.0, 10.0, 2.0));
    assert_eq!((r.word("O"), r.word("P"), r.word("U")), ("un", "deux", "DROI"));
    assert!(r.logical("Q") && r.logical("S"));
    // Numbers in a row, computed or not, are one value: a point.
    let r = ok("OPTI DIME 2 ; P = 5. 1. + 1. ; Q = (1. + 1.) (2. * 3.) ; X Y = COOR P ; Z T = COOR Q ;");
    assert_eq!((r.real("X"), r.real("Y"), r.real("Z"), r.real("T")), (5.0, 2.0, 2.0, 6.0));
}

/// Two reals each, which parentheses turn into a point in dimension 2.
const REALS: &str = "OPTI DIME 2 ; DEBP DBL A*FLOTTANT ; FINP A (A * 2.) ;
    DEBP SANS A*FLOTTANT ; FINP ; P = 1. 2. ; ";

#[test]
fn a_point_made_of_one_call_stays_the_result_of_that_call() {
    for phrase in ["(COOR P)", "(DBL 4.)", "((DBL 4.))", "COOR P", "DBL 4."] {
        ok(&format!("{REALS} {phrase} ;"));
    }
    let r = ok(&format!("{REALS} X = (DBL 4.) ; U V = COOR X ; Q = (COOR P) ; Y Z = COOR Q ;"));
    assert_eq!((r.real("U"), r.real("V"), r.real("Y"), r.real("Z")), (4.0, 8.0, 1.0, 2.0));
    // Coordinates written, or taken from several calls, belong to no call.
    for phrase in [
        "(1. 2.)",
        "(1. (1. + 1.))",
        "((1. + 1.) (2. + 2.))",
        "(COOR P) (DBL 4.)",
        "DBL 4. (COOR P)",
        "SANS 3. (COOR P)",
        "X = (COOR P) (DBL 4.)",
        "X = P (COOR P)",
    ] {
        let e = fails(&format!("{REALS} {phrase} ;"), ErrorKind::Operand);
        assert!(e.message.contains("operande en trop : POINT"), "{phrase}: {e}");
    }
}

#[test]
fn a_lone_value_does_not_fill_several_names() {
    let set = "W = 'abcd' ; O = MOT 'DROI' ; T = TABLE ; T . 1 = 3 ; T . 2 = 'mot' ; Y = 77 ;";
    for phrase in ["W", "O", "T . 1", "T . 2", "'abcd'", "3", "(W)"] {
        let e = fails(&format!("{set} X Y = {phrase} ;"), ErrorKind::Operand);
        assert!(e.message.contains("1 resultat(s) pour 2 nom(s)"), "{phrase}: {e}");
    }
    let r = ok(&format!("{set} A = W ; B = O ; C = T . 1 ; D1 E1 = W O2 ; F G = (T . 1) W ;"));
    assert_eq!((r.word("A"), r.word("B"), r.int("C")), ("abcd", "DROI", 3));
    assert_eq!((r.word("D1"), r.word("E1"), r.int("F"), r.word("G")), ("abcd", "O2", 3, "abcd"));
}

#[test]
fn parentheses_do_not_hide_a_call_without_result() {
    for source in [
        "DEBP P B*FLOTTANT ; FINP (SANS B 'wrong') ; X = P 2. ;",
        "DEBP P B*FLOTTANT ; RESP ('wrong' SANS B) ; FINP ; X = P 2. ;",
        "X = (SANS 3. 'wrong') ;",
        "X = ((SANS 3. 'wrong')) ;",
        "X Y = 1. (SANS 3. 'wrong') ;",
        "X = CHAI (SANS 3. 'wrong') ;",
        "T = TABLE ; T . (SANS 3. 'wrong') = 1 ;",
        "(SANS 3. 'wrong') ;",
    ] {
        let e = fails(&format!("{CALLS} {source}"), ErrorKind::Operand);
        assert_eq!(e.operator.as_deref(), Some("SANS"), "{source}: {e}");
        assert!(e.message.contains("operande en trop : MOT 'wrong'"), "{source}: {e}");
    }
    for source in
        ["SI (SANS 3. (1 EGA 1)) ; FINSI ;", "SI SANS 3. (1 EGA 1) ; FINSI ;", "REPE B SANS 3. 2 ; FIN B ;"]
    {
        let e = fails(&format!("{CALLS} {source}"), ErrorKind::Operand);
        assert_eq!(e.operator.as_deref(), Some("SANS"), "{source}: {e}");
    }
    let r = ok(&format!(
        "{CALLS} DEBP P B*FLOTTANT ; SANS B ; (SANS B) ; FINP ('right') (B + 1.) (MOT 'DROI') B ;
         X Y Z T = P 2. ; (SANS 3.) ; U V = ('un' 'deux') ; SI (1 EGA 1) ; W = 1 ; FINSI ;"
    ));
    assert_eq!((r.word("X"), r.real("Y"), r.word("Z"), r.real("T")), ("right", 3.0, "DROI", 2.0));
    assert_eq!((r.word("U"), r.word("V"), r.int("W")), ("un", "deux", 1));
}

#[test]
fn a_matrix_of_a_word_alone_names_the_expected_type() {
    for (source, op, found) in [
        ("R = 'RIGI' 'QXV' ;", "RIGI", "MOT 'QXV'"),
        ("W = 'QXV' ; R = MASS W ;", "MASS", "MOT 'QXV'"),
        ("R = RIGI QXV ;", "RIGI", "QXV (nom non defini)"),
    ] {
        let e = fails(source, ErrorKind::Value);
        assert_eq!(e.operator.as_deref(), Some(op));
        assert!(e.message.contains("MMODEL") && e.message.contains(found), "{e}");
    }
    // With a value and a support the word is read as an unknown, and is wrong.
    let e = fails("OPTI DIME 2 ; P = 0. 0. ; R = RIGI 'QXV' 2. P ;", ErrorKind::Value);
    assert!(e.message.contains("inconnue non reconnue : QXV"), "{e}");
    fails("OPTI DIME 2 ; P = 0. 0. ; R = RIGI 'UX' P ;", ErrorKind::Operand);
    ok("OPTI DIME 2 ; P = 0. 0. ; R = RIGI 'UX' 2. P ; M = MASS 'DEPL' 2. P ;");
}

#[test]
fn meshes_and_selections() {
    let r = ok("OPTI DIME 2 ELEM QUA4 DENS 0.1 ;
         A = 0. 0. ; B = 2. 0. ; L = A D 4 B ; S = L TRAN 2 (0. 1.) ;
         NN = NBNO S ; NE = NBEL S ; R = COTE 2 S ; NR = NBEL R ; C = NBEL (CONT S) ;
         P = POIN S 'PROC' (1.1 0.4) ; X Y = COOR P ;
         F1 = POIN L 'FINA' ; EF = F1 EGA B ; I1 = POIN L 2 ; XI = COOR 1 I1 ;
         Q = S POIN 'DROI' (0. 1.) (2. 1.) 1.E-6 ; NQ = NBNO Q ;
         E1 = NBEL (S ELEM 'APPU' 'LARG' Q) ; E2 = NBEL (S ELEM 'CONT' P 'TOUS') ;
         S2 = S PLUS (2. 0.) ; TT = S ET S2 ; N1 = NBNO TT ; ELIM TT 1.E-6 ; N2 = NBNO TT ;
         CX = COOR 1 S ; MX = MAXI CX ; COL = S COUL ROUG ; NC = NBEL (COL ELEM ROUG) ;
         V = EXTR (COOR 1 TT) SCAL (POIN TT 'PROC' (4. 1.)) ; W = EXTR (ELEM S 'TYPE') 1 ;");
    assert_eq!((r.int("NN"), r.int("NE"), r.int("NR"), r.int("C")), (15, 8, 2, 12));
    assert_eq!((r.real("X"), r.real("Y"), r.real("XI"), r.real("MX")), (1.0, 0.5, 0.5, 2.0));
    assert!(r.logical("EF"));
    assert_eq!((r.int("NQ"), r.int("E1"), r.int("E2")), (5, 4, 4));
    assert_eq!((r.int("N1"), r.int("N2"), r.int("NC")), (30, 27, 8));
    assert_eq!((r.real("V"), r.word("W")), (4.0, "QUA4"));
    fails("OPTI DIME 2 ELEM SEG2 ; P = 0. 0. 0. ;", ErrorKind::Operand);
    fails("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; L = DROI 3 A A ;", ErrorKind::Mesh);
    fails("P = 0. 0. ;", ErrorKind::Operand);
}

/// Sides are cheap; what they would enclose is refused before it is built.
#[test]
fn oversized_meshes_are_refused() {
    let square = "A = 0. 0. ; B = 1. 0. ; C = 1. 1. ; D1 = 0. 1. ; N = 5000 ;
         L1 = DROI N A B ; L2 = DROI N B C ; L3 = DROI N C D1 ; L4 = DROI N D1 A ;";
    for elem in ["QUA4", "TRI3", "QUA8", "TRI6"] {
        for build in ["DALL L1 L2 L3 L4", "L1 TRAN N (0. 1.)", "REGL N L1 (INVE L3)", "DROI 9000000 A C"] {
            let e = fails(&format!("OPTI DIME 2 ELEM {elem} ; {square} S = {build} ;"), ErrorKind::Mesh);
            assert!(e.operator.is_some() && e.line.is_some(), "{e}");
        }
    }
    let plane = "OPTI DIME 2 ELEM QUA4 ; O = 0. 0. ; A = 1. 0. ; B = 0. 1. ;";
    fails(&format!("{plane} L = CERC 9000000 A O B ;"), ErrorKind::Mesh);
    fails(&format!("{plane} L = DROI -9223372036854775808 A B DINI 1. DFIN 1. ;"), ErrorKind::Mesh);
    // The limit covers the session, whatever the operator that repeats.
    let e = fails(
        &format!("{plane} S = (DROI 1000 O A) TRAN 1000 B ; REPE I 9 ; T = S PLUS A ; FIN I ;"),
        ErrorKind::Mesh,
    );
    assert_eq!(e.operator.as_deref(), Some("PLUS"));
    fails(
        &format!("{plane} S = (DROI 1000 O A) TRAN 1000 B ; REPE I 9 ; T = S TOUR 90. O ; FIN I ;"),
        ErrorKind::Mesh,
    );
    fails(
        "OPTI DIME 3 ELEM QUA4 ; O = 0. 0. 0. ; S = (DROI 300 O (1. 0. 0.)) TRAN 300 (0. 1. 0.) ;
         V = S VOLU 300 TRAN (0. 0. 1.) ;",
        ErrorKind::Mesh,
    );
}

#[test]
fn nodal_fields() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 4. 0. ; L = A D 4 B ;
         F = MANU 'CHPO' L 2 'UX' 1. 'UY' (PROG 0. 1. 2. 3. 4.) 'NATURE' 'DIFFUS' ;
         M = MAXI F ; MX = MAXI F 'AVEC' (MOTS UX) ; UB = EXTR F 'UY' B ;
         G = (2. * F) - F + 1. ; GB = EXTR G UY B ;
         C = EXTR (EXCO 'UY' F) 'SCAL' B ; H = NOMC 'T' (COOR 1 L) ; HB = EXTR H 'T' B ;
         R = RESU F ; RX = MAXI (EXCO 'UX' R) ; E = EVOL 'CHPO' F 'UY' L ;
         AR = EXTR (SOMM E) 1 ; N = EXTR F 'NATU' ; V = RESU (EXTR F 'VALE' 'UY' L) ;
         K = EXTR ((EXCO 'UY' F) * (EXCO 'UY' F)) SCAL B ;");
    assert_eq!((r.real("M"), r.real("MX"), r.real("UB"), r.real("GB")), (4.0, 1.0, 4.0, 5.0));
    assert_eq!((r.real("C"), r.real("HB"), r.real("RX"), r.real("AR")), (4.0, 4.0, 5.0, 8.0));
    assert_eq!((r.word("N"), r.real("V"), r.real("K")), ("DIFFUS", 10.0, 16.0));
    let setup = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; F = MANU 'CHPO' A 'UX' 1. ;";
    fails(&format!("{setup} X = EXTR F 'UZ' A ;"), ErrorKind::Value);
    fails(&format!("{setup} X = EXTR F 'UX' (1. 1.) ;"), ErrorKind::Value);
    fails(&format!("{setup} X = MANU 'CHPO' A 'UX' (PROG 1. 2.) ;"), ErrorKind::Value);
}

#[test]
fn undefined_names_are_words() {
    let r = ok("X = NOPE ; T = TYPE X ;");
    assert_eq!(r.get("X"), &Scalar::Word("NOPE".into()));
}

const SQUARE: &str = "OPTI DIME 2 ELEM QUA4 ; P1 = 0. 0. ; P2 = 2. 0. ;
    L = DROI 2 P1 P2 ; S = L TRAN 2 (0. 1.) ; ";

/// A path for a file written by a program, unique to the calling test.
fn scratch(name: &str) -> String {
    let path = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_file(&path);
    path.to_str().unwrap().to_owned()
}

#[test]
fn else_if_chains_share_one_finsi() {
    let r = ok("DEBP SIGNE X*FLOTTANT ; SI (X > 0) ; S = 1 ; SINON SI (X < 0) ; S = -1 ;
           SINON ; S = 0 ; FINSI ; FINP S ;
         A = SIGNE 2. ; B = SIGNE -2. ; C = SIGNE 0. ;
         SI FAUX ; D = 1 ; SINON ; SI VRAI ; D = 2 ; FINSI ; FINSI ;");
    assert_eq!((r.int("A"), r.int("B"), r.int("C"), r.int("D")), (1, -1, 0, 2));
    fails("SI VRAI ; SINON X ; FINSI ;", ErrorKind::Syntax);
}

#[test]
fn optional_arguments_and_local_names() {
    let r = ok(
        "LOC = 7 ; DEBP P X*ENTIER Y/'FLOTTANT' ; LOC = X ; SI (EXIS Y) ; Z = Y ; SINON ; Z = -1. ; FINSI ;
           FINP Z ; A = P 1 ; B = P 2 3. ; E1 = EXIS LOC ; E2 = EXIS JAMAIS ;
         T = TABL ; T . 'K' = 1 ; E3 = EXIS T 'K' ; E4 = EXIS T 'L' ; TY = TYPE T ;",
    );
    assert_eq!((r.real("A"), r.real("B"), r.int("LOC")), (-1.0, 3.0, 7));
    assert!(r.logical("E1") && !r.logical("E2") && r.logical("E3") && !r.logical("E4"));
    assert_eq!(r.word("TY"), "TABLE");
}

#[test]
fn loads_follow_their_evolution() {
    let r = ok(&format!(
        "{SQUARE} F = MANU CHPO P2 'FX' 10. ; EV = EVOL MANU (PROG 0. 1.) (PROG 0. 4.) ;
         C = CHAR 'MECA' F EV ; D = CHAR 'THER' (MANU CHPO P1 'T' 1.) EV ; CD = C ET D ;
         V = EXTR (TIRE CD 0.5 'MECA') 'FX' P2 ; W = EXTR (TIRE CD 0.25 'THER') 'T' P1 ;
         N = DIME CD ; TY = TYPE CD ; X = EXTR EV ORDO ; M = MAXI X ;"
    ));
    assert_eq!((r.real("V"), r.real("W"), r.int("N"), r.real("M")), (20.0, 1.0, 2, 4.0));
    assert_eq!(r.word("TY"), "CHARGEME");
}

#[test]
fn field_components_and_restrictions() {
    let r = ok(&format!(
        "{SQUARE} F = MANU CHPO S 'UX' 3. 'UY' 4. ; G = NOMC 'SCAL' (EXCO F 'UX') ;
         E1 = EXIS F 'UX' ; E2 = EXIS F 'UZ' ; A = EXTR G 'SCAL' P1 ;
         R = REDU F (MANU POI1 P1) ; N = NBNO (EXTR R MAIL) ;
         NF = NORM F ; B = EXTR NF 'SCAL' P2 ; NP = NORM (3. 4.) ;
         PS = EXTR (PSCA F F) 'SCAL' P1 ; PP = PSCA (1. 2.) (3. 4.) ;
         PV = PVEC (1. 0.) (0. 1.) ; FV = EXTR (PVEC F (MANU CHPO S 'UX' 1. 'UY' 0.)) 'SCAL' P1 ;
         T = EXCO (ENLE F 'UY') 'UX' 'T' ;"
    ));
    assert!(r.logical("E1") && !r.logical("E2"));
    assert_eq!((r.real("A"), r.int("N"), r.real("B"), r.real("NP")), (3.0, 1, 5.0, 5.0));
    assert_eq!((r.real("PS"), r.real("PP"), r.real("PV"), r.real("FV")), (25.0, 11.0, 1.0, -4.0));
}

#[test]
fn integrals_over_a_model() {
    let r = ok(&format!(
        "{SQUARE} MO = MODE S 'MECANIQUE' 'ELASTIQUE' ; X = COOR 1 S ;
         I1 = INTG MO (MANU CHPO S 'SCAL' 3.) ; I2 = INTG MO X ;
         G = CHAN CHAM X MO 'STRESSES' ; I3 = INTG MO G ;
         C = CHAN 'GRAVITE' MO G ; I4 = INTG MO C ;
         NO = CHAN 'NOEUD' MO G ; I5 = INTG MO NO 'SCAL' ;"
    ));
    close(r.real("I1"), 6.0, 1e-12);
    for name in ["I2", "I3", "I4", "I5"] {
        // The integral of x over [0, 2] x [0, 1].
        close(r.real(name), 2.0, 1e-12);
    }
}

#[test]
fn a_field_is_projected_onto_another_mesh() {
    let r = ok(&format!(
        "{SQUARE} F = COOR 1 S ; Q = 0.3 0.7 ; G = PROI (MANU POI1 Q) S F ; V = EXTR G 'SCAL' Q ;"
    ));
    close(r.real("V"), 0.3, 1e-12);
    fails(&format!("{SQUARE} F = COOR 1 S ; G = PROI (MANU POI1 (5. 5.)) S F ;"), ErrorKind::Value);
}

#[test]
fn projection_tolerance_does_not_depend_on_the_origin() {
    // Written out in full: 0.5001220703125 is exact next to 1e12.
    for (x0, x1, xq) in
        [("0.", "1.", "0.5001220703125"), ("1000000000000.", "1000000000001.", "1000000000000.5001220703125")]
    {
        let setup = format!(
            "OPTI DIME 2 ELEM TRI3 ; A = {x0} 0. ; B = {x1} 0. ; C = {x1} 1. ;
             T = MANU TRI3 A B C ; F = MANU 'CHPO' T 1 'SCAL' 1. ; "
        );
        let r =
            ok(&format!("{setup} Q = {xq} 0.25006103515625 ; V = EXTR (PROI (MANU POI1 Q) T F) 'SCAL' Q ;"));
        close(r.real("V"), 1.0, 1e-12);
        // Just above the hypotenuse, so outside the triangle.
        fails(&format!("{setup} Q = {xq} 0.5003 ; G = PROI (MANU POI1 Q) T F ;"), ErrorKind::Value);
    }
}

#[test]
fn errors_raised_by_the_program() {
    let e = fails("ERRE CONTROLE 'valeur' 3 ;", ErrorKind::User);
    assert_eq!(e.message, "CONTROLE valeur 3");
    assert_eq!(fails("ERRE 5 ;", ErrorKind::User).message, "erreur numero 5");
    ok("TEMPS ; TEMPS ZERO ; T = TEMPS 'CPU' ; SI (T < 0) ; ERRE 'non' ; FINSI ;");
}

#[test]
fn mesh_operators_from_gibiane() {
    let r = ok(&format!(
        "{SQUARE} C = CONT S ; N1 = NBEL C ; S2 = SYME S 'DROIT' P1 (0. 1.) ; X = MINI (COOR 1 S2) ;
         S3 = INVE S ; S4 = ORIE S3 ; N2 = NBEL (INTE S S4) ;
         A = POIN S 'SUPE' 'X' 1. ; N3 = NBNO A ; B = POIN S 'INFERIEUR' 2 0.5 ; N4 = NBNO B ;
         D = POIN S 'COMPRIS' (0. 0.) (1. 0.5) ; N5 = NBNO D ;
         R = ROTA 4 90. (DROI 2 (1. 0.) (2. 0.)) (0. 0.) ; N6 = NBEL R ;
         T = ROTA (1. 0.) 90. (0. 0.) ; Y = COOR 2 T ;
         K = COUT (DROI 4 (0. 0.) (1. 0.)) (DROI 2 (0. 1.) (1. 1.)) ; N7 = NBEL K ;
         DENS 0.5 ; V = VALE DENS ;
         N8 = NBEL (DIFF S (ELEM S 1)) ;
         OPTI ELEM TRI3 ; U = SURF C ; N9 = NBEL (CONT U) ;"
    ));
    assert_eq!((r.int("N1"), r.real("X"), r.int("N2")), (8, -2.0, 4));
    assert_eq!((r.int("N3"), r.int("N4"), r.int("N5"), r.int("N6"), r.int("N7")), (6, 6, 4, 8, 6));
    assert_eq!((r.real("V"), r.int("N8"), r.int("N9")), (0.5, 3, 8));
    close(r.real("Y"), 1.0, 1e-15);
}

#[test]
fn volumes_and_their_envelope_from_gibiane() {
    let r = ok("OPTI DIME 3 ELEM QUA4 ; L = DROI 1 (0. 0. 0.) (1. 0. 0.) ;
         S = L TRAN 1 (0. 1. 0.) ; V = VOLU S TRAN 2 (0. 0. 1.) ; N1 = NBEL V ; N2 = NBEL (ENVE V) ;
         W = VOLU (S PLUS (2. 0. 0.)) 'ROTA' 3 90. (0. 0. 0.) (0. 1. 0.) ; N3 = NBEL W ;
         M = SYME V 'PLAN' (0. 0. 0.) (1. 0. 0.) (0. 1. 0.) ; Z = MINI (COOR 3 M) ;
         OPTI ELEM TET4 ; T = VOLU S TRAN 1 (0. 0. 1.) ; N4 = NBEL T ;");
    assert_eq!((r.int("N1"), r.int("N2"), r.int("N3"), r.int("N4")), (2, 10, 3, 6));
    assert_eq!(r.real("Z"), -1.0);
}

#[test]
fn elim_merges_coincident_nodes() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = DROI 1 (0. 0.) (1. 0.) ; B = DROI 1 (1. 0.) (2. 0.) ;
         C = A ET B ; N1 = NBNO C ; ELIM C 0.001 ; N2 = NBNO C ;");
    assert_eq!((r.int("N1"), r.int("N2")), (4, 3));
}

#[test]
fn clouds_deformed_shapes_and_vectors() {
    let r = ok(&format!(
        "{SQUARE} N = NUAG 'T' (PROG 0. 1.) 'E' (PROG 2. 3.) ; V = EXTR (EXTR N 'E') 2 ; D = DIME N ;
         F = MANU CHPO S 'UX' 0.1 'UY' 0. ; DE = DEFO S F 1. ROUG ; VE = VECT F 2. ;
         T1 = TYPE DE ; T2 = TYPE VE ; T3 = TYPE N ;
         TRAC DE ; DESS (EVOL MANU (PROG 0. 1.) (PROG 0. 1.)) ;"
    ));
    assert_eq!((r.real("V"), r.int("D")), (3.0, 2));
    assert_eq!((r.word("T1"), r.word("T2"), r.word("T3")), ("DEFORME", "VECTEUR", "NUAGE"));
    assert!(r.warnings.iter().any(|w| w.contains("OPTI TRAC")));
}

#[test]
fn svg_files_for_meshes_and_curves() {
    let path = scratch("plot.svg");
    let second = scratch("plot_2.svg");
    ok(&format!(
        "{SQUARE} OPTI TRAC '{path}' ; F = MANU CHPO S 'UX' 0.1 'UY' 0. ;
         TRAC ((DEFO S F 1. ROUG) ET (DEFO S F 0. BLEU)) ; DESS (EVOL MANU (PROG 0. 1.) (PROG 0. 1.)) ;"
    ));
    let mesh = std::fs::read_to_string(path).unwrap();
    assert!(mesh.starts_with("<svg xmlns") && mesh.ends_with("</svg>\n"));
    assert_eq!(mesh.matches("<polyline").count(), 32);
    assert!(mesh.contains("#d8281f") && mesh.contains("#1f4fd8"));
    assert_eq!(std::fs::read_to_string(second).unwrap().matches("<polyline").count(), 1);
}

#[test]
fn vtk_and_csv_exports() {
    let (grid, table) = (scratch("out.vtk"), scratch("out.csv"));
    let stem = grid.strip_suffix(".vtk").unwrap();
    ok(&format!(
        "{SQUARE} F = MANU CHPO S 'UX' 1. 'UY' 2. ; G = MANU CHPO S 'T' 5. ;
         MO = MODE S 'MECANIQUE' 'ELASTIQUE' ; E = CHAN CHAM G MO 'GRAVITE' ;
         OPTI SORT '{stem}' ; SORT VTK S 'MESH' F 'DEPL' G 'TEMP' E 'ELT' TEMPS 1 FORMAT ;
         OPTI SORT '{table}' ; SORT EXCE (PROG 0. 1.) (PROG 2. 3. 4.) SEPA VIRG ;"
    ));
    let vtk = std::fs::read_to_string(grid).unwrap();
    for part in [
        "# vtk DataFile Version 3.0\n",
        "POINTS 9 double\n",
        "CELLS 4 20\n",
        "CELL_TYPES 4\n9\n",
        "POINT_DATA 9\nVECTORS DEPL double\n1e0 2e0 0e0\n",
        "SCALARS TEMP_T double 1\n",
        "CELL_DATA 4\nSCALARS ELT_T double 1\nLOOKUP_TABLE default\n5e0\n",
    ] {
        assert!(vtk.contains(part), "{part} missing in {vtk}");
    }
    assert_eq!(std::fs::read_to_string(table).unwrap(), "L1,L2\n0e0,2e0\n1e0,3e0\n,4e0\n");
    fails("SORT EXCE (PROG 1.) ;", ErrorKind::Operand);
}

#[test]
fn saved_objects_come_back_in_another_run() {
    let file = scratch("state.sauv");
    let saved = format!(
        "{SQUARE} OPTI SAUV '{file}' ; F = MANU CHPO S 'UX' 1.5 ; MO = MODE S 'MECANIQUE' 'ELASTIQUE' ;
         MA = MATE MO 'YOUN' 1000. 'NU' 0.25 ; RI = RIGI MO MA ; CL = BLOQ 'UX' P1 ;
         T = TABL ; T . 'SELF' = T ; T . P1 = 'é l''a' ; T . 2 = PROG 1. 2. ;
         SAUV F S MO MA RI CL T P1 P2 ;"
    );
    ok(&saved);
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 REST '{file}' ; REST ;
         V = EXTR F 'UX' P2 ; N = NBEL S ; W = T . 'SELF' . P1 ; X = EXTR (T . 2) 2 ; K = TYPE RI ;
         U = RESO (RI ET CL ET (BLOQ 'UY' (DROI 1 P1 P2))) (MANU CHPO P2 'FX' 1.) ; Y = EXTR U 'UX' P2 ;"
    ));
    assert_eq!((r.real("V"), r.int("N"), r.real("X")), (1.5, 4, 2.0));
    assert_eq!((r.word("W"), r.word("K")), ("é l'a", "RIGIDITE"));
    std::fs::write(&file, "GIBIANE-SAUV-1\n999999999 1 2\n").unwrap();
    fails(&format!("OPTI REST '{file}' ; REST ;"), ErrorKind::Value);
    fails("REST ;", ErrorKind::Operand);
}

/// `ROTA` of 2000 segments by 100 000 layers asks for 200 million nodes: it must
/// be refused before any grid is built.
#[test]
fn oversized_sweeps_are_refused_before_allocating() {
    let line = "OPTI DIME 2 ELEM QUA4 ; P1 = 1. 0. ; P2 = 2. 0. ; L = DROI 2000 P1 P2 ; C = 0. 0. ;";
    let e = fails(&format!("{line} S = ROTA 100000 90. L C ;"), ErrorKind::Mesh);
    assert!(e.to_string().contains("noeuds demandes"), "{e}");
    let square = "OPTI DIME 3 ELEM QUA4 ; P1 = 0. 0. 0. ; P2 = 1. 0. 0. ;
         S = TRAN 100 (DROI 100 P1 P2) (0. 1. 0.) ;";
    fails(&format!("{square} V = VOLU S 'TRAN' 100000 (0. 0. 1.) ;"), ErrorKind::Mesh);
    let lines = "OPTI DIME 2 ELEM TRI3 ; A = DROI 10 (0. 0.) (1. 0.) ; B = DROI 2000 (0. 1.) (1. 1.) ;";
    fails(&format!("{lines} S = COUT A B 100000 ;"), ErrorKind::Mesh);
}

#[test]
fn reversing_points_keeps_them() {
    let r = ok("OPTI DIME 2 ELEM QUA4 ; M = INVE (MANU POI1 (1. 0.)) ; N = NBEL M ;");
    assert_eq!(r.int("N"), 1);
}

#[test]
fn a_restored_side_must_belong_to_its_mesh() {
    let file = scratch("side.sauv");
    // One mesh `M` of one point on node 0, whose only side is a point on node 1.
    let color = "s44454641";
    let body = format!("s4d M 1 0 {color} 1 0 1 1 0 {color} 1 1 0");
    std::fs::write(&file, format!("GIBIANE-SAUV-1\n2 0 0 0 0 1 0 0 0\n1\n{body}\n")).unwrap();
    let restored = format!("OPTI DIME 2 ELEM QUA4 REST '{file}' ; REST ;");
    fails(&restored, ErrorKind::Value);
    fails(&format!("{restored} N = M TRAN (1. 0.) ;"), ErrorKind::Value);
}

#[test]
fn intg_matches_field_and_model_by_their_elements() {
    let two = "OPTI DIME 2 ELEM QUA4 ;
         A = TRAN 1 (DROI 1 (0. 0.) (1. 0.)) (0. 1.) ;
         B = A PLUS (10. 0.) ;
         MA = MODE A 'THERMIQUE' ; MB = MODE B 'THERMIQUE' ;
         F = MANU CHPO (A ET B) 'T' 6. ; FA = CHAN 'CHAM' F MA ; FAB = CHAN 'CHAM' F (MA ET MB) ;";
    let e = fails(&format!("{two} X = INTG MB FA ;"), ErrorKind::Value);
    assert!(e.to_string().contains("sans valeur"), "{e}");
    // A field on more than the model is integrated over the model alone.
    let r = ok(&format!("{two} X = INTG MA FA ; Y = INTG MB FAB ; Z = INTG (MA ET MB) FAB ;"));
    assert_eq!((r.real("X"), r.real("Y"), r.real("Z")), (6.0, 6.0, 12.0));
    fails(&format!("{two} X = INTG (MA ET MB) FA ;"), ErrorKind::Value);
}

#[test]
fn proi_tolerance_follows_the_element_not_the_coordinates() {
    let line = "OPTI DIME 2 ELEM SEG2 ; P1 = 1.E9 0. ; P2 = 1000000001. 0. ; L = DROI 1 P1 P2 ;
         F = MANU CHPO L 'T' (PROG 0. 1.) ;";
    let r = ok(&format!("{line} Q = 1000000000.25 0. ; G = PROI (MANU POI1 Q) L F ; X = EXTR G 'T' Q ;"));
    assert_eq!(r.real("X"), 0.25);
    let e = fails(&format!("{line} G = PROI (MANU POI1 (1.E9 500.)) L F ;"), ErrorKind::Value);
    assert!(e.to_string().contains("hors du maillage"), "{e}");
    // An inclined segment there still holds its own points.
    ok("OPTI DIME 2 ELEM SEG2 ; L = DROI 1 (1.E9 1.E9) (1000000003. 1000000001.) ;
         F = MANU CHPO L 'T' 1. ; G = PROI (DROI 3 (1.E9 1.E9) (1000000003. 1000000001.)) L F ;");
}

/// A second run reads the matrices and models of the first one, and must find
/// the same numbers with them.
#[test]
fn restored_masses_and_models_keep_their_meaning() {
    let file = scratch("oscillator.sauv");
    let restored = |source: &str| ok(&format!("OPTI DIME 2 ELEM QUA4 REST '{file}' ; REST ; {source}"));
    let hertz = 2.0 / (2.0 * std::f64::consts::PI);
    // The mass comes first: only its subtype tells it from the stiffness.
    let vibration = "TB = VIBR SIMULTANE 0. 1 M K ; F = TB . MODES . 1 . FREQUENCE ;";
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 SAUV '{file}' ; A = 0. 0. ; K = RIGI UX 4. A ; M = 'MASS' UX 1. A ;
         {vibration} SAUV M K ;"
    ));
    close(r.real("F"), hertz, 1e-12);
    close(restored(vibration).real("F"), hertz, 1e-12);

    let solution = "BL = BLOQ UZ S ; U = RESO ((RIGI MO MA) ET BL) (FORC FR 7. P) ; X = EXTR U UR P ;";
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA8 MODE AXIS SAUV '{file}' ; A = 1. 0. ; P = 2. 0. ; S = (DROI 3 A P) TRAN 1 (0. 0.3) ;
         MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 100. NU 0.3 ; {solution} SAUV S MO MA P ;"
    ));
    assert_eq!(restored(solution).real("X"), r.real("X"));

    let solution = "BL = BLOQ 'T' (COTE 4 S) ; KT = (COND MT MA) ET (CONV MC MH) ET BL ;
         U = RESO KT ((DEPI BL 90.) ET (CONV MC MH 'T' 15.)) ; X = EXTR U 'T' P ;";
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA8 MODE AXIS SAUV '{file}' ; A = 1. 0. ; P = 2. 0. ; S = (DROI 3 A P) TRAN 1 (0. 0.3) ;
         MT = MODE S THERMIQUE ; MA = MATE MT 'K' 2.5 ; MC = MODE (COTE 2 S) THERMIQUE CONVECTION ;
         MH = MATE MC 'H' 12. ; {solution} KX = CONV MC MH ; SAUV S MT MA MC MH P KX ;"
    ));
    let back = restored(&format!(
        "{solution} KR = (COND MT MA) ET KX ET BL ;
         Y = EXTR (RESO KR ((DEPI BL 90.) ET (CONV MC MH 'T' 15.))) 'T' P ;"
    ));
    assert_eq!((back.real("X"), back.real("Y")), (r.real("X"), r.real("X")));
}

#[test]
fn malformed_matrices_are_refused_on_restore() {
    let file = scratch("matrix.sauv");
    let restored = format!("OPTI DIME 2 ELEM QUA4 REST '{file}' ; REST ; U = RESO K (MANU CHPO A 'FX' 1.) ;");
    let write = |matrix: &str| {
        let body = format!("s41 P 0 s4b K {matrix}");
        std::fs::write(&file, format!("GIBIANE-SAUV-1\n1 0 0 0 0\n2\n{body}\n")).unwrap();
    };
    // Kind 0, one block of one `POI1` element; then its unknowns and terms.
    let head = "0 1 E 0 s44454641 1 0";
    write(&format!("{head} 1 0 s5558 1 4"));
    ok(&restored);
    for (matrix, why) in [
        (format!("{head} 0 0"), "no unknown"),
        (format!("{head} 0 1 4"), "a term without unknown"),
        (format!("{head} 1 0 s5558 0"), "no term"),
        (format!("{head} 1 0 s5558 2 4 4"), "too many terms"),
        (format!("{head} 1 1 s5558 1 4"), "a node outside the element"),
        ("0 1 C 1 0 0".to_owned(), "a condition without term"),
        ("9 1 E 0 s44454641 1 0 1 0 s5558 1 4".to_owned(), "an unknown kind"),
    ] {
        write(&matrix);
        let e = fails(&restored, ErrorKind::Value);
        assert_eq!(e.operator.as_deref(), Some("REST"), "{why}");
        assert!(e.to_string().contains("***** ERREUR"), "{why}: {e}");
    }
}

// Wave 3B operators.

const PLATE: &str = "OPTI DIME 2 ELEM QUA4 ; P0 = 0. 0. ; P1 = 2. 0. ; P2 = 2. 1. ; P3 = 0. 1. ;
    S = DALL (DROI 2 P0 P1) (DROI 1 P1 P2) (DROI 2 P2 P3) (DROI 1 P3 P0) ;
    MO = MODE S 'MECANIQUE' 'ELASTIQUE' ; MA = MATE MO 'YOUN' 1. 'NU' 0.3 ; ";

#[test]
fn gibiane_has_no_precedence_and_signs_belong_to_literals() {
    // Left to right for every infix operator, `**` included; only parentheses
    // group. A sign written against a number is part of it.
    let r = ok("A = 2 + 3 * 4 ; B = 2 * 3 ** 2 ; C = 2 + (3 * 4) ; D = 2 * (3 ** 2) ;
         E1 = -3 ** 2 ; F = 0 - (3 ** 2) ; X = 5 ; G = X - 1 - 1 ; H = X * -1 ; I = 8 / 4 / 2 ;
         J = 1 + 1 EGA 2 ;");
    assert_eq!((r.int("A"), r.int("B"), r.int("C"), r.int("D")), (20, 36, 14, 18));
    assert_eq!((r.int("E1"), r.int("F"), r.int("G"), r.int("H"), r.int("I")), (9, -9, 3, -5, 1));
    assert!(r.logical("J"));
    // A `-` with nothing on its left changes the sign.
    assert_eq!(ok("X = 4 ; Y = - X ;").int("Y"), -4);
}

#[test]
fn prog_sine_and_geometric_progressions() {
    let r = ok("T = PROG 0. PAS 0.25 1. ; S = PROG 'SINU' 1. 'AMPL' 2. T ; C = PROG 'SINU' 1 'PHAS' 90. T ;
         A = EXTR S 1 ; B = EXTR S 2 ; D1 = EXTR S 4 ; N = DIME S ; E1 = EXTR C 1 ; F = EXTR C 3 ;
         G = PROG 1. 'LOGA' 100. 'NPAS' 2 ; M = EXTR G 2 ; L = EXTR G 3 ;");
    assert_eq!(r.int("N"), 5);
    assert!(r.real("A").abs() < 1e-15);
    close(r.real("B"), 2.0, 1e-15);
    close(r.real("D1"), -2.0, 1e-15);
    close(r.real("E1"), 1.0, 1e-15);
    close(r.real("F"), -1.0, 1e-15);
    close(r.real("M"), 10.0, 1e-14);
    assert_eq!(r.real("L"), 100.0);
    fails("S = PROG 'SINU' 1. ;", ErrorKind::Operand);
    fails("S = PROG 'SINU' 1. 3. (PROG 1. 2.) ;", ErrorKind::Operand);
    fails("G = PROG -1. 'LOGA' 1. 'NPAS' 2 ;", ErrorKind::Value);
    fails("G = PROG 1. 'LINE' 2. ;", ErrorKind::Unsupported);
}

#[test]
fn masks_on_lists_and_fields() {
    let r = ok(&format!(
        "{PLATE} L = PROG 1. 2. 3. 4. ; M = MASQ L 'SUPERIEUR' 2. ; A = EXTR M 2 ; B = EXTR M 3 ;
         N1 = MASQ L 'EGSUPE' 2. 'SOMME' ; N2 = MASQ L 'INFE' 2 'SOMM' ; N3 = MASQ L 'EGINFE' 2 'SOMM' ;
         N4 = L MASQ 'EGALE' 3. 'SOMM' ; N5 = MASQ L 'DIFFERENT' 3. 'SOMM' ;
         N6 = MASQ L 'COMPRIS' 2. 3. 'SOMM' ;
         I = MASQ (LECT 5 6 7) 'SUPE' 5 ; C = EXTR I 1 ; D1 = EXTR I 2 ;
         X = COOR S 1 ; MX = MASQ X 'SUPE' 0.5 ; NX = MASQ X 'SUPE' 0.5 'SOMM' ;
         V = EXTR MX 'SCAL' P1 ; W = EXTR MX 'SCAL' P0 ;
         F = CHAN 'CHAM' X MO ; NF = MASQ F 'SUPE' 0.5 'SOMM' ; G = MASQ F 'SUPE' 5. ;
         NG = MASQ G 'EGAL' 0. 'SOMM' ;"
    ));
    assert_eq!((r.real("A"), r.real("B"), r.int("C"), r.int("D1")), (0.0, 1.0, 0, 1));
    let counts = ["N1", "N2", "N3", "N4", "N5", "N6"].map(|n| r.int(n));
    assert_eq!(counts, [3, 1, 2, 1, 3, 2]);
    assert_eq!((r.real("V"), r.real("W"), r.int("NX")), (1.0, 0.0, 4));
    assert_eq!((r.int("NF"), r.int("NG")), (6, 8));
    fails("X = MASQ (PROG 1.) 'COMPRIS' 3. 2. ;", ErrorKind::Value);
    fails("X = MASQ (PROG 1.) 2. ;", ErrorKind::Operand);
}

#[test]
fn barycentre_is_weighted_by_measure() {
    let r = ok("OPTI DIME 1 ELEM SEG2 ; P0 = POIN 0. ; P1 = POIN 1. ; P2 = POIN 4. ;
         L = (DROI 1 P0 P1) ET (DROI 1 P1 P2) ; B = BARY L ; X1 = COOR 1 B ;
         Q = BARY (CHAN 'POI1' L) ; X2 = COOR 1 Q ;");
    close(r.real("X1"), 2.0, 1e-15);
    close(r.real("X2"), 5.0 / 3.0, 1e-15);
    // A trapezium: centroid height is h (a + 2 b) / (3 (a + b)).
    let r = ok("OPTI DIME 2 ELEM QUA4 ; P0 = 0. 0. ; P1 = 4. 0. ; P2 = 3. 3. ; P3 = 1. 3. ;
         S = DALL (DROI 2 P0 P1) (DROI 3 P1 P2) (DROI 2 P2 P3) (DROI 3 P3 P0) ;
         B = BARY S ; X = COOR 1 B ; Y = COOR 2 B ;");
    close(r.real("X"), 2.0, 1e-13);
    close(r.real("Y"), 3.0 * 8.0 / 18.0, 1e-13);
    let r = ok("OPTI DIME 3 ELEM CUB8 ; P0 = 1. 1. 1. ; P1 = 3. 1. 1. ;
         L = DROI 1 P0 P1 ; S = L TRAN 1 (0. 4. 0.) ; V = VOLU S 'TRAN' 1 (0. 0. 6.) ;
         B = BARY V ; X = COOR 1 B ; Y = COOR 2 B ; Z = COOR 3 B ;");
    close(r.real("X"), 2.0, 1e-14);
    close(r.real("Y"), 3.0, 1e-14);
    close(r.real("Z"), 4.0, 1e-14);
}

#[test]
fn divergence_of_a_linear_vector_field() {
    // u = (2 x + y, 3 y - x): div u = 5 everywhere, over an area of 2.
    let r = ok(&format!(
        "{PLATE} X = COOR S 1 ; Y = COOR S 2 ;
         U = (NOMC 'UX' ((2. * X) + Y)) ET (NOMC 'UY' ((3. * Y) - X)) ;
         D = DIV MO U ; T = INTG MO D ; H = DIV (GRAD MO U) ; T2 = INTG MO H ;
         N = MASQ D 'COMPRIS' 4.999999999 5.000000001 'SOMM' ;"
    ));
    close(r.real("T"), 10.0, 1e-13);
    close(r.real("T2"), 10.0, 1e-13);
    assert_eq!(r.int("N"), 8);
    // Axisymmetric u = (r, z): the hoop term makes div u = 3.
    let r = ok("OPTI DIME 2 MODE AXIS ELEM QUA4 ; P0 = 1. 0. ; P1 = 2. 0. ; P2 = 2. 1. ; P3 = 1. 1. ;
         S = DALL (DROI 1 P0 P1) (DROI 1 P1 P2) (DROI 1 P2 P3) (DROI 1 P3 P0) ;
         MO = MODE S 'MECANIQUE' 'ELASTIQUE' ;
         U = (NOMC 'UR' (COOR S 1)) ET (NOMC 'UZ' (COOR S 2)) ;
         N = MASQ (DIV MO U) 'COMPRIS' 2.999999999 3.000000001 'SOMM' ;");
    assert_eq!(r.int("N"), 4);
    fails(
        &format!("{PLATE} MT = MODE S 'THERMIQUE' ; D = DIV MT (NOMC 'T' (COOR S 1)) ;"),
        ErrorKind::Operand,
    );
}

#[test]
fn linear_combinations() {
    let r = ok(&format!(
        "{PLATE} L = COLI 2. (PROG 1. 2.) -1. (PROG 5. 5.) 3 (PROG 1. 0.) ; A = EXTR L 1 ; B = EXTR L 2 ;
         X = COOR S 1 ; Y = COOR S 2 ; F = COLI 2. X 3. Y ; V = EXTR F 'SCAL' P2 ;
         E = CHAN 'CHAM' X MO ; G = COLI 2. E 0.5 E ; T = INTG MO G ;"
    ));
    assert_eq!((r.real("A"), r.real("B"), r.real("V")), (0.0, -1.0, 7.0));
    close(r.real("T"), 5.0, 1e-14);
    fails("X = COLI 1. (PROG 1.) 1. (PROG 1. 2.) ;", ErrorKind::Value);
    fails("X = COLI 1. (PROG 1.) (PROG 1.) ;", ErrorKind::Operand);
    fails(&format!("{PLATE} X = COLI 1. (COOR S 1) 1. (PROG 1.) ;"), ErrorKind::Operand);
}

#[test]
fn geometric_projection() {
    let r = ok("OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 0. 0. ; C = 0. 1. 0. ;
         P = 2. 3. 4. ; D = 1. 0. 1. ;
         Q = PROJ P 'PLAN' A B C ; QX = COOR 1 Q ; QY = COOR 2 Q ; QZ = COOR 3 Q ;
         R = PROJ P D 'PLAN' A B C ; RX = COOR 1 R ; RY = COOR 2 R ; RZ = COOR 3 R ;
         T = P PROJ 'DROIT' A B ; TX = COOR 1 T ; TY = COOR 2 T ;
         L = DROI 2 (0. 0. 1.) (2. 2. 1.) ; M = PROJ L 'PLAN' A B C ; N = NBEL M ;
         Z = COOR 3 M ; NZ = MASQ Z 'EGAL' 0. 'SOMM' ;");
    assert_eq!((r.real("QX"), r.real("QY"), r.real("QZ")), (2.0, 3.0, 0.0));
    close(r.real("RX"), -2.0, 1e-14);
    close(r.real("RY"), 3.0, 1e-14);
    assert!(r.real("RZ").abs() < 1e-14);
    assert_eq!((r.real("TX"), r.real("TY"), r.int("N"), r.int("NZ")), (2.0, 0.0, 2, 3));
    // In a plane, along a direction onto a line.
    let r = ok("OPTI DIME 2 ; A = 0. 0. ; B = 1. 0. ; P = 2. 3. ; Q = PROJ P (1. 1.) 'DROI' A B ;
         X = COOR 1 Q ; Y = COOR 2 Q ;");
    close(r.real("X"), -1.0, 1e-14);
    assert!(r.real("Y").abs() < 1e-14);
    let skew = "OPTI DIME 3 ; A = 0. 0. 0. ; B = 1. 0. 0. ; P = 0. 1. 1. ;";
    fails(&format!("{skew} Q = PROJ P (0. 1. 0.) 'DROI' A B ;"), ErrorKind::Mesh);
    fails(&format!("{skew} Q = PROJ P B 'PLAN' A B P ;"), ErrorKind::Mesh);
    fails(&format!("{skew} Q = PROJ P 'PLAN' A B B ;"), ErrorKind::Mesh);
}

#[test]
fn mesh_deduced_from_a_displacement() {
    let r = ok(&format!(
        "{PLATE} X = COOR S 1 ; U = (NOMC 'UX' X) ET (NOMC 'UY' (0.5 * X)) ;
         T = DEDU S U ; T2 = DEDU S U 2. ; N = NBEL T ;
         B = BARY T ; BX = COOR 1 B ; BY = COOR 2 B ; B2 = BARY T2 ; B2X = COOR 1 B2 ;
         B0 = BARY S ; B0X = COOR 1 B0 ;"
    ));
    assert_eq!(r.int("N"), 2);
    close(r.real("BX"), 2.0, 1e-14);
    close(r.real("BY"), 1.0, 1e-14);
    close(r.real("B2X"), 3.0, 1e-14);
    // The original mesh has not moved.
    close(r.real("B0X"), 1.0, 1e-14);
    fails(&format!("{PLATE} T = DEDU S (COOR S 1) ;"), ErrorKind::Value);
    // A displacement known on part of the mesh only.
    fails(&format!("{PLATE} U = MANU 'CHPO' P0 1 'UX' 1. ; T = DEDU S U ;"), ErrorKind::Value);
}

#[test]
fn acquires_typed_values_from_a_file() {
    let file = scratch("acqu.txt");
    std::fs::write(&file, "* lengths\n0.30 1.D-3 ; 4 'deux mots'\nVRAI\n1. 2. 3.\n7 8\nx\n").unwrap();
    let r = ok(&format!(
        "OPTI 'ACQU' '{file}' ; ACQU long*FLOTTANT haut*FLOTTANT ; ACQU n*ENTIER m*MOT b*LOGIQUE ;
         ACQU l*LISTREEL 3 k*LISTENTI 2 ; S = EXTR l 3 ; J = EXTR k 2 ; ACQU w*MOT ;"
    ));
    assert_eq!((r.real("LONG"), r.real("HAUT"), r.int("N"), r.word("M")), (0.3, 1e-3, 4, "deux mots"));
    assert_eq!((r.logical("B"), r.real("S"), r.int("J"), r.word("W")), (true, 3.0, 8, "x"));
    let open = format!("OPTI ACQU '{file}' ;");
    let e = fails(&format!("{open} ACQU a*ENTIER ;"), ErrorKind::Value);
    assert!(e.message.contains("ligne 2") && e.message.contains("0.30"), "{e}");
    fails(&format!("{open} ACQU l*LISTREEL 1000000000 ;"), ErrorKind::Value);
    fails(&format!("{open} ACQU a*POINT ;"), ErrorKind::Unsupported);
    fails(&format!("{open} ACQU a ;"), ErrorKind::Operand);
    fails(&format!("{open} X = ACQU 1 ;"), ErrorKind::Operand);
    fails("ACQU a*ENTIER ;", ErrorKind::Operand);
    fails(&format!("OPTI ACQU '{}' ; ACQU a*ENTIER ;", scratch("absent.txt")), ErrorKind::Value);
    let short = scratch("short.txt");
    std::fs::write(&short, "1\n").unwrap();
    let e = fails(&format!("OPTI ACQU '{short}' ; ACQU a*ENTIER b*ENTIER ;"), ErrorKind::Value);
    assert!(e.message.contains("fin atteinte"), "{e}");
    // OPTI ACQU rewinds.
    let r = ok(&format!("OPTI ACQU '{short}' ; ACQU a*ENTIER ; OPTI ACQU '{short}' ; ACQU b*ENTIER ;"));
    assert_eq!((r.int("A"), r.int("B")), (1, 1));
}

#[test]
fn reads_delimited_tables() {
    let file = scratch("table.csv");
    std::fs::write(&file, "t,force,\"label, long\"\n0,1.5,a\n1,2.5,\"b \"\"c\"\"\"\n").unwrap();
    let r = ok(&format!(
        "OPTI ACQU '{file}' ; T = LIRE 'CSV' ; N = DIME T ; L = T . 'force' ; F = EXTR L 2 ;
         W = T . 'label, long' ; M = EXTR W 2 ;"
    ));
    assert_eq!((r.int("N"), r.real("F"), r.word("M")), (3, 2.5, "b \"c\""));
    let bare = scratch("bare.csv");
    std::fs::write(&bare, "1;2\n3;4\n").unwrap();
    let r = ok(&format!("T = LIRE 'CSV' 'SEPA' 'PVIR' '{bare}' ; L = T . 2 ; V = EXTR L 2 ;"));
    assert_eq!(r.real("V"), 4.0);
    std::fs::write(&bare, "a,b\n1\n").unwrap();
    fails(&format!("T = LIRE 'CSV' '{bare}' ;"), ErrorKind::Value);
    std::fs::write(&bare, "").unwrap();
    fails(&format!("T = LIRE 'CSV' '{bare}' ;"), ErrorKind::Value);
    fails(&format!("T = LIRE 'CSV' '{}' ;", scratch("none.csv")), ErrorKind::Value);
    fails("T = LIRE 'MED' 'x.med' ;", ErrorKind::Unsupported);
}

#[test]
fn writes_avs_and_gibi_text() {
    let base = scratch("export");
    for extension in [".avs", ".gibi"] {
        let _ = std::fs::remove_file(format!("{base}{extension}"));
    }
    ok(&format!(
        "{PLATE} X = COOR S 1 ; E = CHAN 'CHAM' X MO ; OPTI SORT '{base}' ;
         SORT 'AVS' S X 'abscisse' E 'cham' ; SORT 'GIBI' S X 'abscisse' E 'cham' ;"
    ));
    let avs = std::fs::read_to_string(format!("{base}.avs")).unwrap();
    let lines: Vec<&str> = avs.lines().collect();
    assert_eq!(lines[1], "6 2 1 1 0");
    assert_eq!(lines[2], "1 0e0 0e0 0e0");
    assert!(lines[8].starts_with("1 1 quad "), "{}", lines[8]);
    assert_eq!(lines[10..13], ["1 1", "abscisse_SCAL, none", "1 0e0"]);
    assert_eq!(lines[18..], ["1 1", "cham_SCAL, none", "1 5e-1", "2 1.5e0"]);
    let gibi = std::fs::read_to_string(format!("{base}.gibi")).unwrap();
    assert!(gibi.starts_with("GIBIANE-RUST SUMMARY 1\nDIME 2\nNODES 6\n1 0e0 0e0\n"), "{gibi}");
    assert!(gibi.contains("ELEMENTS QUA4 DEFA 2\n"), "{gibi}");
    assert!(gibi.contains("CHPOINT abscisse SCAL DIFFUS 6\n"), "{gibi}");
    assert!(gibi.contains("MCHAML cham SCAL MEAN 2\n5e-1\n1.5e0\nEND\n"), "{gibi}");
}

/// No HDF5 is linked here; `interop/med` tests the files themselves.
#[test]
fn med_files_are_refused_without_hdf5() {
    let base = scratch("no-hdf5");
    for program in
        [format!("{PLATE} OPTI SORT '{base}' ; SORT 'MED' S ;"), format!("T = LIRE 'MED' '{base}' ;")]
    {
        let e = fails(&program, ErrorKind::Unsupported);
        assert!(e.message.contains("HDF5"), "{e}");
    }
    for extension in ["", ".med", ".medtxt"] {
        assert!(!std::path::Path::new(&format!("{base}{extension}")).exists());
    }
}

#[test]
fn excel_procedure_writes_curves() {
    let file = scratch("curve.csv");
    let tsv = scratch("curve.tsv");
    ok(&format!(
        "E = EVOL 'MANU' 'T' (PROG 0. 1.) 'U' (PROG 2. 3.) ; @EXCEL1 E '{file}' ; @EXCEL1 E '{tsv}' ;"
    ));
    assert_eq!(std::fs::read_to_string(&file).unwrap(), "T,U\n0e0,2e0\n1e0,3e0\n");
    assert_eq!(std::fs::read_to_string(&tsv).unwrap(), "T\tU\n0e0\t2e0\n1e0\t3e0\n");
    fails("@EXCEL1 (PROG 1.) ;", ErrorKind::Operand);
    // A procedure of the user wins.
    let r = ok("DEBP @EXCEL1 N*ENTIER ; M = N + 1 ; FINP M ; X = @EXCEL1 1 ;");
    assert_eq!(r.int("X"), 2);
}

#[test]
fn extracts_step_results_from_a_table() {
    let r = ok("OPTI DIME 2 ; P = 0. 0. ;
         U0 = MANU 'CHPO' P 1 'UY' 0. ; U1 = MANU 'CHPO' P 1 'UY' 4. ;
         T = TABLE 'PASAPAS' ; T . 'TEMPS' = TABLE ; T . 'DEPLACEMENTS' = TABLE ;
         T . 'TEMPS' . 0 = 0. ; T . 'TEMPS' . 1 = 2. ;
         T . 'DEPLACEMENTS' . 0 = U0 ; T . 'DEPLACEMENTS' . 1 = U1 ;
         S = EXTR_RESU T ; N = S . 'NB_PAS' ; G = S . 'GRANDEURS' ; NAME = EXTR G 1 ;
         U = EXTR_RESU T 'DEPLACEMENTS' 1 ; A = EXTR U 'UY' P ;
         V = EXTR_RESU T 'DEPLACEMENTS' 0.5 ; B = EXTR V 'UY' P ;
         EV = EXTR_RESU T 'DEPLACEMENTS' 'UY' P ; O = EXTR EV 'ORDO' ; C = EXTR O 2 ;");
    assert_eq!((r.int("N"), r.word("NAME")), (2, "DEPLACEMENTS"));
    assert_eq!((r.real("A"), r.real("B"), r.real("C")), (4.0, 1.0, 4.0));
    let table =
        "T = TABLE ; T . 'TEMPS' = TABLE ; T . 'TEMPS' . 0 = 0. ; T . 'Q' = TABLE ; T . 'Q' . 0 = 1 ;";
    fails(&format!("{table} X = EXTR_RESU T 'Q' 3. ;"), ErrorKind::Value);
    fails(&format!("{table} X = EXTR_RESU T 'R' 0 ;"), ErrorKind::Value);
    fails("T = TABLE ; X = EXTR_RESU T ;", ErrorKind::Value);
}

/// `ESTIMATION` is a history when indexed by steps, and the metadata of
/// `PASAPAS` when indexed by names.
#[test]
fn extr_resu_tells_an_estimation_history_from_pasapas_metadata() {
    let base = "T = TABLE ; T . 'TEMPS' = TABLE ; T . 'TEMPS' . 0 = 0. ; T . 'ESTIMATION' = TABLE ;";
    for step in [0, 1] {
        let r = ok(&format!(
            "{base} T . 'ESTIMATION' . {step} = 42 ; S = EXTR_RESU T ; G = S . 'GRANDEURS' ;
             N = DIME G ; NAME = EXTR G 1 ; V = EXTR_RESU T 'ESTIMATION' {step} ;"
        ));
        assert_eq!((r.int("N"), r.word("NAME"), r.int("V")), (1, "ESTIMATION", 42));
    }
    let r = ok(&format!(
        "{base} T . 'ESTIMATION' . 'TEMPS' = 1. ; T . 'ESTIMATION' . 'DEPLACEMENTS' = 42 ;
         S = EXTR_RESU T ; N = DIME (S . 'GRANDEURS') ;"
    ));
    assert_eq!(r.int("N"), 0);
    fails(
        &format!("{base} T . 'ESTIMATION' . 'TEMPS' = 1. ; X = EXTR_RESU T 'ESTIMATION' 0 ;"),
        ErrorKind::Value,
    );
}

#[test]
fn thermal_loadings_follow_their_time_functions() {
    let r = ok("OPTI DIME 2 ; P = 0. 0. ; Q = MANU 'CHPO' P 1 'Q' 10. ; TI = MANU 'CHPO' P 1 'T' 3. ;
         C = CHARTHER Q (PROG 0. 2.) (PROG 0. 1.) TI (EVOL 'MANU' (PROG 0. 2.) (PROG 1. 1.)) ;
         A = EXTR (TIRE C 1. 'Q') 'Q' P ; B = EXTR (TIRE C 1. 'T') 'T' P ;");
    assert_eq!((r.real("A"), r.real("B")), (5.0, 3.0));
    let p = "OPTI DIME 2 ; P = 0. 0. ; L = PROG 0. 1. ;";
    fails(&format!("{p} C = CHARTHER (MANU 'CHPO' P 1 'FX' 1.) L L ;"), ErrorKind::Value);
    fails(&format!("{p} C = CHARTHER 'TIMP' (MANU 'CHPO' P 1 'Q' 1.) L L ;"), ErrorKind::Value);
    fails(&format!("{p} C = CHARTHER (MANU 'CHPO' P 1 'Q' 1.) ;"), ErrorKind::Operand);
    fails(&format!("{p} C = CHARTHER (MANU 'CHPO' P 1 'Q' 1.) L (PROG 1.) ;"), ErrorKind::Value);
}

/// Annulus around a crack tip at the origin, with the mode I displacement of
/// Williams for `KI = 1` as `U`. The crack points along -x, or -y when
/// `turned`. Its two faces are a thousandth of a degree apart, so that each node
/// has a single polar angle.
fn crack(mode: &str, elem: &str, kappa: &str, turned: bool) -> String {
    let e = 0.001f64.to_radians();
    let (c, s) = (e.cos(), e.sin());
    let (x, y, local, back) = if turned {
        (s, -c, "XL = Y ; YL = -1. * X ;", "UX = -1. * V ; UY = W ;")
    } else {
        (-c, -s, "XL = X * 1. ; YL = Y * 1. ;", "UX = W ; UY = V ;")
    };
    format!(
        "OPTI DIME 2 ELEM {elem} {mode} ; O = 0. 0. ;
         A = {ax:.17} {ay:.17} ; B = {x:.17} {y:.17} ;
         L = DROI 12 A B ; S = L 'ROTA' 48 359.998 O ;
         MO = MODE S 'MECANIQUE' 'ELASTIQUE' ; MA = MATE MO 'YOUN' 210000. 'NU' 0.3 ;
         X = COOR S 1 ; Y = COOR S 2 ; {local}
         R = ((XL * XL) + (YL * YL)) ** 0.5 ; TH = ATG YL XL ;
         NU = 0.3 ; MU = 210000. / 2.6 ; KAPPA = {kappa} ;
         AMP = ((R / (2. * PI)) ** 0.5) / (2. * MU) ;
         K1 = KAPPA - (COS TH) ; W = AMP * (COS (TH / 2.)) * K1 ;
         V = AMP * (SIN (TH / 2.)) ; V = V * K1 ; {back}
         U = (NOMC 'UX' UX) ET (NOMC 'UY' UY) ; ",
        ax = 0.05 * x,
        ay = 0.05 * y,
    )
}

/// `J = K^2 / E'`, `E' = E / (1 - nu^2)` in plane strain.
const J_STRAIN: f64 = 0.91 / 210000.0;
const KAPPA_STRAIN: &str = "3. - (4. * NU)";

#[test]
fn energy_release_of_a_mode_one_crack() {
    for (mode, elem, kappa, exact, tolerance) in [
        ("", "QUA8", KAPPA_STRAIN, J_STRAIN, 2e-3),
        ("", "QUA4", KAPPA_STRAIN, J_STRAIN, 2e-2),
        ("", "TRI6", KAPPA_STRAIN, J_STRAIN, 2e-3),
        ("", "TRI3", KAPPA_STRAIN, J_STRAIN, 3e-2),
        ("MODE PLAN CONT", "QUA8", "(3. - NU) / (1. + NU)", 1.0 / 210000.0, 2e-3),
    ] {
        let base = crack(mode, elem, kappa, false);
        let r = ok(&format!("{base} J = G_THETA MO MA U O 0.3 0.6 ; J2 = G_THETA MO MA U O 0.5 0.8 ;"));
        close(r.real("J"), exact, tolerance);
        close(r.real("J2"), exact, tolerance);
        // Only the lower side is meshed, or both when SYME should not be there.
        let half = base.replace("48 359.998", "24 179.999");
        let r = ok(&format!("{half} H = G_THETA MO MA U O 0.3 0.6 'SYME' ;"));
        close(r.real("H"), exact, tolerance);
        fails(&format!("{base} H = G_THETA MO MA U O 0.3 0.6 'SYME' ;"), ErrorKind::Value);
    }
}

#[test]
fn energy_release_of_a_solved_crack_in_two_directions() {
    // Solved with the exact displacement imposed on both circles; the crack
    // faces are free.
    for (turned, direction) in [(false, ""), (true, "'DIRE' (0. 2.)")] {
        let base = crack("", "QUA8", KAPPA_STRAIN, turned);
        let r = ok(&format!(
            "{base} RIM = (POIN R 'SUPE' 0.999999) ET (POIN R 'INFE' 0.050001) ;
             K = RIGI MO MA ; BL = BLOQ 'DEPL' RIM ; F = DEPI BL (REDU U RIM) ;
             SOL = RESO (K ET BL) F ; J = G_THETA MO MA SOL O 0.3 0.6 {direction} ;"
        ));
        close(r.real("J"), J_STRAIN, 3e-3);
    }
}

#[test]
fn energy_release_refuses_unusable_domains() {
    let base = crack("", "QUA4", KAPPA_STRAIN, false);
    fails(&format!("{base} J = G_THETA MO MA U O 0.6 0.3 ;"), ErrorKind::Value);
    fails(&format!("{base} J = G_THETA MO MA U O 0.3 3. ;"), ErrorKind::Value);
    fails(&format!("{base} J = G_THETA MO MA U O 2. 3. ;"), ErrorKind::Value);
    fails(&format!("{base} J = G_THETA MO U O 0.3 0.6 ;"), ErrorKind::Operand);
    // The crack faces are not behind the tip along this direction.
    fails(&format!("{base} J = G_THETA MO MA U O 0.3 0.6 'DIRE' (0. 1.) ;"), ErrorKind::Value);
    // A side of the plate closer than the outer radius cuts the domain.
    let plate = format!("{PLATE} U = (NOMC 'UX' (COOR S 1)) ET (NOMC 'UY' (COOR S 2)) ;");
    fails(&format!("{plate} J = G_THETA MO MA U (1. 0.5) 0.2 0.8 ;"), ErrorKind::Value);
}

#[test]
fn energy_release_of_an_incompressible_material() {
    let incompressible = |mode: &str, kappa: &str| {
        let base = crack(mode, "QUA8", kappa, false)
            .replace("'NU' 0.3", "'NU' 0.5")
            .replace("NU = 0.3 ;", "NU = 0.5 ;")
            .replace("210000. / 2.6", "210000. / 3.");
        format!("{base} J = G_THETA MO MA U O 0.3 0.6 ;")
    };
    // `J = K^2 / E` in plane stress whatever `nu`.
    let r = ok(&incompressible("MODE PLAN CONT", "(3. - NU) / (1. + NU)"));
    close(r.real("J"), 1.0 / 210000.0, 2e-3);
    let e = fails(&incompressible("", KAPPA_STRAIN), ErrorKind::Value);
    assert!(e.to_string().contains("***** ERREUR") && e.message.contains("NU = 0.5"), "{e}");
}

#[test]
fn step_times_closer_than_the_tolerance_select_the_nearest() {
    let table = "T = TABLE ; T . 'TEMPS' = TABLE ; T . 'Q' = TABLE ;
        T . 'TEMPS' . 0 = 0. ; T . 'TEMPS' . 1 = 1.E-10 ; T . 'TEMPS' . 2 = 1. ;
        T . 'Q' . 0 = 10 ; T . 'Q' . 1 = 11 ; T . 'Q' . 2 = 12 ;";
    let r = ok(&format!(
        "{table} A = EXTR_RESU T 'Q' 1.E-10 ; B = EXTR_RESU T 'Q' 0. ; C = EXTR_RESU T 'Q' 9.E-11 ;"
    ));
    assert_eq!((r.int("A"), r.int("B"), r.int("C")), (11, 10, 11));
}

#[test]
fn acquisition_rejects_unterminated_quotes_and_huge_files() {
    let file = scratch("quote.txt");
    std::fs::write(&file, "'open\n2\n").unwrap();
    let e = fails(&format!("OPTI ACQU '{file}' ; ACQU n*ENTIER ;"), ErrorKind::Value);
    assert!(e.to_string().contains("***** ERREUR") && e.message.contains("ligne 1"), "{e}");
    let huge = scratch("huge.txt");
    std::fs::File::create(&huge).unwrap().set_len((64 << 20) + 1).unwrap();
    for source in [format!("OPTI ACQU '{huge}' ; ACQU n*ENTIER ;"), format!("T = LIRE 'CSV' '{huge}' ;")] {
        let e = fails(&source, ErrorKind::Value);
        assert!(e.message.contains("64 Mio"), "{e}");
    }
    std::fs::remove_file(&huge).unwrap();
}

#[test]
fn geometric_progressions_span_the_range_of_reals() {
    let r = ok("G = PROG 1.E-200 'LOGA' 1.E200 'NPAS' 2 ; A = EXTR G 1 ; B = EXTR G 2 ; C = EXTR G 3 ;
         H = PROG -1.E-200 'LOGA' -1.E200 'NPAS' 2 ; D1 = EXTR H 2 ;");
    assert_eq!((r.real("A"), r.real("C")), (1e-200, 1e200));
    close(r.real("B"), 1.0, 1e-12);
    close(r.real("D1"), -1.0, 1e-12);
}

#[test]
fn geometric_progressions_stay_within_their_bounds() {
    let cases = [
        ("10.", "10."),
        ("100.", "100.00000000000001"),
        ("1.", "1.000000000001"),
        ("1.E-200", "1.E200"),
        ("1.E-200", "1.E-190"),
        ("4.9E-324", "1.7E308"),
        ("1.7E308", "1.7E308"),
    ];
    for (low, high) in cases {
        for sign in ["", "-"] {
            for (from, to) in [(low, high), (high, low)] {
                for steps in [1, 2, 3, 7, 64] {
                    let mut source = format!("L = PROG {sign}{from} 'LOGA' {sign}{to} 'NPAS' {steps} ;");
                    for i in 0..=steps {
                        source += &format!(" X{i} = EXTR L {} ;", i + 1);
                    }
                    let r = ok(&source);
                    let values: Vec<f64> = (0..=steps).map(|i| r.real(&format!("X{i}"))).collect();
                    let parse = |text| format!("{sign}{text}").parse::<f64>().unwrap();
                    let (first, last) = (parse(from), parse(to));
                    assert_eq!((values[0], values[steps]), (first, last), "{source}");
                    let ordered =
                        values.windows(2).all(|w| if first <= last { w[0] <= w[1] } else { w[0] >= w[1] });
                    assert!(ordered && values.iter().all(|v| v.is_finite()), "{source} {values:?}");
                }
            }
        }
    }
    // Close bounds keep their intermediate values apart.
    let r = ok("L = PROG 1. 'LOGA' 1.000000000001 'NPAS' 4 ; B = (EXTR L 3) - 1. ;
         M = PROG 1.E-200 'LOGA' 1.E-190 'NPAS' 10 ; C = EXTR M 6 ;");
    close(r.real("B"), 5e-13, 1e-3);
    close(r.real("C"), 1e-195, 1e-12);
}

#[test]
fn geometric_progressions_round_subnormal_values_once() {
    // Each value is that many times the smallest subnormal, 2^-1074. The last
    // sequences reach the normal numbers, which start at 2^52 times it. All stay
    // below 2^53, up to which `from_bits` counts in that unit.
    let powers = |from: u32, count: u32| (from..from + count).map(|k| 1u64 << k).collect::<Vec<_>>();
    let times = |unit: u64, terms: &[u64]| terms.iter().map(|t| unit * t).collect::<Vec<_>>();
    let sequences = [
        vec![1, 2, 4],
        vec![1, 3, 9, 27, 81],
        vec![1, 10, 100, 1000],
        vec![16, 24, 36, 54, 81],
        powers(0, 41),
        times(7, &[1, 5, 25, 125]),
        times(1 << 45, &[1, 3, 9, 27]),
        times((1 << 43) + 1, &[64, 96, 144, 216, 324, 486, 729]),
        powers(44, 9),
        times(1 << 49, &[1, 3, 9]),
    ];
    for terms in &sequences {
        for sign in [1.0, -1.0] {
            let mut expected: Vec<f64> = terms.iter().map(|&t| sign * f64::from_bits(t)).collect();
            for _ in 0..2 {
                let steps = expected.len() - 1;
                let (first, last) = (expected[0], expected[steps]);
                let mut source = format!("L = PROG {first:e} 'LOGA' {last:e} 'NPAS' {steps} ;");
                for i in 0..=steps {
                    source += &format!(" X{i} = EXTR L {} ;", i + 1);
                }
                let r = ok(&source);
                let values: Vec<f64> = (0..=steps).map(|i| r.real(&format!("X{i}"))).collect();
                assert_eq!(values, expected, "{source}");
                expected.reverse();
            }
        }
    }
}

#[test]
fn masks_compare_integers_exactly() {
    // 2^53 and 2^53 + 1 round to the same FLOTTANT.
    let r = ok("L = LECT 9007199254740992 9007199254740993 ;
         A = MASQ L 'EGAL' 9007199254740992 'SOMM' ; B = MASQ L 'EGAL' 9007199254740992. 'SOMM' ;
         C = MASQ L 'SUPE' 9007199254740992. 'SOMM' ; D1 = MASQ L 'EGAL' 9007199254740993 'SOMM' ;
         E1 = MASQ L 'COMPRIS' 9007199254740993 9007199254740993 'SOMM' ;
         M = MASQ L 'DIFF' 9007199254740992 ; F = EXTR M 1 ; G = EXTR M 2 ;
         N = MASQ (LECT 2 3) 'INFE' 2.5 'SOMM' ;");
    let found = ["A", "B", "C", "D1", "E1", "F", "G", "N"].map(|n| r.int(n));
    assert_eq!(found, [1, 1, 1, 1, 1, 0, 1, 1]);
    fails("M = MASQ (LECT 1) 'COMPRIS' 9007199254740993 9007199254740992. ;", ErrorKind::Value);
}

#[test]
fn incompatible_meshes_and_models_are_rejected() {
    let base = "OPTI DIME 2 ELEM QUA4 ; P0 = 0. 0. ; P1 = 1. 0. ; P2 = 1. 1. ; P3 = 0. 1. ;
        L = DROI 1 P0 P1 ; S = DALL L (DROI 1 P1 P2) (DROI 1 P2 P3) (DROI 1 P3 P0) ;";
    // Element formulations on the wrong kind of mesh.
    fails(&format!("{base} M = MODE S 'MECANIQUE' 'ELASTIQUE' 'TRI3' ;"), ErrorKind::Model);
    fails(&format!("{base} M = MODE (MANU 'POI1' P0) 'MECANIQUE' 'ELASTIQUE' ;"), ErrorKind::Unsupported);
    // A material, field or solution that belongs to another mesh.
    let two = format!(
        "{base} Q0 = 3. 0. ; Q1 = 4. 0. ; Q2 = 4. 1. ; Q3 = 3. 1. ;
         T = DALL (DROI 1 Q0 Q1) (DROI 1 Q1 Q2) (DROI 1 Q2 Q3) (DROI 1 Q3 Q0) ;
         MS = MODE S 'MECANIQUE' 'ELASTIQUE' ; MT = MODE T 'MECANIQUE' 'ELASTIQUE' ;
         AS = MATE MS 'YOUN' 1. 'NU' 0.3 ; AT = MATE MT 'YOUN' 1. 'NU' 0.3 ;"
    );
    fails(&format!("{two} K = RIGI MS AT ;"), ErrorKind::Model);
    fails(&format!("{two} X = INTG MT AS 'YOUN' ;"), ErrorKind::Value);
    fails(
        &format!("{two} U = (NOMC 'UX' (COOR S 1)) ET (NOMC 'UY' (COOR S 2)) ; G = SIGM MT AT U ;"),
        ErrorKind::Operand,
    );
    fails(
        &format!(
            "{two} U = (NOMC 'UX' (COOR S 1)) ET (NOMC 'UY' (COOR S 2)) ; J = G_THETA MT AT U P0 0.1 0.2 ;"
        ),
        ErrorKind::Value,
    );
    fails(
        &format!(
            "{two} U = (NOMC 'UX' (COOR T 1)) ET (NOMC 'UY' (COOR T 2)) ; J = G_THETA MT AS U P0 0.1 0.2 ;"
        ),
        ErrorKind::Model,
    );
}

#[test]
fn line_formulations_on_a_surface_are_rejected() {
    let base = "OPTI DIME 2 ELEM QUA4 ; P0 = 0. 0. ; P1 = 1. 0. ; P2 = 1. 1. ; P3 = 0. 1. ;
        S = DALL (DROI 1 P0 P1) (DROI 1 P1 P2) (DROI 1 P2 P3) (DROI 1 P3 P0) ;";
    for formulation in ["POUT", "BARR", "TIMO"] {
        fails(&format!("{base} M = MODE S 'MECANIQUE' 'ELASTIQUE' '{formulation}' ;"), ErrorKind::Model);
    }
}

/// Bars along two sides of a sheet: a line formulation reaches the lines, and a
/// surface only when its element is named.
#[test]
fn line_and_surface_zones_share_a_model_when_the_element_is_named() {
    let base = "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ; S = L TRAN 1 (0. 1.) ;
        T = COTE 3 S ; BARS = L ET T ; C = S POIN 'PROC' (1. 1.) ; D1 = S POIN 'PROC' (0. 1.) ;";
    for mode in ["(S ET BARS) MECANIQUE ELASTIQUE BARR QUA4", "(BARS ET S) MECANIQUE ELASTIQUE QUA4 BARR"] {
        let r = ok(&format!(
            "{base} MO = MODE {mode} ; MA = MATE MO YOUN 1000. NU 0. SECT 1. ;
             K = (RIGI MO MA) ET (BLOQ UX (A ET D1)) ET (BLOQ UY A) ;
             U = RESO K (FORC FX 15. (B ET C)) ; X = EXTR U UX B ;"
        ));
        // A total of 15 against the two bars and the sheet, 1000 each.
        close(r.real("X"), 0.005, 1e-9);
    }
    ok(&format!("{base} MO = MODE (S ET L) THERMIQUE CONDUCTION BARR QUA4 ;"));
    ok("OPTI DIME 3 ELEM QUA4 ; L = DROI 1 (0. 0. 0.) (1. 0. 0.) ; S = L TRAN 1 (0. 1. 0.) ;
        MO = MODE (S ET L) MECANIQUE ELASTIQUE POUT COQ4 ;");
    for formulation in ["POUT", "BARR", "TIMO"] {
        ok(&format!("{base} M = MODE (S ET L) MECANIQUE ELASTIQUE {formulation} QUA4 ;"));
        for bad in [
            format!("(S ET L) MECANIQUE ELASTIQUE {formulation}"),
            format!("(S ET L) MECANIQUE ELASTIQUE {formulation} SEG2"),
            format!("(S ET L) MECANIQUE ELASTIQUE {formulation} TRI3"),
            format!("S MECANIQUE ELASTIQUE {formulation}"),
            format!("S MECANIQUE ELASTIQUE {formulation} SEG2"),
            format!("S MECANIQUE ELASTIQUE {formulation} TRI3"),
        ] {
            fails(&format!("{base} M = MODE {bad} ;"), ErrorKind::Model);
        }
    }
}

/// Naming the surface's element keeps the surface, with or without lines, and
/// whatever the word order: it solves like `QUA4` alone.
#[test]
fn a_named_surface_beside_a_line_formulation_solves_as_the_surface() {
    let base = "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ; S = L TRAN 1 (0. 1.) ;
        C = S POIN 'PROC' (1. 1.) ; D1 = S POIN 'PROC' (0. 1.) ;";
    for elements in ["QUA4", "BARR QUA4", "QUA4 BARR", "POUT QUA4", "TIMO SEG2 QUA4", "SEG2 QUA4"] {
        let r = ok(&format!(
            "{base} MO = MODE S MECANIQUE ELASTIQUE {elements} ; MA = MATE MO YOUN 1000. NU 0. ;
             K = (RIGI MO MA) ET (BLOQ UX (A ET D1)) ET (BLOQ UY A) ;
             U = RESO K (FORC FX 15. (B ET C)) ; X = EXTR U UX B ;"
        ));
        // A total of 15 on a unit square of modulus 1000.
        close(r.real("X"), 0.015, 1e-9);
    }
    ok(&format!("{base} MO = MODE S THERMIQUE CONDUCTION BARR QUA4 ;"));
    ok("OPTI DIME 3 ELEM QUA4 ; L = DROI 1 (0. 0. 0.) (1. 0. 0.) ; S = L TRAN 1 (0. 1. 0.) ;
        MO = MODE S MECANIQUE ELASTIQUE BARR COQ4 ;");
}

#[test]
fn runs_the_third_party_cantilever() {
    let path =
        concat!(env!("CARGO_MANIFEST_DIR"), "/../../corpus/third-party-candidates/fz-cast3m/poutre.dgibi");
    let source = gibiane_interp::decode(&std::fs::read(path).unwrap()).to_string();
    // F L^3 / (3 E I) with I = b h^3 / 12.
    let exact = -(0.3f64.powi(3)) / (3.0 * 210e9 * 0.01 * 0.001f64.powi(3) / 12.0);
    let report = gibiane_interp::run(&source, |_| {});
    assert!(report.error.is_none(), "{:?}", report.error);
    assert!(report.finished);
    close(report.real("DEP_P2"), exact, 1e-9);
    // The same script reading its inputs, as its commented lines do.
    let input = scratch("poutre-input.txt");
    std::fs::write(&input, "0.30 0.001 0.01 1.\n").unwrap();
    let reading = source
        .replace("** OPTI ACQU 'input.txt';", &format!("OPTI ACQU '{input}';"))
        .replace("** ACQU long", "ACQU long")
        .replace("long = 0.30;", "")
        .replace("haut = 0.001;", "")
        .replace("larg = 0.01;", "")
        .replace("F = 1.;", "");
    let report = gibiane_interp::run(&reading, |_| {});
    assert!(report.error.is_none(), "{:?}", report.error);
    close(report.real("DEP_P2"), exact, 1e-9);
}
