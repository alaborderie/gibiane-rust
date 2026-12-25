//! Language, dispatch and utility forms that the Cast3M 2026 black-box
//! campaign stopped on, see `docs/cast3m-2026-blackbox.md`.
mod common;
use common::*;
use gibiane_core::ErrorKind;

#[test]
fn dollar_names_are_ordinary_variables() {
    let r = ok("$A = 2 ; B$C = $A + 1 ; T = TABL ; T . $A = 7 ; X = T . 2 ; $$$ = X * B$C ; Y = $$$ ;
         DEBP $CARRE N*ENTIER ; FINP (N * N) ; Z = $CARRE 5 ;
         REPE $BL 3 ; W = &$BL ; FIN $BL ; S = CHAI '$' 'a$b' ;");
    assert_eq!([r.int("B$C"), r.int("X"), r.int("Y"), r.int("Z"), r.int("W")], [3, 7, 21, 25, 3]);
    assert_eq!(r.word("S"), "$a$b");
    // It neither starts a comment nor hides an undefined name.
    fails("$ RIEN ;", ErrorKind::UndefinedOperator);
}

#[test]
fn erre_zero_is_no_error() {
    let r = ok("SI VRAI ; ERRE 0 ; SINON ; ERRE 5 ; FINSI ; A = 1 ; 'ERREUR' 0 ; B = 2 ; N = 0 ; ERRE N ;
         DEBP P ; ERRE 0 ; FINP 3 ; C = P ;");
    assert_eq!([r.int("A"), r.int("B"), r.int("C")], [1, 2, 3]);
    for source in
        ["ERRE 5 ;", "ERREUR 21 ;", "ERRE -1 ;", "ERRE 'faux' ;", "ERRE '0' ;", "ERRE 0 'AVEC' 'x' ;"]
    {
        fails(source, ErrorKind::User);
    }
    assert!(fails("ERRE 5 ;", ErrorKind::User).message.contains("numero 5"));
    fails("ERRE ;", ErrorKind::Operand);
    fails("A = ERRE 0 ;", ErrorKind::Operand);
}

#[test]
fn colliding_names_are_refused_not_run() {
    let mesh = "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; S = (DROI 1 A B) TRAN 1 (0. 1.) ;";
    for (call, name) in [
        ("X = CONTINU S ;", "CONTINU"),
        ("X = TABLO2D ;", "TABLO2D"),
        ("X = TRANSFER (DROI 1 A B) 1 (0. 1.) ;", "TRANSFER"),
        ("X = LIREFLOT ;", "LIREFLOT"),
        ("X = POINTCYL 1. 2. ;", "POINTCYL"),
        ("X = 'NORMALIM' A ;", "NORMALIM"),
    ] {
        let e = fails(&format!("{mesh} {call}"), ErrorKind::Unsupported);
        assert_eq!(e.operator.as_deref(), Some(name));
    }
    // The four-letter rule holds for the operators themselves, and a procedure
    // of the program goes before any of these names.
    let r = ok(&format!(
        "{mesh} N = NBEL (CONTOUR S) ; T = TYPE (TABLE) ; DEBP CONTINU N*ENTIER ; FINP (N + 1) ; M = CONTINU 4 ;"
    ));
    assert_eq!((r.int("N"), r.word("T"), r.int("M")), (4, "TABLE", 5));
}

/// Diagonal stiffness on `UX` and `UY` of one point, or on `UX` of two.
const DIAGONAL: &str = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ;
    DEBP D1 P*POINT X*FLOTTANT ; FINP (DIAG (MANU CHPO P 'UX' X)) ;";

#[track_caller]
fn negative(program: &str, expected: i64) {
    let r = ok(&format!("{DIAGONAL} N = DIAGNEG ({program}) ;"));
    assert_eq!(r.int("N"), expected, "{program}");
}

#[test]
fn diagneg_counts_signs_of_known_matrices() {
    negative("(D1 A 2.) ET (D1 B 3.)", 0);
    negative("(D1 A 2.) ET (D1 B (-3.))", 1);
    negative("(D1 A (-2.)) ET (D1 B (-3.))", 2);
    // Each value is judged against its own size.
    negative("(D1 A 1.E15) ET (D1 B (-1.E-15))", 1);
    // Assembled before it is judged: 2 - 3 = -1, 3 - 2 = 1.
    negative("(D1 A 2.) ET (D1 A (-3.))", 1);
    negative("(D1 A 3.) ET (D1 A (-2.))", 0);
}

/// A null eigenvalue is not negative, and is told.
#[test]
fn diagneg_does_not_count_null_eigenvalues() {
    for (matrix, expected) in [("(D1 A 0.) ET (D1 B (-1.))", 1), ("(D1 A 2.) ET (D1 A (-2.))", 0)] {
        let r = ok(&format!("{DIAGONAL} N = DIAGNEG ({matrix}) ;"));
        assert_eq!(r.int("N"), expected);
        assert!(r.warnings.iter().any(|w| w.contains("1 valeur(s) propre(s) nulle(s)")), "{:?}", r.warnings);
    }
    assert!(ok(&format!("{DIAGONAL} N = DIAGNEG (D1 A 2.) ;")).warnings.is_empty());
}

/// With `u(A) = u(B)`, `diag(a, b)` leaves one unknown of stiffness `a + b`.
#[test]
fn diagneg_takes_out_the_multipliers() {
    let tied = "(RELA 1. 'UX' A - 1. 'UX' B)";
    negative(&format!("(D1 A 3.) ET (D1 B (-1.)) ET {tied}"), 0);
    negative(&format!("(D1 A 1.) ET (D1 B (-3.)) ET {tied}"), 1);
    negative(&format!("(D1 A (-1.)) ET (D1 B (-3.)) ET {tied}"), 1);
    // A blocked unknown leaves nothing of its own stiffness.
    negative("(D1 A (-1.)) ET (D1 B 2.) ET (BLOQ UX A)", 0);
    negative("(D1 A (-1.)) ET (D1 B (-2.)) ET (BLOQ UX A)", 1);
    negative("(D1 A (-1.)) ET (D1 B (-2.)) ET (BLOQ UX (A ET B))", 0);
    // The same condition twice, under one multiplier or two.
    negative("(D1 A (-1.)) ET (D1 B (-2.)) ET (BLOQ UX A) ET (BLOQ UX A)", 1);
    negative(&format!("(D1 A 1.) ET (D1 B (-3.)) ET {tied} ET {tied} ET (BLOQ UX A) ET (BLOQ UX B)"), 0);
    negative("BLOQ UX UY (A ET B)", 0);
}

/// The unit of a condition is arbitrary, and so is that of the stiffness.
#[test]
fn diagneg_does_not_depend_on_the_units() {
    for c in ["1.", "1.E12", "1.E15", "1.E-12", "1.E-15", "1.E100", "1.E-100"] {
        for k in ["1.", "1.E-15", "1.E15"] {
            let tied = format!("(RELA {c} 'UX' A - {c} 'UX' B)");
            // The form is -2 u^2, 2 u^2, then -3 u^2 where only B is stiff.
            for (a, b, expected) in [("1.", "(-3.)", 1), ("(-1.)", "3.", 0), ("0.", "(-3.)", 1)] {
                let program = format!("(D1 A ({k} * {a})) ET (D1 B ({k} * {b})) ET {tied}");
                negative(&program, expected);
                let r = ok(&format!("{DIAGONAL} N = DIAGNEG ({program}) ;"));
                assert!(r.warnings.is_empty(), "{program} : {:?}", r.warnings);
            }
        }
    }
    // Conditions of unlike units, one that says the same as another, and a
    // coefficient far smaller than the other one of its condition.
    negative("(D1 A 1.) ET (D1 B (-3.)) ET (RELA 1.E15 'UX' A - 1.E15 'UX' B) ET (RELA 1.E-15 'UX' A)", 0);
    negative(
        "(D1 A 1.) ET (D1 B (-3.)) ET (RELA 1.E15 'UX' A - 1.E15 'UX' B) ET (RELA 1. 'UX' A - 1. 'UX' B)",
        1,
    );
    negative("(D1 A 1.) ET (D1 B (-3.)) ET (RELA 1. 'UX' A - 1.E-15 'UX' B)", 1);
    negative("(D1 A 1.) ET (D1 B (-3.)) ET (RELA 1.E-15 'UX' A - 1. 'UX' B)", 0);
    // A soft unknown tied to a stiff one, and a null sum, which is still told.
    negative("(D1 A 1.E15) ET (D1 B (-1.E-15)) ET (RELA 1.E15 'UX' A - 1.E15 'UX' B)", 0);
    let r = ok(&format!(
        "{DIAGONAL} N = DIAGNEG ((D1 A 3.) ET (D1 B (-3.)) ET (RELA 1.E15 'UX' A - 1.E15 'UX' B)) ;"
    ));
    assert_eq!((r.int("N"), r.warnings.len()), (0, 1));
}

const PLATE: &str = "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ; A = 0. 0. ; B = 1. 0. ;
    S = (DROI 4 A B) TRAN 3 (0. 1.) ; MO = MODE S MECANIQUE ELASTIQUE ;
    MA = MATE MO YOUN 2.E11 NU 0.3 RHO 7800. ; K = RIGI MO MA ; M = MASS MO MA ;
    CL = BLOQ UX UY (COTE S 4) ;";

#[test]
fn diagneg_of_a_plate() {
    // 20 nodes, three rigid motions, four blocked nodes.
    let r = ok(&format!(
        "{PLATE} N1 = DIAGNEG K ; N2 = DIAGNEG (K ET CL) ; N3 = DIAGNEG (-1. * K) ; N4 = DIAGNEG ((-1. * K) ET CL) ;"
    ));
    assert_eq!(["N1", "N2", "N3", "N4"].map(|n| r.int(n)), [0, 0, 37, 32]);
}

/// `K - w^2 M` has as many negative eigenvalues as modes under `w`. The table of
/// the modes has two other entries.
#[test]
fn diagneg_of_a_shifted_stiffness_counts_the_modes_below() {
    let r = ok(&format!(
        "{PLATE} F = 5000. ; T = VIBR 'INTE' 0.001 F (K ET CL) M ; NM = (DIME (T . 'MODES')) - 2 ;
         W2 = (2. * PI * F) ** 2 ; N = DIAGNEG (K ET CL ET ((-1. * W2) * M)) ;"
    ));
    assert!(r.int("N") > 2);
    assert_eq!(r.int("N"), r.int("NM"));
}

#[test]
fn diagneg_refuses_what_has_no_signs() {
    fails("OPTI DIME 2 ; N = DIAGNEG (0. 0.) ;", ErrorKind::Operand);
    fails("N = DIAGNEG 3. ;", ErrorKind::Operand);
    fails(&format!("{DIAGONAL} N = DIAGNEG ((D1 A 2.) ET (BLOQ 'MAXI' UX A)) ;"), ErrorKind::Unsupported);
    fails(&format!("{PLATE} N = DIAGNEG (IMPE 'RAIDEUR' K) ;"), ErrorKind::Unsupported);
    // `DIAG` itself keeps its own meaning.
    assert_eq!(ok(&format!("{PLATE} T = TYPE (DIAG K) ;")).word("T"), "CHPOINT");
}

#[test]
fn venv_reads_the_environment() {
    // Set by `cargo test`.
    let r = ok("A = VENV 'CARGO_PKG_NAME' ; B = 'VENV' '  CARGO_PKG  _NAME ' ;
         C = VENV 'GIBIANE_SANS_VALEUR' ; N = DIME C ; D = VENV CARGO_PKG_NAME ;");
    assert_eq!(
        (r.word("A"), r.word("B"), r.word("D")),
        ("gibiane-interp", "gibiane-interp", "gibiane-interp")
    );
    assert_eq!(r.word("C"), " ");
    for name in ["''", "'   '", "'1A'", "'A-B'", "'A=B'", "'é'"] {
        fails(&format!("A = VENV {name} ;"), ErrorKind::Value);
    }
    fails(&format!("A = VENV '{}' ;", "A".repeat(257)), ErrorKind::Value);
    ok(&format!("A = VENV '{}' ;", "A".repeat(256)));
    fails("A = VENV 3 ;", ErrorKind::Operand);
    fails("A = VENV ;", ErrorKind::Operand);
}

#[test]
fn points_scale() {
    let r = ok("OPTI DIME 3 DENS 0.5 ; P = 1. -2. 3. ; OPTI DENS 9. ;
         Q = 2 * P ; X Y Z = COOR Q ; D = DENS Q ; R = P * (-0.5) ; U V W = COOR R ;
         S = P / 4 ; A B C = COOR S ; O = 0 * P ; H = NORM O ; X0 = COOR 1 P ;
         T = '*' 3. P ; TX = COOR 1 T ; G = 1. * P ; SAME = (NOEU G) EGA (NOEU P) ;");
    let got = |names: [&str; 3]| names.map(|n| r.real(n));
    assert_eq!(got(["X", "Y", "Z"]), [2.0, -4.0, 6.0]);
    assert_eq!(got(["U", "V", "W"]), [-0.5, 1.0, -1.5]);
    assert_eq!(got(["A", "B", "C"]), [0.25, -0.5, 0.75]);
    assert_eq!((r.real("D"), r.real("H"), r.real("X0"), r.real("TX")), (0.5, 0.0, 1.0, 3.0));
    assert!(!r.logical("SAME"), "a new point");
    let r = ok("OPTI DIME 2 ; X Y = COOR (3 * (1. 2.)) ; OPTI DIME 1 ; P = POIN 4. ; Z = COOR 1 (P * 0.5) ;");
    assert_eq!([r.real("X"), r.real("Y"), r.real("Z")], [3.0, 6.0, 2.0]);
}

#[test]
fn points_do_not_scale_out_of_the_reals() {
    for (source, kind) in [
        ("Q = 1.E300 * P ;", ErrorKind::Arithmetic),
        ("Q = P * -1.E300 ;", ErrorKind::Arithmetic),
        ("Q = P / 0 ;", ErrorKind::Arithmetic),
        ("Q = P / 0. ;", ErrorKind::Arithmetic),
        ("Q = 2. / P ;", ErrorKind::Operand),
        ("Q = P * P ;", ErrorKind::Operand),
        ("Q = P + 1. ;", ErrorKind::Operand),
        ("Q = P ** 2 ;", ErrorKind::Operand),
        ("Q = P * VRAI ;", ErrorKind::Operand),
    ] {
        fails(&format!("OPTI DIME 2 ; P = 1.E10 0. ; {source}"), kind);
    }
}

const LINE: &str = "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; V = 0. 1. ;";

/// Operands written after the next operator are not those of `DROI`.
#[test]
fn chained_meshes_keep_their_own_operands() {
    let r = ok(&format!(
        "{LINE} N1 = NBEL (A DROI 2 B TRAN 3 V) ; N2 = NBEL (A DROI B 2 TRAN 3 V) ;
         N3 = NBEL (DROI A 2 B 'TRAN' V 3) ; N4 = NBEL ((A DROI 2 B) REGL 3 (V DROI 2 (1. 1.)) COUL ROUG) ;"
    ));
    assert_eq!(["N1", "N2", "N3", "N4"].map(|n| r.int(n)), [6; 4]);
    let r = ok(
        "OPTI DIME 3 ELEM CUB8 ; V1 = (0. 0. 0.) DROI 1 (1. 0. 0.) TRAN 4 (0. 1. 0.) VOLU TRAN 5 (0. 0. 1.) ;
         N = NBEL V1 ; M = NBNO V1 ;",
    );
    assert_eq!((r.int("N"), r.int("M")), (20, 60));
    // A line without a count does not take that of the next operator: DENS 0.25
    // cuts it in four.
    let r = ok("OPTI DIME 2 ELEM QUA4 DENS 0.25 ; N = NBEL ((0. 0.) DROI (1. 0.) TRAN 1 (0. 1.)) ;
         L = DROI 1 (0. 0.) (1. 0.) ; M = NBEL (L DROI 1 (1. 1.) DROI 1) ;");
    assert_eq!((r.int("N"), r.int("M")), (4, 3));
    // Nor does a closed line take the vector of the next operator as its end.
    let r = ok("OPTI DIME 3 ELEM QUA4 ; L = (0. 0. 0.) DROI 1 (1. 0. 0.) DROI 1 (0. 1. 0.) ;
         S = L DROI 1 TRAN 2 (0. 0. 1.) ; N = NBEL S ;");
    assert_eq!(r.int("N"), 6);
}

#[test]
fn droit_forms() {
    let r = ok(&format!(
        "{LINE} N1 = NBEL (DROIT 3 A B) ; N2 = NBEL (A D 3 B) ; N3 = NBEL (DROI A B 3) ;
         L = DROI -2 A B 'DINI' 0.1 'DFIN' 0.4 ; N4 = NBEL L ; X = MAXI (COOR 1 (L POIN 'COMPRIS' 1 0.01 0.99)) ;
         M = DROI 2 A B 'DINI' 0.1 'DFIN' 0.4 ; Y = MAXI (COOR 1 (M POIN 'COMPRIS' 1 0.01 0.99)) ;
         N5 = NBEL (DROI 2 (DROI 1 A B) V) ; N6 = NBEL (DROI A B 'DFIN' 0.5 'DINI' 0.5) ;"
    ));
    assert_eq!(["N1", "N2", "N3", "N4", "N5", "N6"].map(|n| r.int(n)), [3, 3, 3, 2, 3, 2]);
    // Sizes 1 and 4 parts out of 5; equal when the count is positive.
    close(r.real("X"), 0.2, 1e-12);
    close(r.real("Y"), 0.5, 1e-12);
    for (call, kind) in [
        ("DROI 1 A B 2", ErrorKind::Operand),
        ("DROI 1.5 A B", ErrorKind::Mesh),
        ("DROI 0 A B", ErrorKind::Mesh),
        ("DROI 1 A", ErrorKind::Operand),
        ("DROI 1 A A", ErrorKind::Mesh),
        ("DROI 1 A B 2 TRAN 1 V", ErrorKind::Operand),
    ] {
        fails(&format!("{LINE} L = {call} ;"), kind);
    }
}

#[test]
fn elim_gives_its_first_operand_when_assigned() {
    let two = "OPTI DIME 2 ELEM QUA4 ; S1 = (DROI 1 (0. 0.) (1. 0.)) TRAN 1 (0. 1.) ;
         S2 = (DROI 1 (1. 0.) (2. 0.)) TRAN 1 (0. 1.) ; S = S1 ET S2 ;";
    let r =
        ok(&format!("{two} A = NBNO S ; S = ELIM 1.E-5 S ; B = NBNO S ; T = NBEL S ; C = NBNO (S1 ET S2) ;"));
    assert_eq!(["A", "B", "T", "C"].map(|n| r.int(n)), [8, 6, 2, 6]);
    let r = ok(&format!("{two} ELIM 1.E-5 S ; B = NBNO S ; ELIM S 1.E-5 ; C = NBNO S ;"));
    assert_eq!([r.int("B"), r.int("C")], [6, 6]);
    // The first of two meshes; the second one is merged into it.
    let r = ok(&format!("{two} X = ELIM S1 S2 1.E-5 ; N = NBNO X ; E = NBEL X ; M = NBNO S ;"));
    assert_eq!(["N", "E", "M"].map(|n| r.int(n)), [4, 1, 6]);
    // The next operator reads the result.
    assert_eq!(ok(&format!("{two} N = S ELIM 1.E-5 NBNO ;")).int("N"), 6);
}

#[test]
fn elim_joins_two_points_wherever_they_are() {
    let points = "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; Q = 5. 1. ; L = DROI 1 Q (9. 9.) ;";
    let r =
        ok(&format!("{points} ELIM P Q ; X = COOR 1 Q ; S = (NOEU P) EGA (NOEU Q) ; Y = MINI (COOR 1 L) ;"));
    assert_eq!((r.real("X"), r.logical("S"), r.real("Y")), (0.0, true, 0.0));
    let r = ok(&format!("{points} R = ELIM P Q ; T = TYPE R ; S = (NOEU P) EGA (NOEU R) ;"));
    assert_eq!((r.word("T"), r.logical("S")), ("POINT", true));
    // A distance still holds when it is given.
    assert!(!ok(&format!("{points} ELIM P Q 1. ; S = (NOEU P) EGA (NOEU Q) ;")).logical("S"));
}

/// The distance is a FLOTTANT, and the operands of the next operator are its own.
#[test]
fn elim_leaves_the_operands_of_the_next_operator() {
    let points = "OPTI DIME 2 ELEM SEG2 DENS 0.1 ; A = 0. 0. ; B = 1000. 0. ; C = 2. 0. ;";
    for line in ["A ELIM B DROI 4 C", "(A ELIM B) DROI 4 C", "ELIM A B DROI 4 C", "A ELIM B 4 DROI C"] {
        let r = ok(&format!("{points} L = {line} ; N = NBEL L ; Y = COOR 1 B ;"));
        assert_eq!((r.int("N"), r.real("Y")), (4, 0.0), "{line}");
    }
    // Its own distance is still read, on either side.
    let r = ok(&format!("{points} L = A ELIM B 1. DROI 4 C ; N = NBEL L ; Y = COOR 1 B ;"));
    assert_eq!((r.int("N"), r.real("Y")), (4, 1000.0));
    let two = "OPTI DIME 2 ELEM SEG2 ; M1 = DROI 1 (0. 0.) (1. 0.) ; M2 = DROI 1 (1. 0.) (2. 0.) ;
         M = M1 ET M2 ;";
    for call in ["ELIM M1 M2 1.E-4", "M ELIM 1.E-4", "ELIM 1.E-4 M", "ELIM M 1.E-4", "M1 ELIM M2 1.E-4"] {
        assert_eq!(ok(&format!("{two} {call} ; N = NBNO M ;")).int("N"), 3, "{call}");
    }
    // The mesh on the other side of `ET` is not its second one.
    assert_eq!(ok(&format!("{two} X = M1 ELIM 1.E-4 ET M2 ; N = NBNO X ;")).int("N"), 4);
    fails(&format!("{two} ELIM M 1 ;"), ErrorKind::Operand);
    fails(&format!("{points} X = ELIM A B 1 ;"), ErrorKind::Operand);
}

#[test]
fn elim_refuses_bad_distances() {
    for source in ["ELIM L -1. ;", "ELIM L 0. ;", "ELIM L ;", "ELIM 1. ;"] {
        let (report, _) = listing(&format!("OPTI DIME 2 ELEM SEG2 ; L = DROI 1 (0. 0.) (1. 0.) ; {source}"));
        assert!(report.error.is_some(), "{source}");
    }
}

#[test]
fn precision_is_read_back() {
    let r = ok("A = VALE 'PREC' ; T = '*' 10. ('VALE' 'PREC') ; OPTI PREC 2.2204460492503131E-16 ;");
    assert_eq!((r.real("A"), r.real("T")), (f64::EPSILON, 10.0 * f64::EPSILON));
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);
    let r = ok("OPTI 'PREC' 1.E-10 ; A = VALE PREC ;");
    assert_eq!(r.real("A"), 1e-10);
    assert!(r.warnings.iter().any(|w| w.contains("PREC")));
    for value in ["0.", "-1.E-10", "1.", "2", "'FINE'", "VRAI"] {
        fails(&format!("OPTI PREC {value} ;"), ErrorKind::Value);
    }
}

#[test]
fn normalisation_is_checked_and_told() {
    assert!(ok("OPTI NORM ANNU ;").warnings.is_empty());
    for value in ["AUTO", "'AUTO'", "(MOTS UX UY) (PROG 2. 3.)", "(MOTS T) (PROG 11.) (MOTS Q) (PROG 2.)"] {
        let r = ok(&format!("OPTI NORM {value} DIME 2 ; N = VALE DIME ;"));
        assert_eq!(r.int("N"), 2, "{value}");
        assert!(r.warnings.iter().any(|w| w.contains("NORM")), "{value}");
    }
    for (value, kind) in [
        ("OUI", ErrorKind::Value),
        ("AUTOMOBILE", ErrorKind::Value),
        ("ANNUAIRE", ErrorKind::Value),
        ("3", ErrorKind::Operand),
        ("(MOTS UX)", ErrorKind::Operand),
        ("(MOTS UX) 2.", ErrorKind::Operand),
        ("(MOTS UX UY) (PROG 1.)", ErrorKind::Value),
        ("(MOTS UX) (PROG 0.)", ErrorKind::Value),
        ("(MOTS UX) (PROG (-1.))", ErrorKind::Value),
        ("(MOTS XX) (PROG 1.)", ErrorKind::Value),
        ("(MOTS UX) (PROG 1.) (MOTS UX) (PROG 1.)", ErrorKind::Value),
    ] {
        fails(&format!("OPTI NORM {value} ;"), kind);
    }
}

#[test]
fn error_policy_is_checked_and_told() {
    for value in ["NORMAL", "FATAL", "'NORM'", "FATA"] {
        assert!(ok(&format!("OPTI ERRE {value} ;")).warnings.is_empty(), "{value}");
    }
    for value in ["IGNORE", "CONTROLE"] {
        let (report, _) = listing(&format!("OPTI 'ERRE' '{value}' ; A = 1 ; ERRE 5 ; A = 2 ;"));
        assert!(report.warnings.iter().any(|w| w.contains("ERRE")), "{value}");
        assert_eq!(report.error.as_ref().map(|e| e.kind), Some(ErrorKind::User), "{value}");
        assert_eq!(report.int("A"), 1);
    }
    for value in ["PEUT", "3", "VRAI", "NORMANDIE", "IGNOBLE", "CONT_X", "FATALE"] {
        fails(&format!("OPTI ERRE {value} ;"), ErrorKind::Value);
    }
}

#[test]
fn the_resolution_method_is_followed() {
    let r = ok(&format!(
        "{PLATE} F = FORC FX 1.E6 B ; KT = K ET CL ; U1 = RESO KT F ; M1 = VALE 'RESO' ;
         OPTI RESO ITERATIVE ; M2 = VALE RESO ; U2 = RESO KT F ; U3 = RESO 'ITER' KT F ;
         C = OPTI CONF ; OPTI RESO 'DIRE' ; U4 = RESO KT F ; OPTI CONF C ; M3 = VALE RESO ;
         E = MAXI 'ABS' (U1 - U2) ; S = MAXI 'ABS' U1 ; I = MAXI 'ABS' (U2 - U3) ; D = MAXI 'ABS' (U1 - U4) ;"
    ));
    assert_eq!((r.word("M1"), r.word("M2"), r.word("M3")), ("DIRECTE", "ITERATIVE", "ITERATIVE"));
    assert!(r.real("E") > 0.0 && r.real("E") < 1e-6 * r.real("S"), "{} {}", r.real("E"), r.real("S"));
    assert_eq!((r.real("I"), r.real("D")), (0.0, 0.0));
    assert!(r.warnings.iter().any(|w| w.contains("RESO")));
    for value in ["DIRE", "'DIRECTE'", "ITER", "ITERATIVE"] {
        ok(&format!("OPTI RESO {value} ;"));
    }
    for value in ["GMRES", "2", "ITERBOGUS", "'DIRECTION'", "ITE"] {
        fails(&format!("OPTI RESO {value} ;"), ErrorKind::Value);
    }
}

#[test]
fn options_survive_an_archive() {
    let file = std::env::temp_dir().join(format!("gibiane-core-{}.sauv", std::process::id()));
    let path = file.display();
    ok(&format!(
        "OPTI RESO ITER PREC 1.E-9 NORM AUTO ERRE IGNO ; C = OPTI CONF ; OPTI SAUV '{path}' ; SAUV C ;"
    ));
    let read = format!("OPTI REST '{path}' ; REST ; OPTI CONF C ; M = VALE RESO ; P = VALE PREC ;");
    let r = ok(&read);
    assert_eq!((r.word("M"), r.real("P")), ("ITERATIVE", 1e-9));
    // `PREC` is written as text: `1e-9` in hexadecimal.
    let good = std::fs::read_to_string(&file).unwrap();
    for bad in ["2e0", "NaN", "0e0", "xyz"] {
        let hex = |t: &str| t.bytes().map(|b| format!("{b:02x}")).collect::<String>();
        assert!(good.contains(&hex("1e-9")));
        std::fs::write(&file, good.replace(&hex("1e-9"), &hex(bad))).unwrap();
        fails(&read, ErrorKind::Value);
    }
    std::fs::remove_file(file).unwrap();
}

/// A point keeps the coordinates that a smaller dimension does not show.
#[test]
fn a_point_is_scaled_in_all_its_coordinates() {
    for (call, by) in [("2 * P", 2.0), ("P * 2", 2.0), ("P / 2.", 0.5), ("-1 * P", -1.0)] {
        let r = ok(&format!(
            "OPTI DIME 3 ; P = 1. 2. 3. ; OPTI DIME 2 ; Q = {call} ; OPTI DIME 3 ; X Y Z = COOR Q ;"
        ));
        assert_eq!(["X", "Y", "Z"].map(|n| r.real(n)), [by, 2.0 * by, 3.0 * by], "{call}");
    }
    let r = ok("OPTI DIME 2 ; P = 1. 2. ; Q = -2 * P ; OPTI DIME 3 ; X Y Z = COOR Q ;");
    assert_eq!((r.real("X"), r.real("Y"), r.real("Z").to_bits()), (-2.0, -4.0, 0));
    // The hidden one overflows too.
    fails("OPTI DIME 3 ; P = 1. 2. 1.E300 ; OPTI DIME 2 ; Q = 1.E10 * P ;", ErrorKind::Arithmetic);
}
