//! `VARI`, `MATE` names, `VIDE`, `MESU`, `DEPL`, `FORME`, `TASS`, `BRUI` and the
//! forms of `NOMC` and `PROG`.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::{Error, ErrorKind};
use std::f64::consts::{E, PI};

const LAW: &str = "EV = EVOL MANU 'T' (PROG 0. 10. 20. 50.) 'YOUN' (PROG 1. 3. 2. 8.) ;";
const SQUARE: &str = "OPTI DIME 2 ELEM QUA4 ; P1 = 0. 0. ; P2 = 2. 0. ;
    L1 = DROI 2 P1 P2 ; S1 = L1 TRAN 1 (0. 1.) ;";

#[track_caller]
fn near(got: f64, expected: f64) {
    assert!((got - expected).abs() < 1e-9, "got {got:e}, expected {expected:e}");
}

/// Whether an error stands for a panic.
fn crashed(e: &Error) -> bool {
    e.message.contains("erreur interne")
}

// ---- VARI

#[test]
fn vari_interpolates_numbers_and_lists() {
    let r = ok(&format!(
        "{LAW} A = VARI 5. EV ; B = VARI EV 10 ; C = VARI 15. EV ;
         L = VARI (PROG 0. 12.5 35. 50.) EV ; N = DIME L ;
         D = EXTR L 1 ; F = EXTR L 2 ; G = EXTR L 3 ; H = EXTR L 4 ;
         Z = DIME (VARI (PROG) EV) ;"
    ));
    let got = ["A", "B", "C", "D", "F", "G", "H"].map(|n| r.real(n));
    assert_eq!(got, [2.0, 3.0, 2.5, 1.0, 2.75, 5.0, 8.0]);
    assert_eq!((r.int("N"), r.int("Z")), (4, 0));
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);
}

#[test]
fn vari_is_constant_beyond_its_law_and_says_so() {
    let r = ok(&format!("{LAW} A = VARI -5. EV ; B = VARI 1.E300 EV ; C = VARI 51 EV ;"));
    assert_eq!([r.real("A"), r.real("B"), r.real("C")], [1.0, 8.0, 8.0]);
    assert_eq!(r.warnings.iter().filter(|w| w.contains("VARI")).count(), 1, "{:?}", r.warnings);
    // A law given backwards is the same law; one point is a constant.
    let r = ok("E1 = EVOL MANU (PROG 2. 1.) (PROG 20. 10.) ; A = VARI 1.25 E1 ;
                E2 = EVOL MANU (PROG 2.) (PROG 7.) ; B = VARI 2. E2 ;");
    assert_eq!([r.real("A"), r.real("B")], [12.5, 7.0]);
}

#[test]
fn vari_gives_the_very_ordinates_of_the_law() {
    let r = ok("X = PROG 0.1 0.3 0.7 1.1 ; Y = PROG 1.E10 0.1 -3.3E-7 0.7 ; E = EVOL MANU X Y ;
                M = MAXI (ABS ((VARI X E) - Y)) ;");
    assert_eq!(r.real("M"), 0.0);
}

#[test]
fn vari_on_a_chpoint() {
    let r = ok(&format!(
        "{SQUARE} {LAW} T1 = NOMC 'T' (10. * (COOR 1 S1)) ; V1 = VARI T1 EV ;
         A = EXTR V1 'YOUN' P1 ; B = EXTR V1 'YOUN' P2 ; N = EXTR V1 'NATU' ;
         V2 = VARI T1 EV 'NU' ; C = EXTR V2 'NU' P2 ;
         T2 = T1 ET (NOMC 'P' (0. * T1)) ; V3 = VARI EV T2 ; D = EXTR V3 'YOUN' P2 ;
         K = DIME (EXTR V3 'COMP') ;"
    ));
    assert_eq!([r.real("A"), r.real("B"), r.real("C"), r.real("D")], [1.0, 2.0, 2.0, 2.0]);
    assert_eq!((r.word("N"), r.int("K")), ("DIFFUS", 1));
    // Two components, none of them the abscissa of the law.
    let base = format!("{SQUARE} {LAW} T1 = COOR 1 S1 ;");
    fails(&format!("{base} V = VARI ((NOMC 'A' T1) ET (NOMC 'B' T1)) EV ;"), ErrorKind::Value);
}

#[test]
fn vari_on_a_model() {
    let base =
        format!("{SQUARE} {LAW} MO = MODE S1 'MECANIQUE' 'ELASTIQUE' ; T1 = NOMC 'T' (10. * (COOR 1 S1)) ;");
    // At the centres x = 0.5 and 1.5: T = 5 and 15.
    let r = ok(&format!(
        "{base} C1 = VARI MO T1 EV 'GRAVITE' ; A = EXTR C1 'SCAL' 1 1 1 ; B = EXTR C1 'SCAL' 1 2 1 ;
         Y = EXTR C1 'TYPE' ;
         C2 = VARI MO (CHAN 'CHAM' T1 MO 'NOEUD') EV 'NOEUD' ; C = MAXI C2 ; D = MINI C2 ;
         C3 = VARI MO T1 EV ; C4 = VARI MO T1 EV 'RIGIDITE' ; F = MAXI (ABS (C3 - C4)) ;
         I1 = INTG MO C3 ; C5 = VARI (CHAN 'CHAM' T1 MO 'RIGIDITE') EV ; G = MAXI (ABS (C5 - C3)) ;
         MA = MATE MO 'YOUN' C3 'NU' 0.3 ; H = TYPE MA ;"
    ));
    assert_eq!([r.real("A"), r.real("B"), r.real("C"), r.real("D")], [2.0, 2.5, 3.0, 1.0]);
    assert_eq!((r.word("Y"), r.word("H")), ("SCALAIRE", "MCHAML"));
    assert_eq!([r.real("F"), r.real("G")], [0.0, 0.0]);
    // 1 + 2x on [0, 1] then 4 - x on [1, 2].
    near(r.real("I1"), 2.0 + 2.5);
    fails(&format!("{base} C = VARI MO T1 EV 'MASSE' ;"), ErrorKind::Unsupported);
    fails(&format!("{base} C = VARI MO T1 EV 'AILLEURS' ;"), ErrorKind::Operand);
    fails(&format!("{base} C = VARI MO EV ;"), ErrorKind::Operand);
}

#[test]
fn vari_refuses_bad_laws_and_values() {
    for law in [
        "EVOL MANU (PROG 0. 1. 1.) (PROG 1. 2. 3.)",
        "EVOL MANU (PROG 0. 2. 1.) (PROG 1. 2. 3.)",
        "EVOL MANU (PROG) (PROG)",
        "EVOL MANU (PROG 0. 1.) (PROG 1. 1.E400)",
        "EVOL MANU (PROG 0. 1.E400) (PROG 1. 2.)",
    ] {
        let (report, _) = listing(&format!("E1 = {law} ; A = VARI 0.5 E1 ;"));
        let e = report.error.unwrap_or_else(|| panic!("{law}"));
        assert!(!e.message.contains("interne") && !e.message.contains("IPOL"), "{e}");
    }
    let two = "E1 = EVOL MANU (PROG 0. 1.) (PROG 1. 2.) ; E2 = E1 ET E1 ;";
    fails(&format!("{two} A = VARI 0.5 E2 ;"), ErrorKind::Operand);
    fails(&format!("{two} A = VARI 'NUAG' 0.5 E1 ;"), ErrorKind::Unsupported);
    fails("A = VARI 'PSATT' 300. ;", ErrorKind::Unsupported);
    fails("A = VARI 300. ;", ErrorKind::Operand);
    fails("A = VARI 300. (VIDE 'EVOLUTIO') ;", ErrorKind::Operand);
}

#[test]
fn vari_neither_overflows_nor_vanishes() {
    let r = ok("E1 = EVOL MANU (PROG -1.E308 1.E308) (PROG 0. 1.) ; A = VARI 0. E1 ; B = VARI 5.E307 E1 ;
                C = VARI -1.E308 E1 ; D = VARI 1.E308 E1 ;
                E2 = EVOL MANU (PROG 0. 1.) (PROG -1.7E308 1.7E308) ; F = VARI 0.5 E2 ;
                E3 = EVOL MANU (PROG 1.E308 -1.E308) (PROG 1. 0.) ; G = VARI 5.E307 E3 ;");
    assert_eq!(["A", "B", "C", "D", "F", "G"].map(|n| r.real(n)), [0.5, 0.75, 0.0, 1.0, 0.0, 0.75]);
    let r = ok("E1 = EVOL MANU (PROG 0. 1.E-200) (PROG 0. 1.E-200) ; A = VARI 5.E-201 E1 ;
                L = EXTR (IPOL (PROG 5.E-201) (PROG 0. 1.E-200) (PROG 0. 1.E-200)) 1 ;
                E2 = EVOL MANU (PROG 0. 1.) (PROG 0.1 0.1) ; B = VARI 0.3 E2 ;");
    for name in ["A", "L"] {
        close(r.real(name), 5e-201, 1e-15);
    }
    // A constant law gives its very constant.
    assert_eq!(r.real("B"), 0.1);
    // Weights far below the smallest double, from either end.
    let r = ok("E1 = EVOL MANU (PROG 0. 1.E300) (PROG 0. 1.E300) ; A = VARI 1.E-100 E1 ;
                E2 = EVOL MANU (PROG -1.E300 0.) (PROG 1.E300 0.) ; B = VARI -1.E-100 E2 ;
                E3 = EVOL MANU (PROG 0. 1.E300) (PROG 1.E300 0.) ; C = VARI (1.E300 - 1.E-100) E3 ;
                E4 = EVOL MANU (PROG -1.E308 1.E308) (PROG -1.E308 1.E308) ; D = VARI 0. E4 ;");
    assert_eq!(["A", "B", "C", "D"].map(|n| r.real(n)), [1e-100, 1e-100, 0.0, 0.0]);
}

#[test]
fn vari_keeps_the_digits_of_ordinates_that_cancel() {
    let r = ok("E1 = EVOL MANU (PROG 0. 2.) (PROG -1.E16 10000000000000002.) ; A = VARI 1. E1 ;
                L = EXTR (IPOL (PROG 1.) (PROG 0. 2.) (PROG -1.E16 10000000000000002.)) 1 ;
                E2 = EVOL MANU (PROG 0. 1.E300) (PROG 0. 1.E300) ; B = VARI 1.E-100 E2 ;
                E3 = EVOL MANU (PROG 0. 2.) (PROG 1.E16 10000000000000002.) ; C = VARI 1. E3 ;");
    assert_eq!(["A", "L", "B", "C"].map(|n| r.real(n)), [1.0, 1.0, 1e-100, 10000000000000001.0]);
}

#[test]
fn vari_rounds_once_from_the_exact_ordinate() {
    // The law is -1 at 3, for every kind of operand.
    let r = ok(&format!(
        "{SQUARE} EV = EVOL MANU (PROG 0. 8.) (PROG -8444249301319684. 14073748835532804.) ;
         A = VARI 3. EV ; B = EXTR (VARI (PROG 3.) EV) 1 ;
         X = 1.5 * (COOR 1 S1) ; C = EXTR (VARI X EV) 'SCAL' P2 ;
         D = IPOL 3. EV ; F = EXTR (IPOL (PROG 3.) EV) 1 ; G = EXTR (IPOL X EV) 'SCAL' P2 ;
         EB = EVOL MANU (PROG 8. 0.) (PROG 14073748835532804. -8444249301319684.) ; H = VARI 3. EB ;"
    ));
    assert_eq!(["A", "B", "C", "D", "F", "G", "H"].map(|n| r.real(n)), [-1.0; 7]);
    let r = ok("E1 = EVOL MANU (PROG 0. 2.) (PROG 5.E-324 2.5E-323) ; A = VARI 1. E1 ; B = IPOL 1. E1 ;
                E2 = EVOL MANU (PROG -1.E308 1.E308) (PROG -1.E308 1.E308) ;
                C = VARI 1.E-100 E2 ; D = VARI 1.E100 E2 ; F = VARI -1.E-100 E2 ; G = VARI 0. E2 ;");
    let got = ["A", "B", "C", "D", "F", "G"].map(|n| r.real(n));
    assert_eq!(got, [1.5e-323, 1.5e-323, 1e-100, 1e100, -1e-100, 0.0]);
}

// ---- MATE

#[test]
fn material_names_in_full() {
    let base = format!("{SQUARE} MO = MODE S1 'MECANIQUE' 'ELASTIQUE' ;");
    let r = ok(&format!(
        "{base} A = MATE MO 'YOUNG' 2.E11 'NU' 0.3 'RHO' 7800. 'ALPHA' 1.E-5 ;
         B = MATE MO 'YOUN' 2.E11 'NU' 0.3 'RHO' 7800. 'ALPH' 1.E-5 ;
         D = MAXI (ABS (A - B)) ; X = EXTR A 'YOUN' 1 1 1 ; Y = EXTR A 'ALPH' 1 1 1 ; Z = EXIS A 'YOUNG' ;"
    ));
    assert_eq!([r.real("D"), r.real("X"), r.real("Y")], [0.0, 2e11, 1e-5]);
    assert!(!r.logical("Z"));
    for bad in ["YOUNBOGUS", "YOUNGS", "YOU", "ALPHABET", "ALPHAS", "VISCOSE", "NUBOGUS", "RHOBOGUS"] {
        let e = fails(&format!("{base} A = MATE MO '{bad}' 1. 'NU' 0.3 ;"), ErrorKind::Model);
        assert!(e.message.contains(bad), "{e}");
    }
    // Known by the notice, not by the models of this engine.
    let e = fails(&format!("{base} A = MATE MO 'YOUNG' 1. 'VISCO' 1. ;"), ErrorKind::Model);
    assert!(e.message.contains("VISC"), "{e}");
    let e = fails(&format!("{base} A = MATE MO 'YOUNG' 1. 'YOUN' 2. ;"), ErrorKind::Operand);
    assert!(e.message.contains("deux fois"), "{e}");
    let ortho = format!("{SQUARE} MO = MODE S1 'MECANIQUE' 'ELASTIQUE' 'ORTHOTROPE' ;");
    let rest = "'YG1' 1. 'YG2' 1. 'NU12' 0.3 'G12' 1.";
    ok(&format!("{ortho} A = MATE MO 'DIRECTION' (1. 0.) {rest} ;"));
    fails(&format!("{ortho} A = MATE MO 'DIREBOGUS' (1. 0.) {rest} ;"), ErrorKind::Model);
}

// ---- VIDE

const EMPTY: [&str; 15] = [
    "MAILLAGE", "CHPOINT", "MCHAML", "MMODEL", "RIGIDITE", "EVOLUTIO", "LISTENTI", "LISTREEL", "LISTMOTS",
    "TABLE", "DEFORME", "VECTEUR", "CHARGEME", "NUAGE", "LISTCHPO",
];

#[test]
fn vide_creates_and_tests_every_type() {
    for ty in EMPTY {
        let r = ok(&format!("A B = VIDE '{ty}'*2 ; T = TYPE A ; U = TYPE B ; E = VIDE A ; LIST A ;"));
        assert_eq!((r.word("T"), r.word("U"), r.logical("E")), (ty, ty, true));
    }
    for ty in ["ANNOTATI", "LISTOBJE"] {
        fails(&format!("A = VIDE '{ty}' ;"), ErrorKind::Unsupported);
    }
    let r = ok(&format!(
        "{SQUARE} A = VIDE S1 ; B = VIDE (PROG 1.) ; C = VIDE (TABL 'X') ; T = TABL ; T . 1 = 2 ; D = VIDE T ;
         E = VIDE (COOR 1 S1) ; F = VIDE 'EVOLUTION' ; G = VIDE F ;"
    ));
    let got = ["A", "B", "C", "D", "E", "G"].map(|n| r.logical(n));
    assert_eq!(got, [false, false, true, false, false, true]);
    fails("A = VIDE 3 ;", ErrorKind::Operand);
}

#[test]
fn vide_subtypes_and_counts() {
    let r =
        ok("OPTI DIME 3 ELEM CUB8 ; M1 M2 = VIDE 'MAILLAGE'/'SEG2'*2 ; M3 M4 = VIDE 'MAILLAGE'*2/'TRI3' ;
                M5 = VIDE 'MAILLAGE' ; LIST M1 ; N = NBEL M4 ; K = NBNO M5 ;
                C1 C2 C3 = VIDE 'CHPOINT' 'CHPOINT'/'DIFFUS' 'CHPOINT'/'DISCRET' ;
                A1 = EXTR C1 'NATU' ; A2 = EXTR C2 'NATU' ; A3 = EXTR C3 'NATU' ;
                R1 R2 = VIDE 'RIGIDITE'/'RIGIDITE' 'RIGIDITE'/'MASSE' ;
                T1 = VIDE 'TABLE'/'RESULTAT' ; S = T1 . 'SOUSTYPE' ;
                T2 T3 = VIDE 'TABLE'*2 ; T2 . 1 = 1 ; D3 = DIME T3 ;
                I1 X1 = VIDE LISTENTI LISTREEL ;");
    assert_eq!((r.int("N"), r.int("K"), r.int("D3")), (0, 0, 0));
    assert_eq!([r.word("A1"), r.word("A2"), r.word("A3")], ["INDETERMINE", "DIFFUS", "DISCRET"]);
    assert_eq!(r.word("S"), "RESULTAT");
    let (_, lines) =
        listing("OPTI DIME 2 ELEM QUA4 ; LIST (VIDE 'MAILLAGE') ; LIST (VIDE 'MAILLAGE'/'SEG3') ;");
    assert!(
        lines.iter().any(|l| l.contains("QUA4")) && lines.iter().any(|l| l.contains("SEG3")),
        "{lines:?}"
    );
}

#[test]
fn vide_in_a_table() {
    let r = ok("T = VIDE 'TABU' (MOTS 'UX' 'UY') 'LISTENTI'*3 ; N = DIME T ; A = TYPE (T . 'UX') ;
                B = TYPE (T . 'UY') ; C = TYPE (T . 3) ;
                U = VIDE 'TABULER' (LECT 7 9) 'TABLE' 'CHPOINT' ; D = TYPE (U . 7) ; E = TYPE (U . 9) ;
                V = VIDE 'TABU' (PROG 0.5) 'LISTREEL' ; F = TYPE (V . 0.5) ; W = VIDE 'TABU' 'MMODEL' ;
                G = TYPE (W . 1) ;");
    assert_eq!(r.int("N"), 3);
    let got = ["A", "B", "C", "D", "E", "F", "G"].map(|n| r.word(n));
    assert_eq!(got, ["LISTENTI", "LISTENTI", "LISTENTI", "TABLE", "CHPOINT", "LISTREEL", "MMODEL"]);
}

#[test]
fn vide_refuses_what_it_cannot_make() {
    for bad in [
        "VIDE",
        "VIDE 'BOGUS'",
        "VIDE 'LIST'",
        "VIDE 'TABLEAU'",
        "VIDE 'MAILLAGE'*0",
        "VIDE 'MAILLAGE'*-1",
        "VIDE 'MAILLAGE'*1.5",
        "VIDE 'MAILLAGE'/",
        "VIDE 'TABU'",
        "VIDE 'LISTENTI'*2000000000",
    ] {
        fails(&format!("A = {bad} ;"), ErrorKind::Operand);
    }
    fails("A = VIDE 'MAILLAGE'/'QUA5' ;", ErrorKind::Value);
    fails("A = VIDE 'MCHAML'/'X' ;", ErrorKind::Value);
    fails("A = VIDE 'CHPOINT'/'FLOU' ;", ErrorKind::Value);
    fails("A = VIDE 'EVOLUTIO'/'COMPLEXE' ;", ErrorKind::Unsupported);
    fails("A = VIDE 'RIGIDITE'/'KSIGMA' ;", ErrorKind::Unsupported);
}

/// What the notice makes them for: a loop needs no test before its first `ET`.
#[test]
fn empty_objects_start_a_union() {
    let r = ok(&format!(
        "{SQUARE} MO = MODE S1 'MECANIQUE' 'ELASTIQUE' ; MA = MATE MO 'YOUN' 1. 'NU' 0.3 'RHO' 1. ;
         M = (VIDE 'MAILLAGE'/'SEG2') ET S1 ; NM = NBEL M ; M = S1 ET (VIDE 'MAILLAGE') ; NN = NBNO M ;
         FO = FORC (1. 0.) P1 ; C = (VIDE 'CHPOINT') ET FO ; N1 = EXTR C 'NATU' ;
         C = (COOR 1 S1) ET (VIDE 'CHPOINT') ; N2 = EXTR C 'NATU' ;
         C = (VIDE 'CHPOINT'/'DISCRET') ET FO ET FO ; N3 = EXTR C 'NATU' ; F3 = EXTR C 'FX' P1 ;
         H = (VIDE 'MCHAML') ET MA ; Y = EXTR H 'YOUN' 1 1 1 ; N4 = EXTR H 'TYPE' ;
         MO2 = (VIDE 'MMODEL') ET MO ; RI = (VIDE 'RIGIDITE') ET (RIGI MO2 MA) ET (BLOQ 'DEPL' L1) ;
         U = RESO RI (FORC (0. 1.) (POIN S1 PROC (0. 1.))) ; MS = (VIDE 'RIGIDITE') ET (MASS MO MA) ;
         L = (VIDE 'LISTREEL') ET (PROG 1. 2.) ; NL = DIME L ; E = (VIDE 'EVOLUTIO') ET (VIDE 'EVOLUTIO') ;
         NE = DIME E ;"
    ));
    assert_eq!([r.int("NM"), r.int("NN"), r.int("NL"), r.int("NE")], [2, 6, 2, 0]);
    let natures = ["N1", "N2", "N3"].map(|n| r.word(n));
    assert_eq!(natures, ["DISCRET", "DIFFUS", "DISCRET"]);
    assert_eq!((r.real("F3"), r.real("Y"), r.word("N4")), (2.0, 1.0, "CARACTERISTIQUES"));
}

/// No operator may panic on an empty object, whatever it answers.
#[test]
fn empty_objects_break_no_operator() {
    const OPERATORS: &str = "+ - * / ** < > EGA NEG ET OU NON ABS SIN COS TAN ASIN ACOS ATG EXP LOG SQRT ENTI
        FLOT MAXI MINI RESU PROG LECT MOTS TABL INDE EXTR DIME EXIS ENLE INSE REMP ORDO EVOL IPOL SOMM VALE
        MESS LIST CHAI MOT TYPE TITR POIN NOEU DROI CERC DALL REGL TRAN VOLU COTE CONT INVE COUL NBNO NBEL
        COOR ELEM CHAN ELIM PLUS MOIN TOUR ENVE ORIE SYME ROTA DIFF INTE SURF COUT DENS FACE RACC LIAI NORM
        PSCA PVEC INTG PROI CHAR TIRE DEFO VECT NUAG MASQ COLI DIV BARY PROJ DEDU EXTR_RESU CHARTHER DECONV
        G_THETA PRECONT MODE MATE CARA RIGI COND CAPA CONV MASS AMOR VIBR BLOQ RELA DEPI FORC MOME FLUX SOUR
        RESO IMPE REAC SIGM EPSI GRAD EPTH THET ELAS BSIG PRES VMIS PRIN DIAG DIAGNEG POD SPO LUMP HOOK KTAN
        KSIG ZERO XTX XTY RAYO KRES PASA DYNE DYN_NL MANU EXCO NOMC REDU VARI VIDE BRUI MESU DEPL FORM TASS SUIT ENLE INSE COUT ARET";
    let base = format!(
        "{SQUARE} MO = MODE S1 'MECANIQUE' 'ELASTIQUE' ; MA = MATE MO 'YOUN' 1. 'NU' 0.3 ;
         RI = RIGI MO MA ; CH = COOR 1 S1 ; EV = EVOL MANU (PROG 0. 1.) (PROG 0. 1.) ;"
    );
    let shapes = [
        "V OP",
        "V OP V",
        "V OP 1",
        "V OP 1.",
        "V OP 'UX'",
        "V OP S1",
        "V OP P1 P2",
        "V OP CH",
        "V OP MO MA",
        "V OP EV",
        "V OP RI",
        "V OP 'PLUS' P2",
        "V OP 'MAIL'",
        "V OP 'COMP'",
        "V OP (PROG 1. 2.)",
    ];
    let words: Vec<&str> = OPERATORS.split_whitespace().collect();
    let failures: Vec<String> = std::thread::scope(|s| {
        let threads: Vec<_> = words
            .chunks(words.len().div_ceil(4))
            .map(|part| {
                let base = &base;
                s.spawn(move || {
                    let mut out = Vec::new();
                    for name in part {
                        for ty in EMPTY {
                            for shape in shapes {
                                let call = shape.replace("OP", name);
                                let (r, _) = listing(&format!("{base} V = VIDE '{ty}' ; X = {call} ;"));
                                if let Some(e) = r.error.filter(crashed) {
                                    out.push(format!("{ty}: {call}: {e}"));
                                }
                            }
                        }
                    }
                    out
                })
            })
            .collect();
        threads.into_iter().flat_map(|t| t.join().unwrap()).collect()
    });
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn empty_objects_survive_a_file() {
    let file = std::env::temp_dir().join(format!("gibiane-empty-{}.sauv", std::process::id()));
    let path = file.display();
    let names: Vec<String> = (0..EMPTY.len()).map(|i| format!("O{i}")).collect();
    let types = EMPTY.map(|t| format!("'{t}'")).join(" ");
    ok(&format!(
        "OPTI DIME 2 ELEM QUA4 ; {} = VIDE {types} ; OPTI SAUV '{path}' ; SAUV {} ;",
        names.join(" "),
        names.join(" ")
    ));
    for (name, ty) in names.iter().zip(EMPTY) {
        let r = ok(&format!("OPTI REST '{path}' ; REST ; A = TYPE {name} ; B = VIDE {name} ; LIST {name} ;"));
        assert_eq!((r.word("A"), r.logical("B")), (ty, true));
    }
    std::fs::remove_file(file).unwrap();
}

// ---- MESU

#[test]
fn mesu_lines_and_what_they_enclose() {
    let r = ok(
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 3. 4. ; L = DROI 7 A B ; X = MESU L ; Y = MESU L 'LONG' ;
                P = 0. 0. ; Q = 2. 0. ; R = 2. 3. ; S = 0. 3. ;
                C = (DROI 2 P Q) ET (DROI 1 Q R) ET (DROI 3 R S) ET (DROI 1 S P) ; Z = MESU C 'SURF' ;
                T = MESU ((DROI 1 P Q) ET (DROI 1 P R) ET (INVE (DROI 1 Q R))) 'SURF' ;",
    );
    for (name, expected) in [("X", 5.0), ("Y", 5.0), ("Z", 6.0), ("T", 3.0)] {
        near(r.real(name), expected);
    }
    // A tilted rectangle in space, far from the origin.
    let r = ok("OPTI DIME 3 ELEM SEG2 ; P = 1.E6 0. 0. ; U = 0. 3. 4. ; V = 2. 0. 0. ;
                Q = P PLUS U ; R = Q PLUS V ; S = P PLUS V ;
                C = (DROI 1 P Q) ET (DROI 1 Q R) ET (DROI 1 R S) ET (DROI 1 S P) ; Z = MESU C 'SURF' ;");
    near(r.real("Z"), 10.0);
    // A parabola y = x(2 - x) from 0 to 2, in one SEG3.
    let arc = "OPTI DIME 2 ELEM SEG3 ; A = 0. 0. ; M = 1. 1. ; B = 2. 0. ; L = MANU 'SEG3' A M B ;";
    let r = ok(&format!("{arc} X = MESU L ; Y = MESU (L ET (MANU 'SEG2' B A)) 'SURF' ;"));
    near(r.real("X"), 5f64.sqrt() + 0.5 * 2f64.asinh());
    near(r.real("Y"), 4.0 / 3.0);
    // A middle node off centre on a straight line.
    let r = ok("OPTI DIME 2 ELEM SEG3 ; A = 0. 0. ; M = 0.9 0. ; B = 3. 0. ; X = MESU (MANU 'SEG3' A M B) ;");
    near(r.real("X"), 3.0);
}

#[test]
fn mesu_surfaces() {
    for (elem, change) in [
        ("TRI3", ""),
        ("QUA4", ""),
        ("TRI6", ""),
        ("QUA8", ""),
        ("TRI6", "S = CHAN S 'QUAF' ;"),
        ("QUA8", "S = CHAN S 'QUAF' ;"),
    ] {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM {elem} ; A = 0. 0. 0. ; B = 0. 3. 4. ;
             S = (DROI 2 A B) TRAN 3 (2. 0. 0.) ; {change} X = MESU S ; Y = MESU S 'SURF' ;"
        ));
        near(r.real("X"), 10.0);
        near(r.real("Y"), 10.0);
    }
    // One QUA8 with a parabolic side: 2 x 1 and the segment 2/3 x 2 x 0.5.
    let r = ok("OPTI DIME 2 ELEM QUA8 ; A = 0. 0. ; B = 2. 0. ; C = 2. 1. ; D = 0. 1. ;
                M1 = 1. 0. ; M2 = 2. 0.5 ; M3 = 1. 1.5 ; M4 = 0. 0.5 ;
                X = MESU (MANU 'QUA8' A M1 B M2 C M3 D M4) ;
                T = MESU (MANU 'TRI6' A (1. -0.5) B (1. 0.5) D (0. 0.5)) ;");
    near(r.real("X"), 2.0 + 2.0 / 3.0);
    near(r.real("T"), 1.0 + 2.0 / 3.0);
    // A steep parabola, extruded by one.
    let r = ok("OPTI DIME 3 ELEM QUA8 ; A = 0. 0. 0. ; M = 1. 10. 0. ; B = 2. 0. 0. ; V = 0. 0. 1. ;
                L = MANU 'SEG3' A M B ; S = L TRAN 1 V ; X = MESU S ; Y = MESU L ;
                Z = MESU (CHAN S 'QUAF') ;");
    for name in ["X", "Y", "Z"] {
        close(r.real(name), 20.20945958795023, 1e-10);
    }
    // A quarter of a disc with curved elements comes close to pi / 4.
    let r = ok("OPTI DIME 2 ELEM QUA8 ; O = 0. 0. ; A = 1. 0. ; B = 0. 1. ; A2 = 2. 0. ; B2 = 0. 2. ;
                S = REGL 2 (CERC 8 A O B) (CERC 8 A2 O B2) ; X = MESU S ;");
    close(r.real("X"), 0.75 * PI, 1e-5);
}

#[test]
fn mesu_solids_and_closed_shells() {
    for elem in common::SOLIDS {
        let r = ok(&format!(
            "{} X = MESU V ; Y = MESU V 'VOLU' ; Z = MESU (ENVE V) 'VOLU' ; W = MESU (ENVE V) ;",
            common::block(elem)
        ));
        for (name, expected) in [("X", 6.0), ("Y", 6.0), ("Z", 6.0), ("W", 22.0)] {
            assert!((r.real(name) - expected).abs() < 1e-9, "{elem} {name} {}", r.real(name));
        }
    }
    for elem in ["PR15", "PY13", "CU27", "PR21", "PY19", "TE15"] {
        let linear = match elem {
            "PR15" | "PR21" => "PRI6",
            "PY13" | "PY19" => "PYR5",
            "TE15" => "TET4",
            _ => "CUB8",
        };
        let change = if elem == "PR15" || elem == "PY13" { "QUAD" } else { "QUAF" };
        let source = format!(
            "{} V = CHAN V '{change}' ; X = MESU V ; N = NBEL V (MOTS '{elem}') ;",
            common::block(linear)
        );
        near(ok(&source).real("X"), 6.0);
    }
    // A turned solid has the same volume, and a shell may turn either way.
    let r = ok(&format!("{} X = MESU (INVE V) ; Y = MESU (INVE (ENVE V)) 'VOLU' ;", common::block("CUB8")));
    near(r.real("X"), 6.0);
    near(r.real("Y"), 6.0);
}

#[test]
fn mesu_refuses_what_has_no_measure() {
    let block = common::block("CUB8");
    for (setup, call) in [
        (SQUARE, "MESU (VIDE 'MAILLAGE')"),
        (SQUARE, "MESU (CHAN 'POI1' S1)"),
        (SQUARE, "MESU S1 'LONG'"),
        (SQUARE, "MESU S1 'VOLU'"),
        (SQUARE, "MESU L1 'SURF'"),
        (SQUARE, "MESU L1 'VOLU'"),
        (SQUARE, "MESU (L1 ET S1)"),
        (SQUARE, "MESU (MANU 'SEG2' P1 (0. 0.))"),
        (SQUARE, "MESU (MANU 'TRI3' P1 P2 (1. 0.))"),
        (SQUARE, "MESU ((MANU 'SEG2' P1 P2) ET (MANU 'SEG2' P2 P1)) 'SURF'"),
        // Two loops.
        (SQUARE, "MESU ((CONT S1) ET (CONT (S1 PLUS (5. 0.)))) 'SURF'"),
        (&block, "MESU V 'SURF'"),
        (&block, "MESU S 'VOLU'"),
        (&block, "MESU ((ENVE V) ET (ENVE (V PLUS (9. 0. 0.)))) 'VOLU'"),
    ] {
        fails(&format!("{setup} A = {call} ;"), ErrorKind::Mesh);
    }
    fails(&format!("{SQUARE} A = MESU 3. ;"), ErrorKind::Operand);
}

#[test]
fn mesu_density_map() {
    let r = ok(&format!(
        "{SQUARE} L2 = DROI 1 P2 (5. 0.) ; C = MESU (L1 ET L2) 'DENS' ; A = EXTR C 'SCAL' P1 ;
         B = EXTR C 'SCAL' P2 ; D = MESU S1 'DENS' ; E = MAXI D ; F = MINI D ; N = NBNO (EXTR D 'MAIL') ;"
    ));
    assert_eq!([r.real("A"), r.real("B"), r.real("E"), r.real("F")], [1.0, 2.0, 1.0, 1.0]);
    assert_eq!(r.int("N"), 6);
}

// ---- DEPL

#[test]
fn depl_moves_every_object_that_holds_the_nodes() {
    let r = ok(&format!(
        "{SQUARE} N0 = NBNO S1 ; C1 = CONT S1 ; DEPL S1 'PLUS' (10. 1.) ; X = COOR 1 P1 ; Y = COOR 2 P2 ;
         Z = MINI (COOR 1 C1) ; A = MESU S1 ; T = TABL ; T . 1 = L1 ; DEPL S1 'MOINS' (10. 1.) ;
         W = COOR 1 P1 ; V = MAXI (COOR 1 (T . 1)) ;"
    ));
    let got = ["X", "Y", "Z", "A", "W", "V"].map(|n| r.real(n));
    assert_eq!(got, [10.0, 1.0, 10.0, 2.0, 0.0, 2.0]);
}

#[test]
fn depl_every_plane_map() {
    let at = |how: &str| {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; O = 0. 0. ; P = 3. 1. ; I = 1. 0. ; J = 0. 1. ; K = 1. 1. ;
             NA = NOEU P ; DEPL P {how} ; X = COOR 1 P ; Y = COOR 2 P ; NB = NOEU P ;"
        ));
        assert_eq!(r.int("NA"), r.int("NB"));
        (r.real("X"), r.real("Y"))
    };
    for (how, x, y) in [
        ("'PLUS' K", 4.0, 2.0),
        ("'MOIN' K", 2.0, 0.0),
        ("'TOUR' 90. O", -1.0, 3.0),
        ("'TOUR' 90 K", 1.0, 3.0),
        ("'HOMO' 2. K", 5.0, 1.0),
        ("'HOMO' -1. O", -3.0, -1.0),
        ("'AFFI' 2. O I", 6.0, 1.0),
        ("'AFFI' 0.5 I (1. 5.)", 3.0, 0.5),
        ("'SYME' 'POINT' K", -1.0, 1.0),
        ("'SYME' 'DROITE' O J", -3.0, 1.0),
        ("'SYME' 'DROI' O K", 1.0, 3.0),
        ("'PROJ' 'DIRE' K 'DROI' O I", 2.0, 0.0),
        ("'PROJ' J 'DROI' O I", 3.0, 0.0),
        ("'PROJ' 'CONI' (3. 3.) 'DROI' O I", 3.0, 0.0),
        // Nearest of the two points of the circle.
        ("'PROJ' 'DIRE' I 'CERC' O (0. 2.)", 3f64.sqrt(), 1.0),
        ("'PROJ' 'CONI' O 'CERC' O (0. 2.)", 6.0 / 10f64.sqrt(), 2.0 / 10f64.sqrt()),
        ("'DEDU' O K", 4.0, 2.0),
        ("'DEDU' (O ET I ET J) (K ET (3. 1.) ET (1. 4.))", 7.0, 4.0),
        ("'COOR' 'CYLI' (3. 0.) (4. 0.)", 1.0, 90.0),
        ("'COOR' 'CYLI' O (0. -1.)", 10f64.sqrt(), 90.0 + (1f64 / 3.0).atan().to_degrees()),
    ] {
        let (a, b) = at(how);
        assert!((a - x).abs() < 1e-9 && (b - y).abs() < 1e-9, "{how}: ({a}, {b}) instead of ({x}, {y})");
    }
    let r = ok("OPTI DIME 2 ; P = 2. 90. ; DEPL P 'COOR' 'CART' ; X = COOR 1 P ; Y = COOR 2 P ;");
    near(r.real("X"), 0.0);
    near(r.real("Y"), 2.0);
}

#[test]
fn depl_every_map_in_space() {
    for (how, expected) in [
        ("'TOUR' 90. O K", [-2.0, 1.0, 3.0]),
        ("'SYME' 'PLAN' O I J", [1.0, 2.0, -3.0]),
        ("'SYME' 'DROI' O K", [-1.0, -2.0, 3.0]),
        ("'PROJ' 'DIRE' K 'PLAN' O I J", [1.0, 2.0, 0.0]),
        ("'PROJ' 'CONI' (1. 2. 9.) 'PLAN' O I J", [1.0, 2.0, 0.0]),
        ("'PROJ' 'DIRE' I 'CYLI' O J (0. 0. 5.)", [4.0, 2.0, 3.0]),
        ("'PROJ' 'DIRE' K 'SPHE' O (3. 0. 0.)", [1.0, 2.0, 2.0]),
        // The cone x2 + y2 = z2 above its top.
        ("'PROJ' 'DIRE' K 'CONI' O K (1. 0. 1.)", [1.0, 2.0, 5f64.sqrt()]),
        ("'PROJ' 'DIRE' J 'CONI' O K (1. 0. 1.)", [1.0, 8f64.sqrt(), 3.0]),
        ("'COOR' 'CYLI' O K J", [5f64.sqrt(), -(0.5f64.atan().to_degrees()), 3.0]),
        ("'DEDU' (O ET I ET J ET K) (O ET J ET I ET (0. 0. 2.))", [2.0, 1.0, 6.0]),
    ] {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM SEG2 ; O = 0. 0. 0. ; I = 1. 0. 0. ; J = 0. 1. 0. ; K = 0. 0. 1. ; P = 1. 2. 3. ;
             DEPL P {how} ; X = COOR 1 P ; Y = COOR 2 P ; Z = COOR 3 P ;"
        ));
        let got = [r.real("X"), r.real("Y"), r.real("Z")];
        assert!(got.iter().zip(expected).all(|(a, b)| (a - b).abs() < 1e-9), "{how}: {got:?} {expected:?}");
    }
}

#[test]
fn depl_by_fields_and_middle_nodes() {
    let r = ok(&format!(
        "{SQUARE} U = (NOMC 'UX' (COOR 1 S1)) ET (NOMC 'UY' (2. * (COOR 2 S1))) ;
         DEPL S1 'PLUS' U ; A = MESU S1 ; DEPL S1 'MOINS' U ; B = MESU S1 ;
         AN = 90. + (0. * (COOR 1 S1)) ; DEPL S1 'TOUR' AN P1 ; X = COOR 1 P2 ; Y = COOR 2 P2 ; C = MESU S1 ;"
    ));
    assert_eq!([r.real("A"), r.real("B")], [12.0, 2.0]);
    near(r.real("X"), 0.0);
    near(r.real("Y"), 2.0);
    near(r.real("C"), 2.0);
    let r = ok("OPTI DIME 2 ELEM SEG3 ; A = 0. 0. ; M = 0.3 1. ; B = 2. 0. ; L = MANU 'SEG3' A M B ;
                DEPL L 'MILI' ; X = COOR 1 M ; Y = COOR 2 M ; Z = COOR 1 B ;
                F = MANU 'CHPO' (A ET B ET (1. 1.)) 2 'UX' (PROG 1. 1. 1.) 'UY' (PROG 0. 0. 0.) ;
                DEPL L 'DEDU' F ; W = COOR 1 B ;");
    assert_eq!([r.real("X"), r.real("Y"), r.real("Z")], [1.0, 1.0, 2.0]);
    near(r.real("W"), 3.0);
}

/// A field on some of the nodes leaves the others where they are.
#[test]
fn depl_by_a_partial_field() {
    let r = ok(&format!(
        "{SQUARE} U = NOMC 'UY' (-1. * (COOR 1 L1)) ; DEPL S1 'PLUS' U ; A = COOR 2 P2 ; B = MAXI (COOR 2 S1) ;
         C = MESU S1 ; DEPL S1 'TOUR' (180. + (0. * (COOR 1 (P2 ET P2)))) P1 ; D = COOR 1 P2 ; E = MAXI (COOR 1 S1) ;"
    ));
    let got = ["A", "B", "C"].map(|n| r.real(n));
    assert_eq!(got[..2], [-2.0, 1.0]);
    near(got[2], 4.0);
    near(r.real("D"), -2.0);
    assert_eq!(r.real("E"), 2.0);
}

#[test]
fn depl_assigned_gives_its_object() {
    let r = ok(&format!(
        "{SQUARE} S2 = DEPLACER S1 'SYME' 'DROITE' P1 P2 ; A = MINI (COOR 2 S1) ; B = MINI (COOR 2 S2) ;
         N = NBNO (S1 ET S2) ;"
    ));
    assert_eq!((r.real("A"), r.real("B"), r.int("N")), (-1.0, -1.0, 6));
    assert!(r.warnings.iter().any(|w| w.contains("orientation")), "{:?}", r.warnings);
}

#[test]
fn depl_refuses_without_moving_anything() {
    let base = format!("{SQUARE} O = P1 PLUS (0. 0.) ; I = 1. 0. ;");
    for how in [
        "S1 'PLUS' 3.",
        "S1 'PLUS'",
        "S1",
        "'PLUS'",
        "S1 'PLUS' I 7",
        "S1 'HOMO' 0. O",
        "S1 'AFFI' 0. O I",
        "S1 'AFFI' 2. O O",
        "S1 'SYME' 'DROI' O O",
        "S1 'SYME' 'PLAN' O I P2",
        "S1 'SYME' 'BOGUS' O I",
        "S1 'PROJ' 'DROI' O I",
        "S1 'PROJ' 'DIRE' I 'DROI' O I",
        "S1 'PROJ' 'DIRE' I 'DROI' O O",
        "S1 'PROJ' 'DIRE' I 'CERC' O O",
        "S1 'PROJ' 'DIRE' I 'CERC' O (0.1 0.)",
        "S1 'PROJ' 'DIRE' I 'PLAN' O I P2",
        "S1 'PROJ' 'CONI' P1 'CERC' O I",
        "S1 'DEDU' (O ET I) (O ET P2)",
        "S1 'DEDU' O (O ET I)",
        "S1 'DEDU' (O ET I ET (2. 0.)) (O ET I ET (0. 1.))",
        "S1 'DEDU' (O ET I ET (0. 1.)) (O ET I ET (2. 0.))",
        "S1 'COOR'",
        "S1 'COOR' 'CYLI' O O",
        "S1 'BARS' O",
        "(VIDE 'MAILLAGE') 'PLUS' I",
        "S1 'PLUS' (NOMC 'UX' (COOR 1 ((9. 9.) ET (8. 8.))))",
        "S1 'PLUS' ((NOMC 'UX' (COOR 1 S1)) ET (NOMC 'UY' (COOR 1 L1)))",
        "S1 'PLUS' (NOMC 'T' (COOR 1 S1))",
        "S1 'PLUS' (NOMC 'UZ' (COOR 1 S1))",
        "S1 'TOUR' (COOR 1 ((9. 9.) ET (8. 8.))) O",
        "S1 'PLUS' (1.E400 0.)",
        "S1 'HOMO' 1.E400 O",
        "S1 'HOMO' 1.E308 (-9. -9.)",
        "S1 'TOUR' 1.E400 O",
    ] {
        let (report, _) = listing(&format!("{base} DEPL {how} ;"));
        let e = report.error.unwrap_or_else(|| panic!("no error: {how}"));
        assert!(!crashed(&e), "{how}: {e}");
    }
    fails("OPTI DIME 1 ELEM SEG2 ; A = NOEU 1 ;", ErrorKind::Value);
}

// ---- FORME

const PLATE: &str = "OPTI DIME 2 ELEM QUA4 ; P1 = 0. 0. ; P2 = 2. 0. ; L1 = DROI 2 P1 P2 ;
    S1 = L1 TRAN 1 (0. 1.) ; U = (NOMC 'UX' (COOR 1 S1)) ET (NOMC 'UY' (0. * (COOR 1 S1))) ;";

#[test]
fn forme_saves_updates_and_restores() {
    let r = ok(&format!(
        "{PLATE} CONF0 = FORME ; A0 = MESU S1 ; FORME U ; A1 = MESU S1 ; CONF1 = FORME U ; A2 = MESU S1 ;
         FORME CONF0 ; A3 = MESU S1 ; X3 = COOR 1 P2 ; FORME CONF1 ; A4 = MESU S1 ;
         CONF2 = FORME CONF0 U ; A5 = MESU S1 ; FORM CONF1 ; FORM CONF2 ; A6 = MESU S1 ;
         T = TYPE CONF0 ; LIST CONF0 ;"
    ));
    let got = ["A0", "A1", "A2", "A3", "X3", "A4", "A5", "A6"].map(|n| r.real(n));
    assert_eq!(got, [2.0, 4.0, 6.0, 2.0, 2.0, 6.0, 4.0, 4.0]);
    assert_eq!(r.word("T"), "CONFIGUR");
}

#[test]
fn forme_leaves_new_and_other_nodes_alone() {
    let r = ok(&format!(
        "{PLATE} C0 = FORME ; Q = 7. 7. ; DEPL Q 'PLUS' (1. 0.) ; FORME U ; X = COOR 1 Q ; FORME C0 ;
         Y = COOR 1 Q ; Z = COOR 1 P2 ;"
    ));
    assert_eq!([r.real("X"), r.real("Y"), r.real("Z")], [8.0, 8.0, 2.0]);
    // The survivor of a merge goes back to its own place.
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 0.1 0. ; C = FORME ; ELIM (A ET B) 0.5 ;
                DEPL A 'PLUS' (3. 0.) ; X = COOR 1 B ; FORME C ; Y = COOR 1 A ; Z = COOR 1 B ;");
    near(r.real("X") - r.real("Y"), 3.0);
    assert_eq!(r.real("Y"), r.real("Z"));
}

#[test]
fn forme_and_opti_conf_stay_apart() {
    fails(&format!("{PLATE} C = OPTI CONF ; FORME C ;"), ErrorKind::Operand);
    fails(&format!("{PLATE} C = FORME ; OPTI CONF C ;"), ErrorKind::Operand);
    let r = ok(&format!(
        "{PLATE} O = OPTI CONF ; C = FORME ; OPTI DENS 3. ; DEPL S1 'PLUS' P2 ; OPTI CONF O ;
         X = COOR 1 P1 ; D1 = VALE DENS ; OPTI DENS 4. ; FORME C ; Y = COOR 1 P1 ; D2 = VALE DENS ;"
    ));
    // P2 is both the vector and one of the nodes it moves: read before any change.
    assert_eq!([r.real("X"), r.real("Y")], [2.0, 0.0]);
    assert!(r.real("D1") != 3.0);
    assert_eq!(r.real("D2"), 4.0);
}

#[test]
fn forme_refuses_bad_fields() {
    for (call, kind) in [
        ("FORME (NOMC 'T' (COOR 1 S1))", ErrorKind::Value),
        ("FORME (NOMC 'UZ' (COOR 1 S1))", ErrorKind::Value),
        ("FORME ((NOMC 'UX' (COOR 1 S1)) ET (NOMC 'UY' (COOR 1 L1)))", ErrorKind::Value),
        ("FORME U (MODE S1 'MECANIQUE')", ErrorKind::Unsupported),
        ("FORME U 3", ErrorKind::Operand),
        ("FORME 'BOGUS'", ErrorKind::Operand),
        ("FORME (1.E308 * (1.E3 * U))", ErrorKind::Mesh),
    ] {
        let (report, _) = listing(&format!("{PLATE} {call} ;"));
        let e = report.error.unwrap_or_else(|| panic!("no error: {call}"));
        // An infinite field may be refused before it gets here.
        assert!(e.kind == kind || e.kind == ErrorKind::Arithmetic, "{call}: {e}");
    }
}

#[test]
fn forme_survives_a_file_beside_loads_and_options() {
    let file = std::env::temp_dir().join(format!("gibiane-forme-{}.sauv", std::process::id()));
    let path = file.display();
    ok(&format!(
        "{PLATE} C = FORME ; O = OPTI CONF ; T = TABL ; T . 'C' = C ; FORME U ; OPTI SAUV '{path}' ;
         SAUV S1 C O T P2 ;"
    ));
    let read = format!("OPTI REST '{path}' ; REST ; ");
    let r = ok(&format!(
        "OPTI DIME 2 ; Z = 9. 9. ; {read} A = MESU S1 ; FORME C ; B = MESU S1 ; X = COOR 1 P2 ; Y = COOR 1 Z ;
         DEPL S1 'PLUS' (5. 0.) ; FORME (T . 'C') ; W = COOR 1 P2 ; D = TYPE O ; OPTI CONF O ;"
    ));
    let got = ["A", "B", "X", "Y", "W"].map(|n| r.real(n));
    assert_eq!(got, [4.0, 2.0, 2.0, 9.0, 2.0]);
    let text = std::fs::read_to_string(&file).unwrap();
    assert!(text.contains(" GF ") && text.contains(" CG "), "{text}");
    // Places must be numbers.
    let at = text.find(" GF ").unwrap();
    let damaged = text[at..].replacen("0e0", "NaN", 1);
    std::fs::write(&file, format!("{}{damaged}", &text[..at])).unwrap();
    fails(&read, ErrorKind::Value);
    std::fs::write(&file, &text[..at + 12]).unwrap();
    fails(&read, ErrorKind::Value);
    std::fs::remove_file(file).unwrap();
}

// ---- TASS

#[test]
fn tass_numbers_the_nodes_in_use() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 1.0001 0. ; D = 3. 0. ; X = 9. 9. ;
                L = DROI 1 A B ; M = DROI 1 C D ; ELIM (L ET M) 0.01 ; X = 1 ;
                N1 = NOEU D ; S1 = MESU L ; TASS ; N2 = NOEU D ; NA = NOEU A ; S2 = MESU L ; NN = NBNO (L ET M) ;
                E = 5. 5. ; N3 = NOEU E ; F = COOR 1 (NOEU 3) ;");
    assert_eq!((r.int("N1"), r.int("N2"), r.int("NA"), r.int("NN")), (4, 3, 1, 3));
    assert_eq!((r.real("S1"), r.real("F")), (r.real("S2"), 3.0));
    // The unused node keeps the number after those in use.
    assert_eq!(r.int("N3"), 5);
}

#[test]
fn tass_puts_a_mesh_first_and_back() {
    let r = ok(&format!(
        "{SQUARE} LI = CHAN 'POI1' (INVE L1) ; PM = NOEU 3 ; XM = COOR 1 PM ; A1 = NOEU P1 ; A2 = NOEU P2 ;
         OLD = TASS LI ; B2 = NOEU P2 ; B1 = NOEU P1 ; K = NBEL OLD ; Q = NOEU 1 ; D = COOR 1 Q ;
         A = MESU S1 ; TASS OLD ; C1 = NOEU P1 ; C2 = NOEU P2 ; I = NOEU (NOEU 5) ;
         TASS S1 'NOOP' ; TASSER ; TASS (VIDE 'MAILLAGE') ;"
    ));
    assert_eq!([r.int("B2"), r.int("B1"), r.int("K")], [1, 3, 6]);
    assert_eq!([r.int("C1"), r.int("C2"), r.int("I")], [r.int("A1"), r.int("A2"), 5]);
    assert_eq!((r.real("D"), r.real("A")), (2.0, 2.0));
    let (_, lines) = listing(&format!("{SQUARE} TASS (CHAN 'POI1' (INVE L1)) ; LIST P2 ; LIST L1 ;"));
    assert!(lines.iter().any(|l| l.contains("numero 1 ")), "{lines:?}");
    assert!(lines.iter().any(|l| l.trim() == "3 2"), "{lines:?}");
    fails(&format!("{SQUARE} TASS ; A = NOEU 0 ;"), ErrorKind::Value);
    fails(&format!("{SQUARE} TASS ; A = NOEU 99 ;"), ErrorKind::Value);
}

/// Numbers change, results do not.
#[test]
fn tass_changes_no_solution() {
    let solve = |tass: &str| {
        let r = ok(&format!(
            "{SQUARE} MO = MODE S1 'MECANIQUE' 'ELASTIQUE' ; MA = MATE MO 'YOUN' 1. 'NU' 0.3 ; {tass}
             RI = (RIGI MO MA) ET (BLOQ 'DEPL' L1) ; F = FORC (0. 1.) (COTE 3 S1) ; U = RESO RI F ;
             X = MAXI (EXCO 'UY' U) ; T = TABL ; T . 1 = T ; TASS ;"
        ));
        r.real("X")
    };
    assert_eq!(solve(""), solve("TASS (INVE S1) ;"));
}

// ---- BRUI

#[test]
fn brui_moments() {
    let sum = |list: &str, n: &str| format!("EXTR 1 (SOMM (EVOL MANU (PROG 1. PAS 1. {n}) {list}))");
    let r = ok(&format!(
        "N = 200000 ; MN = FLOT N ; G = BRUI 'BLAN' 'GAUS' 3. 2. N ; U = BRUI 'BLAN' 'UNIF' 1. 0.5 N ;
         E = BRUI 'BLAN' 'EXPO' 0. 4. N ; P = BRUI 'BLAN' 'POIS' 3 N ; Q = BRUI 'BLAN' 'POIS' 100 20000 ;
         MG = {} ; MU = {} ; ME = {} ; MP = {} ; MQ = {} ;
         UX = MAXI U ; UN = MINI U ; EN = MINI E ; NP = MINI P ;",
        sum("G", "MN"),
        sum("U", "MN"),
        sum("E", "MN"),
        sum("(FLOT P)", "MN"),
        sum("(FLOT Q)", "20000.")
    ));
    let n = 199_999.0;
    let within = |name: &str, size: f64, expected: f64, gap: f64| {
        let got = r.real(name) / size;
        assert!((got - expected).abs() < gap, "{name}: {got} instead of {expected}");
    };
    within("MG", n, 3.0, 0.03);
    within("MU", n, 1.0, 0.005);
    within("ME", n, 4.0, 0.06);
    within("MP", n, 3.0, 0.03);
    within("MQ", 19_999.0, 100.0, 0.5);
    assert!(r.real("UX") <= 1.5 && r.real("UX") > 1.499 && r.real("UN") >= 0.5 && r.real("UN") < 0.501);
    assert!(r.real("EN") > 0.0 && r.int("NP") == 0);
}

#[test]
fn brui_deviation() {
    let r = ok("N = 100000 ; X = PROG 1. PAS 1. 100000. ; G = (BRUI 'BLAN' 'GAUS' 0. 2. N) ;
                U = (BRUI 'BLAN' 'UNIF' 0. 3. N) ; E = (BRUI 'BLAN' 'EXPO' 0. 1. N) - 1. ;
                A = EXTR 1 (SOMM (EVOL MANU X (G * G))) ; B = EXTR 1 (SOMM (EVOL MANU X (U * U))) ;
                C = EXTR 1 (SOMM (EVOL MANU X (E * E))) ; F = EXTR 1 (SOMM (EVOL MANU X (G * U))) ;");
    let mean = |name: &str| r.real(name) / 99_999.0;
    assert!((mean("A") - 4.0).abs() < 0.1, "{}", mean("A"));
    assert!((mean("B") - 3.0).abs() < 0.06, "{}", mean("B"));
    assert!((mean("C") - 1.0).abs() < 0.06, "{}", mean("C"));
    assert!(mean("F").abs() < 0.06, "{}", mean("F"));
}

#[test]
fn brui_seed_and_supports() {
    let r = ok(&format!(
        "{SQUARE} A = BRUI 'BLAN' 'GAUS' 0. 1. 50 7 ; B = BRUI 'BLAN' 'GAUS' 0. 1. 50 7 ;
         C = BRUI 'BLAN' 'GAUS' 0. 1. 50 ; D = BRUI 'BLAN' 'GAUS' 0. 1. 50 8 ;
         X = MAXI (ABS (A - B)) ; Y = MAXI (ABS (A - C)) ; Z = MAXI (ABS (A - D)) ;
         F = BRUI 'BLAN' 'UNIF' 1. 1. S1 3 ; G = BRUI 'BLAN' 'UNIF' 1. 1. S1 3 ; W = MAXI (ABS (F - G)) ;
         T = TYPE F ; N = NBNO (EXTR F 'MAIL') ; NA = EXTR F 'NATU' ;
         E = BRUI 'BLAN' 'EXPO' 0. 1. (PROG 0. 1. 2.) 'ROUG' 5 ; TE = TYPE E ; NE = DIME (EXTR E 'ORDO') ;
         XE = EXTR (EXTR E 'ABSC') 3 ; P = BRUI 'BLAN' 'POIS' 4 6 1 ; TP = TYPE P ; NP = DIME P ;
         H = BRUI 'BLAN' 'GAUSS' 0 1 3 ; K = 'BRUIT' 'BLAN' 'UNIF' 0. 1. (10 ** 2) ; NK = DIME K ;
         V = DIME (BRUI 'BLAN' 'UNIF' 0. 1. 0) ;"
    ));
    assert_eq!([r.real("X"), r.real("W"), r.real("XE")], [0.0, 0.0, 2.0]);
    assert!(r.real("Y") > 0.0 && r.real("Z") > 0.0);
    assert_eq!([r.int("N"), r.int("NE"), r.int("NP"), r.int("NK"), r.int("V")], [6, 3, 6, 100, 0]);
    let types = ["T", "NA", "TE", "TP"].map(|n| r.word(n));
    assert_eq!(types, ["CHPOINT", "DIFFUS", "EVOLUTIO", "LISTENTI"]);
    // The same from one run to the next.
    let first = || ok("A = EXTR (BRUI 'BLAN' 'UNIF' 0. 1. 1) 1 ;").real("A");
    assert_eq!(first(), first());
}

#[test]
fn brui_refuses_bad_parameters() {
    for (call, kind) in [
        ("'GAUS' 0. 1. 5", ErrorKind::Operand),
        ("'BLAN' 0. 1. 5", ErrorKind::Operand),
        ("'BLAN' 'ROSE' 0. 1. 5", ErrorKind::Operand),
        ("'BLAN' 'GAUSSBOGUS' 0. 1. 5", ErrorKind::Operand),
        ("'BLAN' 'GAUS' 0. 0. 5", ErrorKind::Value),
        ("'BLAN' 'GAUS' 0. -1. 5", ErrorKind::Value),
        ("'BLAN' 'UNIF' 0. -1. 5", ErrorKind::Value),
        ("'BLAN' 'GAUS' 0. 1.", ErrorKind::Operand),
        ("'BLAN' 'GAUS' 0. 1. -5", ErrorKind::Value),
        ("'BLAN' 'GAUS' 0. 1. 5 -1", ErrorKind::Value),
        ("'BLAN' 'GAUS' 0. 1. 9000000000", ErrorKind::Value),
        ("'BLAN' 'UNIF' 1.7E308 1.7E308 100", ErrorKind::Value),
        ("'BLAN' 'POIS' -1 5", ErrorKind::Value),
        ("'BLAN' 'POIS' 1000000000 5000", ErrorKind::Value),
        ("'BLAN' 'POIS' 5", ErrorKind::Operand),
        ("'BLAN' 'GAUS' 0. 1. (VIDE 'MCHAML')", ErrorKind::Unsupported),
    ] {
        fails(&format!("A = BRUI {call} ;"), kind);
    }
    for call in ["'GAUS' 1.E400 1. 5", "'GAUS' 0. 1.E400 5"] {
        let (r, _) = listing(&format!("A = BRUI 'BLAN' {call} ;"));
        assert!(r.error.is_some_and(|e| !crashed(&e)), "{call}");
    }
}

// ---- NOMC and PROG

#[test]
fn nomc_with_one_name() {
    let r = ok(&format!(
        "{SQUARE} C = COOR 1 S1 ; A = EXTR (NOMC 'T' C) 'COMP' ; B = EXTR (NOMC C 'T') 'COMP' ;
         D = EXTR (NOMC 'T' C 'NATU' 'DISCRET') 'NATU' ; E = EXTR (NOMC 'T' (BRUI 'BLAN' 'UNIF' 0. 1. S1)) 'COMP' ;
         F = NOMC 'T' ('BRUIT' 'BLAN' 'GAUSS' 0. 1. S1) 'NATURE' 'DIFFUS' ;
         MO = MODE S1 'MECANIQUE' ; G = NOMC 'T' (CHAN 'CHAM' C MO 'NOEUD') ; H = EXIS G 'T' ;
         I = VIDE (NOMC 'T' (VIDE 'CHPOINT')) ;
         A1 = EXTR A 1 ; B1 = EXTR B 1 ; E1 = EXTR E 1 ;"
    ));
    assert_eq!(["A1", "B1", "D", "E1"].map(|n| r.word(n)), ["T", "T", "DISCRET", "T"]);
    assert!(r.logical("H") && r.logical("I"));
    let two = format!("{PLATE} A = NOMC 'T' U ;");
    fails(&two, ErrorKind::Operand);
}

fn list_of(source: &str) -> Vec<f64> {
    let n = ok(&format!("L = {source} ; N = DIME L ;")).int("N");
    let items: String = (1..=n).map(|i| format!("X{i} = EXTR L {i} ; ")).collect();
    let r = ok(&format!("L = {source} ; {items}"));
    (1..=n).map(|i| r.real(&format!("X{i}"))).collect()
}

#[test]
fn prog_repeats_and_steps() {
    for (source, expected) in [
        ("PROG 4 * 3.", vec![3.0; 4]),
        ("'PROG' 3 '*' 1.", vec![1.0; 3]),
        ("PROG 0. 2 '*' 1. 5.", vec![0.0, 1.0, 1.0, 5.0]),
        ("PROG 1. PAS 1. GEOM 2. 8.", vec![1.0, 2.0, 4.0, 8.0]),
        ("PROG 1. PAS 1. 'GEOM' 2. NPAS 3", vec![1.0, 2.0, 4.0, 8.0]),
        // The first step grows from 1 to 9 / 7.
        ("PROG 1. PAS 1. GEOM 2. 10.", vec![1.0, 1.0 + 9.0 / 7.0, 1.0 + 27.0 / 7.0, 10.0]),
        ("PROG 0. PAS -4. GEOM 0.5 -7. 1.", vec![0.0, -4.0, -6.0, -7.0, 1.0]),
        ("PROG 0. PAS 1. GEOM 1. 2 * 3.", vec![0.0, 1.0, 2.0, 3.0, 3.0]),
        // A step the wrong way, too long or null.
        ("PROG 0. PAS -1. GEOM 2. 3.", vec![0.0, 3.0]),
        ("PROG 0. PAS 5. GEOM 2. 3.", vec![0.0, 3.0]),
        ("PROG 0. PAS 0. GEOM 2. 3.", vec![0.0, 3.0]),
        ("PROG 1. PAS 2. GEOM 3. NPAS 0", vec![1.0]),
    ] {
        let got = list_of(source);
        assert!(
            got.len() == expected.len() && got.iter().zip(&expected).all(|(a, b)| (a - b).abs() < 1e-12),
            "{source}: {got:?} instead of {expected:?}"
        );
    }
    fails("L = PROG 1. PAS 1. GEOM 0. 8. ;", ErrorKind::Value);
    fails("L = PROG 1. PAS 1. GEOM -2. NPAS 3 ;", ErrorKind::Value);
    fails("L = PROG 1. PAS 1. GEOM 1.E10 NPAS 100 ;", ErrorKind::Value);
    // Steps that never get there: the limit itself, beyond it, and slowly.
    fails("L = PROG 0. PAS 1. GEOM 0.5 2. ;", ErrorKind::Value);
    fails("L = PROG 0. PAS 1. GEOM 0.5 3. ;", ErrorKind::Value);
    // Rounded sums do make these limits.
    for steps in ["PAS 0.875 GEOM 0.125", "PAS 0.5 GEOM 0.5", "PAS 0.2 GEOM 0.8", "PAS 0.9 GEOM 0.1"] {
        fails(&format!("A = DIME (PROG 0. {steps} 1.) ;"), ErrorKind::Value);
    }
    let r =
        ok("A = DIME (PROG 0. PAS 1. GEOM 0.1 1.1111111111) ; B = DIME (PROG 0. PAS 1. GEOM 0.1 NPAS 11) ;");
    assert_eq!((r.int("A"), r.int("B")), (12, 12));
    fails("L = PROG 0. PAS 1. GEOM 0.999999999 2.E9 ;", ErrorKind::Value);
    // Overflows.
    for source in [
        "PROG 0. PAS 1.E-300 GEOM 2. 1.E300",
        "PROG -1.E308 PAS 1.E308 GEOM 1. 1.E308",
        "PROG 0. PAS 1.E308 GEOM 2. NPAS 3",
    ] {
        fails(&format!("L = {source} ;"), ErrorKind::Value);
    }
    fails("L = PROG 1. PAS 1. GEOM ;", ErrorKind::Operand);
    fails("L = PROG 1. PAS 1. GEOM 2. ;", ErrorKind::Operand);
    fails("L = LECT 1 PAS 1 GEOM 2 8 ;", ErrorKind::Operand);
    fails("L = PROG 'A' '*' 2. ;", ErrorKind::Operand);
    // Among words, the sign is a word like another.
    let r = ok("L = MOTS 'A' '*' 'B' ; N = DIME L ; M = DIME (MOTS 2 * 'A') ;");
    assert_eq!((r.int("N"), r.int("M")), (3, 2));
}

#[test]
fn prog_shrinking_steps_are_all_there() {
    for (start, step, ratio, end, count) in [
        ("0.", "1.", "0.1", "1.1111111111", 11),
        ("0.", "1.", "0.1", "1.11111111111111", 15),
        ("5.", "-2.", "0.5", "1.00390625", 10),
        // The first step alone gets there.
        ("0.", "1.", "1.E-20", "1.", 1),
    ] {
        let to_end = list_of(&format!("PROG {start} PAS {step} GEOM {ratio} {end}"));
        let counted = list_of(&format!("PROG {start} PAS {step} GEOM {ratio} NPAS {count}"));
        assert_eq!(to_end.len(), count + 1, "{end}: {to_end:?}");
        assert!(to_end.iter().zip(&counted).all(|(a, b)| (a - b).abs() < 1e-14), "{to_end:?} {counted:?}");
    }
}

#[test]
fn prog_functions() {
    let table = "T = TABL ; T . 3 = 30. ; T . 1 = 10 ; T . 'X' = 5. ; T . 0.5 = 7. ;";
    for (source, expected) in [
        ("PROG 'LINE' 'A' 2. 'B' 1. (PROG 0. 1. 2.)", vec![1.0, 3.0, 5.0]),
        ("PROG 'LINE' PROG 0. PAS 1. 2.", vec![0.0, 1.0, 2.0]),
        ("PROG 'EXPO' 'B' 1. (PROG 0. 1.)", vec![E, E * E]),
        ("PROG 'EXPO' (PROG)", vec![]),
        ("PROG 'LOGA' 'A' 2. (PROG 0.5)", vec![0.0]),
        ("PROG 'LOGA' PROG 2 * 1.", vec![0.0, 0.0]),
        ("PROG 1. 'LOGA' 100. 'NPAS' 2", vec![1.0, 10.0, 100.0]),
        ("PROG 'SINU' 1. 'PHAS' 90. 'AMPL' 2. PROG 0. 0.5", vec![2.0, -2.0]),
    ] {
        let got = list_of(source);
        assert!(
            got.len() == expected.len() && got.iter().zip(&expected).all(|(a, b)| (a - b).abs() < 1e-9),
            "{source}: {got:?}"
        );
    }
    let r = ok(&format!("{table} L = PROG 'TABL' T ; N = DIME L ; A = EXTR L 1 ; B = EXTR L 2 ;"));
    assert_eq!((r.int("N"), r.real("A"), r.real("B")), (2, 10.0, 30.0));
    fails("T = TABL ; T . 1 = 'X' ; L = PROG 'TABL' T ;", ErrorKind::Operand);
    fails("L = PROG 'LOGA' (PROG 0.) ;", ErrorKind::Value);
    fails("L = PROG 'LOGA' (PROG -1.) ;", ErrorKind::Value);
    fails("L = PROG 'EXPO' (PROG 1000.) ;", ErrorKind::Value);
    fails("L = PROG 'LINE' 3. (PROG 1000.) ;", ErrorKind::Operand);
}

// ---- Across waves

#[test]
fn vide_listchpo_is_a_list_to_start_from() {
    let r = ok(&format!(
        "{SQUARE} L = VIDE 'LISTCHPO' ; N0 = DIME L ; L = L ET (SUIT (COOR 1 S1)) ; N1 = DIME L ;
         E = VIDE L ; F = VIDE (SUIT) ;"
    ));
    assert_eq!((r.int("N0"), r.int("N1")), (0, 1));
    assert_eq!((r.logical("E"), r.logical("F")), (false, true));
    fails("L = VIDE 'LISTCHPO'/'X' ;", ErrorKind::Value);
}

/// A node that only a `LISTCHPO` holds is in use.
#[test]
fn tass_keeps_the_nodes_of_a_listchpo() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 1. 0. ; B = 2. 0. ; L = SUIT (MANU 'CHPO' B 1 'UX' 1.) ;
                A = 0 ; B = 0 ; OLD = TASS ; N = NBNO OLD ;");
    assert_eq!(r.int("N"), 1);
}
