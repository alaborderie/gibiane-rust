//! The forms of `TEMPS`. No duration is asserted: it depends on the machine.
mod common;
use common::{Scalars, fails, listing, ok};
use gibiane_core::ErrorKind;

#[test]
fn noec_gives_the_times_and_the_calls_of_each_operator() {
    let report = ok("X = 1 + 2 ; TEMPS 'ZERO' ; Y = 1 + 2 ; Y = Y + 3 ; T = TEMPS 'NOEC' ;
         N = T . 'OPERATEURS' . '+' . 'APPE' ; H = T . 'OPERATEURS' . '+' . 'HORL' ;
         D = T . 'DEPART' . 'HORL' ; A = T . 'APPEL' . 'HORL' ;
         C = (T . 'DEPART' . 'CPU') >EG (T . 'APPEL' . 'CPU') ; O = D >EG A ; K = TYPE T ;");
    assert_eq!(report.int("N"), 2);
    assert!(report.real("H") >= 0.0);
    assert!(report.int("A") >= 0);
    assert!(report.logical("C") && report.logical("O"));
    assert_eq!(report.word("K"), "TABLE");
}

#[test]
fn zero_empties_the_operator_counts() {
    let report = ok("X = 1 + 2 ; TEMPS 'ZERO' ; T = TEMPS 'NOEC' ; B = EXIS (T . 'OPERATEURS') '+' ;");
    assert!(!report.logical("B"));
}

#[test]
fn the_call_time_restarts_at_each_call_and_the_start_time_does_not() {
    let report = ok("REPE B 100000 ; X = &B ; FIN B ; TEMPS 'ZERO' ; T = TEMPS 'NOEC' ;
         D = T . 'DEPART' . 'HORL' ; A = T . 'APPEL' . 'HORL' ;");
    assert!(report.int("D") >= report.int("A"));
}

#[test]
fn the_start_time_is_never_below_the_call_time() {
    // `run` starts fresh timers: the first call measures both from the start.
    let report = ok("T = TEMPS 'NOEC' ; K = 0 ; L = 0 ;
         SI ((T . 'DEPART' . 'HORL') NEG (T . 'APPEL' . 'HORL')) ; K = K + 1 ; FINS ;
         SI ((T . 'DEPART' . 'CPU') NEG (T . 'APPEL' . 'CPU')) ; K = K + 1 ; FINS ;
         REPE B 20000 ; T = TEMPS 'NOEC' ;
            SI ((T . 'DEPART' . 'HORL') < (T . 'APPEL' . 'HORL')) ; L = L + 1 ; FINS ;
            SI ((T . 'DEPART' . 'CPU') < (T . 'APPEL' . 'CPU')) ; L = L + 1 ; FINS ;
         FIN B ;
         REPE C 20000 ; TEMPS 'ZERO' ; T = TEMPS 'NOEC' ;
            SI ((T . 'DEPART' . 'HORL') NEG (T . 'APPEL' . 'HORL')) ; K = K + 1 ; FINS ;
            SI ((T . 'DEPART' . 'CPU') NEG (T . 'APPEL' . 'CPU')) ; K = K + 1 ; FINS ;
         FIN C ;");
    assert_eq!(report.int("K"), 0, "DEPART differs from APPEL on a first call");
    assert_eq!(report.int("L"), 0, "DEPART below APPEL");
}

#[test]
fn impr_prints_the_columns_asked_for() {
    for (program, header) in [
        ("TEMPS 'IMPR' ;", vec!["OPERATEUR", "APPELS", "HORLOGE(ms)"]),
        ("TEMPS 'IMPR' 'APPE' ;", vec!["OPERATEUR", "APPELS"]),
        ("TEMPS IMPR HORL ;", vec!["OPERATEUR", "HORLOGE(ms)"]),
    ] {
        let (report, lines) = listing(&format!("X = 1 + 2 ; {program}"));
        assert!(report.error.is_none(), "{:?}", report.error);
        assert_eq!(lines[0].split_whitespace().collect::<Vec<_>>(), header, "{program}");
        assert!(lines.iter().any(|l| l.trim_start().starts_with('+')), "{lines:?}");
    }
}

#[test]
fn impr_sorts_by_the_number_of_calls() {
    let (_, lines) = listing("X = 1 + 2 + 3 + 4 ; Y = 2 * 3 ; TEMPS 'IMPR' 'APPE' ;");
    let names: Vec<&str> = lines[1..].iter().filter_map(|l| l.split_whitespace().next()).collect();
    let at = |name| names.iter().position(|n| *n == name).unwrap();
    assert!(at("*") < at("+"), "{lines:?}");
}

#[test]
fn an_infix_operator_after_the_call_is_not_an_option() {
    let report = ok("A = TEMPS 'CPU' >EG 0 ; B = TEMPS 'HORL' > 1700000000 ;");
    assert!(report.logical("A") && report.logical("B"));
}

#[test]
fn unsupported_forms_are_refused() {
    for form in [
        "'PLAC'",
        "'PLACE'",
        "'SGAC'",
        "'SGAC' 'IMPR'",
        "'ELAP'",
        "'BIDON'",
        "'CPU' 'HORL'",
        "'ZERO' 'IMPR'",
        "'NOEC' 'CPU'",
        "'IMPR' 'CPU'",
        "'IMPR' 'PROC'",
        "'IMPR' 'BOUC'",
        "'IMPR' 'MAXI'",
        "'IMPR' 'SOMM'",
        "'IMPR' 'EFFI'",
        "'IMPR' 'HORL' 'APPE'",
    ] {
        let e = fails(&format!("TEMPS {form} ;"), ErrorKind::Unsupported);
        assert_eq!(e.operator.as_deref(), Some("TEMP"), "{form}: {e}");
    }
}
