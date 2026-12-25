//! `DIAG 'VALP'`, `POD`, the `OPTI` file options and `CONFIGUR`.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::ErrorKind;

const SPRINGS: &str = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ;
    K = (RIGI 'UX' 3. A) ET (RIGI 'UX' -2. B) ;";

fn folder(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("gibiane-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn diag_solves_the_eigenvalue_problem() {
    let r = ok(&format!(
        "{SPRINGS} T = DIAG 'VALP' K ; L = T . VALEURS_PROPRES ;
         L1 = EXTR L 1 ; L2 = EXTR L 2 ; N = T . NB_NEGATIVES ;
         X = EXTR (T . VECTEURS_PROPRES . 1) 'UX' B ;
         F = DIAG K ; D = EXTR F 'UX' B ;"
    ));
    assert_eq!((r.real("L1"), r.real("L2"), r.real("D"), r.real("X")), (-2.0, 3.0, -2.0, 1.0));
    assert_eq!(r.int("N"), 1);
    fails(&format!("{SPRINGS} T = DIAG 'VALP' (K ET (BLOQ UX A)) ;"), ErrorKind::Unsupported);
    fails(&format!("{SPRINGS} T = DIAG 'VALP' A ;"), ErrorKind::Operand);
}

#[test]
fn pod_of_tables_and_its_refusals() {
    // A table indexed from 0, as the results of a time integration are.
    let r = ok("X = TABL ; X . 0 = PROG 3. 4. ; X . 1 = PROG 6. 8. ;
        P = POD X ; R = P . RANG ; S = EXTR (P . VALEURS_SINGULIERES) 1 ;
        M = P . MODES . 1 ; M1 = EXTR M 1 ; C = EXTR (P . COEFFICIENTS . 1) 2 ;");
    assert_eq!(r.int("R"), 1);
    close(r.real("S"), 125.0f64.sqrt(), 1e-14);
    close(r.real("M1"), 0.6, 1e-14);
    close(r.real("C"), 10.0, 1e-14);
    for (program, kind) in [
        ("X = TABL ; P = POD X ;", ErrorKind::Value),
        ("X = TABL ; X . 1 = PROG 0. 0. ; P = POD X ;", ErrorKind::Value),
        ("X = TABL ; X . 1 = PROG 1. ; X . 2 = 3 ; P = POD X ;", ErrorKind::Operand),
        ("X = TABL ; X . 1 = PROG 1. ; P = POD X 'ENER' 1.5 ;", ErrorKind::Value),
        ("X = TABL ; X . 1 = PROG 1. ; P = POD X 'NBMO' 1 'ENER' 1. ;", ErrorKind::Operand),
        // A metric that does not cover the unknowns, or is not definite.
        (
            "OPTI DIME 2 ; A = 0. 0. ; X = TABL ; X . 1 = MANU CHPO A 1 'UY' 1. ;
             P = POD X (RIGI 'UX' 1. A) ;",
            ErrorKind::Value,
        ),
        (
            "OPTI DIME 2 ; A = 0. 0. ; X = TABL ; X . 1 = MANU CHPO A 1 'UX' 1. ;
             P = POD X (RIGI 'UX' -1. A) ;",
            ErrorKind::Value,
        ),
    ] {
        fails(program, kind);
    }
}

#[test]
fn file_options_name_the_files() {
    let dir = folder("opti");
    let base = dir.display();
    // A name that only looks like the word FORMAT is a file.
    let r = ok(&format!(
        "OPTI SAUV '{base}/format.sauv' ; N = 4 ; SAUV N ; OUBL N ; OPTI REST '{base}/format.sauv' ; REST ;
         OPTI SORT EXCE '{base}/out' ; SORT (PROG 1. 2.) ; OPTI LECT '{base}/out.csv' ; T = LIRE CSV ;
         V = EXTR (T . L1) 2 ; W = VALE SORT ;
         OPTI SORT FORMAT '{base}/plain' ; F = VALE SORT ;"
    ));
    assert_eq!((r.int("N"), r.real("V")), (4, 2.0));
    assert!(r.word("W").ends_with("/out") && r.word("F").ends_with("/plain"));
    fails(&format!("OPTI REST '{base}/absent' ; REST ;"), ErrorKind::Value);
    fails("OPTI SAUV '  ' ;", ErrorKind::Value);
    // Saving on a directory fails without a panic.
    fails(&format!("OPTI SAUV '{base}' ; N = 1 ; SAUV N ;"), ErrorKind::Value);
    let (report, _) =
        listing("OPTI DIME 2 ELEM SEG2 ; OPTI FTRA 'x.ps' ; L = DROI 1 (0. 0.) (1. 0.) ; TRAC L ;");
    assert!(report.error.is_none() && report.warnings.iter().any(|w| w.contains("OPTI TRAC")));
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn configur_is_a_snapshot_of_the_options() {
    let dir = folder("conf");
    let file = dir.join("c.sauv");
    let file = file.display();
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT DENS 0.5 COUL ROUG ACQU 'a.txt' TRAC PSC ;
         C = OPTI CONF ; Y = TYPE C ; T = TABL ; T . 1 = C ;
         OPTI SAUV '{file}' ; SAUV T ;
         OPTI DIME 3 ELEM CUB8 DENS 2. ACQU 'b.txt' TRAC X ; OUBL T ; OUBL C ;
         OPTI REST '{file}' ; REST ; OPTI CONF (T . 1) ;
         D = VALE DIME ; E = VALE ELEM ; M = VALE MODE ; N = VALE DENS ; A = VALE ACQU ;
         P = VALE TRAC ; S = VALE SAUV ;"
    ));
    assert_eq!((r.word("Y"), r.int("D"), r.word("E")), ("CONFIGUR", 2, "QUA4"));
    assert_eq!((r.word("M"), r.real("N"), r.word("A")), ("PLANCONT", 0.5, "a.txt"));
    // The snapshot came before `OPTI SAUV`.
    assert_eq!((r.word("P"), r.word("S")), ("PSC", ""));
    std::fs::remove_dir_all(dir).unwrap();
}

/// A file written by the previous format version is still read.
#[test]
fn first_version_archives_are_still_read() {
    let dir = folder("legacy");
    let file = dir.join("old.sauv");
    // One object: N, the integer 3.
    std::fs::write(&file, "GIBIANE-SAUV-1\n0 \n1\ns4e I 3 \n").unwrap();
    let r = ok(&format!("OPTI REST '{}' ; REST ;", file.display()));
    assert_eq!(r.int("N"), 3);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn weighted_pod_stays_orthonormal_on_nearly_dependent_snapshots() {
    // A bar with springs `a` at A and `b` at B: a well conditioned metric, then
    // an ill conditioned one.
    for (a, b) in [(2.0, 1.0), (1e4, 0.0)] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
             MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 1. SECT 1. ;
             K = (RIGI MO MA) ET (RIGI 'UX' {a:?} A) ET (RIGI 'UX' {b:?} B) ;
             X = TABL ; X . 2 = (MANU CHPO A 1 UX 1.) + (MANU CHPO B 1 UX 1.) ;
             X . 1 = (MANU CHPO A 1 UX 1.) + (MANU CHPO B 1 UX 1.000000000001) ;
             P = POD X K ; R = P . RANG ;
             UA = EXTR (P . MODES . 1) 'UX' A ; UB = EXTR (P . MODES . 1) 'UX' B ;
             VA = EXTR (P . MODES . 2) 'UX' A ; VB = EXTR (P . MODES . 2) 'UX' B ;"
        ));
        assert_eq!(r.int("R"), 2);
        let (u, v) = ([r.real("UA"), r.real("UB")], [r.real("VA"), r.real("VB")]);
        // The bar is written apart, so that the spring does not absorb it.
        let dot =
            |x: [f64; 2], y: [f64; 2]| a * x[0] * y[0] + b * x[1] * y[1] + (x[1] - x[0]) * (y[1] - y[0]);
        close(dot(u, u), 1.0, 1e-12);
        close(dot(v, v), 1.0, 1e-12);
        assert!(dot(u, v).abs() < 1e-12, "{a} {b}: {}", dot(u, v));
    }
}

#[test]
fn diag_refuses_damping_hidden_beside_a_large_stiffness() {
    // The damping on the same unknown as the stiffness, then on another one.
    for node in ["A", "B"] {
        fails(
            &format!(
                "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ;
                 K = (IMPE (RIGI UX 1.E12 A) RAIDEUR)
                     ET (IMPE (AMOR 1. (RIGI UX 1. {node})) 1. AMORTISSEMENT) ;
                 T = DIAG 'VALP' K ;"
            ),
            ErrorKind::Value,
        );
    }
}

#[test]
fn pod_energy_shares_over_the_whole_float_range() {
    for scale in ["1.E-200", "1.", "1.E200"] {
        let r = ok(&format!(
            "X = TABL ; X . 1 = PROG {scale} 0. ; X . 2 = PROG 0. {scale} ; P = POD X ;
             E1 = EXTR (P . ENERGIE) 1 ; E2 = EXTR (P . ENERGIE_CUMULEE) 2 ;
             S = (EXTR (P . VALEURS_SINGULIERES) 1) / {scale} ;"
        ));
        close(r.real("E1"), 0.5, 1e-15);
        close(r.real("E2"), 1.0, 1e-15);
        close(r.real("S"), 1.0, 1e-15);
    }
    // Squares out of range are absent, not zero or infinite.
    fails("X = TABL ; X . 1 = PROG 1.E200 ; P = POD X ; E = P . ENERGIE_TOTALE ;", ErrorKind::Value);
}

#[test]
fn pod_ener_one_keeps_every_nonzero_mode() {
    let r = ok("X = TABL ; X . 1 = PROG 1. 0. ; X . 2 = PROG 0. 1.E-7 ;
        P = POD X 'ENER' 1. ; N = P . NOMBRE_MODES ;
        Q = POD X 'ENER' 0.999999999999999 ; M = Q . NOMBRE_MODES ;
        S = POD X 'ENER' 0.999 ; L = S . NOMBRE_MODES ;");
    assert_eq!((r.int("N"), r.int("M"), r.int("L")), (2, 2, 1));
}

#[test]
fn weighted_pod_refuses_singular_values_and_coefficients_out_of_range() {
    let pod = |k: &str, snapshots: &str| {
        format!(
            "OPTI DIME 2 ; A = 0. 0. ; K = RIGI UX {k} A ; X = TABL ; {snapshots}
             P = POD X K ; S = EXTR (P . VALEURS_SINGULIERES) 1 ;
             C = EXTR (P . COEFFICIENTS . 1) 1 ;"
        )
    };
    let one = |x: &str| format!("X . 1 = MANU CHPO A 1 UX {x} ;");
    // sigma = 1e-340, then 1e340.
    fails(&pod("1.E-280", &one("1.E-200")), ErrorKind::Value);
    fails(&pod("1.E280", &one("1.E200")), ErrorKind::Value);
    // sigma = 1e-320 is a float, the second coefficient 1e-330 is not.
    let two = format!("{} X . 2 = MANU CHPO A 1 UX 1.E-190 ;", one("1.E-180"));
    fails(&pod("1.E-280", &two), ErrorKind::Value);
    let r = ok(&pod("1.E-200", &one("1.E-100")));
    close(r.real("S") / 1e-200, 1.0, 1e-14);
    close(r.real("C") / 1e-200, 1.0, 1e-14);
}

#[test]
fn pod_ener_budget_has_no_slack() {
    // The second mode holds 2.5e-15 of the energy, the budgets are 1e-15 and 1e-14.
    let r = ok("X = TABL ; X . 1 = PROG 1. 0. ; X . 2 = PROG 0. 5.E-8 ;
        P = POD X 'ENER' 0.999999999999999 ; N = P . NOMBRE_MODES ;
        Q = POD X 'ENER' 0.99999999999999 ; M = Q . NOMBRE_MODES ;");
    assert_eq!((r.int("N"), r.int("M")), (2, 1));
}

#[test]
fn pod_ener_counts_unrounded_shares_of_subnormal_singular_values() {
    // sigma = 7.5e-324 and 7e-324 are stored as 2 and 1 units of the smallest
    // float: taken from those, the first mode would hold 80 % instead of 53 %.
    let r = ok("OPTI DIME 2 ; A = 0. 0. ; B = 1. 0. ;
        K = (RIGI UX 1.E-280 A) ET (RIGI UX 1.E-280 B) ;
        X = TABL ;
        X . 1 = (MANU CHPO A 1 UX 7.5E-184) + (MANU CHPO B 1 UX 0.) ;
        X . 2 = (MANU CHPO A 1 UX 0.) + (MANU CHPO B 1 UX 7.E-184) ;
        P = POD X K 'ENER' 0.75 ; N = P . NOMBRE_MODES ;
        E1 = EXTR (P . ENERGIE) 1 ; C1 = EXTR (P . ENERGIE_CUMULEE) 1 ;
        C2 = EXTR (P . ENERGIE_CUMULEE) 2 ;
        Q = POD X K 'ENER' 0.5 ; M = Q . NOMBRE_MODES ;");
    assert_eq!((r.int("N"), r.int("M")), (2, 1));
    let share = 56.25 / 105.25;
    close(r.real("E1"), share, 1e-14);
    close(r.real("C1"), share, 1e-14);
    close(r.real("C2"), 1.0, 1e-15);
}

#[test]
fn a_change_of_drawing_device_changes_the_extension() {
    let dir = folder("trac");
    let base = dir.display();
    ok(&format!(
        "OPTI DIME 2 ELEM SEG2 ; L = DROI 1 (0. 0.) (1. 0.) ;
         OPTI TRAC '{base}/a.svg' ; TRAC L ; OPTI TRAC 'PSC' ; TRAC L ; OPTI TRAC 'SVG' ; TRAC L ;
         OPTI TRAC 'PSC' FTRA '{base}/b.SVG' ; TRAC L ;"
    ));
    for (name, start) in [("a.svg", "<"), ("a_2.ps", "%!"), ("a_3.svg", "<"), ("b.ps", "%!")] {
        let text = std::fs::read_to_string(dir.join(name)).unwrap();
        assert!(text.starts_with(start), "{name}");
    }
    assert!(!dir.join("a_2.svg").exists() && !dir.join("b.SVG").exists());
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn tampered_configur_archives_are_refused() {
    let dir = folder("tamper");
    let file = dir.join("c.sauv");
    let path = file.display();
    let save = format!(
        "OPTI DIME 2 DENS 0.5 ; C = OPTI CONF ; T = TABL ; T . 1 = C ; OPTI SAUV '{path}' ; SAUV T ;"
    );
    ok(&save);
    let good = std::fs::read_to_string(&file).unwrap();
    // Tag, dimension, element (absent), mode, echo, density.
    let fields = " CG 2 0 2 0 5e-1 ";
    assert!(good.contains(fields), "{good}");
    let read = format!("OPTI REST '{path}' ; REST ;");
    ok(&read);
    for bad in [
        " CG 2 0 2 0 -5e-1 ",
        " CG 2 0 2 0 NaN ",
        " CG 2 0 2 0 inf ",
        " CG 4 0 2 0 5e-1 ",
        " CG 3 0 2 0 5e-1 ",
        " CG 2 1 99 2 0 5e-1 ",
        " CG 2 0 99 0 5e-1 ",
    ] {
        std::fs::write(&file, good.replace(fields, bad)).unwrap();
        fails(&read, ErrorKind::Value);
    }
    // A snapshot taken before `OPTI DIME` is valid.
    ok(&format!("C = OPTI CONF ; T = TABL ; T . 1 = C ; OPTI SAUV '{path}' ; SAUV T ;"));
    ok(&read);
    std::fs::remove_dir_all(dir).unwrap();
}

/// `CONFIGUR` and follower loads once shared the tag `CF`.
#[test]
fn configur_saved_under_the_tag_of_follower_loads_is_still_read() {
    let dir = folder("cf");
    let file = dir.join("c.sauv");
    let path = file.display();
    let read = format!("OPTI REST '{path}' ; REST ;");
    // As written by 07f789b: a snapshot alone, then the same one in a table.
    let options = "CF 2 1 5 1 1 2.5e-1 s44454641 0 0 0 0 1 s706173742e73617576 0 0 0 0";
    let legacy = format!("GIBIANE-SAUV-2\n0 \n2\ns43 {options} s54 T 1 I 1 {options} \n");
    std::fs::write(&file, &legacy).unwrap();
    let check = format!(
        "{read} Y = TYPE C ; OPTI DIME 3 DENS 2. ; OPTI CONF (T . 1) ; D = VALE DIME ; N = VALE DENS ;"
    );
    let r = ok(&check);
    assert_eq!((r.word("Y"), r.int("D"), r.real("N")), ("CONFIGUR", 2, 0.25));

    // A snapshot under either tag beside a follower load.
    let load =
        "CF 1 s50535549 1 s 1 s50 3 0 2e5 1 2e5 2 2e5 1 s s 2 0e0 1e0 2 0e0 1e0 1 1 1 s44454641 4 0 2 2 1 0";
    let nodes = "3 0e0 0e0 0e0 2.5e-1 1e0 0e0 0e0 2.5e-1 5e-1 0e0 0e0 5e-1";
    for tag in ["CF", "CG"] {
        let snapshot = options.replacen("CF", tag, 1);
        std::fs::write(&file, format!("GIBIANE-SAUV-2\n{nodes} \n2\ns43 {snapshot} s46 {load} \n")).unwrap();
        let r = ok(&format!(
            "{read} Y = TYPE C ; Z = TYPE F ; OPTI CONF C ; N = VALE DENS ; OPTI SAUV '{path}' ; SAUV C F ;"
        ));
        assert_eq!((r.word("Y"), r.word("Z"), r.real("N")), ("CONFIGUR", "CHARGEME", 0.25));
        let again = std::fs::read_to_string(&file).unwrap();
        assert!(again.contains(" CG 2 ") && again.contains(load), "{again}");
    }

    for bad in [
        legacy.replacen("2.5e-1", "-2.5e-1", 1),
        // More zones than the follower mesh holds, then a load name that is not a word.
        format!(
            "GIBIANE-SAUV-2\n{nodes} \n1\ns46 {} \n",
            load.replacen("1 1 1 s44454641", "1 2 1 s44454641", 1)
        ),
        format!("GIBIANE-SAUV-2\n{nodes} \n1\ns46 {} \n", load.replacen("s50535549", "PSUI", 1)),
    ] {
        std::fs::write(&file, bad).unwrap();
        fails(&read, ErrorKind::Value);
    }
    std::fs::remove_dir_all(dir).unwrap();
}
