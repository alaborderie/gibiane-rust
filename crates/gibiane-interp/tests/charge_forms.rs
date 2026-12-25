//! The forms of `CHAR` of the notice, `LIBRE`/`LIE`, and what is refused.

mod common;

use common::{Scalars, close, fails, ok};
use gibiane_core::ErrorKind;

const BAR: &str = "OPTI DIME 2 MODE PLAN CONT ELEM SEG2 ; O = 0. 0. ; P = 1. 0. ; L = DROI 1 O P ;
    MO = MODE L MECANIQUE ELASTIQUE BARR ; TAB = TABL ; TAB.MODELE = MO ;
    TAB.CARACTERISTIQUES = MATE MO YOUN 1.E6 NU 0. SECT 1. ; CO = BLOQ DEPL O ; CP = BLOQ UY P ;
    TAB.BLOCAGES_MECANIQUES = CO ET CP ; TAB.PRECISION = 1.E-11 ; TAB.TEMPS_CALCULES = PROG 0.5 1. ;
    F = FORC FX 1.E5 P ; EV = EVOL MANU (PROG 0. 1.) (PROG 0. 1.) ;";
const END: &str = "PASAPAS TAB ; U = EXTR (TAB.DEPLACEMENTS. 2) UX P ;";
const AT: &str = "A = EXTR (TIRE C 0.) FX P ; B = EXTR (TIRE C 0.5) FX P ; D = EXTR (TIRE C 1.5) FX P ;
    E = EXTR (TIRE C 3.) FX P ;";

/// On the nodes of the structure, `LIBRE` and `LIE` are the nodal load itself
/// in small displacements.
#[test]
fn libre_and_lie_on_the_structure() {
    let run = |large: &str, word: &str| {
        ok(&format!("{BAR} {large} TAB.CHARGEMENT = CHAR 'MECA' F EV {word} ; {END}")).real("U")
    };
    for large in ["", "TAB.GRANDS_DEPLACEMENTS = FAUX ;", "TAB.GRANDS_DEPLACEMENTS = VRAI ;"] {
        let lie = run(large, "");
        assert!(lie > 0.05, "{lie}");
        close(run(large, "'LIE '"), lie, 1e-12);
        if !large.contains("VRAI") {
            close(run(large, "'LIBRE'"), lie, 1e-12);
        }
    }
}

/// In large displacements a `LIBRE` load would have to be projected onto the
/// deformed structure: refused, alone or among tied loads.
#[test]
fn a_libre_load_in_large_displacements_is_refused() {
    for loads in ["CHAR 'MECA' F EV 'LIBRE'", "(CHAR 'MECA' F EV) ET (CHAR 'MECA' F EV 'LIBRE')"] {
        let e = fails(
            &format!("{BAR} TAB.GRANDS_DEPLACEMENTS = VRAI ; TAB.CHARGEMENT = {loads} ; {END}"),
            ErrorKind::Unsupported,
        );
        assert!(e.message.contains("LIBRE avec GRANDS_DEPLACEMENTS NON DISPONIBLE"), "{e}");
    }
}

#[test]
fn a_libre_load_off_the_structure_is_refused_even_after_a_restart() {
    let path = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("libre.sauv");
    let path = path.to_str().unwrap();
    let off = "Q = 2. 0. ; G = FORC FX 1. Q ; C = CHAR 'MECA' G EV 'LIBRE' ;";
    let e = fails(&format!("{BAR} {off} TAB.CHARGEMENT = C ; {END}"), ErrorKind::Unsupported);
    assert!(e.message.contains("LIBRE"), "{e}");
    ok(&format!("{BAR} {off} TAB.CHARGEMENT = C ; OPTI SAUV '{path}' ; SAUV TAB ;"));
    let e = fails(&format!("OPTI REST '{path}' ; REST ; PASAPAS TAB ;"), ErrorKind::Unsupported);
    assert!(e.message.contains("LIBRE"), "{e}");
    ok(&format!("{BAR} TAB.CHARGEMENT = CHAR 'MECA' F EV 'LIBRE' ; OPTI SAUV '{path}' ; SAUV TAB ;"));
    ok(&format!("OPTI REST '{path}' ; REST ; PASAPAS TAB ;"));
}

/// Fields 1, 3 and 2 times `F` at 0, 1 and 2: linear in between, constant after.
#[test]
fn tables_and_lists_give_a_series_of_fields() {
    let fields = "F1 = F ; F2 = 3. * F ; F3 = 2. * F ;";
    let tables = "T = TABL ; T.0 = 0. ; T.1 = 1. ; T.2 = 2. ; V = TABL ; V.0 = F1 ; V.1 = F2 ; V.2 = F3 ;";
    let lists = "LT = PROG 0. 1. 2. ; LF = SUIT F1 F2 F3 ;";
    for (made, call) in
        [(tables, "CHAR 'MECA' T V"), (tables, "CHAR 'MECA' V T"), (lists, "CHAR 'MECA' LT LF")]
    {
        let r = ok(&format!("{BAR} {fields} {made} C = {call} ; {AT}"));
        for (name, value) in [("A", 1e5), ("B", 2e5), ("D", 2.5e5), ("E", 2e5)] {
            close(r.real(name), value, 1e-12);
        }
    }
}

#[test]
fn undocumented_and_unsupported_forms_are_refused() {
    use ErrorKind::{Operand, Unsupported, Value};
    let cases = [
        // Optional in the notice, still required here.
        ("C = CHAR 'MECA' F ;", Operand, "EVOLUTIO"),
        ("C = CHAR 'MECA' F EV 'TRAN' (1. 0.) EV ;", Unsupported, "TRAN"),
        ("C = CHAR 'MECA' F EV 'ROTA' P EV ;", Unsupported, "ROTA"),
        ("C = CHAR 'MECA' F EV 'TRAJ' F ;", Unsupported, "TRAJ"),
        ("C = CHAR 'MODE' F EV ;", Unsupported, "MODE"),
        ("C = CHAR 'MECA' (MATE MO YOUN 1.) EV ;", Unsupported, "MCHAML"),
        ("C = CHAR 'PSUI' 1. L EV 'LIBRE' ;", Operand, "PSUI"),
        (
            "T = TABL ; T.0 = 0. ; T.2 = 1. ; V = TABL ; V.0 = F ; V.1 = F ; C = CHAR 'MECA' T V ;",
            Value,
            "0 a N",
        ),
        (
            "T = TABL ; T.0 = 1. ; T.1 = 1. ; V = TABL ; V.0 = F ; V.1 = F ; C = CHAR 'MECA' T V ;",
            Value,
            "croissants",
        ),
        ("T = TABL ; T.0 = 0. ; V = TABL ; V.0 = F ; V.1 = F ; C = CHAR 'MECA' T V ;", Value, "autant"),
        ("T = TABL ; T.0 = 0. ; C = CHAR 'MECA' T T ;", Operand, "TABLE"),
        ("T = TABL ; T.0 = 0. ; V = TABL ; V.0 = MO ; C = CHAR 'MECA' T V ;", Unsupported, "CHPOINT"),
        ("C = CHAR 'FSUI' (PROG 0.) (SUIT F) L ;", Unsupported, "suiveur"),
    ];
    for (call, kind, part) in cases {
        let e = fails(&format!("{BAR} {call}"), kind);
        assert!(e.message.contains(part), "{call}: {e}");
    }
    fails(
        &format!("{BAR} TAB.CHARGEMENT = CHAR 'MECA' F EV 'LIBRE' ; R = DYNE TAB TAB.CHARGEMENT 1 0.1 ;"),
        Unsupported,
    );
}

// ---- Across waves

/// Three fields at 0, 1 and 2: `F`, `3 F` and `2 F`, hence 2, 2.5 and 2 times `F` at
/// 0.5, 1.5 and 3.
const SERIES: &str = "F1 = 1. * F ; F2 = 3. * F ; F3 = 2. * F ; LT = PROG 0. 1. 2. ; LF = SUIT F1 F2 F3 ;
    T = TABL ; T.0 = 0. ; T.1 = 1. ; T.2 = 2. ; V = TABL ; V.0 = F1 ; V.1 = F2 ; V.2 = F3 ;";

/// A bar of unit length held at `B` under the series of `F` named `load`, in a steady
/// state: `X1` to `X3` are the unknown at `A` at 0.5, 1.5 and 3.
fn steady(model: &str, unknown: &str, field: &str, load: &str) -> String {
    let line = "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 1. ; L = DROI 4 A B ;";
    let plane = "OPTI DIME 2 MODE PLAN CONT ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 4 A B ;";
    let (line, across) = if unknown == "UX" { (plane, "ET (BLOQ UY L)") } else { (line, "") };
    let (held, results) = match unknown {
        "T" => ("THERMIQUES", "TEMPERATURES"),
        "UX" => ("MECANIQUES", "DEPLACEMENTS"),
        _ => ("DIFFUSIONS", "CONCENTRATIONS"),
    };
    format!(
        "{line} {model}
         CL = BLOQ '{unknown}' B ; F = {field} ; {SERIES} TAB = TABL ; TAB.MODELE = MO ;
         TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_{held} = CL {across} ; TAB.CHARGEMENT = {load} ;
         TAB.TEMPS_CALCULES = PROG 0.5 1.5 3. ; PASAPAS TAB ; X1 = EXTR (TAB.{results}. 1) '{unknown}' A ;
         X2 = EXTR (TAB.{results}. 2) '{unknown}' A ; X3 = EXTR (TAB.{results}. 3) '{unknown}' A ;"
    )
}

const SPECIES: &str = "MO = MODE L DIFFUSION ; MA = MATE MO KD 2. ;";
const NAMED: &str = "MO = MODE L DIFFUSION INCO 'NA' 'J' ; MA = MATE MO KD 2. ;";
const HEAT: &str = "MO = MODE L THERMIQUE ; MA = MATE MO K 2. ;";
const SOLID: &str = "MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 2. NU 0. SECT 1. ;";

/// Series of fields, tied or not, drive a species, a temperature and a structure
/// alike, through what enters the domain and through imposed values.
#[test]
fn series_and_libre_loads_drive_every_physics() {
    for (model, unknown, name, field, factor) in [
        (SPECIES, "CO", "QCO", "FORC 'QCO' 4. A", 2.0),
        (NAMED, "NA", "J", "FORC 'J' 4. A", 2.0),
        (NAMED, "NA", "QCO", "FORC 'J' 4. A", 2.0),
        (SPECIES, "CO", "CIMP", "DEPI CL 3.", 3.0),
        (NAMED, "NA", "CIMP", "DEPI CL 3.", 3.0),
        (HEAT, "T", "FLUX", "FORC 'Q' 4. A", 2.0),
        (HEAT, "T", "TIMP", "DEPI CL 3.", 3.0),
        (SOLID, "UX", "MECA", "FORC 'FX' 4. A", 2.0),
        (SOLID, "UX", "DIMP", "DEPI CL 3.", 3.0),
    ] {
        for given in ["LT LF", "T V", "V T"] {
            for tie in ["", "'LIE'", "'LIBRE'"] {
                let r = ok(&steady(model, unknown, field, &format!("CHAR '{name}' {given} {tie}")));
                for (at, expected) in [("X1", 2.0), ("X2", 2.5), ("X3", 2.0)] {
                    close(r.real(at), expected * factor, 1e-9);
                }
            }
        }
    }
}

/// Each field of a series is held to the species that the load names.
#[test]
fn a_series_on_the_wrong_species_is_refused() {
    use ErrorKind::{Operand, Unsupported};
    let two = "M1 = MODE L DIFFUSION ; M2 = MODE L DIFFUSION INCO 'C2' ; MO = M1 ET M2 ;
        MA = (MATE M1 KD 2.) ET (MATE M2 KD 2.) ;";
    let first = "SOUR M1 1. L";
    // Only the last field of the list is on another species.
    let mixed = "CHAR 'QC2' (PROG 0. 1.) (SUIT (SOUR M2 1. L) (SOUR M1 1. L))";
    for tie in ["", "'LIBRE'"] {
        for load in ["CHAR 'QC2' LT LF", "CHAR 'QC2' T V", "CHAR 'CIMP' LT LF", mixed] {
            fails(&steady(two, "CO", first, &format!("{load} {tie}")), Operand);
        }
        fails(&steady(SPECIES, "CO", "FORC 'QCO' 1. A", &format!("CHAR 'FLUX' LT LF {tie}")), Unsupported);
    }
}

/// `CHAR` reads these words itself: no species may give one to its load.
#[test]
fn a_species_cannot_take_a_word_of_char() {
    for word in ["LIE", "LIBR", "TRAN", "ROTA", "TRAJ", "MAIL", "RIGI", "MODE", "MATE"] {
        fails(
            &format!(
                "OPTI DIME 1 ELEM SEG2 ; L = DROI 1 (POIN 0.) (POIN 1.) ;
                MO = MODE L DIFFUSION INCO 'NA' '{word}' ;"
            ),
            ErrorKind::Value,
        );
    }
}

/// Nodes that only the fields of a series hold stay in use, and keep their place.
#[test]
fn tass_keeps_the_nodes_of_a_series() {
    for given in ["LT LF", "T V"] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; Z = 9. 9. ; A = 1. 0. ; B = 2. 0. ; G = 3. 0. ;
             T = TABL ; T.0 = 0. ; T.1 = 1. ; V = TABL ; V.0 = FORC FX 5. B ; V.1 = FORC FX 7. G ;
             LT = PROG 0. 1. ; LF = SUIT (V.0) (V.1) ; C = CHAR 'MECA' {given} 'LIBRE' ;
             T = 0 ; V = 0 ; LF = 0 ; Z = 0 ; A = 0 ; B = 0 ; G = 0 ;
             OLD = TASS ; N = NBNO OLD ; OLD = 0 ; P1 = NOEU 1 ; P2 = NOEU 2 ;
             X1 = COOR 1 P1 ; X2 = COOR 1 P2 ; F1 = EXTR (TIRE C 0.) FX P1 ; F2 = EXTR (TIRE C 1.) FX P2 ;"
        ));
        assert_eq!(r.int("N"), 2);
        for (name, value) in [("X1", 2.0), ("X2", 3.0), ("F1", 5.0), ("F2", 7.0)] {
            close(r.real(name), value, 1e-12);
        }
    }
}

/// One file with losses of prestress, a species, tied and free series, a
/// configuration, a list of fields and both creep laws, used again after `TASS`.
#[test]
fn one_file_keeps_prec_series_species_configurations_and_creep() {
    let path = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("across_waves.sauv");
    let path = path.to_str().unwrap();
    let creep = |x: &str, law: &str, names: &str| {
        format!("M{x} = MODE V MECANIQUE ELASTIQUE FLUAGE {law} BARR ; C{x} = MATE M{x} {names} SECT 1. ;")
    };
    let pasapas = |model: &str, material: &str, held: &str, load: &str| {
        format!(
            "TAB = TABL ; TAB.MODELE = {model} ; TAB.CARACTERISTIQUES = {material} ;
             TAB.BLOCAGES_{held} ; TAB.CHARGEMENT = {load} ; TAB.TEMPS_CALCULES = PROG 0.5 1.5 3. ;
             PASAPAS TAB ;"
        )
    };
    let creeps = |x: &str, load: &str| {
        let run = pasapas(&format!("M{x}"), &format!("C{x}"), "MECANIQUES = CM", load);
        format!("{run} W{x} = EXTR (TAB.DEPLACEMENTS. 3) UX B ;")
    };
    let used = format!(
        "HI = MAXI (EXCO EFFX P) ; LO = MINI (EXCO EFFX P) ; {} S1 = EXTR (TAB.CONCENTRATIONS. 1) 'NA' B ;
         S2 = EXTR (TAB.CONCENTRATIONS. 2) 'NA' B ; {} {}",
        pasapas("MD", "CD", "DIFFUSIONS = CL", "LD"),
        creeps("X", "LX"),
        creeps("K", "LK"),
    );
    let first = ok(&format!(
        "OPTI DIME 3 ELEM SEG2 ; Z = 9. 9. 9. ; A = 0. 0. 0. ; B = 1. 0. 0. ; V = DROI 2 A B ;
         MD = MODE V DIFFUSION INCO 'NA' 'J' BARR ; CD = MATE MD KD 2. SECT 1. ; CL = BLOQ 'NA' A ;
         ME = MODE V MECANIQUE ELASTIQUE BARR ; CE = MATE ME YOUN 2.E11 NU 0.3 SECT 1.E-3 ;
         TP = TABL ; TP.'PHIF' = 0.05 ; TP.'RH10' = 0. ; P = PREC ME CE 1.E6 TP ;
         {} {} CM = (BLOQ UX A) ET (BLOQ UY V) ET (BLOQ UZ V) ;
         FD = FORC 'J' 4. B ; FM = FORC FX 1. B ; LT = PROG 0. 1. 2. ;
         FS = SUIT FD (3. * FD) (2. * FD) ; GS = SUIT FM (3. * FM) (2. * FM) ;
         LD = (CHAR 'J' LT FS 'LIBRE') ET (CHAR 'CIMP' (DEPI CL 3.) (EVOL MANU (PROG 0. 4.) (PROG 1. 1.))) ;
         LX = CHAR 'MECA' LT GS 'LIBRE' ; LK = CHAR 'MECA' LT GS 'LIE' ; F = FORME ;
         OPTI SAUV '{path}' ; SAUV F P MD CD CL LD MX CX LX MK CK LK CM FS Z A B V ; {used}",
        creep("X", "MAXWELL", "YOUNG 1000. NU 0.3 EM0 400. EM1 600. TR1 2."),
        creep("K", "KELVIN", "YOUNG 1000. NU 0.3 YF1 1500. TF1 2."),
    ));
    let back = ok(&format!(
        "OPTI DIME 3 ; OPTI REST '{path}' ; REST ; ND = DIME LD ; NF = DIME FS ; TASS V ; NZ = NOEU Z ;
         DEPL B 'PLUS' (2. 0. 0.) ; L2 = MESU V ; FORME F ; L3 = MESU V ; {used}"
    ));
    assert_eq!((back.int("ND"), back.int("NF"), back.int("NZ")), (4, 3, 4));
    close(back.real("L2"), 3.0, 1e-12);
    close(back.real("L3"), 1.0, 1e-12);
    // `c(B) = 3 + J / 2`, with `J` at 2 and 2.5 times 4.
    close(back.real("S1"), 7.0, 1e-12);
    close(back.real("S2"), 8.0, 1e-12);
    // Mean of `P0 exp(-0.05 s)` over each half, from the last point.
    let half = |a: f64| 1e6 * ((-0.05 * a).exp() - (-0.05 * (a + 0.5)).exp()) / (0.05 * 0.5);
    close(back.real("HI"), half(0.0), 1e-12);
    close(back.real("LO"), half(0.5), 1e-12);
    for name in ["HI", "LO", "S1", "S2", "WX", "WK"] {
        close(back.real(name), first.real(name), 1e-12);
    }
    assert!((back.real("WX") - back.real("WK")).abs() > 1e-5, "the two laws must differ");
    // The file keeps which loads are free.
    for (load, refused) in [("LX", true), ("LK", false)] {
        let run = creeps("X", load).replace("PASAPAS TAB", "TAB.GRANDS_DEPLACEMENTS = VRAI ; PASAPAS TAB");
        let (report, _) = common::listing(&format!("OPTI DIME 3 ; OPTI REST '{path}' ; REST ; {run}"));
        let message = report.error.map(|e| e.message).unwrap_or_default();
        assert_eq!(message.contains("LIBRE avec GRANDS_DEPLACEMENTS NON DISPONIBLE"), refused, "{message}");
    }
}
