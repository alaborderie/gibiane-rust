//! Colours, options and component names of `EVOL` and `VECT`.

mod common;

use common::{Scalars, close, fails, ok};
use gibiane_core::ErrorKind::{Operand, Unsupported, Value};

const LINE: &str = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; L = DROI 2 A B ; X = COOR 1 L ;
     F = (NOMC 'UX' X) ET (NOMC 'UY' (3. * X)) ;";

const HISTORY: &str =
    "TAB = TABL ; TAB.SOUSTYPE = MOT 'PASAPAS' ; TAB.TEMPS = TABL ; TAB.TEMPERATURES = TABL ;
     TAB.DEPLACEMENTS = TABL ;
     REPE BI 3 ; I = &BI - 1 ; TAB.TEMPS. I = 0.5 * I ; TAB.TEMPERATURES. I = NOMC 'T' (X + I) ;
     TAB.DEPLACEMENTS. I = I * F ; FIN BI ;";

fn drawn(name: &str, source: &str) -> String {
    let path = std::env::temp_dir().join(format!("gibiane-{name}-{}.svg", std::process::id()));
    ok(&source.replace("{file}", path.to_str().unwrap()));
    let svg = std::fs::read_to_string(&path).unwrap();
    std::fs::remove_file(&path).unwrap();
    svg
}

#[test]
fn a_colour_before_the_option_is_not_a_name() {
    for color in ["BLEU", "'ROUG'", "TURQUOISE", "OR", "INDIGO", "DEFA", ""] {
        let r = ok(&format!(
            "{LINE} E = EVOL {color} CHPO F 'UY' L ; Y = EXTR (EXTR E ORDO) 3 ; S = EXTR (EXTR E ABSC) 3 ;
             M = EVOL {color} MANU (PROG 0. 1.) 'Y' (PROG 4. 8.) ; V = VARI 0.5 M ;"
        ));
        assert_eq!((r.real("Y"), r.real("S"), r.real("V")), (6.0, 2.0, 6.0));
    }
    // The curve keeps its names: the colour is not that of the abscissas.
    let r = ok("M = EVOL ROUG MANU 'T' (PROG 0. 1.) 'BLEU' (PROG 4. 8.) ; Y = EXTR (EXTR M 'BLEU') 2 ;");
    assert_eq!(r.real("Y"), 8.0);
}

#[test]
fn a_field_without_a_name_gives_one_curve_a_component() {
    let r = ok(&format!(
        "{LINE} E = EVOL BLEU CHPO F L ; N = DIME E ; Y = EXTR (EXTR E ORDO 2) 3 ;
         R = RESO ((RIGI (MODE L MECANIQUE BARRE) (MATE (MODE L MECANIQUE BARRE) YOUN 1. SECT 1.)) ET (BLOQ UX A) ET (BLOQ UY L))
             (FORC FX 1. B) ; ER = EVOL CHPO R L ; NR = DIME ER ;"
    ));
    assert_eq!((r.int("N"), r.real("Y")), (2, 6.0));
    // The multipliers are not on the line.
    assert_eq!(r.int("NR"), 2);
}

#[test]
fn histories_follow_points_and_components() {
    let r = ok(&format!(
        "{LINE} {HISTORY} E = EVOL VERT TEMP TAB 'TEMPERATURES' 'T' B ; Y = EXTR (EXTR E ORDO) 3 ; T = EXTR (EXTR E ABSC) 3 ;
         E1 = EVOL TEMP TAB TEMPERATURES B ; Y1 = EXTR (EXTR E1 ORDO) 3 ;
         E2 = EVOL TEMP TAB 'UY' B ; Y2 = EXTR (EXTR E2 ORDO) 3 ;
         E3 = EVOL (MOTS BLEU ROUG VERT NOIR) TEMP TAB (LECT 0 2) (MOTS 'UX' 'UY') (B ET A) ;
         N3 = DIME E3 ; M3 = DIME (EXTR E3 ORDO) ;
         LC = SUIT (TAB.TEMPERATURES. 0) (TAB.TEMPERATURES. 2) ; E4 = EVOL ROUG TEMP LC (PROG 0. 7.) 'T' B ;
         Y4 = EXTR (EXTR E4 ORDO) 2 ;"
    ));
    assert_eq!((r.real("Y"), r.real("T"), r.real("Y1"), r.real("Y2")), (4.0, 1.0, 4.0, 12.0));
    assert_eq!((r.int("N3"), r.int("M3"), r.real("Y4")), (4, 2, 4.0));
}

#[test]
fn histories_need_only_the_chosen_steps() {
    let table = |steps: &str| {
        format!(
            "{LINE} TAB = TABL ; TAB.SOUSTYPE = MOT 'PASAPAS' ; TAB.TEMPS = TABL ; TAB.DEPLACEMENTS = TABL ;
             TAB.TEMPS. 0 = 0. ; TAB.TEMPS. 1 = 0.5 ; {steps}"
        )
    };
    let only_1 = table("TAB.DEPLACEMENTS. 1 = MANU CHPO L 1 'UX' 7. ;");
    let r = ok(&format!(
        "{only_1} E = EVOL TEMP TAB (LECT 1) 'UX' A ; N = DIME (EXTR E ORDO) ;
         T = EXTR (EXTR E ABSC) 1 ; U = EXTR (EXTR E ORDO) 1 ;"
    ));
    assert_eq!((r.int("N"), r.real("T"), r.real("U")), (1, 0.5, 7.0));
    for (steps, word) in [
        ("(LECT 0)", "au pas 0"),
        ("(LECT 1 0)", "au pas 0"),
        ("", "au pas 0"),
        ("(LECT 2)", "pas 2 inconnu"),
    ] {
        let e = fails(&format!("{only_1} E = EVOL TEMP TAB {steps} 'UX' A ;"), Value);
        assert!(e.to_string().contains(word), "{steps}: {e}");
    }
    // A result without a time is no step either, and an unread one may be anything.
    let odd = table("TAB.DEPLACEMENTS. 0 = 3 ; TAB.DEPLACEMENTS. 1 = F ; TAB.DEPLACEMENTS. 2 = F ;");
    assert_eq!(ok(&format!("{odd} U = EXTR (EXTR (EVOL TEMP TAB (LECT 1) 'UX' B) ORDO) 1 ;")).real("U"), 2.0);
    fails(&format!("{odd} E = EVOL TEMP TAB (LECT 0) 'UX' B ;"), Operand);
    fails(&format!("{odd} E = EVOL TEMP TAB (LECT 2) 'UX' B ;"), Value);
}

#[test]
fn wrong_operands_of_evol_are_refused() {
    let base = format!("{LINE} {HISTORY}");
    for (call, kind, word) in [
        ("EVOL BIDON MANU (PROG 0. 1.) (PROG 0. 1.)", Value, "BIDO"),
        ("EVOL 'UX' CHPO F L", Value, "UX"),
        ("EVOL BLEU ROUG CHPO F 'UX' L", Operand, "couleur"),
        ("EVOL (MOTS BLEU ROUG) CHPO F L", Operand, "LISTMOTS"),
        ("EVOL BLEU CHPO F 'QX' L", Value, "QX"),
        // After the option a colour is a name like any other.
        ("EVOL CHPO BLEU F L", Value, "BLEU"),
        ("EVOL CHPO F 'UX' 'UY' L", Operand, "UY"),
        ("EVOL BLEU BIDON F L", Unsupported, "option"),
        ("EVOL BLEU SOLU TAB 'DEPL' A 'UX'", Unsupported, "SOLU"),
        ("EVOL BIDON SOLU TAB 'DEPL' A 'UX'", Value, "BIDO"),
        ("EVOL TEMP TAB B", Operand, "composante"),
        ("EVOL TEMP TAB 'TEMPERATURES' 'QX' B", Value, "QX"),
        ("EVOL TEMP TAB 'BIDON' 'UX' B", Value, "BIDON"),
        ("EVOL TEMP TAB 'UX' (LECT 9) B", Value, "9"),
        ("EVOL TEMP TAB 'UX'", Operand, "POINT"),
        ("EVOL (MOTS BLEU ROUG) TEMP TAB 'UX' B", Value, "2 couleurs"),
        ("EVOL (MOTS BLEU BIDON) TEMP TAB 'UX' (A ET B)", Value, "BIDO"),
    ] {
        let e = fails(&format!("{base} R = {call} ;"), kind);
        assert!(e.to_string().contains(word), "{call}: {e}");
    }
}

#[test]
fn curves_are_drawn_in_their_colour_and_keep_it() {
    let curves =
        "E = (EVOL ROUG MANU (PROG 0. 1.) (PROG 0. 1.)) ET (EVOL VERT MANU (PROG 0. 1.) (PROG 1. 0.)) ;";
    let svg = drawn("evol", &format!("{curves} OPTI TRAC '{{file}}' ; DESS E ;"));
    assert!(svg.contains("#d8281f") && svg.contains("#1f9d3a") && !svg.contains("#1f4fd8"));
    let svg = drawn("evol-coul", &format!("{curves} OPTI TRAC '{{file}}' ; DESS (E COUL BLEU) ;"));
    assert_eq!(svg.matches("#1f4fd8").count(), 2);
    let file = std::env::temp_dir().join(format!("gibiane-evol-{}.sauv", std::process::id()));
    ok(&format!("{curves} OPTI SAUV '{}' ; SAUV E ;", file.display()));
    let svg = drawn(
        "evol-rest",
        &format!("OPTI REST '{}' ; REST ; OPTI TRAC '{{file}}' ; DESS E ;", file.display()),
    );
    std::fs::remove_file(&file).unwrap();
    assert!(svg.contains("#d8281f") && svg.contains("#1f9d3a"));
    // The current colour stands for one that is left out.
    let svg = drawn(
        "evol-opti",
        "OPTI COUL ROUG ; E = EVOL MANU (PROG 0. 1.) (PROG 0. 1.) ; OPTI TRAC '{file}' ; DESS E ;",
    );
    assert!(svg.contains("#d8281f"));
}

const FORCES: &str = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 10. 0. ; L = DROI 1 A B ;
     F = MANU CHPO L 2 'FX' 3. 'FY' 4. ; U = MANU CHPO L 2 'UX' 3. 'UY' 4. ;";

#[test]
fn vect_reads_names_before_the_colour() {
    let r = ok(&format!(
        "{FORCES} V1 = VECT F 'FX' 'FY' ; V2 = VECT F 0.5 FX FY ROUG ; V3 = VECT F 2. FX VERT ; V4 = VECT U 'UX' 'UY' 'BLEU' ;
         V5 = VECT F FORC ROUG ; V6 = VECT U 1. DEPL ; V7 = VECT F (MOTS FX FY) ROUG ; V8 = VECT F ROUG ;
         V9 = VECT (MANU CHPO L 2 'ROSE' 1. 'FY' 2.) 'ROSE' 'FY' 'ROSE' ;
         N = DIME (V1 ET V2 ET V3 ET V4 ET V5 ET V6 ET V7 ET V8 ET V9) ;
         OPTI DIME 3 ; P = 0. 0. 1. ; W = VECT (MANU CHPO P 3 'UX' 1. 'UY' 2. 'UZ' 3.) 1. 'UX' 'UY' 'UZ' OCEAN ; T = TYPE W ;"
    ));
    assert_eq!((r.int("N"), r.word("T")), (9, "VECTEUR"));
}

#[test]
fn wrong_operands_of_vect_are_refused() {
    for (call, kind, word) in [
        ("VECT F 'FX' 'FZ'", Value, "FZ"),
        ("VECT F 'UX' 'UY'", Value, "UX UY"),
        ("VECT U FORC", Value, "FX FY"),
        ("VECT F 'FX' 'FY' 'BIDON'", Value, "BIDON"),
        ("VECT F FORC 'BIDON'", Value, "couleur"),
        ("VECT F FX FY ROUG BLEU", Operand, "BLEU"),
        ("VECT F ROUG FX", Operand, "FX"),
        ("VECT F 1. 2. FX FY", Operand, "FLOTTANT"),
        ("VECT F FX FY FX", Value, "dimension 2"),
        ("VECT F (MOTS FX FY) FX", Value, "couleur"),
        ("VECT L FX FY", Operand, "CHPOINT"),
        ("VECT (CHAN CHAM F (MODE L MECANIQUE BARRE) 'GRAVITE') 1. (MOTS FX FY)", Unsupported, "MCHAML"),
    ] {
        let e = fails(&format!("{FORCES} R = {call} ;"), kind);
        assert!(e.to_string().contains(word), "{call}: {e}");
    }
}

/// `x1` and `x2` of the shaft of each arrow, drawn as `from to barb`, then
/// `to barb`.
fn shafts(svg: &str) -> Vec<[f64; 2]> {
    let lines = svg.lines().filter(|l| l.starts_with("<polyline"));
    let points = lines.map(|l| l.split("points=\"").nth(1).unwrap().split('"').next().unwrap());
    points
        .filter(|p| p.split(' ').count() == 3)
        .map(|p| {
            let mut x = p.split(' ').map(|q| q.split(',').next().unwrap().parse().unwrap());
            [x.next().unwrap(), x.next().unwrap()]
        })
        .collect()
}

#[test]
fn the_factor_sets_the_length_and_the_side_of_arrows() {
    let arrows = |name: &str, call: &str| {
        let svg = drawn(
            name,
            &format!(
                "{FORCES} H = MANU CHPO L 1 'FX' 4. ; OPTI TRAC '{{file}}' ; TRAC L (VECT H {call} FX ROUG) ;"
            ),
        );
        assert!(svg.contains("#d8281f"));
        shafts(&svg)
    };
    // From x = 0 and x = 10: the two nodes give the scale of the page.
    let (out, into, free) = (arrows("vect-out", "0.5"), arrows("vect-in", "-0.5"), arrows("vect-free", ""));
    let unit = |s: &[[f64; 2]]| (s[1][0] - s[0][0]) / 10.0;
    for (shafts, length) in [(&out, 2.0), (&into, 2.0), (&free, 1.0)] {
        assert_eq!(shafts.len(), 2);
        close((shafts[0][1] - shafts[0][0]) / unit(shafts), length, 1e-3);
    }
    // The page starts at the first node, or at the tail of an arrow that ends there.
    close(out[0][0], into[0][0], 1e-12);
    close(free[0][0], out[0][0], 1e-12);
}

#[test]
fn free_arrows_have_the_same_length_whatever_the_size_of_the_field() {
    let line = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; L = DROI 1 A B ;";
    let page = |name: &str, field: &str| {
        let source = format!("{line} F = {field} ; OPTI TRAC '{{file}}' ; TRAC L (VECT F) ;");
        drawn(&format!("vect-{name}"), &source)
    };
    let one = page("one", "MANU CHPO L 1 'FX' 1.");
    let ends = shafts(&one);
    assert_eq!((one.matches("<polyline").count(), ends.len()), (5, 2));
    close((ends[0][1] - ends[0][0]) / (ends[1][0] - ends[0][0]), 0.1, 1e-3);
    for value in ["1.E-300", "1.E-310", "5.E-324", "1.E308"] {
        assert_eq!(page(value, &format!("MANU CHPO L 1 'FX' {value}")), one, "{value}");
    }
    // Both components, whose length overflows for the largest.
    let two = |v: &str| page(&format!("two{v}"), &format!("MANU CHPO L 2 'FX' {v} 'FY' {v}"));
    let diagonal = two("1.");
    assert_eq!(diagonal.matches("<polyline").count(), 5);
    for value in ["1.E-310", "5.E-324", "1.7E308"] {
        assert_eq!(two(value), diagonal, "{value}");
    }
    // A component that is not drawn does not count, and is not scaled either.
    let beside = page("beside", "MANU CHPO L 2 'FX' 1.E-310 'T' 1.E308");
    assert_eq!(beside, one);

    let none = page("zero", "MANU CHPO L 1 'FX' 0.");
    assert_eq!(none.matches("<polyline").count(), 1);
    assert!(!none.contains("NaN") && !none.contains("inf"));

    for value in ["1.E-310", "5.E-324", "1.E308"] {
        let file = std::env::temp_dir().join(format!("gibiane-vect-{value}-{}.sauv", std::process::id()));
        let file_name = file.display();
        ok(&format!(
            "{line} V = VECT (MANU CHPO L 2 'FX' {value} 'T' 1.E308) ; OPTI SAUV '{file_name}' ; SAUV L V ;"
        ));
        let back = drawn(
            &format!("vect-rest-{value}"),
            &format!("OPTI REST '{file_name}' ; REST ; OPTI TRAC '{{file}}' ; TRAC L V ;"),
        );
        std::fs::remove_file(&file).unwrap();
        assert_eq!(back, one, "{value}");
    }
}
