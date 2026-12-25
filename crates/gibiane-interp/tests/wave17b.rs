//! `REDU` of a `RIGIDITE` and `VECTEUR` in `DEFO` and `TRAC`.

mod common;

use common::{Scalars, close, fails, ok};
use gibiane_core::ErrorKind::{Operand, Unsupported, Value};

/// Two plates of two materials sharing an edge.
const PLATES: &str = "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; A = 0. 0. ; B = 1. 0. ; C = 2. 0. ; V = 0. 1. ;
     S1 = (DROI 2 A B) TRAN 2 V ; S2 = (DROI 2 B C) TRAN 2 V ; ELIM 1.E-6 (S1 ET S2) ; S = S1 ET S2 ;
     MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 1000. NU 0.3 ;
     M1 = MODE S1 MECANIQUE ELASTIQUE ; MA1 = MATE M1 YOUN 1000. NU 0.3 ;
     G = S1 POIN DROI A (A PLUS V) 1.E-6 ; CL = BLOQ UX UY G ;";

/// `REDU` of the stiffness of the whole onto a part solves like the stiffness
/// of the part, conditions included.
#[test]
fn a_reduced_stiffness_solves_like_that_of_the_part() {
    let r = ok(&format!(
        "{PLATES} K = (RIGI MO MA) ET CL ; KR = REDU K S1 ; K1 = (RIGI M1 MA1) ET CL ;
         F = (FORC FX 1. (S1 POIN PROC (1. 1.))) ET (FORC FY -2. (S1 POIN PROC (1. 0.))) ;
         UR = RESO KR F ; U1 = RESO K1 F ; E = MAXI (UR - U1) ABS ; N = MAXI U1 ABS ;
         T = TYPE KR ;"
    ));
    assert!(r.real("E") <= 1e-13 * r.real("N"), "{:e}", r.real("E"));
    assert_eq!(r.word("T"), "RIGIDITE");
}

/// A relation that reaches outside the mesh is left out whole, and a `RELA`
/// within it stays.
#[test]
fn relations_follow_the_mesh() {
    let load = "F = FORC FX 1. (S1 POIN PROC (1. 1.)) ;";
    let tied = |relation: &str| {
        ok(&format!(
            "{PLATES} P = S1 POIN PROC (1. 0.) ; Q = S1 POIN PROC (1. 1.) ; R = S2 POIN PROC (2. 1.) ;
             {load} {relation} K = (RIGI MO MA) ET CL ET RL ; U = RESO (REDU K S1) F ; X = EXTR U UX Q ; Z = EXTR U UX P ;"
        ))
    };
    let inside = tied("RL = RELA 1. UX P - 1. UX Q ;");
    close(inside.real("X"), inside.real("Z"), 1e-12);
    let across = tied("RL = RELA 1. UX P - 1. UX R ;");
    let free = ok(&format!(
        "{PLATES} P = S1 POIN PROC (1. 0.) ; Q = S1 POIN PROC (1. 1.) ; {load}
         U = RESO ((RIGI M1 MA1) ET CL) F ; X = EXTR U UX Q ;"
    ));
    close(across.real("X"), free.real("X"), 1e-12);
}

#[test]
fn reductions_of_a_stiffness_that_cannot_be_done_are_refused() {
    let k = format!("{PLATES} K = RIGI M1 MA1 ;");
    fails(&format!("{k} R = REDU K M1 ;"), Operand);
    fails(&format!("{k} R = REDU K (MOTS 'UX') ;"), Operand);
    for mesh in ["S2", "(VIDE 'MAILLAGE')"] {
        let e = fails(&format!("{k} R = REDU K {mesh} ;"), Value);
        assert!(e.to_string().contains("disjoints"), "{mesh}: {e}");
    }
}

/// A multiple of a stiffness, and a sum with a condition, reduce like the
/// stiffness itself.
#[test]
fn a_scaled_and_combined_stiffness_reduces_like_its_terms() {
    let r = ok(&format!(
        "{PLATES} K = RIGI MO MA ; F = FORC FX 1. (S1 POIN PROC (1. 1.)) ;
         U2 = RESO ((REDU (3. * K) S1) ET CL) F ; U1 = RESO (3. * ((RIGI M1 MA1)) ET CL) F ;
         E = MAXI (U2 - U1) ABS ; N = MAXI U1 ABS ;"
    ));
    assert!(r.real("E") <= 1e-13 * r.real("N"), "{:e}", r.real("E"));
}

/// `REDU`, then `SAUV`/`REST`, keep the unsymmetric terms: `RESO` still refuses.
#[test]
fn a_reduced_unsymmetric_matrix_is_still_refused() {
    let file = std::env::temp_dir().join(format!("gibiane-17b-unsym-{}.sauv", std::process::id()));
    let path = file.to_str().unwrap();
    for given in ["'QUEL' (PROG 4. 1. 2. 3.)", "'ANTI' (PROG 0. 7. 0.)"] {
        let make = format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 2. 0. ;
             L1 = MANU SEG2 A B ; L = L1 ET (MANU SEG2 B C) ;
             K = MANU RIGI L (MOTS UX) {given} ; R = REDU K L1 ;"
        );
        let solve = "U = RESO (R ET (BLOQ UX A)) (FORC FX 1. B) ;";
        fails(&format!("{make} {solve}"), Unsupported);
        ok(&format!("{make} OPTI SAUV '{path}' ; SAUV R A B ;"));
        fails(&format!("OPTI DIME 2 ELEM SEG2 ; OPTI REST '{path}' ; REST ; {solve}"), Unsupported);
        std::fs::remove_file(&file).unwrap();
    }
}

const ARROWS: &str = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 4. 0. ; L = DROI 1 A B ;
     U = MANU CHPO L 2 'UX' 0. 'UY' 1. ; F = MANU CHPO L 2 'FX' 1. 'FY' 0. ;
     V1 = VECT F 1. FX FY ROUG ; V2 = VECT F 0.5 FX FY BLEU ; D = DEFO L U 2. VERT ;";

/// The arrows of a picture: (colour, first point of the shaft, its end).
fn shafts(svg: &str) -> Vec<(String, [f64; 2], [f64; 2])> {
    svg.lines()
        .filter_map(|l| {
            let colour = l.split("stroke=\"").nth(1)?.split('"').next()?.to_owned();
            let points = l.split("points=\"").nth(1)?.split('"').next()?;
            let p: Vec<[f64; 2]> = points
                .split(' ')
                .map(|q| {
                    let mut c = q.split(',').map(|v| v.parse().unwrap());
                    [c.next().unwrap(), c.next().unwrap()]
                })
                .collect();
            (p.len() == 3).then(|| (colour, p[0], p[1]))
        })
        .collect()
}

fn picture(name: &str, source: &str) -> String {
    let path = std::env::temp_dir().join(format!("gibiane-17b-{name}-{}.svg", std::process::id()));
    ok(&source.replace("{file}", path.to_str().unwrap()));
    let svg = std::fs::read_to_string(&path).unwrap();
    std::fs::remove_file(&path).unwrap();
    svg
}

/// The `y` of the level segments of a picture: its mesh lines, since the barbs
/// of the arrows slant.
fn mesh_heights(svg: &str) -> Vec<f64> {
    svg.lines()
        .filter_map(|l| l.split("points=\"").nth(1)?.split('"').next())
        .filter_map(|p| {
            let y: Vec<f64> = p.split(' ').map(|q| q.split(',').nth(1).unwrap().parse().unwrap()).collect();
            (y.len() == 2 && y[0] == y[1]).then_some(y[0])
        })
        .collect()
}

/// The arrows of `DEFO` start at the moved nodes: on the deformed line, not on
/// the undeformed one, which the same picture shows.
#[test]
fn a_deformed_shape_carries_its_vectors() {
    let svg = picture(
        "defo",
        &format!("{ARROWS} W = DEFO L U 2. V1 VERT ; OPTI TRAC '{{file}}' ; TRAC (D ET W) ;"),
    );
    // `D` alone has no arrows: these are the two of `W`.
    assert_eq!(shafts(&svg).len(), 2);
    let lines = mesh_heights(&svg);
    assert_eq!(lines.len(), 2);
    assert!((lines[0] - lines[1]).abs() < 1e-9, "D and W are moved alike: {lines:?}");
    let still = picture("still", &format!("{ARROWS} OPTI TRAC '{{file}}' ; TRAC (DEFO L U 0. V1) ;"));
    let both = picture("both", &format!("{ARROWS} W = DEFO L U 2. V1 ; OPTI TRAC '{{file}}' ; TRAC L W ;"));
    for (colour, from, _) in shafts(&still) {
        assert_eq!(colour, "#d8281f");
        assert!((from[1] - mesh_heights(&still)[0]).abs() < 0.01);
    }
    let moved = mesh_heights(&both).into_iter().fold(f64::INFINITY, f64::min);
    for (_, from, _) in shafts(&both) {
        assert!((from[1] - moved).abs() < 0.01, "{from:?} {moved}");
    }
}

#[test]
fn composite_vectors_and_shapes_survive_sauv() {
    let file = std::env::temp_dir().join(format!("gibiane-17b-sauv-{}.sauv", std::process::id()));
    let path = file.to_str().unwrap();
    let make = format!("{ARROWS} VV = V1 ET V2 ; N = DIME VV ; W = DEFO L U 2. VV VERT ;");
    let first = picture("composite", &format!("{make} OPTI TRAC '{{file}}' ; TRAC L VV ;"));
    assert_eq!(shafts(&first).len(), 4);
    assert_eq!(shafts(&first).iter().filter(|s| s.0 == "#d8281f").count(), 2);
    let many = picture("many", &format!("{make} OPTI TRAC '{{file}}' ; TRAC L V1 V2 ;"));
    assert_eq!(shafts(&many), shafts(&first));
    let before = picture("before", &format!("{make} OPTI TRAC '{{file}}' ; TRAC (D ET W) ;"));
    ok(&format!("{make} OPTI SAUV '{path}' ; SAUV L D W VV ;"));
    let read = format!("OPTI DIME 2 ELEM SEG2 ; OPTI REST '{path}' ; REST ;");
    let after = picture("after", &format!("{read} OPTI TRAC '{{file}}' ; TRAC (D ET W) ;"));
    assert_eq!(shafts(&after).len(), 4);
    assert_eq!(shafts(&after), shafts(&before));
    let composite = picture("composite-read", &format!("{read} OPTI TRAC '{{file}}' ; TRAC L VV ;"));
    assert_eq!(shafts(&composite), shafts(&first));
    std::fs::remove_file(&file).unwrap();
}
