//! `SORET`: the operator, its solvers and its refusals. The closed forms are in
//! `corpus/soret-norton`.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::ErrorKind::{Model, Operand, Unsupported, Value};

/// `n` cells on a unit line, the potential `H = 3 x` and `K = 2`.
fn line(n: usize, words: &str, material: &str) -> String {
    format!(
        "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 1. ; V = DROI {n} A B ;
         MO = MODE V {words} ; MA = MATE MO {material} ; X = COOR 1 V ; H = NOMC 'PHI' (3. * X) ;
         KC = MANU CHML MO 'K' 2. ; S = SORET MO MA KC H ;"
    )
}

/// Without a flux through `B`, the discrete profile is geometric, of ratio
/// `(1 - q) / (1 + q)` with `q = K H' h / 2`.
#[test]
fn the_profile_that_carries_no_flux_is_exact_at_the_nodes() {
    for (words, material, name) in [
        ("DIFFUSION FICK", "KD 0.7", "CO"),
        ("DIFFUSION FICK INCO 'NA' 'J'", "KD 0.7", "NA"),
        ("THERMIQUE CONDUCTION", "K 0.7", "T"),
    ] {
        for solve in ["RESO", "RESO ITER", "KRES"] {
            let r = ok(&format!(
                "{} CL = BLOQ '{name}' A ; C = {solve} ((COND MO MA) ET S ET CL) (DEPI CL 5.) ;
                 E = EXTR C '{name}' B ; R = MAXI (ABS (REAC CL C)) ;",
                line(10, words, material)
            ));
            close(r.real("E"), 5.0 * (0.7f64 / 1.3).powi(10), 1e-10);
            assert!(r.real("R") < 1e-10, "{solve}: {:e}", r.real("R"));
        }
    }
}

/// Both ends held: the flux crosses the bar, and the reactions balance.
#[test]
fn reactions_carry_the_flux() {
    let r = ok(&format!(
        "{} CA = BLOQ 'CO' A ; CB = BLOQ 'CO' B ; C = RESO ((COND MO MA) ET S ET CA ET CB) (DEPI CA 1.) ;
         RA = EXTR (REAC CA C) 'QCO' A ; RB = EXTR (REAC CB C) 'QCO' B ;",
        line(200, "DIFFUSION FICK", "KD 0.7")
    ));
    // `C' + v C = -J / D` with `v = 6`, from 1 to 0.
    let flux = 0.7 * 6.0 * (-6f64).exp() / -(-6f64).exp_m1();
    close(r.real("RA"), -r.real("RB"), 1e-9);
    close(r.real("RA").abs(), flux, 1e-3);
}

#[test]
fn an_archive_keeps_the_matrix_unsymmetric() {
    let file = std::env::temp_dir().join(format!("gibiane-soret-{}.sauv", std::process::id()));
    let path = file.display();
    let used = "E = EXTR (RESO (K ET S ET CL) F) 'CO' B ; E2 = EXTR (RESO (2. * (K ET S) ET CL) F) 'CO' B ;";
    let start =
        format!("{} CL = BLOQ 'CO' A ; F = DEPI CL 5. ; K = COND MO MA ;", line(10, "DIFFUSION", "KD 0.7"));
    let direct = ok(&format!("{start} {used}"));
    ok(&format!("{start} OPTI SAUV '{path}' ; SAUV K S CL F B ;"));
    let back = ok(&format!("OPTI REST '{path}' ; REST ; {used}"));
    std::fs::remove_file(&file).unwrap();
    assert_eq!(back.real("E"), direct.real("E"));
    close(back.real("E2"), direct.real("E"), 1e-12);
}

/// What would only keep the symmetric part says so instead.
#[test]
fn operators_for_symmetric_matrices_refuse_it() {
    let start = line(4, "THERMIQUE", "K 0.7 RHO 1. C 1.");
    for used in [
        "K = (COND MO MA) ET S ; B1 = VIBR PROC (PROG 1.) K (CAPA MO MA) ;",
        "CL = BLOQ MAXI 'T' A ; U = RESO ((COND MO MA) ET S ET CL) (DEPI CL 1.) ;",
        "CL = BLOQ 'T' A ; U = KRES ((COND MO MA) ET S ET CL) (DEPI CL 1.) 'CG' ;",
        "KI = IMPE ((COND MO MA) ET S) RAIDEUR ;",
    ] {
        let e = fails(&format!("{start} {used}"), Unsupported);
        assert!(e.message.contains("non symetrique (comme celle de SORET)"), "{used}: {e}");
    }
    let e = fails(&format!("{start} N = DIAGNEG ((COND MO MA) ET S) ;"), Model);
    assert!(e.message.contains("non symetrique"), "{e}");
    // A uniform potential drives nothing.
    ok(&format!(
        "{start} S0 = SORET MO MA KC (MANU CHPO V 1 'PHI' 4.) ; CL = BLOQ 'T' A ;
         U = RESO ((COND MO MA) ET S0 ET CL) (DEPI CL 1.) ; B1 = VIBR PROC (PROG 1.) S0 (CAPA MO MA) ;"
    ));
}

#[test]
fn the_first_component_is_the_potential() {
    let start = line(5, "DIFFUSION", "KD 0.7");
    let source = format!(
        "{start} H2 = H ET (MANU CHPO V 1 'AUTR' 9.) ; S2 = SORET H2 MA KC MO ; CL = BLOQ 'CO' A ; F = DEPI CL 1. ; K = (COND MO MA) ET CL ;
         D = MAXI (ABS ((RESO (K ET S) F) - (RESO (K ET S2) F))) ;"
    );
    let (report, _) = listing(&source);
    assert!(report.error.is_none(), "{:?}", report.error);
    assert_eq!(report.real("D"), 0.0);
    assert!(
        report.warnings.iter().any(|w| w.contains("PHI") && w.contains("premiere")),
        "{:?}",
        report.warnings
    );
}

#[test]
fn wrong_operands_are_refused() {
    let start = line(4, "DIFFUSION", "KD 0.7 CDIF 1.");
    for (used, kind) in [
        ("R = SORET MO MA H ;", Operand),
        ("R = SORET MO MA KC KC H ;", Operand),
        ("R = SORET MO MA KC ;", Operand),
        ("R = SORET MA KC H ;", Operand),
        ("R = SORET MO KC KC H ;", Model),
        ("R = SORET MO MA (KC ET (MANU CHML MO 'L' 1.)) H ;", Operand),
        ("R = SORET MO MA KC (REDU H A) ;", Operand),
        ("W = DROI 2 B (POIN 2.) ; R = SORET MO MA (MANU CHML (MODE W DIFFUSION) 'K' 1.) H ;", Model),
        ("OPTI DIME 2 ; M2 = MODE V MECANIQUE BARR ; R = SORET M2 MA KC H ;", Model),
        ("M2 = MODE V THERMIQUE PHASE ; R = SORET M2 (MATE M2 K 1.) KC H ;", Unsupported),
        ("R = SORET MO MA (MANU CHML MO 'K' 1.E200) (1.E200 * H) ;", Value),
    ] {
        fails(&format!("{start} {used}"), kind);
    }
}
