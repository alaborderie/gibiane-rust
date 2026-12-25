//! `MODE ... DIFFUSION`: names, archives and refusals. The closed forms are in
//! `corpus/diffusion`.

mod common;

use common::{Scalars, close, fails, ok};
use gibiane_core::ErrorKind::{Model, Operand, Unsupported, Value};

const LINE: &str = "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 1. ; V = DROI 4 A B ;";
const PLATE: &str = "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; L = DROI 2 A B ; V = L TRAN 2 (0. 1.) ;";

/// Marches of implicit Euler from a uniform concentration, held to zero at `B`.
fn march(name: &str, settings: &str) -> String {
    format!(
        "TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_DIFFUSIONS = CL ;
         TAB.CONCENTRATIONS = TABL ; TAB.CONCENTRATIONS. 0 = MANU CHPO V 1 '{name}' 1. ;
         TAB.TEMPS_CALCULES = PROG 0. PAS 0.1 1. ; {settings} PASAPAS TAB ;
         CA = EXTR (TAB.CONCENTRATIONS. 10) '{name}' A ;"
    )
}

#[test]
fn the_names_of_the_unknown_follow_inco() {
    for (inco, primal, dual) in [
        ("", "CO", "QCO"),
        ("INCO 'NA'", "NA", "QNA"),
        ("INCO 'NA' 'J'", "NA", "J"),
        ("INCO 'CO' 'J' SEG2", "CO", "J"),
    ] {
        let r = ok(&format!(
            "{LINE} MO = MODE V DIFFUSION FICK {inco} ; MA = MATE MO KD 2. ; CL = BLOQ '{primal}' A ;
             C = RESO ((COND MO MA) ET CL) ((DEPI CL 3.) ET (FORC '{dual}' 4. B)) ;
             CB = EXTR C '{primal}' B ; G = MAXI (EXCO (GRAD MO C) '{primal},X') ;
             R = MAXI (EXCO (REAC CL C) '{dual}') ;"
        ));
        close(r.real("CB"), 5.0, 1e-12);
        close(r.real("G"), 2.0, 1e-12);
        close(r.real("R"), -4.0, 1e-12);
    }
}

/// The names come back with the archive, in a run that never saw them.
#[test]
fn an_archive_restores_a_named_species_elsewhere() {
    let model = "MO = MODE V DIFFUSION INCO 'NA' 'J' ; MA = MATE MO KD 2. CDIF 0.5 ; CL = BLOQ 'NA' B ;
         K = (COND MO MA) ET CL ; F = FORC 'J' 4. A ;";
    let used = format!("{} C = RESO K F ; CS = EXTR C 'NA' A ;", march("NA", ""));
    let direct = ok(&format!("{LINE} {model} {used}"));
    let file = |name: &str| std::env::temp_dir().join(format!("gibiane-{name}-{}.sauv", std::process::id()));
    // Without the model, the matrix alone brings the dual.
    for (name, saved, used) in [
        ("species", "V MO MA CL K F A B", used.as_str()),
        ("matrix", "K F A", "C = RESO K F ; CS = EXTR C 'NA' A ;"),
    ] {
        let file = file(name);
        let path = file.display();
        ok(&format!("{LINE} {model} OPTI SAUV '{path}' ; SAUV {saved} ;"));
        let back = ok(&format!("OPTI REST '{path}' ; REST ; {used}"));
        std::fs::remove_file(&file).unwrap();
        close(back.real("CS"), 2.0, 1e-12);
        assert_eq!(back.real("CS"), direct.real("CS"));
        if name == "species" {
            assert_eq!(back.real("CA"), direct.real("CA"));
        }
    }
}

/// `KD` and `CDIF` stand for `K` and `RHO C`: the same numbers come out.
#[test]
fn diffusion_marches_as_linear_conduction_does() {
    let d = ok(&format!(
        "{LINE} MO = MODE V DIFFUSION ; MA = MATE MO KD 0.7 CDIF 3. ; CL = BLOQ 'CO' B ; {}",
        march("CO", "TAB.RELAXATION_THETA = 0.5 ;")
    ));
    let heat = march("T", "TAB.RELAXATION_THETA = 0.5 ;")
        .replace("DIFFUSIONS", "THERMIQUES")
        .replace("CONCENTRATIONS", "TEMPERATURES");
    let t = ok(&format!(
        "{LINE} MO = MODE V THERMIQUE ; MA = MATE MO K 0.7 RHO 1.5 C 2. ; CL = BLOQ 'T' B ; {heat}"
    ));
    close(d.real("CA"), t.real("CA"), 1e-12);
}

#[test]
fn loads_need_one_species() {
    let two = "M1 = MODE V DIFFUSION ; M2 = MODE V DIFFUSION INCO 'C2' ; MO = M1 ET M2 ;";
    for load in ["SOUR MO 1. V", "FLUX MO 1. L"] {
        fails(&format!("{PLATE} {two} F = {load} ;"), Model);
        fails(&format!("{PLATE} MO = (MODE V THERMIQUE) ET (MODE V DIFFUSION) ; F = {load} ;"), Model);
    }
    let r = ok(&format!("{PLATE} {two} F = SOUR M2 3. V ; S = MAXI (RESU F) ;"));
    close(r.real("S"), 3.0, 1e-12);
}

/// Two uncoupled species on separate lines, with a load on the second or not.
fn two_species(load: &str) -> String {
    let load = if load.is_empty() { String::new() } else { format!("TAB.CHARGEMENT = {load} ;") };
    format!(
        "{LINE} W = V PLUS (POIN 5.) ; AW = POIN W PROC (POIN 5.) ; BW = POIN W PROC (POIN 6.) ;
         M1 = MODE V DIFFUSION ; M2 = MODE W DIFFUSION INCO 'C2' ; MO = M1 ET M2 ;
         MA = (MATE M1 KD 2.) ET (MATE M2 KD 0.5) ; C1 = BLOQ 'CO' B ; C2 = BLOQ 'C2' BW ;
         EV = EVOL MANU (PROG 0. 1.) (PROG 1. 1.) ; TAB = TABL ; TAB.MODELE = MO ;
         TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_DIFFUSIONS = C1 ET C2 ; TAB.TEMPS_CALCULES = PROG 1. ; {load}
         PASAPAS TAB ; C = TAB.CONCENTRATIONS. 1 ; CA = EXTR C 'CO' A ; CW = EXTR C 'C2' AW ;"
    )
}

/// A load acts on the species it names, or is refused. Steady state with a
/// source `s`: `c(0) = c(1) + s / 2D`.
#[test]
fn a_load_acts_on_the_species_it_names_only() {
    for (load, first, second) in [
        ("", 0.0, 0.0),
        ("CHAR 'QC2' (SOUR M2 1. W) EV", 0.0, 1.0),
        ("CHAR 'QCO' (SOUR M1 1. V) EV", 0.25, 0.0),
        ("(CHAR 'QC2' (SOUR M2 1. W) EV) ET (CHAR 'CIMP' (DEPI C2 3.) EV)", 0.0, 4.0),
        ("(CHAR 'CIMP' (DEPI C1 3.) EV) ET (CHAR 'QC2' (SOUR M2 1. W) EV)", 3.0, 1.0),
    ] {
        let r = ok(&two_species(load));
        close(r.real("CA"), first, 1e-12);
        close(r.real("CW"), second, 1e-12);
    }
    for load in [
        "CHAR 'QC2' (SOUR M1 1. V) EV",
        "CHAR 'QCO' (SOUR M2 1. W) EV",
        "CHAR 'QC2' ((SOUR M1 1. V) ET (SOUR M2 1. W)) EV",
        "CHAR 'QC2' (DEPI C2 1.) EV",
        "CHAR 'CIMP' (SOUR M2 1. W) EV",
        "CHAR 'CIMP' (MANU CHPO W 1 'C2' 1.) EV",
        "CHAR 'CIMP' (DEPI (BLOQ 'C2' AW) 1.) EV",
    ] {
        fails(&two_species(load), Operand);
    }
    // `QCO` names nobody when several species have other duals.
    let load = "CHAR 'QCO' (SOUR M1 1. V) EV";
    fails(
        &two_species(load).replace("M1 = MODE V DIFFUSION", "M1 = MODE V DIFFUSION INCO 'CO' 'J'"),
        Operand,
    );
}

/// The dual names a load: it cannot take a name that means another one.
#[test]
fn inco_refuses_the_names_of_loads_and_unknowns() {
    for names in [
        "'CO' 'FLUX'",
        "'CO' 'SOUR'",
        "'CO' 'CIMP'",
        "'CO' 'TIMP'",
        "'CO' 'MECA'",
        "'CO' 'FLX'",
        "'CO' 'FX'",
        "'CO' 'CO'",
        "'T' 'Q'",
        "'UX'",
        "'TE'",
    ] {
        fails(&format!("{LINE} MO = MODE V DIFFUSION INCO {names} ;"), Value);
    }
}

#[test]
fn what_diffusion_cannot_take_is_refused() {
    let one = "MO = MODE V DIFFUSION ; MA = MATE MO KD 1. CDIF 1. ; CL = BLOQ 'CO' B ;";
    let held = "EV = EVOL MANU (PROG 0. 1.) (PROG 1. 1.) ;";
    // A condition on another unknown, and a load that nothing here can take.
    let foreign = one.replace("BLOQ 'CO'", "BLOQ 'T'");
    fails(&format!("{LINE} {foreign} {}", march("CO", "")), Operand);
    for name in ["TIMP", "T", "SOUR", "FLUX"] {
        let load = format!("{held} TAB.CHARGEMENT = CHAR '{name}' (DEPI CL 1.) EV ;");
        fails(&format!("{LINE} {one} {}", march("CO", &load)), Unsupported);
    }
    fails(&format!("{LINE} {one} {}", march("C2", "")), Operand);
    fails(&format!("{LINE} {one} {}", march("CO", "").replace("PASAPAS TAB", "DYN_NL TAB")), Unsupported);
    // The third direction of a plane, and a section that a solid does not have.
    for name in ["KD3", "KD", "YOUN"] {
        fails(&format!("{PLATE} MO = MODE V DIFFUSION ORTHOTROPE ; MA = MATE MO {name} 1. ;"), Model);
    }
    fails(&format!("{LINE} MO = MODE V DIFFUSION ORTHOTROPE ;"), Unsupported);
    fails(&format!("{PLATE} MO = MODE V DIFFUSION ISOTROPE ORTHOTROPE ;"), Model);
    fails(&format!("{PLATE} MO = MODE V DIFFUSION TRI3 ;"), Model);
    fails(&format!("{PLATE} MO = MODE V DIFFUSION INCO ;"), Operand);
    fails(&format!("{PLATE} MO = MODE V DIFFUSION INCO 'C1' 'QCONC' ;"), Value);
}

/// One file with a species, both creep laws, a configuration (`GF`) and a list of
/// fields (`LC`). `TASS` and `MESU` then work on what the restored model holds.
#[test]
fn one_file_keeps_a_species_beside_creep_laws_configurations_and_field_lists() {
    let file = std::env::temp_dir().join(format!("gibiane-species-{}-waves.sauv", std::process::id()));
    let path = file.display();
    let creep = |x: &str, law: &str, names: &str| {
        format!("M{x} = MODE V MECANIQUE ELASTIQUE FLUAGE {law} BARR ; C{x} = MATE M{x} {names} SECT 1. ;")
    };
    // The pull on a creeping bar under `PASAPAS`, and the species in a steady state.
    let used = |x: &str| {
        format!(
            "TAB = TABL ; TAB.MODELE = M{x} ; TAB.CARACTERISTIQUES = C{x} ; TAB.BLOCAGES_MECANIQUES = CM ;
             TAB.CHARGEMENT = CHAR MECA (FORC FX 1. B) (EVOL MANU (PROG 0. 4.) (PROG 1. 1.)) ;
             TAB.TEMPS_CALCULES = PROG 0. PAS 1. 4. ; PASAPAS TAB ; W{x} = EXTR (TAB.DEPLACEMENTS.4) UX B ;"
        )
    };
    let steady = "C = RESO ((COND MD CD) ET CL) ((DEPI CL 3.) ET (FORC 'J' 4. B)) ; CB = EXTR C 'NA' B ;";
    let first = ok(&format!(
        "OPTI DIME 3 ELEM SEG2 ; Z = 9. 9. 9. ; A = 0. 0. 0. ; B = 1. 0. 0. ; V = DROI 2 A B ;
         MD = MODE V DIFFUSION INCO 'NA' 'J' BARR ; CD = MATE MD KD 2. CDIF 0.5 SECT 1. ; CL = BLOQ 'NA' A ;
         {} {} CM = (BLOQ UX A) ET (BLOQ UY V) ET (BLOQ UZ V) ;
         F = FORME ; FS = SUIT (COOR 1 V) (COOR 2 V) ;
         OPTI SAUV '{path}' ; SAUV F MD CD CL MX CX MK CK CM FS Z A B V ; {steady} {} {}",
        creep("X", "MAXWELL", "YOUNG 1000. NU 0.3 EM0 400. EM1 600. TR1 2."),
        creep("K", "KELVIN", "YOUNG 1000. NU 0.3 YF1 1500. TF1 2."),
        used("X"),
        used("K"),
    ));
    let back = ok(&format!(
        "OPTI DIME 3 ; OPTI REST '{path}' ; REST ; N = DIME FS ; S = EXTR (EXTR FS 1) 'SCAL' B ; T = TYPE F ;
         G = EXTR MD 'MAIL' ; TASS G ; NZ = NOEU Z ; L1 = MESU G ; DEPL B 'PLUS' (2. 0. 0.) ; L2 = MESU G ;
         FORME F ; L3 = MESU G ; {steady} {} {}",
        used("X"),
        used("K"),
    ));
    std::fs::remove_file(&file).unwrap();
    assert_eq!((back.int("N"), back.real("S"), back.word("T")), (2, 1.0, "CONFIGUR"));
    // `Z`, first when it was made, comes after the three nodes of the model.
    assert_eq!(back.int("NZ"), 4);
    for (name, length) in [("L1", 1.0), ("L2", 3.0), ("L3", 1.0)] {
        close(back.real(name), length, 1e-12);
    }
    close(back.real("CB"), 5.0, 1e-12);
    for name in ["CB", "WX", "WK"] {
        close(back.real(name), first.real(name), 1e-12);
    }
    assert!((back.real("WX") - back.real("WK")).abs() > 1e-5, "the two laws must differ");
}

/// `MATE` knows the names of a species and the full `DIRECTION`, and no spelling
/// that only starts like one of them.
#[test]
fn mate_takes_no_near_name_for_a_species() {
    let plate = format!("{PLATE} MO = MODE V DIFFUSION ORTHOTROPE ;");
    ok(&format!("{plate} MA = MATE MO DIRECTION (1. 1.) KD1 1. KD2 2. CDIF 3. ;"));
    fails(&format!("{plate} MA = MATE MO DIREBOGUS (1. 1.) KD1 1. KD2 2. ;"), Model);
    for name in ["KDBOGUS", "CDIFF", "YOUNG", "ALPHA", "VISCO"] {
        fails(&format!("{LINE} MO = MODE V DIFFUSION ; MA = MATE MO KD 1. {name} 1. ;"), Model);
    }
}
