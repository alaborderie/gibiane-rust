//! `FLUAGE NORTON` in `PASAPAS`. The closed forms on homogeneous states are in
//! `corpus/soret-norton`; here parts that bend, the order of the scheme, the
//! coupling with conduction, the archive and the words of `MODE`.

mod common;

use common::{Scalars, close, fails, ok};
use gibiane_core::ErrorKind::{Model, Unsupported, Value};

const LAW: &str = "YOUN 1000. NU 0.3 AF1 1.E-4 AF2 4. AF3 0.5 SMAX 1.";

/// A bending part, `MO`, `MA`, `CL` ready and `CB` moving its end.
fn part(mode: &str) -> String {
    let mesh = if mode == "TRID" {
        "OPTI DIME 3 ELEM CUB8 ; L = DROI 4 (0. 0. 0.) (3. 0. 0.) ; S = L TRAN 1 (0. 1. 0.) ;
         V = S VOLU TRAN 1 (0. 0. 1.) ; P0 = 0. 0. 0. ; H0 = POIN V PLAN P0 (0. 1. 0.) (0. 0. 1.) 1.E-6 ;
         H1 = POIN V PLAN (3. 0. 0.) (3. 1. 0.) (3. 0. 1.) 1.E-6 ; CL = BLOQ UX UY UZ H0 ; CB = BLOQ UY H1 ;"
            .to_owned()
    } else {
        let (radial, axial) = if mode == "AXIS" { ("UR", "UZ") } else { ("UX", "UY") };
        format!(
            "OPTI DIME 2 ELEM QUA4 MODE {mode} ; L = DROI 4 (1. 0.) (4. 0.) ; V = L TRAN 2 (0. 1.) ;
             CL = BLOQ {radial} {axial} (COTE 4 V) ; CB = BLOQ {axial} (COTE 2 V) ;"
        )
    };
    format!("{mesh} MO = MODE V MECANIQUE ELASTIQUE ISOTROPE FLUAGE NORTON ; MA = MATE MO {LAW} ;")
}

fn relax(steps: usize, moved: f64) -> String {
    format!(
        "TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = CL ET CB ;
         TAB.CHARGEMENT = CHAR DIMP (DEPI CB {moved:?}) (EVOL MANU (PROG 0. 10.) (PROG 1. 1.)) ;
         TAB.TEMPS_CALCULES = PROG 0. PAS {:?} 10. ; TAB.PRECISION = 1.E-9 ; PASAPAS TAB ;
         R = MAXI (ABS (REAC CB (TAB.DEPLACEMENTS. {steps}))) ; R0 = MAXI (ABS (REAC CB (TAB.DEPLACEMENTS. 0))) ;
         P = MAXI (EXCO (TAB.VARIABLES_INTERNES. {steps}) 'EPSE') ;",
        10.0 / steps as f64
    )
}

/// Bent parts converge, relax, and at the first order.
#[test]
fn bent_parts_relax_at_the_first_order() {
    // The ring is stiffer: what relaxes within a step converges slowly.
    for (mode, moved) in [("PLAN CONT", 0.05), ("PLAN DEFO", 0.05), ("AXIS", 0.01), ("TRID", 0.05)] {
        let [a, b, c] = [20, 40, 80].map(|n| ok(&format!("{} {}", part(mode), relax(n, moved))));
        assert!(a.real("R") < 0.99 * a.real("R0") && a.real("R") > 0.0 && a.real("P") > 0.0, "{mode}");
        let ratio = (a.real("R") - b.real("R")) / (b.real("R") - c.real("R"));
        assert!((1.6..2.4).contains(&ratio), "{mode}: {ratio}");
    }
}

/// One table for conduction and creep on the same mesh: the bar held at both ends
/// is compressed by the heat, then relaxes.
#[test]
fn a_heated_bar_creeps_beside_its_conduction() {
    let r = ok("OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; L = DROI 2 (0. 0.) (1. 0.) ; V = L TRAN 1 (0. 1.) ;
         MT = MODE V THERMIQUE ; MM = MODE V MECANIQUE ELASTIQUE FLUAGE NORTON ;
         MA = (MATE MT K 1. RHO 1. C 1.) ET (MATE MM YOUN 1000. NU 0. ALPH 1.E-4 AF1 1.E-3 AF2 1. AF3 1. SMAX 1.) ;
         CT = BLOQ T V ; CL = (BLOQ UX (COTE 4 V)) ET (BLOQ UX (COTE 2 V)) ET (BLOQ UY L) ;
         TAB = TABL ; TAB.MODELE = MT ET MM ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_THERMIQUES = CT ;
         TAB.BLOCAGES_MECANIQUES = CL ; TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO V 1 T 0. ;
         TAB.CHARGEMENT = CHAR TIMP (DEPI CT 20.) (EVOL MANU (PROG 0. 1. 3.) (PROG 0. 1. 1.)) ;
         TAB.TEMPS_CALCULES = PROG 0. 1. 2. 3. ; TAB.PRECISION = 1.E-10 ; PASAPAS TAB ;
         S1 = MINI (EXCO (TAB.CONTRAINTES. 1) SMXX) ; S3 = MINI (EXCO (TAB.CONTRAINTES. 3) SMXX) ;");
    // Each step of length 1 halves the stress: E AF1 h = 1.
    close(r.real("S1"), -1.0, 1e-7);
    close(r.real("S3"), -0.25, 1e-7);
}

#[test]
fn an_archive_keeps_the_law() {
    let file = std::env::temp_dir().join(format!("gibiane-norton-{}.sauv", std::process::id()));
    let path = file.display();
    let direct = ok(&format!("{} {}", part("PLAN CONT"), relax(5, 0.05)));
    ok(&format!("{} OPTI SAUV '{path}' ; SAUV MO MA CL CB V ;", part("PLAN CONT")));
    let back = ok(&format!("OPTI REST '{path}' ; REST ; {}", relax(5, 0.05)));
    std::fs::remove_file(&file).unwrap();
    assert_eq!(back.real("R"), direct.real("R"));
}

#[test]
fn words_of_mode() {
    let square = "OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; L = DROI 1 (0. 0.) (1. 0.) ; V = L TRAN 1 (0. 1.) ;";
    for words in ["FLUAGE NORTON", "FLUA NORT QUA4"] {
        ok(&format!("{square} MO = MODE V MECANIQUE ELASTIQUE {words} ; Z = ZERO MO VARI ;"));
    }
    for (words, kind) in [
        ("FLUAGE", Unsupported),
        ("FLUAGE POLYNOMIAL", Unsupported),
        ("NORTON", Unsupported),
        ("FLUAGE NORTON POJS", Unsupported),
        ("FLUAGE NORTON MAXWELL", Unsupported),
        ("FLUAGE NORTON PLASTIQUE", Model),
        ("PLASTIQUE FLUAGE NORTON", Model),
        ("ORTHOTROPE FLUAGE NORTON", Model),
        ("FLUAGE NORTON ORTHOTROPE", Model),
    ] {
        fails(&format!("{square} MO = MODE V MECANIQUE ELASTIQUE {words} ;"), kind);
    }
    let e = fails(&format!("{square} MO = MODE L MECANIQUE ELASTIQUE FLUAGE NORTON POUT ;"), Unsupported);
    assert!(e.message.contains("FLUAGE pour POUT"), "{e}");
}

#[test]
fn values_and_settings_out_of_the_law() {
    let start = part("PLAN CONT");
    for (name, value) in
        [("AF1", "-1."), ("AF2", "0."), ("AF3", "0."), ("AF3", "-1."), ("SMAX", "0."), ("NU", "0.5")]
    {
        let e = fails(&format!("{start} M2 = MATE MO {name} {value} ;"), Value);
        assert!(e.message.contains(&format!("FLUAGE NORTON : {name}")), "{e}");
    }
    fails(&format!("{start} M2 = MATE MO AF4 1. ;"), Model);
    let run = relax(5, 0.05);
    fails(
        &format!("{start} {}", run.replace("PASAPAS", "TAB.GRANDS_DEPLACEMENTS = VRAI ; PASAPAS")),
        Unsupported,
    );
    fails(&format!("{start} {}", run.replace("PASAPAS", "TAB.DYNAMIQUE = VRAI ; PASAPAS")), Unsupported);
    // `SMAX` belongs to the material, not to a stress.
    let r =
        ok(&format!("{start} S = MANU CHML MO SMXX 3. SMYY 0. SMZZ 0. SMXY 0. ; J = MAXI (VMIS MO S MA) ;"));
    close(r.real("J"), 3.0, 1e-12);
    let e = fails(&format!("{start} K = KTAN MO (ZERO MO CONT) MA ;"), Unsupported);
    assert!(e.message.contains("KTAN"), "{e}");
    let lacking = start.replace("AF3 0.5", "");
    let e = fails(&format!("{lacking} {run}"), Model);
    assert!(e.message.contains("AF3"), "{e}");
}

/// Creep that keeps the volume, so far beyond the elastic strain that the rounding of
/// the displacements hides the pressure: an answer within `PRECISION` or a refusal,
/// never an unbalanced state.
#[test]
fn creep_whose_pressure_is_lost_in_rounding_is_refused() {
    let ring = |amplitude: &str| {
        format!(
            "OPTI DIME 2 ELEM QUA4 MODE AXIS ; L = DROI 1 (0. 0.) (1. 0.) ; V = L TRAN 1 (0. 1.) ;
             MO = MODE V MECANIQUE ELASTIQUE ISOTROPE FLUAGE NORTON ; F = COTE 3 V ;
             MA = MATE MO YOUN 1000. NU 0.3 AF1 {amplitude} AF2 1. AF3 1. SMAX 10. ;
             TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
             TAB.BLOCAGES_MECANIQUES = (BLOQ UR (COTE 4 V)) ET (BLOQ UZ L) ;
             TAB.CHARGEMENT = CHAR MECA (PRES MASS MO -1. F) (EVOL MANU (PROG 0. 8.) (PROG 1.E-13 1.E-13)) ;
             TAB.TEMPS_CALCULES = PROG 0. 8. ; TAB.PRECISION = 1.E-10 ; PASAPAS TAB ;
             E = EXTR (TAB.DEPLACEMENTS. 1) 'UZ' (POIN F PROC (1. 1.)) ;"
        )
    };
    close(ok(&ring("1.")).real("E"), 1e-13 * (1e-3 + 8.0), 1e-9);
    let e = fails(&ring("1.E10"), Value);
    assert!(e.message.contains("pas de convergence"), "{e}");
}
