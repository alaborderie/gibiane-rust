//! `FLUAGE MAXWELL` and `FLUAGE KELVIN` in `PASAPAS`. `corpus/viscoelasticity`
//! holds the closed forms; here what a corpus of one program cannot say: the
//! archive of the models and the order of the recurrence.

mod common;

use common::{Scalars, close, ok};

const MAXWELL: &str = "YOUN 1000. NU 0.3 EM0 400. EM1 600. TR1 2.";
const KELVIN: &str = "YOUN 1000. NU 0.3 YF1 1500. TF1 2.";

/// A bar of unit length and section.
fn bar(law: &str, material: &str) -> String {
    format!(
        "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 0. 0. ; V = DROI 1 A B ;
         MO = MODE V MECANIQUE ELASTIQUE FLUAGE {law} BARR ; MA = MATE MO {material} SECT 1. ;
         CL = (BLOQ UX A) ET (BLOQ UY V) ET (BLOQ UZ V) ;"
    )
}

/// `PASAPAS` of the model `MO` under a unit traction held until `end`.
fn creep(end: f64, steps: usize) -> String {
    let times: Vec<String> = (0..=steps).map(|i| format!("{:?}", end * i as f64 / steps as f64)).collect();
    format!(
        "TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = CL ;
         TAB.CHARGEMENT = CHAR MECA (FORC FX 1. B) (EVOL MANU (PROG 0. {end:?}) (PROG 1. 1.)) ;
         TAB.TEMPS_CALCULES = PROG {} ; TAB.PRECISION = 1.E-10 ; PASAPAS TAB ;
         U = EXTR (TAB.DEPLACEMENTS.{steps}) UX B ;",
        times.join(" ")
    )
}

/// The archive keeps the law of a model: the restored one creeps as the first.
#[test]
fn saved_models_keep_their_creep_law() {
    for (law, material) in [("MAXWELL", MAXWELL), ("KELVIN", KELVIN)] {
        let file = std::env::temp_dir().join(format!("gibiane-visco-{}-{law}.sauv", std::process::id()));
        let file = file.display();
        let first =
            ok(&format!("{} OPTI SAUV '{file}' ; SAUV MO MA CL B ; {}", bar(law, material), creep(4.0, 4)));
        let second = ok(&format!("OPTI DIME 3 ; OPTI REST '{file}' ; REST ; {}", creep(4.0, 4)));
        std::fs::remove_file(file.to_string()).unwrap();
        assert!(first.real("U") > 1.2e-3, "{law} must creep: {}", first.real("U"));
        close(second.real("U"), first.real("U"), 1e-12);
    }
}

/// One file with a configuration (`GF`), a list of fields (`LC`), an empty one and
/// both creep laws: each comes back as it was.
#[test]
fn one_file_keeps_configurations_field_lists_and_creep_laws() {
    let file = std::env::temp_dir().join(format!("gibiane-visco-{}-waves.sauv", std::process::id()));
    let path = file.display();
    let keep = |x: &str| format!("M{x} = MO ; C{x} = MA ; L{x} = CL ; B{x} = B ; V{x} = V ;");
    let run = |x: &str| format!("MO = M{x} ; MA = C{x} ; CL = L{x} ; B = B{x} ; {}", creep(4.0, 4));
    let save = format!(
        "{} {} {} {} F = FORME ; FS = SUIT (COOR 1 VX) (COOR 2 VX) ; E = VIDE 'LISTCHPO' ;
         OPTI SAUV '{path}' ; SAUV F FS E MX CX LX BX VX MK CK LK BK ;",
        bar("MAXWELL", MAXWELL),
        keep("X"),
        bar("KELVIN", KELVIN),
        keep("K"),
    );
    let maxwell = ok(&format!("{save} {}", run("X"))).real("U");
    let kelvin = ok(&format!("{save} {}", run("K"))).real("U");
    assert!((maxwell - kelvin).abs() > 1e-5, "the two laws must differ: {maxwell} {kelvin}");
    let load = format!("OPTI DIME 3 ; OPTI REST '{path}' ; REST ;");
    let got = ok(&format!(
        "{load} N = DIME FS ; S = EXTR (EXTR FS 1) 'SCAL' BX ; Z = VIDE E ; T = TYPE F ;
         DEPL BX 'PLUS' (2. 0. 0.) ; FORME F ; P = COOR 1 BX ; {}",
        run("X")
    ));
    assert_eq!((got.int("N"), got.logical("Z"), got.word("T")), (2, true, "CONFIGUR"));
    assert_eq!((got.real("S"), got.real("P")), (1.0, 1.0));
    close(got.real("U"), maxwell, 1e-12);
    close(ok(&format!("{load} {}", run("K"))).real("U"), kelvin, 1e-12);
    std::fs::remove_file(file).unwrap();
}

/// A step stress is not a linear strain history: the Maxwell recurrence then
/// converges on the standard linear solid at second order.
#[test]
fn maxwell_creep_is_second_order_in_the_step() {
    let exact = 1.0 / 400.0 - (1.0 / 400.0 - 1.0 / 1000.0) * (-4.0f64 / 5.0).exp();
    let error = |steps| ok(&format!("{} {}", bar("MAXWELL", MAXWELL), creep(4.0, steps))).real("U") - exact;
    let (coarse, fine) = (error(20), error(40));
    assert!((coarse / fine - 4.0).abs() < 0.05, "{coarse:e} {fine:e}");
}

/// The Kelvin recurrence is exact under a constant stress, whatever the step.
#[test]
fn kelvin_creep_is_exact_in_one_step() {
    let got = ok(&format!("{} {}", bar("KELVIN", KELVIN), creep(30.0, 1))).real("U");
    close(got, 1e-3 + (1.0 - (-15.0f64).exp()) / 1500.0, 1e-9);
}

/// `dt / TF = 1e-17`: `exp(-dt/TF)` rounds to 1, the creep it stands for
/// (`dt / (YF TF)`, as large as the elastic strain here) must not.
#[test]
fn kelvin_creeps_over_a_step_tiny_beside_its_time() {
    let got = ok(&format!(
        "{} {} C = MAXI (EXCO (TAB.VARIABLES_INTERNES.1) B1SS) ;",
        bar("KELVIN", "YOUN 1000. NU 0.3 YF1 1.E-14 TF1 1.E17"),
        creep(1.0, 1)
    ));
    close(got.real("U"), 2e-3, 1e-12);
    close(got.real("C"), 1e-3, 1e-12);
}

/// The same step for a Maxwell branch carrying all but `1e-14` of the modulus:
/// it flows by `dt / (E TR)`, about `1e-20`, so the bar stays at `1 / YOUN`.
#[test]
fn maxwell_holds_over_a_step_tiny_beside_its_time() {
    let material = "YOUN 1000. NU 0.3 EM0 1.E-11 EM1 1000. TR1 1.E17";
    let got = ok(&format!("{} {}", bar("MAXWELL", material), creep(1.0, 1)));
    close(got.real("U"), 1e-3, 1e-12);
}
