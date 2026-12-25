//! `OPTI MODE FOUR`, `POIN LIGNE TRAN`, `SPO` and `DECONV`. The closed forms of
//! `DECONV` itself are in `corpus/deconv`.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::ErrorKind;
use std::f64::consts::PI;

/// Cylinder of radius 2 and height 3, with a hole or not; `U` moves every node.
fn harmonic(rank: usize, radius: &str, field: &str) -> gibiane_interp::Report {
    ok(&format!(
        "OPTI DIME 2 ELEM QUA8 MODE FOUR {rank} ;
         A = {radius} 0. ; B = 2. 0. ; L = DROI 3 A B ; V = 0. 3. ; S = L TRAN 4 V ;
         MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 250. NU 0.25 RHO 7. ;
         R = COOR 1 S ; Z = COOR 2 S ; K = RIGI MO MA ;
         {field}
         CL = BLOQ DEPL S ; D = RESO (K ET CL) (DEPI CL U) ;
         W = XTY U (REAC CL D) ; W = ABS W ; SIG = SIGM MO MA D ;
         RZ = MAXI (EXCO SIG SMRZ) ; ZT = MINI (EXCO SIG SMZT) ; RT = MAXI (ABS (EXCO SIG SMRT)) ;"
    ))
}

#[test]
fn a_rigid_solid_stores_no_energy_in_its_first_harmonic() {
    // Translation along the direction of angle 0, then rotation about the other.
    let shift = harmonic(1, "0.", "U = MANU CHPO S 3 UR 1. UT -1. UZ 0. ;");
    let turn = harmonic(1, "0.", "U = (NOMC UR Z) ET (NOMC UT (-1. * Z)) ET (NOMC UZ (-1. * R)) ;");
    assert!(shift.real("W") < 1e-9 && turn.real("W") < 1e-8, "{} {}", shift.real("W"), turn.real("W"));
}

#[test]
fn simple_shear_is_a_first_harmonic() {
    // `u_x = z`: energy `G V`, twice the strain energy, with G = 100.
    let r = harmonic(1, "0.", "U = (NOMC UR Z) ET (NOMC UT (-1. * Z)) ET (MANU CHPO S 1 UZ 0.) ;");
    close(r.real("W"), 100.0 * PI * 4.0 * 3.0, 1e-9);
    close(r.real("RZ"), 100.0, 1e-9);
    close(r.real("ZT"), -100.0, 1e-9);
}

#[test]
fn torsion_is_the_harmonic_0_of_ut() {
    // `UT = r z`: shear stress `G r`, energy `G J H` with `J = pi R^4 / 2`.
    let r = harmonic(0, "0.", "U = (NOMC UT (R * Z)) ET (MANU CHPO S 2 UR 0. UZ 0.) ;");
    close(r.real("W"), 100.0 * PI * 8.0 * 3.0, 1e-9);
    assert!(r.real("RT") < 1e-9);
}

#[test]
fn the_mass_of_a_harmonic_translation_is_the_whole_mass() {
    let r = ok("OPTI DIME 2 ELEM QUA8 MODE FOUR 1 ;
         A = 0. 0. ; B = 2. 0. ; L = DROI 3 A B ; V = 0. 3. ; S = L TRAN 4 V ;
         MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 250. NU 0.25 RHO 7. ;
         CL = (RELA ENSE UR S) ET (RELA ENSE UT S) ET (RELA 1. UR A + 1. UT A) ET (BLOQ UZ S) ;
         M = 1. / (EXTR (RESO ((MASS MO MA) ET CL) (FORC FR 1. A)) UR A) ;");
    close(r.real("M"), 7.0 * PI * 4.0 * 3.0, 1e-8);
}

#[test]
fn harmonics_take_only_what_they_know() {
    const SQUARE: &str = "A = 1. 0. ; B = 2. 0. ; L = DROI 1 A B ; V = 0. 1. ; S = L TRAN 1 V ;";
    fails("OPTI DIME 2 MODE FOUR ;", ErrorKind::Unsupported);
    fails("OPTI DIME 2 MODE FOUR -1 ;", ErrorKind::Value);
    fails("OPTI DIME 3 MODE FOUR 1 ;", ErrorKind::Value);
    let begin = format!("OPTI DIME 2 ELEM QUA4 MODE FOUR 1 ; {SQUARE}");
    fails(&format!("{begin} MO = MODE S THERMIQUE ;"), ErrorKind::Unsupported);
    fails(&format!("{begin} MO = MODE S MECANIQUE ELASTIQUE PLASTIQUE PARFAIT ;"), ErrorKind::Unsupported);
    fails(&format!("{begin} MO = MODE L MECANIQUE ELASTIQUE COQ2 ;"), ErrorKind::Unsupported);
    let field = "MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 1. NU 0. ;
                 U = MANU CHPO S 3 UR 1. UT 1. UZ 0. ;";
    fails(&format!("{begin} {field} G = GRAD MO U ;"), ErrorKind::Unsupported);
    fails(&format!("{begin} {field} G = KSIG MO (SIGM MO MA U) ;"), ErrorKind::Unsupported);
}

#[test]
fn a_thermal_reference_belongs_to_the_harmonic_0() {
    let begin = |rank: usize| {
        format!(
            "OPTI DIME 2 ELEM QUA4 MODE FOUR {rank} ;
             A = 1. 0. ; B = 2. 0. ; L = DROI 1 A B ; V = 0. 1. ; S = L TRAN 1 V ;
             MO = MODE S MECANIQUE ELASTIQUE ; T = MANU CHPO S 1 T 0. ;
             MA = MATE MO YOUN 200. NU 0.25 ALPH 1.E-3"
        )
    };
    for op in ["EPTH", "THET"] {
        fails(&format!("{} TALP 20. ; X = {op} MO MA T ;", begin(1)), ErrorKind::Unsupported);
        ok(&format!("{} ; X = {op} MO MA T ;", begin(1)));
        ok(&format!("{} TALP 20. ; X = {op} MO MA T ;", begin(0)));
    }
}

#[test]
fn a_harmonic_model_survives_a_file() {
    let file = std::env::temp_dir().join(format!("gibiane-four-{}.sauv", std::process::id()));
    let path = file.display();
    let r = ok(&format!(
        "OPTI DIME 2 ELEM QUA4 MODE FOUR 3 SAUV '{path}' REST '{path}' ;
         A = 1. 0. ; B = 2. 0. ; L = DROI 1 A B ; V = 0. 1. ; S = L TRAN 1 V ;
         MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 1. NU 0. ;
         E1 = MAXI (DIAG (RIGI MO MA)) ; SAUV ; OPTI MODE AXIS ; REST ;
         E2 = MAXI (DIAG (RIGI MO MA)) ;"
    ));
    std::fs::remove_file(&file).unwrap();
    assert_eq!(r.real("E1"), r.real("E2"));
}

#[test]
fn a_point_draws_a_line() {
    let r = ok("OPTI DIME 2 ELEM QUA8 ; P = 1. 2. ; V = 0. -6. ; L = P LIGNE TRAN 3 V ;
         N = NBEL L ; K = NBNO L ; Q = L POIN FINAL ; X = COOR 1 Q ; Y = COOR 2 Q ;
         M = L POIN PROC (1. -1.) ; YM = COOR 2 M ;");
    assert_eq!((r.int("N"), r.int("K")), (3, 7));
    assert_eq!((r.real("X"), r.real("Y"), r.real("YM")), (1.0, -4.0, -1.0));
}

#[test]
fn a_spectrum_has_a_curve_for_each_damping() {
    let r = ok("OPTI DIME 2 ; E = EVOL MANU T (PROG 0. PAS 0.01 1.) A (PROG 101 * 2.) ;
         S = SPO E AMOR (PROG 0. 0.05) FREQ (PROG 3. 34.) COUL DEFA ACCE ;
         C1 = EXTR S COUR 1 ; C2 = EXTR S COUR 2 ; F1 = EXTR (EXTR C1 ABSC) 1 ;
         A1 = EXTR (EXTR C1 ORDO) 2 ; A2 = EXTR (EXTR C2 ORDO) 2 ;");
    close(r.real("F1"), 3.0, 1e-12);
    // A step doubles without damping.
    close(r.real("A1"), 4.0, 1e-9);
    close(r.real("A2"), 2.0 * (1.0 + (-PI * 0.05 / (1.0 - 0.0025f64).sqrt()).exp()), 1e-9);
    fails("E = EVOL MANU T (PROG 0. 1.) A (PROG 1. 1.) ; S = SPO E ACCE ;", ErrorKind::Operand);
    fails("E = EVOL MANU T (PROG 0. 1.) A (PROG 1. 1.) ; S = SPO E AMOR (PROG 1.) ACCE ;", ErrorKind::Value);
}

/// Value 1 of the spectrum of an oscillator of 1 Hz damped by one half, under a step.
fn step_spectrum(output: &str) -> f64 {
    ok(&format!(
        "E = EVOL MANU T (PROG 0. PAS 0.001 2.) A (PROG 2001 * 1.) ;
         S = SPO E AMOR (PROG 0.5) FREQ (PROG 1.) {output} ; Y = EXTR (EXTR S ORDO) 1 ;"
    ))
    .real("Y")
}

#[test]
fn a_spectrum_gives_the_four_outputs() {
    let (w, z, k) = (2.0 * PI, 0.5f64, 0.75f64.sqrt());
    let pseudo = 1.0 + (-PI * z / k).exp();
    close(pseudo, 1.16303, 1e-5);
    close(step_spectrum("ACCE"), pseudo, 1e-11);
    close(step_spectrum("VITE"), pseudo / w, 1e-11);
    close(step_spectrum("DEPL"), pseudo / (w * w), 1e-11);
    // `1 - exp(-z x) (cos kx - z/k sin kx)` at `kx = 2 pi / 3`, its first extremum.
    let x = 2.0 * PI / 3.0;
    let absolute = 1.0 - (-z / k * x).exp() * (x.cos() - z / k * x.sin());
    close(step_spectrum("ACCA"), absolute, 1e-11);
    // The response at one time only.
    let at = |t: f64| (1.0 - (-z * w * t).exp() * ((k * w * t).cos() + z / k * (k * w * t).sin())) / (w * w);
    close(step_spectrum("TEMP (PROG 0. 1.) DEPL"), at(1.0), 1e-12);
    close(step_spectrum("TEMP (PROG 0.2) ACCE"), at(0.2) * w * w, 1e-11);
}

#[test]
fn a_spectrum_follows_the_free_vibration_and_every_frequency() {
    let r = ok("E = EVOL MANU T (PROG 0. 0.05 0.1) A (PROG 0. 1. 0.) ;
         D = EXTR (EXTR (SPO E AMOR (PROG 0.) FREQ (PROG 1.) DEPL) ORDO) 1 ;
         R = EVOL MANU T (PROG 0. 1.) A (PROG 0. 1.) ;
         L = SPO R AMOR (PROG 0.5) FREQ (PROG 1.E-7) TEMP (PROG 1.) DEPL ; L = EXTR (EXTR L ORDO) 1 ;
         H = EXTR (EXTR (SPO R AMOR (PROG 0.5) FREQ (PROG 1.E12) ACCE) ORDO) 1 ;");
    close(r.real("D"), 4.0 * (PI * 0.05).sin().powi(2) / ((2.0 * PI).powi(3) * 0.05), 1e-11);
    close(r.real("D"), 0.00789251, 1e-6);
    close(r.real("L"), 1.0 / 6.0, 1e-6);
    close(r.real("H"), 1.0, 1e-6);
}

#[test]
fn default_frequencies_follow_the_signal_and_the_damping() {
    // T = 2 s and DT = 0.01 s: from 0.5 to 50 Hz, 0.5 Hz apart up to 2.5 Hz for a
    // damping of 0.2, then by a factor 1.2; 0.5 Hz apart all along without damping.
    let r = ok("E = EVOL MANU T (PROG 0. PAS 0.01 2.) A (PROG 201 * 1.) ;
         S = SPO E AMOR (PROG 0.2 0. 1.E-18) DEPL ;
         F = EXTR (EXTR S COUR 1) ABSC ; N = DIME F ; F1 = EXTR F 1 ; F4 = EXTR F 4 ; F5 = EXTR F 5 ;
         F6 = EXTR F 6 ; FN = EXTR F N ;
         G = EXTR (EXTR S COUR 2) ABSC ; M = DIME G ; G2 = EXTR G 2 ; GM = EXTR G M ;
         K = DIME (EXTR (EXTR S COUR 3) ABSC) ;");
    assert_eq!((r.int("N"), r.int("M"), r.int("K")), (5 + 16, 100, 100));
    for (name, want) in [("F1", 0.5), ("F4", 2.0), ("F5", 2.5), ("F6", 3.0), ("G2", 1.0), ("GM", 50.0)] {
        close(r.real(name), want, 1e-12);
    }
    close(r.real("FN"), 2.5 * 1.2f64.powi(16), 1e-9);
}

#[test]
fn a_spectrum_refuses_what_has_no_meaning() {
    let ask = |t: &str, a: &str, rest: &str| {
        fails(&format!("E = EVOL MANU T (PROG {t}) A (PROG {a}) ; S = SPO E {rest} ;"), ErrorKind::Value)
    };
    let usual = "AMOR (PROG 0.5) FREQ (PROG 1.) DEPL";
    for (t, a) in
        [("2. 1. 0.", "1. 1. 1."), ("0. 1. 1.", "1. 1. 1."), ("0. 1. 0.5", "1. 1. 1."), ("0.", "1.")]
    {
        ask(t, a, usual);
    }
    for rest in [
        "AMOR (PROG 1.) FREQ (PROG 1.) DEPL",
        "AMOR (PROG 2.) FREQ (PROG 1.) DEPL",
        "AMOR (PROG -0.1) FREQ (PROG 1.) DEPL",
        "AMOR (PROG 0.5) FREQ (PROG 0.) DEPL",
        "AMOR (PROG 0.5) FREQ (PROG -1.) DEPL",
        "AMOR (PROG 0.5) FREQ (PROG 1.E200) DEPL",
        "AMOR (PROG 0.5) FREQ (PROG 1.) TEMP (PROG 1. 0.) DEPL",
        "AMOR (PROG 0.5) DEPL",
    ] {
        ask("0. 1.", "1. 1.", rest);
    }
    // The output is not optional in the notice.
    let mute = "E = EVOL MANU T (PROG 0. 1.) A (PROG 1. 1.) ; S = SPO E AMOR (PROG 0.5) FREQ (PROG 1.) ;";
    fails(mute, ErrorKind::Operand);
}

#[test]
fn a_default_grid_outside_the_floats_is_refused() {
    // The duration overflows, then its inverse.
    for t in ["-1.E308 0. 1.E308", "0. 1.E-310 2.E-310"] {
        let source =
            format!("E = EVOL MANU T (PROG {t}) A (PROG 0. 1. 0.) ; S = SPO E AMOR (PROG 0.5) DEPL ;");
        fails(&source, ErrorKind::Value);
    }
}

#[test]
fn a_spectrum_that_overflows_is_refused() {
    // The step doubles without damping: `w^2 D` and the absolute acceleration are 2.E308.
    let ask = |output: &str| {
        format!(
            "E = EVOL MANU T (PROG 0. 1.) A (PROG 1.E308 1.E308) ;
             S = SPO E AMOR (PROG 0.) FREQ (PROG 1.) {output} ; Y = EXTR (EXTR S ORDO) 1 ;"
        )
    };
    fails(&ask("ACCE"), ErrorKind::Value);
    fails(&ask("ACCA"), ErrorKind::Value);
    let w = 2.0 * PI;
    close(ok(&ask("VITE")).real("Y"), 1e308 / w * 2.0, 1e-11);
    close(ok(&ask("DEPL")).real("Y"), 1e308 / (w * w) * 2.0, 1e-11);
}

#[test]
fn a_spectrum_is_linear_in_a_tiny_signal() {
    let r = ok("E = EVOL MANU T (PROG 0. 1.) A (PROG 1.E-180 1.E-180) ;
         Y = EXTR (EXTR (SPO E AMOR (PROG 0.5) FREQ (PROG 1.) ACCE) ORDO) 1 ;");
    close(r.real("Y"), 1.1630335348216e-180, 1e-12);
}

#[test]
fn a_huge_signal_loses_nothing_of_its_peaks() {
    let ask = |scale: &str, output: &str| {
        let source = format!(
            "E = EVOL MANU T (PROG 0. 1.) A (PROG {scale} {scale}) ;
             Y = EXTR (EXTR (SPO E AMOR (PROG 0.5) FREQ (PROG 1.) {output}) ORDO) 1 ;"
        );
        ok(&source).real("Y")
    };
    for output in ["DEPL", "VITE", "ACCE", "ACCA"] {
        let unit = ask("1.", output);
        for (text, scale) in [("1.E308", 1e308), ("1.E-300", 1e-300)] {
            close(ask(text, output) / scale, unit, 1e-12);
        }
    }
    close(ask("1.E308", "ACCE"), 1.1630335348216e308, 1e-12);
    close(ask("1.E308", "VITE"), 1.1630335348216e308 / (2.0 * PI), 1e-12);
    close(ask("1.E308", "DEPL"), 1.1630335348216e308 / (4.0 * PI * PI), 1e-12);
}

#[test]
fn a_huge_sample_does_not_erase_the_small_ones() {
    let ask = |t: &str, a: &str, rest: &str, wanted: [f64; 4]| {
        for (output, want) in ["DEPL", "VITE", "ACCE", "ACCA"].into_iter().zip(wanted) {
            let source = format!(
                "E = EVOL MANU T (PROG {t}) A (PROG {a}) ;
                 Y = EXTR (EXTR (SPO E AMOR (PROG 0.5) FREQ (PROG 1.) {rest} {output}) ORDO) 1 ;"
            );
            // `close` may be absolute, which says nothing of `1.E-302`.
            let got = ok(&source).real("Y");
            assert!((got - want).abs() <= 1e-12 * want, "{a} {rest} {output}: {got} for {want}");
        }
    };
    let (t, rise, fall) = ("0. 1. 2.", "1.E-300 1.E-300 1.E308", "1.E308 1.E308 1.E-300");
    let half =
        [2.8894260291162554e-302, 1.815479917232551e-301, 1.1406996741435176e-300, 1.2387737651096217e-300];
    ask(t, rise, "TEMP (PROG 0.5)", half);
    ask(
        t,
        fall,
        "TEMP (PROG 0.5)",
        [2.889426029116255e306, 1.815479917232551e307, 1.1406996741435176e308, 1.2387737651096217e308],
    );
    let end =
        [2.5072487426787945e-302, 1.5753508461443893e-301, 9.898221290147356e-301, 9.526056164142029e-301];
    ask(t, rise, "TEMP (PROG 1.)", end);
    let step = [2.945998359096364e306, 1.8510253604849446e307, 1.1630335348215801e308, 1.298436059192275e308];
    ask("0. 1.", "1.E308 1.E308", "", step);
    ask(t, fall, "", step);
    ask(
        t,
        rise,
        "",
        [2.1817825249619406e306, 1.3708543904302045e307, 8.613332164233689e307, 1.0059231919450167e308],
    );
    ask(
        "0. 1.",
        "1.E-300 1.E-300",
        "",
        [2.945998359096364e-302, 1.8510253604849446e-301, 1.16303353482158e-300, 1.298436059192275e-300],
    );
    ask(t, "0. 0. 0.", "", [0.0; 4]);
}

#[test]
fn an_empty_boundary_is_a_mesh_error() {
    let call = "R = DECONV TC FOND MO 'HORI' EV 1. 10. 20. ;";
    let empty = format!("{COLUMN} {} TC . 1 . FRONTIERE = SIDE DIFF SIDE ; {call}", bump(120));
    fails(&empty, ErrorKind::Mesh);
    fails(&format!("{COLUMN} {} FOND = FOND DIFF FOND ; {call}", bump(120)), ErrorKind::Mesh);
    let ground = call.replace("MO 'HORI'", "MO (SOL DIFF SOL) 'HORI'");
    fails(&format!("{COLUMN} {} {ground}", bump(120)), ErrorKind::Mesh);
}

#[test]
fn ground_out_of_range_is_refused() {
    let call = "R = DECONV TC FOND MO 'HORI' EV 1. 10. 20. ;";
    for change in [
        "TC . 1 . YOUNG = 1.E308 ;",
        "TC . 1 . MASSE_VOLUMIQUE = 1.E308 ;",
        "TC . 1 . YOUNG = 1.E308 ; TC . 1 . MASSE_VOLUMIQUE = 1.E-300 ;",
        // The impedance holds, not the forces.
        "TC . 1 . YOUNG = 1.E300 ; TC . 1 . MASSE_VOLUMIQUE = 1.E7 ;
         EV = EVOL MANU T (EXTR EV ABSC) A ((EXTR EV ORDO) * 1.E200) ;",
    ] {
        fails(&format!("{COLUMN} {} {change} {call}", bump(120)), ErrorKind::Value);
    }
    fails(&format!("{COLUMN} {} {}", bump(120), call.replace("1. 10.", "1.E200 1.E200")), ErrorKind::Value);
}

const COLUMN: &str = "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ;
    P0 = 5. 0. ; P1 = 5. -10. ; C0 = 0. 0. ; C1 = 0. -10. ;
    SIDE = DROI 2 P0 P1 ; FOND = DROI 1 C1 P1 ;
    SOL = DALL (DROI 1 C0 P0) SIDE (INVE FOND) (DROI 2 C1 C0) ; MO = MODE SOL MECANIQUE ELASTIQUE ;
    TC = TABLE ; TC . 1 = TABLE ; TC . 1 . FRONTIERE = SIDE ; TC . 1 . MASSE_VOLUMIQUE = 2000. ;
    TC . 1 . POISSON = 0.25 ; TC . 1 . YOUNG = 2.E8 ; TC . 1 . AMORTISSEMENT = 0.05 ;";

fn bump(rest: usize) -> String {
    format!(
        "EV = EVOL MANU T (PROG 0. PAS 0.01 2.) A (PROG {rest} * 0. 1. 3. 5. 3. 1. {} * 0.) ;",
        196 - rest
    )
}

#[test]
fn a_short_rest_warns_and_one_shorter_than_the_waves_is_refused() {
    let call = "R = DECONV TC FOND MO 'HORI' EV 1. 10. 20. ;";
    assert!(ok(&format!("{COLUMN} {} {call}", bump(120))).warnings.is_empty());
    let warned = ok(&format!("{COLUMN} {} {call}", bump(50))).warnings;
    assert!(warned.iter().any(|w| w.contains("50 points au repos")), "{warned:?}");
    // 10 m at 200 m/s take five steps.
    fails(&format!("{COLUMN} {} {call}", bump(3)), ErrorKind::Value);
}

#[test]
fn merged_nodes_of_the_table_are_followed() {
    // The boundary is drawn apart from the mesh, then merged after the table is filled.
    let r = ok(&format!(
        "{COLUMN} {} FREE = P0 LIGNE TRAN 2 (0. -10.) ; TC . 1 . FRONTIERE = FREE ;
         ELIM 1.E-3 (FREE ET SOL) ; TG = TABLE ; TG . 1 = P0 ;
         R = DECONV TC FOND MO 'HORI' EV 1. 10. 20. 'LYSMER' TG ; N = DIME (EXTR (R . ACCE . 1) ORDO) ;",
        bump(120)
    ));
    assert_eq!(r.int("N"), 201);
}

#[test]
fn a_user_procedure_replaces_the_built_in_one() {
    let (report, lines) = listing("DEBPROC DECONV X*'FLOTTANT' ; FINPROC (2. * X) ; Y = DECONV 3. ;");
    assert!(report.error.is_none(), "{lines:?}");
    assert_eq!(report.real("Y"), 6.0);
}

#[test]
fn harmonic_stresses_and_pressures_balance_the_stiffness() {
    // `BSIG` of the stresses is `K U`; `p cos(t)` on the side pushes with `p pi R H`.
    let r = harmonic(
        1,
        "0.5",
        "U = (NOMC UR (R * Z)) ET (NOMC UT (R - Z)) ET (NOMC UZ (Z * Z)) ;
         SIGE = ELAS MO (EPSI MO U) MA ; F1 = BSIG MO SIGE ; W2 = XTY U F1 ;
         SIDE = S COTE 2 ; P = PRES MASS MO 3. SIDE ; UN = MANU CHPO S 1 UR 1. ; PR = ABS (XTY P UN) ;",
    );
    close(r.real("W2"), r.real("W"), 1e-9 * r.real("W"));
    close(r.real("PR"), 3.0 * PI * 2.0 * 3.0, 1e-9);
}

#[test]
fn an_axisymmetric_mesh_takes_vertical_waves_only() {
    let axis = COLUMN.replace("PLAN DEFO", "AXIS");
    let call =
        |direction: &str| format!("{axis} {} R = DECONV TC FOND MO '{direction}' EV 1. 10. 20. ;", bump(120));
    ok(&call("VERT"));
    fails(&call("HORI"), ErrorKind::Unsupported);
}
