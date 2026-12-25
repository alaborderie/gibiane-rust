//! `K` and `RHO` given to `MATE` as `EVOLUTION` of the temperature: syntax,
//! refusals, archives. The closed forms are in `corpus/thermal-variable`, the
//! balances in `gibiane-fem/tests/varying.rs`.

mod common;

use common::{Scalars, fails, ok};
use gibiane_core::ErrorKind::{self, IncompatibleConstraints, Model, Operand, Unsupported, Value};

const LAWS: &str = "KT = EVOL MANU 'T' (PROG -10. 0. 5. 90.) 'K' (PROG 3. 2. 1. 0.5) ;
    RT = EVOL MANU 'T' (PROG -10. 90.) 'RHO' (PROG 1. 3.) ;";
const PHASE: &str = "MATE MO 'K' KT 'RHO' RT 'C' 2. 'TPHA' 10. 'QLAT' 4.";

/// A unit square of two elements under a uniform source of 1 per unit volume.
fn plate(formulation: &str, setup: &str, material: &str) -> String {
    format!(
        "OPTI DIME 2 ELEM TRI3 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ; S = L TRAN 1 (0. 1.) ;
         MO = MODE S {formulation} ; {LAWS} {setup} MA = {material} ;"
    )
}

fn heated(end: f64) -> String {
    format!(
        "TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
         EV = EVOL MANU (PROG 0. 1000.) (PROG 1. 1.) ; TAB.CHARGEMENT = CHAR 'Q' (SOUR MO 1. S MA) EV ;
         TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO S 1 T 0. ;
         TAB.TEMPS_CALCULES = PROG 0. PAS {} {end:?} ; PASAPAS TAB ;
         TA = EXTR (TAB.TEMPERATURES. 10) T A ;",
        end / 10.0
    )
}

#[track_caller]
fn refused(source: &str, kind: ErrorKind, word: &str) {
    let e = fails(source, kind);
    assert!(e.to_string().contains(word), "{e}");
}

/// `RHO = 1.2 + 0.02 T`: `2 (1.2 T + 0.01 T^2)` is stored up to `T`, and
/// `4 RHO(10) = 5.6` at the transition.
#[test]
fn sensible_and_latent_heat_use_the_density_of_their_temperature() {
    for (end, t) in [(12.0_f64, None), (28.0, Some(10.0)), (31.6, Some(10.0)), (100.0, None)] {
        let r = ok(&format!("{} {}", plate("THERMIQUE PHASE", "", PHASE), heated(end)));
        let latent = if end > 26.0 { 5.6 } else { 0.0 };
        let expected = t.unwrap_or_else(|| (-1.2 + (1.44 + 0.02 * (end - latent)).sqrt()) / 0.02);
        assert!((r.real("TA") - expected).abs() < 1e-7, "{end}: {} != {expected}", r.real("TA"));
    }
}

#[test]
fn curves_survive_an_archive() {
    let file = std::env::temp_dir().join(format!("gibiane-variable-{}.sauv", std::process::id()));
    let path = file.display();
    let direct = ok(&format!("{} {}", plate("THERMIQUE PHASE", "", PHASE), heated(100.0)));
    ok(&format!("{} OPTI SAUV '{path}' ; SAUV S MO MA A ;", plate("THERMIQUE PHASE", "", PHASE)));
    let restored = ok(&format!("OPTI REST '{path}' ; REST ; {}", heated(100.0)));
    std::fs::remove_file(&file).unwrap();
    assert_eq!(direct.real("TA"), restored.real("TA"));
}

#[test]
fn mate_refuses_what_it_cannot_follow() {
    let mate = |setup: &str, material: &str| plate("THERMIQUE", setup, material);
    refused(&mate("", "MATE MO 'K' KT 'RHO' RT 'C' KT"), Unsupported, "parametre C variable");
    refused(&mate("", "MATE MO 'K' RT"), Operand, "parametre K variable");
    refused(&mate("NU = EVOL MANU (PROG 0. 1.) (PROG 1. 1.) ;", "MATE MO 'K' NU"), Operand, "'T'");
    refused(&mate("", "MATE MO 'K' (KT ET KT)"), Operand, "d'une seule courbe");
    refused(&mate("", "MATE MO 'K' KT 'K' 1."), Operand, "deux fois");
    let one = "NU = EVOL MANU 'T' (PROG 1.) 'K' (PROG 1.) ;";
    refused(&mate(one, "MATE MO 'K' NU"), Value, "au moins deux");
    let axes = "MATE MO 'DIRECTION' A 'K1' KT 'K2' 1.";
    refused(&plate("THERMIQUE ORTHOTROPE", "", axes), Unsupported, "K1");
    let solid = "MATE MO 'YOUN' 1. 'NU' 0.3 'RHO' RT";
    refused(&plate("MECANIQUE ELASTIQUE", "", solid), Unsupported, "RHO variable");
    refused(&plate("MECANIQUE ELASTIQUE", "", "MATE MO 'K' KT"), Model, "K inconnu");
}

/// Only `PASAPAS` follows the temperature: nothing else takes a value at random.
#[test]
fn other_operators_refuse_a_variable_material() {
    let made = |after: &str| format!("{} {after}", plate("THERMIQUE", "", "MATE MO 'K' KT 'RHO' RT 'C' 2."));
    for operator in ["COND MO MA", "CAPA MO MA", "MA * 2.", "2. * MA", "MA + MA", "MA - MA", "- MA"] {
        fails(&made(&format!("X = {operator} ;")), Unsupported);
    }
    // One parameter alone cannot be read as a constant.
    fails(&made("X = EXCO 'K' MA ;"), Value);
    let twice = "MB = MATE MO 'K' 1. ; MA = MA ET MB ;";
    refused(&made(&format!("{twice} {}", heated(1.0))), Operand, "K donne deux fois");
    let tied = "RE = RELA 1. T A - 1. T B ;";
    let table = heated(1.0).replace("PASAPAS TAB", "TAB.BLOCAGES_THERMIQUES = RE ; PASAPAS TAB");
    refused(&made(&format!("{tied} {table}")), Unsupported, "blocage simple");
}

/// Steps so short that one unit in the last place of 280 K stores more than the
/// precision asked: the residual cannot go lower, and the heat is still counted.
#[test]
fn short_steps_at_high_temperature_converge() {
    let q = 100.0;
    let from = 280.0;
    // `RHO = 1100 - 2.5 (T - 250)`, or 1025 at any temperature; `C = 2000`.
    let rise = |varies: bool, t: f64| {
        let heat = q * t / 2000.0;
        if varies { (1025.0 - (1025.0_f64.powi(2) - 5.0 * heat).sqrt()) / 2.5 } else { heat / 1025.0 }
    };
    for (rho, varies) in [("RT", true), ("1025.", false)] {
        for (formulation, latent) in [("THERMIQUE", ""), ("THERMIQUE PHASE", "'TPHA' 300. 'QLAT' 1.E5")] {
            for (elements, dt, steps) in [(4, 0.001, 200), (64, 0.001, 20), (4, 0.00025, 80), (4, 0.01, 20)] {
                let end = dt * f64::from(steps);
                let r = ok(&format!(
                    "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 1. ; S = DROI {elements} A B ;
                     RT = EVOL MANU 'T' (PROG 250. 290. 310.) 'RHO' (PROG 1100. 1000. 950.) ;
                     MO = MODE S {formulation} ; MA = MATE MO 'K' 1.6 'RHO' {rho} 'C' 2000. {latent} ;
                     TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
                     EV = EVOL MANU (PROG 0. 1000.) (PROG 1. 1.) ;
                     TAB.CHARGEMENT = CHAR 'Q' (SOUR MO {q:?} S MA) EV ;
                     TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO S 1 T {from:?} ;
                     TAB.TEMPS_CALCULES = PROG 0. PAS {dt:?} {end:?} ; PASAPAS TAB ;
                     TA = EXTR (TAB.TEMPERATURES. {steps}) T A ; TB = EXTR (TAB.TEMPERATURES. {steps}) T B ;"
                ));
                let expected = rise(varies, end);
                for t in [r.real("TA"), r.real("TB")] {
                    let gained = t - from;
                    assert!(
                        (gained - expected).abs() < 1e-5 * expected,
                        "{rho} {formulation} {elements} {dt}: {gained:e} != {expected:e}"
                    );
                }
            }
        }
    }
}

/// Nodes held at their transition, then steps of 1e-5 s: what rounds there is
/// the liquid fraction.
#[test]
fn short_steps_in_a_transition_converge() {
    for rho in ["RT", "1025."] {
        let r = ok(&format!(
            "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 1. ; S = DROI 16 A B ;
             RT = EVOL MANU 'T' (PROG 250. 290. 310.) 'RHO' (PROG 1100. 1000. 950.) ;
             MO = MODE S THERMIQUE PHASE ; MA = MATE MO 'K' 1.6 'RHO' {rho} 'C' 2000. 'TPHA' 300. 'QLAT' 1.E5 ;
             TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
             EV = EVOL MANU (PROG 0. 1000.) (PROG 1. 1.) ; TAB.CHARGEMENT = CHAR 'Q' (SOUR MO 100. S MA) EV ;
             TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO S 1 T 299.99 ;
             TAB.TEMPS_CALCULES = (PROG 0. 500.) ET (PROG 500.00001 PAS 1.E-5 500.0002) ; PASAPAS TAB ;
             TA = EXTR (TAB.TEMPERATURES. 20) T A ;"
        ));
        assert!((r.real("TA") - 300.0).abs() < 1e-9, "{rho}: {}", r.real("TA"));
    }
}

/// Two bars sharing a node, one of them with a capacity of 1e10: what is left
/// at the free end of the other is checked at its own scale.
#[test]
fn a_large_capacity_does_not_hide_another_node() {
    for capacity in [1.0, 1e10] {
        let r = ok(&format!(
            "OPTI DIME 1 ELEM SEG2 ; PA = POIN 0. ; PM = POIN 1. ; PB = POIN 2. ;
             L1 = DROI 1 PA PM ; L2 = DROI 1 PM PB ;
             KT = EVOL MANU 'T' (PROG 250. 285. 285.0001 350.) 'K' (PROG 1. 1. 1. 1.) ;
             R1 = EVOL MANU 'T' (PROG 250. 285. 285.0001 350.) 'RHO' (PROG 1. 1. 1. 1.) ;
             R2 = EVOL MANU 'T' (PROG 250. 285. 285.0001 350.) 'RHO' (PROG 1. 1. 2. 2.) ;
             MOD1 = MODE L1 THERMIQUE PHASE ; MOD2 = MODE L2 THERMIQUE PHASE ;
             MAT1 = MATE MOD1 'K' KT 'RHO' R1 'C' {capacity:?} 'TPHA' 295. 'QLAT' 50. ;
             MAT2 = MATE MOD2 'K' KT 'RHO' R2 'C' 1. 'TPHA' 305. 'QLAT' 80. ;
             EV = EVOL MANU (PROG 0. 1.) (PROG 1. 1.) ;
             TAB = TABL ; TAB.MODELE = MOD1 ET MOD2 ; TAB.CARACTERISTIQUES = MAT1 ET MAT2 ;
             TAB.CHARGEMENT = CHAR 'Q' (MANU CHPO (MANU POI1 PB) 1 Q 50.) EV ;
             TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO (L1 ET L2) 1 T 285. ;
             TAB.TEMPS_CALCULES = PROG 0. PAS 1.E-6 1.E-6 ; PASAPAS TAB ;
             TB = EXTR (TAB.TEMPERATURES. 1) T PB ; TM = EXTR (TAB.TEMPERATURES. 1) T PM ;"
        ));
        // Half of the second bar at PB: its heat, and what it conducts to PM.
        let (b, m) = (r.real("TB") - 285.0, r.real("TM") - 285.0);
        let stored = 0.5 * (b + 5000.0 * b * b);
        let balance = stored + 1e-6 * (b - m) - 5e-5;
        assert!(b > 0.0 && b < 1e-4 && balance.abs() < 1e-11, "{capacity:e}: {b:e} {balance:e}");
    }
}

/// A wall of two elements between two imposed temperatures.
fn wall(table: &str, conditions: &str) -> String {
    format!(
        "OPTI DIME 1 ELEM SEG2 ; P1 = POIN 0. ; P2 = POIN 1. ; BAR = DROI 2 P1 P2 ;
         KT = EVOL MANU 'T' {table} ; MO = MODE BAR THERMIQUE ; MA = MATE MO 'K' KT ;
         {conditions}
         EV = EVOL MANU (PROG 0. 10.) (PROG 1. 1.) ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_THERMIQUES = BL ;
         TAB.CHARGEMENT = CHAR 'TIMP' TI EV ;
         TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO BAR 1 T 260. ;
         TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;
         TM = EXTR (TAB.TEMPERATURES. 1) T (POIN BAR PROC (POIN 0.5)) ;"
    )
}

const ENDS: &str = "B0 = BLOQ 'T' P1 ; B1 = BLOQ 'T' P2 ; BL = B0 ET B1 ;
    TI = (DEPI B0 260.) ET (DEPI B1 340.) ;";

/// `K` jumps to 2^47 just under the temperature imposed at one end. One unit in
/// the last place of that temperature moves 8 W, but it is imposed: it excuses
/// nothing in the middle. `theta = u + u^2 / (2 w)` with `u = T - 260` below
/// the jump, and half of the whole integral in the middle.
#[test]
fn an_imposed_temperature_on_a_steep_table_hides_no_imbalance() {
    let (a, top) = (339.999_999_999_999_8_f64, (1_u64 << 47) as f64);
    let width = a - 260.0;
    let total = 1.5 * width + (340.0 - a) * (2.0 + top) / 2.0;
    let theta = |t: f64| (t - 260.0) + (t - 260.0).powi(2) / (2.0 * width);
    let table = format!("(PROG 250. 260. {a:?} 340.) 'K' (PROG 1. 1. 2. {top:?})");
    let reversed = "B0 = BLOQ 'T' P2 ; B1 = BLOQ 'T' P1 ; BL = B0 ET B1 ;
        TI = (DEPI B0 260.) ET (DEPI B1 340.) ;";
    for conditions in [ENDS, reversed] {
        for start in ["260.", "310.", "340."] {
            let source = wall(&table, conditions).replace("BAR 1 T 260.", &format!("BAR 1 T {start}"));
            let left = 4.0 * theta(ok(&source).real("TM")) - 2.0 * total;
            assert!(left.abs() < 1e-9, "{start}: {left:e} W");
        }
    }
    // The same while the middle node melts: it stores half a unit of volume,
    // `C dT` and the latent heat.
    for (heat, start) in [(20.0, 260.0), (50.0, 310.0), (200.0, 340.0)] {
        let source = wall(&table, ENDS)
            .replace("THERMIQUE ;", "THERMIQUE PHASE ;")
            .replace("'K' KT ;", &format!("'K' KT 'RHO' 1. 'C' 1. 'TPHA' 280. 'QLAT' {heat:?} ;"))
            .replace("BAR 1 T 260.", &format!("BAR 1 T {start:?}"));
        let t = ok(&source).real("TM");
        let latent = if start <= 280.0 { heat } else { 0.0 };
        let left = 2.0 * total - 4.0 * theta(t) - 0.5 * (t - start + latent);
        assert!(t > 280.0 && left.abs() < 1e-9, "{heat} {start}: {t} {left:e} W");
    }
}

/// Two elements from 260 K, heated by `q` at the other end, where `K` rises from 2
/// to `top` over `ulps` units in the last place under 340 K. Gives the temperatures
/// of the middle and of the end, or the refusal of `PASAPAS`.
fn jump(ulps: f64, top: f64, q: f64, start: f64) -> Result<[f64; 2], String> {
    let below = 340.0 - ulps * 2.0_f64.powi(-44);
    let table = format!("(PROG 250. 260. {below:?} 340. 400.) 'K' (PROG 1. 1. 2. {top:?} {top:?})");
    let source = wall(&table, "BL = BLOQ 'T' P1 ; TI = DEPI BL 260. ;")
        .replace(
            "'TIMP' TI EV",
            &format!("'TIMP' TI EV 'ET' (CHAR 'Q' (MANU CHPO (MANU POI1 P2) 1 Q {q:?}) EV)"),
        )
        .replace("BAR 1 T 260.", &format!("BAR 1 T {start:?}"));
    let (r, _) = common::listing(&format!("{source} TE = EXTR (TAB.TEMPERATURES. 1) T P2 ;"));
    match &r.error {
        None => Ok([r.real("TM"), r.real("TE")]),
        Some(e) => Err(e.to_string()),
    }
}

/// Starting on a jump of `K`, where one unit in the last place moves 16 W, is no
/// reason to stay there: `theta` is 5 and 10 in the middle and at the end.
#[test]
fn a_start_on_a_steep_table_is_not_a_solution() {
    let top = (1_u64 << 47) as f64;
    for ulps in [4.0, 32.0, 128.0] {
        let width = 80.0 - ulps * 2.0_f64.powi(-44);
        let exact = |theta: f64| 260.0 + width * ((1.0 + 2.0 * theta / width).sqrt() - 1.0);
        for start in [260.0, 300.0, 340.0] {
            let [middle, end] = jump(ulps, top, 10.0, start).unwrap();
            assert!((middle - exact(5.0)).abs() < 1e-9, "{ulps} {start}: {middle}");
            assert!((end - exact(10.0)).abs() < 1e-9, "{ulps} {start}: {end}");
        }
    }
}

/// Whatever the power, the start and the table: the powers balance, or `PASAPAS`
/// refuses. It must refuse where 340 K itself is on the way, as no `f64` balances
/// the powers there.
#[test]
fn a_steep_table_gives_a_balance_or_a_refusal() {
    for ulps in [4.0, 32.0, 128.0, 2.0_f64.powi(20)] {
        for top in [100.0, 1e10, (1_u64 << 47) as f64] {
            let width = ulps * 2.0_f64.powi(-44);
            let theta = |t: f64| {
                let (u, h) = (t.min(340.0 - width) - 260.0, (t.min(340.0) - (340.0 - width)).max(0.0));
                u + u * u / (2.0 * (80.0 - width))
                    + 2.0 * h
                    + (top - 2.0) * h * h / (2.0 * width)
                    + top * (t - 340.0).max(0.0)
            };
            for q in [10.0, 100.0, 136.0, 200.0, 400.0] {
                for start in [260.0, 330.0, 340.0] {
                    let case = format!("{ulps} {top:e} {q} {start}");
                    match jump(ulps, top, q, start) {
                        Ok([m, e]) => {
                            let left =
                                (2.0 * theta(m) - q).abs().max((2.0 * (theta(e) - theta(m)) - q).abs());
                            assert!(left < 1e-2, "{case}: {left:e} W");
                        }
                        Err(e) => {
                            assert!(e.contains("pas de convergence"), "{case}: {e}");
                            assert!(top > 1e13 && q > 110.0, "{case}: refused");
                        }
                    }
                }
            }
            if top > 1e13 && ulps == 128.0 {
                assert!(jump(ulps, top, 400.0, 340.0).is_err());
            }
        }
    }
}

/// One element whose `K` jumps from 2 to 2^47 within 4 units in the last place of
/// 340 K, held at `cold`, heated by `q` at the free end and by `held` at the held
/// one. Gives the temperature of the free end, or the refusal of `PASAPAS`.
fn loaded_support(cold: f64, q: f64, held: f64) -> Result<f64, String> {
    let below = 340.0 - 4.0 * 2.0_f64.powi(-44);
    let top = (1_u64 << 47) as f64;
    let table = format!("(PROG 250. 260. {below:?} 340. 400.) 'K' (PROG 1. 1. 2. {top:?} {top:?})");
    let load = |p: &str, q: f64| format!("(CHAR 'Q' (MANU CHPO (MANU POI1 {p}) 1 Q {q:?}) EV)");
    let source = wall(&table, &format!("BL = BLOQ 'T' P1 ; TI = DEPI BL {cold:?} ;"))
        .replace("DROI 2 P1 P2", "DROI 1 P1 P2")
        .replace("'TIMP' TI EV", &format!("'TIMP' TI EV 'ET' {} 'ET' {}", load("P2", q), load("P1", held)))
        .replace("BAR 1 T 260.", "BAR 1 T 340.")
        .replace("T (POIN BAR PROC (POIN 0.5))", "T P2");
    let (r, _) = common::listing(&source);
    match &r.error {
        None => Ok(r.real("TM")),
        Some(e) => Err(e.to_string()),
    }
}

/// A power brought to the held end goes to its support: the free end keeps its
/// temperature to the last digit. `theta = 119` there, from 260 K.
#[test]
fn a_load_on_the_support_hides_no_imbalance() {
    let width = 80.0 - 4.0 * 2.0_f64.powi(-44);
    let exact = 260.0 + width * ((1.0 + 238.0 / width).sqrt() - 1.0);
    let alone = loaded_support(260.0, 119.0, 0.0).unwrap();
    assert!((alone - exact).abs() < 1e-9 && (exact - 339.499216).abs() < 1e-6, "{alone} != {exact}");
    for held in [1.0, 4e5, 5.1e5, 1e6, -1e6, 1e12] {
        assert_eq!(loaded_support(260.0, 119.0, held), Ok(alone), "{held}");
    }
}

/// 3 W into a support at 340 K need a third of a unit in the last place: no `f64`
/// conducts them, and 340 K, which conducts nothing, is no answer.
#[test]
fn a_falling_residual_is_not_a_stalled_one() {
    for held in [0.0, 1.0, 1e6, 1e12] {
        let e = loaded_support(340.0, 3.0, held).unwrap_err();
        assert!(e.contains("pas de convergence"), "{held}: {e}");
    }
}

/// Nor does a load beyond the support, in a bar that only the held node connects
/// to the first: 1e12 W go through it, and the 3 W are still not conducted.
#[test]
fn a_load_beyond_the_support_hides_no_imbalance() {
    let top = (1_u64 << 47) as f64;
    let solve = |cold: f64, q: f64, far: f64| {
        let (r, _) = common::listing(&format!(
            "OPTI DIME 1 ELEM SEG2 ; P0 = POIN -1. ; P1 = POIN 0. ; P2 = POIN 1. ;
             L0 = DROI 1 P0 P1 ; L1 = DROI 1 P1 P2 ; S = L0 ET L1 ;
             KT = EVOL MANU 'T' (PROG 250. 260. {:?} 340. 400.) 'K' (PROG 1. 1. 2. {top:?} {top:?}) ;
             M0 = MODE L0 THERMIQUE ; M1 = MODE L1 THERMIQUE ;
             B0 = BLOQ 'T' P1 ; EV = EVOL MANU (PROG 0. 10.) (PROG 1. 1.) ;
             TAB = TABL ; TAB.MODELE = M0 ET M1 ;
             TAB.CARACTERISTIQUES = (MATE M0 'K' 1.E12) ET (MATE M1 'K' KT) ; TAB.BLOCAGES_THERMIQUES = B0 ;
             TAB.CHARGEMENT = CHAR 'TIMP' (DEPI B0 {cold:?}) EV
                 'ET' (CHAR 'Q' (MANU CHPO (MANU POI1 P2) 1 Q {q:?}) EV)
                 'ET' (CHAR 'Q' (MANU CHPO (MANU POI1 P0) 1 Q {far:?}) EV) ;
             TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO S 1 T 340. ;
             TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;
             TE = EXTR (TAB.TEMPERATURES. 1) T P2 ;",
            340.0 - 4.0 * 2.0_f64.powi(-44)
        ));
        r.error.as_ref().map_or_else(|| Ok(r.real("TE")), |e| Err(e.to_string()))
    };
    for far in [1e6, 1e12] {
        let t = solve(260.0, 119.0, far).unwrap();
        assert!((t - 339.499_216_299).abs() < 1e-8, "{far:e}: {t}");
        assert!(solve(340.0, 3.0, far).unwrap_err().contains("pas de convergence"), "{far:e}");
    }
}

/// 3 W into P2, next to a support at 340 K on a steep table: no `f64` conducts
/// them. A weak bar connects P2 to P3, which receives `far` W beside a support of
/// its own, `cold` K. Gives the temperature of P2 at the last of `times`.
fn beside_a_strong_load(
    far: f64,
    [near, strong, cold, theta]: [&str; 4],
    times: &str,
) -> Result<f64, String> {
    // Steady states ignore `theta`.
    let heat = if theta == "1." { "" } else { "'RHO' 1. 'C' 1." };
    let top = (1_u64 << 47) as f64;
    let (r, _) = common::listing(&format!(
        "OPTI DIME 1 ELEM SEG2 ; P1 = POIN 0. ; P2 = POIN 1. ; P3 = POIN 2. ; P4 = POIN 3. ;
         L1 = DROI 1 P1 P2 ; L2 = DROI 1 P3 P4 ; L3 = DROI 1 P2 P3 ;
         KT = EVOL MANU 'T' (PROG 250. 260. {:?} 340. 400.) 'K' (PROG 1. 1. 2. {top:?} {top:?}) ;
         M1 = MODE L1 THERMIQUE ; M2 = MODE L2 THERMIQUE ; M3 = MODE L3 THERMIQUE ;
         B1 = BLOQ 'T' P1 ; B4 = BLOQ 'T' P4 ; TI = PROG 0. 1. 2. ;
         TAB = TABL ; TAB.MODELE = M1 ET M2 ET M3 ;
         TAB.CARACTERISTIQUES = (MATE M1 'K' KT {heat}) ET (MATE M2 'K' {far:?} {heat}) ET (MATE M3 'K' 1. {heat}) ;
         TAB.BLOCAGES_THERMIQUES = B1 ET B4 ;
         TAB.CHARGEMENT = CHAR 'TIMP' (DEPI B1 340.) (EVOL MANU TI (PROG 1. 1. 1.))
             'ET' (CHAR 'TIMP' (DEPI B4 1.) (EVOL MANU TI (PROG {cold})))
             'ET' (CHAR 'Q' (MANU CHPO (MANU POI1 P2) 1 Q 3.) (EVOL MANU TI (PROG {near})))
             'ET' (CHAR 'Q' (MANU CHPO (MANU POI1 P3) 1 Q {far:?}) (EVOL MANU TI (PROG {strong}))) ;
         TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO (L1 ET L2) 1 T 340. ;
         TAB.TEMPS_CALCULES = PROG {times} ; TAB.RELAXATION_THETA = {theta} ; PASAPAS TAB ;
         TE = EXTR (TAB.TEMPERATURES. ((DIME (TAB.TEMPERATURES)) - 1)) T P2 ;",
        340.0 - 4.0 * 2.0_f64.powi(-44)
    ));
    r.error.as_ref().map_or_else(|| Ok(r.real("TE")), |e| Err(e.to_string()))
}

/// The power of another free node of the same body, at the same time or at an
/// earlier one, does not hide the load of a node.
#[test]
fn a_strong_load_on_another_free_node_hides_no_load() {
    let refused = |result: Result<f64, String>, case: &str| match result {
        Err(e) => assert!(e.contains("pas de convergence"), "{case}: {e}"),
        Ok(t) => panic!("{case}: {t}"),
    };
    let steady = ["1. 1. 1.", "1. 1. 1.", "339. 339. 339.", "1."];
    let earlier = ["0. 0. 1.", "1. 1. 0.", "339. 339. 340.", "1."];
    // Half of a load that has just ceased acts in a step of Crank-Nicolson.
    let ceased = ["1. 0. 0.", "1. 1. 1.", "339. 339. 339.", "0.5"];
    for far in [1.25e6, 1.4e7, 1.5e7, 2e7, 1e9, 1e12] {
        refused(beside_a_strong_load(far, steady, "0. 1."), &format!("{far:e} W now"));
        refused(beside_a_strong_load(far, earlier, "0. 1. 2."), &format!("{far:e} W before"));
        refused(beside_a_strong_load(far, ceased, "0. 1."), &format!("{far:e} W, ceased"));
    }
    // Without the 3 W nothing is left to hide.
    let idle = ["0. 0. 0.", "1. 1. 1.", "339. 339. 339.", "1."];
    assert_eq!(beside_a_strong_load(1.5e7, idle, "0. 1."), Ok(340.0));
}

/// Along a strip heated at one corner and held at the other, the flow fades below
/// any rounding: those nodes have no power of their own to compare with, and the
/// strip is as hot as the heated side has left it. They have no load either, which
/// is why what they leave may be compared with the body.
#[test]
fn a_flow_that_fades_away_converges() {
    for kind in ["QUA4", "TRI3"] {
        for (k, cold, n) in
            [("1. 1.", 20.0, 20), ("1. 1.", 300.0, 20), ("400. 300.", 300.0, 20), ("400. 300.", 20.0, 40)]
        {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM {kind} ; A = 0. 0. ; B = 0. 1. ; L = DROI 4 A B ; S = L TRAN {n} (10. 0.) ;
                 KT = EVOL MANU 'T' (PROG 0. 5000.) 'K' (PROG {k}) ;
                 MO = MODE S THERMIQUE ; MA = MATE MO 'K' KT ;
                 B0 = BLOQ 'T' A ; EV = EVOL MANU (PROG 0. 10.) (PROG 1. 1.) ;
                 TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_THERMIQUES = B0 ;
                 TAB.CHARGEMENT = CHAR 'TIMP' (DEPI B0 {cold:?}) EV
                     'ET' (CHAR 'Q' (MANU CHPO (MANU POI1 B) 1 Q 50.) EV) ;
                 TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO S 1 T {cold:?} ;
                 TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ; T1 = TAB.TEMPERATURES. 1 ;
                 TB = EXTR T1 T B ; TC = EXTR T1 T (S POIN PROC (10. 0.)) ; TD = EXTR T1 T (S POIN PROC (10. 1.)) ;"
            ));
            let (hot, ends) = (r.real("TB"), [r.real("TC"), r.real("TD")]);
            assert!((ends[0] - ends[1]).abs() < 1e-8, "{kind} {k} {cold}: {ends:?}");
            assert!(cold < ends[0] && ends[0] < hot, "{kind} {k} {cold}: {ends:?} {hot}");
        }
    }
}

/// Steps so long that a bar ends at the temperature of its support: nothing goes
/// through it any more, and rounding is compared with what did.
#[test]
fn a_bar_at_rest_converges() {
    for from in [0.0, 300.0] {
        let r = ok(&format!(
            "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 1. ; S = DROI 50 A B ;
             KT = EVOL MANU 'T' (PROG -1000. 0. 5000.) 'K' (PROG 400. 400. 200.) ;
             MO = MODE S THERMIQUE ; MA = MATE MO 'K' KT 'RHO' 1000. 'C' 1000. ;
             B0 = BLOQ 'T' A ; EV = EVOL MANU (PROG 0. 1.E9) (PROG 1. 1.) ;
             TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_THERMIQUES = B0 ;
             TAB.CHARGEMENT = CHAR 'TIMP' (DEPI B0 {:?}) EV ;
             TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO S 1 T {from:?} ;
             TAB.TEMPS_CALCULES = PROG 0. PAS 1.E6 5.E6 ; PASAPAS TAB ; TB = EXTR (TAB.TEMPERATURES. 5) T B ;",
            from + 1.0
        ));
        assert!((r.real("TB") - from - 1.0).abs() < 1e-12, "{from}: {}", r.real("TB"));
    }
}

/// The same for a zone of constant `K`, next to one with a table.
#[test]
fn a_large_constant_conductivity_hides_no_imbalance() {
    for (top, solved) in [(1.0, true), (1e6, true), ((1_u64 << 47) as f64, false)] {
        for start in [260.0, 340.0] {
            let source = format!(
                "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; M = POIN 0.5 ; B = POIN 1. ;
                 L1 = DROI 2 A M ; L2 = DROI 2 M B ; S = L1 ET L2 ;
                 KT = EVOL MANU 'T' (PROG 200. 260. 340. 1000.) 'K' (PROG 1. 1. 2. 2.) ;
                 M1 = MODE L1 THERMIQUE ; M2 = MODE L2 THERMIQUE ;
                 B0 = BLOQ 'T' A ; EV = EVOL MANU (PROG 0. 10.) (PROG 1. 1.) ;
                 TAB = TABL ; TAB.MODELE = M1 ET M2 ;
                 TAB.CARACTERISTIQUES = (MATE M1 'K' KT) ET (MATE M2 'K' {top:?}) ;
                 TAB.BLOCAGES_THERMIQUES = B0 ;
                 TAB.CHARGEMENT = CHAR 'TIMP' (DEPI B0 260.) EV 'ET' (CHAR 'Q' (MANU CHPO (MANU POI1 B) 1 Q 100.) EV) ;
                 TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO S 1 T {start:?} ;
                 TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;
                 TM = EXTR (TAB.TEMPERATURES. 1) T M ;"
            );
            if solved {
                // `theta` = 100 x 0.5 at the end of the first zone.
                let t = ok(&source).real("TM");
                assert!((t - (180.0 + 80.0 * 2.25_f64.sqrt())).abs() < 1e-7, "{top:e} {start}: {t}");
            } else {
                refused(&source, Value, "pas de convergence");
            }
        }
    }
}

/// The density jumps in the same way: a uniform bar at 340 K gives back what the
/// jump holds, then `2 dT` below it.
#[test]
fn a_steep_density_gives_back_what_it_holds() {
    let top = (1_u64 << 47) as f64;
    let width = 32.0 * 2.0_f64.powi(-44);
    let source = format!(
        "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 1. ; S = DROI 2 A B ;
         RT = EVOL MANU 'T' (PROG 200. {:?} 340. 400.) 'RHO' (PROG 2. 2. {top:?} {top:?}) ;
         MO = MODE S THERMIQUE ; MA = MATE MO 'K' 1. 'RHO' RT 'C' 1. ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
         EV = EVOL MANU (PROG 0. 10.) (PROG 1. 1.) ; TAB.CHARGEMENT = CHAR 'Q' (SOUR MO -150. S MA) EV ;
         TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO S 1 T 340. ;
         TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ; TA = EXTR (TAB.TEMPERATURES. 1) T A ;",
        340.0 - width
    );
    let held = width * (2.0 + top) / 2.0;
    let expected = 340.0 - width - (150.0 - held) / 2.0;
    let t = ok(&source).real("TA");
    assert!((t - expected).abs() < 1e-9, "{t} != {expected}");
}

/// `K` falls from 1e6 to 1e-3 over 0.005 K: one unit in the last place moves 2e-5 W
/// next to 50 W, which is no reason to refuse. The heated end melts at 285.02 K;
/// without a transition, the bar stores the 2.5 J that it receives.
#[test]
fn a_front_of_conductivity_converges() {
    for (elements, dt, phase) in [(8, 100.0, true), (400, 0.01, false), (400, 0.01, true)] {
        let end = 5.0 * dt;
        let (formulation, first, second) = match phase {
            true => ("THERMIQUE PHASE", "'TPHA' 285.01 'QLAT' 50.", "'TPHA' 285.02 'QLAT' 1.E6"),
            false => ("THERMIQUE", "", ""),
        };
        let r = ok(&format!(
            "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; M = POIN 1. ; B = POIN 2. ;
             L1 = DROI {elements} A M ; L2 = DROI {elements} M B ;
             KT = EVOL MANU 'T' (PROG -1000. 285. 285.005 1.E7) 'K' (PROG 1.E6 1.E6 1.E-3 1.E-3) ;
             R = EVOL MANU 'T' (PROG -1000. 1.E7) 'RHO' (PROG 1. 1.) ;
             M1 = MODE L1 {formulation} ; M2 = MODE L2 {formulation} ;
             MA1 = MATE M1 'K' KT 'RHO' R 'C' 1. {first} ; MA2 = MATE M2 'K' KT 'RHO' R 'C' 1. {second} ;
             EV = EVOL MANU (PROG 0. 1.E9) (PROG 1. 1.) ;
             TAB = TABL ; TAB.MODELE = M1 ET M2 ; TAB.CARACTERISTIQUES = MA1 ET MA2 ;
             TAB.CHARGEMENT = CHAR 'Q' (MANU CHPO (MANU POI1 B) 1 Q 50.) EV ;
             TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO (L1 ET L2) 1 T 285. ;
             TAB.TEMPS_CALCULES = PROG 0. PAS {dt:?} {end:?} ; PASAPAS TAB ;
             T5 = TAB.TEMPERATURES. 5 ; TA = EXTR T5 T A ; TB = EXTR T5 T B ; SUM = 0. ; S = CHAN POI1 (L1 ET L2) ;
             REPE BOU (NBEL S) ; SUM = SUM + (EXTR T5 T (S POIN &BOU)) - 285. ; FIN BOU ;"
        ));
        if phase {
            assert!((r.real("TB") - 285.02).abs() < 1e-7, "{elements}: {}", r.real("TB"));
        } else {
            let ends = (r.real("TA") + r.real("TB") - 570.0) / 2.0;
            let stored = (r.real("SUM") - ends) / f64::from(elements);
            assert!((stored - 2.5).abs() < 1e-6, "{elements}: {stored} J");
        }
    }
}

/// An imposed value whose condition is not held is refused, as with constant
/// parameters.
#[test]
fn an_imposed_value_without_its_condition_is_refused() {
    let table = "(PROG 250. 350.) 'K' (PROG 2. 1.)";
    let conditions = "B0 = BLOQ 'T' P1 ; B1 = BLOQ 'T' P2 ; BL = B0 ;
        TI = (DEPI B0 260.) ET (DEPI B1 340.) ;";
    refused(&wall(table, conditions), Operand, "DEPI d'un BLOQ absent");
}

#[test]
fn conditions_on_one_node_must_agree() {
    let twice = |second: f64| {
        format!(
            "B0 = BLOQ 'T' P1 ; B1 = BLOQ 'T' P1 ; BL = B0 ET B1 ;
             TI = (DEPI B0 260.) ET (DEPI B1 {second:?}) ;"
        )
    };
    let table = "(PROG 250. 350.) 'K' (PROG 2. 1.)";
    refused(&wall(table, &twice(340.0)), IncompatibleConstraints, "contradictoires");
    refused(&wall("(PROG 250. 350.) 'K' (PROG 1. 1.)", &twice(260.001)), IncompatibleConstraints, "2.6E2");
    assert!((ok(&wall(table, &twice(260.0))).real("TM") - 260.0).abs() < 1e-9);
}

/// Only the part of the table between the temperatures of the wall counts: `K`
/// goes from 1 to 2 between 260 and 340, so `theta = T' + T'^2 / 160` with
/// `T' = T - 260`, half of 120 in the middle.
#[test]
fn unused_table_entries_change_nothing() {
    let expected = 180.0 + 16_000.0_f64.sqrt();
    for (below, above) in [("1.", "2."), ("1.E14", "2."), ("1.E300", "1.E14")] {
        let table = format!("(PROG 250. 260. 340. 350.) 'K' (PROG {below} 1. 2. {above})");
        let t = ok(&wall(&table, ENDS)).real("TM");
        assert!((t - expected).abs() < 1e-9, "{below} {above}: {t} != {expected}");
    }
    // Nor does a far table end widen the temperatures accepted outside it.
    let far = "(PROG 250. 260. 339. 1.E12) 'K' (PROG 1. 1. 2. 2.)";
    ok(&wall(far, ENDS));
    let near = "(PROG -1.E12 339. 339.5) 'K' (PROG 1. 1. 2.)";
    refused(&wall(near, ENDS), Value, "hors de la table");
}

/// Hundreds of nodes that the heat has not reached: their powers underflow, and
/// nothing is left to balance there.
#[test]
fn untouched_nodes_do_not_block_convergence() {
    let r = ok("OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 2. ; S = DROI 800 A B ;
         KT = EVOL MANU 'T' (PROG -10. 100.) 'K' (PROG 1. 1.) ;
         MO = MODE S THERMIQUE ; MA = MATE MO 'K' KT 'C' 1. 'RHO' 1. ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
         EV = EVOL MANU (PROG 0. 1.) (PROG 1. 1.) ;
         TAB.CHARGEMENT = CHAR 'Q' (MANU CHPO (MANU POI1 B) 1 Q 50.) EV ;
         TAB.TEMPERATURES = TABL ; TAB.TEMPERATURES. 0 = MANU CHPO S 1 T 0. ;
         TAB.TEMPS_CALCULES = PROG 0. PAS 1.E-6 5.E-6 ; PASAPAS TAB ;
         TA = EXTR (TAB.TEMPERATURES. 5) T A ; TB = EXTR (TAB.TEMPERATURES. 5) T B ;");
    assert!(r.real("TA").abs() < 1e-30 && r.real("TB") > 0.0);
}
