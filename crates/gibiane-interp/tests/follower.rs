//! Loads that follow the structure in `PASAPAS`: `CHAR 'PSUI'` and `CHAR 'FSUI'`,
//! next to the dead loads they differ from.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::ErrorKind;

const E: f64 = 1e6;
const NU: f64 = 0.3;
const RAMP: &str = "(EVOL MANU (PROG 0. 1.) (PROG 0. 1.))";

/// A unit square held on its lower and left sides, `DR` and `HA` being free.
fn square(mode: &str, elem: &str, thickness: &str) -> String {
    let (x, y) = if mode == "AXIS" { ("UR", "UZ") } else { ("UX", "UY") };
    format!(
        "OPTI DIME 2 MODE {mode} ELEM {elem} ; A = 0. 0. ; B = 1. 0. ; L = DROI 2 A B ; V = L TRAN 2 (0. 1.) ;
         DR = COTE 2 V ; HA = COTE 3 V ; C = V POIN PROC (1. 1.) ; MO = MODE V MECANIQUE ELASTIQUE ;
         TAB = TABL ; TAB.MODELE = MO ; MA = MATE MO YOUN {E:?} NU {NU} {thickness} ; TAB.CARACTERISTIQUES = MA ;
         TAB.BLOCAGES_MECANIQUES = (BLOQ {y} L) ET (BLOQ {x} (COTE 4 V)) ; TAB.PRECISION = 1.E-11 ;
         TAB.GRANDS_DEPLACEMENTS = VRAI ; TAB.TEMPS_CALCULES = PROG 0.5 1. ;"
    )
}

/// `s = -p` whatever the stretch under a follower, `a S = -p` under a dead load.
#[test]
fn a_square_under_pressure() {
    let c = E / ((1.0 + NU) * (1.0 - 2.0 * NU));
    for elem in ["QUA4", "TRI3", "QUA8", "TRI6"] {
        for p in [2e5, -5e5] {
            let run = |load: &str| {
                let r = ok(&format!(
                    "{} TAB.CHARGEMENT = {load} {RAMP} ; PASAPAS TAB ; U = EXTR (TAB.DEPLACEMENTS. 2) UX C ;
                     S = MAXI (EXCO SMYY (TAB.CONTRAINTES. 2)) ;",
                    square("PLAN DEFO", elem, "")
                ));
                (1.0 + r.real("U"), r.real("S"))
            };
            let (a, s) = run(&format!("CHAR PSUI {p:?} (DR ET HA)"));
            close(a * a, 1.0 - 2.0 * p / c, 1e-9);
            close(s, -p, 1e-9);
            // The same pressure as a field.
            let field = run(&format!("CHAR PSUI (MANU CHPO (DR ET HA) 1 SCAL {p:?}) (DR ET HA)"));
            close(field.0, a, 1e-12);
            let (d, s) = run(&format!("CHAR MECA (PRES MASS MO {p:?} (DR ET HA))"));
            close(d * (d * d - 1.0) * c / 2.0, -p, 1e-9);
            close(s, -p / d, 1e-9);
            assert!((a - d).abs() > 0.005, "{a} {d}");
        }
    }
}

/// The thickness of plane stress is the initial one: `S = -p` in a unit cell.
#[test]
fn thickness_and_circumference_carry_the_pressure() {
    let p = 1e5;
    let run = |mode, thickness, comp: &str| {
        let r = ok(&format!(
            "{} TAB.CHARGEMENT = CHAR PSUI {p:?} (DR ET HA) {RAMP} ; PASAPAS TAB ;
             U = EXTR (TAB.DEPLACEMENTS. 2) {comp} C ;",
            square(mode, "QUA4", thickness)
        ));
        1.0 + r.real("U")
    };
    for thickness in ["DIM3 1.", "DIM3 0.02"] {
        let a = run("PLAN CONT", thickness, "UX");
        close((a * a - 1.0) / 2.0 * E / (1.0 - NU), -p, 1e-9);
    }
    // The Cauchy stress of a body under pressure all around is -p.
    for comp in ["UR", "UZ"] {
        let a = run("AXIS", "", comp);
        close((a * a - 1.0) / (2.0 * a) * E / (1.0 - 2.0 * NU), -p, 1e-9);
    }
}

const BAR: &str = "OPTI DIME 2 MODE PLAN CONT ELEM SEG2 ; O = 0. 0. ; P = 1. 0. ; L = DROI 1 O P ;
    MO = MODE L MECANIQUE ELASTIQUE BARR ; TAB = TABL ; TAB.MODELE = MO ;
    TAB.CARACTERISTIQUES = MATE MO YOUN 1.E6 NU 0. SECT 1. ; CO = BLOQ DEPL O ; CP = BLOQ UY P ;
    TAB.PRECISION = 1.E-11 ; TAB.GRANDS_DEPLACEMENTS = VRAI ;";

/// A hinged bar whose end is raised: the follower needs no help there and the
/// hinge gives `-F (cos t, sin t)`; a dead force leaves `F tan t` to the end.
#[test]
fn a_hinged_bar_turns_its_force() {
    let f = 1e5;
    for degrees in [15.0f64, 40.0, 65.0] {
        let t = degrees.to_radians();
        for follower in [true, false] {
            let pull = if follower { f } else { f / t.cos() };
            // EA (s^2 - 1) s / 2 = pull
            let mut s = 1.0f64;
            (0..60).for_each(|_| s -= ((s * s - 1.0) * s / 2.0 - pull / 1e6) / ((3.0 * s * s - 1.0) / 2.0));
            let load = if follower { "FSUI" } else { "MECA" };
            let along = if follower { "L" } else { "" };
            let r = ok(&format!(
                "{BAR} TAB.BLOCAGES_MECANIQUES = CO ET CP ; TAB.TEMPS_CALCULES = PROG 1. PAS 0.5 5. ;
                 TAB.CHARGEMENT = (CHAR {load} (FORC FX {f:?} P) {along} (EVOL MANU (PROG 0. 1. 5.) (PROG 0. 1. 1.)))
                  ET (CHAR DIMP (DEPI CP 1.) (EVOL MANU (PROG 0. 1. 5.) (PROG 0. 0. {:?}))) ;
                 PASAPAS TAB ; R = TAB.REACTIONS. 9 ; X = EXTR R FX O ; Y = EXTR R FY O ; Q = EXTR R FY P ;
                 U = EXTR (TAB.DEPLACEMENTS. 9) UX P ;",
                s * t.sin()
            ));
            close(1.0 + r.real("U"), s * t.cos(), 1e-8);
            close(r.real("X"), -pull * t.cos(), 1e-8);
            close(r.real("Y"), -pull * t.sin(), 1e-8);
            let help = if follower { 0.0 } else { f * t.tan() };
            assert!((r.real("Q") - help).abs() < 1e-3, "{}", r.real("Q"));
        }
    }
}

/// A bar in space brought near, then to, half a turn in the plane XY: the force
/// across that plane stays whole. Crushed to a point, it has no direction left.
#[test]
fn a_bar_turned_over_keeps_the_force_across() {
    let run = |x: f64, y: f64| {
        listing(&format!(
            "OPTI DIME 3 ELEM SEG2 ; O = 0. 0. 0. ; P = 1. 0. 0. ; L = DROI 1 O P ; TAB = TABL ;
             MO = MODE L MECANIQUE ELASTIQUE BARR ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO YOUN 1.E6 NU 0. SECT 1. ;
             CX = BLOQ UX P ; CY = BLOQ UY P ; TAB.GRANDS_DEPLACEMENTS = VRAI ; TAB.PRECISION = 1.E-10 ;
             TAB.BLOCAGES_MECANIQUES = (BLOQ DEPL O) ET CX ET CY ET (BLOQ UZ P) ; TAB.TEMPS_CALCULES = PROG 1. ;
             TAB.CHARGEMENT = (CHAR FSUI (FORC FZ 1.E5 P) L {RAMP}) ET (CHAR DIMP ((DEPI CX {x:?}) ET (DEPI CY {y:?})) {RAMP}) ;
             PASAPAS TAB ; R = EXTR (TAB.REACTIONS. 1) FZ P ;"
        ))
        .0
    };
    for degrees in [90.0f64, 179.0, 179.999999, 180.0] {
        let (sin, cos) = degrees.to_radians().sin_cos();
        close(run(cos - 1.0, sin).real("R"), -1e5, 1e-14);
    }
    close(run(-2.0, 2e-8).real("R"), -1e5, 1e-14);
    let e = run(-1.0, 0.0).error.expect("no direction");
    assert!(e.message.contains("pas de convergence") && e.message.contains("ecrase"), "{e}");
}

/// Where a structure stands changes nothing: a bar a hair from half a turn in the
/// plane XZ reverses its force across itself, so the support pushes `+F`. Turned
/// in the plane XY it keeps it, and the support pushes `-F`.
#[test]
fn a_bar_turned_over_far_from_the_origin() {
    let places = [
        "0. 0. 0.",
        "2.5E7 0. 0.",
        "0. 2.5E7 0.",
        "0. 0. 2.5E7",
        "-1.E8 0. 0.",
        "0. -1.E8 0.",
        "0. 0. -1.E8",
        "1.E8 2.5E7 -1.E8",
    ];
    for place in places {
        for (side, fz) in [("UZ", 1e5), ("UY", -1e5)] {
            let r = ok(&format!(
                "OPTI DIME 3 ELEM SEG2 ; O = {place} ; P = O PLUS (1. 0. 0.) ; L = DROI 1 O P ; TAB = TABL ;
                 MO = MODE L MECANIQUE ELASTIQUE BARR ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO YOUN 1.E6 NU 0. SECT 1. ;
                 CX = BLOQ UX P ; CS = BLOQ {side} P ; TAB.TEMPS_CALCULES = PROG 1. ; TAB.GRANDS_DEPLACEMENTS = VRAI ; TAB.PRECISION = 1.E-10 ;
                 TAB.BLOCAGES_MECANIQUES = (BLOQ DEPL O) ET CX ET CS ET (BLOQ {other} P) ;
                 TAB.CHARGEMENT = (CHAR FSUI (FORC FZ 1.E5 P) L {RAMP})
                  ET (CHAR DIMP ((DEPI CX -2.) ET (DEPI CS 1.74532925199433E-8)) {RAMP}) ;
                 PASAPAS TAB ; R = EXTR (TAB.REACTIONS. 1) FZ P ;",
                other = if side == "UZ" { "UY" } else { "UZ" }
            ));
            close(r.real("R"), fz, 1e-14);
        }
    }
}

/// The stretch and the stress of a block under pressure, wherever it stands.
#[test]
fn a_block_under_pressure_far_from_the_origin() {
    let (p, c) = (2e5, E / ((1.0 + NU) * (1.0 - 2.0 * NU)));
    let check = |r: &gibiane_interp::Report, stretch: f64| {
        close(1.0 + r.real("U"), stretch, 1e-7);
        close(r.real("S"), -p, 1e-7);
    };
    for place in ["0. 0.", "2.5E7 0.", "0. 2.5E7", "-1.E8 1.E8"] {
        let block = square("PLAN DEFO", "QUA4", "")
            .replace("A = 0. 0. ; B = 1. 0. ;", &format!("A = {place} ; B = A PLUS (1. 0.) ;"))
            .replace("PROC (1. 1.)", "PROC (A PLUS (1. 1.))");
        let r = ok(&format!(
            "{block} TAB.CHARGEMENT = CHAR PSUI {p:?} (DR ET HA) {RAMP} ; PASAPAS TAB ;
             U = EXTR (TAB.DEPLACEMENTS. 2) UX C ; S = MAXI (EXCO SMYY (TAB.CONTRAINTES. 2)) ;"
        ));
        check(&r, (1.0 - 2.0 * p / c).sqrt());
    }
    for place in ["0. 0. 0.", "2.5E7 0. 0.", "0. 2.5E7 0.", "0. 0. 2.5E7", "-1.E8 1.E8 1.E8"] {
        let r = ok(&format!(
            "OPTI DIME 3 ELEM CUB8 ; A = {place} ; X = A PLUS (1. 0. 0.) ; Y = A PLUS (0. 1. 0.) ; Z = A PLUS (0. 0. 1.) ;
             C = A PLUS (1. 1. 1.) ; XY = A PLUS (1. 1. 0.) ; YZ = A PLUS (0. 1. 1.) ; ZX = A PLUS (1. 0. 1.) ;
             BA = (DROI 1 A X) TRAN 1 (0. 1. 0.) ; V = BA VOLU TRAN 1 (0. 0. 1.) ; EN = ENVE V ; TO = 1.E-6 ;
             F = (ELEM EN APPUYE STRICTEMENT (POIN V PLAN X XY ZX TO)) ET (ELEM EN APPUYE STRICTEMENT (POIN V PLAN Y XY YZ TO))
              ET (ELEM EN APPUYE STRICTEMENT (POIN V PLAN Z YZ ZX TO)) ;
             MO = MODE V MECANIQUE ELASTIQUE ; TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO YOUN {E:?} NU {NU} ;
             TAB.BLOCAGES_MECANIQUES = (BLOQ UX (POIN V PLAN A Y Z TO)) ET (BLOQ UY (POIN V PLAN A X Z TO))
              ET (BLOQ UZ (POIN V PLAN A X Y TO)) ; TAB.GRANDS_DEPLACEMENTS = VRAI ; TAB.PRECISION = 1.E-11 ;
             TAB.TEMPS_CALCULES = PROG 0.5 1. ; TAB.CHARGEMENT = CHAR PSUI {p:?} F {RAMP} ; PASAPAS TAB ;
             U = EXTR (TAB.DEPLACEMENTS. 2) UX (V POIN PROC C) ; S = MAXI (EXCO SMYY (TAB.CONTRAINTES. 2)) ;"
        ));
        // `(a^2 - 1) / 2 E / (1 - 2 NU) = -p a`
        let b = p * (1.0 - 2.0 * NU) / E;
        check(&r, (b * b + 1.0).sqrt() - b);
    }
}

/// A console bent far by a force normal to its end section: the clamp balances the
/// force as turned with the section, exactly on any mesh. A stop on the way, then
/// one out of reach, go through the search of the contacts.
#[test]
fn the_clamp_balances_the_turned_force() {
    let run = |stop: &str| {
        let r = ok(&format!(
            "OPTI DIME 2 MODE PLAN CONT ELEM QUA8 ; A = 0. 0. ; B = 5. 0. ; L = DROI 8 A B ; V = L TRAN 1 (0. 0.2) ;
             D = V POIN PROC (5. 0.2) ; MO = MODE V MECANIQUE ELASTIQUE ; TAB = TABL ; TAB.MODELE = MO ;
             TAB.CARACTERISTIQUES = MATE MO YOUN {E:?} NU {NU} ; CE = BLOQ DEPL (COTE 4 V) ; CS = BLOQ MAXI UY B ;
             TAB.BLOCAGES_MECANIQUES = CE ET CS ; TAB.GRANDS_DEPLACEMENTS = VRAI ; TAB.PRECISION = 1.E-9 ;
             TAB.TEMPS_CALCULES = PROG 0.1 PAS 0.1 1. ;
             TAB.CHARGEMENT = (CHAR FSUI (FORC FY 60. (COTE 2 V)) (MANU SEG2 B D) {RAMP})
              ET (CHAR DIMP (DEPI CS {stop}) (EVOL MANU (PROG 0. 1.) (PROG 1. 1.))) ;
             PASAPAS TAB ; U = TAB.DEPLACEMENTS. 10 ; R = RESU (REAC CE U) ;
             X = MAXI (EXCO R FX) ; Y = MAXI (EXCO R FY) ; S = EXTR (REAC CS U) FY B ; UB = EXTR U UY B ;
             DX = (EXTR U UX D) - (EXTR U UX B) ; DY = 0.2 + ((EXTR U UY D) - (EXTR U UY B)) ;"
        ));
        let (dx, dy) = (r.real("DX"), r.real("DY"));
        let length = dx.hypot(dy);
        assert!((r.real("X") + 60.0 * dx / length).abs() < 1e-5);
        assert!((r.real("Y") + 60.0 * dy / length + r.real("S")).abs() < 1e-5);
        (r.real("UB"), r.real("S"), dx / dy)
    };
    let (free, none, slope) = run("100.");
    assert!(free > 2.0 && slope.abs() > 0.5 && none == 0.0, "{free} {none} {slope}");
    let (held, push, _) = run("1.5");
    close(held, 1.5, 1e-8);
    assert!(push < -1.0, "{push}");
}

#[test]
fn wrong_followers_are_refused() {
    let run = |load: &str, more: &str, kind, text: &str| {
        let program = format!(
            "{} TAB.CHARGEMENT = {load} {RAMP} ; {more} PASAPAS TAB ;",
            square("PLAN DEFO", "QUA4", "")
        );
        let e = fails(&program, kind);
        assert!(e.message.contains(text), "{e}");
    };
    let (side, turned) = ("CHAR PSUI 1.E3 HA", "CHAR FSUI (FORC FY 1. C) (MANU SEG2 B C)");
    let operand = ErrorKind::Operand;
    for load in [side, turned] {
        run(load, "TAB.GRANDS_DEPLACEMENTS = FAUX ;", operand, "GRANDS_DEPLACEMENTS");
        run(load, "TAB.DYNAMIQUE = VRAI ;", ErrorKind::Unsupported, "DYNAMIQUE");
    }
    run("CHAR PSUI 1.E3", "", operand, "MAILLAGE");
    run("CHAR PSUI HA", "", operand, "FLOTTANT");
    run("CHAR PSUI 1.E3 (MANU SEG2 A C)", "", operand, "bord");
    run("CHAR PSUI (MANU CHPO DR 1 SCAL 1.) HA", "", operand, "pression absente");
    run("CHAR FSUI (FORC FY 1. C)", "", operand, "MAILLAGE");
    run("CHAR FSUI 1. (MANU SEG2 B C)", "", operand, "CHPOINT");
    run("CHAR FSUI (FORC FY 1. C) HA", "", operand, "un seul SEG2");
    run("CHAR FSUI (FORC FY 1. C) (MANU SEG2 C (5. 5.))", "", operand, "appartenir");
    run("CHAR FSUI (MANU CHPO C 1 MZ 1.) (MANU SEG2 B C)", "", operand, "MZ");
    // Without the segment nothing says how these would turn.
    let axis = format!("{} TAB.CHARGEMENT = {turned} {RAMP} ; PASAPAS TAB ;", square("AXIS", "QUA4", ""));
    fails(&axis, ErrorKind::Unsupported);
    fails(
        &format!("{} CH = {side} {RAMP} ; F = TIRE CH 1. ;", square("PLAN DEFO", "QUA4", "")),
        ErrorKind::Unsupported,
    );
}
