//! `LIQUIDE`, `RACCORD` and `POREUX` through whole programs. The closed forms and
//! the frequencies are in `corpus/wave7-couplings`; here are the other elements,
//! modes of calculation, solvers and refusals.

mod common;

use common::{SOLIDS, Scalars, block, fails, listing, ok};
use gibiane_core::ErrorKind;

fn close(got: f64, expected: f64, rtol: f64) {
    assert!((got - expected).abs() <= rtol * expected.abs(), "{got} instead of {expected}");
}

const WATER: &str = "RHO 1000. CSON 1500.";
const BULK: f64 = 1000.0 * 1500.0 * 1500.0;

/// Skeleton and fluid of the porous cases, and the oedometric modulus.
const SOIL: &str = "YOUN 1.E7 NU 0.25 COB 0.9 MOB 5.E7 PERM 1.E-12 VISQ 1.E-3";
const OEDO: f64 = 1.2e7;
const COB: f64 = 0.9;
const MOB: f64 = 5e7;

fn undrained() -> (f64, f64) {
    let modulus = OEDO + COB * COB * MOB;
    (COB * MOB / modulus, 1.0 / modulus)
}

/// A lid pushed into a closed box, then the pressure of an open one, on every solid
/// element.
#[test]
fn solid_fluids_press_on_their_lid() {
    for elem in SOLIDS {
        let r = ok(&format!(
            "{} LID = ELEM (ENVE V) APPU STRI H ;
             MF = MODE V LIQUIDE ; MR = MODE LID MECANIQUE LIQUIDE RACCORD ; MT = MF ET MR ;
             K = RIGI MT (MATE MT {WATER}) ; BZ = BLOQ UZ LID ; BH = (BLOQ UX LID) ET (BLOQ UY LID) ;
             U = RESO (K ET BZ ET BH ET (BLOQ 'PI' A)) (DEPI BZ -3.E-6) ;
             P1 = MAXI (EXCO U P) ; P2 = MINI (EXCO U P) ; F1 = MAXI (EXCO (RESU (REAC BZ U)) FZ) ;
             BP = BLOQ P S ; U = RESO (K ET BZ ET BH ET BP ET (BLOQ 'PI' S)) (DEPI BP 2.E5) ;
             P3 = MINI (EXCO U P) ; F2 = MAXI (EXCO (RESU (REAC BZ U)) FZ) ;",
            block(elem)
        ));
        let p = BULK * 1e-6;
        for (name, expected) in [("P1", p), ("P2", p), ("F1", -2.0 * p), ("P3", 2e5), ("F2", -4e5)] {
            close(r.real(name), expected, 1e-9);
        }
    }
}

const CUBE: &str = "OPTI DIME 3 ELEM CUB8 ;
     A = 0. 0. 0. ; B = 1. 0. 0. ; C = 1. 1. 0. ; D = 0. 1. 0. ;
     E = 0. 0. 1. ; G = 1. 0. 1. ; H = 1. 1. 1. ; J = 0. 1. 1. ;
     E2 = 0. 0. 2. ; G2 = 1. 0. 2. ; H2 = 1. 1. 2. ; J2 = 0. 1. 2. ;
     HEXA = MANU CUB8 A B C D E G H J ; UPPER = MANU CUB8 E G H J E2 G2 H2 J2 ;
     PRISMS = (MANU PRI6 A B C E G H) ET (MANU PRI6 A C D E H J) ;
     UPRISMS = (MANU PRI6 E G H E2 G2 H2) ET (MANU PRI6 E H J E2 H2 J2) ;
     TETRAS = (MANU TET4 A B C G) ET (MANU TET4 A C H G) ET (MANU TET4 A H E G)
              ET (MANU TET4 A C D H) ET (MANU TET4 A D J H) ET (MANU TET4 A J E H) ;
     PART = MANU TRI3 E G H ; SPLIT = PART ET (MANU TRI3 E H J) ; WHOLE = MANU QUA4 E G H J ;
     TWISTED = MANU QUA4 E H G J ;";

/// Thrust on a lid at rest under a pressure of 24000 at one corner, zero at the others.
fn thrust(fluid: &str, lid: &str) -> String {
    format!(
        "{CUBE} LID = {lid} ; MT = (MODE {fluid} LIQUIDE) ET (MODE LID LIQUIDE RACCORD) ;
         MA = MATE MT {WATER} ; K = RIGI MT MA ; M = MASS MT MA ;
         BZ = BLOQ UZ LID ; BH = (BLOQ UX LID) ET (BLOQ UY LID) ; BP = BLOQ P J ;
         KK = K ET BZ ET BH ET (BLOQ 'PI' A) ET BP ET (BLOQ P PART) ;
         U = RESO ((IMPE KK RAID) ET (IMPE M 300. MASS)) (DEPI BP 24000.) ;
         F = MAXI (EXCO (RESU (REAC BZ U)) FZ) ;"
    )
}

/// Triangles on a quadrangle would interpolate the pressure otherwise than the fluid.
#[test]
fn an_interface_takes_whole_faces_of_the_fluid() {
    close(ok(&thrust("HEXA", "WHOLE")).real("F"), -6000.0, 1e-9);
    for fluid in ["PRISMS", "TETRAS"] {
        close(ok(&thrust(fluid, "SPLIT")).real("F"), -4000.0, 1e-9);
        fails(&thrust(fluid, "WHOLE"), ErrorKind::Model);
    }
    for lid in ["SPLIT", "PART", "TWISTED"] {
        let e = fails(&thrust("HEXA", lid), ErrorKind::Model);
        assert!(e.to_string().contains("face entiere"), "{e}");
    }
}

#[test]
fn an_interface_takes_whole_faces_of_the_structure() {
    let coupled = |fluid: &str, lid: &str, wall: &str| {
        format!(
            "{CUBE} MF = (MODE {fluid} LIQUIDE) ET (MODE {lid} LIQUIDE RACCORD) ;
             MS = MODE {wall} MECANIQUE ELASTIQUE ;
             K = RIGI (MF ET MS) ((MATE MF {WATER}) ET (MATE MS YOUN 2.E11 NU 0.3)) ;"
        )
    };
    ok(&coupled("HEXA", "WHOLE", "UPPER"));
    ok(&coupled("PRISMS", "SPLIT", "UPRISMS"));
    let shell = |lid| {
        coupled("HEXA", lid, "WHOLE")
            .replace("ELASTIQUE", "ELASTIQUE COQ4")
            .replace("NU 0.3", "NU 0.3 EPAI 0.01")
    };
    ok(&shell("WHOLE"));
    for source in [
        coupled("PRISMS", "SPLIT", "UPPER"),
        coupled("HEXA", "WHOLE", "UPRISMS"),
        // Solids on both sides: the face is inside the structure.
        coupled("HEXA", "WHOLE", "(HEXA ET UPPER)"),
    ] {
        let e = fails(&source, ErrorKind::Model);
        assert!(e.to_string().contains("de la structure"), "{e}");
    }
}

/// Linear and quadratic sides do not match, whichever side of the wall is linear.
#[test]
fn an_interface_has_the_degree_of_both_sides() {
    let plane = |fluid: &str, lid: &str, wall: &str| {
        format!(
            "OPTI DIME 2 ELEM QUA8 ; A = 0. 0. ; B = 1. 0. ; C = 1. 1. ; D = 0. 1. ; E = 2. 0. ; F = 2. 1. ;
             BC = DROI 1 B C ; S8 = DALL (DROI 1 A B) BC (DROI 1 C D) (DROI 1 D A) ;
             T8 = DALL (DROI 1 B E) (DROI 1 E F) (DROI 1 F C) (INVE BC) ;
             S4 = MANU QUA4 A B C D ; T4 = MANU QUA4 B E F C ; L2 = MANU SEG2 B C ;
             MF = (MODE {fluid} LIQUIDE) ET (MODE {lid} LIQUIDE RACCORD) ; MS = MODE {wall} MECANIQUE ELASTIQUE ;
             K = RIGI (MF ET MS) ((MATE MF {WATER}) ET (MATE MS YOUN 2.E11 NU 0.3)) ;"
        )
    };
    ok(&plane("S8", "BC", "T8"));
    ok(&plane("S4", "L2", "T4"));
    for (fluid, lid, wall) in [("S8", "L2", "T4"), ("S4", "BC", "T8"), ("S4", "L2", "T8"), ("S8", "BC", "T4")]
    {
        fails(&plane(fluid, lid, wall), ErrorKind::Model);
    }
}

/// Water in a cylinder of radius 2: thrust on its wall, over the whole turn.
#[test]
fn axisymmetric_fluid_presses_on_its_wall() {
    for elem in ["QUA4", "TRI3", "QUA8", "TRI6"] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM {elem} MODE AXIS ; A = 0. 0. ; B = 2. 0. ; D = 2. 0.5 ; E = 0. 0.5 ;
             WALL = DROI 2 B D ; LOW = DROI 3 A B ; S = DALL LOW WALL (DROI 3 D E) (DROI 2 E A) ;
             MT = (MODE S LIQUIDE) ET (MODE WALL LIQUIDE RACCORD) ; K = RIGI MT (MATE MT {WATER}) ;
             BR = BLOQ UR WALL ; BP = BLOQ P LOW ;
             U = RESO (K ET BR ET (BLOQ UZ WALL) ET BP ET (BLOQ 'PI' LOW)) (DEPI BP 1.E5) ;
             F = MAXI (EXCO (RESU (REAC BR U)) FR) ;
             U = RESO (K ET BR ET (BLOQ UZ WALL) ET (BLOQ 'PI' A)) (DEPI BR 1.E-6) ; P = MAXI (EXCO U P) ;"
        ));
        close(r.real("F"), -1e5 * 2.0 * std::f64::consts::PI, 1e-10);
        // The volume grows by 2 pi R h d, out of pi R^2 h.
        close(r.real("P"), -BULK * 1e-6, 1e-9);
    }
}

const PISTON: &str = "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 2. ; L = DROI 8 A B ;
     MT = (MODE L LIQUIDE LSE2) ET (MODE (MANU POI1 A) LIQUIDE RACCORD) ;";

/// The reference density and speed only change the unit of the potential, and a restored model gives the same matrix.
#[test]
fn units_and_archives_agree() {
    let file = std::env::temp_dir().join(format!("gibiane-couplings-{}.sauv", std::process::id()));
    let r = ok(&format!(
        "{PISTON} SPR = (RIGI UX 1.E6 A) ET (BLOQ 'PI' A) ; F = FORC FX 10. A ;
         MA = MATE MT {WATER} SECT 0.01 ; MB = MATE MT {WATER} SECT 0.01 RORF 1000. CREF 1500. ;
         K = (RIGI MT MA) ET SPR ; KB = (RIGI MT MB) ET SPR ; M = (MASS MT MA) ET (MASS UX 5. A) ;
         MBB = (MASS MT MB) ET (MASS UX 5. A) ;
         U1 = EXTR (RESO K F) UX A ; U2 = EXTR (RESO KB F) UX A ;
         W1 = EXTR (RESO ((IMPE K RAID) ET (IMPE M 300. MASS)) F) UX A ; W2 = EXTR (RESO ((IMPE KB RAID) ET (IMPE MBB 300. MASS)) F) UX A ;
         OPTI SAUV '{0}' ; MF = MANU CHPO A FX 10. ; SAUV A MT MB SPR MF ; OUBL MT ;
         OPTI REST '{0}' ; REST ; U4 = EXTR (RESO ((RIGI MT MB) ET SPR) MF) UX A ;",
        file.display()
    ));
    std::fs::remove_file(&file).unwrap();
    let rest = 10.0 / (1e6 + BULK * 0.01 / 2.0);
    for (name, rtol) in [("U1", 1e-10), ("U2", 1e-10), ("U4", 1e-10)] {
        close(r.real(name), rest, rtol);
    }
    close(r.real("W2"), r.real("W1"), 1e-9);
}

/// One file with everything that has a number or a tag of its own: written again after
/// it is read, it is the same, and the porous model still gives the undrained answer.
#[test]
fn every_kind_of_model_and_load_shares_an_archive() {
    let base = std::env::temp_dir().join(format!("gibiane-couplings-all-{}", std::process::id()));
    let (first, second) = (format!("{}-1.sauv", base.display()), format!("{}-2.sauv", base.display()));
    let names = "CF MT MA MP MB MD F LOADS A B";
    ok(&format!(
        "{PISTON} CF = OPTI CONF ; MA = MATE MT {WATER} SECT 0.01 ;
         MP = MODE L POREUX ELASTIQUE ISOTROPE ; MB = MATE MP {SOIL} ; F = FORC FX 1.E5 A ;
         MD = MODE L MECANIQUE ELASTIQUE ENDOMMAGEMENT MAZARS BARR ;
         LOADS = (CHAR FSUI F L (EVOL MANU (PROG 0. 1.) (PROG 0. 1.))) ET (CHAR MECA F (EVOL MANU (PROG 0. 1.) (PROG 0. 1.))) ;
         OPTI SAUV '{first}' ; SAUV {names} ;"
    ));
    let r = ok(&format!(
        "OPTI REST '{first}' ; REST ; OPTI SAUV '{second}' ; SAUV {names} ;
         Y = TYPE CF ; Z = TYPE LOADS ; OPTI CONF CF ;
         U = RESO ((RIGI MP MB) ET (BLOQ UX B)) F ; P = EXTR U P B ;"
    ));
    let read = |path: &str| std::fs::read_to_string(path).unwrap();
    let (before, after) = (read(&first), read(&second));
    std::fs::remove_file(&first).unwrap();
    std::fs::remove_file(&second).unwrap();
    assert_eq!((r.word("Y"), r.word("Z")), ("CONFIGUR", "CHARGEME"));
    assert!(before.contains(" CG 1 ") && before.contains(" CF 2 "), "{before}");
    assert_eq!(before, after);
    close(r.real("P"), undrained().0 * 1e5, 1e-9);
}

#[test]
fn fluid_models_refuse_what_they_cannot_hold() {
    let material = format!("{PISTON} MA = MATE MT {WATER} SECT 0.01 ; K = RIGI MT MA ;");
    for (body, kind) in [
        ("U = RESO K (FORC FX 1. A) ;", ErrorKind::SingularMatrix),
        ("U = KRES K (FORC FX 1. A) ;", ErrorKind::SingularMatrix),
        ("U = KRES (K ET (BLOQ 'PI' A)) (FORC FX 1. A) ;", ErrorKind::Unsupported),
        ("U = RESO (K ET (BLOQ 'PI' (A ET B))) (FORC FX 1. A) ;", ErrorKind::Model),
        ("U = RESO (K ET (BLOQ 'PI' (A ET B)) ET (BLOQ P A)) (FORC FX 1. A) ;", ErrorKind::Model),
        ("S = SIGM MT MA (MANU CHPO L 1 P 1.) ;", ErrorKind::Unsupported),
        ("M = MATE MT RHO 1000. CSON 1500. SECT 0.01 RORF 0. ; K = RIGI MT M ;", ErrorKind::Value),
        (
            "T = TABL ; T . MODELE = MT ; T . CARACTERISTIQUES = MA ; T . TEMPS_CALCULES = PROG 0. 1. ;
          PASAPAS T ;",
            ErrorKind::Unsupported,
        ),
    ] {
        fails(&format!("{material} {body}"), kind);
    }
}

/// The oedometer without flow, and Darcy's flow alone, on every solid element.
#[test]
fn solid_porous_elements() {
    let (pressure, strain) = undrained();
    for elem in SOLIDS {
        let r = ok(&format!(
            "{} LID = ELEM (ENVE V) APPU STRI H ; MO = MODE V POREUX ELASTIQUE ; MA = MATE MO {SOIL} ;
             KB = (BLOQ UX V) ET (BLOQ UY V) ET (BLOQ UZ S) ; U = RESO ((RIGI MO MA) ET KB) (PRES MASS MO 1.E5 LID) ;
             P1 = MAXI (EXCO U P) ; P2 = MINI (EXCO U P) ; UZ = MINI (EXCO U UZ) ;
             SZ = SIGM MO MA U ; S1 = MAXI (EXCO SZ SMZZ) ; S2 = MINI (EXCO SZ SMZZ) ;
             B0 = BLOQ P S ; B1 = BLOQ P H ; W = RESO ((COND MO MA) ET B0 ET B1) (DEPI B1 6.E4) ;
             Q0 = MAXI (EXCO (RESU (REAC B0 W)) FP) ; Q1 = MAXI (EXCO (RESU (REAC B1 W)) FP) ;",
            block(elem)
        ));
        let flow = 1e-9 * 2e4 * 2.0;
        for (name, expected) in [
            ("P1", 1e5 * pressure),
            ("P2", 1e5 * pressure),
            ("UZ", -3e5 * strain),
            ("S1", -1e5),
            ("S2", -1e5),
            ("Q0", -flow),
            ("Q1", flow),
        ] {
            close(r.real(name), expected, 1e-9);
        }
    }
}

fn strip(elem: &str, mode: &str) -> String {
    let across = if mode == "AXIS" { "UR" } else { "UX" };
    let up = if mode == "AXIS" { "UZ" } else { "UY" };
    format!(
        "OPTI DIME 2 ELEM {elem} MODE {mode} ; A = 0. 0. ; B = 0.3 0. ; D = 0.3 2. ; E = 0. 2. ;
         TOP = DROI 2 D E ; LOW = DROI 2 A B ; S = DALL LOW (DROI 10 B D) TOP (DROI 10 E A) ;
         MO = MODE S POREUX ; MA = MATE MO {SOIL} ; F = PRES MASS MO 1.E5 TOP ;
         CL = (BLOQ {across} S) ET (BLOQ {up} LOW) ET (BLOQ P TOP) ;"
    )
}

const STEPS: &str = "T = TABL ; T . MODELE = MO ; T . CARACTERISTIQUES = MA ; T . BLOCAGES_MECANIQUES = CL ;
     T . CHARGEMENT = CHAR MECA F (EVOL MANU (PROG 0. 1.E9) (PROG 1. 1.)) ;
     T . TEMPS_CALCULES = PROG 0. PAS 20. 200. ; PASAPAS T ; U0 = T . DEPLACEMENTS . 0 ; U = T . DEPLACEMENTS . 10 ;
     P0 = EXTR U0 P A ; P = EXTR U P A ;";

/// Every pair of units of length and mass gives the same rest and the same modes.
#[test]
fn piston_in_other_units() {
    // On a fine mesh the compressibility is far below the other terms.
    // Metre and kilogram, then millimetre and tonne, in steel-like proportions.
    for (length, mass, elements) in [(1.0, 1.0, 400), (1e3, 1e-3, 40), (1e6, 1e-9, 200), (1e-3, 1e3, 40)] {
        for reference in [false, true] {
            let (rho, speed, area) =
                (1000.0 * mass / f64::powi(length, 3), 1500.0 * length, 0.01 * length * length);
            let unit = if reference { format!("RORF {rho:E} CREF {speed:E}") } else { String::new() };
            let r = ok(&format!(
                "OPTI DIME 1 ELEM SEG3 ; A = POIN 0. ; B = POIN {:E} ; L = DROI {elements} A B ;
                 MT = (MODE L LIQUIDE) ET (MODE (MANU POI1 A) LIQUIDE RACCORD) ;
                 MA = MATE MT RHO {rho:E} CSON {speed:E} SECT {area:E} {unit} ;
                 K = (RIGI MT MA) ET (RIGI UX {:E} A) ET (BLOQ 'PI' A) ; M = (MASS MT MA) ET (MASS UX {:E} A) ;
                 U = EXTR (RESO K (FORC FX {:E} A)) UX A ; H = EXTR (RESO ((IMPE K RAID) ET (IMPE M 300. MASS)) (FORC FX {:E} A)) UX A ;
                 BA = VIBR SIMU 1. 2 K M ; F1 = BA . MODES . 1 . FREQUENCE ; F2 = BA . MODES . 2 . FREQUENCE ;",
                2.0 * length, 1e6 * mass, 5.0 * mass, 10.0 * mass * length, 10.0 * mass * length
            ));
            let angle: f64 = 300.0 * 2.0 / 1500.0;
            let moved = 10.0 / (1e6 - 9e4 * 5.0 + 1000.0 * 1500.0 * 0.01 * 300.0 / angle.tan());
            close(r.real("U") / length, 10.0 / (1e6 + BULK * 0.01 / 2.0), 1e-9);
            close(r.real("H") / length, moved, 1e-6);
            for name in ["F1", "F2"] {
                let w = 2.0 * std::f64::consts::PI * r.real(name);
                let fluid = 1000.0 * 1500.0 * 0.01 * w / (w * 2.0 / 1500.0).tan();
                assert!((1e6 - 5.0 * w * w + fluid).abs() < 1e-5 * 5.0 * w * w, "{name} {w}");
            }
        }
    }
}

/// A strip that cannot spread consolidates like a column.
#[test]
fn plane_and_axisymmetric_strips_consolidate_like_a_column() {
    let column = |elem: &str| {
        ok(&format!(
            "OPTI DIME 1 ELEM {elem} ; A = POIN 0. ; E = POIN 2. ; L = DROI 10 A E ; MO = MODE L POREUX ;
             MA = MATE MO {SOIL} ; F = FORC FX -1.E5 E ; CL = (BLOQ UX A) ET (BLOQ P E) ; {STEPS} V = EXTR U UX E ;"
        ))
    };
    let (linear, quadratic) = (column("SEG2"), column("SEG3"));
    for (elem, mode, rtol) in [
        ("QUA8", "PLAN DEFO", 1e-9),
        ("QUA8", "AXIS", 1e-9),
        // Triangles are not the same on both sides. Linear elements smooth the pressure
        // by the shear modulus.
        ("TRI6", "PLAN DEFO", 5e-3),
        ("QUA4", "PLAN DEFO", 5e-3),
        ("TRI3", "PLAN DEFO", 5e-3),
        ("QUA4", "AXIS", 5e-3),
    ] {
        let reference = if elem.ends_with('8') || elem.ends_with('6') { &quadratic } else { &linear };
        let up = if mode == "AXIS" { "UZ" } else { "UY" };
        let r = ok(&format!("{} {STEPS} V = EXTR U {up} E ;", strip(elem, mode)));
        for name in ["P0", "P", "V"] {
            close(r.real(name), reference.real(name), rtol);
        }
    }
}

const COLUMN: &str =
    "OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN 2. ; L = DROI 8 A B ; MO = MODE L POREUX ;
     T = TABL ; T . MODELE = MO ; ONE = EVOL MANU (PROG 0. 1.E12) (PROG 1. 1.) ;";

/// Pressures over the undrained one at the nodes of a column of `n` elements, from
/// the drained face down, after each of `steps` steps of implicit Euler.
fn drainage(elem: &str, n: usize, dt: f64, steps: usize) -> Vec<Vec<f64>> {
    let size = 2.0 / n as f64;
    let show: String = (0..=steps)
        .map(|i| {
            let at = |j: usize| format!("(EXTR U P (L POIN PROC (POIN {:?})))", j as f64 * size);
            let values: String =
                (0..=n).map(|j| format!("MESS (CHAI FORMAT '(E25.16)' {}) ;", at(j))).collect();
            format!("U = T . DEPLACEMENTS . {i} ; {values}")
        })
        .collect();
    let (report, lines) = listing(&format!(
        "OPTI DIME 1 ELEM {elem} ; A = POIN 0. ; B = POIN 2. ; L = DROI {n} A B ; MO = MODE L POREUX ;
         T = TABL ; T . MODELE = MO ; T . CARACTERISTIQUES = MATE MO {SOIL} ;
         T . BLOCAGES_MECANIQUES = (BLOQ UX B) ET (BLOQ P A) ;
         T . CHARGEMENT = CHAR MECA (FORC FX 1.E5 A) (EVOL MANU (PROG 0. 1.E12) (PROG 1. 1.)) ;
         T . TEMPS_CALCULES = PROG 0. PAS {dt:?} {:?} ; PASAPAS T ; {show}",
        dt * steps as f64
    ));
    assert!(report.error.is_none(), "{:?}", report.error);
    let start = undrained().0 * 1e5;
    let values: Vec<f64> = lines.iter().map(|l| l.trim().parse::<f64>().unwrap() / start).collect();
    assert_eq!(values.len(), (steps + 1) * (n + 1));
    values.chunks(n + 1).map(<[f64]>::to_vec).collect()
}

/// Below `dt = h^2 / 6 cv` the first step overshoots by the discrete solution
/// `1 - q^j`, up to `2 - sqrt(3)`. From there on the pressure is monotonic, and
/// converges to the series of Terzaghi.
#[test]
fn short_steps_overshoot_until_the_mesh_allows_them() {
    let cv = 1e-9 / (1.0 / MOB + COB * COB / OEDO);
    let bound = |n: usize| (2.0 / n as f64).powi(2) / (6.0 * cv);
    close(bound(10), 0.04 / 6.0 * 87.5, 1e-12);
    for elem in ["SEG2", "SEG3"] {
        for dt in [1e-5, 0.1 * bound(10), 0.9 * bound(10)] {
            let r = dt / bound(10) / 6.0;
            let (side, middle) = (1.0 / 6.0 - r, 2.0 / 3.0 + 2.0 * r);
            let q = -2.0 * side / (middle + (middle * middle - 4.0 * side * side).sqrt());
            let got = &drainage(elem, 10, dt, 1)[1];
            for (j, p) in got.iter().enumerate().take(6).skip(1) {
                close(*p, 1.0 - q.powi(j as i32), 1e-6);
            }
            assert!(got[1] > 1.0 && got[2] < 1.0, "{got:?}");
        }
        close(drainage(elem, 10, 1e-5, 1)[1][1], 3.0 - 3f64.sqrt(), 1e-5);
        for factor in [1.0, 1.5, 10.0] {
            let history = drainage(elem, 10, factor * bound(10), 12);
            for (before, after) in history.iter().zip(&history[1..]) {
                assert!(after.windows(2).all(|w| w[0] <= w[1] + 1e-9), "{factor}: {after:?}");
                assert!(before.iter().zip(after).all(|(b, a)| *a <= b + 1e-9), "{factor}: {after:?}");
            }
        }
        // Refined at a constant ratio to the bound, up to Tv = 0.05.
        let gap = |n: usize| {
            let steps = 3 * n * n / 40;
            let last = drainage(elem, n, 0.05 * 4.0 / cv / steps as f64, steps).pop().unwrap();
            let exact = |z: f64| -> f64 {
                (0..100)
                    .map(|m| f64::from(2 * m + 1) * std::f64::consts::FRAC_PI_2)
                    .map(|a| 2.0 / a * (a * z).sin() * (-a * a * 0.05).exp())
                    .sum()
            };
            let depth = |j: usize| j as f64 / n as f64;
            last.iter().enumerate().map(|(j, p)| (p - exact(depth(j))).abs()).fold(0.0, f64::max)
        };
        let gaps = [10, 20, 40].map(gap);
        assert!(gaps[1] < gaps[0] / 3.0 && gaps[2] < gaps[1] / 3.0, "{gaps:?}");
    }
}

/// Injected fluid stays in a closed column; a given pressure swells an open one.
#[test]
fn flow_rates_and_pressures_are_loads() {
    let r = ok(&format!(
        "{COLUMN} T . CARACTERISTIQUES = MATE MO {SOIL} ; BU = BLOQ UX A ; T . BLOCAGES_MECANIQUES = BU ;
         T . CHARGEMENT = CHAR FLUX (MANU CHPO B 1 FP 1.E-6) ONE ;
         T . TEMPS_CALCULES = PROG 0. 100. 1.E10 ; PASAPAS T ;
         U = T . DEPLACEMENTS . 2 ; P1 = EXTR U P A ; U1 = EXTR U UX B ;
         BP = BLOQ P B ; M1 = T . CARACTERISTIQUES ; T = TABL ; T . MODELE = MO ; T . CARACTERISTIQUES = M1 ;
         T . BLOCAGES_MECANIQUES = BU ET BP ; T . TEMPS_CALCULES = PROG 0. 100. 1.E10 ;
         T . CHARGEMENT = CHAR DIMP (DEPI BP 4.E4) ONE ; PASAPAS T ;
         U = T . DEPLACEMENTS . 2 ; P2 = EXTR U P A ; U2 = EXTR U UX B ;
         V1 = EXTR (T . REACTIONS . 1) FP B ; V2 = EXTR (T . REACTIONS . 2) FP B ;"
    ));
    let (storage, swelling) = (COB * COB / OEDO + 1.0 / MOB, COB / OEDO);
    // Implicit steps: the rate acts over the whole of them.
    let p = 1e-6 * 1e10 / 2.0 / storage;
    close(r.real("P1"), p, 1e-6);
    close(r.real("U1"), 2.0 * swelling * p, 1e-6);
    close(r.real("P2"), 4e4, 1e-6);
    close(r.real("U2"), 2.0 * swelling * 4e4, 1e-6);
    // What entered over both steps is what the column holds in the end.
    let entered = 100.0 * r.real("V1") + (1e10 - 100.0) * r.real("V2");
    assert!(r.real("V1") > 0.0);
    close(entered, 2.0 * storage * 4e4, 1e-6);
}

#[test]
fn porous_models_refuse_what_they_cannot_do() {
    let whole = format!(
        "{COLUMN} MA = MATE MO {SOIL} ; T . CARACTERISTIQUES = MA ; T . TEMPS_CALCULES = PROG 0. 1. ;
         BU = BLOQ UX B ; T . BLOCAGES_MECANIQUES = BU ;"
    );
    ok(&format!("{whole} PASAPAS T ;"));
    for (body, kind) in [
        ("T . RELAXATION_THETA = 0.4 ; PASAPAS T ;", ErrorKind::Value),
        ("T . DYNAMIQUE = VRAI ; PASAPAS T ;", ErrorKind::Unsupported),
        ("T . GRANDS_DEPLACEMENTS = VRAI ; PASAPAS T ;", ErrorKind::Unsupported),
        ("T . BLOCAGES_MECANIQUES = BU ET (BLOQ MAXI P A) ; PASAPAS T ;", ErrorKind::Unsupported),
        ("T . BLOCAGES_MECANIQUES = BU ET (RELA 1. P A - 1. UX A) ; PASAPAS T ;", ErrorKind::Unsupported),
        ("T . BLOCAGES_THERMIQUES = BLOQ P A ; PASAPAS T ;", ErrorKind::Operand),
        ("T . CARACTERISTIQUES = MATE MO YOUN 1.E7 NU 0.2 COB 1. MOB 1.E9 ; PASAPAS T ;", ErrorKind::Model),
        ("DYN_NL T ;", ErrorKind::Unsupported),
        ("M = MASS MO MA ;", ErrorKind::Unsupported),
        ("K = RIGI MO (MATE MO YOUN 1.E7 NU 0.2 COB 1.) ;", ErrorKind::Model),
        ("K = RIGI MO (MATE MO YOUN 1.E7 NU 0.5 COB 1. MOB 1.E9) ;", ErrorKind::Model),
    ] {
        fails(&format!("{whole} {body}"), kind);
    }
}
