//! `ENDOMMAGEMENT MAZARS` in `PASAPAS`, against the closed forms of homogeneous
//! states. `corpus/damage-follower` holds more of them.

mod common;

use common::{Scalars, close, fails, listing, ok};
use gibiane_core::ErrorKind;

const E: f64 = 30e9;
const NU: f64 = 0.2;
const K0: f64 = 1e-4;
const TENSION: [f64; 2] = [0.9, 1.2e4];
const COMPRESSION: [f64; 2] = [1.2, 2e3];

/// `1 - D_i(y)`
fn left([a, b]: [f64; 2], y: f64) -> f64 {
    if y > K0 { K0 * (1.0 - a) / y + a * (-b * (y - K0)).exp() } else { 1.0 }
}

fn material([a, b]: [f64; 2]) -> String {
    format!("YOUN {E:?} NU {NU} KTR0 {K0:?} ATRA {a:?} BTRA {b:?} ACOM 1.2 BCOM 2000.")
}

fn list(v: &[f64]) -> String {
    v.iter().map(|x| format!("{x:?}")).collect::<Vec<_>>().join(" ")
}

const LAW: &str = "MECANIQUE ELASTIQUE ENDOMMAGEMENT MAZARS";

/// A bar of unit section and length along X in `n` elements.
fn bar(n: usize, material: &str) -> String {
    format!(
        "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 0. 0. ; L = DROI {n} A B ; MO = MODE L {LAW} BARR ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO {material} SECT 1. ;
         CA = (BLOQ UX A) ET (BLOQ UY L) ET (BLOQ UZ L) ; CB = BLOQ UX B ; TAB.PRECISION = 1.E-10 ;"
    )
}

/// Unit cells free to move sideways, pulled along Y by their upper side `HA`.
fn cell(kind: &str) -> String {
    let (options, mesh) = match kind {
        "CUB8" => (
            "DIME 3 ELEM CUB8",
            "V = (L TRAN 2 (0. 1. 0.)) VOLU TRAN 2 (0. 0. 1.) ; HA = POIN V PLAN (0. 1. 0.) (1. 1. 0.) (0. 1. 1.) 1.E-6 ;
             CA = (BLOQ UX (POIN V PLAN A (0. 1. 0.) (0. 0. 1.) 1.E-6)) ET (BLOQ UY (POIN V PLAN A B (0. 0. 1.) 1.E-6))
                  ET (BLOQ UZ (POIN V PLAN A B (0. 1. 0.) 1.E-6)) ; HF = (ENVE V) ELEM APPUYE STRICTEMENT HA ;",
        ),
        _ => (
            "DIME 2 MODE PLAN CONT",
            "V = L TRAN 2 (0. 1.) ; HA = COTE 3 V ; HF = HA ; CA = (BLOQ UX (COTE 4 V)) ET (BLOQ UY L) ;",
        ),
    };
    let zero = if kind == "CUB8" { " 0." } else { "" };
    format!(
        "OPTI {options} ELEM {kind} ; A = 0. 0.{zero} ; B = 1. 0.{zero} ; L = DROI 2 A B ; {mesh} MO = MODE V {LAW} ;
         TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO {} ; CB = BLOQ UY HA ;
         TAB.PRECISION = 1.E-10 ;",
        material(TENSION)
    )
}

fn driven(values: &[f64]) -> String {
    let times: Vec<f64> = (0..=values.len()).map(|i| i as f64).collect();
    format!(
        "TAB.BLOCAGES_MECANIQUES = CA ET CB ; TAB.TEMPS_CALCULES = PROG {} ;
         TAB.CHARGEMENT = CHAR DIMP (DEPI CB 1.) (EVOL MANU (PROG {}) (PROG 0. {})) ; PASAPAS TAB ;",
        list(&times[1..]),
        list(&times),
        list(values)
    )
}

fn check(program: &str, comp: &str, strains: &[f64]) {
    let reads: String = (1..=strains.len())
        .map(|k| {
            format!(
                "A{k} = MINI (EXCO {comp} (TAB.CONTRAINTES. {k})) ; B{k} = MAXI (EXCO {comp} (TAB.CONTRAINTES. {k})) ;
                 D{k} = MAXI (EXCO D (TAB.VARIABLES_INTERNES. {k})) ; Y{k} = MAXI (EXCO KAPP (TAB.VARIABLES_INTERNES. {k})) ;"
            )
        })
        .collect();
    let r = ok(&format!("{program} {} {reads}", driven(strains)));
    let mut largest = K0;
    for (k, &e) in (1..).zip(strains) {
        let (y, law) = if e > 0.0 { (e, TENSION) } else { (-e * NU * 2f64.sqrt(), COMPRESSION) };
        largest = largest.max(y);
        let intact = left(law, largest);
        close(r.real(&format!("A{k}")), intact * E * e, 1e-8);
        close(r.real(&format!("B{k}")), intact * E * e, 1e-8);
        assert!((r.real(&format!("D{k}")) - (1.0 - intact)).abs() < 1e-9);
        close(r.real(&format!("Y{k}")), largest, 1e-9);
    }
}

/// Peak, softening, unloading along the secant, then growth again.
#[test]
fn simple_tension_and_compression() {
    let pulled = [0.6e-4, 1e-4, 1.4e-4, 3e-4, 0.4e-4, 2.9e-4, 3e-4, 5e-4, 2e-3];
    let pushed = [-3e-4, -8e-4, -2e-3, -0.5e-3, -2e-3, -6e-3];
    for strains in [&pulled[..], &pushed[..]] {
        for n in [1, 3] {
            check(&bar(n, &material(TENSION)), "EFFX", strains);
        }
        for kind in ["QUA4", "TRI3", "CUB8"] {
            check(&cell(kind), "SMYY", strains);
        }
    }
}

/// Mazars is asymmetric: tension breaks what compression leaves whole.
#[test]
fn compression_damages_later_than_tension() {
    let damage = |e: f64| {
        ok(&format!(
            "{} {} D = MAXI (EXCO D (TAB.VARIABLES_INTERNES. 1)) ;",
            bar(1, &material(TENSION)),
            driven(&[e])
        ))
        .real("D")
    };
    assert_eq!(damage(-3e-4), 0.0);
    assert!(damage(3e-4) > 0.8);
}

/// A bar pulled by `share` of its largest force, or pushed for a negative one:
/// beyond the peak no state has an equilibrium, whatever the steps; below it the
/// state is on the rising branch.
fn check_force(share: f64, steps: usize) {
    let late = [0.9, 5e3];
    let stress = |law: [f64; 2], y: f64| left(law, y) * y;
    // Equivalent strain of a unit strain.
    let (law, scale) = if share > 0.0 { (late, 1.0) } else { (COMPRESSION, NU * 2f64.sqrt()) };
    // From a fine search, along the equivalent strain.
    let peak = (1000..200_000).map(|i| stress(law, 1e-7 * i as f64)).fold(0.0, f64::max) / scale;
    let times: Vec<f64> = (1..=steps).map(|i| i as f64 / steps as f64).collect();
    let (report, _) = listing(&format!(
        "{} TAB.BLOCAGES_MECANIQUES = CA ; TAB.TEMPS_CALCULES = PROG {} ;
         TAB.CHARGEMENT = CHAR MECA (FORC FX {:?} B) (EVOL MANU (PROG 0. 1.) (PROG 0. 1.)) ; PASAPAS TAB ;
         U = EXTR (TAB.DEPLACEMENTS. {steps}) UX B ;",
        bar(2, &material(late)),
        list(&times),
        share * peak * E
    ));
    if share.abs() > 1.0 {
        let error = report.error.expect("no equilibrium");
        assert!(error.message.contains("pas de convergence"), "{error}");
        return;
    }
    let y = report.real("U") * share.signum() * scale;
    close(stress(law, y) / scale, share.abs() * peak, 1e-8);
    assert!(stress(law, y * 1.0001) > stress(law, y), "{share} {y:e}");
}

#[test]
fn a_force_below_the_peak_stays_on_the_rising_branch() {
    for share in [0.3, 0.9, 0.99, 0.9999, -0.3, -0.9, -0.99, -0.9999] {
        [1, 7].iter().for_each(|&steps| check_force(share, steps));
    }
}

#[test]
fn a_pull_beyond_the_peak_is_refused() {
    for share in [1.0001, 1.01, 1.2, 2.0, 5.0, 100.0] {
        [1, 7].iter().for_each(|&steps| check_force(share, steps));
    }
}

#[test]
fn a_push_beyond_the_peak_is_refused() {
    for share in [1.0001, 1.01, 1.2, 2.0, 5.0, 100.0] {
        [1, 7].iter().for_each(|&steps| check_force(-share, steps));
    }
}

/// In large displacements a bar stretched ten times would carry these forces if its
/// residual stress stayed constant. The force over the initial section never
/// passes its peak, whatever the stretch.
#[test]
fn a_large_pull_beyond_the_peak_is_refused() {
    let program = |force: f64, steps: usize| {
        let times: Vec<f64> = (1..=steps).map(|i| i as f64 / steps as f64).collect();
        format!(
            "{} TAB.GRANDS_DEPLACEMENTS = VRAI ; TAB.BLOCAGES_MECANIQUES = CA ; TAB.TEMPS_CALCULES = PROG {} ;
             TAB.CHARGEMENT = CHAR MECA (FORC FX {force:?} B) (EVOL MANU (PROG 0. 1.) (PROG 0. 1.)) ;
             PASAPAS TAB ; U = EXTR (TAB.DEPLACEMENTS. {steps}) UX B ;",
            bar(2, &material(TENSION)),
            list(&times)
        )
    };
    // The peak is the threshold here: the stretch times E KTR0.
    let peak = E * K0 * (1.0 + 2.0 * K0).sqrt();
    for steps in [1, 7] {
        for share in [1.0001, 1.01, 2.0, 20.0, -20.0] {
            let e = fails(&program(share * peak, steps), ErrorKind::Value);
            assert!(e.message.contains("pas de convergence"), "{e}");
        }
        let stretch = 1.0 + ok(&program(0.999 * peak, steps)).real("U");
        close(stretch * (stretch * stretch - 1.0) / 2.0 * E, 0.999 * peak, 1e-8);
        assert!(stretch * stretch < 1.0 + 2.0 * K0);
    }
}

fn check_side(kind: &str, share: f64, large: &str) {
    let e = fails(
        &format!(
            "{} TAB.GRANDS_DEPLACEMENTS = {large} ; TAB.BLOCAGES_MECANIQUES = CA ; TAB.TEMPS_CALCULES = PROG 1. ;
             TAB.CHARGEMENT = CHAR MECA (PRES MASS MO {:?} HF) (EVOL MANU (PROG 0. 1.) (PROG 0. 1.)) ;
             PASAPAS TAB ;",
            cell(kind),
            -share * E * K0
        ),
        ErrorKind::Value,
    );
    assert!(e.message.contains("pas de convergence"), "{e}");
}

#[test]
fn a_plane_side_pulled_beyond_the_peak_is_refused() {
    for large in ["FAUX", "VRAI"] {
        [1.01, 3.0, 30.0].iter().for_each(|&share| check_side("QUA4", share, large));
    }
}

#[test]
fn a_solid_side_pulled_beyond_the_peak_is_refused() {
    ["FAUX", "VRAI"].iter().for_each(|large| check_side("CUB8", 1.2, large));
}

/// A notched plate, where tension and compression mix and the tangent is not
/// symmetric: the supports and the pulled side balance each other all along.
#[test]
fn a_notched_plate_stays_balanced() {
    for large in ["FAUX", "VRAI"] {
        let r = ok(&format!(
            "OPTI DIME 2 MODE PLAN CONT ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; L = DROI 6 A B ; V = L TRAN 6 (0. 1.) ;
             MO = MODE V {LAW} ; TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO {} BETA 1.06 ;
             CA = (BLOQ UY (L ELEM COMP (POIN L PROC (0.34 0.)) B)) ET (BLOQ UX B) ; CB = BLOQ UY (COTE 3 V) ;
             TAB.PRECISION = 1.E-9 ; TAB.GRANDS_DEPLACEMENTS = {large} ; {}
             R1 = MAXI (RESU (EXCO FY (REAC CB (TAB.DEPLACEMENTS. 1)))) ;
             R4 = MAXI (RESU (EXCO FY (REAC CB (TAB.DEPLACEMENTS. 4)))) ;
             S4 = MAXI (RESU (EXCO FY (REAC CA (TAB.DEPLACEMENTS. 4)))) ;
             D1 = MAXI (EXCO D (TAB.VARIABLES_INTERNES. 1)) ; D4 = MAXI (EXCO D (TAB.VARIABLES_INTERNES. 4)) ;
             E4 = MINI (EXCO D (TAB.VARIABLES_INTERNES. 4)) ;",
            material([0.9, 2e3]),
            driven(&[0.5e-4, 1e-4, 2e-4, 6e-4])
        ));
        close(r.real("R4"), -r.real("S4"), 1e-8);
        assert!(r.real("D1") < r.real("D4") && r.real("D4") < 1.0 && r.real("E4") >= 0.0);
        assert!(r.real("R4") < r.real("R1"), "it has not softened");
    }
}

#[test]
fn wrong_laws_are_refused() {
    let mate = |parameters: &str, kind, text: &str| {
        let e = fails(&format!("{} {}", bar(1, parameters), driven(&[2e-4])), kind);
        assert!(e.message.contains(text), "{e}");
    };
    let good = material(TENSION);
    for (from, to) in [
        ("KTR0 0.0001", "KTR0 0."),
        ("KTR0 0.0001", "EPSD0 -1.E-4"),
        ("ATRA 0.9", "ATRA -0.1"),
        ("BTRA 12000.0", "BTRA -1."),
        ("ACOM 1.2", "ACOM -1."),
        ("BCOM 2000.", "BCOM -1."),
        ("NU 0.2", "NU 0.2 BETA 0.5"),
    ] {
        assert!(good.contains(from));
        mate(&good.replace(from, to), ErrorKind::Model, "ENDOMMAGEMENT :");
    }
    for name in ["KTR0 0.0001", "ATRA 0.9", "BTRA 12000.0", "ACOM 1.2", "BCOM 2000.", "NU 0.2"] {
        let absent = format!("parametre {} absent", name.split(' ').next().unwrap());
        mate(&good.replace(name, ""), ErrorKind::Model, &absent);
    }
    mate(&format!("{good} EPSD0 1.E-4"), ErrorKind::Model, "meme parametre");
    mate(&good.replace("NU 0.2", "NU 0.5"), ErrorKind::Model, "Poisson");
    mate(&format!("{good} SIGY 1.E6"), ErrorKind::Model, "SIGY");
    let line =
        "OPTI DIME 2 MODE PLAN CONT ELEM SEG2 ; L = DROI 1 (0. 0.) (1. 0.) ; MO = MODE L MECANIQUE ELASTIQUE";
    assert!(fails(&format!("{line} ENDOMMAGEMENT ;"), ErrorKind::Model).message.contains("MAZARS"));
    fails(&format!("{line} ENDOMMAGEMENT MAZARS POUT ;"), ErrorKind::Unsupported);
    fails(&format!("{line} PLASTIQUE ENDOMMAGEMENT MAZARS BARR ;"), ErrorKind::Unsupported);
    fails(&format!("{line} MAZARS BARR ;"), ErrorKind::Unsupported);
}

/// What the law does not reach says so rather than answer elastically.
#[test]
fn unsupported_uses_are_refused() {
    let done = format!("{} {}", bar(1, &material(TENSION)), driven(&[2e-4]));
    fails(&format!("{done} K = KTAN MO (TAB.CONTRAINTES. 1) TAB.CARACTERISTIQUES ;"), ErrorKind::Unsupported);
    let start = bar(1, &format!("{} RHO 2400.", material(TENSION)));
    let e = fails(&format!("{start} TAB.DYNAMIQUE = VRAI ; {}", driven(&[1e-5])), ErrorKind::Unsupported);
    assert!(e.message.contains("ENDOMMAGEMENT"), "{e}");
    let r = ok(&format!("{done} Z = MAXI (EXCO KAPP (ZERO MO VARINTER)) ;"));
    assert_eq!(r.real("Z"), 0.0);
    // The other name of the only isotropic law.
    let other = done.replace("MAZARS", "ISOTROPE");
    let read = "S = MAXI (EXCO EFFX (TAB.CONTRAINTES. 1)) ;";
    assert_eq!(ok(&format!("{done} {read}")).real("S"), ok(&format!("{other} {read}")).real("S"));
}
