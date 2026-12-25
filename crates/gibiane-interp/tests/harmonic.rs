//! `IMPE` and `RESO` against closed forms: with `F = Fr cos(wt) + Fi sin(wt)`
//! and `U = Ur cos(wt) + Ui sin(wt)`, `Ur + i Ui = (K - w2 M - i w C)^-1 F`.

mod common;

use common::*;
use gibiane_core::ErrorKind;

/// Spring 800 N/m, mass 2 kg and dashpot 4 N.s/m at one point, so `w0 = 20`.
const SDOF: &str = "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ;
    KS = RIGI UX 800. P ; MS = MASS UX 2. P ; CS = AMOR 0.005 KS ;";

fn sdof(omega: &str, load: &str) -> String {
    format!(
        "{SDOF} W = {omega} ;
         KT = (IMPE KS RAIDEUR) ET (IMPE MS W MASSE) ET (IMPE CS W AMORTISSEMENT) ;
         U = RESO KT ({load}) ; UR = EXTR U UX P ; UI = EXTR U IUX P ;"
    )
}

/// `(a + i b) / (k - m w2 - i c w)`.
fn oscillator(w: f64, a: f64, b: f64) -> (f64, f64) {
    let (re, im) = (800.0 - 2.0 * w * w, -4.0 * w);
    let d = re * re + im * im;
    ((a * re + b * im) / d, (b * re - a * im) / d)
}

#[test]
fn damped_oscillator_over_frequencies_and_loads() {
    for w in [0.0, 1.0, 19.9, 20.0, 20.1, 500.0] {
        for (load, a, b) in [
            ("FORC FX 10. P", 10.0, 0.0),
            ("FORC IFX 10. P", 0.0, 10.0),
            ("(FORC FX 3. P) ET (FORC IFX (-4.) P)", 3.0, -4.0),
        ] {
            let r = ok(&sdof(&format!("{w:?}"), load));
            let (ur, ui) = oscillator(w, a, b);
            let size = ur.hypot(ui);
            assert!((r.real("UR") - ur).abs() <= 1e-12 * size, "w={w} ur={} {ur}", r.real("UR"));
            assert!((r.real("UI") - ui).abs() <= 1e-12 * size, "w={w} ui={} {ui}", r.real("UI"));
        }
    }
}

/// Zero phase well below resonance, a quarter period late at it, opposed above;
/// the pulsation is in rad/s, so 5 Hz is `10 PI`.
#[test]
fn phase_and_units() {
    let phase = |omega: &str| ok(&format!("{} A = ATG UI UR ;", sdof(omega, "FORC FX 10. P"))).real("A");
    assert_eq!(phase("0."), 0.0);
    assert_eq!(phase("20."), 90.0);
    assert!(phase("2000.") > 179.0);
    let r = ok(&sdof("2. * PI * 5.", "FORC FX 10. P"));
    let (ur, ui) = oscillator(10.0 * std::f64::consts::PI, 10.0, 0.0);
    close(r.real("UR"), ur, 1e-12);
    close(r.real("UI"), ui, 1e-12);
    // IMPE takes 1 rad/s when none is given.
    let r = ok(&format!(
        "{SDOF} KT = (IMPE KS RAIDEUR) ET (IMPE MS MASSE) ;
        U = RESO KT (FORC FX 10. P) ; UR = EXTR U UX P ;"
    ));
    close(r.real("UR"), 10.0 / 798.0, 1e-13);
}

/// A bar of two elements pushed at its end, then with its support moved: at zero
/// frequency the real part is the static solution and the reactions match.
#[test]
fn static_limit_blockings_reactions_and_support_motion() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; C = 2. 0. ;
        L = (DROI 1 A B) ET (DROI 1 B C) ; MO = MODE L MECANIQUE ELASTIQUE BARR ;
        MA = MATE MO YOUN 100. NU 0. RHO 6. SECT 1. ;
        BX = BLOQ UX A ; BL = (BLOQ UY L) ET BX ; K = (RIGI MO MA) ET BL ; M = MASS MO MA ;
        F = FORC FX 5. C ; US = RESO K F ; S = EXTR US UX C ;
        KI = IMPE K RAIDEUR ; U0 = RESO (KI ET (IMPE M 0. MASSE)) F ;
        S0 = EXTR U0 UX C ; I0 = EXTR U0 IUX C ;
        R = REAC KI U0 ; R0 = EXTR R FX A ; RI = EXTR R IFX A ;
        KW = KI ET (IMPE M 3. MASSE) ;
        V = RESO KW (DEPI BX 1.E-2) ;
        VA = EXTR V UX A ; VC = EXTR V UX C ; VI = EXTR V IUX C ;
        G = RESO KW (FORC IFX 5. C) ; H = KRES KW (FORC IFX 5. C) ;
        GC = EXTR G IUX C ; HC = EXTR H IUX C ; ");
    assert!(r.real("I0").abs() < 1e-15, "{}", r.real("I0"));
    close(r.real("S0"), r.real("S"), 1e-12);
    close(r.real("R0"), -5.0, 1e-12);
    assert!(r.real("RI").abs() < 1e-12);
    close(r.real("VA"), 1e-2, 1e-12);
    assert!(r.real("VI").abs() < 1e-15);
    // Consistent mass of each bar: rho A L / 6 [2 1; 1 2] = [2 1; 1 2], w2 = 9.
    let (d1, d2, off) = (200.0 - 9.0 * 4.0, 100.0 - 9.0 * 2.0, -100.0 - 9.0 * 1.0);
    let ub = -off * 1e-2 * d2 / (d1 * d2 - off * off);
    close(r.real("VC"), -off * ub / d2, 1e-12);
    close(r.real("HC"), r.real("GC"), 1e-7);
}

/// Chain wall - k - m - k - m - k - wall, dashpot on the first mass only.
const CHAIN: &str = "OPTI DIME 2 ELEM SEG2 ;
    P0 = 0. 0. ; P1 = 1. 0. ; P2 = 2. 0. ; P3 = 3. 0. ;
    L = (DROI 1 P0 P1) ET (DROI 1 P1 P2) ET (DROI 1 P2 P3) ;
    MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 100. NU 0. SECT 1. ;
    BL = (BLOQ UY L) ET (BLOQ UX P0) ET (BLOQ UX P3) ; K = (RIGI MO MA) ET BL ;
    M = (MASS UX 1. P1) ET (MASS UX 1. P2) ; KI = IMPE K RAIDEUR ;";

#[test]
fn coupled_degrees_of_freedom_with_a_local_dashpot() {
    for (w, solve, rtol) in
        [(3.0, "RESO", 1e-12), (12.0, "RESO", 1e-12), (25.0, "RESO", 1e-12), (12.0, "KRES", 1e-7)]
    {
        let r = ok(&format!(
            "{CHAIN} W = {w:?} ; C = AMOR 1. (RIGI UX 3. P1) ;
             KT = KI ET (IMPE M W MASSE) ET (IMPE C W AMORTISSEMENT) ;
             U = {solve} KT (FORC FX 5. P1) ;
             A = EXTR U UX P1 ; B = EXTR U IUX P1 ; C2 = EXTR U UX P2 ; D = EXTR U IUX P2 ;"
        ));
        // By hand: (a, -k; -k, d) with a = 2k - w2 - 3 i w and d = 2k - w2.
        let d = 200.0 - w * w;
        let (det_re, det_im) = (d * d - 1e4, -3.0 * w * d);
        let size = det_re * det_re + det_im * det_im;
        let over = |x: f64| (x * det_re / size, -x * det_im / size);
        let (u1, u2) = ((over(5.0 * d).0, over(5.0 * d).1), over(500.0));
        close(r.real("A"), u1.0, rtol);
        close(r.real("B"), u1.1, rtol);
        close(r.real("C2"), u2.0, rtol);
        close(r.real("D"), u2.1, rtol);
    }
}

/// Without damping there is no steady response at a natural frequency, whether
/// the two terms cancel coefficient by coefficient or only as a whole.
#[test]
fn undamped_resonance_is_singular() {
    for omega in ["20.", "2. * PI * (20. / (2. * PI))", "400. ** 0.5"] {
        let program = format!(
            "{SDOF} W = {omega} ; KT = (IMPE KS RAIDEUR) ET (IMPE MS W MASSE) ;
             U = RESO KT (FORC FX 1. P) ;"
        );
        fails(&program, ErrorKind::SingularMatrix);
    }
    for omega in ["10.", "300. ** 0.5"] {
        let program = format!("{CHAIN} W = {omega} ; U = RESO (KI ET (IMPE M W MASSE)) (FORC FX 1. P1) ;");
        fails(&program, ErrorKind::SingularMatrix);
    }
    // Close to it the response is large, not refused.
    let r = ok(&sdof("20.0000001", "FORC FX 1. P"));
    close(r.real("UI"), 1.0 / 80.0, 1e-6);
}

#[test]
fn incompatible_inputs_are_refused() {
    for (program, kind) in [
        ("IA = IMPE KS ;", ErrorKind::Operand),
        ("IA = IMPE KS (-1.) MASSE ;", ErrorKind::Value),
        ("IA = IMPE (IMPE KS RAIDEUR) RAIDEUR ;", ErrorKind::Value),
        ("IA = IMPE (RIGI UX 1. P) MS RAIDEUR ;", ErrorKind::Unsupported),
        ("IA = IMPE KS QUELCONQUE ;", ErrorKind::Unsupported),
        ("IA = IMPE (RIGI T 1. P) RAIDEUR ;", ErrorKind::Value),
        ("IA = IMPE (MS ET (BLOQ UX P)) 2. MASSE ;", ErrorKind::Value),
        ("IA = IMPE (CS ET (BLOQ UX P)) 2. AMORTISSEMENT ;", ErrorKind::Value),
        // A load on an imaginary unknown that no matrix holds.
        ("U = RESO KS (FORC IFX 1. P) ;", ErrorKind::Operand),
        (
            "R = RELA 1. UX P + 1. IUX P ; U = RESO ((IMPE KS RAIDEUR) ET R) (FORC FX 1. P) ;",
            ErrorKind::Unsupported,
        ),
    ] {
        fails(&format!("{SDOF} {program}"), kind);
    }
}

/// One mass with `K - M = gap` in exact arithmetic at 1 rad/s, and a dashpot.
fn near_resonance(mass: f64, gap: f64, damping: f64, solve: &str) -> String {
    format!(
        "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ;
         KT = (IMPE (RIGI UX {:?} P) RAIDEUR) ET (IMPE (MASS UX {mass:?} P) 1. MASSE)
           ET (IMPE (AMOR 1. (RIGI UX {damping:?} P)) 1. AMORTISSEMENT) ;
         U = {solve} KT (FORC FX 1. P) ; UR = EXTR U UX P ; UI = EXTR U IUX P ;",
        mass + gap
    )
}

/// What is left of `K - w2 M` counts beside the damping, however small it is
/// beside `K`, and at any scale.
#[test]
fn small_residual_next_to_a_resonance_is_kept() {
    for solve in ["RESO", "KRES"] {
        for (mass, gap, damping) in [
            (1e12, 1.0, 1.0),
            (1e12, 3.0, 1.0),
            (1e12, -1.0, 1.0),
            (1e12, 0.0, 1.0),
            (1e12, 1.0, 1e-3),
            (1e15, 1.0, 1.0),
            (1e15, 0.0, 1.0),
            (9007199254740992.0, 2.0, 1.0),
            (0.5_f64.powi(100), 0.5_f64.powi(140), 0.5_f64.powi(140)),
            (2.0_f64.powi(140), 2.0_f64.powi(100), 2.0_f64.powi(100)),
            // Without damping, as long as the gap is beyond the rounding.
            (1e12, 1.0, 0.0),
            (1e14, 1.0, 0.0),
        ] {
            let r = ok(&near_resonance(mass, gap, damping, solve));
            let d = gap * gap + damping * damping;
            for (name, want) in [("UR", gap / d), ("UI", damping / d)] {
                let got = r.real(name);
                assert!(
                    (got - want).abs() <= 1e-12 / d.sqrt(),
                    "{solve} {mass} {gap} {damping} {name}={got}"
                );
            }
        }
    }
}

/// Every order of `items`.
fn orders(items: &[String]) -> Vec<Vec<String>> {
    if items.len() < 2 {
        return vec![items.to_vec()];
    }
    let mut out = Vec::new();
    for first in 0..items.len() {
        let mut rest = items.to_vec();
        let item = rest.remove(first);
        for mut order in orders(&rest) {
            order.insert(0, item.clone());
            out.push(order);
        }
    }
    out
}

/// Springs and masses given apart, `K - M = 1` and `C = 1` at 1 rad/s, times a
/// scale: `ET` puts them in any order and the response stays `(0.5, 0.5)`.
#[test]
fn response_does_not_depend_on_the_order_of_the_matrices() {
    let p = |e: i32| 2.0_f64.powi(e);
    let sets: [(&[f64], &[f64]); 3] = [
        (&[1e16, 1.0], &[1e16]),
        (&[1e12, 1.0], &[1e12]),
        // Two levels of cancellation, beyond twice the working precision.
        (&[p(160), 1.0], &[p(160) - p(107), p(107)]),
    ];
    for (springs, masses) in sets {
        for scale in [1.0, p(-100), p(100)] {
            let mut parts = vec![format!("(IMPE (AMOR 1. (RIGI UX {scale:?} P)) 1. AMORTISSEMENT)")];
            parts.extend(springs.iter().map(|k| format!("(IMPE (RIGI UX {:?} P) RAIDEUR)", k * scale)));
            parts.extend(masses.iter().map(|m| format!("(IMPE (MASS UX {:?} P) 1. MASSE)", m * scale)));
            for order in orders(&parts) {
                for solve in ["RESO", "KRES"] {
                    let r = ok(&format!(
                        "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; KT = {} ;
                         U = {solve} KT (FORC FX {scale:?} P) ; UR = EXTR U UX P ; UI = EXTR U IUX P ;",
                        order.join(" ET ")
                    ));
                    for name in ["UR", "UI"] {
                        assert!(
                            (r.real(name) - 0.5).abs() <= 1e-12,
                            "{solve} {order:?} {name}={}",
                            r.real(name)
                        );
                    }
                }
            }
        }
    }
}

/// The same holds without `IMPE`.
#[test]
fn static_solution_does_not_depend_on_the_order_of_the_matrices() {
    let parts = ["(RIGI UX 1.E16 P)", "(RIGI UX 1. P)", "((RIGI UX 1.E16 P) * (-1.))"].map(String::from);
    for order in orders(&parts) {
        for solve in ["RESO", "KRES"] {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; U = {solve} ({}) (FORC FX 1. P) ; V = EXTR U UX P ;",
                order.join(" ET ")
            ));
            assert_eq!(r.real("V"), 1.0, "{solve} {order:?}");
        }
    }
}

/// Both springs and both masses may come first: their partial sums overflow, but
/// the weak spring and the dashpot decide the response, `(1 + i) / 2`.
#[test]
fn response_survives_partial_sums_that_overflow() {
    let twice = |part: String| [part.clone(), part];
    let mut parts = Vec::new();
    parts.extend(twice("(IMPE (RIGI UX 1.E308 P) RAIDEUR)".into()));
    parts.extend(twice("(IMPE (MASS UX 1.E308 P) 1. MASSE)".into()));
    parts.push("(IMPE (RIGI UX 1.E-305 P) RAIDEUR)".into());
    parts.push("(IMPE (AMOR 1. (RIGI UX 1.E-305 P)) 1. AMORTISSEMENT)".into());
    let mut distinct = orders(&parts);
    distinct.sort();
    distinct.dedup();
    assert_eq!(distinct.len(), 180);
    for order in distinct {
        for solve in ["RESO", "KRES"] {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; U = {solve} ({}) (FORC FX 1.E-305 P) ;
                 UR = EXTR U UX P ; UI = EXTR U IUX P ;",
                order.join(" ET ")
            ));
            close(r.real("UR"), 0.5, 1e-12);
            close(r.real("UI"), 0.5, 1e-12);
        }
    }
}

/// Without the weak spring and the dashpot, the same terms are a resonance, also
/// when `K` and `w2 M` differ by a rounding.
#[test]
fn undamped_resonance_near_the_largest_number_is_singular() {
    for mass in ["1.E308", "(1.E308 * (1. + 4.E-16))"] {
        for order in ["K ET K ET M ET M", "K ET M ET K ET M", "M ET M ET K ET K"] {
            for solve in ["RESO", "KRES"] {
                let program = format!(
                    "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; K = IMPE (RIGI UX 1.E308 P) RAIDEUR ;
                     M = IMPE (MASS UX {mass} P) 1. MASSE ; U = {solve} ({order}) (FORC FX 1. P) ;"
                );
                fails(&program, ErrorKind::SingularMatrix);
            }
        }
    }
}

/// Springs from the smallest number to the largest one, in every order.
#[test]
fn static_solution_over_the_whole_range_of_numbers() {
    let spring = |k: &str| format!("(RIGI UX {k} P)");
    let minus = |k: &str| format!("((RIGI UX {k} P) * (-1.))");
    let (large, less) = (spring("1.E308"), minus("1.E308"));
    let sums = [
        (vec![large.clone(), large.clone(), less.clone(), less.clone(), spring("1.E-305")], "1.E-305"),
        (vec![large.clone(), large.clone(), less.clone(), less.clone(), spring("5.E-324")], "5.E-324"),
        (vec![large.clone(), large.clone(), less], "1.E308"),
        (vec![spring("5.E-324")], "5.E-324"),
    ];
    for (parts, load) in sums {
        for order in orders(&parts) {
            for solve in ["RESO", "KRES"] {
                let r = ok(&format!(
                    "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; U = {solve} ({}) (FORC FX {load} P) ; V = EXTR U UX P ;",
                    order.join(" ET ")
                ));
                close(r.real("V"), 1.0, 1e-12);
            }
        }
    }
    // A total beyond the largest number is said so, not taken for a mechanism.
    for solve in ["RESO", "KRES"] {
        let program =
            format!("OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; U = {solve} ({large} ET {large}) (FORC FX 1. P) ;");
        fails(&program, ErrorKind::Value);
    }
}

/// Two springs in series, by hand: `2 p - q = 2` and `q - p = -1.25` in units of
/// the stiffness. The norms of `KRES` must hold for any load.
#[test]
fn solvers_agree_for_loads_of_any_size() {
    for (k, fp, fq) in [
        ("8.E307", "1.6E308", "(-1.E308)"),
        ("1.", "2.E200", "(-1.25E200)"),
        ("1.", "2.E-200", "(-1.25E-200)"),
    ] {
        for solve in ["RESO", "KRES"] {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; Q = 1. 0. ; L = DROI 1 P Q ;
                 MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN {k} NU 0. SECT 1. ;
                 K = (RIGI MO MA) ET (BLOQ UY L) ET (RIGI UX {k} P) ;
                 U = {solve} K ((FORC FX {fp} P) ET (FORC FX {fq} Q)) ;
                 A = (EXTR U UX P) * {k} / {fp} ; B = (EXTR U UX Q) * {k} / {fp} ;"
            ));
            close(r.real("A"), 0.375, 1e-9);
            close(r.real("B"), -0.25, 1e-9);
        }
    }
}

/// `K - w2 M` that is only rounding noise leaves the damping alone at work.
#[test]
fn damped_resonance_through_rounding() {
    for solve in ["RESO", "KRES"] {
        for omega in ["20.", "2. * PI * (20. / (2. * PI))", "400. ** 0.5"] {
            let r = ok(&sdof(omega, "FORC FX 10. P").replace("RESO", solve));
            assert!(r.real("UR").abs() < 1e-12, "{}", r.real("UR"));
            close(r.real("UI"), 0.125, 1e-12);
        }
    }
}

/// An ordinary system gives the same solution whether or not a harmonic one is
/// solved with it at another point.
#[test]
fn ordinary_system_beside_a_harmonic_one() {
    for (k, solve) in [("1000000000001.", "RESO"), ("1000000000001.", "KRES"), ("1000000000004.", "RESO")] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; Q = 1. 0. ;
             K = (RIGI UX {k} P) ET ((RIGI UX 1000000000000. P) * (-1.)) ;
             H = IMPE (RIGI UX 2. Q) RAIDEUR ; F = (FORC FX 1. P) ET (FORC FX 1. Q) ;
             A = EXTR ({solve} K (FORC FX 1. P)) UX P ; U = {solve} (K ET H) F ;
             B = EXTR U UX P ; C = EXTR U UX Q ; "
        ));
        close(r.real("B"), r.real("A"), 1e-15);
        close(r.real("C"), 0.5, 1e-15);
    }
}

/// Noise of a cancelled `K - w2 M` never passes for a stiffness: whatever the
/// scale, when a weak spring or a relation ties the masses, when a dashpot sits
/// where the mode does not move, or beside other oscillators.
#[test]
fn undamped_mode_stays_singular() {
    let one = |k: &str, m: &str, w: &str, p: &str| {
        format!("(IMPE (RIGI UX {k} {p}) RAIDEUR) ET (IMPE (MASS UX {m} {p}) {w} MASSE)")
    };
    let w = "(2. * PI * (20. / (2. * PI)))";
    let points = "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; Q = 1. 0. ; R = 2. 0. ;";
    let resonant = one("800.", "2.", w, "P");
    let mut cases = Vec::new();
    for (k, m) in [("8.E-18", "2.E-20"), ("8.E17", "2.E15"), ("0.3", "0.1"), ("4.E11", "3.")] {
        cases.push(format!("KT = {} ;", one(k, m, &format!("(({k} / {m}) ** 0.5)"), "P")));
    }
    // Weak springs between equal masses: they move together.
    for weak in ["1.", "1.E-6", "1.E-9"] {
        cases.push(format!(
            "L = DROI 1 P Q ; MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN {weak} NU 0. SECT 1. ;
             KT = {resonant} ET {} ET (IMPE ((RIGI MO MA) ET (BLOQ UY L)) RAIDEUR) ;",
            one("800.", "2.", w, "Q")
        ));
    }
    cases.push(format!(
        "KT = {resonant} ET {} ET (IMPE ((RIGI UX 0. P) ET (RELA 1. UX P - 1. UX Q)) RAIDEUR) ;",
        one("800.", "2.", w, "Q")
    ));
    // Symmetric chain: its second mode leaves the middle mass, and its dashpot, at rest.
    cases.push(format!(
        "L = (DROI 1 P Q) ET (DROI 1 Q R) ; MO = MODE L MECANIQUE ELASTIQUE BARR ;
         MA = MATE MO YOUN 100. NU 0. SECT 1. ;
         KT = (IMPE ((RIGI MO MA) ET (BLOQ UY L)) RAIDEUR) ET {} ET {} ET {}
           ET (IMPE (AMOR 1. (RIGI UX 3. Q)) {w} AMORTISSEMENT) ;",
        one("700.", "2.", w, "P"),
        one("750.", "2.", w, "Q"),
        one("700.", "2.", w, "R")
    ));
    // Beside an independent oscillator, itself damped and close to resonance.
    cases.push(format!(
        "KT = {resonant} ET {} ET (IMPE (AMOR 1. (RIGI UX 1. Q)) 1. AMORTISSEMENT) ;",
        one("1000000000001.", "1000000000000.", "1.", "Q")
    ));
    for case in cases {
        for solve in ["RESO", "KRES"] {
            let program = format!("{points} {case} U = {solve} KT (FORC FX 1. P) ;");
            fails(&program, ErrorKind::SingularMatrix);
        }
    }
}

/// Bounds are refused wherever they enter the harmonic matrix.
#[test]
fn unilateral_conditions_are_refused_in_any_order() {
    for sense in ["MAXI", "MINI"] {
        for matrix in [
            "IMPE (KS ET B) RAIDEUR",
            "(IMPE KS RAIDEUR) ET B",
            "B ET (IMPE KS RAIDEUR)",
            "(IMPE KS RAIDEUR) ET B ET (IMPE MS 3. MASSE)",
            "(IMPE MS 3. MASSE) ET (IMPE CS 3. AMORTISSEMENT) ET B",
            "(IMPE (KS ET (BLOQ UY P)) RAIDEUR) ET B",
        ] {
            for solve in ["RESO", "KRES"] {
                let program =
                    format!("{SDOF} B = BLOQ UX {sense} P ; U = {solve} ({matrix}) (FORC FX 1. P) ;");
                fails(&program, ErrorKind::Unsupported);
            }
        }
        fails(
            &format!("{SDOF} B = BLOQ IUX {sense} P ; U = RESO ((IMPE KS RAIDEUR) ET B) (FORC FX 1. P) ;"),
            ErrorKind::Unsupported,
        );
        // Without a harmonic matrix they still hold.
        let r = ok(&format!(
            "{SDOF} B = BLOQ UX {sense} P ; U = RESO (KS ET B) (FORC FX 8. P) ; V = EXTR U UX P ;"
        ));
        let want = if sense == "MAXI" { 0.0 } else { 0.01 };
        assert!((r.real("V") - want).abs() < 1e-15);
    }
}

/// Largest gap between the two parts of `a` and `b`, relative to the size of `b`.
fn distance(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).abs().max((a[1] - b[1]).abs()) / b[0].hypot(b[1])
}

/// `K = 2`, `w2 M = 1`, `w C = 1`: the response `(0.5, 0.5)` does not depend on
/// `w`, even where its square is beyond the range of the numbers.
#[test]
fn pulsations_whose_square_leaves_the_range() {
    let p = |e: i32| 2.0_f64.powi(e);
    for (scale, e) in
        [(0, 0), (0, 500), (0, -500), (300, -340), (-332, 0), (332, 0), (-300, 360), (400, 600), (-400, -600)]
    {
        let (k, w) = (p(scale), p(e));
        // Mass and dashpot times the powers of `w`, one at a time.
        let (m, c) = (k / w / w, k / w);
        if !(m.is_normal() && c.is_normal()) {
            continue;
        }
        for solve in ["RESO", "KRES"] {
            let r = ok(&format!(
                "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; W = {w:?} ;
                 KT = (IMPE (RIGI UX {:?} P) RAIDEUR) ET (IMPE (MASS UX {m:?} P) W MASSE)
                   ET (IMPE (AMOR 1. (RIGI UX {c:?} P)) W AMORTISSEMENT) ;
                 U = {solve} KT (FORC FX {k:?} P) ; UR = EXTR U UX P ; UI = EXTR U IUX P ;",
                2.0 * k
            ));
            let got = [r.real("UR"), r.real("UI")];
            assert!(distance(got, [0.5, 0.5]) <= 1e-12, "{solve} k={k:e} w={w:e} {got:?}");
        }
        // The same oscillator without its dashpot, at its natural frequency.
        for solve in ["RESO", "KRES"] {
            fails(
                &format!(
                    "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ;
                     KT = (IMPE (RIGI UX {k:?} P) RAIDEUR) ET (IMPE (MASS UX {m:?} P) {w:?} MASSE) ;
                     U = {solve} KT (FORC FX {k:?} P) ;"
                ),
                ErrorKind::SingularMatrix,
            );
        }
    }
    // A product that is itself too large is still refused.
    for part in ["(MASS UX 1. P) 1.E155 MASSE", "(AMOR 1. (RIGI UX 1.E200 P)) 1.E155 AMORTISSEMENT"] {
        fails(&format!("OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; I = IMPE {part} ;"), ErrorKind::Value);
    }
}

/// Any damping, down to the smallest number, decides between a response and a
/// resonance; what is left of `K - w2 M` stays beside it.
#[test]
fn smallest_dampings_beside_a_cancelled_stiffness() {
    let tiny = f64::from_bits(1);
    for solve in ["RESO", "KRES"] {
        for (large, gap, damping, load) in [
            (1e16, 1.0, 1e-305, 1.0),
            (1e16, 1.0, 1e-310, 1.0),
            (1e16, 1.0, tiny, 1.0),
            (1e16, -1.0, 1e-310, 1.0),
            (1e300, 1e280, tiny, 1e280),
            (1e16, 0.0, 1e-310, 1e-310),
            (1e308, 0.0, tiny, tiny),
            (1e308, 1e-310, 1e-310, 1e-310),
            (1e308, tiny, tiny, tiny),
            (1e-300, 1e-318, 1e-318, 1e-318),
        ] {
            let parts = |damping: f64| {
                let mut parts = vec![
                    format!("(IMPE (RIGI UX {large:?} P) RAIDEUR)"),
                    format!("(IMPE (MASS UX {large:?} P) 1. MASSE)"),
                ];
                if gap != 0.0 {
                    parts.push(format!("(IMPE (RIGI UX ({gap:?}) P) RAIDEUR)"));
                }
                if damping != 0.0 {
                    parts.push(format!("(IMPE (AMOR 1. (RIGI UX {damping:?} P)) 1. AMORTISSEMENT)"));
                }
                orders(&parts)
            };
            let program = |order: &[String]| {
                format!(
                    "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; U = {solve} ({}) (FORC FX {load:?} P) ;
                     UR = EXTR U UX P ; UI = EXTR U IUX P ;",
                    order.join(" ET ")
                )
            };
            // In units of the load, so that no square vanishes.
            let (g, c) = (gap / load, damping / load);
            let want = [g / (g * g + c * c), c / (g * g + c * c)];
            for order in parts(damping) {
                let r = ok(&program(&order));
                let got = [r.real("UR"), r.real("UI")];
                assert!(distance(got, want) <= 1e-12, "{solve} {order:?} {got:?} {want:?}");
                if solve == "RESO" && want[1] > 0.0 {
                    assert!((got[1] / want[1] - 1.0).abs() < 1e-12 || (got[1] - want[1]).abs() <= tiny);
                }
            }
            for order in parts(0.0) {
                fails(&program(&order), ErrorKind::SingularMatrix);
            }
        }
    }
}

/// Two masses in a damped chain, a support that holds them, reactions included:
/// a power of two on every matrix and load leaves the displacements as they are.
#[test]
fn coupled_response_at_any_scale() {
    let run = |solve: &str, scale: f64| {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; P0 = 0. 0. ; P1 = 1. 0. ; P2 = 2. 0. ;
             L = (DROI 1 P0 P1) ET (DROI 1 P1 P2) ;
             MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN {:?} NU 0. SECT 1. ;
             KI = IMPE ((RIGI MO MA) ET (BLOQ UY L) ET (BLOQ UX P0)) RAIDEUR ;
             M = IMPE ((MASS UX {scale:?} P1) ET (MASS UX {scale:?} P2)) 2. MASSE ;
             C = IMPE (AMOR 1. (RIGI UX {scale:?} P1)) 2. AMORTISSEMENT ;
             U = {solve} (KI ET M ET C) (FORC FX {scale:?} P2) ; R = REAC KI U ;
             A = EXTR U UX P1 ; B = EXTR U IUX P1 ; D = EXTR U UX P2 ; E = EXTR U IUX P2 ;
             RR = (EXTR R FX P0) / {scale:?} ; RI = (EXTR R IFX P0) / {scale:?} ;",
            8.0 * scale
        ));
        ["A", "B", "D", "E", "RR", "RI"].map(|name| r.real(name))
    };
    for solve in ["RESO", "KRES"] {
        let want = run(solve, 1.0);
        for e in [-1060, -1000, -700, 700, 1000] {
            // `powi` alone returns 0 below the normal numbers.
            let power = |e: i32| 2.0_f64.powi(e / 2) * 2.0_f64.powi(e - e / 2);
            let got = run(solve, power(e));
            for (k, (a, b)) in got.iter().zip(want).enumerate() {
                // The reactions are themselves rounded among the subnormal numbers.
                let atol = if k > 3 && e < -1022 { 2.0_f64.powi(-1073 - e) } else { 1e-9 };
                assert!((a - b).abs() <= atol, "{solve} 2^{e}: {got:?} {want:?}");
            }
        }
    }
}

/// A response beyond the largest number is an error, not an infinite value.
#[test]
fn infinite_response_is_refused() {
    for solve in ["RESO", "KRES"] {
        for matrix in ["RIGI UX 1.E-310 P", "IMPE (RIGI UX 1.E-310 P) RAIDEUR"] {
            let program =
                format!("OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; U = {solve} ({matrix}) (FORC FX 1. P) ;");
            let e = fails(&program, ErrorKind::SingularMatrix);
            assert!(e.to_string().contains("plus grand reel"), "{e}");
        }
    }
}

/// Loads of very different sizes on independent points keep their responses.
#[test]
fn loads_of_very_different_sizes() {
    for solve in ["RESO", "KRES"] {
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; P = 0. 0. ; Q = 1. 0. ;
             K = IMPE ((RIGI UX 1. P) ET (RIGI UX 1.E300 Q)) RAIDEUR ;
             U = {solve} K ((FORC FX 1.E100 P) ET (FORC FX 1.E250 Q)) ;
             A = EXTR U UX P ; B = EXTR U UX Q ;"
        ));
        close(r.real("A"), 1e100, 1e-12);
        close(r.real("B"), 1e-50, 1e-12);
    }
}

/// `VIBR` takes the same symmetric system as `RESO`, with its imaginary equations
/// negated: the damping is refused, not dropped to give an undamped mode.
#[test]
fn vibr_does_not_drop_the_damping_of_an_impedance() {
    let e = fails(
        &format!(
            "{SDOF} K = (IMPE KS RAIDEUR) ET (IMPE CS 20. AMORTISSEMENT) ; M = (-1.) * (IMPE MS MASSE) ;
             B = VIBR PROCHE (PROG 3.) K M ;"
        ),
        ErrorKind::SingularMatrix,
    );
    assert!(e.to_string().contains("VIBR"), "{e}");
}
