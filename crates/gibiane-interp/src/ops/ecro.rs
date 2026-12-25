//! `ECRO`: hardening curve and Young modulus from a conventional tensile curve.
//!
//! The notice gives the syntax and the preconditions, not the formulas. The ones
//! here are the standard uniaxial conversions, with `e = dl/l0` and `s = F/S0`:
//!
//! - `HPP`: strain `e`, stress `s`;
//! - `REACTUALISE` (updated lagrangian): logarithmic strain `ln(1 + e)` and
//!   Cauchy stress `s (1 + e)`, the section keeping its volume;
//! - `TOTAL` (total lagrangian): Green-Lagrange strain `e + e^2 / 2` and second
//!   Piola-Kirchhoff stress `s / (1 + e)`.
//!
//! The plastic strain of a point is its strain less its stress over the Young
//! modulus of the curve; the elastic limit, second point of the curve, has none
//! by definition.

use crate::args::Args;
use crate::eval::Interp;
use gibiane_core::{Curve, Error, Evolution, Result, Value};
use std::rc::Rc;

#[derive(Clone, Copy)]
enum Measure {
    Small,
    Total,
    Updated,
}

impl Measure {
    fn strain(self, e: f64) -> f64 {
        match self {
            Self::Small => e,
            Self::Updated => e.ln_1p(),
            Self::Total => e * (1.0 + 0.5 * e),
        }
    }

    /// `(a, b)` such that the stress of a conventional point is `s a / b`.
    fn stress_factors(self, e: f64) -> (f64, f64) {
        match self {
            Self::Small => (1.0, 1.0),
            Self::Updated => (1.0 + e, 1.0),
            Self::Total => (1.0, 1.0 + e),
        }
    }
}

/// Product of `up` over that of `down`, all finite and `down` not zero. Only the
/// result can overflow or lose digits among the subnormal numbers.
fn ratio(up: [f64; 3], down: [f64; 2]) -> f64 {
    // `v = m 2^k`, exactly, with `1 <= |m| < 2`, or zero.
    let split = |v: f64| {
        let (v, shift) = if v.is_subnormal() { (v * 2.0_f64.powi(54), 54) } else { (v, 0) };
        let k = if v == 0.0 { 0 } else { (v.to_bits() >> 52 & 0x7ff) as i32 - 1023 };
        // Two factors: `2^-k` alone is not a normal number for the largest `k`.
        (v * 2.0_f64.powi(-k / 2) * 2.0_f64.powi(-k - -k / 2), k - shift)
    };
    let (mut m, mut k) = (1.0, 0);
    for (n, j) in up.map(split) {
        (m, k) = (m * n, k + j);
    }
    for (n, j) in down.map(split) {
        (m, k) = (m / n, k - j);
    }
    m * 2.0_f64.powi(k / 2) * 2.0_f64.powi(k - k / 2)
}

/// `EVOL1 FLOT1 = ECRO 'HPP' | 'TOTAL' | 'REACTUALISE' EVOL2`.
pub fn hardening(_: &mut Interp, args: &mut Args) -> Result<Vec<Value>> {
    let measure = match args.keyword(&["HPP", "TOTA", "REAC"]) {
        Some("HPP") => Measure::Small,
        Some("TOTA") => Measure::Total,
        Some(_) => Measure::Updated,
        None => return Err(args.missing("MOT 'HPP', 'TOTAL' ou 'REACTUALISE'")),
    };
    let input = args.need_evolution()?;
    let [curve] = input.curves.as_slice() else {
        return Err(Error::operand("ECRO : on attend une EVOLUTIO d'une seule courbe"));
    };
    let (curve, young) = convert(measure, curve)?;
    Ok(vec![Value::Evolution(Rc::new(Evolution { curves: vec![curve] })), Value::real(young)])
}

fn convert(measure: Measure, curve: &Curve) -> Result<(Curve, f64)> {
    let (x, y) = (&curve.x, &curve.y);
    let refuse = |what: String| Err(Error::value(format!("ECRO : {what}")));
    if x.len() != y.len() || x.len() < 2 {
        return refuse("il faut au moins 2 points".into());
    }
    if x.iter().chain(y).any(|v| !v.is_finite()) {
        return refuse("valeur non finie dans la courbe".into());
    }
    if x[0] != 0.0 || y[0] != 0.0 {
        return refuse("le premier point de la courbe de traction doit etre l'origine (0, 0)".into());
    }
    if x[1] <= 0.0 || y[1] <= 0.0 {
        return refuse("le deuxieme point (limite d'elasticite) doit etre strictement positif".into());
    }
    let young = y[1] / x[1];
    if !young.is_finite() || young <= 0.0 {
        return refuse("module de Young non representable".into());
    }
    // Elastic strain of the stress `v a / b`. A subnormal stress or modulus has lost
    // digits, so it is not used.
    let elastic = |v: f64, (a, b): (f64, f64)| {
        let s = v * a / b;
        if s.is_normal() && young.is_normal() { s / young } else { ratio([v, a, x[1]], [y[1], b]) }
    };
    let mut plastic = Vec::with_capacity(x.len() - 1);
    let mut stress = Vec::with_capacity(x.len() - 1);
    for i in 1..x.len() {
        if x[i] <= x[i - 1] {
            return refuse(format!("les deformations doivent croitre (point {})", i + 1));
        }
        if y[i] <= 0.0 {
            return refuse(format!("contrainte nulle ou negative (point {})", i + 1));
        }
        let strain = measure.strain(x[i]);
        let factors = measure.stress_factors(x[i]);
        let s = y[i] * factors.0 / factors.1;
        let recovered = elastic(y[i], factors);
        let p = match measure {
            _ if i == 1 => 0.0,
            // `e1 - s1 / E` is zero: the differences from the elastic limit keep
            // the digits of a point close to it.
            Measure::Small => (x[i] - x[1]) - elastic(y[i] - y[1], factors),
            _ => strain - recovered,
        };
        if !p.is_finite() || !s.is_finite() || s <= 0.0 {
            return refuse(format!("valeur non representable (point {})", i + 1));
        }
        // An increase within a few last digits of the two terms is only rounding.
        // Each term is scaled first: their sum can overflow.
        let digits = 4.0 * f64::EPSILON;
        let noise = digits * strain + digits * recovered;
        if plastic.last().is_some_and(|&q| p - q <= noise) {
            return refuse(format!("la deformation plastique ne croit pas (point {})", i + 1));
        }
        plastic.push(p);
        stress.push(s);
    }
    let out = Curve {
        x_name: "EPSE".into(),
        y_name: "SIGM".into(),
        x: plastic,
        y: stress,
        color: curve.color.clone(),
    };
    Ok((out, young))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn curve(points: &[(f64, f64)]) -> Curve {
        Curve {
            x_name: "X".into(),
            y_name: "Y".into(),
            x: points.iter().map(|p| p.0).collect(),
            y: points.iter().map(|p| p.1).collect(),
            color: String::new(),
        }
    }

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-12 * b.abs().max(1.0), "{a} != {b}");
    }

    /// A tensile curve built from a chosen true stress `K p^n + sy` returns it.
    #[test]
    fn power_law_is_recovered_in_every_measure() {
        let (young, sy, k, n) = (200_000.0, 250.0, 400.0, 0.3);
        let law = |p: f64| sy + k * p.powf(n);
        for measure in [Measure::Small, Measure::Total, Measure::Updated] {
            let mut points = vec![(0.0, 0.0), (sy / young, sy)];
            let wanted: Vec<f64> = vec![0.002, 0.02, 0.1, 0.3];
            for &p in &wanted {
                let s = law(p);
                let strain = p + s / young;
                // Back to conventional values.
                let e = match measure {
                    Measure::Small => strain,
                    Measure::Updated => strain.exp_m1(),
                    Measure::Total => (1.0 + 2.0 * strain).sqrt() - 1.0,
                };
                let conventional = match measure {
                    Measure::Small => s,
                    Measure::Updated => s / (1.0 + e),
                    Measure::Total => s * (1.0 + e),
                };
                points.push((e, conventional));
            }
            let (out, found) = convert(measure, &curve(&points)).unwrap();
            close(found, young);
            close(out.x[0], 0.0);
            let (a, b) = measure.stress_factors(sy / young);
            let limit = sy * a / b;
            close(out.y[0], limit);
            for (i, &p) in wanted.iter().enumerate() {
                close(out.x[i + 1], p);
                close(out.y[i + 1], law(p));
            }
        }
    }

    #[test]
    fn a_tiny_plastic_increment_is_kept() {
        let points = [(0.0, 0.0), (0.015625, 1.0), (0.01562500000001, 1.0)];
        let (out, young) = convert(Measure::Small, &curve(&points)).unwrap();
        assert_eq!(young, 64.0);
        assert_eq!(out.x, [0.0, points[2].0 - points[1].0]);
        let (out, _) = convert(Measure::Total, &curve(&points)).unwrap();
        assert!(out.x[1] > out.x[0]);
        // Cauchy stress over E exceeds the logarithmic strain here.
        assert!(convert(Measure::Updated, &curve(&points)).is_err());
        // The same increment, far enough along for the updated measure.
        let later = [(0.0, 0.0), (0.015625, 1.0), (0.1, 1.0), (0.10000000000001, 1.0)];
        for measure in [Measure::Small, Measure::Total, Measure::Updated] {
            let (out, _) = convert(measure, &curve(&later)).unwrap();
            assert!(out.x.windows(2).all(|p| p[1] > p[0]), "{:?}", out.x);
        }
    }

    #[test]
    fn a_curve_that_stays_elastic_is_refused_despite_rounding() {
        for young in [3.0, 70.0, 64_000.0, 200_000.0, 210_000.0] {
            for k in 2..200 {
                let (first, next) = (0.0013, 0.0013 * f64::from(k) / 1.7 + 0.0013);
                let points = [(0.0, 0.0), (first, young * first), (next, young * next)];
                assert!(convert(Measure::Small, &curve(&points)).is_err(), "{points:?}");
            }
        }
    }

    #[test]
    fn curves_at_both_ends_of_the_range_are_converted() {
        for (first, last) in [(1e307, 1e308), (1e-308, 1e-307)] {
            let points = [(0.0, 0.0), (first, first), (last, 0.9 * last)];
            let (out, young) = convert(Measure::Small, &curve(&points)).unwrap();
            assert_eq!((young, out.x[0]), (1.0, 0.0));
            assert!((out.x[1] / first - 1.0).abs() < 1e-14, "{:?}", out.x);
            // The same strains without plasticity.
            let points = [(0.0, 0.0), (first, first), (last, last)];
            assert!(convert(Measure::Small, &curve(&points)).is_err());
        }
    }

    /// The strains do not depend on the unit of the stresses, even when the modulus
    /// or a stress is subnormal.
    #[test]
    fn plastic_strain_is_independent_of_the_stress_unit() {
        let points = |k: i32| {
            let unit = 2.0_f64.powi(k / 2) * 2.0_f64.powi(k - k / 2);
            [(0.0, 0.0), (0.001, 16.0), (0.1, 18.0), (0.3, 20.0)].map(|(e, s)| (e, s * unit))
        };
        for measure in [Measure::Small, Measure::Total, Measure::Updated] {
            let (want, _) = convert(measure, &curve(&points(0))).unwrap();
            for k in [-1070, -1060, -1030, 1000, 1008] {
                let (out, _) = convert(measure, &curve(&points(k))).unwrap();
                for (a, b) in out.x.iter().zip(&want.x) {
                    assert!((a - b).abs() <= 1e-14 * b, "{k}: {a} != {b}");
                }
            }
        }
        // A subnormal modulus: elastic, then half plastic.
        let elastic = [(0.0, 0.0), (3e10, 1e-307), (6e10, 2e-307)];
        assert!(convert(Measure::Small, &curve(&elastic)).is_err());
        let half = [(0.0, 0.0), (3e10, 1e-307), (6e10, 1.5e-307)];
        close(convert(Measure::Small, &curve(&half)).unwrap().0.x[1], 1.5e10);
        // A stress that vanishes in the total measure.
        let vanishing = [(0.0, 0.0), (1.0, 1e-323), (9.0, 1e-323)];
        assert!(convert(Measure::Small, &curve(&vanishing)).is_ok());
        assert!(convert(Measure::Total, &curve(&vanishing)).is_err());
    }

    #[test]
    fn ratio_goes_through_products_beyond_the_range() {
        let tiny = f64::from_bits(1);
        assert_eq!(ratio([f64::MAX, f64::MAX, 1.0], [f64::MAX, 1.0]), f64::MAX);
        assert_eq!(ratio([tiny, tiny, -3.0], [tiny, tiny]), -3.0);
        assert_eq!(ratio([0.0, 1.0, 1.0], [tiny, 1.0]), 0.0);
        assert_eq!(ratio([f64::MAX, 2.0, 1.0], [1.0, 1.0]), f64::INFINITY);
    }

    #[test]
    fn preconditions_are_refused() {
        for points in [
            &[(0.0, 0.0)][..],
            &[(0.001, 1.0), (0.002, 2.0)],
            &[(0.0, 0.0), (0.0, 1.0)],
            &[(0.0, 0.0), (0.001, -1.0)],
            &[(0.0, 0.0), (0.001, 200.0), (0.001, 210.0)],
            &[(0.0, 0.0), (0.001, 200.0), (0.002, 400.0)],
            &[(0.0, 0.0), (0.001, 200.0), (f64::NAN, 210.0)],
            // Plastic strain decreasing, then flat, after the elastic limit.
            &[(0.0, 0.0), (0.015625, 1.0), (0.01562500000001, 1.5)],
            &[(0.0, 0.0), (0.015625, 1.0), (0.03125, 1.5), (0.046875, 2.5)],
            &[(0.0, 0.0), (0.015625, 1.0), (0.03125, 1.0), (0.046875, 2.0)],
        ] {
            assert!(convert(Measure::Small, &curve(points)).is_err(), "{points:?}");
        }
    }
}
