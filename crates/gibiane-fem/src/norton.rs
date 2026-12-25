//! Norton's creep law (`FLUAGE NORTON`): under a constant equivalent stress `s`
//! the equivalent creep strain is `p = AF1 s^AF2 t^AF3`, and it hardens by the
//! strain: the rate depends on `s` and `p`, not on the time.
//!
//! With `y = p^(1/AF3)` that rate is `dy/dt = (AF1 s^AF2)^(1/AF3)`: it has no
//! singularity at the start, whatever `AF3`. Backward Euler on `y`,
//! `y(n+1) = y(n) + h (AF1 s(n+1)^AF2)^(1/AF3)`, is exact for a constant stress,
//! and leaves one unknown, `z = ln(s / s_trial)`, root of the increasing convex
//! function `exp(z) - 1 + S D(z) / s_trial`, where `D` is the increment of `p` and
//! `S` is `3 G`, or `E` for a bar. Powers are only taken through their logarithms.
//!
//! The flow follows the stress deviator: see `viscoplast`, which holds the rest.

use gibiane_core::{Error, Result};

/// `SMAX`, a reference stress for the scheme of Cast3M, is not used by this one.
pub const PARAMETERS: [&str; 4] = ["AF1", "AF2", "AF3", "SMAX"];

/// Refuses a value that the law cannot use.
pub fn check(name: &str, value: f64) -> Result<()> {
    let (ok, wanted) = match name {
        "NU" => (value > -1.0 && value < 0.5, "entre -1 et 0.5 exclus"),
        "YOUN" | "AF2" | "AF3" | "SMAX" => (value > 0.0, "strictement positif"),
        "AF1" => (value >= 0.0, "positif ou nul"),
        _ => (true, ""),
    };
    if ok && value.is_finite() {
        return Ok(());
    }
    let wanted = if ok { "" } else { wanted };
    Err(Error::value(format!("FLUAGE NORTON : {name} = {value:E} doit etre fini {wanted}").trim_end()))
}

/// The law at one point.
#[derive(Clone, Copy, Debug)]
pub struct Norton {
    pub amplitude: f64,
    pub exponent: f64,
    pub hardening: f64,
}

/// What a step adds.
pub struct Creep {
    /// Increment of `p`.
    pub increment: f64,
    /// Equivalent stress left.
    pub left: f64,
    /// `D ds/dD`
    pub stiffening: f64,
}

/// `ln(1 + exp(u))` and its derivative.
fn soft_plus(u: f64) -> (f64, f64) {
    if u > 0.0 {
        (u + (-u).exp().ln_1p(), 1.0 / (1.0 + (-u).exp()))
    } else {
        (u.exp().ln_1p(), u.exp() / (1.0 + u.exp()))
    }
}

impl Norton {
    /// Creep over the time `lapse` from the cumulated strain `old`, when the
    /// elastic stress would be `start`. `None` when nothing moves.
    pub fn creep(&self, stiffness: f64, start: f64, old: f64, lapse: f64) -> Result<Option<Creep>> {
        let Self { amplitude, exponent: n, hardening: m } = *self;
        if lapse == 0.0 || start == 0.0 || amplitude == 0.0 {
            return Ok(None);
        }
        // `ln r = constant + n z / m`, for the increment `r` of `y`.
        let constant = lapse.ln() + (amplitude.ln() + n * start.ln()) / m;
        let before = old.ln();
        let at = |z: f64| {
            let rate = constant + n * z / m;
            if old == 0.0 {
                let d = (m * rate).exp();
                return (d, n * d);
            }
            let (grown, share) = soft_plus(rate - before / m);
            let grown = m * grown;
            // Not through `exp_m1` where the ratio of both strains may overflow.
            let d = if grown < 1.0 { old * grown.exp_m1() } else { (before + grown).exp() - old };
            (d, (old + d) * n * share)
        };
        // `z` that gives an increment.
        let giving = |d: f64| {
            let rate = if old == 0.0 {
                d.ln() / m
            } else {
                let ratio = d / old;
                let grown = if ratio < 1e300 { ratio.ln_1p() } else { d.ln() - before } / m;
                before / m + if grown > 40.0 { grown } else { grown.exp_m1().ln() }
            };
            (rate - constant) * m / n
        };
        // The stress relaxes entirely at most. Of the stress and what it loses,
        // one at least is the half.
        let most = start / stiffness;
        let mut high = giving(most).min(0.0);
        let mut low = giving(0.5 * most).min(0.5f64.ln()) - 1e-9 * (1.0 + high.abs());
        if !(low.is_finite() && high.is_finite()) {
            // Strains below the smallest number.
            return if most < 1e-290 { Ok(None) } else { Err(self.out_of_range(lapse)) };
        }
        let doubt = 4e-16 * (1.0 + (m * constant.abs() + before.abs().min(1e3)) / n);
        let mut z = high;
        for iteration in 0..200 {
            let (d, slope) = at(z);
            let value = z.exp_m1() + stiffness * d / start;
            let step = value / (z.exp() + stiffness * slope / start);
            if !step.is_finite() {
                break;
            }
            if step.abs() <= doubt + 4e-16 * z.abs() || value.abs() <= 1e-16 {
                let z = (z - step).clamp(low, high);
                let (increment, slope) = at(z);
                if increment == 0.0 || slope == 0.0 {
                    return Ok(None);
                }
                let left = start * z.exp();
                return Ok(Some(Creep { increment, left, stiffening: left * (increment / slope) }));
            }
            *(if value > 0.0 { &mut high } else { &mut low }) = z;
            let newton = z - step;
            let halve = iteration > 40 && iteration % 2 == 0;
            z = if newton > low && newton < high && !halve { newton } else { 0.5 * (low + high) };
        }
        Err(self.out_of_range(lapse))
    }

    fn out_of_range(&self, lapse: f64) -> Error {
        let Self { amplitude, exponent, hardening } = self;
        Error::value(format!(
            "FLUAGE NORTON : ecoulement hors des nombres representables (AF1 = {amplitude:E}, \
             AF2 = {exponent:E}, AF3 = {hardening:E}, pas de temps {lapse:E})"
        ))
    }

    /// `ds/dD` at a null stress. `None` where no stress flows to first order.
    pub fn resistance(&self, old: f64, lapse: f64) -> Option<f64> {
        let Self { amplitude, exponent: n, hardening: m } = *self;
        let power = if old > 0.0 { n / m } else { n };
        if lapse == 0.0 || amplitude == 0.0 || power > 1.0 {
            return None;
        }
        if power < 1.0 {
            return Some(0.0);
        }
        Some(if old > 0.0 {
            ((old.ln() - amplitude.ln()) / m - lapse.ln() - old.ln()).exp() / m
        } else {
            (-amplitude.ln() - m * lapse.ln()).exp()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const S: f64 = 1e5;

    fn law(amplitude: f64, exponent: f64, hardening: f64) -> Norton {
        Norton { amplitude, exponent, hardening }
    }

    /// The implicit equation itself, in logarithms, over many decades.
    #[test]
    fn the_implicit_equation_holds() {
        let mut flowed = 0;
        for n in [0.5, 1.0, 3.0, 8.0, 50.0] {
            for m in [0.1, 0.5, 1.0, 2.0] {
                for amplitude in [1e-200, 1e-30, 1e-8, 1.0, 1e30] {
                    for old in [0.0, 1e-300, 1e-9, 1e-2] {
                        for lapse in [1e-12, 1.0, 1e12] {
                            for start in [1e-6, 1.0, 1e3] {
                                let law = law(amplitude, n, m);
                                let Some(u) = law.creep(S, start, old, lapse).unwrap() else { continue };
                                let what = format!("{law:?} {old} {lapse} {start}");
                                assert!(u.left > 0.0 && u.left <= start, "{what}");
                                // `D` loses its digits against `old`: judged where it has some.
                                if u.increment > 1e-6 * old && u.increment > 1e-280 {
                                    let rate = lapse.ln() + (amplitude.ln() + n * u.left.ln()) / m;
                                    let after = (old + u.increment).powf(1.0 / m);
                                    let grown = after - old.powf(1.0 / m);
                                    if grown > 1e-280 && grown > 1e-6 * after {
                                        assert!(
                                            (grown.ln() - rate).abs() < 1e-8 * (1.0 + rate.abs()),
                                            "{what}"
                                        );
                                        flowed += 1;
                                    }
                                }
                                let gap = u.left + S * u.increment - start;
                                assert!(gap.abs() <= 1e-12 * start, "{what}: {gap:e}");
                            }
                        }
                    }
                }
            }
        }
        assert!(flowed > 500, "{flowed}");
    }

    /// Without any elastic relaxation, the strain is that of the notice.
    #[test]
    fn a_constant_stress_gives_the_creep_curve_in_any_steps() {
        for m in [0.3, 1.0, 1.7] {
            let law = law(2e-9, 3.0, m);
            let mut p = 0.0;
            for lapse in [0.1, 2.0, 0.4, 7.5] {
                p += law.creep(1e-12, 50.0, p, lapse).unwrap().unwrap().increment;
            }
            let expected = 2e-9 * 50f64.powi(3) * 10f64.powf(m);
            assert!((p / expected - 1.0).abs() < 1e-12, "{m}: {p:e} {expected:e}");
        }
    }

    #[test]
    fn nothing_moves_without_stress_time_or_amplitude() {
        for (amplitude, start, lapse) in [(1.0, 0.0, 1.0), (1.0, 1.0, 0.0), (0.0, 1.0, 1.0)] {
            assert!(law(amplitude, 3.0, 0.5).creep(S, start, 0.0, lapse).unwrap().is_none());
        }
        assert!(law(1.0, 3.0, 0.5).creep(S, 1e-300, 0.0, 1.0).unwrap().is_none());
    }

    #[test]
    fn values_outside_the_law_are_refused() {
        for name in ["YOUN", "AF1", "AF2", "AF3", "SMAX", "NU"] {
            for value in [f64::NAN, f64::INFINITY, -1.0] {
                assert!(check(name, value).is_err(), "{name} {value}");
            }
        }
        assert!(check("AF1", 0.0).is_ok() && check("AF2", 0.0).is_err() && check("AF3", 0.0).is_err());
    }
}
