//! Isotropic scalar damage of J. Mazars (thesis, Paris 6, 1984; Mazars and
//! Pijaudier-Cabot, J. Eng. Mech. 115, 1989): `s = (1 - D) C e`, where `D` follows
//! the largest equivalent strain ever met, and its exact tangent.
//!
//! The law is written for small strains. In large displacements a force goes as
//! the stretch times the second Piola-Kirchhoff stress, so the residual stress of a
//! broken point, constant in this law, would carry any load once stretched enough.
//! There `1 - D` is also multiplied by `sqrt((1 + 2 KTR0) / (1 + 2 Y))`, the inverse
//! of the stretch since the threshold: in simple tension the force over the initial
//! section is then that of small strains, but for the constant `sqrt(1 + 2 KTR0)`.

use crate::eigen::symmetric_eigen;
use crate::material::{Hooke, Properties, Property, Tensor, isotropic};
use crate::model_error;
use crate::shape::RulePoint;
use gibiane_core::{ModelZone, Physics, Result, Space};

/// `KTR0`, also called `EPSD0`, is the strain at which damage starts in tension.
pub const PARAMETERS: &[&str] = &["KTR0", "EPSD0", "ATRA", "BTRA", "ACOM", "BCOM", "BETA"];

/// Least share `1 - D` of the stiffness left, times `Y / KTR0`: the stress left
/// is then this share of the first one that damages, however large the strain. A
/// constant share would let a broken structure carry any load again, far enough.
const LEFT: f64 = 1e-6;

/// What damage remembers at one point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Damage {
    /// Largest equivalent strain met, `KTR0` at least (`KAPP`).
    pub threshold: f64,
    /// `1 - D`, which keeps its digits when `D` nears one.
    pub intact: f64,
}

impl Default for Damage {
    fn default() -> Self {
        Self { threshold: 0.0, intact: 1.0 }
    }
}

/// Outcome of a strain.
pub struct Damaged {
    pub stress: Tensor,
    pub state: Damage,
    /// Elastic law, to be multiplied by `state.intact`.
    pub elastic: Hooke,
    /// While damage grows, `[a, b]` such that the tangent has `a b^T` on top of the
    /// secant stiffness: the undamaged stress, and the slope of `1 - D`.
    pub growth: Option<[Tensor; 2]>,
}

/// Refuses a value out of the range of its parameter.
pub fn check(name: &str, value: f64) -> Result<()> {
    let (valid, range) = match name {
        "KTR0" | "EPSD0" | "YOUN" => (value > 0.0, "strictement positif"),
        // Negative values choose the regularised laws of tension.
        "ATRA" => (value != -10.0, "different de -10"),
        "BTRA" | "ACOM" | "BCOM" => (value >= 0.0, "positif ou nul"),
        "BETA" => (value >= 1.0, "superieur ou egal a 1"),
        _ => return Ok(()),
    };
    if valid && value.is_finite() {
        return Ok(());
    }
    Err(model_error(format!("ENDOMMAGEMENT : {name} = {value:E} doit etre {range}")))
}

/// Parameters of the law over a zone.
pub struct Mazars<'a> {
    space: Space,
    bar: bool,
    large: bool,
    young: Property<'a>,
    nu: Property<'a>,
    start: Property<'a>,
    /// `A` and `B` in tension, then in compression.
    softening: [[Property<'a>; 2]; 2],
    beta: Option<Property<'a>>,
}

impl<'a> Mazars<'a> {
    /// `large` when the strains given to the law are those of Green-Lagrange.
    pub fn new(zone: &'a ModelZone, props: &Properties<'a>, rule: &[RulePoint], large: bool) -> Result<Self> {
        let get = |name| props.require(name, rule);
        if props.has("KTR0") && props.has("EPSD0") {
            return Err(model_error("ENDOMMAGEMENT : KTR0 et EPSD0 sont le meme parametre"));
        }
        Ok(Self {
            space: zone.space,
            bar: zone.physics == Physics::Bar,
            large,
            young: get("YOUN")?,
            // The strain across a bar takes part in the damage.
            nu: get("NU")?,
            start: get(if props.has("EPSD0") { "EPSD0" } else { "KTR0" })?,
            softening: [[get("ATRA")?, get("BTRA")?], [get("ACOM")?, get("BCOM")?]],
            beta: props.get("BETA", rule)?,
        })
    }

    pub fn at(&self, e: usize, g: usize) -> Result<Law> {
        let read = |name: &str, p: &Property| {
            let value = p.at(e, g);
            check(name, value).map(|()| value)
        };
        let (young, nu) = (read("YOUN", &self.young)?, self.nu.at(e, g));
        // Refuses a coefficient that only plane stress admits.
        let solid = isotropic(Space::Solid, young, nu)?;
        let [[at, bt], [ac, bc]] = &self.softening;
        let start = read("KTR0", &self.start)?;
        let tension = [read("ATRA", at)?, read("BTRA", bt)?];
        if tension[0] < -10.0 && tension[1] <= start {
            return Err(model_error(format!(
                "ENDOMMAGEMENT : avec ATRA < -10, BTRA = {:E} est la deformation de rupture et doit depasser KTR0",
                tension[1]
            )));
        }
        Ok(Law {
            space: self.space,
            bar: self.bar,
            large: self.large,
            young,
            nu,
            elastic: if self.bar || self.space == Space::Solid {
                solid
            } else {
                isotropic(self.space, young, nu)?
            },
            start,
            tension,
            compression: [read("ACOM", ac)?, read("BCOM", bc)?],
            beta: self.beta.as_ref().map_or(Ok(1.0), |b| read("BETA", b))?,
        })
    }
}

/// The law at one point.
pub struct Law {
    space: Space,
    bar: bool,
    large: bool,
    young: f64,
    nu: f64,
    elastic: Hooke,
    start: f64,
    tension: [f64; 2],
    compression: [f64; 2],
    beta: f64,
}

/// Equivalent strain, share of tension in it, and their slopes along the
/// principal strains.
struct Measure {
    equivalent: f64,
    slope: [f64; 3],
    tension: f64,
    tension_slope: [f64; 3],
}

/// `sqrt(sum <e_i>^2)`, and `sum <e_i> t_i` over its square, `t` being the
/// strains that the positive undamaged stresses cause.
fn measure(nu: f64, e: [f64; 3]) -> Measure {
    let positive = e.map(|v| v.max(0.0));
    let equivalent = positive.iter().map(|v| v * v).sum::<f64>().sqrt();
    if equivalent == 0.0 {
        return Measure { equivalent, slope: [0.0; 3], tension: 0.0, tension_slope: [0.0; 3] };
    }
    // Stresses for a unit modulus.
    let (lambda, double) = (nu / ((1.0 + nu) * (1.0 - 2.0 * nu)), 1.0 / (1.0 + nu));
    let trace: f64 = e.iter().sum();
    let pull = e.map(|v| (lambda * trace + double * v).max(0.0));
    let all: f64 = pull.iter().sum();
    let caused = pull.map(|s| (1.0 + nu) * s - nu * all);
    let square = equivalent * equivalent;
    let tension = positive.iter().zip(&caused).map(|(e, t)| e * t).sum::<f64>() / square;
    let slope = positive.map(|v| v / equivalent);
    let sum: f64 = positive.iter().sum();
    let weight: [f64; 3] =
        std::array::from_fn(|j| if pull[j] > 0.0 { (1.0 + nu) * positive[j] - nu * sum } else { 0.0 });
    let common = lambda * weight.iter().sum::<f64>();
    let tension_slope = std::array::from_fn(|k| {
        let own = if e[k] > 0.0 { caused[k] } else { 0.0 };
        (own + common + double * weight[k]) / square - 2.0 * tension * slope[k] / equivalent
    });
    // Beyond these limits only by rounding, or for a negative Poisson ratio.
    if (0.0..=1.0).contains(&tension) {
        Measure { equivalent, slope, tension, tension_slope }
    } else {
        Measure { equivalent, slope, tension: tension.clamp(0.0, 1.0), tension_slope: [0.0; 3] }
    }
}

impl Law {
    /// `1 - D_i(y)` and its slope. A negative `ATRA` selects, in tension, the
    /// exponential law (`-10 < a < 0`) or the linear one (`a < -10`, `b` being the
    /// strain at which damage reaches one).
    fn softened(&self, [a, b]: [f64; 2], y: f64) -> (f64, f64) {
        if a < -10.0 {
            if y >= b {
                return (0.0, 0.0);
            }
            let share = self.start / (b - self.start);
            return (share * (b - y) / y, -share * b / (y * y));
        }
        if a < 0.0 {
            let left = self.start / y * (-b * (y - self.start)).exp();
            return (left, -left * (1.0 / y + b));
        }
        let decay = a * (-b * (y - self.start)).exp();
        let rest = self.start * (1.0 - a) / y;
        (rest + decay, -rest / y - b * decay)
    }

    /// Undamaged strain under an undamaged stress, thickness included.
    pub fn elastic_strain(&self, stress: &Tensor) -> Tensor {
        self.elastic.strain(stress)
    }

    /// Stress and damage that a strain, less any thermal one, causes from `old`.
    pub fn update(&self, strain: &Tensor, old: &Damage) -> Damaged {
        let mut full = *strain;
        // Strain across a bar or a plane under no stress there, and its ratio to
        // the sum of the others: damage does not change it.
        let across = if self.bar {
            full = [strain[0], -self.nu * strain[0], -self.nu * strain[0], 0.0, 0.0, 0.0];
            0.0
        } else if self.space == Space::PlaneStress {
            let ratio = -self.nu / (1.0 - self.nu);
            full[2] = ratio * (strain[0] + strain[1]);
            ratio
        } else {
            0.0
        };
        let undamaged = if self.bar {
            [self.young * strain[0], 0.0, 0.0, 0.0, 0.0, 0.0]
        } else {
            self.elastic.stress(strain)
        };
        let [xx, yy, zz, xy, xz, yz] = full;
        let (values, axes) = symmetric_eigen(&[
            vec![xx, 0.5 * xy, 0.5 * xz],
            vec![0.5 * xy, yy, 0.5 * yz],
            vec![0.5 * xz, 0.5 * yz, zz],
        ]);
        let m = measure(self.nu, [values[0], values[1], values[2]]);
        let mut state = Damage { threshold: old.threshold.max(self.start), ..*old };
        let mut slope = [0.0; 3];
        if m.equivalent > state.threshold {
            let y = m.equivalent;
            state.threshold = y;
            let ((t, dt), (c, dc)) = (self.softened(self.tension, y), self.softened(self.compression, y));
            let pressed = 1.0 - m.tension;
            let (wt, wc) = (m.tension.powf(self.beta), pressed.powf(self.beta));
            let slack = if self.beta == 1.0 { 0.0 } else { 1.0 - wt - wc };
            let mut intact = slack + wt * t + wc * c;
            let least = LEFT * self.start / y;
            let mut change = if intact < least {
                intact = least;
                m.slope.map(|s| -least / y * s)
            } else {
                let turn = |w: f64, left: f64| self.beta * w.powf(self.beta - 1.0) * (left - 1.0);
                let turn = turn(m.tension, t) - turn(pressed, c);
                std::array::from_fn(|k| (wt * dt + wc * dc) * m.slope[k] + turn * m.tension_slope[k])
            };
            if self.large {
                let square = 1.0 + 2.0 * y;
                let shrink = ((1.0 + 2.0 * self.start) / square).sqrt();
                change = std::array::from_fn(|k| shrink * (change[k] - intact / square * m.slope[k]));
                intact *= shrink;
            }
            if intact < old.intact {
                state.intact = intact;
                slope = change;
            }
        }
        let growth = slope.iter().any(|s| *s != 0.0).then(|| {
            let along = |i: usize, j: usize| (0..3).map(|k| slope[k] * axes[k][i] * axes[k][j]).sum::<f64>();
            let mut b = [along(0, 0), along(1, 1), along(2, 2), along(0, 1), along(0, 2), along(1, 2)];
            if self.bar {
                b = [b[0] - self.nu * (b[1] + b[2]), 0.0, 0.0, 0.0, 0.0, 0.0];
            } else if self.space == Space::PlaneStress {
                b = [b[0] + across * b[2], b[1] + across * b[2], 0.0, b[3], 0.0, 0.0];
            }
            [undamaged, b]
        });
        let mut elastic = Hooke { stiffness: self.elastic.stiffness, compliance: self.elastic.compliance };
        if self.bar {
            elastic.stiffness = [[0.0; 6]; 6];
            elastic.stiffness[0][0] = self.young;
        }
        Damaged { stress: undamaged.map(|s| state.intact * s), state, elastic, growth }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn law(space: Space, nu: f64, beta: f64) -> Law {
        Law {
            space,
            bar: false,
            large: false,
            young: 30e9,
            nu,
            elastic: isotropic(space, 30e9, nu).unwrap(),
            start: 1e-4,
            tension: [0.9, 1e4],
            compression: [1.2, 2e3],
            beta,
        }
    }

    /// The tangent is the derivative of the stress, whatever the mixture of
    /// tension and compression.
    #[test]
    fn the_tangent_is_consistent() {
        let strains = [
            [3e-4, -1e-4, 2e-5, 1.5e-4, -8e-5, 6e-5],
            [2e-4, 1.5e-4, 1.2e-4, 3e-5, 1e-5, -2e-5],
            [-9e-4, 1e-4, 2.2e-4, 4e-4, 3e-5, 5e-5],
            [-2e-3, 3e-4, 3.5e-4, 1e-5, 0.0, 0.0],
        ];
        for space in [Space::Solid, Space::PlaneStress, Space::PlaneStrain] {
            for (nu, beta) in [(0.2, 1.0), (0.2, 1.06), (0.0, 1.0), (-0.2, 1.3)] {
                for large in [false, true] {
                    // Given, exponential and linear laws of tension.
                    for tension in [[0.9, 1e4], [-0.5, 5e3], [-20.0, 2e-2]] {
                        let law = Law { large, tension, ..law(space, nu, beta) };
                        for mut strain in strains {
                            if space != Space::Solid {
                                strain = [strain[0], strain[1], 0.0, strain[3], 0.0, 0.0];
                            }
                            let own: &[usize] =
                                if space == Space::Solid { &[0, 1, 2, 3, 4, 5] } else { &[0, 1, 3] };
                            let at = law.update(&strain, &Damage::default());
                            assert!(at.state.intact > 0.0 && at.state.intact < 1.0);
                            let [a, b] = at.growth.unwrap();
                            for &j in own {
                                let h = 1e-10;
                                let moved = |s: f64| {
                                    let mut e = strain;
                                    e[j] += s;
                                    law.update(&e, &Damage::default()).stress
                                };
                                let (up, down) = (moved(h), moved(-h));
                                for &i in own {
                                    let got = at.state.intact * at.elastic.stiffness[i][j] + a[i] * b[j];
                                    let want = (up[i] - down[i]) / (2.0 * h);
                                    assert!(
                                        (got - want).abs() < 1e-5 * 30e9,
                                        "{space:?} {nu} {i}{j} {got:e} {want:e}"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// `D` never decreases and stays under one; the stress of a broken point does
    /// not grow again.
    #[test]
    fn damage_is_irreversible_and_bounded() {
        for (a, b) in [(1.0, 2e4), (0.8, 1e4), (3.0, 1e4), (0.0, 0.0)] {
            let mut law = law(Space::Solid, 0.2, 1.0);
            law.tension = [a, b];
            let (mut state, mut last) = (Damage::default(), 0.0);
            for i in 1..4000 {
                let e = 1e-6 * 1.01f64.powi(i);
                let out = law.update(&[e, -0.2 * e, -0.2 * e, 0.0, 0.0, 0.0], &state);
                assert!(out.state.intact <= state.intact && out.state.intact > 0.0);
                if e > 1e-3 {
                    assert!(out.stress[0] <= last * (1.0 + 1e-9), "{a} {e:e}");
                }
                last = out.stress[0];
                state = out.state;
                // Back to nothing: the damage stays.
                assert_eq!(law.update(&[0.0; 6], &state).state, state);
            }
        }
    }

    /// In large displacements the force over the initial section, the stretch times
    /// the stress, never grows again after the peak, however large the stretch.
    #[test]
    fn a_stretched_broken_bar_does_not_stiffen() {
        for (a, b) in [(0.9, 1.2e4), (0.5, 1e4), (1.0, 2e4), (0.0, 0.0)] {
            let mut law = law(Space::Solid, 0.2, 1.0);
            (law.bar, law.large, law.tension) = (true, true, [a, b]);
            let mut last = f64::INFINITY;
            for i in 0..2000 {
                let e = 1e-4 * 1.01f64.powi(i);
                let out = law.update(&[e, 0.0, 0.0, 0.0, 0.0, 0.0], &Damage::default());
                let force = (1.0 + 2.0 * e).sqrt() * out.stress[0];
                assert!(force > 0.0 && force <= last * (1.0 + 1e-12), "{a} {e:e} {force:e} {last:e}");
                last = force;
            }
        }
    }

    #[test]
    fn values_out_of_range_are_refused() {
        for (name, bad) in [("KTR0", 0.0), ("EPSD0", -1e-4), ("ATRA", -10.0), ("BCOM", -1.0), ("BETA", 0.9)] {
            assert!(check(name, bad).is_err() && check(name, f64::NAN).is_err());
            assert!(check(name, f64::INFINITY).is_err());
            assert!(check(name, 1.0).is_ok());
        }
    }
}
