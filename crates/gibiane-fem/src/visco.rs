//! Isotropic linear viscoelasticity: `FLUAGE MAXWELL` and `FLUAGE KELVIN`.
//!
//! Poisson's ratio is constant, so the whole law is uniaxial: it acts on the
//! strains through the elasticity of a unit Young modulus, `D1`, whatever the
//! element (bar, plane stress or strain, axisymmetric, solid).
//!
//! Generalised Maxwell (`EM0`, `EMi`, `TRi`): `E(t) = EM0 + sum EMi exp(-t/TRi)`.
//! With `e = D1 eps` linear over a step `h`, `x = h/TRi`,
//! `q_i(n+1) = exp(-x) q_i(n) + EMi (1 - exp(-x))/x (e(n+1) - e(n))`,
//! exact for a strain history that is linear between the computed times.
//!
//! Kelvin chain (`YOUN`, `YFi`, `TFi`): `J(t) = 1/YOUN + sum (1 - exp(-t/TFi))/YFi`.
//! Each cell integrates `TFi c' + c = S1 s / YFi` exactly for a stress linear
//! between the computed times, with `S1` the inverse of `D1`.

use crate::material::{Matrix6, Properties, Property, Tensor, apply, isotropic};
use crate::model_error;
use crate::shape::RulePoint;
use gibiane_core::{Behaviour, ModelZone, Physics, Result};

/// Most branches, or cells, a material can give.
pub const BRANCHES: usize = 8;

const MAXWELL_MODULI: [&str; BRANCHES] = ["EM1", "EM2", "EM3", "EM4", "EM5", "EM6", "EM7", "EM8"];
const MAXWELL_TIMES: [&str; BRANCHES] = ["TR1", "TR2", "TR3", "TR4", "TR5", "TR6", "TR7", "TR8"];
const KELVIN_MODULI: [&str; BRANCHES] = ["YF1", "YF2", "YF3", "YF4", "YF5", "YF6", "YF7", "YF8"];
const KELVIN_TIMES: [&str; BRANCHES] = ["TF1", "TF2", "TF3", "TF4", "TF5", "TF6", "TF7", "TF8"];

/// Agreement asked between `YOUN` and the instantaneous modulus of the branches.
const YOUNG_TOLERANCE: f64 = 1e-6;

/// Whether `name` is a parameter of that law beyond the elastic ones.
pub fn is_parameter(behaviour: Behaviour, name: &str) -> bool {
    match behaviour {
        Behaviour::Maxwell => {
            name == "EM0" || MAXWELL_MODULI.contains(&name) || MAXWELL_TIMES.contains(&name)
        }
        Behaviour::Kelvin => KELVIN_MODULI.contains(&name) || KELVIN_TIMES.contains(&name),
        _ => false,
    }
}

/// Refuses a value that the law cannot use.
pub fn check(name: &str, value: f64) -> Result<()> {
    let ok = match name {
        "NU" => value > -1.0 && value < 0.5,
        "EM0" => value >= 0.0,
        "YOUN" => value > 0.0,
        _ if name.starts_with("EM") || name.starts_with("TR") => value > 0.0,
        _ if name.starts_with("YF") || name.starts_with("TF") => value > 0.0,
        _ => return Ok(()),
    };
    if ok && value.is_finite() {
        Ok(())
    } else {
        Err(model_error(format!("FLUAGE : {name} = {value} hors limites")))
    }
}

/// What one point remembers.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct State {
    /// Total strain less the elastic one of the stress.
    pub creep: Tensor,
    /// `D1 eps` (Maxwell) or the stress (Kelvin) at the last time.
    last: Tensor,
    /// Branch stresses (Maxwell) or cell strains (Kelvin).
    pub branches: Vec<Tensor>,
}

/// The law over a zone.
pub struct Viscosity<'a> {
    zone: &'a ModelZone,
    nu: Property<'a>,
    young: Property<'a>,
    /// Long-term modulus of the Maxwell model.
    relaxed: Option<Property<'a>>,
    /// Modulus and time of each branch.
    branches: Vec<[Property<'a>; 2]>,
}

/// The law at one point.
pub struct Point {
    behaviour: Behaviour,
    plane_stress: bool,
    nu: f64,
    young: f64,
    relaxed: f64,
    branches: Vec<[f64; 2]>,
    /// `D1` and its inverse.
    d1: Matrix6,
    s1: Matrix6,
}

/// Answer of a point after a step.
pub struct Update {
    pub stress: Tensor,
    pub tangent: Matrix6,
    pub state: State,
}

/// `exp(-x)`, `g = (1 - exp(-x))/x` and `1 - g`, accurate at both ends.
fn decay(x: f64) -> (f64, f64, f64) {
    let kept = (-x).exp();
    if x < 1e-3 {
        let lost = x * (0.5 - x * (1.0 / 6.0 - x * (1.0 / 24.0 - x / 120.0)));
        return (kept, 1.0 - lost, lost);
    }
    let mean = -(-x).exp_m1() / x;
    (kept, mean, 1.0 - mean)
}

impl<'a> Viscosity<'a> {
    pub fn new(zone: &'a ModelZone, props: &Properties<'a>, rule: &[RulePoint]) -> Result<Self> {
        let maxwell = zone.behaviour == Behaviour::Maxwell;
        let (moduli, times) =
            if maxwell { (MAXWELL_MODULI, MAXWELL_TIMES) } else { (KELVIN_MODULI, KELVIN_TIMES) };
        let mut branches = Vec::new();
        for (modulus, time) in moduli.into_iter().zip(times) {
            match (props.get(modulus, rule)?, props.get(time, rule)?) {
                (None, None) => {}
                (Some(e), Some(t)) if branches.len() < moduli.len() && modulus == moduli[branches.len()] => {
                    branches.push([e, t]);
                }
                (Some(_), Some(_)) => {
                    return Err(model_error(format!(
                        "FLUAGE : {modulus} donne sans {} (branches a numeroter a partir de 1)",
                        moduli[branches.len()]
                    )));
                }
                _ => return Err(model_error(format!("FLUAGE : donner {modulus} et {time} ensemble"))),
            }
        }
        if branches.is_empty() {
            return Err(model_error(format!("FLUAGE : parametres {} et {} absents", moduli[0], times[0])));
        }
        Ok(Self {
            zone,
            nu: props.require("NU", rule)?,
            young: props.require("YOUN", rule)?,
            relaxed: if maxwell { Some(props.require("EM0", rule)?) } else { None },
            branches,
        })
    }

    pub fn at(&self, e: usize, g: usize) -> Result<Point> {
        let (nu, young) = (self.nu.at(e, g), self.young.at(e, g));
        check("NU", nu)?;
        check("YOUN", young)?;
        let names = if self.relaxed.is_some() {
            [MAXWELL_MODULI, MAXWELL_TIMES]
        } else {
            [KELVIN_MODULI, KELVIN_TIMES]
        };
        let mut branches = Vec::with_capacity(self.branches.len());
        for (i, [modulus, time]) in self.branches.iter().enumerate() {
            let pair = [modulus.at(e, g), time.at(e, g)];
            check(names[0][i], pair[0])?;
            check(names[1][i], pair[1])?;
            branches.push(pair);
        }
        let relaxed = match &self.relaxed {
            None => 0.0,
            Some(p) => {
                let relaxed = p.at(e, g);
                check("EM0", relaxed)?;
                let instant = relaxed + branches.iter().map(|b| b[0]).sum::<f64>();
                if (young - instant).abs() > YOUNG_TOLERANCE * instant {
                    return Err(model_error(format!(
                        "FLUAGE MAXWELL : YOUN = {young:E} contredit EM0 + somme des EMi = {instant:E}"
                    )));
                }
                relaxed
            }
        };
        let (d1, s1) = if self.zone.physics == Physics::Bar {
            let mut unit = [[0.0; 6]; 6];
            unit[0][0] = 1.0;
            (unit, unit)
        } else {
            let unit = isotropic(self.zone.space, 1.0, nu)?;
            (unit.stiffness, unit.compliance)
        };
        Ok(Point {
            behaviour: self.zone.behaviour,
            plane_stress: self.zone.physics != Physics::Bar
                && self.zone.space == gibiane_core::Space::PlaneStress,
            nu,
            young,
            relaxed,
            branches,
            d1,
            s1,
        })
    }
}

impl Point {
    /// Stress for `strain` reached a time `lapse` after the state `old`, the
    /// strain (Maxwell) or stress (Kelvin) being linear in between. A null
    /// lapse is the instantaneous response.
    pub fn update(&self, strain: &Tensor, old: &State, lapse: f64) -> Result<Update> {
        if !(lapse >= 0.0 && lapse.is_finite()) {
            return Err(model_error(format!("FLUAGE : pas de temps {lapse:E} negatif ou non fini")));
        }
        let mut state = old.clone();
        state.branches.resize(self.branches.len(), [0.0; 6]);
        let (stress, modulus) = if self.behaviour == Behaviour::Maxwell {
            let e = apply(&self.d1, strain);
            let mut stress = e.map(|v| self.relaxed * v);
            let mut modulus = self.relaxed;
            for (q, &[young, time]) in state.branches.iter_mut().zip(&self.branches) {
                let (kept, mean, _) = decay(lapse / time);
                modulus += young * mean;
                for i in 0..6 {
                    q[i] = kept * q[i] + young * mean * (e[i] - old.last[i]);
                    stress[i] += q[i];
                }
            }
            state.last = e;
            (stress, modulus)
        } else {
            let before = apply(&self.s1, &old.last);
            let mut free = *strain;
            let (mut held, mut moving) = (1.0 / self.young, 1.0 / self.young);
            for (c, &[young, time]) in state.branches.iter().zip(&self.branches) {
                let (kept, _, lost) = decay(lapse / time);
                // Not `1 - kept`, which is null as soon as `kept` rounds to 1.
                held += -(-lapse / time).exp_m1() / young;
                moving += lost / young;
                free.iter_mut().zip(c).for_each(|(f, c)| *f -= kept * c);
            }
            let free = apply(&self.d1, &free);
            let elastic = apply(&self.d1, &before);
            let change: Tensor = std::array::from_fn(|i| (free[i] - held * elastic[i]) / moving);
            let stress: Tensor = std::array::from_fn(|i| old.last[i] + change[i]);
            let gained = apply(&self.s1, &change);
            for (c, &[young, time]) in state.branches.iter_mut().zip(&self.branches) {
                let (kept, _, lost) = decay(lapse / time);
                let spent = -(-lapse / time).exp_m1();
                for i in 0..6 {
                    c[i] = kept * c[i] + (spent * before[i] + lost * gained[i]) / young;
                }
            }
            state.last = stress;
            (stress, 1.0 / moving)
        };
        let mut total = *strain;
        if self.plane_stress {
            total[2] = crate::material::free_thickness_strain(self.nu, total[0], total[1])?;
        }
        let elastic = apply(&self.s1, &stress);
        state.creep = std::array::from_fn(|i| total[i] - elastic[i] / self.young);
        Ok(Update { stress, tangent: self.d1.map(|row| row.map(|v| modulus * v)), state })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gibiane_core::Space;

    fn point(behaviour: Behaviour, space: Space) -> Point {
        let unit = isotropic(space, 1.0, 0.3).unwrap();
        Point {
            behaviour,
            plane_stress: space == Space::PlaneStress,
            nu: 0.3,
            young: 1000.0,
            relaxed: if behaviour == Behaviour::Maxwell { 300.0 } else { 0.0 },
            branches: if behaviour == Behaviour::Maxwell {
                vec![[500.0, 2.0], [200.0, 30.0]]
            } else {
                vec![[2000.0, 2.0], [500.0, 30.0]]
            },
            d1: unit.stiffness,
            s1: unit.compliance,
        }
    }

    /// The tangent is the derivative of the stress, from a loaded state.
    #[test]
    fn tangent_is_the_derivative_of_the_stress() {
        for behaviour in [Behaviour::Maxwell, Behaviour::Kelvin] {
            for space in [Space::PlaneStress, Space::PlaneStrain, Space::Axisymmetric, Space::Solid] {
                for lapse in [0.0, 1e-9, 0.7, 40.0, 1e6] {
                    let law = point(behaviour, space);
                    let first = [1e-3, -2e-4, 0.0, 4e-4, 0.0, 0.0];
                    let old = law.update(&first, &State::default(), 1.5).unwrap().state;
                    let next = [2e-3, 1e-4, 0.0, -3e-4, 0.0, 0.0];
                    let at = law.update(&next, &old, lapse).unwrap();
                    let h = 1e-6;
                    // The third strain is not an unknown of plane stress.
                    for j in (0..6).filter(|&j| !(space == Space::PlaneStress && j == 2)) {
                        let shifted = |sign: f64| {
                            let mut e = next;
                            e[j] += sign * h;
                            law.update(&e, &old, lapse).unwrap().stress
                        };
                        let (up, down) = (shifted(1.0), shifted(-1.0));
                        for i in 0..6 {
                            let slope = (up[i] - down[i]) / (2.0 * h);
                            let scale = 1000.0;
                            assert!(
                                (slope - at.tangent[i][j]).abs() < 1e-8 * scale,
                                "{behaviour:?} {space:?} {lapse} ({i},{j}): {slope} {}",
                                at.tangent[i][j]
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn decay_is_continuous_across_its_series() {
        let (_, below, _) = decay(1e-3 * (1.0 - 1e-12));
        let (_, above, _) = decay(1e-3);
        assert!((below - above).abs() < 1e-13);
        assert_eq!(decay(0.0), (1.0, 1.0, 0.0));
    }

    /// A bar with one branch of the given modulus and time.
    fn bar(behaviour: Behaviour, relaxed: f64, branch: [f64; 2]) -> Point {
        let mut unit = [[0.0; 6]; 6];
        unit[0][0] = 1.0;
        Point {
            behaviour,
            plane_stress: false,
            nu: 0.3,
            young: 1000.0,
            relaxed,
            branches: vec![branch],
            d1: unit,
            s1: unit,
        }
    }

    /// A cell as soft as its time is long still creeps `lapse / (YF TF)`.
    #[test]
    fn kelvin_creeps_when_exp_rounds_to_one() {
        for branch in [[1e-14, 1e17], [1e-297, 1e300]] {
            let law = bar(Behaviour::Kelvin, 0.0, branch);
            let loaded = law.update(&[1e-3, 0.0, 0.0, 0.0, 0.0, 0.0], &State::default(), 0.0).unwrap();
            let later = law.update(&[2e-3, 0.0, 0.0, 0.0, 0.0, 0.0], &loaded.state, 1.0).unwrap();
            assert!((later.stress[0] - 1.0).abs() < 1e-12, "{branch:?}: {}", later.stress[0]);
            assert!((later.state.branches[0][0] - 1e-3).abs() < 1e-15, "{branch:?}");
            assert!((later.state.creep[0] - 1e-3).abs() < 1e-15, "{branch:?}");
        }
    }

    #[test]
    fn maxwell_keeps_its_branch_over_a_tiny_step() {
        for time in [1e17, 1e300] {
            let law = bar(Behaviour::Maxwell, 1e-11, [1000.0, time]);
            let loaded = law.update(&[1e-3, 0.0, 0.0, 0.0, 0.0, 0.0], &State::default(), 0.0).unwrap();
            let later = law.update(&[2e-3, 0.0, 0.0, 0.0, 0.0, 0.0], &loaded.state, 1.0).unwrap();
            assert!((later.stress[0] - 2.0).abs() < 1e-12, "{time}: {}", later.stress[0]);
            assert!((later.tangent[0][0] - 1000.0).abs() < 1e-9, "{time}");
        }
    }

    #[test]
    fn values_outside_the_law_are_refused() {
        for name in ["NU", "YOUN", "EM0", "EM1", "TR1", "YF1", "TF1"] {
            for value in [f64::NAN, f64::INFINITY, -2.0] {
                assert!(check(name, value).is_err(), "{name} = {value}");
            }
        }
        assert!(check("EM0", 0.0).is_ok() && check("EM1", 0.0).is_err() && check("NU", 0.5).is_err());
    }

    #[test]
    fn negative_lapse_is_refused() {
        let law = point(Behaviour::Maxwell, Space::Solid);
        for lapse in [-1.0, f64::NAN, f64::INFINITY] {
            assert!(law.update(&[0.0; 6], &State::default(), lapse).is_err());
        }
    }
}
