//! Von Mises plasticity, perfect or with isotropic or kinematic (Prager) hardening,
//! integrated by radial return, and its consistent tangent (Simo and Hughes,
//! *Computational Inelasticity*, chapter 3).

use crate::material::{Hooke, Matrix6, Properties, Property, Tensor, apply, isotropic};
use crate::model_error;
use crate::shape::RulePoint;
use gibiane_core::{Behaviour, Error, ModelZone, Physics, Result, Space};

/// What plasticity remembers at one point.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Inelastic {
    /// Plastic strain, engineering shears, out-of-plane part included.
    pub strain: Tensor,
    /// Cumulated equivalent plastic strain (`EPSE`).
    pub cumulated: f64,
}

/// Outcome of one strain increment.
pub struct Update {
    pub stress: Tensor,
    pub state: Inelastic,
    pub tangent: Matrix6,
    /// The increment went beyond the yield surface.
    pub yielding: bool,
}

/// Yield stress as a function of the cumulated plastic strain, piecewise linear
/// from `(0, SIGY)`. Beyond the last point of a `TRAC` curve it stays constant.
#[derive(Clone, Debug)]
struct Hardening {
    points: Vec<(f64, f64)>,
    /// Slope after the last point.
    beyond: f64,
}

impl Hardening {
    /// Yield stress and its slope just after `p`.
    fn at(&self, p: f64) -> (f64, f64) {
        let i = self.points.partition_point(|q| q.0 <= p).max(1);
        let (a, slope) = (self.points[i - 1], self.slope(i));
        (a.1 + slope * (p - a.0), slope)
    }

    /// Slope of the segment that ends at the point `i`.
    fn slope(&self, i: usize) -> f64 {
        let Some(b) = self.points.get(i) else { return self.beyond };
        let a = self.points[i - 1];
        (b.1 - a.1) / (b.0 - a.0)
    }

    /// Increment `d` that solves `excess - stiffness d = yield(p + d) - yield(p)`.
    fn increment(&self, p: f64, excess: f64, stiffness: f64) -> f64 {
        let (start, _) = self.at(p);
        let mut i = self.points.partition_point(|q| q.0 <= p).max(1);
        let mut from = (p, start);
        loop {
            let slope = self.slope(i);
            let d = from.0 - p + (excess - stiffness * (from.0 - p) - (from.1 - start)) / (stiffness + slope);
            match self.points.get(i) {
                Some(&end) if p + d > end.0 => from = end,
                _ => return d,
            }
            i += 1;
        }
    }
}

/// Excess over the yield stress, relative to it, that is only rounding. A state
/// left on the yield surface is elastic until it is loaded further: with the
/// plastic tangent there, Newton's iterations cycle when it is unloaded at once.
const ON_SURFACE: f64 = 1e-12;

/// Elastic-plastic law at one point.
pub struct J2 {
    bar: bool,
    planar: bool,
    young: f64,
    shear: f64,
    bulk: f64,
    elastic: Hooke,
    hardening: Hardening,
    /// Slope of the back stress in simple tension.
    kinematic: f64,
}

/// Parameters of the law over a zone.
pub struct Plasticity<'a> {
    zone: &'a ModelZone,
    young: Property<'a>,
    nu: Option<Property<'a>>,
    yield_stress: Option<Property<'a>>,
    modulus: Option<Property<'a>>,
    /// `(total strain, stress)` points of `TRAC` after the origin.
    curve: Option<Vec<(f64, f64)>>,
}

impl<'a> Plasticity<'a> {
    pub fn new(zone: &'a ModelZone, props: &Properties<'a>, rule: &[RulePoint]) -> Result<Self> {
        if !matches!(zone.physics, Physics::Bar | Physics::Elastic) {
            return Err(Error::unsupported(format!("PLASTIQUE pour {}", zone.physics.name())));
        }
        let curve = match props.curve("TRAC") {
            None => None,
            Some(c) => {
                let points: Vec<(f64, f64)> = c.x.iter().copied().zip(c.y.iter().copied()).collect();
                let ordered = points.windows(2).all(|p| p[1].0 > p[0].0 && p[1].1 >= p[0].1);
                if points.len() < 2 || points[0] != (0.0, 0.0) || !ordered || points[1].1 <= 0.0 {
                    return Err(model_error(
                        "TRAC : la courbe part de (0, 0), a abscisses croissantes et sans adoucissement",
                    ));
                }
                Some(points[1..].to_vec())
            }
        };
        let yield_stress = props.get("SIGY", rule)?;
        if curve.is_some() == yield_stress.is_some() {
            return Err(model_error("PLASTIQUE : donner TRAC, ou SIGY (et H)"));
        }
        let modulus = props.get("H", rule)?;
        if curve.is_some() && modulus.is_some() {
            return Err(model_error("PLASTIQUE : H fait double emploi avec TRAC"));
        }
        let nu = if zone.physics == Physics::Bar { None } else { Some(props.require("NU", rule)?) };
        Ok(Self { zone, young: props.require("YOUN", rule)?, nu, yield_stress, modulus, curve })
    }

    pub fn at(&self, e: usize, g: usize) -> Result<J2> {
        let young = self.young.at(e, g);
        let mut hardening = match (&self.curve, &self.yield_stress) {
            (Some(curve), _) => Hardening { points: plastic_curve(curve, young)?, beyond: 0.0 },
            (None, Some(y)) => {
                let (y, h) = (y.at(e, g), self.modulus.as_ref().map_or(0.0, |h| h.at(e, g)));
                if y <= 0.0 || h < 0.0 {
                    return Err(model_error("PLASTIQUE : SIGY doit etre positif et H non negatif"));
                }
                Hardening { points: vec![(0.0, y)], beyond: h }
            }
            (None, None) => return Err(model_error("PLASTIQUE : seuil absent")),
        };
        let hardens = hardening.beyond != 0.0 || hardening.points.windows(2).any(|p| p[1].1 != p[0].1);
        if self.zone.behaviour == Behaviour::PlasticPerfect && hardens {
            return Err(model_error("PLASTIQUE PARFAIT : H ou TRAC donne un ecrouissage"));
        }
        let mut kinematic = 0.0;
        if self.zone.behaviour == Behaviour::PlasticKinematic {
            if hardening.points.len() > 2 {
                return Err(model_error("CINEMATIQUE : la courbe TRAC doit etre bilineaire"));
            }
            kinematic = hardening.slope(1);
            hardening.points.truncate(1);
            hardening.beyond = 0.0;
        }
        let nu = self.nu.as_ref().map_or(0.0, |nu| nu.at(e, g));
        // Plane stress is imposed on the three-dimensional law.
        let elastic = isotropic(Space::Solid, young, nu)?;
        Ok(J2 {
            bar: self.nu.is_none(),
            planar: self.zone.space == Space::PlaneStress,
            young,
            shear: young / (2.0 * (1.0 + nu)),
            bulk: young / (3.0 * (1.0 - 2.0 * nu)),
            elastic,
            hardening,
            kinematic,
        })
    }
}

/// `TRAC` against the plastic strain. Its first segment must be elastic.
fn plastic_curve(curve: &[(f64, f64)], young: f64) -> Result<Vec<(f64, f64)>> {
    let first = curve[0];
    if (first.1 - young * first.0).abs() > 1e-6 * first.1 {
        return Err(model_error("TRAC : la pente initiale de la courbe n'est pas YOUN"));
    }
    let origin = first.0 - first.1 / young;
    let points: Vec<_> = curve.iter().map(|&(e, s)| (e - s / young - origin, s)).collect();
    if points.windows(2).any(|p| p[1].0 <= p[0].0) {
        return Err(model_error("TRAC : la pente depasse YOUN apres le seuil"));
    }
    Ok(points)
}

/// Contraction of two stress-like tensors.
pub(crate) fn contract(a: &Tensor, b: &Tensor) -> f64 {
    (0..6).map(|i| if i < 3 { a[i] * b[i] } else { 2.0 * a[i] * b[i] }).sum()
}

pub(crate) fn deviator(s: &Tensor) -> Tensor {
    let mean = (s[0] + s[1] + s[2]) / 3.0;
    [s[0] - mean, s[1] - mean, s[2] - mean, s[3], s[4], s[5]]
}

/// Von Mises equivalent of a stress.
pub fn equivalent(s: &Tensor) -> f64 {
    let d = deviator(s);
    (1.5 * contract(&d, &d)).sqrt()
}

pub(crate) fn minus(a: &Tensor, b: &Tensor) -> Tensor {
    std::array::from_fn(|i| a[i] - b[i])
}

impl J2 {
    /// Stress that a total strain, less any thermal one, causes from `old`.
    pub fn update(&self, strain: &Tensor, old: &Inelastic) -> Result<Update> {
        if self.bar {
            return Ok(self.uniaxial(strain[0], old));
        }
        if !self.planar {
            return Ok(self.solid(strain, old));
        }
        self.plane_stress(strain, old)
    }

    fn uniaxial(&self, strain: f64, old: &Inelastic) -> Update {
        let trial = self.young * (strain - old.strain[0]);
        let shifted = trial - self.kinematic * old.strain[0];
        let threshold = self.hardening.at(old.cumulated).0;
        let excess = shifted.abs() - threshold;
        let yielding = excess > ON_SURFACE * threshold;
        let mut out = Update { stress: [0.0; 6], state: *old, tangent: [[0.0; 6]; 6], yielding };
        out.stress[0] = trial;
        out.tangent[0][0] = self.young;
        if out.yielding {
            let d = self.hardening.increment(old.cumulated, excess, self.young + self.kinematic);
            out.stress[0] -= self.young * d * shifted.signum();
            out.state.strain[0] += d * shifted.signum();
            out.state.cumulated += d;
            let h = self.kinematic + self.hardening.at(out.state.cumulated).1;
            out.tangent[0][0] = self.young * h / (self.young + h);
        }
        out
    }

    /// Back stress `2/3 H` times the plastic strain.
    fn back_stress(&self, plastic: &Tensor) -> Tensor {
        let k = 2.0 / 3.0 * self.kinematic;
        std::array::from_fn(|i| if i < 3 { k * plastic[i] } else { 0.5 * k * plastic[i] })
    }

    fn solid(&self, strain: &Tensor, old: &Inelastic) -> Update {
        let trial = self.elastic.stress(&minus(strain, &old.strain));
        let shifted = deviator(&minus(&trial, &self.back_stress(&old.strain)));
        let q = (1.5 * contract(&shifted, &shifted)).sqrt();
        let threshold = self.hardening.at(old.cumulated).0;
        let excess = q - threshold;
        if excess <= ON_SURFACE * threshold {
            let tangent = self.elastic.stiffness;
            return Update { stress: trial, state: *old, tangent, yielding: false };
        }
        let stiffness = 3.0 * self.shear;
        let d = self.hardening.increment(old.cumulated, excess, stiffness + self.kinematic);
        let flow: Tensor = shifted.map(|s| 1.5 * s / q);
        let mut state = *old;
        for (i, (p, n)) in state.strain.iter_mut().zip(&flow).enumerate() {
            *p += d * n * if i < 3 { 1.0 } else { 2.0 };
        }
        state.cumulated += d;
        let stress = std::array::from_fn(|i| trial[i] - 2.0 * self.shear * d * flow[i]);
        let h = self.kinematic + self.hardening.at(state.cumulated).1;
        let radial = 1.0 - stiffness * d / q;
        let tangent = self.tangent(&flow, radial, 1.0 / (1.0 + h / stiffness) - (1.0 - radial));
        Update { stress, state, tangent, yielding: true }
    }

    fn tangent(&self, flow: &Tensor, radial: f64, along: f64) -> Matrix6 {
        radial_tangent(self.shear, self.bulk, flow, radial, along)
    }

    /// Finds the thickness strain that cancels `SMZZ`, a monotonic function of
    /// it, by Newton's method kept inside a bracket.
    fn plane_stress(&self, strain: &Tensor, old: &Inelastic) -> Result<Update> {
        let mut full = *strain;
        full[2] = old.strain[2];
        let (mut low, mut high) = (f64::NEG_INFINITY, f64::INFINITY);
        let mut scale: f64 = 0.0;
        for _ in 0..100 {
            let mut out = self.solid(&full, old);
            let sz = out.stress[2];
            scale = scale.max(out.stress.iter().fold(0.0, |m: f64, s| m.max(s.abs())));
            let size = strain.iter().chain([&full[2]]).fold(0.0, |m: f64, e| m.max(e.abs()));
            if sz.abs() <= 1e-13 * scale + 1e-15 * self.bulk * size {
                out.stress[2] = 0.0;
                out.tangent = condensed(&out.tangent);
                return Ok(out);
            }
            if sz > 0.0 {
                high = full[2]
            } else {
                low = full[2]
            }
            let newton = full[2] - sz / out.tangent[2][2];
            full[2] = if newton > low && newton < high { newton } else { 0.5 * (low + high) };
        }
        Err(Error::value("PLASTIQUE : contrainte plane non verifiee dans l'epaisseur"))
    }

    /// Tangent before any flow.
    pub fn elastic_tangent(&self) -> Matrix6 {
        if self.planar { condensed(&self.elastic.stiffness) } else { self.elastic.stiffness }
    }

    /// Tangent of the law at a known state, for further loading when the stress
    /// lies on the yield surface.
    pub fn continuum_tangent(&self, stress: &Tensor, state: &Inelastic) -> Matrix6 {
        let (threshold, slope) = self.hardening.at(state.cumulated);
        let h = self.kinematic + slope;
        if self.bar {
            let shifted = stress[0] - self.kinematic * state.strain[0];
            let loading = shifted.abs() >= threshold * (1.0 - 1e-8);
            let mut out = [[0.0; 6]; 6];
            out[0][0] = if loading { self.young * h / (self.young + h) } else { self.young };
            return out;
        }
        let shifted = deviator(&minus(stress, &self.back_stress(&state.strain)));
        let q = (1.5 * contract(&shifted, &shifted)).sqrt();
        let full = if q >= threshold * (1.0 - 1e-8) {
            self.tangent(&shifted.map(|s| 1.5 * s / q), 1.0, 1.0 / (1.0 + h / (3.0 * self.shear)))
        } else {
            self.elastic.stiffness
        };
        if self.planar { condensed(&full) } else { full }
    }

    /// Elastic strain under a stress, thickness included.
    pub fn elastic_strain(&self, stress: &Tensor) -> Tensor {
        apply(&self.elastic.compliance, stress)
    }
}

/// `K 1x1 + 2 G radial I_dev - 2 G along n x n`, with `n` the unit normal, here
/// `sqrt(2/3)` times the flow direction.
pub(crate) fn radial_tangent(shear: f64, bulk: f64, flow: &Tensor, radial: f64, along: f64) -> Matrix6 {
    let two_g = 2.0 * shear;
    let mut out = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            out[i][j] = -two_g * along * 2.0 / 3.0 * flow[i] * flow[j];
            if i < 3 && j < 3 {
                out[i][j] += bulk - two_g * radial / 3.0;
            }
        }
        out[i][i] += two_g * radial * if i < 3 { 1.0 } else { 0.5 };
    }
    out
}

/// Static condensation of the thickness strain.
pub(crate) fn condensed(full: &Matrix6) -> Matrix6 {
    let mut out = [[0.0; 6]; 6];
    for i in (0..6).filter(|i| *i != 2) {
        for j in (0..6).filter(|j| *j != 2) {
            out[i][j] = full[i][j] - full[i][2] * full[2][j] / full[2][2];
        }
    }
    out
}
