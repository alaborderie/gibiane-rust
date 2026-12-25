//! Von Mises plasticity, perfect or with isotropic or kinematic (Prager) hardening,
//! integrated by radial return, and its consistent tangent (Simo and Hughes,
//! *Computational Inelasticity*, chapter 3).

use crate::material::{Hooke, Matrix6, Properties, Property, Tensor, apply, isotropic};
use crate::model_error;
use crate::oscillator::{Scaled, ldexp};
use crate::shape::RulePoint;
use gibiane_core::{Behaviour, Curve, Error, ModelZone, Physics, Result, Space};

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

fn product(a: f64, b: f64) -> Scaled {
    let (a, b) = (Scaled::new(a, 0), Scaled::new(b, 0));
    Scaled::new(a.m * b.m, a.e + b.e)
}

fn quotient(a: Scaled, b: Scaled) -> f64 {
    ldexp(a.m / b.m, a.e - b.e)
}

/// `stiffness * length + rise`: the excess stress that crosses a segment.
fn crossing(stiffness: f64, length: f64, rise: f64) -> Scaled {
    let (a, b) = (product(stiffness, length), Scaled::new(rise, 0));
    let e = a.e.max(b.e);
    Scaled::new(ldexp(a.m, a.e - e) + ldexp(b.m, b.e - e), e)
}

/// Yield stress as a function of the cumulated plastic strain, piecewise linear
/// from `(0, SIGY)`. Beyond the last point of a `TRAC` or `ECRO` curve it stays
/// constant.
#[derive(Clone, Debug)]
struct Hardening {
    points: Vec<(f64, f64)>,
    /// Slope after the last point.
    beyond: f64,
}

impl Hardening {
    /// The segment that holds `p`: it ends at the point of this index, or lies
    /// after the last point.
    fn segment(&self, p: f64) -> usize {
        self.points.partition_point(|q| q.0 <= p).max(1)
    }

    /// Yield stress at `p`. A measured segment may be so steep, or so long, that
    /// its slope or the fraction covered is not representable: neither is formed.
    fn at(&self, p: f64) -> f64 {
        let i = self.segment(p);
        let a = self.points[i - 1];
        match self.points.get(i) {
            Some(b) => a.1 + quotient(product(b.1 - a.1, p - a.0), Scaled::new(b.0 - a.0, 0)),
            None => a.1 + self.beyond * (p - a.0),
        }
    }

    /// `H / (stiffness + H)`, with `H` the slope just after `p`: 0 on a flat,
    /// 1 on a step.
    fn share(&self, p: f64, stiffness: f64) -> f64 {
        let i = self.segment(p);
        let a = self.points[i - 1];
        let (length, rise) = self.points.get(i).map_or((1.0, self.beyond), |b| (b.0 - a.0, b.1 - a.1));
        quotient(Scaled::new(rise, 0), crossing(stiffness, length, rise))
    }

    /// Slope of a `TRAC` taken as kinematic: its second segment.
    fn second_slope(&self) -> f64 {
        let Some(b) = self.points.get(1) else { return self.beyond };
        let a = self.points[0];
        ((b.1 - a.1) / (b.0 - a.0)).min(f64::MAX)
    }

    /// Increment `d` that solves `excess - stiffness d = yield(p + d) - yield(p)`.
    fn increment(&self, p: f64, excess: f64, stiffness: f64) -> f64 {
        let start = self.at(p);
        let mut i = self.segment(p);
        let mut from = (p, start);
        loop {
            // What is left to share between stress and hardening from `from` on.
            let left = excess - stiffness * (from.0 - p) - (from.1 - start);
            let Some(&end) = self.points.get(i) else {
                let slope = crossing(stiffness, 1.0, self.beyond);
                return from.0 - p + quotient(Scaled::new(left, 0), slope);
            };
            let (length, rise) = (end.0 - from.0, (end.1 - from.1).max(0.0));
            let whole = crossing(stiffness, length, rise);
            if quotient(Scaled::new(left, 0), whole) <= 1.0 {
                return from.0 - p + quotient(product(left, length), whole).clamp(0.0, length);
            }
            from = end;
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
    /// `(cumulated plastic strain, yield stress)` points of `ECRO`.
    measured: Option<Vec<(f64, f64)>>,
}

impl<'a> Plasticity<'a> {
    pub fn new(zone: &'a ModelZone, props: &Properties<'a>, rule: &[RulePoint]) -> Result<Self> {
        if !matches!(zone.physics, Physics::Bar | Physics::Elastic) {
            return Err(Error::unsupported(format!("PLASTIQUE pour {}", zone.physics.name())));
        }
        if ["TRAC", "ECRO"].iter().any(|name| props.has(name)) {
            return Err(model_error("PLASTIQUE : TRAC et ECRO attendent une EVOLUTIO, pas un champ"));
        }
        let curve = match props.curve("TRAC") {
            None => None,
            Some(c) => {
                let points: Vec<(f64, f64)> = c.x.iter().copied().zip(c.y.iter().copied()).collect();
                if c.x.len() != c.y.len() || c.x.iter().chain(&c.y).any(|v| !v.is_finite()) {
                    return Err(model_error("TRAC : courbe incomplete ou non finie"));
                }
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
        let modulus = props.get("H", rule)?;
        let measured = props.curve("ECRO");
        if measured.is_some() {
            if curve.is_some() || yield_stress.is_some() || modulus.is_some() {
                return Err(model_error("PLASTIQUE : ECRO exclut TRAC, SIGY et H"));
            }
            if zone.behaviour == Behaviour::PlasticKinematic {
                return Err(model_error("CINEMATIQUE : ECRO est un ecrouissage isotrope"));
            }
        } else if curve.is_some() == yield_stress.is_some() {
            return Err(model_error("PLASTIQUE : donner ECRO, TRAC, ou SIGY (et H)"));
        }
        if curve.is_some() && modulus.is_some() {
            return Err(model_error("PLASTIQUE : H fait double emploi avec TRAC"));
        }
        let measured = measured.map(measured_curve).transpose()?;
        let nu = if zone.physics == Physics::Bar { None } else { Some(props.require("NU", rule)?) };
        let young = props.require("YOUN", rule)?;
        Ok(Self { zone, young, nu, yield_stress, modulus, curve, measured })
    }

    pub fn at(&self, e: usize, g: usize) -> Result<J2> {
        let young = self.young.at(e, g);
        let mut hardening = match (&self.curve, &self.yield_stress) {
            _ if self.measured.is_some() => {
                Hardening { points: self.measured.clone().unwrap_or_default(), beyond: 0.0 }
            }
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
            return Err(model_error("PLASTIQUE PARFAIT : H, TRAC ou ECRO donne un ecrouissage"));
        }
        let mut kinematic = 0.0;
        if self.zone.behaviour == Behaviour::PlasticKinematic {
            if hardening.points.len() > 2 {
                return Err(model_error("CINEMATIQUE : la courbe TRAC doit etre bilineaire"));
            }
            kinematic = hardening.second_slope();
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

/// `ECRO`: yield stress against the cumulated plastic strain, from the elastic
/// limit at zero, without softening.
fn measured_curve(c: &Curve) -> Result<Vec<(f64, f64)>> {
    let finite = c.x.iter().chain(&c.y).all(|v| v.is_finite());
    let ordered = c.x.windows(2).all(|p| p[1] > p[0]) && c.y.windows(2).all(|p| p[1] >= p[0]);
    let starts = c.x.first() == Some(&0.0) && c.y.first().is_some_and(|y| *y > 0.0);
    if c.x.len() != c.y.len() || !finite || !ordered || !starts {
        return Err(model_error(
            "ECRO : la courbe part de (0, limite elastique), a deformations plastiques croissantes \
             et sans adoucissement",
        ));
    }
    Ok(c.x.iter().copied().zip(c.y.iter().copied()).collect())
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
        let threshold = self.hardening.at(old.cumulated);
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
            out.tangent[0][0] = self.young * self.share(out.state.cumulated, self.young);
        }
        out
    }

    /// `H / (stiffness + H)` of the hardening at `p`. Only one of the two kinds
    /// is ever present: a kinematic law keeps no isotropic slope.
    fn share(&self, p: f64, stiffness: f64) -> f64 {
        if self.kinematic > 0.0 {
            self.kinematic / (stiffness + self.kinematic)
        } else {
            self.hardening.share(p, stiffness)
        }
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
        let threshold = self.hardening.at(old.cumulated);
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
        let radial = 1.0 - stiffness * d / q;
        let along = 1.0 - self.share(state.cumulated, stiffness) - (1.0 - radial);
        let tangent = self.tangent(&flow, radial, along);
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
        let threshold = self.hardening.at(state.cumulated);
        if self.bar {
            let shifted = stress[0] - self.kinematic * state.strain[0];
            let loading = shifted.abs() >= threshold * (1.0 - 1e-8);
            let mut out = [[0.0; 6]; 6];
            let share = if loading { self.share(state.cumulated, self.young) } else { 1.0 };
            out[0][0] = self.young * share;
            return out;
        }
        let shifted = deviator(&minus(stress, &self.back_stress(&state.strain)));
        let q = (1.5 * contract(&shifted, &shifted)).sqrt();
        let full = if q >= threshold * (1.0 - 1e-8) {
            let along = 1.0 - self.share(state.cumulated, 3.0 * self.shear);
            self.tangent(&shifted.map(|s| 1.5 * s / q), 1.0, along)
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

#[cfg(test)]
mod tests {
    use super::*;

    const YOUNG: f64 = 200_000.0;
    /// Three hardening segments of different slopes, then flat.
    const KNOTS: [(f64, f64); 4] = [(0.0, 200.0), (0.002, 260.0), (0.006, 280.0), (0.01, 330.0)];

    fn law(bar: bool, planar: bool) -> J2 {
        let nu = if bar { 0.0 } else { 0.3 };
        J2 {
            bar,
            planar,
            young: YOUNG,
            shear: YOUNG / (2.0 * (1.0 + nu)),
            bulk: YOUNG / (3.0 * (1.0 - 2.0 * nu)),
            elastic: isotropic(Space::Solid, YOUNG, nu).unwrap(),
            hardening: Hardening { points: KNOTS.to_vec(), beyond: 0.0 },
            kinematic: 0.0,
        }
    }

    /// Largest gap, relative to `YOUNG`, between a column of the tangent and the
    /// differences of the stress from `from` to `to` around `strain`.
    fn gap(law: &J2, strain: &Tensor, tangent: &Matrix6, k: usize, (from, to): (f64, f64)) -> f64 {
        let at = |h: f64| {
            let mut e = *strain;
            e[k] += h;
            law.update(&e, &Inelastic::default()).unwrap().stress
        };
        let (a, b) = (at(from), at(to));
        (0..6).map(|i| ((b[i] - a[i]) / (to - from) - tangent[i][k]).abs()).fold(0.0, f64::max) / YOUNG
    }

    #[test]
    fn the_tangent_is_the_derivative_on_every_segment_and_beyond() {
        let h = 2e-8;
        for (bar, planar, components) in
            [(true, false, &[0][..]), (false, true, &[0, 1, 3]), (false, false, &[0, 1, 2, 3, 4, 5])]
        {
            let law = law(bar, planar);
            let direction = [1.0, -0.3, -0.2, 0.4, 0.25, -0.15];
            let mut segments = std::collections::BTreeSet::new();
            for size in [0.0005, 0.002, 0.005, 0.009, 0.013, 0.02, 0.05] {
                let strain: Tensor =
                    std::array::from_fn(|i| if components.contains(&i) { size * direction[i] } else { 0.0 });
                let out = law.update(&strain, &Inelastic::default()).unwrap();
                segments.insert(KNOTS.iter().filter(|q| q.0 < out.state.cumulated).count());
                for &k in components {
                    let gap = gap(&law, &strain, &out.tangent, k, (-h, h));
                    assert!(gap < 1e-8, "{bar} {planar} size {size} column {k}: {gap}");
                }
            }
            // Elastic, three slopes and the flat end.
            assert!(segments.len() == 5, "{bar} {planar}: {segments:?}");
        }
    }

    /// Segments steeper than the largest double, and merely steep: the slope
    /// is never formed, and the tangent stays the derivative.
    #[test]
    fn steep_segments_stay_finite_and_keep_their_tangent() {
        const STEPS: [(f64, f64); 4] = [(0.0, 200.0), (1e-310, 300.0), (0.001, 320.0), (0.001001, 400.0)];
        let h = 2e-8;
        for (bar, planar, components) in
            [(true, false, &[0][..]), (false, true, &[0, 1, 3]), (false, false, &[0, 1, 2, 3, 4, 5])]
        {
            let mut law = law(bar, planar);
            law.hardening.points = STEPS.to_vec();
            let direction = [1.0, -0.3, -0.2, 0.4, 0.25, -0.15];
            for size in [0.0005, 0.00125, 0.002, 0.0028, 0.004, 0.02] {
                let strain: Tensor =
                    std::array::from_fn(|i| if components.contains(&i) { size * direction[i] } else { 0.0 });
                let out = law.update(&strain, &Inelastic::default()).unwrap();
                assert!(out.stress.iter().chain(out.tangent.as_flattened()).all(|v| v.is_finite()));
                assert!(out.state.cumulated.is_finite());
                for &k in components {
                    let gap = gap(&law, &strain, &out.tangent, k, (-h, h));
                    assert!(gap < 1e-8, "{bar} {planar} size {size} column {k}: {gap}");
                }
                let continuum = law.continuum_tangent(&out.stress, &out.state);
                assert!(continuum.as_flattened().iter().all(|v| v.is_finite()));
            }
        }
        // On the step the stress moves with the strain, past it it is saturated.
        let mut law = law(true, false);
        law.hardening.points = vec![(0.0, 200.0), (1e-310, 300.0)];
        for (stress, expected, tangent) in [(250.0, 250.0, YOUNG), (4000.0, 300.0, 0.0)] {
            let out = law.update(&[stress / YOUNG, 0.0, 0.0, 0.0, 0.0, 0.0], &Inelastic::default()).unwrap();
            assert!((out.stress[0] - expected).abs() < 1e-9, "{}", out.stress[0]);
            assert_eq!(out.tangent[0][0], tangent);
        }
    }

    /// Lengths, rises and stiffnesses over the whole range of doubles, where their
    /// products, sums or ratios are not representable.
    #[test]
    fn huge_segments_split_the_excess_exactly() {
        let near = |got: f64, expected: f64| {
            assert!((got - expected).abs() <= 1e-12 * expected, "{got} != {expected}");
        };
        // (end of the curve, stiffness, excess, increment, hardening share)
        for (end, stiffness, excess, increment, share) in [
            ((1e308, 1e308), 1.0, 5e-4, 2.5e-4, 0.5),
            ((1e308, 1e308), 1000.0, 2.002, 0.002, 1.0 / 1001.0),
            ((1e308, 1e308), 1e300, 1e307, 1e7, 1e-300),
            ((1e308, 0.002), 1000.0, 2.0, 0.002, 0.0),
            ((1e-300, 1e308), 1000.0, 1e8, 0.0, 1.0),
            ((1e308, 1e308), 1.0, 1.5e308, 0.75e308, 0.5),
        ] {
            let law = Hardening { points: vec![(0.0, 0.002), end], beyond: 0.0 };
            near(law.increment(0.0, excess, stiffness), increment);
            near(law.share(increment, stiffness), share);
            near(law.at(increment), 0.002 + increment / end.0 * (end.1 - 0.002));
        }
        // Loaded in two steps, the second one starts inside the segment.
        let law = Hardening { points: vec![(0.0, 0.002), (1e308, 1e308)], beyond: 0.0 };
        near(law.at(2.5e-4), 0.00225);
        near(law.increment(2.5e-4, 1e-3, 1.0), 5e-4);
        // An endless slope, whose sum with the stiffness overflows.
        let law = Hardening { points: vec![(0.0, 1.0)], beyond: 1e308 };
        near(law.increment(0.0, 1e308, 1e308), 0.5);
        near(law.share(0.5, 1e308), 0.5);
    }

    /// The bilinear law of slope `H = YOUNG` whose segment ends near the largest
    /// double is the one with an endless slope, tangents included.
    #[test]
    fn a_huge_segment_is_an_endless_slope() {
        let h = 2e-8;
        for (bar, planar, components) in
            [(true, false, &[0][..]), (false, true, &[0, 1, 3]), (false, false, &[0, 1, 2, 3, 4, 5])]
        {
            let (mut huge, mut endless) = (law(bar, planar), law(bar, planar));
            huge.hardening.points = vec![(0.0, 200.0), (1e308 / YOUNG, 1e308)];
            endless.hardening = Hardening { points: vec![(0.0, 200.0)], beyond: YOUNG };
            let direction = [1.0, -0.3, -0.2, 0.4, 0.25, -0.15];
            for size in [0.002, 0.02] {
                let strain: Tensor =
                    std::array::from_fn(|i| if components.contains(&i) { size * direction[i] } else { 0.0 });
                let out = huge.update(&strain, &Inelastic::default()).unwrap();
                let expected = endless.update(&strain, &Inelastic::default()).unwrap();
                assert!(out.yielding && out.state.cumulated > 0.0);
                for (a, b) in out.stress.iter().zip(&expected.stress) {
                    assert!((a - b).abs() < 1e-9 * YOUNG * size, "{a} != {b}");
                }
                for &k in components {
                    let gap = gap(&huge, &strain, &out.tangent, k, (-h, h));
                    assert!(gap < 1e-8, "{bar} {planar} size {size} column {k}: {gap}");
                }
            }
        }
    }

    /// At a corner the two one-sided slopes differ: the tangent is one of them.
    #[test]
    fn the_tangent_at_a_corner_is_a_one_sided_derivative() {
        let law = law(true, false);
        for (p, s) in &KNOTS {
            let strain = [s / YOUNG + p, 0.0, 0.0, 0.0, 0.0, 0.0];
            let out = law.update(&strain, &Inelastic::default()).unwrap();
            assert!((out.stress[0] - s).abs() < 1e-9 * s);
            let h = 2e-8;
            let below = gap(&law, &strain, &out.tangent, 0, (-h, 0.0));
            let above = gap(&law, &strain, &out.tangent, 0, (0.0, h));
            // At the elastic limit the trial state may be elastic by rounding.
            let gap = below.min(above);
            assert!(gap < 1e-8, "knot {p}: {below} {above}");
        }
    }
}
