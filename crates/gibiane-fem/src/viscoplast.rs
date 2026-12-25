//! Unified isotropic viscoplasticity: `VISCOPLASTIQUE PARFAIT` and `CHABOCHE`.
//! `FLUAGE NORTON` shares all of it but the increment of `p`: see `norton`.
//!
//! With `J` the von Mises equivalent, both laws flow along `n = 3/2 (s - X) / J(s - X)`
//! at the rate `dp/dt = <F / K>^N`, `F = J(s - X) - SIGY - R`. `PARFAIT` has neither
//! `X` nor `R`. In `CHABOCHE`,
//! `X = 2/3 A C a` with `da = dEP - C a dp`, and `R = B Q q` with `dq = (1 - B q) dp`.
//!
//! The flow and the back stress follow backward Euler, and `q` its exact solution
//! in `p`. One unknown is left, the increment `D` of `p`: with `w = C D / (1 + C D)`
//! and `e = s_trial - (1 - w) X_old`,
//! `J(e) - 3 G D - A w - SIGY - R(p + D) = K (D / h)^(1/N)`.
//! `|X| <= A` holds at all times, so the left side decreases faster than `-3 G D`:
//! the root is unique, and between bounds known beforehand.
//!
//! `B` and `C` go from 0 to the largest numbers. Neither is inverted unless the
//! increment saturates its variable, and `1 - w` is never a difference: see
//! [`gained`] and [`kept`].

use crate::material::{Hooke, Matrix6, Properties, Property, Tensor, isotropic};
use crate::norton::{self, Norton};
use crate::plastic::{condensed, contract, deviator, minus, radial_tangent};
use crate::shape::RulePoint;
use gibiane_core::{Behaviour, Error, ModelZone, Physics, Result, Space};

const PERFECT: [&str; 3] = ["SIGY", "K", "N"];
const CHABOCHE: [&str; 7] = ["SIGY", "K", "N", "A", "C", "B", "Q"];

/// Whether `name` is a parameter of that law beyond the elastic ones.
pub fn is_parameter(behaviour: Behaviour, name: &str) -> bool {
    match behaviour {
        Behaviour::ViscoplasticPerfect => PERFECT.contains(&name),
        Behaviour::ViscoplasticChaboche => CHABOCHE.contains(&name),
        Behaviour::Norton => norton::PARAMETERS.contains(&name),
        _ => false,
    }
}

/// Refuses a value that the laws cannot use.
pub fn check(name: &str, value: f64) -> Result<()> {
    let (ok, wanted) = match name {
        "NU" => (value > -1.0 && value < 0.5, "entre -1 et 0.5 exclus"),
        "YOUN" | "K" | "N" => (value > 0.0, "strictement positif"),
        "SIGY" | "A" | "C" | "B" | "Q" => (value >= 0.0, "positif ou nul"),
        _ => (true, ""),
    };
    if ok && value.is_finite() {
        return Ok(());
    }
    let wanted = if ok { "" } else { wanted };
    Err(Error::value(format!("VISCOPLASTIQUE : {name} = {value:E} doit etre fini {wanted}").trim_end()))
}

/// What one point remembers. Shears are engineering ones.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct State {
    /// Viscoplastic strain `EP`, out-of-plane part included.
    pub strain: Tensor,
    /// Kinematic variable `a`.
    pub kinematic: Tensor,
    /// Cumulated viscoplastic strain `p`.
    pub cumulated: f64,
    /// Isotropic variable `q`.
    pub isotropic: f64,
}

/// Components of `VARIABLES_INTERNES`, for the strains named `strains`.
pub fn variable_names(behaviour: Behaviour, strains: &[&str]) -> Vec<String> {
    let mut out = vec!["EPSE".to_owned()];
    if behaviour == Behaviour::ViscoplasticChaboche {
        out.push("QQ".to_owned());
        out.extend(["A", "EI"].iter().flat_map(|p| strains.iter().map(move |s| format!("{p}{}", &s[2..]))));
    }
    out
}

impl State {
    /// The component `i` of those that `variable_names` lists for `count` strains.
    pub fn variable(&self, i: usize, count: usize) -> f64 {
        match i {
            0 => self.cumulated,
            1 => self.isotropic,
            _ if i < 2 + count => self.kinematic[i - 2],
            _ => self.strain[i - 2 - count],
        }
    }
}

/// The law over a zone.
pub struct Viscoplasticity<'a> {
    zone: &'a ModelZone,
    young: Property<'a>,
    nu: Option<Property<'a>>,
    /// In the order of `CHABOCHE`, or of `norton::PARAMETERS`.
    parameters: Vec<Property<'a>>,
}

/// The law at one point.
pub struct Point {
    /// Replaces the overstress and the hardenings below, all null.
    norton: Option<Norton>,
    bar: bool,
    planar: bool,
    young: f64,
    shear: f64,
    bulk: f64,
    elastic: Hooke,
    threshold: f64,
    viscosity: f64,
    exponent: f64,
    /// `A`, `C`, `B`, `Q`.
    hardening: [f64; 4],
}

/// Answer of a point after a step. Its tangent is `tangent` plus the product
/// `a b^T` of `growth`, unsymmetric, when the back stress recovers.
pub struct Update {
    pub stress: Tensor,
    pub tangent: Matrix6,
    pub growth: Option<[Tensor; 2]>,
    pub state: State,
    /// Whether the tangent is other than the elastic stiffness.
    pub flowing: bool,
    /// Nothing resists the first strain: the elastic stiffness stands in for a
    /// null one, see `onset`.
    pub yielding: bool,
}

/// `J(e)` as `C D` grows: `J^2 = start^2 + 2 w cross + w^2 square`.
#[derive(Clone, Copy)]
struct Trial {
    start: f64,
    cross: f64,
    square: f64,
}

/// The increment of `p`, and what it leaves.
struct Flow {
    increment: f64,
    /// `w`
    recovered: f64,
    /// `1 - w`
    kept: f64,
    /// `J(e)`
    size: f64,
    /// `n : X_old`
    along: f64,
    /// `- D d(residual)/dD`: the slope alone may overflow.
    drop: f64,
    /// `drop` less its elastic part: what is left of the stiffness, never a
    /// difference.
    others: f64,
    /// `J(s - X)` once matter has flowed, by the viscous law, where that is more
    /// accurate than the elastic stress less what the flow relaxes.
    left: Option<f64>,
}

/// Overstress, relative to the threshold, that is only rounding: see `plastic`.
const ON_SURFACE: f64 = 1e-12;

/// `1 / (1 + C D)`, for `x = C D`. Null once `x` overflows.
fn kept(x: f64) -> f64 {
    1.0 / (1.0 + x)
}

/// What a variable that saturates at `1 / rate` gains over `d`, when it has
/// covered the part `covered` of the way: `covered / rate`, or `d` for a null
/// rate. `covered` is about `x = rate d` when that is small.
fn gained(rate: f64, d: f64, covered: f64) -> f64 {
    let x = rate * d;
    if x > 1.0 {
        covered / rate
    } else if x > 0.0 {
        d * (covered / x)
    } else {
        d
    }
}

impl<'a> Viscoplasticity<'a> {
    pub fn new(zone: &'a ModelZone, props: &Properties<'a>, rule: &[RulePoint]) -> Result<Self> {
        let names: &[&str] = match zone.behaviour {
            Behaviour::ViscoplasticChaboche => &CHABOCHE,
            Behaviour::Norton => &norton::PARAMETERS,
            _ => &PERFECT,
        };
        Ok(Self {
            zone,
            young: props.require("YOUN", rule)?,
            nu: if zone.physics == Physics::Bar { None } else { Some(props.require("NU", rule)?) },
            parameters: names.iter().map(|n| props.require(n, rule)).collect::<Result<_>>()?,
        })
    }

    pub fn at(&self, e: usize, g: usize) -> Result<Point> {
        let creeps = self.zone.behaviour == Behaviour::Norton;
        let read = |name: &str, p: &Property| {
            let value = p.at(e, g);
            if creeps { norton::check(name, value) } else { check(name, value) }.map(|()| value)
        };
        let young = read("YOUN", &self.young)?;
        let nu = self.nu.as_ref().map_or(Ok(0.0), |nu| read("NU", nu))?;
        let mut given = [0.0; CHABOCHE.len()];
        let names: &[&str] = if creeps { &norton::PARAMETERS } else { &CHABOCHE };
        for ((out, name), p) in given.iter_mut().zip(names).zip(&self.parameters) {
            *out = read(name, p)?;
        }
        let norton = creeps.then(|| {
            let [amplitude, exponent, hardening, ..] = std::mem::take(&mut given);
            Norton { amplitude, exponent, hardening }
        });
        let [threshold, viscosity, exponent, a, c, b, q] = given;
        Ok(Point {
            norton,
            bar: self.nu.is_none(),
            planar: self.zone.space == Space::PlaneStress,
            young,
            shear: young / (2.0 * (1.0 + nu)),
            bulk: young / (3.0 * (1.0 - 2.0 * nu)),
            // Plane stress is imposed on the three-dimensional law.
            elastic: isotropic(Space::Solid, young, nu)?,
            threshold,
            viscosity,
            exponent,
            hardening: [a, c, b, q],
        })
    }
}

impl Point {
    fn law(&self) -> &'static str {
        if self.norton.is_some() { "FLUAGE NORTON" } else { "VISCOPLASTIQUE" }
    }

    /// Stress for `strain`, less any thermal one, reached a time `lapse` after the
    /// state `old`. A null lapse is the instantaneous, elastic response.
    pub fn update(&self, strain: &Tensor, old: &State, lapse: f64) -> Result<Update> {
        if !(lapse >= 0.0 && lapse.is_finite()) {
            return Err(Error::value(format!("{} : pas de temps {lapse:E} negatif ou non fini", self.law())));
        }
        if self.bar {
            self.uniaxial(strain[0], old, lapse)
        } else if self.planar {
            self.plane_stress(strain, old, lapse)
        } else {
            self.solid(strain, old, lapse, self.bulk)
        }
    }

    /// Solves for the increment of `p`, `None` when nothing flows. `stiffness` is
    /// `3 G`, or `E` for a bar.
    ///
    /// The unknown is `z = ln(F / F_trial)`: no power then overflows, and Newton's
    /// method sees two exponentials, whatever `N` and the length of the step.
    fn flow(&self, stiffness: f64, trial: Trial, old: &State, lapse: f64) -> Result<Option<Flow>> {
        if let Some(law) = &self.norton {
            let creep = law.creep(stiffness, trial.start, old.cumulated, lapse)?;
            return Ok(creep.map(|creep| Flow {
                increment: creep.increment,
                recovered: 0.0,
                kept: 1.0,
                size: trial.start,
                along: 0.0,
                drop: stiffness * creep.increment + creep.stiffening,
                others: creep.stiffening,
                left: Some(creep.left),
            }));
        }
        let [a, c, b, saturation] = self.hardening;
        let threshold = self.threshold + saturation * (b * old.isotropic);
        let excess = trial.start - threshold;
        if lapse == 0.0 || excess <= ON_SURFACE * threshold {
            return Ok(None);
        }
        let n = self.exponent;
        // Of `D` against `z`, and of the bounds on what `D` takes from the overstress.
        let rate = lapse.ln() + n * (excess.ln() - self.viscosity.ln());
        let least = stiffness.ln() + rate - excess.ln();
        // The logarithm of `S + 2 A C + B Q`, or a little more: the products may overflow.
        let steepest =
            stiffness.ln().max(2f64.ln() + a.ln() + c.ln()).max(b.ln() + saturation.ln()) + 3f64.ln();
        let most = steepest + rate - excess.ln();
        let half = 0.5f64.ln();
        let mut high = (-least / n).min(0.0);
        let mut low = half.min((half - most) / n) - 1e-9;
        let lack = saturation * (1.0 - b * old.isotropic).max(0.0);
        let at = |z: f64| {
            let d = (rate + n * z).exp();
            let (x, y) = (c * d, b * d);
            let kept = kept(x);
            let w = if x.is_finite() { x * kept } else { 1.0 };
            let gain = w * (2.0 * trial.cross + w * trial.square);
            let size = (trial.start * trial.start + gain).max(0.0).sqrt();
            let along = if size > 0.0 { (trial.cross + w * trial.square) / size } else { 0.0 };
            // Once saturated these hardly move with `z`: their rounding is what
            // the residual can reach, whatever the step.
            let (rise, turned) = (a * w - lack * (-y).exp_m1(), gain / (size + trial.start));
            let noise = 4e-16 * (rise + turned.abs()) / excess;
            let lost = stiffness * d + rise - turned;
            let hardened = if y.is_finite() { lack * y * (-y).exp() } else { 0.0 };
            let others = w * kept * (a - along) + hardened;
            let drop = stiffness * d + others;
            (
                z.exp_m1() + lost / excess,
                noise,
                Flow { increment: d, recovered: w, kept, size, along, drop, others, left: None },
            )
        };
        // What the rounding of `rate` leaves of doubt on `z`.
        let rounding = 4e-16 * (1.0 + rate.abs()) / n;
        let mut z = high;
        for iteration in 0..200 {
            let (value, noise, flow) = at(z);
            let slope = z.exp() + n * flow.drop / excess;
            let step = value / slope;
            if !step.is_finite() {
                break;
            }
            if step.abs() <= rounding + 4e-16 * z.abs() || value.abs() <= noise {
                // A flat residual may ask for a long last step.
                let z = (z - step).clamp(low, high);
                let (gap, _, mut flow) = at(z);
                if flow.increment == 0.0 {
                    return Ok(None);
                }
                // `D dF/dD` of the viscous overstress.
                let over = excess * z.exp();
                flow.drop += over / n;
                flow.others += over / n;
                let left =
                    self.threshold + saturation * (b * self.isotropic(old.isotropic, flow.increment)) + over;
                // Both ways to the stress agree once the residual vanishes. The one with
                // the least rounding is kept, a flat residual saying little of `z`.
                let doubt = rounding + (noise + 4e-16) / slope;
                flow.left =
                    (gap.abs() < 1e-12 && doubt * over < 4e-16 * (trial.start - left)).then_some(left);
                return Ok(Some(flow));
            }
            *(if value > 0.0 { &mut high } else { &mut low }) = z;
            let newton = z - step;
            // Past a few iterations, bisections shrink the bracket for sure.
            let halve = iteration > 20 && iteration % 2 == 0;
            z = if newton > low && newton < high && !halve { newton } else { 0.5 * (low + high) };
        }
        Err(Error::value(format!(
            "VISCOPLASTIQUE : ecoulement hors des nombres representables (N = {n:E}, K = {:E}, pas de temps {lapse:E})",
            self.viscosity
        )))
    }

    /// Share of the elastic shear stiffness that the tangent lacks at a point that
    /// does not flow.
    ///
    /// It is null, except where the least stress flows: no overstress, and no
    /// threshold. The increment of `p` is then `J / H`, `H = S + A C + B Q + V`,
    /// with `V` the slope of `K (D / h)^(1/N)` at `D = 0`: `K / h` for `N = 1`,
    /// infinite above, null below. A null `H - S` would leave no shear stiffness,
    /// a matrix that nothing solves: the elastic one is kept instead.
    ///
    /// The recovery of a back stress that is not null has no derivative there,
    /// as it goes with `|D|`: it is left out.
    fn onset(&self, stiffness: f64, start: f64, old: &State, lapse: f64) -> f64 {
        match self.resistance(start, old, lapse) {
            Some(others) if others > 0.0 => stiffness / (stiffness + others),
            _ => 0.0,
        }
    }

    /// `H - S` where the least stress flows, `None` elsewhere: see `onset`.
    fn resistance(&self, start: f64, old: &State, lapse: f64) -> Option<f64> {
        if let Some(law) = &self.norton {
            return if start > 0.0 { None } else { law.resistance(old.cumulated, lapse) };
        }
        let [a, c, b, saturation] = self.hardening;
        let part = b * old.isotropic;
        if lapse == 0.0 || start > 0.0 || self.threshold + saturation * part > 0.0 || self.exponent > 1.0 {
            return None;
        }
        let viscous = if self.exponent == 1.0 { self.viscosity / lapse } else { 0.0 };
        Some(a * c + b * saturation * (1.0 - part).max(0.0) + viscous)
    }

    /// Whether the least stress flows without any resistance.
    fn gives_way(&self, start: f64, old: &State, lapse: f64) -> bool {
        self.resistance(start, old, lapse) == Some(0.0)
    }

    /// `q` after the increment `d`.
    fn isotropic(&self, old: f64, d: f64) -> f64 {
        let b = self.hardening[2];
        old * (-b * d).exp() + gained(b, d, -(-b * d).exp_m1())
    }

    fn uniaxial(&self, strain: f64, old: &State, lapse: f64) -> Result<Update> {
        let [a, c, ..] = self.hardening;
        let trial = self.young * (strain - old.strain[0]);
        let back = a * (c * old.kinematic[0]);
        let shifted = trial - back;
        let size = Trial { start: shifted.abs(), cross: shifted * back, square: back * back };
        let mut out = Update {
            stress: [0.0; 6],
            tangent: [[0.0; 6]; 6],
            growth: None,
            state: *old,
            flowing: false,
            yielding: false,
        };
        out.stress[0] = trial;
        out.tangent[0][0] = self.young;
        if let Some(flow) = self.flow(self.young, size, old, lapse)? {
            // The shifted stress never changes sign: `|X| <= A`.
            let sign = (shifted + flow.recovered * back).signum();
            let d = flow.increment * sign;
            out.flowing = true;
            out.stress[0] -= self.young * d;
            out.tangent[0][0] *= flow.others / flow.drop;
            out.state.strain[0] += d;
            out.state.kinematic[0] =
                flow.kept * old.kinematic[0] + sign * gained(c, flow.increment, flow.recovered);
            out.state.cumulated += flow.increment;
            out.state.isotropic = self.isotropic(old.isotropic, flow.increment);
            if let Some(left) = flow.left {
                out.stress[0] = a * (c * out.state.kinematic[0]) + sign * left;
            }
        } else {
            let share = self.onset(self.young, size.start, old, lapse);
            out.flowing = share > 0.0;
            out.yielding = self.gives_way(size.start, old, lapse);
            out.tangent[0][0] *= 1.0 - share;
        }
        self.checked(out)
    }

    /// `bulk` is the modulus put in the tangent where matter flows.
    fn solid(&self, strain: &Tensor, old: &State, lapse: f64, bulk: f64) -> Result<Update> {
        let [a, c, ..] = self.hardening;
        let trial = self.elastic.stress(&minus(strain, &old.strain));
        let k = 2.0 / 3.0 * a;
        let back: Tensor = std::array::from_fn(|i| if i < 3 { k } else { 0.5 * k } * (c * old.kinematic[i]));
        let shifted = minus(&deviator(&trial), &back);
        let size = Trial {
            start: (1.5 * contract(&shifted, &shifted)).sqrt(),
            cross: 1.5 * contract(&shifted, &back),
            square: 1.5 * contract(&back, &back),
        };
        let stiffness = 3.0 * self.shear;
        let Some(flow) = self.flow(stiffness, size, old, lapse)? else {
            let share = self.onset(stiffness, size.start, old, lapse);
            let flowing = share > 0.0;
            let tangent = if flowing {
                radial_tangent(self.shear, bulk, &[0.0; 6], 1.0 - share, 0.0)
            } else {
                self.elastic.stiffness
            };
            return self.checked(Update {
                stress: trial,
                tangent,
                growth: None,
                state: *old,
                flowing,
                yielding: self.gives_way(size.start, old, lapse),
            });
        };
        let (d, w) = (flow.increment, flow.recovered);
        let n: Tensor = std::array::from_fn(|i| 1.5 * (shifted[i] + w * back[i]) / flow.size);
        let fresh = gained(c, d, w);
        let mut state = *old;
        for (i, n) in n.iter().enumerate() {
            let n = n * if i < 3 { 1.0 } else { 2.0 };
            state.strain[i] += d * n;
            state.kinematic[i] = flow.kept * old.kinematic[i] + fresh * n;
        }
        state.cumulated += d;
        state.isotropic = self.isotropic(old.isotropic, d);
        let stress = match flow.left {
            Some(left) => {
                let pressure = self.bulk * (0..3).map(|i| strain[i] - old.strain[i]).sum::<f64>();
                std::array::from_fn(|i| {
                    let (k, mean) = if i < 3 { (k, pressure) } else { (0.5 * k, 0.0) };
                    mean + k * (c * state.kinematic[i]) + 2.0 / 3.0 * left * n[i]
                })
            }
            None => std::array::from_fn(|i| trial[i] - 2.0 * self.shear * d * n[i]),
        };
        let lost = stiffness * d / flow.size;
        // `1 - lost`, and the share left along `n`.
        let across = flow.left.map_or(1.0 - lost, |left| (left + a * w) / flow.size);
        let tangent = radial_tangent(self.shear, bulk, &n, across, across - flow.others / flow.drop);
        // The back stress turns the flow as it recovers with `p`.
        let turn = lost * w * flow.kept * 2.0 * self.shear / flow.drop;
        let growth = (turn > 0.0 && size.square > 0.0)
            .then(|| [std::array::from_fn(|i| -turn * (back[i] - 2.0 / 3.0 * flow.along * n[i])), n]);
        self.checked(Update { stress, tangent, growth, state, flowing: true, yielding: false })
    }

    /// Finds the thickness strain that cancels `SMZZ` by Newton's method kept
    /// inside a bracket.
    fn plane_stress(&self, strain: &Tensor, old: &State, lapse: f64) -> Result<Update> {
        let mut full = *strain;
        full[2] = old.strain[2];
        let (mut low, mut high) = (f64::NEG_INFINITY, f64::INFINITY);
        let largest = |v: &Tensor| v.iter().fold(0.0, |m: f64, x| m.max(x.abs()));
        for iteration in 0..200 {
            // The tangent comes without the bulk modulus where matter flows.
            let mut out = self.solid(&full, old, lapse, 0.0)?;
            let bulk = if out.flowing { self.bulk } else { 0.0 };
            let sz = out.stress[2];
            // Against the stress left, however little of the elastic one it is.
            let size = largest(&full).max(largest(&old.strain));
            if sz.abs() <= 1e-13 * largest(&out.stress) + 3e-15 * self.bulk * size {
                // What is left is the rounding of the pressure, in all three.
                out.stress[..3].iter_mut().for_each(|s| *s -= sz);
                condense(&mut out, bulk);
                return Ok(out);
            }
            *(if sz > 0.0 { &mut high } else { &mut low }) = full[2];
            let slope = bulk + out.tangent[2][2] + out.growth.map_or(0.0, |[a, b]| a[2] * b[2]);
            let newton = full[2] - sz / slope;
            let halve = iteration > 30 && iteration % 2 == 0;
            full[2] = if newton > low && newton < high && !halve {
                newton
            } else if low.is_finite() && high.is_finite() {
                0.5 * (low + high)
            } else {
                full[2] - 2.0 * (sz / self.bulk + size.copysign(sz))
            };
        }
        Err(Error::value(format!("{} : contrainte plane non verifiee dans l'epaisseur", self.law())))
    }

    /// Size of the elastic stresses whose difference is the stress: its rounding
    /// is relative to them, however small it is once the matter has flowed.
    /// `strain` is made of absolute values. A rigid motion adds nothing to it.
    pub fn cancelled(&self, strain: &Tensor, old: &State) -> Tensor {
        let mut strain: Tensor = std::array::from_fn(|i| strain[i] + old.strain[i].abs());
        if self.planar {
            // The thickness follows, by as much as the others at most.
            strain[2] += strain[0] + strain[1];
        }
        std::array::from_fn(|i| (0..6).map(|j| self.elastic.stiffness[i][j].abs() * strain[j]).sum())
    }

    fn checked(&self, out: Update) -> Result<Update> {
        let finite = out
            .stress
            .iter()
            .chain(&out.state.strain)
            .chain(&out.state.kinematic)
            .chain([&out.state.cumulated, &out.state.isotropic])
            .chain(out.tangent.iter().flatten())
            .chain(out.growth.iter().flatten().flatten())
            .all(|v| v.is_finite());
        if finite {
            Ok(out)
        } else {
            Err(Error::value(format!(
                "{} : contrainte ou etat interne hors des nombres representables",
                self.law()
            )))
        }
    }

    /// Tangent before any flow.
    pub fn elastic_tangent(&self) -> Matrix6 {
        if self.planar { condensed(&self.elastic.stiffness) } else { self.elastic.stiffness }
    }
}

/// Static condensation of the thickness strain, the rank-one part apart. `bulk`
/// is what the tangent lacks: it may be so much larger that nothing of the rest
/// would survive their sum.
fn condense(out: &mut Update, bulk: f64) {
    let rest = out.tangent;
    let mut full = rest;
    full[..3].iter_mut().for_each(|row| row[..3].iter_mut().for_each(|v| *v += bulk));
    if let Some([a, b]) = &mut out.growth {
        let (last, corner) = (full[2][2], 1.0 + a[2] * b[2] / full[2][2]);
        let (a2, b2) = (a[2], b[2]);
        for i in 0..6 {
            a[i] = (a[i] - full[i][2] * a2 / last) / corner;
            b[i] -= full[2][i] * b2 / last;
        }
        (a[2], b[2]) = (0.0, 0.0);
    }
    if bulk == 0.0 {
        out.tangent = condensed(&full);
        return;
    }
    // `T_ij - T_i2 T_2j / T_22` with `T = bulk m m^T + rest`: `bulk^2` cancels.
    out.tangent = [[0.0; 6]; 6];
    let m = |i: usize| if i < 3 { 1.0 } else { 0.0 };
    for i in (0..6).filter(|i| *i != 2) {
        for j in (0..6).filter(|j| *j != 2) {
            let linear = rest[i][j] + m(i) * m(j) * rest[2][2] - m(i) * rest[2][j] - m(j) * rest[i][2];
            let product = rest[i][j] * rest[2][2] - rest[i][2] * rest[2][j];
            out.tangent[i][j] = (bulk / full[2][2]) * linear + product / full[2][2];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SPACES: [Space; 4] = [Space::PlaneStress, Space::PlaneStrain, Space::Axisymmetric, Space::Solid];
    const NONE: [f64; 4] = [0.0; 4];
    const HARD: [f64; 4] = [40.0, 60.0, 8.0, 30.0];

    fn point(space: Space, [threshold, viscosity, exponent]: [f64; 3], hardening: [f64; 4]) -> Point {
        let (young, nu) = (1e5, 0.3);
        Point {
            norton: None,
            bar: space == Space::Line,
            planar: space == Space::PlaneStress,
            young,
            shear: young / (2.0 * (1.0 + nu)),
            bulk: young / (3.0 * (1.0 - 2.0 * nu)),
            elastic: isotropic(Space::Solid, young, nu).unwrap(),
            threshold,
            viscosity,
            exponent,
            hardening,
        }
    }

    /// Strains a two-dimensional element does not have.
    fn absent(space: Space, j: usize) -> bool {
        match space {
            Space::PlaneStress | Space::PlaneStrain => j == 2 || j > 3,
            Space::Axisymmetric => j > 3,
            _ => false,
        }
    }

    /// Against central differences, of fourth order, from a state that flowed in
    /// another direction. Relative to the Young modulus.
    #[test]
    fn tangent_is_the_derivative_of_the_stress() {
        let (mut flowed, mut unsymmetric) = (0, 0);
        for space in SPACES {
            for hardening in [NONE, HARD, [40.0, 60.0, 0.0, 0.0], [0.0, 0.0, 8.0, 30.0]] {
                for law in [[50.0, 100.0, 1.0], [50.0, 100.0, 5.0], [0.0, 150.0, 24.0], [50.0, 30.0, 0.5]] {
                    for lapse in [0.0, 1e-6, 1e-3, 1.0, 1e4] {
                        let at = point(space, law, hardening);
                        let mut first = [3e-3, -1e-3, 5e-4, 2e-3, -1e-3, 1e-3];
                        let mut next = [4e-3, 1e-3, -2e-3, 5e-3, 2e-3, -3e-3];
                        for j in (0..6).filter(|&j| absent(space, j)) {
                            (first[j], next[j]) = (0.0, 0.0);
                        }
                        let old = at.update(&first, &State::default(), 1e-2).unwrap().state;
                        let u = at.update(&next, &old, lapse).unwrap();
                        flowed += usize::from(u.flowing);
                        unsymmetric += usize::from(u.growth.is_some());
                        let full =
                            |i: usize, j: usize| u.tangent[i][j] + u.growth.map_or(0.0, |[a, b]| a[i] * b[j]);
                        let h = 2e-6;
                        for j in (0..6).filter(|&j| !absent(space, j)) {
                            let shifted = |by: f64| {
                                let mut e = next;
                                e[j] += by * h;
                                at.update(&e, &old, lapse).unwrap().stress
                            };
                            let [a, b, c, d] = [-2.0, -1.0, 1.0, 2.0].map(shifted);
                            for i in 0..6 {
                                let slope = (a[i] - 8.0 * b[i] + 8.0 * c[i] - d[i]) / (12.0 * h);
                                let gap = (slope - full(i, j)).abs() / at.young;
                                assert!(
                                    gap < 1e-8,
                                    "{space:?} {law:?} {hardening:?} {lapse} ({i},{j}): {gap:e}"
                                );
                            }
                        }
                    }
                }
            }
        }
        assert!(flowed > 200 && unsymmetric > 100, "{flowed} {unsymmetric}");
    }

    /// The same for `FLUAGE NORTON`, bars included, from rest and from a crept state.
    #[test]
    fn norton_tangent_is_the_derivative_of_the_stress() {
        let mut flowed = 0;
        for space in [Space::Line].into_iter().chain(SPACES) {
            for [exponent, hardening] in [[1.0, 1.0], [3.0, 1.0], [5.0, 0.4], [8.0, 0.2], [3.0, 1.6]] {
                for lapse in [0.0, 1e-6, 1e-3, 1.0, 1e4] {
                    for crept in [false, true] {
                        let amplitude = 1e-3 / 200f64.powf(exponent);
                        let norton = Some(Norton { amplitude, exponent, hardening });
                        let at = Point { norton, ..point(space, [0.0; 3], NONE) };
                        let missing = |j: usize| absent(space, j) || (space == Space::Line && j > 0);
                        let mut first = [3e-3, -1e-3, 5e-4, 2e-3, -1e-3, 1e-3];
                        let mut next = [4e-3, 1e-3, -2e-3, 5e-3, 2e-3, -3e-3];
                        for j in (0..6).filter(|&j| missing(j)) {
                            (first[j], next[j]) = (0.0, 0.0);
                        }
                        let mut old = State::default();
                        if crept {
                            old = at.update(&first, &old, 1e-2).unwrap().state;
                        }
                        let u = at.update(&next, &old, lapse).unwrap();
                        flowed += usize::from(u.flowing);
                        assert!(u.growth.is_none());
                        let h = 2e-6;
                        for j in (0..6).filter(|&j| !missing(j)) {
                            let shifted = |by: f64| {
                                let mut e = next;
                                e[j] += by * h;
                                at.update(&e, &old, lapse).unwrap().stress
                            };
                            let [a, b, c, d] = [-2.0, -1.0, 1.0, 2.0].map(shifted);
                            for i in 0..6 {
                                let slope = (a[i] - 8.0 * b[i] + 8.0 * c[i] - d[i]) / (12.0 * h);
                                let gap = (slope - u.tangent[i][j]).abs() / at.young;
                                assert!(gap < 1e-8, "{space:?} {norton:?} {lapse} ({i},{j}): {gap:e}");
                            }
                        }
                    }
                }
            }
        }
        assert!(flowed > 150, "{flowed}");
    }

    /// At rest the tangent is the limit of the scheme, or the elastic one where
    /// nothing would be left.
    #[test]
    fn norton_tangent_at_rest() {
        for (exponent, hardening, old, share) in [
            (3.0, 0.5, 0.0, 1.0),
            (1.0, 0.5, 0.0, 1.0 / (1.0 + 1e5 * 1e-5 * 2f64.sqrt())),
            (2.0, 2.0, 1e-4, 1.0 / (1.0 + 1e5 * 1e-4 * 2.0 * 2.0 * 1e-5f64.sqrt() / 1e-2)),
            (0.5, 1.0, 0.0, 1.0),
        ] {
            let norton = Some(Norton { amplitude: 1e-5, exponent, hardening });
            let at = Point { norton, ..point(Space::Line, [0.0; 3], NONE) };
            let old = State { cumulated: old, ..State::default() };
            let u = at.update(&[0.0; 6], &old, 2.0).unwrap();
            assert!((u.tangent[0][0] / (share * at.young) - 1.0).abs() < 1e-12, "{exponent} {hardening}");
            assert_eq!(u.yielding, exponent < 1.0);
        }
    }

    #[test]
    fn bar_tangent_is_the_derivative_of_the_stress() {
        for hardening in [NONE, HARD] {
            for exponent in [0.5, 1.0, 5.0, 24.0] {
                let at = point(Space::Line, [50.0, 100.0, exponent], hardening);
                let pull = |e: f64, old: &State| at.update(&[e, 0.0, 0.0, 0.0, 0.0, 0.0], old, 0.1).unwrap();
                let old = pull(-3e-3, &State::default()).state;
                let (u, h) = (pull(4e-3, &old), 1e-6);
                assert!(u.flowing);
                let [a, b, c, d] = [-2.0, -1.0, 1.0, 2.0].map(|s| pull(4e-3 + s * h, &old).stress[0]);
                let slope = (a - 8.0 * b + 8.0 * c - d) / (12.0 * h);
                assert!((slope - u.tangent[0][0]).abs() < 1e-8 * at.young, "{exponent} {slope}");
            }
        }
    }

    /// The implicit equations themselves, not the reduced one that was solved.
    #[test]
    fn the_implicit_equations_hold() {
        let law = [50.0, 100.0, 5.0];
        let at = point(Space::Solid, law, HARD);
        let [a, c, b, q] = HARD;
        let old = at.update(&[3e-3, -1e-3, 0.0, 2e-3, 0.0, 0.0], &State::default(), 0.5).unwrap().state;
        let lapse = 0.3;
        let new = at.update(&[-2e-3, 4e-3, 1e-3, 1e-3, -3e-3, 0.0], &old, lapse).unwrap();
        let d = new.state.cumulated - old.cumulated;
        let mut shifted = deviator(&new.stress);
        for (i, s) in shifted.iter_mut().enumerate() {
            *s -= 2.0 / 3.0 * a * c * new.state.kinematic[i] * if i < 3 { 1.0 } else { 0.5 };
        }
        let size = (1.5 * contract(&shifted, &shifted)).sqrt();
        let overstress = size - law[0] - b * q * new.state.isotropic;
        assert!((d / (lapse * (overstress / law[1]).powf(law[2])) - 1.0).abs() < 1e-11);
        for (i, s) in shifted.iter().enumerate() {
            let gained = new.state.strain[i] - old.strain[i];
            let flow = d * 1.5 * s / size * if i < 3 { 1.0 } else { 2.0 };
            assert!((gained - flow).abs() < 1e-15, "{gained} {flow}");
            let kinematic = old.kinematic[i] + gained - c * new.state.kinematic[i] * d;
            assert!((new.state.kinematic[i] - kinematic).abs() < 1e-15);
        }
        assert!((new.state.isotropic - (1.0 - (-b * new.state.cumulated).exp()) / b).abs() < 1e-15);
    }

    /// Exponents, viscosities and steps at both ends of the scale: the flow
    /// always solves, stays between elasticity and full relaxation, and grows
    /// with the step.
    #[test]
    fn extreme_parameters_still_converge() {
        for hardening in [
            NONE,
            HARD,
            [1e3, 1e4, 1e4, 1e3],
            [1e-9, 1e9, 1e-9, 1e9],
            [2.0, 1e308, 1e-310, 1.0],
            [2.0, 1e-310, 1e308, 5.0],
        ] {
            for exponent in [1e-2, 0.3, 1.0, 7.0, 100.0, 1e4] {
                for viscosity in [1e-12, 1.0, 100.0, 1e12] {
                    let at = point(Space::Solid, [10.0, viscosity, exponent], hardening);
                    let mut last = 0.0;
                    for lapse in [0.0, 1e-300, 1e-12, 1e-3, 1.0, 1e12, 1e300] {
                        let u =
                            at.update(&[1e-2, 0.0, 0.0, 0.0, 0.0, 0.0], &State::default(), lapse).unwrap();
                        let p = u.state.cumulated;
                        let what = format!("{hardening:?} N={exponent} K={viscosity} {lapse:e}: {p:e}");
                        let most = (2e-2 * at.shear - 10.0) / (3.0 * at.shear);
                        assert!(p >= last * (1.0 - 1e-9) && p <= most * (1.0 + 1e-9), "{what}");
                        last = p;
                    }
                }
            }
        }
    }

    /// Overstresses that nearly vanish, as at the end of a relaxation: below
    /// `N = 1` they do so in a finite time.
    #[test]
    fn tiny_overstresses_still_converge() {
        for exponent in [0.1, 0.5, 0.9, 1.0, 3.0, 24.0] {
            let at = point(Space::Line, [1.0, 2.0, exponent], NONE);
            for k in 1..400 {
                let over = 1.0 + 10f64.powf(-0.04 * f64::from(k));
                for lapse in [2e-6, 1e-2, 1e3] {
                    let strain = [over / at.young, 0.0, 0.0, 0.0, 0.0, 0.0];
                    let u = at.update(&strain, &State::default(), lapse);
                    let s =
                        u.unwrap_or_else(|e| panic!("{exponent} {over} {lapse}: {}", e.message)).stress[0];
                    assert!(s <= over * (1.0 + 1e-14) && s >= 1.0 - 1e-14, "{exponent} {over} {lapse}: {s}");
                }
            }
        }
    }

    /// No pressure makes the matter flow, and none changes how it flows.
    #[test]
    fn pressure_changes_nothing() {
        let at = point(Space::Solid, [0.0, 100.0, 3.0], HARD);
        let u = at.update(&[1e-2, 1e-2, 1e-2, 0.0, 0.0, 0.0], &State::default(), 1e6).unwrap();
        assert!(u.state.cumulated < 1e-15 && (u.stress[0] / (3e-2 * at.bulk) - 1.0).abs() < 1e-14);
        let shear = at.update(&[1e-3, -1e-3, 0.0, 0.0, 0.0, 0.0], &State::default(), 1.0).unwrap();
        let both = at.update(&[2e-3, 0.0, 1e-3, 0.0, 0.0, 0.0], &State::default(), 1.0).unwrap();
        assert!((shear.state.cumulated / both.state.cumulated - 1.0).abs() < 1e-11);
    }

    #[test]
    fn elastic_below_the_threshold() {
        let at = point(Space::PlaneStrain, [500.0, 1.0, 5.0], NONE);
        let strain = [1e-3, 0.0, 0.0, 2e-3, 0.0, 0.0];
        let u = at.update(&strain, &State::default(), 1e9).unwrap();
        assert!(!u.flowing && u.state == State::default());
        assert_eq!(u.stress, at.elastic.stress(&strain));
    }

    /// A bar of modulus 1000 stretched by 1 percent, then held: its states at 1 and 2.
    fn held_bar([a, c, b, q]: [f64; 4]) -> [Update; 2] {
        let at = Point { young: 1000.0, ..point(Space::Line, [1.0, 2.0, 1.0], [a, c, b, q]) };
        let strain = [0.01, 0.0, 0.0, 0.0, 0.0, 0.0];
        let first = at.update(&strain, &State::default(), 1.0).unwrap();
        let second = at.update(&strain, &first.state, 1.0).unwrap();
        [first, second]
    }

    /// `1 / B` overflows below about `1e-308`, and `B` then changes nothing.
    #[test]
    fn isotropic_hardening_is_smooth_down_to_a_null_rate() {
        let without = held_bar([0.0, 0.0, 0.0, 1.0]);
        for b in [5e-324, 1e-310, 1e-300, 1e-20] {
            for (u, v) in held_bar([0.0, 0.0, b, 1.0]).iter().zip(&without) {
                assert!((u.stress[0] / v.stress[0] - 1.0).abs() < 1e-15, "{b:e} {:e}", u.stress[0]);
                assert!((u.state.isotropic / u.state.cumulated - 1.0).abs() < 1e-14, "{b:e} {:?}", u.state);
            }
        }
        // `(s - 1) = 2 D`, `s = 10 - 1000 D`, then the same from there.
        let over = [9.0 * 2.0 / 1002.0, 9.0 * (2.0f64 / 1002.0).powi(2)];
        for (u, over) in without.iter().zip(over) {
            assert!((u.stress[0] - 1.0 - over).abs() < 1e-13);
        }
        // At the other end `R` is `Q` at once, even where `B Q` overflows.
        for b in [1e19, 1e150, 1e308] {
            for (u, over) in held_bar([0.0, 0.0, b, 5.0]).iter().zip(over.map(|o| o * 4.0 / 9.0)) {
                assert!((u.stress[0] - 6.0 - over).abs() < 1e-13, "{b:e} {}", u.stress[0]);
                assert!((b * u.state.isotropic - 1.0).abs() < 1e-13);
            }
        }
    }

    /// The back stress goes to `A` as `C` grows, and keeps its direction.
    #[test]
    fn saturated_back_stress_is_kept() {
        let over = [7.0 * 2.0 / 1002.0, 7.0 * (2.0f64 / 1002.0).powi(2)];
        for c in [1e19, 1e25, 1e150, 1e300, 1e308] {
            for (u, over) in held_bar([2.0, c, 0.0, 0.0]).iter().zip(over) {
                assert!((c * u.state.kinematic[0] - 1.0).abs() < 1e-13, "{c:e} {:?}", u.state);
                assert!((u.stress[0] - 3.0 - over).abs() < 1e-13, "{c:e} {}", u.stress[0]);
            }
        }
        let none = held_bar(NONE);
        for c in [0.0, 5e-324, 1e-310, 1e-20] {
            for (u, v) in held_bar([2.0, c, 0.0, 0.0]).iter().zip(&none) {
                assert!((u.stress[0] / v.stress[0] - 1.0).abs() < 1e-15);
                assert!((u.state.kinematic[0] / u.state.cumulated - 1.0).abs() < 1e-14);
            }
        }
        // In a massive part, `J(X) = A` whatever the direction, first or reversed.
        for space in SPACES {
            for c in [1e19, 1e150, 1e308] {
                let at = point(space, [50.0, 100.0, 1.0], [40.0, c, 0.0, 0.0]);
                let mut old = State::default();
                for sign in [1.0, 1.0, -1.0, -1.0] {
                    let u = at.update(&[4e-3 * sign, 0.0, 0.0, 2e-3 * sign, 0.0, 0.0], &old, 1.0).unwrap();
                    let turned: Tensor =
                        std::array::from_fn(|i| c * u.state.kinematic[i] * if i < 3 { 1.0 } else { 0.5 });
                    let size = (2.0 / 3.0 * contract(&turned, &turned)).sqrt();
                    assert!((size - 1.0).abs() < 1e-12, "{space:?} {c:e}: {size}");
                    assert!(turned[0] * sign > 0.0);
                    old = u.state;
                }
            }
        }
    }

    /// Where no stress and no threshold is left, viscosity acts on the first
    /// increment for `N = 1`, not at all above, and gives way below.
    #[test]
    fn tangent_at_rest_without_a_threshold() {
        let hardenings = [NONE, HARD, [40.0, 60.0, 0.0, 0.0], [0.0, 0.0, 8.0, 30.0], [40.0, 0.0, 0.0, 30.0]];
        for space in SPACES.into_iter().chain([Space::Line]) {
            for hardening in hardenings {
                let [a, c, b, q] = hardening;
                for (exponent, lapse) in
                    [(1.0, 1e-4), (1.0, 1e-2), (1.0, 1.0), (1.0, 1e4), (3.0, 1.0), (0.5, 1.0)]
                {
                    let at = point(space, [0.0, 20.0, exponent], hardening);
                    let u = at.update(&[0.0; 6], &State::default(), lapse).unwrap();
                    assert_eq!((u.stress, u.state), ([0.0; 6], State::default()));
                    let what = format!("{space:?} {hardening:?} N={exponent} {lapse}");
                    if space == Space::Line && !u.flowing {
                        assert_eq!(u.tangent[0][0], at.young, "{what}");
                    }
                    // Below `N = 1` a law that does not harden has no stiffness left.
                    let kept_elastic = exponent < 1.0 && a * c + b * q == 0.0;
                    assert_eq!(u.flowing, exponent <= 1.0 && !kept_elastic, "{what}");
                    if kept_elastic {
                        assert!(space == Space::Line || u.tangent == at.elastic_tangent());
                        continue;
                    }
                    // Hardening and powers curve the answer as the strain grows from 0.
                    let straight = exponent == 1.0 && a * c + b * q == 0.0;
                    let steps: &[(f64, f64)] = if straight {
                        &[(1e-6, 1e-12), (1e-12, 1e-12)]
                    } else if exponent == 1.0 {
                        &[(1e-6, 1e-4), (1e-12, 1e-9)]
                    } else {
                        &[(1e-14, 1e-6)]
                    };
                    for &(h, within) in steps {
                        let columns = if space == Space::Line { 0..1 } else { 0..6 };
                        for j in columns.filter(|&j| !absent(space, j)) {
                            let shifted = |by: f64| {
                                let mut e = [0.0; 6];
                                e[j] = by;
                                at.update(&e, &State::default(), lapse).unwrap().stress
                            };
                            let (low, high) = (shifted(-h), shifted(h));
                            for i in 0..6 {
                                let gap = ((high[i] - low[i]) / (2.0 * h) - u.tangent[i][j]).abs() / at.young;
                                assert!(gap < within, "{what} h={h:e} ({i},{j}): {gap:e}");
                            }
                        }
                    }
                }
            }
        }
        // `1 / (1/E + h/K)`.
        let at = Point { young: 1000.0, ..point(Space::Line, [0.0, 20.0, 1.0], NONE) };
        let u = at.update(&[0.0; 6], &State::default(), 1.0).unwrap();
        assert!((u.tangent[0][0] - 1.0 / (1e-3 + 1.0 / 20.0)).abs() < 1e-12);
        // Viscosity needs time, and a threshold keeps the matter elastic.
        assert!(!at.update(&[0.0; 6], &State::default(), 0.0).unwrap().flowing);
        let at = Point { threshold: 1e-9, ..at };
        assert_eq!(at.update(&[0.0; 6], &State::default(), 1.0).unwrap().tangent[0][0], 1000.0);
    }

    /// Without a threshold and below `N = 1` nearly all the stress relaxes. The
    /// increment is still that of the scheme, and the stress is right to the
    /// rounding that `cancelled` announces.
    #[test]
    fn stresses_that_vanish_are_right_to_their_rounding() {
        let unit = [1.0, -0.5, -0.5, 0.3, 0.0, 0.0];
        for space in SPACES.into_iter().chain([Space::Line]) {
            for exponent in [0.1, 0.25, 0.5, 0.9, 1.0, 2.0] {
                for threshold in [0.0, 1.0] {
                    for size in [1e-3, -1e-3, 1e-6, -1e-6, 0.1, -0.1] {
                        let at = point(space, [threshold, 20.0, exponent], NONE);
                        let mut strain: Tensor = unit.map(|e| e * size);
                        (0..6).filter(|&j| absent(space, j)).for_each(|j| strain[j] = 0.0);
                        let old = State::default();
                        let u = at.update(&strain, &old, 1.0).unwrap();
                        let s = deviator(&u.stress);
                        let j = if at.bar { u.stress[0].abs() } else { (1.5 * contract(&s, &s)).sqrt() };
                        let p = u.state.cumulated;
                        let wanted = if p > 0.0 { threshold + 20.0 * p.powf(1.0 / exponent) } else { j };
                        let terms = at.cancelled(&strain.map(f64::abs), &old);
                        let rounding = 1e-15 * terms.iter().sum::<f64>();
                        assert!(
                            (j - wanted).abs() <= rounding + 1e-10 * wanted,
                            "{space:?} N={exponent} {threshold} {size}: {j:e} {wanted:e}"
                        );
                    }
                }
            }
        }
    }

    /// Hardening that saturates at once and takes nearly all of the overstress
    /// leaves a residual flat enough for its rounding to stop Newton's method.
    #[test]
    fn hardening_as_large_as_the_overstress_still_converges() {
        for exponent in [0.5, 1.0, 3.0] {
            for rate in [1e19, 1e62, 1e134, 1e287] {
                for k in 0..200 {
                    let most = 9.0 * (1.0 + 10f64.powf(-0.08 * f64::from(k)));
                    for hardening in [[0.0, 0.0, rate, most], [most, rate, 0.0, 0.0]] {
                        let at =
                            Point { young: 1000.0, ..point(Space::Line, [1.0, 2.0, exponent], hardening) };
                        let mut old = State::default();
                        for _ in 0..3 {
                            let u = at.update(&[0.01, 0.0, 0.0, 0.0, 0.0, 0.0], &old, 1.0);
                            let u = u.unwrap_or_else(|e| panic!("{exponent} {hardening:?}: {}", e.message));
                            assert!((u.stress[0] - 10.0).abs() < 1e-6, "{hardening:?} {}", u.stress[0]);
                            old = u.state;
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn values_that_overflow_are_refused() {
        let fine = Update {
            stress: [0.0; 6],
            tangent: [[0.0; 6]; 6],
            growth: None,
            state: State::default(),
            flowing: false,
            yielding: false,
        };
        let spoil: [fn(&mut Update); 7] = [
            |u| u.stress[3] = f64::INFINITY,
            |u| u.state.strain[2] = f64::NAN,
            |u| u.state.kinematic[4] = f64::INFINITY,
            |u| u.state.cumulated = f64::INFINITY,
            |u| u.state.isotropic = f64::INFINITY,
            |u| u.tangent[1][1] = f64::NAN,
            |u| u.growth = Some([[f64::NAN; 6], [0.0; 6]]),
        ];
        let at = point(Space::Solid, [1.0; 3], NONE);
        for change in spoil {
            let mut u = Update { ..fine };
            change(&mut u);
            assert_eq!(at.checked(u).err().unwrap().kind, gibiane_core::ErrorKind::Value);
        }
        assert!(at.checked(fine).is_ok());
        for space in [Space::Line, Space::Solid, Space::PlaneStress] {
            let at = point(space, [1.0, 2.0, 1.0], HARD);
            let e = at.update(&[1e306, 0.0, 0.0, 0.0, 0.0, 0.0], &State::default(), 1.0).err().unwrap();
            assert_eq!(e.kind, gibiane_core::ErrorKind::Value);
        }
    }

    #[test]
    fn values_outside_the_law_are_refused() {
        for name in ["NU", "YOUN", "K", "N", "SIGY", "A", "C", "B", "Q"] {
            for value in [f64::NAN, f64::INFINITY, -2.0] {
                assert_eq!(check(name, value).unwrap_err().kind, gibiane_core::ErrorKind::Value, "{name}");
            }
        }
        for name in ["SIGY", "A", "C", "B", "Q"] {
            assert!(check(name, 0.0).is_ok());
        }
        assert!(check("K", 0.0).is_err() && check("N", 0.0).is_err() && check("NU", 0.5).is_err());
        let at = point(Space::Solid, [1.0, 1.0, 1.0], NONE);
        for lapse in [-1.0, f64::NAN, f64::INFINITY] {
            assert!(at.update(&[0.0; 6], &State::default(), lapse).is_err());
        }
    }
}
