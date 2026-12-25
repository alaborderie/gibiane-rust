//! Largest response of an oscillator shaken at its base, for response spectra.
//!
//! Every quantity `q` asked, the displacement relative to the base or the absolute
//! acceleration, obeys `q'' + 2 z w q' + w^2 q = -(a + m s)` over one step of a
//! piecewise linear signal, so each step has a closed form (Nigam and Jennings) and
//! its extrema are bracketed: the cost of a step does not depend on `w`.

use gibiane_core::{Error, Result};
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Response {
    /// Displacement relative to the base.
    Displacement,
    /// `w` times the displacement.
    PseudoVelocity,
    /// `w^2` times the displacement.
    PseudoAcceleration,
    /// Absolute acceleration.
    Acceleration,
}

#[derive(Clone, Copy, Debug)]
pub struct Oscillator {
    /// Undamped pulsation.
    w: f64,
    /// Reduced damping, and `sqrt(1 - z^2)`.
    z: f64,
    k: f64,
}

/// A quantity, its rate, and the line `a + m s` that drives it from there.
#[derive(Clone, Copy, Debug)]
struct Motion {
    q: f64,
    rate: f64,
    a: f64,
    m: f64,
}

/// `m 2^e`, with `1 <= |m| < 2`: a number that neither overflows nor underflows.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Scaled {
    pub(crate) m: f64,
    pub(crate) e: i32,
}

/// The base acceleration over a step, linear from `a` to `b`.
#[derive(Clone, Copy, Debug)]
struct Drive {
    a: Scaled,
    b: Scaled,
    span: f64,
}

impl Drive {
    fn exponent(&self) -> i32 {
        self.a.e.max(self.b.e)
    }

    /// The motion it drives from `q` and `rate`, with everything divided by `2^e`.
    fn motion(&self, q: f64, rate: f64, e: i32) -> Motion {
        let a = self.a.at(e);
        Motion { q, rate, a, m: (self.b.at(e) - a) / self.span }
    }
}

/// Exponents of zero, under all others, and of what is not a number, above.
const NOTHING: i32 = -(1 << 24);
const NOT_FINITE: i32 = 1 << 24;

impl Scaled {
    const ZERO: Self = Self { m: 0.0, e: NOTHING };

    /// `x 2^e`.
    pub(crate) fn new(x: f64, e: i32) -> Self {
        if x == 0.0 {
            return Self::ZERO;
        }
        if !x.is_finite() {
            return Self { m: x, e: NOT_FINITE };
        }
        // Subnormals have no exponent of their own.
        let (x, e) = if x.is_normal() { (x, e) } else { (x * 2f64.powi(64), e - 64) };
        let own = (x.to_bits() >> 52 & 0x7ff) as i32 - 1023;
        Self { m: ldexp(x, -own), e: e + own }
    }

    /// This number divided by `2^e`.
    fn at(self, e: i32) -> f64 {
        ldexp(self.m, self.e - e)
    }

    fn plus(self, other: Self) -> Self {
        let e = self.e.max(other.e);
        Self::new(self.at(e) + other.at(e), e)
    }

    fn times(self, factor: f64) -> Self {
        let factor = Self::new(factor, 0);
        Self::new(self.m * factor.m, self.e + factor.e)
    }

    /// The larger magnitude; what is not a number stays.
    fn larger(self, other: Self) -> Self {
        if (self.e, self.m.abs()) >= (other.e, other.m.abs()) { self } else { other }
    }
}

/// Under this phase the closed forms cancel and the series are used.
const SMALL: f64 = 1.0;

impl Oscillator {
    pub fn new(frequency: f64, ratio: f64) -> Result<Self> {
        let w = 2.0 * PI * frequency;
        if !(frequency > 0.0 && (w * w).is_finite()) {
            return Err(Error::value(format!("oscillateur : frequence {frequency} impossible")));
        }
        if !(0.0..1.0).contains(&ratio) {
            return Err(Error::value(format!("oscillateur : amortissement reduit {ratio} hors de [0, 1[")));
        }
        Ok(Self { w, z: ratio, k: ((1.0 - ratio) * (1.0 + ratio)).sqrt() })
    }

    /// Damped period.
    fn period(&self) -> f64 {
        2.0 * PI / (self.w * self.k)
    }

    /// Largest magnitude of the response to the base accelerations `base`, linear
    /// between the times, of an oscillator at rest at the first one. The base stops
    /// accelerating at the last time. With `instants` only the response at those
    /// times counts; without, the whole signal and the half period after it do,
    /// which holds the largest free vibration.
    ///
    /// The signal may mix any magnitudes: the state at the start of a step, the
    /// signal over it and the peak each keep their own power of two, so the closed
    /// forms only see numbers near 1 and nothing small is lost beside a large
    /// sample. Fails if the result itself is not representable.
    pub fn peak(
        &self,
        times: &[f64],
        base: &[f64],
        response: Response,
        instants: Option<&[f64]>,
    ) -> Result<f64> {
        let increasing = |t: &[f64]| t.iter().all(|v| v.is_finite()) && t.windows(2).all(|p| p[0] < p[1]);
        if times.len() < 2 || times.len() != base.len() || !increasing(times) {
            return Err(Error::value(
                "oscillateur : il faut au moins deux temps, finis et strictement croissants",
            ));
        }
        if base.iter().any(|a| !a.is_finite()) {
            return Err(Error::value("oscillateur : signal non fini"));
        }
        if instants.is_some_and(|t| t.is_empty() || !increasing(t)) {
            return Err(Error::value(
                "oscillateur : les temps demandes doivent etre finis et strictement croissants",
            ));
        }
        // At rest before the signal.
        let mut left = instants.unwrap_or(&[]);
        left = &left[left.partition_point(|t| *t < times[0])..];
        let (mut q, mut rate, mut peak) = (Scaled::ZERO, Scaled::ZERO, Scaled::ZERO);
        for (i, &start) in times.iter().enumerate() {
            // After the last time, a free vibration.
            let next = times.get(i + 1);
            let (span, a, b) = match next {
                Some(next) => (next - start, Scaled::new(base[i], 0), Scaled::new(base[i + 1], 0)),
                None => (self.period() / 2.0, Scaled::ZERO, Scaled::ZERO),
            };
            let drive = Drive { a, b, span };
            if instants.is_some() {
                // The next time belongs to this step: the sample after it may be huge.
                let count = next.map_or(left.len(), |next| left.partition_point(|t| t <= next));
                for t in &left[..count] {
                    let (q, rate) = self.later(q, rate, &drive, t - start);
                    peak = peak.larger(self.asked(q, rate, response));
                }
                left = &left[count..];
            } else {
                peak = self.largest_over(q, rate, &drive, response, peak);
            }
            if next.is_some() {
                (q, rate) = self.later(q, rate, &drive, span);
                if instants.is_none() {
                    peak = peak.larger(self.asked(q, rate, response));
                }
            }
        }
        let peak = match response {
            Response::Displacement | Response::Acceleration => peak,
            Response::PseudoVelocity => peak.times(self.w),
            Response::PseudoAcceleration => peak.times(self.w).times(self.w),
        };
        let peak = peak.at(0).abs();
        if !peak.is_finite() {
            return Err(Error::value("oscillateur : reponse hors des nombres representables"));
        }
        Ok(peak)
    }

    /// The quantity whose peak is looked for, up to the factor of the pseudo-spectra.
    fn asked(&self, q: Scaled, rate: Scaled, response: Response) -> Scaled {
        match response {
            Response::Acceleration => {
                rate.times(2.0 * self.z).times(self.w).plus(q.times(self.w).times(self.w))
            }
            _ => q,
        }
    }

    /// An exponent that bounds `q`, `q'` and what they weigh in `q''`.
    fn exponent(&self, q: Scaled, rate: Scaled) -> i32 {
        let w = (Scaled::new(self.w, 0).e + 1).max(0);
        (q.e + 2 * w).max(rate.e + w)
    }

    /// The displacement and its rate `s` later: the free vibration from `q` and
    /// `rate`, plus the answer from rest to the signal, each at its own scale.
    fn later(&self, q: Scaled, rate: Scaled, drive: &Drive, s: f64) -> (Scaled, Scaled) {
        let (q, rate) = self.free(q, rate, s);
        let e = drive.exponent();
        if e == NOTHING {
            return (q, rate);
        }
        let end = self.after(&drive.motion(0.0, 0.0, e), s);
        (q.plus(Scaled::new(end.q, e)), rate.plus(Scaled::new(end.rate, e)))
    }

    /// The free vibration `s` later, by parts over which it does not underflow.
    fn free(&self, mut q: Scaled, mut rate: Scaled, mut s: f64) -> (Scaled, Scaled) {
        /// Room for the displacement of a fast oscillator, and for the decay of a part.
        const ROOM: i32 = 300;
        const DECAY: f64 = 200.0;
        /// Under this nothing representable is left, whatever the factor `w^2`.
        const GONE: i32 = -4000;
        loop {
            let e = self.exponent(q, rate);
            if e < GONE {
                return (Scaled::ZERO, Scaled::ZERO);
            }
            let e = e - ROOM;
            let drag = self.z * self.w;
            let part = if drag * s > DECAY { DECAY / drag } else { s };
            let end = self.after(&Motion { q: q.at(e), rate: rate.at(e), a: 0.0, m: 0.0 }, part);
            (q, rate) = (Scaled::new(end.q, e), Scaled::new(end.rate, e));
            s -= part;
            if s <= 0.0 || !(end.q.is_finite() && end.rate.is_finite()) {
                return (q, rate);
            }
        }
    }

    /// `peak`, or the largest magnitude inside a step if it is larger. One scale is
    /// enough here: what it loses is no extremum, and the ends are seen apart.
    fn largest_over(
        &self,
        q: Scaled,
        rate: Scaled,
        drive: &Drive,
        response: Response,
        peak: Scaled,
    ) -> Scaled {
        let e = self.exponent(q, rate).max(drive.exponent());
        if e <= NOTHING / 2 {
            return peak;
        }
        let motion = drive.motion(q.at(e), rate.at(e), e);
        let asked = match response {
            Response::Acceleration => self.absolute(&motion),
            _ => motion,
        };
        let known = peak.at(e).abs().min(f64::MAX);
        let found = self.largest(&asked, drive.span, known);
        if found == known { peak } else { peak.larger(Scaled::new(found, e)) }
    }

    /// The absolute acceleration `x = -(2 z w u' + w^2 u)` of a displacement `u`: the
    /// same equation, driven by `-(2 z w m + w^2 (a + m s))`.
    fn absolute(&self, u: &Motion) -> Motion {
        let (drag, stiff) = (2.0 * self.z * self.w, self.w * self.w);
        Motion {
            q: -(drag * u.rate + stiff * u.q),
            rate: -(drag * self.second(u) + stiff * u.rate),
            a: -(drag * u.m + stiff * u.a),
            m: -stiff * u.m,
        }
    }

    /// Second derivative.
    fn second(&self, m: &Motion) -> f64 {
        -(m.a + 2.0 * self.z * self.w * m.rate + self.w * self.w * m.q)
    }

    /// `g / s`, `(1 / s^2) int g` and `(1 / s^3) int int g`, for the answer
    /// `g(s) = exp(-z w s) sin(k w s) / (k w)` to an impulse, at the phase `w s`.
    fn kernels(&self, phase: f64) -> [f64; 3] {
        let z = self.z;
        if phase < SMALL {
            // `g = sum c_j w^j s^(j+1) / (j+1)!`, `c_j = -2 z c_(j-1) - c_(j-2)`.
            let (mut before, mut c, mut power) = (0.0, 1.0, 1.0);
            let mut out = [0.0; 3];
            for j in 0..20 {
                let n = f64::from(j);
                out[0] += c * power;
                out[1] += c * power / (n + 2.0);
                out[2] += c * power / ((n + 2.0) * (n + 3.0));
                (before, c) = (c, -2.0 * z * c - before);
                power *= phase / (n + 2.0);
            }
            return out;
        }
        let decay = (-z * phase).exp();
        let (sin, cos) = (self.k * phase).sin_cos();
        let sin = sin / self.k;
        [
            decay * sin / phase,
            (1.0 - decay * (cos + z * sin)) / phase / phase,
            (phase - 2.0 * z + decay * (2.0 * z * cos + (2.0 * z * z - 1.0) * sin)) / phase / phase / phase,
        ]
    }

    /// The motion `s` later.
    fn after(&self, m: &Motion, s: f64) -> Motion {
        let period = self.period();
        let turns = (s / period).floor();
        if turns >= 1.0 {
            let rest = (s - turns * period).clamp(0.0, period);
            return self.step(&self.turned(m, turns), rest);
        }
        self.step(m, s)
    }

    fn step(&self, m: &Motion, s: f64) -> Motion {
        let phase = self.w * s;
        let [e1, e2, e3] = self.kernels(phase);
        let still = 1.0 - phase * phase * e2;
        Motion {
            q: m.q * still + s * (m.rate * e1 - s * (m.a * e2 + m.m * s * e3)),
            rate: m.rate * (still - 2.0 * self.z * phase * e1)
                - s * (self.w * self.w * m.q * e1 + m.a * e1 + m.m * s * e2),
            a: m.a + m.m * s,
            m: m.m,
        }
    }

    /// The motion some whole periods later: the free part has only decayed.
    fn turned(&self, m: &Motion, turns: f64) -> Motion {
        let w = self.w;
        let rate = -m.m / w / w;
        let line = |a: f64| -(a - 2.0 * self.z * m.m / w) / w / w;
        let decay = (-self.z * 2.0 * PI / self.k * turns).exp();
        let a = m.a + m.m * turns * self.period();
        Motion { q: line(a) + decay * (m.q - line(m.a)), rate: rate + decay * (m.rate - rate), a, m: m.m }
    }

    /// `peak`, or the largest magnitude over `span` if it is larger.
    ///
    /// From one period to the next, a line plus a decaying sine is convex where the
    /// sine is positive, and its maximum is there: it lies in the first or in the
    /// last period, whatever their number. So does the minimum.
    fn largest(&self, m: &Motion, span: f64, peak: f64) -> f64 {
        let period = self.period();
        let turns = (span / period).floor();
        if turns < 2.0 {
            return self.largest_near(m, span, peak);
        }
        let peak = self.largest_near(m, period, peak);
        let rest = (span - (turns - 1.0) * period).clamp(period, 2.0 * period);
        self.largest_near(&self.turned(m, turns - 1.0), rest, peak)
    }

    /// The same over two periods at most.
    fn largest_near(&self, m: &Motion, span: f64, mut peak: f64) -> f64 {
        // `q''` is a decaying sine: between two of its zeros, `q'` has one at most.
        let second = self.second(m);
        let third = -(m.m + 2.0 * self.z * self.w * second + self.w * self.w * m.rate);
        let slope = (third + self.z * self.w * second) / (self.w * self.k);
        let first = (-second).atan2(slope).rem_euclid(PI);
        let mut from = (0.0, *m);
        peak = larger(peak, m.q);
        for i in 0..5 {
            let s = (first + f64::from(i) * PI) / (self.w * self.k);
            let to = if s < span { s } else { span };
            let end = self.step(m, to);
            peak = larger(peak, end.q);
            // A tangent bounds the extremum between the two.
            let (left, right) = (from.1, end);
            let reach = (to - from.0) * left.rate.abs().max(right.rate.abs());
            if opposite(left.rate, right.rate) && left.q.abs().max(right.q.abs()) + reach > peak {
                peak = larger(peak, self.extremum(m, from.0, to, left.rate));
            }
            from = (to, end);
            if to >= span {
                break;
            }
        }
        peak
    }

    /// `q` where `q'`, monotonic from `low` to `high`, changes from the sign of
    /// `rate`: Newton steps kept in the bracket.
    fn extremum(&self, m: &Motion, mut low: f64, mut high: f64, rate: f64) -> f64 {
        let width = high - low;
        let mut s = 0.5 * (low + high);
        for _ in 0..60 {
            let here = self.step(m, s);
            if here.rate == 0.0 {
                return here.q;
            }
            *(if opposite(here.rate, rate) { &mut high } else { &mut low }) = s;
            let guess = s - here.rate / self.second(&here);
            let next = if guess > low && guess < high { guess } else { 0.5 * (low + high) };
            // The error on `q` goes as the square of the one on `s`.
            if (next - s).abs() <= 1e-9 * width {
                return self.step(m, next).q;
            }
            s = next;
        }
        self.step(m, s).q
    }
}

/// `x * 2^k` for a normal `x`, exact while the result is normal, zero or infinite
/// far out of range. In three steps when `2^k` is not a number: only the last one
/// may round.
pub(crate) fn ldexp(x: f64, k: i32) -> f64 {
    // `2^k`, from its bits.
    let power = |k: i32| f64::from_bits(((k + 1023) as u64) << 52);
    if (-1022..=1023).contains(&k) {
        return x * power(k);
    }
    let k = k.clamp(-2200, 2200);
    let third = k / 3;
    x * power(third) * power(third) * power(k - 2 * third)
}

/// Strictly of opposite signs. Their product would underflow for small signals.
fn opposite(a: f64, b: f64) -> bool {
    (a > 0.0 && b < 0.0) || (a < 0.0 && b > 0.0)
}

/// Keeps NaN, unlike `f64::max`.
fn larger(peak: f64, value: f64) -> f64 {
    if peak.is_nan() || peak >= value.abs() { peak } else { value.abs() }
}

#[cfg(test)]
mod tests {
    use super::*;
    use Response::{Acceleration, Displacement, PseudoAcceleration, PseudoVelocity};

    fn near(got: f64, want: f64, relative: f64) {
        assert!((got - want).abs() <= relative * want.abs(), "{got} for {want}");
    }

    fn peak(times: &[f64], base: &[f64], frequency: f64, ratio: f64, response: Response) -> f64 {
        Oscillator::new(frequency, ratio).unwrap().peak(times, base, response, None).unwrap()
    }

    /// Largest magnitude over many instants, with the free vibration.
    fn sampled(times: &[f64], base: &[f64], frequency: f64, ratio: f64, response: Response) -> f64 {
        let o = Oscillator::new(frequency, ratio).unwrap();
        let span = times[times.len() - 1] + o.period() / 2.0 - times[0];
        let instants: Vec<f64> = (0..=20_000).map(|i| times[0] + span * f64::from(i) / 2e4).collect();
        o.peak(times, base, response, Some(&instants)).unwrap()
    }

    #[test]
    fn a_step_of_acceleration_overshoots_by_its_damping() {
        // One long step as well as many short ones.
        let times: Vec<f64> = (0..=400).map(|i| f64::from(i) * 0.01).collect();
        for ratio in [0.0_f64, 0.05, 0.3, 0.5, 0.999] {
            let overshoot = 1.0 + (-PI * ratio / (1.0 - ratio * ratio).sqrt()).exp();
            let w = 4.0 * PI;
            near(peak(&times, &[3.0; 401], 2.0, ratio, Displacement) * w * w / 3.0, overshoot, 1e-12);
            near(peak(&[0.0, 4.0], &[3.0; 2], 2.0, ratio, Displacement) * w * w / 3.0, overshoot, 1e-12);
        }
    }

    #[test]
    fn the_absolute_acceleration_counts_the_dashpot() {
        // `x = 1 + u''`, `u'' = -exp(-z w t) (cos - z/k sin)`, largest where
        // `tan(k w t) = 2 z k / (2 z^2 - 1)`: a third of a turn for z = 1/2.
        let z: f64 = 0.5;
        let k = 0.75f64.sqrt();
        let x = 2.0 * PI / 3.0;
        let want = 1.0 - (-z / k * x).exp() * (x.cos() - z / k * x.sin());
        near(peak(&[0.0, 2.0], &[1.0, 1.0], 1.0, z, Acceleration), want, 1e-12);
        // Without damping it is `w^2 u`.
        near(peak(&[0.0, 2.0], &[1.0, 1.0], 1.0, 0.0, Acceleration), 2.0, 1e-12);
    }

    #[test]
    fn the_free_vibration_after_the_signal_counts() {
        let (t, w) = ([0.0, 0.05, 0.1], 2.0 * PI);
        let want = 4.0 * (w * 0.025).sin().powi(2) / (w * w * w * 0.05);
        near(peak(&t, &[0.0, 1.0, 0.0], 1.0, 0.0, Displacement), want, 1e-12);
        near(want, 0.00789251, 1e-6);
    }

    #[test]
    fn slow_oscillators_keep_all_their_digits() {
        // `u -> -int int a` when the spring and the dashpot do nothing.
        for f in [1e-7, 1e-12, 1e-200] {
            let o = Oscillator::new(f, 0.5).unwrap();
            let at_end = o.peak(&[0.0, 1.0], &[0.0, 1.0], Displacement, Some(&[1.0])).unwrap();
            near(at_end, 1.0 / 6.0, 1e-6);
        }
        // Series and closed forms agree where they meet.
        for z in [0.0, 0.3, 0.99] {
            let o = Oscillator::new(1.0, z).unwrap();
            for (a, b) in o.kernels(SMALL - 1e-15).iter().zip(o.kernels(SMALL)) {
                near(*a, b, 1e-13);
            }
        }
    }

    #[test]
    fn fast_oscillators_cost_one_step_and_follow_their_base() {
        for (f, z) in [(1e6, 0.05), (1e12, 0.0), (1e12, 0.5), (1e100, 0.05)] {
            // A ramp from rest sheds `m / w` of vibration.
            near(peak(&[0.0, 1.0], &[0.0, 1.0], f, z, Acceleration), 1.0, 1e-6);
            let w = 2.0 * PI * f;
            near(peak(&[0.0, 1.0], &[0.0, 1.0], f, z, Displacement) * w * w, 1.0, 1e-6);
        }
        // A step doubles, after 10^12 turns as after one.
        let w = 2.0 * PI * 1e12;
        near(peak(&[0.0, 1.0], &[1.0, 1.0], 1e12, 0.0, Displacement) * w * w, 2.0, 1e-12);
    }

    #[test]
    fn peaks_bound_a_fine_sampling() {
        let signals: [(&[f64], &[f64]); 4] = [
            (&[0.0, 1.0], &[-2.0, 3.0]),
            (&[-1.0, 0.3, 2.0], &[1.0, -1.0, 0.5]),
            (&[5.0, 5.4, 6.0, 9.0], &[0.0, 4.0, -3.0, -2.5]),
            (&[0.0, 0.01, 0.02, 0.5], &[0.0, 90.0, 0.0, 0.0]),
        ];
        for (times, base) in signals {
            for f in [0.03, 0.4, 1.0, 1.7, 9.0, 60.0] {
                for z in [0.0, 0.02, 0.5, 0.95] {
                    for response in [Displacement, Acceleration] {
                        let (got, seen) =
                            (peak(times, base, f, z, response), sampled(times, base, f, z, response));
                        assert!(got >= seen * (1.0 - 1e-12) && got <= seen * (1.0 + 1e-3), "{got} {seen}");
                    }
                }
            }
        }
    }

    #[test]
    fn peaks_are_linear_in_the_signal() {
        let signals: [(&[f64], &[f64]); 3] = [
            (&[0.0, 1.0], &[1.0, 1.0]),
            (&[-1.0, 0.3, 2.0], &[1.0, -1.0, 0.5]),
            (&[0.0, 0.01, 0.02, 0.5], &[0.0, 90.0, 0.0, 0.0]),
        ];
        for (times, base) in signals {
            for f in [0.4, 1.0, 9.0] {
                for z in [0.0, 0.5, 0.95] {
                    for response in [Displacement, Acceleration] {
                        let unit = peak(times, base, f, z, response);
                        for scale in [1e-300, 1e-180, 1e150, 1e306] {
                            let scaled: Vec<f64> = base.iter().map(|a| a * scale).collect();
                            near(peak(times, &scaled, f, z, response), unit * scale, 1e-12);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn huge_signals_keep_the_peaks_inside_the_step() {
        // The derivatives of this response overflow; the response does not.
        for response in [Displacement, Acceleration] {
            let unit = peak(&[0.0, 1.0], &[1.0; 2], 1.0, 0.5, response);
            for scale in [1e-308, 1e308] {
                near(peak(&[0.0, 1.0], &[scale; 2], 1.0, 0.5, response), unit * scale, 1e-12);
            }
        }
        // `w^2 D`, the pseudo-acceleration.
        let w = 2.0 * PI;
        near(peak(&[0.0, 1.0], &[1e308; 2], 1.0, 0.5, Displacement) * w * w, 1.163_033_534_821_6e308, 1e-12);
        // Without damping the step doubles, and `2.E308` is no number.
        let o = Oscillator::new(1.0, 0.0).unwrap();
        assert!(o.peak(&[0.0, 1.0], &[1e308; 2], Acceleration, None).is_err());
    }

    const OUTPUTS: [Response; 4] = [Displacement, PseudoVelocity, PseudoAcceleration, Acceleration];

    /// The four outputs, against values computed apart with 80 digits.
    fn four(times: &[f64], base: &[f64], frequency: f64, instant: f64, wanted: [f64; 4]) {
        let o = Oscillator::new(frequency, 0.5).unwrap();
        for (response, want) in OUTPUTS.into_iter().zip(wanted) {
            near(o.peak(times, base, response, Some(&[instant])).unwrap(), want, 1e-12);
        }
    }

    #[test]
    fn small_samples_survive_beside_huge_ones() {
        let t = [0.0, 1.0, 2.0];
        let rise = [1e-300, 1e-300, 1e308];
        let half = [2.889_426_029_116_255e-302, 1.815_479_917_232_551e-301, 1.140_699_674_143_517_6e-300];
        four(&t, &rise, 1.0, 0.5, [half[0], half[1], half[2], 1.238_773_765_109_621_7e-300]);
        // On the last time before the huge sample.
        let end = [2.507_248_742_678_794_5e-302, 1.575_350_846_144_389_3e-301, 9.898_221_290_147_356e-301];
        four(&t, &rise, 1.0, 1.0, [end[0], end[1], end[2], 9.526_056_164_142_029e-301]);
        let fall = [1e308, 1e308, 1e-300];
        let half = [2.889_426_029_116_255e306, 1.815_479_917_232_551e307, 1.140_699_674_143_517_6e308];
        four(&t, &fall, 1.0, 0.5, [half[0], half[1], half[2], 1.238_773_765_109_621_7e308]);
        // Over the whole signal, the tiny samples weigh nothing.
        for response in OUTPUTS {
            for (mixed, plain) in [(rise, [0.0, 0.0, 1.0]), (fall, [1.0, 1.0, 0.0])] {
                let want = peak(&t, &plain, 1.0, 0.5, response) * 1e308;
                near(peak(&t, &mixed, 1.0, 0.5, response), want, 1e-13);
            }
        }
    }

    #[test]
    fn a_huge_vibration_decays_onto_a_tiny_signal() {
        // The free vibration is long gone when the tiny samples drive the response.
        let want =
            [2.532_626_446_878_029e-308, 1.591_296_127_959_847_5e-304, 9.998_408_450_569_08e-301, 1e-300];
        four(&[0.0, 1.0, 2.0, 3.0], &[1e308, 0.0, 1e-300, 1e-300], 1000.0, 2.0, want);
        // `exp(-z w t)` alone is no number here; the response is.
        let want = [
            1.903_795_071_816_657_7e-20,
            1.196_189_722_311_933e-19,
            7.515_881_687_829_567e-19,
            8.362_021_331_714_035e-19,
        ];
        four(&[0.0, 1.0], &[1e308; 2], 1.0, 240.0, want);
    }

    #[test]
    fn pseudo_spectra_do_not_need_the_displacement_to_be_a_number() {
        // `D` is under the smallest number at 10^10 Hz, `w^2 D` is not.
        let unit = peak(&[0.0, 1.0], &[1.0; 2], 1e10, 0.5, PseudoAcceleration);
        near(peak(&[0.0, 1.0], &[1e-300; 2], 1e10, 0.5, PseudoAcceleration), unit * 1e-300, 1e-13);
        // `D` is over the largest at 10^-10 Hz, `w D` is not.
        let o = Oscillator::new(1e-10, 0.5).unwrap();
        let t = [0.0, 1e3];
        assert!(o.peak(&t, &[1e308; 2], Displacement, None).is_err());
        let unit = o.peak(&t, &[1.0; 2], PseudoVelocity, None).unwrap();
        near(o.peak(&t, &[1e305; 2], PseudoVelocity, None).unwrap(), unit * 1e305, 1e-13);
    }

    #[test]
    fn a_null_signal_has_a_null_response() {
        for response in OUTPUTS {
            assert_eq!(peak(&[0.0, 1.0, 2.0], &[0.0; 3], 1.0, 0.5, response), 0.0);
        }
    }

    #[test]
    fn scaled_numbers_round_once() {
        for x in [1.0, -1.5, 5e-324, 1.234e-310, f64::MIN_POSITIVE, f64::MAX, -0.1] {
            let s = Scaled::new(x, 0);
            assert!((1.0..2.0).contains(&s.m.abs()));
            assert_eq!(s.at(0), x);
            assert_eq!(Scaled::new(x, 3000).times(1.0).at(3000), x);
        }
        assert_eq!((ldexp(1.5, 5000), ldexp(1.5, -5000)), (f64::INFINITY, 0.0));
        assert_eq!(ldexp(1.5, -1074), 1e-323);
        assert_eq!(Scaled::new(1.0, -3000).plus(Scaled::ZERO).at(-3000), 1.0);
    }

    #[test]
    fn instants_are_exact_and_rest_comes_first() {
        let o = Oscillator::new(1.0, 0.0).unwrap();
        let w = 2.0 * PI;
        let at = |t: &[f64]| o.peak(&[0.0, 2.0], &[1.0, 1.0], Displacement, Some(t)).unwrap();
        near(at(&[0.0, 0.2]), (1.0 - (w * 0.2).cos()) / (w * w), 1e-13);
        near(at(&[1.3]), (1.0 - (w * 1.3).cos()) / (w * w), 1e-12);
        assert_eq!(at(&[-3.0, -1.0]), 0.0);
        // Free from t = 2.3, where `u` and `u'` are those of the step.
        let (u, v) = ((1.0 - (w * 2.3).cos()) / (w * w), (w * 2.3).sin() / w);
        let free = o.peak(&[0.0, 2.3], &[1.0, 1.0], Displacement, Some(&[7.4])).unwrap();
        near(free, (u * (w * 5.1).cos() + v / w * (w * 5.1).sin()).abs(), 1e-11);
    }

    #[test]
    fn senseless_input_is_refused() {
        for (f, z) in [(0.0, 0.1), (-1.0, 0.1), (f64::NAN, 0.1), (f64::INFINITY, 0.1), (1e200, 0.1)]
            .into_iter()
            .chain([-0.1, 1.0, 2.0, f64::NAN].map(|z| (1.0, z)))
        {
            assert!(Oscillator::new(f, z).is_err(), "{f} {z}");
        }
        let o = Oscillator::new(1.0, 0.1).unwrap();
        let ask = |t: &[f64], a: &[f64], at: Option<&[f64]>| o.peak(t, a, Displacement, at).is_err();
        assert!(ask(&[2.0, 1.0, 0.0], &[1.0; 3], None));
        assert!(ask(&[0.0, 1.0, 1.0], &[1.0; 3], None));
        assert!(ask(&[0.0, f64::NAN], &[1.0; 2], None) && ask(&[0.0, f64::INFINITY], &[1.0; 2], None));
        assert!(ask(&[0.0, 1.0], &[1.0, f64::NAN], None));
        assert!(ask(&[0.0], &[1.0], None) && ask(&[], &[], None));
        assert!(ask(&[0.0, 1.0], &[1.0; 2], Some(&[1.0, 0.5])) && ask(&[0.0, 1.0], &[1.0; 2], Some(&[])));
        assert!(!ask(&[0.0, 1.0], &[1e308, -1e308], None));
    }
}
