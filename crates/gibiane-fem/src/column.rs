//! Vertically propagating waves in a layered soil column over a half-space made
//! of its deepest layer, from the motion known at one point.
//!
//! The depth `d` points down and `S = M u_d` is the traction the ground below a
//! cut exerts on the ground above. With `exp(i w t)`, Rayleigh damping
//! `C = a M + b K` turns each layer into
//!
//! ```text
//! k^2 = w^2 rho (1 - i a / w) / (M (1 + i b w)),   Z = M (1 + i b w) k / w
//! v(d + y) =     v cos(ky) + i S sin(ky) / Z
//! S(d + y) = i Z v sin(ky) +   S cos(ky)
//! ```
//!
//! and `S = 0` at the surface. The motion of an outcrop is twice the upward wave,
//! `v + S / Z`. These are the equations of a finite element model damped by
//! `AMOR a M b K`, before discretisation.

use gibiane_core::{Error, Result};
use std::f64::consts::PI;
use std::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Complex {
    re: f64,
    im: f64,
}

const fn c(re: f64, im: f64) -> Complex {
    Complex { re, im }
}

impl Complex {
    fn norm(self) -> f64 {
        self.re.hypot(self.im)
    }

    fn inverse(self) -> Self {
        let n = self.norm();
        c(self.re / n / n, -self.im / n / n)
    }

    /// Principal root.
    fn sqrt(self) -> Self {
        let (r, angle) = (self.norm().sqrt(), self.im.atan2(self.re) / 2.0);
        c(r * angle.cos(), r * angle.sin())
    }

    fn cos(self) -> Self {
        c(self.re.cos() * self.im.cosh(), -self.re.sin() * self.im.sinh())
    }

    fn sin(self) -> Self {
        c(self.re.sin() * self.im.cosh(), self.re.cos() * self.im.sinh())
    }

    fn times(self, k: f64) -> Self {
        c(self.re * k, self.im * k)
    }

    /// `i z`
    fn turned(self) -> Self {
        c(-self.im, self.re)
    }
}

impl Add for Complex {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        c(self.re + o.re, self.im + o.im)
    }
}

impl Sub for Complex {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        c(self.re - o.re, self.im - o.im)
    }
}

impl Mul for Complex {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        c(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}

impl Neg for Complex {
    type Output = Self;
    fn neg(self) -> Self {
        c(-self.re, -self.im)
    }
}

/// In-place transform of a power of two of values, `sum x exp(sign 2 i pi j k / n)`
/// without scaling.
fn fft(x: &mut [Complex], sign: f64) {
    let n = x.len();
    debug_assert!(n.is_power_of_two());
    let bits = n.trailing_zeros();
    for i in 1..n {
        let j = i.reverse_bits() >> (usize::BITS - bits);
        if i < j {
            x.swap(i, j);
        }
    }
    let mut half = 1;
    while half < n {
        let step = sign * PI / half as f64;
        let turns: Vec<Complex> =
            (0..half).map(|j| c((step * j as f64).cos(), (step * j as f64).sin())).collect();
        for block in x.chunks_exact_mut(2 * half) {
            let (low, high) = block.split_at_mut(half);
            for ((a, b), &t) in low.iter_mut().zip(high).zip(&turns) {
                let moved = *b * t;
                (*a, *b) = (*a + moved, *a - moved);
            }
        }
        half *= 2;
    }
}

/// Coefficients `a` and `b` of `C = a M + b K` that give the damping ratio at both
/// frequencies.
pub fn rayleigh(ratio: f64, f1: f64, f2: f64) -> (f64, f64) {
    (4.0 * PI * ratio * f1 * f2 / (f1 + f2), ratio / (PI * (f1 + f2)))
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Layer {
    pub thickness: f64,
    pub density: f64,
    /// Shear modulus for SV waves, `lambda + 2 mu` for P waves.
    pub modulus: f64,
    /// `a` and `b` of `C = a M + b K`.
    pub damping: (f64, f64),
}

impl Layer {
    pub fn speed(&self) -> f64 {
        (self.modulus / self.density).sqrt()
    }

    /// Wave number and impedance.
    fn wave(&self, w: f64) -> (Complex, Complex) {
        let (a, b) = self.damping;
        let stiff = c(self.modulus, self.modulus * b * w);
        let k = (c(self.density, -self.density * a / w) * stiff.inverse()).sqrt().times(w);
        (k, (stiff * k).times(1.0 / w))
    }
}

/// Where the given motion was recorded.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Control {
    Surface,
    /// Inside the ground.
    Inside(Place),
    /// At the surface of the half-space, without the column.
    Outcrop,
}

/// A layer, from 0 at the surface, and the depth under its top.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Place {
    pub layer: usize,
    pub below: f64,
}

/// Weights of the quantities of one place in a history.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Share {
    pub acceleration: f64,
    pub velocity: f64,
    pub traction: f64,
    /// `du / dd`: distortion or axial strain.
    pub strain: f64,
}

/// Velocity and traction at the top of a layer, and its wave.
#[derive(Clone, Copy, Debug)]
struct Top {
    v: Complex,
    s: Complex,
    k: Complex,
    z: Complex,
}

impl Top {
    fn below(&self, y: f64) -> (Complex, Complex) {
        let phase = self.k.times(y);
        let (cos, sin) = (phase.cos(), phase.sin().turned());
        (self.v * cos + self.s * sin * self.z.inverse(), self.z * self.v * sin + self.s * cos)
    }
}

/// Motion of the whole column over the times of the given signal.
#[derive(Debug)]
pub struct Motion {
    layers: Vec<Layer>,
    samples: usize,
    /// Length of the periodic signal behind the spectra.
    length: usize,
    dt: f64,
    /// For each frequency from the first after 0, the tops of the layers.
    tops: Vec<Vec<Top>>,
    /// Uniform velocity that puts the ground at rest at the first time.
    drift: f64,
}

/// Gain from the control point to the base above which rounding and noise of the
/// input take over.
const GAIN: f64 = 1e8;
const LONGEST: usize = 1 << 20;

/// Motion of the column whose control point has the accelerations `given` every
/// `dt`, without its frequencies above `cutoff`.
pub fn deconvolve(layers: &[Layer], given: &[f64], dt: f64, cutoff: f64, control: Control) -> Result<Motion> {
    let ready = !layers.is_empty()
        && given.len() > 1
        && dt > 0.0
        && cutoff > 0.0
        && given.iter().all(|a| a.is_finite())
        && layers.iter().all(|l| {
            [l.thickness, l.density, l.modulus, l.speed()].iter().all(|v| *v > 0.0 && v.is_finite())
                && [l.damping.0, l.damping.1].iter().all(|v| *v >= 0.0 && v.is_finite())
        });
    if !ready {
        return Err(Error::value("deconvolution : colonne ou signal invalide"));
    }
    let travel: f64 = layers.iter().map(|l| l.thickness / l.speed()).sum();
    // The waves of the added pulse stay in the last three quarters of the tail.
    let tail = (8.0 * travel / dt).max(given.len() as f64);
    if tail > LONGEST as f64 {
        return Err(Error::value(
            "deconvolution : signal trop long, ou trop fin devant le temps de parcours",
        ));
    }
    let mut length = (given.len() + tail as usize).next_power_of_two();
    loop {
        let (motion, rest) = over(layers, given, dt, cutoff, control, length)?;
        // A surface motion has only finite echoes in depth; from another point the
        // free vibrations of the column must have died out.
        if control == Control::Surface || motion.settled(rest) {
            return Ok(motion);
        }
        length *= 2;
        if length > LONGEST {
            return Err(Error::value(
                "deconvolution : la colonne resonne sans s'amortir pour un signal de controle en profondeur ; \
                 augmenter AMORTISSEMENT",
            ));
        }
    }
}

/// `given` followed by zeros and by a smooth pulse that brings the velocity back
/// to zero, so that the signal can repeat itself. Long after the times asked, the
/// pulse does not reach them.
fn closed(given: &[f64], length: usize) -> Vec<Complex> {
    let mut x: Vec<Complex> = given.iter().map(|&a| c(a, 0.0)).collect();
    x.resize(length, Complex::default());
    let tail = length - given.len();
    let (from, count) = (given.len() + tail / 4, tail / 2);
    let shape = |i: usize| (PI * (i as f64 + 0.5) / count as f64).sin().powi(4);
    let area: f64 = (0..count).map(shape).sum();
    let sum: f64 = given.iter().sum();
    (0..count).for_each(|i| x[from + i].re -= sum * shape(i) / area);
    x
}

fn over(
    layers: &[Layer],
    given: &[f64],
    dt: f64,
    cutoff: f64,
    control: Control,
    length: usize,
) -> Result<(Motion, f64)> {
    let mut spectrum = closed(given, length);
    fft(&mut spectrum, -1.0);
    // A real signal is twice the real part of its positive frequencies, but the last
    // one, where a sample out of two changes sign, is its own conjugate.
    spectrum[length / 2] = spectrum[length / 2].times(0.5);
    let step = 2.0 * PI / (length as f64 * dt);
    // The cutoff itself is kept, whatever the rounding of the product.
    let kept = ((cutoff * length as f64 * dt * (1.0 + 1e-12)).floor() as usize).min(length / 2);
    let mut tops = Vec::with_capacity(kept);
    let mut start = 0.0;
    for (i, a) in spectrum.iter().enumerate().skip(1).take(kept) {
        let w = step * i as f64;
        let v = -a.times(1.0 / w).turned();
        let (mut column, base) = climb_down(layers, w);
        let controlled = match control {
            Control::Surface => c(1.0, 0.0),
            Control::Inside(p) => column[p.layer].below(p.below).0,
            Control::Outcrop => base.0 + base.1 * column[layers.len() - 1].z.inverse(),
        };
        let inverse = controlled.inverse();
        if !(inverse.norm() <= GAIN && (base.0 * inverse).norm() <= GAIN) {
            return Err(Error::value(format!(
                "deconvolution : amplification trop forte a {:.4} Hz ; reduire FC ou AMORTISSEMENT",
                w / (2.0 * PI)
            )));
        }
        for top in &mut column {
            (top.v, top.s) = (top.v * inverse * v, top.s * inverse * v);
        }
        tops.push(column);
        start += 2.0 * v.re;
    }
    let drift = -start / length as f64;
    // The signal itself without the frequencies cut: what is left at the end.
    spectrum.truncate(kept + 1);
    spectrum.resize(length, Complex::default());
    fft(&mut spectrum, 1.0);
    let motion = Motion { layers: layers.to_vec(), samples: given.len(), length, dt, tops, drift };
    let rest = spectrum[motion.end()..].iter().fold(0.0, |m: f64, v| m.max(2.0 * v.re.abs() / length as f64));
    Ok((motion, rest))
}

/// State at the top of each layer, then at the base, for a unit velocity of the
/// surface.
fn climb_down(layers: &[Layer], w: f64) -> (Vec<Top>, (Complex, Complex)) {
    let mut state = (c(1.0, 0.0), Complex::default());
    let column = layers
        .iter()
        .map(|l| {
            let (k, z) = l.wave(w);
            let top = Top { v: state.0, s: state.1, k, z };
            state = top.below(l.thickness);
            top
        })
        .collect();
    (column, state)
}

impl Motion {
    /// Sum of the shares of some places, at the times of the given signal.
    pub fn history(&self, shares: &[(Place, Share)]) -> Vec<f64> {
        let mut out = self.periodic(shares);
        out.truncate(self.samples);
        out
    }

    fn periodic(&self, shares: &[(Place, Share)]) -> Vec<f64> {
        let mut x = vec![Complex::default(); self.length];
        let step = 2.0 * PI / (self.length as f64 * self.dt);
        for (i, column) in (1..).zip(&self.tops) {
            let w = step * i as f64;
            for (place, share) in shares {
                let (layer, top) = (&self.layers[place.layer], &column[place.layer]);
                let (v, s) = top.below(place.below);
                x[i] = x[i] + v.turned().times(w * share.acceleration) + v.times(share.velocity);
                x[i] = x[i] + s.times(share.traction);
                if share.strain != 0.0 {
                    let stiff = c(layer.modulus, layer.modulus * layer.damping.1 * w);
                    x[i] = x[i] + (s * stiff.inverse()).times(share.strain);
                }
            }
        }
        fft(&mut x, 1.0);
        // A uniform velocity only meets the damping of the masses.
        let mut constant = 0.0;
        for (place, share) in shares {
            let drag = |l: &Layer, y: f64| l.density * l.damping.0 * y;
            let above: f64 = self.layers[..place.layer].iter().map(|l| drag(l, l.thickness)).sum();
            let layer = &self.layers[place.layer];
            let traction = self.drift * (above + drag(layer, place.below));
            constant +=
                self.drift * share.velocity + traction * (share.traction + share.strain / layer.modulus);
        }
        x.iter().map(|v| 2.0 * v.re / self.length as f64 + constant).collect()
    }

    /// Where the last eighth of the added tail starts.
    fn end(&self) -> usize {
        self.length - (self.length - self.samples) / 8
    }

    /// Whether the surface is still by the end of the period, as far as the
    /// signal, which leaves `rest` there, is.
    fn settled(&self, rest: f64) -> bool {
        let surface = self
            .periodic(&[(Place { layer: 0, below: 0.0 }, Share { acceleration: 1.0, ..Share::default() })]);
        let largest = |x: &[f64]| x.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
        largest(&surface[self.end()..]) <= 1e-6 * largest(&surface) + 10.0 * rest
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SURFACE: Place = Place { layer: 0, below: 0.0 };
    const ACCELERATION: Share = Share { acceleration: 1.0, velocity: 0.0, traction: 0.0, strain: 0.0 };

    fn layer(thickness: f64, density: f64, speed: f64, damping: (f64, f64)) -> Layer {
        Layer { thickness, density, modulus: density * speed * speed, damping }
    }

    /// Ricker wavelet, which has a null integral.
    fn ricker(t: f64) -> f64 {
        let x = (PI * 3.0 * (t - 2.0)).powi(2);
        (1.0 - 2.0 * x) * (-x).exp()
    }

    fn sampled(n: usize, dt: f64) -> Vec<f64> {
        (0..n).map(|i| ricker(i as f64 * dt)).collect()
    }

    fn close(got: &[f64], want: impl Fn(f64) -> f64, dt: f64, tolerance: f64) {
        for (i, g) in got.iter().enumerate() {
            let w = want(i as f64 * dt);
            assert!((g - w).abs() <= tolerance, "t = {}: {g} for {w}", i as f64 * dt);
        }
    }

    #[test]
    fn undamped_ground_carries_half_waves_up_and_down() {
        let dt = 0.01;
        let column = [layer(12.0, 2000.0, 200.0, (0.0, 0.0)), layer(18.0, 2000.0, 200.0, (0.0, 0.0))];
        let m = deconvolve(&column, &sampled(401, dt), dt, 50.0, Control::Surface).unwrap();
        for (place, depth) in
            [(SURFACE, 0.0), (Place { layer: 0, below: 5.0 }, 5.0), (Place { layer: 1, below: 18.0 }, 30.0)]
        {
            let lag = depth / 200.0;
            let want = |t: f64| 0.5 * (ricker(t - lag) + ricker(t + lag));
            close(&m.history(&[(place, ACCELERATION)]), want, dt, 1e-9);
        }
    }

    #[test]
    fn a_step_of_velocity_leaves_the_drag_of_the_masses() {
        // A half-sine pulse has a net velocity; long after it the ground moves in
        // one block and `S = rho a H v`.
        let dt = 0.01;
        let given: Vec<f64> = (0..1001)
            .map(|i| i as f64 * dt)
            .map(|t| if (1.0..2.0).contains(&t) { (PI * (t - 1.0)).sin().powi(4) } else { 0.0 })
            .collect();
        let column = [layer(10.0, 2000.0, 250.0, (0.5, 0.0))];
        let m = deconvolve(&column, &given, dt, 50.0, Control::Surface).unwrap();
        let base = Place { layer: 0, below: 10.0 };
        let v = m.history(&[(base, Share { velocity: 1.0, ..Share::default() })]);
        let s = m.history(&[(base, Share { traction: 1.0, ..Share::default() })]);
        // The block is not quite one: the drag shears it, which moves nothing any more.
        assert!((v[1000] - 0.375).abs() < 1e-7 && v[0].abs() < 1e-7, "{} {}", v[0], v[1000]);
        assert!((s[1000] - 2000.0 * 0.5 * 10.0 * 0.375).abs() < 1e-3, "{}", s[1000]);
    }

    #[test]
    fn every_control_point_gives_the_same_ground() {
        let dt = 0.01;
        let damping = rayleigh(0.05, 1.0, 10.0);
        let column = [layer(8.0, 1800.0, 150.0, damping), layer(15.0, 2200.0, 400.0, damping)];
        let given = sampled(401, dt);
        let from_top = deconvolve(&column, &given, dt, 20.0, Control::Surface).unwrap();
        let inside = Place { layer: 1, below: 6.0 };
        let base = Place { layer: 1, below: 15.0 };
        let at_depth = from_top.history(&[(inside, ACCELERATION)]);
        let again = deconvolve(&column, &at_depth, dt, 20.0, Control::Inside(inside)).unwrap();
        close(&again.history(&[(SURFACE, ACCELERATION)]), ricker, dt, 2e-4);
        // `v + S / Z` in time needs a real impedance: no damping there.
        let still = column.map(|l| Layer { damping: (0.0, 0.0), ..l });
        let from_top = deconvolve(&still, &given, dt, 20.0, Control::Surface).unwrap();
        let z = still[1].density * still[1].speed();
        let velocity = Share { velocity: 1.0, traction: 1.0 / z, ..Share::default() };
        let v = from_top.history(&[(base, velocity)]);
        let outcrop: Vec<f64> =
            (0..v.len()).map(|i| (v[(i + 1).min(v.len() - 1)] - v[i.max(1) - 1]) / (2.0 * dt)).collect();
        let again = deconvolve(&still, &outcrop, dt, 20.0, Control::Outcrop).unwrap();
        close(&again.history(&[(SURFACE, ACCELERATION)]), ricker, dt, 0.05);
    }

    #[test]
    fn the_last_frequency_is_kept_up_to_the_cutoff() {
        let dt = 0.01;
        let given: Vec<f64> = (0..601)
            .map(|i| if (100..600).contains(&i) { if i % 2 == 0 { 1.0 } else { -1.0 } } else { 0.0 })
            .collect();
        // Delays of whole steps: the half waves fall on the samples.
        let column = [layer(20.0, 2000.0, 200.0, (0.0, 0.0))];
        for cutoff in [50.0, 80.0] {
            let m = deconvolve(&column, &given, dt, cutoff, Control::Surface).unwrap();
            close(&m.history(&[(SURFACE, ACCELERATION)]), |t| given[(t / dt).round() as usize], dt, 1e-10);
            let base = m.history(&[(Place { layer: 0, below: 20.0 }, ACCELERATION)]);
            for i in 10..given.len() - 10 {
                let want = 0.5 * (given[i - 10] + given[i + 10]);
                assert!((base[i] - want).abs() < 1e-10, "{i}: {} for {want}", base[i]);
            }
        }
        // Just under it, the last frequency goes.
        let m = deconvolve(&column, &given, dt, 49.999, Control::Surface).unwrap();
        let surface = m.history(&[(SURFACE, ACCELERATION)]);
        assert!(surface.iter().zip(&given).any(|(a, b)| (a - b).abs() > 0.1));
    }

    #[test]
    fn unusable_speeds_and_dampings_are_refused() {
        let given = sampled(401, 0.01);
        let ground =
            |density: f64, modulus: f64, damping| Layer { thickness: 10.0, density, modulus, damping };
        for l in [
            ground(1e-10, 1e308, (0.0, 0.0)),
            ground(2000.0, 1e8, (f64::INFINITY, 0.0)),
            ground(2000.0, 1e8, (0.0, f64::NAN)),
        ] {
            assert!(deconvolve(&[l], &given, 0.01, 50.0, Control::Surface).is_err());
        }
    }

    #[test]
    fn hopeless_columns_are_refused() {
        let given = sampled(401, 0.01);
        let still = [layer(10.0, 2000.0, 200.0, (0.0, 0.0))];
        let control = Control::Inside(Place { layer: 0, below: 10.0 });
        assert!(deconvolve(&still, &given, 0.01, 50.0, control).is_err());
        let thick = [layer(500.0, 2000.0, 100.0, rayleigh(0.2, 1.0, 10.0))];
        assert!(deconvolve(&thick, &given, 0.01, 50.0, Control::Surface).is_err());
        assert!(deconvolve(&still, &given, 0.0, 50.0, Control::Surface).is_err());
    }
}
