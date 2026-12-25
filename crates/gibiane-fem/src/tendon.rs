//! Prestressing tendons: tension along a cable with Coulomb friction, wobble
//! and anchorage draw-in, and the forces it exerts on the structure.
//!
//! The cable is a smooth curve sampled by the nodes of a polyline. With `s` the
//! abscissa and `theta(s)` the angle turned from the active end, the tension
//! after stressing is `P0 exp(-K(s))`, `K = mu theta + phi s`. Between two
//! nodes `K` is linear, so every integral of the tension is exact.

use gibiane_core::mesh::{add, cross, dot, norm, scale, sub};
use gibiane_core::{Error, Result};

/// Largest angle between two chords: beyond it the mesh is not a cable.
const SHARPEST: f64 = std::f64::consts::FRAC_PI_2;

/// Friction of a tendon.
#[derive(Clone, Copy, Debug)]
pub struct Friction {
    /// Coulomb coefficient.
    pub mu: f64,
    /// Wobble loss per unit length (`mu k` of the codes).
    pub phi: f64,
}

/// Draw-in of the anchorages after locking.
#[derive(Clone, Copy, Debug)]
pub struct DrawIn {
    pub slip: f64,
    /// `E_p A_p` of the tendon.
    pub rigidity: f64,
}

#[derive(Debug)]
pub struct Stressed {
    /// Tension at each node.
    pub tension: Vec<f64>,
    /// Mean tension of each segment.
    pub mean: Vec<f64>,
    /// Length over which the draw-in of each active end is felt, the first node
    /// first. `None` for an end that is not stressed.
    pub draw_in: [Option<f64>; 2],
}

/// Abscissa and exponent `K` at the nodes, linear between them.
#[derive(Clone)]
struct Exponent {
    s: Vec<f64>,
    k: Vec<f64>,
}

impl Exponent {
    fn length(&self) -> f64 {
        self.s[self.s.len() - 1]
    }

    fn total(&self) -> f64 {
        self.k[self.k.len() - 1]
    }

    fn at(&self, s: f64) -> f64 {
        let i = self.s.partition_point(|x| *x <= s).clamp(1, self.s.len() - 1);
        let w = (s - self.s[i - 1]) / (self.s[i] - self.s[i - 1]);
        self.k[i - 1] + w * (self.k[i] - self.k[i - 1])
    }

    /// From the other end.
    fn reversed(&self) -> Self {
        let (length, total) = (self.length(), self.total());
        Self {
            s: self.s.iter().rev().map(|s| length - s).collect(),
            k: self.k.iter().rev().map(|k| total - k).collect(),
        }
    }

    /// Integrals of `exp(-K)` and of `exp(K)` from 0 to `end`.
    fn integrals(&self, end: f64) -> (f64, f64) {
        let (mut down, mut up) = (0.0, 0.0);
        let mut from = 0.0;
        let nodes = self.s.iter().copied().skip(1).filter(|s| *s < end).chain([end]);
        for to in nodes {
            let (a, b) = (self.at(from), self.at(to));
            down += (to - from) * log_mean((-a).exp(), (-b).exp(), b - a);
            up += (to - from) * log_mean(a.exp(), b.exp(), b - a);
            from = to;
        }
        (down, up)
    }
}

/// Mean of an exponential that goes from `a` to `b`, `turned` being the change
/// of its exponent. From the larger end alone, `(1 - exp(-d)) / d`: exact when
/// the smaller one has underflowed, to zero or to a subnormal of few digits.
fn log_mean(a: f64, b: f64, turned: f64) -> f64 {
    let d = turned.abs();
    a.max(b) * if d == 0.0 { 1.0 } else { -(-d).exp_m1() / d }
}

/// Refuses a polyline that is not a cable: a segment of no length, or two
/// segments at 90 degrees or more.
pub fn check_cable(points: &[[f64; 3]]) -> Result<()> {
    shape(points).map(drop)
}

/// Abscissae and angles turned at the nodes of the curve through `points`.
///
/// The tangent at a node is taken as between the two chords, in proportion of
/// their lengths, and continued at the ends. This is exact for a circle meshed
/// with equal chords, whose arc lengths are recovered from the chords.
fn shape(points: &[[f64; 3]]) -> Result<(Vec<f64>, Vec<f64>)> {
    let chords: Vec<[f64; 3]> = points.windows(2).map(|p| sub(p[1], p[0])).collect();
    let lengths: Vec<f64> = chords.iter().map(|c| norm(*c)).collect();
    if lengths.iter().any(|l| !(l.is_finite() && *l > 0.0)) {
        return Err(Error::value("cable : segment de longueur nulle"));
    }
    let mut turns = Vec::with_capacity(chords.len() - 1);
    for c in chords.windows(2) {
        let angle = norm(cross(c[0], c[1])).atan2(dot(c[0], c[1]));
        if angle >= SHARPEST {
            return Err(Error::value("cable : angle de 90 degres ou plus entre deux segments"));
        }
        turns.push(angle);
    }
    // Angle at each node: the turns before it, and its share of its own.
    let share = |i: usize| lengths[i] / (lengths[i] + lengths[i + 1]);
    let mut theta = vec![0.0; points.len()];
    if let Some(&first) = turns.first() {
        let mut turned = first * share(0);
        for (i, turn) in turns.iter().enumerate() {
            theta[i + 1] = turned + turn * share(i);
            turned += turn;
        }
        let last = turns.len() - 1;
        theta[points.len() - 1] = turned + turns[last] * (1.0 - share(last));
    }
    let mut s = vec![0.0];
    for (i, chord) in lengths.iter().enumerate() {
        let half = 0.5 * (theta[i + 1] - theta[i]).abs();
        let arc = if half > 1e-8 { chord * half / half.sin() } else { *chord };
        s.push(s[i] + arc);
    }
    Ok((s, theta))
}

/// One active end: `T = lambda / T0(s)` before `reach`, `T0(s)` beyond.
struct Anchor {
    lambda: f64,
    reach: f64,
}

/// Draw-in of the end at `s = 0` of a profile that it governs up to `region`.
fn draw_in(e: &Exponent, p0: f64, d: DrawIn, region: f64, two_ends: bool) -> Result<Anchor> {
    if d.slip == 0.0 || p0 == 0.0 {
        return Ok(Anchor { lambda: p0 * p0, reach: 0.0 });
    }
    let wanted = d.slip * d.rigidity;
    let tension = |s: f64| p0 * (-e.at(s)).exp();
    // Elongation lost when the friction is reversed up to `x`.
    let lost = |x: f64| {
        let (down, up) = e.integrals(x);
        let left = tension(x).powi(2);
        // Nothing is left to reverse, however large `up` is: not `0 * inf`.
        p0 * down - if left == 0.0 { 0.0 } else { left * up / p0 }
    };
    let (down, up) = e.integrals(region);
    // What is left of the elongation; within rounding of none, none is left.
    // Judged before `lost`, which reaches all of `p0 * down` as soon as the far
    // tension underflows, and so cannot tell a draw-in that takes it all.
    let kept = p0 * down - wanted;
    let exhausted = kept <= 1e-12 * wanted;
    let anchor = if !exhausted && lost(region) >= wanted {
        let (mut low, mut high) = (0.0, region);
        for _ in 0..200 {
            let middle = 0.5 * (low + high);
            if middle <= low || middle >= high {
                break;
            }
            *(if lost(middle) < wanted { &mut low } else { &mut high }) = middle;
        }
        Anchor { lambda: tension(high).powi(2), reach: high }
    } else if two_ends {
        return Err(Error::unsupported(
            "PRECONT : recul d'ancrage qui depasse la zone de son ancrage (deux ancrages actifs)",
        ));
    } else {
        Anchor { lambda: kept / (up / p0), reach: region }
    };
    // Nor may the profile left after locking vanish.
    if exhausted || anchor.lambda.is_nan() || anchor.lambda <= 0.0 {
        return Err(Error::value("PRECONT : le recul d'ancrage atteint ou depasse l'allongement du cable"));
    }
    Ok(anchor)
}

/// Tension of the cable through `points`, stressed to `p0` from the first node,
/// the last one or both (`active`).
pub fn stress_tendon(
    points: &[[f64; 3]],
    p0: f64,
    friction: Friction,
    active: [bool; 2],
    draw: Option<DrawIn>,
) -> Result<Stressed> {
    let finite = |x: f64| x.is_finite() && x >= 0.0;
    if !finite(p0) {
        return Err(Error::value("PRECONT : la tension TENS doit etre positive ou nulle"));
    }
    if !(finite(friction.mu) && finite(friction.phi)) {
        return Err(Error::value("PRECONT : FROT et PHI doivent etre positifs ou nuls"));
    }
    if let Some(d) = draw {
        if !finite(d.slip) {
            return Err(Error::value("PRECONT : le recul RECU doit etre positif ou nul"));
        }
        if d.slip > 0.0 && !(d.rigidity.is_finite() && d.rigidity > 0.0) {
            return Err(Error::value("PRECONT : YOUN et SECT doivent etre strictement positifs avec RECU"));
        }
    }
    if points.len() < 2 || active == [false; 2] {
        return Err(Error::value("PRECONT : il faut un cable et au moins un ancrage actif"));
    }
    let (s, theta) = shape(points)?;
    let k: Vec<f64> = s.iter().zip(&theta).map(|(s, t)| friction.mu * t + friction.phi * s).collect();
    if k.iter().any(|k| !k.is_finite()) {
        return Err(Error::value("PRECONT : FROT ou PHI trop grand, l'exposant du frottement depasse f64"));
    }
    let forward = Exponent { s, k };
    let backward = forward.reversed();
    let length = forward.length();
    // Where the two stressing profiles meet.
    let meet = match active {
        [true, false] => length,
        [false, true] => 0.0,
        _ if forward.total() == 0.0 => 0.5 * length,
        _ => {
            let half = 0.5 * forward.total();
            let i = forward.k.partition_point(|k| *k < half).clamp(1, forward.k.len() - 1);
            let w = (half - forward.k[i - 1]) / (forward.k[i] - forward.k[i - 1]);
            forward.s[i - 1] + w * (forward.s[i] - forward.s[i - 1])
        }
    };
    let two = active == [true; 2];
    let anchor = |end: usize, e: &Exponent, region: f64| {
        let d = draw.unwrap_or(DrawIn { slip: 0.0, rigidity: 0.0 });
        active[end].then(|| draw_in(e, p0, d, region, two)).transpose()
    };
    let ends = [anchor(0, &forward, meet)?, anchor(1, &backward, length - meet)?];
    // Tension at `x`, on the side of the meeting point where `first` says.
    let tension = |x: f64, first: bool| {
        let (end, e, x) = if first { (0, &forward, x) } else { (1, &backward, length - x) };
        let Some(a) = &ends[end] else { return 0.0 };
        let plain = p0 * (-e.at(x)).exp();
        // An unstressed cable has no tension to reverse: not `0 / 0`.
        if x <= a.reach && plain > 0.0 { a.lambda / plain } else { plain }
    };
    let mut cuts = forward.s.clone();
    cuts.push(meet);
    cuts.extend(ends[0].iter().map(|a| a.reach));
    cuts.extend(ends[1].iter().map(|a| length - a.reach));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut total = vec![0.0; points.len() - 1];
    for piece in cuts.windows(2) {
        let (a, b) = (piece[0], piece[1]);
        let first = 0.5 * (a + b) < meet;
        let (ta, tb) = (tension(a, first), tension(b, first));
        // At a `reach` both laws agree, so the ends of a piece are unambiguous.
        let mean = if p0 == 0.0 { 0.0 } else { log_mean(ta, tb, forward.at(b) - forward.at(a)) };
        let i = forward.s.partition_point(|s| *s <= a).clamp(1, total.len()) - 1;
        total[i] += (b - a) * mean;
    }
    let mean = total.iter().zip(forward.s.windows(2)).map(|(t, s)| t / (s[1] - s[0])).collect();
    let tension = forward.s.iter().map(|&s| tension(s, if two { s <= meet } else { active[0] })).collect();
    let draw_in = [0, 1].map(|i| ends[i].as_ref().map(|a| a.reach));
    Ok(Stressed { tension, mean, draw_in })
}

/// Forces that the stretched cable exerts on its nodes: each segment pulls its
/// two ends towards each other. Their resultant and moment are zero.
pub fn tendon_forces(points: &[[f64; 3]], mean: &[f64]) -> Vec<[f64; 3]> {
    let mut out = vec![[0.0; 3]; points.len()];
    for (i, &t) in mean.iter().enumerate() {
        let chord = sub(points[i + 1], points[i]);
        let pull = scale(chord, t / norm(chord));
        out[i] = add(out[i], pull);
        out[i + 1] = sub(out[i + 1], pull);
    }
    out
}

/// Share of a force at `x` given to the two ends of a segment, with the moment
/// that the rigid arm to each end carries.
pub fn transfer(x: [f64; 3], force: [f64; 3], ends: [[f64; 3]; 2]) -> [([f64; 3], [f64; 3]); 2] {
    let along = sub(ends[1], ends[0]);
    let at = (dot(sub(x, ends[0]), along) / dot(along, along)).clamp(0.0, 1.0);
    [(1.0 - at, ends[0]), (at, ends[1])].map(|(w, end)| {
        let part = scale(force, w);
        (part, cross(sub(x, end), part))
    })
}

/// Distance from `x` to the segment.
pub fn distance(x: [f64; 3], ends: [[f64; 3]; 2]) -> f64 {
    let along = sub(ends[1], ends[0]);
    let at = (dot(sub(x, ends[0]), along) / dot(along, along)).clamp(0.0, 1.0);
    norm(sub(x, add(ends[0], scale(along, at))))
}

#[cfg(test)]
mod tests {
    use super::*;

    const NONE: Friction = Friction { mu: 0.0, phi: 0.0 };

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-10 * b.abs().max(1.0), "got {a}, expected {b}");
    }

    /// Unequal chords along the X axis, from 0 to 10.
    fn straight() -> Vec<[f64; 3]> {
        [0.0, 1.0, 2.5, 3.0, 7.0, 10.0].map(|x| [x, 0.0, 0.0]).to_vec()
    }

    #[test]
    fn a_circle_has_its_angle_and_arc_length() {
        let points: Vec<[f64; 3]> = (0..=7)
            .map(|i| {
                let a = 0.2 * f64::from(i);
                [3.0 * a.cos(), 0.0, 3.0 * a.sin()]
            })
            .collect();
        let (s, theta) = shape(&points).unwrap();
        for i in 0..=7 {
            close(theta[i], 0.2 * i as f64);
            close(s[i], 0.6 * i as f64);
        }
    }

    #[test]
    fn segment_means_integrate_the_exponential() {
        let phi = 0.07;
        let got = stress_tendon(&straight(), 500.0, Friction { mu: 0.3, phi }, [true, false], None).unwrap();
        let total: f64 =
            got.mean.iter().zip(straight().windows(2)).map(|(t, p)| t * (p[1][0] - p[0][0])).sum();
        close(total, 500.0 * (1.0 - (-phi * 10.0).exp()) / phi);
        close(got.tension[5], 500.0 * (-phi * 10.0).exp());
        // Stressed from the last node, the same profile is mirrored.
        let back = stress_tendon(&straight(), 500.0, Friction { mu: 0.0, phi }, [false, true], None).unwrap();
        close(back.tension[0], got.tension[5]);
        close(back.tension[5], 500.0);
    }

    #[test]
    fn draw_in_beyond_the_cable_lowers_the_whole_of_it() {
        let draw = |slip| Some(DrawIn { slip, rigidity: 2e5 });
        // Without friction the loss is uniform: g E A / L.
        let got = stress_tendon(&straight(), 500.0, NONE, [true, false], draw(0.002)).unwrap();
        got.tension.iter().for_each(|t| close(*t, 500.0 - 40.0));
        assert_eq!(got.draw_in, [Some(10.0), None]);
        // With little friction, the elongation lost is still g.
        let f = Friction { mu: 0.0, phi: 1e-3 };
        let before = stress_tendon(&straight(), 500.0, f, [true, false], None).unwrap();
        let after = stress_tendon(&straight(), 500.0, f, [true, false], draw(0.01)).unwrap();
        let lost: f64 = before
            .mean
            .iter()
            .zip(&after.mean)
            .zip(straight().windows(2))
            .map(|((a, b), p)| (a - b) * (p[1][0] - p[0][0]))
            .sum();
        close(lost, 0.01 * 2e5);
        assert!(stress_tendon(&straight(), 500.0, NONE, [true, false], draw(1.0)).is_err());
        assert!(stress_tendon(&straight(), 500.0, NONE, [true, true], draw(0.001)).is_err());
    }

    /// Under a wobble of 512 every far tension underflows. The elongation is
    /// still `F0 / phi`, and a draw-in that takes all of it is refused.
    #[test]
    fn draw_in_that_takes_all_the_elongation_under_strong_friction() {
        let f = Friction { mu: 0.0, phi: 512.0 };
        let stressed = |slip| {
            let draw = Some(DrawIn { slip, rigidity: 2e8 });
            stress_tendon(&straight(), 1e6, f, [true, false], draw)
        };
        for slip in [9.765625e-6, 9.765626e-6, 1e-5] {
            let e = stressed(slip).unwrap_err();
            assert!(e.message.contains("atteint ou depasse l'allongement"), "{slip}: {e}");
        }
        // `F0 (1 - sqrt(g E A phi / F0))^2` is left at the anchorage.
        for slip in [5e-6, 9.7656e-6] {
            let got = stressed(slip).unwrap();
            let want = 1e6 * (1.0 - (slip * 2e8 * 512.0 / 1e6).sqrt()).powi(2);
            assert!((got.tension[0] / want - 1.0).abs() < 1e-6, "{slip}: {}", got.tension[0]);
            // The elongation left, all of it in the first metre.
            close(got.mean[0], 1e6 / 512.0 - slip * 2e8);
        }
    }

    /// `exp(-744)` is a subnormal of one digit or two: the mean must not read
    /// the change of exponent from it.
    #[test]
    fn a_mean_down_to_a_subnormal_end() {
        close(log_mean(1.0, (-744.0f64).exp(), 744.0) * 744.0, 1.0);
        close(log_mean((-744.0f64).exp(), 1.0, -744.0) * 744.0, 1.0);
    }

    #[test]
    fn draw_in_at_both_ends_of_a_long_cable() {
        let points: Vec<[f64; 3]> = (0..=80).map(|i| [0.5 * f64::from(i), 0.0, 0.0]).collect();
        let f = Friction { mu: 0.0, phi: 0.02 };
        let draw = Some(DrawIn { slip: 0.001, rigidity: 1e6 });
        let got = stress_tendon(&points, 1000.0, f, [true, true], draw).unwrap();
        let [Some(a), Some(b)] = got.draw_in else { panic!() };
        close(a, b);
        // P0 (1 - exp(-phi lp))^2 / phi = g E A
        close(1000.0 * (1.0 - (-0.02 * a).exp()).powi(2) / 0.02, 1000.0);
        close(got.tension[0], 1000.0 * (-2.0 * 0.02 * a).exp());
        close(got.tension[80], got.tension[0]);
        close(got.tension[40], 1000.0 * (-0.02f64 * 20.0).exp());
    }

    #[test]
    fn forces_and_their_transfer_are_self_equilibrated() {
        let points: Vec<[f64; 3]> =
            (0..=10).map(|i| f64::from(i) * 0.1).map(|a| [a.cos(), a.sin(), 0.3 * a]).collect();
        let got = stress_tendon(&points, 1.0, Friction { mu: 0.3, phi: 0.1 }, [true, false], None).unwrap();
        let forces = tendon_forces(&points, &got.mean);
        let (mut sum, mut moment) = ([0.0; 3], [0.0; 3]);
        let (mut kept, mut turned) = ([0.0; 3], [0.0; 3]);
        let ends = [[0.0, 0.0, -1.0], [1.0, 2.0, 1.0]];
        for (x, f) in points.iter().zip(&forces) {
            (sum, moment) = (add(sum, *f), add(moment, cross(*x, *f)));
            for (end, (part, arm)) in ends.iter().zip(transfer(*x, *f, ends)) {
                kept = add(kept, part);
                turned = add(turned, add(cross(*end, part), arm));
            }
        }
        for v in [sum, moment, kept, turned] {
            v.iter().for_each(|v| assert!(v.abs() < 1e-12, "{v}"));
        }
    }
}
