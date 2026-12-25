//! Does a curved surface cross the axis between its nodes, seen in its meridian half plane?

use gibiane_core::{ElemKind, Exact};

/// Whether a TRI6 or QUA8 has a point across the axis, or one inside a side or inside
/// the element that touches it. `radii` are the distances of its nodes from the axis,
/// signed: none is negative, and the middle of a side is on the axis just when both its
/// ends are.
pub(crate) fn crosses_axis(kind: ElemKind, radii: &[f64]) -> bool {
    if radii.iter().any(|r| !r.is_finite()) {
        return true;
    }
    let r: Vec<Exact> = radii.iter().map(|&r| r.into()).collect();
    let n = r.len();
    (0..n).step_by(2).any(|i| side_crosses(&r[i], &r[i + 1], &r[(i + 2) % n]))
        || match kind {
            ElemKind::Tri6 => triangle_crosses(&r),
            _ => quadrangle_crosses(radii),
        }
}

fn four(x: &Exact) -> Exact {
    x.clone().shifted(2)
}

fn three(x: &Exact) -> Exact {
    x.clone().shifted(1) + x
}

fn positive(x: &Exact) -> bool {
    !x.is_zero() && !x.is_negative()
}

/// Whether `c + b t + a t^2`, which is `start`, `middle` and `end` at 0, 1/2 and 1, has a
/// minimum inside ]0, 1[ that is not positive. With no negative end, it has one as soon
/// as it goes below zero, right from an end on the axis included.
fn side_crosses(start: &Exact, middle: &Exact, end: &Exact) -> bool {
    let b = four(middle) - three(start) - end.clone();
    let a = (start.clone() - middle.clone().shifted(1) + end).shifted(1);
    let inside = b.is_negative() && positive(&(a.clone().shifted(1) + &b));
    inside && !positive(&(four(&(&a * start)) - &b * &b))
}

/// Whether the minimum of a quadratic function over a TRI6, when it is inside, is not
/// positive. When it is not inside, it is on a side.
fn triangle_crosses(r: &[Exact]) -> bool {
    let [r0, r01, r1, r12, r2, r20] = [0, 1, 2, 3, 4, 5].map(|i| &r[i]);
    // c + b x + d y + a x^2 + e x y + f y^2.
    let b = four(r01) - three(r0) - r1.clone();
    let d = four(r20) - three(r0) - r2.clone();
    let a = (r0.clone() - r01.clone().shifted(1) + r1).shifted(1);
    let f = (r0.clone() - r20.clone().shifted(1) + r2).shifted(1);
    let e = four(&(r0.clone() - r01.clone() - r20.clone() + r12));
    let det = four(&(&a * &f)) - &e * &e;
    if !positive(&a) || !positive(&det) {
        return false;
    }
    // The minimum is at x / det, y / det.
    let x = &e * &d - (&f * &b).shifted(1);
    let y = &e * &b - (&a * &d).shifted(1);
    let inside = positive(&x) && positive(&y) && positive(&(det.clone() - x.clone() - y.clone()));
    inside && !positive(&((&det * r0).shifted(1) + &b * &x + &d * &y))
}

/// The same for a QUA8 whose sides do not cross the axis. One with a side on the axis is
/// `v (g(u) + v h(u))`: the sides at `v = 0` and `v = 1` are the least of it, so only
/// `g` is left to check. One with a single corner there is never swept.
fn quadrangle_crosses(radii: &[f64]) -> bool {
    let first = (0..8).step_by(2).find(|&i| (0..3).all(|k| radii[(i + k) % 8] == 0.0));
    if let Some(first) = first {
        let r = |i: usize| Exact::from(radii[(first + i) % 8]);
        let start = four(&r(7)) - r(6);
        let end = four(&r(3)) - r(4);
        let middle = (r(3) + r(7)).shifted(1) + r(5) - r(4) - r(6);
        return side_crosses(&start, &middle, &end);
    }
    !radii.contains(&0.0) && !stays_positive(radii)
}

/// Whether the function of a QUA8 is positive all over it: where it is least, its
/// Bernstein coefficients tend to its values as the squares get smaller. What stays
/// too close to zero to tell is taken as not positive.
fn stays_positive(radii: &[f64]) -> bool {
    /// Squares looked at before giving up.
    const BUDGET: usize = 20_000;
    /// Beyond what rounding may hide, for values up to 1.
    const FLOOR: f64 = 1e-13;
    let size = radii.iter().copied().fold(0.0, f64::max);
    let r: Vec<f64> = radii.iter().map(|r| r / size).collect();
    let centre = 0.5 * (r[1] + r[3] + r[5] + r[7]) - 0.25 * (r[0] + r[2] + r[4] + r[6]);
    let coefficients = |[a, m, b]: [f64; 3]| [a, 2.0 * m - 0.5 * (a + b), b];
    let across = |s: [[f64; 3]; 3]| [0, 1, 2].map(|i| s.map(|row| row[i]));
    let rows = [[r[0], r[1], r[2]], [r[7], centre, r[3]], [r[6], r[5], r[4]]];
    let halves = |s: [[f64; 3]; 3]| {
        let cut = s.map(|[a, m, b]| {
            let (low, high) = (0.5 * (a + m), 0.5 * (m + b));
            let middle = 0.5 * (low + high);
            ([a, low, middle], [middle, high, b])
        });
        [cut.map(|c| c.0), cut.map(|c| c.1)]
    };
    let mut squares = vec![across(across(rows.map(coefficients)).map(coefficients))];
    for _ in 0..BUDGET {
        let Some(s) = squares.pop() else { return true };
        // The coefficients at the corners are values.
        if [s[0][0], s[0][2], s[2][0], s[2][2]].iter().any(|&v| v <= FLOOR) {
            return false;
        }
        if s.iter().flatten().any(|&v| v <= FLOOR) {
            squares.extend(halves(s).into_iter().flat_map(|half| halves(across(half))));
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tri6(r: &[f64], x: f64, y: f64) -> f64 {
        let l = 1.0 - x - y;
        l * (2.0 * l - 1.0) * r[0]
            + x * (2.0 * x - 1.0) * r[2]
            + y * (2.0 * y - 1.0) * r[4]
            + 4.0 * (l * x * r[1] + x * y * r[3] + y * l * r[5])
    }

    fn qua8(r: &[f64], x: f64, y: f64) -> f64 {
        let (u, v) = (2.0 * x - 1.0, 2.0 * y - 1.0);
        let corner = |a: f64, b: f64| 0.25 * (1.0 + a * u) * (1.0 + b * v) * (a * u + b * v - 1.0);
        corner(-1.0, -1.0) * r[0]
            + corner(1.0, -1.0) * r[2]
            + corner(1.0, 1.0) * r[4]
            + corner(-1.0, 1.0) * r[6]
            + 0.5 * (1.0 - u * u) * ((1.0 - v) * r[1] + (1.0 + v) * r[5])
            + 0.5 * (1.0 - v * v) * ((1.0 + u) * r[3] + (1.0 - u) * r[7])
    }

    /// The least value on a fine grid agrees with the verdict on arbitrary elements,
    /// away from the axis, with a corner on it, and with a side on it.
    #[test]
    fn verdicts_agree_with_the_least_radius_on_a_grid() {
        const N: usize = 60;
        let mut state = 1_u64;
        let mut random = || {
            state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (state >> 40) as f64 / (1_u64 << 24) as f64
        };
        let (mut crossing, mut sound) = (0, 0);
        for turn in 0..6000 {
            let (kind, count) = if turn % 2 == 0 { (ElemKind::Tri6, 6) } else { (ElemKind::Qua8, 8) };
            let mut r: Vec<f64> = (0..count).map(|_| 0.01 + random()).collect();
            // A QUA8 has all or two of its corners off the axis.
            let on: &[usize] = match (turn / 2 % 3, kind) {
                (0, _) => &[],
                (1, ElemKind::Tri6) => &[2],
                _ => &[2, 3, 4],
            };
            on.iter().for_each(|&i| r[i] = 0.0);
            let mut least = f64::INFINITY;
            for (i, j) in (0..=N).flat_map(|i| (0..=N).map(move |j| (i, j))) {
                let (x, y) = (i as f64 / N as f64, j as f64 / N as f64);
                if kind == ElemKind::Qua8 {
                    least = least.min(qua8(&r, x, y));
                } else if i + j <= N {
                    least = least.min(tri6(&r, x, y));
                }
            }
            let crosses = crosses_axis(kind, &r);
            if least < -1e-12 {
                assert!(crosses, "{kind:?} {r:?} reaches {least}");
                crossing += 1;
            } else if !crosses {
                sound += 1;
            } else {
                // The grid misses only what barely crosses.
                assert!(least < 2e-3, "{kind:?} {r:?} stays above {least}");
            }
        }
        assert!(crossing > 1000 && sound > 1000, "{crossing} {sound}");
    }

    #[test]
    fn sides_are_judged_exactly() {
        let side = |a: f64, m: f64, b: f64| side_crosses(&a.into(), &m.into(), &b.into());
        // From the axis, the middle at a quarter is the limit: r = t^2 only touches it at 0.
        for scale in [1.0, 1e300, 1e-300] {
            let (below, above) = (0.25_f64.next_down() * scale, 0.25 * scale);
            assert!(side(0.0, below, scale) && side(scale, below, 0.0), "{scale}");
            assert!(!side(0.0, above.next_up(), scale) && !side(scale, above.next_up(), 0.0), "{scale}");
        }
        assert!(!side(0.0, 0.25, 1.0));
        assert!(!side(0.0, 0.0, 0.0));
        // Off the axis: r = (2 t - 1)^2 touches it at the middle, (1, 1/16, 1/4) at 2/3.
        assert!(side(1.0, 0.0, 1.0) && !side(1.0, f64::from_bits(1), 1.0));
        assert!(side(1.0, 0.0625, 0.25) && !side(1.0, 0.0625_f64.next_up(), 0.25));
        // Between equal ends the least radius is that of the middle.
        assert!(!side(0.1, 0.01, 0.1) && side(0.1, 0.01, 0.3));
    }

    #[test]
    fn the_inside_counts_when_every_side_is_sound() {
        // Corners at 1, middles at m: the least of a side is m, but the centre is at
        // (4 m - 1) / 3 in a TRI6 and at 2 m - 1 in a QUA8.
        let radii = |n: usize, m: f64| -> Vec<f64> { (0..n).map(|i| [1.0, m][i % 2]).collect() };
        for (kind, n, limit) in [(ElemKind::Tri6, 6, 0.25), (ElemKind::Qua8, 8, 0.5)] {
            assert!(crosses_axis(kind, &radii(n, limit - 1e-9)), "{kind:?}");
            assert!(crosses_axis(kind, &radii(n, limit)), "{kind:?}");
            assert!(!crosses_axis(kind, &radii(n, limit + 1e-9)), "{kind:?}");
        }
        assert!(crosses_axis(ElemKind::Tri6, &[1.0, f64::NAN, 1.0, 1.0, 1.0, 1.0]));
    }
}
