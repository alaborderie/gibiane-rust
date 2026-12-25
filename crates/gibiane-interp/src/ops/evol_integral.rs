//! `INTG` of an `EVOLUTIO`: trapezoidal integrals of its curves.

use super::list::exact_interpolation;
use crate::args::{Args, number, short};
use crate::eval::Interp;
use gibiane_core::exact::Fractions;
use gibiane_core::{Curve, Error, Exact, Result, Value};
use std::rc::Rc;

/// One integration interval; bounds in reverse order change the sign.
enum Interval {
    All,
    Bounds(f64, f64),
    Ranks(i64, i64),
}

/// A point of a curve: its abscissa, and its ordinate as a numerator and a positive
/// denominator, which is not 1 at a bound between two points only.
struct Place {
    x: f64,
    y: (Exact, Exact),
}

impl Place {
    fn given((x, y): (f64, f64)) -> Self {
        Self { x, y: (y.into(), 1.0.into()) }
    }
}

/// Integral of `|y|`, or of `y`, along a broken line. It is exact until rounded, once.
fn broken_line(points: impl Iterator<Item = Place>, absolute: bool) -> f64 {
    // Twice the integral.
    let mut sum = Fractions::default();
    let mut last: Option<Place> = None;
    for point in points {
        if let Some(from) = &last {
            let h = Exact::from(point.x) - Exact::from(from.x);
            // Both ordinates over the product of their denominators.
            let (mut a, mut b) = (&from.y.0 * &point.y.1, &point.y.0 * &from.y.1);
            let mut under = &from.y.1 * &point.y.1;
            let crossing = !a.is_zero() && !b.is_zero() && a.is_negative() != b.is_negative();
            if absolute {
                (a, b) = (a.abs(), b.abs());
            }
            let mut over = a.clone() + &b;
            if absolute && crossing {
                // A triangle on each side of the zero: h (a^2 + b^2) / (|a| + |b|).
                under = &under * &over;
                over = &a * &a + &b * &b;
            }
            sum.add(&h * &over, &under);
        }
        last = Some(point);
    }
    sum.value(-1)
}

/// The value and whether `BORN` had to leave the abscissas of the curve.
fn over(curve: &Curve, interval: &Interval, absolute: bool) -> Result<(f64, bool)> {
    let (x, y) = (&curve.x, &curve.y);
    if x.len() != y.len() || x.is_empty() {
        return Err(Error::value("INTG : courbe vide ou de listes de longueurs differentes"));
    }
    if x.iter().chain(y).any(|v| !v.is_finite()) {
        return Err(Error::value("INTG : valeur infinie ou indefinie dans la courbe"));
    }
    let points = || x.iter().copied().zip(y.iter().copied()).map(Place::given);
    let (value, outside) = match *interval {
        Interval::All => (broken_line(points(), absolute), false),
        Interval::Ranks(i, j) => {
            let n = x.len() as i64;
            if i < 1 || j < 1 || i > n || j > n {
                return Err(Error::value(format!("INTG : indices {i} {j} hors de 1..{n}")));
            }
            let (low, high) = (i.min(j) as usize - 1, i.max(j) as usize);
            let value = broken_line(points().take(high).skip(low), absolute);
            (if i > j { -value } else { value }, false)
        }
        Interval::Bounds(from, to) => {
            if !(from.is_finite() && to.is_finite()) {
                return Err(Error::value("INTG : borne infinie ou indefinie"));
            }
            let at = exact_interpolation(x, y)?;
            let (low, high) = (from.min(to), from.max(to));
            let end = |x: f64| [Place { x, y: at(x) }];
            let mut inside: Vec<Place> = points().filter(|p| p.x > low && p.x < high).collect();
            inside.sort_by(|a, b| a.x.total_cmp(&b.x));
            let value = broken_line(end(low).into_iter().chain(inside).chain(end(high)), absolute);
            let first = x.iter().copied().fold(f64::INFINITY, f64::min);
            let last = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            (if from > to { -value } else { value }, low < first || high > last)
        }
    };
    if !value.is_finite() {
        return Err(Error::value("INTG : l'integrale depasse le plus grand reel"));
    }
    Ok((value, outside))
}

/// The two operands after the keyword at `at`.
fn intervals(args: &mut Args, at: usize, ranks: bool) -> Result<Vec<Interval>> {
    args.remove(at);
    let wanted = if ranks { "deux ENTIER ou deux LISTENTI" } else { "deux FLOTTANT ou deux LISTREEL" };
    if at + 1 >= args.items.len() {
        return Err(args.missing(wanted));
    }
    let (first, second) = (args.remove(at), args.remove(at));
    let paired = |a: usize, b: usize| {
        if a == b && a > 0 {
            Ok(())
        } else {
            Err(Error::value(format!("INTG : listes de bornes de longueurs {a} et {b}")))
        }
    };
    Ok(match (&first.value, &second.value) {
        (Value::Int(i), Value::Int(j)) if ranks => vec![Interval::Ranks(*i, *j)],
        (Value::Ints(i), Value::Ints(j)) if ranks => {
            paired(i.len(), j.len())?;
            i.iter().zip(j.iter()).map(|(&i, &j)| Interval::Ranks(i, j)).collect()
        }
        (Value::Reals(a), Value::Reals(b)) if !ranks => {
            paired(a.len(), b.len())?;
            a.iter().zip(b.iter()).map(|(&a, &b)| Interval::Bounds(a, b)).collect()
        }
        _ => match (number(&first), number(&second)) {
            (Some(a), Some(b)) if !ranks => vec![Interval::Bounds(a, b)],
            _ => {
                return Err(Error::operand(format!(
                    "INTG : on attend {wanted}, on a : {}, {}",
                    first.describe(),
                    second.describe()
                )));
            }
        },
    })
}

/// `INTG EVOL1 ('ABS') ('BORN' a b | 'INDI' i j)`.
pub fn integrate(it: &mut Interp, args: &mut Args) -> Result<Vec<Value>> {
    let absolute = args.keyword(&["ABS"]).is_some();
    let evolution = args.need_evolution()?;
    let keyword = |args: &Args, name: &str| {
        args.items.iter().position(|i| i.as_word().is_some_and(|w| short(w) == name))
    };
    let wanted = match (keyword(args, "BORN"), keyword(args, "INDI")) {
        (Some(_), Some(_)) => return Err(Error::operand("INTG : BORN ou INDI, pas les deux")),
        (Some(at), None) => intervals(args, at, false)?,
        (None, Some(at)) => intervals(args, at, true)?,
        (None, None) => vec![Interval::All],
    };
    if let Some(extra) = args.items.first() {
        return Err(Error::operand(format!("INTG : operande en trop : {}", extra.describe())));
    }
    if evolution.curves.is_empty() {
        return Err(Error::value("INTG : EVOLUTIO vide"));
    }
    let mut outside = false;
    let mut rows = Vec::with_capacity(evolution.curves.len());
    for curve in &evolution.curves {
        let mut row = Vec::with_capacity(wanted.len());
        for interval in &wanted {
            let (value, out) = over(curve, interval, absolute)?;
            outside |= out;
            row.push(value);
        }
        rows.push(row);
    }
    if outside {
        it.warn(
            "INTG : une borne sort des abscisses, la courbe y est prolongee par sa valeur extreme (IPOL)",
        );
    }
    let list = |v: Vec<f64>| Value::Reals(Rc::new(v));
    Ok(vec![match (rows.len(), wanted.len()) {
        (1, 1) => Value::real(rows[0][0]),
        (1, _) => list(rows.remove(0)),
        (_, 1) => list(rows.into_iter().map(|r| r[0]).collect()),
        _ => Value::Cloud(Rc::new(
            rows.into_iter().enumerate().map(|(i, r)| (format!("IE{}", i + 1), list(r))).collect(),
        )),
    }])
}
