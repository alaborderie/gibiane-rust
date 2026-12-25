//! `BRUI`: random values.

use super::mesh::is_color;
use crate::args::{Args, Item, exact_number, short};
use crate::eval::Interp;
use gibiane_core::{Curve, Error, Evolution, Nature, NodeField, Result, Value};
use std::f64::consts::TAU;
use std::rc::Rc;

type Out = Result<Vec<Value>>;

/// Most values of one call.
const MAX_VALUES: usize = 50_000_000;
/// Most draws of one Poisson list, about its length times its mean.
const MAX_DRAWS: f64 = 1e9;

/// The term of rank `n` of the generator, in ]0, 1[. Each term comes from its rank
/// alone (SplitMix64), so that any number of them can be skipped at once. They are not
/// those of Cast3M.
fn uniform(n: u64) -> f64 {
    let mut z = n.wrapping_add(1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^= z >> 31;
    ((z >> 11) as f64 + 0.5) / (1_u64 << 53) as f64
}

fn draw(it: &mut Interp) -> f64 {
    let n = it.drawn;
    it.drawn = n.wrapping_add(1);
    uniform(n)
}

#[derive(Clone, Copy)]
enum Law {
    Gauss,
    Uniform,
    Exponential,
}

/// `BRUI 'BLAN' 'GAUS' | 'UNIF' | 'EXPO' mean spread (n | LISTREEL (colour) | mesh)
/// (first)` and `BRUI 'BLAN' 'POIS' mean n (first)`. `spread` is a standard deviation,
/// or for `UNIF` the largest distance to the mean. `first` skips that many terms from
/// the start of the generator: the same one gives the same values.
pub fn noise(it: &mut Interp, args: &mut Args) -> Out {
    let named = |i: &Item, short_name: &str, long: &str| {
        i.as_word().is_some_and(|w| [short_name, long].contains(&w.trim_end().to_uppercase().as_str()))
    };
    let mut take = |short_name: &str, long: &str| {
        let at = args.items.iter().position(|i| named(i, short_name, long));
        at.map(|at| args.remove(at)).is_some()
    };
    if !take("BLAN", "BLANC") {
        return Err(args.missing("MOT (BLAN)"));
    }
    let law = if take("GAUS", "GAUSS") {
        Law::Gauss
    } else if take("UNIF", "UNIFORME") {
        Law::Uniform
    } else if take("EXPO", "EXPONENTIELLE") {
        Law::Exponential
    } else if take("POIS", "POISSON") {
        return poisson(it, args);
    } else {
        return Err(args.missing("MOT (GAUS, UNIF, EXPO ou POIS)"));
    };
    if let Some(at) = args.items.iter().position(|i| matches!(i.value, Value::Model(_) | Value::ElemField(_)))
    {
        return Err(Error::unsupported(format!("BRUI sur {}", args.items[at].describe())));
    }
    let (mean, spread) = (args.need_real()?, args.need_real()?);
    if !mean.is_finite() || !spread.is_finite() {
        return Err(Error::value("BRUI : moyenne, ecart-type ou amplitude infinis"));
    }
    if spread <= 0.0 {
        return Err(Error::value(format!("BRUI : ecart-type ou amplitude {spread} : positif attendu")));
    }
    let next = move |it: &mut Interp| match law {
        Law::Uniform => mean + spread * (2.0 * draw(it) - 1.0),
        // The mean says nothing here, as in Cast3M.
        Law::Exponential => -spread * draw(it).ln(),
        // Box-Muller, on two terms.
        Law::Gauss => mean + spread * (-2.0 * draw(it).ln()).sqrt() * (TAU * draw(it)).cos(),
    };
    let checked = |v: f64| if v.is_finite() { Ok(v) } else { Err(Error::value("BRUI : valeur infinie")) };
    if let Some(x) = args.reals() {
        let at = args.items.iter().position(|i| i.as_word().is_some_and(|w| is_color(&short(w))));
        let color = at.and_then(|at| args.remove(at).as_word().map(short)).unwrap_or_default();
        first(it, args)?;
        let y = x.iter().map(|_| checked(next(it))).collect::<Result<_>>()?;
        let curve = Curve { x_name: String::new(), y_name: String::new(), x: x.to_vec(), y, color };
        return Ok(vec![Value::Evolution(Rc::new(Evolution { curves: vec![curve] }))]);
    }
    if let Some(mesh) = args.geometry() {
        first(it, args)?;
        let values = mesh.nodes().into_iter().map(|n| Ok((n, checked(next(it))?))).collect::<Result<_>>()?;
        return Ok(vec![Value::NodeField(Rc::new(NodeField::scalar("SCAL", values, Nature::Diffuse)))]);
    }
    let n = length(args)?;
    first(it, args)?;
    let values = (0..n).map(|_| checked(next(it))).collect::<Result<_>>()?;
    Ok(vec![Value::Reals(Rc::new(values))])
}

fn length(args: &mut Args) -> Result<usize> {
    let n = args.int().ok_or_else(|| args.missing("ENTIER (nombre de valeurs), LISTREEL ou MAILLAGE"))?;
    usize::try_from(n)
        .ok()
        .filter(|n| *n <= MAX_VALUES)
        .ok_or_else(|| Error::value(format!("BRUI : {n} valeurs demandees")))
}

/// Moves the generator to the rank given, if there is one.
fn first(it: &mut Interp, args: &mut Args) -> Result<()> {
    if let Some(n) = args.int() {
        it.drawn = u64::try_from(n)
            .map_err(|_| Error::value(format!("BRUI : initialisation {n} du generateur negative")))?;
    }
    Ok(())
}

/// Counts of mean `mean`.
fn poisson(it: &mut Interp, args: &mut Args) -> Out {
    let at = args.items.iter().position(|i| exact_number(&i.value).is_some());
    let mean =
        at.and_then(|at| exact_number(&args.remove(at).value)).ok_or_else(|| args.missing("ENTIER"))?;
    let mean = mean.value();
    if !(mean.is_finite() && mean >= 0.0) {
        return Err(Error::value(format!("BRUI POIS : moyenne {mean} refusee")));
    }
    let n = length(args)?;
    if (mean + 1.0) * n as f64 > MAX_DRAWS {
        return Err(Error::value("BRUI POIS : trop de tirages (moyenne x longueur)"));
    }
    first(it, args)?;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        // Knuth's product, by parts of mean 30 at most: exp(-mean) would vanish.
        let (mut left, mut count) = (mean, 0_i64);
        while left > 0.0 {
            let part = left.min(30.0);
            left -= part;
            let floor = (-part).exp();
            let mut product = draw(it);
            while product > floor {
                count += 1;
                product *= draw(it);
            }
        }
        out.push(count);
    }
    Ok(vec![Value::Ints(Rc::new(out))])
}
