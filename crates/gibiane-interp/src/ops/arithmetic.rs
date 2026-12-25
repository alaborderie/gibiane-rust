use crate::args::{Args, Item, Origin, as_geometry, exact_number};
use crate::eval::Interp;
use gibiane_core::{
    Base, Decimal, ElemField, Error, ErrorKind, Evolution, Nature, NodeField, NodeId, Real, Result, Source,
    Stiffness, Value,
};
use std::cmp::Ordering;
use std::rc::Rc;

type Out = Result<Vec<Value>>;

fn arithmetic(message: impl Into<String>) -> Error {
    Error::new(ErrorKind::Arithmetic, message)
}

pub fn finite(v: f64) -> Result<f64> {
    if v.is_finite() {
        Ok(v)
    } else {
        Err(arithmetic("resultat non fini (division par zero ou hors domaine)"))
    }
}

/// The operands on each side of an infix operator, or the next two when it is
/// written in front.
fn pair(args: &mut Args) -> Result<(Item, Item)> {
    let left = if args.split > 0 {
        Some(args.remove(args.split - 1))
    } else {
        (args.items.len() > 1).then(|| args.remove(0))
    };
    let at = args.split;
    let right = (at < args.items.len()).then(|| args.remove(at));
    match (left, right) {
        (Some(a), Some(b)) => {
            for item in [&a, &b] {
                if item.origin == Origin::Symbol {
                    return Err(Error::operand(format!("operande inattendu : {}", item.describe())));
                }
            }
            Ok((a, b))
        }
        _ => Err(Error::operand("il faut un operande de chaque cote")),
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Op {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
}

impl Op {
    fn real(self, a: f64, b: f64) -> Result<f64> {
        finite(match self {
            Self::Add => a + b,
            Self::Sub => a - b,
            Self::Mul => a * b,
            Self::Div => a / b,
            Self::Pow => a.powf(b),
        })
    }

    /// The same double, that remembers the decimal it stands for.
    fn number(self, a: Real, b: Real) -> Result<Real> {
        self.real(a.value(), b.value())?;
        Ok(match self {
            Self::Add => a.plus(b),
            Self::Sub => a.minus(b),
            Self::Mul => a.times(b),
            Self::Div => a.over(b),
            Self::Pow => a.power(b),
        })
    }

    fn int(self, a: i64, b: i64) -> Result<i64> {
        match self {
            Self::Add => a.checked_add(b),
            Self::Sub => a.checked_sub(b),
            Self::Mul => a.checked_mul(b),
            Self::Div if b == 0 => return Err(arithmetic("division par zero")),
            Self::Div => a.checked_div(b),
            Self::Pow if b < 0 => return Err(arithmetic("exposant negatif pour un ENTIER")),
            Self::Pow => u32::try_from(b).ok().and_then(|b| a.checked_pow(b)),
        }
        .ok_or_else(|| arithmetic("debordement d'ENTIER"))
    }
}

fn binary(args: &mut Args, op: Op) -> Out {
    let (a, b) = pair(args)?;
    apply_pair(op, &a, &b)
}

fn apply_pair(op: Op, a: &Item, b: &Item) -> Out {
    let result = combine(op, &a.value, &b.value)?.ok_or_else(|| {
        Error::operand(format!("operation impossible entre {} et {}", a.describe(), b.describe()))
    })?;
    Ok(vec![result])
}

fn as_real(v: &Value) -> Option<f64> {
    match v {
        Value::Int(i) => Some(*i as f64),
        Value::Real(r) => Some(r.value()),
        _ => None,
    }
}

/// `None` when the types do not combine.
fn combine(op: Op, a: &Value, b: &Value) -> Result<Option<Value>> {
    if let (Value::Int(x), Value::Int(y)) = (a, b) {
        return Ok(Some(Value::Int(op.int(*x, *y)?)));
    }
    if let (Some(x), Some(y)) = (exact_number(a), exact_number(b)) {
        return Ok(Some(Value::Real(op.number(x, y)?)));
    }
    // A number against a whole object applies to each of its values.
    if let Some(k) = as_real(b) {
        if let (Value::Stiffness(s), Op::Mul) = (a, op) {
            return Ok(exact_number(b).map(|k| Value::Stiffness(Rc::new(s.scaled(k)))));
        }
        if let (Value::Ints(x), Value::Int(k)) = (a, b) {
            let out: Result<Vec<i64>> = x.iter().map(|&x| op.int(x, *k)).collect();
            return Ok(Some(Value::Ints(Rc::new(out?))));
        }
        return map_values(a, |x| op.real(x, k));
    }
    if let Some(k) = as_real(a) {
        if let (Value::Stiffness(s), Op::Mul) = (b, op) {
            return Ok(exact_number(a).map(|k| Value::Stiffness(Rc::new(s.scaled(k)))));
        }
        if let (Value::Int(k), Value::Ints(x)) = (a, b) {
            let out: Result<Vec<i64>> = x.iter().map(|&x| op.int(*k, x)).collect();
            return Ok(Some(Value::Ints(Rc::new(out?))));
        }
        return map_values(b, |x| op.real(k, x));
    }
    Ok(match (a, b) {
        // `K * U` and `U * K`: the same matrix-vector product.
        (Value::Stiffness(k), Value::NodeField(u)) | (Value::NodeField(u), Value::Stiffness(k))
            if op == Op::Mul =>
        {
            Some(Value::NodeField(Rc::new(gibiane_fem::multiply(k, u)?)))
        }
        (Value::Reals(x), Value::Reals(y)) => {
            same_length(x.len(), y.len())?;
            let out: Result<Vec<f64>> = x.iter().zip(y.iter()).map(|(&x, &y)| op.real(x, y)).collect();
            Some(Value::Reals(Rc::new(out?)))
        }
        (Value::Ints(x), Value::Ints(y)) => {
            same_length(x.len(), y.len())?;
            let out: Result<Vec<i64>> = x.iter().zip(y.iter()).map(|(&x, &y)| op.int(x, y)).collect();
            Some(Value::Ints(Rc::new(out?)))
        }
        (Value::NodeField(x), Value::NodeField(y)) => Some(Value::NodeField(Rc::new(node_fields(op, x, y)?))),
        (Value::ElemField(x), Value::ElemField(y)) => Some(Value::ElemField(Rc::new(elem_fields(op, x, y)?))),
        _ => None,
    })
}

fn same_length(a: usize, b: usize) -> Result<()> {
    if a == b { Ok(()) } else { Err(Error::value(format!("listes de longueurs differentes : {a} et {b}"))) }
}

/// Sums run over the union of the unknowns, products over the shared ones. A
/// one-component factor multiplies every component of the other field.
fn node_fields(op: Op, a: &NodeField, b: &NodeField) -> Result<NodeField> {
    match op {
        Op::Add => return Ok(a.add_scaled(b, 1.0)),
        Op::Sub => return Ok(a.add_scaled(b, -1.0)),
        Op::Pow => return Err(Error::unsupported("CHPOINT ** CHPOINT")),
        Op::Mul | Op::Div => {}
    }
    let (many, one, swapped) =
        if b.comps.len() == 1 || a.comps.len() > 1 { (a, b, false) } else { (b, a, true) };
    let mut out = NodeField::new(if a.nature == b.nature { a.nature } else { Nature::Undetermined });
    for (name, values) in &many.comps {
        let factor = if one.comps.len() == 1 { Some(&one.comps[0].1) } else { one.comp(name) };
        let Some(factor) = factor else { continue };
        let target = out.comp_mut(name);
        for (&n, &x) in values {
            if let Some(&y) = factor.get(&n) {
                target.insert(n, if swapped { op.real(y, x)? } else { op.real(x, y)? });
            }
        }
    }
    Ok(out)
}

/// The curves of a material would not follow an operation on its components.
fn check_constant(field: &ElemField) -> Result<()> {
    if gibiane_fem::varies(field) {
        return Err(Error::unsupported("operation sur un MCHAML dont des parametres sont des EVOLUTIO"));
    }
    Ok(())
}

fn elem_fields(op: Op, a: &ElemField, b: &ElemField) -> Result<ElemField> {
    check_constant(a)?;
    check_constant(b)?;
    match op {
        Op::Add => a.combine(b, |x, y| Ok(x + y), |y| y),
        Op::Sub => a.combine(b, |x, y| Ok(x - y), |y| -y),
        _ => {
            let mut out = a.computed();
            for zone in &mut out.zones {
                let other = b
                    .zones
                    .iter()
                    .find(|z| {
                        z.support.same_support(&zone.support)
                            && (z.per_elem == 1 || (z.per_elem == zone.per_elem && z.points == zone.points))
                    })
                    .ok_or_else(|| Error::value("les deux MCHAML n'ont pas les memes supports"))?;
                for (name, values) in &mut zone.comps {
                    let factor = if other.comps.len() == 1 {
                        Some(other.comps[0].1.as_slice())
                    } else {
                        other.comp(name)
                    }
                    .ok_or_else(|| Error::value(format!("composante {name} absente du second MCHAML")))?;
                    for (i, v) in values.iter_mut().enumerate() {
                        let j = if other.per_elem == 1 { i / zone.per_elem } else { i };
                        *v = op.real(*v, factor[j])?;
                    }
                }
            }
            Ok(out)
        }
    }
}

/// Applies `f` to every real of a list or a field, or gives `None` for other types.
fn map_values(v: &Value, f: impl Fn(f64) -> Result<f64>) -> Result<Option<Value>> {
    // Fields have an infallible map, so failures surface as NaN and are caught
    // here once for the whole field.
    let quiet = |x: f64| f(x).unwrap_or(f64::NAN);
    let check = |ok: bool| if ok { Ok(()) } else { finite(f64::NAN).map(drop) };
    Ok(Some(match v {
        Value::Reals(x) => Value::Reals(Rc::new(x.iter().map(|&x| f(x)).collect::<Result<_>>()?)),
        Value::NodeField(x) => {
            let out = x.map(quiet);
            check(out.comps.iter().flat_map(|c| c.1.values()).all(|v| v.is_finite()))?;
            Value::NodeField(Rc::new(out))
        }
        Value::ElemField(x) => {
            check_constant(x)?;
            let out = x.map(quiet);
            check(out.zones.iter().flat_map(|z| &z.comps).flat_map(|c| &c.1).all(|v| v.is_finite()))?;
            Value::ElemField(Rc::new(out))
        }
        Value::Evolution(e) => {
            let mut out: Evolution = (**e).clone();
            for y in out.curves.iter_mut().flat_map(|c| &mut c.y) {
                *y = f(*y)?;
            }
            Value::Evolution(Rc::new(out))
        }
        _ => return Ok(None),
    }))
}

pub fn add(_: &mut Interp, args: &mut Args) -> Out {
    binary(args, Op::Add)
}

pub fn subtract(_: &mut Interp, args: &mut Args) -> Out {
    // `-A` with nothing on the left changes the sign.
    if args.split == 0 && args.items.len() == 1 {
        let item = args.remove(0);
        let result = combine(Op::Mul, &Value::Int(-1), &item.value)?;
        return Ok(vec![
            result.ok_or_else(|| Error::operand(format!("operation impossible sur {}", item.describe())))?,
        ]);
    }
    binary(args, Op::Sub)
}

pub fn multiply(it: &mut Interp, args: &mut Args) -> Out {
    let (a, b) = pair(args)?;
    match (&a.value, &b.value) {
        (Value::Point(p), k) | (k, Value::Point(p)) if as_real(k).is_some() => {
            scale_point(it, *p, Op::Mul, k)
        }
        _ => apply_pair(Op::Mul, &a, &b),
    }
}

pub fn divide(it: &mut Interp, args: &mut Args) -> Out {
    let (a, b) = pair(args)?;
    match (&a.value, &b.value) {
        (Value::Point(p), k) if as_real(k).is_some() => scale_point(it, *p, Op::Div, k),
        _ => apply_pair(Op::Div, &a, &b),
    }
}

/// A new point, of the same density, whose coordinates are those of `p` times or
/// over a number.
fn scale_point(it: &mut Interp, p: NodeId, op: Op, k: &Value) -> Out {
    let k = finite(as_real(k).unwrap_or(f64::NAN))?;
    let mut xyz = it.nodes.xyz(p);
    // All of them: a point made in a larger dimension still has its last ones.
    for x in &mut xyz {
        // A null coordinate has no sign.
        *x = op.real(*x, k)? + 0.0;
    }
    let density = it.nodes.density(p);
    Ok(vec![Value::Point(it.nodes.add(xyz, density)?)])
}

pub fn power(_: &mut Interp, args: &mut Args) -> Out {
    binary(args, Op::Pow)
}

/// Order of an integer against a real, without rounding the integer to `f64`.
pub fn order_int_real(v: impl Into<i128>, b: f64) -> Option<Ordering> {
    if b.is_nan() {
        return None;
    }
    // The cast saturates far outside the range of `v`.
    let floor = b.floor();
    let below = if floor < b { Ordering::Less } else { Ordering::Equal };
    Some(v.into().cmp(&(floor as i128)).then(below))
}

/// `None` when either value is not a number.
fn order(a: &Value, b: &Value) -> Option<Ordering> {
    order_measures(a, b, false)
}

/// Order of two numbers, or of their absolute values. That of the least ENTIER
/// is not an ENTIER, but still compares.
fn order_measures(a: &Value, b: &Value, absolute: bool) -> Option<Ordering> {
    let int = |v: i64| if absolute { i128::from(v).abs() } else { i128::from(v) };
    let real = |v: f64| if absolute { v.abs() } else { v };
    match (a, b) {
        (Value::Int(x), Value::Int(y)) => Some(int(*x).cmp(&int(*y))),
        (Value::Int(x), Value::Real(y)) => order_int_real(int(*x), real(y.value())),
        (Value::Real(x), Value::Int(y)) => order_int_real(int(*y), real(x.value())).map(Ordering::reverse),
        (x, y) => as_real(x).zip(as_real(y)).and_then(|(x, y)| real(x).partial_cmp(&real(y))),
    }
}

/// Exact sum of integers and finite reals, in fixed point: `Σ limb[i] 2^(32 i - 1074)`.
/// The least real is one unit, the greatest ends below bit 2098.
struct ExactSum([i64; 68]);

impl ExactSum {
    fn add(&mut self, negative: bool, magnitude: u64, shift: usize) {
        let mut rest = u128::from(magnitude) << (shift % 32);
        for limb in &mut self.0[shift / 32..][..3] {
            let digit = (rest & 0xffff_ffff) as i64;
            *limb += if negative { -digit } else { digit };
            rest >>= 32;
        }
    }

    fn add_real(&mut self, v: f64) {
        let (bits, exponent) = (v.to_bits() & ((1 << 52) - 1), (v.to_bits() >> 52 & 0x7ff) as usize);
        // Subnormal reals have no hidden bit, and the exponent of the first normal ones.
        let hidden = if exponent == 0 { 0 } else { 1 << 52 };
        self.add(v.is_sign_negative(), hidden | bits, exponent.max(1) - 1);
    }

    /// Order of the sum against zero.
    fn sign(&self) -> Ordering {
        let (mut carry, mut rest) = (0, false);
        for limb in &self.0 {
            let v = limb + carry;
            carry = v >> 32;
            rest |= v & 0xffff_ffff != 0;
        }
        carry.cmp(&0).then(if rest { Ordering::Greater } else { Ordering::Equal })
    }
}

/// Is `|a - b| <= tolerance`, without rounding any number nor their difference?
fn near(a: &Value, b: &Value, tolerance: f64) -> bool {
    let Some((x, y)) = as_real(a).zip(as_real(b)) else { return false };
    if tolerance.is_nan() || tolerance < 0.0 {
        return false;
    }
    if !(x.is_finite() && y.is_finite() && tolerance.is_finite()) {
        return x == y || (x - y).abs() <= tolerance;
    }
    // a - b - tolerance for one order of the numbers, b - a - tolerance for the other.
    [1.0, -1.0].into_iter().all(|side| {
        let mut sum = ExactSum([0; 68]);
        for (value, sign) in [(a, side), (b, -side)] {
            match value {
                Value::Int(n) => sum.add((*n < 0) != (sign < 0.0), n.unsigned_abs(), 1074),
                other => sum.add_real(sign * as_real(other).unwrap_or(f64::NAN)),
            }
        }
        sum.add_real(-tolerance);
        sum.sign().is_le()
    })
}

fn compare(args: &mut Args, accept: fn(Ordering) -> bool) -> Out {
    let (a, b) = pair(args)?;
    let ordering = order(&a.value, &b.value);
    let ordering = ordering.ok_or_else(|| {
        Error::operand(format!("comparaison impossible entre {} et {}", a.describe(), b.describe()))
    })?;
    Ok(vec![Value::Bool(accept(ordering))])
}

pub fn less(_: &mut Interp, args: &mut Args) -> Out {
    compare(args, Ordering::is_lt)
}

pub fn greater(_: &mut Interp, args: &mut Args) -> Out {
    compare(args, Ordering::is_gt)
}

pub fn less_or_equal(_: &mut Interp, args: &mut Args) -> Out {
    compare(args, Ordering::is_le)
}

pub fn greater_or_equal(_: &mut Interp, args: &mut Args) -> Out {
    compare(args, Ordering::is_ge)
}

fn are_equal(it: &mut Interp, args: &mut Args) -> Result<bool> {
    let (a, b) = pair(args)?;
    let takes_tolerance = matches!(a.value, Value::Int(_) | Value::Real(_) | Value::Point(_));
    let at = args.split;
    let has_tolerance = args.items.get(at).is_some_and(|i| matches!(i.value, Value::Real(_)));
    let tolerance = if takes_tolerance && has_tolerance { as_real(&args.remove(at).value) } else { None };
    Ok(match (&a.value, &b.value) {
        // Without a tolerance, a real compared to an integer becomes one.
        (Value::Int(x), Value::Real(y)) if tolerance.is_none() => {
            order_int_real(*x, y.value().trunc()) == Some(Ordering::Equal)
        }
        (x @ (Value::Int(_) | Value::Real(_)), y @ (Value::Int(_) | Value::Real(_))) => match tolerance {
            Some(tolerance) => near(x, y, tolerance),
            None => order(x, y) == Some(Ordering::Equal),
        },
        (Value::Word(x), Value::Word(y)) => x.trim_end() == y.trim_end(),
        (Value::Bool(x), Value::Bool(y)) => x == y,
        (Value::Ints(x), Value::Ints(y)) => x == y,
        (Value::Reals(x), Value::Reals(y)) => x == y,
        (Value::Words(x), Value::Words(y)) => x == y,
        (Value::Point(x), Value::Point(y)) => {
            let density = it.nodes.density(*x).max(it.nodes.density(*y)).max(it.options.density);
            it.nodes.distance(*x, *y) <= tolerance.unwrap_or(0.1 * density)
        }
        _ => {
            return Err(Error::operand(format!(
                "comparaison impossible entre {} et {}",
                a.describe(),
                b.describe()
            )));
        }
    })
}

pub fn equal(it: &mut Interp, args: &mut Args) -> Out {
    Ok(vec![Value::Bool(are_equal(it, args)?)])
}

pub fn different(it: &mut Interp, args: &mut Args) -> Out {
    Ok(vec![Value::Bool(!are_equal(it, args)?)])
}

pub fn and(_: &mut Interp, args: &mut Args) -> Out {
    let (a, b) = pair(args)?;
    let joined = match (&a.value, &b.value) {
        (Value::Bool(x), Value::Bool(y)) => Value::Bool(*x && *y),
        // An empty object says nothing of the nature or of the subtype of the union.
        (Value::NodeField(x), Value::NodeField(y))
            if x.comps.is_empty() && x.nature == Nature::Undetermined =>
        {
            Value::NodeField(y.clone())
        }
        (Value::NodeField(x), Value::NodeField(y))
            if y.comps.is_empty() && y.nature == Nature::Undetermined =>
        {
            Value::NodeField(x.clone())
        }
        (Value::NodeField(x), Value::NodeField(y)) => Value::NodeField(Rc::new(x.union(y)?)),
        (Value::ElemField(x), Value::ElemField(y)) if x.zones.is_empty() => Value::ElemField(y.clone()),
        (Value::ElemField(x), Value::ElemField(y)) => Value::ElemField(Rc::new(x.union(y)?)),
        (Value::Reals(x), Value::Reals(y)) => Value::Reals(Rc::new([x.as_slice(), y].concat())),
        (Value::Ints(x), Value::Ints(y)) => Value::Ints(Rc::new([x.as_slice(), y].concat())),
        (Value::Words(x), Value::Words(y)) => Value::Words(Rc::new([x.as_slice(), y].concat())),
        (Value::NodeFields(x), Value::NodeFields(y)) => {
            Value::NodeFields(Rc::new([x.as_slice(), y].concat()))
        }
        (Value::Word(x), Value::Word(y)) => Value::word(&format!("{}{}", x.trim_end(), y.trim_end())),
        (Value::Model(x), Value::Model(y)) => {
            let mut out = (**x).clone();
            out.zones.extend(y.zones.iter().filter(|z| !x.zones.contains(z)).cloned());
            Value::Model(Rc::new(out))
        }
        (Value::Stiffness(x), Value::Stiffness(y)) => Value::Stiffness(Rc::new(unite(x, y))),
        (Value::Evolution(x), Value::Evolution(y)) => {
            Value::Evolution(Rc::new(Evolution { curves: [x.curves.as_slice(), &y.curves].concat() }))
        }
        (Value::Loading(x), Value::Loading(y)) => Value::Loading(Rc::new([x.as_slice(), y].concat())),
        (Value::Deformed(x), Value::Deformed(y)) => Value::Deformed(Rc::new([x.as_slice(), y].concat())),
        (Value::Vectors(x), Value::Vectors(y)) => Value::Vectors(Rc::new([x.as_slice(), y].concat())),
        (x, y) => match (as_geometry(x), as_geometry(y)) {
            (Some(x), Some(y)) => Value::Mesh(Rc::new(gibiane_mesh::unite(&x, &y)?)),
            _ => {
                return Err(Error::operand(format!(
                    "union impossible entre {} et {}",
                    a.describe(),
                    b.describe()
                )));
            }
        },
    };
    Ok(vec![joined])
}

fn unite(a: &Stiffness, b: &Stiffness) -> Stiffness {
    let kind = match (a.blocks.is_empty(), b.blocks.is_empty()) {
        (true, false) => b.kind,
        (false, true) => a.kind,
        _ => a.kind.join(b.kind),
    };
    Stiffness { blocks: a.blocks.iter().chain(&b.blocks).cloned().collect(), kind }
}

pub fn or(_: &mut Interp, args: &mut Args) -> Out {
    let (a, b) = pair(args)?;
    match (&a.value, &b.value) {
        (Value::Bool(x), Value::Bool(y)) => Ok(vec![Value::Bool(*x || *y)]),
        _ => Err(Error::operand(format!("OU attend deux LOGIQUE, pas {} et {}", a.describe(), b.describe()))),
    }
}

pub fn not(_: &mut Interp, args: &mut Args) -> Out {
    Ok(vec![Value::Bool(!args.need_logical()?)])
}

/// Bounds of a monotonic function between two numbers, inside its domain.
fn monotonic(f: fn(f64) -> f64, min: f64, max: f64) -> impl Fn(f64, f64) -> [f64; 2] {
    move |low, high| [low, high].map(|x| f(x.clamp(min, max)))
}

/// Real function `f`, known as `name`, of the first operand it applies to.
/// `ends` bounds it between two numbers, as for [`Real::map`].
fn function(args: &mut Args, name: &str, f: impl Fn(f64) -> f64, ends: impl Fn(f64, f64) -> [f64; 2]) -> Out {
    apply(args, &f, |x| x.map(name, &f, &ends))
}

/// Real function `f` of the first operand it applies to, which is `number` for
/// numbers.
fn apply(args: &mut Args, f: impl Fn(f64) -> f64, number: impl Fn(Real) -> Real) -> Out {
    for i in 0..args.items.len() {
        let value = &args.items[i].value;
        let found = match exact_number(value) {
            Some(x) => finite(f(x.value())).map(|_| Some(Value::Real(number(x))))?,
            None => map_values(value, |x| finite(f(x)))?,
        };
        if let Some(v) = found {
            args.remove(i);
            return Ok(vec![v]);
        }
    }
    Err(args.missing("FLOTTANT, LISTREEL ou champ"))
}

pub fn abs(_: &mut Interp, args: &mut Args) -> Out {
    // The only function that keeps an ENTIER whole.
    if let Some(Value::Int(v)) = args.items.first().map(|i| &i.value) {
        let v = v.checked_abs().ok_or_else(|| arithmetic("debordement d'ENTIER"))?;
        args.remove(0);
        return Ok(vec![Value::Int(v)]);
    }
    if let Some(Value::Real(v)) = args.items.first().map(|i| &i.value) {
        let v = v.magnitude();
        args.remove(0);
        return Ok(vec![Value::Real(v)]);
    }
    function(args, "ABS", f64::abs, |low, high| [low.abs(), high.abs()])
}

/// Exact at multiples of 90 degrees, where the conversion to radians is not.
fn sin_degrees(x: f64) -> f64 {
    match x.rem_euclid(360.0) {
        0.0 | 180.0 => 0.0,
        90.0 => 1.0,
        270.0 => -1.0,
        r => r.to_radians().sin(),
    }
}

fn cos_degrees(x: f64) -> f64 {
    match x.rem_euclid(360.0) {
        90.0 | 270.0 => 0.0,
        0.0 => 1.0,
        180.0 => -1.0,
        r => r.to_radians().cos(),
    }
}

fn tan_degrees(x: f64) -> f64 {
    sin_degrees(x) / cos_degrees(x)
}

/// Error of the turn added to a negative angle.
const TURN_ROUND_OFF: f64 = 1440.0 * f64::EPSILON;

fn turned(low: f64) -> f64 {
    if low < 0.0 { low - TURN_ROUND_OFF } else { low }
}

/// Bounds of a sine about the middle of two angles. Up to half a turn, a crest
/// between them is nearer to the value in the middle than one of the ends is.
fn wave_ends(f: fn(f64) -> f64, low: f64, high: f64) -> [f64; 2] {
    let low = turned(low);
    if high - low <= 180.0 { [f(low), f(high)] } else { [-1.0, 1.0] }
}

/// No bound across 90 degrees.
fn tan_ends(low: f64, high: f64) -> [f64; 2] {
    let ends = [turned(low), high];
    let [first, last] = ends.map(|x| ((x - 90.0) / 180.0).floor());
    if first == last { ends.map(tan_degrees) } else { [f64::NAN; 2] }
}

pub fn sin(_: &mut Interp, args: &mut Args) -> Out {
    function(args, "SIN", sin_degrees, |low, high| wave_ends(sin_degrees, low, high))
}

pub fn cos(_: &mut Interp, args: &mut Args) -> Out {
    function(args, "COS", cos_degrees, |low, high| wave_ends(cos_degrees, low, high))
}

pub fn tan(_: &mut Interp, args: &mut Args) -> Out {
    function(args, "TAN", tan_degrees, tan_ends)
}

pub fn asin(_: &mut Interp, args: &mut Args) -> Out {
    let asin = |x: f64| x.asin().to_degrees();
    function(args, "ASI", asin, monotonic(asin, -1.0, 1.0))
}

pub fn acos(_: &mut Interp, args: &mut Args) -> Out {
    let acos = |x: f64| x.acos().to_degrees();
    function(args, "ACO", acos, monotonic(acos, -1.0, 1.0))
}

fn atan2_degrees(y: f64, x: f64) -> f64 {
    y.atan2(x).to_degrees()
}

/// Bounds of `ATG Y X`, which has none where the sign of `Y` turns 180 into -180.
fn atan2_ends(y: [f64; 2], x: [f64; 2]) -> [f64; 4] {
    if y[0] < y[1] && y[0] <= 0.0 && y[1] >= 0.0 && x[0] <= 0.0 {
        return [f64::NAN; 4];
    }
    let [a, b] = y.map(|y| x.map(|x| atan2_degrees(y, x)));
    [a[0], a[1], b[0], b[1]]
}

/// `ATG Y X` of two numbers. Around a zero of `Y`, only the sign of the zeros
/// tells 180 from -180 and from 0. It is that of their doubles, unless round-off
/// made it: the angle then has no bound if its double is not that of the numbers.
fn atan2_numbers(y: Real, x: Real) -> Real {
    let is_zero = |v: Real| v.estimate() == (0.0, 0.0);
    if !is_zero(y) {
        return y.map2("ATG", x, atan2_degrees, atan2_ends);
    }
    let minus_zero = |v: Real| is_zero(v) && v.value() == 0.0 && v.value().is_sign_negative();
    let side = if minus_zero(x) { Real::from(-1i64) } else { x };
    let above = Real::from(0i64).map2("ATG", side, atan2_degrees, atan2_ends);
    let angle = if minus_zero(y) { -above } else { above };
    let value = atan2_degrees(y.value(), x.value());
    let round_off = |v: Real| is_zero(v) && v.value() != 0.0;
    if (round_off(y) || round_off(x)) && (value - angle.estimate().0).abs() > 1.0 {
        let source = Source::of(&("ATG of round-off", angle.identity(), value.to_bits()));
        return Real::from_parts(value, Decimal::ONE, Some(Base { value, error: f64::INFINITY, source }));
    }
    Real::from_parts(value, angle.scale(), angle.base())
}

/// `ATG Y (X)`: the two-argument form resolves the quadrant, between numbers or
/// node by node between two fields of one component.
pub fn atan(_: &mut Interp, args: &mut Args) -> Out {
    if let [Some(Value::NodeField(y)), Some(Value::NodeField(x))] =
        [0, 1].map(|i| args.items.get(i).map(|i| &i.value))
    {
        let out = atan_fields(y, x)?;
        args.remove(0);
        args.remove(0);
        return Ok(vec![Value::NodeField(Rc::new(out))]);
    }
    if let [Some(y), Some(x)] = [0, 1].map(|i| args.items.get(i).and_then(|i| exact_number(&i.value))) {
        args.remove(0);
        args.remove(0);
        return Ok(vec![Value::Real(atan2_numbers(y, x))]);
    }
    let atan = |x: f64| x.atan().to_degrees();
    function(args, "ATG", atan, monotonic(atan, f64::NEG_INFINITY, f64::INFINITY))
}

fn atan_fields(y: &NodeField, x: &NodeField) -> Result<NodeField> {
    let ([(name, y_values)], [(_, x_values)]) = (y.comps.as_slice(), x.comps.as_slice()) else {
        return Err(Error::operand("ATG de deux champs : une composante chacun"));
    };
    if y_values.len() != x_values.len() {
        return Err(Error::value("ATG : les deux champs n'ont pas les memes noeuds"));
    }
    let values = y_values
        .iter()
        .map(|(n, &v)| match x_values.get(n) {
            Some(&u) => Ok((*n, atan2_degrees(v, u))),
            None => Err(Error::value("ATG : les deux champs n'ont pas les memes noeuds")),
        })
        .collect::<Result<_>>()?;
    Ok(NodeField::scalar(name, values, y.nature))
}

pub fn exp(_: &mut Interp, args: &mut Args) -> Out {
    function(args, "EXP", f64::exp, monotonic(f64::exp, f64::NEG_INFINITY, f64::INFINITY))
}

pub fn log(_: &mut Interp, args: &mut Args) -> Out {
    function(args, "LOG", f64::ln, monotonic(f64::ln, 0.0, f64::INFINITY))
}

pub fn sqrt(_: &mut Interp, args: &mut Args) -> Out {
    apply(args, f64::sqrt, Real::sqrt)
}

fn parse_real(text: &str) -> Result<Real> {
    Real::literal(&text.trim().to_uppercase().replace('D', "E"))
        .filter(|v| v.value().is_finite())
        .ok_or_else(|| Error::value(format!("'{text}' n'est pas un nombre")))
}

/// How `ENTI` turns a real into an integer.
#[derive(Clone, Copy)]
enum Rounding {
    /// Toward zero, the default.
    Truncate,
    Floor,
    Ceil,
    /// To the nearest, halves away from zero.
    Nearest,
}

impl Rounding {
    fn apply(self, v: f64) -> Result<i64> {
        if !v.is_finite() {
            return Err(Error::value("ENTI : valeur non finie"));
        }
        let r = match self {
            Self::Truncate => v.trunc(),
            Self::Floor => v.floor(),
            Self::Ceil => v.ceil(),
            Self::Nearest => v.round(),
        };
        // -2^63 is an ENTIER, 2^63 is not; both bounds are exact doubles.
        const LIMIT: f64 = 9_223_372_036_854_775_808.0;
        if (-LIMIT..LIMIT).contains(&r) { Ok(r as i64) } else { Err(arithmetic("debordement d'ENTIER")) }
    }

    /// A number written in a MOT, rounded from its digits: its double could
    /// stand on the other side of an ENTIER bound.
    fn word(self, text: &str) -> Result<i64> {
        let not_a_number = || Error::value(format!("'{text}' n'est pas un nombre"));
        let overflow = || Error::value(format!("ENTI : debordement d'ENTIER pour '{text}'"));
        let upper = text.trim().to_uppercase().replace('D', "E");
        let (mantissa, exponent) = upper.split_once('E').unwrap_or((&upper, "0"));
        let negative = mantissa.starts_with('-');
        let mantissa = mantissa.strip_prefix(['+', '-']).unwrap_or(mantissa);
        let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
        let size = exponent.strip_prefix(['+', '-']).unwrap_or(exponent);
        let numeric = |s: &str| s.bytes().all(|b| b.is_ascii_digit());
        if whole.len() + fraction.len() == 0
            || size.is_empty()
            || ![whole, fraction, size].into_iter().all(numeric)
        {
            return Err(not_a_number());
        }
        let size = size.parse::<i64>().unwrap_or(i64::MAX);
        let exponent = if exponent.starts_with('-') { -size } else { size };
        let all = [whole, fraction].concat();
        let digits = all.trim_start_matches('0').as_bytes();
        if digits.is_empty() {
            return Ok(0);
        }
        // Number of digits before the point.
        let point = exponent.saturating_add(digits.len() as i64 - fraction.len() as i64);
        // 10^19 is beyond every ENTIER.
        if point > 19 {
            return Err(overflow());
        }
        let digit = |k: i64| usize::try_from(k).ok().and_then(|k| digits.get(k)).map_or(0, |d| d - b'0');
        let whole = (0..point).fold(0_i128, |n, k| 10 * n + i128::from(digit(k)));
        let after = usize::try_from(point).unwrap_or(0).min(digits.len());
        let inexact = digits[after..].iter().any(|&d| d != b'0');
        let away = match self {
            Self::Truncate => false,
            Self::Floor => negative && inexact,
            Self::Ceil => !negative && inexact,
            Self::Nearest => point >= 0 && digit(point) >= 5,
        };
        let magnitude = whole + i128::from(away);
        i64::try_from(if negative { -magnitude } else { magnitude }).map_err(|_| overflow())
    }
}

/// `ENTI ('TRONCATURE' | 'INFERIEUR' | 'SUPERIEUR' | 'PROCHE') OBJ`.
pub fn to_int(_: &mut Interp, args: &mut Args) -> Out {
    let mode = match args.keyword(&["TRON", "INFE", "SUPE", "PROC"]) {
        Some("INFE") => Rounding::Floor,
        Some("SUPE") => Rounding::Ceil,
        Some("PROC") => Rounding::Nearest,
        _ => Rounding::Truncate,
    };
    let item = args.pop().ok_or_else(|| args.missing("FLOTTANT"))?;
    let list = |v: Vec<i64>| Value::Ints(Rc::new(v));
    Ok(vec![match &item.value {
        Value::Int(v) => Value::Int(*v),
        Value::Real(v) => Value::Int(mode.apply(v.value())?),
        Value::Word(w) => Value::Int(mode.word(w)?),
        Value::Ints(v) => Value::Ints(v.clone()),
        Value::Reals(v) => list(v.iter().map(|&x| mode.apply(x)).collect::<Result<_>>()?),
        Value::Words(v) => list(v.iter().map(|w| mode.word(w)).collect::<Result<_>>()?),
        Value::NodeField(field) => {
            let mut out = (**field).clone();
            for value in out.comps.iter_mut().flat_map(|(_, values)| values.values_mut()) {
                *value = mode.apply(*value)? as f64;
            }
            Value::NodeField(Rc::new(out))
        }
        _ => return Err(Error::operand(format!("conversion impossible de {}", item.describe()))),
    }])
}

pub fn to_real(_: &mut Interp, args: &mut Args) -> Out {
    let item = args.pop().ok_or_else(|| args.missing("ENTIER"))?;
    Ok(vec![match &item.value {
        Value::Int(v) => Value::Real((*v).into()),
        Value::Real(v) => Value::Real(*v),
        Value::Word(w) => Value::Real(parse_real(w)?),
        Value::Reals(v) => Value::Reals(v.clone()),
        Value::Ints(v) => Value::Reals(Rc::new(v.iter().map(|&x| x as f64).collect())),
        _ => return Err(Error::operand(format!("conversion impossible de {}", item.describe()))),
    }])
}

pub fn maximum(_: &mut Interp, args: &mut Args) -> Out {
    extremum(args, Ordering::Greater)
}

pub fn minimum(_: &mut Interp, args: &mut Args) -> Out {
    extremum(args, Ordering::Less)
}

/// The value that compares as `wanted` to all the others. Several numbers give
/// one of them, as written; two lists of one length give a list, rank by rank.
fn extremum(args: &mut Args, wanted: Ordering) -> Out {
    let better = |new: f64, best: f64| new.partial_cmp(&best) == Some(wanted);
    let absolute = args.keyword(&["ABS"]).is_some();
    let measure = |v: f64| if absolute { v.abs() } else { v };
    let filter = args.keyword(&["AVEC", "SANS"]);
    let names = args.words();
    let kept = |name: &str| match (&names, filter) {
        (None, _) => true,
        (Some(list), Some("SANS")) => !list.iter().any(|n| n.trim_end() == name),
        (Some(list), _) => list.iter().any(|n| n.trim_end() == name),
    };
    let best = |values: &mut dyn Iterator<Item = f64>| {
        values
            .map(measure)
            .reduce(|a, b| if better(b, a) { b } else { a })
            .ok_or_else(|| Error::value("objet vide : pas d'extremum"))
    };
    let item = args.pop().ok_or_else(|| args.missing("CHPOINT, MCHAML, LISTREEL ou LISTENTI"))?;
    let integer = |a: i64, b: i64| {
        let size = |v: i64| if absolute { i128::from(v).abs() } else { i128::from(v) };
        if size(b).cmp(&size(a)) == wanted { b } else { a }
    };
    let result = match &item.value {
        Value::Int(_) | Value::Real(_) if args.items.iter().any(|i| exact_number(&i.value).is_some()) => {
            let mut best = item.value.clone();
            while let Some(at) = args.items.iter().position(|i| exact_number(&i.value).is_some()) {
                let next = args.remove(at).value;
                if order_measures(&next, &best, absolute) == Some(wanted) {
                    best = next;
                }
            }
            // Only the number kept has to fit once its sign is dropped.
            match best {
                Value::Int(v) if absolute => {
                    Value::Int(v.checked_abs().ok_or_else(|| arithmetic("debordement d'ENTIER"))?)
                }
                Value::Real(v) if absolute => Value::Real(v.magnitude()),
                other => other,
            }
        }
        Value::NodeField(f) => {
            let mut values = f.comps.iter().filter(|c| kept(&c.0)).flat_map(|c| c.1.values().copied());
            Value::real(best(&mut values)?)
        }
        Value::ElemField(f) => {
            let comps = f.zones.iter().flat_map(|z| &z.comps);
            let mut values = comps.filter(|c| kept(&c.0)).flat_map(|c| c.1.iter().copied());
            Value::real(best(&mut values)?)
        }
        Value::Reals(list) => match args.reals() {
            Some(other) => {
                same_length(list.len(), other.len())?;
                let pick = |(&a, &b): (&f64, &f64)| {
                    let (a, b) = (measure(a), measure(b));
                    if better(b, a) { b } else { a }
                };
                Value::Reals(Rc::new(list.iter().zip(other.iter()).map(pick).collect()))
            }
            None => Value::real(best(&mut list.iter().copied())?),
        },
        Value::Ints(list) => {
            let size = |v: i64| match v.checked_abs() {
                Some(size) if absolute => Ok(size),
                None if absolute => Err(arithmetic("debordement d'ENTIER")),
                _ => Ok(v),
            };
            match args.ints() {
                Some(other) => {
                    same_length(list.len(), other.len())?;
                    let picked = list.iter().zip(other.iter()).map(|(&a, &b)| size(integer(a, b)));
                    Value::Ints(Rc::new(picked.collect::<Result<_>>()?))
                }
                None => {
                    let best = list.iter().copied().reduce(integer);
                    Value::Int(size(best.ok_or_else(|| Error::value("objet vide : pas d'extremum"))?)?)
                }
            }
        }
        _ => return Err(Error::operand(format!("pas d'extremum pour {}", item.describe()))),
    };
    Ok(vec![result])
}

/// `RESU`: sum of a list, or resultant of a field carried by one point.
pub fn resultant(it: &mut Interp, args: &mut Args) -> Out {
    if let Some(list) = args.reals() {
        return Ok(vec![Value::real(list.iter().sum())]);
    }
    if let Some(list) = args.ints() {
        let sum = list.iter().try_fold(0i64, |a, &b| a.checked_add(b));
        return Ok(vec![Value::Int(sum.ok_or_else(|| arithmetic("debordement d'ENTIER"))?)]);
    }
    let field = args.need_node_field()?;
    let support = field.nodes();
    let origin = support.first().map_or([0.0; 3], |&n| it.nodes.xyz(n));
    let carrier = it.nodes.add(origin, 0.0)?;
    let mut out = NodeField::new(Nature::Discrete);
    for (name, values) in &field.comps {
        out.accumulate(name, carrier, values.values().sum());
    }
    Ok(vec![Value::NodeField(Rc::new(out))])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// No value between two numbers is farther from that in the middle than their ends say.
    #[test]
    fn ends_bound_functions_around_the_middle() {
        let asin = |x: f64| x.asin().to_degrees();
        let sqrt = monotonic(f64::sqrt, 0.0, f64::INFINITY);
        let log = monotonic(f64::ln, 0.0, f64::INFINITY);
        let asin_ends = monotonic(asin, -1.0, 1.0);
        type Case<'a> = (fn(f64) -> f64, &'a dyn Fn(f64, f64) -> [f64; 2], f64);
        let functions: [Case; 6] = [
            (sin_degrees, &|a, b| wave_ends(sin_degrees, a, b), 300.0),
            (cos_degrees, &|a, b| wave_ends(cos_degrees, a, b), 300.0),
            (tan_degrees, &tan_ends, 300.0),
            (asin, &asin_ends, 1.0),
            (f64::sqrt, &sqrt, 1.0),
            (f64::ln, &log, 1.0),
        ];
        let within = |error: f64, away: f64| away <= error * (1.0 + 1e-9) + 1e-12;
        let farthest = |ends: &[f64], best: f64| {
            ends.iter()
                .fold(0.0, |m: f64, v| m.max(if v.is_nan() { f64::INFINITY } else { (v - best).abs() }))
        };
        for (f, ends, size) in functions {
            for (i, j) in (-40..=40).flat_map(|i| (0..=40).map(move |j| (i, j))) {
                let (middle, wide) = (f64::from(i) / 40.0 * size, f64::from(j) / 40.0 * size);
                if !f(middle).is_finite() {
                    continue;
                }
                let error = farthest(&ends(middle - wide, middle + wide), f(middle));
                for t in -50..=50 {
                    let v = f(middle + f64::from(t) / 50.0 * wide);
                    if !v.is_nan() {
                        assert!(within(error, (v - f(middle)).abs()), "{middle} {wide}: {v} {error}");
                    }
                }
            }
        }
        let steps = || (-3..=3).map(f64::from);
        for (y, x) in steps().flat_map(|y| steps().map(move |x| (y, x))) {
            for (dy, dx) in (0..4).flat_map(|a| (0..4).map(move |b| (f64::from(a), f64::from(b)))) {
                let best = atan2_degrees(y, x);
                let error = farthest(&atan2_ends([y - dy, y + dy], [x - dx, x + dx]), best);
                for (s, t) in (-10..=10).flat_map(|s| (-10..=10).map(move |t| (s, t))) {
                    let v = atan2_degrees(y + f64::from(s) / 10.0 * dy, x + f64::from(t) / 10.0 * dx);
                    assert!(within(error, (v - best).abs()), "{y} {x} {dy} {dx}: {v} {error}");
                }
            }
        }
    }
}
