//! `POSI`: position of one or several items in a list.

use crate::args::{Args, Item, number, short};
use crate::eval::Interp;
use gibiane_core::{ElemKind, Error, Mesh, NodeId, Result, Value};
use std::rc::Rc;

/// Positions, from 1, of every occurrence of `wanted`, at most `limit`.
fn places<T>(list: &[T], limit: usize, same: impl Fn(&T) -> bool) -> Vec<i64> {
    list.iter().enumerate().filter(|(_, v)| same(v)).take(limit).map(|(i, _)| i as i64 + 1).collect()
}

fn word_of(item: &Item) -> Option<String> {
    item.as_word().map(short)
}

/// The nodes of a mesh of points, in order.
fn points(mesh: &Mesh) -> Result<Vec<NodeId>> {
    if mesh.filled().any(|z| z.kind != ElemKind::Poi1) {
        return Err(Error::operand("POSI : le MAILLAGE doit etre compose de POI1"));
    }
    Ok(mesh.filled().flat_map(|z| z.conn.iter().copied()).collect())
}

/// `POSI OBJET2 'DANS' OBJET3 (FLOT1 | 'NOCA') ('TOUS')`. The operands are read
/// in the order of the notice.
pub fn position(_: &mut Interp, args: &mut Args) -> Result<Vec<Value>> {
    // The item sought stands first, and may itself be the word `DANS`.
    let at = (1..args.items.len())
        .find(|&i| word_of(&args.items[i]).as_deref() == Some("DANS"))
        .ok_or_else(|| args.missing("MOT (DANS)"))?;
    if at + 1 >= args.items.len() {
        return Err(Error::operand("POSI : on attend OBJET 'DANS' LISTE"));
    }
    let wanted = args.remove(at - 1);
    args.remove(at - 1);
    let list = args.remove(at - 1);
    let next = at - 1;
    let tolerance = match args.items.get(next).and_then(number) {
        Some(t) => {
            args.remove(next);
            if !matches!(list.value, Value::Reals(_)) {
                return Err(Error::operand("POSI : un critere n'est admis qu'avec un LISTREEL"));
            }
            if !(t.is_finite() && t >= 0.0) {
                return Err(Error::value(format!("POSI : critere negatif ou non fini : {t}")));
            }
            Some(t)
        }
        None => None,
    };
    let (mut all, mut nocase) = (false, false);
    while let Some(word) = args.items.get(next).and_then(word_of) {
        match word.as_str() {
            "TOUS" if !all => all = true,
            "NOCA" if !nocase => nocase = true,
            _ => return Err(Error::unsupported(format!("POSI : option {word}"))),
        }
        args.remove(next);
    }
    if let Some(extra) = args.items.first() {
        return Err(Error::operand(format!("POSI : operande en trop : {}", extra.describe())));
    }
    if nocase && !matches!(list.value, Value::Words(_) | Value::Word(_)) {
        return Err(Error::operand("POSI : NOCA ne s'applique qu'aux mots"));
    }
    let limit = if all { usize::MAX } else { 1 };
    // Without `TOUS`, a relative criterion: a few digits of the last place.
    let close = |a: f64, b: f64| {
        a == b || (a - b).abs() <= tolerance.unwrap_or(4.0 * f64::EPSILON * a.abs().max(b.abs()))
    };
    let case = |w: &str| if nocase { w.to_lowercase() } else { w.to_owned() };
    // The blanks at the end of an item of a list only fill it, as for `EGA` and `MOTS`.
    let fold = |w: &str| case(w.trim_end());
    let word = |list: &[String], w: &str, limit| {
        let w = fold(w);
        places(list, limit, |v| fold(v) == w)
    };
    // One item gives its positions; a list gives the first position of each.
    let (found, single): (Vec<i64>, bool) = match (&wanted.value, &list.value) {
        (Value::Int(n), Value::Ints(l)) => (places(l, limit, |v| v == n), true),
        (Value::Real(x), Value::Reals(l)) => (places(l, limit, |&v| close(x.value(), v)), true),
        (Value::Word(w), Value::Words(l)) => (word(l, w, limit), true),
        // Positions of the characters where the word starts. Blanks are characters.
        (Value::Word(w), Value::Word(text)) => {
            if w.is_empty() {
                return Err(Error::value("POSI : mot vide"));
            }
            // One by one: some letters change their length with their case.
            let letters = |w: &str| w.chars().map(|c| case(c.encode_utf8(&mut [0; 4]))).collect::<Vec<_>>();
            let (w, text) = (letters(w), letters(text));
            let starts: Vec<&[String]> = text.windows(w.len()).collect();
            (places(&starts, limit, |start| **start == *w), true)
        }
        (Value::Point(p), Value::Mesh(m)) => (places(&points(m)?, limit, |v| v == p), true),
        (Value::Ints(x), Value::Ints(l)) if !all => {
            (x.iter().map(|n| places(l, 1, |v| v == n).first().copied().unwrap_or(0)).collect(), false)
        }
        (Value::Reals(x), Value::Reals(l)) if !all => {
            (x.iter().map(|&x| places(l, 1, |&v| close(x, v)).first().copied().unwrap_or(0)).collect(), false)
        }
        (Value::Words(x), Value::Words(l)) if !all => {
            (x.iter().map(|w| word(l, w, 1).first().copied().unwrap_or(0)).collect(), false)
        }
        (Value::Mesh(x), Value::Mesh(l)) if !all => {
            let l = points(l)?;
            (
                points(x)?.iter().map(|p| places(&l, 1, |v| v == p).first().copied().unwrap_or(0)).collect(),
                false,
            )
        }
        _ => {
            let many = if all { " avec TOUS" } else { "" };
            return Err(Error::operand(format!(
                "POSI : {} dans {} non admis{many}",
                wanted.value.type_name(),
                list.value.type_name()
            )));
        }
    };
    Ok(vec![if single && !all {
        Value::Int(found.first().copied().unwrap_or(0))
    } else {
        Value::Ints(Rc::new(found))
    }])
}
