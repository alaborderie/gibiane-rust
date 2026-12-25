//! Products and diagonals of unassembled matrices.

use crate::model_error;
use crate::modular::{exact_sum, same_place};
use crate::sparse::number_from_products;
use crate::wide::Wide;
use gibiane_core::matrix::{MULTIPLIER, MULTIPLIER_DUAL, dual_of, primal_name, primal_of};
use gibiane_core::{
    Decimal, ElemKind, ElementBlock, Error, Nature, NodeField, NodeId, Real, Result, Source, Species,
    StiffBlock, Stiffness, StiffnessKind, Zone,
};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::rc::Rc;

fn dual(name: &str) -> Result<&'static str> {
    dual_of(name).ok_or_else(|| Error::value(format!("inconnue {name} sans duale")))
}

pub(crate) fn read(field: &NodeField, name: &str, node: NodeId) -> f64 {
    field.comp(name).and_then(|c| c.get(&node)).copied().unwrap_or(0.0)
}

/// `K x` for the elements alone. Unknowns that `x` does not give are zero.
pub fn multiply_elements(matrix: &Stiffness, x: &NodeField) -> Result<NodeField> {
    let mut out = NodeField::new(Nature::Discrete);
    for block in matrix.elements() {
        block.check()?;
        let size = block.dofs.len();
        for (elem, k) in block.support.elements().zip(block.data().chunks_exact(size * size)) {
            let u: Vec<f64> = block.dofs.iter().map(|&(n, name)| read(x, name, elem[n])).collect();
            for (&(n, name), row) in block.dofs.iter().zip(k.chunks_exact(size)) {
                let f: f64 = row.iter().zip(&u).map(|(k, u)| k * u).sum();
                out.accumulate(dual(name)?, elem[n], f);
            }
        }
    }
    Ok(out)
}

/// Sum of the products of one row of `K x`.
#[derive(Clone, Copy, Default)]
struct Row {
    sum: f64,
    lost: f64,
    size: f64,
    /// Some product, or its rounding error, is below the normal numbers.
    underflow: bool,
}

/// Visits each term `(row, coefficient, value of x)` of `K x`, the rows being
/// numbered as they first appear.
fn product_terms(
    matrix: &Stiffness,
    x: &NodeField,
    mut visit: impl FnMut((&'static str, NodeId), f64, f64),
) -> Result<()> {
    for block in matrix.elements() {
        block.check()?;
        let size = block.dofs.len();
        let names = block.dofs.iter().map(|d| dual(d.1)).collect::<Result<Vec<_>>>()?;
        for (elem, k) in block.support.elements().zip(block.data().chunks_exact(size * size)) {
            let u: Vec<f64> = block.dofs.iter().map(|&(n, name)| read(x, name, elem[n])).collect();
            for ((&(n, _), name), row) in block.dofs.iter().zip(&names).zip(k.chunks_exact(size)) {
                for (&k, &u) in row.iter().zip(&u) {
                    visit((name, elem[n]), k, u);
                }
            }
        }
    }
    for c in matrix.constraints() {
        let lambda = read(x, MULTIPLIER, c.multiplier);
        for &(n, name, coef) in &c.terms {
            visit((dual(name)?, n), coef, lambda);
            visit((MULTIPLIER_DUAL, c.multiplier), coef, read(x, name, n));
        }
    }
    Ok(())
}

/// Below this fraction of the sizes of its terms, a compensated sum may have no
/// digit left.
const DOUBTFUL: f64 = 1.0 / (1_u64 << 40) as f64;

/// `K x`, conditions and their multipliers included. Unknowns that `x` does not
/// give are zero. Each row is summed in twice the working precision, and exactly
/// when its terms cancel almost entirely or leave the range of the doubles.
pub fn multiply(matrix: &Stiffness, x: &NodeField) -> Result<NodeField> {
    let mut index = HashMap::<(&'static str, NodeId), usize>::new();
    let mut rows: Vec<((&'static str, NodeId), Row)> = Vec::new();
    // The terms of a row come one after the other.
    let mut current = None;
    product_terms(matrix, x, |at, k, u| {
        let i = match current {
            Some((last, i)) if last == at => i,
            _ => *index.entry(at).or_insert_with(|| {
                rows.push((at, Row::default()));
                rows.len() - 1
            }),
        };
        current = Some((at, i));
        let row = &mut rows[i].1;
        let product = k * u;
        let next = row.sum + product;
        let kept = next - row.sum;
        row.lost += (row.sum - (next - kept)) + (product - kept) + k.mul_add(u, -product);
        row.sum = next;
        row.size += product.abs();
        row.underflow |= k != 0.0 && u != 0.0 && product.abs() < f64::MIN_POSITIVE / f64::EPSILON;
    })?;
    let doubtful = |r: &Row| {
        let total = r.sum + r.lost;
        // Overflow, underflow or cancellation.
        !total.is_finite() || r.underflow || total.abs() < DOUBTFUL * r.size
    };
    let mut exact: HashMap<usize, Vec<(Wide, Wide)>> =
        rows.iter().enumerate().filter(|r| doubtful(&r.1.1)).map(|r| (r.0, Vec::new())).collect();
    if !exact.is_empty() {
        product_terms(matrix, x, |at, k, u| {
            if let Some(terms) = exact.get_mut(&index[&at]) {
                terms.push((k.into(), u.into()));
            }
        })?;
    }
    let mut out = NodeField::new(Nature::Discrete);
    for (i, &((name, node), row)) in rows.iter().enumerate() {
        let value = match exact.get(&i) {
            // Terms that are not numbers have no exact sum.
            Some(terms) if row.size.is_finite() || terms.iter().all(finite) => number_from_products(terms),
            _ => row.sum + row.lost,
        };
        if !value.is_finite() {
            return Err(Error::value(format!("produit RIGIDITE * CHPOINT : composante {name} non finie")));
        }
        out.accumulate(name, node, value);
    }
    Ok(out)
}

fn finite(term: &(Wide, Wide)) -> bool {
    term.0.value().is_finite() && term.1.value().is_finite()
}

/// `x^T A y`
pub fn bilinear(x: &NodeField, matrix: &Stiffness, y: &NodeField) -> Result<f64> {
    let product = multiply(matrix, y)?;
    let mut sum = 0.0;
    for (name, values) in &product.comps {
        let primal =
            primal_of(name).ok_or_else(|| Error::value(format!("composante {name} sans primale")))?;
        sum += values.iter().map(|(&n, f)| f * read(x, primal, n)).sum::<f64>();
    }
    Ok(sum)
}

/// Diagonal terms of the assembled matrix, under the names of the unknowns.
pub fn diagonal(matrix: &Stiffness) -> Result<NodeField> {
    let mut out = NodeField::new(Nature::Diffuse);
    for block in matrix.elements() {
        block.check()?;
        let size = block.dofs.len();
        for (elem, k) in block.support.elements().zip(block.data().chunks_exact(size * size)) {
            for (i, &(n, name)) in block.dofs.iter().enumerate() {
                out.accumulate(name, elem[n], k[i * size + i]);
            }
        }
    }
    Ok(out)
}

/// Diagonal matrix whose terms are the values of a field, named as unknowns or
/// as forces.
pub fn diagonal_matrix(field: &NodeField) -> Result<Stiffness> {
    let mut out = Stiffness::default();
    for (name, values) in &field.comps {
        let primal = primal_name(name)
            .or_else(|| primal_of(name))
            .filter(|n| *n != MULTIPLIER)
            .ok_or_else(|| Error::value(format!("DIAG : {name} n'est pas un nom d'inconnue")))?;
        let support = Zone::new(ElemKind::Poi1, "DEFA", values.keys().copied().collect());
        out.blocks.push(Rc::new(StiffBlock::Elements(ElementBlock::computed(
            Rc::new(support),
            vec![(0, primal)],
            values.values().copied().collect(),
        ))));
        if primal == "T" || Species::of(primal).is_some() {
            out.kind = StiffnessKind::Conductivity;
        }
    }
    if out.blocks.is_empty() {
        return Err(Error::operand("DIAG : champ vide"));
    }
    Ok(out)
}

/// Lumped mass or capacity (Hinton, Rock and Zienkiewicz): in each element the
/// diagonal is scaled to keep the total along each direction, which stays
/// positive on quadratic elements. Rotations follow the translations.
pub fn lump(matrix: &Stiffness) -> Result<Stiffness> {
    if !matches!(matrix.kind, StiffnessKind::Mass | StiffnessKind::Capacity) {
        return Err(model_error("LUMP attend une matrice de MASSE ou de CAPACITE"));
    }
    let mut out = Stiffness { blocks: Vec::new(), kind: matrix.kind };
    for block in matrix.elements() {
        block.check()?;
        let size = block.dofs.len();
        let mut lumped = block.unit.to_vec();
        for (k, l) in block.unit.chunks_exact(size * size).zip(lumped.chunks_exact_mut(size * size)) {
            let mut sums: BTreeMap<&str, (f64, f64)> = BTreeMap::new();
            for (i, &(_, name)) in block.dofs.iter().enumerate().filter(|d| !d.1.1.starts_with('R')) {
                let sum = sums.entry(name).or_default();
                sum.0 += k[i * size + i];
                let same = block.dofs.iter().enumerate().filter(|d| d.1.1 == name);
                sum.1 += same.map(|(j, _)| k[i * size + j]).sum::<f64>();
            }
            let factor = |s: (f64, f64)| if s.0 > 0.0 { s.1 / s.0 } else { 0.0 };
            let mean = sums.values().map(|s| factor(*s)).sum::<f64>() / sums.len().max(1) as f64;
            l.fill(0.0);
            for (i, &(_, name)) in block.dofs.iter().enumerate() {
                l[i * size + i] = k[i * size + i] * sums.get(name).map_or(mean, |s| factor(*s));
            }
        }
        // Point masses stay what they are.
        let same = lumped == *block.unit;
        let source = if same { block.source } else { Source::of(&("LUMP", block.source)) };
        let error = if same { block.error } else { block.error.max(ElementBlock::ROUND_OFF) };
        let lumped = ElementBlock { unit: Rc::new(lumped), error, source, ..block.clone() };
        out.blocks.push(Rc::new(StiffBlock::Elements(lumped)));
    }
    Ok(out)
}

/// `sum(factor * matrix)`, elements only.
pub fn combination(terms: &[(f64, &Stiffness)]) -> Stiffness {
    let mut out = Stiffness::default();
    for (factor, matrix) in terms.iter().filter(|t| t.0 != 0.0) {
        let elements = |b: &Rc<StiffBlock>| matches!(**b, StiffBlock::Elements(_));
        if *factor == 1.0 {
            out.blocks.extend(matrix.blocks.iter().filter(|b| elements(b)).cloned());
        } else {
            out.blocks.extend(matrix.scaled(*factor).blocks.into_iter().filter(elements));
        }
    }
    out
}

/// The conditions of a matrix, without its elements.
pub fn conditions_of(matrix: &Stiffness) -> Stiffness {
    let conditions = |b: &&Rc<StiffBlock>| matches!(***b, StiffBlock::Constraints(_));
    Stiffness { blocks: matrix.blocks.iter().filter(conditions).cloned().collect(), kind: matrix.kind }
}

/// What copies of one element share: where its unit matrix and its scale come
/// from, its unknowns, and the bits of its unit matrix.
type Copied = (Source, Option<Source>, Vec<(NodeId, &'static str)>, Vec<u64>);

#[derive(Default)]
struct Copies {
    scales: Vec<Decimal>,
    /// Block, element, and the row of a spring taken apart.
    parts: Vec<(usize, usize, Option<usize>)>,
}

/// Same matrix, with the exact sum of the scales of the copies of an element that
/// oppose each other: the first copy carries it, the others are zero. So numbers
/// that cancel do it with all the digits they were written with, not with those of
/// their doubles. Copies come from the same computation: equal doubles of different
/// ones stay apart, each with its error. Where some term is negative, what the
/// double of a spring leaves of its written stiffness makes a spring too, so that
/// these digits also cancel with computed terms. Without such terms it is the given
/// matrix.
pub fn with_exact_scales(matrix: &Stiffness) -> Result<Stiffness> {
    let mut groups = HashMap::<Copied, Copies>::new();
    // Unknowns with a negative term.
    let mut opposed = HashSet::new();
    for (at, block) in matrix.blocks.iter().enumerate() {
        let StiffBlock::Elements(block) = &**block else { continue };
        block.check()?;
        let n = block.dofs.len();
        let below = block.scale.estimate().0 < 0.0;
        for (e, (elem, unit)) in block.support.elements().zip(block.unit.chunks_exact(n * n)).enumerate() {
            let mut add = |rows: &[usize], own: Option<usize>| {
                let mean = |r: usize, c: usize| 0.5 * unit[r * n + c] + 0.5 * unit[c * n + r];
                // Zeros have one sign.
                let bits = rows.iter().flat_map(|&r| rows.iter().map(move |&c| (mean(r, c) + 0.0).to_bits()));
                let unknown = |r: usize| (elem[block.dofs[r].0], block.dofs[r].1);
                let against = |r: &usize| if below { mean(*r, *r) > 0.0 } else { mean(*r, *r) < 0.0 };
                opposed.extend(rows.iter().copied().filter(against).map(unknown));
                let unknowns = rows.iter().copied().map(unknown).collect();
                let origin = block.scale.base().map(|b| b.source);
                let copies = groups.entry((block.source, origin, unknowns, bits.collect())).or_default();
                copies.scales.push(block.scale.scale());
                copies.parts.push((at, e, own));
            };
            // Springs along several axes are as many springs.
            if (0..n * n).all(|i| i / n == i % n || unit[i] == 0.0) {
                (0..n).for_each(|i| add(&[i], Some(i)));
            } else {
                let mut rows: Vec<usize> = (0..n).collect();
                rows.sort_by_key(|&r| (elem[block.dofs[r].0], block.dofs[r].1));
                add(&rows, None);
            }
        }
    }
    // Unit matrices of the elements left as they are, and those that carry a sum.
    let mut changed = BTreeMap::<usize, (Vec<f64>, Vec<f64>)>::new();
    let mut rests = BTreeMap::<&str, BTreeMap<NodeId, f64>>::new();
    for ((source, origin, unknowns, bits), Copies { scales, parts }) in groups {
        let some = |sign: fn(&i128) -> bool| scales.iter().any(|s| sign(&s.digits()));
        let cancel = some(|d| *d > 0) && some(|d| *d < 0);
        let written = source == Source::DATA && origin.is_none() && bits == [1f64.to_bits()];
        let alone = match unknowns[..] {
            [unknown] if written && opposed.contains(&unknown) => Some(unknown),
            _ => None,
        };
        if !cancel && alone.is_none() {
            continue;
        }
        let (mut left, rest) = Decimal::sum_and_rest(&scales);
        if let Some((node, name)) = alone.filter(|_| rest != 0.0) {
            rests.entry(name).or_default().insert(node, rest);
        }
        for (at, e, own) in parts {
            let StiffBlock::Elements(block) = &*matrix.blocks[at] else { continue };
            let n = block.dofs.len();
            let (kept, carried) =
                changed.entry(at).or_insert_with(|| (block.unit.to_vec(), vec![0.0; block.unit.len()]));
            for i in own.map_or(0..n * n, |i| i * n + i..i * n + i + 1).map(|i| e * n * n + i) {
                kept[i] = 0.0;
                carried[i] = left * block.unit[i];
            }
            left = 0.0;
        }
    }
    let mut out = matrix.clone();
    for (at, (kept, carried)) in changed {
        if let StiffBlock::Elements(block) = &*matrix.blocks[at] {
            // The double of a sum of written springs is exact with its rest.
            let written = block.error == 0.0 && block.scale.base().is_none();
            let carried = ElementBlock {
                unit: Rc::new(carried),
                scale: block
                    .scale
                    .base()
                    .map_or(1.into(), |b| Real::from_parts(b.value, Decimal::ONE, Some(b))),
                error: if written { 0.0 } else { block.error + f64::EPSILON },
                ..block.clone()
            };
            out.blocks[at] =
                Rc::new(StiffBlock::Elements(ElementBlock { unit: Rc::new(kept), ..block.clone() }));
            out.blocks.push(Rc::new(StiffBlock::Elements(carried)));
        }
    }
    for (name, rests) in rests {
        let (nodes, data) = rests.into_iter().unzip();
        let support = Rc::new(Zone::new(ElemKind::Poi1, "DEFA", nodes));
        let one = ElementBlock::computed(support, vec![(0, name)], data);
        out.blocks.push(Rc::new(StiffBlock::Elements(ElementBlock {
            error: 0.0,
            source: Source::DATA,
            ..one
        })));
    }
    Ok(out)
}

/// Terms at the same place may be this many times larger than what is left of
/// their row: the last digits of the sum are then lost, but not more.
const CANCELLED: f64 = 100.0;

/// Same matrix, for which sums in `f64` give the exact coefficients but for their
/// last digits, whatever the order of the elements. It is the given one unless
/// elements cancel each other; else each coefficient makes an element, and the
/// unknowns stay, even with nothing left on them.
pub fn without_cancellation(matrix: &Stiffness) -> Result<Stiffness> {
    let (mut rank, mut unknowns, mut terms) = (HashMap::new(), Vec::new(), Vec::new());
    for block in matrix.elements() {
        block.check()?;
        let size = block.dofs.len();
        for (elem, k) in block.support.elements().zip(block.data().chunks_exact(size * size)) {
            let place = |&(n, name): &(usize, &'static str)| {
                *rank.entry((elem[n], name)).or_insert_with(|| {
                    unknowns.push((elem[n], name));
                    unknowns.len() - 1
                })
            };
            let at: Vec<usize> = block.dofs.iter().map(place).collect();
            for (&i, row) in at.iter().zip(k.chunks_exact(size)) {
                terms.extend(at.iter().zip(row).filter(|t| *t.1 != 0.0).map(|(&j, &v)| (i, j, v)));
            }
        }
    }
    terms.sort_by_key(|t| (t.0, t.1));
    let mut sums = BTreeMap::new();
    let mut rows = vec![(0.0f64, 0.0f64); unknowns.len()];
    for group in terms.chunk_by(same_place) {
        let (i, j, _) = group[0];
        let sum = exact_sum(group.iter().map(|t| t.2));
        let (given, left) = &mut rows[i];
        *given = given.max(group.iter().map(|t| t.2.abs()).sum());
        *left = left.max(sum.abs());
        sums.insert((i, j), sum);
    }
    if rows.iter().all(|&(given, left)| given <= CANCELLED * left) {
        return Ok(matrix.clone());
    }
    // Nodes and terms of the new elements, by their unknowns.
    let mut shares = BTreeMap::<Vec<(usize, &str)>, (Vec<NodeId>, Vec<f64>)>::new();
    let sum = |i, j| sums.get(&(i, j)).copied().unwrap_or(0.0);
    for (i, &(node, name)) in unknowns.iter().enumerate() {
        let (nodes, data) = shares.entry(vec![(0, name)]).or_default();
        nodes.push(node);
        data.push(sum(i, i));
    }
    // Each pair once, even when only one of its two coefficients remains.
    for &(i, j) in sums.keys().filter(|&&(i, j)| i < j || i > j && !sums.contains_key(&(j, i))) {
        let ((a, first), (b, second)) = (unknowns[i], unknowns[j]);
        let (nodes, data) = shares.entry(vec![(0, first), (usize::from(a != b), second)]).or_default();
        nodes.push(a);
        if a != b {
            nodes.push(b);
        }
        data.extend([0.0, sum(i, j), sum(j, i), 0.0]);
    }
    let mut out = conditions_of(matrix);
    for (dofs, (nodes, data)) in shares {
        let kind = if dofs.iter().any(|d| d.0 == 1) { ElemKind::Seg2 } else { ElemKind::Poi1 };
        let support = Rc::new(Zone::new(kind, "DEFA", nodes));
        out.blocks.push(Rc::new(StiffBlock::Elements(ElementBlock::computed(support, dofs, data))));
    }
    Ok(out)
}

/// Euclidean norm over every component.
pub fn norm(field: &NodeField) -> f64 {
    field.comps.iter().flat_map(|c| c.1.values()).map(|v| v * v).sum::<f64>().sqrt()
}
