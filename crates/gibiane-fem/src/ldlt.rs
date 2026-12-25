//! Multifrontal `L D L'` factorisation of sparse symmetric matrices.
//!
//! `D` has blocks of order one and two, chosen by threshold pivoting inside
//! each front. A column without an acceptable pivot is passed on to the parent
//! front. That is what makes the zero diagonal of the multiplier rows harmless,
//! so no penalty or diagonal perturbation is ever added.

use crate::sparse::{Csr, Front, elimination_fronts, independent_systems};
use gibiane_core::{Error, Result};

/// Factors larger than this are refused (8 bytes per entry).
const MAX_ENTRIES: usize = 250_000_000;

/// Pivots are compared with the unit-scaled matrix entries.
const SINGULAR_PIVOT: f64 = 1e-13;

/// Largest accepted growth of the factor is the inverse of this.
const THRESHOLD: f64 = 0.01;

/// Columns eliminated before the rest of a front is updated.
const PANEL: usize = 48;

/// Rows updated at a time.
const ROWS: usize = 192;

/// Diagonal block of `D`, starting at a column of its front.
#[derive(Clone, Copy)]
enum Pivot {
    One(f64),
    /// First diagonal term, coupling, second diagonal term.
    Two(f64, f64, f64),
}

impl Pivot {
    fn size(self) -> usize {
        match self {
            Self::One(_) => 1,
            Self::Two(..) => 2,
        }
    }

    fn negatives(self) -> usize {
        match self {
            Self::One(d) => usize::from(d < 0.0),
            Self::Two(a, b, c) if a * c - b * b < 0.0 => 1,
            Self::Two(a, ..) => 2 * usize::from(a < 0.0),
        }
    }

    /// Solution of the block for one second member.
    fn solve(self, x: f64, y: f64) -> (f64, f64) {
        match self {
            Self::One(d) => (x / d, 0.0),
            Self::Two(a, b, c) => {
                let det = a * c - b * b;
                ((c * x - b * y) / det, (a * y - b * x) / det)
            }
        }
    }
}

/// Eliminated columns of one front.
struct Factor {
    /// Unknowns: the eliminated ones, then the ones they are coupled to.
    rows: Vec<usize>,
    pivots: Vec<Pivot>,
    /// One column of `L` per eliminated unknown; only the part below the
    /// diagonal block is meaningful.
    columns: Vec<f64>,
}

/// An unknown that one equation gives alone, or from others given before it: a
/// blocked displacement. The parts of a structure on both sides of it are
/// independent. Substituted before the elimination, it lets no rounding through
/// from a part to another, whose values may be much smaller.
struct Given {
    /// Equation, of zero diagonal, that gives it.
    row: usize,
    unknown: usize,
    coef: f64,
    /// Its scaled coefficients in the other equations, its own included.
    column: Vec<(usize, f64)>,
}

/// A smaller scaled coefficient may be a rounding residue.
const GIVES: f64 = 1e-3;

/// Unknowns given in turn, and the matrix without them: only the coefficient that
/// gives each one is left, which keeps the inertia.
fn substitute(a: &Csr, scale: &[f64]) -> (Vec<Given>, Option<Csr>) {
    let row = |i: usize| a.row(i).filter(|t| t.1 != 0.0);
    // Unknowns of each equation not given yet.
    let mut left: Vec<usize> = (0..a.len()).map(|i| row(i).count()).collect();
    let mut given = vec![false; a.len()];
    let mut used = vec![false; a.len()];
    let mut out: Vec<Given> = Vec::new();
    let mut giving = Vec::new();
    let mut pending: Vec<usize> = (0..a.len()).rev().filter(|&i| left[i] == 1).collect();
    while let Some(i) = pending.pop() {
        let Some((u, v)) = row(i).find(|t| !given[t.0]) else { continue };
        let coef = v * scale[i] * scale[u];
        // One equation gives one unknown, and the unknown of a multiplier row
        // is not itself such a row.
        if u == i || given[i] || used[u] || coef.abs() < GIVES || row(i).any(|t| t.0 == i) {
            continue;
        }
        (given[u], used[i]) = (true, true);
        let column = row(u).filter(|t| t.0 != i).map(|(j, v)| (j, v * scale[u] * scale[j])).collect();
        giving.extend([(i, u, v), (u, i, v)]);
        out.push(Given { row: i, unknown: u, coef, column });
        for (j, _) in row(u) {
            left[j] -= 1;
            if left[j] == 1 {
                pending.push(j);
            }
        }
    }
    if out.is_empty() {
        return (out, None);
    }
    let mut triplets: Vec<_> = (0..a.len())
        .filter(|&i| !given[i])
        .flat_map(|i| a.row(i).filter(|t| !given[t.0]).map(move |(j, v)| (i, j, v)))
        .filter(|t| !used[t.0] && !used[t.1])
        .collect();
    triplets.extend(giving);
    let rest = Csr::from_triplets(a.len(), &triplets);
    (out, Some(rest))
}

/// Factorised matrix `d A d = P L D L' P'`, once the given unknowns are out.
pub struct Ldlt {
    given: Vec<Given>,
    /// Independent part of each unknown, and how many there are. A given unknown
    /// and its equation are one of their own.
    parts: (Vec<usize>, usize),
    factors: Vec<Factor>,
    scale: Vec<f64>,
    negatives: usize,
}

/// Index of the unknown at which elimination broke down.
#[derive(Debug)]
pub struct SingularAt(pub usize);

/// What a front hands over to its parent: the columns it could not eliminate
/// and the coupled unknowns, with the lower part of their matrix by columns.
struct Contribution {
    rows: Vec<usize>,
    /// How many of `rows`, at the start, are delayed columns.
    delayed: usize,
    lower: Vec<f64>,
}

impl Ldlt {
    pub fn new(a: &Csr) -> Result<std::result::Result<Self, SingularAt>> {
        Self::with_scale(a, a.equilibration())
    }

    /// Factorises `a` with a `scale` that brings its rows near 1.
    pub fn with_scale(a: &Csr, scale: Vec<f64>) -> Result<std::result::Result<Self, SingularAt>> {
        let (given, rest) = substitute(a, &scale);
        let a = rest.as_ref().unwrap_or(a);
        let fronts = elimination_fronts(a);
        let factor = |f: &Front| f.columns.len() * (f.columns.len() + f.rows.len());
        let entries = fronts.iter().map(factor).sum::<usize>()
            + fronts.iter().map(|f| f.rows.len().pow(2)).max().unwrap_or(0);
        if entries > MAX_ENTRIES {
            return Err(Error::value(format!(
                "systeme trop grand pour le solveur direct : {} inconnues, {entries} termes",
                a.len()
            )));
        }
        Ok(Self::factorise(a, scale, given, &fronts))
    }

    fn factorise(
        a: &Csr,
        scale: Vec<f64>,
        given: Vec<Given>,
        fronts: &[Front],
    ) -> std::result::Result<Self, SingularAt> {
        let n = a.len();
        let mut home = vec![0; n];
        for (f, front) in fronts.iter().enumerate() {
            front.columns.iter().for_each(|&c| home[c] = f);
        }
        let mut waiting: Vec<Vec<Contribution>> = fronts.iter().map(|_| Vec::new()).collect();
        let mut local = vec![0; n];
        let parts = independent_systems(a);
        let mut out = Self { given, parts, factors: Vec::with_capacity(fronts.len()), scale, negatives: 0 };
        for (f, front) in fronts.iter().enumerate() {
            let children = std::mem::take(&mut waiting[f]);
            let mut work = Assembly::new(front, &children);
            work.rows.iter().enumerate().for_each(|(i, &r)| local[r] = i);
            for &c in &front.columns {
                for (j, v) in a.row(c).filter(|&(j, _)| home[j] >= f) {
                    work.full[local[c] * work.size + local[j]] += v * out.scale[c] * out.scale[j];
                }
            }
            for child in children {
                work.extend_add(&child, &local);
            }
            let (factor, rest) = work.eliminate()?;
            out.negatives += factor.pivots.iter().map(|p| p.negatives()).sum::<usize>();
            match (front.parent, rest.rows.first()) {
                (Some(p), Some(_)) => waiting[p].push(rest),
                (None, Some(&stuck)) => return Err(SingularAt(stuck)),
                (_, None) => {}
            }
            out.factors.push(factor);
        }
        Ok(out)
    }

    /// Number of negative eigenvalues of the matrix.
    pub fn negatives(&self) -> usize {
        self.negatives
    }

    /// The diagonal `d`.
    pub fn scale(&self) -> &[f64] {
        &self.scale
    }

    pub fn solve(&self, rhs: &[f64]) -> Vec<f64> {
        let mut x = self.solve_scaled(rhs.iter().zip(&self.scale).map(|(b, s)| b * s).collect());
        x.iter_mut().zip(&self.scale).for_each(|(v, s)| *v *= s);
        x
    }

    /// Largest `change` relative to `x`, both solutions of `d A d x = rhs`, in the
    /// whole or in an independent part if it is worse there. The given values
    /// around a part count for its size: it may be at rest between them.
    pub fn relative_change(&self, change: &[f64], x: &[f64]) -> f64 {
        let (part, count) = &self.parts;
        let ratio = |change: f64, size: f64| if size > 0.0 { change / size } else { 0.0 };
        let largest = |y: &[f64]| {
            let mut out = vec![0.0; *count];
            y.iter().zip(part).for_each(|(v, &p)| out[p] = v.abs().max(out[p]));
            out
        };
        let (changes, mut sizes) = (largest(change), largest(x));
        let whole =
            ratio(changes.iter().copied().fold(0.0, f64::max), sizes.iter().copied().fold(0.0, f64::max));
        let mut own = vec![true; *count];
        for g in &self.given {
            own[part[g.unknown]] = false;
            for &(j, _) in &g.column {
                sizes[part[j]] = x[g.unknown].abs().max(sizes[part[j]]);
            }
        }
        let parts = (0..*count).filter(|&p| own[p]).map(|p| ratio(changes[p], sizes[p]));
        parts.fold(whole, f64::max)
    }

    /// Solution `x` of `d A d x = rhs`.
    pub fn solve_scaled(&self, rhs: Vec<f64>) -> Vec<f64> {
        let mut x = rhs;
        // In each equation, what the unknowns given earlier leave.
        let values: Vec<f64> = self.given.iter().map(|g| g.take_out(&mut x)).collect();
        let closing: Vec<f64> = self.given.iter().map(|g| std::mem::take(&mut x[g.unknown])).collect();
        let mut at = Vec::new();
        for f in &self.factors {
            at.clear();
            at.extend(f.rows.iter().map(|&r| x[r]));
            f.for_each_block(|k, pivot, one, two| {
                let below = &mut at[k..];
                let (head, rest) = below.split_at_mut(pivot.size());
                let (a, b) = (head[0], head.get(1).copied().unwrap_or(0.0));
                for ((v, l), m) in rest.iter_mut().zip(one).zip(two) {
                    *v -= a * l + b * m;
                }
                let (a, b) = pivot.solve(a, b);
                head[0] = a;
                if let Some(second) = head.get_mut(1) {
                    *second = b;
                }
            });
            f.rows.iter().zip(&at).for_each(|(&r, v)| x[r] = *v);
        }
        for f in self.factors.iter().rev() {
            at.clear();
            at.extend(f.rows.iter().map(|&r| x[r]));
            f.for_each_block_reversed(|k, pivot, one, two| {
                let (head, rest) = at[k..].split_at_mut(pivot.size());
                head[0] -= rest.iter().zip(one).map(|(v, l)| v * l).sum::<f64>();
                if let Some(second) = head.get_mut(1) {
                    *second -= rest.iter().zip(two).map(|(v, l)| v * l).sum::<f64>();
                }
            });
            f.rows.iter().zip(&at).for_each(|(&r, v)| x[r] = *v);
        }
        // The multipliers close the equations of the unknowns they give, those
        // of the last ones first. The given values are already out of them.
        for (g, closing) in self.given.iter().zip(closing).rev() {
            let rest = g.column.iter().map(|&(j, v)| v * x[j]).sum::<f64>();
            x[g.row] = (closing - rest) / g.coef;
        }
        self.given.iter().zip(values).for_each(|(g, value)| x[g.unknown] = value);
        x
    }

    /// Computes the given unknowns and their multipliers again in the solution `x`
    /// of `a x = rhs`, the same system in units where its coefficients are exact.
    /// The scaled ones are rounded: a small force left by large ones that cancel
    /// is lost in the multiplier that gathers them.
    pub fn close(&self, a: &Csr, rhs: &[f64], x: &mut [f64]) {
        self.given.iter().for_each(|g| x[g.unknown] = a.solve_row(g.row, g.unknown, rhs, x));
        self.given.iter().rev().for_each(|g| x[g.row] = a.solve_row(g.unknown, g.row, rhs, x));
    }
}

impl Given {
    /// Its value, taken out of the second member of the equations.
    fn take_out(&self, rhs: &mut [f64]) -> f64 {
        let value = std::mem::take(&mut rhs[self.row]) / self.coef;
        self.column.iter().for_each(|&(j, v)| rhs[j] -= v * value);
        value
    }
}

impl Factor {
    /// Columns of `L` below the pivot block at `k`. For a single pivot both
    /// slices are the same column.
    fn block(&self, k: usize, pivot: Pivot) -> (&[f64], &[f64]) {
        let size = self.rows.len();
        let last = k + pivot.size() - 1;
        let column = |c: usize| &self.columns[c * size + last + 1..(c + 1) * size];
        (column(k), column(last))
    }

    fn for_each_block(&self, mut f: impl FnMut(usize, Pivot, &[f64], &[f64])) {
        let mut k = 0;
        for &p in &self.pivots {
            let (one, two) = self.block(k, p);
            f(k, p, one, two);
            k += p.size();
        }
    }

    fn for_each_block_reversed(&self, mut f: impl FnMut(usize, Pivot, &[f64], &[f64])) {
        let mut k = self.pivots.iter().map(|p| p.size()).sum();
        for &p in self.pivots.iter().rev() {
            k -= p.size();
            let (one, two) = self.block(k, p);
            f(k, p, one, two);
        }
    }
}

/// Dense matrix of one front. The first `summed` unknowns receive nothing more
/// from other fronts and may be eliminated.
struct Assembly {
    rows: Vec<usize>,
    summed: usize,
    size: usize,
    /// The summed columns, all rows.
    full: Vec<f64>,
    /// Square block of the other unknowns, lower part, by columns.
    lower: Vec<f64>,
}

impl Assembly {
    fn new(front: &Front, children: &[Contribution]) -> Self {
        let mut rows: Vec<usize> =
            children.iter().flat_map(|c| c.rows[..c.delayed].iter().copied()).collect();
        rows.extend(&front.columns);
        let summed = rows.len();
        rows.extend(&front.rows);
        let size = rows.len();
        Self { summed, size, full: vec![0.0; summed * size], lower: vec![0.0; front.rows.len().pow(2)], rows }
    }

    fn extend_add(&mut self, child: &Contribution, local: &[usize]) {
        let (n, k) = (child.rows.len(), self.summed);
        let order = self.size - k;
        let at: Vec<usize> = child.rows.iter().map(|&r| local[r]).collect();
        for (j, column) in child.lower.chunks_exact(n).enumerate() {
            for (&v, &row) in column[j..].iter().zip(&at[j..]) {
                let (first, second) = (row.min(at[j]), row.max(at[j]));
                if first >= k {
                    self.lower[(first - k) * order + second - k] += v;
                    continue;
                }
                self.full[first * self.size + second] += v;
                if second < k && first != second {
                    self.full[second * self.size + first] += v;
                }
            }
        }
    }

    fn exchange(&mut self, p: usize, q: usize) {
        if p == q {
            return;
        }
        let (p, q) = (p.min(q), p.max(q));
        let (left, right) = self.full.split_at_mut(q * self.size);
        left[p * self.size..(p + 1) * self.size].swap_with_slice(&mut right[..self.size]);
        self.full.chunks_exact_mut(self.size).for_each(|column| column.swap(p, q));
        self.rows.swap(p, q);
    }

    /// Acceptable pivot among the columns `s..end`: its first column and, for a
    /// block of two, the second one. `Err` gives a column that is zero.
    fn find_pivot(&self, s: usize, end: usize) -> std::result::Result<Option<(usize, Option<usize>)>, usize> {
        let column = |c: usize| &self.full[c * self.size..(c + 1) * self.size];
        let largest = |c: usize, skip: usize| {
            let rows = column(c).iter().enumerate().skip(s);
            rows.filter(|&(i, _)| i != c && i != skip).fold(0.0, |m: f64, (_, v)| m.max(v.abs()))
        };
        for c in s..end {
            let x = column(c);
            let (own, coupled) = (x[c].abs(), largest(c, c));
            if own.max(coupled) < SINGULAR_PIVOT {
                return Err(c);
            }
            if own >= SINGULAR_PIVOT && own >= THRESHOLD * coupled {
                return Ok(Some((c, None)));
            }
            let partner = (s..end).filter(|&t| t != c).max_by(|&a, &b| x[a].abs().total_cmp(&x[b].abs()));
            let Some(t) = partner.filter(|&t| x[t].abs() >= SINGULAR_PIVOT) else { continue };
            let (coupling, other) = (x[t].abs(), column(t)[t].abs());
            let limit = (x[c] * column(t)[t] - x[t] * x[t]).abs() / THRESHOLD;
            let (first, second) = (largest(c, t), largest(t, c));
            if other * first + coupling * second <= limit && coupling * first + own * second <= limit {
                return Ok(Some((c, Some(t))));
            }
        }
        Ok(None)
    }

    /// Eliminates what it can of the summed columns.
    fn eliminate(mut self) -> std::result::Result<(Factor, Contribution), SingularAt> {
        let (size, summed) = (self.size, self.summed);
        let mut pivots = Vec::new();
        let (mut done, mut width) = (0, PANEL);
        while done < summed {
            let end = summed.min(done + width);
            let (start, first) = (done, pivots.len());
            while done < end {
                match self.find_pivot(done, end).map_err(|c| SingularAt(self.rows[c]))? {
                    None => break,
                    Some((c, partner)) => {
                        self.exchange(done, c);
                        if let Some(t) = partner {
                            self.exchange(done + 1, if t == done { c } else { t });
                        }
                        let pivot = self.eliminate_block(done, end, partner.is_some());
                        done += pivot.size();
                        pivots.push(pivot);
                    }
                }
            }
            // Columns still waiting for a partner stay at the head of the next
            // panel, which must reach beyond them.
            width = end - done + PANEL;
            if done > start {
                let products = self.products(start, done, &pivots[first..]);
                let (left, right) = self.full.split_at_mut(end * size);
                subtract(
                    right,
                    (size, 0),
                    &left[start * size..done * size],
                    &products,
                    (size, end),
                    Some(done),
                );
            } else if end == summed {
                break;
            }
        }
        let order = size - summed;
        let mut start = 0;
        for block in pivots.chunks(PANEL) {
            let end = start + block.iter().map(|p| p.size()).sum::<usize>();
            let products = self.products(start, end, block);
            let columns = &self.full[start * size..end * size];
            subtract(&mut self.lower, (order, summed), columns, &products, (size, summed), None);
            start = end;
        }
        let rest = self.contribution(done);
        self.full.truncate(done * size);
        self.full.shrink_to_fit();
        Ok((Factor { rows: self.rows, pivots, columns: self.full }, rest))
    }

    /// Eliminates the block at `k`, updating the columns before `end` only.
    fn eliminate_block(&mut self, k: usize, end: usize, double: bool) -> Pivot {
        let size = self.size;
        let entry = |c: usize, r: usize| self.full[c * size + r];
        let pivot = if double {
            Pivot::Two(entry(k, k), entry(k, k + 1), entry(k + 1, k + 1))
        } else {
            Pivot::One(entry(k, k))
        };
        let next = k + pivot.size();
        let (left, right) = self.full.split_at_mut(next * size);
        let (one, two) = left[k * size..].split_at_mut(size);
        for (c, column) in right.chunks_exact_mut(size).take(end - next).enumerate() {
            let row = next + c;
            let (a, b) = pivot.solve(one[row], two.get(row).copied().unwrap_or(0.0));
            if double {
                for ((v, x), y) in column[next..].iter_mut().zip(&one[next..]).zip(&two[next..]) {
                    *v -= a * x + b * y;
                }
            } else {
                column[next..].iter_mut().zip(&one[next..]).for_each(|(v, x)| *v -= a * x);
            }
        }
        for (i, x) in one.iter_mut().enumerate().skip(next) {
            let y = two.get_mut(i);
            let (a, b) = pivot.solve(*x, y.as_deref().copied().unwrap_or(0.0));
            *x = a;
            if let Some(y) = y {
                *y = b;
            }
        }
        pivot
    }

    /// `D L'` for the eliminated columns `start..end`, stored like them.
    fn products(&self, start: usize, end: usize, pivots: &[Pivot]) -> Vec<f64> {
        let size = self.size;
        let mut out = self.full[start * size..end * size].to_vec();
        let mut rest = out.as_mut_slice();
        for &p in pivots {
            let (block, tail) = std::mem::take(&mut rest).split_at_mut(p.size() * size);
            rest = tail;
            match p {
                Pivot::One(d) => block.iter_mut().for_each(|v| *v *= d),
                Pivot::Two(a, b, c) => {
                    let (one, two) = block.split_at_mut(size);
                    for (x, y) in one.iter_mut().zip(two) {
                        (*x, *y) = (a * *x + b * *y, b * *x + c * *y);
                    }
                }
            }
        }
        out
    }

    fn contribution(&mut self, done: usize) -> Contribution {
        let (n, left) = (self.size - done, self.summed - done);
        let order = self.size - self.summed;
        let lower = std::mem::take(&mut self.lower);
        let rows = self.rows[done..].to_vec();
        if left == 0 {
            return Contribution { rows, lower, delayed: 0 };
        }
        let mut out = Vec::with_capacity(n * n);
        for column in self.full.chunks_exact(self.size).skip(done) {
            out.extend(&column[done..]);
        }
        for column in lower.chunks_exact(order) {
            out.extend(std::iter::repeat_n(0.0, left));
            out.extend(column);
        }
        Contribution { rows, lower: out, delayed: left }
    }
}

/// `target -= L W'` where the columns of `l` and `w` hold `size` rows each and
/// `target` holds columns of `height` rows. Column 0 of the target is row
/// `first` of the front and its rows start at row `shift`. The update begins at
/// row `from`, or on the diagonal without it. Blocks of rows keep `L` in cache.
fn subtract(
    target: &mut [f64],
    (height, shift): (usize, usize),
    l: &[f64],
    w: &[f64],
    (size, first): (usize, usize),
    from: Option<usize>,
) {
    if height == 0 {
        return;
    }
    let count = l.len() / size;
    let mut coefficients = vec![[0.0; 2]; count];
    for top in (from.unwrap_or(first)..size).step_by(ROWS) {
        let bottom = size.min(top + ROWS);
        for (c, pair) in target.chunks_mut(2 * height).enumerate() {
            let row = first + 2 * c;
            if from.is_none() && row >= bottom {
                break;
            }
            let (one, two) = pair.split_at_mut(height);
            let single = two.is_empty();
            for (k, w) in coefficients.iter_mut().zip(w.chunks_exact(size)) {
                k[0] = w[row];
                k[1] = if single { 0.0 } else { w[row + 1] };
            }
            let mut start = top;
            if from.is_none() && row >= top {
                // The diagonal term of the first column stands alone.
                let products = l.chunks_exact(size).zip(&coefficients);
                one[row - shift] -= products.map(|(l, k)| l[row] * k[0]).sum::<f64>();
                start = row + 1;
            }
            let part = start - shift..bottom - shift;
            let one = &mut one[part.clone()];
            let two = if single { &mut [][..] } else { &mut two[part] };
            for (l, k) in l.chunks(4 * size).zip(coefficients.chunks(4)) {
                let column = |i: usize| &l[i * size + start..i * size + bottom];
                let &[ka, kb, kc, kd] = k else {
                    for (i, k) in k.iter().enumerate() {
                        one.iter_mut().zip(column(i)).for_each(|(v, x)| *v -= k[0] * x);
                        two.iter_mut().zip(column(i)).for_each(|(v, x)| *v -= k[1] * x);
                    }
                    continue;
                };
                let part = [column(0), column(1), column(2), column(3)];
                if single {
                    subtract_four(one, part, [ka[0], kb[0], kc[0], kd[0]]);
                } else {
                    subtract_four_twice([one, two], part, [ka, kb, kc, kd]);
                }
            }
        }
    }
}

fn subtract_four(target: &mut [f64], l: [&[f64]; 4], k: [f64; 4]) {
    for ((((v, a), b), c), d) in target.iter_mut().zip(l[0]).zip(l[1]).zip(l[2]).zip(l[3]) {
        *v -= k[0] * a + k[1] * b + k[2] * c + k[3] * d;
    }
}

/// Two targets at once, so that each entry of `L` is read half as often.
fn subtract_four_twice(target: [&mut [f64]; 2], l: [&[f64]; 4], k: [[f64; 2]; 4]) {
    let [one, two] = target;
    let n = one.len();
    let (two, a, b, c, d) = (&mut two[..n], &l[0][..n], &l[1][..n], &l[2][..n], &l[3][..n]);
    for i in 0..n {
        one[i] -= k[0][0] * a[i] + k[1][0] * b[i] + k[2][0] * c[i] + k[3][0] * d[i];
        two[i] -= k[0][1] * a[i] + k[1][1] * b[i] + k[2][1] * c[i] + k[3][1] * d[i];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic pseudo-random values in [-1, 1].
    fn noise(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (*seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }

    fn check(n: usize, triplets: &[(usize, usize, f64)], tolerance: f64) -> Ldlt {
        let a = Csr::from_triplets(n, triplets);
        let mut seed = 99;
        let x: Vec<f64> = (0..n).map(|_| noise(&mut seed)).collect();
        let f = Ldlt::new(&a).unwrap().expect("regular matrix");
        for (p, q) in f.solve(&a.multiply(&x)).iter().zip(&x) {
            assert!((p - q).abs() < tolerance, "{p} {q}");
        }
        f
    }

    #[test]
    fn indefinite_saddle_point_system() {
        // Random symmetric blocks bordered by constraints with zero diagonal.
        let (n, m) = (60, 15);
        let mut seed = 7;
        let mut triplets = Vec::new();
        for i in 0..n {
            triplets.push((i, i, 1e9 * (4.0 + noise(&mut seed))));
            for j in [i + 1, i + 7] {
                if j < n {
                    let v = 1e9 * noise(&mut seed);
                    triplets.extend([(i, j, v), (j, i, v)]);
                }
            }
        }
        for c in 0..m {
            triplets.extend([(n + c, 4 * c, 1e9), (4 * c, n + c, 1e9)]);
        }
        let f = check(n + m, &triplets, 1e-12);
        // One negative eigenvalue per constraint on a positive definite block.
        assert_eq!(f.negatives(), m);
    }

    /// A dense matrix wider than several panels, with no usable diagonal in its
    /// first columns.
    #[test]
    fn dense_indefinite_matrix() {
        let n = 170;
        let mut seed = 3;
        let mut triplets = Vec::new();
        for i in 0..n {
            for j in 0..i {
                let v = noise(&mut seed);
                triplets.extend([(i, j, v), (j, i, v)]);
            }
            triplets.push((i, i, if i < 80 { 0.0 } else { noise(&mut seed) }));
        }
        check(n, &triplets, 1e-9);
    }

    /// `[[0, C], [C', 0]]` has as many negative as positive eigenvalues.
    #[test]
    fn inertia_of_a_matrix_without_diagonal() {
        let n = 40;
        let mut seed = 11;
        let mut triplets = Vec::new();
        for i in 0..n {
            for j in [i, (i + 1) % n, (i + 9) % n] {
                let v = noise(&mut seed) + if i == j { 3.0 } else { 0.0 };
                triplets.extend([(i, n + j, v), (n + j, i, v)]);
            }
        }
        assert_eq!(check(2 * n, &triplets, 1e-11).negatives(), n);
    }

    /// Two chains that share a blocked unknown, one through a relation: neither
    /// feels anything of the other, not even rounding.
    #[test]
    fn parts_on_both_sides_of_a_given_unknown_are_independent() {
        let n = 12;
        let mut triplets: Vec<(usize, usize, f64)> = Vec::new();
        let mut pair = |i: usize, j: usize, v: f64| triplets.extend([(i, j, v), (j, i, v)]);
        // Chains 0..6 and 6..12; 6 is blocked by 12, 5 = 0.7 * 6 by 13.
        (0..n - 1).for_each(|i| pair(i, i + 1, -0.3 - 0.1 * i as f64));
        [(12, 6, 1.0), (13, 5, 1.0), (13, 6, -0.7)].into_iter().for_each(|(i, j, v)| pair(i, j, v));
        triplets.extend((0..n).map(|i| (i, i, 2.0 + 0.37 * i as f64)));
        let f = check(n + 2, &triplets, 1e-13);
        assert_eq!(f.negatives(), 2);
        let mut rhs = vec![0.0; n + 2];
        rhs[9] = 1.0;
        let x = f.solve(&rhs);
        assert!(x[..=6].iter().all(|v| *v == 0.0) && x[7..n].iter().all(|v| *v != 0.0), "{x:?}");
        // The reaction reaches the blocked unknown, not the relation.
        assert!(x[12] != 0.0 && x[13] == 0.0, "{x:?}");
    }

    /// Unknown 0 is blocked by 6 and tied to each of 1 to 5 by 7 to 11. Its
    /// multiplier gathers their forces, and what is left of them is exact.
    #[test]
    fn a_closing_multiplier_keeps_what_large_forces_leave() {
        for stiffness in [1e-9, 1.0, 3.0, 2e11] {
            let mut triplets: Vec<_> = (0..6).map(|i| (i, i, stiffness)).collect();
            let mut pair = |i: usize, j: usize, v: f64| triplets.extend([(i, j, v), (j, i, v)]);
            pair(6, 0, 1.0);
            (1..6).for_each(|i| [0, i].into_iter().for_each(|j| pair(6 + i, j, 1.0)));
            let a = Csr::from_triplets(12, &triplets);
            let f = Ldlt::new(&a).unwrap().expect("regular matrix");
            for shift in 0..5 {
                let mut forces = [1e100, 1e50, -1e50, 1.0, -1e100];
                forces.rotate_left(shift);
                let mut rhs = vec![0.0; 12];
                rhs[1..6].copy_from_slice(&forces);
                let mut x = f.solve(&rhs);
                f.close(&a, &rhs, &mut x);
                assert_eq!((&x[7..], x[6]), (&forces[..], -1.0), "{stiffness} {shift}");
            }
        }
    }

    #[test]
    fn singular_matrix_is_reported() {
        let a = Csr::from_triplets(3, &[(0, 0, 1.0), (0, 1, -1.0), (1, 0, -1.0), (1, 1, 1.0), (2, 2, 5.0)]);
        assert!(Ldlt::new(&a).unwrap().is_err());
    }
}
