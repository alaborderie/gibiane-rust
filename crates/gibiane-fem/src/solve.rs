//! `RESO`: assembly of the whole system and direct solution, with an active set
//! of unilateral conditions.

use crate::balance::{Balanced, too_large};
use crate::dd::Dd;
use crate::fluid::check_level;
use crate::inertia::is_symmetric;
use crate::ldlt::Ldlt;
use crate::lu::{Lu, Singular};
use crate::resonance::{Role, Sizes, undamped_mode};
use crate::sparse::{Csr, sum_of_products};
use crate::wide::Wide;
use gibiane_core::matrix::{
    ElementBlock, MULTIPLIER, MULTIPLIER_DUAL, imaginary_of, is_imaginary, primal_of, primal_rank,
};
use gibiane_core::{
    Constraint, Error, ErrorKind, Nature, NodeField, NodeId, NodeStore, Result, Sense, Stiffness,
};
use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

/// Relative error estimate above which a solution is rejected.
pub(crate) const MAX_ERROR: f64 = 1e-6;

#[derive(Default)]
struct Unknowns {
    index: HashMap<(NodeId, &'static str), usize>,
    list: Vec<(NodeId, &'static str)>,
}

impl Unknowns {
    fn id(&mut self, node: NodeId, name: &'static str) -> usize {
        *self.index.entry((node, name)).or_insert_with(|| {
            self.list.push((node, name));
            self.list.len() - 1
        })
    }
}

/// A condition that follows from the others would make the system singular. It
/// is dropped from the matrix and its value compared instead. Its multiplier is
/// zero, so the first conditions alone carry the reactions.
struct Dependent {
    unknown: usize,
    /// Multiplier unknowns of the conditions it combines, with their weights.
    combination: Vec<(usize, Dd)>,
}

/// A condition almost parallel to the others, replaced in the matrix by the
/// independent part of it. The multiplier computed for that part belongs to
/// every condition of the combination.
struct Rewritten {
    unknown: usize,
    combination: Vec<(usize, Dd)>,
}

/// Relative rounding allowed on the coefficients of the conditions as given.
/// A condition that such a change makes redundant is redundant.
const GIVEN: f64 = 1e-14;

/// Relative error of the double-double elimination, with a wide margin.
const ELIMINATION: f64 = 1e-28;

/// Conditions whose independent part is smaller than this are rewritten.
const PARALLEL: f64 = 1e-3;

/// Relative change of the forces and of the coefficients around a bound that may
/// explain that it is crossed or pulls. Loads are often sums that nearly cancel.
const LOCAL: f64 = 1e-12;

type Triplet = (usize, usize, f64);

/// Numbered unknowns and the rows of the conditions that bind them.
pub struct System {
    unknowns: Unknowns,
    conditions: Vec<Triplet>,
    dependents: Vec<Dependent>,
    rewritten: Vec<Rewritten>,
    /// Multipliers of the bounds left out: they are zero.
    idle: Vec<usize>,
    /// Multipliers of conditions on imaginary unknowns, computed with the
    /// opposite sign since the imaginary equations are negated.
    negated: Vec<usize>,
    /// Without the conditions, the magnitudes of the terms summed in each
    /// coefficient, when some come from a harmonic matrix. An ordinary
    /// coefficient counts for its value.
    harmonic: Option<Vec<(usize, usize, Wide)>>,
    /// Conditions that remain in the matrix.
    pub independent: usize,
}

impl System {
    /// Numbers the unknowns of `matrices` and of the conditions of `blocked`,
    /// and returns the element coefficients of each matrix.
    pub fn new<const N: usize>(
        blocked: &Stiffness,
        matrices: [&Stiffness; N],
    ) -> Result<(Self, [Vec<Triplet>; N])> {
        if blocked.is_unilateral() {
            return Err(Error::unsupported("BLOQ MAXI ou MINI dans cet operateur lineaire"));
        }
        Self::with_active(blocked, &[], matrices)
    }

    /// Only the bounds whose multiplier is in `active` hold, as equalities. The
    /// first ones prevail when some follow from the others.
    pub(crate) fn with_active<const N: usize>(
        blocked: &Stiffness,
        active: &[NodeId],
        matrices: [&Stiffness; N],
    ) -> Result<(Self, [Vec<Triplet>; N])> {
        Self::build(blocked, active, matrices, true)
    }

    /// The system of `matrix` with every coefficient as it is, for the solvers that
    /// do without symmetry.
    pub(crate) fn unsymmetric(matrix: &Stiffness) -> Result<(Self, Vec<Triplet>)> {
        let what = "d'une matrice non symetrique (comme celle de SORET)";
        if matrix.is_unilateral() {
            return Err(Error::unsupported(format!("BLOQ MAXI ou MINI : resolution {what}")));
        }
        if is_harmonic(matrix) {
            return Err(Error::unsupported(format!("calcul harmonique {what}")));
        }
        let (system, [elements]) = Self::build(matrix, &[], [matrix], false)?;
        Ok((system, elements))
    }

    fn build<const N: usize>(
        blocked: &Stiffness,
        active: &[NodeId],
        matrices: [&Stiffness; N],
        symmetric: bool,
    ) -> Result<(Self, [Vec<Triplet>; N])> {
        let mut unknowns = Unknowns::default();
        for block in matrices.iter().flat_map(|m| m.elements()) {
            block.check()?;
            refuse_unsymmetric(block, "resolution")?;
        }
        let harmonic = matrices.iter().any(|m| is_harmonic(m)) || is_harmonic(blocked);
        if harmonic && blocked.is_unilateral() {
            return Err(Error::unsupported("BLOQ MAXI ou MINI dans un calcul harmonique"));
        }
        let values = matrices.map(|m| element_triplets(m.elements(), &mut unknowns, symmetric));
        let given = blocked.constraints().flat_map(|c| &c.terms).map(|t| t.2);
        if !values.iter().flatten().map(|t| t.2).chain(given).all(f64::is_finite) {
            return Err(Error::value("la matrice contient des termes non finis"));
        }
        let imaginary = imaginary_conditions(blocked)?;
        let sizes = harmonic.then(|| magnitudes(&matrices, &mut unknowns));
        let mut system = conditions(blocked, active, unknowns);
        system.harmonic = sizes;
        let index = &system.unknowns.index;
        system.negated = imaginary.iter().filter_map(|&n| index.get(&(n, MULTIPLIER)).copied()).collect();
        if system.unknowns.list.is_empty() {
            return Err(Error::operand("RIGIDITE vide"));
        }
        Ok((system, values))
    }

    pub fn len(&self) -> usize {
        self.unknowns.list.len()
    }

    /// Coefficients of the conditions, with their transposes.
    pub(crate) fn conditions(&self) -> &[Triplet] {
        &self.conditions
    }

    /// Elements completed by the conditions.
    pub fn matrix(&self, elements: impl IntoIterator<Item = Triplet>) -> Result<Csr> {
        let all: Vec<Triplet> = elements.into_iter().chain(self.conditions.iter().copied()).collect();
        let a = Csr::from_triplets(self.len(), &all);
        if (0..a.len()).flat_map(|i| a.row(i)).any(|t| !t.1.is_finite()) {
            return Err(Error::value("un coefficient de la matrice assemblee depasse le plus grand reel"));
        }
        Ok(a)
    }

    /// Scaling of `a`, the matrix of this system. A pressure and the potential of
    /// its node are mostly coupled with each other, by a coefficient that depends on
    /// the unit of the potential: it does not tell their sizes. Their own terms do,
    /// the compressibility and the inertia, of which either may be tiny. Both are
    /// given the same size, or one would pass for a rounding residue.
    pub(crate) fn equilibration(&self, a: &Csr) -> Vec<f64> {
        let Unknowns { index, list } = &self.unknowns;
        let mut d = vec![1.0; self.len()];
        for (pressure, potential) in [("P", "PI"), ("IP", "IPI")] {
            let pairs = list.iter().enumerate().filter(|(_, u)| u.1 == pressure);
            let pairs = pairs.filter_map(|(i, u)| Some((i, *index.get(&(u.0, potential))?)));
            for (i, j) in pairs {
                let term = |i: usize, j: usize| a.row(i).find(|t| t.0 == j).map_or(0.0, |t| t.1.abs());
                let (storage, coupling, inertia) = (term(i, i), term(i, j), term(j, j));
                if storage > 0.0 && coupling > 0.0 {
                    d[i] = if inertia > 0.0 {
                        (inertia / storage).sqrt().sqrt() / coupling.sqrt()
                    } else {
                        1.0 / storage.sqrt()
                    };
                    d[j] = 1.0 / (coupling * d[i]);
                }
            }
        }
        a.equilibration_from(d)
    }

    /// Factorises `a`, the matrix of this system. A harmonic one is refused at an
    /// undamped resonance.
    fn factorise(&self, nodes: &NodeStore, a: &Csr) -> Result<Ldlt> {
        let factor = Ldlt::with_scale(a, self.equilibration(a))?.map_err(|at| self.singular(nodes, at.0))?;
        if let Some(terms) = &self.harmonic {
            let conditions = self.conditions.iter().map(|&(i, j, v)| (i, j, Wide::from(v).abs()));
            let sizes = Sizes::new(self.len(), terms.iter().copied().chain(conditions));
            if let Some(at) = undamped_mode(a, &factor, &sizes, &self.roles()) {
                return Err(self.singular(nodes, at));
            }
        }
        Ok(factor)
    }

    /// Refuses a harmonic system at an undamped resonance, which an iterative
    /// solver would not notice.
    pub fn check_resonance(&self, nodes: &NodeStore, a: &Csr) -> Result<()> {
        if self.is_harmonic() {
            self.factorise(nodes, a)?;
        }
        Ok(())
    }

    pub fn is_harmonic(&self) -> bool {
        self.harmonic.is_some()
    }

    fn roles(&self) -> Vec<Role> {
        let Unknowns { index, list } = &self.unknowns;
        let role = |name| Role { imaginary: is_imaginary(name), other_part: None };
        let mut roles: Vec<Role> = list.iter().map(|u| role(u.1)).collect();
        self.negated.iter().for_each(|&i| roles[i].imaginary = true);
        for (i, &(node, name)) in list.iter().enumerate() {
            if let Some(&j) = imaginary_of(name).and_then(|name| index.get(&(node, name))) {
                roles[i].other_part = Some(j);
                roles[j].other_part = Some(i);
            }
        }
        roles
    }

    pub fn singular(&self, nodes: &NodeStore, at: usize) -> Error {
        let (node, name) = self.unknowns.list[at];
        let [x, y, z] = nodes.xyz(node);
        Error::new(
            ErrorKind::SingularMatrix,
            format!(
                "matrice singuliere : inconnue {name} au point ({x}, {y}, {z}). Structure insuffisamment bloquee ?"
            ),
        )
    }

    pub fn unknown(&self, at: usize) -> (NodeId, &'static str) {
        self.unknowns.list[at]
    }

    /// Unknowns of each element of a block that this system numbered.
    pub fn rows(&self, block: &ElementBlock) -> impl Iterator<Item = Vec<usize>> {
        let row = |elem: std::borrow::Cow<[NodeId]>| {
            block.dofs.iter().map(|&(n, name)| self.unknowns.index[&(elem[n], name)]).collect()
        };
        block.elements().map(row)
    }

    pub fn names(&self) -> impl Iterator<Item = &'static str> + '_ {
        self.unknowns.list.iter().map(|u| u.1)
    }

    /// Multipliers of the given conditions that take part in a rewritten one, as
    /// combinations of those computed.
    fn recombined(&self) -> BTreeMap<usize, Vec<(usize, Dd)>> {
        let mut out: BTreeMap<usize, Vec<(usize, Dd)>> = BTreeMap::new();
        for r in &self.rewritten {
            for &(c, k) in &r.combination {
                out.entry(c).or_default().push((r.unknown, k));
            }
        }
        for (c, terms) in &mut out {
            if self.rewritten.iter().all(|r| r.unknown != *c) {
                terms.push((*c, 1.0.into()));
            }
        }
        out
    }

    /// Solution of the given equations from that of the matrix.
    fn given_solution(&self, x: &[Wide]) -> Vec<Wide> {
        let mut full = x.to_vec();
        self.recombined().iter().for_each(|(&c, terms)| full[c] = combine(terms, x));
        self.negated.iter().for_each(|&i| full[i] = -full[i]);
        full
    }

    /// The same as a field, refused if one of its values, a multiplier included,
    /// is not a number.
    pub fn field(&self, x: &[Wide]) -> Result<NodeField> {
        let full: Vec<f64> = self.given_solution(x).into_iter().map(Wide::value).collect();
        match full.iter().position(|v| !v.is_finite()) {
            Some(i) => {
                let Error { kind, message, .. } = too_large();
                Err(Error::new(kind, format!("{message} (composante {})", self.unknowns.list[i].1)))
            }
            None => Ok(to_field(&full, &self.unknowns)),
        }
    }

    /// Second member `load`, completed as the conditions need.
    pub fn second_member(&self, load: &NodeField, ignore_foreign: bool) -> Result<Vec<Wide>> {
        let mut rhs = second_member(load, &self.unknowns, ignore_foreign)?;
        self.idle.iter().for_each(|&i| rhs[i] = Wide::ZERO);
        self.settle_conditions(&mut rhs)?;
        Ok(rhs)
    }

    /// Checks the values given to dependent conditions, then clears them, and
    /// gives the rewritten ones the value of their combination.
    fn settle_conditions(&self, rhs: &mut [Wide]) -> Result<()> {
        for d in &self.dependents {
            let given = rhs[d.unknown];
            let expected = combine(&d.combination, rhs);
            let terms = d.combination.iter().map(|&(i, k)| (Wide::from(k.value()) * rhs[i]).abs());
            let size = terms.fold(given.abs(), Wide::max);
            if (given + -expected).abs() > Wide::from(1e-10) * size {
                let (given, expected) = (given.value(), expected.value());
                return Err(Error::new(
                    ErrorKind::IncompatibleConstraints,
                    format!(
                        "valeurs imposees contradictoires : {given:E} et {expected:E} pour la meme condition"
                    ),
                ));
            }
        }
        self.dependents.iter().for_each(|d| rhs[d.unknown] = Wide::ZERO);
        let values: Vec<Wide> = self.rewritten.iter().map(|r| combine(&r.combination, rhs)).collect();
        self.rewritten.iter().zip(values).for_each(|(r, v)| rhs[r.unknown] = v);
        Ok(())
    }
}

fn combine(weights: &[(usize, Dd)], values: &[Wide]) -> Wide {
    sum_of_products(weights.iter().flat_map(|&(i, k)| k.parts().map(|k| (k.into(), values[i]))))
}

/// Solves `K x = f` for each second member. With `ignore_foreign` (`NOID`),
/// loads on unknowns absent from the matrix are skipped.
pub fn solve(
    nodes: &NodeStore,
    matrix: &Stiffness,
    loads: &[&NodeField],
    ignore_foreign: bool,
) -> Result<Vec<NodeField>> {
    if is_unsymmetric(matrix, "resolution")? {
        return solve_unsymmetric(nodes, matrix, loads, ignore_foreign);
    }
    let mut solver = Solver::new(matrix.clone());
    loads.iter().map(|load| solver.solve(nodes, load, ignore_foreign)).collect()
}

/// The same by `L U`, for a computed matrix that is not symmetric.
fn solve_unsymmetric(
    nodes: &NodeStore,
    matrix: &Stiffness,
    loads: &[&NodeField],
    ignore_foreign: bool,
) -> Result<Vec<NodeField>> {
    let (system, elements) = System::unsymmetric(matrix)?;
    let a = system.matrix(elements)?;
    let a = Balanced::new(&a, &system.equilibration(&a));
    let factor = Lu::new(&a.a)?.map_err(|Singular(at)| system.singular(nodes, at))?;
    let largest = |x: &[f64]| x.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
    let one = |load: &&NodeField| {
        let rhs = system.second_member(load, ignore_foreign)?;
        let x = a.solve_in_range(&rhs, |rhs| {
            refined(factor.solve(rhs), |x| {
                let correction = factor.solve(&a.a.residual(rhs, x));
                let size = largest(x);
                let step = if size > 0.0 { largest(&correction) / size } else { largest(&correction) };
                (correction, step)
            })
        })?;
        system.field(&x)
    };
    loads.iter().map(one).collect()
}

/// Whether a computed matrix is unsymmetric beyond its rounding, as that of `SORET`
/// is. Given ones (`MANU`) are refused.
pub(crate) fn is_unsymmetric(matrix: &Stiffness, operator: &str) -> Result<bool> {
    let mut found = false;
    for block in matrix.elements() {
        block.check()?;
        refuse_unsymmetric(block, operator)?;
        let size = block.dofs.len();
        // `IMPE` refuses such a matrix, and turns the signs of a sound one.
        found |= !is_harmonic_block(block)
            && !block.unit.chunks_exact(size * size).all(|k| is_symmetric(k, size, block.error));
    }
    Ok(found)
}

/// Refuses the matrices of `SORET` where only the symmetric part would be kept.
pub(crate) fn need_symmetric(matrix: &Stiffness, operator: &str) -> Result<()> {
    if is_unsymmetric(matrix, operator)? {
        return Err(Error::unsupported(format!(
            "{operator} d'une matrice non symetrique (comme celle de SORET)"
        )));
    }
    Ok(())
}

/// A matrix, its last factorisation, and the bounds that were reached.
pub struct Solver {
    matrix: Stiffness,
    active: Vec<NodeId>,
    factored: Option<Factored>,
}

struct Factored {
    active: Vec<NodeId>,
    system: System,
    a: Balanced,
    factor: Ldlt,
}

impl Solver {
    pub fn new(matrix: Stiffness) -> Self {
        Self { matrix, active: Vec::new(), factored: None }
    }

    /// Starts the search of the contacts from those of another solver.
    pub fn starting_from(mut self, other: Option<&Self>) -> Self {
        if let Some(other) = other {
            self.active.clone_from(&other.active);
        }
        self
    }

    /// Solution that respects the bounds, with reactions that only push away
    /// from them: complementarity by a primal-dual active set. All wrong bounds
    /// change state at once; if that cycles, one at a time in a fixed order
    /// (Murty's least index rule), which ends for a positive definite matrix.
    pub fn solve(&mut self, nodes: &NodeStore, load: &NodeField, ignore_foreign: bool) -> Result<NodeField> {
        let bounds: Vec<Constraint> =
            self.matrix.constraints().filter(|c| c.sense != Sense::Equal).cloned().collect();
        let mut active = self.active.clone();
        let mut tried: HashSet<BTreeSet<NodeId>> = HashSet::new();
        // Last state that could be solved, and what was wrong in it.
        let mut last: Option<(Vec<NodeId>, Vec<Change>)> = None;
        let mut one_by_one = false;
        for _ in 0..50 + 20 * bounds.len() {
            match self.equilibrium(nodes, &active, load, ignore_foreign) {
                Ok((factored, x, rhs)) => {
                    let wrong = factored.wrong_bounds(&bounds, &x, &rhs, load);
                    if wrong.is_empty() {
                        let solution = factored.system.field(&x);
                        self.active = active;
                        return solution;
                    }
                    one_by_one |= !tried.insert(active.iter().copied().collect());
                    last = Some((std::mem::take(&mut active), wrong));
                }
                Err(e) if e.kind != ErrorKind::SingularMatrix => return Err(e),
                Err(e) => match &mut last {
                    // Perhaps only the bounds hold the structure.
                    None if active.len() < bounds.len() => {
                        active = bounds.iter().map(|b| b.multiplier).collect();
                        continue;
                    }
                    None => return Err(e),
                    // The change tried first frees the structure: try another.
                    Some((_, wrong)) if one_by_one => {
                        wrong.remove(0);
                        if wrong.is_empty() {
                            return Err(e);
                        }
                    }
                    Some(_) => one_by_one = true,
                },
            }
            let Some((from, wrong)) = &last else { continue };
            active = from.clone();
            for change in &wrong[..if one_by_one { 1 } else { wrong.len() }] {
                change.apply(&mut active);
            }
        }
        Err(Error::new(
            ErrorKind::IncompatibleConstraints,
            "BLOQ MAXI ou MINI : aucun etat de contact ne satisfait toutes les conditions",
        ))
    }

    /// Solution in which the `active` bounds alone hold, as equalities, and its
    /// second member.
    fn equilibrium(
        &mut self,
        nodes: &NodeStore,
        active: &[NodeId],
        load: &NodeField,
        ignore_foreign: bool,
    ) -> Result<(&Factored, Vec<Wide>, Vec<Wide>)> {
        check_level(nodes, &[&self.matrix], self.matrix.constraints(), Some(load))?;
        if self.factored.as_ref().is_none_or(|f| f.active != active) {
            let (system, [elements]) = System::with_active(&self.matrix, active, [&self.matrix])?;
            let a = system.matrix(elements)?;
            let factor = system.factorise(nodes, &a)?;
            let a = Balanced::new(&a, factor.scale());
            self.factored = Some(Factored { active: active.to_vec(), system, a, factor });
        }
        let Some(factored) = &self.factored else {
            return Err(Error::operand("RIGIDITE vide"));
        };
        let Factored { system, a, factor, .. } = factored;
        let rhs = system.second_member(load, ignore_foreign)?;
        let x = a.solve_in_range(&rhs, |rhs| refine(a, factor, rhs))?;
        Ok((factored, x, rhs))
    }
}

/// Correction of the state of one bound.
enum Change {
    Hold(NodeId),
    Release(NodeId),
    /// Held, but implied by looser ones: it must come first.
    Promote(NodeId),
}

impl Change {
    fn apply(&self, active: &mut Vec<NodeId>) {
        match *self {
            Self::Hold(n) => active.push(n),
            Self::Release(n) => active.retain(|a| *a != n),
            Self::Promote(n) => {
                active.retain(|a| *a != n);
                active.insert(0, n);
            }
        }
    }
}

impl Factored {
    /// Bounds that are crossed, or that pull instead of pushing, in the solution
    /// `x` for `rhs`. Among the active ones, only those the matrix no longer
    /// holds can be crossed: in a structure at rest against its stops, every
    /// displacement is rounding.
    ///
    /// What is large in the whole structure is wrong at once. The rest is judged
    /// from what the bound depends on: it is wrong if it is large there, or
    /// beyond what rounding explains.
    fn wrong_bounds(&self, bounds: &[Constraint], x: &[Wide], rhs: &[Wide], load: &NodeField) -> Vec<Change> {
        let Self { active, system, a, factor } = self;
        let Unknowns { index, list } = &system.unknowns;
        let recombined = system.recombined();
        let given = system.given_solution(x);
        let is_multiplier = |i: usize| list[i].1 == MULTIPLIER;
        // Largest displacement and force among the unknowns that `counts` keeps.
        let largest = |counts: &dyn Fn(usize) -> bool| {
            let mut out = Largest { displacement: Wide::ZERO, force: Wide::ZERO };
            for i in (0..given.len()).filter(|&i| counts(i)) {
                if is_multiplier(i) {
                    out.force = out.force.max(given[i].abs());
                } else {
                    out.displacement = out.displacement.max(given[i].abs());
                    out.force = out.force.max(rhs[i].abs());
                }
            }
            out
        };
        let everywhere = largest(&|_| true);
        let summed = OnceCell::new();
        // Whether the combination `weights` of the unknowns is wrong by `v`.
        let exceeds = |v: Wide, size: &dyn Fn(&Largest) -> Wide, own: Wide, weights: &[(usize, Wide)]| {
            let large = |among: &Largest| v > Wide::from(1e-10) * size(among);
            if v <= Wide::ZERO || large(&everywhere) {
                return v > Wide::ZERO;
            }
            // If this overflows, no rounding is known to explain it.
            let Ok(influence) = a.influence(factor, weights) else { return true };
            let summed = summed.get_or_init(|| a.summed(x, rhs));
            let sum = influence.iter().zip(summed).fold(own, |sum, (y, s)| sum + (*y * *s).abs());
            v > Wide::from(LOCAL) * sum || large(&largest(&|i| influence[i] != Wide::ZERO))
        };
        let mut out = Vec::new();
        for Constraint { sense, multiplier, terms } in bounds {
            let row = index[&(*multiplier, MULTIPLIER)];
            let sign = Wide::from(if *sense == Sense::AtMost { 1.0 } else { -1.0 });
            let gap =
                load.comp(MULTIPLIER_DUAL).and_then(|c| c.get(multiplier)).map_or(Wide::ZERO, |&v| v.into());
            let terms: Vec<(usize, Wide)> =
                terms.iter().map(|&(n, name, v)| (index[&(n, name)], v.into())).collect();
            let held = active.contains(multiplier);
            if !held || system.idle.contains(&row) {
                let values = terms.iter().map(|&(i, k)| (k, given[i]));
                let crossed = sign * sum_of_products(values.chain([(Wide::from(-1.0), gap)]));
                let size = |among: &Largest| {
                    terms.iter().fold(gap.abs(), |sum, &(i, k)| {
                        sum + (k * given[i]).abs() + Wide::from(1e-3) * k.abs() * among.displacement
                    })
                };
                if exceeds(crossed, &size, gap.abs(), &terms) {
                    out.push(if held { Change::Promote(*multiplier) } else { Change::Hold(*multiplier) });
                    continue;
                }
            }
            if held {
                let weights = match recombined.get(&row) {
                    Some(terms) => terms.iter().map(|&(i, k)| (i, k.value().into())).collect(),
                    None => vec![(row, Wide::from(1.0))],
                };
                if exceeds(-(sign * given[row]), &|among| among.force, Wide::ZERO, &weights) {
                    out.push(Change::Release(*multiplier));
                }
            }
        }
        out
    }
}

struct Largest {
    displacement: Wide,
    force: Wide,
}

fn element_triplets<'a>(
    blocks: impl Iterator<Item = &'a ElementBlock>,
    unknowns: &mut Unknowns,
    symmetric: bool,
) -> Vec<Triplet> {
    let mut out = Vec::new();
    for block in blocks {
        out.reserve(block.unit.len());
        let size = block.dofs.len();
        let all = block.data();
        for (e, elem) in block.elements().enumerate() {
            let ids: Vec<usize> = block.dofs.iter().map(|&(n, name)| unknowns.id(elem[n], name)).collect();
            let sign: Vec<f64> = block.dofs.iter().map(|d| equation_sign(d.1)).collect();
            let data = &all[e * size * size..(e + 1) * size * size];
            if !symmetric {
                let row = |r: usize| ids.iter().enumerate().map(move |(c, &j)| (r, c, j));
                out.extend((0..size).flat_map(row).map(|(r, c, j)| (ids[r], j, data[r * size + c])));
                continue;
            }
            // Exactly symmetric: with a stiffness much larger than the shift of
            // `VIBR`, the round-off between both halves would show.
            for (r, &i) in ids.iter().enumerate() {
                let mean = |c: usize| (sign[r] * data[r * size + c]).midpoint(sign[c] * data[c * size + r]);
                out.extend(ids.iter().enumerate().map(|(c, &j)| (i, j, mean(c))));
            }
        }
    }
    out
}

/// Refuses given terms that are not symmetric: the factorisation would keep their
/// symmetric part only. It reads them before the scale of the block, which may
/// round them all to zero. A computed tangent may be unsymmetric on purpose, and
/// its caller restores the part that is dropped. `block` has passed its `check`.
pub(crate) fn refuse_unsymmetric(block: &ElementBlock, operator: &str) -> Result<()> {
    if block.error == 0.0 && !block.is_symmetric(equation_sign) {
        return Err(Error::unsupported(format!(
            "{operator} d'une matrice non symetrique (MANU RIGI ANTI ou QUEL)"
        )));
    }
    Ok(())
}

/// The imaginary equations of a harmonic system are negated: see `harmonic`.
pub(crate) fn equation_sign(primal: &str) -> f64 {
    if is_imaginary(primal) { -1.0 } else { 1.0 }
}

fn is_harmonic(matrix: &Stiffness) -> bool {
    matrix.elements().any(is_harmonic_block)
        || matrix.constraints().any(|c| c.terms.iter().any(|t| is_imaginary(t.1)))
}

fn is_harmonic_block(block: &ElementBlock) -> bool {
    block.dofs.iter().any(|d| is_imaginary(d.1))
}

fn magnitudes(matrices: &[&Stiffness], unknowns: &mut Unknowns) -> Vec<(usize, usize, Wide)> {
    let blocks = |harmonic: bool| {
        matrices.iter().flat_map(|m| m.elements()).filter(move |b| is_harmonic_block(b) == harmonic)
    };
    let harmonic = element_triplets(blocks(true), unknowns, true);
    let mut ordinary = element_triplets(blocks(false), unknowns, true);
    let sum = Csr::from_triplets(unknowns.list.len(), &ordinary);
    // An ordinary coefficient may exceed the largest number, not the total. This
    // unit leaves room for any number of terms.
    const UNIT: i32 = -64;
    ordinary.iter_mut().for_each(|t| t.2 = Wide::new(t.2, UNIT).value());
    let reduced = Csr::from_triplets(unknowns.list.len(), &ordinary);
    let mut out: Vec<_> = harmonic.into_iter().map(|(i, j, v)| (i, j, Wide::from(v).abs())).collect();
    for i in 0..sum.len() {
        for ((j, v), (_, small)) in sum.row(i).zip(reduced.row(i)) {
            let v = if v.is_finite() { Wide::from(v) } else { Wide::new(small, -UNIT) };
            out.push((i, j, v.abs()));
        }
    }
    out
}

/// Multiplier nodes of the conditions on imaginary unknowns.
fn imaginary_conditions(matrix: &Stiffness) -> Result<Vec<NodeId>> {
    let mut out = Vec::new();
    for bound in matrix.constraints() {
        let count = bound.terms.iter().filter(|t| is_imaginary(t.1)).count();
        if count == 0 {
            continue;
        }
        if count < bound.terms.len() {
            return Err(Error::unsupported("relation melant inconnues reelles et imaginaires"));
        }
        out.push(bound.multiplier);
    }
    Ok(out)
}

/// Condition solved for one of its unknowns.
struct Reduced {
    /// Unknown whose coefficient is 1; `terms` holds the other ones.
    pivot: usize,
    terms: BTreeMap<usize, Dd>,
    /// The same row as a combination of the conditions.
    combination: BTreeMap<usize, Dd>,
}

/// Conditions reduced so far. A row only holds pivots of later rows.
#[derive(Default)]
struct Elimination {
    rows: Vec<Reduced>,
    /// Row of each pivot.
    row_of: HashMap<usize, usize>,
    /// Coefficients of each condition as given.
    given: HashMap<usize, Vec<(usize, f64)>>,
}

impl Elimination {
    /// Calls `replace` with each reduced row whose pivot is in `row`, and the
    /// coefficient taken out. `replace` substitutes the other terms.
    fn substitute<T>(
        &self,
        row: &mut BTreeMap<usize, T>,
        mut replace: impl FnMut(&mut BTreeMap<usize, T>, T, &Reduced),
    ) {
        let mut pending: BTreeSet<usize> = row.keys().filter_map(|j| self.row_of.get(j).copied()).collect();
        while let Some(r) = pending.pop_first() {
            let other = &self.rows[r];
            let Some(factor) = row.remove(&other.pivot) else { continue };
            replace(row, factor, other);
            pending.extend(other.terms.keys().filter_map(|j| self.row_of.get(j)));
        }
    }

    /// Removes the pivots from the condition `id`. Returns what remains and the
    /// combination of conditions it is.
    fn reduce(&self, id: usize) -> (BTreeMap<usize, Dd>, BTreeMap<usize, Dd>) {
        let mut row = BTreeMap::new();
        self.given[&id].iter().for_each(|&(j, v)| add(&mut row, j, v.into()));
        let mut combination = BTreeMap::from([(id, Dd::from(1.0))]);
        self.substitute(&mut row, |row, factor, other| {
            other.terms.iter().for_each(|(&j, &v)| add(row, j, -(factor * v)));
            other.combination.iter().for_each(|(&c, &v)| add(&mut combination, c, -(factor * v)));
        });
        (row, combination)
    }

    /// Largest change of each coefficient left by `reduce`, to first order, per
    /// unit of relative change of the given ones. What changes on a pivot is
    /// passed on to the unknowns that replace it. As it depends on the final
    /// combination only, the order of the conditions does not matter.
    fn sensitivity(&self, combination: &BTreeMap<usize, Dd>) -> BTreeMap<usize, f64> {
        let mut change = BTreeMap::new();
        for (c, k) in combination {
            for &(j, v) in &self.given[c] {
                *change.entry(j).or_insert(0.0) += k.abs() * v.abs();
            }
        }
        self.substitute(&mut change, |change, size, other| {
            other.terms.iter().for_each(|(&j, v)| *change.entry(j).or_insert(0.0) += size * v.abs());
        });
        change
    }
}

fn add(terms: &mut BTreeMap<usize, Dd>, at: usize, v: Dd) {
    let sum = terms.entry(at).or_insert(Dd::ZERO);
    *sum = *sum + v;
}

/// Completes the unknowns with the multipliers and their rows. Gaussian
/// elimination on the conditions, those on a single unknown first, finds the
/// ones that others already imply.
fn conditions(matrix: &Stiffness, active: &[NodeId], mut unknowns: Unknowns) -> System {
    let rank: HashMap<NodeId, usize> = active.iter().enumerate().map(|(i, &n)| (n, i + 1)).collect();
    let (mut list, bounds): (Vec<&Constraint>, Vec<_>) =
        matrix.constraints().partition(|c| c.sense == Sense::Equal || rank.contains_key(&c.multiplier));
    // Bounds come after the equalities, in the order of `active`.
    list.sort_by_key(|c| match c.sense {
        Sense::Equal => (0, c.terms.len() > 1),
        _ => (rank[&c.multiplier], false),
    });
    let (mut triplets, mut dependents, mut rewritten) = (Vec::new(), Vec::new(), Vec::new());
    let mut idle = Vec::new();
    for bound in bounds {
        let row = unknowns.id(bound.multiplier, MULTIPLIER);
        // Its unknowns exist even where no matrix holds them.
        bound.terms.iter().for_each(|&(n, name, _)| {
            unknowns.id(n, name);
        });
        triplets.push((row, row, 1.0));
        idle.push(row);
    }
    let mut done = Elimination::default();
    for Constraint { sense, multiplier, terms } in list {
        let row = unknowns.id(*multiplier, MULTIPLIER);
        let own: Vec<(usize, f64)> = terms.iter().map(|&(n, name, v)| (unknowns.id(n, name), v)).collect();
        let size = own.iter().fold(0.0, |m: f64, t| m.max(t.1.abs()));
        done.given.insert(row, own);
        let (mut current, mut combination) = done.reduce(row);
        let change = done.sensitivity(&combination);
        let exceeds = |j: &usize, v: Dd, tolerance: f64| v.abs() > tolerance * change.get(j).unwrap_or(&0.0);
        // One coefficient beyond rounding makes the condition independent. The
        // others then stay: they are what the given values say, however small.
        let independent = current.iter().any(|(j, &v)| exceeds(j, v, GIVEN));
        current.retain(|j, v| exceeds(j, *v, ELIMINATION));
        let Some(pivot) = largest(&current).filter(|_| independent) else {
            triplets.push((row, row, 1.0));
            if *sense != Sense::Equal {
                idle.push(row);
                continue;
            }
            combination.remove(&row);
            let combination = combination.into_iter().map(|(c, v)| (c, -v)).collect();
            dependents.push(Dependent { unknown: row, combination });
            continue;
        };
        let k = current[&pivot];
        current.values_mut().chain(combination.values_mut()).for_each(|v| *v = *v / k);
        let mut keep = |j: usize, v: f64| triplets.extend([(row, j, v), (j, row, v)]);
        if k.abs() < PARALLEL * size {
            current.iter().for_each(|(&j, v)| keep(j, v.value()));
            let combination = combination.iter().map(|(&c, &v)| (c, v)).collect();
            rewritten.push(Rewritten { unknown: row, combination });
        } else {
            done.given[&row].iter().for_each(|&(j, v)| keep(j, v));
        }
        current.remove(&pivot);
        done.row_of.insert(pivot, done.rows.len());
        done.rows.push(Reduced { pivot, terms: current, combination });
    }
    let independent = done.rows.len();
    System {
        unknowns,
        conditions: triplets,
        dependents,
        rewritten,
        idle,
        negated: Vec::new(),
        harmonic: None,
        independent,
    }
}

/// Unknown with the largest coefficient; the last one among equals.
fn largest(terms: &BTreeMap<usize, Dd>) -> Option<usize> {
    terms.iter().max_by(|a, b| a.1.abs().total_cmp(&b.1.abs())).map(|t| *t.0)
}

/// Diagnostic of a second member whose unknown the matrix lacks.
pub(crate) fn foreign(dual: &str, primal: &str) -> String {
    format!("second membre {dual} applique a un noeud sans inconnue {primal} dans la matrice")
}

fn second_member(load: &NodeField, unknowns: &Unknowns, ignore_foreign: bool) -> Result<Vec<Wide>> {
    let mut rhs = vec![0.0; unknowns.list.len()];
    for (dual, values) in &load.comps {
        let primal = primal_of(dual).ok_or_else(|| {
            Error::operand(format!("la composante {dual} du second membre n'est duale d'aucune inconnue"))
        })?;
        for (&node, &v) in values {
            match unknowns.index.get(&(node, primal)) {
                Some(&i) => rhs[i] += equation_sign(primal) * v,
                None if ignore_foreign || v == 0.0 => {}
                None => {
                    return Err(Error::operand(foreign(dual, primal)));
                }
            }
        }
    }
    if rhs.iter().any(|v| !v.is_finite()) {
        return Err(Error::value("le second membre contient des valeurs non finies"));
    }
    Ok(rhs.into_iter().map(Wide::from).collect())
}

/// Direct solution followed by iterative refinement until the corrections no
/// longer shrink. The last one estimates the error that was left. Both second
/// member and solution are in the balanced units; a solution that overflows them
/// is returned as such.
fn refine(system: &Balanced, factor: &Ldlt, rhs: &[f64]) -> Result<Vec<f64>> {
    refined(system.solve(factor, rhs), |x| {
        let correction = system.solve(factor, &system.a.residual(rhs, x));
        // Compared in the equilibrated unknowns, where displacements, rotations
        // and multipliers have comparable magnitudes.
        let step = system.relative_change(factor, &correction, x);
        (correction, step)
    })
}

/// Refinement of `x` by `correct`, which gives a correction and its size relative
/// to the solution.
fn refined(mut x: Vec<f64>, correct: impl Fn(&[f64]) -> (Vec<f64>, f64)) -> Result<Vec<f64>> {
    let mut error = f64::INFINITY;
    for _ in 0..10 {
        let (correction, step) = correct(&x);
        x.iter_mut().zip(&correction).for_each(|(xi, d)| *xi += d);
        let improving = step < 0.5 * error;
        error = error.min(step);
        if !improving || step <= f64::EPSILON {
            break;
        }
    }
    if x.iter().all(|v| v.is_finite()) && error > MAX_ERROR {
        return Err(Error::new(
            ErrorKind::SingularMatrix,
            "matrice trop mal conditionnee : la solution ne verifie pas le systeme",
        ));
    }
    Ok(x)
}

fn to_field(x: &[f64], unknowns: &Unknowns) -> NodeField {
    let mut out = NodeField::new(Nature::Diffuse);
    let mut names: Vec<&'static str> = Vec::new();
    for &(_, name) in &unknowns.list {
        if !names.contains(&name) {
            names.push(name);
        }
    }
    names.sort_by_key(|n| primal_rank(n));
    for name in names {
        out.comp_mut(name);
    }
    for (&(node, name), &v) in unknowns.list.iter().zip(x) {
        out.accumulate(name, node, v);
    }
    out
}
