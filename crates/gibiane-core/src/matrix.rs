//! Unassembled matrices (`RIGIDITE`) and the primal/dual unknown names.

use crate::model::with_pole;
use crate::{Error, NodeId, NodeStore, Real, Result, Source, Zone};
use std::borrow::Cow;
use std::cell::RefCell;
use std::collections::HashSet;
use std::rc::Rc;

/// Multiplier unknown attached to each blocked degree of freedom, and its dual.
pub const MULTIPLIER: &str = "LX";
pub const MULTIPLIER_DUAL: &str = "FLX";

const DUALS: [(&str, &str); 24] = [
    ("UX", "FX"),
    ("UY", "FY"),
    ("UR", "FR"),
    ("UZ", "FZ"),
    ("UT", "FT"),
    ("RX", "MX"),
    ("RY", "MY"),
    ("RZ", "MZ"),
    ("RT", "MT"),
    ("T", "Q"),
    // Pressure of a fluid, free or in the pores of a solid, and potential of the
    // displacements of a free one.
    ("P", "FP"),
    ("PI", "FPI"),
    // Imaginary parts of a harmonic response (`IMPE`).
    ("IUX", "IFX"),
    ("IUY", "IFY"),
    ("IUR", "IFR"),
    ("IUZ", "IFZ"),
    ("IUT", "IFT"),
    ("IRX", "IMX"),
    ("IRY", "IMY"),
    ("IRZ", "IMZ"),
    ("IRT", "IMT"),
    ("IP", "IFP"),
    ("IPI", "IFPI"),
    (MULTIPLIER, MULTIPLIER_DUAL),
];

/// Names of loads in a `CHARGEMENT`, of the outside temperatures, and words that
/// `CHAR` reads itself: the dual of a species is also the name of its load, which
/// must mean nothing else.
const LOADS: [&str; 25] = [
    "BLOD", "CIMP", "DIMP", "FLUX", "FORC", "FSUI", "LIBR", "LIE", "MAIL", "MATE", "MECA", "MODE", "PRES",
    "PSUI", "RIGI", "ROTA", "SOUR", "TE", "TECO", "TERA", "THER", "TIMP", "TRAJ", "TRAN", "TRAY",
];

/// What diffuses in a `DIFFUSION` model: the names of its concentration and of
/// the dual quantity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Species {
    pub primal: &'static str,
    pub dual: &'static str,
}

thread_local! {
    /// Species named by the program. A run has its own thread, so its names end
    /// with it.
    static SPECIES: RefCell<Vec<Species>> = const { RefCell::new(Vec::new()) };
}

impl Species {
    /// The names of a model that gives none.
    pub const DEFAULT: Self = Self { primal: "CO", dual: "QCO" };
    /// Longest name of an unknown: that of its gradient adds an axis to it.
    const PRIMAL: usize = 2;
    const DUAL: usize = 4;

    /// Makes a pair of names known to the matrices and fields of the run. A name
    /// means one unknown only: it cannot be paired twice.
    pub fn declare(primal: &str, dual: &str) -> Result<Self> {
        let plain = |name: &str, longest: usize| {
            name.len() <= longest
                && name.starts_with(|c: char| c.is_ascii_uppercase())
                && name.chars().all(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || c == '_')
        };
        if !plain(primal, Self::PRIMAL) || !plain(dual, Self::DUAL) {
            return Err(Error::value(format!(
                "INCO : noms {primal} et {dual} refuses ({} et {} caracteres au plus, une lettre d'abord)",
                Self::PRIMAL,
                Self::DUAL
            )));
        }
        if primal == dual {
            return Err(Error::value(format!("INCO : {primal} nomme a la fois l'inconnue et sa duale")));
        }
        let reserved = |name: &str| LOADS.contains(&name) || DUALS.iter().any(|d| d.0 == name || d.1 == name);
        if let Some(name) = [primal, dual].into_iter().find(|n| reserved(n)) {
            return Err(Error::value(format!(
                "INCO : {name} est reserve, il nomme deja une autre inconnue ou un chargement"
            )));
        }
        SPECIES.with_borrow_mut(|known| {
            let shares = |s: &&Self| [s.primal, s.dual].iter().any(|n| *n == primal || *n == dual);
            match known.iter().find(shares) {
                Some(s) if (s.primal, s.dual) == (primal, dual) => Ok(*s),
                Some(s) => Err(Error::value(format!(
                    "INCO : {primal} et {dual} contredisent la paire {} et {} deja donnee",
                    s.primal, s.dual
                ))),
                None => {
                    let kept = |name: &str| -> &'static str { Box::leak(name.into()) };
                    let new = Self { primal: kept(primal), dual: kept(dual) };
                    known.push(new);
                    Ok(new)
                }
            }
        })
    }

    /// Known species with its rank. The default one is known before any model.
    fn find(wanted: impl Fn(&Self) -> bool) -> Option<(usize, Self)> {
        SPECIES.with_borrow(|known| {
            let named = known.iter().position(&wanted).map(|i| (i + 1, known[i]));
            let taken = |s: &Self| s.primal == Self::DEFAULT.primal || s.dual == Self::DEFAULT.dual;
            let default =
                || (wanted(&Self::DEFAULT) && !known.iter().any(taken)).then_some((0, Self::DEFAULT));
            named.or_else(default)
        })
    }

    /// The species whose concentration has this name.
    pub fn of(primal: &str) -> Option<Self> {
        Self::find(|s| s.primal == primal).map(|s| s.1)
    }
}

pub fn dual_of(primal: &str) -> Option<&'static str> {
    let fixed = DUALS.iter().find(|d| d.0 == primal).map(|d| d.1);
    fixed.or_else(|| Species::of(primal).map(|s| s.dual))
}

pub fn primal_of(dual: &str) -> Option<&'static str> {
    let fixed = DUALS.iter().find(|d| d.1 == dual).map(|d| d.0);
    fixed.or_else(|| Species::find(|s| s.dual == dual).map(|s| s.1.primal))
}

/// Canonical primal name, or `None` for an unknown name.
pub fn primal_name(name: &str) -> Option<&'static str> {
    let fixed = DUALS.iter().find(|d| d.0 == name).map(|d| d.0);
    fixed.or_else(|| Species::of(name).map(|s| s.primal))
}

/// Unknown holding the imaginary part of a displacement, rotation or fluid unknown.
pub fn imaginary_of(primal: &str) -> Option<&'static str> {
    DUALS.iter().find(|d| d.0.strip_prefix('I') == Some(primal)).map(|d| d.0)
}

pub fn is_imaginary(primal: &str) -> bool {
    primal.starts_with('I') && DUALS.iter().any(|d| d.0 == primal)
}

/// Position used to order the components of a solution.
pub fn primal_rank(name: &str) -> usize {
    if name == MULTIPLIER {
        return usize::MAX;
    }
    let species = || Species::find(|s| s.primal == name).map(|s| DUALS.len() + s.0);
    DUALS.iter().position(|d| d.0 == name).or_else(species).unwrap_or(usize::MAX - 1)
}

/// Identical layout of dense element matrices over one zone: `scale x unit`. The
/// scale is a number of the program, such as a modulus written `3.E16`; it is
/// kept apart so that `VIBR` can tell what is left when large terms cancel.
#[derive(Clone, Debug, PartialEq)]
pub struct ElementBlock {
    pub support: Rc<Zone>,
    /// Node that every element also holds, ranked after its own: the support
    /// point of a generalized plane strain model.
    pub pole: Option<NodeId>,
    /// (local node, primal name) of each row and column.
    pub dofs: Vec<(usize, &'static str)>,
    /// Row-major matrices, one after the other. [`ElementBlock::data`] gives the
    /// element matrices themselves.
    pub unit: Rc<Vec<f64>>,
    pub scale: Real,
    /// Relative error of the terms of `unit`: zero for springs.
    pub error: f64,
    /// What `unit` was computed from. Equal terms of different sources may only
    /// be equal up to their error.
    pub source: Source,
}

impl ElementBlock {
    /// Relative round-off of the terms of a computed matrix.
    pub const ROUND_OFF: f64 = 8.0 * f64::EPSILON;

    /// Matrices that are the results of computations.
    pub fn computed(support: Rc<Zone>, dofs: Vec<(usize, &'static str)>, data: Vec<f64>) -> Self {
        Self {
            support,
            pole: None,
            dofs,
            unit: Rc::new(data),
            scale: 1.into(),
            error: Self::ROUND_OFF,
            source: Source::unknown(),
        }
    }

    /// Nodes of each element, in the ranks that `dofs` uses.
    pub fn elements(&self) -> impl Iterator<Item = Cow<'_, [NodeId]>> {
        with_pole(&self.support, self.pole)
    }

    /// Row-major element matrices, one after the other.
    pub fn data(&self) -> Cow<'_, [f64]> {
        let k = self.scale.estimate().0;
        if k == 1.0 {
            return Cow::Borrowed(&self.unit);
        }
        Cow::Owned(self.unit.iter().map(|v| k * v).collect())
    }

    /// Matrices written term by term (`MANU 'RIGI'`), the same on every element.
    pub fn given(support: Rc<Zone>, dofs: Vec<(usize, &'static str)>, data: Vec<f64>) -> Self {
        Self { error: 0.0, source: Source::DATA, ..Self::computed(support, dofs, data) }
    }

    /// Whether every element matrix is symmetric, to the last bit, once the
    /// equation of each row is multiplied by `sign` of its unknown. It reads the
    /// stored terms: nothing else has to follow a matrix through copies and
    /// archives.
    pub fn is_symmetric(&self, sign: impl Fn(&str) -> f64) -> bool {
        let size = self.dofs.len();
        let sign: Vec<f64> = self.dofs.iter().map(|d| sign(d.1)).collect();
        self.unit.chunks_exact(size * size).all(|m| {
            (0..size).all(|i| (0..i).all(|j| sign[i] * m[i * size + j] == sign[j] * m[j * size + i]))
        })
    }

    /// The same matrices times `k`.
    pub fn scaled(&self, k: Real) -> Self {
        Self { scale: self.scale.times(k), ..self.clone() }
    }

    /// Refuses a layout that does not describe one square matrix per element.
    pub fn check(&self) -> Result<()> {
        let size = self.dofs.len();
        let nodes = self.support.kind.nodes() + usize::from(self.pole.is_some());
        let expected = size.checked_mul(size).and_then(|n| n.checked_mul(self.support.len()));
        if size == 0 {
            return Err(Error::value("bloc de RIGIDITE sans inconnue"));
        }
        if self.dofs.iter().any(|d| d.0 >= nodes) || expected != Some(self.unit.len()) {
            return Err(Error::value("bloc de RIGIDITE de dimensions incoherentes"));
        }
        Ok(())
    }
}

/// How `sum(coef * unknown)` compares with the imposed value.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Sense {
    #[default]
    Equal,
    /// `BLOQ MAXI`: never above the imposed value.
    AtMost,
    /// `BLOQ MINI`: never below it.
    AtLeast,
}

/// `sum(coef * unknown)` equal to, or bounded by, the imposed value, enforced by
/// the multiplier carried by its own node.
#[derive(Clone, Debug, PartialEq)]
pub struct Constraint {
    pub sense: Sense,
    pub multiplier: NodeId,
    pub terms: Vec<(NodeId, &'static str, f64)>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum StiffBlock {
    Elements(ElementBlock),
    Constraints(Vec<Constraint>),
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum StiffnessKind {
    #[default]
    Stiffness,
    Conductivity,
    Mass,
    Capacity,
    Damping,
    /// Effect of the stresses on the stiffness (`KSIG`).
    Geometric,
}

impl StiffnessKind {
    /// Subtype of a union: masses stay a mass, any other mixture is read as the
    /// stiffness or conductivity it completes.
    pub fn join(self, other: Self) -> Self {
        let thermal = |k| matches!(k, Self::Conductivity | Self::Capacity);
        match (self, other) {
            (a, b) if a == b => a,
            (a, b) if thermal(a) || thermal(b) => Self::Conductivity,
            _ => Self::Stiffness,
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Stiffness {
    pub blocks: Vec<Rc<StiffBlock>>,
    pub kind: StiffnessKind,
}

impl Stiffness {
    pub fn single(block: StiffBlock, kind: StiffnessKind) -> Self {
        Self { blocks: vec![Rc::new(block)], kind }
    }

    /// Each condition once: a blocking united with itself (`CL ET CL`) still
    /// states its conditions, and carries their multipliers, a single time.
    pub fn constraints(&self) -> impl Iterator<Item = &Constraint> {
        let mut seen = HashSet::new();
        self.blocks
            .iter()
            .flat_map(|b| match &**b {
                StiffBlock::Constraints(c) => c.as_slice(),
                StiffBlock::Elements(_) => &[],
            })
            .filter(move |c| seen.insert(c.multiplier))
    }

    /// Same matrix whose conditions all take the given sense.
    pub fn with_sense(&self, sense: Sense) -> Self {
        let blocks = self.blocks.iter().map(|b| match &**b {
            StiffBlock::Constraints(list) => {
                let list = list.iter().map(|c| Constraint { sense, ..c.clone() }).collect();
                Rc::new(StiffBlock::Constraints(list))
            }
            StiffBlock::Elements(_) => b.clone(),
        });
        Self { blocks: blocks.collect(), kind: self.kind }
    }

    pub fn is_unilateral(&self) -> bool {
        self.constraints().any(|c| c.sense != Sense::Equal)
    }

    pub fn elements(&self) -> impl Iterator<Item = &ElementBlock> {
        self.blocks.iter().filter_map(|b| match &**b {
            StiffBlock::Elements(e) => Some(e),
            StiffBlock::Constraints(_) => None,
        })
    }

    pub fn scaled(&self, k: impl Into<Real>) -> Self {
        let k = k.into();
        let blocks = self
            .blocks
            .iter()
            .map(|b| match &**b {
                StiffBlock::Elements(e) => Rc::new(StiffBlock::Elements(e.scaled(k))),
                StiffBlock::Constraints(_) => b.clone(),
            })
            .collect();
        Self { blocks, kind: self.kind }
    }

    pub fn canonical(&self, nodes: &NodeStore) -> Self {
        let blocks = self
            .blocks
            .iter()
            .map(|b| {
                Rc::new(match &**b {
                    StiffBlock::Elements(e) => StiffBlock::Elements(ElementBlock {
                        support: Rc::new(nodes.canonical_zone(&e.support)),
                        pole: e.pole.map(|n| nodes.canonical(n)),
                        ..e.clone()
                    }),
                    StiffBlock::Constraints(list) => StiffBlock::Constraints(
                        list.iter()
                            .map(|c| Constraint {
                                sense: c.sense,
                                multiplier: nodes.canonical(c.multiplier),
                                terms: c
                                    .terms
                                    .iter()
                                    .map(|&(n, name, v)| (nodes.canonical(n), name, v))
                                    .collect(),
                            })
                            .collect(),
                    ),
                })
            })
            .collect();
        Self { blocks, kind: self.kind }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn species_pair_their_names_once() {
        assert_eq!((dual_of("CO"), primal_of("QCO")), (Some("QCO"), Some("CO")));
        assert_eq!((dual_of("C1"), primal_name("C1")), (None, None));
        let species = Species::declare("C1", "QC1").unwrap();
        assert_eq!(Species::declare("C1", "QC1").unwrap(), species);
        assert_eq!((dual_of("C1"), primal_of("QC1")), (Some("QC1"), Some("C1")));
        assert_ne!(primal_rank("C1"), primal_rank("CO"));
        for (primal, dual) in [
            ("C1", "FLUX"),
            ("C2", "QC1"),
            ("T", "QT"),
            ("C2", "Q"),
            ("LX", "QLX"),
            ("CO2", "QCO2"),
            ("", "Q1"),
            ("C2", "C2"),
        ] {
            assert!(Species::declare(primal, dual).is_err(), "{primal} {dual}");
        }
        for name in LOADS.into_iter().chain(DUALS.iter().flat_map(|d| [d.0, d.1])) {
            let refused = Species::declare("C3", name).unwrap_err().to_string();
            assert!(refused.contains(&format!("{name} est reserve")), "{refused}");
        }
        assert!(Species::declare("TE", "QTE").is_err());
        // Another dual replaces the default one, which then is no name.
        Species::declare("CO", "JCO").unwrap();
        assert_eq!((dual_of("CO"), primal_of("QCO")), (Some("JCO"), None));
        // An imaginary part is that of a fixed unknown.
        Species::declare("IC", "QIC").unwrap();
        assert!(!is_imaginary("IC") && is_imaginary("IP"));
    }
}
