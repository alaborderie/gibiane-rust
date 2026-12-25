//! Unassembled matrices (`RIGIDITE`) and the primal/dual unknown names.

use crate::{Error, NodeId, NodeStore, Real, Result, Source, Zone};
use std::borrow::Cow;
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

pub fn dual_of(primal: &str) -> Option<&'static str> {
    DUALS.iter().find(|d| d.0 == primal).map(|d| d.1)
}

pub fn primal_of(dual: &str) -> Option<&'static str> {
    DUALS.iter().find(|d| d.1 == dual).map(|d| d.0)
}

/// Canonical primal name, or `None` for an unknown name.
pub fn primal_name(name: &str) -> Option<&'static str> {
    DUALS.iter().find(|d| d.0 == name).map(|d| d.0)
}

/// Unknown holding the imaginary part of a displacement, rotation or fluid unknown.
pub fn imaginary_of(primal: &str) -> Option<&'static str> {
    DUALS.iter().find(|d| d.0.strip_prefix('I') == Some(primal)).map(|d| d.0)
}

pub fn is_imaginary(primal: &str) -> bool {
    primal.starts_with('I') && primal_name(primal).is_some()
}

/// Position used to order the components of a solution.
pub fn primal_rank(name: &str) -> usize {
    DUALS.iter().position(|d| d.0 == name).unwrap_or(DUALS.len())
}

/// Identical layout of dense element matrices over one zone: `scale x unit`. The
/// scale is a number of the program, such as a modulus written `3.E16`; it is
/// kept apart so that `VIBR` can tell what is left when large terms cancel.
#[derive(Clone, Debug, PartialEq)]
pub struct ElementBlock {
    pub support: Rc<Zone>,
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
            dofs,
            unit: Rc::new(data),
            scale: 1.into(),
            error: Self::ROUND_OFF,
            source: Source::unknown(),
        }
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
        let expected = size.checked_mul(size).and_then(|n| n.checked_mul(self.support.len()));
        if size == 0 {
            return Err(Error::value("bloc de RIGIDITE sans inconnue"));
        }
        if self.dofs.iter().any(|d| d.0 >= self.support.kind.nodes()) || expected != Some(self.unit.len()) {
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
