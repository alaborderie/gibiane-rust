//! Object model shared by every crate: values, meshes, fields, matrices,
//! global options, the syntax tree and diagnostics.

pub mod ast;
pub mod error;
pub mod exact;
pub mod field;
pub mod format;
pub mod matrix;
pub mod mesh;
pub mod model;
pub mod options;
pub mod real;
pub mod value;

pub use error::{Error, ErrorKind, Result};
pub use exact::Exact;
pub use field::{ElemField, FieldZone, Nature, NodeField, Points};
pub use matrix::{Constraint, ElementBlock, Sense, Species, StiffBlock, Stiffness, StiffnessKind};
pub use mesh::{ElemKind, Mesh, NodeId, NodeStore, Zone};
pub use model::{Behaviour, Model, ModelZone, Physics, Space};
pub use options::{Options, PlotDevice, SortFormat};
pub use real::{Base, Decimal, Real, Source};
pub use value::{Arrows, Curve, Evolution, Key, Load, Shape, Table, Value};
