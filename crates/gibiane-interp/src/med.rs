//! What `SORT 'MED'` and `LIRE 'MED'` exchange with an HDF5 library.
//!
//! This crate has no external dependency, so it holds no HDF5 code: a binary
//! that links HDF5 calls [`install`] with its [`Codec`] before running programs.

use gibiane_core::ElemKind;
use std::sync::OnceLock;

/// One mesh and its fields. Entities are numbered from 0, and the nodes of an
/// element follow the reference connectivity of MED.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Document {
    pub mesh: String,
    /// Coordinates per node.
    pub dim: usize,
    /// `dim` coordinates for each node in turn.
    pub coords: Vec<f64>,
    /// At most one block per kind.
    pub blocks: Vec<Block>,
    pub node_groups: Vec<Group>,
    pub fields: Vec<Field>,
    /// What the file says and a document cannot hold.
    pub notes: Vec<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Block {
    pub kind: ElemKind,
    /// `kind.nodes()` nodes for each element in turn.
    pub conn: Vec<usize>,
    pub groups: Vec<Group>,
}

/// Named entities of one type.
#[derive(Clone, Debug, PartialEq)]
pub struct Group {
    pub name: String,
    pub members: Vec<usize>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Field {
    pub name: String,
    pub components: Vec<String>,
    pub parts: Vec<Part>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Support {
    Nodes,
    /// One value per element.
    Cells(ElemKind),
    /// One value per node of each element.
    CellNodes(ElemKind),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Part {
    pub support: Support,
    /// The nodes that hold a value, or `None` for all of them.
    pub profile: Option<Vec<usize>>,
    /// Values of each component, entity by entity.
    pub values: Vec<Vec<f64>>,
}

pub trait Codec: Send + Sync {
    /// Creates `path`; fails without touching a file that already exists.
    fn write(&self, path: &str, document: &Document) -> Result<(), String>;
    /// Fails on content a [`Document`] cannot hold.
    fn read(&self, path: &str) -> Result<Document, String>;
}

static CODEC: OnceLock<&'static dyn Codec> = OnceLock::new();

/// Gives MED files to every later run of this process. The first call wins.
pub fn install(codec: &'static dyn Codec) {
    let _ = CODEC.set(codec);
}

pub(crate) fn codec() -> Option<&'static dyn Codec> {
    CODEC.get().copied()
}
