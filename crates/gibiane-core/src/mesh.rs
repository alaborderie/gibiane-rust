//! Nodes and typed element zones.

use crate::{Error, ErrorKind, Result};
use std::rc::Rc;

pub type NodeId = usize;

/// Most nodes a session may hold, and most entries of one connectivity list
/// (as many as 10 million triangles or 7.5 million quadrangles). Larger
/// requests are refused before anything is allocated for them.
pub const MAX_NODES: usize = 5_000_000;
pub const MAX_CONNECTIVITY: usize = 30_000_000;

fn out_of_memory() -> Error {
    Error::new(ErrorKind::Mesh, "memoire insuffisante pour ce maillage")
}

/// Refuses a connectivity list over the cap, without allocating it.
pub fn check_connectivity(kind: ElemKind, elements: usize) -> Result<usize> {
    let entries = elements.saturating_mul(kind.nodes());
    if entries > MAX_CONNECTIVITY {
        return Err(Error::new(
            ErrorKind::Mesh,
            format!("maillage trop grand : {elements} elements {}", kind.name()),
        ));
    }
    Ok(entries)
}

/// Empty connectivity list with room for `elements` elements of `kind`.
pub fn connectivity(kind: ElemKind, elements: usize) -> Result<Vec<NodeId>> {
    let entries = check_connectivity(kind, elements)?;
    let mut out = Vec::new();
    out.try_reserve_exact(entries).map_err(|_| out_of_memory())?;
    Ok(out)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum ElemKind {
    Poi1,
    Seg2,
    Seg3,
    Tri3,
    Tri6,
    Qua4,
    Qua8,
    Tet4,
    Pyr5,
    Pri6,
    Cub8,
    Te10,
    Cu20,
    Pr15,
    Py13,
    /// Complete quadratic elements (`QUAF`): a node at the centre of each face and
    /// of the solid as well.
    Tri7,
    Qua9,
    Te15,
    Py19,
    Pr21,
    Cu27,
    /// Two facing lines (`RACC`) or surfaces (`LIAI`): the nodes of the first one,
    /// then those of the second in the same order.
    Rac2,
    Rac3,
    Lia3,
    Lia4,
    Lia6,
    Lia8,
}

impl ElemKind {
    const ALL: [(Self, &'static str, usize, usize); 27] = [
        (Self::Poi1, "POI1", 1, 0),
        (Self::Seg2, "SEG2", 2, 1),
        (Self::Seg3, "SEG3", 3, 1),
        (Self::Tri3, "TRI3", 3, 2),
        (Self::Tri6, "TRI6", 6, 2),
        (Self::Qua4, "QUA4", 4, 2),
        (Self::Qua8, "QUA8", 8, 2),
        (Self::Tet4, "TET4", 4, 3),
        (Self::Pyr5, "PYR5", 5, 3),
        (Self::Pri6, "PRI6", 6, 3),
        (Self::Cub8, "CUB8", 8, 3),
        (Self::Te10, "TE10", 10, 3),
        (Self::Cu20, "CU20", 20, 3),
        (Self::Pr15, "PR15", 15, 3),
        (Self::Py13, "PY13", 13, 3),
        (Self::Tri7, "TRI7", 7, 2),
        (Self::Qua9, "QUA9", 9, 2),
        (Self::Te15, "TE15", 15, 3),
        (Self::Py19, "PY19", 19, 3),
        (Self::Pr21, "PR21", 21, 3),
        (Self::Cu27, "CU27", 27, 3),
        (Self::Rac2, "RAC2", 4, 1),
        (Self::Rac3, "RAC3", 6, 1),
        (Self::Lia3, "LIA3", 6, 2),
        (Self::Lia4, "LIA4", 8, 2),
        (Self::Lia6, "LIA6", 12, 2),
        (Self::Lia8, "LIA8", 16, 2),
    ];

    fn row(self) -> &'static (Self, &'static str, usize, usize) {
        &Self::ALL[self as usize]
    }

    pub fn from_name(name: &str) -> Option<Self> {
        Self::ALL.iter().find(|r| r.1 == name).map(|r| r.0)
    }

    pub fn name(self) -> &'static str {
        self.row().1
    }

    pub fn nodes(self) -> usize {
        self.row().2
    }

    /// Topological dimension.
    pub fn dim(self) -> usize {
        self.row().3
    }

    pub fn is_quadratic(self) -> bool {
        self.linear() != self
    }

    /// The element with the same corners and no mid-side nodes.
    pub fn linear(self) -> Self {
        match self {
            Self::Seg3 => Self::Seg2,
            Self::Tri6 | Self::Tri7 => Self::Tri3,
            Self::Qua8 | Self::Qua9 => Self::Qua4,
            Self::Te10 | Self::Te15 => Self::Tet4,
            Self::Py13 | Self::Py19 => Self::Pyr5,
            Self::Pr15 | Self::Pr21 => Self::Pri6,
            Self::Cu20 | Self::Cu27 => Self::Cub8,
            Self::Rac3 => Self::Rac2,
            Self::Lia6 => Self::Lia3,
            Self::Lia8 => Self::Lia4,
            _ => self,
        }
    }

    /// The element with the same corners and mid-side nodes only, if there is one.
    pub fn quadratic(self) -> Option<Self> {
        Self::ALL
            .iter()
            .map(|r| r.0)
            .find(|k| k.is_quadratic() && !k.has_centres() && k.linear() == self.linear())
    }

    /// The element of the `QUAF` family with the same corners. A line has no face:
    /// its complete element is SEG3.
    pub fn complete(self) -> Option<Self> {
        match self.linear() {
            Self::Seg2 => Some(Self::Seg3),
            linear => Self::ALL.iter().map(|r| r.0).find(|k| k.has_centres() && k.linear() == linear),
        }
    }

    /// Does the element have nodes at the centre of its faces? They follow the
    /// nodes of the element that has mid-side nodes only.
    pub fn has_centres(self) -> bool {
        matches!(self, Self::Tri7 | Self::Qua9 | Self::Te15 | Self::Py19 | Self::Pr21 | Self::Cu27)
    }

    /// The element without its centre nodes; its nodes come first in this one.
    pub fn without_centres(self) -> Self {
        if self.has_centres() { self.quadratic().unwrap_or(self) } else { self }
    }

    /// Does the element join two facing lines or surfaces?
    pub fn is_interface(self) -> bool {
        matches!(self, Self::Rac2 | Self::Rac3 | Self::Lia3 | Self::Lia4 | Self::Lia6 | Self::Lia8)
    }

    /// The element that joins two of this one, facing each other.
    pub fn interface(self) -> Option<Self> {
        Some(match self {
            Self::Seg2 => Self::Rac2,
            Self::Seg3 => Self::Rac3,
            Self::Tri3 => Self::Lia3,
            Self::Qua4 => Self::Lia4,
            Self::Tri6 => Self::Lia6,
            Self::Qua8 => Self::Lia8,
            _ => return None,
        })
    }

    /// Are there shape functions, hence finite elements, for this one?
    pub fn has_shape_functions(self) -> bool {
        !(self.has_centres() || self.is_interface() || matches!(self, Self::Pr15 | Self::Py13))
    }

    /// Local nodes that are corners, in the order of the linear element.
    pub fn corners(self) -> &'static [usize] {
        match self {
            Self::Seg3 => &[0, 2],
            Self::Tri6 | Self::Tri7 => &[0, 2, 4],
            Self::Qua8 | Self::Qua9 => &[0, 2, 4, 6],
            Self::Te10 | Self::Te15 => &[0, 2, 4, 9],
            Self::Py13 | Self::Py19 => &[0, 2, 4, 6, 12],
            Self::Pr15 | Self::Pr21 => &[0, 2, 4, 9, 11, 13],
            Self::Cu20 | Self::Cu27 => &[0, 2, 4, 6, 12, 14, 16, 18],
            Self::Rac3 => &[0, 2, 3, 5],
            Self::Lia6 => &[0, 2, 4, 6, 8, 10],
            Self::Lia8 => &[0, 2, 4, 6, 8, 10, 12, 14],
            _ => &[0, 1, 2, 3, 4, 5, 6, 7][..self.nodes()],
        }
    }

    /// Local nodes of each face of a solid, turning counterclockwise seen from
    /// outside a positively oriented element, corners and mid-side nodes in turn.
    /// The centre of the face, if it has a node, comes last.
    pub fn faces(self) -> &'static [&'static [usize]] {
        match self {
            Self::Tet4 => &[&[0, 2, 1], &[0, 1, 3], &[1, 2, 3], &[2, 0, 3]],
            Self::Pyr5 => &[&[0, 3, 2, 1], &[0, 1, 4], &[1, 2, 4], &[2, 3, 4], &[3, 0, 4]],
            Self::Pri6 => &[&[0, 2, 1], &[3, 4, 5], &[0, 1, 4, 3], &[1, 2, 5, 4], &[2, 0, 3, 5]],
            Self::Cub8 => {
                &[&[0, 3, 2, 1], &[4, 5, 6, 7], &[0, 1, 5, 4], &[1, 2, 6, 5], &[2, 3, 7, 6], &[3, 0, 4, 7]]
            }
            Self::Te10 => {
                &[&[0, 5, 4, 3, 2, 1], &[0, 1, 2, 7, 9, 6], &[2, 3, 4, 8, 9, 7], &[4, 5, 0, 6, 9, 8]]
            }
            Self::Cu20 => &[
                &[0, 7, 6, 5, 4, 3, 2, 1],
                &[12, 13, 14, 15, 16, 17, 18, 19],
                &[0, 1, 2, 9, 14, 13, 12, 8],
                &[2, 3, 4, 10, 16, 15, 14, 9],
                &[4, 5, 6, 11, 18, 17, 16, 10],
                &[6, 7, 0, 8, 12, 19, 18, 11],
            ],
            Self::Py13 => &[
                &[0, 7, 6, 5, 4, 3, 2, 1],
                &[0, 1, 2, 9, 12, 8],
                &[2, 3, 4, 10, 12, 9],
                &[4, 5, 6, 11, 12, 10],
                &[6, 7, 0, 8, 12, 11],
            ],
            Self::Pr15 => &[
                &[0, 5, 4, 3, 2, 1],
                &[9, 10, 11, 12, 13, 14],
                &[0, 1, 2, 7, 11, 10, 9, 6],
                &[2, 3, 4, 8, 13, 12, 11, 7],
                &[4, 5, 0, 6, 9, 14, 13, 8],
            ],
            Self::Te15 => &[
                &[0, 5, 4, 3, 2, 1, 10],
                &[0, 1, 2, 7, 9, 6, 11],
                &[2, 3, 4, 8, 9, 7, 12],
                &[4, 5, 0, 6, 9, 8, 13],
            ],
            Self::Py19 => &[
                &[0, 7, 6, 5, 4, 3, 2, 1, 13],
                &[0, 1, 2, 9, 12, 8, 14],
                &[2, 3, 4, 10, 12, 9, 15],
                &[4, 5, 6, 11, 12, 10, 16],
                &[6, 7, 0, 8, 12, 11, 17],
            ],
            Self::Pr21 => &[
                &[0, 5, 4, 3, 2, 1, 15],
                &[9, 10, 11, 12, 13, 14, 16],
                &[0, 1, 2, 7, 11, 10, 9, 6, 17],
                &[2, 3, 4, 8, 13, 12, 11, 7, 18],
                &[4, 5, 0, 6, 9, 14, 13, 8, 19],
            ],
            Self::Cu27 => &[
                &[0, 7, 6, 5, 4, 3, 2, 1, 20],
                &[12, 13, 14, 15, 16, 17, 18, 19, 21],
                &[0, 1, 2, 9, 14, 13, 12, 8, 22],
                &[2, 3, 4, 10, 16, 15, 14, 9, 23],
                &[4, 5, 6, 11, 18, 17, 16, 10, 24],
                &[6, 7, 0, 8, 12, 19, 18, 11, 25],
            ],
            _ => &[],
        }
    }

    /// Edges as local nodes in the numbering of Cast3M: quadratic surfaces and
    /// lines alternate corner and mid-side nodes. A linear element and its
    /// quadratic counterpart list their edges in the same order.
    ///
    /// Quadratic solids are numbered section by section: the lower face like a
    /// TRI6 or a QUA8, then the middles of the edges that rise from it, then the
    /// apex or the upper face. This order extends the one of the surfaces and
    /// has not been checked against a real Cast3M.
    pub fn edges(self) -> &'static [&'static [usize]] {
        match self {
            Self::Poi1 => &[],
            Self::Seg2 => &[&[0, 1]],
            Self::Seg3 => &[&[0, 1, 2]],
            Self::Tri3 => &[&[0, 1], &[1, 2], &[2, 0]],
            Self::Tri6 | Self::Tri7 => &[&[0, 1, 2], &[2, 3, 4], &[4, 5, 0]],
            Self::Qua4 => &[&[0, 1], &[1, 2], &[2, 3], &[3, 0]],
            Self::Qua8 | Self::Qua9 => &[&[0, 1, 2], &[2, 3, 4], &[4, 5, 6], &[6, 7, 0]],
            Self::Tet4 => &[&[0, 1], &[1, 2], &[2, 0], &[0, 3], &[1, 3], &[2, 3]],
            Self::Pyr5 => &[&[0, 1], &[1, 2], &[2, 3], &[3, 0], &[0, 4], &[1, 4], &[2, 4], &[3, 4]],
            Self::Pri6 => &[&[0, 1], &[1, 2], &[2, 0], &[3, 4], &[4, 5], &[5, 3], &[0, 3], &[1, 4], &[2, 5]],
            Self::Cub8 => &[
                &[0, 1],
                &[1, 2],
                &[2, 3],
                &[3, 0],
                &[4, 5],
                &[5, 6],
                &[6, 7],
                &[7, 4],
                &[0, 4],
                &[1, 5],
                &[2, 6],
                &[3, 7],
            ],
            Self::Te10 | Self::Te15 => {
                &[&[0, 1, 2], &[2, 3, 4], &[4, 5, 0], &[0, 6, 9], &[2, 7, 9], &[4, 8, 9]]
            }
            Self::Cu20 | Self::Cu27 => &[
                &[0, 1, 2],
                &[2, 3, 4],
                &[4, 5, 6],
                &[6, 7, 0],
                &[12, 13, 14],
                &[14, 15, 16],
                &[16, 17, 18],
                &[18, 19, 12],
                &[0, 8, 12],
                &[2, 9, 14],
                &[4, 10, 16],
                &[6, 11, 18],
            ],
            Self::Py13 | Self::Py19 => &[
                &[0, 1, 2],
                &[2, 3, 4],
                &[4, 5, 6],
                &[6, 7, 0],
                &[0, 8, 12],
                &[2, 9, 12],
                &[4, 10, 12],
                &[6, 11, 12],
            ],
            Self::Pr15 | Self::Pr21 => &[
                &[0, 1, 2],
                &[2, 3, 4],
                &[4, 5, 0],
                &[9, 10, 11],
                &[11, 12, 13],
                &[13, 14, 9],
                &[0, 6, 9],
                &[2, 7, 11],
                &[4, 8, 13],
            ],
            // Those of both lines or surfaces, none across the gap.
            Self::Rac2 => &[&[0, 1], &[2, 3]],
            Self::Rac3 => &[&[0, 1, 2], &[3, 4, 5]],
            Self::Lia3 => &[&[0, 1], &[1, 2], &[2, 0], &[3, 4], &[4, 5], &[5, 3]],
            Self::Lia4 => &[&[0, 1], &[1, 2], &[2, 3], &[3, 0], &[4, 5], &[5, 6], &[6, 7], &[7, 4]],
            Self::Lia6 => &[&[0, 1, 2], &[2, 3, 4], &[4, 5, 0], &[6, 7, 8], &[8, 9, 10], &[10, 11, 6]],
            Self::Lia8 => &[
                &[0, 1, 2],
                &[2, 3, 4],
                &[4, 5, 6],
                &[6, 7, 0],
                &[8, 9, 10],
                &[10, 11, 12],
                &[12, 13, 14],
                &[14, 15, 8],
            ],
        }
    }
}

/// Elements of one kind and colour.
#[derive(Clone, Debug, PartialEq)]
pub struct Zone {
    pub kind: ElemKind,
    pub color: String,
    /// Flat connectivity, `kind.nodes()` entries per element.
    pub conn: Vec<NodeId>,
    /// `POI1` only: these points keep nodes that no element of a file uses, so
    /// that a writer whose format allows bare nodes writes no element for them.
    pub loose: bool,
}

impl Zone {
    pub fn new(kind: ElemKind, color: &str, conn: Vec<NodeId>) -> Self {
        debug_assert_eq!(conn.len() % kind.nodes(), 0);
        Self { kind, color: color.to_owned(), conn, loose: false }
    }

    pub fn len(&self) -> usize {
        self.conn.len() / self.kind.nodes()
    }

    pub fn is_empty(&self) -> bool {
        self.conn.is_empty()
    }

    pub fn elements(&self) -> std::slice::ChunksExact<'_, NodeId> {
        self.conn.chunks_exact(self.kind.nodes())
    }

    /// Same elements, colour aside.
    pub fn same_support(&self, other: &Self) -> bool {
        self.kind == other.kind && self.conn == other.conn
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Mesh {
    pub zones: Vec<Zone>,
    /// Sides remembered by the operator that built a surface (`COTE`), or the first
    /// and last faces of a swept volume (`FACE`).
    pub sides: Vec<Rc<Mesh>>,
}

impl Mesh {
    pub fn single(zone: Zone) -> Self {
        Self { zones: vec![zone], sides: Vec::new() }
    }

    pub fn points(nodes: Vec<NodeId>, color: &str) -> Self {
        Self::single(Zone::new(ElemKind::Poi1, color, nodes))
    }

    pub fn element_count(&self) -> usize {
        self.zones.iter().map(Zone::len).sum()
    }

    /// The zones that hold elements. An empty one says nothing of the mesh.
    pub fn filled(&self) -> impl Iterator<Item = &Zone> {
        self.zones.iter().filter(|z| !z.is_empty())
    }

    /// Distinct nodes in order of first appearance.
    pub fn nodes(&self) -> Vec<NodeId> {
        let mut seen = std::collections::HashSet::new();
        self.zones.iter().flat_map(|z| z.conn.iter().copied()).filter(|n| seen.insert(*n)).collect()
    }

    /// Appends elements, dropping those already present.
    pub fn union(&self, other: &Self) -> Self {
        let mut out = self.clone();
        out.sides.clear();
        for zone in &other.zones {
            match out
                .zones
                .iter_mut()
                .find(|z| (z.kind, &z.color, z.loose) == (zone.kind, &zone.color, zone.loose))
            {
                Some(target) => {
                    let known: std::collections::HashSet<Vec<NodeId>> =
                        target.elements().map(<[_]>::to_vec).collect();
                    for e in zone.elements().filter(|e| !known.contains(*e)) {
                        target.conn.extend_from_slice(e);
                    }
                }
                None => out.zones.push(zone.clone()),
            }
        }
        out.zones.retain(|z| !z.is_empty());
        out
    }
}

/// All nodes of the session. Merged nodes keep their id and forward to the
/// survivor, so objects built before `ELIM` stay valid.
#[derive(Clone, Debug, Default)]
pub struct NodeStore {
    coords: Vec<[f64; 3]>,
    density: Vec<f64>,
    alias: Vec<NodeId>,
    merged: bool,
    numbering: Option<Numbering>,
}

/// Numbers `TASS` gave to the nodes, apart from their ids so that no object has
/// to change.
#[derive(Clone, Debug, Default)]
struct Numbering {
    /// Number of each node known then, 0 for one that had merged into another.
    number: Vec<usize>,
    /// Node of each number, from 1.
    node: Vec<NodeId>,
}

impl NodeStore {
    /// Makes room for `extra` nodes. Mesh operators call this before building
    /// anything, so that an oversized request fails instead of aborting.
    pub fn reserve(&mut self, extra: usize) -> Result<()> {
        if extra > MAX_NODES.saturating_sub(self.len()) {
            return Err(Error::new(
                ErrorKind::Mesh,
                format!("maillage trop grand : {extra} noeuds demandes, {MAX_NODES} au plus en tout"),
            ));
        }
        self.coords
            .try_reserve(extra)
            .and_then(|()| self.density.try_reserve(extra))
            .and_then(|()| self.alias.try_reserve(extra))
            .map_err(|_| out_of_memory())
    }

    /// The only way to create a node, so the session cap holds for every caller.
    pub fn add(&mut self, xyz: [f64; 3], density: f64) -> Result<NodeId> {
        self.reserve(1)?;
        self.coords.push(xyz);
        self.density.push(density);
        self.alias.push(self.coords.len() - 1);
        Ok(self.coords.len() - 1)
    }

    pub fn len(&self) -> usize {
        self.coords.len()
    }

    pub fn is_empty(&self) -> bool {
        self.coords.is_empty()
    }

    pub fn has_merged(&self) -> bool {
        self.merged
    }

    pub fn canonical(&self, mut id: NodeId) -> NodeId {
        while self.alias[id] != id {
            id = self.alias[id];
        }
        id
    }

    pub fn merge(&mut self, from: NodeId, into: NodeId) {
        let (from, into) = (self.canonical(from), self.canonical(into));
        if from != into {
            self.alias[from] = into;
            self.merged = true;
        }
    }

    pub fn xyz(&self, id: NodeId) -> [f64; 3] {
        self.coords[self.canonical(id)]
    }

    /// Moves a node, and with it every object that holds it.
    pub fn set_xyz(&mut self, id: NodeId, xyz: [f64; 3]) -> Result<()> {
        if !xyz.iter().all(|x| x.is_finite()) {
            return Err(Error::new(ErrorKind::Mesh, "coordonnees infinies ou indefinies"));
        }
        let id = self.canonical(id);
        self.coords[id] = xyz;
        Ok(())
    }

    /// The number the user knows a node by, from 1: its rank of creation, until
    /// [`Self::renumber`]. Nodes created since then follow.
    pub fn number(&self, id: NodeId) -> usize {
        let Some(Numbering { number, node }) = &self.numbering else { return id + 1 };
        let id = self.canonical(id);
        number.get(id).copied().unwrap_or_else(|| node.len() + id - number.len() + 1)
    }

    /// The node of that number.
    pub fn numbered(&self, n: usize) -> Option<NodeId> {
        let rank = n.checked_sub(1)?;
        let id = match &self.numbering {
            None => rank,
            Some(Numbering { number, node }) => match node.get(rank) {
                Some(&id) => id,
                None => number.len() + rank - node.len(),
            },
        };
        (id < self.len()).then(|| self.canonical(id))
    }

    /// Every node that did not merge into another, in the order of the numbers.
    pub fn in_order(&self) -> Vec<NodeId> {
        let numbered = self.numbering.as_ref().map_or(0, |n| n.number.len());
        let known = self.numbering.iter().flat_map(|n| n.node.iter().copied());
        known.chain(numbered..self.len()).filter(|&id| self.alias[id] == id).collect()
    }

    /// Numbers from 1 the nodes of `first` as they come, then the others in their
    /// former order. Coordinates and connectivities do not change.
    pub fn renumber(&mut self, first: &[NodeId]) {
        let former = self.in_order();
        let mut number = vec![0; self.len()];
        let mut node = Vec::with_capacity(former.len());
        for id in first.iter().map(|&id| self.canonical(id)).chain(former) {
            if number[id] == 0 {
                node.push(id);
                number[id] = node.len();
            }
        }
        self.numbering = Some(Numbering { number, node });
    }

    pub fn density(&self, id: NodeId) -> f64 {
        self.density[self.canonical(id)]
    }

    pub fn set_density(&mut self, id: NodeId, density: f64) {
        let id = self.canonical(id);
        self.density[id] = density;
    }

    pub fn distance(&self, a: NodeId, b: NodeId) -> f64 {
        norm(sub(self.xyz(b), self.xyz(a)))
    }

    pub fn canonical_mesh(&self, mesh: &Mesh) -> Mesh {
        Mesh {
            zones: mesh.zones.iter().map(|z| self.canonical_zone(z)).collect(),
            sides: mesh.sides.iter().map(|s| Rc::new(self.canonical_mesh(s))).collect(),
        }
    }

    pub fn canonical_zone(&self, zone: &Zone) -> Zone {
        Zone { conn: zone.conn.iter().map(|&n| self.canonical(n)).collect(), ..zone.clone() }
    }
}

pub fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub fn scale(a: [f64; 3], k: f64) -> [f64; 3] {
    a.map(|x| x * k)
}

pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

pub fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// Unit vector, or a mesh error when the length is zero.
pub fn unit(a: [f64; 3]) -> Result<[f64; 3]> {
    let n = norm(a);
    if n > 0.0 {
        Ok(scale(a, 1.0 / n))
    } else {
        Err(Error::new(ErrorKind::Mesh, "vecteur ou element de longueur nulle"))
    }
}
