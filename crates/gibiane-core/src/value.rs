//! Values a Gibiane name can hold.

use crate::ast::Procedure;
use crate::{ElemField, Error, Mesh, Model, NodeField, NodeId, NodeStore, Options, Real, Result, Stiffness};
use std::cell::RefCell;
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::rc::Rc;

#[derive(Clone, Debug)]
pub enum Key {
    Int(i64),
    Real(f64),
    Word(String),
    Bool(bool),
    Point(NodeId),
}

impl Key {
    fn rank(&self) -> u8 {
        match self {
            Self::Int(_) => 0,
            Self::Real(_) => 1,
            Self::Word(_) => 2,
            Self::Bool(_) => 3,
            Self::Point(_) => 4,
        }
    }

    pub fn value(&self) -> Value {
        match self {
            Self::Int(i) => Value::Int(*i),
            Self::Real(r) => Value::real(*r),
            Self::Word(w) => Value::word(w),
            Self::Bool(b) => Value::Bool(*b),
            Self::Point(p) => Value::Point(*p),
        }
    }
}

impl TryFrom<&Value> for Key {
    type Error = Error;

    fn try_from(v: &Value) -> Result<Self> {
        match v {
            Value::Int(i) => Ok(Self::Int(*i)),
            Value::Real(r) => Ok(Self::Real(r.value())),
            Value::Word(w) => Ok(Self::Word(w.trim_end().to_owned())),
            Value::Bool(b) => Ok(Self::Bool(*b)),
            Value::Point(p) => Ok(Self::Point(*p)),
            other => Err(Error::unsupported(format!("indice de TABLE de type {}", other.type_name()))),
        }
    }
}

impl Ord for Key {
    fn cmp(&self, other: &Self) -> Ordering {
        match (self, other) {
            (Self::Int(a), Self::Int(b)) => a.cmp(b),
            (Self::Real(a), Self::Real(b)) => a.total_cmp(b),
            (Self::Word(a), Self::Word(b)) => a.cmp(b),
            (Self::Bool(a), Self::Bool(b)) => a.cmp(b),
            (Self::Point(a), Self::Point(b)) => a.cmp(b),
            _ => self.rank().cmp(&other.rank()),
        }
    }
}

impl PartialOrd for Key {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for Key {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Key {}

pub type Table = BTreeMap<Key, Value>;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Curve {
    pub x_name: String,
    pub y_name: String,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// Empty when none was chosen: a drawing then picks one by rank.
    pub color: String,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Evolution {
    pub curves: Vec<Curve>,
}

/// One load of a `CHARGEMENT`: a field scaled by a function of time.
#[derive(Clone, Debug)]
pub struct Load {
    /// `MECA`, `T`, `DIMP`...
    pub name: String,
    pub field: Rc<NodeField>,
    pub evolution: Rc<Evolution>,
    /// What a follower load turns with: the boundary under the pressure `field`
    /// (`PSUI`), or the segment that carries the forces `field` along (`FSUI`).
    pub follows: Option<Rc<Mesh>>,
    /// `'LIBRE'`: fixed to space, not tied to the structure (`'LIE '`, the default).
    pub libre: bool,
}

/// One mesh of a `DEFORME`, moved by `factor` times a displacement field.
#[derive(Clone, Debug)]
pub struct Shape {
    pub mesh: Rc<Mesh>,
    pub field: Option<Rc<NodeField>>,
    pub factor: f64,
    pub color: String,
    /// The `VECTEUR` given to `DEFO`, drawn from the moved nodes.
    pub arrows: Vec<Arrows>,
}

/// `VECTEUR`: arrows of length `factor` times some components of a field. When
/// `VECT` chose the factor, those components are fractions of their largest value.
#[derive(Clone, Debug)]
pub struct Arrows {
    pub field: Rc<NodeField>,
    pub factor: f64,
    pub comps: Vec<String>,
    pub color: String,
}

/// Cloning is cheap: large objects are shared, and only tables are mutable.
#[derive(Clone, Debug)]
pub enum Value {
    /// `ANNULE`: an optional argument that was not given.
    Null,
    Int(i64),
    Real(Real),
    Word(Rc<str>),
    Bool(bool),
    Point(NodeId),
    Mesh(Rc<Mesh>),
    Reals(Rc<Vec<f64>>),
    Ints(Rc<Vec<i64>>),
    Words(Rc<Vec<String>>),
    NodeField(Rc<NodeField>),
    /// `LISTCHPO`: fields in order, as `SUIT` and `POD` give them.
    NodeFields(Rc<Vec<NodeField>>),
    ElemField(Rc<ElemField>),
    Model(Rc<Model>),
    Stiffness(Rc<Stiffness>),
    Table(Rc<RefCell<Table>>),
    Evolution(Rc<Evolution>),
    Procedure(Rc<Procedure>),
    Loading(Rc<Vec<Load>>),
    Deformed(Rc<Vec<Shape>>),
    Vectors(Rc<Vec<Arrows>>),
    /// `NUAGE`: named columns.
    Cloud(Rc<Vec<(String, Value)>>),
    /// `CONFIGUR`: the `OPTI` settings at the time of `OPTI CONF`.
    Configur(Rc<Options>),
    /// `CONFIGURATION` of `FORME`: the nodes and where they were. Cast3M calls it
    /// `CONFIGUR` too; the settings above are an extension of this engine.
    Positions(Rc<Vec<(NodeId, [f64; 3])>>),
}

impl Value {
    pub fn word(text: &str) -> Self {
        Self::Word(text.into())
    }

    /// A computed real.
    pub fn real(v: f64) -> Self {
        Self::Real(v.into())
    }

    pub fn type_name(&self) -> &'static str {
        match self {
            Self::Null => "ANNULE",
            Self::Int(_) => "ENTIER",
            Self::Real(_) => "FLOTTANT",
            Self::Word(_) => "MOT",
            Self::Bool(_) => "LOGIQUE",
            Self::Point(_) => "POINT",
            Self::Mesh(_) => "MAILLAGE",
            Self::Reals(_) => "LISTREEL",
            Self::Ints(_) => "LISTENTI",
            Self::Words(_) => "LISTMOTS",
            Self::NodeField(_) => "CHPOINT",
            Self::NodeFields(_) => "LISTCHPO",
            Self::ElemField(_) => "MCHAML",
            Self::Model(_) => "MMODEL",
            Self::Stiffness(_) => "RIGIDITE",
            Self::Table(_) => "TABLE",
            Self::Evolution(_) => "EVOLUTIO",
            Self::Procedure(_) => "PROCEDUR",
            Self::Loading(_) => "CHARGEME",
            Self::Deformed(_) => "DEFORME",
            Self::Vectors(_) => "VECTEUR",
            Self::Cloud(_) => "NUAGE",
            Self::Configur(_) | Self::Positions(_) => "CONFIGUR",
        }
    }

    /// Reads the value as `ty`, widening an integer to a real as Gibiane does.
    pub fn coerce(&self, ty: &str) -> Option<Self> {
        match (self, ty) {
            (Self::Int(i), "FLOTTANT") => Some(Self::Real((*i).into())),
            _ if self.type_name() == ty => Some(self.clone()),
            _ => None,
        }
    }

    /// Replaces nodes merged by `ELIM` with their survivor.
    pub fn canonical(&self, nodes: &NodeStore) -> Result<Self> {
        Ok(match self {
            Self::Point(p) => Self::Point(nodes.canonical(*p)),
            Self::Mesh(m) => Self::Mesh(Rc::new(nodes.canonical_mesh(m))),
            Self::NodeField(f) => Self::NodeField(Rc::new(f.canonical(nodes)?)),
            Self::NodeFields(list) => {
                Self::NodeFields(Rc::new(list.iter().map(|f| f.canonical(nodes)).collect::<Result<_>>()?))
            }
            Self::ElemField(f) => Self::ElemField(Rc::new(f.canonical(nodes))),
            Self::Stiffness(k) => Self::Stiffness(Rc::new(k.canonical(nodes))),
            Self::Model(m) => {
                let mut m = (**m).clone();
                for z in &mut m.zones {
                    z.support = Rc::new(nodes.canonical_zone(&z.support));
                    z.space = z.space.canonical(nodes);
                }
                Self::Model(Rc::new(m))
            }
            Self::Loading(loads) => {
                let mut loads = (**loads).clone();
                for load in &mut loads {
                    load.field = Rc::new(load.field.canonical(nodes)?);
                    load.follows = load.follows.as_ref().map(|m| Rc::new(nodes.canonical_mesh(m)));
                }
                Self::Loading(Rc::new(loads))
            }
            Self::Deformed(shapes) => {
                let mut shapes = (**shapes).clone();
                for shape in &mut shapes {
                    shape.mesh = Rc::new(nodes.canonical_mesh(&shape.mesh));
                    if let Some(f) = &shape.field {
                        shape.field = Some(Rc::new(f.canonical(nodes)?));
                    }
                    for a in &mut shape.arrows {
                        a.field = Rc::new(a.field.canonical(nodes)?);
                    }
                }
                Self::Deformed(Rc::new(shapes))
            }
            Self::Vectors(arrows) => {
                let mut arrows = (**arrows).clone();
                for a in &mut arrows {
                    a.field = Rc::new(a.field.canonical(nodes)?);
                }
                Self::Vectors(Rc::new(arrows))
            }
            Self::Configur(o) if o.space.pole().is_some() => {
                let mut o = (**o).clone();
                o.space = o.space.canonical(nodes);
                Self::Configur(Rc::new(o))
            }
            // The survivor of a merge keeps its own place.
            Self::Positions(places) => Self::Positions(Rc::new(
                places.iter().filter(|p| nodes.canonical(p.0) == p.0).copied().collect(),
            )),
            other => other.clone(),
        })
    }

    /// Calls `see` with every node the value holds, those of its tables included.
    /// `tables` tells the tables already gone through, which may hold themselves.
    pub fn visit_nodes(&self, tables: &mut Vec<Rc<RefCell<Table>>>, see: &mut impl FnMut(NodeId)) {
        fn mesh(m: &Mesh, see: &mut impl FnMut(NodeId)) {
            m.zones.iter().flat_map(|z| &z.conn).for_each(|&n| see(n));
        }
        fn field(f: &NodeField, see: &mut impl FnMut(NodeId)) {
            f.comps.iter().flat_map(|c| c.1.keys()).for_each(|&n| see(n));
        }
        // No wildcard: a new type must say which nodes it holds.
        match self {
            Self::Null
            | Self::Int(_)
            | Self::Real(_)
            | Self::Word(_)
            | Self::Bool(_)
            | Self::Reals(_)
            | Self::Ints(_)
            | Self::Words(_)
            | Self::Evolution(_)
            | Self::Procedure(_) => {}
            Self::Configur(o) => o.space.pole().into_iter().for_each(see),
            // It remembers where nodes were and does not keep them in use.
            Self::Positions(_) => {}
            Self::Point(p) => see(*p),
            Self::Mesh(m) => mesh(m, see),
            Self::NodeField(f) => field(f, see),
            Self::NodeFields(list) => list.iter().for_each(|f| field(f, see)),
            Self::ElemField(f) => f.zones.iter().flat_map(|z| &z.support.conn).for_each(|&n| see(n)),
            Self::Model(m) => m.zones.iter().flat_map(|z| z.nodes()).for_each(see),
            Self::Stiffness(k) => {
                k.elements().flat_map(|e| e.support.conn.iter().copied().chain(e.pole)).for_each(&mut *see);
                for c in k.constraints() {
                    see(c.multiplier);
                    c.terms.iter().for_each(|t| see(t.0));
                }
            }
            Self::Table(t) => {
                if !tables.iter().any(|known| Rc::ptr_eq(known, t)) {
                    tables.push(t.clone());
                    for (key, value) in t.borrow().iter() {
                        if let Key::Point(p) = key {
                            see(*p);
                        }
                        value.visit_nodes(tables, see);
                    }
                }
            }
            Self::Loading(loads) => {
                for load in loads.iter() {
                    field(&load.field, see);
                    load.follows.iter().for_each(|m| mesh(m, see));
                }
            }
            Self::Deformed(shapes) => {
                for shape in shapes.iter() {
                    mesh(&shape.mesh, see);
                    shape.field.iter().for_each(|f| field(f, see));
                    shape.arrows.iter().for_each(|a| field(&a.field, see));
                }
            }
            Self::Vectors(arrows) => arrows.iter().for_each(|a| field(&a.field, see)),
            Self::Cloud(columns) => columns.iter().for_each(|c| c.1.visit_nodes(tables, see)),
        }
    }
}
