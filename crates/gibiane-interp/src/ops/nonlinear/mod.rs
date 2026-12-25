//! Nonlinear and transient analyses, and the operators they are built from.

mod dyne;
mod operators;
mod pasapas;

pub use dyne::dyne;
pub use operators::{
    diagonal, geometric_stiffness, hooke_matrix, krylov, lumped, negative_eigenvalues, pressure, principal,
    radiation, scalar_product, scalar_square, tangent_stiffness, von_mises, zero,
};
pub use pasapas::{dyn_nl, pasapas};

use crate::args::Item;
use crate::eval::Interp;
use crate::ops::list::interpolation;
use gibiane_core::{Error, Key, NodeField, Result, Table, Value};
use std::cell::RefCell;
use std::rc::Rc;

/// The table that drives an analysis.
pub(in crate::ops) struct Settings(pub(in crate::ops) Rc<RefCell<Table>>);

impl Settings {
    /// Entry of the table, with merged nodes resolved as for an operand.
    pub(in crate::ops) fn get(&self, it: &Interp, name: &str) -> Result<Option<Value>> {
        let value = self.0.borrow().get(&Key::Word(name.to_owned())).cloned();
        match value {
            None | Some(Value::Null) => Ok(None),
            Some(v) if it.nodes.has_merged() => v.canonical(&it.nodes).map(Some),
            Some(v) => Ok(Some(v)),
        }
    }

    /// Entry read by `take`, which returns nothing for a wrong type.
    pub(in crate::ops) fn read<T>(
        &self,
        it: &Interp,
        name: &str,
        wanted: &str,
        take: impl Fn(&Value) -> Option<T>,
    ) -> Result<Option<T>> {
        let Some(value) = self.get(it, name)? else { return Ok(None) };
        let wrong = || {
            let found = Item::computed(value.clone()).describe();
            Error::operand(format!("indice {name} : on attend {wanted}, pas {found}"))
        };
        take(&value).map(Some).ok_or_else(wrong)
    }

    pub(in crate::ops) fn real(&self, it: &Interp, name: &str) -> Result<Option<f64>> {
        self.read(it, name, "FLOTTANT", |v| match v {
            Value::Int(v) => Some(*v as f64),
            Value::Real(v) => Some(v.value()),
            _ => None,
        })
    }

    fn logical(&self, it: &Interp, name: &str) -> Result<bool> {
        let given = self.read(it, name, "LOGIQUE", |v| match v {
            Value::Bool(b) => Some(*b),
            _ => None,
        })?;
        Ok(given.unwrap_or(false))
    }

    pub(in crate::ops) fn table(&self, it: &Interp, name: &str) -> Result<Option<Self>> {
        self.read(it, name, "TABLE", |v| match v {
            Value::Table(t) => Some(Self(t.clone())),
            _ => None,
        })
    }

    /// `name . 0`
    fn initial(&self, it: &Interp, name: &str) -> Result<Option<Value>> {
        let Some(table) = self.table(it, name)? else { return Ok(None) };
        let value = table.0.borrow().get(&Key::Int(0)).cloned();
        value.map(|v| v.canonical(&it.nodes)).transpose()
    }

    fn initial_field(&self, it: &Interp, name: &str) -> Result<Option<Rc<NodeField>>> {
        match self.initial(it, name)? {
            None => Ok(None),
            Some(Value::NodeField(f)) => Ok(Some(f)),
            Some(_) => Err(Error::operand(format!("{name} . 0 doit etre un CHPOINT"))),
        }
    }
}

macro_rules! entries {
    ($($take:ident $variant:ident $name:literal $ty:ty;)*) => {
        impl Settings {$(
            pub(in crate::ops) fn $take(&self, it: &Interp, name: &str) -> Result<Option<$ty>> {
                self.read(it, name, $name, |v| match v {
                    Value::$variant(v) => Some(v.clone()),
                    _ => None,
                })
            }
        )*}
    };
}

entries! {
    reals Reals "LISTREEL" Rc<Vec<f64>>;
    stiffness Stiffness "RIGIDITE" Rc<gibiane_core::Stiffness>;
    model Model "MMODEL" Rc<gibiane_core::Model>;
    elem_field ElemField "MCHAML" Rc<gibiane_core::ElemField>;
    mesh Mesh "MAILLAGE" Rc<gibiane_core::Mesh>;
    loading Loading "CHARGEMENT" Rc<Vec<gibiane_core::Load>>;
}

fn absent(name: &str) -> Error {
    Error::operand(format!("il manque l'indice {name} dans la TABLE"))
}

struct History {
    name: String,
    field: Rc<NodeField>,
    factor: Box<dyn Fn(f64) -> f64>,
    /// Slope of `factor` just after a time.
    slope: Box<dyn Fn(f64) -> f64>,
    /// Set for a load that follows the structure.
    follower: Option<Rc<gibiane_fem::Follower>>,
}

/// Right-hand slope of the function that `interpolation` gives, constant beyond
/// its points.
fn slope_after(x: &[f64], y: &[f64]) -> impl Fn(f64) -> f64 + use<> {
    let points: Vec<(f64, f64)> = x.iter().copied().zip(y.iter().copied()).collect();
    move |t| {
        let around = |p: &&[(f64, f64)]| p[0].0.min(p[1].0) <= t && t < p[0].0.max(p[1].0);
        points.windows(2).find(around).map_or(0.0, |p| (p[1].1 - p[0].1) / (p[1].0 - p[0].0))
    }
}

/// Loads of a `CHARGEMENT`, ready to be evaluated at any time.
#[derive(Default)]
struct Histories(Vec<History>);

impl Histories {
    /// Refuses the loads whose name is not in `known`: they would be lost.
    fn new(loads: &[gibiane_core::Load], known: &[&str]) -> Result<Self> {
        let one = |load: &gibiane_core::Load| {
            if !known.contains(&load.name.as_str()) {
                return Err(Error::unsupported(format!("CHARGEMENT de nom {}", load.name)));
            }
            let curve =
                load.evolution.curves.first().ok_or_else(|| Error::value("CHARGEMENT sans evolution"))?;
            Ok(History {
                name: load.name.clone(),
                field: load.field.clone(),
                factor: Box::new(interpolation(&curve.x, &curve.y)?),
                slope: Box::new(slope_after(&curve.x, &curve.y)),
                follower: None,
            })
        };
        loads.iter().map(one).collect::<Result<_>>().map(Self)
    }

    /// Sum of the loads of these names at a time, if there are any.
    fn at(&self, names: &[&str], time: f64) -> Option<NodeField> {
        self.sum(names, |h| (h.factor)(time))
    }

    /// The loads that follow the structure, and their factors at a time.
    fn following(&self, time: f64) -> Vec<(Rc<gibiane_fem::Follower>, f64)> {
        self.0.iter().filter_map(|h| Some((h.follower.clone()?, (h.factor)(time)))).collect()
    }

    /// How fast that sum changes just after a time.
    fn rate(&self, names: &[&str], time: f64) -> Option<NodeField> {
        self.sum(names, |h| (h.slope)(time))
    }

    fn sum(&self, names: &[&str], factor: impl Fn(&History) -> f64) -> Option<NodeField> {
        let mut sum: Option<NodeField> = None;
        for h in self.0.iter().filter(|h| names.contains(&h.name.as_str())) {
            let factor = factor(h);
            sum = Some(match sum {
                None => h.field.map(|v| v * factor),
                Some(total) => total.add_scaled(&h.field, factor),
            });
        }
        sum
    }
}
