//! Nodal fields (`CHPOINT`) and element fields (`MCHAML`).

use crate::{Curve, Error, ErrorKind, NodeId, NodeStore, Real, Result, Zone};
use std::collections::BTreeMap;
use std::rc::Rc;

/// What a nodal value means when two nodes or two fields meet.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Nature {
    #[default]
    Undetermined,
    /// Continuous quantity: shared nodes must agree.
    Diffuse,
    /// Lumped quantity such as a force: shared nodes add up.
    Discrete,
}

impl Nature {
    pub fn name(self) -> &'static str {
        match self {
            Self::Undetermined => "INDETERMINE",
            Self::Diffuse => "DIFFUS",
            Self::Discrete => "DISCRET",
        }
    }

    pub fn from_keyword(word: &str) -> Option<Self> {
        match word.get(..4)? {
            "INDE" => Some(Self::Undetermined),
            "DIFF" => Some(Self::Diffuse),
            "DISC" => Some(Self::Discrete),
            _ => None,
        }
    }

    fn join(self, a: f64, b: f64) -> Result<f64> {
        match self {
            Self::Discrete => Ok(a + b),
            Self::Diffuse if (a - b).abs() <= 1e-10 * a.abs().max(b.abs()) => Ok(a),
            Self::Diffuse => Err(Error::value(format!(
                "champ DIFFUS : deux valeurs differentes au meme noeud ({a:E} et {b:E})"
            ))),
            Self::Undetermined => {
                Err(Error::value("champ de nature INDETERMINE defini deux fois au meme noeud"))
            }
        }
    }
}

pub type NodeValues = BTreeMap<NodeId, f64>;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct NodeField {
    pub comps: Vec<(String, NodeValues)>,
    pub nature: Nature,
    pub title: String,
}

impl NodeField {
    pub fn new(nature: Nature) -> Self {
        Self { nature, ..Self::default() }
    }

    pub fn scalar(name: &str, values: NodeValues, nature: Nature) -> Self {
        Self { comps: vec![(name.to_owned(), values)], nature, title: String::new() }
    }

    pub fn comp(&self, name: &str) -> Option<&NodeValues> {
        self.comps.iter().find(|c| c.0 == name).map(|c| &c.1)
    }

    pub fn comp_mut(&mut self, name: &str) -> &mut NodeValues {
        let i = match self.comps.iter().position(|c| c.0 == name) {
            Some(i) => i,
            None => {
                self.comps.push((name.to_owned(), NodeValues::new()));
                self.comps.len() - 1
            }
        };
        &mut self.comps[i].1
    }

    /// Adds to the value already stored for this unknown.
    pub fn accumulate(&mut self, name: &str, node: NodeId, value: f64) {
        *self.comp_mut(name).entry(node).or_insert(0.0) += value;
    }

    pub fn nodes(&self) -> Vec<NodeId> {
        let set: std::collections::BTreeSet<_> =
            self.comps.iter().flat_map(|c| c.1.keys().copied()).collect();
        set.into_iter().collect()
    }

    pub fn map(&self, f: impl Fn(f64) -> f64) -> Self {
        let mut out = self.clone();
        for v in out.comps.iter_mut().flat_map(|c| c.1.values_mut()) {
            *v = f(*v);
        }
        out
    }

    /// `self + factor * other`, missing values counting as zero.
    pub fn add_scaled(&self, other: &Self, factor: f64) -> Self {
        let mut out = self.clone();
        if self.nature != other.nature {
            out.nature = Nature::Undetermined;
        }
        for (name, values) in &other.comps {
            for (&n, &v) in values {
                out.accumulate(name, n, factor * v);
            }
        }
        out
    }

    /// `ET`: values on shared unknowns combine according to the nature.
    pub fn union(&self, other: &Self) -> Result<Self> {
        let mut out = self.clone();
        if self.nature != other.nature {
            out.nature = Nature::Undetermined;
        }
        let nature = out.nature;
        for (name, values) in &other.comps {
            insert_joined(out.comp_mut(name), values.iter().map(|(&n, &v)| (n, v)), nature)?;
        }
        Ok(out)
    }

    pub fn canonical(&self, nodes: &NodeStore) -> Result<Self> {
        let mut out = Self {
            comps: Vec::with_capacity(self.comps.len()),
            nature: self.nature,
            title: self.title.clone(),
        };
        for (name, values) in &self.comps {
            let moved = values.iter().map(|(&n, &v)| (nodes.canonical(n), v));
            insert_joined(out.comp_mut(name), moved, self.nature)?;
        }
        Ok(out)
    }
}

fn insert_joined(
    into: &mut NodeValues,
    values: impl Iterator<Item = (NodeId, f64)>,
    nature: Nature,
) -> Result<()> {
    for (n, v) in values {
        let joined = match into.get(&n) {
            Some(&old) => nature.join(old, v)?,
            None => v,
        };
        into.insert(n, joined);
    }
    Ok(())
}

/// Where an element field is known inside each element.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Points {
    /// One value per element, valid everywhere in it.
    Constant,
    Nodes,
    Centre,
    /// Stiffness integration points.
    Gauss,
}

#[derive(Clone, Debug, PartialEq)]
pub struct FieldZone {
    pub support: Rc<Zone>,
    pub points: Points,
    /// Values per element.
    pub per_elem: usize,
    /// `per_elem` values for each element in turn.
    pub comps: Vec<(String, Vec<f64>)>,
    /// Uniform components, as they were given. Any computation drops them.
    pub given: Vec<(String, Real)>,
    /// Material curves, such as `TRAC`, valid over the whole zone.
    pub curves: Vec<(String, Rc<Curve>)>,
}

impl FieldZone {
    pub fn new(support: Rc<Zone>, points: Points, per_elem: usize) -> Self {
        Self { support, points, per_elem, comps: Vec::new(), given: Vec::new(), curves: Vec::new() }
    }

    pub fn comp(&self, name: &str) -> Option<&[f64]> {
        self.comps.iter().find(|c| c.0 == name).map(|c| c.1.as_slice())
    }

    /// The number given for a uniform component that still holds it.
    pub fn given(&self, name: &str) -> Option<Real> {
        let given = self.given.iter().find(|g| g.0 == name)?.1;
        self.comp(name)?.iter().all(|v| *v == given.value()).then_some(given)
    }

    pub fn curve(&self, name: &str) -> Option<&Curve> {
        self.curves.iter().find(|c| c.0 == name).map(|c| &*c.1)
    }

    fn same_layout(&self, other: &Self) -> bool {
        self.points == other.points
            && self.per_elem == other.per_elem
            && self.support.same_support(&other.support)
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ElemField {
    pub zones: Vec<FieldZone>,
    /// Subtype such as `CARACTERISTIQUES` or `CONTRAINTES`.
    pub subtype: String,
}

impl ElemField {
    pub fn component_names(&self) -> Vec<String> {
        let mut out: Vec<String> = Vec::new();
        for (name, _) in self.zones.iter().flat_map(|z| &z.comps) {
            if !out.contains(name) {
                out.push(name.clone());
            }
        }
        out
    }

    pub fn map(&self, f: impl Fn(f64) -> f64) -> Self {
        let mut out = self.computed();
        for v in out.zones.iter_mut().flat_map(|z| &mut z.comps).flat_map(|c| &mut c.1) {
            *v = f(*v);
        }
        out
    }

    /// The same field, about to be changed by a computation.
    pub fn computed(&self) -> Self {
        let mut out = self.clone();
        out.zones.iter_mut().for_each(|z| z.given.clear());
        out
    }

    /// Joins disjoint zones or components; `on_shared` decides what happens to
    /// a component that both fields define on the same support.
    pub fn combine(
        &self,
        other: &Self,
        on_shared: impl Fn(f64, f64) -> Result<f64>,
        on_new: impl Fn(f64) -> f64,
    ) -> Result<Self> {
        let mut out = self.computed();
        for zone in &other.zones {
            let Some(target) = out.zones.iter_mut().find(|z| z.same_layout(zone)) else {
                let mut zone = zone.clone();
                zone.given.clear();
                for v in zone.comps.iter_mut().flat_map(|c| &mut c.1) {
                    *v = on_new(*v);
                }
                out.zones.push(zone);
                continue;
            };
            for (name, curve) in &zone.curves {
                match target.curve(name) {
                    Some(old) if old == &**curve => {}
                    Some(_) => return Err(Error::value(format!("courbe {name} definie deux fois"))),
                    None => target.curves.push((name.clone(), curve.clone())),
                }
            }
            for (name, values) in &zone.comps {
                match target.comps.iter_mut().find(|c| c.0 == *name) {
                    Some((_, old)) => {
                        for (a, &b) in old.iter_mut().zip(values) {
                            *a = on_shared(*a, b)?;
                        }
                    }
                    None => target.comps.push((name.clone(), values.iter().map(|&v| on_new(v)).collect())),
                }
            }
        }
        Ok(out)
    }

    /// `ET`: a component defined twice on the same elements must agree.
    pub fn union(&self, other: &Self) -> Result<Self> {
        let mut out = self.combine(
            other,
            |a, b| {
                if a == b {
                    Ok(a)
                } else {
                    Err(Error::new(
                        ErrorKind::Value,
                        "meme composante definie deux fois avec des valeurs differentes",
                    ))
                }
            },
            |v| v,
        )?;
        // Nothing was computed: what both fields give still holds.
        for zone in self.zones.iter().chain(&other.zones) {
            let Some(target) = out.zones.iter_mut().find(|z| z.same_layout(zone)) else { continue };
            for (name, given) in &zone.given {
                match target.given.iter().position(|g| g.0 == *name) {
                    None => target.given.push((name.clone(), *given)),
                    // Two numbers of the same double.
                    Some(at) if target.given[at].1 != *given => {
                        target.given[at].1 = target.given[at].1.either(*given);
                    }
                    Some(_) => {}
                }
            }
        }
        Ok(out)
    }

    pub fn canonical(&self, nodes: &NodeStore) -> Self {
        let mut out = self.clone();
        for z in &mut out.zones {
            z.support = Rc::new(nodes.canonical_zone(&z.support));
        }
        out
    }
}
