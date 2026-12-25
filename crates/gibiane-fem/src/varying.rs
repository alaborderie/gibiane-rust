//! Conductivity `K` and density `RHO` given as functions of the temperature.
//!
//! The conducted power comes from the integral of `K` over the temperature, taken
//! at the nodes of each zone and interpolated by the shape functions. Its gradient
//! is `K grad T`, and a bar carries the exact power between two temperatures
//! whatever the table does in between.
//!
//! The mesh is fixed and nothing is carried through it, so a volume stores
//! `RHO(T) C dT`: the enthalpy of a point is the integral of `RHO C` over the
//! temperature. It is a function of the temperature alone, so that a cycle gives
//! back exactly what it took, whatever the steps.

use crate::algebra::{lump, read};
use crate::element::{conductivity, storage_points, zone_dofs};
use crate::property_law;
use gibiane_core::field::NodeValues;
use gibiane_core::{
    Behaviour, Curve, ElemField, ElementBlock, Error, FieldZone, Model, ModelZone, Nature, NodeField, NodeId,
    NodeStore, Physics, Points, Result, StiffBlock, Stiffness, StiffnessKind,
};

/// Thermal parameters that may be curves of the temperature.
const NAMES: [&str; 2] = ["K", "RHO"];

/// Whether a parameter of the field follows the temperature.
pub fn varies(field: &ElemField) -> bool {
    let follows = |name: &str| NAMES.contains(&name) || property_law::NAMES.contains(&name);
    field.zones.iter().flat_map(|z| &z.curves).any(|c| follows(&c.0))
}

/// Refuses a curve that `MATE` cannot take for the parameter `name` of a model.
pub fn check_temperature_law(model: &Model, name: &str, curve: &Curve) -> Result<()> {
    if property_law::NAMES.contains(&name) {
        return property_law::check(model, name, curve);
    }
    let accepts = |z: &ModelZone| z.physics.is_thermal() && z.behaviour != Behaviour::Orthotropic;
    let conducts = model.zones.iter().any(|z| z.physics == Physics::Conduction);
    if !NAMES.contains(&name) || !conducts || !model.zones.iter().all(accepts) {
        return Err(Error::unsupported(format!("parametre {name} variable (EVOLUTIO)")));
    }
    Law::new(name, curve).map(drop)
}

/// Piecewise linear function of the temperature.
struct Law {
    name: String,
    x: Vec<f64>,
    y: Vec<f64>,
}

impl Law {
    fn new(name: &str, curve: &Curve) -> Result<Self> {
        let named = |given: &str, wanted: &str| given.trim().eq_ignore_ascii_case(wanted);
        if !named(&curve.x_name, "T") || !named(&curve.y_name, name) {
            return Err(Error::operand(format!(
                "parametre {name} variable : on attend EVOL 'MANU' 'T' ... '{name}' ..., pas '{}' et '{}'",
                curve.x_name, curve.y_name
            )));
        }
        let (x, y) = (curve.x.clone(), curve.y.clone());
        if x.len() < 2 || x.len() != y.len() || !x.windows(2).all(|t| t[0] < t[1]) {
            return Err(Error::value(format!(
                "parametre {name} variable : au moins deux temperatures strictement croissantes"
            )));
        }
        if !x.iter().all(|t| t.is_finite()) || !y.iter().all(|v| *v > 0.0 && v.is_finite()) {
            return Err(Error::value(format!("parametre {name} variable : valeurs finies et positives")));
        }
        Ok(Self { name: name.to_owned(), x, y })
    }

    fn ends(&self) -> (f64, f64) {
        (self.x[0], self.x[self.x.len() - 1])
    }

    /// Value at a temperature. The end values go on outside the table, for the
    /// iterations only: `check` refuses a solution there.
    fn at(&self, t: f64) -> f64 {
        let (first, last) = self.ends();
        let t = t.clamp(first, last);
        let i = self.x.partition_point(|x| *x <= t).clamp(1, self.x.len() - 1);
        let share = (t - self.x[i - 1]) / (self.x[i] - self.x[i - 1]);
        self.y[i - 1] * (1.0 - share) + self.y[i] * share
    }

    /// Smallest value from `a` to `b`, and `around` further on both sides.
    fn lowest(&self, a: f64, b: f64, around: f64) -> f64 {
        let (low, high) = (a.min(b) - around, a.max(b) + around);
        let inside = self.x.iter().zip(&self.y).filter(|p| *p.0 > low && *p.0 < high).map(|p| *p.1);
        inside.fold(self.at(low).min(self.at(high)), f64::min)
    }

    /// Exact integral from `a` to `b`.
    fn integral(&self, a: f64, b: f64) -> f64 {
        let (low, high) = (a.min(b), a.max(b));
        let mut sum = 0.0;
        let mut from = (low, self.at(low));
        let inside = self.x.iter().zip(&self.y).map(|(x, y)| (*x, *y)).filter(|p| p.0 > low && p.0 < high);
        for to in inside.chain([(high, self.at(high))]) {
            sum += (to.0 - from.0) * (from.1 + to.1) / 2.0;
            from = to;
        }
        if a <= b { sum } else { -sum }
    }

    fn check(&self, t: f64) -> Result<()> {
        let (first, last) = self.ends();
        // Scaled by the end segments alone: the rest of the table is not used.
        let n = self.x.len();
        let below = 1e-9 * (self.x[1] - first);
        let above = 1e-9 * (last - self.x[n - 2]);
        if t >= first - below && t <= last + above {
            return Ok(());
        }
        Err(Error::value(format!(
            "{}(T) : temperature {t:E} hors de la table, de {first:E} a {last:E}",
            self.name
        )))
    }
}

/// Points that store heat: the weights of the nodes of the element in their
/// temperature, and `C dV`.
type StoragePoint = (Vec<f64>, f64);

/// Elements of a zone with a variable parameter.
pub(crate) struct VaryingZone {
    zone: ModelZone,
    /// The constant parameters.
    material: ElemField,
    conductivity: Option<Law>,
    /// Conductivity matrix for `K = 1`, empty when `K` is constant.
    unit: Stiffness,
    density: Option<Law>,
    /// Points of the elements in turn, empty when nothing is stored.
    storage: Vec<StoragePoint>,
}

/// Temperature at a point, exactly that of the nodes where it is uniform or where
/// one of them has all the weight: a steep table tells the last place apart.
fn at_point(t: &NodeField, elem: &[NodeId], weights: &[f64]) -> f64 {
    let heaviest = elem.iter().zip(weights).max_by(|a, b| a.1.total_cmp(b.1));
    let base = heaviest.map_or(0.0, |(&n, _)| read(t, "T", n));
    base + elem.iter().zip(weights).map(|(&n, w)| w * (read(t, "T", n) - base)).sum::<f64>()
}

/// The zones of the model with variable parameters, and the material without
/// its curves.
pub(crate) fn split(model: &Model, material: &ElemField) -> Result<(Vec<VaryingZone>, ElemField)> {
    let mut constant = material.clone();
    for zone in &mut constant.zones {
        zone.curves.retain(|c| !NAMES.contains(&c.0.as_str()));
    }
    let mut out = Vec::new();
    for zone in model.zones.iter().filter(|z| z.physics == Physics::Conduction) {
        let own: Vec<&FieldZone> =
            material.zones.iter().filter(|f| f.support.same_support(&zone.support)).collect();
        let law = |name: &str| -> Result<Option<Law>> {
            let mut curves = own.iter().filter_map(|f| f.curve(name));
            let Some(curve) = curves.next() else { return Ok(None) };
            if curves.any(|c| c != curve) || own.iter().any(|f| f.comp(name).is_some()) {
                return Err(Error::operand(format!("parametre {name} donne deux fois")));
            }
            if zone.behaviour == Behaviour::Orthotropic {
                return Err(Error::unsupported(format!(
                    "parametre {name} variable d'un materiau ORTHOTROPE"
                )));
            }
            Law::new(name, curve).map(Some)
        };
        let (conductivity, density) = (law("K")?, law("RHO")?);
        if conductivity.is_some() || density.is_some() {
            let mut own = constant.clone();
            own.zones.retain(|f| f.support.same_support(&zone.support));
            out.push(VaryingZone {
                zone: zone.clone(),
                material: own,
                conductivity,
                unit: Stiffness::default(),
                density,
                storage: Vec::new(),
            });
        }
    }
    Ok((out, constant))
}

impl VaryingZone {
    pub fn is(&self, zone: &ModelZone) -> bool {
        self.zone.support.same_support(&zone.support)
    }

    pub fn conducts(&self) -> bool {
        self.conductivity.is_some()
    }

    pub fn has_density(&self) -> bool {
        self.density.is_some()
    }

    /// The constant parameters, completed by one value of `name` for each element.
    fn with(&self, name: &str, values: Vec<f64>) -> ElemField {
        let mut out = self.material.clone();
        let mut field = FieldZone::new(self.zone.support.clone(), Points::Constant, 1);
        field.comps.push((name.to_owned(), values));
        out.zones.push(field);
        out
    }

    /// Constant parameters with the density at a transition temperature.
    pub fn at_transition(&self, t: f64) -> ElemField {
        let Some(law) = &self.density else { return self.material.clone() };
        self.with("RHO", vec![law.at(t); self.zone.support.len()])
    }

    /// Refuses a transition temperature at which the density is unknown.
    pub fn check_transition(&self, t: f64) -> Result<()> {
        self.density.as_ref().map_or(Ok(()), |law| law.check(t))
    }

    /// Builds the matrices, those of the storage for a transient calculation only.
    pub fn prepare(&mut self, nodes: &NodeStore, stores: bool) -> Result<()> {
        if self.conductivity.is_some() {
            let model = Model { zones: vec![self.zone.clone()] };
            let ones = vec![1.0; self.zone.support.len()];
            self.unit = conductivity(nodes, &model, &self.with("K", ones))?;
        }
        if stores && self.density.is_some() {
            self.storage = storage_points(nodes, &self.zone, &self.material)?;
        }
        Ok(())
    }

    /// Gathers the storage at the nodes, in the proportions of `LUMP`.
    pub fn lump(&mut self) -> Result<()> {
        if self.storage.is_empty() {
            return Ok(());
        }
        let matrix = self.storage_matrix(|_, _| 1.0);
        let mut points = Vec::new();
        for block in lump(&matrix)?.elements() {
            let size = block.dofs.len();
            for k in block.data().chunks_exact(size * size) {
                points.extend((0..size).map(|i| {
                    let mut weights = vec![0.0; size];
                    weights[i] = 1.0;
                    (weights, k[i * size + i])
                }));
            }
        }
        self.storage = points;
        Ok(())
    }

    fn points_per_elem(&self) -> usize {
        self.storage.len() / self.zone.support.len().max(1)
    }

    /// Integral of `density C N_i N_j`.
    fn storage_matrix(&self, density: impl Fn(&[NodeId], &[f64]) -> f64) -> Stiffness {
        let support = &self.zone.support;
        let size = support.kind.nodes();
        let mut data = vec![0.0; support.len() * size * size];
        let points = self.storage.chunks_exact(self.points_per_elem().max(1));
        for ((elem, points), m) in support.elements().zip(points).zip(data.chunks_exact_mut(size * size)) {
            for (n, weight) in points {
                let c = weight * density(elem, n);
                for (row, ni) in m.chunks_exact_mut(size).zip(n) {
                    row.iter_mut().zip(n).for_each(|(v, nj)| *v += c * ni * nj);
                }
            }
        }
        let block = ElementBlock::computed(support.clone(), zone_dofs(&self.zone), data);
        Stiffness::single(StiffBlock::Elements(block), StiffnessKind::Capacity)
    }

    /// Heat stored from one field of temperatures to another.
    pub fn stored(&self, from: &NodeField, to: &NodeField) -> NodeField {
        let mut out = NodeField::new(Nature::Discrete);
        let Some(law) = &self.density else { return out };
        let points = self.storage.chunks_exact(self.points_per_elem().max(1));
        for (elem, points) in self.zone.support.elements().zip(points) {
            for (n, weight) in points {
                let heat = weight * law.integral(at_point(from, elem, n), at_point(to, elem, n));
                for (&node, ni) in elem.iter().zip(n) {
                    out.accumulate("Q", node, heat * ni);
                }
            }
        }
        out
    }

    /// Derivative of the stored heat.
    pub fn capacity(&self, t: &NodeField) -> Option<Stiffness> {
        let law = self.density.as_ref().filter(|_| !self.storage.is_empty())?;
        Some(self.storage_matrix(|elem, n| law.at(at_point(t, elem, n))))
    }

    /// `capacity` in two parts: that of the lowest density between two fields, a
    /// few units in the last place included, and the rest, which a steep table
    /// makes large.
    pub fn capacity_parts(&self, from: &NodeField, t: &NodeField) -> Option<(Stiffness, Stiffness)> {
        let law = self.density.as_ref().filter(|_| !self.storage.is_empty())?;
        let parts = |elem: &[NodeId], n: &[f64]| {
            let (a, b) = (at_point(from, elem, n), at_point(t, elem, n));
            let low = law.lowest(a, b, 4.0 * f64::EPSILON * b.abs());
            (low, law.at(b) - low)
        };
        Some((self.storage_matrix(|e, n| parts(e, n).0), self.storage_matrix(|e, n| parts(e, n).1)))
    }

    /// Matrix for `K = 1`, to apply to the integral of `K`.
    pub fn unit(&self) -> &Stiffness {
        &self.unit
    }

    /// Conductivity at each node of the zone, or nothing if it is constant.
    pub fn nodal_conductivity(&self, t: &NodeField) -> Option<NodeValues> {
        let law = self.conductivity.as_ref()?;
        Some(self.zone.support.conn.iter().map(|&n| (n, law.at(read(t, "T", n)))).collect())
    }

    /// Each element of the matrix for `K = 1`, with the integral of `K` at its
    /// nodes from the temperature of the first one. The table is then read
    /// between the temperatures of the element only.
    fn integrals(&self, t: &NodeField, mut visit: impl FnMut(&[NodeId], &[f64], &[f64], &[f64])) {
        let Some(law) = &self.conductivity else { return };
        for block in self.unit.elements() {
            let size = block.dofs.len();
            for (elem, k) in block.support.elements().zip(block.data().chunks_exact(size * size)) {
                let nodes: Vec<NodeId> = block.dofs.iter().map(|d| elem[d.0]).collect();
                let at: Vec<f64> = nodes.iter().map(|&n| read(t, "T", n)).collect();
                let theta: Vec<f64> = at.iter().map(|&x| law.integral(at[0], x)).collect();
                visit(&nodes, k, &at, &theta);
            }
        }
    }

    /// Power conducted out of each node.
    pub fn conducted(&self, t: &NodeField) -> NodeField {
        let mut out = NodeField::new(Nature::Discrete);
        self.integrals(t, |nodes, k, _, theta| {
            for (&node, row) in nodes.iter().zip(k.chunks_exact(nodes.len())) {
                out.accumulate("Q", node, row.iter().zip(theta).map(|(k, u)| k * u).sum());
            }
        });
        out
    }

    /// Adds at each node the size of the conducted powers that it sums, and what
    /// they move for one unit in the last place of the temperatures.
    pub fn add_conduction_magnitudes(&self, t: &NodeField, summed: &mut NodeValues, moved: &mut NodeValues) {
        let Some(law) = &self.conductivity else { return };
        self.integrals(t, |nodes, k, at, theta| {
            for (&node, row) in nodes.iter().zip(k.chunks_exact(nodes.len())) {
                let size = |of: &dyn Fn(usize) -> f64| -> f64 {
                    row.iter().enumerate().map(|(j, k)| k.abs() * of(j)).sum()
                };
                *summed.entry(node).or_insert(0.0) += size(&|j| theta[j].abs());
                *moved.entry(node).or_insert(0.0) += size(&|j| law.at(at[j]) * at[j].abs());
            }
        });
    }

    /// Refuses temperatures outside the tables, at the nodes and wherever the
    /// parameters are taken.
    pub fn check(&self, t: &NodeField) -> Result<()> {
        for law in [self.conductivity.as_ref(), self.density.as_ref().filter(|_| !self.storage.is_empty())] {
            let Some(law) = law else { continue };
            self.zone.support.conn.iter().try_for_each(|&n| law.check(read(t, "T", n)))?;
        }
        if let Some(law) = &self.density {
            // Quadratic elements may go further between their nodes.
            let points = self.storage.chunks_exact(self.points_per_elem().max(1));
            for (elem, points) in self.zone.support.elements().zip(points) {
                points.iter().try_for_each(|(n, _)| law.check(at_point(t, elem, n)))?;
            }
        }
        Ok(())
    }
}
