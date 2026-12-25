//! Viscous boundary of a soil mesh, and the loads a free field puts on it.
//!
//! The ground left out answers a motion `v` of the boundary with
//! `t = t0 + C (v0 - v)`, where `t0` and `v0` are the traction and the velocity of
//! the free field and `C` a dashpot per unit area. `C v` joins the damping matrix
//! and `t0 + C v0` is the load: a mesh that moves like the free field meets no
//! dashpot at all.

use crate::column::{Layer, Place, Share};
use crate::element::mirror;
use crate::model_error;
use crate::shape::{gauss_points, quadrature};
use gibiane_core::matrix::dual_of;
use gibiane_core::{
    ElemKind, ElementBlock, Error, Mesh, Nature, NodeField, NodeId, NodeStore, Result, Space, StiffBlock,
    Stiffness, StiffnessKind,
};
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::rc::Rc;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Dashpots {
    /// `rho cp` and `rho cs`: exact for waves that arrive straight.
    Lysmer,
    /// `rho cp` and `rho cs` times the factors that fit, in the least squares sense
    /// weighted by the square of the cosine, plane P and S waves of every incidence.
    White,
}

impl Dashpots {
    /// Normal and tangential dashpots per unit area.
    pub fn of(self, density: f64, young: f64, poisson: f64) -> Result<(f64, f64)> {
        let mu = young / (2.0 * (1.0 + poisson));
        let ratio = ((1.0 - 2.0 * poisson) / (2.0 * (1.0 - poisson))).sqrt();
        let shear = (density * mu).sqrt();
        let (a, b) = match self {
            Self::Lysmer => (1.0, 1.0),
            Self::White => {
                let c = 8.0 / (15.0 * PI);
                (c * (5.0 + 2.0 * ratio - 2.0 * ratio * ratio), c * (3.0 + 2.0 * ratio))
            }
        };
        let out = (a * shear / ratio, b * shear);
        if [out.0, out.1].iter().any(|v| !(*v > 0.0 && v.is_finite())) {
            return Err(Error::value(format!(
                "impedance du sol hors des nombres representables : masse volumique {density:E}, module {young:E}"
            )));
        }
        Ok(out)
    }
}

pub struct GroundLayer<'a> {
    pub wave: Layer,
    /// Vertical boundary of the layer.
    pub side: &'a Mesh,
    /// Elevation of the top of the layer.
    pub top: f64,
    /// Normal and tangential dashpots per unit area.
    pub dashpots: (f64, f64),
    /// Horizontal stress of a P wave over its vertical one.
    pub confinement: f64,
}

/// Half of the boundary of a soil mesh, layers from the surface down.
pub struct Ground<'a> {
    pub space: Space,
    /// P waves, or SV waves when false.
    pub vertical: bool,
    pub layers: Vec<GroundLayer<'a>>,
    pub base: &'a Mesh,
    /// Side of the outside: 1 or -1 along X.
    pub outward: f64,
}

type Shares = Vec<(Place, Share)>;

/// Loads of a free field on the boundary.
pub struct GroundLoads {
    /// History of the force on one unknown of one node of the side.
    pub side: Vec<(NodeId, &'static str, Shares)>,
    /// Forces on the base for a unit velocity and a unit traction there.
    pub base: Vec<(NodeField, Shares)>,
}

impl Ground<'_> {
    /// Amplitude of each unknown for a unit motion of the free field.
    fn motion(&self) -> [f64; 3] {
        match self.vertical {
            true => [0.0, 1.0, 0.0],
            // A translation along the direction of angle 0.
            false => [1.0, 0.0, if self.space == Space::Fourier(1) { -1.0 } else { 0.0 }],
        }
    }

    /// Dashpot of each unknown on a boundary normal to an axis.
    fn on_axes((normal, tangential): (f64, f64), axis: usize) -> [f64; 3] {
        std::array::from_fn(|i| if i == axis { normal } else { tangential })
    }

    /// `f(element, shape functions, abscissa, elevation, weight)` at each point.
    fn integrate(
        &self,
        nodes: &NodeStore,
        kind: ElemKind,
        conn: &[NodeId],
        mut f: impl FnMut(usize, &[NodeId], &[f64], f64),
    ) -> Result<()> {
        if !matches!(kind, ElemKind::Seg2 | ElemKind::Seg3) {
            return Err(model_error(format!(
                "la frontiere du sol est faite de lignes, pas de {}",
                kind.name()
            )));
        }
        for (e, elem) in conn.chunks_exact(kind.nodes()).enumerate() {
            for p in gauss_points(kind, &quadrature(ElemKind::Seg3), nodes, elem, self.space)? {
                f(e, elem, &p.n, p.weight);
            }
        }
        Ok(())
    }

    fn boundaries(&self) -> impl Iterator<Item = (&Mesh, [f64; 3])> {
        let base = self.layers.last().map(|l| (self.base, Self::on_axes(l.dashpots, 1)));
        self.layers.iter().map(|l| (l.side, Self::on_axes(l.dashpots, 0))).chain(base)
    }

    /// Damping matrix of the whole boundary.
    pub fn damping(&self, nodes: &NodeStore) -> Result<Stiffness> {
        let names = self.space.translations();
        let mut out = Stiffness { blocks: Vec::new(), kind: StiffnessKind::Damping };
        for (mesh, dashpots) in self.boundaries() {
            for zone in &mesh.zones {
                let size = names.len() * zone.kind.nodes();
                let mut data = vec![0.0; zone.len() * size * size];
                self.integrate(nodes, zone.kind, &zone.conn, |e, _, n, weight| {
                    let k = &mut data[e * size * size..(e + 1) * size * size];
                    for (i, ni) in n.iter().enumerate() {
                        for (j, nj) in n.iter().enumerate().skip(i) {
                            for (a, c) in dashpots.iter().enumerate().take(names.len()) {
                                k[(i * names.len() + a) * size + j * names.len() + a] += c * ni * nj * weight;
                            }
                        }
                    }
                })?;
                if data.iter().any(|v| !v.is_finite()) {
                    return Err(Error::value("amortissement de la frontiere non fini"));
                }
                data.chunks_exact_mut(size * size).for_each(|k| mirror(k, size));
                let dofs =
                    (0..zone.kind.nodes()).flat_map(|n| names.iter().map(move |&name| (n, name))).collect();
                let block = ElementBlock::computed(Rc::new(zone.clone()), dofs, data);
                out.blocks.push(Rc::new(StiffBlock::Elements(block)));
            }
        }
        Ok(out)
    }

    /// The loads, as shares of the free field at each depth.
    pub fn loads(&self, nodes: &NodeStore) -> Result<GroundLoads> {
        let (motion, names) = (self.motion(), self.space.translations());
        let dual = |a: usize| dual_of(names[a]).unwrap_or(names[a]);
        let mut side: BTreeMap<(NodeId, usize), Shares> = BTreeMap::new();
        for (i, layer) in self.layers.iter().enumerate() {
            let dashpots = Self::on_axes(layer.dashpots, 0);
            // The ground above a cut is pushed by `S`, so `sigma = -S` along the
            // depth: shear on a vertical face, or the confinement of a P wave.
            let traction = match self.vertical {
                true => [-self.outward * layer.confinement, 0.0, 0.0],
                false => [0.0, -self.outward, 0.0],
            };
            let depth = |n: NodeId| (layer.top - nodes.xyz(n)[1]).clamp(0.0, layer.wave.thickness);
            for zone in &layer.side.zones {
                self.integrate(nodes, zone.kind, &zone.conn, |_, elem, n, weight| {
                    let below = elem.iter().zip(n).map(|(&m, n)| n * depth(m)).sum();
                    for (&node, ni) in elem.iter().zip(n) {
                        for a in 0..names.len() {
                            let force = ni * weight * traction[a];
                            if force != 0.0 {
                                let share = Share { traction: force, ..Share::default() };
                                side.entry((node, a)).or_default().push((Place { layer: i, below }, share));
                            }
                            let force = ni * weight * dashpots[a] * motion[a];
                            for (&m, nj) in elem.iter().zip(n).filter(|_| force != 0.0) {
                                let share = Share { velocity: force * nj, ..Share::default() };
                                let at = Place { layer: i, below: depth(m) };
                                side.entry((node, a)).or_default().push((at, share));
                            }
                        }
                    }
                })?;
            }
        }
        let mut base = Vec::new();
        if let Some(last) = self.layers.last() {
            let at = Place { layer: self.layers.len() - 1, below: last.wave.thickness };
            let dashpots = Self::on_axes(last.dashpots, 1);
            let velocity = Share { velocity: 1.0, ..Share::default() };
            let traction = Share { traction: 1.0, ..Share::default() };
            for (factors, share) in [(dashpots, velocity), ([1.0; 3], traction)] {
                let mut field = NodeField::new(Nature::Discrete);
                for zone in &self.base.zones {
                    self.integrate(nodes, zone.kind, &zone.conn, |_, elem, n, weight| {
                        for (a, m) in motion.iter().enumerate().filter(|m| *m.1 != 0.0) {
                            for (&node, ni) in elem.iter().zip(n) {
                                field.accumulate(dual(a), node, ni * weight * m * factors[a]);
                            }
                        }
                    })?;
                }
                base.push((field, vec![(at, share)]));
            }
        }
        let side = side.into_iter().map(|((n, a), shares)| (n, dual(a), merged(shares))).collect();
        Ok(GroundLoads { side, base })
    }
}

/// The same shares with each place once.
fn merged(mut shares: Shares) -> Shares {
    let mut out: Shares = Vec::new();
    shares.sort_by(|a, b| a.0.layer.cmp(&b.0.layer).then(a.0.below.total_cmp(&b.0.below)));
    for (place, share) in shares {
        match out.last_mut().filter(|o| o.0 == place) {
            Some((_, o)) => {
                o.velocity += share.velocity;
                o.traction += share.traction;
            }
            None => out.push((place, share)),
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_unified_factors_are_the_weighted_fit_over_incidences() {
        // Plane waves of velocity 1 at an angle t of the normal. P: `sn = rho cp
        // (1 - 2 s^2 sin^2) `, `vn = cos`; S: `sn = 2 rho cs sin cos`, `vn = sin`.
        let (rho, young, poisson) = (2000.0, 3e8, 0.3);
        let (s2, count) = ((1.0 - 2.0 * poisson) / (2.0 * (1.0 - poisson)), 20_000);
        let s = f64::sqrt(s2);
        let (mut a, mut b, mut total) = (0.0, 0.0, 0.0);
        for i in 0..count {
            let t = PI * ((i as f64 + 0.5) / f64::from(count) - 0.5);
            let (sin, cos) = t.sin_cos();
            let w = cos * cos;
            total += w;
            a += w * ((1.0 - 2.0 * s2 * sin * sin) * cos + 2.0 * s * sin * cos * sin);
            b += w * (2.0 * s * sin * cos * sin + (cos * cos - sin * sin) * cos);
        }
        let (n, t) = Dashpots::Lysmer.of(rho, young, poisson).unwrap();
        let (wn, wt) = Dashpots::White.of(rho, young, poisson).unwrap();
        assert!((n - (rho * young * 0.7 / (1.3 * 0.4)).sqrt()).abs() < 1e-6 * n);
        assert!((wn / n - a / total).abs() < 1e-6 && (wt / t - b / total).abs() < 1e-6);
    }

    #[test]
    fn an_impedance_that_overflows_is_refused() {
        for kind in [Dashpots::Lysmer, Dashpots::White] {
            for (density, young) in [(2000.0, 1e308), (1e308, 2e8), (1e-300, 1e-300)] {
                assert!(kind.of(density, young, 0.25).is_err(), "{density} {young}");
            }
        }
    }
}
