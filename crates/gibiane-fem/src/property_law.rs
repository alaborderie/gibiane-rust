//! `YOUN`, `NU` and `ALPH` given as functions of the temperature.
//!
//! A table that is not constant is evaluated at the temperature of each
//! stiffness point and replaced by those values, which the elements then read
//! as any field. A table is linear between its points and keeps its end values
//! outside them, as in `VARI`. A constant table is read as a number.

use crate::material::Properties;
use crate::model_error;
use crate::post::Temperature;
use crate::shape::{shape, stiffness_rule};
use gibiane_core::field::NodeValues;
use gibiane_core::{
    Behaviour, Curve, ElemField, Error, Exact, FieldZone, Model, ModelZone, Nature, NodeField, Physics,
    Points, Result,
};

/// Mechanical parameters that may be curves of the temperature.
pub(crate) const NAMES: [&str; 3] = ["YOUN", "NU", "ALPH"];

/// The value of a table whose ordinates are all equal.
pub(crate) fn constant(curve: &Curve) -> Option<f64> {
    let first = *curve.y.first()?;
    curve.y.iter().all(|v| *v == first).then_some(first)
}

fn admits(name: &str, v: f64) -> bool {
    v.is_finite()
        && match name {
            "YOUN" => v > 0.0,
            "NU" => v > -1.0 && v < 0.5,
            _ => true,
        }
}

/// Whether the laws of a zone take parameters that change from point to point
/// and from time to time: they all keep strains, not stresses, between steps.
fn takes_laws(zone: &ModelZone) -> bool {
    matches!(zone.physics, Physics::Bar | Physics::Elastic)
        && (zone.behaviour == Behaviour::Isotropic
            || zone.behaviour.is_plastic()
            || zone.behaviour.is_viscoplastic())
}

/// Refuses a curve that `MATE` cannot take for `name`, one of [`NAMES`].
pub(crate) fn check(model: &Model, name: &str, curve: &Curve) -> Result<()> {
    let mut mechanical = model.zones.iter().filter(|z| !z.physics.is_scalar()).peekable();
    if mechanical.peek().is_none() || !mechanical.all(takes_laws) {
        return Err(Error::unsupported(format!(
            "parametre {name} variable (EVOLUTIO) : barres et massifs isotropes, elastiques, \
             plastiques ou viscoplastiques seulement"
        )));
    }
    let (x, y) = (&curve.x, &curve.y);
    if x.is_empty() || x.len() != y.len() || !x.iter().all(|t| t.is_finite()) {
        return Err(Error::value(format!("parametre {name} variable : table vide ou non finie")));
    }
    if !x.windows(2).all(|t| t[0] < t[1]) {
        return Err(Error::value(format!(
            "parametre {name} variable : temperatures strictement croissantes"
        )));
    }
    if let Some(v) = y.iter().find(|v| !admits(name, **v)) {
        return Err(Error::value(format!("parametre {name} variable : valeur {v:E} hors limites")));
    }
    let named = |given: &str, wanted: &str| given.trim().eq_ignore_ascii_case(wanted);
    if constant(curve).is_none() && !(named(&curve.x_name, "T") && named(&curve.y_name, name)) {
        return Err(Error::operand(format!(
            "parametre {name} variable : on attend EVOL 'MANU' 'T' ... '{name}' ..., pas '{}' et '{}' \
             (seule la temperature T est une variable disponible)",
            curve.x_name, curve.y_name
        )));
    }
    Ok(())
}

/// Value of a table at `t`, rounded once.
fn at(curve: &Curve, t: f64) -> f64 {
    let (x, y) = (&curve.x, &curve.y);
    let i = x.partition_point(|v| *v <= t);
    if i == 0 {
        return y[0];
    }
    if i == x.len() || x[i - 1] == t || y[i - 1] == y[i] {
        return y[i - 1];
    }
    let exact = Exact::from;
    let (a, b) = (exact(x[i - 1]), exact(x[i]));
    let above = &(b.clone() - exact(t)) * &exact(y[i - 1]);
    let below = &(exact(t) - a.clone()) * &exact(y[i]);
    (above + below).over(&(b - a))
}

/// Temperature at the stiffness points of each element of a zone, in turn.
fn at_points(zone: &ModelZone, temperature: Temperature) -> Result<Vec<f64>> {
    let rule = stiffness_rule(zone);
    let out: Vec<f64> = match temperature {
        Temperature::Nodes(field) => {
            let values = field
                .comp("T")
                .or_else(|| field.comp("SCAL"))
                .ok_or_else(|| Error::operand("materiau variable : le CHPOINT n'a pas de composante T"))?;
            let shapes: Vec<Vec<f64>> =
                rule.iter().map(|p| Ok(shape(zone.support.kind, p.0)?.0)).collect::<Result<_>>()?;
            let mut out = Vec::with_capacity(zone.support.len() * rule.len());
            for elem in zone.support.elements() {
                let at: Vec<f64> =
                    elem.iter().map(|n| values.get(n).copied()).collect::<Option<_>>().ok_or_else(|| {
                        Error::operand("materiau variable : temperature absente de noeuds du modele")
                    })?;
                // From one node, so that a uniform temperature stays exact.
                out.extend(
                    shapes
                        .iter()
                        .map(|w| at[0] + w.iter().zip(&at).map(|(w, t)| w * (t - at[0])).sum::<f64>()),
                );
            }
            out
        }
        Temperature::Elements(field) => {
            let found = Properties::new(field, zone).get("T", &rule)?.ok_or_else(|| {
                Error::operand("materiau variable : le MCHAML de temperature ne couvre pas le modele")
            })?;
            (0..zone.support.len())
                .flat_map(|e| (0..rule.len()).map(move |g| (e, g)))
                .map(|(e, g)| found.at(e, g))
                .collect()
        }
    };
    if out.iter().any(|t| !t.is_finite()) {
        return Err(Error::value("materiau variable : temperature non finie"));
    }
    Ok(out)
}

fn curves<'a>(
    material: &'a ElemField,
    zone: &'a ModelZone,
) -> impl Iterator<Item = &'a (String, std::rc::Rc<Curve>)> {
    let own = material.zones.iter().filter(move |f| f.support.same_support(&zone.support));
    own.flat_map(|f| &f.curves).filter(|c| NAMES.contains(&c.0.as_str()))
}

/// Whether some mechanical parameter changes with the temperature.
pub fn follows_temperature(model: &Model, material: &ElemField) -> bool {
    NAMES.iter().any(|name| law_follows(model, material, name))
}

/// The same for the parameter `name`.
pub fn law_follows(model: &Model, material: &ElemField, name: &str) -> bool {
    let mut mechanical = model.zones.iter().filter(|z| !z.physics.is_scalar());
    mechanical.any(|z| curves(material, z).any(|c| c.0 == name && constant(&c.1).is_none()))
}

/// The material with the tables of its mechanical zones replaced by their values
/// at a temperature; `every` replaces the constant ones too.
pub fn at_temperature(
    model: &Model,
    material: &ElemField,
    temperature: Temperature,
    every: bool,
) -> Result<ElemField> {
    let mut out = material.clone();
    for zone in model.zones.iter().filter(|z| !z.physics.is_scalar()) {
        let mut laws: Vec<(&str, &Curve)> = Vec::new();
        for (name, curve) in curves(material, zone) {
            if !every && constant(curve).is_some() {
                continue;
            }
            match laws.iter().find(|l| l.0 == name) {
                Some(l) if l.1 == &**curve => {}
                Some(_) => return Err(model_error(format!("courbe {name} definie deux fois"))),
                None => laws.push((name, curve)),
            }
        }
        // Two model zones may share elements: one set of values serves both.
        let done = |f: &FieldZone| {
            f.support.same_support(&zone.support) && laws.iter().any(|l| f.curve(l.0).is_some())
        };
        if !out.zones.iter().any(done) {
            continue;
        }
        if !takes_laws(zone) {
            return Err(Error::unsupported(format!(
                "materiau variable (EVOLUTIO) pour {}",
                zone.physics.name()
            )));
        }
        let own = |f: &FieldZone| f.support.same_support(&zone.support);
        if laws.iter().any(|l| material.zones.iter().any(|f| own(f) && f.comp(l.0).is_some())) {
            return Err(Error::operand("parametre variable donne aussi comme valeur"));
        }
        let temperatures = at_points(zone, temperature)?;
        let mut values = FieldZone::new(zone.support.clone(), Points::Gauss, stiffness_rule(zone).len());
        for (name, curve) in &laws {
            values.comps.push(((*name).to_owned(), temperatures.iter().map(|&t| at(curve, t)).collect()));
        }
        for f in out.zones.iter_mut().filter(|f| own(f)) {
            f.curves.retain(|c| !laws.iter().any(|l| l.0 == c.0));
        }
        out.zones.push(values);
    }
    out.zones.retain(|z| !(z.comps.is_empty() && z.curves.is_empty()));
    Ok(out)
}

/// The initial temperature that the materials of the thermal zones give by
/// `TINI`, or `None` if they give none.
pub fn initial_temperature(model: &Model, material: &ElemField) -> Result<Option<NodeField>> {
    let thermal: Vec<&ModelZone> = model.zones.iter().filter(|z| z.physics.is_thermal()).collect();
    let mut values = NodeValues::new();
    let mut given = false;
    for zone in &thermal {
        let size = zone.support.kind.nodes();
        for field in material.zones.iter().filter(|f| f.support.same_support(&zone.support)) {
            let Some(tini) = field.comp("TINI") else { continue };
            given = true;
            let nodal = field.points == Points::Nodes && field.per_elem == size;
            if field.per_elem != 1 && !nodal {
                return Err(Error::unsupported("TINI aux points d'integration : donner TEMPERATURES . 0"));
            }
            for (e, elem) in zone.support.elements().enumerate() {
                for (i, &n) in elem.iter().enumerate() {
                    let t = tini[e * field.per_elem + if nodal { i } else { 0 }];
                    if !t.is_finite() {
                        return Err(Error::value("TINI : temperature initiale non finie"));
                    }
                    if values.insert(n, t).is_some_and(|old| old != t) {
                        return Err(Error::value(
                            "TINI : deux valeurs au meme noeud, donner TEMPERATURES . 0",
                        ));
                    }
                }
            }
        }
    }
    if !given {
        return Ok(None);
    }
    if thermal.iter().flat_map(|z| &z.support.conn).any(|n| !values.contains_key(n)) {
        return Err(Error::operand("TINI ne couvre pas tous les noeuds thermiques : TEMPERATURES . 0"));
    }
    Ok(Some(NodeField::scalar("T", values, Nature::Diffuse)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_table_is_linear_between_its_points_and_flat_outside() {
        let curve = Curve { x: vec![0.0, 10.0, 30.0], y: vec![2.0, 4.0, 1.0], ..Curve::default() };
        for (t, y) in
            [(-5.0, 2.0), (0.0, 2.0), (5.0, 3.0), (10.0, 4.0), (20.0, 2.5), (30.0, 1.0), (99.0, 1.0)]
        {
            assert_eq!(at(&curve, t), y, "{t}");
        }
        // Wide ordinates that a naive formula would lose.
        let wide = Curve { x: vec![0.0, 2.0], y: vec![-1e16, 10000000000000002.0], ..Curve::default() };
        assert_eq!(at(&wide, 1.0), 1.0);
    }
}
