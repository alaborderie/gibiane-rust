//! Element fields that only need the law or the stresses of each point: `VMIS`,
//! `PRIN`, `HOOK` and `ZERO`.

use crate::body::DAMAGE_VARIABLES;
use crate::eigen::symmetric_eigen;
use crate::material::{Elasticity, Properties};
use crate::model_error;
use crate::plastic::equivalent;
use crate::post::{TensorField, bar_section, per_zone, tensor_names};
use crate::shape::stiffness_rule;
use crate::shell::{self, ShellLaw};
use crate::viscoplast::variable_names;
use gibiane_core::{Behaviour, ElemField, Error, FieldZone, Model, ModelZone, Physics, Points, Result};

/// A zone at the integration points filled with `f(element, point)`.
fn at_points(
    zone: &ModelZone,
    names: Vec<String>,
    mut f: impl FnMut(usize, usize) -> Result<Vec<f64>>,
) -> Result<FieldZone> {
    let count = stiffness_rule(zone).len();
    let mut out = FieldZone::new(zone.support.clone(), Points::Gauss, count);
    out.comps = names.into_iter().map(|n| (n, Vec::new())).collect();
    for e in 0..zone.support.len() {
        for g in 0..count {
            out.comps.iter_mut().zip(f(e, g)?).for_each(|(c, v)| c.1.push(v));
        }
    }
    Ok(out)
}

fn no_stress(operator: &str) -> Error {
    model_error(format!("{operator} : champ sans contrainte sur ce modele"))
}

fn strings(names: &[&str]) -> Vec<String> {
    names.iter().map(|n| (*n).to_owned()).collect()
}

/// `VMIS`: von Mises equivalent stress, component `SCAL`. Bars need their
/// section and shells their thickness: the largest of both faces is given.
pub fn von_mises(model: &Model, stress: &ElemField, material: &ElemField) -> Result<ElemField> {
    per_zone(model, "SCALAIRE", |zone| {
        let props = Properties::new(material, zone);
        let name = strings(&["SCAL"]);
        match zone.physics {
            Physics::Bar | Physics::Elastic => {
                let names = tensor_names(zone)?[1];
                let field = TensorField::new(stress, zone, names)?.ok_or_else(|| no_stress("VMIS"))?;
                let area = bar_section(zone, &props)?;
                at_points(zone, name, |e, g| Ok(vec![equivalent(&field.at(e, g)) / area(e, g)]))
            }
            p if p.is_shell() => {
                let field = TensorField::shell(stress, zone, |c| c.2)?.ok_or_else(|| no_stress("VMIS"))?;
                let thickness = props.require("EPAI", &stiffness_rule(zone))?;
                at_points(zone, name, |e, g| {
                    let (s, h) = (field.shell_at(zone, e, g), thickness.at(e, g));
                    let face = |side: f64| {
                        let at = |i: usize| s[i] / h + side * 6.0 * s[i + 3] / (h * h);
                        equivalent(&[at(0), at(1), 0.0, at(2), 0.0, 0.0])
                    };
                    Ok(vec![face(1.0).max(face(-1.0))])
                })
            }
            other => Err(Error::unsupported(format!("VMIS pour {}", other.name()))),
        }
    })
}

/// `PRIN`: principal stresses `SI11 >= SI22 >= SI33` and the direction cosines
/// `COXi COYi COZi` of each.
pub fn principal(model: &Model, stress: &ElemField) -> Result<ElemField> {
    let mut names = strings(&["SI11", "SI22", "SI33"]);
    names.extend((1..=3).flat_map(|i| ["COX", "COY", "COZ"].map(|c| format!("{c}{i}"))));
    per_zone(model, "CONTRAINTES PRINCIPALES", |zone| {
        if zone.physics != Physics::Elastic {
            return Err(Error::unsupported(format!("PRIN pour {}", zone.physics.name())));
        }
        let field =
            TensorField::new(stress, zone, tensor_names(zone)?[1])?.ok_or_else(|| no_stress("PRIN"))?;
        at_points(zone, names.clone(), |e, g| {
            let [xx, yy, zz, xy, xz, yz] = field.at(e, g);
            let (values, vectors) = symmetric_eigen(&[vec![xx, xy, xz], vec![xy, yy, yz], vec![xz, yz, zz]]);
            let mut order = [0, 1, 2];
            order.sort_by(|&a, &b| values[b].total_cmp(&values[a]));
            let mut out: Vec<f64> = order.iter().map(|&i| values[i]).collect();
            out.extend(order.iter().flat_map(|&i| vectors[i].iter().copied()));
            Ok(out)
        })
    })
}

/// `HOOK`: elastic matrix at each point, component `Dij` linking the i-th
/// stress to the j-th strain in the order `SIGM` and `EPSI` give them.
pub fn hooke_matrix(model: &Model, material: &ElemField) -> Result<ElemField> {
    let matrix = |rows: &[usize]| -> Vec<String> {
        (1..=rows.len()).flat_map(|i| (1..=rows.len()).map(move |j| format!("D{i}{j}"))).collect()
    };
    per_zone(model, "MATRICE DE HOOKE", |zone| {
        let props = Properties::new(material, zone);
        let rule = stiffness_rule(zone);
        if zone.physics.is_shell() {
            let rows: Vec<usize> = shell::components(zone).iter().map(|c| c.0).collect();
            let law = ShellLaw::new(zone, &props, &rule)?;
            return at_points(zone, matrix(&rows), |e, g| {
                let d = law.at(e, g)?;
                Ok(rows.iter().flat_map(|&i| rows.iter().map(move |&j| d[i][j])).collect())
            });
        }
        let rows: Vec<usize> = (0..tensor_names(zone)?[1].len()).collect();
        let law = Elasticity::new(zone, &props, "YOUN", &rule)?;
        let area = bar_section(zone, &props)?;
        at_points(zone, matrix(&rows), |e, g| {
            let (d, a) = (law.at(e, g)?.stiffness, area(e, g));
            Ok(rows.iter().flat_map(|&i| rows.iter().map(move |&j| a * d[i][j])).collect())
        })
    })
}

/// `ZERO`: null field with the components of a kind of field.
pub fn zero(model: &Model, kind: &str) -> Result<ElemField> {
    let (subtype, column) = match kind {
        "CONT" | "STRE" => ("CONTRAINTES", Some(1)),
        "DEFO" => ("DEFORMATIONS", Some(0)),
        "DEFI" => ("DEFORMATIONS INELASTIQUES", Some(0)),
        "VARI" => ("VARIABLES INTERNES", None),
        other => return Err(Error::unsupported(format!("ZERO {other}"))),
    };
    per_zone(model, subtype, |zone| {
        let names = match column {
            None if zone.behaviour == Behaviour::Damage => strings(DAMAGE_VARIABLES),
            None if zone.behaviour.is_viscoplastic() => {
                variable_names(zone.behaviour, tensor_names(zone)?[0])
            }
            None => vec!["EPSE".to_owned()],
            Some(c) if zone.physics.is_shell() => {
                shell::components(zone).iter().map(|n| if c == 0 { n.1 } else { n.2 }.to_owned()).collect()
            }
            Some(c) => strings(tensor_names(zone)?[c]),
        };
        let count = names.len();
        at_points(zone, names, |_, _| Ok(vec![0.0; count]))
    })
}
