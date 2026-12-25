//! `PRECONT`: prestressing of a structure by a tendon.
//!
//! An extension of this engine, not a Cast3M operator: Cast3M 2026 has no
//! `PRECONT` notice. Its `PREC` is another operator, in `prec.rs`.
//!
//! `R = PRECONT cable 'TENS' P0 ['FROT' mu] ['PHI' phi] 'ANCR' p1 ['ANCR' p2]
//! ['RECU' g 'YOUN' e 'SECT' a] ['AXE' line] ;`
//!
//! `R . FORCES` is the CHPOINT of the self-equilibrated forces of the tendon,
//! on the nodes of the cable or, with `AXE`, on those of a line of the host with
//! the moments of their eccentricity. `R . TENSION` is the CHPOINT `TENS` on the
//! cable and `R . LONGUEUR_RECUL` the lengths felt by the draw-in, in the order
//! of the `ANCR`.

use crate::args::Args;
use crate::eval::Interp;
use crate::ops::fem::{table, word};
use gibiane_core::mesh::{norm, sub};
use gibiane_core::{ElemKind, Error, Mesh, Nature, NodeField, NodeId, Result, Value};
use gibiane_fem as gf;
use std::collections::BTreeMap;
use std::rc::Rc;

type Out = Result<Vec<Value>>;

/// Segments of a mesh of `SEG2`.
fn segments(mesh: &Mesh, what: &str) -> Result<Vec<[NodeId; 2]>> {
    let mut out = Vec::new();
    for zone in &mesh.zones {
        if zone.kind != ElemKind::Seg2 {
            return Err(Error::unsupported(format!("PRECONT : {what} doit etre maille en SEG2")));
        }
        out.extend_from_slice(zone.conn.as_chunks::<2>().0);
    }
    if out.is_empty() {
        return Err(Error::value(format!("PRECONT : {what} vide")));
    }
    Ok(out)
}

/// Nodes of the cable from the end `from` to the other one.
fn chain(edges: &[[NodeId; 2]], from: NodeId) -> Result<Vec<NodeId>> {
    let mut around: BTreeMap<NodeId, Vec<usize>> = BTreeMap::new();
    for (i, e) in edges.iter().enumerate() {
        for &n in e {
            around.entry(n).or_default().push(i);
        }
    }
    if around.values().any(|e| e.len() > 2) {
        return Err(Error::value("PRECONT : le cable bifurque"));
    }
    if around.get(&from).is_none_or(|e| e.len() != 1) {
        return Err(Error::value("PRECONT : ANCR doit etre une extremite du cable"));
    }
    let (mut nodes, mut used) = (vec![from], vec![false; edges.len()]);
    loop {
        let here = nodes[nodes.len() - 1];
        let Some(&i) = around[&here].iter().find(|&&i| !used[i]) else { break };
        used[i] = true;
        let [a, b] = edges[i];
        nodes.push(if a == here { b } else { a });
    }
    if used.contains(&false) {
        return Err(Error::value("PRECONT : le cable n'est pas d'un seul tenant"));
    }
    Ok(nodes)
}

pub fn prestress(it: &mut Interp, args: &mut Args) -> Out {
    let p0 = args.real_after("TENS")?.ok_or_else(|| args.missing("TENS valeur"))?;
    let friction = gf::Friction {
        mu: args.real_after("FROT")?.unwrap_or(0.0),
        phi: args.real_after("PHI")?.unwrap_or(0.0),
    };
    let mut anchors = Vec::new();
    while let Some(item) = args.after("ANCR")? {
        let Value::Point(p) = item.value else {
            return Err(Error::operand("ANCR attend un POINT"));
        };
        anchors.push(p);
    }
    let slip = args.real_after("RECU")?;
    let (young, section) = (args.real_after("YOUN")?, args.real_after("SECT")?);
    let draw = match slip {
        Some(slip) => {
            // One by one: two negative values have a positive product.
            if [young, section].into_iter().flatten().any(|v| !(v.is_finite() && v > 0.0)) {
                return Err(Error::value("PRECONT : YOUN et SECT doivent etre strictement positifs"));
            }
            Some(gf::DrawIn { slip, rigidity: young.unwrap_or(0.0) * section.unwrap_or(0.0) })
        }
        None if young.is_some() || section.is_some() => {
            return Err(Error::operand("PRECONT : YOUN et SECT ne servent qu'avec RECU"));
        }
        None => None,
    };
    let axis = match args.after("AXE")? {
        None => None,
        Some(item) => {
            let Value::Mesh(m) = item.value else { return Err(Error::operand("AXE attend un MAILLAGE")) };
            Some(segments(&m, "AXE")?)
        }
    };
    let cable = args.need_geometry()?;
    let edges = segments(&cable, "le cable")?;
    let anchors: Vec<NodeId> = anchors.iter().map(|&n| it.nodes.canonical(n)).collect::<Vec<_>>();
    let edges: Vec<[NodeId; 2]> = edges.iter().map(|e| e.map(|n| it.nodes.canonical(n))).collect();
    let nodes = match anchors.as_slice() {
        [a] => chain(&edges, *a)?,
        [a, b] => {
            let nodes = chain(&edges, *a)?;
            if nodes.last() != Some(b) {
                return Err(Error::value(
                    "PRECONT : les deux ANCR doivent etre les deux extremites du cable",
                ));
            }
            nodes
        }
        _ => return Err(Error::operand("PRECONT : donner un ou deux ANCR")),
    };
    let points: Vec<[f64; 3]> = nodes.iter().map(|&n| it.nodes.xyz(n)).collect();
    let stressed = gf::stress_tendon(&points, p0, friction, [true, anchors.len() == 2], draw)?;
    let forces = gf::tendon_forces(&points, &stressed.mean);

    let dim = it.options.dim;
    let names = ["FX", "FY", "FZ"];
    let mut out = NodeField::new(Nature::Discrete);
    match &axis {
        None => {
            for (&n, f) in nodes.iter().zip(&forces) {
                (0..dim).for_each(|i| out.accumulate(names[i], n, f[i]));
            }
        }
        Some(axis) => {
            let axis: Vec<[NodeId; 2]> = axis.iter().map(|e| e.map(|n| it.nodes.canonical(n))).collect();
            let ends = |e: &[NodeId; 2]| e.map(|n| it.nodes.xyz(n));
            let mut moments: Vec<(usize, NodeId, f64)> = Vec::new();
            for (x, f) in points.iter().zip(&forces) {
                let near = axis
                    .iter()
                    .min_by(|a, b| gf::distance(*x, ends(a)).total_cmp(&gf::distance(*x, ends(b))))
                    .ok_or_else(|| Error::value("PRECONT : AXE vide"))?;
                for (&n, (force, moment)) in near.iter().zip(gf::transfer(*x, *f, ends(near))) {
                    (0..dim).for_each(|i| out.accumulate(names[i], n, force[i]));
                    let turning = if dim == 3 { 0..3 } else { 2..3 };
                    moments.extend(turning.map(|i| (i, n, moment[i])));
                }
            }
            // A centred tendon needs no rotation from its host.
            let scale = p0 * points.windows(2).map(|p| norm(sub(p[1], p[0]))).sum::<f64>();
            if moments.iter().any(|m| m.2.abs() > 1e-12 * scale) {
                for (i, n, m) in moments {
                    out.accumulate(["MX", "MY", "MZ"][i], n, m);
                }
            }
        }
    }
    let mut tension = NodeField::new(Nature::Diffuse);
    for (&n, t) in nodes.iter().zip(&stressed.tension) {
        tension.comp_mut("TENS").insert(n, *t);
    }
    let lengths: Vec<f64> = stressed.draw_in.iter().flatten().copied().collect();
    let entries = [
        ("FORCES", Value::NodeField(Rc::new(out))),
        ("TENSION", Value::NodeField(Rc::new(tension))),
        ("LONGUEUR_RECUL", Value::Reals(Rc::new(lengths))),
    ];
    Ok(vec![table(entries.map(|(k, v)| (word(k), v)))])
}
