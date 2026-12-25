//! Conductivity and density that follow the temperature. The enthalpies used as
//! references are integrated here from the tables and the element lengths.

use gibiane_core::*;
use gibiane_fem::*;
use std::rc::Rc;

type Table = &'static [(f64, f64)];

/// Tables with a kink, a fast drop and a fast rise.
const DENSITY: Table = &[(-50.0, 3.0), (1.0, 3.0), (2.0, 1.0), (6.0, 1.5), (50.0, 2.0)];
const CONDUCTIVITY: Table = &[(-50.0, 0.4), (0.0, 0.5), (1.5, 4.0), (5.0, 3.0), (50.0, 1.0)];
/// The same with a contrast of 50 over one kelvin.
const STEEP_DENSITY: Table = &[(-50.0, 50.0), (3.0, 50.0), (4.0, 1.0), (50.0, 1.0)];
const STEEP_CONDUCTIVITY: Table = &[(-50.0, 1.0), (3.0, 1.0), (4.0, 50.0), (50.0, 50.0)];

const HEAT: f64 = 1.5;
const QLAT: f64 = 7.0;
const TPHA: f64 = 1.4;

fn law(name: &str, table: Table) -> (String, Rc<Curve>) {
    let (x, y) = table.iter().copied().unzip();
    (name.to_owned(), Rc::new(Curve { x_name: "T".into(), y_name: name.into(), x, y, ..Curve::default() }))
}

fn at(table: Table, t: f64) -> f64 {
    let s = table.windows(2).find(|s| t <= s[1].0).unwrap();
    s[0].1 + (s[1].1 - s[0].1) * (t - s[0].0) / (s[1].0 - s[0].0)
}

/// `RHO C` integrated from the start of the table, segment by segment.
fn enthalpy(table: Table, t: f64) -> f64 {
    let part = |s: &[(f64, f64)]| {
        let end = t.min(s[1].0);
        if end <= s[0].0 { 0.0 } else { (end - s[0].0) * (s[0].1 + at(table, end)) / 2.0 }
    };
    HEAT * table.windows(2).map(part).sum::<f64>()
}

struct Domain {
    nodes: NodeStore,
    model: Model,
    material: ElemField,
    ids: Vec<NodeId>,
    /// Volume of each node, once lumped.
    volumes: Vec<f64>,
    edge: Vec<NodeId>,
}

fn material(model: &Model, constants: &[(&str, f64)], laws: &[(&str, Table)]) -> ElemField {
    let list: Vec<(String, f64)> = constants.iter().map(|(n, v)| ((*n).to_owned(), *v)).collect();
    let mut out = characteristics(model, &list);
    for zone in &mut out.zones {
        zone.curves = laws.iter().map(|(n, t)| law(n, t)).collect();
    }
    out
}

fn behaviour(phase: bool) -> Behaviour {
    if phase { Behaviour::PhaseChange } else { Behaviour::Isotropic }
}

fn constants(phase: bool) -> Vec<(&'static str, f64)> {
    let mut out = vec![("C", HEAT)];
    if phase {
        out.extend([("TPHA", TPHA), ("QLAT", QLAT)]);
    }
    out
}

/// A bar of `SEG2` of uneven lengths.
fn bar(phase: bool, laws: &[(&str, Table)]) -> Domain {
    let mut nodes = NodeStore::default();
    let xs = [0.0, 0.3, 0.5, 1.0, 1.4, 2.0];
    let ids: Vec<NodeId> = xs.iter().map(|&x| nodes.add([x, 0.0, 0.0], 0.0).unwrap()).collect();
    let conn = ids.windows(2).flatten().copied().collect();
    let support = Rc::new(Zone::new(ElemKind::Seg2, "DEFA", conn));
    let zone = ModelZone::new(support, Physics::Conduction, Space::Line);
    let model = Model { zones: vec![ModelZone { behaviour: behaviour(phase), ..zone }] };
    let mut volumes = vec![0.0; xs.len()];
    for (i, x) in xs.windows(2).enumerate() {
        volumes[i] += (x[1] - x[0]) / 2.0;
        volumes[i + 1] += (x[1] - x[0]) / 2.0;
    }
    let material = material(&model, &constants(phase), laws);
    Domain { nodes, model, material, edge: vec![ids[0]], ids, volumes }
}

/// Distorted triangles, whose conductivity is not an M-matrix.
fn sheet(laws: &[(&str, Table)]) -> Domain {
    let (nx, ny) = (10, 4);
    let mut nodes = NodeStore::default();
    let (mut ids, mut xy) = (Vec::new(), Vec::new());
    for j in 0..=ny {
        for i in 0..=nx {
            let skew = 0.3 * ((i * 3 + j * 5) % 4) as f64 / 4.0;
            let x = i as f64 + if i > 0 && i < nx { skew } else { 0.0 };
            xy.push([x * 0.1, j as f64 * 0.4 + skew * 0.3]);
            ids.push(nodes.add([xy[xy.len() - 1][0], xy[xy.len() - 1][1], 0.0], 0.0).unwrap());
        }
    }
    let (mut conn, mut volumes) = (Vec::new(), vec![0.0; ids.len()]);
    for j in 0..ny {
        for i in 0..nx {
            let a = j * (nx + 1) + i;
            for [p, q, r] in [[a, a + 1, a + nx + 2], [a, a + nx + 2, a + nx + 1]] {
                let (u, v, w) = (xy[p], xy[q], xy[r]);
                let area = ((v[0] - u[0]) * (w[1] - u[1]) - (v[1] - u[1]) * (w[0] - u[0])) / 2.0;
                assert!(area > 0.0);
                [p, q, r].iter().for_each(|&n| volumes[n] += area / 3.0);
                conn.extend([ids[p], ids[q], ids[r]]);
            }
        }
    }
    let support = Rc::new(Zone::new(ElemKind::Tri3, "DEFA", conn));
    let zone = ModelZone::new(support, Physics::Conduction, Space::PlaneStrain);
    let model = Model { zones: vec![ModelZone { behaviour: Behaviour::PhaseChange, ..zone }] };
    let edge = (0..=ny).map(|j| ids[j * (nx + 1)]).collect();
    let material = material(&model, &constants(true), laws);
    Domain { nodes, model, material, ids, volumes, edge }
}

fn field(name: &str, values: impl IntoIterator<Item = (NodeId, f64)>) -> NodeField {
    let mut out = NodeField::new(Nature::Diffuse);
    values.into_iter().for_each(|(n, v)| out.accumulate(name, n, v));
    out
}

fn options(theta: f64) -> HeatOptions {
    HeatOptions { theta, zero: 0.0, precision: 1e-11 }
}

fn temperatures(d: &Domain, state: &HeatState) -> Vec<f64> {
    d.ids.iter().map(|n| state.temperature.comp("T").unwrap()[n]).collect()
}

/// Follows a wall temperature, checking at every step that the reaction brings
/// the change of the enthalpy that `held` gives.
fn follow(
    mut d: Domain,
    initial: f64,
    walls: &[(f64, f64)],
    held: impl Fn(&Domain, &Heat, &HeatState) -> f64,
) -> Vec<f64> {
    let blocked = block(&mut d.nodes, &["T"], &d.edge).unwrap();
    let mut heat = Heat::new(&d.nodes, &d.model, d.material.clone(), blocked.clone(), &options(1.0)).unwrap();
    let supply = |wall: f64| {
        let imposed = field("T", d.edge.iter().map(|&n| (n, wall)));
        let power = impose(&blocked, ImposedValue::Field(&imposed)).unwrap();
        Supply { power, ..Supply::default() }
    };
    let start = field("T", d.ids.iter().map(|&n| (n, initial)));
    let mut state = heat.start(&d.nodes, 0.0, &start, &supply(initial)).unwrap();
    for &(dt, wall) in walls {
        let next = heat.advance(&d.nodes, &state, state.time + dt, &supply(wall)).unwrap();
        let gained = held(&d, &heat, &next) - held(&d, &heat, &state);
        let supports = reactions(&blocked, &next.multipliers).unwrap();
        let brought = dt * supports.comp("Q").unwrap().values().sum::<f64>();
        let scale = gained.abs().max(1.0);
        assert!((gained - brought).abs() < 1e-8 * scale, "dt {dt}: {gained} != {brought}");
        for (_, f) in heat.liquid_fractions(&next) {
            assert!((0.0..=1.0).contains(&f), "f = {f}");
        }
        state = next;
    }
    temperatures(&d, &state)
}

/// Short steps, then long ones that jump over the whole tables, both ways, and
/// back to the start.
fn walls() -> Vec<(f64, f64)> {
    let mut out = vec![(0.05, 20.0); 12];
    out.extend(vec![(0.05, -20.0); 12]);
    out.extend([(1e4, 30.0), (0.3, -30.0), (1e4, -5.0), (2.0, 9.0), (1e6, -5.0)]);
    out
}

/// Lumped storage: `V C ∫RHO dT + V RHO(TPHA) QLAT f` at each node.
fn lumped(table: Table) -> impl Fn(&Domain, &Heat, &HeatState) -> f64 {
    move |d, heat, state| {
        let sensible: f64 =
            temperatures(d, state).iter().zip(&d.volumes).map(|(t, v)| v * enthalpy(table, *t)).sum();
        let volumes = d.volumes.iter().sum::<f64>();
        let fractions: Vec<f64> = heat.liquid_fractions(state).map(|f| f.1).collect();
        let mut liquid = 0.0;
        if !fractions.is_empty() {
            assert_eq!(fractions.len(), d.ids.len());
            for ((f, v), t) in fractions.iter().zip(&d.volumes).zip(temperatures(d, state)) {
                assert!(t <= TPHA + 1e-8 || *f >= 1.0 - 1e-9, "T {t}, f {f}");
                assert!(t >= TPHA - 1e-8 || *f <= 1e-9, "T {t}, f {f}");
                liquid += v * f;
            }
            assert!(liquid <= volumes * (1.0 + 1e-12));
        }
        sensible + at(table, TPHA) * QLAT * liquid
    }
}

#[test]
fn enthalpy_balances_through_a_transition() {
    let laws: &[(&str, Table)] = &[("K", CONDUCTIVITY), ("RHO", DENSITY)];
    for d in [bar(true, laws), sheet(laws)] {
        for t in follow(d, -5.0, &walls(), lumped(DENSITY)) {
            assert!((t + 5.0).abs() < 1e-3, "{t}");
        }
    }
}

#[test]
fn steep_laws_converge() {
    let laws: &[(&str, Table)] = &[("K", STEEP_CONDUCTIVITY), ("RHO", STEEP_DENSITY)];
    for d in [bar(true, laws), sheet(laws)] {
        follow(d, -5.0, &walls(), lumped(STEEP_DENSITY));
    }
}

/// Without latent heat the storage is consistent. Under a density linear in the
/// temperature the enthalpy is quadratic along each `SEG2`: Simpson is exact.
#[test]
fn consistent_storage_balances() {
    const LINEAR: Table = &[(-50.0, 1.0), (50.0, 5.0)];
    let held = |d: &Domain, heat: &Heat, state: &HeatState| {
        assert!(!heat.changes_phase());
        let t = temperatures(d, state);
        let h = |t: f64| enthalpy(LINEAR, t);
        let x: Vec<f64> = d.ids.iter().map(|&n| d.nodes.xyz(n)[0]).collect();
        let part = |i: usize| (h(t[i]) + 4.0 * h((t[i] + t[i + 1]) / 2.0) + h(t[i + 1])) / 6.0;
        (0..t.len() - 1).map(|i| (x[i + 1] - x[i]) * part(i)).sum::<f64>()
    };
    follow(bar(false, &[("K", CONDUCTIVITY), ("RHO", LINEAR)]), -5.0, &walls(), held);
}

/// A flat table is the constant it holds, lumped or not, for any theta.
#[test]
fn flat_tables_are_constants() {
    const K: Table = &[(-50.0, 0.7), (3.0, 0.7), (50.0, 0.7)];
    const RHO: Table = &[(-50.0, 2.5), (50.0, 2.5)];
    for phase in [false, true] {
        for theta in [0.5, 1.0] {
            let run = |d: Domain| {
                let mut heat =
                    Heat::new(&d.nodes, &d.model, d.material.clone(), Stiffness::default(), &options(theta))
                        .unwrap();
                let supply = Supply { power: field("Q", [(d.ids[0], 3.0)]), ..Supply::default() };
                let start = field("T", d.ids.iter().map(|&n| (n, -2.0)));
                let mut state = heat.start(&d.nodes, 0.0, &start, &supply).unwrap();
                let mut out = Vec::new();
                for i in 1..=20 {
                    state = heat.advance(&d.nodes, &state, f64::from(i) * 0.8, &supply).unwrap();
                    out.extend(temperatures(&d, &state));
                }
                out
            };
            let tables = run(bar(phase, &[("K", K), ("RHO", RHO)]));
            let mut d = bar(phase, &[]);
            let list = [constants(phase), vec![("K", 0.7), ("RHO", 2.5)]].concat();
            d.material = material(&d.model, &list, &[]);
            for (a, b) in tables.iter().zip(run(d)) {
                assert!((a - b).abs() < 1e-9, "phase {phase}, theta {theta}: {a} != {b}");
            }
        }
    }
}

/// Steady wall between -5 and 20: the integral of `K` is linear in `x`. With a
/// table linear between the temperatures met, the nodes are exact.
#[test]
fn steady_conduction_is_linear_in_the_integral_of_k() {
    const LINEAR: Table = &[(-10.0, 1.0), (30.0, 5.0)];
    let mut d = bar(false, &[("K", LINEAR)]);
    d.material.zones[0].comps.clear();
    let ends = [d.ids[0], d.ids[5]];
    let blocked = block(&mut d.nodes, &["T"], &ends).unwrap();
    let mut heat = Heat::new(&d.nodes, &d.model, d.material.clone(), blocked.clone(), &options(1.0)).unwrap();
    let imposed = field("T", [(ends[0], -5.0), (ends[1], 20.0)]);
    let power = impose(&blocked, ImposedValue::Field(&imposed)).unwrap();
    let supply = Supply { power, ..Supply::default() };
    let state = heat.start(&d.nodes, 0.0, &NodeField::default(), &supply).unwrap();
    let state = heat.advance(&d.nodes, &state, 1.0, &supply).unwrap();
    let integral = |t: f64| enthalpy(LINEAR, t) / HEAT;
    for (&n, t) in d.ids.iter().zip(temperatures(&d, &state)) {
        let share = d.nodes.xyz(n)[0] / 2.0;
        let exact = integral(-5.0) * (1.0 - share) + integral(20.0) * share;
        assert!((integral(t) - exact).abs() < 1e-7, "{t}");
    }
}

/// Three zones with their own tables or constants meet at nodes, one of them
/// changes phase, and quadratic elements store heat: the balance holds, for any
/// theta, and adiabatic ends stay so.
#[test]
fn zones_with_different_tables_balance() {
    let kinds = [(ElemKind::Seg2, 2), (ElemKind::Seg3, 3)];
    for (kind, size) in kinds {
        for theta in [0.5, 1.0] {
            let mut nodes = NodeStore::default();
            let count = 6 * (size - 1) + 1;
            let ids: Vec<NodeId> = (0..count)
                .map(|i| nodes.add([i as f64 * 0.3 / (size - 1) as f64, 0.0, 0.0], 0.0).unwrap())
                .collect();
            let (mut zones, mut fields) = (Vec::new(), Vec::new());
            let mut volumes = vec![[0.0; 3]; count];
            let tables: [&[(&str, Table)]; 3] = [
                &[("K", CONDUCTIVITY), ("RHO", DENSITY)],
                &[("K", STEEP_CONDUCTIVITY), ("RHO", STEEP_DENSITY)],
                &[],
            ];
            for (part, laws) in tables.into_iter().enumerate() {
                let mut conn = Vec::new();
                for e in 2 * part..2 * part + 2 {
                    let elem: Vec<usize> = (0..size).map(|j| e * (size - 1) + j).collect();
                    conn.extend(elem.iter().map(|&n| ids[n]));
                    // Lumped weights of the lengths: halves, or Simpson's.
                    let shares: &[f64] =
                        if size == 2 { &[0.5, 0.5] } else { &[1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0] };
                    elem.iter().zip(shares).for_each(|(&n, s)| volumes[n][part] += 0.3 * s);
                }
                let support = Rc::new(Zone::new(kind, "DEFA", conn));
                let zone = ModelZone::new(support, Physics::Conduction, Space::Line);
                let model = Model { zones: vec![ModelZone { behaviour: behaviour(part == 1), ..zone }] };
                let mut list = constants(part == 1);
                if part == 2 {
                    list.extend([("K", 2.0), ("RHO", 4.0)]);
                }
                fields.extend(material(&model, &list, laws).zones);
                zones.extend(model.zones);
            }
            let model = Model { zones };
            let field_of = ElemField { zones: fields, ..ElemField::default() };
            let mut heat =
                Heat::new(&nodes, &model, field_of, Stiffness::default(), &options(theta)).unwrap();
            let held = |heat: &Heat, state: &HeatState| {
                let mut sum = heat.latent_energy(state);
                for (n, v) in ids.iter().zip(&volumes) {
                    let t = state.temperature.comp("T").unwrap()[n];
                    sum += v[0] * enthalpy(DENSITY, t)
                        + v[1] * enthalpy(STEEP_DENSITY, t)
                        + v[2] * HEAT * 4.0 * t;
                }
                sum
            };
            let supply = |q: f64| Supply { power: field("Q", [(ids[0], q)]), ..Supply::default() };
            let start = field("T", ids.iter().map(|&n| (n, -2.0)));
            let mut power = 12.0;
            let mut state = heat.start(&nodes, 0.0, &start, &supply(power)).unwrap();
            for (dt, q) in [(0.3, 12.0), (0.5, 40.0), (4.0, 30.0), (0.3, -25.0), (3.0, -30.0), (10.0, 0.0)] {
                let next = heat.advance(&nodes, &state, state.time + dt, &supply(q)).unwrap();
                let gained = held(&heat, &next) - held(&heat, &state);
                let brought = dt * (theta * q + (1.0 - theta) * power);
                assert!((gained - brought).abs() < 1e-7, "{kind:?} {theta} {dt}: {gained} != {brought}");
                (state, power) = (next, q);
            }
        }
    }
}

fn message<T>(result: Result<T>) -> String {
    result.map(drop).unwrap_err().to_string()
}

#[test]
fn what_the_tables_do_not_give_is_refused() {
    let new =
        |d: &Domain| Heat::new(&d.nodes, &d.model, d.material.clone(), Stiffness::default(), &options(1.0));
    const SHORT: Table = &[(-10.0, 1.0), (1.0, 1.0)];
    // No density at the transition, unless nothing is absorbed there.
    let mut d = bar(true, &[("K", CONDUCTIVITY), ("RHO", SHORT)]);
    assert!(message(new(&d)).contains("RHO(T)"));
    d.material.zones[0].comps.iter_mut().find(|c| c.0 == "QLAT").unwrap().1.fill(0.0);
    assert!(new(&d).is_ok());
    // Given twice.
    let mut d = bar(false, &[("K", CONDUCTIVITY), ("RHO", DENSITY)]);
    d.material.zones[0].comps.push(("K".into(), vec![1.0; 5]));
    assert!(message(new(&d)).contains("K donne deux fois"));
    // Temperatures outside a table, at the start then during the calculation.
    let d = bar(false, &[("K", SHORT), ("RHO", DENSITY)]);
    let heat = |t: f64, power: f64| {
        let mut heat = new(&d).unwrap();
        let supply = Supply { power: field("Q", [(d.ids[0], power)]), ..Supply::default() };
        let start = field("T", d.ids.iter().map(|&n| (n, t)));
        let state = heat.start(&d.nodes, 0.0, &start, &supply)?;
        heat.advance(&d.nodes, &state, 5.0, &supply)
    };
    for t in [1.5, 0.5] {
        assert!(message(heat(t, 10.0)).contains("K(T) : temperature"), "{t}");
    }
    assert!(heat(-9.0, 1.0).is_ok());
    // A matrix built once cannot follow the temperature.
    assert!(message(conductivity(&d.nodes, &d.model, &d.material)).contains("PASAPAS"));
    assert!(message(capacity(&d.nodes, &d.model, &d.material)).contains("PASAPAS"));
}

/// Two unconnected nodes: the large latent heat of the first must not let the
/// second keep half as much heat again as it was given.
#[test]
fn a_large_latent_heat_does_not_hide_another_node() {
    for energy in [1.0, 1e8] {
        let mut nodes = NodeStore::default();
        let ids: Vec<NodeId> = (0..2).map(|i| nodes.add([f64::from(i), 0.0, 0.0], 0.0).unwrap()).collect();
        let support = Rc::new(Zone::new(ElemKind::Seg2, "DEFA", ids.clone()));
        let zone = ModelZone::new(support, Physics::Conduction, Space::Line);
        let model = Model { zones: vec![zone] };
        let density: Table = &[(200.0, 1.0), (300.0, 1.0), (300.0001, 2.0), (400.0, 2.0)];
        let conductivity: Table = &[(200.0, 1.0), (300.0, 1.0), (300.0001, 10.0), (400.0, 10.0)];
        let material = material(&model, &[("C", 1.0)], &[("RHO", density), ("K", conductivity)]);
        let mut heat = Heat::new(&nodes, &model, material, Stiffness::default(), &options(1.0)).unwrap();
        let latent = Latent { node: ids[0], solidus: 299.995, liquidus: 300.005, energy };
        heat.set_latent(vec![latent]).unwrap();
        let start = field("T", ids.iter().map(|&n| (n, 300.0)));
        let mut supply = Supply::default();
        supply.power.accumulate("Q", ids[1], 50.0);
        let dt = 1e-6;
        let from = heat.start(&nodes, 0.0, &start, &supply).unwrap();
        let next = heat.advance(&nodes, &from, dt, &supply).unwrap();
        let t = |n| next.temperature.comp("T").unwrap()[&n];
        // Half the length at each node; the density rises over 1e-4 K.
        let stored = |d: f64| 0.5 * (d + 5000.0 * d * d);
        let d = t(ids[1]) - 300.0;
        assert!(d > 0.0 && d < 1e-4, "{d:e}");
        // What the second node does not keep is what it conducts to the first:
        // the integral of K from one temperature to the other.
        let through = |d: f64| d + 4.5 * d * d / 1e-4;
        let conducted = dt * (through(d) - through(t(ids[0]) - 300.0));
        let supplied = 50.0 * dt;
        assert!((stored(d) + conducted - supplied).abs() < 1e-7 * supplied, "{energy:e}: {d:e}");
    }
}
