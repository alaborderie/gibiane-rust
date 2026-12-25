//! Phase change by the enthalpy balance: conservation, complementarity of the
//! fraction and the temperature, and closed forms. Tolerances are stated where
//! they are used, from the scheme and not from the results.

use gibiane_core::*;
use gibiane_fem::*;
use std::rc::Rc;

fn zone(kind: ElemKind, conn: Vec<NodeId>, space: Space) -> Model {
    let support = Rc::new(Zone::new(kind, "DEFA", conn));
    let zone = ModelZone::new(support, Physics::Conduction, space);
    Model { zones: vec![ModelZone { behaviour: Behaviour::PhaseChange, ..zone }] }
}

fn params(model: &Model, list: &[(&str, f64)]) -> ElemField {
    let list: Vec<(String, f64)> = list.iter().map(|(n, v)| ((*n).to_owned(), *v)).collect();
    characteristics(model, &list)
}

/// A unit bar of `n` elements on a line.
fn bar(n: usize) -> (NodeStore, Model) {
    let mut nodes = NodeStore::default();
    let ids: Vec<NodeId> =
        (0..=n).map(|i| nodes.add([i as f64 / n as f64, 0.0, 0.0], 0.0).unwrap()).collect();
    let conn = ids.windows(2).flatten().copied().collect();
    (nodes, zone(ElemKind::Seg2, conn, Space::Line))
}

fn uniform(name: &str, nodes: &[NodeId], value: f64) -> NodeField {
    let mut out = NodeField::new(Nature::Diffuse);
    nodes.iter().for_each(|&n| out.accumulate(name, n, value));
    out
}

fn options(theta: f64) -> HeatOptions {
    HeatOptions { theta, zero: 0.0, precision: 1e-10 }
}

fn sum(field: &NodeField, name: &str) -> f64 {
    field.comp(name).map_or(0.0, |c| c.values().sum())
}

/// Sensible energy `sum C T` with the lumped capacity, plus the latent one.
fn enthalpy(heat: &Heat, capacity: &Stiffness, state: &HeatState) -> f64 {
    let weights = diagonal(capacity).unwrap();
    let held = &weights.comp("T").unwrap();
    let t = state.temperature.comp("T").unwrap();
    held.iter().map(|(n, c)| c * t[n]).sum::<f64>() + heat.latent_energy(state)
}

/// Every node is solid below the transition, liquid above it, or in between at
/// exactly that temperature.
fn complementary(heat: &Heat, state: &HeatState, transition: f64, tolerance: f64) {
    for (node, f) in heat.liquid_fractions(state) {
        let t = state.temperature.comp("T").unwrap()[&node] - transition;
        assert!((0.0..=1.0).contains(&f), "f = {f}");
        assert!(t <= tolerance || f >= 1.0 - 1e-9, "T - Tm = {t}, f = {f}");
        assert!(t >= -tolerance || f <= 1e-9, "T - Tm = {t}, f = {f}");
    }
}

/// Uniform source on an adiabatic bar: `rho c dT + rho L df = q dt` at every
/// node, whatever the steps, heating then cooling, through a single temperature
/// or an interval. Exact for the theta scheme, hence round-off tolerances.
#[test]
fn uniform_source_follows_the_enthalpy_curve() {
    let (nodes, model) = bar(4);
    let material = params(&model, &[("K", 3.0), ("RHO", 2.0), ("C", 5.0), ("TPHA", 10.0), ("QLAT", 30.0)]);
    let (rho_c, rho_l, t0, q) = (10.0, 60.0, 8.0, 7.0);
    let ids: Vec<NodeId> = model.zones[0].support.conn.clone();
    let mut weights = NodeField::new(Nature::Discrete);
    for e in model.zones[0].support.elements() {
        e.iter().for_each(|&n| weights.accumulate("Q", n, q * 0.125));
    }
    let expected = |h: f64, width: f64| {
        // `h` counts from the solid at the transition, or at its start.
        let release = rho_l + rho_c * width;
        let t = if h <= 0.0 {
            h / rho_c
        } else if h < release {
            width * h / release
        } else {
            width + (h - release) / rho_c
        };
        (10.0 + t, (h / release).clamp(0.0, 1.0))
    };
    let steps = [vec![0.5; 40], vec![20.0], vec![3.0, 11.0, 0.25, 5.75]];
    for width in [0.0, 4.0] {
        for steps in &steps {
            for theta in [1.0, 0.5] {
                let mut heat =
                    Heat::new(&nodes, &model, material.clone(), Stiffness::default(), &options(theta))
                        .unwrap();
                if width > 0.0 {
                    let mut all: Vec<NodeId> = ids.clone();
                    all.sort_unstable();
                    all.dedup();
                    let latent = all.iter().map(|&node| {
                        let share = ids.iter().filter(|&&n| n == node).count() as f64 * 0.125;
                        Latent { node, solidus: 10.0, liquidus: 10.0 + width, energy: rho_l * share }
                    });
                    heat.set_latent(latent.collect()).unwrap();
                }
                let supply = Supply { power: weights.clone(), ..Supply::default() };
                let cold = Supply { power: weights.map(|v| -v), ..Supply::default() };
                let mut state = heat.start(&nodes, 0.0, &uniform("T", &ids_of(&ids), t0), &supply).unwrap();
                let (mut time, mut h) = (0.0, rho_c * (t0 - 10.0));
                for heating in [true, false] {
                    // Crank-Nicolson averages the flows, so the reversal step
                    // brings nothing.
                    let mut reversal = !heating;
                    for &dt in steps {
                        time += dt;
                        let now = if heating { &supply } else { &cold };
                        state = heat.advance(&nodes, &state, time, now).unwrap();
                        let power = match (reversal, theta < 1.0) {
                            (true, true) => 0.0,
                            _ if heating => q,
                            _ => -q,
                        };
                        reversal = false;
                        h += power * dt;
                        let (t, f) = expected(h, width);
                        for v in state.temperature.comp("T").unwrap().values() {
                            assert!((v - t).abs() < 1e-9, "width {width} t {time}: {v} != {t}");
                        }
                        for (_, v) in heat.liquid_fractions(&state) {
                            assert!((v - f).abs() < 1e-9, "width {width} t {time}: f {v} != {f}");
                        }
                    }
                }
            }
        }
    }
}

fn ids_of(conn: &[NodeId]) -> Vec<NodeId> {
    let mut all = conn.to_vec();
    all.sort_unstable();
    all.dedup();
    all
}

/// Stretched and distorted elements, whose conductivity is not an M-matrix,
/// with an imposed temperature that melts then freezes and a volume source:
/// each step balances the enthalpy, and the fraction stays complementary.
#[test]
fn melting_and_freezing_conserve_energy() {
    for kind in [ElemKind::Qua4, ElemKind::Tri3] {
        let (nx, ny) = (8, 3);
        let mut nodes = NodeStore::default();
        let mut ids = Vec::new();
        for j in 0..=ny {
            for i in 0..=nx {
                let skew = 0.04 * ((i * 3 + j * 5) % 4) as f64;
                let x = i as f64 + if i > 0 && i < nx { skew } else { 0.0 };
                ids.push(nodes.add([x * 0.02, j as f64 * 0.2 + skew * 0.2, 0.0], 0.0).unwrap());
            }
        }
        let mut conn = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                let a = j * (nx + 1) + i;
                let q = [ids[a], ids[a + 1], ids[a + nx + 2], ids[a + nx + 1]];
                match kind {
                    ElemKind::Qua4 => conn.extend(q),
                    _ => conn.extend([q[0], q[1], q[2], q[0], q[2], q[3]]),
                }
            }
        }
        let model = zone(kind, conn, Space::PlaneStrain);
        let values = [("K", 2.0), ("RHO", 3.0), ("C", 4.0), ("TPHA", 1.0), ("QLAT", 25.0)];
        let material = params(&model, &values);
        let edge: Vec<NodeId> = (0..=ny).map(|j| ids[j * (nx + 1)]).collect();
        let blocked = block(&mut nodes, &["T"], &edge).unwrap();
        let mut heat = Heat::new(&nodes, &model, material.clone(), blocked.clone(), &options(1.0)).unwrap();
        let storage = lump(&capacity(&nodes, &model, &material).unwrap()).unwrap();
        let source = uniform("Q", &ids, 0.01);
        let supply = |wall: f64| {
            let imposed = uniform("T", &edge, wall);
            let mut power = impose(&blocked, ImposedValue::Field(&imposed)).unwrap();
            power = power.add_scaled(&source, 1.0);
            Supply { power, ..Supply::default() }
        };
        let mut state = heat.start(&nodes, 0.0, &uniform("T", &ids, 0.0), &supply(0.0)).unwrap();
        let (mut mushy, mut melted) = (false, false);
        for step in 1..=60 {
            let dt = if step % 7 == 0 { 2.0 } else { 0.02 };
            let wall = if step <= 30 { 6.0 } else { -4.0 };
            let before = enthalpy(&heat, &storage, &state);
            let next = heat.advance(&nodes, &state, state.time + dt, &supply(wall)).unwrap();
            let gained = enthalpy(&heat, &storage, &next) - before;
            let supports = reactions(&blocked, &next.multipliers).unwrap();
            let brought = dt * (sum(&source, "Q") + sum(&supports, "Q"));
            // Round-off of the solver on energies of a few units.
            assert!((gained - brought).abs() < 1e-8, "step {step}: {gained} != {brought}");
            complementary(&heat, &next, 1.0, 1e-8);
            mushy |= heat.liquid_fractions(&next).any(|(_, f)| f > 0.0 && f < 1.0);
            melted |= heat.liquid_fractions(&next).any(|(n, f)| f == 1.0 && !edge.contains(&n));
            state = next;
        }
        assert!(mushy && melted, "the case must go through the transition");
        assert!(heat.liquid_fractions(&state).all(|(_, f)| f < 1.0));
    }
}

/// Adiabatic bar with ordinary conduction next to a `PHASE` zone, densities
/// not 1. By hand, the lumped capacities are 3, 13 and 10 and the latent
/// energies 10, 10 and 0: every step keeps `H = sum C T + sum L f`, and the bar
/// ends uniform at `H / 26` if solid, 0 while melting, `(H - 20) / 26` if
/// liquid.
#[test]
fn mixed_model_conserves_energy() {
    let mut nodes = NodeStore::default();
    let ids: Vec<NodeId> = (0..3).map(|i| nodes.add([i as f64, 0.0, 0.0], 0.0).unwrap()).collect();
    let melting = zone(ElemKind::Seg2, ids[..2].to_vec(), Space::Line);
    let mut plain = zone(ElemKind::Seg2, ids[1..].to_vec(), Space::Line);
    plain.zones[0].behaviour = Behaviour::Isotropic;
    let values = [("K", 1.0), ("RHO", 2.0), ("C", 3.0), ("TPHA", 0.0), ("QLAT", 10.0)];
    let mut material = params(&melting, &values);
    material.zones.extend(params(&plain, &[("K", 1.0), ("RHO", 4.0), ("C", 5.0)]).zones);
    let model = Model { zones: [melting.zones, plain.zones].concat() };
    for (hot, end) in [(1.0, -22.0 / 26.0), (4.2, 0.0), (10.0, 48.0 / 26.0)] {
        let mut heat =
            Heat::new(&nodes, &model, material.clone(), Stiffness::default(), &options(1.0)).unwrap();
        let mut initial = uniform("T", &ids[..2], -2.0);
        initial.accumulate("T", ids[2], hot);
        let supply = Supply::default();
        let mut state = heat.start(&nodes, 0.0, &initial, &supply).unwrap();
        let expected = -2.0 * 16.0 + 10.0 * hot;
        for step in 1..=200 {
            state = heat.advance(&nodes, &state, f64::from(step) * 2.0, &supply).unwrap();
            let t = state.temperature.comp("T").unwrap();
            let sensible: f64 = ids.iter().zip([3.0, 13.0, 10.0]).map(|(n, c)| c * t[n]).sum();
            let held = sensible + heat.latent_energy(&state);
            assert!((held - expected).abs() < 1e-8, "hot {hot} step {step}: {held} != {expected}");
            complementary(&heat, &state, 0.0, 1e-8);
        }
        let fractions: Vec<NodeId> = heat.liquid_fractions(&state).map(|(n, _)| n).collect();
        assert_eq!(fractions, ids[..2]);
        for t in state.temperature.comp("T").unwrap().values() {
            assert!((t - end).abs() < 1e-7, "hot {hot}: {t} != {end}");
        }
        if end == 0.0 {
            // H = 10 is all latent.
            assert!((heat.latent_energy(&state) - 10.0).abs() < 1e-6);
        }
    }
}

/// One-phase Stefan problem, `k = rho = c = L = 1`: a solid at its melting
/// temperature 0, its wall held at 1. The front is at `s = 2 lambda sqrt(t)`
/// with `lambda exp(lambda^2) erf(lambda) = 1 / sqrt(pi)`, and behind it
/// `T = 1 - erf(x / (2 sqrt(t))) / erf(lambda)`.
///
/// The enthalpy method places the front within one element, `h`, so the front
/// is compared within `h` and a temperature, whose slope is about `1 / s`,
/// within `h / s`.
fn stefan(n: usize, steps: usize) -> (f64, f64) {
    let (mut nodes, model) = bar(n);
    let material = params(&model, &[("K", 1.0), ("RHO", 1.0), ("C", 1.0), ("TPHA", 0.0), ("QLAT", 1.0)]);
    let ids = ids_of(&model.zones[0].support.conn);
    let wall = [ids[0]];
    let blocked = block(&mut nodes, &["T"], &wall).unwrap();
    let mut heat = Heat::new(&nodes, &model, material, blocked.clone(), &options(1.0)).unwrap();
    let power = impose(&blocked, ImposedValue::Field(&uniform("T", &wall, 1.0))).unwrap();
    let supply = Supply { power, ..Supply::default() };
    // At the transition itself the initial fraction would be unknown.
    let mut state = heat.start(&nodes, 0.0, &uniform("T", &ids, -1e-9), &supply).unwrap();
    for i in 1..=steps {
        state = heat.advance(&nodes, &state, 0.25 * i as f64 / steps as f64, &supply).unwrap();
        complementary(&heat, &state, 0.0, 1e-8);
    }
    // The wall node holds half an element of liquid: the energy is that of the
    // front, `rho L s`.
    (heat.latent_energy(&state), state.temperature.comp("T").unwrap()[&ids[n / 4]])
}

#[test]
fn stefan_front_under_refinement() {
    let front = 0.620_062_633_313_595_5;
    let quarter = 0.553_923_452_844_647_1;
    for (n, steps) in [(20, 25), (40, 100), (80, 400)] {
        let (s, t) = stefan(n, steps);
        let h = 1.0 / n as f64;
        assert!((s - front).abs() <= h, "n {n}: front {s} != {front}");
        assert!((t - quarter).abs() <= h / front, "n {n}: T {t} != {quarter}");
    }
}

/// On a fixed mesh, halving the time step brings the front closer to the one of
/// a much smaller step: the first order of implicit Euler.
#[test]
fn stefan_front_under_time_refinement() {
    let reference = stefan(40, 3200).0;
    let errors: Vec<f64> = [25, 50, 100, 200].map(|steps| (stefan(40, steps).0 - reference).abs()).into();
    assert!(errors.windows(2).all(|e| e[1] < e[0]), "{errors:?}");
}

/// The kernel refuses latent data that would not be an enthalpy.
#[test]
fn invalid_latent_heat_is_refused() {
    let (nodes, model) = bar(1);
    let material = params(&model, &[("K", 1.0), ("RHO", 1.0), ("C", 1.0), ("TPHA", 0.0), ("QLAT", 1.0)]);
    let mut heat = Heat::new(&nodes, &model, material, Stiffness::default(), &options(1.0)).unwrap();
    let ok = Latent { node: model.zones[0].support.conn[0], solidus: 0.0, liquidus: 1.0, energy: 1.0 };
    for bad in [
        vec![Latent { energy: -1.0, ..ok }],
        vec![Latent { energy: f64::NAN, ..ok }],
        vec![Latent { solidus: 2.0, ..ok }],
        vec![Latent { liquidus: f64::INFINITY, ..ok }],
        vec![ok, ok],
    ] {
        assert!(heat.set_latent(bad.clone()).is_err(), "{bad:?}");
    }
    assert!(heat.set_latent(vec![ok]).is_ok());
}
