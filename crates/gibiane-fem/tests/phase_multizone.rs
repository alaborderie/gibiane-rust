//! Zones of different transition temperatures sharing nodes: one plateau per
//! node and temperature. The nodal capacities and latent energies used as
//! references are computed here from the element lengths, not by the engine.

use gibiane_core::*;
use gibiane_fem::*;
use std::rc::Rc;

/// `(length, rho, c, QLAT, TPHA)` of the three branches of a star.
const BRANCHES: [(f64, f64, f64, f64, f64); 3] =
    [(1.0, 2.0, 1.5, 5.0, 0.0), (0.5, 4.0, 0.5, 6.0, 1.0), (0.7, 3.0, 2.0, 4.0, 3.0)];

struct Star {
    nodes: NodeStore,
    model: Model,
    material: ElemField,
    /// Center, then the end of each branch.
    ids: [NodeId; 4],
    /// Lumped capacity of each node.
    capacity: [f64; 4],
    /// Latent energy of each node and transition temperature.
    plateaus: Vec<(NodeId, f64, f64)>,
}

/// A star of three `SEG2` around one node, the branches in the order `order`,
/// those in `latent` holding their latent heat.
fn star(order: [usize; 3], latent: [bool; 3]) -> Star {
    let mut nodes = NodeStore::default();
    let mut add = |x: f64| nodes.add([x, 0.0, 0.0], 0.0).unwrap();
    let ids = [add(0.0), add(BRANCHES[0].0), add(-BRANCHES[1].0), add(BRANCHES[2].0)];
    let (mut zones, mut fields) = (Vec::new(), Vec::new());
    for i in order {
        let (_, rho, c, q, t) = BRANCHES[i];
        let support = Rc::new(Zone::new(ElemKind::Seg2, "DEFA", vec![ids[0], ids[i + 1]]));
        let zone = ModelZone::new(support, Physics::Conduction, Space::Line);
        let model = Model { zones: vec![ModelZone { behaviour: Behaviour::PhaseChange, ..zone }] };
        let q = if latent[i] { q } else { 0.0 };
        let list = [("K", 1.0), ("RHO", rho), ("C", c), ("TPHA", t), ("QLAT", q)];
        let list: Vec<(String, f64)> = list.iter().map(|(n, v)| ((*n).to_owned(), *v)).collect();
        fields.extend(characteristics(&model, &list).zones);
        zones.extend(model.zones);
    }
    let material = ElemField { zones: fields, ..ElemField::default() };
    let (mut capacity, mut plateaus) = ([0.0; 4], Vec::new());
    for (i, &(h, rho, c, q, t)) in BRANCHES.iter().enumerate() {
        for node in [0, i + 1] {
            capacity[node] += rho * c * h / 2.0;
            if latent[i] {
                plateaus.push((ids[node], t, rho * q * h / 2.0));
            }
        }
    }
    plateaus.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    Star { nodes, model: Model { zones }, material, ids, capacity, plateaus }
}

fn options(theta: f64) -> HeatOptions {
    HeatOptions { theta, zero: 0.0, precision: 1e-12 }
}

fn field(name: &str, values: &[(NodeId, f64)]) -> NodeField {
    let mut out = NodeField::new(Nature::Diffuse);
    values.iter().for_each(|&(n, v)| out.accumulate(name, n, v));
    out
}

fn temperature(state: &HeatState, node: NodeId) -> f64 {
    state.temperature.comp("T").unwrap()[&node]
}

/// `sum C T + sum L f` with the references of the star, after checking that
/// each plateau is complementary to its node temperature and filled in order.
fn enthalpy(star: &Star, heat: &Heat, state: &HeatState) -> f64 {
    let held: Vec<(NodeId, f64)> = heat.liquid_fractions(state).collect();
    assert_eq!(held.len(), star.plateaus.len());
    let mut h: f64 = star.ids.iter().zip(star.capacity).map(|(&n, c)| c * temperature(state, n)).sum();
    let mut below: Option<(NodeId, f64)> = None;
    for (&(node, f), &(expected, at, energy)) in held.iter().zip(&star.plateaus) {
        assert_eq!(node, expected);
        let t = temperature(state, node) - at;
        assert!((0.0..=1.0).contains(&f), "f = {f}");
        assert!(t <= 1e-8 || f >= 1.0 - 1e-9, "T - Tm = {t}, f = {f}");
        assert!(t >= -1e-8 || f <= 1e-9, "T - Tm = {t}, f = {f}");
        if let Some((n, lower)) = below {
            assert!(n != node || lower >= 1.0 - 1e-9 || f <= 1e-9, "plateaus {lower}, {f}");
        }
        below = Some((node, f));
        h += energy * f;
    }
    h
}

const ORDERS: [[usize; 3]; 3] = [[0, 1, 2], [2, 1, 0], [1, 2, 0]];

fn combinations() -> impl Iterator<Item = [bool; 3]> {
    (0..8).map(|i| [i & 1 != 0, i & 2 != 0, i & 4 != 0])
}

/// One wall held high then low, so that nodes cross one, two or three plateaus
/// in a step or over several. Every step brings the energy of the reaction, in
/// every combination of latent branches and in any order of the zones.
#[test]
fn shared_nodes_conserve_enthalpy() {
    // Long steps jump over every transition, short ones walk through them.
    let walls: [&[(f64, f64)]; 2] =
        [&[(100.0, 9.0), (100.0, -6.0), (100.0, 2.0), (100.0, 0.5), (100.0, -6.0)], &[(0.4, 9.0); 30]];
    for latent in combinations() {
        for (schedule, steps) in walls.iter().enumerate() {
            let mut ends: Vec<Vec<f64>> = Vec::new();
            for order in ORDERS {
                let mut star = star(order, latent);
                let end = [star.ids[1]];
                let blocked = block(&mut star.nodes, &["T"], &end).unwrap();
                let mut heat = Heat::new(
                    &star.nodes,
                    &star.model,
                    star.material.clone(),
                    blocked.clone(),
                    &options(1.0),
                )
                .unwrap();
                assert_eq!(heat.changes_phase(), latent.contains(&true));
                if !heat.changes_phase() {
                    continue;
                }
                let supply = |wall: f64| {
                    let imposed = field("T", &[(end[0], wall)]);
                    let power = impose(&blocked, ImposedValue::Field(&imposed)).unwrap();
                    Supply { power, ..Supply::default() }
                };
                let initial = field("T", &star.ids.map(|n| (n, -6.0)));
                let mut state = heat.start(&star.nodes, 0.0, &initial, &supply(-6.0)).unwrap();
                let cooled: &[(f64, f64)] = &[(0.4, -6.0); 30];
                let cooled = if schedule == 1 { cooled } else { &[] };
                let mut history = Vec::new();
                for &(dt, wall) in steps.iter().chain(cooled) {
                    let before = enthalpy(&star, &heat, &state);
                    let next = heat.advance(&star.nodes, &state, state.time + dt, &supply(wall)).unwrap();
                    let gained = enthalpy(&star, &heat, &next) - before;
                    let supports = reactions(&blocked, &next.multipliers).unwrap();
                    let brought = dt * supports.comp("Q").unwrap().values().sum::<f64>();
                    assert!((gained - brought).abs() < 1e-8, "{latent:?}: {gained} != {brought}");
                    history.extend(star.ids.map(|n| temperature(&next, n)));
                    state = next;
                }
                ends.push(history);
            }
            for other in ends.iter().skip(1) {
                let close = ends[0].iter().zip(other).all(|(a, b)| (a - b).abs() < 1e-9);
                assert!(close, "{latent:?}: the order of the zones changes the result");
            }
        }
    }
}

/// Up to three plateaus at every node of a bar under a uniform source, in the
/// proportion of the capacity, so that the temperature stays uniform and the
/// enthalpy curve is exact: `10 T + sum L_k f_k = H0 + 7 t`.
#[test]
fn several_plateaus_follow_the_enthalpy_curve() {
    let (plateaus, levels) = ([30.0, 20.0, 50.0], [10.0, 12.0, 15.0]);
    let mut nodes = NodeStore::default();
    let ids: Vec<NodeId> = (0..3).map(|i| nodes.add([f64::from(i), 0.0, 0.0], 0.0).unwrap()).collect();
    let conn = ids.windows(2).flatten().copied().collect();
    let support = Rc::new(Zone::new(ElemKind::Seg2, "DEFA", conn));
    let model = Model { zones: vec![ModelZone::new(support, Physics::Conduction, Space::Line)] };
    let list = [("K", 1.0), ("RHO", 2.0), ("C", 5.0)];
    let list: Vec<(String, f64)> = list.iter().map(|(n, v)| ((*n).to_owned(), *v)).collect();
    let material = characteristics(&model, &list);
    let shares = [0.5, 1.0, 0.5];
    let latent: Vec<Latent> = ids
        .iter()
        .zip(shares)
        .flat_map(|(&node, share)| {
            // Given out of order: the kernel sorts them.
            [2, 0, 1].map(|k| Latent {
                node,
                solidus: levels[k],
                liquidus: levels[k],
                energy: plateaus[k] * share,
            })
        })
        .collect();
    let exact = |h: f64| {
        let mut taken = 0.0;
        for (level, width) in levels.iter().zip(plateaus) {
            if h <= 10.0 * level + taken {
                break;
            }
            if h <= 10.0 * level + taken + width {
                return *level;
            }
            taken += width;
        }
        (h - taken) / 10.0
    };
    let power = |sign: f64| {
        let values: Vec<(NodeId, f64)> = ids.iter().zip(shares).map(|(&n, s)| (n, 7.0 * sign * s)).collect();
        Supply { power: field("Q", &values), ..Supply::default() }
    };
    for steps in [vec![1.0; 30], vec![30.0], vec![3.0, 11.0, 0.25, 15.75]] {
        for theta in [1.0, 0.5] {
            let mut heat =
                Heat::new(&nodes, &model, material.clone(), Stiffness::default(), &options(theta)).unwrap();
            heat.set_latent(latent.clone()).unwrap();
            let initial: Vec<(NodeId, f64)> = ids.iter().map(|&n| (n, 8.0)).collect();
            let mut state = heat.start(&nodes, 0.0, &field("T", &initial), &power(1.0)).unwrap();
            let (mut time, mut h) = (0.0, 80.0);
            for sign in [1.0, -1.0] {
                for (i, &dt) in steps.iter().enumerate() {
                    time += dt;
                    state = heat.advance(&nodes, &state, time, &power(sign)).unwrap();
                    // Crank-Nicolson averages the flows: the reversal brings nothing.
                    if !(theta < 1.0 && sign < 0.0 && i == 0) {
                        h += 14.0 * sign * dt / 2.0;
                    }
                    for &n in &ids {
                        let t = temperature(&state, n);
                        assert!((t - exact(h)).abs() < 1e-9, "t {time}: {t} != {}", exact(h));
                    }
                    let total = heat.latent_energy(&state) / 2.0;
                    assert!((total - (h - 10.0 * exact(h))).abs() < 1e-8, "t {time}: latent {total}");
                }
            }
        }
    }
}

/// A node may not hold two entries at one temperature, nor an interval beside
/// another entry; distinct temperatures are accepted.
#[test]
fn ambiguous_plateaus_are_refused() {
    let star = star([0, 1, 2], [true; 3]);
    let mut heat =
        Heat::new(&star.nodes, &star.model, star.material, Stiffness::default(), &options(1.0)).unwrap();
    let at = |solidus: f64, liquidus: f64| Latent { node: star.ids[0], solidus, liquidus, energy: 1.0 };
    for bad in
        [vec![at(1.0, 1.0), at(1.0, 1.0)], vec![at(0.0, 2.0), at(3.0, 3.0)], vec![at(3.0, 3.0), at(0.0, 2.0)]]
    {
        assert!(heat.set_latent(bad.clone()).is_err(), "{bad:?}");
    }
    assert!(heat.set_latent(vec![at(3.0, 3.0), at(1.0, 1.0)]).is_ok());
}

/// The initial fraction is unknown at any of the temperatures of a node.
#[test]
fn initial_temperature_on_any_plateau_is_refused() {
    let star = star([0, 1, 2], [true; 3]);
    let heat =
        Heat::new(&star.nodes, &star.model, star.material, Stiffness::default(), &options(1.0)).unwrap();
    for bad in [0.0, 1.0, 3.0] {
        let initial = field("T", &star.ids.map(|n| (n, if n == star.ids[0] { bad } else { -6.0 })));
        assert!(heat.start(&star.nodes, 0.0, &initial, &Supply::default()).is_err(), "{bad}");
    }
}

/// Distorted and stretched triangles, whose conductivity is not an M-matrix,
/// in four zones of different transitions: long steps through all of them, both
/// ways, converge and balance the enthalpy.
#[test]
fn many_shared_nodes_converge_over_long_steps() {
    let (nx, ny) = (12, 4);
    let mut nodes = NodeStore::default();
    let mut ids = Vec::new();
    for j in 0..=ny {
        for i in 0..=nx {
            let skew = 0.3 * ((i * 3 + j * 5) % 4) as f64 / 4.0;
            let x = i as f64 + if i > 0 && i < nx { skew } else { 0.0 };
            ids.push(nodes.add([x * 0.05, j as f64 * 0.4 + skew * 0.3, 0.0], 0.0).unwrap());
        }
    }
    let mut conn = vec![Vec::new(); 4];
    for j in 0..ny {
        for i in 0..nx {
            let a = j * (nx + 1) + i;
            let q = [ids[a], ids[a + 1], ids[a + nx + 2], ids[a + nx + 1]];
            conn[(i + 2 * j) % 4].extend([q[0], q[1], q[2], q[0], q[2], q[3]]);
        }
    }
    let (mut zones, mut material) = (Vec::new(), ElemField::default());
    for (k, conn) in conn.into_iter().enumerate() {
        let support = Rc::new(Zone::new(ElemKind::Tri3, "DEFA", conn));
        let zone = ModelZone::new(support, Physics::Conduction, Space::PlaneStrain);
        let model = Model { zones: vec![ModelZone { behaviour: Behaviour::PhaseChange, ..zone }] };
        let k = k as f64;
        let list = [("K", 2.0), ("RHO", 1.0 + k), ("C", 4.0), ("TPHA", k), ("QLAT", 25.0)];
        let list: Vec<(String, f64)> = list.iter().map(|(n, v)| ((*n).to_owned(), *v)).collect();
        material.zones.extend(characteristics(&model, &list).zones);
        zones.extend(model.zones);
    }
    let model = Model { zones };
    let edge: Vec<NodeId> = (0..=ny).map(|j| ids[j * (nx + 1)]).collect();
    let blocked = block(&mut nodes, &["T"], &edge).unwrap();
    let mut heat = Heat::new(&nodes, &model, material.clone(), blocked.clone(), &options(1.0)).unwrap();
    let storage = diagonal(&lump(&capacity(&nodes, &model, &material).unwrap()).unwrap()).unwrap();
    let supply = |wall: f64| {
        let values: Vec<(NodeId, f64)> = edge.iter().map(|&n| (n, wall)).collect();
        let power = impose(&blocked, ImposedValue::Field(&field("T", &values))).unwrap();
        Supply { power, ..Supply::default() }
    };
    let held = |heat: &Heat, state: &HeatState| {
        let weights = storage.comp("T").unwrap();
        weights.iter().map(|(&n, c)| c * temperature(state, n)).sum::<f64>() + heat.latent_energy(state)
    };
    let initial: Vec<(NodeId, f64)> = ids.iter().map(|&n| (n, -5.0)).collect();
    let mut state = heat.start(&nodes, 0.0, &field("T", &initial), &supply(-5.0)).unwrap();
    let steps = [(0.05, 40.0), (1000.0, 40.0), (0.05, -40.0), (1000.0, -5.0), (3.0, 12.0), (0.7, -1.0)];
    for (dt, wall) in steps {
        let before = held(&heat, &state);
        let next = heat.advance(&nodes, &state, state.time + dt, &supply(wall)).unwrap();
        let gained = held(&heat, &next) - before;
        let supports = reactions(&blocked, &next.multipliers).unwrap();
        let brought = dt * supports.comp("Q").unwrap().values().sum::<f64>();
        let scale = gained.abs().max(1.0);
        assert!((gained - brought).abs() < 1e-8 * scale, "dt {dt}: {gained} != {brought}");
        for (node, f) in heat.liquid_fractions(&next) {
            assert!((0.0..=1.0).contains(&f), "node {node:?}: f = {f}");
        }
        state = next;
    }
}
