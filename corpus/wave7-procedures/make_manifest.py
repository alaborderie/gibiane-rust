#!/usr/bin/env python3
"""Writes manifest.json: references in closed form, inputs by SHA-256."""
import hashlib
import json
from math import acos, cos, exp, log, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = []


def case(name, justification, checks=None, error=None):
    out = {"id": name, "path": f"{name}.dgibi",
           "sha256": hashlib.sha256((HERE / f"{name}.dgibi").read_bytes()).hexdigest(),
           "justification": justification}
    if error:
        out["expected_error"] = {"category": error[0], "operator": error[1], "forbidden_label": "APRES"}
    else:
        out["checks"] = [{"label": label, "values": [value], "atol": atol}
                         for label, value, atol in checks]
    CASES.append(out)


# Oscillator m = rho A L / 3 = 1, k = E A / L = 100.
case("dyn_plastic_step",
     "Step force F under Fy < 2F: energy F u = Fy uy/2 + Fy (u - uy) gives the peak.",
     [("UMAX", 0.012 * 1.2 / 2 / (1.2 - 0.8), 1e-5), ("EPSP", 0.018 - 0.012, 1e-5),
      ("BALANCE", 0.0, 1e-7), ("WEXT", 0.0, 1e-12), ("WPL", 1.2 * 0.006, 1e-5)])
# Plastic modulus H = 100: tangent E H / (E + H) = 50, yield at uy = 0.012.
x = (-0.3 + sqrt(0.09 + 0.36)) / 50.0
peak = 0.012 + x
case("dyn_kinematic_step",
     "Step force: the area under the bilinear curve equals F u at the peak.",
     [("UMAX", peak, 1e-5), ("EPSP", peak - (1.2 + 50.0 * x) / 100.0, 1e-5)])

u0, stop, w = 0.5, -0.2, 10.0
t1 = acos(stop / u0) / w


def bounced(t):
    phase = t % (2 * t1)
    return u0 * cos(w * min(phase, 2 * t1 - phase))


case("dyn_impact",
     "u = u0 cos wt until t1, mirrored at each elastic impact; no energy is lost.",
     [("UMIN", stop, 1e-3), ("U03", bounced(0.3), 5e-4), ("U10", bounced(1.0), 5e-4),
      ("V03", u0 * w * sin(w * (2 * t1 - 0.3)), 1e-3), ("PERTE", 0.0, 1e-10),
      ("ENERGIE", 0.0, 1e-6)])
speed = u0 * w * sin(w * t1)
case("dyn_impact_plastic",
     "Inelastic impact: all of m v^2 / 2 is lost, then u = stop cos w(t - t1).",
     [("U05", stop * cos(w * (0.5 - t1)), 5e-4), ("UMIN", stop, 1e-3),
      ("PERTE", 0.5 * speed**2, 1e-3)])
case("dyn_cubic",
     "Green strain of two bars: w'' + E A w^3 / a^3 = 0, period 7.4162987 / sqrt(k3 w0^2).",
     [("WQ", 0.0, 1e-4), ("VQ", -sqrt(500.0) * 0.04, 1e-4), ("WH", -0.2, 1e-5), ("WF", 0.2, 1e-5)])
case("neg_dyn_nomodel", "MODELE is required.", error=("OPERANDE", "DYN_NL"))
case("neg_dyn_times", "TEMPS_CALCULES must increase.", error=("VALEUR", "DYN_NL"))
case("neg_dyn_mass", "A null mass has no motion.", error=("VALEUR", "DYN_NL"))
case("neg_dyn_unstable", "Newmark beta = 0 is refused.", error=("VALEUR", "DYN_NL"))
case("neg_dyn_crush", "A square turned inside out is refused.", error=("VALEUR", "DYN_NL"))

case("pre_wobble_bar", "T = P0 exp(-phi x); u(L) = -integral of T / (E A).",
     [("TB", 1000 * exp(-0.5), 2e-3), ("UB", -1000 * (1 - exp(-0.5)) / 0.05 / 2e5, 1e-7),
      ("SOMX", 0.0, 1e-9)])
case("pre_arc", "T = P0 exp(-(mu + phi R) angle); self-equilibrium.",
     [("TB", 1000 * exp(-(0.2 + 0.01 * 10) * pi / 2), 2e-3), ("SOMX", 0.0, 1e-9),
      ("SOMY", 0.0, 1e-9), ("SOMM", 0.0, 1e-9)])
case("pre_two_ends", "Maximum of the two profiles, equal at mid angle.",
     [("TA", 1000.0, 1e-2), ("TM", 1000 * exp(-0.3 * pi / 4), 2e-3), ("TB", 1000.0, 1e-2)])
case("pre_camber", "End couples P e: w = P e L^2 / (8 E I), upward.",
     [("WM", 1000 * 0.2 * 100 / (8 * 3e5), 1e-8)])
case("pre_parabola",
     "Drape e balances q = 8 P e / L^2 to the order of the slopes: w = 5 q L^4 / (384 E I) alone, 0 together.",
     [("WPRE", 5 * 4 * 1e4 / (384 * 3e5), 2e-6), ("WBAL", 0.0, 2e-6)])
phi, p0, lost = 0.005, 1e6, 0.005 * 2e8
lp = -log(1 - sqrt(phi * lost / p0)) / phi
case("pre_slip", "Wobble only: P0 (1 - exp(-phi lp))^2 / phi = g E A; anchor P0 exp(-2 phi lp).",
     [("LP", lp, 1e-4), ("TA", p0 * exp(-2 * phi * lp), 5.0), ("TB", p0 * exp(-phi * 40), 5.0)])
for name, why in [("tension", "negative TENS"), ("friction", "negative FROT"),
                  ("wobble", "negative PHI"), ("branch", "branching cable"),
                  ("split", "cable in two pieces"), ("rigidity", "draw-in with E A = 0"),
                  ("inner", "anchorage inside the cable")]:
    case(f"neg_pre_{name}", why, error=("VALEUR", "PRECONT"))

manifest = {
    "schema_version": 1,
    "corpus_version": "wave7-procedures-1",
    "comparison_rule": "|got - value| <= atol",
    "disclosure": "References are derived from the mathematics of each case. No Cast3M run validates the syntax or any value. During development the engine ran these inputs before the launcher was first called; run.py calls the launcher first on every case. After the first engine runs two inputs were corrected (the lumped load of pre_parabola, the mesh of neg_dyn_crush) and a moment filter of the engine was fixed; no numeric reference changed.",
    "cases": CASES,
}
(HERE / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
