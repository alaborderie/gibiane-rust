#!/usr/bin/env python3
"""Writes the inputs on light masses in DYNE and their manifest.

References never come from an engine run. The scheme is taken here as the
trapezoidal rule on displacements and speeds, without any acceleration, in
80 digits. harness/analytical.py computes them again from the definition of
Newmark's scheme on the accelerations, and harness/compare.py checks that both
agree within 1e-12."""
import hashlib
import json
import math
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
getcontext().prec = 80

LIGHT = 2.0**-40
ALONE = [[400.0]]
PAIR = [[400.0, 0.0], [0.0, 100.0]]


def solve(matrix, right):
    """Cramer's rule, for one or two unknowns."""
    if len(right) == 1:
        return [right[0] / matrix[0][0]]
    (a, b), (c, d) = matrix
    det = a * d - b * c
    return [(d * right[0] - b * right[1]) / det, (a * right[1] - c * right[0]) / det]


def trapezoid(p):
    """`M (v1 - v0) = h (F0 + F1 - C (v0 + v1) - K (u0 + u1))` with
    `u1 - u0 = h (v0 + v1)` and `h = DT / 2`."""
    mass, damping, stiffness = ([[Decimal(x) for x in r] for r in p[k]] for k in "MCK")
    force, dt = [Decimal(x) for x in p["F"]], Decimal(p["DT"])
    h, size = dt / 2, len(force)
    u, v, out = [Decimal(0)] * size, [Decimal(0)] * size, {}
    left = [[mass[i][j] + h * damping[i][j] + h * h * stiffness[i][j] for j in range(size)]
            for i in range(size)]
    for n in range(1, max(p["STEPS"]) + 1):
        both = (2 * n - 1) * dt if p["LOAD"] == "ramp" else 2
        right = [sum((mass[i][j] - h * damping[i][j] - h * h * stiffness[i][j]) * v[j]
                     - 2 * h * stiffness[i][j] * u[j] for j in range(size)) + h * both * force[i]
                 for i in range(size)]
        after = solve(left, right)
        u = [x + h * (a + b) for x, a, b in zip(u, v, after)]
        v = after
        if n in p["STEPS"]:
            for i in range(size):
                out[f"u{i + 1}_{n}"] = float(u[i])
                out[f"v{i + 1}_{n}"] = float(v[i])
            load = force[0] * n * dt if p["LOAD"] == "ramp" else force[0]
            out[f"r_{n}"] = float(-load - stiffness[0][0] * u[0])
    return out


def mass(value, unknown="UX", point="B"):
    return f"('MASS' '{unknown}' {value!r} {point})".replace("e", "E")


UNIT = {"B": mass(1.0), "C": mass(1.0, "UY", "C")}
# `[[1, 1], [1, 1]]` on UX of B and UY of C, as the stiffness of a skew bar.
SKEW = "K3"
CANCELLED = f"{mass(1e20)} 'ET' {mass(LIGHT)} 'ET' {mass(-1e20)}"
CANCELLED_UNIT = f"{mass(2.0**56)} 'ET' {mass(9.0)} 'ET' {mass(-2.0**56)} 'ET' {mass(-8.0)}"
TWO_LIGHT = f"K3 'ET' {mass(LIGHT)} 'ET' {mass(LIGHT, 'UY', 'C')}"
DAMPED = f"'AMOR' 8. {UNIT['B']}"


def deck(masses, damping, dt, load="step", reaction=False):
    points = "0. 1000." if load == "ramp" else "1. 1."
    lines = [
        "'OPTI' 'DIME' 2 'ELEM' 'SEG2' ;",
        "A = 0. 0. ;", "B = 1. 0. ;", "C = 0. 1. ;",
        "L1 = 'DROI' 1 A B ;", "L2 = 'DROI' 1 A C ;", "L3 = 'DROI' 1 B C ;",
        "M1 = 'MODE' L1 'MECANIQUE' 'ELASTIQUE' 'BARR' ;",
        "M2 = 'MODE' L2 'MECANIQUE' 'ELASTIQUE' 'BARR' ;",
        "M3 = 'MODE' L3 'MECANIQUE' 'ELASTIQUE' 'BARR' ;",
        "K1 = 'RIGI' M1 ('MATE' M1 'YOUN' 400. 'SECT' 1.) ;",
        "K2 = 'RIGI' M2 ('MATE' M2 'YOUN' 100. 'SECT' 1.) ;",
        "K3 = 'RIGI' M3 ('MATE' M3 'YOUN' (2. * (2. ** 0.5)) 'SECT' 1.) ;",
        "CL = ('BLOQ' 'UX' A) 'ET' ('BLOQ' 'UY' A) 'ET' ('BLOQ' 'UY' B) 'ET' ('BLOQ' 'UX' C) ;",
        f"EV = 'EVOL' 'MANU' ('PROG' 0. 1000.) ('PROG' {points}) ;",
        "CH = 'CHAR' 'MECA' ('FORC' 'FX' 400. B) EV ;",
    ]
    if reaction:
        lines.append("CH = CH 'ET' ('CHAR' 'MECA' ('FORC' 'FX' 400. A) EV) ;")
    lines += [
        "TM = 'TABL' ;",
        "TM . 'SOUSTYPE' = 'MOT' 'RAIDEUR_ET_MASSE' ;",
        "TM . 'RAIDEUR' = K1 'ET' K2 'ET' CL ;",
        f"TM . 'MASSE' = {masses} ;",
    ]
    if damping:
        lines.append(f"TM . 'AMORTISSEMENT' = {damping} ;")
    return lines, dt


def modal(value, damping, dt):
    """The same structure on its mode, of shape 1 at B."""
    ratio = damping / (2 * math.sqrt(400.0 * value))
    frequency = math.sqrt(400.0 / value) / (2 * math.pi)
    lines, _ = deck(UNIT["B"], None, dt)
    return lines[:16] + [
        "T1 = 'TABL' ;",
        f"T1 . 'FREQUENCE' = {frequency!r} ;",
        f"T1 . 'MASSE_GENERALISEE' = {value!r} ;".replace("e-", "E-"),
        "T1 . 'DEFORMEE_MODALE' = 'MANU' 'CHPO' B 1 'UX' 1. ;",
        "TM = 'TABL' ;",
        "TM . 'SOUSTYPE' = 'MOT' 'BASE_MODALE' ;",
        "TM . 'MODES' = 'TABL' ;",
        "TM . 'MODES' . 1 = T1 ;",
        f"Z = 'PROG' {ratio!r} ;",
    ], dt


def cases():
    three = [1, 2, 3]
    one = lambda m, c: ([[m]], [[c]], ALONE)
    # Name, (M, C, K), deck, steps kept.
    yield "nd_light_damped", one(LIGHT, 8.0), deck(mass(LIGHT), DAMPED, 0.25), three
    yield "nd_light_damped_cancel", one(LIGHT, 8.0), deck(CANCELLED, DAMPED, 0.25), three
    yield "nd_light_free", one(LIGHT, 0.0), deck(mass(LIGHT), None, 0.25), three
    yield "nd_light_free_cancel", one(LIGHT, 0.0), deck(CANCELLED, None, 0.25), three
    yield "nd_light_long", one(LIGHT, 0.125), deck(mass(LIGHT), f"'AMOR' 0.125 {UNIT['B']}", 0.25), [999, 1000]
    yield "nd_ordinary_damped", one(1.0, 8.0), deck(UNIT["B"], DAMPED, 0.25), three
    yield "nd_ordinary_cancel", one(1.0, 8.0), deck(CANCELLED_UNIT, DAMPED, 0.25), three
    yield "nd_ordinary_small_step", one(1.0, 8.0), deck(UNIT["B"], DAMPED, 2.0**-10), [100, 1000]
    yield "nd_light_modal", one(LIGHT, 8.0), modal(LIGHT, 8.0, 0.25), three
    # The mass at C has no load: B has none at all, and no term in the matrix.
    yield "nd_massless_ramp", one(0.0, 8.0), deck(UNIT["C"], DAMPED, 0.25, "ramp"), three
    yield ("nd_light_and_heavy", ([[LIGHT, 0.0], [0.0, 1.0]], [[9.0, 1.0], [1.0, 1.0]], PAIR),
           deck(f"{mass(LIGHT)} 'ET' {UNIT['C']}", f"K3 'ET' ({DAMPED})", 0.25), three)
    near = [[1.0 + LIGHT, 1.0], [1.0, 1.0 + LIGHT]]
    yield "nd_skew_free", (near, [[0.0] * 2] * 2, PAIR), deck(TWO_LIGHT, None, 0.25), three
    yield ("nd_skew_damped", (near, [[8.0, 0.0], [0.0, 8.0]], PAIR),
           deck(TWO_LIGHT, f"({DAMPED}) 'ET' ('AMOR' 8. {UNIT['C']})", 0.25), three)
    yield ("nd_reaction", one(LIGHT, 8.0),
           deck(f"{mass(LIGHT)} 'ET' {mass(1.0, 'UX', 'A')}", DAMPED, 0.25, reaction=True), three)


UNSTABLE = ["VALEUR", "structure instable, 1 mode(s) croissent trop vite"]


def build():
    files, entries = {}, []

    def add(name, lines, entry):
        head = [f"* gibiane-rust original case {name}. SI units.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        files[f"{name}.dgibi"] = text
        digest = hashlib.sha256(text.encode()).hexdigest()
        entries.append({"id": name, "path": f"{name}.dgibi", "sha256": digest, **entry})

    for name, (m, c, k), (lines, dt), steps in cases():
        force = [400.0] + [0.0] * (len(m) - 1)
        load = "ramp" if name.endswith("ramp") else "step"
        params = {"M": m, "C": c, "K": k, "F": force, "DT": dt, "LOAD": load, "STEPS": steps}
        values = trapezoid(params)
        if name != "nd_reaction":
            values = {k: v for k, v in values.items() if k[0] != "r"}
        damping = "Z " if name.endswith("modal") else ""
        lines = lines + [f"T = 'DYNE' TM CH {max(steps)} {dt!r} {damping};"]
        where = {"u1": ("DEPLACEMENTS", "'UX' B"), "v1": ("VITESSES", "'UX' B"),
                 "u2": ("DEPLACEMENTS", "'UY' C"), "v2": ("VITESSES", "'UY' C")}
        for metric in values:
            kind, step = metric.split("_")
            value = f"R{step}"
            if kind == "r":
                lines += [f"F{step} = 'REAC' CL (T . 'DEPLACEMENTS' . {step}) ;",
                          f"{value} = 'EXTR' F{step} 'FX' A ;"]
            else:
                table, place = where[kind]
                lines.append(f"{value} = 'EXTR' (T . '{table}' . {step}) {place} ;")
            lines.append(f"'MESS' 'GBM {metric} =' ('CHAI' 'FORMAT' '(E23.15)' {value}) ;")
        units = {"u": "m", "v": "m/s", "r": "N"}
        add(name, lines, {
            "kind": "newmark_steps",
            "parameters": {k: {"value": v} for k, v in params.items()},
            "references": {k: {"value": v, "unit": units[k[0]],
                               "formula": "trapezoidal rule from rest, 80 digits",
                               "rtol": 1e-8, "atol": 1e-6 if k[0] == "r" else 1e-8}
                           for k, v in values.items()},
            "expected_markers": [f"GBM {k} =" for k in values] + ["GBM_END"],
        })

    run, singular = ["T = 'DYNE' TM CH 3 0.25 ;"], ["MATRICE SINGULIERE", "masse incomplete"]
    refused = [
        ("neg_nd_loaded_without_mass", deck(mass(0.0), DAMPED, 0.25)[0] + run, singular),
        # A term written as zero is refused even before any load.
        ("neg_nd_written_zero_mass", deck(mass(0.0), DAMPED, 0.25, "ramp")[0] + run, singular),
    ]
    # The programs of the review, but for their last lines.
    for source in ["free-overshoot", "free-damp-lost"]:
        text = (HERE / "original" / f"{source}.dgibi").read_text().splitlines()
        refused.append((f"neg_nd_{source.replace('-', '_')}", text[:-2], UNSTABLE))
    for name, lines, diagnostic in refused:
        add(name, lines, {
            "expected_error": True,
            "error_category": "dyne_input",
            "engine_diagnostic": {"contains": diagnostic, "demonstrates_category": True},
        })
    manifest = {
        "schema_version": 1,
        "corpus_version": "newmark-dyne-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": "The precision 1e-8 to which DYNE balances the forces of a step.",
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "cases": entries,
    }
    files["manifest.json"] = json.dumps(manifest, indent=2) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
