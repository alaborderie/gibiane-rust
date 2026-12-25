#!/usr/bin/env python3
"""Writes the coupled HHT inputs and their manifest. No value comes from an engine.

Chain of bars A-B-C-D along x, A held: consistent mass and stiffness couple the
three free UX. Damping is 'AMOR' cm MASS ck RIGI plus a dashpot on D. Loads on
A, B and D are piecewise linear in time, taken at the two ends of each step.
The references here solve each step for the acceleration alone, in 60 digits;
closed_forms.py solves it again as one system in (u, v, a, r)."""
import hashlib
import json
from decimal import Decimal, localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
NODES = "ABCD"
X = [0.0, 1.0, 1.5, 3.0]
YOUNG, SECT, RHO = 600.0, 1.0, 6.0
CM, CK, DASH = 0.5, 2.0**-8, 8.0
THIRD = -1.0 / 3.0
U0 = {"B": 0.25, "C": -0.125, "D": 0.5}
V0 = {"B": 2.0, "C": 1.0, "D": -3.0}

# Steps in 1/64 s, repeated: ratios up to 4, both ways.
PATTERN = [2, 2, 4, 1, 1, 3, 2, 4, 1, 2]
GRID = [0.0]
for width in PATTERN * 2:
    GRID.append(GRID[-1] + width / 64)

# (node, amplitude in N, [(time, factor)]). 11/128 falls inside the step from
# 1/16 to 1/8, 13/64 and 22/64 on computed times, 37/128 inside a step.
FORCED = [
    ["B", 300.0, [[0.0, 0.0], [11 / 128, 1.0], [13 / 64, -0.5], [1.0, 0.25]]],
    ["D", -150.0, [[0.0, 0.5], [37 / 128, 1.5], [22 / 64, 0.5], [1.0, -1.0]]],
    ["A", 100.0, [[0.0, 1.0], [13 / 64, -1.0], [1.0, 0.5]]],
]
# One straight ramp: no break anywhere, for the refinement study.
RAMP = [["B", 300.0, [[0.0, 0.0], [1.0, 1.0]]], ["D", -150.0, [[0.0, 1.0], [1.0, 0.0]]],
        ["A", 100.0, [[0.0, 0.0], [1.0, 1.0]]]]
STUDY_END, STUDY_PAIRS = 0.75, [32, 64, 128, 256]
STUDY_ALPHAS = [("a000", 0.0), ("a033", THIRD)]


def study_grid(kind, pairs):
    """2 `pairs` steps up to 3/4: all equal, or alternately h and 2 h."""
    widths = [1.5, 1.5] if kind == "uni" else [1.0, 2.0]
    h = STUDY_END / (3 * pairs)
    times = [0.0]
    for n in range(2 * pairs):
        times.append(times[-1] + widths[n % 2] * h)
    return times


def computed_times(p):
    """The instants PASAPAS computes, and the rank of each saved one."""
    saved = p["SAVE"]
    every = sorted(p["CALC"] + (saved or []))
    grid = [0.0]
    for t in every:
        if t > 0.0 and abs(t - grid[-1]) > 1e-9 * max(abs(t), abs(grid[-1])):
            grid.append(t)
    ranks = {0: 0}
    for n, t in enumerate(grid[1:], 1):
        if saved is None or any(abs(s - t) <= 1e-9 * max(abs(s), abs(t)) for s in saved):
            ranks[len(ranks)] = n
    return grid, ranks


def factor(points, t):
    if t <= points[0][0]:
        return Decimal(points[0][1])
    for (t0, f0), (t1, f1) in zip(points, points[1:]):
        if t <= t1:
            share = (Decimal(t) - Decimal(t0)) / (Decimal(t1) - Decimal(t0))
            return Decimal(f0) + share * (Decimal(f1) - Decimal(f0))
    return Decimal(points[-1][1])


def force(p, t):
    out = [Decimal(0)] * 4
    for node, amplitude, points in p["LOADS"]:
        out[NODES.index(node)] += Decimal(amplitude) * factor(points, t)
    return out


def matrices(p):
    m = [[Decimal(0)] * 4 for _ in range(4)]
    k = [[Decimal(0)] * 4 for _ in range(4)]
    for e in range(3):
        length = Decimal(X[e + 1]) - Decimal(X[e])
        for i in range(2):
            for j in range(2):
                m[e + i][e + j] += Decimal(RHO) * Decimal(SECT) * length * (2 if i == j else 1) / 6
                k[e + i][e + j] += Decimal(YOUNG) * Decimal(SECT) / length * (1 if i == j else -1)
    c = [[Decimal(p["CM"]) * m[i][j] + Decimal(p["CK"]) * k[i][j] for j in range(4)] for i in range(4)]
    c[3][3] += Decimal(p["DASH"])
    return m, c, k


def dot(row, x):
    return sum(a * b for a, b in zip(row, x))


def solve(rows):
    """Gaussian elimination of an augmented system with a positive diagonal."""
    size = len(rows)
    for i in range(size):
        for r in range(i + 1, size):
            share = rows[r][i] / rows[i][i]
            rows[r] = [a - share * b for a, b in zip(rows[r], rows[i])]
    x = [Decimal(0)] * size
    for i in reversed(range(size)):
        x[i] = (rows[i][size] - dot(rows[i][i + 1:size], x[i + 1:])) / rows[i][i]
    return x


def history(p):
    """(u, v, a) on the four UX and the reaction of A, at each computed time."""
    with localcontext() as context:
        context.prec = 60
        grid, _ = computed_times(p)
        m, c, k = matrices(p)
        al = Decimal(p["ALPHA"])
        beta, gamma = (1 - al) ** 2 / 4, Decimal("0.5") - al
        free = range(1, 4)
        u = [Decimal(p["U0"].get(n, 0.0)) for n in NODES]
        v = [Decimal(p["V0"].get(n, 0.0)) for n in NODES]
        f = force(p, 0.0)
        rest = [f[i] - dot(c[i], v) - dot(k[i], u) for i in range(4)]
        a = [Decimal(0)] + solve([[m[i][j] for j in free] + [rest[i]] for i in free])
        states = [(u, v, a, dot(m[0], a) - rest[0])]
        for t0, t1 in zip(grid, grid[1:]):
            h = Decimal(t1) - Decimal(t0)
            f1 = force(p, t1)
            up = [u[i] + h * v[i] + h * h * (Decimal("0.5") - beta) * a[i] for i in range(4)]
            vp = [v[i] + h * (1 - gamma) * a[i] for i in range(4)]
            known = [(1 + al) * (f1[i] - dot(c[i], vp) - dot(k[i], up))
                     - al * (f[i] - dot(c[i], v) - dot(k[i], u)) for i in range(4)]
            a1 = [Decimal(0)] + solve(
                [[m[i][j] + (1 + al) * (gamma * h * c[i][j] + beta * h * h * k[i][j]) for j in free]
                 + [known[i]] for i in free])
            u1 = [up[i] + beta * h * h * a1[i] for i in range(4)]
            v1 = [vp[i] + gamma * h * a1[i] for i in range(4)]
            # The balance of the held node gives the reaction.
            r = (dot(m[0], a1) + (1 + al) * (dot(c[0], v1) + dot(k[0], u1) - f1[0])
                 - al * (dot(c[0], v) + dot(k[0], u) - f[0]))
            u, v, a, f = u1, v1, a1, f1
            states.append((u, v, a, r))
        return states


def metrics(p):
    states = history(p)
    grid, ranks = computed_times(p)
    out = {}
    for rank in p["OUT"]:
        u, v, a, r = states[ranks[rank]]
        for i, node in enumerate(NODES[1:], 1):
            out.update({f"u{node.lower()}_{rank}": float(u[i]), f"v{node.lower()}_{rank}": float(v[i]),
                        f"a{node.lower()}_{rank}": float(a[i])})
        out[f"r_{rank}"] = float(r)
        if p["SAVE"] is not None:
            out[f"t_{rank}"] = grid[ranks[rank]]
    return out


def number(x):
    return repr(float(x)).replace("e", "E")


def prog(name, values):
    """A LISTREEL, a few values per line."""
    lines = [f"{name} = 'PROG'"]
    lines += [" " + " ".join(number(v) for v in values[i:i + 8]) for i in range(0, len(values), 8)]
    lines[-1] += " ;"
    return lines


def field(values):
    parts = [f"('MANU' 'CHPO' {n} 1 'UX' {number(x)})" for n, x in values.items()]
    return " 'ET'\n  ".join(parts)


def deck(p, scheme):
    lines = [
        "'OPTI' 'DIME' 2 'ELEM' 'SEG2' ;",
        *[f"{n} = {number(x)} 0. ;" for n, x in zip(NODES, X)],
        "L = ('DROI' 1 A B) 'ET' ('DROI' 1 B C) 'ET' ('DROI' 1 C D) ;",
        "MO = 'MODE' L 'MECANIQUE' 'ELASTIQUE' 'BARR' ;",
        f"MA = 'MATE' MO 'YOUN' {number(YOUNG)} 'SECT' {number(SECT)} 'RHO' {number(RHO)} ;",
        "CL = ('BLOQ' 'UX' A) 'ET' ('BLOQ' 'UY' L) ;",
        "TAB = 'TABL' ;",
        "TAB . 'MODELE' = MO ;",
        "TAB . 'CARACTERISTIQUES' = MA ;",
        "TAB . 'BLOCAGES_MECANIQUES' = CL ;",
        "TAB . 'DYNAMIQUE' = VRAI ;",
        "TAB . 'PRECISION' = 1.E-10 ;",
    ] + scheme
    if p["CM"] or p["CK"] or p["DASH"]:
        lines += ["MM = 'MASS' MO MA ;", "RR = 'RIGI' MO MA ;",
                  f"TAB . 'AMORTISSEMENT' = 'AMOR' {number(p['CM'])} MM {number(p['CK'])} RR",
                  f"  {number(p['DASH'])} ('MASS' 'UX' 1. D) ;"]
    for values, key in ((p["U0"], "DEPLACEMENTS"), (p["V0"], "VITESSES")):
        if values:
            lines += [f"TAB . '{key}' = 'TABL' ;", f"TAB . '{key}' . 0 = {field(values)} ;"]
    for i, (node, amplitude, points) in enumerate(p["LOADS"]):
        lines += prog(f"T{i}", [t for t, _ in points]) + prog(f"F{i}", [f for _, f in points])
        load = f"('CHAR' 'MECA' ('FORC' 'FX' {number(amplitude)} {node}) ('EVOL' 'MANU' T{i} F{i}))"
        lines.append(f"CH = {load} ;" if i == 0 else f"CH = CH 'ET' {load} ;")
    if p["LOADS"]:
        lines.append("TAB . 'CHARGEMENT' = CH ;")
    lines += prog("TC", p["CALC"]) + ["TAB . 'TEMPS_CALCULES' = TC ;"]
    if p["SAVE"] is not None:
        lines += prog("TS", p["SAVE"]) + ["TAB . 'TEMPS_SAUVES' = TS ;"]
    lines.append("PASAPAS TAB ;")
    return lines


def alpha_line(alpha):
    return [f"TAB . 'HHT_ALPHA' = {number(alpha)} ;"]


NEWMARK = ["TAB . 'NEWMARK_BETA' = 0.25 ;", "TAB . 'NEWMARK_GAMMA' = 0.5 ;"]


def case(name, alpha, out, calc=GRID, save=None, loads=FORCED, damped=True, u0=U0, v0=V0,
         scheme=None):
    p = {"ALPHA": alpha, "CALC": calc, "SAVE": save, "LOADS": loads, "OUT": out,
         "CM": CM if damped else 0.0, "CK": CK if damped else 0.0, "DASH": DASH if damped else 0.0,
         "U0": u0, "V0": v0}
    return name, p, alpha_line(alpha) if scheme is None else scheme


OUT = [0, 1, 2, 3, 6, 7, 8, 9, 10, 14, 20]


def cases():
    # alpha = 0 written three ways, uneven steps.
    for name, scheme in (("hc_eq_alpha0", None), ("hc_eq_newmark", NEWMARK), ("hc_eq_default", [])):
        yield case(name, 0.0, OUT, scheme=scheme)
    for tag, alpha in (("a005", -0.05), ("a010", -0.1), ("a033", THIRD)):
        yield case(f"hc_forced_{tag}", alpha, OUT)
    yield case("hc_free_a010", -0.1, OUT, loads=[], damped=False)
    # Saved times: on computed ones, off them and outside the range, a hair away
    # (merged) and a sliver away (a step of 2^-24 s).
    on = [4 / 64, 13 / 64, 22 / 64]
    yield case("hc_save_subset", -0.1, [0, 1, 2, 3], save=on)
    yield case("hc_save_off", -0.1, [0, 1, 2, 3], save=[-1 / 64, 6 / 64, 22 / 64, 46 / 64])
    yield case("hc_save_merged", -0.1, [1], save=[22 / 64 + 2.0**-36])
    yield case("hc_save_sliver", -0.1, [1, 2], save=[22 / 64 + 2.0**-24, 32 / 64])
    # Refinement: equal steps against alternating h, 2 h.
    for tag, alpha in STUDY_ALPHAS:
        for kind in ("uni", "alt"):
            for pairs in STUDY_PAIRS:
                grid = study_grid(kind, pairs)
                last = 2 * pairs
                yield case(f"hc_ref_{kind}_{tag}_p{pairs:03d}", alpha, [last - 1, last],
                           calc=grid, loads=RAMP)


def build():
    files, entries = {}, []

    def add(name, lines, entry):
        head = [f"* gibiane-rust original case {name}. SI units.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        files[f"{name}.dgibi"] = text
        digest = hashlib.sha256(text.encode()).hexdigest()
        entries.append({"id": name, "path": f"{name}.dgibi", "sha256": digest, **entry})

    tables = {"u": ("DEPLACEMENTS", "m", 1e-8), "v": ("VITESSES", "m/s", 1e-8),
              "a": ("ACCELERATIONS", "m/s2", 1e-6), "r": ("REACTIONS", "N", 1e-6),
              "t": ("TEMPS", "s", 0.0)}
    for name, p, scheme in cases():
        values = metrics(p)
        lines = deck(p, scheme)
        for metric in values:
            head, rank = metric.split("_")
            table = tables[head[0]][0]
            result = f"X{metric.replace('_', '')}".upper()
            if head == "t":
                lines.append(f"{result} = TAB . 'TEMPS' . {rank} ;")
            else:
                place = "'FX' A" if head == "r" else f"'UX' {head[1].upper()}"
                lines.append(f"{result} = 'EXTR' (TAB . '{table}' . {rank}) {place} ;")
            lines.append(f"'MESS' 'GBM {metric} =' ('CHAI' 'FORMAT' '(E23.15)' {result}) ;")
        add(name, lines, {
            "kind": "hht_coupled",
            "parameters": {k: {"value": v} for k, v in p.items()},
            "references": {k: {"value": v, "unit": tables[k[0]][1],
                               "formula": "HHT-alpha step by step, 60 digits",
                               "rtol": 1e-8 if k[0] != "t" else 1e-14, "atol": tables[k[0]][2]}
                           for k, v in values.items()},
            "expected_markers": [f"GBM {k} =" for k in values] + ["GBM_END"],
        })

    for name, changes, scheme, diagnostic in (
        ("neg_hc_times_repeated", {"CALC": [0.0, 1 / 64, 1 / 64]}, None, ["VALEUR", "TEMPS_CALCULES"]),
        ("neg_hc_times_backwards", {"CALC": [0.0, 1 / 32, 1 / 64]}, None, ["VALEUR", "TEMPS_CALCULES"]),
        ("neg_hc_no_time", {"CALC": [0.0], "SAVE": [-1.0]}, None, ["VALEUR", "TEMPS_CALCULES"]),
        ("neg_hc_alpha_positive", {}, alpha_line(0.01), ["VALEUR", "HHT"]),
    ):
        _, p, own = case("x", -0.1, [1])
        p.update(changes)
        add(name, deck(p, scheme or own), {
            "expected_error": True,
            "error_category": "hht_coupled_input",
            "engine_diagnostic": {"contains": diagnostic, "demonstrates_category": True},
        })
    manifest = {
        "schema_version": 1,
        "corpus_version": "hht-coupled-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": (
            "Set before any engine run. Linear structure, one solve balances each step, PRECISION "
            "1e-10 of forces of a few 1e3 N leaves at most about 4e-7 N, so atol 1e-6 on accelerations "
            "(masses of order 1 kg or more) and reactions, 1e-8 on displacements and velocities, rtol "
            "1e-8 for accumulation over at most 512 steps. Saved times are copied values: 1e-14."),
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "cases": entries,
    }
    files["manifest.json"] = json.dumps(manifest, indent=1) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
