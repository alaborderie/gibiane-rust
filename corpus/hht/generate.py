#!/usr/bin/env python3
"""Writes the HHT inputs and their manifest. No value comes from an engine run.

One bar A-B of length 1 (k = E = 400, consistent mass m = rho/3 on UX of B, m/2
between A and B), A held, dashpot c on B. References solve the scheme for the
acceleration alone, in 80 digits; closed_forms.py solves it again as a system
in (u, v, a) and harness/compare.py requires both to agree within 1e-12."""
import hashlib
import json
import math
from decimal import Decimal, localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
K = 400.0
LIGHT = 2.0**-40
THIRD = -1.0 / 3.0


def loads(p):
    """Forces on B and on the support A at the steps 0..N, as floats. The deck
    gives these very values, linear between two steps."""
    count = max(p["STEPS"]) + 1
    times = [n * p["DT"] for n in range(count)]
    if p["LOAD"] == "none":
        force = [0.0] * count
    elif p["LOAD"] == "step":
        force = [400.0] * count
    else:  # sine
        force = [400.0 * math.sin(8.0 * t) for t in times]
    return times, force, force if p["SUPPORT_LOADED"] else [0.0] * count


def acceleration_form(p):
    """u1 = up + beta h^2 a1, v1 = vp + gamma h a1, then
    m a1 + (1+al)(c v1 + k u1) - al (c v0 + k u0) = (1+al) F1 - al F0."""
    with localcontext() as context:
        context.prec = 80
        m, c, k = (Decimal(p[x]) for x in ("m", "c", "k"))
        al, h = Decimal(p["ALPHA"]), Decimal(p["DT"])
        beta, gamma = (1 - al) ** 2 / 4, Decimal("0.5") - al
        _, f, g = loads(p)
        f, g = [Decimal(x) for x in f], [Decimal(x) for x in g]
        u, v = Decimal(p["u0"]), Decimal(p["v0"])
        a = (f[0] - c * v - k * u) / m
        out = {}
        for n in range(1, max(p["STEPS"]) + 1):
            up = u + h * v + h * h * (Decimal("0.5") - beta) * a
            vp = v + h * (1 - gamma) * a
            known = (1 + al) * (f[n] - c * vp - k * up) - al * (f[n - 1] - c * v - k * u)
            a1 = known / (m + (1 + al) * (gamma * h * c + beta * h * h * k))
            u1, v1 = up + beta * h * h * a1, vp + gamma * h * a1
            r = m / 2 * a1 - k * ((1 + al) * u1 - al * u) - ((1 + al) * g[n] - al * g[n - 1])
            u, v, a = u1, v1, a1
            if n in p["STEPS"]:
                out.update({f"u_{n}": float(u), f"v_{n}": float(v), f"a_{n}": float(a),
                            f"r_{n}": float(r)})
        return out


def number(x):
    return repr(float(x)).replace("e", "E")


def deck(p, scheme):
    times, force, support = loads(p)
    end = max(p["STEPS"]) * p["DT"]
    lines = [
        "'OPTI' 'DIME' 2 'ELEM' 'SEG2' ;",
        "A = 0. 0. ;", "B = 1. 0. ;",
        "L = 'DROI' 1 A B ;",
        "MO = 'MODE' L 'MECANIQUE' 'ELASTIQUE' 'BARR' ;",
        f"MA = 'MATE' MO 'YOUN' 400. 'SECT' 1. 'RHO' {number(3 * p['m'])} ;",
        "CL = ('BLOQ' 'UX' A) 'ET' ('BLOQ' 'UY' L) ;",
        "TAB = 'TABL' ;",
        "TAB . 'MODELE' = MO ;",
        "TAB . 'CARACTERISTIQUES' = MA ;",
        "TAB . 'BLOCAGES_MECANIQUES' = CL ;",
        "TAB . 'DYNAMIQUE' = VRAI ;",
        "TAB . 'PRECISION' = 1.E-10 ;",
    ] + scheme
    if p["c"]:
        lines.append(f"TAB . 'AMORTISSEMENT' = 'AMOR' {number(p['c'])} ('MASS' 'UX' 1. B) ;")
    for key, name in (("u0", "DEPLACEMENTS"), ("v0", "VITESSES")):
        if p[key]:
            lines += [f"TAB . '{name}' = 'TABL' ;",
                      f"TAB . '{name}' . 0 = 'MANU' 'CHPO' B 1 'UX' {number(p[key])} ;"]
    if p["LOAD"] != "none":
        # A constant load needs its two ends only.
        kept = [0, -1] if p["LOAD"] == "step" else range(len(times))
        lines += ["TS = 'PROG' " + " ".join(number(times[i]) for i in kept) + " ;",
                  "FS = 'PROG' " + " ".join(number(force[i] / 400.0) for i in kept) + " ;",
                  "EV = 'EVOL' 'MANU' TS FS ;",
                  "CH = 'CHAR' 'MECA' ('FORC' 'FX' 400. B) EV ;"]
        if p["SUPPORT_LOADED"]:
            lines.append("CH = CH 'ET' ('CHAR' 'MECA' ('FORC' 'FX' 400. A) EV) ;")
        lines.append("TAB . 'CHARGEMENT' = CH ;")
    lines += [f"TAB . 'TEMPS_CALCULES' = 'PROG' 0. 'PAS' {number(p['DT'])} {number(end)} ;",
              "PASAPAS TAB ;"]
    return lines


def alpha_line(alpha):
    return [f"TAB . 'HHT_ALPHA' = {number(alpha)} ;"]


NEWMARK = ["TAB . 'NEWMARK_BETA' = 0.25 ;", "TAB . 'NEWMARK_GAMMA' = 0.5 ;"]


def case(name, alpha, dt, steps, m=1.0, c=0.0, u0=0.0, v0=0.0, load="none", support=False,
         scheme=None):
    p = {"m": m, "c": c, "k": K, "ALPHA": alpha, "DT": dt, "STEPS": steps, "u0": u0, "v0": v0,
         "LOAD": load, "SUPPORT_LOADED": support}
    return name, p, alpha_line(alpha) if scheme is None else scheme


def cases():
    steps = [1, 2, 3, 20]
    dt = 2.0**-5  # omega dt = 0.625
    # alpha = 0 written three ways.
    for name, scheme in (("hht_eq_alpha0", None), ("hht_eq_newmark", NEWMARK), ("hht_eq_default", [])):
        yield case(name, 0.0, dt, steps, c=8.0, u0=1.0, v0=4.0, load="sine", scheme=scheme)
    for tag, alpha in (("a000", 0.0), ("a005", -0.05), ("a010", -0.1), ("a033", THIRD)):
        yield case(f"hht_free_{tag}", alpha, dt, steps, u0=1.0)
    for tag, alpha in (("a010", -0.1), ("a033", THIRD)):
        yield case(f"hht_damped_{tag}", alpha, dt, steps, c=8.0, u0=1.0, v0=4.0)
        yield case(f"hht_sine_{tag}", alpha, dt, steps, c=8.0, load="sine")
        yield case(f"hht_step_{tag}", alpha, dt, steps, c=8.0, load="step")
        yield case(f"hht_react_{tag}", alpha, dt, steps, c=8.0, u0=1.0, load="sine", support=True)
    # omega dt = 1000: the damping of what a step cannot follow.
    for tag, alpha in (("a000", 0.0), ("a010", -0.1), ("a033", THIRD)):
        yield case(f"hht_stiff_{tag}", alpha, 50.0, [1, 10, 11, 20], u0=1.0)
    # Refinement up to t = 1/2.
    for tag, alpha in (("a000", 0.0), ("a010", -0.1)):
        for count in (32, 64, 128, 256):
            yield case(f"hht_ref_{tag}_n{count:03d}", alpha, 0.5 / count, [count], c=8.0, u0=1.0)
    # The light mass of docs/newmark-dyne.md, under a sudden force.
    for tag, alpha in (("a000", 0.0), ("a010", -0.1), ("a033", THIRD)):
        yield case(f"hht_light_{tag}", alpha, 0.25, [1, 2, 3, 20], m=LIGHT, c=8.0, load="step")
    yield case("hht_light_free_a010", -0.1, 0.25, [1, 2, 3, 20], m=LIGHT, load="step")


WHERE = {"u": ("DEPLACEMENTS", "'UX' B", "m"), "v": ("VITESSES", "'UX' B", "m/s"),
         "a": ("ACCELERATIONS", "'UX' B", "m/s2"), "r": ("REACTIONS", "'FX' A", "N")}


def build():
    files, entries = {}, []

    def add(name, lines, entry):
        head = [f"* gibiane-rust original case {name}. SI units.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        files[f"{name}.dgibi"] = text
        digest = hashlib.sha256(text.encode()).hexdigest()
        entries.append({"id": name, "path": f"{name}.dgibi", "sha256": digest, **entry})

    for name, p, scheme in cases():
        values = acceleration_form(p)
        lines = deck(p, scheme)
        for metric, value in values.items():
            kind, step = metric.split("_")
            table, place, _ = WHERE[kind]
            result = f"{kind.upper()}{step}"
            lines += [f"{result} = 'EXTR' (TAB . '{table}' . {step}) {place} ;",
                      f"'MESS' 'GBM {metric} =' ('CHAI' 'FORMAT' '(E23.15)' {result}) ;"]
        add(name, lines, {
            "kind": "hht_steps",
            "parameters": {k: {"value": v} for k, v in p.items()},
            "references": {k: {"value": v, "unit": WHERE[k[0]][2],
                               "formula": "HHT-alpha, Newmark beta=(1-al)^2/4, gamma=1/2-al, 80 digits",
                               "rtol": 1e-8, "atol": 1e-6 if k[0] in "ar" else 1e-8}
                           for k, v in values.items()},
            "expected_markers": [f"GBM {k} =" for k in values] + ["GBM_END"],
        })

    base = case("x", 0.0, 2.0**-5, [3], u0=1.0)[1]
    value = ["VALEUR", "HHT"]
    both = ["OPERANDE", "HHT_ALPHA"]
    for name, scheme, diagnostic in (
        ("neg_hht_positive", alpha_line(0.01), value),
        ("neg_hht_below_third", alpha_line(-0.34), value),
        ("neg_hht_just_below_third", alpha_line(math.nextafter(THIRD, -1.0)), value),
        ("neg_hht_tiny_positive", alpha_line(1e-300), value),
        ("neg_hht_with_beta", alpha_line(-0.1) + NEWMARK[:1], both),
        ("neg_hht_with_gamma", alpha_line(-0.1) + NEWMARK[1:], both),
        ("neg_hht_word", ["TAB . 'HHT_ALPHA' = 'MOT' 'ABC' ;"], ["OPERANDE", "HHT_ALPHA"]),
    ):
        add(name, deck(base, scheme), {
            "expected_error": True,
            "error_category": "hht_input",
            "engine_diagnostic": {"contains": diagnostic, "demonstrates_category": True},
        })
    manifest = {
        "schema_version": 1,
        "corpus_version": "hht-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": (
            "Set before any engine run. Linear structure: one solve balances each step, and the "
            "decks ask PRECISION 1e-10, so 1e-8 leaves two digits for accumulation over at most "
            "256 steps. Accelerations and reactions are of the order of 400, hence atol 1e-6."),
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "cases": entries,
    }
    files["manifest.json"] = json.dumps(manifest, indent=2) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
