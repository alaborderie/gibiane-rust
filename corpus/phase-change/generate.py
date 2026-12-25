#!/usr/bin/env python3
"""Writes the phase-change inputs and their manifest. References and
tolerances come from the closed forms below, never from an engine run."""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Uniform bar: rho c dT + rho QLAT df = q dt.
RHO, C, QLAT, TF, SOURCE = 1000.0, 2000.0, 2.0e5, 300.0, 1.0e6
T_START, T_END = 290.0, 240.0


def uniform(t):
    """Temperature after heating for `t` seconds from T_START."""
    h = RHO * C * (T_START - TF) + SOURCE * t
    if h <= 0.0:
        return TF + h / (RHO * C)
    return TF + max(h - RHO * QLAT, 0.0) / (RHO * C)


# One-phase Stefan problem, k = rho = c = L = 1, wall at 1, solid at 0.
def stefan_lambda():
    low, high = 0.1, 2.0
    for _ in range(200):
        mid = (low + high) / 2
        if mid * math.exp(mid * mid) * math.erf(mid) > 1 / math.sqrt(math.pi):
            high = mid
        else:
            low = mid
    return mid


def metric(name, expression):
    return [f"{name} = {expression} ;",
            f"'MESS' 'GBM {name.lower()} =' ('CHAI' 'FORMAT' '(E23.15)' {name}) ;"]


def bar(mode="'THERMIQUE' 'PHASE'", material=None, initial=T_START,
        source=SOURCE, times="'PROG' 0. 'PAS' 10. 240."):
    material = material or f"'RHO' {RHO} 'C' {C} 'TPHA' {TF} 'QLAT' {QLAT}"
    return [
        "'OPTI' 'DIME' 1 'ELEM' 'SEG2' ;",
        "P1 = 'POIN' 0. ;",
        "P2 = 'POIN' 1. ;",
        "BAR = 'DROI' 4 P1 P2 ;",
        f"MOD = 'MODE' BAR {mode} ;",
        f"MAT = 'MATE' MOD 'K' 1. {material} ;",
        f"EV = 'EVOL' 'MANU' ('PROG' 0. 1000.) ('PROG' 1. 1.) ;",
        f"TAB = 'TABL' ;",
        "TAB . 'MODELE' = MOD ;",
        "TAB . 'CARACTERISTIQUES' = MAT ;",
        f"TAB . 'CHARGEMENT' = 'CHAR' 'Q' ('SOUR' MOD ({source}) BAR MAT) EV ;",
        "TAB . 'TEMPERATURES' = 'TABL' ;",
        f"TAB . 'TEMPERATURES' . 0 = 'MANU' 'CHPO' BAR 1 'T' {initial} ;",
        f"TAB . 'TEMPS_CALCULES' = {times} ;",
        "PASAPAS TAB ;",
    ]


def history(samples, point="P1"):
    """`T` at the computed step of each sample time."""
    lines = []
    for name, rank in samples:
        lines += metric(name, f"'EXTR' (TAB . 'TEMPERATURES' . {rank}) 'T' {point}")
    return lines


def stefan(n, steps):
    return [
        "'OPTI' 'DIME' 1 'ELEM' 'SEG2' ;",
        "P1 = 'POIN' 0. ;",
        "P2 = 'POIN' 1. ;",
        f"BAR = 'DROI' {n} P1 P2 ;",
        "MOD = 'MODE' BAR 'THERMIQUE' 'PHASE' ;",
        "MAT = 'MATE' MOD 'K' 1. 'RHO' 1. 'C' 1. 'TPHA' 0. 'QLAT' 1. ;",
        "BL = 'BLOQ' 'T' P1 ;",
        "EV = 'EVOL' 'MANU' ('PROG' 0. 1.) ('PROG' 1. 1.) ;",
        "TAB = 'TABL' ;",
        "TAB . 'MODELE' = MOD ;",
        "TAB . 'CARACTERISTIQUES' = MAT ;",
        "TAB . 'BLOCAGES_THERMIQUES' = BL ;",
        "TAB . 'CHARGEMENT' = 'CHAR' 'TIMP' ('DEPI' BL 1.) EV ;",
        "TAB . 'TEMPERATURES' = 'TABL' ;",
        # At TPHA itself the initial fraction would be unknown.
        "TAB . 'TEMPERATURES' . 0 = 'MANU' 'CHPO' BAR 1 'T' -1.E-9 ;",
        f"TAB . 'TEMPS_CALCULES' = 'PROG' 0. 'PAS' {0.25 / steps} 0.25 ;",
        f"TAB . 'TEMPS_SAUVES' = 'PROG' 0.25 ;",
        "PASAPAS TAB ;",
        "XP = 'POIN' 0.25 ;",
        "XQ = 'POIN' BAR 'PROC' XP ;",
    ] + history([("TQ", 1)], "XQ")


def cases():
    exact = "nodally exact for any time step: round-off only"
    ranks = [("T10", 1), ("T20", 2), ("T120", 12), ("T230", 23), ("T240", 24)]
    heat = {n.lower(): (uniform(10.0 * r), exact) for n, r in ranks}
    given = {"RHO": RHO, "C": C, "QLAT": QLAT, "TPHA": TF}
    warm = {**given, "Q": SOURCE, "T_init": T_START}
    cold = {**given, "Q": -SOURCE, "T_init": uniform(T_END)}
    yield "pc_melt", "phase_uniform", warm, bar() + history(ranks), heat, 1e-6
    cool = {n.lower(): (uniform(T_END - 10.0 * r), exact) for n, r in ranks}
    yield ("pc_freeze", "phase_uniform", cold,
           bar(initial=uniform(T_END), source=-SOURCE) + history(ranks), cool, 1e-6)
    for name, params, end in [("pc_cross_melt", warm, uniform(T_END)),
                              ("pc_cross_freeze", cold, T_START)]:
        lines = bar(initial=params["T_init"], source=params["Q"], times="'PROG' 0. 240.")
        yield (name, "phase_uniform", params, lines + history([("TEND", 1)]),
               {"tend": (end, exact)}, 1e-6)
    front = 2 * stefan_lambda() * math.sqrt(0.25)
    quarter = 1 - math.erf(0.25 / (2 * math.sqrt(0.25))) / math.erf(stefan_lambda())
    for n, steps in [(20, 25), (40, 100), (80, 400)]:
        why = "Neumann solution at x=0.25, t=0.25; enthalpy front within one element h: atol h/s"
        yield (f"pc_stefan_n{n}", "phase_stefan", {"x": 0.25, "t": 0.25, "N": n},
               stefan(n, steps), {"tq": (quarter, why)}, (1 / n) / front)


NEGATIVE = [
    ("neg_pc_initial_at_tpha", bar(initial=TF), ["VALEUR", "fraction liquide indeterminee"]),
    ("neg_pc_no_qlat", bar(material=f"'RHO' {RHO} 'C' {C} 'TPHA' {TF}"), ["MODELE", "QLAT absent"]),
    ("neg_pc_negative_qlat",
     bar(material=f"'RHO' {RHO} 'C' {C} 'TPHA' {TF} 'QLAT' -1."), ["VALEUR", "QLAT"]),
    ("neg_pc_without_phase", bar(mode="'THERMIQUE'"), ["MODELE", "TPHA inconnu"]),
    ("neg_pc_convection",
     ["'OPTI' 'DIME' 1 'ELEM' 'SEG2' ;", "P1 = 'POIN' 0. ;",
      "MOD = 'MODE' ('MANU' 'POI1' P1) 'THERMIQUE' 'PHASE' 'CONVECTION' ;"],
     ["NON DISPONIBLE", "PHASE pour CONVECTION"]),
]


def build():
    files, entries = {}, []

    def add(name, lines, entry):
        head = [f"* gibiane-rust original case {name}. SI units."]
        text = "\n".join(head + ["'OPTI' 'ECHO' 0 ;"] + lines) + "\n"
        files[f"{name}.dgibi"] = text
        digest = hashlib.sha256(text.encode()).hexdigest()
        entries.append({"id": name, "path": f"{name}.dgibi", "sha256": digest, **entry})

    for name, kind, params, lines, references, atol in cases():
        add(name, lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"], {
            "kind": kind,
            "parameters": {k: {"value": v} for k, v in params.items()},
            "references": {k: {"value": v, "unit": "K" if "stefan" not in name else "1",
                               "formula": why, "rtol": 0.0, "atol": atol}
                           for k, (v, why) in references.items()},
            "expected_markers": [f"GBM {k} =" for k in references] + ["GBM_END"],
        })
    for name, lines, diagnostic in NEGATIVE:
        add(name, lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"], {
            "expected_error": True,
            "error_category": "phase_change_input",
            "engine_diagnostic": {"contains": diagnostic, "demonstrates_category": True},
        })
    manifest = {
        "schema_version": 1,
        "corpus_version": "phase-change-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": "Fixed before the first run. Uniform source: exact, "
                               "atol 1e-6 K. Stefan: one element of front position.",
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "cases": entries,
    }
    files["manifest.json"] = json.dumps(manifest, indent=2) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
