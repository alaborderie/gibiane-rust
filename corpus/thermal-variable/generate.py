#!/usr/bin/env python3
"""Writes the inputs whose `K` and `RHO` follow the temperature, and their
manifest. References and tolerances come from `closed_forms.py`, never from an
engine run."""
import hashlib
import json
from pathlib import Path

from closed_forms import (A, ATOL, CONSTANT_RHO, K_FALLING, KINDS, LARGE_K, LINE, RHO_FALLING,
                          RHO_TABLES, T_AXIS, ZONES)

HERE = Path(__file__).resolve().parent
UNIFORM = {"C": 2000.0, "TPHA": 300.0, "QLAT": 1.0e5, "TABLE": 0}


def reals(values):
    return "('PROG' " + " ".join(repr(float(v)) for v in values) + ")"


def curve(target, name, x, y):
    return f"{target} = 'EVOL' 'MANU' 'T' {reals(x)} '{name}' {reals(y)} ;"


def table(model, material, extra, initial, support, times):
    return [
        "TAB = 'TABL' ;",
        f"TAB . 'MODELE' = {model} ;",
        f"TAB . 'CARACTERISTIQUES' = {material} ;",
        *extra,
        "TAB . 'TEMPERATURES' = 'TABL' ;",
        f"TAB . 'TEMPERATURES' . 0 = 'MANU' 'CHPO' {support} 1 'T' {initial} ;",
        f"TAB . 'TEMPS_CALCULES' = {times} ;",
        "PASAPAS TAB ;",
    ]


def metric(name, rank, point):
    return [f"{name.upper()} = 'EXTR' (TAB . 'TEMPERATURES' . {rank}) 'T' {point} ;",
            f"'MESS' 'GBM {name} =' ('CHAI' 'FORMAT' '(E23.15)' {name.upper()}) ;"]


def steps(p):
    return f"'PROG' 0. 'PAS' {p['DT']} {p['DT'] * p['STEPS']}"


def source(p):
    """Amplitude in time: 1 until the turn, then -1."""
    turn = p["TURN"] * p["DT"]
    end = 2 * p["DT"] * p["STEPS"]
    if p["TURN"] >= p["STEPS"]:
        return f"EV = 'EVOL' 'MANU' {reals([0, end])} {reals([1, 1])} ;"
    return f"EV = 'EVOL' 'MANU' {reals([0, turn, turn + p['DT'] / 2, end])} {reals([1, 1, -1, -1])} ;"


LINE_1D = ["'OPTI' 'DIME' 1 'ELEM' 'SEG2' ;", "P1 = 'POIN' 0. ;", "P2 = 'POIN' 1. ;"]


def uniform(p, laws=None, mode=None):
    phase = mode or ("'THERMIQUE' 'PHASE'" if p["QLAT"] else "'THERMIQUE'")
    more = f" 'TPHA' {p['TPHA']} 'QLAT' {p['QLAT']}" if p["QLAT"] else ""
    laws = laws or [curve("KT", "K", T_AXIS, K_FALLING),
                    curve("RT", "RHO", T_AXIS, RHO_TABLES[p["TABLE"]])]
    return LINE_1D + [
        "BAR = 'DROI' 4 P1 P2 ;", *laws,
        f"MOD = 'MODE' BAR {phase} ;",
        f"MAT = 'MATE' MOD 'K' KT 'RHO' RT 'C' {p['C']}{more} ;",
        source(p),
        *table("MOD", "MAT", [f"TAB . 'CHARGEMENT' = 'CHAR' 'Q' ('SOUR' MOD ({p['Q']}) BAR MAT) EV ;"],
               p["T_init"], "BAR", steps(p)),
    ] + [line for n in range(1, p["STEPS"] + 1) for line in metric(f"t{n}", n, "P1")]


def zones(p, reversed_=False):
    out = ["'OPTI' 'DIME' 1 'ELEM' 'SEG2' ;",
           "PA = 'POIN' 0. ;", "PM = 'POIN' 1. ;", "PB = 'POIN' 2. ;",
           "L1 = 'DROI' 1 PA PM ;", "L2 = 'DROI' 1 PM PB ;",
           curve("KT", "K", T_AXIS, LARGE_K)]
    for i, (c, rho, tpha, qlat) in enumerate(ZONES, 1):
        density = f"R{i}"
        if i == 2 and p["CONSTANT"]:
            density = CONSTANT_RHO
        else:
            out.append(curve(density, "RHO", T_AXIS, rho))
        out += [f"MOD{i} = 'MODE' L{i} 'THERMIQUE' 'PHASE' ;",
                f"MAT{i} = 'MATE' MOD{i} 'K' KT 'RHO' {density} 'C' {c} 'TPHA' {tpha} 'QLAT' {qlat} ;"]
    order = (2, 1) if reversed_ else (1, 2)
    out += [source(p),
            *table("MOD{} 'ET' MOD{}".format(*order), "MAT{} 'ET' MAT{}".format(*order),
                   [f"TAB . 'CHARGEMENT' = 'CHAR' 'Q' ('MANU' 'CHPO' ('MANU' 'POI1' PM) 1 'Q' {p['Q']}) EV ;"],
                   p["T_init"], "(L1 'ET' L2)", steps(p))]
    return out + [line for n in range(1, p["STEPS"] + 1) for line in metric(f"t{n}", n, "PM")]


def held(p, name="P1", other="P2"):
    return [f"B0 = 'BLOQ' 'T' {name} ;", f"B1 = 'BLOQ' 'T' {other} ;",
            "EV = 'EVOL' 'MANU' ('PROG' 0. 10.) ('PROG' 1. 1.) ;"], [
        "TAB . 'BLOCAGES_THERMIQUES' = B0 'ET' B1 ;",
        f"TAB . 'CHARGEMENT' = 'CHAR' 'TIMP' (('DEPI' B0 {p['T0']}) 'ET' ('DEPI' B1 {p['T1']})) EV ;"]


def quarter(names, support):
    out = []
    for i, x in enumerate([0.25, 0.5, 0.75], 1):
        at = f"{x}" if support == "BAR" else f"{x} 0."
        out += [f"X{i} = {at} ;" if support != "BAR" else f"X{i} = 'POIN' {at} ;",
                f"N{i} = 'POIN' {support} 'PROC' X{i} ;", *metric(f"tq{i}", 1, f"N{i}")]
    return out


def wall(p, kind="SEG2"):
    law = curve("KT", "K", T_AXIS, K_FALLING)
    if kind == "SEG2":
        head = LINE_1D + [f"BAR = 'DROI' {p['N']} P1 P2 ;"]
        support, ends = "BAR", held(p)
    else:
        head = [f"'OPTI' 'DIME' 2 'ELEM' '{kind}' 'MODE' 'PLAN' ;",
                "P1 = 0. 0. ;", "P2 = 1. 0. ;", f"L1 = 'DROI' {p['N']} P1 P2 ;",
                "SUR = L1 'TRAN' 2 (0. 0.2) ;",
                "G2 = 'COTE' 2 SUR ;", "G4 = 'COTE' 4 SUR ;"]
        support, ends = "SUR", held(p, "G4", "G2")
    return head + [law, f"MOD = 'MODE' {support} 'THERMIQUE' ;", "MAT = 'MATE' MOD 'K' KT ;",
                   *ends[0], *table("MOD", "MAT", ends[1], p["T0"], support, "'PROG' 0. 1.")
                   ] + quarter(3, support)


def exchange(p):
    return LINE_1D + [
        f"BAR = 'DROI' {p['N']} P1 P2 ;", curve("KT", "K", T_AXIS, K_FALLING),
        "MOD = 'MODE' BAR 'THERMIQUE' ;", "MAT = 'MATE' MOD 'K' KT ;",
        "END2 = 'MANU' 'POI1' P2 ;",
        "MOC = 'MODE' END2 'THERMIQUE' 'CONVECTION' ;", f"MAC = 'MATE' MOC 'H' {p['H']} ;",
        "BL = 'BLOQ' 'T' P1 ;", "EV = 'EVOL' 'MANU' ('PROG' 0. 10.) ('PROG' 1. 1.) ;",
        *table("MOD 'ET' MOC", "MAT 'ET' MAC", [
            "TAB . 'BLOCAGES_THERMIQUES' = BL ;",
            f"CTE = 'MANU' 'CHPO' END2 1 'T' {p['TE']} 'NATURE' 'DIFFUS' ;",
            f"TAB . 'CHARGEMENT' = ('CHAR' 'TIMP' ('DEPI' BL {p['T0']}) EV) 'ET' ('CHAR' 'TECO' CTE EV) ;",
        ], p["T0"], "BAR", "'PROG' 0. 1."),
    ] + metric("tend", 1, "P2")


def diffusion_laws():
    return [curve("KT", "K", *LINE), curve("RT", "RHO", *LINE)]


def mode(p):
    dt = p["TIME"] / p["STEPS"]
    return LINE_1D + [
        f"BAR = 'DROI' {p['N']} P1 P2 ;", *diffusion_laws(),
        "MOD = 'MODE' BAR 'THERMIQUE' ;", "MAT = 'MATE' MOD 'K' KT 'RHO' RT 'C' 1. ;",
        "BL = 'BLOQ' 'T' (P1 'ET' P2) ;",
        "PHI = 'SIN' (180. * ('COOR' 1 BAR)) ;",
        f"TI = ((((PHI * {2 * A * p['AMP']}) + 1.) ** 0.5) - 1.) / {A} ;",
        "TAB = 'TABL' ;", "TAB . 'MODELE' = MOD ;", "TAB . 'CARACTERISTIQUES' = MAT ;",
        "TAB . 'BLOCAGES_THERMIQUES' = BL ;",
        "EV = 'EVOL' 'MANU' ('PROG' 0. 10.) ('PROG' 1. 1.) ;",
        "TAB . 'CHARGEMENT' = 'CHAR' 'TIMP' ('DEPI' BL 0.) EV ;",
        "TAB . 'TEMPERATURES' = 'TABL' ;",
        "TAB . 'TEMPERATURES' . 0 = 'NOMC' 'T' TI 'NATURE' 'DIFFUS' ;",
        f"TAB . 'TEMPS_CALCULES' = 'PROG' 0. 'PAS' {dt} {p['TIME']} ;",
        f"TAB . 'TEMPS_SAUVES' = 'PROG' {p['TIME']} ;",
        "PASAPAS TAB ;", "XM = 'POIN' 0.5 ;", "NM = 'POIN' BAR 'PROC' XM ;",
    ] + metric("tm", 1, "NM")


def stefan(p):
    return LINE_1D + [
        f"BAR = 'DROI' {p['N']} P1 P2 ;", *diffusion_laws(),
        "MOD = 'MODE' BAR 'THERMIQUE' 'PHASE' ;",
        "MAT = 'MATE' MOD 'K' KT 'RHO' RT 'C' 1. 'TPHA' 0. 'QLAT' 1. ;",
        "BL = 'BLOQ' 'T' P1 ;", "EV = 'EVOL' 'MANU' ('PROG' 0. 10.) ('PROG' 1. 1.) ;",
        *table("MOD", "MAT", [
            "TAB . 'BLOCAGES_THERMIQUES' = BL ;",
            "TAB . 'CHARGEMENT' = 'CHAR' 'TIMP' ('DEPI' BL 1.) EV ;",
            f"TAB . 'TEMPS_SAUVES' = 'PROG' {p['t']} ;",
            # At TPHA itself the initial fraction would be unknown.
        ], "-1.E-9", "BAR", f"'PROG' 0. 'PAS' {p['t'] / p['STEPS']} {p['t']}"),
        f"XP = 'POIN' {p['x']} ;", "XQ = 'POIN' BAR 'PROC' XP ;",
    ] + metric("tq", 1, "XQ")


def cases():
    """`(name, kind, parameters, lines)`."""
    heat = {**UNIFORM, "Q": 1.0e6, "T_init": 280.0, "DT": 10.0, "STEPS": 18, "TURN": 18}
    cool = {**heat, "Q": -1.0e6, "T_init": 330.0}
    for name, p in [
        ("tv_rho_heat", {**heat, "QLAT": 0.0, "STEPS": 9, "TURN": 9}),
        ("tv_rho_cool", {**cool, "QLAT": 0.0, "STEPS": 9, "TURN": 9}),
        ("tv_rho_rising_heat", {**heat, "QLAT": 0.0, "TABLE": 1, "STEPS": 9, "TURN": 9}),
        ("tv_phase_heat", heat),
        ("tv_phase_cool", cool),
        ("tv_phase_rising_heat", {**heat, "TABLE": 1}),
        ("tv_phase_heat_onestep", {**heat, "DT": 180.0, "STEPS": 1, "TURN": 1}),
        ("tv_phase_cool_onestep", {**cool, "DT": 180.0, "STEPS": 1, "TURN": 1}),
        # Up through the transition and back to the first temperature.
        ("tv_phase_cycle", {**heat, "DT": 30.0, "STEPS": 12, "TURN": 6}),
    ]:
        yield name, "tv_uniform", p, uniform(p)
    heat = {"CONSTANT": 0, "Q": 1.0e3, "T_init": 285.0, "DT": 15.0, "STEPS": 14, "TURN": 14}
    for name, p, reversed_ in [
        ("tv_zones_heat", heat, False),
        ("tv_zones_heat_reversed_et", heat, True),
        ("tv_zones_cool", {**heat, "Q": -1.0e3, "T_init": 318.0}, False),
        ("tv_zones_constant_rho", {**heat, "CONSTANT": 1}, False),
        ("tv_zones_cycle_two_steps", {**heat, "DT": 210.0, "STEPS": 2, "TURN": 1}, False),
    ]:
        yield name, "tv_zones", p, zones(p, reversed_)
    for n in (16, 32, 64):
        p = {"T0": 260.0, "T1": 340.0, "N": n}
        yield f"tv_k_wall_n{n}", "tv_wall", p, wall(p)
    p = {"T0": 345.0, "T1": 255.0, "N": 16}
    yield "tv_k_wall_reversed", "tv_wall", p, wall(p)
    p = {"T0": 260.0, "T1": 340.0, "N": 16}
    for kind in ("QUA4", "TRI3"):
        yield f"tv_k_wall_{kind.lower()}", "tv_wall", p, wall(p, kind)
    for name, start, outside in [("heat", 340.0, 260.0), ("cool", 260.0, 345.0)]:
        p = {"T0": start, "TE": outside, "T1": outside, "H": 5.0, "N": 16}
        yield f"tv_k_exchange_{name}", "tv_exchange", p, exchange(p)
    for n, count in [(10, 10), (20, 40), (40, 160)]:
        p = {"AMP": 1.0, "TIME": 0.1, "N": n, "STEPS": count}
        yield f"tv_mode_n{n}", "tv_mode", p, mode(p)
    p = {"AMP": -0.5, "TIME": 0.1, "N": 20, "STEPS": 40}
    yield "tv_mode_cold", "tv_mode", p, mode(p)
    for n, count in [(20, 25), (40, 100), (80, 400)]:
        p = {"x": 0.25, "t": 0.16, "N": n, "STEPS": count}
        yield f"tv_stefan_n{n}", "tv_stefan", p, stefan(p)


def negatives():
    """`(name, lines, diagnostic)`."""
    p = {**UNIFORM, "Q": 1.0e6, "T_init": 280.0, "DT": 100.0, "STEPS": 4, "TURN": 4}
    k, rho = curve("KT", "K", T_AXIS, K_FALLING), curve("RT", "RHO", T_AXIS, RHO_FALLING)
    yield "neg_tv_heated_past_the_table", uniform(p), ["VALEUR", "hors de la table"]
    yield ("neg_tv_starts_outside_the_table", uniform({**p, "T_init": 240.0}),
           ["VALEUR", "hors de la table"])
    yield ("neg_tv_transition_without_density",
           uniform({**p, "TPHA": 360.0}), ["VALEUR", "RHO(T)", "hors de la table"])
    yield ("neg_tv_unsorted_temperatures",
           uniform(p, [curve("KT", "K", [250.0, 310.0, 290.0, 350.0], K_FALLING), rho]),
           ["VALEUR", "strictement croissantes"])
    yield ("neg_tv_negative_density",
           uniform(p, [k, curve("RT", "RHO", T_AXIS, [1.0, 1.0, -1.0, 1.0])]),
           ["VALEUR", "valeurs finies et positives"])
    yield ("neg_tv_curve_of_time",
           uniform(p, [k.replace("'T'", "'TEMP'"), rho]), ["OPERANDE", "parametre K variable"])
    lines = uniform(p, [k, rho, curve("CT", "C", T_AXIS, [2000.0] * 4)])
    yield ("neg_tv_variable_capacity",
           [line.replace("'C' 2000.0", "'C' CT") for line in lines],
           ["NON DISPONIBLE", "parametre C variable"])
    yield ("neg_tv_conductivity_matrix",
           LINE_1D + ["BAR = 'DROI' 4 P1 P2 ;", k, "MOD = 'MODE' BAR 'THERMIQUE' ;",
                      "MAT = 'MATE' MOD 'K' KT ;", "CON = 'COND' MOD MAT ;"],
           ["NON DISPONIBLE", "parametre K variable"])


def build():
    files, entries = {}, []

    def add(name, lines, entry):
        head = [f"* gibiane-rust original case {name}. SI units.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        files[f"{name}.dgibi"] = text
        digest = hashlib.sha256(text.encode()).hexdigest()
        entries.append({"id": name, "path": f"{name}.dgibi", "sha256": digest, **entry})

    for name, kind, params, lines in cases():
        refs, atol = KINDS[kind](params), ATOL[kind](params)
        add(name, lines, {
            "kind": kind,
            "parameters": {k: {"value": v} for k, v in params.items()},
            "references": {k: {"value": v, "unit": u, "formula": why, "rtol": 0.0, "atol": atol}
                           for k, (v, u, why, _) in refs.items()},
            "expected_markers": [f"GBM {k} =" for k in refs] + ["GBM_END"],
        })
    for name, lines, diagnostic in negatives():
        add(name, lines, {
            "expected_error": True,
            "error_category": "variable_property_input",
            "engine_diagnostic": {"contains": diagnostic, "demonstrates_category": True},
        })
    manifest = {
        "schema_version": 1,
        "corpus_version": "thermal-variable-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": "Fixed before the first run, by the formulas of "
                               "closed_forms.py. Uniform temperatures: exact at any step, "
                               "atol 1e-6 K, or 1e-5 K for two zones. Walls: K sampled inside "
                               "elements, for any engine; this one is exact there. Half sine: "
                               "twice the leading errors. Stefan: one element of front position.",
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "cases": entries,
    }
    files["manifest.json"] = json.dumps(manifest, indent=2) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
