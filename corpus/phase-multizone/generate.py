#!/usr/bin/env python3
"""Writes the inputs of two transition temperatures at a shared node and their
manifest. References and tolerances come from `closed_forms.py`, never from an
engine run."""
import hashlib
import json
from pathlib import Path

from closed_forms import references

HERE = Path(__file__).resolve().parent
# Temperature at the start and power at `M`, then `(DT, STEPS)`.
HEATING, COOLING = (-2.0, 8.0), (3.0, -8.0)
STEPPED, ONE_STEP = (1.0, 6), (6.0, 1)


def bar(qlat1, qlat2, initial, power, dt, steps, reversed_=False):
    model = "MOD2 'ET' MOD1" if reversed_ else "MOD1 'ET' MOD2"
    material = "MAT2 'ET' MAT1" if reversed_ else "MAT1 'ET' MAT2"
    return [
        "'OPTI' 'DIME' 1 'ELEM' 'SEG2' ;",
        "PA = 'POIN' 0. ;",
        "PM = 'POIN' 1. ;",
        "PB = 'POIN' 2. ;",
        "L1 = 'DROI' 1 PA PM ;",
        "L2 = 'DROI' 1 PM PB ;",
        "MOD1 = 'MODE' L1 'THERMIQUE' 'PHASE' ;",
        "MOD2 = 'MODE' L2 'THERMIQUE' 'PHASE' ;",
        f"MAT1 = 'MATE' MOD1 'K' 1.E8 'RHO' 2. 'C' 1.5 'TPHA' 0. 'QLAT' {qlat1} ;",
        f"MAT2 = 'MATE' MOD2 'K' 1.E8 'RHO' 4. 'C' 0.5 'TPHA' 1. 'QLAT' {qlat2} ;",
        "EV = 'EVOL' 'MANU' ('PROG' 0. 100.) ('PROG' 1. 1.) ;",
        "TAB = 'TABL' ;",
        f"TAB . 'MODELE' = {model} ;",
        f"TAB . 'CARACTERISTIQUES' = {material} ;",
        f"TAB . 'CHARGEMENT' = 'CHAR' 'Q' ('MANU' 'CHPO' ('MANU' 'POI1' PM) 1 'Q' {power}) EV ;",
        "TAB . 'TEMPERATURES' = 'TABL' ;",
        f"TAB . 'TEMPERATURES' . 0 = 'MANU' 'CHPO' (L1 'ET' L2) 1 'T' {initial} ;",
        f"TAB . 'TEMPS_CALCULES' = 'PROG' 0. 'PAS' {dt} {dt * steps} ;",
        "PASAPAS TAB ;",
    ]


def metrics(steps):
    lines = []
    for n in range(1, steps + 1):
        lines += [f"T{n} = 'EXTR' (TAB . 'TEMPERATURES' . {n}) 'T' PM ;",
                  f"'MESS' 'GBM t{n} =' ('CHAI' 'FORMAT' '(E23.15)' T{n}) ;"]
    return lines


def cases():
    """`(name, qlat1, qlat2, start, schedule, reversed)`."""
    for q1, q2 in [(0, 0), (0, 1), (1, 0), (1, 1)]:
        for way, start in [("heat", HEATING), ("cool", COOLING)]:
            yield f"mz_{q1}{q2}_{way}", 5.0 * q1, 5.0 * q2, start, STEPPED, False
    for way, start in [("heat", HEATING), ("cool", COOLING)]:
        yield f"mz_11_{way}_onestep", 5.0, 5.0, start, ONE_STEP, False
    yield "mz_11_heat_reversed_et", 5.0, 5.0, HEATING, STEPPED, True


def build():
    files, entries = {}, []

    def add(name, lines, entry):
        head = [f"* gibiane-rust original case {name}. SI units.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        files[f"{name}.dgibi"] = text
        digest = hashlib.sha256(text.encode()).hexdigest()
        entries.append({"id": name, "path": f"{name}.dgibi", "sha256": digest, **entry})

    for name, q1, q2, (initial, power), (dt, steps), reversed_ in cases():
        params = {"QLAT1": q1, "QLAT2": q2, "T_init": initial, "P": power, "DT": dt, "STEPS": steps}
        refs = references(params)
        add(name, bar(q1, q2, initial, power, dt, steps, reversed_) + metrics(steps), {
            "kind": "phase_multizone",
            "parameters": {k: {"value": v} for k, v in params.items()},
            "references": {k: {"value": v, "unit": u, "formula": why, "rtol": 0.0, "atol": 1e-6}
                           for k, (v, u, why, _) in refs.items()},
            "expected_markers": [f"GBM {k} =" for k in refs] + ["GBM_END"],
        })
    # The second transition of the shared node, given as initial temperature.
    add("mz_neg_initial_at_second_tpha", bar(5.0, 5.0, 1.0, 8.0, 1.0, 1), {
        "expected_error": True,
        "error_category": "phase_change_input",
        "engine_diagnostic": {"contains": ["VALEUR", "fraction liquide indeterminee"],
                              "demonstrates_category": True},
    })
    manifest = {
        "schema_version": 1,
        "corpus_version": "phase-multizone-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": "Fixed before the first run. The bar is uniform to "
                               "within P/K < 1e-7 K, atol 1e-6 K.",
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "cases": entries,
    }
    files["manifest.json"] = json.dumps(manifest, indent=2) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
