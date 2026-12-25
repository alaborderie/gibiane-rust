#!/usr/bin/env python3
"""Thermodiffusion (`SORET`) by `RESO`, and Norton's creep (`FLUAGE NORTON`) in
`PASAPAS`.

SI units. References come from closed_forms.py, never from an engine run.
Tolerances, fixed before the first run. SORET: 1e-9 of the scale of the case where
the reference is that of the discrete equations, or where they hold the exact
solution. Elsewhere, for `z = K |grad H| h` over a cell of side `h`: `z^2 / 4` for
linear elements, `z^3 / 10` for quadratic ones, 1e-5 for quadratic elements around
an axis, and 2.5 to 5 percent on an order of convergence. Norton: PRECISION is
1e-10, and what backward Euler integrates exactly (a constant stress, a steady
rate) is asked to 1e-8. Under a held strain the scheme is of first order: its error
on the variable it marches is at most half a step times the variation of its rate,
and that bound, with 10 percent more for the second order, is the tolerance.
"""
import hashlib
import json
from pathlib import Path

import norton_cases
import soret_cases

HERE = Path(__file__).resolve().parent


def cases():
    yield from soret_cases.cases()
    yield from norton_cases.cases()


def negatives():
    yield from soret_cases.negatives()
    yield from norton_cases.negatives()


def build():
    files, entries = {}, []

    def add(name, case, entry):
        head = [f"* gibiane-rust original case {name}.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + case.lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        assert f"{name}.dgibi" not in files, name
        files[f"{name}.dgibi"] = text
        entries.append({"id": name, "path": f"{name}.dgibi",
                        "sha256": hashlib.sha256(text.encode()).hexdigest(), **entry})

    for name, case in cases():
        add(name, case, {"kind": "soret-norton", "parameters": {"case": {"value": name}}, "references": case.refs,
                         "expected_markers": [f"GBM {k} =" for k in case.refs] + ["GBM_END"]})
    for name, case, category, contains in negatives():
        add(name, case, {"expected_error": True, "error_category": category,
                         "engine_diagnostic": {"contains": contains, "demonstrates_category": True}})
    files["manifest.json"] = json.dumps({
        "schema_version": 1, "corpus_version": "soret-norton-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": " ".join(__doc__.split("Tolerances, ")[1].split()),
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done", "cases": entries}, indent=1) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
