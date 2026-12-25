#!/usr/bin/env python3
"""Write the scaling-analytical .dgibi inputs and manifest.json (deterministic).

The three corpus/v1 cases with their constants unchanged and N raised. Script
bodies and closed forms come from corpus/wave4-fields/generate.py, which takes
N as a parameter. See README.md for the tolerance bound.
"""
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(REPO / "harness"))

from analytical import REFERENCES, RTOL  # noqa: E402
from generate_corpus import BASE, NAMES  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "wave4_generate", HERE.parent / "wave4-fields" / "generate.py")
wave4 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(wave4)

SIZES = {"bar": (64, 256, 1024, 4096, 16384),
         "beam": (64, 256, 1024),
         "thermal": (64, 256, 1024, 4096, 16384)}
UNIT_ROUNDOFF = 2.0 ** -53
MESH = {"bar": "LIG", "beam": "LIG", "thermal": "SUR"}


def condition_estimate(kind, n):
    """Order of the condition number of the constrained stiffness.

    Second order operators (bar, conduction) grow as N^2: 16*N^2/pi^2 for
    the clamped-free bar, used for both. The clamped-free Hermite beam grows
    as N^4: 16*(N/1.875)^4, 1.875 being its first root.
    """
    if kind == "beam":
        return 16.0 * (n / 1.875) ** 4
    return 16.0 * n * n / 3.141592653589793 ** 2


def mesh_size(kind, n):
    """(elements, nodes). The strip keeps one QUA4 across, as in v1."""
    return (n, 2 * (n + 1)) if kind == "thermal" else (n, n + 1)


def source(case_id, kind, p):
    text = wave4.source(case_id, kind, p)
    if kind == "thermal":  # wave4 puts two elements across, v1 puts one
        assert text.count("'DROI' 2 P") == 2
        text = text.replace("'DROI' 2 P", "'DROI' 1 P")
    probe = [f"XNEL = 1. '*' ('NBEL' {MESH[kind]}) ;",
             f"XNNO = 1. '*' ('NBNO' {MESH[kind]}) ;",
             *wave4.emit("n_el", "XNEL"), *wave4.emit("n_no", "XNNO")]
    assert all(len(s) <= 72 for s in probe)
    end = "'MESS' 'GBM_END' ;"
    assert text.count(end) == 1
    return text.replace(end, "\n".join(probe + [end]))


def references(kind, p):
    """Return (references, field_references) with the tolerance for N."""
    harness = REFERENCES[kind](p)
    fields = wave4.FIELDS[kind](p)
    bound = UNIT_ROUNDOFF * condition_estimate(kind, p["N"])
    scale = {}  # largest reference magnitude of each unit
    for value, unit, *_ in [*harness.values(), *fields.values()]:
        scale[unit] = max(scale.get(unit, 0.0), abs(value))
    if kind == "bar":
        scale["N"] = abs(p["F"])
    if kind == "thermal":  # zero transverse gradient, scale of the axial one
        scale["K/m"] = abs(p["T1"] - p["T0"]) / p["L"]

    def ref(value, unit, formula, *_):
        return {"value": value, "unit": unit, "formula": formula,
                "rtol": max(RTOL, bound),
                "atol": max(wave4.ATOL[unit], bound * scale[unit])}

    out = {m: ref(*r) for m, r in fields.items()}
    for name, count, what in zip(("n_el", "n_no"), mesh_size(kind, p["N"]),
                                 ("elements", "nodes")):
        out[name] = {"value": float(count), "unit": "1",
                     "formula": f"mesh {what}", "rtol": 0.0, "atol": 0.0}
    return {m: ref(*r) for m, r in harness.items()}, out


def build():
    """Return ({file name: text}, manifest)."""
    files, entries = {}, []
    for kind, sizes in SIZES.items():
        for n in sizes:
            case_id = f"{NAMES[kind]}_n{n:05d}"
            p = {**BASE[kind], "N": n}
            text = source(case_id, kind, p)
            files[f"{case_id}.dgibi"] = text
            refs, fields = references(kind, p)
            elements, nodes = mesh_size(kind, n)
            entries.append({
                "id": case_id, "kind": kind, "path": f"{case_id}.dgibi",
                "sha256": hashlib.sha256(text.encode()).hexdigest(),
                "family": NAMES[kind],
                "mesh": {"elements": elements, "nodes": nodes},
                "parameters": {k: {"value": v, "unit": wave4.UNITS[k]}
                               for k, v in p.items()},
                "references": refs,
                "field_references": fields,
                "expected_markers":
                    [f"GBM {m} =" for m in {**refs, **fields}] + ["GBM_END"],
            })
    manifest = {
        "schema_version": 1,
        "corpus_version": "scaling-analytical-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": (
            "Nodally exact discretisations, so only round-off remains. With "
            "b = 2^-53 * condition estimate(kind, N): rtol = max(1e-6, b), "
            "atol = max(v1 atol of the unit, b * reference scale). Mesh "
            "counts are exact. Fixed before the first run; see README.md."),
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "cases": entries,
    }
    return files, manifest


def main():
    files, manifest = build()
    for name, text in files.items():
        (HERE / name).write_text(text)
    (HERE / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
