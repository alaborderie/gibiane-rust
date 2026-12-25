#!/usr/bin/env python3
"""DEPI against the BLOQ that PASAPAS holds: same object, copies, compositions
and histories that must work, and values no held condition carries, which must
be refused as RESO refuses them.

SI units. References are closed forms, fixed before the first run. The three
older files of this directory are inputs too, and are never rewritten."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLDER = {
    "thermal_same_bloq": "03ddb570483f9d0091704d544568a7cdd404cc5358bc04a8520bc6f4490cc7d8",
    "thermal_other_bloq": "1d66264e41b78c94bb7273beaa7520a66e691d37d65e0bcd818b749744f4dd6b",
    "mechanical_other_bloq": "30700feedaaefeb72e1a60b6c4e10e7458fba88a2ed918d644267c8a59e3f70e",
}
# The engine names an operator by its first four letters.
REFUSED = ["OPERANDE", "PASA", "second membre FLX applique a un noeud sans inconnue LX"]


def prog(values):
    return "('PROG' " + " ".join(f"{v:.6E}" for v in values) + ")"


def curve(*values):
    return f"('EVOL' 'MANU' {prog(range(len(values)))} {prog(values)})"


def load(name, field, *values):
    return f"('CHAR' '{name}' ({field}) {curve(*values)})"


def analysis(steps, settings):
    return (["TAB = 'TABL' ;"] + [f"TAB . {k} = {v} ;" for k, v in settings.items()]
            + [f"TAB . 'TEMPS_CALCULES' = {prog(range(1, steps + 1))} ;", "PASAPAS TAB ;"])


def mechanical(held, loads, steps=1, more=(), **extra):
    """Unit bar, K = 1000 N/m, held at P1; HELD and OTHER are two BLOQ UX P2."""
    return ["'OPTI' 'DIME' 2 'ELEM' 'SEG2' ;", "P1 = 0. 0. ;", "P2 = 1. 0. ;", "LIG = 'DROI' 1 P1 P2 ;",
            "MOM = 'MODE' LIG 'MECANIQUE' 'ELASTIQUE' 'BARR' ;",
            "MAM = 'MATE' MOM 'YOUN' 1000. 'SECT' 1. 'RHO' 3. ;",
            "BASE = ('BLOQ' 'UX' P1) 'ET' ('BLOQ' 'UY' LIG) ;",
            "HELD = 'BLOQ' 'UX' P2 ;", "OTHER = 'BLOQ' 'UX' P2 ;", *more, f"CLA = BASE 'ET' {held} ;",
            *analysis(steps, {"'MODELE'": "MOM", "'CARACTERISTIQUES'": "MAM", "'BLOCAGES_MECANIQUES'": "CLA",
                              "'CHARGEMENT'": loads, **{f"'{k}'": v for k, v in extra.items()}})]


def thermal(held, loads, steps=1, transient=False):
    """Unit bar in two elements, K = 1, ends P1 and P2; HELD and OTHER are two BLOQ T P1."""
    lines = ["'OPTI' 'DIME' 2 'ELEM' 'SEG2' ;", "P1 = 0. 0. ;", "PM = 0.5 0. ;", "P2 = 1. 0. ;",
             "LIG = ('DROI' 1 P1 PM) 'ET' ('DROI' 1 PM P2) ;",
             "MOT = 'MODE' LIG 'THERMIQUE' 'ISOTROPE' 'BARR' ;",
             "MAT = 'MATE' MOT 'K' 1. 'SECT' 1." + (" 'RHO' 1. 'C' 1." if transient else "") + " ;",
             "HELD = 'BLOQ' 'T' P1 ;", "OTHER = 'BLOQ' 'T' P1 ;", "FAR = 'BLOQ' 'T' P2 ;"]
    settings = {"'MODELE'": "MOT", "'CARACTERISTIQUES'": "MAT", "'BLOCAGES_THERMIQUES'": held,
                "'CHARGEMENT'": loads}
    if transient:
        lines += ["INI = 'TABL' ;", "INI . 0 = 'MANU' 'CHPO' LIG 1 'T' 0. ;"]
        settings["'TEMPERATURES'"] = "INI"
    return lines + analysis(steps, settings)


def read(lines, table, unknown, wanted):
    """Values of `wanted`: name, rank, point, reference, formula."""
    refs, unit = {}, "m" if unknown == "UX" else "K"
    for name, rank, point, value, formula in wanted:
        lines = lines + [f"'MESS' 'GBM {name} =' ('CHAI' 'FORMAT' '(E23.15)' "
                         f"('EXTR' (TAB . '{table}' . {rank}) '{unknown}' {point})) ;"]
        refs[name] = {"value": value, "unit": unit, "formula": formula, "rtol": 1e-10,
                      "atol": 1e-15 if unit == "m" else 1e-10}
    return lines, refs


def moved(lines, *wanted):
    return read(lines, "DEPLACEMENTS", "UX", wanted)


def warmed(lines, *wanted):
    return read(lines, "TEMPERATURES", "T", wanted)


def cases():
    ends = "HELD 'ET' FAR"
    yield "m_alias_doubled", *moved(
        mechanical("HELD 'ET' COPY 'ET' HELD", load("DIMP", "'DEPI' COPY 1.E-3", 0, 1), more=["COPY = HELD ;"]),
        ("u", 1, "P2", 1e-3, "imposed value; one object stated twice is one condition"))
    yield "m_sum", *moved(
        mechanical("HELD", f"{load('DIMP', "'DEPI' HELD 1.E-3", 1, 2)} 'ET' {load('DIMP', "'DEPI' HELD 4.E-3", 0, 1)}"),
        ("u0", 0, "P2", 1e-3, "1E-3 * 1 + 4E-3 * 0"), ("u1", 1, "P2", 6e-3, "1E-3 * 2 + 4E-3 * 1"))
    yield "m_foreign_zero", *moved(
        mechanical("HELD", f"{load('DIMP', "'DEPI' HELD 1.E-3", 0, 1)} 'ET' {load('DIMP', "'DEPI' OTHER 5.", 0, 0)}"),
        ("u", 1, "P2", 1e-3, "a null foreign value acts on nothing, and RESO takes it"))
    yield "m_foreign_cancels", *moved(
        mechanical("HELD", f"{load('DIMP', "'DEPI' OTHER 5.", 0, 1)} 'ET' {load('DIMP', "'DEPI' OTHER -5.", 0, 1)}"),
        ("u", 1, "P2", 0.0, "foreign values of null sum act on nothing, and RESO takes them"))
    yield "m_dynamic", *moved(
        mechanical("HELD", load("DIMP", "'DEPI' HELD 1.E-3", 0, 1, 3), 2, DYNAMIQUE="VRAI"),
        ("u1", 1, "P2", 1e-3, "imposed value"), ("u2", 2, "P2", 3e-3, "imposed value"))
    yield "t_composed", *warmed(
        thermal(ends, load("TIMP", "('DEPI' HELD 100.) 'ET' ('DEPI' FAR 20.)", 1, 1)),
        ("t1", 1, "P1", 100.0, "imposed value"), ("t2", 1, "P2", 20.0, "imposed value"),
        ("tm", 1, "PM", 60.0, "mean of the ends"))
    # Backward Euler, consistent capacity, h = 1/2, dt = 1:
    # (2h/3 + 2/h) Tm = 2/h * 100 - 2 h/6 * 100
    yield "t_transient", *warmed(
        thermal(ends, load("TIMP", f"'DEPI' ({ends}) 100.", 1, 1), transient=True),
        ("t1", 1, "P1", 100.0, "imposed value"),
        ("tm", 1, "PM", (400.0 - 100.0 / 6) / (1 / 3 + 4), "one step of backward Euler by hand"))


def negatives():
    m, t = "'DEPI' OTHER 1.E-3", "'DEPI' OTHER 100."
    ends = "HELD 'ET' FAR"
    yield "neg_m_partly_held", mechanical("HELD", load("DIMP", "'DEPI' (HELD 'ET' OTHER) 1.E-3", 0, 1))
    yield "neg_m_first_time_only", mechanical("HELD", load("DIMP", m, 1, 0))
    yield "neg_m_late", mechanical("HELD", load("DIMP", m, 0, 0, 1), 2)
    yield "neg_m_hidden_by_valid", mechanical(
        "HELD", f"{load('DIMP', "'DEPI' HELD 1.E-3", 0, 1)} 'ET' {load('MECA', m, 0, 1)}")
    yield "neg_m_dynamic", mechanical("HELD", load("DIMP", m, 0, 1), DYNAMIQUE="VRAI")
    yield "neg_m_dynamic_first_time_only", mechanical("HELD", load("DIMP", m, 1, 0), DYNAMIQUE="VRAI")
    yield "neg_m_nothing_held", mechanical("BASE", load("DIMP", m, 0, 1))
    yield "neg_t_partly_held", thermal(ends, load("TIMP", "'DEPI' (HELD 'ET' OTHER) 100.", 0, 1))
    yield "neg_t_first_time_only", thermal(ends, load("TIMP", t, 1, 0))
    yield "neg_t_late", thermal(ends, load("TIMP", t, 0, 0, 1), 2)
    yield "neg_t_transient", thermal(ends, load("TIMP", t, 0, 1), transient=True)
    yield "neg_t_transient_first_time_only", thermal(ends, load("TIMP", t, 1, 0), transient=True)


def build():
    files, entries = {}, []

    def positive(name, refs):
        return {"kind": "depi_support", "parameters": {"case": {"value": name}}, "references": refs,
                "expected_markers": [f"GBM {k} =" for k in refs] + ["GBM_END"]}

    refused = {"expected_error": True, "error_category": "unheld_imposed_value",
               "engine_diagnostic": {"contains": REFUSED, "demonstrates_category": True}}

    def add(name, digest, entry):
        entries.append({"id": name, "path": f"{name}.dgibi", "sha256": digest, **entry})

    def write(name, lines, entry):
        head = [f"* gibiane-rust original case {name}. SI units.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        files[f"{name}.dgibi"] = text
        add(name, hashlib.sha256(text.encode()).hexdigest(), entry)

    for name, digest in OLDER.items():
        add(name, digest, refused if "other" in name else positive(name, witness()))
    for name, lines, refs in cases():
        write(name, lines, positive(name, refs))
    for name, lines in negatives():
        write(name, lines, refused)
    files["manifest.json"] = json.dumps({
        "schema_version": 1,
        "corpus_version": "depi-support-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": "Linear systems of a few unknowns: rounding only. Fixed before the first run.",
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "cases": entries,
    }, indent=1) + "\n"
    return files


def witness():
    _, refs = warmed([], ("t_p1", 1, "P1", 100.0, "imposed value"), ("t_pm", 1, "PM", 50.0, "mean of the ends"))
    return refs


def references():
    return {"thermal_same_bloq": witness(), **{name: refs for name, _, refs in cases()}}


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
