#!/usr/bin/env python3
"""Variants of the two PASAPAS failures of `corpus/thermo-mechanical`: balance
of the first static state, and perfect plasticity with free nodes.

Units SI, meshes, material and tolerances of that corpus (rtol 1e-8 for
PRECISION 1e-10), fixed before the first run. References are closed forms or
the return mapping in one dimension; nothing comes from an engine run.

All the elements of a clamped bar share one force, so only the mean of the
temperature and the sum of the plastic strains matter, whatever the mesh.
"""
import hashlib
import importlib.util
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("thermo_cases", HERE.parent / "thermo-mechanical/generate.py")
tm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(tm)
E, A, NU, SECT, SIGY = tm.E, tm.A, tm.NU, tm.SECT, tm.SIGY
LIMIT = SIGY * SECT
CLAMPED, FREE = "CL1 'ET' CL2 'ET' CYZ", "CL1 'ET' CYZ"
HISTORY = [0.0, 50.0, 100.0, 150.0, 50.0, -50.0, -100.0, 0.0, 400.0, -400.0]


def force(value, formula):
    return tm.ref(value, "N", formula, tm.PASA, tm.N_SCALE)


def length(value, formula):
    return tm.ref(value, "m", formula, tm.PASA, tm.U_SCALE)


def curve(values):
    return f"('EVOL' 'MANU' {tm.prog(range(len(values)))} {tm.prog(values)})"


def heated(values, field="('MANU' 'CHPO' LIG 1 'T' 1.)"):
    return f"('CHAR' 'T' {field} {curve(values)})"


def bar(n, plastic=False, extra=""):
    lines = tm.bar_mesh(n, 1.0, extra + (f" 'SIGY' {tm.num(SIGY)}" if plastic else ""))
    if plastic:
        lines[4] = "MOM = 'MODE' LIG 'MECANIQUE' 'ELASTIQUE' 'PLASTIQUE' 'PARFAIT' 'BARR' ;"
    return lines


def analysis(blocks, times, load, *more):
    return tm.table("MOM", "MAM", blocks, times, [f"TAB . 'CHARGEMENT' = {load} ;", *more])


def read(refs, k, value, end="P2", why="1D return mapping"):
    """Force along the bar and reaction at one end, in the state k."""
    field = f"(TAB . 'CONTRAINTES' . {k})"
    refs.update({f"{name}{k}": force(value, why) for name in ("nmin", "nmax", "r")})
    return (tm.out(f"nmin{k}", f"'MINI' ('EXCO' {field} 'EFFX')")
            + tm.out(f"nmax{k}", f"'MAXI' ('EXCO' {field} 'EFFX')")
            + tm.out(f"r{k}", f"'EXTR' (TAB . 'REACTIONS' . {k}) 'FX' {end}"))


# --- first state -------------------------------------------------------------

def first_thermal(n, start, reference, clamped):
    dt, refs = start - reference, {}
    lines = bar(n) + analysis(CLAMPED if clamped else FREE, [1.0], heated([start, start]),
                              f"TAB . 'TALPHA_REFERENCE' = {tm.num(reference)} ;")
    # Both states have the same loading.
    for k in (0, 1):
        lines += read(refs, k, -E * A * dt * SECT if clamped else 0.0, "P1", "E A ALPH (T0-TREF)")
        lines += tm.out(f"u{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) 'UX' P2")
        refs[f"u{k}"] = length(0.0 if clamped else A * dt, "ALPH (T0-TREF) L")
        if clamped:
            refs[f"r{k}"] = force(E * A * dt * SECT, "E A ALPH (T0-TREF), at P1")
    return lines, refs


def first_loads():
    """A force at the free end from the first time on."""
    refs, pull = {}, 2e5
    lines = bar(3) + analysis(FREE, [1.0], f"'CHAR' 'MECA' ('FORC' 'FX' {tm.num(pull)} P2) {curve([1.0, 1.0])}")
    for k in (0, 1):
        lines += read(refs, k, pull, "P1", "applied force")
        lines += tm.out(f"u{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) 'UX' P2")
        refs[f"r{k}"] = force(-pull, "applied force")
        refs[f"u{k}"] = length(pull / (E * SECT), "F L / (E A)")
    return lines, refs


def first_given():
    """The first state is the user's: it stays unbalanced, as given."""
    lines = bar(2) + analysis(FREE, [1.0], heated([20.0, 60.0]), "TAB . 'TALPHA_REFERENCE' = 50. ;",
                              "TAB . 'DEPLACEMENTS' = 'TABL' ;",
                              "TAB . 'DEPLACEMENTS' . 0 = 'MANU' 'CHPO' P2 1 'UX' 1.E-4 ;")
    refs = {"u0": length(1e-4, "given"), "u1": length(A * 10.0, "ALPH (T-TREF) L")}
    for k in (0, 1):
        lines += tm.out(f"u{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) 'UX' P2")
    return lines, refs


def first_dynamic():
    """Dynamics: null displacement, and an acceleration that balances the
    thermal force on the consistent mass, a third of the bar."""
    lines = bar(1, extra=" 'RHO' 7800.") + analysis(
        FREE, [1e-5], heated([20.0, 20.0]), "TAB . 'TALPHA_REFERENCE' = 50. ;", "TAB . 'DYNAMIQUE' = VRAI ;")
    a = -E * SECT * A * 30.0 / (7800.0 * SECT / 3.0)
    lines += tm.out("u0", "'EXTR' (TAB . 'DEPLACEMENTS' . 0) 'UX' P2")
    lines += tm.out("a0", "'EXTR' (TAB . 'ACCELERATIONS' . 0) 'UX' P2")
    return lines, {"u0": length(0.0, "at rest"),
                   "a0": tm.ref(a, "m/s2", "-E A ALPH dT / (RHO A L / 3)", tm.PASA, abs(a))}


# --- perfect plasticity ------------------------------------------------------

def mapping(temperatures, strains=None):
    plastic, out = 0.0, []
    for t, strain in zip(temperatures, strains or [0.0] * 99):
        trial = E * (strain - A * t - plastic)
        stress = math.copysign(min(abs(trial), SIGY), trial)
        plastic += (trial - stress) / E
        out.append(stress * SECT)
    return out


def shape(name, n):
    """Nodal temperatures of mean value one."""
    if name == "uniform":
        return [1.0] * (n + 1)
    if name == "gradient":
        return [2.0 * i / n for i in range(n + 1)]
    return [float(n) if i == n // 2 else 0.0 for i in range(n + 1)]


def plastic(n, name, sub):
    nodal = shape(name, n)
    assert abs(sum((a + b) / 2 for a, b in zip(nodal, nodal[1:])) / n - 1) < 1e-14
    times = [i / sub for i in range(1, sub * (len(HISTORY) - 1) + 1)]
    lines = bar(n, True)
    if name == "uniform":
        field = "('MANU' 'CHPO' LIG 1 'T' 1.)"
    else:
        value = lambda i: f"('MANU' 'CHPO' ('POIN' LIG 'PROC' ({tm.num(i / n)} 0. 0.)) 1 'T' {tm.num(nodal[i])})"
        lines += [f"ZF = {value(0)} ;"] + [f"ZF = ZF 'ET' {value(i)} ;" for i in range(1, n + 1)]
        field = "ZF"
    lines += analysis(CLAMPED, times, heated(HISTORY, field))
    refs = {}
    states = mapping(tm.interp(t, list(range(len(HISTORY))), HISTORY) for t in times)
    for k in range(sub, len(times) + 1, sub):
        lines += read(refs, k, states[k - 1])
    return lines, refs


def stretched(n):
    """Imposed displacement of one end, far beyond yield, back and reversed."""
    lines = bar(n, True) + analysis(CLAMPED, [1.0, 2.0, 3.0],
                                    f"'CHAR' 'DIMP' ('DEPI' CL2 1.) {curve([0.0, 1e-2, 9.5e-3, -1e-2])}")
    refs = {}
    for k, v in ((1, LIMIT), (2, LIMIT - E * SECT * 5e-4), (3, -LIMIT)):
        lines += read(refs, k, v)
    return lines, refs


def pushed_middle(n, share, refused=False):
    """A bar that flows everywhere, then pushed in its middle: one half goes on
    flowing, the other unloads. Beyond twice the limit there is no balance."""
    load = (f"{heated([0.0, 150.0, 150.0])} 'ET' ('CHAR' 'MECA' "
            f"('FORC' 'FX' {tm.num(share * LIMIT)} PM) {curve([0.0, 0.0, 1.0])})")
    lines = bar(n, True) + ["PM = 'POIN' LIG 'PROC' (0.5 0. 0.) ;"] + analysis(CLAMPED, [1.0, 2.0], load)
    if refused:
        return lines
    refs = {}
    lines += read(refs, 2, -LIMIT)
    refs["nmax2"] = force((share - 1.0) * LIMIT, "balance of the middle node")
    return lines, refs


# --- imposed end of a bar that flows --------------------------------------------
# Where every element flows the tangent is singular, and the unbalanced forces
# can be null before the imposed value has moved anything.

def driven(n, temperatures, ends):
    """Uniform temperature and displacement of P2 together, states 0 onwards."""
    times = list(range(1, len(ends)))
    load = f"{heated(temperatures)} 'ET' ('CHAR' 'DIMP' ('DEPI' CL2 1.) {curve(ends)})"
    lines = bar(n, True) + analysis(CLAMPED, times, load, "TAB . 'TALPHA_REFERENCE' = 0. ;")
    refs = {}
    # The length is one: the elongation is the strain.
    for k, (value, end) in enumerate(zip(mapping(temperatures, ends), ends)):
        lines += read(refs, k, value)
        lines += tm.out(f"u{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) 'UX' P2")
        refs[f"u{k}"] = length(end, "imposed")
    return lines, refs


def middle_driven(n, share, refused=False):
    """The middle moved, a force at the free end that reaches the limit."""
    load = (f"{heated([0.0, 150.0, 200.0])} 'ET' ('CHAR' 'MECA' ('FORC' 'FX' {tm.num(share * LIMIT)} P2) "
            f"{curve([0.0, 0.0, 1.0])}) 'ET' ('CHAR' 'DIMP' ('DEPI' CM 1.) {curve([0.0, 0.0, 1e-3])})")
    lines = (bar(n, True) + ["PM = 'POIN' LIG 'PROC' (0.5 0. 0.) ;", "CM = 'BLOQ' 'UX' PM ;"]
             + analysis("CL1 'ET' CM 'ET' CYZ", [1.0, 2.0], load))
    if refused:
        return lines
    # Left half, of length 1/2: strain 2e-3 after a first compression yield.
    left = mapping([0.0, 150.0, 200.0], [0.0, 0.0, 2e-3])[2]
    lines += tm.out("u2", "'EXTR' (TAB . 'DEPLACEMENTS' . 2) 'UX' PM")
    lines += tm.out("nmin2", "'MINI' ('EXCO' (TAB . 'CONTRAINTES' . 2) 'EFFX')")
    lines += tm.out("nmax2", "'MAXI' ('EXCO' (TAB . 'CONTRAINTES' . 2) 'EFFX')")
    lines += tm.out("r2", "'EXTR' (TAB . 'REACTIONS' . 2) 'FX' P1")
    return lines, {"u2": length(1e-3, "imposed"), "nmin2": force(left, "1D return mapping, left half"),
                   "nmax2": force(share * LIMIT, "applied force"), "r2": force(-left, "at P1")}


def pulled(n, share, first=False):
    values = [1.0, 1.0] if first else [0.0, 1.0]
    return bar(n, True) + analysis(
        FREE, [1.0], f"'CHAR' 'MECA' ('FORC' 'FX' {tm.num(share * LIMIT)} P2) {curve(values)}")


def cases():
    yield "r0_free_cold", *first_thermal(3, 20.0, 50.0, False)
    yield "r0_free_hot", *first_thermal(3, 90.0, 50.0, False)
    yield "r0_clamped_cold", *first_thermal(3, 20.0, 50.0, True)
    yield "r0_clamped_hot", *first_thermal(3, 90.0, 50.0, True)
    yield "r0_force", *first_loads()
    yield "r0_given", *first_given()
    yield "r0_dynamic", *first_dynamic()
    for n in (2, 3, 8, 40):
        yield f"pl_uniform_n{n:02}", *plastic(n, "uniform", 1)
    for n in (8, 40):
        yield f"pl_gradient_n{n:02}", *plastic(n, "gradient", 1)
        yield f"pl_spot_n{n:02}", *plastic(n, "spot", 1)
    yield "pl_spot_n08_sub4", *plastic(8, "spot", 4)
    yield "pl_stretched_n04", *stretched(4)
    yield "pl_pushed_n04", *pushed_middle(4, 0.8)
    for n in (1, 2, 4):
        yield f"depi_mixed_n{n:02}", *driven(n, [0.0, 150.0, 200.0], [0.0, 0.0, 1e-3])
    yield "depi_first_step_n02", *driven(2, [150.0] * 4, [0.0, -5e-4, -1e-3, 1e-3])
    yield "depi_cycle_n04", *driven(4, [0.0] * 6, [0.0, 2e-3, 1.5e-3, 2.5e-3, -2e-3, 0.0])
    yield "depi_at_yield_n04", *driven(4, [0.0] * 3, [0.0, SIGY / E, SIGY / E])
    yield "depi_middle_limit_n04", *middle_driven(4, 1.0)


def negatives():
    collapse = ["VALEUR", "pas de convergence"]
    yield "neg_pulled_n02", pulled(2, 1.0 + 1e-6), collapse
    yield "neg_pulled_n08", pulled(8, 1.01), collapse
    yield "neg_pushed_n04", pushed_middle(4, 2.01, True), collapse
    yield "neg_depi_over_limit_n04", middle_driven(4, 1.0 + 1e-6, True), collapse
    yield "neg_r0_collapse", pulled(4, 1.01, True), ["VALEUR", "premier instant"]
    loose = bar(2) + analysis("CYZ", [1.0], f"'CHAR' 'MECA' ('FORC' 'FX' 1. P2) {curve([1.0, 1.0])}")
    yield "neg_r0_mechanism", loose, ["MATRICE SINGULIERE", "premier instant"]


def build():
    files, entries = {}, []

    def add(name, lines, entry):
        head = [f"* gibiane-rust original case {name}. SI units.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        files[f"{name}.dgibi"] = text
        entries.append({"id": name, "path": f"{name}.dgibi",
                        "sha256": hashlib.sha256(text.encode()).hexdigest(), **entry})

    for name, lines, refs in cases():
        add(name, lines, {"kind": "pasapas_statics", "parameters": {"case": {"value": name}},
                          "references": refs,
                          "expected_markers": [f"GBM {k} =" for k in refs] + ["GBM_END"]})
    for name, lines, diagnostic in negatives():
        add(name, lines, {"expected_error": True, "error_category": "no_equilibrium",
                          "engine_diagnostic": {"contains": diagnostic, "demonstrates_category": True}})
    files["manifest.json"] = json.dumps({
        "schema_version": 1,
        "corpus_version": "pasapas-statics-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": "Those of corpus/thermo-mechanical, fixed before the first run.",
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "cases": entries,
    }, indent=1) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
