#!/usr/bin/env python3
"""Linear viscoelasticity (`FLUAGE MAXWELL`, `FLUAGE KELVIN`) in PASAPAS.

Units SI. References come from closed_forms.py, never from an engine run.
Tolerances, fixed before the first run: PRECISION is 1e-10, so the histories the
recurrence integrates exactly are asked to 1e-8 of their value plus 1e-8 of the
scale of the case. The recurrence is only second order in the time step where
the quantity it assumes linear is not (Maxwell creep, Kelvin relaxation): with
steps of a hundredth of the time of the law, those are asked to 1e-4.
"""
import hashlib
import json
import math
from pathlib import Path

import closed_forms as cf

HERE = Path(__file__).resolve().parent
RTOL, SECOND_ORDER = 1e-8, 1e-4
NU = 0.3
# Instantaneous modulus 1000, long-term 400, one branch.
E0, ONE = 400.0, [(600.0, 2.0)]
# The four compulsory branches of `FLUAGE MAXWELL`.
FOUR = [(250.0, 0.1), (200.0, 1.0), (100.0, 10.0), (50.0, 100.0)]
# Kelvin: the spring, one cell (standard linear solid), three cells.
Y, CELL = 1000.0, [(1500.0, 2.0)]
CELLS = [(4000.0, 0.2), (2000.0, 2.0), (1000.0, 20.0)]
EPS, SIG = 1e-3, 1.0


def num(x):
    s = repr(float(x))
    return (s.replace("e", ".e") if "e" in s and "." not in s else s).upper()


def prog(values):
    return "('PROG' " + " ".join(num(v) for v in values) + ")"


def maxwell(relaxed, branches, young=None):
    young = relaxed + sum(e for e, _ in branches) if young is None else young
    words = f"'YOUN' {num(young)} 'NU' {NU} 'EM0' {num(relaxed)}"
    return words + "".join(f" 'EM{i}' {num(e)} 'TR{i}' {num(t)}" for i, (e, t) in enumerate(branches, 1))


def kelvin(young, cells):
    words = f"'YOUN' {num(young)} 'NU' {NU}"
    return words + "".join(f" 'YF{i}' {num(e)} 'TF{i}' {num(t)}" for i, (e, t) in enumerate(cells, 1))


class Case:
    """A unit bar, square, ring or cube, pulled along one axis on the face
    `FACE`, its opposite faces held, the other sides free."""

    AXIS = {"BARR": "X", "PLANCONT": "X", "PLANDEFO": "X", "AXIS": "Z", "TRID": "X"}

    def __init__(self, space, law, material):
        self.space, self.refs = space, {}
        model = f"'MECANIQUE' 'ELASTIQUE' 'ISOTROPE' 'FLUAGE' '{law}'"
        if space == "BARR":
            self.lines = [
                "'OPTI' 'DIME' 3 'ELEM' 'SEG2' ;",
                "A = 0. 0. 0. ; B = 1. 0. 0. ;",
                "V = 'DROI' 1 A B ;",
                f"MO = 'MODE' V {model} 'BARR' ;",
                f"MA = 'MATE' MO {material} 'SECT' 1. ;",
                "CL = ('BLOQ' 'UX' A) 'ET' ('BLOQ' 'UY' V) 'ET' ('BLOQ' 'UZ' V) ;",
                "FACE = B ; TIP = B ;",
            ]
        elif space == "TRID":
            self.lines = [
                "'OPTI' 'DIME' 3 'ELEM' 'CUB8' ;",
                "A = 0. 0. 0. ; B = 1. 0. 0. ;",
                "L = 'DROI' 1 A B ;",
                "V = (L 'TRAN' 1 (0. 1. 0.)) 'VOLU' 'TRAN' 1 (0. 0. 1.) ;",
                "H0 = 'POIN' V 'PLAN' A (0. 1. 0.) (0. 0. 1.) 1.E-6 ;",
                "HY = 'POIN' V 'PLAN' A B (0. 0. 1.) 1.E-6 ;",
                "HZ = 'POIN' V 'PLAN' A B (0. 1. 0.) 1.E-6 ;",
                "HX = 'POIN' V 'PLAN' B (1. 1. 0.) (1. 0. 1.) 1.E-6 ;",
                f"MO = 'MODE' V {model} ;",
                f"MA = 'MATE' MO {material} ;",
                "CL = ('BLOQ' 'UX' H0) 'ET' ('BLOQ' 'UY' HY) 'ET' ('BLOQ' 'UZ' HZ) ;",
                "FACE = ('ENVE' V) 'ELEM' 'APPUYE' 'STRICTEMENT' HX ; TIP = 'POIN' HX 'PROC' B ;",
            ]
        else:
            mode = {"PLANCONT": "'PLAN' 'CONT'", "PLANDEFO": "'PLAN' 'DEFO'", "AXIS": "'AXIS'"}[space]
            free = self.AXIS[space] == "Z"
            self.lines = [
                f"'OPTI' 'DIME' 2 'ELEM' 'QUA4' 'MODE' {mode} ;",
                "A = 0. 0. ; B = 1. 0. ;",
                "L = 'DROI' 1 A B ;",
                "V = L 'TRAN' 1 (0. 1.) ;",
                f"MO = 'MODE' V {model} ;",
                f"MA = 'MATE' MO {material} ;",
                f"CL = ('BLOQ' '{'UR' if free else 'UX'}' ('COTE' 4 V)) 'ET' ('BLOQ' '{'UZ' if free else 'UY'}' L) ;",
                f"FACE = 'COTE' {3 if free else 2} V ; TIP = 'POIN' FACE 'PROC' {'(1. 1.)' if free else 'B'} ;",
            ]

    def add(self, *lines):
        self.lines += lines
        return self

    @property
    def displacement(self):
        return {"AXIS": "UZ"}.get(self.space, "UX")

    @property
    def stress(self):
        return {"BARR": "EFFX", "AXIS": "SMZZ"}.get(self.space, "SMXX")

    @property
    def strain(self):
        return {"BARR": "EPSS", "AXIS": "EPZZ"}.get(self.space, "EPXX")

    def solve(self, loading, times, *settings, blocks="CL"):
        return self.add("TAB = 'TABL' ;", "TAB . 'MODELE' = MO ;", "TAB . 'CARACTERISTIQUES' = MA ;",
                        f"TAB . 'BLOCAGES_MECANIQUES' = {blocks} ;", f"TAB . 'CHARGEMENT' = {loading} ;",
                        f"TAB . 'TEMPS_CALCULES' = {prog(times)} ;", "TAB . 'PRECISION' = 1.E-10 ;",
                        *settings, "PASAPAS TAB ;")

    def strained(self, history, times, *settings):
        """Imposed axial strain following `history` (the side is 1 long)."""
        t, v = [p[0] for p in history], [p[1] for p in history]
        self.add(f"CB = 'BLOQ' '{self.displacement}' FACE ;")
        return self.solve(f"'CHAR' 'DIMP' ('DEPI' CB 1.) ('EVOL' 'MANU' {prog(t)} {prog(v)})", times,
                          *settings, blocks="CL 'ET' CB")

    def stressed(self, history, times, *settings):
        """Axial traction following `history`."""
        t, v = [p[0] for p in history], [p[1] for p in history]
        if self.space == "BARR":
            load = "'FORC' 'FX' 1. B"
        else:
            load = "'PRES' 'MASS' MO -1. FACE"
        return self.add(f"F = {load} ;").solve(
            f"'CHAR' 'MECA' F ('EVOL' 'MANU' {prog(t)} {prog(v)})", times, *settings)

    def out(self, name, expr, value, unit, formula, scale, rtol=RTOL):
        self.add(f"V_{name} = {expr} ;",
                 f"'MESS' 'GBM {name} =' ('CHAI' 'FORMAT' '(E23.15)' V_{name}) ;")
        self.refs[name] = {"value": value, "unit": unit, "formula": formula, "rtol": rtol,
                           "atol": rtol * scale}

    def stresses(self, k, value, formula, scale, comp=None, rtol=RTOL):
        """Both extremes of a stress at step `k`: the state is homogeneous."""
        comp = comp or self.stress
        for end, op in (("lo", "MINI"), ("hi", "MAXI")):
            self.out(f"{comp.lower()}{k}_{end}",
                     f"'{op}' ('EXCO' (TAB . 'CONTRAINTES' . {k}) '{comp}')", value, "Pa", formula, scale, rtol)

    def tip(self, k, value, formula, scale, rtol=RTOL):
        """Axial strain at step `k`, the displacement of the pulled face."""
        self.out(f"e{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) '{self.displacement}' TIP",
                 value, "1", formula, scale, rtol)


# --- relaxation ----------------------------------------------------------------

def relaxation(space, relaxed=E0, branches=ONE, times=(0.0, 0.5, 2.0, 2.1, 7.0, 30.0)):
    """Step strain held: `E(t)` of the law, whatever the steps."""
    history = [(0.0, EPS), (times[-1], EPS)]
    c = Case(space, "MAXWELL", maxwell(relaxed, branches)).strained(history, times)
    for k, t in enumerate(times):
        s = cf.maxwell_stress(history, relaxed, branches, t)
        axial = s / (1 - NU * NU) if space == "PLANDEFO" else s
        why = "s = E(t) e0" + (" / (1 - NU^2)" if space == "PLANDEFO" else "")
        c.stresses(k, axial, why, relaxed * EPS)
        if space == "PLANDEFO":
            c.stresses(k, NU * axial, "SMZZ = NU SMXX", relaxed * EPS, comp="SMZZ")
    return c


def confined():
    """Cube held on every side but the pulled one: constrained modulus."""
    times = [0.0, 1.0, 6.0]
    history = [(0.0, EPS), (6.0, EPS)]
    c = Case("TRID", "MAXWELL", maxwell(E0, ONE))
    c.add("CY = 'BLOQ' 'UY' V ; CZ = 'BLOQ' 'UZ' V ; CL = CL 'ET' CY 'ET' CZ ;")
    c.strained(history, times)
    for k, t in enumerate(times):
        s = cf.maxwell_stress(history, E0, ONE, t) / ((1 + NU) * (1 - 2 * NU))
        c.stresses(k, (1 - NU) * s, "E(t) (1 - NU) e / ((1 + NU)(1 - 2 NU))", E0 * EPS)
        c.stresses(k, NU * s, "E(t) NU e / ((1 + NU)(1 - 2 NU))", E0 * EPS, comp="SMYY")
    return c


def sheared():
    """Pure shear of a square: the shear modulus relaxes with the same times."""
    times = [0.0, 1.0, 6.0]
    history = [(0.0, EPS), (6.0, EPS)]
    c = Case("PLANCONT", "MAXWELL", maxwell(E0, ONE))
    c.add("BORD = 'CONT' V ; CB = 'BLOQ' 'UX' 'UY' BORD ;",
          "D = ('NOMC' 'UX' ('COOR' 2 BORD) 'NATU' 'DIFFUS') 'ET' ('MANU' 'CHPO' BORD 1 'UY' 0. 'NATU' 'DIFFUS') ;")
    c.solve(f"'CHAR' 'DIMP' ('DEPI' CB D) ('EVOL' 'MANU' {prog([0., 6.])} {prog([EPS, EPS])})", times,
            blocks="CB")
    for k, t in enumerate(times):
        g = cf.maxwell_stress(history, E0, ONE, t) / (2 * (1 + NU))
        c.stresses(k, g, "SMXY = G(t) g0", E0 * EPS, comp="SMXY")
    return c


def cooled():
    """A held bar cooled along a ramp: the thermal stress builds and relaxes."""
    alpha, rise, times = 1e-5, -100.0, [0.0, 0.4, 1.0, 1.5, 5.0, 20.0]
    history = [(0.0, 0.0), (1.0, -alpha * rise), (20.0, -alpha * rise)]
    c = Case("BARR", "MAXWELL", maxwell(E0, ONE))
    c.add(f"MA = 'MATE' MO {maxwell(E0, ONE)} 'SECT' 1. 'ALPH' {num(alpha)} ;",
          "T1 = 'MANU' 'CHPO' V 1 'T' 1. 'NATU' 'DIFFUS' ; CB = 'BLOQ' 'UX' B ;")
    c.solve(f"'CHAR' 'T' T1 ('EVOL' 'MANU' {prog([0., 1., 20.])} {prog([0., rise, rise])})", times,
            "TAB . 'TALPHA_REFERENCE' = 0. ;", blocks="CL 'ET' CB")
    for k, t in enumerate(times):
        c.stresses(k, cf.maxwell_stress(history, E0, ONE, t), "s = integral E(t-s) d(-ALPH dT)",
                   E0 * alpha * 100)
    return c


def ramp(rate_time):
    """Strain ramped to `EPS` in `rate_time`, then held: rate sensitivity."""
    times = [0.0, 0.3 * rate_time, rate_time, rate_time + 3.0, rate_time + 40.0]
    history = [(0.0, 0.0), (rate_time, EPS), (times[-1], EPS)]
    c = Case("BARR", "MAXWELL", maxwell(E0, FOUR)).strained(history, times)
    for k, t in enumerate(times):
        c.stresses(k, cf.maxwell_stress(history, E0, FOUR, t), "s = integral E(t-s) de(s)", E0 * EPS)
    return c


def prony(space):
    """Four branches under a path that loads, unloads and reverses."""
    history = [(0.0, 0.0), (1.0, EPS), (1.5, EPS), (3.5, -EPS), (4.0, 0.0), (60.0, 0.0)]
    times = [0.0, 0.25, 1.0, 1.5, 2.0, 3.5, 4.0, 5.0, 14.0, 60.0]
    c = Case(space, "MAXWELL", maxwell(E0, FOUR)).strained(history, times)
    factor = 1 / (1 - NU * NU) if space == "PLANDEFO" else 1.0
    for k, t in enumerate(times):
        c.stresses(k, factor * cf.maxwell_stress(history, E0, FOUR, t), "s = integral E(t-s) de(s)", E0 * EPS)
    return c


def cycle(model, rate_time):
    """A closed strain cycle: the work of the stresses is dissipated."""
    q = rate_time / 4
    history = [(0.0, 0.0), (q, EPS), (3 * q, -EPS), (4 * q, 0.0)]
    n = 16
    times = [i * rate_time / n for i in range(n + 1)]
    strains = [cf.value(history, t) for t in times]
    if model == "MAXWELL":
        c = Case("BARR", "MAXWELL", maxwell(E0, ONE)).strained(history, times)
        sigma = [cf.maxwell_stress(history, E0, ONE, t) for t in times]
        read = [f"S{k} = 'MAXI' ('EXCO' (TAB . 'CONTRAINTES' . {k}) 'EFFX') ;" for k in range(n + 1)]
        strain = [f"E{k} = 'EXTR' (TAB . 'DEPLACEMENTS' . {k}) 'UX' TIP ;" for k in range(n + 1)]
    else:
        stresses = [(t, v * 1000) for t, v in history]
        c = Case("BARR", "KELVIN", kelvin(Y, CELL)).stressed(stresses, times)
        sigma = [cf.value(stresses, t) for t in times]
        strains = [cf.kelvin_strain(stresses, Y, CELL, t) for t in times]
        read = [f"S{k} = 'MAXI' ('EXCO' (TAB . 'CONTRAINTES' . {k}) 'EFFX') ;" for k in range(n + 1)]
        strain = [f"E{k} = 'EXTR' (TAB . 'DEPLACEMENTS' . {k}) 'UX' TIP ;" for k in range(n + 1)]
    c.add(*read, *strain)
    c.add("W = 0. ;", *(f"W = W + (0.5 * (S{k} + S{k + 1}) * (E{k + 1} - E{k})) ;" for k in range(n)))
    dissipated = cf.work(sigma, strains)
    assert dissipated > 0, "a viscoelastic cycle must dissipate"
    c.out("work", "W", dissipated, "J", "trapezoidal integral of s de, positive", E0 * EPS * EPS)
    c.out("last_stress", f"S{n}", sigma[-1], "Pa", "closed form at the end of the cycle", E0 * EPS)
    c.out("last_strain", f"E{n}", strains[-1], "1", "closed form at the end of the cycle", EPS)
    return c


# --- creep ---------------------------------------------------------------------

def creep(space, young=Y, cells=CELL, times=(0.0, 0.5, 2.0, 6.0, 40.0)):
    """Step stress held: `J(t)` of the Kelvin chain, whatever the steps."""
    history = [(0.0, SIG), (times[-1], SIG)]
    c = Case(space, "KELVIN", kelvin(young, cells)).stressed(history, times)
    factor = 1 - NU * NU if space == "PLANDEFO" else 1.0
    for k, t in enumerate(times):
        e = factor * cf.kelvin_strain(history, young, cells, t)
        c.tip(k, e, "e = J(t) s0" + (" (1 - NU^2)" if factor != 1 else ""), SIG / young)
        c.stresses(k, SIG, "equilibrium", SIG)
    if space == "TRID":
        last = len(times) - 1
        lateral = -NU * cf.kelvin_strain(history, young, cells, times[-1])
        c.out("lateral", f"'MINI' ('EXCO' (TAB . 'DEPLACEMENTS' . {last}) 'UY')",
              lateral, "1", "-NU J(t) s0: Poisson's ratio does not change", SIG / young)
        elastic = SIG / young
        c.out("creep", f"'MAXI' ('EXCO' (TAB . 'DEFORMATIONS_INELASTIQUES' . {last}) 'EPXX')",
              cf.kelvin_strain(history, young, cells, times[-1]) - elastic, "1",
              "total less elastic strain", SIG / young)
    return c


def recovery():
    """Creep, then the stress removed over a short ramp: the cells recover."""
    history = [(0.0, SIG), (5.0, SIG), (5.5, 0.0), (80.0, 0.0)]
    times = [0.0, 2.0, 5.0, 5.5, 7.0, 20.0, 80.0]
    c = Case("BARR", "KELVIN", kelvin(Y, CELLS)).stressed(history, times)
    for k, t in enumerate(times):
        c.tip(k, cf.kelvin_strain(history, Y, CELLS, t), "integral J(t-s) ds(s)", SIG / Y)
    return c


def stress_ramp():
    history = [(0.0, 0.0), (4.0, SIG), (10.0, SIG)]
    times = [0.0, 0.7, 4.0, 10.0]
    c = Case("PLANCONT", "KELVIN", kelvin(Y, CELLS)).stressed(history, times)
    for k, t in enumerate(times):
        c.tip(k, cf.kelvin_strain(history, Y, CELLS, t), "integral J(t-s) ds(s)", SIG / Y)
    return c


def internal(space):
    """Creep strain and branch stress of one Maxwell branch under a step strain."""
    times, t = [0.0, 1.0, 5.0], 5.0
    history = [(0.0, EPS), (t, EPS)]
    c = Case(space, "MAXWELL", maxwell(E0, ONE)).strained(history, times)
    s = cf.maxwell_stress(history, E0, ONE, t)
    c.out("branch", f"'MAXI' ('EXCO' (TAB . 'VARIABLES_INTERNES' . 2) 'B1{c.strain[2:]}')",
          s - E0 * EPS, "Pa", "q1 = E1 exp(-t/tau) e0", E0 * EPS)
    c.out("creep", f"'MAXI' ('EXCO' (TAB . 'DEFORMATIONS_INELASTIQUES' . 2) '{c.strain}')",
          EPS - s / (E0 + ONE[0][0]), "1", "e0 - s / E_instant", EPS)
    return c


def second_order_creep():
    """Maxwell under a step stress: steps of a hundredth of the creep time."""
    times = [i * 0.05 for i in range(201)]
    c = Case("BARR", "MAXWELL", maxwell(E0, ONE)).stressed([(0.0, SIG), (10.0, SIG)], times)
    for k in (0, 40, 100, 200):
        c.tip(k, cf.sls_creep(SIG, E0, ONE[0], times[k]), "standard linear solid creep", SIG / E0,
              rtol=SECOND_ORDER)
    return c


def second_order_relaxation():
    """Kelvin under a step strain, likewise."""
    times = [i * 0.012 for i in range(501)]
    c = Case("BARR", "KELVIN", kelvin(Y, CELL)).strained([(0.0, EPS), (6.0, EPS)], times)
    for k in (0, 100, 500):
        c.stresses(k, cf.kelvin_relaxation(EPS, Y, CELL[0], times[k]), "standard linear solid relaxation",
                   Y * EPS, rtol=SECOND_ORDER)
    return c


def cut_steps():
    """Saved times between computed ones are stepped to, and change nothing."""
    history = [(0.0, EPS), (10.0, EPS)]
    c = Case("BARR", "MAXWELL", maxwell(E0, ONE)).strained(
        history, [0.0, 10.0], "TAB . 'TEMPS_SAUVES' = ('PROG' 0. 3. 10.) ;")
    for k, t in enumerate((0.0, 3.0, 10.0)):
        if k:
            c.stresses(k, cf.maxwell_stress(history, E0, ONE, t), "E(t) e0", E0 * EPS)
    return c


# --- refusals --------------------------------------------------------------------

def bare(words, material=None, extra=()):
    lines = ["'OPTI' 'DIME' 2 'ELEM' 'QUA4' 'MODE' 'PLAN' 'CONT' ;",
             "V = ('DROI' 1 (0. 0.) (1. 0.)) 'TRAN' 1 (0. 1.) ;",
             f"MO = 'MODE' V {words} ;"]
    if material is not None:
        lines.append(f"MA = 'MATE' MO {material} ;")
    c = Case.__new__(Case)
    c.lines, c.refs, c.space = [*lines, *extra], {}, "PLANCONT"
    return c


def driven(material, *settings, law="MAXWELL", times=(0.0, 1.0)):
    c = Case("PLANCONT", law, material)
    return c.stressed([(0.0, 1.0), (1.0, 1.0)], times, *settings)


def negatives():
    mode = "'MECANIQUE' 'ELASTIQUE' 'ISOTROPE'"
    for name, words in (("norton", "'VISCOPLASTIQUE' 'NORTON'"),
                        ("viscoelastique", "'VISCOELASTIQUE' 'MAXWELL'")):
        yield f"neg_{name}", bare(f"{mode} {words}"), "unsupported", ["NON DISPONIBLE", "VISC"]
    yield "neg_fluage_alone", bare(f"{mode} 'FLUAGE'"), "unsupported", ["NON DISPONIBLE", "MAXWELL et KELVIN"]
    for name, words, word in (
            ("orthotrope_first", "'MECANIQUE' 'ELASTIQUE' 'ORTHOTROPE' 'FLUAGE' 'MAXWELL'", "FLUA"),
            ("orthotrope_after", f"{mode} 'FLUAGE' 'MAXWELL' 'ORTHOTROPE'", "ORTH"),
            ("plastique_first", f"{mode} 'PLASTIQUE' 'PARFAIT' 'FLUAGE' 'MAXWELL'", "FLUA"),
            ("plastique_after", f"{mode} 'FLUAGE' 'MAXWELL' 'PLASTIQUE'", "PLAS"),
            ("damage", f"{mode} 'ENDOMMAGEMENT' 'MAZARS' 'FLUAGE' 'KELVIN'", "FLUA"),
            ("twice", f"{mode} 'FLUAGE' 'MAXWELL' 'FLUAGE' 'KELVIN'", "FLUA")):
        yield f"neg_{name}", bare(words), "contradiction", ["MODELE", "contredit", word]

    def material(name, text, contains, law="MAXWELL"):
        return name, driven(text, law=law), "invalid_parameter", ["MODELE", *contains]

    good = maxwell(E0, ONE)
    for name, old, new, contains in (
            ("tau_zero", "'TR1' 2.0", "'TR1' 0.", ["TR1"]),
            ("tau_negative", "'TR1' 2.0", "'TR1' -2.", ["TR1"]),
            ("modulus_negative", "'EM1' 600.0", "'EM1' -600.", ["EM1"]),
            ("modulus_zero", "'EM1' 600.0", "'EM1' 0.", ["EM1"]),
            ("relaxed_negative", "'EM0' 400.0", "'EM0' -1.", ["EM0"]),
            ("poisson_half", f"'NU' {NU}", "'NU' 0.5", ["NU"]),
            ("poisson_low", f"'NU' {NU}", "'NU' -1.", ["NU"]),
            ("young_negative", "'YOUN' 1000.0", "'YOUN' -1000.", ["YOUN"]),
            ("young_contradicts", "'YOUN' 1000.0", "'YOUN' 900.", ["YOUN", "contredit"]),
            ("unpaired", " 'TR1' 2.0", "", ["EM1", "TR1"]),
            ("gap", "'EM1' 600.0 'TR1' 2.0", "'EM2' 600. 'TR2' 2.", ["EM2"]),
            ("no_branch", " 'EM1' 600.0 'TR1' 2.0", "", ["EM1", "TR1", "absents"])):
        assert old in good, name
        yield material(f"neg_{name}", good.replace(old, new), contains)
    yield material("neg_no_relaxed", good.replace(" 'EM0' 400.0", ""), ["EM0"])
    chain = kelvin(Y, CELL)
    for name, old, new, contains in (
            ("kelvin_tau", "'TF1' 2.0", "'TF1' 0.", ["TF1"]),
            ("kelvin_modulus", "'YF1' 1500.0", "'YF1' -1.", ["YF1"]),
            ("kelvin_no_cell", " 'YF1' 1500.0 'TF1' 2.0", "", ["YF1", "TF1", "absents"])):
        assert old in chain, name
        yield material(f"neg_{name}", chain.replace(old, new), contains, law="KELVIN")
    yield ("neg_visq", bare(f"{mode} 'FLUAGE' 'MAXWELL'", f"{good} 'VISQ' 10."), "invalid_parameter",
           ["MODELE", "VISQ", "inconnu"])
    yield ("neg_branch_on_elastic", bare(mode, "'YOUN' 1. 'NU' 0.3 'EM1' 1."), "invalid_parameter",
           ["MODELE", "EM1", "inconnu"])
    yield ("neg_dynamic", driven(good + " 'RHO' 1.", "TAB . 'DYNAMIQUE' = VRAI ;"), "unsupported",
           ["NON DISPONIBLE", "FLUAGE avec DYNAMIQUE"])
    yield ("neg_large", driven(good, "TAB . 'GRANDS_DEPLACEMENTS' = VRAI ;"), "unsupported",
           ["NON DISPONIBLE", "GRANDS_DEPLACEMENTS"])
    damping = "TAB . 'AMORTISSEMENT' = 'AMOR' MO ('MATE' ('MODE' V 'MECANIQUE') 'VISQ' 5. 'NU' 0.3) ;"
    yield ("neg_static_damping", driven(good, damping), "unsupported",
           ["NON DISPONIBLE", "AMORTISSEMENT en quasi statique"])
    yield ("neg_time_backwards", driven(good, times=(1.0, 0.5)), "invalid_parameter",
           ["VALEUR", "croissant"])
    yield ("neg_ktan", bare(f"{mode} 'FLUAGE' 'MAXWELL'", good,
                            ["S = 'ZERO' MO 'CONTRAIN' ;", "K = 'KTAN' MO S MA ;"]), "unsupported",
           ["NON DISPONIBLE", "KTAN"])
    beam = bare(mode)
    beam.lines = ["'OPTI' 'DIME' 3 'ELEM' 'SEG2' ;", "V = 'DROI' 1 (0. 0. 0.) (1. 0. 0.) ;",
                  f"MO = 'MODE' V {mode} 'FLUAGE' 'MAXWELL' 'POUT' ;"]
    yield "neg_beam", beam, "unsupported", ["NON DISPONIBLE", "FLUAGE"]


def accepted():
    """Inputs once refused that Cast3M 2026 allows: they only have to run."""
    # The laws of Chaboche and Norton came after this corpus, which checks no value of
    # them: see `corpus/viscoplasticity` and `corpus/soret-norton`. The bytes are those
    # of the former refusal cases.
    yield "neg_chaboche", bare("'MECANIQUE' 'ELASTIQUE' 'ISOTROPE' 'VISCOPLASTIQUE' 'CHABOCHE'")
    yield "neg_fluage_norton", bare("'MECANIQUE' 'ELASTIQUE' 'ISOTROPE' 'FLUAGE' 'NORTON'")


# --- lists -------------------------------------------------------------------

def cases():
    for space in ("BARR", "PLANCONT", "PLANDEFO", "AXIS", "TRID"):
        low = space.lower()
        yield f"ve_relax_{low}", relaxation(space)
        yield f"ve_creep_{low}", creep(space)
        yield f"ve_prony_{low}", prony(space)
    yield "ve_relax_four", relaxation("BARR", branches=FOUR, times=(0.0, 0.05, 0.1, 1.0, 10.0, 100.0, 1000.0))
    yield "ve_relax_fluid", relaxation("BARR", relaxed=0.0, times=(0.0, 2.0, 10.0))
    yield "ve_relax_confined", confined()
    yield "ve_relax_shear", sheared()
    yield "ve_relax_thermal", cooled()
    yield "ve_creep_cells", creep("BARR", cells=CELLS, times=(0.0, 0.2, 2.0, 20.0, 200.0))
    yield "ve_creep_ramp", stress_ramp()
    yield "ve_creep_recovery", recovery()
    yield "ve_ramp_fast", ramp(0.1)
    yield "ve_ramp_slow", ramp(10.0)
    for model in ("MAXWELL", "KELVIN"):
        yield f"ve_cycle_{model.lower()}", cycle(model, 8.0)
    yield "ve_internal_bar", internal("BARR")
    yield "ve_internal_plancont", internal("PLANCONT")
    yield "ve_internal_axis", internal("AXIS")
    yield "ve_second_order_creep", second_order_creep()
    yield "ve_second_order_relaxation", second_order_relaxation()
    yield "ve_saved_between", cut_steps()


def build():
    files, entries = {}, []

    def add(name, case, entry):
        head = [f"* gibiane-rust original case {name}. SI units.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + case.lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        files[f"{name}.dgibi"] = text
        entries.append({"id": name, "path": f"{name}.dgibi",
                        "sha256": hashlib.sha256(text.encode()).hexdigest(), **entry})

    for name, case in cases():
        add(name, case, {"kind": "viscoelasticity", "parameters": {"case": {"value": name}}, "references": case.refs,
                         "expected_markers": [f"GBM {k} =" for k in case.refs] + ["GBM_END"]})
    for name, case in accepted():
        add(name, case, {"expected_acceptance": True, "expected_markers": ["GBM_END"]})
    for name, case, category, contains in negatives():
        add(name, case, {"expected_error": True, "error_category": category,
                         "engine_diagnostic": {"contains": contains, "demonstrates_category": True}})
    files["manifest.json"] = json.dumps({
        "schema_version": 1, "corpus_version": "viscoelasticity-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": " ".join(__doc__.split("Tolerances, ")[1].split()),
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done", "cases": entries}, indent=1) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
