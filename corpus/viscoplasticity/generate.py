#!/usr/bin/env python3
"""Isotropic viscoplasticity (`VISCOPLASTIQUE PARFAIT`, `VISCOPLASTIQUE CHABOCHE`)
in PASAPAS.

Coherent units. References come from closed_forms.py, never from an engine run.
Tolerances, fixed before the first run: PRECISION is 1e-10, so what backward Euler
integrates exactly (constant flow, steady state, elasticity) is asked to 1e-8.
Elsewhere the scheme is of first order, and its error on `y' = f(y)` is at most
`h/2` times the variation of `y'` over the run: that bound, for the step `h` of the
case, is the tolerance, with 10 percent more for its own second order. For the back
stress, whose error feeds the flow, it is multiplied by `1 + A C t / K`.
"""
import hashlib
import json
import math
from pathlib import Path

import closed_forms as cf

HERE = Path(__file__).resolve().parent
EXACT = 1e-8
E, NU = 1000.0, 0.3
G, BULK = E / (2 * (1 + NU)), E / (3 * (1 - 2 * NU))
SPACES = ("BARR", "PLANCONT", "PLANDEFO", "AXIS", "TRID")
MODE = "'MECANIQUE' 'ELASTIQUE' 'ISOTROPE'"


def num(x):
    s = repr(float(x))
    return (s.replace("e", ".e") if "e" in s and "." not in s else s).upper()


def prog(values):
    """A LISTREEL, cut in lines the language can read."""
    words = [num(v) for v in values]
    rows = [" ".join(words[i:i + 5]) for i in range(0, len(words), 5)]
    return "('PROG' " + "\n ".join(rows) + ")"


def parfait(sigy, k, n):
    return "PARFAIT", f"'YOUN' {num(E)} 'NU' {NU} 'SIGY' {num(sigy)} 'K' {num(k)} 'N' {num(n)}"


def chaboche(sigy, k, n, a=0.0, c=0.0, b=0.0, q=0.0):
    words = f" 'A' {num(a)} 'C' {num(c)} 'B' {num(b)} 'Q' {num(q)}"
    return "CHABOCHE", parfait(sigy, k, n)[1] + words


class Case:
    """A unit bar, square, ring or cube, pulled along one axis on the face
    `FACE`, its opposite faces held, the other sides free."""

    def __init__(self, space, law):
        self.space, self.refs = space, {}
        name, material = law
        model = f"{MODE} 'VISCOPLASTIQUE' '{name}'"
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
            ring = space == "AXIS"
            self.lines = [
                f"'OPTI' 'DIME' 2 'ELEM' 'QUA4' 'MODE' {mode} ;",
                "A = 0. 0. ; B = 1. 0. ;",
                "L = 'DROI' 1 A B ;",
                "V = L 'TRAN' 1 (0. 1.) ;",
                f"MO = 'MODE' V {model} ;",
                f"MA = 'MATE' MO {material} ;",
                f"CL = ('BLOQ' '{'UR' if ring else 'UX'}' ('COTE' 4 V)) 'ET' ('BLOQ' '{'UZ' if ring else 'UY'}' L) ;",
                f"FACE = 'COTE' {3 if ring else 2} V ; TIP = 'POIN' FACE 'PROC' {'(1. 1.)' if ring else 'B'} ;",
            ]

    def add(self, *lines):
        self.lines += lines
        return self

    displacement = property(lambda self: "UZ" if self.space == "AXIS" else "UX")
    stress = property(lambda self: {"BARR": "EFFX", "AXIS": "SMZZ"}.get(self.space, "SMXX"))
    axis = property(lambda self: {"BARR": "SS", "AXIS": "ZZ"}.get(self.space, "XX"))

    def solve(self, loading, times, *settings, blocks="CL"):
        return self.add("TAB = 'TABL' ;", "TAB . 'MODELE' = MO ;", "TAB . 'CARACTERISTIQUES' = MA ;",
                        f"TAB . 'BLOCAGES_MECANIQUES' = {blocks} ;", f"TAB . 'CHARGEMENT' = {loading} ;",
                        f"TAB . 'TEMPS_CALCULES' = {prog(times)} ;", "TAB . 'PRECISION' = 1.E-10 ;",
                        *settings, "PASAPAS TAB ;")

    def strained(self, history, times, *settings):
        """Imposed axial strain following `history` (the side is 1 long)."""
        t, v = zip(*history)
        self.add(f"CB = 'BLOQ' '{self.displacement}' FACE ;")
        return self.solve(f"'CHAR' 'DIMP' ('DEPI' CB 1.) ('EVOL' 'MANU' {prog(t)} {prog(v)})", times,
                          *settings, blocks="CL 'ET' CB")

    def stressed(self, history, times, *settings):
        """Axial traction following `history`."""
        t, v = zip(*history)
        load = "'FORC' 'FX' 1. B" if self.space == "BARR" else "'PRES' 'MASS' MO -1. FACE"
        return self.add(f"F = {load} ;").solve(
            f"'CHAR' 'MECA' F ('EVOL' 'MANU' {prog(t)} {prog(v)})", times, *settings)

    def held(self, components, strain, times):
        """Every node of the boundary moved by `strain`, the components of its
        displacement each being a coordinate (1, 2, 3) or nothing (0)."""
        surface = "'ENVE'" if self.space == "TRID" else "'CONT'"
        names = " ".join(f"'{c}'" for c, _ in components)
        moves = " 'ET' ".join(
            f"('NOMC' '{c}' ('COOR' {k} BORD) 'NATU' 'DIFFUS')" if k else
            f"('MANU' 'CHPO' BORD 1 '{c}' 0. 'NATU' 'DIFFUS')" for c, k in components)
        self.add(f"BORD = {surface} V ; CB = 'BLOQ' {names} BORD ;", f"D = {moves} ;")
        return self.solve(f"'CHAR' 'DIMP' ('DEPI' CB D) ('EVOL' 'MANU' {prog([0., times[-1]])}"
                          f" {prog([strain, strain])})", times, blocks="CB")

    def out(self, name, expr, value, unit, formula, atol, rtol=EXACT):
        self.add(f"V_{name} = {expr} ;",
                 f"'MESS' 'GBM {name} =' ('CHAI' 'FORMAT' '(E23.15)' V_{name}) ;")
        self.refs[name] = {"value": value, "unit": unit, "formula": formula, "rtol": rtol, "atol": atol}

    def field(self, result, k, comp, value, formula, atol, unit="Pa"):
        """Both extremes at step `k`: the state is homogeneous."""
        for end, op in (("lo", "MINI"), ("hi", "MAXI")):
            self.out(f"{comp.lower()}{k}_{end}", f"'{op}' ('EXCO' (TAB . '{result}' . {k}) '{comp}')",
                     value, unit, formula, atol)

    def stresses(self, k, value, formula, atol, comp=None):
        self.field("CONTRAINTES", k, comp or self.stress, value, formula, atol)

    def internal(self, k, comp, value, formula, atol):
        self.field("VARIABLES_INTERNES", k, comp, value, formula, atol, unit="1")

    def tip(self, k, value, formula, atol):
        """Axial strain at step `k`, the displacement of the pulled face."""
        self.out(f"e{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) '{self.displacement}' TIP",
                 value, "1", formula, atol)


def grid(end, steps):
    return [end * i / steps for i in range(steps + 1)]


def first_order(step, start_rate):
    """Bound on the error of backward Euler: see the head of this file."""
    return 0.55 * step * start_rate


# --- constant stress ---------------------------------------------------------

def creep(space, sigy=1.0, k=20.0, n=1.0, stress=3.0, end=None):
    """`e(t) = s/E + ((s - sigy)/K)^N t`: backward Euler is exact."""
    speed = cf.rate(stress - sigy, k, n)
    end = end or 4 * stress / E / speed
    times = [0.0, 0.1 * end, 0.4 * end, end]
    c = Case(space, parfait(sigy, k, n)).stressed([(0.0, stress), (end, stress)], times)
    scale = EXACT * stress / E
    for i, t in enumerate(times):
        c.tip(i, stress / E + speed * t, "s/E + ((s - SIGY)/K)^N t", scale)
        c.stresses(i, stress, "equilibrium", EXACT * stress)
        c.internal(i, "EPSE", speed * t, "((s - SIGY)/K)^N t", scale)
    if space == "TRID":
        c.out("lateral", "'MINI' ('EXCO' (TAB . 'DEPLACEMENTS' . 3) 'UY')",
              -NU * stress / E - 0.5 * speed * end, "1", "-NU s/E - p/2: the flow keeps the volume", scale)
        c.field("DEFORMATIONS_INELASTIQUES", 3, "EPXX", speed * end, "p", scale, unit="1")
    return c


def biaxial_creep():
    """Plane stress, equal tractions: `J = s`, and each side takes half of `p`."""
    sigy, k, n, s = 1.0, 20.0, 3.0, 3.0
    speed = cf.rate(s - sigy, k, n)
    times = [0.0, 1.0, 5.0]
    c = Case("PLANCONT", parfait(sigy, k, n))
    c.add("F = ('PRES' 'MASS' MO -1. FACE) 'ET' ('PRES' 'MASS' MO -1. ('COTE' 3 V)) ;")
    c.solve(f"'CHAR' 'MECA' F ('EVOL' 'MANU' {prog([0., 5.])} {prog([s, s])})", times)
    for i, t in enumerate(times):
        c.tip(i, (1 - NU) * s / E + 0.5 * speed * t, "(1 - NU) s/E + p/2", EXACT * s / E)
        c.stresses(i, s, "equilibrium", EXACT * s, comp="SMYY")
        c.internal(i, "EPSE", speed * t, "p = ((s - SIGY)/K)^N t", EXACT * s / E)
        c.field("DEFORMATIONS_INELASTIQUES", i, "EPZZ", -speed * t, "-p: the flow keeps the volume",
                EXACT * s / E, unit="1")
    return c


def reversed_creep():
    """The stress changes sign over a short ramp: `EP` comes back, `p` goes on."""
    sigy, k, n, s, half, turn = 1.0, 20.0, 3.0, 3.0, 1.0, 1e-6
    speed = cf.rate(s - sigy, k, n)
    end = 2 * half + turn
    times = [0.0, half, half + turn, end]
    c = Case("BARR", parfait(sigy, k, n)).stressed([(0.0, s), (half, s), (half + turn, -s), (end, -s)], times)
    # Over the ramp the flow is at most that of the full stress.
    slack = speed * turn + EXACT * s / E
    c.tip(3, -s / E, "-s/E: opposite flows cancel", slack)
    c.internal(3, "EPSE", 2 * speed * half, "2 ((s - SIGY)/K)^N t", slack)
    return c


def unloaded():
    """Creep, then no load: `p` stays."""
    sigy, k, n, s = 1.0, 20.0, 3.0, 3.0
    speed = cf.rate(s - sigy, k, n)
    c = Case("PLANCONT", parfait(sigy, k, n)).stressed(
        [(0.0, s), (2.0, s), (2.000001, 0.0), (50.0, 0.0)], [0.0, 2.0, 2.000001, 50.0])
    for i in (2, 3):
        c.tip(i, 2 * speed, "((s - SIGY)/K)^N t1", 1e-6 * speed + EXACT * s / E)
    return c


# --- constant strain ---------------------------------------------------------

def relaxation(space, sigy=1.0, k=1000.0, n=1.0, strain=3e-3, spans=4.0, law=None, read=(0.25, 0.5, 1.0)):
    """Uniaxial stress under a held strain. `T0` is the time of the first rate."""
    start = E * strain - sigy
    speed = E * cf.rate(start, k, n)
    step = start / speed / 1000
    count = round(spans * 1000)
    times = [i * step for i in range(count + 1)]
    c = Case(space, law or parfait(sigy, k, n)).strained([(0.0, strain), (times[-1], strain)], times)
    c.stresses(0, E * strain, "E e", EXACT * E * strain)
    formula = "SIGY + (s0 - SIGY) exp(-E t/K)" if n == 1 else \
        "SIGY + ((s0 - SIGY)^(1-N) + (N-1) E t/K^N)^(1/(1-N))"
    atol = first_order(step, speed)
    for share in read:
        i = round(share * count)
        s = sigy + cf.relaxed(start, E, k, n, times[i])
        c.stresses(i, s, formula, atol)
        c.internal(i, "EPSE", strain - s / E, "e - s/E", atol / E)
    if space == "BARR":
        c.out("reaction", f"'EXTR' (TAB . 'REACTIONS' . {count}) 'FX' B",
              sigy + cf.relaxed(start, E, k, n, times[-1]), "N", formula, atol)
    return c


def sheared(space, n):
    """Pure shear `g`: `J = sqrt(3) |SMXY|` relaxes with `3 G` for modulus."""
    sigy, k, strain = 1.0, 2.0 if n > 1 else 1000.0, 5e-3
    start = math.sqrt(3) * G * strain - sigy
    speed = 3 * G * cf.rate(start, k, n)
    step = start / speed / 1000
    times = [i * step for i in range(2001)]
    components = [("UX", 2), ("UY", 0)] + ([("UZ", 0)] if space == "TRID" else [])
    c = Case(space, parfait(sigy, k, n)).held(components, strain, times)
    for i in (0, 500, 2000):
        s = sigy + cf.relaxed(start, 3 * G, k, n, times[i])
        atol = first_order(step, speed) if i else EXACT * sigy
        c.stresses(i, s / math.sqrt(3), "J/sqrt(3), J' = -3 G ((J - SIGY)/K)^N", atol, comp="SMXY")
        c.internal(i, "EPSE", (start + sigy - s) / (3 * G), "(J0 - J)/(3 G)", atol / (3 * G))
    return c


def confined(space, n=5.0):
    """Strains imposed on every side. The mean stress stays, `J` relaxes with `3 G`
    for modulus. In 3D along one axis, else in the plane or the radius: `J0 = 2 G e`."""
    sigy, k, strain = 1.0, 2.0, 4e-3
    start = 2 * G * strain - sigy
    speed = 3 * G * cf.rate(start, k, n)
    step = start / speed / 1000
    times = [i * step for i in range(2001)]
    components, volume, parts = {
        "TRID": ([("UX", 1), ("UY", 0), ("UZ", 0)], 1, (("SMXX", 2 / 3), ("SMYY", -1 / 3), ("SMZZ", -1 / 3))),
        "PLANDEFO": ([("UX", 1), ("UY", 2)], 2, (("SMXX", 1 / 3), ("SMYY", 1 / 3), ("SMZZ", -2 / 3))),
        "AXIS": ([("UR", 1), ("UZ", 0)], 2, (("SMRR", 1 / 3), ("SMTT", 1 / 3), ("SMZZ", -2 / 3)))}[space]
    c = Case(space, parfait(sigy, k, n)).held(components, strain, times)
    for i in (0, 500, 2000):
        s = sigy + cf.relaxed(start, 3 * G, k, n, times[i])
        atol = first_order(step, speed) if i else EXACT * sigy
        for comp, share in parts:
            c.stresses(i, BULK * volume * strain + share * s, "mean stress + its share of J", atol, comp=comp)
    return c


def cooled():
    """A held bar cooled at once: the thermal stress relaxes."""
    alpha, drop, sigy, k = 1e-5, 300.0, 1.0, 1000.0
    law, material = parfait(sigy, k, 1.0)
    start = E * alpha * drop - sigy
    step = k / E / 1000
    times = [i * step for i in range(2001)]
    c = Case("BARR", (law, f"{material} 'ALPH' {num(alpha)}"))
    c.add("T1 = 'MANU' 'CHPO' V 1 'T' 1. 'NATU' 'DIFFUS' ; CB = 'BLOQ' 'UX' B ;")
    c.solve(f"'CHAR' 'T' T1 ('EVOL' 'MANU' {prog([0., times[-1]])} {prog([-drop, -drop])})", times,
            "TAB . 'TALPHA_REFERENCE' = 0. ;", blocks="CL 'ET' CB")
    for i in (0, 500, 2000):
        s = sigy + cf.relaxed(start, E, k, 1.0, times[i])
        c.stresses(i, s, "SIGY + (E ALPH dT - SIGY) exp(-E t/K)", first_order(step, E * start / k))
    return c


def hydrostatic(space):
    """Equal strains on three axes, without any threshold: nothing flows."""
    strain = 2e-3
    parts = {"TRID": ([("UX", 1), ("UY", 2), ("UZ", 3)], ("SMXX", "SMYY", "SMZZ")),
             "AXIS": ([("UR", 1), ("UZ", 2)], ("SMRR", "SMZZ", "SMTT"))}[space]
    c = Case(space, parfait(0.0, 1.0, 1.0)).held(parts[0], strain, [0.0, 1.0, 1000.0])
    for i in (0, 2):
        for comp in parts[1]:
            c.stresses(i, 3 * BULK * strain, "3 (bulk modulus) e", EXACT, comp=comp)
        c.internal(i, "EPSE", 0.0, "J = 0", 1e-14)
    return c


# --- elasticity --------------------------------------------------------------

def elastic(space, share):
    """At or under the threshold nothing flows, however long."""
    sigy = 2.0
    s = share * sigy
    factor = 1 - NU * NU if space == "PLANDEFO" else 1.0
    c = Case(space, parfait(sigy, 10.0, 3.0)).stressed([(0.0, 0.0), (1.0, s), (1e6, s)], [0.0, 1.0, 1e3, 1e6])
    for i in (1, 3):
        c.tip(i, factor * s / E, "Hooke", EXACT * s / E)
        c.stresses(i, s, "equilibrium", EXACT * s)
        c.internal(i, "EPSE", 0.0, "J <= SIGY", 1e-14)
    return c


# --- constant strain rate ----------------------------------------------------

def transient(space="BARR"):
    """`N = 1` from rest: Hooke up to the threshold, then an exponential."""
    sigy, k, speed = 1.0, 1000.0, 2e-3
    reached = sigy / (E * speed)
    step = k / E / 1000
    times = [0.0] + [reached + i * step for i in range(3001)]
    c = Case(space, parfait(sigy, k, 1.0)).strained([(0.0, 0.0), (times[-1], speed * times[-1])], times)
    c.stresses(1, sigy, "E e", EXACT * sigy)
    for i in (500, 1000, 3000):
        s = sigy + cf.linear_loading(E, k, speed, i * step)
        c.stresses(i + 1, s, "SIGY + K v (1 - exp(-E (t - t_y)/K))", first_order(step, E * speed))
    return c


def steady(space, n, hardening=None):
    """The asymptote: all the strain rate flows. In plane strain nothing flows
    across, so that `J = sqrt(3)/2 s` and `dp = 2/sqrt(3) de`."""
    sigy, k, speed = 1.0, 2.0, 1e-3
    factor = 2 / math.sqrt(3) if space == "PLANDEFO" else 1.0
    level = sigy + cf.steady(k, n, factor * speed)
    law, formula = parfait(sigy, k, n), "SIGY + K v^(1/N)"
    if hardening:
        a, c_, b, q = hardening
        law, formula, level = chaboche(sigy, k, n, a, c_, b, q), "SIGY + A + Q + K v^(1/N)", level + a + q
    end = 200.0
    times = grid(end, 200)
    c = Case(space, law).strained([(0.0, 0.0), (end, speed * end)], times)
    if space == "PLANDEFO":
        formula = "2/sqrt(3) (SIGY + K (2 v/sqrt(3))^(1/N))"
        c.stresses(200, 0.5 * factor * level, "SMXX/2: no deviator across", EXACT * level, comp="SMZZ")
    c.stresses(200, factor * level, formula, EXACT * level)
    return c


# --- Chaboche ----------------------------------------------------------------

def hardening_creep(space, drive_share, a, b, recall=400.0, both=False):
    """`N = 1` under a constant stress, back stress of amplitude `a`, isotropic
    hardening of amplitude `b`, of the same recall."""
    sigy, k = 1.0, 1000.0
    total = a + b
    start = drive_share * total
    s = sigy + start
    speed = start / k
    # Until `p` is about twice the strain that saturates the hardening.
    end = 2 / (recall * speed)
    count = 4000
    step = end / count
    times = grid(end, count)
    law = chaboche(sigy, k, 1.0, a, recall if a else 0.0, recall if b else 0.0, b)
    c = Case(space, law).stressed([(0.0, s), (end, s)], times)
    for i in (count // 4, count):
        p = cf.hardening_creep(start - total, total, recall, k, times[i])
        atol = first_order(step, speed) * (1 + a * recall * times[i] / k)
        c.tip(i, s / E + p, "s/E + p, p' = (s - SIGY - (A + Q)(1 - exp(-C p)))/K", atol)
        c.internal(i, "EPSE", p, "p", atol)
        rest = cf.saturating(1.0, recall, p) / recall
        if a:
            c.internal(i, f"A{c.axis}", rest, "(1 - exp(-C p))/C", atol)
            c.internal(i, f"EI{c.axis}", p, "p", atol)
        if b:
            c.internal(i, "QQ", rest, "(1 - exp(-B p))/B", atol)
    return c


def isotropic_limit():
    """Creep that the isotropic hardening stops: `R(p) = s - SIGY`. `R` follows `p`
    exactly, so the end does not depend on the steps."""
    sigy, k, b, q, s = 1.0, 10.0, 200.0, 4.0, 3.0
    c = Case("PLANCONT", chaboche(sigy, k, 1.0, b=b, q=q)).stressed([(0.0, s), (1e4, s)], [0.0, 1.0, 10.0, 1e2, 1e3, 1e4])
    p = -math.log1p(-(s - sigy) / q) / b
    c.tip(5, s / E + p, "s/E - ln(1 - (s - SIGY)/Q)/B", EXACT * s / E)
    c.internal(5, "QQ", (s - sigy) / (b * q), "(s - SIGY)/(B Q)", EXACT * p)
    return c


def bauschinger():
    """The stress changes sign: the back stress first helps the reverse flow,
    `F = |s| - SIGY - A + (A + X1) exp(-C p')`."""
    sigy, k, a, recall, s = 1.0, 1000.0, 1.0, 400.0, 2.5
    start = s - sigy
    half = 1.5 / (recall * start / k)
    count, turn = 4000, 1e-6
    step = half / count
    times = grid(half, count) + [half + turn + t for t in grid(half, count)]
    end = times[-1]
    c = Case("BARR", chaboche(sigy, k, 1.0, a, recall)).stressed(
        [(0.0, s), (half, s), (half + turn, -s), (end, -s)], times)
    p1 = cf.hardening_creep(start - a, a, recall, k, half)
    x1 = cf.saturating(a, recall, p1)
    p2 = cf.hardening_creep(start - a, a + x1, recall, k, half)
    assert p2 > 1.1 * p1, "the reverse flow must be the faster one"
    fast = (start + x1) / k
    atol = first_order(step, start / k + fast) * (1 + a * recall * 2 * half / k) + turn * fast
    last = len(times) - 1
    c.tip(count, s / E + p1, "s/E + p1", atol)
    c.tip(last, -s / E + p1 - p2, "-s/E + p1 - p2", atol)
    c.internal(last, "EPSE", p1 + p2, "p1 + p2", atol)
    back = a - (a + x1) * math.exp(-recall * p2)
    c.internal(last, "ASS", -back / (a * recall), "-(A - (A + X1) exp(-C p2))/(A C)", atol)
    return c


def cycles(space):
    """Strain cycles at a constant rate, long enough to saturate: the stress ends
    each half at `+- (SIGY + A + Q + K v^(1/N))`."""
    sigy, k, n, speed, a, q = 1.0, 2.0, 4.0, 1e-3, 1.5, 0.8
    level = sigy + a + q + cf.steady(k, n, speed)
    ends = [0.0, 60.0, 180.0, 300.0, 420.0]
    history = [(t, v) for t, v in zip(ends, (0.0, 0.06, -0.06, 0.06, -0.06))]
    times = grid(420.0, 420)
    c = Case(space, chaboche(sigy, k, n, a, 800.0, 400.0, q)).strained(history, times)
    for i, sign in ((60, 1), (180, -1), (300, 1), (420, -1)):
        c.stresses(i, sign * level, "+- (SIGY + A + Q + K v^(1/N))", EXACT * level)
    c.internal(420, "QQ", 1 / 400.0, "1/B", EXACT / 400)
    c.internal(420, f"A{c.axis}", -1 / 800.0, "-1/C", EXACT / 800)
    return c


# --- archive -----------------------------------------------------------------

def archived(law):
    """The model and its material go through a file, then creep."""
    sigy, k, n, s, end = 1.0, 20.0, 3.0, 3.0, 5.0
    speed = cf.rate(s - sigy, k, n)
    c = Case("PLANCONT", parfait(sigy, k, n) if law == "PARFAIT" else chaboche(sigy, k, n))
    c.add("F = 'PRES' 'MASS' MO -1. FACE ;", "'OPTI' 'SAUV' 'model.sauv' ;", "'SAUV' MO MA CL F TIP ;",
          "MO = 0 ; MA = 0 ; CL = 0 ; F = 0 ; TIP = 0 ;", "'OPTI' 'REST' 'model.sauv' ;", "'REST' ;")
    c.solve(f"'CHAR' 'MECA' F ('EVOL' 'MANU' {prog([0., end])} {prog([s, s])})", [0.0, 1.0, end])
    c.tip(2, s / E + speed * end, "s/E + ((s - SIGY)/K)^N t", EXACT * s / E)
    c.internal(2, "EPSE", speed * end, "((s - SIGY)/K)^N t", EXACT * s / E)
    return c


# --- refusals ----------------------------------------------------------------

def bare(*lines):
    c = Case.__new__(Case)
    c.lines, c.refs, c.space = list(lines), {}, "PLANCONT"
    return c


def square(words, mode="'PLAN' 'CONT'", *extra):
    return bare(f"'OPTI' 'DIME' 2 'ELEM' 'QUA4' 'MODE' {mode} ;",
                "V = ('DROI' 1 (0. 0.) (1. 0.)) 'TRAN' 1 (0. 1.) ;", f"MO = 'MODE' V {words} ;", *extra)


VARIANTS = ("GUIONNET", "ONERA", "OHNO", "MERIC_CAILLETAUD", "VISCODOMMAGE", "POUDRE_A", "DDI", "KOCKS",
            "NOUAILHAS_A", "NOUAILHAS_B", "VISK2", "VISCOHINTE", "MISTRAL", "GATT_MONERIE", "UO2", "VISCODD",
            "SYCO1", "SYCO2", "FLUENDO3D", "ENDO3D", "INCLUSION3D", "BETON_THM")


def negatives():
    absent = "NON DISPONIBLE"
    law = f"{MODE} 'VISCOPLASTIQUE' 'PARFAIT'"
    for name in VARIANTS:
        yield (f"neg_law_{name.lower()}", square(f"{MODE} 'VISCOPLASTIQUE' '{name}'"), "unsupported",
               [absent, f"VISCOPLASTIQUE {name}"])
    yield "neg_law_none", square(f"{MODE} 'VISCOPLASTIQUE'"), "unsupported", [absent, "sans loi"]
    yield "neg_external", square(f"{MODE} 'VISCO_EXTERNE'"), "unsupported", [absent, "VISCO_EXTERNE"]

    # Elements and modes.
    for name, words, word in (("orthotrope", "'MECANIQUE' 'ELASTIQUE' 'ORTHOTROPE' 'VISCOPLASTIQUE' 'PARFAIT'", "VISC"),
                              ("plastique_first", f"{MODE} 'PLASTIQUE' 'PARFAIT' 'VISCOPLASTIQUE' 'PARFAIT'", "VISC"),
                              ("plastique_after", f"{law} 'PLASTIQUE'", "PLAS"),
                              ("fluage", f"{law} 'FLUAGE' 'MAXWELL'", "FLUA"),
                              ("twice", f"{law} 'VISCOPLASTIQUE' 'CHABOCHE'", "VISC")):
        yield f"neg_{name}", square(words), "contradiction", ["MODELE", "contredit", word]
    yield "neg_fourier", square(law, "'FOUR' 1"), "unsupported", [absent, "FOUR"]
    for shape in ("POUT", "TIMO"):
        yield (f"neg_{shape.lower()}", bare("'OPTI' 'DIME' 3 'ELEM' 'SEG2' ;", "V = 'DROI' 1 (0. 0. 0.) (1. 0. 0.) ;",
                                            f"MO = 'MODE' V {law} '{shape}' ;"), "unsupported",
               [absent, "VISCOPLASTIQUE pour"])
    yield ("neg_coq2", bare("'OPTI' 'DIME' 2 'ELEM' 'SEG2' 'MODE' 'AXIS' ;", "V = 'DROI' 1 (1. 0.) (1. 1.) ;",
                            f"MO = 'MODE' V {law} 'COQ2' ;"), "unsupported", [absent, "VISCOPLASTIQUE pour COQ2"])
    for shape, kind in (("COQ4", "QUA4"), ("DKT", "TRI3")):
        yield (f"neg_{shape.lower()}", bare(f"'OPTI' 'DIME' 3 'ELEM' '{kind}' ;",
                                            "V = ('DROI' 1 (0. 0. 0.) (1. 0. 0.)) 'TRAN' 1 (0. 1. 0.) ;",
                                            f"MO = 'MODE' V {law} '{shape}' ;"), "unsupported",
               [absent, f"VISCOPLASTIQUE pour {shape}"])
    yield ("neg_quaf", bare("'OPTI' 'DIME' 2 'ELEM' 'QUA8' 'MODE' 'PLAN' 'DEFO' ;",
                            "V = ('DROI' 1 (0. 0.) (1. 0.)) 'TRAN' 1 (0. 1.) ;", "W = 'CHAN' V 'QUAF' ;",
                            f"MO = 'MODE' W {law} ;"), "unsupported", [absent, "QUA9"])
    yield "neg_poreux", square(f"'POREUX' 'VISCOPLASTIQUE' 'PARFAIT'", "'PLAN' 'DEFO'"), "unsupported", [absent, "VISC"]

    # Values and names.
    good, hard = parfait(1.0, 20.0, 3.0), chaboche(1.0, 20.0, 3.0, 1.0, 50.0, 40.0, 1.0)

    def driven(law, *settings):
        return Case("PLANCONT", law).stressed([(0.0, 3.0), (1.0, 3.0)], [0.0, 1.0], *settings)

    for law_, prefix, changes in (
            (good, "", (("k_zero", "'K' 20.0", "'K' 0."), ("k_negative", "'K' 20.0", "'K' -20."),
                        ("n_zero", "'N' 3.0", "'N' 0."), ("n_negative", "'N' 3.0", "'N' -3."),
                        ("sigy_negative", "'SIGY' 1.0", "'SIGY' -1."), ("young_zero", "'YOUN' 1000.0", "'YOUN' 0."),
                        ("poisson_half", "'NU' 0.3", "'NU' 0.5"))),
            (hard, "chaboche_", (("k_negative", "'K' 20.0", "'K' -20."), ("n_zero", "'N' 3.0", "'N' 0."),
                                 ("a_negative", "'A' 1.0", "'A' -1."), ("c_negative", "'C' 50.0", "'C' -50."),
                                 ("b_negative", "'B' 40.0", "'B' -40."), ("q_negative", "'Q' 1.0", "'Q' -1.")))):
        for name, old, new in changes:
            assert law_[1].count(old) == 1, name
            yield (f"neg_{prefix}{name}", driven((law_[0], law_[1].replace(old, new))), "invalid_parameter",
                   ["VALEUR", old.split("'")[1]])
    for law_, prefix, names in ((good, "", ("SIGY", "K", "N")), (hard, "chaboche_", ("A", "C", "B", "Q"))):
        for name in names:
            words = law_[1].split()
            at = words.index(f"'{name}'")
            del words[at:at + 2]
            yield (f"neg_{prefix}no_{name.lower()}", driven((law_[0], " ".join(words))), "invalid_parameter",
                   ["MODELE", f"parametre {name} absent"])
    for name, extra in (("a", "'A' 1."), ("h", "'H' 1."), ("visq", "'VISQ' 1.")):
        yield (f"neg_unknown_{name}", driven((good[0], f"{good[1]} {extra}")), "invalid_parameter",
               ["MODELE", extra.split("'")[1], "inconnu"])

    # Analyses.
    yield ("neg_dynamic", driven((good[0], good[1] + " 'RHO' 1."), "TAB . 'DYNAMIQUE' = VRAI ;"), "unsupported",
           [absent, "VISCOPLASTIQUE avec DYNAMIQUE"])
    yield ("neg_large", driven(good, "TAB . 'GRANDS_DEPLACEMENTS' = VRAI ;"), "unsupported",
           [absent, "GRANDS_DEPLACEMENTS avec VISCOPLASTIQUE"])
    yield ("neg_large_chaboche", driven(hard, "TAB . 'GRANDS_DEPLACEMENTS' = VRAI ;"), "unsupported",
           [absent, "GRANDS_DEPLACEMENTS avec VISCOPLASTIQUE"])
    yield ("neg_ktan", square(law, "'PLAN' 'CONT'", f"MA = 'MATE' MO {good[1]} ;", "S = 'ZERO' MO 'CONTRAIN' ;",
                              "K = 'KTAN' MO S MA ;"), "unsupported", [absent, "KTAN"])
    start = "TAB . 'VARIABLES_INTERNES' = 'TABL' ; TAB . 'VARIABLES_INTERNES' . 0 = 'ZERO' MO 'VARINTER' ;"
    yield "neg_initial_state", driven(good, start), "unsupported", [absent, "etat initial"]
    thermal = Case("PLANCONT", good)
    thermal.add("MT = 'MODE' V 'THERMIQUE' ; MB = 'MATE' MT 'K' 20. 'C' 1. 'RHO' 1. ;",
                "MO = MO 'ET' MT ; MA = MA 'ET' MB ;")
    thermal.solve("'CHAR' 'MECA' ('PRES' 'MASS' (V 'MODE' 'MECANIQUE') -1. FACE) ('EVOL' 'MANU' (PROG 0. 1.) (PROG 1. 1.))"
                  .replace("(V 'MODE' 'MECANIQUE')", "('MODE' V 'MECANIQUE')"), [0.0, 1.0])
    yield "neg_thermal_same_mesh", thermal, "unsupported", [absent, "THERMIQUE sur le meme maillage"]


# --- lists -------------------------------------------------------------------

def cases():
    for space in SPACES:
        low = space.lower()
        if space != "PLANDEFO":
            yield f"vp_creep_{low}", creep(space)
            yield f"vp_creep_power_{low}", creep(space, n=5.0, k=10.0)
            yield f"vp_relax_linear_{low}", relaxation(space)
            yield f"vp_relax_power_{low}", relaxation(space, k=2.0, n=5.0)
        yield f"vp_elastic_{low}", elastic(space, 0.9)
        yield f"vp_steady_{low}", steady(space, 5.0)
    yield "vp_creep_no_threshold", creep("BARR", sigy=0.0, n=3.0)
    yield "vp_creep_steep", creep("BARR", k=3.0, n=24.0)
    yield "vp_creep_biaxial", biaxial_creep()
    yield "vp_creep_reversed", reversed_creep()
    yield "vp_creep_unloaded", unloaded()
    yield "vp_relax_root", relaxation("BARR", k=2.0, n=0.5, spans=2.5)
    yield "vp_relax_steep", relaxation("BARR", k=2.0, n=24.0)
    yield "vp_relax_no_threshold", relaxation("BARR", sigy=0.0, k=2.0, n=3.0)
    yield "vp_relax_thermal", cooled()
    for space in ("PLANCONT", "PLANDEFO", "TRID"):
        yield f"vp_shear_linear_{space.lower()}", sheared(space, 1.0)
        yield f"vp_shear_power_{space.lower()}", sheared(space, 5.0)
    for space in ("PLANDEFO", "AXIS", "TRID"):
        yield f"vp_confined_{space.lower()}", confined(space)
    for space in ("AXIS", "TRID"):
        yield f"vp_hydrostatic_{space.lower()}", hydrostatic(space)
    yield "vp_elastic_at_threshold", elastic("BARR", 1.0)
    yield "vp_rate_linear", transient()
    yield "vp_rate_linear_plancont", transient("PLANCONT")
    yield "vp_steady_linear", steady("BARR", 1.0)
    yield "vp_steady_steep", steady("BARR", 24.0)
    # Without hardening the law of Chaboche is the perfect one.
    yield "vc_relax_unhardened", relaxation("TRID", k=2.0, n=5.0, law=chaboche(1.0, 2.0, 5.0))
    for space in ("BARR", "PLANCONT", "AXIS", "TRID"):
        low = space.lower()
        yield f"vc_creep_kinematic_{low}", hardening_creep(space, 1.5, 1.0, 0.0)
        yield f"vc_creep_mixed_{low}", hardening_creep(space, 1.5, 0.6, 0.4)
        yield f"vc_steady_{low}", steady(space, 5.0, hardening=(1.5, 800.0, 400.0, 0.8))
        yield f"vc_cycles_{low}", cycles(space)
    yield "vc_creep_isotropic", hardening_creep("BARR", 1.5, 0.0, 1.0)
    yield "vc_creep_bounded", hardening_creep("BARR", 0.6, 1.0, 0.0)
    yield "vc_creep_isotropic_limit", isotropic_limit()
    yield "vc_creep_bauschinger", bauschinger()
    yield "vp_archive", archived("PARFAIT")
    yield "vc_archive", archived("CHABOCHE")


def build():
    files, entries = {}, []

    def add(name, case, entry):
        head = [f"* gibiane-rust original case {name}. Coherent units.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + case.lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        files[f"{name}.dgibi"] = text
        entries.append({"id": name, "path": f"{name}.dgibi",
                        "sha256": hashlib.sha256(text.encode()).hexdigest(), **entry})

    for name, case in cases():
        add(name, case, {"kind": "viscoplasticity", "parameters": {"case": {"value": name}}, "references": case.refs,
                         "expected_markers": [f"GBM {k} =" for k in case.refs] + ["GBM_END"]})
    for name, case, category, contains in negatives():
        add(name, case, {"expected_error": True, "error_category": category,
                         "engine_diagnostic": {"contains": contains, "demonstrates_category": True}})
    files["manifest.json"] = json.dumps({
        "schema_version": 1, "corpus_version": "viscoplasticity-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": " ".join(__doc__.split("Tolerances, ")[1].split()),
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done", "cases": entries}, indent=1) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
