"""`FLUAGE NORTON` in PASAPAS, on unit bars, squares, rings and cubes."""
import math

import closed_forms as cf
from common import Case as Lines, num, prog

E, NU = 1000.0, 0.3
G, BULK = E / (2 * (1 + NU)), E / (3 * (1 - 2 * NU))
SPACES = ("BARR", "PLANCONT", "PLANDEFO", "AXIS", "TRID")
ELASTIC = "'MECANIQUE' 'ELASTIQUE' 'ISOTROPE'"
# What backward Euler integrates exactly, with PRECISION at 1e-10.
SURE = 1e-8


def norton(a, n, m, smax=10.0, young=E):
    return f"'YOUN' {num(young)} 'NU' {NU} 'AF1' {num(a)} 'AF2' {num(n)} 'AF3' {num(m)} 'SMAX' {num(smax)}"


class Case(Lines):
    """Pulled along one axis on the face `FACE`, the opposite faces held, the other
    sides free."""

    def __init__(self, space, material):
        super().__init__()
        self.space = space
        model = f"{ELASTIC} 'FLUAGE' 'NORTON'"
        if space == "BARR":
            self.add("'OPTI' 'DIME' 3 'ELEM' 'SEG2' ;", "A = 0. 0. 0. ; B = 1. 0. 0. ;", "V = 'DROI' 1 A B ;",
                     f"MO = 'MODE' V {model} 'BARR' ;", f"MA = 'MATE' MO {material} 'SECT' 1. ;",
                     "CL = ('BLOQ' 'UX' A) 'ET' ('BLOQ' 'UY' V) 'ET' ('BLOQ' 'UZ' V) ;", "FACE = B ; TIP = B ;")
        elif space == "TRID":
            self.add("'OPTI' 'DIME' 3 'ELEM' 'CUB8' ;", "A = 0. 0. 0. ; B = 1. 0. 0. ;", "L = 'DROI' 1 A B ;",
                     "V = (L 'TRAN' 1 (0. 1. 0.)) 'VOLU' 'TRAN' 1 (0. 0. 1.) ;",
                     "H0 = 'POIN' V 'PLAN' A (0. 1. 0.) (0. 0. 1.) 1.E-6 ;",
                     "HY = 'POIN' V 'PLAN' A B (0. 0. 1.) 1.E-6 ;", "HZ = 'POIN' V 'PLAN' A B (0. 1. 0.) 1.E-6 ;",
                     "HX = 'POIN' V 'PLAN' B (1. 1. 0.) (1. 0. 1.) 1.E-6 ;",
                     f"MO = 'MODE' V {model} ;", f"MA = 'MATE' MO {material} ;",
                     "CL = ('BLOQ' 'UX' H0) 'ET' ('BLOQ' 'UY' HY) 'ET' ('BLOQ' 'UZ' HZ) ;",
                     "FACE = ('ENVE' V) 'ELEM' 'APPUYE' 'STRICTEMENT' HX ; TIP = 'POIN' HX 'PROC' B ;")
        else:
            mode = {"PLANCONT": "'PLAN' 'CONT'", "PLANDEFO": "'PLAN' 'DEFO'", "AXIS": "'AXIS'"}[space]
            across, along = ("UR", "UZ") if space == "AXIS" else ("UX", "UY")
            side, tip = (3, "(1. 1.)") if space == "AXIS" else (2, "B")
            self.add(f"'OPTI' 'DIME' 2 'ELEM' 'QUA4' 'MODE' {mode} ;", "A = 0. 0. ; B = 1. 0. ;", "L = 'DROI' 1 A B ;",
                     "V = L 'TRAN' 1 (0. 1.) ;", f"MO = 'MODE' V {model} ;", f"MA = 'MATE' MO {material} ;",
                     f"CL = ('BLOQ' '{across}' ('COTE' 4 V)) 'ET' ('BLOQ' '{along}' L) ;",
                     f"FACE = 'COTE' {side} V ; TIP = 'POIN' FACE 'PROC' {tip} ;")

    displacement = property(lambda self: "UZ" if self.space == "AXIS" else "UX")
    stress = property(lambda self: {"BARR": "EFFX", "AXIS": "SMZZ"}.get(self.space, "SMXX"))

    def solve(self, loading, times, *settings, blocks="CL"):
        return self.add("TAB = 'TABL' ;", "TAB . 'MODELE' = MO ;", "TAB . 'CARACTERISTIQUES' = MA ;",
                        f"TAB . 'BLOCAGES_MECANIQUES' = {blocks} ;", f"TAB . 'CHARGEMENT' = {loading} ;",
                        f"TAB . 'TEMPS_CALCULES' = {prog(times)} ;", "TAB . 'PRECISION' = 1.E-10 ;",
                        *settings, "PASAPAS TAB ;")

    def strained(self, history, times):
        """Imposed axial strain following `history`."""
        t, v = zip(*history)
        self.add(f"CB = 'BLOQ' '{self.displacement}' FACE ;")
        return self.solve(f"'CHAR' 'DIMP' ('DEPI' CB 1.) ('EVOL' 'MANU' {prog(t)} {prog(v)})", times, blocks="CL 'ET' CB")

    def stressed(self, history, times, *settings):
        """Axial traction following `history`."""
        t, v = zip(*history)
        load = "'FORC' 'FX' 1. B" if self.space == "BARR" else "'PRES' 'MASS' MO -1. FACE"
        return self.add(f"F = {load} ;").solve(f"'CHAR' 'MECA' F ('EVOL' 'MANU' {prog(t)} {prog(v)})", times, *settings)

    def held(self, components, strain, times):
        """The whole boundary moved by `strain`, each component being a coordinate
        (1, 2, 3) or nothing (0)."""
        surface = "'ENVE'" if self.space == "TRID" else "'CONT'"
        names = " ".join(f"'{c}'" for c, _ in components)
        moves = " 'ET' ".join(f"('NOMC' '{c}' ('COOR' {k} BORD) 'NATU' 'DIFFUS')" if k else
                              f"('MANU' 'CHPO' BORD 1 '{c}' 0. 'NATU' 'DIFFUS')" for c, k in components)
        self.add(f"BORD = {surface} V ; CB = 'BLOQ' {names} BORD ;", f"D = {moves} ;")
        return self.solve(f"'CHAR' 'DIMP' ('DEPI' CB D) ('EVOL' 'MANU' {prog([0., times[-1]])}"
                          f" {prog([strain, strain])})", times, blocks="CB")

    def reads(self, name, expr, value, formula, bound, unit):
        """`bound` is absolute, on top of `SURE` of the value."""
        return self.out(name, expr, value, formula, bound / SURE, unit, SURE)

    def field(self, table, k, comp, value, formula, bound, unit="Pa"):
        """Both extremes at step `k`: the state is homogeneous."""
        for end, op in (("lo", "MINI"), ("hi", "MAXI")):
            self.reads(f"{comp.lower()}{k}_{end}", f"'{op}' ('EXCO' (TAB . '{table}' . {k}) '{comp}')", value, formula, bound, unit)

    def stresses(self, k, value, formula, bound, comp=None):
        self.field("CONTRAINTES", k, comp or self.stress, value, formula, bound)

    def crept(self, k, value, formula, bound):
        self.field("VARIABLES_INTERNES", k, "EPSE", value, formula, bound, "1")

    def tip(self, k, value, formula, bound):
        self.reads(f"e{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) '{self.displacement}' TIP", value, formula, bound, "1")


# --- constant stress ---------------------------------------------------------

def creep(space, a, n, m, s=3.0, end=8.0, young=E):
    """`e(t) = s/E + A s^n t^m`, whatever the steps."""
    times = [0.0, 0.01 * end, 0.3 * end, end]
    c = Case(space, norton(a, n, m, young=young)).stressed([(0.0, s), (end, s)], times)
    for i, t in enumerate(times):
        p = cf.creep(a, n, m, s, t)
        c.tip(i, s / young + p, "s/E + AF1 s^AF2 t^AF3", SURE * s / young)
        c.stresses(i, s, "equilibrium", SURE * s)
        c.crept(i, p, "AF1 s^AF2 t^AF3", SURE * s / young)
    if space == "TRID":
        c.reads("lateral", "'MINI' ('EXCO' (TAB . 'DEPLACEMENTS' . 3) 'UY')", -NU * s / young - p / 2,
                "-NU s/E - p/2: creep keeps the volume", SURE * s / young, "1")
        c.field("DEFORMATIONS_INELASTIQUES", 3, "EPXX", p, "p", SURE * s / young, "1")
    return c


def biaxial():
    """Plane stress, equal tractions: `J = s`, each side takes half of `p`."""
    a, n, m, s, times = 1e-4, 3.0, 0.5, 3.0, [0.0, 1.0, 5.0]
    c = Case("PLANCONT", norton(a, n, m))
    c.add("F = ('PRES' 'MASS' MO -1. FACE) 'ET' ('PRES' 'MASS' MO -1. ('COTE' 3 V)) ;")
    c.solve(f"'CHAR' 'MECA' F ('EVOL' 'MANU' {prog([0., 5.])} {prog([s, s])})", times)
    for i, t in enumerate(times):
        p = cf.creep(a, n, m, s, t)
        c.tip(i, (1 - NU) * s / E + p / 2, "(1 - NU) s/E + p/2", SURE * s / E)
        c.stresses(i, s, "equilibrium", SURE * s, comp="SMYY")
        c.field("DEFORMATIONS_INELASTIQUES", i, "EPZZ", -p, "-p: creep keeps the volume", SURE * s / E, "1")
    return c


def stepped(space, second, m):
    """The stress changes at once: the rate goes on from the strain, not from the time."""
    a, n, first, half, turn = 1e-4, 3.0, 3.0, 2.0, 1e-6
    c = Case(space, norton(a, n, m)).stressed(
        [(0.0, first), (half, first), (half + turn, second), (2 * half, second)], [0.0, half, half + turn, 2 * half])
    p = cf.two_levels(a, n, m, first, half, abs(second), half)
    # Over the turn, the flow at the larger stress.
    slack = 2 * p * turn / half + SURE * first / E
    if second > 0:
        c.tip(3, second / E + p, "s2/E + ((A s1^n)^(1/m) t1 + (A s2^n)^(1/m) t2)^m", slack)
    c.crept(3, p, "((A s1^n)^(1/m) t1 + (A s2^n)^(1/m) t2)^m: strain hardening", slack)
    return c


def reversed_creep():
    """The stress changes sign: the strain comes back, `p` goes on."""
    a, n, m, s, half, turn = 1e-4, 3.0, 1.0, 3.0, 2.0, 1e-6
    c = Case("PLANCONT", norton(a, n, m)).stressed(
        [(0.0, s), (half, s), (half + turn, -s), (2 * half + turn, -s)], [0.0, half, half + turn, 2 * half + turn])
    p = cf.creep(a, n, m, s, half)
    slack = 2 * p * turn / half + SURE * s / E
    c.tip(3, -s / E, "-s/E: opposite flows cancel", slack)
    c.crept(3, 2 * p, "2 AF1 s^AF2 t", slack)
    return c


def unloaded():
    a, n, m, s = 1e-4, 3.0, 0.5, 3.0
    c = Case("TRID", norton(a, n, m)).stressed([(0.0, s), (2.0, s), (2.000001, 0.0), (50.0, 0.0)],
                                              [0.0, 2.0, 2.000001, 50.0])
    p = cf.creep(a, n, m, s, 2.0)
    for i in (2, 3):
        c.tip(i, p, "AF1 s^AF2 t1^AF3: what crept stays", 1e-6 * p + SURE * s / E)
    return c


# --- constant strain ---------------------------------------------------------

def marched(start, modulus, a, n, m, count=2000, left=0.3):
    """Times until `left` of the stress, the stress then at a given step, and a
    bound on the error of backward Euler there.

    On `y' = f(y)` with `f` decreasing, that error is at most half a step times the
    change of `y'`, here with 10 percent more for the second order."""
    end = cf.relaxation_time(start, modulus, a, n, m, left * start)
    step, speed = end / count, (a * start**n) ** (1 / m)

    def at(i):
        s = cf.relaxed(start, modulus, a, n, m, i * step)
        p = (start - s) / modulus
        return s, modulus * m * p ** (1 - 1 / m) * 0.55 * step * speed
    return [i * step for i in range(count + 1)], at


FORMULA = {(1.0, 1.0): "s0 exp(-E AF1 t)", (3.0, 1.0): "(s0^(1-n) + (n-1) E AF1 t)^(1/(1-n))",
           (24.0, 1.0): "(s0^(1-n) + (n-1) E AF1 t)^(1/(1-n))", (0.5, 1.0): "(s0^(1-n) + (n-1) E AF1 t)^(1/(1-n))"}


def relaxation(space, a, n, m, strain=3e-3):
    """Uniaxial stress under a held strain."""
    times, at = marched(E * strain, E, a, n, m)
    c = Case(space, norton(a, n, m)).strained([(0.0, strain), (times[-1], strain)], times)
    c.stresses(0, E * strain, "E e", SURE * E * strain)
    for i in (500, 1000, 2000):
        s, bound = at(i)
        c.stresses(i, s, FORMULA.get((n, m), "t(s), the integral of dp / (rate of p)"), bound)
        c.crept(i, strain - s / E, "e - s/E", bound / E)
    if space == "BARR":
        c.reads("reaction", "'EXTR' (TAB . 'REACTIONS' . 2000) 'FX' B", s, "the stress left, on a unit section", bound, "N")
    return c


def sheared(space, a, n, m, strain=3e-3):
    """Pure shear: `J = sqrt(3) |SMXY|` relaxes with `3 G` for modulus."""
    start = math.sqrt(3) * G * strain
    times, at = marched(start, 3 * G, a, n, m)
    components = [("UX", 2), ("UY", 0)] + ([("UZ", 0)] if space == "TRID" else [])
    c = Case(space, norton(a, n, m)).held(components, strain, times)
    c.stresses(0, G * strain, "G g", SURE * start, comp="SMXY")
    for i in (500, 2000):
        s, bound = at(i)
        c.stresses(i, s / math.sqrt(3), "J/sqrt(3), J' = -3 G p'", bound, comp="SMXY")
        c.crept(i, (start - s) / (3 * G), "(J0 - J)/(3 G)", bound / (3 * G))
    return c


def confined(space, a, n, m, strain=3e-3):
    """Strains imposed on every side: the mean stress stays, `J` relaxes with `3 G`."""
    start = 2 * G * strain
    times, at = marched(start, 3 * G, a, n, m)
    components, volume, parts = {
        "TRID": ([("UX", 1), ("UY", 0), ("UZ", 0)], 1, (("SMXX", 2 / 3), ("SMYY", -1 / 3), ("SMZZ", -1 / 3))),
        "PLANDEFO": ([("UX", 1), ("UY", 2)], 2, (("SMXX", 1 / 3), ("SMYY", 1 / 3), ("SMZZ", -2 / 3))),
        "AXIS": ([("UR", 1), ("UZ", 0)], 2, (("SMRR", 1 / 3), ("SMTT", 1 / 3), ("SMZZ", -2 / 3)))}[space]
    c = Case(space, norton(a, n, m)).held(components, strain, times)
    for i in (0, 500, 2000):
        s, bound = at(i) if i else (start, SURE * start)
        for comp, share in parts:
            c.stresses(i, BULK * volume * strain + share * s, "mean stress + its share of J", bound, comp=comp)
    return c


def cooled():
    """A held bar cooled at once: the thermal stress relaxes."""
    alpha, drop, a = 1e-5, 300.0, 1e-3
    start = E * alpha * drop
    times, at = marched(start, E, a, 1.0, 1.0)
    c = Case("BARR", f"{norton(a, 1.0, 1.0)} 'ALPH' {num(alpha)}")
    c.add("T1 = 'MANU' 'CHPO' V 1 'T' 1. 'NATU' 'DIFFUS' ; CB = 'BLOQ' 'UX' B ;")
    c.solve(f"'CHAR' 'T' T1 ('EVOL' 'MANU' {prog([0., times[-1]])} {prog([-drop, -drop])})", times,
            "TAB . 'TALPHA_REFERENCE' = 0. ;", blocks="CL 'ET' CB")
    for i in (500, 2000):
        s, bound = at(i)
        c.stresses(i, s, "E ALPH dT exp(-E AF1 t)", bound)
    return c


# --- constant strain rate ----------------------------------------------------

def loading():
    """`AF2 = AF3 = 1`, from rest: an exponential towards `v / AF1`."""
    a, speed = 1e-3, 1e-3
    step = 1 / (E * a) / 1000
    times = [i * step for i in range(3001)]
    c = Case("PLANCONT", norton(a, 1.0, 1.0)).strained([(0.0, 0.0), (times[-1], speed * times[-1])], times)
    for i in (500, 1000, 3000):
        c.stresses(i, speed / a * -math.expm1(-i / 1000), "v/AF1 (1 - exp(-E AF1 t))", 0.55 * step * E * speed)
    return c


def steady(space, n):
    """The asymptote: all the strain rate flows. In plane strain nothing flows
    across, so that `J = sqrt(3)/2 s` and `dp = 2/sqrt(3) de`."""
    a, speed, end = 1e-4, 1e-3, 400.0
    factor = 2 / math.sqrt(3) if space == "PLANDEFO" else 1.0
    level = factor * (factor * speed / a) ** (1 / n)
    c = Case(space, norton(a, n, 1.0)).strained([(0.0, 0.0), (end, speed * end)], [2.0 * i for i in range(201)])
    if space == "PLANDEFO":
        c.stresses(200, level / 2, "SMXX/2: no deviator across", SURE * level, comp="SMZZ")
    c.stresses(200, level, "2/sqrt(3) (2 v/(sqrt(3) AF1))^(1/AF2)" if factor > 1 else "(v/AF1)^(1/AF2)", SURE * level)
    return c


# --- limits ------------------------------------------------------------------

def hydrostatic(space):
    strain = 2e-3
    parts, comps = {"TRID": ([("UX", 1), ("UY", 2), ("UZ", 3)], ("SMXX", "SMYY", "SMZZ")),
                    "AXIS": ([("UR", 1), ("UZ", 2)], ("SMRR", "SMZZ", "SMTT"))}[space]
    c = Case(space, norton(1e-3, 1.0, 1.0)).held(parts, strain, [0.0, 1.0, 1000.0])
    for i in (0, 2):
        for comp in comps:
            c.stresses(i, 3 * BULK * strain, "3 (bulk modulus) e", SURE, comp=comp)
        c.crept(i, 0.0, "J = 0", 1e-14)
    return c


def at_rest(a, s):
    """No stress, or no amplitude: Hooke only."""
    c = Case("PLANCONT", norton(a, 3.0, 0.5)).stressed([(0.0, s), (1e6, s)], [0.0, 1.0, 1e6])
    c.tip(2, s / E, "Hooke", 1e-14)
    c.crept(2, 0.0, "nothing creeps", 1e-14)
    return c


def huge_step(space, n):
    """One step of 1e12: `s + E AF1 h s^n = E e`, the equation of the scheme, has one
    root, close to zero."""
    a, h, start = 1e-3, 1e12, 3.0
    low, high = -100.0, math.log(start)
    for _ in range(200):
        z = 0.5 * (low + high)
        low, high = (z, high) if math.exp(z) + E * a * h * math.exp(n * z) < start else (low, z)
    c = Case(space, norton(a, n, 1.0)).strained([(0.0, start / E), (h, start / E)], [0.0, h])
    c.stresses(1, math.exp(low), "root of s + E AF1 h s^AF2 = E e", SURE * start)
    c.crept(1, (start - math.exp(low)) / E, "e - s/E", SURE * start / E)
    return c


def archived():
    a, n, m, s, end = 1e-4, 3.0, 0.5, 3.0, 5.0
    c = Case("PLANCONT", norton(a, n, m))
    c.add("F = 'PRES' 'MASS' MO -1. FACE ;", "'OPTI' 'SAUV' 'norton.sauv' ;", "'SAUV' MO MA CL F TIP ;",
          "MO = 0 ; MA = 0 ; CL = 0 ; F = 0 ; TIP = 0 ;", "'OPTI' 'REST' 'norton.sauv' ;", "'REST' ;")
    c.solve(f"'CHAR' 'MECA' F ('EVOL' 'MANU' {prog([0., end])} {prog([s, s])})", [0.0, 1.0, end])
    p = cf.creep(a, n, m, s, end)
    c.tip(2, s / E + p, "s/E + AF1 s^AF2 t^AF3", SURE * s / E)
    c.crept(2, p, "AF1 s^AF2 t^AF3", SURE * s / E)
    return c


def archived_results():
    """What PASAPAS gives goes through a file as well."""
    a, n, m, s, end = 1e-4, 3.0, 0.5, 3.0, 5.0
    c = Case("TRID", norton(a, n, m)).stressed([(0.0, s), (end, s)], [0.0, 1.0, end])
    c.add("S = TAB . 'CONTRAINTES' . 2 ; P = TAB . 'VARIABLES_INTERNES' . 2 ;", "'OPTI' 'SAUV' 'norton.sauv' ;",
          "'SAUV' S P ;", "S = 0 ; P = 0 ;", "'OPTI' 'REST' 'norton.sauv' ;", "'REST' ;")
    c.reads("stress", "'MAXI' ('EXCO' S 'SMXX')", s, "equilibrium", SURE * s, "Pa")
    return c.reads("crept", "'MINI' ('EXCO' P 'EPSE')", cf.creep(a, n, m, s, end), "AF1 s^AF2 t^AF3", SURE * s / E, "1")


# --- refusals ----------------------------------------------------------------

def square(words, *extra, mode="'PLAN' 'CONT'"):
    return Lines(f"'OPTI' 'DIME' 2 'ELEM' 'QUA4' 'MODE' {mode} ;", "V = ('DROI' 1 (0. 0.) (1. 0.)) 'TRAN' 1 (0. 1.) ;",
                 f"MO = 'MODE' V {words} ;", *extra)


def negatives():
    absent, law = "NON DISPONIBLE", f"{ELASTIC} 'FLUAGE' 'NORTON'"
    for name in ("BLACKBURN", "POLYNOMIAL", "LEMAITRE", "RCCMR_316", "CERAMIQUE"):
        yield f"neg_norton_law_{name.lower()}", square(f"{ELASTIC} 'FLUAGE' '{name}'"), "unsupported", [absent, name[:4]]
    for name, words, word in (("orthotrope", "'MECANIQUE' 'ELASTIQUE' 'ORTHOTROPE' 'FLUAGE' 'NORTON'", "FLUA"),
                              ("after_plastique", f"{ELASTIC} 'PLASTIQUE' 'PARFAIT' 'FLUAGE' 'NORTON'", "FLUA"),
                              ("plastique", f"{law} 'PLASTIQUE' 'PARFAIT'", "PLAS"),
                              ("viscoplastique", f"{law} 'VISCOPLASTIQUE' 'PARFAIT'", "VISC")):
        yield f"neg_norton_{name}", square(words), "contradiction", ["MODELE", word]
    yield "neg_norton_fourier", square(law, mode="'FOUR' 1"), "unsupported", [absent, "FOUR"]
    for shape in ("POUT", "TIMO"):
        yield (f"neg_norton_{shape.lower()}", Lines("'OPTI' 'DIME' 3 'ELEM' 'SEG2' ;", "V = 'DROI' 1 (0. 0. 0.) (1. 0. 0.) ;",
                                                    f"MO = 'MODE' V {law} '{shape}' ;"), "unsupported", [absent, "FLUAGE pour"])
    yield ("neg_norton_coq2", Lines("'OPTI' 'DIME' 2 'ELEM' 'SEG2' 'MODE' 'AXIS' ;", "V = 'DROI' 1 (1. 0.) (1. 1.) ;",
                                    f"MO = 'MODE' V {law} 'COQ2' ;"), "unsupported", [absent, "FLUAGE pour COQ2"])
    for shape, kind in (("COQ4", "QUA4"), ("DKT", "TRI3")):
        yield (f"neg_norton_{shape.lower()}", Lines(f"'OPTI' 'DIME' 3 'ELEM' '{kind}' ;",
                                                    "V = ('DROI' 1 (0. 0. 0.) (1. 0. 0.)) 'TRAN' 1 (0. 1. 0.) ;",
                                                    f"MO = 'MODE' V {law} '{shape}' ;"), "unsupported", [absent, f"FLUAGE pour {shape}"])
    yield "neg_norton_poreux", square("'POREUX' 'FLUAGE' 'NORTON'", mode="'PLAN' 'DEFO'"), "unsupported", [absent, "FLUA"]

    good = norton(1e-4, 3.0, 0.5)

    def driven(material, *settings):
        return Case("PLANCONT", material).stressed([(0.0, 3.0), (1.0, 3.0)], [0.0, 1.0], *settings)

    for name, old, new in (("af1_negative", "'AF1' 0.0001", "'AF1' -1.E-4"), ("af2_zero", "'AF2' 3.0", "'AF2' 0."),
                           ("af2_negative", "'AF2' 3.0", "'AF2' -3."), ("af3_zero", "'AF3' 0.5", "'AF3' 0."),
                           ("af3_negative", "'AF3' 0.5", "'AF3' -0.5"), ("smax_zero", "'SMAX' 10.0", "'SMAX' 0."),
                           ("young_zero", "'YOUN' 1000.0", "'YOUN' 0."), ("poisson_half", "'NU' 0.3", "'NU' 0.5")):
        assert good.count(old) == 1, name
        yield f"neg_norton_{name}", driven(good.replace(old, new)), "invalid_parameter", ["VALEUR", old.split("'")[1]]
    for name in ("AF1", "AF2", "AF3", "SMAX"):
        words = good.split()
        at = words.index(f"'{name}'")
        del words[at:at + 2]
        yield (f"neg_norton_no_{name.lower()}", driven(" ".join(words)), "missing_parameter", ["MODELE", f"parametre {name} absent"])
    yield "neg_norton_unknown", driven(f"{good} 'AF4' 1."), "invalid_parameter", ["MODELE", "AF4", "inconnu"]
    curve = "EV = 'EVOL' 'MANU' 'T' ('PROG' 0. 1.) 'AF1' ('PROG' 1.E-4 2.E-4) ;"
    yield ("neg_norton_variable", square(law, curve, f"MA = 'MATE' MO {good.replace(num(1e-4), 'EV')} ;"), "unsupported",
           [absent, "AF1", "variable"])
    yield "neg_norton_dynamic", driven(good + " 'RHO' 1.", "TAB . 'DYNAMIQUE' = VRAI ;"), "unsupported", [absent, "FLUAGE", "DYNAMIQUE"]
    yield ("neg_norton_large", driven(good, "TAB . 'GRANDS_DEPLACEMENTS' = VRAI ;"), "unsupported",
           [absent, "GRANDS_DEPLACEMENTS avec FLUAGE"])
    yield ("neg_norton_ktan", square(law, f"MA = 'MATE' MO {good} ;", "S = 'ZERO' MO 'CONTRAIN' ;", "K = 'KTAN' MO S MA ;"),
           "unsupported", [absent, "KTAN"])
    start = "TAB . 'VARIABLES_INTERNES' = 'TABL' ; TAB . 'VARIABLES_INTERNES' . 0 = 'ZERO' MO 'VARINTER' ;"
    yield "neg_norton_initial_state", driven(good, start), "unsupported", [absent, "etat initial"]


# --- list --------------------------------------------------------------------

def cases():
    for space in SPACES:
        low = space.lower()
        if space != "PLANDEFO":
            yield f"no_creep_linear_{low}", creep(space, 1e-4, 3.0, 1.0)
            yield f"no_creep_primary_{low}", creep(space, 1e-4, 5.0, 1 / 3)
            yield f"no_relax_exponential_{low}", relaxation(space, 1e-3, 1.0, 1.0)
            yield f"no_relax_power_{low}", relaxation(space, 1e-4, 3.0, 1.0)
            yield f"no_relax_primary_{low}", relaxation(space, 1e-4, 1.0, 0.5)
        yield f"no_steady_{low}", steady(space, 5.0)
    yield "no_creep_tertiary", creep("PLANCONT", 1e-4, 3.0, 2.0)
    yield "no_creep_viscous", creep("TRID", 1e-3, 1.0, 1.0)
    yield "no_creep_biaxial", biaxial()
    yield "no_creep_stepped_up", stepped("BARR", 4.0, 0.5)
    yield "no_creep_stepped_down", stepped("TRID", 1.5, 0.5)
    yield "no_creep_stepped_tertiary", stepped("AXIS", 4.0, 2.0)
    yield "no_creep_stepped_reversed", stepped("PLANCONT", -4.0, 0.5)
    yield "no_creep_reversed", reversed_creep()
    yield "no_creep_unloaded", unloaded()
    yield "no_relax_root", relaxation("BARR", 1e-3, 0.5, 1.0)
    yield "no_relax_primary_power", relaxation("BARR", 1e-4, 3.0, 0.5)
    yield "no_relax_thermal", cooled()
    for space in ("PLANCONT", "PLANDEFO", "TRID"):
        yield f"no_shear_exponential_{space.lower()}", sheared(space, 1e-3, 1.0, 1.0)
        yield f"no_shear_primary_{space.lower()}", sheared(space, 1e-4, 3.0, 0.5)
    for space in ("PLANDEFO", "AXIS", "TRID"):
        yield f"no_confined_power_{space.lower()}", confined(space, 1e-4, 5.0, 1.0)
        yield f"no_confined_primary_{space.lower()}", confined(space, 1e-4, 1.0, 0.5)
    yield "no_loading", loading()
    yield "no_hydrostatic_axis", hydrostatic("AXIS")
    yield "no_hydrostatic_trid", hydrostatic("TRID")
    yield "no_unloaded_at_rest", at_rest(1e-4, 0.0)
    yield "no_null_amplitude", at_rest(0.0, 3.0)
    # A steel in SI units: 100 MPa over ten years.
    yield "no_extreme_si", creep("TRID", 1e-70, 7.0, 1.0, s=1e8, end=3.15576e8, young=2e11)
    yield "no_extreme_steep", creep("PLANCONT", 1e-14, 24.0, 0.2)
    yield "no_extreme_steep_relax", relaxation("BARR", 1e-14, 24.0, 1.0)
    yield "no_extreme_step_linear", huge_step("BARR", 1.0)
    yield "no_extreme_step_power", huge_step("TRID", 7.0)
    yield "no_archive", archived()
    yield "no_archive_results", archived_results()
