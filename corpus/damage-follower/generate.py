#!/usr/bin/env python3
"""Scalar damage (Mazars) and follower loads in PASAPAS.

Units SI. References come from closed_forms.py, never from an engine run.
Tolerances, fixed before the first run: PRECISION is 1e-10, so exact states are
asked to 1e-8 of their value plus 1e-8 of the scale of the case. The two
cantilevers compare a plane-stress solid with a beam: 5e-3, well over the
(h/L)^2 = 1e-4 that shear and extension bring, and over the mesh error.
"""
import hashlib
import json
import math
from pathlib import Path

import closed_forms as cf

HERE = Path(__file__).resolve().parent
RTOL = 1e-8
E, NU, K0 = cf.E, cf.NU, cf.K0
SECT = 0.01


def num(x):
    s = repr(float(x))
    return (s.replace("e", ".e") if "e" in s and "." not in s else s).upper()


def prog(values):
    return "('PROG' " + " ".join(num(v) for v in values) + ")"


class Case:
    def __init__(self):
        self.lines, self.refs = [], {}

    def add(self, *lines):
        self.lines += lines
        return self

    def out(self, name, expr, value, unit, formula, scale, rtol=RTOL):
        self.add(f"V_{name} = {expr} ;",
                 f"'MESS' 'GBM {name} =' ('CHAI' 'FORMAT' '(E23.15)' V_{name}) ;")
        self.refs[name] = {"value": value, "unit": unit, "formula": formula, "rtol": rtol,
                           "atol": rtol * scale}

    def extremes(self, name, field, comp, *rest, factor=1.0):
        times = "" if factor == 1.0 else f" * {num(factor)}"
        for end, op in (("lo", "MINI"), ("hi", "MAXI")):
            self.out(f"{name}_{end}", f"('{op}' ('EXCO' {field} '{comp}')){times}", *rest)

    def solve(self, model, material, blocks, times, *settings):
        self.add("TAB = 'TABL' ;", f"TAB . 'MODELE' = {model} ;", f"TAB . 'CARACTERISTIQUES' = {material} ;",
                 f"TAB . 'BLOCAGES_MECANIQUES' = {blocks} ;", f"TAB . 'TEMPS_CALCULES' = {prog(times)} ;",
                 "TAB . 'PRECISION' = 1.E-10 ;", *settings, "PASAPAS TAB ;")


# --- damage ------------------------------------------------------------------

def mazars(k0=K0, at=cf.AT, bt=cf.BT, beta=None, start="KTR0"):
    law = (f"'YOUN' {num(E)} 'NU' {NU} '{start}' {num(k0)} 'ATRA' {num(at)} 'BTRA' {num(bt)} "
           f"'ACOM' {num(cf.AC)} 'BCOM' {num(cf.BC)}")
    return law if beta is None else f"{law} 'BETA' {num(beta)}"


ELASTIC = "'MECANIQUE' 'ELASTIQUE'"
DAMAGED = "'MECANIQUE' 'ELASTIQUE' 'ENDOMMAGEMENT' 'MAZARS'"


def bar(n=1, law=None, word=DAMAGED):
    c = Case()
    return c.add("'OPTI' 'DIME' 3 'ELEM' 'SEG2' ;", "P1 = 0. 0. 0. ;", "P2 = 2. 0. 0. ;",
                 f"LIG = 'DROI' {n} P1 P2 ;", f"MO = 'MODE' LIG {word} 'BARR' ;",
                 f"MA = 'MATE' MO {law or mazars()} 'SECT' {SECT} ;", "CL1 = 'BLOQ' 'UX' P1 ;",
                 "CL2 = 'BLOQ' 'UX' P2 ;", "CYZ = ('BLOQ' 'UY' LIG) 'ET' ('BLOQ' 'UZ' LIG) ;")


def driven(values, blocked="CL2"):
    times = [float(i) for i in range(len(values) + 1)]
    return (f"TAB . 'CHARGEMENT' = 'CHAR' 'DIMP' ('DEPI' {blocked} 1.) "
            f"('EVOL' 'MANU' {prog(times)} {prog([0.0, *values])}) ;")


def steps(values):
    return [float(i + 1) for i in range(len(values))]


def state(c, k, stress, why, comp="EFFX", factor=1.0):
    s, d, y = stress
    c.extremes(f"s{k}", f"(TAB . 'CONTRAINTES' . {k})", comp, s, "Pa", why, E * K0, factor=factor)
    c.extremes(f"d{k}", f"(TAB . 'VARIABLES_INTERNES' . {k})", "D", d, "1", "1 - s / (C e)", 1.0)
    c.out(f"y{k}", f"'MAXI' ('EXCO' (TAB . 'VARIABLES_INTERNES' . {k}) 'KAPP')", y, "1",
          "max(KTR0, largest equivalent strain)", K0)


TENSION = [0.5e-4, 1e-4, 1.5e-4, 3e-4, 1e-3, 4e-3]
CYCLE = [1.5e-4, 3e-4, 0.5e-4, 0.0, 2e-4, 3e-4, 6e-4]
COMPRESSION = [-2e-4, -5e-4, -1e-3, -4e-3, -1e-3, -9e-3]


def along(e):
    """Equivalent strain of simple tension or compression."""
    return max(e, -math.sqrt(2) * NU * e)


def bar_path(n, strains, tension, why, **law):
    c = bar(n, mazars(**law))
    c.solve("MO", "MA", "CL1 'ET' CL2 'ET' CYZ", steps(strains), driven([2 * e for e in strains]))
    law.pop("start", None)
    for k, s in enumerate(cf.history(strains, along, lambda e: E * e, tension, **law), 1):
        state(c, k, s, why, factor=1 / SECT)
        c.out(f"r{k}", f"'EXTR' (TAB . 'REACTIONS' . {k}) 'FX' P2", s[0] * SECT, "N", "SECT s", E * K0 * SECT)
    return c


def bar_stretched():
    """Far past the peak in large displacements, up to a stretch of about 4.6."""
    strains = [0.5e-4, 1e-4, 1.5e-4, 1e-3, 0.1, 10.0]
    c = bar(2)
    c.solve("MO", "MA", "CL1 'ET' CL2 'ET' CYZ", steps(strains), LARGE,
            driven([2 * (math.sqrt(1 + 2 * e) - 1) for e in strains]))
    for k, s in enumerate(cf.stretched(strains), 1):
        state(c, k, s, "sqrt(1 + 2 KTR0) times the stress of small strains", factor=1 / SECT)
    return c


def solid(space, law=None, elem=None, n=2):
    """A unit block, CB, CL, CD: no normal move at y = 0, x = 0, z = 0; the faces
    HAUT and DROITE are opposite to the first two."""
    c = Case()
    if space == "TRID":
        c.add(f"'OPTI' 'DIME' 3 'ELEM' '{elem or 'CUB8'}' ;", "A = 0. 0. 0. ;", "B = 1. 0. 0. ;",
              f"AB = 'DROI' {n} A B ;", f"S = AB 'TRAN' {n} (0. 1. 0.) ;", f"V = S 'VOLU' 'TRAN' {n} (0. 0. 1.) ;")
        c.add("BAS = 'POIN' V 'PLAN' A B (0. 0. 1.) 1.E-6 ;", "GAUCHE = 'POIN' V 'PLAN' A (0. 1. 0.) (0. 0. 1.) 1.E-6 ;",
              "FOND = 'POIN' V 'PLAN' A B (0. 1. 0.) 1.E-6 ;", "PH = 1. 1. 1. ;",
              "HAUT = 'POIN' V 'PLAN' (0. 1. 0.) PH (0. 1. 1.) 1.E-6 ;",
              "DROITE = 'POIN' V 'PLAN' B PH (1. 1. 0.) 1.E-6 ;", "AVANT = 'POIN' V 'PLAN' (0. 0. 1.) PH (1. 0. 1.) 1.E-6 ;",
              "PC = V 'POIN' 'PROC' PH ;")
        first = "(('BLOQ' 'UZ' FOND) 'ET' ('BLOQ' 'UY' BAS) 'ET' ('BLOQ' 'UX' GAUCHE))"
    else:
        mode = {"PLANCONT": "'PLAN' 'CONT'", "PLANDEFO": "'PLAN' 'DEFO'", "AXIS": "'AXIS'"}[space]
        c.add(f"'OPTI' 'DIME' 2 'ELEM' '{elem or 'QUA4'}' 'MODE' {mode} ;", "A = 0. 0. ;", "B = 1. 0. ;",
              f"BAS = 'DROI' {n} A B ;", f"V = BAS 'TRAN' {n} (0. 1.) ;", "DROITE = 'COTE' 2 V ;",
              "HAUT = 'COTE' 3 V ;", "GAUCHE = 'COTE' 4 V ;", "PC = V 'POIN' 'PROC' (1. 1.) ;")
        x, y = ("UR", "UZ") if space == "AXIS" else ("UX", "UY")
        first = f"(('BLOQ' '{y}' BAS) 'ET' ('BLOQ' '{x}' GAUCHE))"
    c.add(f"CS = {first} ;", f"MO = 'MODE' V {DAMAGED if law else ELASTIC} ;",
          f"MA = 'MATE' MO {law or soft()} ;")
    return c


def solid_tension(space, elem, strains):
    x, comp = ("UZ", "SMZZ") if space == "AXIS" else ("UY", "SMYY")
    c = solid(space, mazars(), elem)
    c.add(f"CL2 = 'BLOQ' '{x}' HAUT ;").solve("MO", "MA", "CS 'ET' CL2", steps(strains), driven(strains))
    tension = 1.0 if strains[0] > 0 else 0.0
    for k, s in enumerate(cf.history(strains, along, lambda e: E * e, tension), 1):
        state(c, k, s, "simple tension: (1 - D(e)) E e", comp)
    return c


def imposed(space, ratios, strains, equivalent, stress, tension, why, beta=None):
    """Strains `ratios` times the load along X, Y (and Z) imposed on a block."""
    c = solid(space, mazars(beta=beta))
    faces = [("UX", "DROITE"), ("UY", "HAUT"), ("UZ", "AVANT")]
    held = [(f"CP{i}", *f, r) for i, (f, r) in enumerate(zip(faces, ratios))]
    for name, u, face, _ in held:
        c.add(f"{name} = 'BLOQ' '{u}' {face} ;")
    total = " 'ET' ".join(f"('DEPI' {name} {num(r)})" for name, _, _, r in held)
    values = driven(strains).replace("('DEPI' CL2 1.)", f"({total})")
    c.solve("MO", "MA", " 'ET' ".join(["CS", *(h[0] for h in held)]), steps(strains), values)
    law = {} if beta is None else {"beta": beta}
    for k, s in enumerate(cf.history(strains, equivalent, stress, tension, **law), 1):
        state(c, k, s, why, "SMXX")
    return c


def shear():
    """The same state as tension-compression, seen at 45 degrees."""
    strains = [0.8e-4, 2e-4, 1e-4, 6e-4]
    c = solid("PLANCONT", mazars())
    c.add("CX = 'BLOQ' 'UX' V ;", "CY = 'BLOQ' 'UY' V ;", "YY = 'COOR' 2 V ;",
          "UX1 = 'NOMC' 'UX' (YY * 2.) ;")
    c.solve("MO", "MA", "CX 'ET' CY", steps(strains), driven(strains).replace("('DEPI' CL2 1.)", "('DEPI' CX UX1)"))
    for k, s in enumerate(cf.history(strains, abs, lambda g: E * g / (1 + NU), 1 / (1 + NU)), 1):
        state(c, k, s, "SMXY = (1 - D) 2 G g, share of tension 1/(1+NU)", "SMXY")
    return c


def localised():
    """A weak half softens while the sound half unloads."""
    weak = [0.8e-4, 1.5e-4, 3e-4, 1e-3]
    c = Case().add("'OPTI' 'DIME' 3 'ELEM' 'SEG2' ;", "P1 = 0. 0. 0. ;", "PM = 1. 0. 0. ;", "P2 = 2. 0. 0. ;",
                   "L1 = 'DROI' 1 P1 PM ;", "L2 = 'DROI' 3 PM P2 ;", "LIG = L1 'ET' L2 ;",
                   f"M1 = 'MODE' L1 {DAMAGED} 'BARR' ;", f"M2 = 'MODE' L2 {DAMAGED} 'BARR' ;",
                   f"MA = ('MATE' M1 {mazars()} 'SECT' {SECT}) 'ET' ('MATE' M2 {mazars(k0=2 * K0)} 'SECT' {SECT}) ;",
                   "CL1 = 'BLOQ' 'UX' P1 ;", "CL2 = 'BLOQ' 'UX' P2 ;",
                   "CYZ = ('BLOQ' 'UY' LIG) 'ET' ('BLOQ' 'UZ' LIG) ;")
    path = cf.history(weak, along, lambda e: E * e)
    ends = [e + s[0] / E for e, s in zip(weak, path)]
    c.solve("(M1 'ET' M2)", "MA", "CL1 'ET' CL2 'ET' CYZ", steps(weak), driven(ends))
    for k, (e, s) in enumerate(zip(weak, path), 1):
        c.extremes(f"n{k}", f"(TAB . 'CONTRAINTES' . {k})", "EFFX", s[0] * SECT, "N", "one force along the bar",
                   E * K0 * SECT)
        c.out(f"u{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) 'UX' PM", e, "m", "strain of the weak half", K0)
        c.out(f"d{k}", f"'MAXI' ('EXCO' (TAB . 'VARIABLES_INTERNES' . {k}) 'D')", s[1], "1", "weak half", 1.0)
        c.out(f"o{k}", f"'MINI' ('EXCO' (TAB . 'VARIABLES_INTERNES' . {k}) 'D')", 0.0, "1", "sound half", 1.0)
    return c


def cooled():
    """A clamped bar that cools down: the strain is -ALPH dT."""
    drops, alph = [-5.0, -10.0, -30.0, -10.0], 1e-5
    c = bar(3, mazars() + f" 'ALPH' {num(alph)}")
    c.solve("MO", "MA", "CL1 'ET' CL2 'ET' CYZ", steps(drops), "TAB . 'TALPHA_REFERENCE' = 0. ;",
            f"TAB . 'CHARGEMENT' = 'CHAR' 'T' ('MANU' 'CHPO' LIG 1 'T' 1.) "
            f"('EVOL' 'MANU' {prog([0.0, *steps(drops)])} {prog([0.0, *drops])}) ;")
    for k, s in enumerate(cf.history([-alph * d for d in drops], along, lambda e: E * e), 1):
        state(c, k, s, "simple tension under -ALPH dT", factor=1 / SECT)
    return c


BT_LATE = 5e3
PEAK = E * cf.intact(1 / BT_LATE, bt=BT_LATE) / BT_LATE


def pulled(share, bt, peak, n=1, count=1, *settings):
    c = bar(n, mazars(bt=bt))
    load = share * peak * SECT
    c.solve("MO", "MA", "CL1 'ET' CYZ", [i / count for i in range(1, count + 1)], *settings,
            f"TAB . 'CHARGEMENT' = 'CHAR' 'MECA' ('FORC' 'FX' {num(load)} P2) "
            "('EVOL' 'MANU' ('PROG' 0. 1.) ('PROG' 0. 1.)) ;")
    return c


def rising(share, count):
    c = pulled(share, BT_LATE, PEAK, 3, count)
    e = cf.rising_strain(share * PEAK, BT_LATE)
    c.out("u", f"'EXTR' (TAB . 'DEPLACEMENTS' . {count}) 'UX' P2", 2 * e, "m", "rising branch: s(e) = F / SECT", K0)
    c.out("d", f"'MAXI' ('EXCO' (TAB . 'VARIABLES_INTERNES' . {count}) 'D')", 1 - cf.intact(max(e, K0), bt=BT_LATE), "1",
          "D(e)", 1.0)
    return c


def solid_pulled(space, share, *settings):
    c = solid(space, mazars())
    face = "HAUT" if space != "TRID" else "FH"
    if space == "TRID":
        c.add("ENV = 'ENVE' V ;", "FH = 'ELEM' ENV 'APPUYE' 'STRICTEMENT' HAUT ;")
    c.solve("MO", "MA", "CS", [0.5, 1.0], *settings,
            f"TAB . 'CHARGEMENT' = 'CHAR' 'MECA' ('PRES' 'MASS' MO {num(-share * E * K0)} {face}) "
            "('EVOL' 'MANU' ('PROG' 0. 1.) ('PROG' 0. 1.)) ;")
    return c


# --- follower loads ----------------------------------------------------------
YS, NS = 1e6, 0.3
LARGE = "TAB . 'GRANDS_DEPLACEMENTS' = VRAI ;"
RAMP = "('EVOL' 'MANU' ('PROG' 0. 1.) ('PROG' 0. 1.))"


def soft():
    return f"'YOUN' {num(YS)} 'NU' {NS}"


def block(space, follower, elem=None, p=2e5):
    c = solid(space, None, elem)
    faces = "(DROITE 'ET' HAUT)"
    if space == "TRID":
        c.add("ENV = 'ENVE' V ;", "FACES = ('ELEM' ENV 'APPUYE' 'STRICTEMENT' DROITE) 'ET' ('ELEM' ENV 'APPUYE' "
              "'STRICTEMENT' HAUT) 'ET' ('ELEM' ENV 'APPUYE' 'STRICTEMENT' AVANT) ;")
        faces = "FACES"
    plane = space == "PLANDEFO"
    # C11 + C12, or 3 K = C11 + 2 C12.
    bulk = YS / ((1 + NS) * (1 - 2 * NS)) if plane else YS / (1 - 2 * NS)
    if follower:
        load = f"'CHAR' 'PSUI' {num(p)} {faces} {RAMP}"
        a = (cf.follower_square if plane else cf.follower_cube)(p, bulk)
        why = "p on the deformed faces: s = -p"
    else:
        load = f"'CHAR' 'MECA' ('PRES' 'MASS' MO {num(p)} {faces}) {RAMP}"
        a, why = cf.dead_block(p, bulk), "p on the initial faces: a S = -p"
    c.solve("MO", "MA", "CS", [0.5, 1.0], LARGE, f"TAB . 'CHARGEMENT' = {load} ;")
    x, y, first = ("UR", "UZ", "SMRR") if space == "AXIS" else ("UX", "UY", "SMXX")
    for name in (x, y):
        c.out(name.lower(), f"'EXTR' (TAB . 'DEPLACEMENTS' . 2) '{name}' PC", a - 1, "m", f"stretch less one; {why}", 1.0)
    cauchy = -p if follower else -p / (a if plane else a * a)
    c.extremes("s", "(TAB . 'CONTRAINTES' . 2)", first, cauchy, "Pa", "Cauchy stress", p)
    return c


def hinged(follower, dim, force=1e5):
    """A bar hinged at O, whose free end is raised to a known angle. It is pulled
    along itself (follower) or along X (dead)."""
    angles, ea = [10.0 * i for i in range(1, 7)], 1e6
    mode = " 'MODE' 'PLAN' 'CONT'" if dim == 2 else ""
    c = Case().add(f"'OPTI' 'DIME' {dim} 'ELEM' 'SEG2'{mode} ;")
    zero = " 0." * (dim - 1)
    # In space the plane of the motion holds X and (0, 3/5, 4/5).
    up = (1.0,) if dim == 2 else (0.6, 0.8)
    c.add(f"O = 0.{zero} ;", f"P = 1.{zero} ;", "LIG = 'DROI' 1 O P ;",
          "MO = 'MODE' LIG 'MECANIQUE' 'ELASTIQUE' 'BARR' ;", f"MA = 'MATE' MO 'YOUN' {num(ea)} 'NU' 0. 'SECT' 1. ;",
          "CO = 'BLOQ' 'DEPL' O ;")
    names = ["UY", "UZ"][:dim - 1]
    for u in names:
        c.add(f"C{u} = 'BLOQ' '{u}' P ;")
    heights, ends = [], []
    for angle in angles:
        t = math.radians(angle)
        pull = force if follower else force / math.cos(t)
        s = cf.stretch(pull, ea)
        heights.append(s * math.sin(t))
        ends.append((s, t, pull))
    total = " 'ET' ".join(f"('DEPI' C{u} {num(v)})" for u, v in zip(names, up))
    times = steps(angles)
    raised = f"('CHAR' 'DIMP' ({total}) ('EVOL' 'MANU' {prog([0.0, *times])} {prog([0.0, *heights])}))"
    held = "('EVOL' 'MANU' ('PROG' 0. 1. 6.) ('PROG' 0. 1. 1.))"
    push = f"('FORC' 'FX' {num(force)} P)"
    load = f"('CHAR' 'FSUI' {push} LIG {held})" if follower else f"('CHAR' 'MECA' {push} {held})"
    c.solve("MO", "MA", " 'ET' ".join(["CO", *(f"C{u}" for u in names)]), times, LARGE,
            f"TAB . 'CHARGEMENT' = {raised} 'ET' {load} ;")
    for k in (3, 6):
        s, t, pull = ends[k - 1]
        c.out(f"ux{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) 'UX' P", s * math.cos(t) - 1, "m", "s cos(t) - 1", 1.0)
        c.out(f"n{k}", f"'MAXI' ('EXCO' (TAB . 'CONTRAINTES' . {k}) 'EFFX')", pull, "N",
              "F" if follower else "F / cos(t)", force)
        c.out(f"rx{k}", f"'EXTR' (TAB . 'REACTIONS' . {k}) 'FX' O", -pull * math.cos(t), "N", "-N cos(t)", force)
        for u, v in zip(names, up):
            axis = u[1]
            c.out(f"r{axis.lower()}{k}", f"'EXTR' (TAB . 'REACTIONS' . {k}) 'F{axis}' O", -pull * math.sin(t) * v, "N",
                  "-N sin(t)", force)
            # The follower needs no help at its end; the dead force does.
            c.out(f"p{axis.lower()}{k}", f"'EXTR' (TAB . 'REACTIONS' . {k}) 'F{axis}' P",
                  0.0 if follower else pull * math.sin(t) * v, "N", "0" if follower else "N sin(t)", force)
    return c


def held(points, push):
    """A bar O P in space whose end P goes to given points of the plane XY."""
    c = Case().add("'OPTI' 'DIME' 3 'ELEM' 'SEG2' ;", "O = 0. 0. 0. ;", "P = 1. 0. 0. ;", "LIG = 'DROI' 1 O P ;",
                   "MO = 'MODE' LIG 'MECANIQUE' 'ELASTIQUE' 'BARR' ;", "MA = 'MATE' MO 'YOUN' 1.E6 'NU' 0. 'SECT' 1. ;",
                   "CO = 'BLOQ' 'DEPL' O ;", "CX = 'BLOQ' 'UX' P ;", "CY = 'BLOQ' 'UY' P ;", "CZ = 'BLOQ' 'UZ' P ;")
    times = steps(points)
    ramp = f"'EVOL' 'MANU' {prog([0.0, *times])}"
    moves = " 'ET' ".join(f"('CHAR' 'DIMP' ('DEPI' {b} 1.) ({ramp} {prog([0.0, *v])}))" for b, v in
                          (("CX", [x - 1 for x, _ in points]), ("CY", [y for _, y in points])))
    f = " 'ET' ".join(f"('FORC' 'F{a}' {num(v)} P)" for a, v in zip("XYZ", push))
    c.solve("MO", "MA", "CO 'ET' CX 'ET' CY 'ET' CZ", times, LARGE,
            f"TAB . 'CHARGEMENT' = {moves} 'ET' ('CHAR' 'FSUI' ({f}) LIG ({ramp} {prog([0.0] + [1.0] * len(points))})) ;")
    return c


def turned_over():
    """Up to half a turn: the support of P takes the turned force, whose part across
    the plane of the motion stays as given."""
    angles, push = [90.0, 179.0, 179.999999, 180.0], (3e4, -5e4, 1e5)
    ends = [(math.cos(math.radians(a)), math.sin(math.radians(a))) for a in angles[:-1]] + [(-1.0, 0.0)]
    c = held(ends, push)
    for k, (x, y) in enumerate(ends, 1):
        for axis, v in zip("XYZ", (push[0] * x - push[1] * y, push[0] * y + push[1] * x, push[2])):
            c.out(f"p{axis.lower()}{k}", f"'EXTR' (TAB . 'REACTIONS' . {k}) 'F{axis}' P", -v, "N",
                  "less the force turned about Z", 1e5)
    return c


TRUSS_U, TRUSS_EA = (0.15, 0.4), 1e6


def truss(follower):
    """Bars O P and Q P. The follower state is chosen, and gives the force in the
    axes turned with O P; the same force stays fixed in the dead case."""
    f = cf.truss_force(TRUSS_U, TRUSS_EA)
    t = math.atan2(TRUSS_U[1], 1 + TRUSS_U[0])
    given = (f[0] * math.cos(t) + f[1] * math.sin(t), f[1] * math.cos(t) - f[0] * math.sin(t))
    u = TRUSS_U if follower else cf.truss_dead(given, TRUSS_EA)
    c = Case().add("'OPTI' 'DIME' 2 'ELEM' 'SEG2' 'MODE' 'PLAN' 'CONT' ;", "O = 0. 0. ;", "P = 1. 0. ;", "Q = 1. -1. ;",
                   "L1 = 'DROI' 1 O P ;", "L2 = 'DROI' 1 Q P ;", "MO = 'MODE' (L1 'ET' L2) 'MECANIQUE' 'ELASTIQUE' 'BARR' ;",
                   f"MA = 'MATE' MO 'YOUN' {num(TRUSS_EA)} 'NU' 0. 'SECT' 1. ;", "CO = 'BLOQ' 'DEPL' O ;",
                   "CQ = 'BLOQ' 'DEPL' Q ;", f"F = ('FORC' 'FX' {num(given[0])} P) 'ET' ('FORC' 'FY' {num(given[1])} P) ;")
    load = f"'CHAR' 'FSUI' F L1 {RAMP}" if follower else f"'CHAR' 'MECA' F {RAMP}"
    c.solve("MO", "MA", "CO 'ET' CQ", [0.1 * i for i in range(1, 11)], LARGE, f"TAB . 'CHARGEMENT' = {load} ;")
    ro, rq = cf.pull(cf.O, cf.P, u, TRUSS_EA), cf.pull(cf.Q, cf.P, u, TRUSS_EA)
    size = math.hypot(*given)
    why = "chosen state" if follower else "two equations solved by continuation"
    for i, axis in enumerate("XY"):
        a = axis.lower()
        c.out(f"u{a}", f"'EXTR' (TAB . 'DEPLACEMENTS' . 10) 'U{axis}' P", u[i], "m", why, 1.0)
        c.out(f"o{a}", f"'EXTR' (TAB . 'REACTIONS' . 10) 'F{axis}' O", -ro[i], "N", "force of O P", size)
        c.out(f"q{a}", f"'EXTR' (TAB . 'REACTIONS' . 10) 'F{axis}' Q", -rq[i], "N", "force of Q P", size)
    return c


LENGTH, HIGH, SLENDER_E, ALPHA = 10.0, 0.1, 1.2e9, 4.0


def cantilever():
    return Case().add("'OPTI' 'DIME' 2 'ELEM' 'QUA8' 'MODE' 'PLAN' 'CONT' ;", f"A = 0. {num(-HIGH / 2)} ;",
                      f"B = {num(LENGTH)} {num(-HIGH / 2)} ;", "BAS = 'DROI' 40 A B ;", f"V = BAS 'TRAN' 1 (0. {num(HIGH)}) ;",
                      "BOUT = 'COTE' 2 V ;", "HAUT = 'COTE' 3 V ;", "D = V 'POIN' 'PROC' (0. 0.05) ;",
                      f"PB = V 'POIN' 'PROC' ({num(LENGTH)} 0.05) ;", f"PM = V 'POIN' 'PROC' ({num(LENGTH)} 0.) ;",
                      "CE = 'BLOQ' 'DEPL' ('COTE' 4 V) ;", "MO = 'MODE' V 'MECANIQUE' 'ELASTIQUE' ;",
                      f"MA = 'MATE' MO 'YOUN' {num(SLENDER_E)} 'NU' 0. ;", "AXE = 'MANU' 'SEG2' B PB ;")


def elastica(follower):
    c = cantilever()
    force = ALPHA * SLENDER_E * HIGH**3 / 12 / LENGTH**2
    push = f"('FORC' 'FY' {num(force)} BOUT)"
    load = f"'CHAR' 'FSUI' {push} AXE {RAMP}" if follower else f"'CHAR' 'MECA' {push} {RAMP}"
    c.solve("MO", "MA", "CE", [0.05 * i for i in range(1, 21)], LARGE, f"TAB . 'CHARGEMENT' = {load} ;")
    ux, uy, tip = cf.elastica(ALPHA, follower)
    why = f"elastica, F L2 / (E I) = {ALPHA}"
    c.add("U = TAB . 'DEPLACEMENTS' . 20 ;", "R = 'RESU' (TAB . 'REACTIONS' . 20) ;")
    c.out("ux", "'EXTR' U 'UX' PM", ux * LENGTH, "m", why, LENGTH, 5e-3)
    c.out("uy", "'EXTR' U 'UY' PM", uy * LENGTH, "m", why, LENGTH, 5e-3)
    c.add("SX = ('EXTR' U 'UX' PB) - ('EXTR' U 'UX' B) ;",
          f"SY = {num(HIGH)} + (('EXTR' U 'UY' PB) - ('EXTR' U 'UY' B)) ;", "SL = ((SX * SX) + (SY * SY)) ** 0.5 ;")
    turn = tip if follower else 0.0
    c.out("rx", "'MAXI' ('EXCO' R 'FX')", force * math.sin(turn), "N", why, force, 5e-3)
    c.out("ry", "'MAXI' ('EXCO' R 'FY')", -force * math.cos(turn), "N", why, force, 5e-3)
    # Exact whatever the mesh: the reaction balances the force as turned.
    fx, fy = ("(SX / SL)", "(SY / SL)") if follower else ("0.", "1.")
    c.out("bx", f"('MAXI' ('EXCO' R 'FX')) + ({num(force)} * {fx})", 0.0, "N", "balance with the end section", force)
    c.out("by", f"('MAXI' ('EXCO' R 'FY')) + ({num(force)} * {fy})", 0.0, "N", "balance with the end section", force)
    return c


def bent():
    """Pressure on the top of a cantilever. Whatever the deformed shape of that
    side, the resultant is p times its chord, turned by a quarter turn."""
    c, p = cantilever(), 300.0
    c.solve("MO", "MA", "CE", [0.05 * i for i in range(1, 21)], LARGE,
            f"TAB . 'CHARGEMENT' = 'CHAR' 'PSUI' {num(p)} HAUT {RAMP} ;")
    c.add("U = TAB . 'DEPLACEMENTS' . 20 ;", "R = 'RESU' (TAB . 'REACTIONS' . 20) ;",
          f"CX = {num(LENGTH)} + ('EXTR' U 'UX' PB) ;", "CY = 'EXTR' U 'UY' PB ;")
    c.out("bx", f"('MAXI' ('EXCO' R 'FX')) + ({num(p)} * CY)", 0.0, "N", "R = -p (chord turned)", p * LENGTH)
    c.out("by", f"('MAXI' ('EXCO' R 'FY')) - ({num(p)} * CX)", 0.0, "N", "R = -p (chord turned)", p * LENGTH)
    # Without this, a side that did not move would pass.
    c.add("'SI' (CY > -2.) ;", "'ERRE' 'la console ne flechit pas' ;", "'FINSI' ;")
    return c


# --- lists -------------------------------------------------------------------

def cases():
    simple = "simple tension: (1 - D(e)) E e"
    for n in (1, 4):
        yield f"dg_bar_tension_n{n}", bar_path(n, TENSION, 1.0, simple)
        yield f"dg_bar_cycle_n{n}", bar_path(n, CYCLE, 1.0, "secant (1 - Dmax) E e, then growth again")
    yield "dg_bar_compression", bar_path(2, COMPRESSION, 0.0, "equivalent strain sqrt(2) NU |e|")
    yield "dg_bar_epsd0", bar_path(1, TENSION, 1.0, simple, start="EPSD0")
    yield "dg_bar_late_peak", bar_path(2, [1.5e-4, 2e-4, 3e-4], 1.0, "peak at 1/BTRA", bt=BT_LATE)
    for space, elem in (("PLANCONT", "QUA4"), ("PLANCONT", "TRI6"), ("TRID", "CUB8"), ("AXIS", "QUA8")):
        yield f"dg_{space.lower()}_{elem.lower()}_tension", solid_tension(space, elem, TENSION[1:])
    yield "dg_plancont_cycle", solid_tension("PLANCONT", "QUA4", CYCLE)
    yield "dg_trid_compression", solid_tension("TRID", "CUB8", COMPRESSION)
    path = [0.6e-4, 1.2e-4, 4e-4, 2e-4, 8e-4]
    yield "dg_biaxial_tension", imposed("PLANCONT", (1, 1), path, lambda e: math.sqrt(2) * e,
                                        lambda e: E * e / (1 - NU), 1.0, "Y = sqrt(2) e, s = (1 - D) E e / (1 - NU)")
    yield "dg_biaxial_compression", imposed("PLANCONT", (-1, -1), [10 * e for e in path], lambda e: 2 * NU / (1 - NU) * e,
                                            lambda e: -E * e / (1 - NU), 0.0, "Y = 2 NU e / (1 - NU)")
    for beta in (None, 1.06):
        yield f"dg_mixed{'_beta' if beta else ''}", imposed(
            "PLANCONT", (1, -1), path, abs, lambda e: E * e / (1 + NU), 1 / (1 + NU),
            "Y = e, share of tension 1/(1+NU)", beta)
    lame = E * (1 - NU) / ((1 + NU) * (1 - 2 * NU))
    yield "dg_confined", imposed("TRID", (1, 0, 0), path, abs, lambda e: lame * e, 1.0, "Y = e, s = (1 - D) C11 e")
    yield "dg_shear", shear()
    yield "dg_localised", localised()
    yield "dg_cooled", cooled()
    yield "dg_force_before_peak", rising(0.95, 10)
    yield "dg_force_one_step", rising(0.95, 1)
    yield "dg_large_stretch", bar_stretched()
    yield "fl_turned_over", turned_over()
    for space, elem in (("PLANDEFO", "QUA4"), ("PLANDEFO", "QUA8"), ("TRID", "CUB8"), ("AXIS", "QUA4")):
        for follower in (True, False):
            yield f"{'fl' if follower else 'dd'}_block_{space.lower()}_{elem.lower()}", block(space, follower, elem)
    for follower in (True, False):
        word = "fl" if follower else "dd"
        yield f"{word}_hinged_2d", hinged(follower, 2)
        yield f"{word}_hinged_3d", hinged(follower, 3)
        yield f"{word}_truss", truss(follower)
        yield f"{word}_elastica", elastica(follower)
    yield "fl_bent_pressure", bent()


def negatives():
    collapse = ["VALEUR", "pas de convergence"]
    yield "neg_dg_over_threshold", pulled(1 + 1e-6, cf.BT, E * K0), "no_equilibrium", collapse
    yield "neg_dg_over_peak", pulled(1 + 1e-6, BT_LATE, PEAK, 4, 10), "no_equilibrium", collapse
    yield "neg_dg_far_over_peak", pulled(20.0, BT_LATE, PEAK, 4), "no_equilibrium", collapse
    yield "neg_dg_plane_over_peak", solid_pulled("PLANCONT", 1.01), "no_equilibrium", collapse
    yield "neg_dg_solid_over_peak", solid_pulled("TRID", 1.5), "no_equilibrium", collapse
    for name, share in (("over_peak", 1.01), ("far_over_peak", 20.0)):
        yield f"neg_dg_large_{name}", pulled(share, cf.BT, E * K0, 1, 1, LARGE), "no_equilibrium", collapse
    yield "neg_dg_large_solid", solid_pulled("TRID", 1.5, LARGE), "no_equilibrium", collapse
    yield "neg_fl_crushed_segment", held([(0.0, 0.0)], (0.0, 0.0, 1e5)), "no_equilibrium", [*collapse, "est ecrase"]
    full = mazars()
    for name, old, new in (("ktr0_zero", f"'KTR0' {num(K0)}", "'KTR0' 0."), ("ktr0_negative", f"'KTR0' {num(K0)}", "'KTR0' -1.E-4"),
                           ("atra_minus10", f"'ATRA' {num(cf.AT)}", "'ATRA' -10."),
                           ("btra_negative", f"'BTRA' {num(cf.BT)}", "'BTRA' -1."),
                           ("acom_negative", f"'ACOM' {num(cf.AC)}", "'ACOM' -1."),
                           ("bcom_negative", f"'BCOM' {num(cf.BC)}", "'BCOM' -1.")):
        assert old in full
        yield f"neg_dg_{name}", bar(1, full.replace(old, new)), "invalid_parameter", ["MODELE", "ENDOMMAGEMENT", old.split("'")[1]]
    yield "neg_dg_beta", bar(1, mazars(beta=0.5)), "invalid_parameter", ["MODELE", "BETA"]
    for name in ("KTR0", "ATRA", "BCOM", "NU"):
        words = full.split()
        at = words.index(f"'{name}'")
        c = bar(1, " ".join(words[:at] + words[at + 2:]))
        c.solve("MO", "MA", "CL1 'ET' CL2 'ET' CYZ", [1.0], driven([1e-4]))
        yield f"neg_dg_no_{name.lower()}", c, "missing_parameter", ["MODELE", f"parametre {name} absent"]
    yield ("neg_dg_unnamed", bar(1, word="'MECANIQUE' 'ELASTIQUE' 'ENDOMMAGEMENT'"), "incomplete_model",
           ["MODELE", "preciser MAZARS"])

    def loaded(load, *settings, blocks="CS"):
        c = solid("PLANDEFO")
        c.solve("MO", "MA", blocks, [1.0], *settings, f"TAB . 'CHARGEMENT' = {load} ;")
        return c

    push = f"'CHAR' 'PSUI' 1.E4 HAUT {RAMP}"
    turn = f"'CHAR' 'FSUI' ('FORC' 'FY' 1. PC) {{}} {RAMP}"
    yield "neg_fl_pressure_small", loaded(push), "missing_option", ["OPERANDE", "GRANDS_DEPLACEMENTS"]
    yield "neg_fl_force_small", loaded(turn.format("('MANU' 'SEG2' B PC)")), "missing_option", ["OPERANDE", "GRANDS_DEPLACEMENTS"]
    yield "neg_fl_dynamic", loaded(push, LARGE, "TAB . 'DYNAMIQUE' = VRAI ;"), "unsupported", ["NON DISPONIBLE", "DYNAMIQUE"]
    yield "neg_fl_no_boundary", loaded(f"'CHAR' 'PSUI' 1.E4 {RAMP}", LARGE), "missing_operand", ["OPERANDE", "MAILLAGE"]
    yield ("neg_fl_not_a_boundary", loaded(f"'CHAR' 'PSUI' 1.E4 ('MANU' 'SEG2' A PC) {RAMP}", LARGE), "invalid_operand",
           ["OPERANDE", "bord du modele"])
    yield "neg_fl_long_segment", loaded(turn.format("HAUT"), LARGE), "invalid_operand", ["OPERANDE", "un seul SEG2"]
    yield ("neg_fl_foreign_segment", loaded(turn.format("('MANU' 'SEG2' (5. 5.) PC)"), LARGE), "invalid_operand",
           ["OPERANDE", "appartenir au modele"])
    # No stretch satisfies a^2 = 1 - 2 p / c beyond p = c / 2.
    limit = YS / ((1 + NS) * (1 - 2 * NS)) / 2
    yield ("neg_fl_crushed", loaded(f"'CHAR' 'PSUI' {num(1.05 * limit)} (DROITE 'ET' HAUT) {RAMP}", LARGE), "no_equilibrium",
           ["VALEUR", "entre t ="])


def accepted():
    """Inputs once refused that Cast3M 2026 allows: they only have to run."""
    # -10 < ATRA < 0 is the exponential law of `mate.notice`. The bytes are those
    # of the former refusal case; `dg` cases check no value of this law.
    yield "neg_dg_atra_negative", bar(1, mazars().replace(f"'ATRA' {num(cf.AT)}", "'ATRA' -0.1"))


def build():
    files, entries = {}, []

    def add(name, case, entry):
        head = [f"* gibiane-rust original case {name}. SI units.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + case.lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        files[f"{name}.dgibi"] = text
        entries.append({"id": name, "path": f"{name}.dgibi",
                        "sha256": hashlib.sha256(text.encode()).hexdigest(), **entry})

    for name, case in cases():
        add(name, case, {"kind": "damage_follower", "parameters": {"case": {"value": name}}, "references": case.refs,
                         "expected_markers": [f"GBM {k} =" for k in case.refs] + ["GBM_END"]})
    for name, case in accepted():
        add(name, case, {"expected_acceptance": True, "expected_markers": ["GBM_END"]})
    for name, case, category, contains in negatives():
        add(name, case, {"expected_error": True, "error_category": category,
                         "engine_diagnostic": {"contains": contains, "demonstrates_category": True}})
    files["manifest.json"] = json.dumps({
        "schema_version": 1, "corpus_version": "damage-follower-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": " ".join(__doc__.split("Tolerances, ")[1].split()),
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done", "cases": entries}, indent=1) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
