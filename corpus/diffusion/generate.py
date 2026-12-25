#!/usr/bin/env python3
"""Fickian diffusion (`MODE ... DIFFUSION`): steady solutions by `RESO`, transient
ones by `PASAPAS`, archives and refusals.

SI units. References come from closed_forms.py, never from an engine run.
Tolerances, fixed before the first run: 1e-9 of the scale of the case where the
elements and the scheme hold the exact solution, or where the reference is that
of the discrete equations. Elsewhere the error of the method is bounded: 1e-5 for
quadratic elements with Crank-Nicolson, 1e-6 for quadratic elements around an
axis, 1e-4 for linear ones there, 1e-3 of the step for a boundary value that
jumps. Orders of convergence are asked to 5 %.
"""
import hashlib
import json
import math
from pathlib import Path

import closed_forms as cf

HERE = Path(__file__).resolve().parent
EXACT = 1e-9


def num(x):
    s = repr(float(x))
    return (s.replace("e", ".e") if "e" in s and "." not in s else s).upper()


class Case:
    def __init__(self, *lines):
        self.lines, self.refs = list(lines), {}

    def add(self, *lines):
        self.lines += lines
        return self

    def out(self, name, expr, value, formula, scale, unit="mol/m3", tol=EXACT):
        self.add(f"V_{name} = {expr} ;", f"'MESS' 'GBM {name} =' ('CHAI' 'FORMAT' '(E23.15)' V_{name}) ;")
        self.refs[name] = {"value": value, "unit": unit, "formula": formula, "rtol": tol, "atol": tol * scale}
        return self

    def error(self, name, field, exact, scale, primal="CO", tol=EXACT):
        """Largest difference with an expression of the coordinates, over every node."""
        return self.out(name, f"'MAXI' ('ABS' (('EXCO' {field} '{primal}') - ({exact})))", 0.0,
                        "largest nodal error against the closed form", scale, tol=tol)

    def extremes(self, name, field, value, formula, scale, unit="mol/m4"):
        for end in ("MINI", "MAXI"):
            self.out(f"{name}_{end.lower()}", f"'{end}' ({field})", value, formula, scale, unit)
        return self

    def total(self, name, blocked, field, value, formula, scale, dual="QCO"):
        return self.out(name, f"'MAXI' ('RESU' ('EXCO' ('REAC' {blocked} {field}) '{dual}'))", value, formula,
                        scale, "mol/s")


def line(length, cells, kind="SEG2"):
    return [f"'OPTI' 'DIME' 1 'ELEM' '{kind}' ;", "A = 'POIN' 0. ;", f"B = 'POIN' {num(length)} ;",
            f"V = 'DROI' {cells} A B ;", "X = 'COOR' 1 V ;"]


def rectangle(kind, length, height, nx, ny, mode="'PLAN' 'DEFO'", x0=0.0):
    return [f"'OPTI' 'DIME' 2 'ELEM' '{kind}' 'MODE' {mode} ;",
            f"A = {num(x0)} 0. ; B = {num(x0 + length)} 0. ;",
            f"V = ('DROI' {nx} A B) 'TRAN' {ny} (0. {num(height)}) ;", "X = 'COOR' 1 V ; Y = 'COOR' 2 V ;",
            f"LEFT = 'POIN' V 'DROI' A ({num(x0)} {num(height)}) 1.E-6 ;",
            f"RIGHT = 'POIN' V 'DROI' B ({num(x0 + length)} {num(height)}) 1.E-6 ;",
            "FACE = ('CONT' V) 'ELEM' 'APPUYE' 'STRICTEMENT' RIGHT ;"]


def box(kind):
    """Unit cube, two elements a side; six tetrahedra to a cube for TET4, all alike."""
    base = kind if kind in ("CU20", "TE10") else "QUA4"
    out = [f"'OPTI' 'DIME' 3 'ELEM' '{base}' ;", "A = 0. 0. 0. ; B = 1. 0. 0. ;",
           "V = (('DROI' 2 A B) 'TRAN' 2 (0. 1. 0.)) 'VOLU' 2 'TRAN' (0. 0. 1.) ;"]
    if kind == "TET4":
        corner = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
        ring, cells = [2, 3, 4, 8, 5, 6], []
        for i in range(8):
            shift = (i % 2, i // 2 % 2, i // 4)
            for n, c in enumerate(corner, 1):
                at = " ".join(num(0.5 * (a + b)) for a, b in zip(shift, c))
                out.append(f"Q{n} = 'POIN' V 'PROC' ({at}) ;")
            for k in range(6):
                name = f"W{i}{k}"
                out.append(f"{name} = 'MANU' 'TET4' Q1 Q{ring[k]} Q{ring[(k + 1) % 6]} Q7 ;")
                cells.append(name)
        out.append(f"V = {cells[0]} ;")
        out += [f"V = V 'ET' {name} ;" for name in cells[1:]]
    return out + ["X = 'COOR' 1 V ; Y = 'COOR' 2 V ; Z = 'COOR' 3 V ; SKIN = 'ENVE' V ;",
                  "LEFT = 'POIN' V 'PLAN' A (0. 1. 0.) (0. 0. 1.) 1.E-6 ;",
                  "RIGHT = 'POIN' V 'PLAN' B (1. 1. 0.) (1. 0. 1.) 1.E-6 ;",
                  "FACE = SKIN 'ELEM' 'APPUYE' 'STRICTEMENT' RIGHT ;"]


def solve(*loads, blocked="CL"):
    return f"C = 'RESO' (('COND' MO MA) 'ET' {blocked}) ({chr(32).join(loads)}) ;"


# --- steady ------------------------------------------------------------------

def dirichlet():
    length, d, c1, c2 = 0.02, 2e-9, 10.0, 3.0
    c = Case(*line(length, 8), "MO = 'MODE' V 'DIFFUSION' 'FICK' ;", f"MA = 'MATE' MO 'KD' {num(d)} ;",
             "C1 = 'BLOQ' 'CO' A ; C2 = 'BLOQ' 'CO' B ;",
             solve(f"('DEPI' C1 {num(c1)}) 'ET' ('DEPI' C2 {num(c2)})", blocked="C1 'ET' C2"))
    slope = (c2 - c1) / length
    c.error("error", "C", f"{num(c1)} + ({num(slope)} * X)", c1)
    c.out("quarter", f"'EXTR' C 'CO' ('POIN' V 'PROC' ('POIN' {num(length / 4)}))", c1 + slope * length / 4,
          "c1 + (c2 - c1) x / L", c1)
    c.extremes("grad", "'EXCO' ('GRAD' MO C) 'CO,X'", slope, "(c2 - c1) / L", c1 / length)
    flow = -d * slope
    c.total("enters", "C1", "C", flow, "D (c1 - c2) / L", flow)
    return c.total("leaves", "C2", "C", -flow, "-D (c1 - c2) / L", flow)


def source_flux(head, law, length, d, area, place, entering, kinds="", grad=("CO,X",)):
    """Held on one side, a flux on the other, a uniform source, insulated flanks."""
    held, flux, source = 2.0, 0.3, 1.5
    c = Case(*head, f"MO = 'MODE' V 'DIFFUSION' {law}{kinds} ;", f"MA = 'MATE' MO {place} ;",
             "CL = 'BLOQ' 'CO' LEFT ;" if "LEFT" in " ".join(head) else "CL = 'BLOQ' 'CO' A ;",
             f"F = ({entering.format(num(flux))}) 'ET' ('SOUR' MO {num(source)} V) ;",
             solve(f"('DEPI' CL {num(held)}) 'ET' F"))
    scale = cf.slab(length, length, d, held, flux, source)
    c.error("error", "C", f"{num(held)} + ({num((flux + source * length) / d)} * X)"
            f" - ({num(source / (2 * d))} * X * X)", scale)
    c.out("far", "'EXTR' C 'CO' B", scale, "c0 + (q + s L) L / D - s L^2 / 2D", scale)
    for name in grad[1:]:
        c.extremes(f"insulated_{name[-1].lower()}", f"'EXCO' ('GRAD' MO C) '{name}'", 0.0,
                   "no flux through the flanks", scale / length)
    out = (flux + source * length) * area
    return c.total("leaves", "CL", "C", -out, "-(q + s L) S", out)


def bilinear(law, material):
    c = Case(*rectangle("QUA4", 2.0, 1.0, 4, 3), f"MO = 'MODE' V 'DIFFUSION' {law} ;", f"MA = 'MATE' MO {material} ;",
             "E = 1. + (2. * X) - Y + (3. * X * Y) ;", "CL = 'BLOQ' 'CO' ('CONT' V) ;",
             solve("'DEPI' CL ('REDU' ('NOMC' 'CO' E 'NATU' 'DIFFUS') ('CONT' V))"))
    c.error("error", "C", "E", 10.0)
    return c.out("inside", "'EXTR' C 'CO' ('POIN' V 'PROC' (0.5 0.34))", 1 + 1 - 1 / 3 + 0.5,
                 "1 + 2x - y + 3xy at (1/2, 1/3)", 10.0)


def quadratic_plane(kind, turned):
    d1, d2, angle = 5.0, 0.5, math.pi / 6 if turned else 0.0
    xx, xy, yy = cf.rotated(d1, d2, angle)
    axes = f"'DIRECTION' ({num(math.cos(angle))} {num(math.sin(angle))}) " if turned else ""
    source = -(2 * 1.5 * xx + 2 * 2.0 * xy + 2 * -0.7 * yy)
    c = Case(*rectangle(kind, 2.0, 1.0, 3, 2), "MO = 'MODE' V 'DIFFUSION' 'FICK' 'ORTHOTROPE' ;",
             f"MA = 'MATE' MO {axes}'KD1' {num(d1)} 'KD2' {num(d2)} ;",
             "E = 1. + X + (2. * Y) + (1.5 * X * X) + (2. * X * Y) - (0.7 * Y * Y) ;", "CL = 'BLOQ' 'CO' ('CONT' V) ;",
             solve(f"('DEPI' CL ('REDU' ('NOMC' 'CO' E 'NATU' 'DIFFUS') ('CONT' V))) 'ET' ('SOUR' MO {num(source)} V)"))
    c.error("error", "C", "E", 12.0)
    return c.total("leaves", "CL", "C", -source * 2.0, "-s S", abs(source) * 2)


def solid(kind, quadratic):
    exact = "E = 1. + (2. * X) - Y + (3. * Z) ;"
    source, law, material, skin = 0.0, "'FICK'", "'KD' 0.4", 1 + 2 + 3
    if quadratic:
        exact = "E = 1. + X + (X * X) + (2. * Y * Y) - (0.5 * Z * Z) ;"
        d = (0.4, 0.4, 0.4)
        if kind in ("CU20", "TE10"):
            law, material, d = "'ORTHOTROPE'", "'KD1' 0.4 'KD2' 1.1 'KD3' 3.", (0.4, 1.1, 3.0)
        source = -(2 * d[0] + 4 * d[1] - d[2])
    c = Case(*box(kind), f"MO = 'MODE' V 'DIFFUSION' {law} ;", f"MA = 'MATE' MO {material} ;", exact,
             "CL = 'BLOQ' 'CO' SKIN ;",
             solve("('DEPI' CL ('REDU' ('NOMC' 'CO' E 'NATU' 'DIFFUS') SKIN))"
                   + (f" 'ET' ('SOUR' MO {num(source)} V)" if source else "")))
    c.error("error", "C", "E", skin)
    centre = 1 + 0.5 + 0.25 + 0.5 - 0.125 if quadratic else 1 + 1 - 0.5 + 1.5
    c.out("centre", "'EXTR' C 'CO' ('POIN' V 'PROC' (0.5 0.5 0.5))", centre, "closed form at the centre", skin)
    return c.total("leaves", "CL", "C", -source, "-s V", max(abs(source), 1.0))


def annulus(kind, cells, tol):
    r1, r2, c1, c2, d, height = 1.0, 2.0, 5.0, 1.0, 0.7, 0.5
    c = Case(*rectangle(kind, r2 - r1, height, cells, 1, "'AXIS'", r1), "MO = 'MODE' V 'DIFFUSION' ;",
             f"MA = 'MATE' MO 'KD' {num(d)} ;", "C1 = 'BLOQ' 'CO' LEFT ; C2 = 'BLOQ' 'CO' RIGHT ;",
             solve(f"('DEPI' C1 {num(c1)}) 'ET' ('DEPI' C2 {num(c2)})", blocked="C1 'ET' C2"))
    c.error("error", "C", f"{num(c1)} + ({num((c2 - c1) / math.log(r2 / r1))} * ('LOG' X))", c1, tol=tol)
    c.out("middle", "'EXTR' C 'CO' ('POIN' V 'PROC' (1.5 0.))", cf.annulus(1.5, r1, r2, c1, c2),
          "c1 + (c2 - c1) ln(r/r1) / ln(r2/r1)", c1, tol=tol)
    flow = cf.annulus_flow(r1, r2, c1, c2, d, height)
    c.total("enters", "C1", "C", flow, "2 pi H D (c1 - c2) / ln(r2/r1)", flow)
    c.refs["enters"].update(rtol=tol, atol=tol * flow)
    return c


def annulus_order():
    c = Case()
    for i, n in enumerate((10, 20)):
        c.add(*annulus("QUA4", n, 1e-3).lines[:-6], f"D{i} = 'MAXI' ('ABS' (('EXCO' C 'CO') -"
              f" (5. - ({num(4 / math.log(2))} * ('LOG' X))))) ;")
    return c.out("order", "('LOG' (D0 / D1)) / ('LOG' 2.)", 2.0, "error in h^2", 1.0, "1", tol=0.025)


def capacity():
    """`CAPA c = SOUR(CDIF c)` for a uniform c, and the lumped matrix likewise."""
    c = Case(*rectangle("QUA8", 2.0, 1.0, 3, 2), "MO = 'MODE' V 'DIFFUSION' ;", "MA = 'MATE' MO 'KD' 1. 'CDIF' 0.3 ;",
             "F = 'SOUR' MO (0.3 * 7.) V ;", "M = 'CAPA' MO MA ;", "C = 'RESO' M F ;", "D = 'RESO' ('LUMP' M) F ;")
    c.extremes("consistent", "'EXCO' C 'CO'", 7.0, "capacity matrix of a uniform concentration", 7.0, "mol/m3")
    return c.out("stored", "'MAXI' ('RESU' ('EXCO' F 'QCO'))", 4.2, "CDIF c S", 4.2, "mol")


def layers(field):
    """Two layers in series, each with its material, or a diffusivity that is a field."""
    c = Case(*line(1.0, 4), "P1 = 'POIN' V 'PROC' ('POIN' 0.5) ;", "V1 = 'DROI' 2 A P1 ; V2 = 'DROI' 2 P1 B ;",
             "M1 = 'MODE' V1 'DIFFUSION' ; M2 = 'MODE' V2 'DIFFUSION' ; MO = M1 'ET' M2 ;",
             "MA = 'MATE' MO 'KD' (('MANU' 'CHML' M1 'SCAL' 1.) 'ET' ('MANU' 'CHML' M2 'SCAL' 3.)) ;" if field
             else "MA = ('MATE' M1 'KD' 1.) 'ET' ('MATE' M2 'KD' 3.) ;", "C1 = 'BLOQ' 'CO' A ; C2 = 'BLOQ' 'CO' B ;",
             solve("('DEPI' C1 8.) 'ET' ('DEPI' C2 0.)", blocked="C1 'ET' C2"))
    c.out("interface", "'EXTR' C 'CO' P1", 2.0, "resistances L/D in series", 8.0)
    return c.total("enters", "C1", "C", 12.0, "(c1 - c2) / (L1/D1 + L2/D2)", 12.0)


# --- PASAPAS -----------------------------------------------------------------

def march(initial, times, *settings, blocked="CL", table="TAB"):
    return [f"{table} = 'TABL' ;", f"{table} . 'MODELE' = MO ;", f"{table} . 'CARACTERISTIQUES' = MA ;",
            f"{table} . 'BLOCAGES_DIFFUSIONS' = {blocked} ;",
            *([f"{table} . 'CONCENTRATIONS' = 'TABL' ;", f"{table} . 'CONCENTRATIONS' . 0 = {initial} ;"]
              if initial else []),
            f"{table} . 'TEMPS_CALCULES' = {times} ;", *settings, f"PASAPAS {table} ;"]


def nodal(expr, name="CO"):
    return f"'NOMC' '{name}' ({expr}) 'NATU' 'DIFFUS'"


def cosine(length, axis="X"):
    """Degrees, as `COS` reads them."""
    return f"('COS' ({num(90 / length)} * {axis}))"


def every(dt, steps):
    return f"'PROG' 0. 'PAS' {num(dt)} {num(dt * steps)}"


def mode_1d(kind, cells, theta, steps, physical=None):
    length, d, cdif = 0.02, 2e-9, 0.4
    lam = cf.rate(length, d, cdif)
    dt = 1 / lam / steps
    c = Case(*line(length, cells, kind), "MO = 'MODE' V 'DIFFUSION' ;", f"MA = 'MATE' MO 'KD' {num(d)} 'CDIF' {num(cdif)} ;",
             "CL = 'BLOQ' 'CO' B ;", f"E = {cosine(length)} ;",
             *march(nodal("5. * E"), every(dt, steps), f"TAB . 'RELAXATION_THETA' = {num(theta)} ;"),
             f"C = TAB . 'CONCENTRATIONS' . {steps} ;")
    if kind == "SEG2":
        left = 5 * cf.discrete_mode(length, d, cdif, cells, dt, steps, theta)
        c.error("discrete_error", "C", f"{num(left)} * E", 5.0)
        # What the last step took from the slab left through its held face.
        h, before = length / cells, 5 * cf.discrete_mode(length, d, cdif, cells, dt, steps - 1, theta)
        held = sum(math.cos(math.pi * i / (2 * cells)) for i in range(1, cells)) + 0.5
        c.out("reaction", f"'MAXI' ('RESU' ('EXCO' (TAB . 'REACTIONS_DIFFUSIONS' . {steps}) 'QCO'))",
              cdif * h * held * (left - before) / dt, "change of the stored quantity over the step",
              d * 5 / length, "mol/s")
    if physical:
        c.error("error", "C", f"{num(5 * math.exp(-1))} * E", 5.0, tol=physical)
        c.out("insulated", "'EXTR' C 'CO' A", 5 * math.exp(-1), "c0 exp(-D (pi/2L)^2 t / CDIF)", 5.0, tol=physical)
    return c


def euler_order():
    length, c = 1.0, Case(*line(1.0, 20, "SEG3"), "MO = 'MODE' V 'DIFFUSION' ; MA = 'MATE' MO 'KD' 1. 'CDIF' 1. ;",
                          f"CL = 'BLOQ' 'CO' B ; E = {cosine(1.0)} ;")
    lam = cf.rate(length, 1.0, 1.0)
    for i, steps in enumerate((40, 80)):
        c.add(*march(nodal("E"), every(1 / lam / steps, steps)),
              f"D{i} = ('EXTR' (TAB . 'CONCENTRATIONS' . {steps}) 'CO' A) - {num(math.exp(-1))} ;")
    return c.out("order", "('LOG' (D0 / D1)) / ('LOG' 2.)", 1.0, "error in dt", 1.0, "1", tol=0.025)


def mode_2d(kind, tol):
    d1, d2, cdif, steps = 1.0, 0.25, 2.0, 100
    lam = cf.rate(1.0, d1, cdif) + cf.rate(0.5, d2, cdif)
    c = Case(*rectangle(kind, 1.0, 0.5, 10, 5), "MO = 'MODE' V 'DIFFUSION' 'ORTHOTROPE' ;",
             f"MA = 'MATE' MO 'KD1' {num(d1)} 'KD2' {num(d2)} 'CDIF' {num(cdif)} ;",
             "TOP = 'POIN' V 'DROI' (0. 0.5) (1. 0.5) 1.E-6 ;", "CL = ('BLOQ' 'CO' (RIGHT 'ET' TOP)) ;",
             f"E = {cosine(1.0)} * {cosine(0.5, 'Y')} ;",
             *march(nodal("E"), every(1 / lam / steps, steps), "TAB . 'RELAXATION_THETA' = 0.5 ;"),
             f"C = TAB . 'CONCENTRATIONS' . {steps} ;")
    c.error("error", "C", f"{num(math.exp(-1))} * E", 1.0, tol=tol)
    return c.out("corner", "'EXTR' C 'CO' A", math.exp(-1), "exp(-(D1 kx^2 + D2 ky^2) t / CDIF)", 1.0, tol=tol)


def step(kind):
    """The face at x = L (slab) or x = 0 (half space) jumps to 1."""
    c = Case(*line(1.0, 100), "MO = 'MODE' V 'DIFFUSION' ; MA = 'MATE' MO 'KD' 0.02 'CDIF' 0.5 ;",
             f"CL = 'BLOQ' 'CO' {'B' if kind == 'slab' else 'A'} ;")
    end, steps = (10.0 if kind == "slab" else 0.4), 1000
    c.add(*march("'MANU' 'CHPO' V 1 'CO' 0. 'NATU' 'DIFFUS'", every(end / steps, steps),
                 f"TAB . 'CHARGEMENT' = 'CHAR' 'CIMP' ('DEPI' CL 1.) ('EVOL' 'MANU' ('PROG' 0. {num(end)}) ('PROG' 1. 1.)) ;"),
          f"C = TAB . 'CONCENTRATIONS' . {steps} ;")
    for i, x in enumerate((0.0, 0.5, 0.8) if kind == "slab" else (0.05, 0.1, 0.2, 0.4)):
        value = cf.step_slab(x, end, 1.0, 0.02, 0.5) if kind == "slab" else cf.step_half_space(x, end, 0.02, 0.5)
        why = "Fourier series" if kind == "slab" else "erfc(x / (2 sqrt(D t / CDIF)))"
        c.out(f"c{i}", f"'EXTR' C 'CO' ('POIN' V 'PROC' ('POIN' {num(x)}))", value, why, 1.0, tol=1e-3)
    return c


def filling(theta):
    """A constant flux fills an insulated slab: a parabola that rises evenly."""
    d, cdif, q, end = 0.5, 0.2, 3.0, 4.0
    c = Case(*line(1.0, 4, "SEG3"), "MO = 'MODE' V 'DIFFUSION' 'INCO' 'NA' 'JNA' ;",
             f"MA = 'MATE' MO 'KD' {num(d)} 'CDIF' {num(cdif)} ;", f"E = {num(q / (2 * d))} * X * X ;",
             "EV = 'EVOL' 'MANU' ('PROG' 0. 10.) ('PROG' 1. 1.) ;",
             *march(nodal("E", "NA"), "'PROG' 0. 0.3 1. 4.", f"TAB . 'CHARGEMENT' = 'CHAR' 'QCO' ('FORC' 'JNA' {num(q)} B) EV ;",
                    f"TAB . 'RELAXATION_THETA' = {num(theta)} ;", blocked="CL"))
    c.lines = [ln for ln in c.lines if "BLOCAGES" not in ln]
    return c.error("error", "(TAB . 'CONCENTRATIONS' . 3)", f"E + {num(q * end / cdif)}", q * end / cdif, primal="NA")


def quasi_steady():
    """Without `CDIF` each time is a steady state of its own."""
    c = Case(*line(2.0, 4), "MO = 'MODE' V 'DIFFUSION' ; MA = 'MATE' MO 'KD' 0.5 ;", "CA = 'BLOQ' 'CO' A ; CB = 'BLOQ' 'CO' B ;",
             "EV = 'EVOL' 'MANU' ('PROG' 0. 10.) ('PROG' 0. 10.) ;",
             *march(None, "'PROG' 1. 3.", "TAB . 'CHARGEMENT' = ('CHAR' 'CIMP' ('DEPI' CB 2.) EV)"
                    " 'ET' ('CHAR' 'QCO' ('SOUR' MO 0.5 V) EV) ;", blocked="CA 'ET' CB"))
    for k, t in ((1, 1.0), (2, 3.0)):
        c.error(f"error{k}", f"(TAB . 'CONCENTRATIONS' . {k})", f"{num(t)} * (X + (0.5 * X * (2. - X)))", 2 * t)
    return c


def two_fields(load=None):
    """Heat and two species, each at its own pace, in one calculation. A `load`
    comes with its history `EV`."""
    c = Case(*line(1.0, 10), "BIS = V 'PLUS' ('POIN' 5.) ; B2 = B 'PLUS' ('POIN' 5.) ; 'ELIM' 1.E-6 BIS B2 ;",
             f"E = {cosine(1.0)} ; E2 = 'COS' (90. * (('COOR' 1 BIS) - 5.)) ;",
             "MT = 'MODE' V 'THERMIQUE' ; M1 = 'MODE' V 'DIFFUSION' ; M2 = 'MODE' BIS 'DIFFUSION' 'INCO' 'C2' ;",
             "MO = MT 'ET' M1 'ET' M2 ;", "MA = ('MATE' MT 'K' 2. 'C' 1. 'RHO' 1.) 'ET' ('MATE' M1 'KD' 0.1 'CDIF' 1.)"
             " 'ET' ('MATE' M2 'KD' 1. 'CDIF' 1.) ;", "CL = ('BLOQ' 'CO' B) 'ET' ('BLOQ' 'C2' B2) ;",
             *march(f"({nodal('E')}) 'ET' ({nodal('E2', 'C2')})", every(0.05, 10),
                    "TAB . 'BLOCAGES_THERMIQUES' = 'BLOQ' 'T' B ;", "TAB . 'TEMPERATURES' = 'TABL' ;",
                    f"TAB . 'TEMPERATURES' . 0 = {nodal('E', 'T')} ;",
                    *(["EV = 'EVOL' 'MANU' ('PROG' 0. 1.) ('PROG' 1. 1.) ;", f"TAB . 'CHARGEMENT' = {load} ;"]
                      if load else [])))
    for name, d, field, at in (("T", 2.0, "TEMPERATURES", "A"), ("CO", 0.1, "CONCENTRATIONS", "A"),
                               ("C2", 1.0, "CONCENTRATIONS", "('POIN' BIS 'PROC' ('POIN' 5.))")):
        c.out(name.lower(), f"'EXTR' (TAB . '{field}' . 10) '{name}' {at}",
              cf.discrete_mode(1.0, d, 1.0, 10, 0.05, 10, 1.0), "decay of the discrete mode", 1.0)
    return c


def two_species_loads():
    """A source in the second species and an imposed value of the first, both
    steady: each has the closed form of its own."""
    c = Case(*line(1.0, 4), "W = V 'PLUS' ('POIN' 5.) ; AW = 'POIN' W 'PROC' ('POIN' 5.) ; BW = 'POIN' W 'PROC' ('POIN' 6.) ;",
             "M1 = 'MODE' V 'DIFFUSION' ; M2 = 'MODE' W 'DIFFUSION' 'INCO' 'C2' ; MO = M1 'ET' M2 ;",
             "MA = ('MATE' M1 'KD' 2.) 'ET' ('MATE' M2 'KD' 0.5) ;", "C1 = 'BLOQ' 'CO' B ; C2 = 'BLOQ' 'C2' BW ;",
             "EV = 'EVOL' 'MANU' ('PROG' 0. 1.) ('PROG' 1. 1.) ;",
             *march(None, "'PROG' 1.", "TAB . 'CHARGEMENT' = ('CHAR' 'QC2' ('SOUR' M2 1. W) EV)"
                    " 'ET' ('CHAR' 'CIMP' ('DEPI' C1 3.) EV) ;", blocked="C1 'ET' C2"),
             "C = TAB . 'CONCENTRATIONS' . 1 ;")
    c.out("co", "'EXTR' C 'CO' A", 3.0, "the imposed value, no source", 3.0)
    return c.out("c2", "'EXTR' C 'C2' AW", 1.0, "s L^2 / 2D", 1.0)


# --- archives ----------------------------------------------------------------

def archive():
    """Model, material, matrices and fields read back; the march goes on from them."""
    c = Case(*line(1.0, 10), "MO = 'MODE' V 'DIFFUSION' 'INCO' 'CL' 'JCL' ;", "MA = 'MATE' MO 'KD' 2. 'CDIF' 0.5 ;",
             "CL = 'BLOQ' 'CL' B ; K = 'COND' MO MA ; M = 'CAPA' MO MA ;", f"E = {cosine(1.0)} ;",
             "F = ('SOUR' MO 4. V) 'ET' ('DEPI' CL 3.) ;",
             *march(nodal("E", "CL"), every(0.01, 5)), "U = TAB . 'CONCENTRATIONS' . 5 ;",
             "'OPTI' 'SAUV' 'etat.sauv' ; 'SAUV' V MO MA CL K M E F U X ;",
             *(f"OUBL {name} ;" for name in "V MO MA CL K M E F U X".split()),
             "'OPTI' 'REST' 'etat.sauv' ; 'REST' ;", "C = 'RESO' (K 'ET' CL) F ;")
    c.error("steady_error", "C", "3. + (1. - (X * X))", 4.0, primal="CL")
    c.add("D = 'RESO' M ('SOUR' MO (0.5 * 7.) V) ;")
    c.extremes("capacity", "'EXCO' D 'CL'", 7.0, "capacity matrix of a uniform concentration", 7.0, "mol/m3")
    c.add(*march("U", every(0.01, 5), table="TB"))
    return c.error("resumed_error", "(TB . 'CONCENTRATIONS' . 5)",
                   f"{num(cf.discrete_mode(1.0, 2.0, 0.5, 10, 0.01, 10, 1.0))} * E", 1.0, primal="CL")


# --- refusals ----------------------------------------------------------------

def negatives():
    square = rectangle("QUA4", 1.0, 1.0, 1, 1)
    model = "MO = 'MODE' V 'DIFFUSION' ;"

    def mate(text, law="", extra=()):
        return Case(*square, f"MO = 'MODE' V 'DIFFUSION' {law} ;", *extra, f"MA = 'MATE' MO {text} ;")

    def driven(material, *settings, head=square, mode=model, initial="'MANU' 'CHPO' V 1 'CO' 0. 'NATU' 'DIFFUS'"):
        return Case(*head, mode, f"MA = 'MATE' MO {material} ;", "CL = 'BLOQ' 'CO' A ;",
                    "EV = 'EVOL' 'MANU' ('PROG' 0. 1.) ('PROG' 1. 1.) ;", *march(initial, "'PROG' 0. 1.", *settings))

    value, unsupported, invalid = ("invalid_parameter", "VALEUR"), ("unsupported", "NON DISPONIBLE"), ("invalid_operand", "OPERANDE")
    missing, wrong = ("missing_parameter", "MODELE"), ("invalid_parameter", "MODELE")
    field = "K = 'MANU' 'CHML' MO 'SCAL' -1. ;"
    for name, case, (category, kind), *words in (
            ("kd_zero", mate("'KD' 0."), value, "KD"),
            ("kd_negative", mate("'KD' -1."), value, "KD"),
            ("cdif_negative", mate("'KD' 1. 'CDIF' -0.1"), value, "CDIF"),
            ("cdif_zero", mate("'KD' 1. 'CDIF' 0."), value, "CDIF"),
            ("kd2_negative", mate("'KD1' 1. 'KD2' -1.", "'ORTHOTROPE'"), value, "KD2"),
            ("kd_field_negative", mate("'KD' K", extra=(field,)), value, "KD"),
            ("kd_turned_negative", Case(*square, model, "MA = 'MATE' MO 'KD' 1. ;", "K = 'COND' MO (-1. * MA) ;"), value, "KD"),
            # No number of the language is infinite or undefined: it is refused before MATE.
            ("kd_infinite", mate("'KD' (1.E300 * 1.E300)"), ("arithmetic", "ARITHMETIQUE"), "non fini"),
            ("kd_undefined", mate("'KD' ((0. - 1.) ** 0.5)"), ("arithmetic", "ARITHMETIQUE"), "non fini"),
            ("kd_missing", Case(*square, model, "MA = 'MATE' MO 'CDIF' 1. ;", "K = 'COND' MO MA ;"), missing, "KD", "absent"),
            ("kd2_missing", Case(*square, "MO = 'MODE' V 'DIFFUSION' 'ORTHOTROPE' ;", "MA = 'MATE' MO 'KD1' 1. ;",
                                 "K = 'COND' MO MA ;"), missing, "KD2", "absent"),
            ("cdif_missing", Case(*square, model, "MA = 'MATE' MO 'KD' 1. ;", "K = 'CAPA' MO MA ;"), missing, "CDIF", "absent"),
            ("thermal_name", mate("'K' 1."), wrong, "K", "inconnu"),
            ("kd_curve", mate("'KD' EV", extra=("EV = 'EVOL' 'MANU' 'CO' ('PROG' 0. 1.) 'KD' ('PROG' 1. 2.) ;",)),
             unsupported, "KD", "variable"),
            *((law.lower(), Case(*square, f"MO = 'MODE' V 'DIFFUSION' '{law}' ;"), unsupported, law)
              for law in ("SORET", "UTILISATEUR", "ANISOTROPE", "ADVECTION", "COQ4", "JOI1", "QUAF")),
            ("quaf_mesh", Case(*square, "V = 'CHAN' 'QUAF' V ;", model), unsupported, "QUA9"),
            ("line_around_axis", Case("'OPTI' 'DIME' 2 'ELEM' 'SEG2' 'MODE' 'AXIS' ;", "V = 'DROI' 1 (1. 0.) (2. 0.) ;", model),
             unsupported, "SEG2", "AXIS"),
            ("inco_long", Case(*square, "MO = 'MODE' V 'DIFFUSION' 'INCO' 'CO2' ;"), value, "INCO", "CO2"),
            ("inco_reserved", Case(*square, "MO = 'MODE' V 'DIFFUSION' 'INCO' 'T' ;"), value, "INCO"),
            ("inco_two_duals", Case(*square, "M1 = 'MODE' V 'DIFFUSION' 'INCO' 'C1' 'J1' ;", "M2 = 'MODE' V 'DIFFUSION' 'INCO' 'C1' ;"),
             value, "INCO", "J1"),
            *((f"inco_{name}", Case(*square, f"MO = 'MODE' V 'DIFFUSION' 'INCO' {pair} ;"), value, "INCO", word)
              for name, pair, word in (("flux", "'CO' 'FLUX'", "FLUX est reserve"), ("sour", "'CO' 'SOUR'", "SOUR est reserve"),
                                       ("cimp", "'CO' 'CIMP'", "CIMP est reserve"), ("heat", "'T' 'Q'", "T est reserve"), ("same", "'CO' 'CO'", "sa duale"))),
            ("no_start", driven("'KD' 1. 'CDIF' 1.", initial=None), invalid, "CONCENTRATIONS . 0"),
            ("with_mechanics", driven("'KD' 1. 'CDIF' 1. 'YOUN' 1. 'NU' 0.3",
                                      mode="MO = ('MODE' V 'DIFFUSION') 'ET' ('MODE' V 'MECANIQUE') ;"),
             unsupported, "DIFFUSION", "MECANIQUE"),
            ("flux_load", driven("'KD' 1. 'CDIF' 1.", "TAB . 'CHARGEMENT' = 'CHAR' 'FLUX' ('FLUX' MO 1. FACE) EV ;"),
             unsupported, "CHARGEMENT", "FLUX"),
            ("heat_load", driven("'KD' 1. 'CDIF' 1.", "TAB . 'CHARGEMENT' = 'CHAR' 'QCO' ('FORC' 'Q' 1. B) EV ;"),
             invalid, "CHARGEMENT QCO"),
            ("other_species_load", two_fields("'CHAR' 'QC2' ('SOUR' M1 1. V) EV"), invalid, "CHARGEMENT QC2", "QCO"),
            ("theta", driven("'KD' 1. 'CDIF' 1.", "TAB . 'RELAXATION_THETA' = 0.2 ;"), value, "theta")):
        yield f"neg_{name}", case, category, [kind, *words]


# --- lists -------------------------------------------------------------------

def cases():
    yield "df_1d_dirichlet", dirichlet()
    for kind in ("SEG2", "SEG3"):
        yield f"df_1d_source_{kind.lower()}", source_flux(line(2.0, 6, kind), "'FICK'", 2.0, 0.8, 1.0, "'KD' 0.8", "'FORC' 'QCO' {} B")
    bar = ["'OPTI' 'DIME' 2 'ELEM' 'SEG2' ;", "A = 0. 0. ; B = 2. 0. ;", "V = 'DROI' 6 A B ; X = 'COOR' 1 V ;"]
    yield "df_bar_source", source_flux(bar, "'FICK'", 2.0, 0.8, 1.0, "'KD' 0.8 'SECT' 1.", "'FORC' 'QCO' {} B", " 'BARR'")
    yield "df_layers", layers(False)
    yield "df_layers_field", layers(True)
    yield "df_2d_bilinear_iso", bilinear("'FICK' 'ISOTROPE'", "'KD' 0.6")
    yield "df_2d_bilinear_ortho", bilinear("'ORTHOTROPE'", "'KD1' 5. 'KD2' 0.5")
    for kind in ("QUA4", "QUA8", "TRI6"):
        yield (f"df_2d_source_{kind.lower()}",
               source_flux(rectangle(kind, 2.0, 1.0, 4, 2), "'FICK'", 2.0, 0.8, 1.0, "'KD' 0.8", "'FLUX' MO {} FACE", grad=("CO,X", "CO,Y")))
    for kind in ("QUA8", "TRI6"):
        for turned in (False, True):
            yield f"df_2d_ortho_{'turned_' if turned else ''}{kind.lower()}", quadratic_plane(kind, turned)
    for kind in ("CUB8", "TET4", "CU20", "TE10"):
        yield f"df_3d_linear_{kind.lower()}", solid(kind, False)
        yield f"df_3d_quadratic_{kind.lower()}", solid(kind, True)
    yield "df_3d_flux_cub8", source_flux(box("CUB8"), "'FICK'", 1.0, 0.8, 1.0, "'KD' 0.8", "'FLUX' MO {} FACE", grad=("CO,X", "CO,Y", "CO,Z"))
    yield "df_axis_qua8", annulus("QUA8", 20, 1e-6)
    yield "df_axis_qua4", annulus("QUA4", 40, 1e-4)
    yield "df_axis_order", annulus_order()
    yield "df_capacity", capacity()
    yield "df_mode_euler", mode_1d("SEG2", 10, 1.0, 20)
    yield "df_mode_crank_nicolson", mode_1d("SEG2", 10, 0.5, 20)
    yield "df_mode_seg3", mode_1d("SEG3", 20, 0.5, 200, 1e-5)
    yield "df_mode_euler_order", euler_order()
    yield "df_mode_2d_qua8", mode_2d("QUA8", 1e-4)
    yield "df_mode_2d_tri6", mode_2d("TRI6", 1e-4)
    yield "df_step_slab", step("slab")
    yield "df_step_erfc", step("half")
    yield "df_filling_euler", filling(1.0)
    yield "df_filling_crank_nicolson", filling(0.5)
    yield "df_quasi_steady", quasi_steady()
    yield "df_heat_and_two_species", two_fields()
    yield "df_two_species_loads", two_species_loads()
    yield "df_archive", archive()


def build():
    files, entries = {}, []

    def add(name, case, entry):
        head = [f"* gibiane-rust original case {name}. SI units.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + case.lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        files[f"{name}.dgibi"] = text
        entries.append({"id": name, "path": f"{name}.dgibi",
                        "sha256": hashlib.sha256(text.encode()).hexdigest(), **entry})

    for name, case in cases():
        add(name, case, {"kind": "diffusion", "parameters": {"case": {"value": name}}, "references": case.refs,
                         "expected_markers": [f"GBM {k} =" for k in case.refs] + ["GBM_END"]})
    for name, case, category, contains in negatives():
        add(name, case, {"expected_error": True, "error_category": category,
                         "engine_diagnostic": {"contains": contains, "demonstrates_category": True}})
    files["manifest.json"] = json.dumps({
        "schema_version": 1, "corpus_version": "diffusion-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": " ".join(__doc__.split("Tolerances, ")[1].split()),
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done", "cases": entries}, indent=1) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
