#!/usr/bin/env python3
"""Writes the thermo-mechanical inputs and their manifest.

References are closed forms, or a 1D solver written here that shares no code
with the engine. Nothing below comes from an engine run.

Units SI. E = 200 GPa, NU = 0.3, ALPH = 1.2E-5 /K.

Tolerances, fixed before the first run (`SCALE` is the natural size of the
quantity, so that a zero reference still has a bound):

* direct branch (one LDLt solve, exact discrete solution): rtol 1e-9,
  atol 1e-9 SCALE;
* PASAPAS (PRECISION 1e-10 asked, linear or piecewise linear law):
  rtol 1e-8, atol 1e-8 SCALE, two orders above the asked residual;
* transverse gradient on QUA4, which cannot bend: the element of side h
  holds a parasitic strain of order ALPH G h, so |stress| <= E ALPH G h and
  |v_tip error| <= ALPH G h^2. `run.py` also asks each halving of h to divide
  both errors by at least 1.8.
"""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
E, NU, A = 200e9, 0.3, 1.2e-5
SECT = 0.01
SIGY = 150e6

DIRECT, PASA = 1e-9, 1e-8
U_SCALE = A * 100.0           # m, for a unit length and 100 K
S_SCALE = E * A * 100.0       # Pa
N_SCALE = S_SCALE * SECT      # N


def ref(value, unit, formula, tol, scale):
    return {"value": value, "unit": unit, "formula": formula, "rtol": tol, "atol": tol * scale}


def bound(value, atol, unit, formula):
    return {"value": value, "unit": unit, "formula": formula, "rtol": 0.0, "atol": atol}


def num(x):
    """A Gibiane real."""
    s = repr(float(x))
    if "e" in s and "." not in s:
        s = s.replace("e", ".e")
    return s.upper()


def out(name, expr):
    return [f"V_{name} = {expr} ;",
            f"'MESS' 'GBM {name} =' ('CHAI' 'FORMAT' '(E23.15)' V_{name}) ;"]


def extremes(name, field, comp):
    return (out(f"{name}_min", f"'MINI' ('EXCO' {field} '{comp}')")
            + out(f"{name}_max", f"'MAXI' ('EXCO' {field} '{comp}')"))


def both(refs, name, value, unit, formula, tol, scale):
    refs[f"{name}_min"] = ref(value, unit, formula, tol, scale)
    refs[f"{name}_max"] = ref(value, unit, formula, tol, scale)


def material(model="MOM", extra=""):
    return f"MAM = 'MATE' {model} 'YOUN' {num(E)} 'NU' {NU} 'ALPH' {num(A)}{extra} ;"


def bar_mesh(n, length=1.0, extra=""):
    return ["'OPTI' 'DIME' 3 'ELEM' 'SEG2' ;",
            "P1 = 0. 0. 0. ;", f"P2 = {num(length)} 0. 0. ;",
            f"LIG = 'DROI' {n} P1 P2 ;",
            "MOM = 'MODE' LIG 'MECANIQUE' 'ELASTIQUE' 'BARR' ;",
            f"MAM = 'MATE' MOM 'YOUN' {num(E)} 'NU' {NU} 'ALPH' {num(A)} 'SECT' {SECT}{extra} ;",
            "CL1 = 'BLOQ' 'UX' P1 ;", "CL2 = 'BLOQ' 'UX' P2 ;",
            "CYZ = ('BLOQ' 'UY' LIG) 'ET' ('BLOQ' 'UZ' LIG) ;"]


def square_mesh(elem, mode, nx, ny, lx=1.0, ly=1.0):
    return [f"'OPTI' 'DIME' 2 'ELEM' '{elem}' 'MODE' 'PLAN' '{mode}' ;",
            "PA = 0. 0. ;", f"PB = {num(lx)} 0. ;", f"PC = {num(lx)} {num(ly)} ;", f"PD = 0. {num(ly)} ;",
            f"LB = 'DROI' {nx} PA PB ;", f"LR = 'DROI' {ny} PB PC ;",
            f"LT = 'DROI' {nx} PC PD ;", f"LL = 'DROI' {ny} PD PA ;",
            "SUR = 'DALL' LB LR LT LL ;",
            "MOM = 'MODE' SUR 'MECANIQUE' 'ELASTIQUE' ;"]


def cube_mesh():
    return ["'OPTI' 'DIME' 3 'ELEM' 'CUB8' ;",
            "PA = 0. 0. 0. ;", "PB = 1. 0. 0. ;",
            "L1 = 'DROI' 2 PA PB ;",
            "F1 = L1 'TRAN' 2 (0. 1. 0.) ;",
            "VOL = F1 'VOLU' 2 'TRAN' (0. 0. 1.) ;",
            "MOM = 'MODE' VOL 'MECANIQUE' 'ELASTIQUE' ;",
            material()]


def thermal_stress(temperature, tref=""):
    return [f"ETH = 'EPTH' MOM MAM {temperature}{tref} ;",
            "STH = 'ELAS' MOM ETH MAM ;",
            "FTH = 'BSIG' MOM STH MAM ;"]


def solve(name, blocks):
    return [f"K_{name} = ('RIGI' MOM MAM) 'ET' {blocks} ;",
            f"U_{name} = 'RESO' K_{name} FTH ;",
            f"S_{name} = ('SIGM' MOM MAM U_{name}) '-' STH ;"]


# --- direct branch -----------------------------------------------------------

def free_square(mode):
    dt, factor = 100.0, (1.0 if mode == "CONT" else 1.0 + NU)
    lines = square_mesh("QUA4", mode, 4, 4) + [material()]
    lines += ["TF = 'MANU' 'CHPO' SUR 1 'T' 120. ;"] + thermal_stress("TF", " 20.")
    # Rigid motions only: the origin, and UY at B.
    lines += solve("F", "('BLOQ' 'UX' LL) 'ET' ('BLOQ' 'UY' LB)")
    lines += out("ux", "'EXTR' U_F 'UX' PC") + out("uy", "'EXTR' U_F 'UY' PC")
    refs = {k: ref(factor * A * dt, "m", "ALPH DT L (times 1+NU in plane strain)", DIRECT, U_SCALE)
            for k in ("ux", "uy")}
    for comp in ("SMXX", "SMYY", "SMXY"):
        lines += extremes(comp.lower(), "S_F", comp)
        both(refs, comp.lower(), 0.0, "Pa", "free expansion", DIRECT, S_SCALE)
    if mode == "DEFO":
        lines += extremes("smzz", "S_F", "SMZZ")
        both(refs, "smzz", -E * A * dt, "Pa", "-E ALPH DT", DIRECT, S_SCALE)
    return lines, refs


def clamped_square(mode, dt):
    s = -E * A * dt / ((1 - NU) if mode == "CONT" else (1 - 2 * NU))
    lines = square_mesh("QUA4", mode, 4, 4) + [material()]
    lines += [f"TF = 'MANU' 'CHPO' SUR 1 'T' {num(dt)} ;"] + thermal_stress("TF")
    lines += ["EDGE = LB 'ET' LR 'ET' LT 'ET' LL ;", "CLA = ('BLOQ' 'UX' EDGE) 'ET' ('BLOQ' 'UY' EDGE) ;"]
    lines += solve("C", "CLA")
    lines += ["R = 'REAC' CLA U_C ;", "RR = 'RESU' ('REDU' R LR) ;", "RT = 'RESU' ('REDU' R LT) ;"]
    # The corner nodes of a side belong to two sides: their other component is
    # not part of the resultant read here.
    lines += out("rx_right", "'MAXI' ('EXCO' RR 'FX')") + out("ry_top", "'MAXI' ('EXCO' RT 'FY')")
    refs = {k: ref(s * 1.0, "N/m", "stress times side", DIRECT, S_SCALE) for k in ("rx_right", "ry_top")}
    for comp in ("SMXX", "SMYY"):
        lines += extremes(comp.lower(), "S_C", comp)
        both(refs, comp.lower(), s, "Pa", "-E ALPH DT/(1-NU) or /(1-2NU)", DIRECT, S_SCALE)
    return lines, refs


def uniaxial_square(dt):
    lines = square_mesh("QUA4", "CONT", 4, 2, 2.0, 1.0) + [material()]
    lines += [f"TF = 'MANU' 'CHPO' SUR 1 'T' {num(dt)} ;"] + thermal_stress("TF")
    lines += ["CLA = ('BLOQ' 'UX' (LL 'ET' LR)) 'ET' ('BLOQ' 'UY' LB) ;"]
    lines += solve("C", "CLA")
    lines += ["R = 'REAC' CLA U_C ;", "RR = 'RESU' ('REDU' R LR) ;"]
    lines += out("uy_top", "'EXTR' U_C 'UY' PC") + out("rx_right", "'MAXI' ('EXCO' RR 'FX')")
    s = -E * A * dt
    refs = {"uy_top": ref((1 + NU) * A * dt, "m", "(1+NU) ALPH DT H", DIRECT, U_SCALE),
            "rx_right": ref(s * 1.0, "N/m", "-E ALPH DT H", DIRECT, S_SCALE)}
    for comp, v in (("SMXX", s), ("SMYY", 0.0), ("SMXY", 0.0)):
        lines += extremes(comp.lower(), "S_C", comp)
        both(refs, comp.lower(), v, "Pa", "uniaxial restraint", DIRECT, S_SCALE)
    return lines, refs


def cube():
    dt = 100.0
    lines = cube_mesh() + ["TF = 'MANU' 'CHPO' VOL 1 'T' 100. ;"] + thermal_stress("TF")
    lines += ["X = 'COOR' 1 VOL ;", "Y = 'COOR' 2 VOL ;", "Z = 'COOR' 3 VOL ;",
              "FX0 = 'POIN' VOL 'PLAN' (0. 0. 0.) (0. 1. 0.) (0. 0. 1.) 1.E-6 ;",
              "FY0 = 'POIN' VOL 'PLAN' (0. 0. 0.) (1. 0. 0.) (0. 0. 1.) 1.E-6 ;",
              "FZ0 = 'POIN' VOL 'PLAN' (0. 0. 0.) (1. 0. 0.) (0. 1. 0.) 1.E-6 ;",
              "PX = 'POIN' VOL 'PROC' (1. 1. 1.) ;"]
    lines += solve("F", "('BLOQ' 'UX' FX0) 'ET' ('BLOQ' 'UY' FY0) 'ET' ('BLOQ' 'UZ' FZ0)")
    lines += ["ENV = 'ENVE' VOL ;",
              "CLA = ('BLOQ' 'UX' ENV) 'ET' ('BLOQ' 'UY' ENV) 'ET' ('BLOQ' 'UZ' ENV) ;"]
    lines += solve("C", "CLA")
    refs = {}
    for c in ("UX", "UY", "UZ"):
        lines += out(c.lower(), f"'EXTR' U_F '{c}' PX")
        refs[c.lower()] = ref(A * dt, "m", "ALPH DT L", DIRECT, U_SCALE)
    for comp in ("SMXX", "SMYY", "SMZZ"):
        lines += extremes("free_" + comp.lower(), "S_F", comp) + extremes(comp.lower(), "S_C", comp)
        both(refs, "free_" + comp.lower(), 0.0, "Pa", "free expansion", DIRECT, S_SCALE)
        both(refs, comp.lower(), -E * A * dt / (1 - 2 * NU), "Pa", "-E ALPH DT/(1-2NU)", DIRECT, S_SCALE)
    return lines, refs


def uniform_bar(dt):
    lines = bar_mesh(4, 2.0) + [f"TF = 'MANU' 'CHPO' LIG 1 'T' {num(dt)} ;"] + thermal_stress("TF")
    lines += solve("F", "CL1 'ET' CYZ") + solve("C", "CL1 'ET' CL2 'ET' CYZ")
    lines += ["R = 'REAC' (CL1 'ET' CL2) U_C ;"]
    n = -E * A * dt * SECT
    lines += out("u_end", "'EXTR' U_F 'UX' P2") + extremes("n_free", "S_F", "EFFX")
    lines += extremes("n", "S_C", "EFFX")
    lines += out("r_left", "'EXTR' R 'FX' P1") + out("r_right", "'EXTR' R 'FX' P2")
    refs = {"u_end": ref(A * dt * 2.0, "m", "ALPH DT L", DIRECT, U_SCALE),
            "r_left": ref(-n, "N", "E A ALPH DT", DIRECT, N_SCALE),
            "r_right": ref(n, "N", "-E A ALPH DT", DIRECT, N_SCALE)}
    both(refs, "n_free", 0.0, "N", "free", DIRECT, N_SCALE)
    both(refs, "n", n, "N", "-E A ALPH DT", DIRECT, N_SCALE)
    return lines, refs


def profile_bar(n, power):
    """Clamped bar with T = 100 x**power nodally: the discrete solution has the
    element mean of the interpolated temperature."""
    h = 1.0 / n
    nodal = [100.0 * (i * h) ** power for i in range(n + 1)]
    means = [(nodal[i] + nodal[i + 1]) / 2 for i in range(n)]
    mean = sum(means) / n
    u_mid = A * sum((m - mean) * h for m in means[: n // 2])
    force = -E * A * mean * SECT
    lines = bar_mesh(n) + ["X = 'COOR' 1 LIG ;",
                           "TF = 'NOMC' 'T' (100. '*' " + ("X" if power == 1 else "(X '*' X)") + ") ;"]
    lines += thermal_stress("TF") + solve("C", "CL1 'ET' CL2 'ET' CYZ")
    lines += ["R = 'REAC' (CL1 'ET' CL2) U_C ;"]
    lines += extremes("n", "S_C", "EFFX") + out("r_right", "'EXTR' R 'FX' P2")
    refs = {"r_right": ref(force, "N", "-E A ALPH mean(T_h)", DIRECT, N_SCALE)}
    both(refs, "n", force, "N", "-E A ALPH mean(T_h)", DIRECT, N_SCALE)
    if n % 2 == 0:
        lines += ["PM = 'POIN' LIG 'PROC' (0.5 0. 0.) ;"] + out("u_mid", "'EXTR' U_C 'UX' PM")
        refs["u_mid"] = ref(u_mid, "m", "ALPH int(T_h - mean)", DIRECT, U_SCALE)
    return lines, refs


def gradient(elem, ny):
    """Free rectangle 2 x 1 in plane stress under T = G y: stress free,
    ux = ALPH G x y, uy = ALPH G (y**2 - x**2)/2."""
    g, lx, ly, h = 100.0, 2.0, 1.0, 1.0 / ny
    lines = square_mesh(elem, "CONT", 2 * ny, ny, lx, ly) + [material()]
    lines += ["Y = 'COOR' 2 SUR ;", "TF = 'NOMC' 'T' (100. '*' Y) ;"] + thermal_stress("TF")
    lines += solve("F", "('BLOQ' 'UX' LL) 'ET' ('BLOQ' 'UY' PA)")
    lines += out("ux_pc", "'EXTR' U_F 'UX' PC") + out("uy_pb", "'EXTR' U_F 'UY' PB")
    for comp in ("SMXX", "SMYY", "SMXY"):
        lines += extremes(comp.lower(), "S_F", comp)
    ux, uy = A * g * lx * ly, -A * g * lx * lx / 2
    refs = {}
    if elem == "QUA8":
        refs["ux_pc"] = ref(ux, "m", "ALPH G L H", DIRECT, U_SCALE)
        refs["uy_pb"] = ref(uy, "m", "-ALPH G L^2/2", DIRECT, U_SCALE)
        for comp in ("smxx", "smyy", "smxy"):
            both(refs, comp, 0.0, "Pa", "compatible strain", DIRECT, S_SCALE)
    else:
        refs["ux_pc"] = bound(ux, A * g * h * h, "m", "ALPH G L H, locking bound ALPH G h^2")
        refs["uy_pb"] = bound(uy, A * g * h * h, "m", "-ALPH G L^2/2, locking bound ALPH G h^2")
        for comp in ("smxx", "smyy", "smxy"):
            for end in ("min", "max"):
                refs[f"{comp}_{end}"] = bound(0.0, E * A * g * h, "Pa", "locking bound E ALPH G h")
    return lines, refs


# --- PASAPAS, known temperatures --------------------------------------------

TIMES = [0.0, 1.0, 2.0, 3.0, 4.0]
HISTORY = [20.0, 120.0, 70.0, -60.0, 20.0]


def interp(t, xs, ys):
    for i in range(len(xs) - 1):
        if xs[i] <= t <= xs[i + 1]:
            return ys[i] + (ys[i + 1] - ys[i]) * (t - xs[i]) / (xs[i + 1] - xs[i])
    raise ValueError(t)


def prog(values):
    return "('PROG' " + " ".join(num(v) for v in values) + ")"


def table(model, mat, blocks, times, extra):
    return ["TAB = 'TABL' ;", f"TAB . 'MODELE' = {model} ;", f"TAB . 'CARACTERISTIQUES' = {mat} ;",
            f"TAB . 'BLOCAGES_MECANIQUES' = {blocks} ;", f"TAB . 'TEMPS_CALCULES' = {prog(times)} ;",
            "TAB . 'PRECISION' = 1.E-10 ;", *extra, "PASAPAS TAB ;"]


def known_history(reference):
    """A uniform bar of length 2 through heating, cooling below zero and back;
    half steps. `reference` None is the first temperature of the history."""
    times = [0.5 * i for i in range(1, 9)]
    zero = HISTORY[0] if reference is None else reference
    lines = bar_mesh(2, 2.0) + [f"EV = 'EVOL' 'MANU' {prog(TIMES)} {prog(HISTORY)} ;",
                                "CH = 'CHAR' 'T' ('MANU' 'CHPO' LIG 1 'T' 1.) EV ;"]
    extra = ["TAB . 'CHARGEMENT' = CH ;"]
    if reference is not None:
        extra.append(f"TAB . 'TALPHA_REFERENCE' = {num(reference)} ;")
    refs = {}
    for label, blocks in (("free", "CL1 'ET' CYZ"), ("cl", "CL1 'ET' CL2 'ET' CYZ")):
        lines += table("MOM", "MAM", blocks, times, extra)
        for k, t in enumerate([0.0] + times):
            dt = interp(t, TIMES, HISTORY) - zero
            if label == "free":
                lines += out(f"u{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) 'UX' P2")
                lines += out(f"nfree{k}", f"'MAXI' ('EXCO' (TAB . 'CONTRAINTES' . {k}) 'EFFX') 'ABS'")
                refs[f"u{k}"] = ref(A * dt * 2.0, "m", "ALPH (T-TREF) L", PASA, U_SCALE)
                refs[f"nfree{k}"] = ref(0.0, "N", "free", PASA, N_SCALE)
            else:
                force = -E * A * dt * SECT
                lines += out(f"n{k}", f"'MINI' ('EXCO' (TAB . 'CONTRAINTES' . {k}) 'EFFX')")
                lines += out(f"r{k}", f"'EXTR' (TAB . 'REACTIONS' . {k}) 'FX' P2")
                refs[f"n{k}"] = ref(force, "N", "-E A ALPH (T-TREF)", PASA, N_SCALE)
                refs[f"r{k}"] = ref(force, "N", "-E A ALPH (T-TREF)", PASA, N_SCALE)
    return lines, refs


def known_gradient():
    """T = G(t) y on the QUA8 rectangle: stress free at every time."""
    g = [0.0, 100.0, 40.0, -80.0, 0.0]
    lines = square_mesh("QUA8", "CONT", 4, 2, 2.0, 1.0) + [material()]
    lines += ["Y = 'COOR' 2 SUR ;", f"EV = 'EVOL' 'MANU' {prog(TIMES)} {prog(g)} ;",
              "CH = 'CHAR' 'T' ('NOMC' 'T' Y) EV ;"]
    lines += table("MOM", "MAM", "('BLOQ' 'UX' LL) 'ET' ('BLOQ' 'UY' PA)", TIMES,
                   ["TAB . 'CHARGEMENT' = CH ;"])
    refs = {}
    for k in range(1, len(TIMES)):
        lines += out(f"ux{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) 'UX' PC")
        lines += out(f"uy{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) 'UY' PB")
        lines += out(f"s{k}", f"'MAXI' ('EXCO' (TAB . 'CONTRAINTES' . {k}) 'SMXX') 'ABS'")
        refs[f"ux{k}"] = ref(A * g[k] * 2.0, "m", "ALPH G L H", PASA, U_SCALE)
        refs[f"uy{k}"] = ref(-A * g[k] * 2.0, "m", "-ALPH G L^2/2", PASA, U_SCALE)
        refs[f"s{k}"] = ref(0.0, "Pa", "free", PASA, S_SCALE)
    return lines, refs


def plastic_history(sub, elements=2):
    """Clamped perfectly plastic bar heated past yield, then cooled: the
    return mapping in one dimension, step by step."""
    corners = [0.0, 50.0, 100.0, 150.0, 50.0, -50.0, -100.0, 0.0]
    times = [i / sub for i in range(1, sub * (len(corners) - 1) + 1)]
    lines = bar_mesh(elements, 1.0)
    lines[4] = "MOM = 'MODE' LIG 'MECANIQUE' 'ELASTIQUE' 'PLASTIQUE' 'PARFAIT' 'BARR' ;"
    lines[5] = (f"MAM = 'MATE' MOM 'YOUN' {num(E)} 'NU' {NU} 'ALPH' {num(A)} 'SECT' {SECT} "
                f"'SIGY' {num(SIGY)} ;")
    lines += [f"EV = 'EVOL' 'MANU' {prog(range(len(corners)))} {prog(corners)} ;",
              "CH = 'CHAR' 'T' ('MANU' 'CHPO' LIG 1 'T' 1.) EV ;"]
    lines += table("MOM", "MAM", "CL1 'ET' CL2 'ET' CYZ", times, ["TAB . 'CHARGEMENT' = CH ;"])
    refs, plastic = {}, 0.0
    for k, t in enumerate(times, 1):
        dt = interp(t, list(range(len(corners))), corners)
        stress = E * (-A * dt - plastic)
        if abs(stress) > SIGY:
            plastic += (abs(stress) - SIGY) / E * math.copysign(1, stress)
            stress = math.copysign(SIGY, stress)
        if k % sub == 0:
            i = k // sub
            lines += out(f"n{i}", f"'MINI' ('EXCO' (TAB . 'CONTRAINTES' . {k}) 'EFFX')")
            lines += out(f"r{i}", f"'EXTR' (TAB . 'REACTIONS' . {k}) 'FX' P2")
            refs[f"n{i}"] = ref(stress * SECT, "N", "1D return mapping", PASA, N_SCALE)
            refs[f"r{i}"] = ref(stress * SECT, "N", "1D return mapping", PASA, N_SCALE)
    return lines, refs


# --- PASAPAS, computed temperatures -----------------------------------------

def gauss_solve(matrix, rhs):
    n = len(rhs)
    a = [row[:] + [b] for row, b in zip(matrix, rhs)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(a[r][c]))
        a[c], a[p] = a[p], a[c]
        for r in range(c + 1, n):
            f = a[r][c] / a[c][c]
            a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        x[r] = (a[r][n] - sum(a[r][j] * x[j] for j in range(r + 1, n))) / a[r][r]
    return x


def conduct(n, k, rho_c, initial, boundary, times, theta):
    """1D conduction on [0, 1], consistent capacity, theta scheme, both ends
    imposed by `boundary(t)`."""
    h = 1.0 / n
    cap = [[0.0] * (n + 1) for _ in range(n + 1)]
    cond = [[0.0] * (n + 1) for _ in range(n + 1)]
    for e in range(n):
        for i in range(2):
            for j in range(2):
                cap[e + i][e + j] += rho_c * h / 6 * (2 if i == j else 1)
                cond[e + i][e + j] += k / h * (1 if i == j else -1)
    values, t, history = list(initial), 0.0, [list(initial)]
    inner = range(1, n)
    for to in times:
        dt = to - t
        ends = boundary(to)
        new = [ends[0]] + [0.0] * (n - 1) + [ends[1]]
        lhs = [[cap[i][j] / dt + theta * cond[i][j] for j in inner] for i in inner]
        rhs = [sum((cap[i][j] / dt - (1 - theta) * cond[i][j]) * values[j] for j in range(n + 1))
               - sum((cap[i][j] / dt + theta * cond[i][j]) * new[j] for j in (0, n))
               for i in inner]
        new[1:n] = gauss_solve(lhs, rhs)
        values, t = new, to
        history.append(new)
    return history


def bar_structure(temperatures, initial):
    """Clamped bar: force and mid displacement from nodal temperatures."""
    n = len(initial) - 1
    d = [t - t0 for t, t0 in zip(temperatures, initial)]
    means = [(d[i] + d[i + 1]) / 2 for i in range(n)]
    mean = sum(means) / n
    return -E * A * mean * SECT, A * sum((m - mean) / n for m in means[: n // 2]), mean


def coupled_header(n, k, rho_c):
    return bar_mesh(n) + [
        "MOT = 'MODE' LIG 'THERMIQUE' 'ISOTROPE' 'BARR' ;",
        f"MAT = 'MATE' MOT 'K' {num(k)} 'RHO' 1. 'C' {num(rho_c)} 'SECT' {SECT} ;",
        "CT = ('BLOQ' 'T' P1) 'ET' ('BLOQ' 'T' P2) ;",
        "PM = 'POIN' LIG 'PROC' (0.5 0. 0.) ;"]


def coupled_table(times, theta, extra):
    return table("MOT 'ET' MOM", "MAT 'ET' MAM", "CL1 'ET' CL2 'ET' CYZ", times,
                 ["TAB . 'BLOCAGES_THERMIQUES' = CT ;", f"TAB . 'RELAXATION_THETA' = {num(theta)} ;",
                  "TAB . 'TEMPERATURES' = 'TABL' ;", "TAB . 'TEMPERATURES' . 0 = TI ;", *extra])


def coupled_outputs(steps, history, initial, lines, refs):
    n = len(initial) - 1
    for k in steps:
        force, u_mid, _ = bar_structure(history[k], initial)
        lines += out(f"t{k}", f"'EXTR' (TAB . 'TEMPERATURES' . {k}) 'T' PM")
        lines += out(f"n{k}", f"'MINI' ('EXCO' (TAB . 'CONTRAINTES' . {k}) 'EFFX')")
        lines += out(f"r{k}", f"'EXTR' (TAB . 'REACTIONS' . {k}) 'FX' P2")
        lines += out(f"u{k}", f"'EXTR' (TAB . 'DEPLACEMENTS' . {k}) 'UX' PM")
        refs[f"t{k}"] = ref(history[k][n // 2], "K", "independent theta scheme", PASA, 100.0)
        refs[f"n{k}"] = ref(force, "N", "-E A ALPH mean(T-T0)", PASA, N_SCALE)
        refs[f"r{k}"] = ref(force, "N", "-E A ALPH mean(T-T0)", PASA, N_SCALE)
        refs[f"u{k}"] = ref(u_mid, "m", "ALPH int(dT - mean)", PASA, U_SCALE)


def ramp(theta):
    """Left end heated from 0 to 100 K over two steps, then held, then brought
    back: a history with a gradient."""
    n, k, rho_c = 8, 1.0, 10.0
    times = [0.5 * i for i in range(1, 13)]
    curve_t, curve_f = [0.0, 1.0, 3.0, 4.0, 6.0], [0.0, 100.0, 100.0, -50.0, -50.0]
    initial = [0.0] * (n + 1)
    history = conduct(n, k, rho_c, initial, lambda t: (interp(t, curve_t, curve_f), 0.0), times, theta)
    lines = coupled_header(n, k, rho_c) + [
        "TI = 'MANU' 'CHPO' LIG 1 'T' 0. ;",
        f"EV = 'EVOL' 'MANU' {prog(curve_t)} {prog(curve_f)} ;",
        # DEPI must name the very BLOQ object held in BLOCAGES_THERMIQUES.
        "CT1 = 'BLOQ' 'T' P1 ;", "CT = CT1 'ET' ('BLOQ' 'T' P2) ;",
        "CH = 'CHAR' 'TIMP' ('DEPI' CT1 1.) EV ;"]
    lines += coupled_table(times, theta, ["TAB . 'CHARGEMENT' = CH ;"])
    refs = {}
    coupled_outputs([1, 2, 4, 8, 12], history, initial, lines, refs)
    # The direct branch of the engine on the temperatures PASAPAS computed.
    lines += thermal_stress("(TAB . 'TEMPERATURES' . 8)") + solve("D", "CL1 'ET' CL2 'ET' CYZ")
    lines += out("n8_direct", "'MINI' ('EXCO' S_D 'EFFX')")
    refs["n8_direct"] = ref(bar_structure(history[8], initial)[0], "N", "same state, EPTH/RESO",
                            PASA, N_SCALE)
    return lines, refs


def cooling():
    n, k, rho_c = 8, 1.0, 10.0
    times = [0.25 * i for i in range(1, 9)]
    initial = [100.0] * (n + 1)
    history = conduct(n, k, rho_c, initial, lambda t: (0.0, 0.0), times, 1.0)
    lines = coupled_header(n, k, rho_c) + ["TI = 'MANU' 'CHPO' LIG 1 'T' 100. ;"]
    lines += coupled_table(times, 1.0, [])
    refs = {}
    coupled_outputs([1, 2, 4, 8], history, initial, lines, refs)
    return lines, refs


def sine(n, steps):
    """Sine initial temperature relaxing to zero, the reference temperature
    being that initial field."""
    k, rho_c, end = 1.0, 10.0, 1.0
    times = [end * i / steps for i in range(1, steps + 1)]
    initial = [100.0 * math.sin(math.pi * i / n) if 0 < i < n else 0.0 for i in range(n + 1)]
    history = conduct(n, k, rho_c, initial, lambda t: (0.0, 0.0), times, 1.0)
    lines = coupled_header(n, k, rho_c) + [
        "X = 'COOR' 1 LIG ;", "TI = 'NOMC' 'T' (100. '*' ('SIN' (180. '*' X))) ;"]
    lines += coupled_table(times, 1.0, [])
    refs = {}
    force, _, _ = bar_structure(history[steps], initial)
    lines += out("t_end", f"'EXTR' (TAB . 'TEMPERATURES' . {steps}) 'T' PM")
    lines += out("n_end", f"'MINI' ('EXCO' (TAB . 'CONTRAINTES' . {steps}) 'EFFX')")
    refs = {"t_end": ref(history[steps][n // 2], "K", "independent theta scheme", PASA, 100.0),
            "n_end": ref(force, "N", "-E A ALPH mean(T-T0)", PASA, N_SCALE)}
    return lines, refs


def steady_2d():
    """All sides of a plane-stress square heated: at long times the temperature
    is uniform and the restraint biaxial."""
    lines = square_mesh("QUA4", "CONT", 4, 4)
    lines += [material(), "MOT = 'MODE' SUR 'THERMIQUE' 'ISOTROPE' ;",
              "MAT = 'MATE' MOT 'K' 50. 'RHO' 1. 'C' 1. ;",
              "EDGE = LB 'ET' LR 'ET' LT 'ET' LL ;", "CT = 'BLOQ' 'T' EDGE ;",
              "PM = 'POIN' SUR 'PROC' (0.5 0.5) ;",
              "EV = 'EVOL' 'MANU' ('PROG' 0. 60.) ('PROG' 1. 1.) ;"]
    lines += table("MOT 'ET' MOM", "MAT 'ET' MAM", "('BLOQ' 'UX' EDGE) 'ET' ('BLOQ' 'UY' EDGE)",
                   [10.0 * i for i in range(1, 7)],
                   ["TAB . 'BLOCAGES_THERMIQUES' = CT ;", "TAB . 'TEMPERATURES' = 'TABL' ;",
                    "TAB . 'TEMPERATURES' . 0 = 'MANU' 'CHPO' SUR 1 'T' 0. ;",
                    "TAB . 'CHARGEMENT' = 'CHAR' 'TIMP' ('DEPI' CT 100.) EV ;"])
    s = -E * A * 100.0 / (1 - NU)
    lines += out("t", "'EXTR' (TAB . 'TEMPERATURES' . 6) 'T' PM")
    refs = {"t": ref(100.0, "K", "steady state", PASA, 100.0)}
    for comp in ("SMXX", "SMYY"):
        lines += extremes(comp.lower(), "(TAB . 'CONTRAINTES' . 6)", comp)
        both(refs, comp.lower(), s, "Pa", "-E ALPH DT/(1-NU)", PASA, S_SCALE)
    return lines, refs


# --- refusals ----------------------------------------------------------------

def negatives():
    """`(id, lines, category, diagnostic words)`: inputs that must be refused.
    The words are the engine's and bind nothing on Cast3M."""
    base = bar_mesh(2, 1.0)
    cold = ["CH = 'CHAR' 'T' ('MANU' 'CHPO' LIG 1 'T' 1.) ('EVOL' 'MANU' ('PROG' 0. 1.) ('PROG' 0. 50.)) ;"]
    tab = table("MOM", "MAM", "CL1 'ET' CYZ", [1.0], ["TAB . 'CHARGEMENT' = CH ;"])
    yield ("neg_epth_no_t", base + ["TF = 'MANU' 'CHPO' LIG 1 'UX' 1. ;", "ETH = 'EPTH' MOM MAM TF ;"],
           "temperature_input", ["EPTH", "composante T"])
    yield ("neg_epth_partial_t", base + ["TF = 'MANU' 'CHPO' P1 1 'T' 1. ;", "ETH = 'EPTH' MOM MAM TF ;"],
           "temperature_input", ["EPTH", "absente"])
    yield ("neg_pasapas_partial_t",
           base + ["CH = 'CHAR' 'T' ('MANU' 'CHPO' P1 1 'T' 1.) "
                   "('EVOL' 'MANU' ('PROG' 0. 1.) ('PROG' 0. 50.)) ;"] + tab,
           "temperature_input", ["ne donne pas T"])
    header = coupled_header(2, 1.0, 1.0)
    yield ("neg_no_initial_temperature",
           header + table("MOT 'ET' MOM", "MAT 'ET' MAM", "CL1 'ET' CYZ", [1.0],
                          ["TAB . 'BLOCAGES_THERMIQUES' = CT ;"]),
           "missing_data", ["TEMPERATURES . 0"])
    yield ("neg_known_t_with_thermal_model",
           header + cold + ["TI = 'MANU' 'CHPO' LIG 1 'T' 0. ;"]
           + coupled_table([1.0], 1.0, ["TAB . 'CHARGEMENT' = CH ;"]),
           "unsupported", ["CHARGEMENT de nom T"])
    yield ("neg_initial_stress",
           base + cold + table("MOM", "MAM", "CL1 'ET' CYZ", [1.0],
                               ["TAB . 'CHARGEMENT' = CH ;", "TAB . 'CONTRAINTES' = 'TABL' ;",
                                "TAB . 'CONTRAINTES' . 0 = 1. ;"]),
           "unsupported", ["etat initial CONTRAINTES"])
    yield ("neg_restart", base + cold + tab + ["TAB . 'TEMPS_CALCULES' = ('PROG' 2.) ;", "PASAPAS TAB ;"],
           "unsupported", ["reprise"])
    no_alpha = [l.replace(f" 'ALPH' {num(A)}", "") for l in base]
    yield ("neg_epth_no_alpha", no_alpha + ["TF = 'MANU' 'CHPO' LIG 1 'T' 1. ;", "ETH = 'EPTH' MOM MAM TF ;"],
           "material_input", ["ALPH"])


def cases():
    yield "d_free_cont", *free_square("CONT")
    yield "d_free_defo", *free_square("DEFO")
    yield "d_clamped_cont_heat", *clamped_square("CONT", 100.0)
    yield "d_clamped_cont_cool", *clamped_square("CONT", -60.0)
    yield "d_clamped_defo_heat", *clamped_square("DEFO", 100.0)
    yield "d_uniaxial_cont", *uniaxial_square(100.0)
    yield "d_cube", *cube()
    yield "d_bar_heat", *uniform_bar(100.0)
    yield "d_bar_cool", *uniform_bar(-60.0)
    for n in (1, 4, 16):
        yield f"d_bar_linear_n{n:02}", *profile_bar(n, 1)
    for n in (2, 4, 8, 16, 32):
        yield f"d_bar_quad_n{n:02}", *profile_bar(n, 2)
    yield "d_gradient_qua8", *gradient("QUA8", 2)
    for n in (2, 4, 8, 16):
        yield f"d_gradient_qua4_n{n:02}", *gradient("QUA4", n)
    yield "p_history", *known_history(None)
    yield "p_history_tref50", *known_history(50.0)
    yield "p_gradient", *known_gradient()
    yield "p_plastic", *plastic_history(1)
    yield "p_plastic_sub4", *plastic_history(4)
    # Added after the first run as a diagnostic of p_plastic: no free axial
    # unknown, so the zero tangent of perfect plasticity is never solved.
    yield "p_plastic_1el", *plastic_history(1, 1)
    yield "p_plastic_1el_sub4", *plastic_history(4, 1)
    yield "c_ramp_euler", *ramp(1.0)
    yield "c_ramp_midpoint", *ramp(0.5)
    yield "c_cooling", *cooling()
    for n, steps in ((64, 10), (64, 20), (64, 40), (64, 80)):
        yield f"c_sine_time_s{steps:03}", *sine(n, steps)
    for n, steps in ((4, 64), (8, 256), (16, 1024)):
        yield f"c_sine_space_n{n:02}", *sine(n, steps)
    yield "c_square_steady", *steady_2d()


def build():
    files, entries = {}, []

    def add(name, lines, entry):
        head = [f"* gibiane-rust original case {name}. SI units.", "'OPTI' 'ECHO' 0 ;"]
        text = "\n".join(head + lines + ["'MESS' 'GBM_END' ;", "'FIN' ;"]) + "\n"
        files[f"{name}.dgibi"] = text
        digest = hashlib.sha256(text.encode()).hexdigest()
        entries.append({"id": name, "path": f"{name}.dgibi", "sha256": digest, **entry})

    for name, lines, refs in cases():
        add(name, lines, {"kind": "thermo_mechanical", "parameters": {"case": {"value": name}},
                          "references": refs,
                          "expected_markers": [f"GBM {k} =" for k in refs] + ["GBM_END"]})
    for name, lines, category, words in negatives():
        add(name, lines, {"expected_error": True, "error_category": category,
                          "refusal_words": words})
    manifest = {
        "schema_version": 1,
        "corpus_version": "thermo-mechanical-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": "Fixed before the first run; see generate.py.",
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "cases": entries,
    }
    files["manifest.json"] = json.dumps(manifest, indent=1) + "\n"
    return files


if __name__ == "__main__":
    for path, content in build().items():
        (HERE / path).write_text(content)
