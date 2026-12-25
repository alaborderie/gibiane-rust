#!/usr/bin/env python3
"""Writes the original .dgibi cases and manifest.json: references in closed form.

Nothing here comes from a Cast3M file. Units are SI. Every reference is computed
by this script, which never runs the engine.
"""
import cmath
import hashlib
import json
import re
from math import cos, exp, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = []
F0, T0 = 2.5, 2.0  # Ricker wavelet of the pulses


def ricker(t):
    x2 = (pi * F0 * (t - T0)) ** 2
    return (1 - 2 * x2) * exp(-x2)


def ricker_velocity(t):
    return (t - T0) * exp(-((pi * F0 * (t - T0)) ** 2))


def script(name, body):
    body = re.sub(r"MESS '(\w+)' (\(.*?\)) ;", lambda m: m[0] if "FORMAT" in m[2] else
                  f"MESS '{m[1]}' (CHAI FORMAT '(E22.14)' {m[2]}) ;", body)
    text = "\n".join(line.rstrip() for line in body.strip("\n").splitlines()) + "\n"
    (HERE / f"{name}.dgibi").write_text(f"* gibiane-rust original case {name}. SI units.\nOPTI ECHO 0 ;\n{text}FIN ;\n")


def case(name, justification, body, checks=None, error=None, operator="DECONV"):
    script(name, body)
    out = {"id": name, "path": f"{name}.dgibi",
           "sha256": hashlib.sha256((HERE / f"{name}.dgibi").read_bytes()).hexdigest(),
           "justification": justification}
    if error:
        out["expected_error"] = {"category": error, "operator": operator, "forbidden_label": "APRES"}
    else:
        out["checks"] = [{"label": label, "values": [value], "atol": atol, "unit": unit}
                         for label, value, atol, unit in checks]
    CASES.append(out)


def pulse(dt, end):
    return f"""
T = PROG 0. PAS {dt} {end} ;
X = (T - {T0}) * (PI * {F0}) ; X2 = X * X ;
A = (1. - (2. * X2)) * (EXP (-1. * X2)) ;
EV = EVOL MANU 'TEMPS' T 'ACCE' A ;
"""


def tone(freq):
    """Sine from 3 s to 6 s, with ramps sin(90 sin^2)^2, smooth at both ends, of 1.5 s on both sides."""
    return f"""
T = PROG 0. PAS 0.01 8. ;
UP = SIN (((T - 1.5) / 1.5) * 90.) ; UP = SIN (90. * (UP * UP)) ; UP = UP * UP ;
DO = SIN (((7.5 - T) / 1.5) * 90.) ; DO = SIN (90. * (DO * DO)) ; DO = DO * DO ;
R = PROG 150 * 0. 150 * 1. 501 * 0. ;
S = PROG 300 * 0. 300 * 1. 201 * 0. ;
Q = PROG 600 * 0. 150 * 1. 51 * 0. ;
A = ((UP * R) + S + (DO * Q)) * (SIN (T * (360. * {freq}))) ;
EV = EVOL MANU 'TEMPS' T 'ACCE' A ;
"""


def block(layers, width=(0., 10.), nx=2, kind="QUA4", mode="PLAN DEFO", ny=None):
    """Half of a soil mesh. `layers`: (thickness, rho, nu, E, damping). The outside
    is at the abscissa width[1]; the axis at width[0]."""
    x0, x1 = width
    out = [f"OPTI DIME 2 ELEM {kind} MODE {mode} ;", f"P0 = {x1} 0. ; C0 = {x0} 0. ;", "TC = TABLE ;"]
    depth, sol = 0., []
    out.append(f"B0 = DROI {nx} C0 P0 ;")
    for i, (h, rho, nu, young, xi) in enumerate(layers, 1):
        n = (ny or [4] * len(layers))[i - 1]
        depth += h
        out += [f"P{i} = {x1} {-depth} ; C{i} = {x0} {-depth} ;",
                f"B{i} = DROI {nx} C{i} P{i} ;",
                f"V{i} = DROI {n} P{i-1} P{i} ; W{i} = DROI {n} C{i-1} C{i} ;",
                f"S{i} = DALL B{i-1} V{i} (INVE B{i}) (INVE W{i}) ;",
                f"TC . {i} = TABLE ; TC . {i} . 'FRONTIERE' = V{i} ;",
                f"TC . {i} . 'MASSE_VOLUMIQUE' = {rho} ; TC . {i} . 'POISSON' = {nu} ;",
                f"TC . {i} . 'YOUNG' = {young} ; TC . {i} . 'AMORTISSEMENT' = {xi} ;"]
        sol.append(f"S{i}")
    out += ["SOL = " + " ET ".join(sol) + " ;", "MO = MODE SOL MECANIQUE ELASTIQUE ;",
            f"FOND = B{len(layers)} ;"]
    return "\n".join(out) + "\n"


def asked(*points):
    return "TG = TABLE ;\n" + "\n".join(f"TG . {i} = {p} ;" for i, p in enumerate(points, 1)) + "\n"


def at(label, evolution, times):
    return "\n".join(f"MESS '{label}{i}' (CHAI FORMAT '(E22.14)' (EXTR (IPOL (PROG {t}) {evolution}) 1)) ;"
                     for i, t in enumerate(times, 1)) + "\n"


# Soil 1: cs = 200 m/s, cp = sqrt(3) cs. Soil 2: cs = 400 m/s.
RHO, CS, NU = 2000., 200., 0.25
SOFT = (20., RHO, NU, 2e8, 0.)
CP = CS * sqrt(3)

# --- 1. Uniform undamped column, pulse.
H, tau = 20., 20. / CS
times = [1.88, 1.95, 2.0, 2.1, 2.23]
strain = max(abs(ricker_velocity(k * 0.01 + 7.5 / CS) - ricker_velocity(k * 0.01 - 7.5 / CS)) / (2 * CS)
             for k in range(601))
t = 2.06


def v_at(d, t):
    return 0.5 * (ricker_velocity(t + d / CS) + ricker_velocity(t - d / CS))


def s_at(d, t):
    return 0.5 * RHO * CS * (ricker_velocity(t + d / CS) - ricker_velocity(t - d / CS))


nodes = [v_at(5. * i, t) for i in range(5)]
side_v = 5. * (sum(nodes) - 0.5 * (nodes[0] + nodes[-1]))
simpson = sum((1 if i in (0, 400) else 4 if i % 2 else 2) * s_at(H * i / 400, t) for i in range(401)) * H / 1200
fx = 10. * (s_at(H, t) + RHO * CS * v_at(H, t)) + RHO * CP * side_v
case("dec_uniform_pulse",
     "Undamped column: a(d,t) = [g(t-d/c) + g(t+d/c)]/2, strain [v(t+d/c)-v(t-d/c)]/(2c); boundary "
     "resultants L (S + rho cs v) + rho cp (trapezoid of v) and -integral of S.",
     block([SOFT]) + pulse(0.01, 6.) + asked("P0", "P1", "(V1 POIN PROC (10. -10.))") + f"""
R = DECONV TC FOND MO SOL 'HORI' EV 1. 10. 50. 'LYSMER' TG ;
MESS 'RECOVER' (MAXI (ABS ((EXTR (R . ACCE . 1) ORDO) - A))) ;
""" + at("BASE", "(R . ACCE . 2)", times) + at("MID", "(R . ACCE . 3)", times[:2]) + f"""
MESS 'STRAIN' (EXTR (EXTR (R . DEFO) ORDO) 2) ; MESS 'DEPTH' (EXTR (EXTR (R . DEFO) ABSC) 2) ;
F = TIRE (R . CHAR) {t} ;
UX = MANU CHPO SOL 1 UX 1. ; UY = MANU CHPO SOL 1 UY 1. ;
MESS 'SUMFX' (XTY F UX) ; MESS 'SUMFY' (XTY F UY) ;
MESS 'PAS' (R . PAS) ; MESS 'FCDYN' (R . FCDYN) ;
""",
     [("RECOVER", 0., 1e-9, "m/s2")]
     + [(f"BASE{i}", 0.5 * (ricker(x - tau) + ricker(x + tau)), 1e-9, "m/s2") for i, x in enumerate(times, 1)]
     + [(f"MID{i}", 0.5 * (ricker(x - tau / 2) + ricker(x + tau / 2)), 1e-9, "m/s2")
        for i, x in enumerate(times[:2], 1)]
     + [("STRAIN", strain, 1e-7 * strain, "1"), ("DEPTH", 7.5, 1e-12, "m"),
        ("SUMFX", fx, 1e-7 * abs(fx), "N/m"), ("SUMFY", -simpson, 1e-6 * abs(simpson), "N/m"),
        ("PAS", 0.01, 1e-12, "s"), ("FCDYN", 25., 1e-9, "Hz")])

# --- 2. Transfer function of the uniform column.
f = 3.2
theta = 2 * pi * f * tau
case("dec_transfer_uniform",
     "Undamped column under a tone: surface / base = 1 / cos(w H / cs).",
     block([SOFT]) + tone(f) + asked("P0", "P1") + "R = DECONV TC FOND MO 'HORI' EV 1. 10. 'LYSMER' TG ;\n"
     + "\n".join(f"MESS 'RATIO{i}' ((EXTR (IPOL (PROG {x}) (R . ACCE . 1)) 1) / "
                 f"(EXTR (IPOL (PROG {x}) (R . ACCE . 2)) 1)) ;" for i, x in enumerate([4.02, 5.1], 1)),
     [("RATIO1", 1 / cos(theta), 1e-6, "1"), ("RATIO2", 1 / cos(theta), 1e-6, "1")])


# --- Damped columns.
def rayleigh(xi, f1, f2):
    return 4 * pi * xi * f1 * f2 / (f1 + f2), xi / (pi * (f1 + f2))


def wave(rho, c, xi, f1, f2, w):
    a, b = rayleigh(xi, f1, f2)
    g = rho * c * c * (1 + 1j * w * b)
    k = w * cmath.sqrt(rho * (1 - 1j * a / w) / g)
    return k, g * k / w


def steady(ratio, w, t):
    """Value at t of a sine of the surface through a complex ratio."""
    return (ratio * cmath.exp(1j * w * t)).imag


w = 2 * pi * f
k, z = wave(RHO, CS, 0.05, 1., 10., w)
times = [4.03, 4.61, 5.37]
case("dec_transfer_damped",
     "Rayleigh damping 5 % at 1 and 10 Hz: base / surface = cos(k H), k = w sqrt(rho (1 - i a/w) / (G (1 + i b w))).",
     block([SOFT[:4] + (0.05,)]) + tone(f) + asked("P0", "P1")
     + "R = DECONV TC FOND MO 'HORI' EV 1. 10. 'LYSMER' TG ;\n" + at("BASE", "(R . ACCE . 2)", times),
     [(f"BASE{i}", steady(cmath.cos(k * H), w, x), 1e-6, "m/s2") for i, x in enumerate(times, 1)])
case("dec_attenuation",
     "Outcrop control, uniform damped half-space: surface = outcrop exp(-i k H); amplitude exp(Im(k) H), "
     "energy its square.",
     block([SOFT[:4] + (0.05,)]) + tone(f) + asked("P0") + "TG . ENTREE = TABLE ; TG . ENTREE . NATURE = MOT OUTCROP ;\n"
     + "R = DECONV TC FOND MO 'HORI' EV 1. 10. 'LYSMER' TG ;\n" + at("SURF", "(R . ACCE . 1)", times) + f"""
A1 = EXTR (IPOL (PROG 4.03) (R . ACCE . 1)) 1 ;
B1 = EXTR (IPOL (PROG 4.05) (R . ACCE . 1)) 1 ;
PH = {f} * 360. * 0.02 ;
MESS 'ENERGY' (((A1 ** 2) + (B1 ** 2) - (2. * A1 * B1 * (COS PH))) / ((SIN PH) ** 2)) ;
""",
     [(f"SURF{i}", steady(cmath.exp(-1j * k * H), w, x), 1e-6, "m/s2") for i, x in enumerate(times, 1)]
     + [("ENERGY", exp(2 * k.imag * H), 1e-5, "m2/s4")])

# --- Two layers: 10 m at 200 m/s over 20 m at 400 m/s.
C2, RHO2 = 400., 2200.
TWO = [(10., RHO, NU, 2e8, 0.), (20., RHO2, NU, 2.5 * RHO2 * C2 * C2, 0.)]
t1, t2, z1, z2 = 10. / CS, 20. / C2, RHO * CS, RHO2 * C2


def a1(t):
    return 0.5 * (ricker(t + t1) + ricker(t - t1))


def q1(t):
    """Acceleration-like traction at the interface: S' / Z1."""
    return 0.5 * (ricker(t + t1) - ricker(t - t1))


def base2(t):
    return 0.5 * (a1(t + t2) + a1(t - t2)) + z1 / z2 * 0.5 * (q1(t + t2) - q1(t - t2))


times = [1.87, 1.96, 2.0, 2.09, 2.2]
case("dec_two_layers_pulse",
     "Two undamped layers: d'Alembert in each, velocity and traction continuous; four pulses weighted by "
     "(1 +- Z1/Z2)/4.",
     block(TWO) + pulse(0.01, 6.) + asked("P0", "P1", "P2") + "R = DECONV TC FOND MO 'HORI' EV 1. 10. TG ;\n"
     + at("INTER", "(R . ACCE . 2)", times[:3]) + at("BASE", "(R . ACCE . 3)", times),
     [(f"INTER{i}", a1(x), 1e-9, "m/s2") for i, x in enumerate(times[:3], 1)]
     + [(f"BASE{i}", base2(x), 1e-9, "m/s2") for i, x in enumerate(times, 1)])
f = 4.
w = 2 * pi * f
p, q = w * t1, w * t2
inside = cos(p) * cos(q) - z1 / z2 * sin(p) * sin(q)
outcrop = inside + (1j * (z1 / z2) * sin(p) * cos(q) + 1j * cos(p) * sin(q))
times = [4.72, 5.03, 5.41]
case("dec_two_layers_transfer",
     "Transfer matrix of two layers: surface / base = 1 / (cos p cos q - Z1/Z2 sin p sin q); the outcrop adds "
     "i (cos p sin q + Z1/Z2 sin p cos q).",
     block(TWO) + tone(f) + asked("P0", "P2") + f"""
R = DECONV TC FOND MO 'HORI' EV 1. 10. TG ;
MESS 'RATIO' ((EXTR (IPOL (PROG 5.03) (R . ACCE . 1)) 1) / (EXTR (IPOL (PROG 5.03) (R . ACCE . 2)) 1)) ;
TG . ENTREE = TABLE ; TG . ENTREE . NATURE = MOT OUTCROP ;
R = DECONV TC FOND MO 'HORI' EV 1. 10. TG ;
""" + at("SURF", "(R . ACCE . 1)", times),
     [("RATIO", 1 / inside, 1e-6, "1")]
     + [(f"SURF{i}", steady(1 / outcrop, w, x), 1e-5, "m/s2") for i, x in enumerate(times, 1)])
case("dec_round_trip",
     "The motion found at 22 m, given back as an INSIDE control, returns the surface accelerogram.",
     block([l[:4] + (0.05,) for l in TWO], ny=[4, 5]) + pulse(0.01, 6.) + asked("(V2 POIN PROC (10. -22.))") + """
R = DECONV TC FOND MO 'HORI' EV 1. 10. 25. TG ;
TH = TABLE ; TH . 1 = P0 ; TH . ENTREE = TABLE ;
TH . ENTREE . NATURE = MOT INSIDE ; TH . ENTREE . CONTROLE = TG . 1 ;
Q = DECONV TC FOND MO 'HORI' (R . ACCE . 1) 1. 10. 25. TH ;
MESS 'ERROR' (MAXI (ABS ((EXTR (Q . ACCE . 1) ORDO) - A))) ;
""",
     [("ERROR", 0., 1e-3, "m/s2")])

# --- P waves and the absorbing boundary.
taup = H / CP
times = [1.93, 2.0, 2.08]
case("dec_vertical_pulse",
     "P waves: a = [g(t-d/cp) + g(t+d/cp)]/2 with cp = sqrt(3) cs for nu = 1/4.",
     block([SOFT]) + pulse(0.01, 6.) + asked("P0", "P1") + "R = DECONV TC FOND MO 'VERT' EV 1. 10. 'LYSMER' TG ;\n"
     + at("BASE", "(R . ACCE . 2)", times),
     [(f"BASE{i}", 0.5 * (ricker(x - taup) + ricker(x + taup)), 1e-9, "m/s2") for i, x in enumerate(times, 1)])


def moves(names):
    """Velocity of the boundary, moved as one block by a unit force along each unknown."""
    lines = ["BO = V1 ET FOND ; AM = R . AMOR ;"]
    for name, force in names:
        others = " ".join(n for n, _ in names if n != name)
        lines += [f"U = RESO (AM ET (RELA ENSE {name} BO) ET (BLOQ {others} BO)) (FORC {force} 1. P0) ;",
                  f"MESS 'INV{name}' (1. / (EXTR U {name} P0)) ;"]
    return "\n".join(lines) + "\n"


L = 10.
s = CS / CP
fa, fb = 8 / (15 * pi) * (5 + 2 * s - 2 * s * s), 8 / (15 * pi) * (3 + 2 * s)
for name, word, a, b in [("dec_amor_lysmer", "'LYSMER'", 1., 1.), ("dec_amor_white", "", fa, fb)]:
    case(name, "Dashpots of the boundary moved as one block: UX a rho cp H + b rho cs L, UY b rho cs H + a rho cp L"
         + ("." if word else ", a = 8 (5 + 2 s - 2 s^2) / 15 pi and b = 8 (3 + 2 s) / 15 pi, s = cs/cp."),
         block([SOFT]) + pulse(0.01, 4.) + f"R = DECONV TC FOND MO 'HORI' EV 1. 10. {word} ;\n"
         + moves([("UX", "FX"), ("UY", "FY")]),
         [("INVUX", RHO * (a * CP * H + b * CS * L), 1e-6 * RHO * CP * H, "N s/m2"),
          ("INVUY", RHO * (b * CS * H + a * CP * L), 1e-6 * RHO * CP * H, "N s/m2")])
n, tg = RHO * CP, RHO * CS
case("dec_amor_fourier",
     "FOURIER 1: integrals of cos^2 give pi r. UR pi (rho cp R H + rho cs R^2/2), UT rho cs pi (R H + R^2/2), "
     "UZ pi (rho cs R H + rho cp R^2/2).",
     block([SOFT], mode="FOUR 1") + pulse(0.01, 4.) + "R = DECONV TC FOND MO 'HORI' EV 1. 10. 'LYSMER' ;\n"
     + moves([("UR", "FR"), ("UZ", "FZ"), ("UT", "FT")]),
     [("INVUR", pi * (n * L * H + tg * L * L / 2), 1e-6 * n * pi * L * H, "N s/m"),
      ("INVUZ", pi * (tg * L * H + n * L * L / 2), 1e-6 * n * pi * L * H, "N s/m"),
      ("INVUT", pi * tg * (L * H + L * L / 2), 1e-6 * n * pi * L * H, "N s/m")])

# --- Forward: the mesh, its absorbing boundary and the load give the surface motion back.
XI = 0.02
al, be = rayleigh(XI, 1., 10.)
DAMPED = SOFT[:4] + (XI,)
SOFT2 = [(8., RHO, NU, 2e8, XI), (12., RHO2, NU, 2.5 * RHO2 * 300. ** 2, XI)]


def forward(layers, mode, direction, boundary, unknown, edge, width=(0., 10.), solver="DYNE"):
    count = len(layers)
    lines = [block(layers, width, 4, "QUA8", mode, [6] * count), pulse(0.005, 4.)]
    kinds = []
    for i, (_, rho, nu, young, _) in enumerate(layers, 1):
        lines.append(f"M{i} = MODE S{i} MECANIQUE ELASTIQUE ; MA{i} = MATE M{i} YOUN {young} NU {nu} RHO {rho} ;")
        kinds.append(i)
    lines.append("K = " + " ET ".join(f"(RIGI M{i} MA{i})" for i in kinds) + " ;")
    lines.append("M = " + " ET ".join(f"(MASS M{i} MA{i})" for i in kinds) + " ;")
    lines.append("AX = " + " ET ".join(f"W{i}" for i in kinds) + " ;")
    lines.append(f"R = DECONV TC FOND MO '{direction}' EV 1. 10. {boundary} ;")
    lines.append(f"CM = (AMOR {al!r} M {be!r} K) ET (R . AMOR) ;")
    lines.append(edge)
    if solver == "DYNE":
        lines.append("""TM = TABLE ; TM . SOUSTYPE = MOT RAIDEUR_ET_MASSE ;
TM . RAIDEUR = K ET CL ; TM . MASSE = M ; TM . AMORTISSEMENT = CM ;
Z = DYNE TM (R . CHAR) 800 0.005 4 ; ACC = Z . ACCELERATIONS ; DEP = Z . DEPLACEMENTS ;""")
    else:
        mat = " ET ".join(f"MA{i}" for i in kinds)
        mod = " ET ".join(f"M{i}" for i in kinds)
        lines.append(f"""TM = TABLE ; TM . MODELE = {mod} ; TM . CARACTERISTIQUES = {mat} ;
TM . BLOCAGES_MECANIQUES = CL ; TM . CHARGEMENT = R . CHAR ; TM . AMORTISSEMENT = CM ;
TM . TEMPS_CALCULES = PROG 0. PAS 0.005 4. ; TM . TEMPS_SAUVES = PROG 0. PAS 0.02 4. ;
TM . DYNAMIQUE = VRAI ; PASAPAS TM ;
ACC = TM . ACCELERATIONS ; DEP = TM . DEPLACEMENTS ;""")
    for i, step in enumerate(STEPS, 1):
        lines.append(f"MESS 'AXIS{i}' (EXTR (ACC . {step}) {unknown} C0) ;")
        lines.append(f"MESS 'EDGE{i}' (EXTR (ACC . {step}) {unknown} P0) ;")
    return "\n".join(lines) + "\n"


STEPS = [90, 95, 100, 105, 112, 175]
WANT = [(f"{w}{i}", ricker(0.02 * step), 0.02, "m/s2") for i, step in enumerate(STEPS, 1) for w in ("AXIS", "EDGE")]
WHY = ("The free field solves the equations of the mesh with its boundary: the surface gives the accelerogram "
       "back, within the errors of space and time steps, and is still once the waves have left.")
case("dec_forward_sv", WHY,
     forward([DAMPED], "PLAN DEFO", "HORI", "'LYSMER'", "UX", "CL = BLOQ UY AX ;"), WANT)
case("dec_forward_sv_left_white", WHY + " Left half, two layers, WHITE.",
     forward(SOFT2, "PLAN DEFO", "HORI", "", "UX", "CL = BLOQ UY AX ;", (0., -10.)), WANT)
case("dec_forward_p", WHY + " P waves.",
     forward([DAMPED], "PLAN DEFO", "VERT", "", "UY", "CL = BLOQ UX AX ;"), WANT)
case("dec_forward_fourier1", WHY + " Harmonic 1: UR = -UT on the axis.",
     forward([DAMPED], "FOUR 1", "HORI", "'LYSMER'", "UR",
             "CL = (BLOQ UZ AX) ET (RELA 1. UR AX + 1. UT AX) ;"), WANT)
case("dec_forward_fourier0", WHY + " Harmonic 0, P waves, two layers.",
     forward(SOFT2, "FOUR 0", "VERT", "", "UZ", "CL = (BLOQ UR AX) ET (BLOQ UT SOL) ;"), WANT)
case("dec_forward_pasapas", WHY + " Same as dec_forward_sv with PASAPAS.",
     forward([DAMPED], "PLAN DEFO", "HORI", "'LYSMER'", "UX", "CL = BLOQ UY AX ;", solver="PASAPAS"), WANT)

# --- Response spectrum and user procedure.
def step_peak(xi, freq):
    return (1 + exp(-pi * xi / sqrt(1 - xi * xi))) * 3. / (2 * pi * freq) ** 2


case("spo_step",
     "Step of base acceleration g: largest relative displacement g/w^2 (1 + exp(-pi z / sqrt(1 - z^2))).",
     """OPTI DIME 2 ;
EV = EVOL MANU 'TEMPS' (PROG 0. PAS 0.01 5.) 'ACCE' (PROG 501 * 3.) ;
S = SPO EV AMOR (PROG 0. 0.05) FREQ (PROG 1. 4.) DEPL ;
""" + "\n".join(f"MESS 'D{c}{j}' (EXTR (EXTR (EXTR S COUR {c}) ORDO) {j}) ;" for c in (1, 2) for j in (1, 2)),
     [(f"D{c}{j}", step_peak(xi, fr), 0.015 * step_peak(xi, fr), "m")
      for c, xi in ((1, 0.), (2, 0.05)) for j, fr in ((1, 1.), (2, 4.))])
Z = 0.5
K = sqrt(1 - Z * Z)
PSEUDO = 1 + exp(-pi * Z / K)
X = 2 * pi / 3  # first extremum of the acceleration, for z = 1/2


def step_at(t):
    """w^2 u of a unit step, at 1 Hz."""
    x = 2 * pi * t
    return 1 - exp(-Z * x) * (cos(K * x) + Z / K * sin(K * x))


ONE = "(EXTR (EXTR (SPO {} {}) ORDO) 1)"
STEP = "AMOR (PROG 0.5) FREQ (PROG 1.)"
case("spo_outputs",
     "Unit step, 1 Hz, z = 1/2: D = (1 + exp(-pi z / k)) / w^2, w D, w^2 D, k = sqrt(1 - z^2); absolute "
     "acceleration 1 - exp(-z x) (cos kx - z/k sin kx) at kx = 2 pi/3; TEMP looks at t = 1 s, then 0.2 s, only.",
     "EV = EVOL MANU 'TEMPS' (PROG 0. PAS 0.001 2.) 'ACCE' (PROG 2001 * 1.) ;\n"
     + "\n".join(f"MESS '{label}' {ONE.format('EV', STEP + ' ' + end)} ;" for label, end in
                 [("DEPL", "DEPL"), ("VITE", "VITE"), ("ACCE", "ACCE"), ("ACCA", "ACCA"),
                  ("AT1", "TEMP (PROG 0. 1.) DEPL"), ("AT2", "TEMP (PROG 0.2) ACCE")]),
     [("DEPL", PSEUDO / (2 * pi) ** 2, 1e-12, "m"), ("VITE", PSEUDO / (2 * pi), 1e-11, "m/s"),
      ("ACCE", PSEUDO, 1e-10, "m/s2"),
      ("ACCA", 1 - exp(-Z * X / K) * (cos(X) - Z / K * sin(X)), 1e-10, "m/s2"),
      ("AT1", step_at(1.) / (2 * pi) ** 2, 1e-12, "m"), ("AT2", step_at(.2), 1e-10, "m/s2")])
case("spo_free_vibration",
     "Undamped, 1 Hz, triangle of 0.1 s: the peak 4 sin^2(w h/2) / (w^3 h), h = 0.05 s, comes after the signal.",
     "EV = EVOL MANU 'TEMPS' (PROG 0. 0.05 0.1) 'ACCE' (PROG 0. 1. 0.) ;\n"
     f"MESS 'PEAK' {ONE.format('EV', 'AMOR (PROG 0.) FREQ (PROG 1.) DEPL')} ;",
     [("PEAK", 4 * sin(pi * 0.05) ** 2 / ((2 * pi) ** 3 * 0.05), 1e-14, "m")])
case("spo_extreme_frequencies",
     "Unit ramp of 1 s: at 1e-7 Hz u(1) = -1/6 as for a free mass; at 1e12 Hz the mass follows its base.",
     "EV = EVOL MANU 'TEMPS' (PROG 0. 1.) 'ACCE' (PROG 0. 1.) ;\n"
     f"MESS 'SLOW' {ONE.format('EV', 'AMOR (PROG 0.5) FREQ (PROG 1.E-7) TEMP (PROG 0. 1.) DEPL')} ;\n"
     f"MESS 'FAST' {ONE.format('EV', 'AMOR (PROG 0.5) FREQ (PROG 1.E12) ACCE')} ;\n"
     f"MESS 'STIFF' {ONE.format('EV', 'AMOR (PROG 0.) FREQ (PROG 1.E12) ACCA')} ;",
     [("SLOW", 1 / 6, 1e-7, "m"), ("FAST", 1., 1e-9, "m/s2"), ("STIFF", 1., 1e-9, "m/s2")])
case("spo_default_grid",
     "T = 2 s, DT = 0.01 s: from 1/T to 1/(2 DT), 1/T apart up to 1/(z T), then dF/F = z. z = 0.2: 5 frequencies "
     "up to 2.5 Hz, then 2.5 x 1.2^n under 50 Hz.",
     "EV = EVOL MANU 'TEMPS' (PROG 0. PAS 0.01 2.) 'ACCE' (PROG 201 * 1.) ;\n"
     "S = SPO EV AMOR (PROG 0.2 0.) DEPL ;\nF = EXTR (EXTR S COUR 1) ABSC ; G = EXTR (EXTR S COUR 2) ABSC ;\n"
     "N = DIME F ; M = DIME G ;\nMESS 'COUNT' (1. * N) ; MESS 'FIRST' (EXTR F 1) ; MESS 'KNEE' (EXTR F 5) ;\n"
     "MESS 'NEXT' (EXTR F 6) ; MESS 'LAST' (EXTR F N) ; MESS 'COUNT0' (1. * M) ; MESS 'LAST0' (EXTR G M) ;",
     [("COUNT", 21., 0., "1"), ("FIRST", .5, 1e-12, "Hz"), ("KNEE", 2.5, 1e-12, "Hz"), ("NEXT", 3., 1e-12, "Hz"),
      ("LAST", 2.5 * 1.2 ** 16, 1e-10, "Hz"), ("COUNT0", 100., 0., "1"), ("LAST0", 50., 1e-10, "Hz")])
for name, why, times, damping in [
        ("neg_spo_descending", "Times go forward.", "2. 1. 0.", "0.5"),
        ("neg_spo_duplicate", "Two accelerations at one time have no slope.", "0. 1. 1.", "0.5"),
        ("neg_spo_damping", "Without vibration there is no damped period.", "0. 1. 2.", "1.")]:
    case(name, why, f"EV = EVOL MANU 'TEMPS' (PROG {times}) 'ACCE' (PROG 1. 1. 1.) ;\n"
         f"S = SPO EV AMOR (PROG {damping}) FREQ (PROG 1.) DEPL ;\nMESS 'APRES' 1 ;", error="VALEUR", operator="SPO")
SHAKE = [0.] * 100 + [1., -1.] * 250 + [0.]
case("dec_nyquist",
     "Samples 1, -1 every 0.01 s and FC = 50 Hz: the cutoff is the last frequency of the samples and is kept. The "
     "surface comes back; the waves take 10 steps to the base, a = [g(i-10) + g(i+10)]/2.",
     block([SOFT]) + "T = PROG 0. PAS 0.01 6. ; A = PROG 100 * 0. " + "1. -1. " * 250 + "0. ;\n"
     "EV = EVOL MANU 'TEMPS' T 'ACCE' A ;\n" + asked("P0", "P1") + """
R = DECONV TC FOND MO SOL 'HORI' EV 1. 10. 50. 'LYSMER' TG ;
MESS 'RECOVER' (MAXI (ABS ((EXTR (R . ACCE . 1) ORDO) - A))) ;
""" + "\n".join(f"MESS 'BASE{j}' (EXTR (EXTR (R . ACCE . 2) ORDO) {i + 1}) ;" for j, i in enumerate((95, 105, 300, 595), 1)),
     [("RECOVER", 0., 1e-9, "m/s2")]
     + [(f"BASE{j}", (SHAKE[i - 10] + (SHAKE[i + 10] if i + 10 < 601 else 0.)) / 2, 1e-9, "m/s2")
        for j, i in enumerate((95, 105, 300, 595), 1)])
case("dec_user_procedure", "A user DEBPROC DECONV replaces the built-in one.",
     "DEBPROC DECONV X*'FLOTTANT' ;\nFINPROC (2. * X) ;\nMESS 'TWICE' (DECONV 3.) ;",
     [("TWICE", 6., 1e-12, "1")])

# --- Refusals.
CALL = "R = DECONV TC FOND MO 'HORI' EV 1. 10. ;\nMESS 'APRES' 1 ;\n"
BASE = block([SOFT]) + pulse(0.01, 4.)
case("neg_poisson", "nu = 1/2 has no P wave.", BASE + "TC . 1 . POISSON = 0.5 ;\n" + CALL, error="VALEUR")
case("neg_young", "A negative modulus has no wave.", BASE + "TC . 1 . YOUNG = -1. ;\n" + CALL, error="VALEUR")
case("neg_damping", "A reduced damping is under 1.", BASE + "TC . 1 . AMORTISSEMENT = 1.2 ;\n" + CALL, error="VALEUR")
case("neg_density", "The density is required.",
     BASE + "OUB TC . 1 . MASSE_VOLUMIQUE ;\n".replace("OUB TC . 1 . MASSE_VOLUMIQUE", "TD = TABLE ; TD . 1 = TABLE ; "
     "TD . 1 . FRONTIERE = V1") + CALL.replace("DECONV TC", "DECONV TD"), error="OPERANDE")
case("neg_frequency", "Frequencies of the damping are positive.", BASE + CALL.replace("1. 10.", "0. 10."), error="VALEUR")
case("neg_cutoff", "The cutoff is positive.", BASE + CALL.replace("1. 10.", "1. 10. (-5.)"), error="VALEUR")
case("neg_empty_side", "A layer needs a boundary.", BASE + "TC . 1 . FRONTIERE = V1 DIFF V1 ;\n" + CALL, error="MAILLAGE")
case("neg_empty_base", "The mesh needs a base.", BASE + "FOND = FOND DIFF FOND ;\n" + CALL, error="MAILLAGE")
case("neg_impedance", "rho E over the largest float: no impedance.", BASE + "TC . 1 . YOUNG = 1.E308 ;\n" + CALL, error="VALEUR")
case("neg_direction", "HORI or VERT is required.", BASE + CALL.replace("'HORI'", ""), error="OPERANDE")
case("neg_oblique", "Oblique boundaries are out of the notice.",
     BASE + "PQ = 12. -20. ; TC . 1 . FRONTIERE = DROI 4 P0 PQ ;\n" + CALL, error="VALEUR")
case("neg_gap", "Layers must touch.",
     block(TWO) + pulse(0.01, 4.) + "TD = TABLE ; TD . 1 = TC . 2 ; TD . 2 = TABLE ;\n"
     "PA = 10. 5. ; PB = 10. 1. ; TD . 2 . FRONTIERE = DROI 2 PA PB ; TD . 2 . YOUNG = 1.E8 ;\n"
     "TD . 2 . POISSON = 0.3 ; TD . 2 . MASSE_VOLUMIQUE = 1800. ; TD . 2 . AMORTISSEMENT = 0. ;\n"
     + CALL.replace("DECONV TC", "DECONV TD"), error="VALEUR")
case("neg_base", "The base lies at the bottom of the layers.", BASE + CALL.replace("FOND", "B0"), error="VALEUR")
case("neg_foreign_edges", "The boundary must bound the model.",
     BASE + "TC . 1 . FRONTIERE = DROI 3 P0 P1 ;\n" + CALL, error="MODELE")
case("neg_no_rest", "Without rest the waves that built the start of the signal are lost.",
     BASE + "EV = EVOL MANU 'TEMPS' T 'ACCE' (COS (360. * T)) ;\n" + CALL, error="VALEUR")
case("neg_uneven_steps", "A constant time step is needed.",
     BASE + "EV = EVOL MANU 'TEMPS' (PROG 0. 1. 2. 4.) 'ACCE' (PROG 0. 0. 1. 0.) ;\n" + CALL, error="VALEUR")
case("neg_null_signal", "A null signal has no motion.",
     BASE + "EV = EVOL MANU 'TEMPS' T 'ACCE' (0. * T) ;\n" + CALL, error="VALEUR")
case("neg_resonance", "An undamped column over a given base motion resonates for ever.",
     BASE + "TG = TABLE ; TG . ENTREE = TABLE ; TG . ENTREE . NATURE = MOT INSIDE ; TG . ENTREE . CONTROLE = P1 ;\n"
     + CALL.replace("1. 10.", "1. 10. TG"), error="VALEUR")
case("neg_control_off", "A control point sits on the vertical boundary.",
     BASE + "TG = TABLE ; TG . 1 = C1 ;\n" + CALL.replace("1. 10.", "1. 10. TG"), error="VALEUR")
case("neg_amplification", "High frequencies through a slow damped soil grow by exp(-Im(k) H): no digit is left.",
     BASE + "TC . 1 . AMORTISSEMENT = 0.3 ; TC . 1 . YOUNG = 2.E6 ;\n" + CALL, error="VALEUR")
case("neg_mode", "A horizontal motion is a harmonic 1.",
     block([SOFT], mode="FOUR 0") + pulse(0.01, 4.) + CALL, error="NON DISPONIBLE")

json.dump({"schema_version": 1, "corpus_version": "deconv-2", "comparison_rule": "|got - value| <= atol",
           "units": "SI; plane cases per metre of thickness",
           "disclosure": "References are closed forms computed by generate.py, which never runs the engine. No Cast3M "
                         "run validates any value or the reading of the notice; run.py calls the launcher first on "
                         "every case. Forward cases compare a finite element answer: their tolerance, 2 % of the "
                         "peak, was fixed before the first run. After that run three things changed in the "
                         "inputs and no reference nor tolerance did: numbers are printed with 15 digits instead of 6, "
                         "the ramps of the tones are smooth at both ends (cutting the spectrum of the first ones, "
                         "sin^2, at FC left 2e-6: an independent NumPy transform gave the same, and sin^4 was tried "
                         "and was worse), and neg_amplification has a slower soil (the first one was not hopeless). Version 2 adds "
                         "cases after a review and changes none of version 1.",
           "cases": CASES}, open(HERE / "manifest.json", "w"), indent=2)
(HERE / "manifest.json").open("a").write("\n")
print(len(CASES), "cases")
