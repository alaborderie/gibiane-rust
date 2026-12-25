#!/usr/bin/env python3
"""Writes the wave 7 cases and manifest.json. References come from the closed
forms below, never from an engine run. Deterministic."""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = []


def case(name, lines, justification, dim=1, elem="SEG2", **checks):
    text = "\n".join([f"OPTI ECHO 0 ;\nOPTI DIME {dim} ELEM {elem} ;", *lines, "FIN ;"]) + "\n"
    (HERE / f"{name}.dgibi").write_text(text)
    CASES.append({"id": name, "path": f"{name}.dgibi",
                  "sha256": hashlib.sha256(text.encode()).hexdigest(),
                  "justification": justification, **checks})


def out(label, *expressions):
    return f"MESS '{label}' (CHAI FORMAT '(E25.16)' {' '.join(expressions)}) ;"


def value(label, *wanted, rtol=1e-10, atol=0.0):
    return {"label": label, "values": list(wanted), "rtol": rtol, "atol": atol}


def root(f, low, high):
    """Bisection of a function with one sign change and no pole in between."""
    assert f(low) * f(high) < 0
    for _ in range(200):
        middle = 0.5 * (low + high)
        low, high = (middle, high) if f(low) * f(middle) > 0 else (low, middle)
    return 0.5 * (low + high)


# ---- fluid alone ----------------------------------------------------------
RHO, C, L = 1000.0, 1500.0, 2.0
FLUID = f"RHO {RHO} CSON {C}"


def modes(count, stiffness="K", mass="M"):
    return [f"BA = 'VIBR' 'SIMU' 1. {count} {stiffness} {mass} ; TM = BA . 'MODES' ;",
            out("FREQ", *[f"(TM . {i + 1} . 'FREQUENCE')" for i in range(count)]),
            out("RANG", *[f"(FLOT (TM . {i + 1} . 'NUMERO_MODE'))" for i in range(count)])]


def column(n, element):
    return ["A = POIN 0. ; B = POIN 2. ;", f"LF = DROI {n} A B ;",
            f"MF = 'MODE' LF 'LIQUIDE'{element} ; CF = 'MATE' MF {FLUID} ;",
            "K0 = 'RIGI' MF CF ; M = 'MASS' MF CF ;"]


def linear_frequency(k, h):
    """Exact dispersion of two-node elements with a consistent mass."""
    x = k * h
    return C / h * math.sqrt(6 * (1 - math.cos(x)) / (2 + math.cos(x))) / (2 * math.pi)


ranks = value("RANG", 1, 2, 3, 4, atol=0.0, rtol=0.0)
for name, levels, blocked, note in [
        ("closed", [1, 2, 3, 4], "('BLOQ' 'PI' A)", "f_n = n c / 2L"),
        ("open_open", [1, 2, 3, 4], "('BLOQ' 'PI' (A ET B)) ET ('BLOQ' 'P' (A ET B))", "f_n = n c / 2L"),
        ("open_closed", [0.5, 1.5, 2.5, 3.5], "('BLOQ' 'PI' A) ET ('BLOQ' 'P' A)",
         "f_n = (2n-1) c / 4L")]:
    case(f"fsi_column_{name}", column(80, "") + [f"K = K0 ET {blocked} ;"] + modes(4),
         f"{note}. Three-node elements: relative error (kh)^4/1440, below 1e-6 here.", elem="SEG3",
         checks=[value("FREQ", *[n * C / (2 * L) for n in levels], rtol=1e-6), ranks])
case("fsi_column_lse2", column(20, " 'LSE2'") + ["K = K0 ET ('BLOQ' 'PI' A) ;"] + modes(4),
     "Discrete spectrum of two-node elements, w = (c/h) sqrt(6 (1 - cos kh) / (2 + cos kh)).",
     checks=[value("FREQ", *[linear_frequency(n * math.pi / L, L / 20) for n in (1, 2, 3, 4)],
                   rtol=1e-9), ranks])
LX, LY, NX, NY = 2.0, 1.3, 12, 9
cavity = sorted(math.hypot(linear_frequency(i * math.pi / LX, LX / NX),
                           linear_frequency(j * math.pi / LY, LY / NY))
                for i in range(5) for j in range(5) if i + j)[:4]
case("fsi_cavity_lqu4", [
    f"A = 0. 0. ; B = {LX} 0. ; D = {LX} {LY} ; E = 0. {LY} ;",
    f"S = DALL (DROI {NX} A B) (DROI {NY} B D) (DROI {NX} D E) (DROI {NY} E A) ;",
    f"MF = 'MODE' S 'LIQUIDE' 'LQU4' ; CF = 'MATE' MF {FLUID} RORF 1000. CREF 1500. ;",
    "K = ('RIGI' MF CF) ET ('BLOQ' 'PI' A) ; M = 'MASS' MF CF ;"] + modes(4),
    "Closed rectangle: on a regular grid the squares of the two discrete 1D spectra add up. "
    "RORF and CREF only change the unit of PI.", dim=2, elem="QUA4",
    checks=[value("FREQ", *cavity, rtol=1e-9), ranks])

surface = sorted(math.hypot(linear_frequency(i * math.pi / LX, LX / NX),
                            linear_frequency((j + 0.5) * math.pi / LY, LY / NY))
                 for i in range(5) for j in range(5))[:4]
case("fsi_free_surface", [
    f"A = 0. 0. ; B = {LX} 0. ; D = {LX} {LY} ; E = 0. {LY} ; SURF = DROI {NX} D E ;",
    f"S = DALL (DROI {NX} A B) (DROI {NY} B D) SURF (DROI {NY} E A) ;",
    f"MF = 'MODE' S 'LIQUIDE' ; CF = 'MATE' MF {FLUID} ;",
    "K = ('RIGI' MF CF) ET ('BLOQ' 'PI' SURF) ET ('BLOQ' 'P' SURF) ; M = 'MASS' MF CF ;"] + modes(4),
    "Tank with a free surface: P and PI are zero there. Discrete closed-open spectrum over the depth.",
    dim=2, elem="QUA4", checks=[value("FREQ", *surface, rtol=1e-9), ranks])

# ---- piston and bar on a column -------------------------------------------
STIFF, MASS, SECT = 1e6, 5.0, 0.01
Z = RHO * C * SECT


def piston(speed=C):
    return ["A = POIN 0. ; B = POIN 2. ; LF = DROI 80 A B ;",
            "MF = 'MODE' LF 'LIQUIDE' ;",
            "MR = 'MODE' ('MANU' 'POI1' A) 'MECANIQUE' 'LIQUIDE' 'RACCORD' ;",
            f"MT = MF ET MR ; CT = 'MATE' MT RHO {RHO} CSON {speed} SECT {SECT} ;",
            f"K0 = ('RIGI' MT CT) ET ('RIGI' 'UX' {STIFF} A) ET ('BLOQ' 'PI' B) ;",
            f"M = ('MASS' MT CT) ET ('MASS' 'UX' {MASS} A) ;"]


def spectrum(f, count, poles):
    """First roots in w of f, continuous between its poles."""
    found, bounds = [], [1e-3] + poles
    for low, high in zip(bounds, bounds[1:]):
        gap = 1e-9 * high
        a, b = low + gap, high - gap
        if f(a) * f(b) < 0:
            found.append(root(f, a, b) / (2 * math.pi))
    return found[:count]


half = [(n + 0.5) * math.pi * C / L for n in range(6)]
full = [(n + 1) * math.pi * C / L for n in range(6)]
opened = spectrum(lambda w: STIFF - w * w * MASS - Z * w * math.tan(w * L / C), 3, half)
closed = spectrum(lambda w: STIFF - w * w * MASS + Z * w / math.tan(w * L / C), 3, full)
case("fsi_piston_open", piston() + ["K = K0 ET ('BLOQ' 'P' B) ;"] + modes(3),
     "Sprung piston on a column open at its end: k - w^2 m = rho c A w tan(w L / c).", elem="SEG3",
     checks=[value("FREQ", *opened, rtol=1e-6)])
case("fsi_piston_closed", piston() + modes(3, "K0"),
     "Sprung piston on a closed column: k - w^2 m = - rho c A w cot(w L / c).", elem="SEG3",
     checks=[value("FREQ", *closed, rtol=1e-6)])
case("fsi_piston_added_mass", piston(1e7) + ["K = K0 ET ('BLOQ' 'P' B) ;"] + modes(1),
     "Nearly incompressible fluid: w = sqrt(k / (m + rho A L)); compressibility changes it by "
     "less than (w L / c)^2 = 2e-9.", elem="SEG3",
     checks=[value("FREQ", math.sqrt(STIFF / (MASS + RHO * SECT * L)) / (2 * math.pi), rtol=1e-7)])
FORCE = 10.0
soft = STIFF + RHO * C * C * SECT / L
W = 300.0
case("fsi_piston_static", piston() + [
    f"U = 'RESO' K0 ('FORC' 'FX' {FORCE} A) ;",
    out("REPO", "(EXTR U 'UX' A)", "(EXTR U 'P' A)", "(EXTR U 'P' B)")],
    "Fluid pushed by a piston in a closed volume: a spring rho c^2 A / L beside k, and the uniform "
    "pressure - rho c^2 dV / V (positive X compresses).", elem="SEG3",
    checks=[value("REPO", FORCE / soft, RHO * C * C * FORCE / soft / L, RHO * C * C * FORCE / soft / L)])
moved = FORCE / (STIFF - W * W * MASS + Z * W / math.tan(W * L / C))
case("fsi_piston_harmonic", piston() + [
    f"H = ('IMPE' K0 'RAID') ET ('IMPE' M {W} 'MASS') ;",
    f"U = 'RESO' H ('FORC' 'FX' {FORCE} A) ;",
    out("REPO", "(EXTR U 'UX' A)", "(EXTR U 'P' A)", "(EXTR U 'P' B)"),
    out("IMAG", "(EXTR U 'IUX' A)", "(EXTR U 'IP' B)")],
    "Forced piston on a closed column: u = F / (k - w^2 m + rho c A w cot(w L / c)), "
    "p = rho c w u cos(w (L - x) / c) / sin(w L / c).", elem="SEG3",
    checks=[value("REPO", moved, RHO * C * W * moved / math.tan(W * L / C),
                  RHO * C * W * moved / math.sin(W * L / C), rtol=1e-6),
            value("IMAG", 0.0, 0.0, atol=1e-12)])
YOUNG, DENSITY, BAR = 7e10, 2700.0, 0.8
CB = math.sqrt(YOUNG / DENSITY)
wall = [(n + 1) * math.pi * CB / BAR for n in range(3)]
bar = spectrum(lambda w: DENSITY * CB * w / math.tan(w * BAR / CB) + RHO * C * w / math.tan(w * L / C),
               4, sorted(full + wall))
case("fsi_bar_cavity", [
    "A = POIN 0. ; B = POIN 2. ; D = POIN 2.8 ; LF = DROI 80 A B ; LS = DROI 40 B D ;",
    "MF = 'MODE' LF 'LIQUIDE' ; MR = 'MODE' ('MANU' 'POI1' B) 'MECANIQUE' 'LIQUIDE' 'RACCORD' ;",
    "MS = 'MODE' LS 'MECANIQUE' 'ELASTIQUE' 'BARR' ; MT = MF ET MR ET MS ;",
    f"CF = 'MATE' (MF ET MR) {FLUID} SECT 0.02 ;",
    f"CT = CF ET ('MATE' MS YOUN {YOUNG} RHO {DENSITY} SECT 0.02) ;",
    "K = ('RIGI' MT CT) ET ('BLOQ' 'PI' A) ET ('BLOQ' 'UX' D) ; M = 'MASS' MT CT ;"] + modes(3),
    "Elastic bar held at its far end against a closed column: "
    "rs cs w cot(w Ls / cs) = - rho c w cot(w L / c).", elem="SEG3",
    checks=[value("FREQ", *bar[:3], rtol=1e-6)])

# ---- pressure on a structure at rest --------------------------------------
P0 = 2.5e6
case("fsi_pressure_bar", [
    "A = POIN 0. ; B = POIN 2. ; D = POIN 2.8 ; LF = DROI 5 A B ; LS = DROI 4 B D ;",
    "MF = 'MODE' LF 'LIQUIDE' ; MR = 'MODE' ('MANU' 'POI1' B) 'MECANIQUE' 'LIQUIDE' 'RACCORD' ;",
    "MS = 'MODE' LS 'MECANIQUE' 'ELASTIQUE' 'BARR' ; MT = MF ET MR ET MS ;",
    f"CT = ('MATE' (MF ET MR) {FLUID} SECT 0.02) ET ('MATE' MS YOUN {YOUNG} SECT 0.02) ;",
    "BU = 'BLOQ' 'UX' D ; BP = 'BLOQ' 'P' A ;",
    "K = ('RIGI' MT CT) ET ('BLOQ' 'PI' A) ET BU ET BP ;",
    f"U = 'RESO' K ('DEPI' BP {P0}) ;",
    out("REPO", "(EXTR U 'UX' B)", "(EXTR U 'P' B)", "(EXTR ('REAC' BU U) 'FX' D)")],
    "Pressure p0 given at the inlet: uniform fluid, u = p0 L / E, reaction - p0 A.",
    checks=[value("REPO", P0 * BAR / YOUNG, P0, -P0 * 0.02)])
FLAT = [
    "A = 0. 0. ; B = 1. 0. ; D = 1. 0.5 ; E = 0. 0.5 ; G = 1.4 0. ; H = 1.4 0.5 ;",
    "INTF = DROI 3 B D ; ENTR = DROI 3 E A ; APPU = DROI 3 G H ;",
    "SF = DALL (DROI 4 A B) INTF (DROI 4 D E) ENTR ;",
    "SS = DALL (DROI 2 B G) APPU (DROI 2 H D) ('INVE' INTF) ;"]


def flat(interface="INTF", fluid=FLUID):
    return FLAT + [f"MF = 'MODE' SF 'LIQUIDE' ; MR = 'MODE' {interface} 'MECANIQUE' 'LIQUIDE' 'RACCORD' ;",
                   "MS = 'MODE' SS 'MECANIQUE' 'ELASTIQUE' ; MT = MF ET MR ET MS ;",
                   f"CT = ('MATE' (MF ET MR) {fluid}) ET ('MATE' MS YOUN {YOUNG} NU 0.3) ;",
                   "K0 = 'RIGI' MT CT ;"]


OEDO = YOUNG * 0.7 / (1.3 * 0.4)
for name, elem in [("qua4", "QUA4"), ("tri6", "TRI6"), ("qua8", "QUA8")]:
    case(f"fsi_pressure_wall_{name}", flat() + [
        "BU = 'BLOQ' 'UX' APPU ; BP = 'BLOQ' 'P' ENTR ;",
        "K = K0 ET ('BLOQ' 'PI' ENTR) ET ('BLOQ' 'UY' SS) ET BP ET BU ;",
        f"U = 'RESO' K ('DEPI' BP {P0}) ;",
        out("REPO", "(EXTR U 'UX' B)", "(EXTR U 'UX' D)", "(EXTR U 'P' D)",
            "(MAXI ('EXCO' ('RESU' ('REAC' BU U)) 'FX'))")],
        "Plane wall held laterally: u = p0 e / Mo with Mo = E(1-nu)/((1+nu)(1-2nu)); reaction "
        "- p0 times the area of the interface.", dim=2, elem=elem,
        checks=[value("REPO", P0 * 0.4 / OEDO, P0 * 0.4 / OEDO, P0, -P0 * 0.5)])

CUBE = ["A = 0. 0. 0. ; B = 1. 0. 0. ; C = 1. 1. 0. ; D = 0. 1. 0. ;",
        "E = 0. 0. 1. ; G = 1. 0. 1. ; H = 1. 1. 1. ; J = 0. 1. 1. ;"]
HEXA, PRISMS = "V = 'MANU' 'CUB8' A B C D E G H J ;", (
    "V = ('MANU' 'PRI6' A B C E G H) ET ('MANU' 'PRI6' A C D E H J) ;")
SPLIT = "PART = 'MANU' 'TRI3' E G H ; LID = PART ET ('MANU' 'TRI3' E H J) ;"
PEAK = 24000.0


def lid(volume, interface, structure=(), parts="MF ET MR", solid=""):
    """A pressure given at the corner J of a lid at rest, and zero at the others."""
    return CUBE + [volume, interface, *structure,
                   f"MF = 'MODE' V 'LIQUIDE' ; MR = 'MODE' LID 'LIQUIDE' 'RACCORD' ; MT = {parts} ;",
                   f"CT = ('MATE' (MF ET MR) {FLUID}){solid} ;", "K = 'RIGI' MT CT ; M = 'MASS' MT CT ;",
                   "BZ = 'BLOQ' 'UZ' LID ; BH = ('BLOQ' 'UX' LID) ET ('BLOQ' 'UY' LID) ;",
                   "BP = 'BLOQ' 'P' J ; BQ = 'BLOQ' 'P' PART ;",
                   "KK = K ET BZ ET BH ET ('BLOQ' 'PI' A) ET BP ET BQ ;",
                   f"U = 'RESO' (('IMPE' KK 'RAID') ET ('IMPE' M 300. 'MASS')) ('DEPI' BP {PEAK}) ;",
                   out("REPO", "(EXTR U 'P' J)", "(EXTR U 'P' E)",
                       "(MAXI ('EXCO' ('RESU' ('REAC' BZ U)) 'FZ'))")]


for name, volume, interface, area in [
        ("qua4", HEXA, "PART = 'MANU' 'TRI3' E G H ; LID = 'MANU' 'QUA4' E G H J ;", 1 / 4),
        ("tri3", PRISMS, SPLIT, 1 / 6)]:
    case(f"fsi_lid_{name}", lid(volume, interface),
         "Uneven pressure on a whole face: the thrust is the integral of the shape function of J, "
         "a quarter of a square or a third of half of it.", dim=3, elem="CUB8",
         checks=[value("REPO", PEAK, 0.0, -PEAK * area, atol=1e-6)])


# ---- refusals ---------------------------------------------------------------
def refuse(name, lines, category, operator, justification, **options):
    case(name, lines + ["MESS 'INTERDIT' 1 ;"], justification,
         expected_error={"category": category, "operator": operator, "forbidden_label": "INTERDIT"},
         **options)


def tube(parameters):
    return ["A = POIN 0. ; B = POIN 2. ; LF = DROI 5 A B ;",
            f"MF = 'MODE' LF 'LIQUIDE' ; CF = 'MATE' MF {parameters} ; K = 'RIGI' MF CF ;"]


refuse("neg_fsi_rho", tube("RHO 0. CSON 1500."), "VALEUR", "RIGI", "A density must be positive.")
refuse("neg_fsi_cson", tube("RHO 1000. CSON -1500."), "VALEUR", "RIGI", "A sound speed must be positive.")
refuse("neg_fsi_orientation", flat("('INVE' INTF)"), "MODELE", "RIGI",
       "The normal of the interface points into the fluid.", dim=2, elem="QUA4")
refuse("neg_fsi_support", flat("APPU"), "MODELE", "RIGI",
       "The interface does not border the fluid.", dim=2, elem="QUA4")
refuse("neg_fsi_tri3_sur_cub8", lid(HEXA, SPLIT), "MODELE", "RIGI",
       "Two triangles are not the face of a hexahedron: the pressures of both sides differ.",
       dim=3, elem="CUB8")
refuse("neg_fsi_tri3_sur_structure", lid(PRISMS, SPLIT, [
    "TOP = E 'PLUS' (0. 0. 1.) ; TG = G 'PLUS' (0. 0. 1.) ; TH = H 'PLUS' (0. 0. 1.) ; TJ = J 'PLUS' (0. 0. 1.) ;",
    "W = 'MANU' 'CUB8' E G H J TOP TG TH TJ ; MS = 'MODE' W 'MECANIQUE' 'ELASTIQUE' ;"],
    "MF ET MR ET MS", f" ET ('MATE' MS YOUN {YOUNG} NU 0.3 RHO {DENSITY})"), "MODELE", "RIGI",
    "The triangles are faces of the fluid, not of the hexahedron of the structure.", dim=3, elem="CUB8")
refuse("neg_fsi_sans_liquide", FLAT + [
    "MR = 'MODE' INTF 'LIQUIDE' 'RACCORD' ; K = 'RIGI' MR ('MATE' MR RHO 1000. CSON 1500.) ;"],
    "MODELE", "RIGI", "An interface alone does not know its fluid.", dim=2, elem="QUA4")
refuse("neg_fsi_sans_niveau", column(5, "") + ["BA = 'VIBR' 'SIMU' 1. 1 K0 M ;"], "MATRICE SINGULIERE",
       "VIBR", "PI is defined up to a constant: the pencil is singular until it is fixed.")
refuse("neg_fsi_deux_niveaux", column(5, "") + [
    "BA = 'VIBR' 'SIMU' 1. 1 (K0 ET ('BLOQ' 'PI' (A ET B))) M ;"], "MODELE", "VIBR",
    "Two levels of PI in one volume would break p = w^2 PI + constant.")
refuse("neg_fsi_pressions_inegales", column(5, "") + [
    "BP = 'BLOQ' 'P' A ; BQ = 'BLOQ' 'P' B ;",
    "U = 'RESO' (K0 ET ('BLOQ' 'PI' (A ET B)) ET BP ET BQ) ('DEPI' BP 1.E5) ;"], "MODELE", "RESO",
    "Two pressures at rest in one volume: the fluid would flow.")
refuse("neg_fsi_mur_libre", flat() + [
    "U = 'RESO' (K0 ET ('BLOQ' 'PI' A)) ('FORC' 'FY' 1. G) ;"], "MATRICE SINGULIERE", "RESO",
    "The wall may slide along the interface: nothing holds it.", dim=2, elem="QUA4")

# ---- porous column -----------------------------------------------------------
E0, NU, ALPHA, BIOT, PERM, VISC = 1e7, 0.25, 0.9, 5e7, 1e-12, 1e-3
MO = E0 * (1 - NU) / ((1 + NU) * (1 - 2 * NU))
LOAD, H = 1e5, 2.0
PORE = ALPHA * BIOT / (MO + ALPHA ** 2 * BIOT) * LOAD
UNDRAINED = LOAD / (MO + ALPHA ** 2 * BIOT)
DRAINED = LOAD / MO
CV = PERM / VISC / (1 / BIOT + ALPHA ** 2 / MO)


def soil(young=E0, cob=ALPHA, mob=BIOT, perm=PERM, visc=VISC):
    return f"YOUN {young} NU {NU} COB {cob} MOB {mob} PERM {perm} VISQ {visc}"


def ground(n, **changes):
    return ["A = POIN 0. ; B = POIN 2. ; D = POIN 1. ;", f"LS = (DROI {n} A D) ET (DROI {n} D B) ;",
            "MO = 'MODE' LS 'POREUX' 'ELASTIQUE' 'ISOTROPE' ;", f"MA = 'MATE' MO {soil(**changes)} ;",
            f"F = 'FORC' 'FX' {LOAD} A ; BU = 'BLOQ' 'UX' B ; BP = 'BLOQ' 'P' A ;"]


answer = value("REPO", UNDRAINED * H, PORE, PORE, -LOAD)
for elem in ("SEG2", "SEG3"):
    case(f"por_undrained_{elem.lower()}", ground(3) + [
        "U = 'RESO' (('RIGI' MO MA) ET BU) F ;",
        out("REPO", "(EXTR U 'UX' A)", "(EXTR U 'P' A)", "(EXTR U 'P' B)",
            "(MINI ('EXCO' ('SIGM' MO MA U) 'SMXX'))")],
        "Skempton response of an oedometer: p0 = alpha M / (Mo + alpha^2 M) s0, "
        "strain s0 / (Mo + alpha^2 M); the total stress stays - s0.", elem=elem, checks=[answer])
case("por_undrained_block", [
    "A = 0. 0. 0. ; B = 1. 0. 0. ; D = 1. 1. 0. ; E = 0. 1. 0. ;",
    "S = DALL (DROI 2 A B) (DROI 2 B D) (DROI 2 D E) (DROI 2 E A) ;",
    "V = S VOLU 2 'TRAN' (0. 0. 1.) ;",
    "HAUT = 'ELEM' ('ENVE' V) 'APPU' 'STRI' (POIN V 'PLAN' (0. 0. 1.) (1. 0. 1.) (0. 1. 1.) 1.E-6) ;",
    f"MO = 'MODE' V 'POREUX' 'CUB8' ; MA = 'MATE' MO {soil()} ;",
    "PH = 'POIN' HAUT 'PROC' (0.5 0.5 1.) ;",
    "K = ('RIGI' MO MA) ET ('BLOQ' 'UX' V) ET ('BLOQ' 'UY' V) ET ('BLOQ' 'UZ' S) ;",
    f"U = 'RESO' K ('PRES' 'MASS' MO {LOAD} HAUT) ;",
    out("REPO", "(EXTR U 'UZ' PH)", "(EXTR U 'P' PH)", "(EXTR U 'P' A)")],
    "The same oedometer in 3D, one metre high.", dim=3, elem="CUB8",
    checks=[value("REPO", -UNDRAINED, PORE, PORE)])
case("por_drained_reso", ground(3) + [
    "U = 'RESO' (('RIGI' MO MA) ET BU ET ('BLOQ' 'P' LS)) F ;",
    out("REPO", "(EXTR U 'UX' A)", "(EXTR U 'P' B)")],
    "Pressure held at zero: the drained skeleton, settlement s0 H / Mo.",
    checks=[value("REPO", DRAINED * H, 0.0, atol=1e-9)])
case("por_steady_flow", ground(3) + [
    "BB = 'BLOQ' 'P' B ; HH = 'COND' MO MA ;",
    "U = 'RESO' (HH ET BP ET BB) ('DEPI' BB 3.E4) ;",
    out("REPO", "(EXTR U 'P' D)", "(EXTR ('REAC' BB U) 'FP' B)", "(EXTR ('REAC' BP U) 'FP' A)")],
    "Darcy: linear pressure and the flow k/mu dp / H that enters at B and leaves at A.",
    checks=[value("REPO", 1.5e4, PERM / VISC * 3e4 / H, -PERM / VISC * 3e4 / H)])


def series(z, t):
    """Terzaghi: pressure at the depth z over p0, and degree of consolidation."""
    p, u = 0.0, 0.0
    for m in range(200):
        a = (2 * m + 1) * math.pi / 2
        p += 2 / a * math.sin(a * z / H) * math.exp(-a * a * t)
        u += 2 / (a * a) * math.exp(-a * a * t)
    return p, 1 - u


def consolidation(times, theta, blocked="BU ET BP"):
    return ["T = TABL ; T . 'MODELE' = MO ; T . 'CARACTERISTIQUES' = MA ;",
            f"T . 'BLOCAGES_MECANIQUES' = {blocked} ; T . 'RELAXATION_THETA' = {theta} ;",
            "T . 'CHARGEMENT' = 'CHAR' 'MECA' F ('EVOL' 'MANU' ('PROG' 0. 1.E12) ('PROG' 1. 1.)) ;",
            f"T . 'TEMPS_CALCULES' = {times} ;", "PASAPAS T ;"]


UNIT = H * H / CV
TV = [0.05, 0.2, 0.5, 1.0]


def terzaghi(name, n, steps, theta, elem, rtol, note):
    """`steps` per 0.05 of time factor."""
    dt = 0.05 * UNIT / steps
    ranks = [round(t / 0.05) * steps for t in TV]
    lines = ground(n) + consolidation(f"'PROG' 0. 'PAS' {dt!r} {dt * ranks[-1]!r}", theta)
    for i, rank in enumerate(ranks):
        lines += [f"U = T . 'DEPLACEMENTS' . {rank} ;",
                  out(f"TV{i + 1}", "(EXTR U 'P' D)", "(EXTR U 'P' B)", "(EXTR U 'UX' A)")]
    lines += ["U = T . 'DEPLACEMENTS' . 0 ;", out("INIT", "(EXTR U 'P' B)", "(EXTR U 'UX' A)")]
    checks = [value("INIT", PORE, UNDRAINED * H)]
    for i, t in enumerate(TV):
        (middle, u), (base, _) = series(H / 2, t), series(H, t)
        settled = H * (UNDRAINED + (DRAINED - UNDRAINED) * u)
        checks.append(value(f"TV{i + 1}", PORE * middle, PORE * base, settled, rtol=rtol))
    case(name, lines, "Terzaghi series at Tv = 0.05, 0.2, 0.5 and 1, at mid-height, base and top. " + note,
         elem=elem, checks=checks)


terzaghi("por_terzaghi_euler_coarse", 5, 5, 1.0, "SEG2", 6e-2, "10 elements, dTv = 0.01, implicit Euler.")
terzaghi("por_terzaghi_euler_fine", 10, 40, 1.0, "SEG2", 1e-2, "20 elements, dTv = 0.00125, implicit Euler.")
terzaghi("por_terzaghi_euler_finest", 25, 200, 1.0, "SEG2", 1e-3, "50 elements, dTv = 0.00025, implicit Euler.")
# The pressure jumps at the drained face as the load is applied. The midpoint rule
# then spreads the jump over its first step and is of first order only.
terzaghi("por_terzaghi_midpoint_seg2", 25, 50, 0.5, "SEG2", 3e-3, "50 elements, dTv = 0.001, theta = 1/2.")
terzaghi("por_terzaghi_midpoint_seg3", 25, 50, 0.5, "SEG3", 3e-3,
         "50 Taylor-Hood elements, dTv = 0.001, theta = 1/2.")
SIZE = 0.2
SHORTEST = SIZE * SIZE / (6 * CV)


def first_step(dt):
    """One Euler step from a uniform pressure towards a drained face, on two-node
    elements with a consistent storage: 1 - (q^j + q^(20-j)) / (1 + q^20) at the node j
    of 10 elements, over p0."""
    r = CV * dt / SIZE ** 2
    side, middle = 1 / 6 - r, 2 / 3 + 2 * r
    q = -2 * side / (middle + math.sqrt(middle ** 2 - 4 * side ** 2))
    return [1 - (q ** j + q ** (20 - j)) / (1 + q ** 20) for j in range(1, 11)]


for name, dt, note in [
        ("trop_court", 1e-5, "Far below h^2 / 6 cv = 0.583: overshoot by 2 - sqrt(3), 26.8 %."),
        ("minimal", SHORTEST, "At h^2 / 6 cv the coupling of neighbours vanishes: no overshoot.")]:
    wanted = first_step(dt)
    case(f"por_pas_{name}", ground(5) + consolidation(f"'PROG' 0. {dt!r}", 1.0) + [
        "U = T . 'DEPLACEMENTS' . 1 ;",
        out("REPO", "(MAXI ('EXCO' U 'P'))", "(EXTR U 'P' D)", "(EXTR U 'P' B)")],
        "First step of 10 elements, exact solution of the discrete equations. " + note,
        checks=[value("REPO", PORE * max(wanted), PORE * wanted[4], PORE * wanted[9], rtol=1e-8)])
case("por_drained_limit", ground(3) + consolidation(f"'PROG' {UNIT!r} {1e3 * UNIT!r} {1e8 * UNIT!r}", 1.0) + [
    "U = T . 'DEPLACEMENTS' . 3 ;", out("REPO", "(EXTR U 'UX' A)", "(EXTR U 'P' B)")],
    "Long after the load: no pressure left, settlement s0 H / Mo.",
    checks=[value("REPO", DRAINED * H, 0.0, atol=1e-6)])

for name, changes, operator, why in [
        ("mob", {"mob": 0.0}, "RIGI", "Biot modulus must be positive."),
        ("perm", {"perm": -1e-12}, "COND", "A permeability cannot be negative."),
        ("visq", {"visc": 0.0}, "COND", "A viscosity must be positive."),
        ("cob_negatif", {"cob": -0.1}, "RIGI", "Biot coefficient below 0."),
        ("cob_grand", {"cob": 1.1}, "RIGI", "Biot coefficient above 1.")]:
    refuse(f"neg_por_{name}", ground(2, **changes) + [f"K = '{operator}' MO MA ;"], "VALEUR", operator, why)
refuse("neg_por_ligne", ["A = 0. 0. ; B = 1. 0. ; MO = 'MODE' (DROI 2 A B) 'POREUX' ;"],
       "NON DISPONIBLE", "MODE", "A line does not fill a plane.", dim=2)
refuse("neg_por_plan_cont", [
    "OPTI 'MODE' 'PLAN' 'CONT' ; A = 0. 0. ; B = 1. 0. ; D = 1. 1. ; E = 0. 1. ;",
    "S = DALL (DROI 1 A B) (DROI 1 B D) (DROI 1 D E) (DROI 1 E A) ; MO = 'MODE' S 'POREUX' ;"],
    "NON DISPONIBLE", "MODE", "Plane stress is not supported.", dim=2, elem="QUA4")
refuse("neg_por_plastique", ["A = POIN 0. ; B = POIN 1. ;",
                             "MO = 'MODE' (DROI 2 A B) 'POREUX' 'ELASTIQUE' 'PLASTIQUE' ;"],
       "NON DISPONIBLE", "MODE", "Only linear elasticity of the skeleton.")

manifest = {"schema_version": 1, "corpus_version": "wave7-couplings-2",
            "comparison_rule": "|got - value| <= rtol |value| + atol",
            "disclosure": "References are closed forms or exact discrete dispersion relations. No "
                          "Cast3M run validates the syntax or any value.",
            "cases": CASES}
(HERE / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
print(len(CASES), "cases")
