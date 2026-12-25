#!/usr/bin/env python3
"""Generalized plane strain (`OPTI MODE PLAN GENE`) on a rectangular section.

Coherent units. Every reference is a closed form of beam theory, exact in three
dimensions for these loads; none comes from an engine run. Writes the `.dgibi`
files and `manifest.json`.

Tolerance, fixed before the first run: the chosen elements hold the exact
solution, so only round-off is left. Each value is asked to `1e-9` of itself, or
of the size of its field where it is zero or small. The steps of `PASAPAS` stop
at `PRECISION = 1e-10`, and are asked to `1e-8`.
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXACT, STEPS = 1e-9, 1e-8

# Section [1, 3] x [2, 3].
X0, Y0, L, H = 1.0, 2.0, 2.0, 1.0
AREA, XC, YC = L * H, X0 + L / 2, Y0 + H / 2
IX, IY = L * H**3 / 12, H * L**3 / 12
CORNERS = {"a": (X0, Y0), "b": (X0 + L, Y0), "c": (X0 + L, Y0 + H), "d": (X0, Y0 + H)}
CENTRED, OFFSET = (XC, YC), (-1.0, 4.0)
YOUNG, NU, ALPHA = 200.0, 0.3, 1e-3
ISOTROPIC = f"'YOUN' {YOUNG} 'NU' {NU} 'ALPH' {ALPHA}"
KINDS = ("TRI3", "QUA4", "TRI6", "QUA8")


class Case:
    def __init__(self, kind="QUA8", pole=OFFSET, words="'ELASTIQUE'", material=ISOTROPIC, nu=None):
        self.refs, self.tolerance, self.pole = {}, EXACT, pole
        if nu is not None:
            material = f"'YOUN' {YOUNG} 'NU' {nu} 'ALPH' {ALPHA}"
        self.lines = [
            "'OPTI' 'ECHO' 0 ;",
            f"'OPTI' 'DIME' 2 'ELEM' '{kind}' 'MODE' 'PLAN' 'GENE' ;",
            *(f"P{n.upper()} = {x} {y} ;" for n, (x, y) in CORNERS.items()),
            f"PG = {pole[0]} {pole[1]} ;",
            "D1 = 'DROI' 4 PA PB ; D2 = 'DROI' 2 PB PC ;",
            "D3 = 'DROI' 4 PC PD ; D4 = 'DROI' 2 PD PA ;",
            "S = 'DALL' D1 D2 D3 D4 'PLAN' ;",
            f"MO = 'MODE' S 'MECANIQUE' {words}",
            "  'DPGE' PG ;",
            f"MA = 'MATE' MO {material} ;",
            "CL = ('BLOQ' 'UX' 'UY' PA) 'ET' ('BLOQ' 'UY' PB) ;",
        ]

    def add(self, *lines):
        self.lines += lines
        return self

    def out(self, name, expression, value, size, formula):
        """Prints a value, compared within the tolerance of the size of its field."""
        self.lines += [f"V = {expression} ;",
                       f"'MESS' 'GBM {name} =' ('CHAI' 'FORMAT' '(E23.15)' V) ;"]
        self.refs[name] = {"value": value + 0.0, "formula": formula,
                           "atol": self.tolerance * max(abs(value), abs(size))}

    def solve(self, loads, held="CL"):
        return self.add(f"K = ('RIGI' MO MA) 'ET' {held} ;", f"U = 'RESO' K ({loads}) ;",
                        "SI = 'SIGM' MO MA U ;", "EP = 'EPSI' MO U ;")

    def section(self, uz, rx, ry, reach, field="U"):
        """The three unknowns, against the strain they give across `reach`."""
        size = max(abs(uz), abs(rx) * reach, abs(ry) * reach)
        for name, value in (("UZ", uz), ("RX", rx), ("RY", ry)):
            length = 1 if name == "UZ" else reach
            self.out(name.lower(), f"'EXTR' {field} '{name}' PG", value, size / length, "beam theory")

    def at_corners(self, field, component, value, size, formula):
        """Component extrapolated to the corners: exact for a linear field."""
        self.add(f"CN = 'CHAN' 'CHPO' MO {field} ;")
        for name, at in CORNERS.items():
            self.out(f"{component.lower()}_{name}", f"'EXTR' CN '{component}' P{name.upper()}",
                     value(*at), size, formula)

    def zero(self, field, components, size, formula):
        for c in components:
            self.out(f"{c.lower()}_max", f"'MAXI' ('ABS' ('EXCO' {field} '{c}'))", 0.0, size, formula)


def uniform(case, field, component, value, size, formula):
    case.out(f"{component.lower()}_min", f"'MINI' ('EXCO' {field} '{component}')", value, size, formula)
    case.out(f"{component.lower()}_max", f"'MAXI' ('EXCO' {field} '{component}')", value, size, formula)


class Beam:
    """Section under `fz`, `mx`, `my` at `pole` and a traction `p` along X, for a
    material whose strains along X, Y, Z are `s_ij` times the stresses."""

    def __init__(self, pole, fz=0.0, mx=0.0, my=0.0, p=0.0, compliance=None):
        (sxx, syx, sxz, syz, szz) = compliance or (
            1 / YOUNG, -NU / YOUNG, -NU / YOUNG, -NU / YOUNG, 1 / YOUNG)
        dx, dy = XC - pole[0], YC - pole[1]
        # Moments about the centroid, by the parallel axes.
        own_x, own_y = mx - fz * dy, my + fz * dx
        self.stress = lambda x, y: fz / AREA + own_x * (y - YC) / IX - own_y * (x - XC) / IY
        self.exx = lambda x, y: sxx * p + sxz * self.stress(x, y)
        self.eyy = lambda x, y: syx * p + syz * self.stress(x, y)
        self.ezz = lambda x, y: sxz * p + szz * self.stress(x, y)
        self.rx, self.ry = szz * own_x / IX, szz * own_y / IY
        self.uz = self.ezz(XC, YC) - dy * self.rx + dx * self.ry
        self.size = max(abs(self.stress(*c)) for c in CORNERS.values()) + abs(p)


def bending(case, fz=0.0, mx=0.0, my=0.0, p=0.0, compliance=None, solve=True):
    beam = Beam(case.pole, fz, mx, my, p, compliance)
    loads = f"('FORC' 'FZ' {fz} PG) 'ET' ('MOME' 'MX' {mx} 'MY' {my} PG)"
    if p:
        case.add(f"FP = 'PRES' 'MASS' MO {-p} (D2 'ET' D4) ;")
        loads = f"FP 'ET' {loads}"
    if solve:
        case.solve(loads)
    case.section(beam.uz, beam.rx, beam.ry, 4.0)
    case.at_corners("SI", "SMZZ", beam.stress, beam.size, "F/A + Mx y/Ix - My x/Iy")
    uniform(case, "SI", "SMXX", p, beam.size, "p")
    case.zero("SI", ("SMYY", "SMXY"), beam.size, "free sides")
    strain = max(abs(beam.ezz(*c)) for c in CORNERS.values())
    for name in ("EPXX", "EPYY", "EPZZ"):
        case.at_corners("EP", name, getattr(beam, "e" + name[2:].lower()), strain, "compliance * stress")
    case.add("RE = 'REAC' CL U ;")
    case.zero("RE", ("FX", "FY"), beam.size * AREA, "self-balanced loads")
    case.add("BS = 'BSIG' MO SI ;")
    for name, value in (("FZ", fz), ("MX", mx), ("MY", my)):
        case.out(f"bsig_{name.lower()}", f"'EXTR' BS '{name}' PG", value, beam.size * AREA * 4, "equilibrium")
    return case


def heated(case, a, b, c, alpha=(ALPHA,) * 3):
    """Free expansion under `T = a + b x + c y`: no stress at all."""
    x0, y0 = case.pole
    case.add(f"TE = {a} '+' ({b} '*' ('COOR' 1 S)) '+' ({c} '*' ('COOR' 2 S)) ;",
             "TE = 'NOMC' 'T' TE ;", "TH = 'THET' MO MA TE ;", "ET0 = 'EPTH' MO MA TE ;")
    case.solve("'BSIG' MO TH")
    case.add("SM = SI '-' TH ;", "EM = EP '-' ET0 ;")
    at = lambda x, y: a + b * x + c * y
    top = max(abs(at(*p)) for p in CORNERS.values())
    case.section(alpha[2] * at(x0, y0), alpha[2] * c, -alpha[2] * b, 4.0)
    size = 3 * YOUNG * ALPHA * top
    case.zero("SM", ("SMXX", "SMYY", "SMZZ", "SMXY"), size, "free expansion")
    case.zero("EM", ("EPXX", "EPYY", "EPZZ", "GAXY"), ALPHA * top, "strain = thermal strain")
    for i, name in enumerate(("EPXX", "EPYY", "EPZZ")):
        case.at_corners("EP", name, lambda x, y, k=alpha[i]: k * at(x, y), ALPHA * top, "alpha (a + b x + c y)")
    return case


def clamped(kind):
    """`UZ`, `RX`, `RY` held: plane strain, to the last bit."""
    case = Case(kind)
    p, rise = 3.0, 20.0
    case.add(f"TE = 'MANU' 'CHPO' S 1 'T' {rise} ;", "TH = 'THET' MO MA TE ;",
             f"FP = 'PRES' 'MASS' MO {-p} (D2 'ET' D4) ;", "FT = FP 'ET' ('BSIG' MO TH) ;",
             "CP = 'BLOQ' 'UZ' 'RX' 'RY' PG ;")
    case.solve("FT", "CL 'ET' CP")
    case.add("SM = SI '-' TH ;", "'OPTI' 'MODE' 'PLAN' 'DEFO' ;",
             "MD = 'MODE' S 'MECANIQUE' 'ELASTIQUE' ;",
             "HD = 'THET' MD MA TE ;",
             "UD = 'RESO' (('RIGI' MD MA) 'ET' CL) (FP 'ET' ('BSIG' MD HD)) ;",
             "SD = ('SIGM' MD MA UD) '-' HD ;",
             "DU = ('EXCO' U 'UX') '-' ('EXCO' UD 'UX') ;",
             "DV = ('EXCO' U 'UY') '-' ('EXCO' UD 'UY') ;")
    if kind == "TRI3":
        # Three points here and one in `PLAN DEFO`, whose values go to all three.
        case.add("SD = 'CHAN' 'STRESSES' MO SD ;")
    case.add("DS = SM '-' SD ;")
    zz = NU * p - YOUNG * ALPHA * rise
    # The three points of a `TRI3` interpolate the temperature to rounding.
    rounded = (abs(zz), "PLAN DEFO, to rounding") if kind == "TRI3" else (0.0, "same bits as PLAN DEFO")
    for name, expression in (("same_ux", "'MAXI' ('ABS' DU)"), ("same_uy", "'MAXI' ('ABS' DV)")):
        case.out(name, expression, 0.0, 0.0, "same bits as PLAN DEFO")
    for c in ("SMXX", "SMYY", "SMZZ", "SMXY"):
        case.out(f"same_{c.lower()}", f"'MAXI' ('ABS' ('EXCO' DS '{c}'))", 0.0, *rounded)
    uniform(case, "SM", "SMXX", p, p, "p")
    uniform(case, "SM", "SMZZ", zz, zz, "NU (sxx + syy) - E alpha dT")
    case.zero("EP", ("EPZZ",), 0.0, "held")
    case.add("RE = 'REAC' CP U ;")
    dx, dy = XC - OFFSET[0], YC - OFFSET[1]
    # `REAC` balances the elastic forces, the load of the thermal stress taken off.
    for name, value in (("FZ", zz * AREA), ("MX", zz * AREA * dy), ("MY", -zz * AREA * dx)):
        case.out(f"r_{name.lower()}", f"'EXTR' RE '{name}' PG", value, zz * AREA * 4, "resultant of szz")
    return case


def curvature():
    """One imposed curvature about a distant point: the parallel axis theorem."""
    case, k = Case("QUA8"), 1e-3
    dx, dy = XC - OFFSET[0], YC - OFFSET[1]
    case.add("CZ = 'BLOQ' 'UZ' 'RY' PG ;", "CX = 'BLOQ' 'RX' PG ;")
    case.solve(f"'DEPI' CX {k}", "CL 'ET' CZ 'ET' CX")
    case.add("RE = 'REAC' (CZ 'ET' CX) U ;")
    size = YOUNG * k * (IX + AREA * dy**2)
    for name, value, formula in (("FZ", YOUNG * k * AREA * dy, "E k A dy"), ("MX", size, "E k (Ix + A dy^2)"),
                                 ("MY", -YOUNG * k * AREA * dx * dy, "-E k A dx dy")):
        case.out(f"r_{name.lower()}", f"'EXTR' RE '{name}' PG", value, size, formula)
    case.at_corners("SI", "SMZZ", lambda x, y: YOUNG * k * (y - OFFSET[1]), 3 * YOUNG * k, "E k (y - y0)")
    return case


def orthotropic(turned):
    e, nu12, nu23, nu13 = (100.0, 200.0, 400.0), 0.2, 0.1, 0.15
    axes = ""
    s11, s22, s12, s13, s23 = 1 / e[0], 1 / e[1], -nu12 / e[0], -nu13 / e[0], -nu23 / e[1]
    c2, s2 = 1.0, 0.0
    shear = 60.0
    if turned:  # axis 1 along (3, 4) / 5
        axes, c2, s2 = "\n  'DIRE' (0.6 0.8)", 0.36, 0.64
    material = (f"'YG1' {e[0]} 'YG2' {e[1]} 'YG3' {e[2]}\n  'NU12' {nu12} 'NU23' {nu23} 'NU13' {nu13} "
                f"'G12' {shear}{axes}")
    sxx = c2**2 * s11 + s2**2 * s22 + c2 * s2 * (2 * s12 + 1 / shear)
    sxy = c2 * s2 * (s11 + s22 - 1 / shear) + (c2**2 + s2**2) * s12
    compliance = (sxx, sxy, c2 * s13 + s2 * s23, s2 * s13 + c2 * s23, 1 / e[2])
    case = Case("QUA8", words="'ELASTIQUE' 'ORTHOTROPE'", material=material)
    return bending(case, 10.0, 2.0, -4.0, 3.0, compliance)


def two_materials():
    """Stretched together without turning; same Poisson ratio, so nothing else."""
    case, fz, other = Case("QUA4"), 12.0, 600.0
    dx, dy = XC - OFFSET[0], YC - OFFSET[1]
    case.add("BAS = 'DALL' D1 D2 D3 D4 'PLAN' ;",
             "P1 = 4. 2. ; P2 = 4. 3. ;", "E1 = 'DROI' 2 PB P1 ; E2 = 'DROI' 2 P1 P2 ;",
             "E3 = 'DROI' 2 P2 PC ;", "S2 = 'DALL' E1 E2 E3 ('INVE' D2) 'PLAN' ;",
             "MO2 = 'MODE' S2 'MECANIQUE' 'ELASTIQUE' 'DPGE' PG ;",
             f"MA2 = 'MATE' MO2 'YOUN' {other} 'NU' {NU} ;",
             "MO = MO 'ET' MO2 ; MA = MA 'ET' MA2 ;", "CT = 'BLOQ' 'RX' 'RY' PG ;")
    case.solve(f"'FORC' 'FZ' {fz} PG", "CL 'ET' CT")
    rigid = YOUNG * AREA + other * 1.0
    ezz = fz / rigid
    case.out("uz", "'EXTR' U 'UZ' PG", ezz, ezz, "F / sum(E A)")
    case.out("smzz_1", "'MINI' ('EXCO' SI 'SMZZ')", YOUNG * ezz, other * ezz, "E1 F / sum(E A)")
    case.out("smzz_2", "'MAXI' ('EXCO' SI 'SMZZ')", other * ezz, other * ezz, "E2 F / sum(E A)")
    case.zero("SI", ("SMXX", "SMYY", "SMXY"), other * ezz, "same contraction")
    case.add("RE = 'REAC' CT U ;")
    second = (3.5 - OFFSET[0])
    for name, value in (("MX", fz * dy), ("MY", -ezz * (YOUNG * AREA * dx + other * second))):
        case.out(f"r_{name.lower()}", f"'EXTR' RE '{name}' PG", value, fz * 5, "moments of szz")
    return case


def relation():
    """`UZ = 3 RX + g` between two unknowns of the support point; `g` by `DEPI`."""
    case, g, fz = Case("QUA8", CENTRED), 1e-3, 4.0
    case.add("CR = 'RELA' 1. 'UZ' PG '-' 3. 'RX' PG ;")
    case.solve(f"('DEPI' CR {g}) 'ET' ('FORC' 'FZ' {fz} PG)", "CL 'ET' CR")
    # Reaction r on UZ and -3 r on RX: E A uz = F + r, E Ix rx = -3 r.
    ea, ei = YOUNG * AREA, YOUNG * IX
    rx = (fz - ea * g) / (3 * ea + ei / 3)
    uz = 3 * rx + g
    case.section(uz, rx, 0.0, 1.0)
    case.add("RE = 'REAC' CR U ;")
    case.out("r_fz", "'EXTR' RE 'FZ' PG", ea * uz - fz, fz, "E A uz - F")
    case.out("r_mx", "'EXTR' RE 'MX' PG", ei * rx, fz, "E Ix rx")
    return case


def shared_point():
    """The point of `OPTI MODE PLAN GENE P1`, here a corner of the mesh."""
    case = Case("TRI6", CORNERS["a"])
    case.lines = [line for line in case.lines if not line.startswith("PG =")]
    at = next(i for i, line in enumerate(case.lines) if line.startswith("MO ="))
    case.lines[at:at + 2] = ["PG = PA ;", "'OPTI' 'MODE' 'PLAN' 'GENE' PG ;",
                             "MO = 'MODE' S 'MECANIQUE' 'ELASTIQUE' ;"]
    return bending(case, 10.0, 2.0, -4.0)


def archive():
    case = Case("QUA8")
    case.add("CONF0 = 'OPTI' 'CONF' ;", "'OPTI' 'MODE' 'PLAN' 'GENE' PG ;", "CONF1 = 'OPTI' 'CONF' ;",
             "K = ('RIGI' MO MA) 'ET' CL ;",
             "F = ('FORC' 'FZ' 10. PG) 'ET' ('MOME' 'MX' 2. 'MY' -4. PG) ;",
             "'OPTI' 'SAUV' 'pg.sauv' ;", "'SAUV' ;",
             "MO = 0 ; K = 0 ; F = 0 ; PG = 0 ; CONF1 = 0 ; MA = 0 ; S = 0 ;",
             "'OPTI' 'MODE' 'PLAN' 'DEFO' ;", "'OPTI' 'REST' 'pg.sauv' ;", "'REST' ;",
             "U = 'RESO' K F ;", "SI = 'SIGM' MO MA U ;", "EP = 'EPSI' MO U ;")
    bending(case, 10.0, 2.0, -4.0, solve=False)
    # The restored options give a model its point again.
    case.add("'OPTI' 'CONF' CONF1 ;", "M2 = 'MODE' S 'MECANIQUE' 'ELASTIQUE' ;",
             "DS = ('SIGM' M2 MA U) '-' SI ;")
    case.zero("DS", ("SMZZ",), 0.0, "same model")
    return case


def steps(case, times, more=()):
    case.tolerance = STEPS
    return case.add(*more, "TAB = 'TABL' ;", "TAB . 'MODELE' = MO ;", "TAB . 'CARACTERISTIQUES' = MA ;",
                    "TAB . 'BLOCAGES_MECANIQUES' = CL ;", "TAB . 'CHARGEMENT' = CH ;",
                    f"TAB . 'TEMPS_CALCULES' = 'PROG' {' '.join(map(str, times))} ;",
                    "TAB . 'PRECISION' = 1.E-10 ;", "'PASAPAS' TAB ;")


def step_values(case, rank, uz, szz, exx, size):
    """Uniform state of one step, from the axial stress and the lateral strain."""
    case.add(f"U{rank} = TAB . 'DEPLACEMENTS' . {rank} ;", f"S{rank} = TAB . 'CONTRAINTES' . {rank} ;",
             f"E{rank} = 'EPSI' MO U{rank} ;")
    strain = size / YOUNG
    case.out(f"uz_{rank}", f"'EXTR' U{rank} 'UZ' PG", uz, strain, "uniaxial law")
    for name, value, scale, field in (("SMZZ", szz, size, "S"), ("SMXX", 0.0, size, "S"), ("EPXX", exx, strain, "E")):
        for end in ("MINI", "MAXI"):
            case.out(f"{name.lower()}_{end[1:3].lower()}_{rank}", f"'{end}' ('EXCO' {field}{rank} '{name}')",
                     value, scale, "uniaxial law")


def plastic(law, history):
    """Axial force history. `history` holds stress, axial strain, plastic strain."""
    sigy, hard = 1.0, 20.0
    words = {"ISOTROPE": "'PLASTIQUE' 'ISOTROPE'", "CINEMATIQUE": "'PLASTIQUE' 'CINEMATIQUE'"}[law]
    case = Case("QUA8", CENTRED, "'ELASTIQUE' " + words, f"'YOUN' {YOUNG} 'NU' {NU} 'SIGY' {sigy} 'H' {hard}")
    times = [float(i) for i in range(len(history) + 1)]
    forces = [0.0] + [AREA * s for s, _ in history]
    case.add("CL = CL 'ET' ('BLOQ' 'RX' 'RY' PG) ;",
             f"EV = 'EVOL' 'MANU' 'T' ('PROG' {' '.join(map(str, times))})",
             f"  'F' ('PROG' {' '.join(map(str, forces))}) ;",
             "CH = 'CHAR' 'MECA' ('FORC' 'FZ' 1. PG) EV ;")
    steps(case, times[1:])
    for i, (s, ep) in enumerate(history, 1):
        step_values(case, i, s / YOUNG + ep, s, -NU * s / YOUNG - ep / 2, max(abs(s), sigy) + abs(ep) * YOUNG)
    return case


def thermal_yield():
    """Held section heated then cooled beyond yield: `s = -E (alpha T + ep)`."""
    sigy = 1.0
    case = Case("QUA8", OFFSET, "'ELASTIQUE' 'PLASTIQUE' 'PARFAIT'", f"{ISOTROPIC} 'SIGY' {sigy}")
    rises = (4.0, 20.0, 16.0, 0.0)
    case.add("CP = 'BLOQ' 'UZ' 'RX' 'RY' PG ; CL = CL 'ET' CP ;",
             "EV = 'EVOL' 'MANU' 'T' ('PROG' 0. 1. 2. 3. 4.)",
             f"  'F' ('PROG' 0. {' '.join(map(str, rises))}) ;",
             "CH = 'CHAR' 'T' ('MANU' 'CHPO' S 1 'T' 1.) EV ;")
    steps(case, (1.0, 2.0, 3.0, 4.0))
    ep, dx, dy = 0.0, XC - OFFSET[0], YC - OFFSET[1]
    for i, rise in enumerate(rises, 1):
        trial = -YOUNG * (ALPHA * rise + ep)
        s = max(-sigy, min(sigy, trial))
        ep += (trial - s) / YOUNG
        step_values(case, i, 0.0, s, -NU * s / YOUNG - ep / 2 + ALPHA * rise, 4.0)
        case.add(f"R{i} = TAB . 'REACTIONS' . {i} ;")
        for name, value in (("FZ", s * AREA), ("MX", s * AREA * dy), ("MY", -s * AREA * dx)):
            case.out(f"r_{name.lower()}_{i}", f"'EXTR' R{i} '{name}' PG", value, 8.0, "resultant of szz")
    return case


def conducted():
    """Conduction and mechanics in one table: a linear temperature bends the
    section freely. Steps much longer than the diffusion time."""
    case, left, right = Case("QUA8"), 10.0, 50.0
    case.add("MT = 'MODE' S 'THERMIQUE' 'ISOTROPE' ;", "MAT = 'MATE' MT 'K' 2. 'RHO' 1. 'C' 1. ;",
             "MM = MO ; MO = MM 'ET' MT ; MA = MA 'ET' MAT ;",
             "C1 = 'BLOQ' 'T' D4 ; C2 = 'BLOQ' 'T' D2 ;",
             "EV = 'EVOL' 'MANU' 'T' ('PROG' 0. 1.E12) 'F' ('PROG' 1. 1.) ;",
             f"CH = 'CHAR' 'TIMP' (('DEPI' C1 {left}) 'ET' ('DEPI' C2 {right})) EV ;")
    steps(case, ("1.E10", "2.E10"),
          ("TI = 'MANU' 'CHPO' S 1 'T' 0. ;",))
    at = case.lines.index("'PASAPAS' TAB ;")
    case.lines[at:at] = ["TAB . 'BLOCAGES_THERMIQUES' = C1 'ET' C2 ;", "TAB . 'RELAXATION_THETA' = 1. ;",
                         "TAB . 'TEMPERATURES' = 'TABL' ;", "TAB . 'TEMPERATURES' . 0 = TI ;"]
    slope = (right - left) / L
    case.add("U = TAB . 'DEPLACEMENTS' . 2 ; SI = TAB . 'CONTRAINTES' . 2 ;", "MO = MM ;")
    case.section(ALPHA * (left + slope * (OFFSET[0] - X0)), 0.0, -ALPHA * slope, 4.0)
    case.zero("SI", ("SMXX", "SMYY", "SMZZ", "SMXY"), 3 * YOUNG * ALPHA * right, "free expansion")
    return case


def cases():
    out = {}
    for kind in KINDS:
        k = kind.lower()
        out[f"expansion_{k}"] = heated(Case(kind), 20.0, 0.0, 0.0)
        out[f"clamped_{k}"] = clamped(kind)
        # Through the centroid, or an offset point with the moment of the force.
        out[f"axial_{k}"] = bending(Case(kind, CENTRED), fz=10.0)
    dx, dy = XC - OFFSET[0], YC - OFFSET[1]
    for kind in ("TRI6", "QUA8"):
        k = kind.lower()
        out[f"axial_offset_{k}"] = bending(Case(kind), 10.0, 10.0 * dy, -10.0 * dx)
        for name, pole in (("centred", CENTRED), ("offset", OFFSET)):
            out[f"bending_{name}_{k}"] = bending(Case(kind, pole), mx=2.0, my=-4.0)
            out[f"gradient_{name}_{k}"] = heated(Case(kind, pole), 5.0, 3.0, -2.0)
        out[f"combined_{k}"] = bending(Case(kind), 10.0, 2.0, -4.0, 3.0)
    # Without contraction, linear elements hold the exact bending too.
    out["bending_offset_qua4_nu0"] = bending(
        Case("QUA4", nu=0.0), 10.0, 2.0, -4.0, compliance=(1 / YOUNG, 0.0, 0.0, 0.0, 1 / YOUNG))
    only = (f"'YG1' {YOUNG} 'YG2' {YOUNG} 'YG3' {YOUNG}\n  'NU12' 0. 'NU23' 0. 'NU13' 0. 'G12' 100.\n"
            f"  'ALP1' 0. 'ALP2' 0. 'ALP3' {ALPHA}")
    out["gradient_axial_qua4"] = heated(
        Case("QUA4", words="'ELASTIQUE' 'ORTHOTROPE'", material=only), 5.0, 3.0, -2.0, (0.0, 0.0, ALPHA))
    out["orthotropic"] = orthotropic(False)
    out["orthotropic_turned"] = orthotropic(True)
    out["imposed_curvature"] = curvature()
    out["two_materials"] = two_materials()
    out["relation"] = relation()
    out["shared_point_on_mesh"] = shared_point()
    out["archive"] = archive()
    # Isotropic: s = 1 + 20 ep. Kinematic: the yield range [20 ep - 1, 20 ep + 1].
    out["pasapas_isotropic"] = plastic("ISOTROPE", [(0.5, 0.0), (2.0, 0.05), (0.0, 0.05), (3.0, 0.1)])
    out["pasapas_kinematic"] = plastic("CINEMATIQUE", [(0.5, 0.0), (2.0, 0.05), (0.0, 0.05), (-1.0, 0.0)])
    out["pasapas_thermal_yield"] = thermal_yield()
    out["pasapas_conduction"] = conducted()
    return out


def refusals():
    """Name: (lines after the section, category, operator, text)."""
    mode = "MODE"
    law = "MB = 'MODE' S 'MECANIQUE' 'ELASTIQUE' {} 'DPGE' PG ;"
    table = ["EV = 'EVOL' 'MANU' 'T' ('PROG' 0. 1.) 'F' ('PROG' 0. 1.) ;",
             "CH = 'CHAR' 'MECA' ('FORC' 'FZ' 1. PG) EV ;", "TAB = 'TABL' ;", "TAB . 'MODELE' = MO ;",
             "TAB . 'CARACTERISTIQUES' = MA ;", "TAB . 'BLOCAGES_MECANIQUES' = CL ;",
             "TAB . 'CHARGEMENT' = CH ;", "TAB . 'TEMPS_CALCULES' = 'PROG' 1. ;"]
    solved = "U = 'RESO' (('RIGI' MO MA) 'ET' CL) ('FORC' 'FZ' 1. PG) ;"
    off = "NON DISPONIBLE"
    return {
        "neg_dimension": (["'OPTI' 'DIME' 3 ;", "'OPTI' 'MODE' 'PLAN' 'GENE' ;"], "VALEUR", "OPTI", "dimension 3"),
        "neg_no_point": (["MB = 'MODE' S 'MECANIQUE' 'ELASTIQUE' ;"], "MODELE", mode, "point support"),
        "neg_point_type": (["MB = 'MODE' S 'MECANIQUE' 'DPGE' 3. ;"], "OPERANDE", mode, "POINT"),
        "neg_other_mode": (["'OPTI' 'MODE' 'PLAN' 'DEFO' ;", law.format("")], "MODELE", mode, "PLANDEFO"),
        "neg_thermal_point": (["MB = 'MODE' S 'THERMIQUE' 'DPGE' PG ;"], "MODELE", mode, "MECANIQUE"),
        "neg_bar": (["MB = 'MODE' D1 'MECANIQUE' 'BARR' 'DPGE' PG ;"], off, mode, "SEG"),
        "neg_beam": (["MB = 'MODE' D1 'MECANIQUE' 'POUT' 'DPGE' PG ;"], off, mode, "POUT"),
        "neg_shell": (["MB = 'MODE' D1 'MECANIQUE' 'COQ2' 'DPGE' PG ;"], off, mode, "COQ2"),
        "neg_porous": (["MB = 'MODE' S 'POREUX' ;"], off, mode, "POREUX"),
        "neg_viscoplastic": ([law.format("'VISCOPLASTIQUE' 'PARFAIT'")], off, mode, "VISCOPLASTIQUE"),
        "neg_creep": ([law.format("'FLUAGE' 'MAXWELL'")], off, mode, "FLUAGE"),
        "neg_damage": ([law.format("'ENDOMMAGEMENT' 'MAZARS'")], off, mode, "ENDOMMAGEMENT"),
        "neg_mass": (["MA = MA 'ET' ('MATE' MO 'RHO' 1.) ;", "MM = 'MASS' MO MA ;"], off, "MASS", "MASS"),
        "neg_damping": (["MA = MA 'ET' ('MATE' MO 'VISQ' 1.) ;", "MM = 'AMOR' MO MA ;"], off, "AMOR", "AMOR"),
        "neg_geometric": ([solved, "KG = 'KSIG' MO ('SIGM' MO MA U) ;"], off, "KSIG", "KSIG"),
        "neg_gradient": ([solved, "GR = 'GRAD' MO U ;"], off, "GRAD", "GRAD"),
        "neg_rotation_word": (["CR = 'BLOQ' 'ROTA' PG ;"], "OPERANDE", "BLOQ", "UZ, RX"),
        "neg_force_off_point": (["U = 'RESO' (('RIGI' MO MA) 'ET' CL)", "  ('FORC' 'FZ' 1. PA) ;"],
                                "OPERANDE", "RESO", "UZ"),
        "neg_no_section_motion": (["'OPTI' 'MODE' 'PLAN' 'DEFO' ;", "MD = 'MODE' S 'MECANIQUE' ;",
                                   "UD = 'RESO' (('RIGI' MD MA) 'ET' CL) ('FORC' 'FX' 1. PB) ;",
                                   "SI = 'SIGM' MO MA UD ;"], "OPERANDE", "SIGM", "UZ"),
        "neg_large": ([*table, "TAB . 'GRANDS_DEPLACEMENTS' = VRAI ;", "'PASAPAS' TAB ;"],
                      off, "PASA", "GRANDS_DEPLACEMENTS"),
        "neg_dynamic": ([*table, "MA = MA 'ET' ('MATE' MO 'RHO' 1.) ;", "TAB . 'CARACTERISTIQUES' = MA ;",
                         "TAB . 'DYNAMIQUE' = VRAI ;", "'PASAPAS' TAB ;"], off, "PASA", "MASS"),
    }


def wrapped(lines):
    """Lines of at most 72 columns, broken at blanks outside strings."""
    for line in "\n".join(lines).split("\n"):
        while len(line) > 72:
            at = max(i for i, c in enumerate(line[:72]) if c == " " and line[:i].count("'") % 2 == 0)
            yield line[:at]
            line = "  " + line[at + 1:]
        yield line


def build():
    files, rows = {}, []
    for name, case in cases().items():
        text = "\n".join([f"* gibiane-rust original case {name}. Coherent units.", *wrapped(case.lines),
                          "'MESS' 'GBM_END' ;", "'FIN' ;", ""])
        rows.append((name, text, {"references": case.refs}))
    for name, (lines, category, operator, contains) in refusals().items():
        text = "\n".join([f"* gibiane-rust original case {name}: a refusal.", *wrapped([*Case('QUA4').lines, *lines]),
                          "'MESS' 'GBM_END' ;", "'FIN' ;", ""])
        rows.append((name, text, {"expected_error": {"category": category, "operator": operator,
                                                     "contains": contains}}))
    table = []
    for name, text, expected in rows:
        assert all(len(line) <= 72 for line in text.splitlines()), (name, max(text.splitlines(), key=len))
        files[f"{name}.dgibi"] = text
        table.append({"id": name, "path": f"{name}.dgibi",
                      "sha256": hashlib.sha256(text.encode()).hexdigest(), **expected})
    manifest = {"schema_version": 1, "corpus_version": "plan-gene-1",
                "scope": "analytical checks only; no Cast3M comparison",
                "comparison_rule": "|engine - reference| <= atol",
                "tolerance_rationale": " ".join(__doc__.split("Tolerance, ")[1].split()),
                "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done", "cases": table}
    files["manifest.json"] = json.dumps(manifest, indent=1) + "\n"
    return files


if __name__ == "__main__":
    for path, text in build().items():
        (HERE / path).write_text(text)
