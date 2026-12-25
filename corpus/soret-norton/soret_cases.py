"""`SORET`: steady profiles by `COND + SORET` and `RESO`."""
import math

import closed_forms as cf
from common import Case, num

FICK = ("'DIFFUSION' 'FICK'", "'KD' {}", "CO", "QCO")
HEAT = ("'THERMIQUE' 'CONDUCTION'", "'K' {}", "T", "Q")


def line(length, cells, kind="SEG2"):
    return [f"'OPTI' 'DIME' 1 'ELEM' '{kind}' ;", "A = 'POIN' 0. ;", f"B = 'POIN' {num(length)} ;",
            f"V = 'DROI' {cells} A B ;", "X = 'COOR' 1 V ;", "LEFT = A ; RIGHT = B ;"]


def rectangle(kind, length, height, nx, ny, mode="'PLAN' 'DEFO'", x0=0.0):
    return [f"'OPTI' 'DIME' 2 'ELEM' '{kind}' 'MODE' {mode} ;",
            f"A = {num(x0)} 0. ; B = {num(x0 + length)} 0. ;",
            f"V = ('DROI' {nx} A B) 'TRAN' {ny} (0. {num(height)}) ;", "X = 'COOR' 1 V ; Y = 'COOR' 2 V ;",
            f"LEFT = 'POIN' V 'DROI' A ({num(x0)} {num(height)}) 1.E-6 ;",
            f"RIGHT = 'POIN' V 'DROI' B ({num(x0 + length)} {num(height)}) 1.E-6 ;"]


def box(kind, cells=2):
    """Unit cube; six tetrahedra to a cube for TET4, all alike."""
    base = kind if kind in ("CU20", "TE10") else "QUA4"
    out = [f"'OPTI' 'DIME' 3 'ELEM' '{base}' ;", "A = 0. 0. 0. ; B = 1. 0. 0. ;",
           f"V = (('DROI' {cells} A B) 'TRAN' {cells} (0. 1. 0.)) 'VOLU' {cells} 'TRAN' (0. 0. 1.) ;"]
    if kind == "TET4":
        assert cells == 2
        corner = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
        ring, parts = [2, 3, 4, 8, 5, 6], []
        for i in range(8):
            shift = (i % 2, i // 2 % 2, i // 4)
            for n, c in enumerate(corner, 1):
                at = " ".join(num(0.5 * (a + b)) for a, b in zip(shift, c))
                out.append(f"Q{n} = 'POIN' V 'PROC' ({at}) ;")
            for k in range(6):
                out.append(f"W{i}{k} = 'MANU' 'TET4' Q1 Q{ring[k]} Q{ring[(k + 1) % 6]} Q7 ;")
                parts.append(f"W{i}{k}")
        out.append(f"V = {parts[0]} ;")
        out += [f"V = V 'ET' {name} ;" for name in parts[1:]]
    return out + ["X = 'COOR' 1 V ; Y = 'COOR' 2 V ; Z = 'COOR' 3 V ;",
                  "LEFT = 'POIN' V 'PLAN' A (0. 1. 0.) (0. 0. 1.) 1.E-6 ;",
                  "RIGHT = 'POIN' V 'PLAN' B (1. 1. 0.) (1. 0. 1.) 1.E-6 ;"]


def driven(head, potential, factor, d=0.7, law=FICK, material=None, words=""):
    """The matrices of a model, `KT` holding `COND + SORET`."""
    model, name, primal, dual = law
    c = Case(*head, f"MO = 'MODE' V {model}{words} ;", f"MA = 'MATE' MO {material or name.format(num(d))} ;",
             f"H = 'NOMC' 'H' ({potential}) ;", f"KC = 'MANU' 'CHML' MO 'K' {num(factor)} ;",
             "S = 'SORET' MO MA KC H ;", "KT = ('COND' MO MA) 'ET' S ;")
    c.primal, c.dual = primal, dual
    return c


def held(c, value=5.0, where="LEFT", solver="'RESO'"):
    """The unknown imposed on one side, nothing through the others."""
    return c.add(f"CL = 'BLOQ' '{c.primal}' {where} ;", f"C = {solver} (KT 'ET' CL) ('DEPI' CL {num(value)}) ;")


def both(c, c1, c2, solver="'RESO'"):
    return c.add(f"C1 = 'BLOQ' '{c.primal}' LEFT ; C2 = 'BLOQ' '{c.primal}' RIGHT ;",
                 f"C = {solver} (KT 'ET' C1 'ET' C2) (('DEPI' C1 {num(c1)}) 'ET' ('DEPI' C2 {num(c2)})) ;")


def field(c, name, exact, scale, formula, tol=1e-9, where=None):
    values = f"('REDU' C {where})" if where else "C"
    exact = f"('REDU' ({exact}) {where})" if where else f"({exact})"
    return c.out(name, f"'MAXI' ('ABS' (('EXCO' {values} '{c.primal}') - {exact}))", 0.0,
                 f"largest nodal difference with {formula}", scale, unit(c), tol)


def unit(c):
    return "K" if c.primal == "T" else "mol/m3"


def total(c, name, blocked, value, formula, scale, tol=1e-9):
    return c.out(name, f"'MAXI' ('RESU' ('EXCO' ('REAC' {blocked} C) '{c.dual}'))", value, formula, scale,
                 "W" if c.primal == "T" else "mol/s", tol)


def tolerance(z, quadratic):
    """Bound asked of the method, for `z = K |grad H| h`."""
    return z**3 / 10 if quadratic else z * z / 4


# --- one dimension -----------------------------------------------------------

def still(peclet, cells=10, law=FICK, d=0.7, length=1.0, solver="'RESO'"):
    """No flux: `J = 0` everywhere, `C` is geometric. `peclet` is that of a cell, `K H' h / 2`."""
    z, h, factor = 2 * peclet, length / cells, 2.0
    slope = z / h / factor
    c = held(driven(line(length, cells), f"{num(slope)} * X", factor, d, law), solver=solver)
    ratio = cf.cell_ratio(z)
    peak = 5 * max(1.0, abs(ratio) ** cells)
    for i in (1, cells // 2, cells):
        c.out(f"c{i}", f"'EXTR' C '{c.primal}' ('POIN' V 'PROC' ('POIN' {num(h * i)}))", 5 * ratio**i,
              "c0 ((1 - q)/(1 + q))^i, q = K H' h/2", 5.0, unit(c))
    if ratio > 0:
        field(c, "error", f"5. * ({num(ratio)} ** (X / {num(h)}))", peak, "the discrete profile")
    return total(c, "enters", "CL", 0.0, "no flux", d * abs(z) / h * peak)


def renamed():
    c = driven(line(1.0, 8), "2. * X", 1.5, words=" 'INCO' 'NA' 'JNA'")
    c.primal, c.dual = "NA", "JNA"
    held(c)
    return field(c, "error", f"5. * ({num(cf.cell_ratio(3 / 8))} ** (8. * X))", 5.0, "the discrete profile")


def through(peclet, cells=20, law=FICK, d=0.7, solver="'RESO'"):
    """Both ends held: the discrete profile is `a + b r^i`, and the flux `-D K H' a`."""
    z, c1, c2 = 2 * peclet, 1.0, 4.0
    kappa, ratio = z * cells, cf.cell_ratio(z)
    c = both(driven(line(1.0, cells), f"{num(kappa / 2)} * X", 2.0, d, law), c1, c2, solver)
    a, b = cf.between(c1, c2, ratio**cells)
    field(c, "error", f"{num(a)} + ({num(b)} * ({num(ratio)} ** ({num(cells)} * X)))", max(abs(a), abs(b)),
          "a + b r^i, r = (1 - q)/(1 + q)")
    flow = -d * kappa * a
    scale = d * kappa * max(abs(a), abs(b))
    total(c, "enters", "C1", flow, "-D K H' a", scale)
    return total(c, "leaves", "C2", -flow, "D K H' a", scale)


def exponential(span, cells, law=FICK):
    """`exp(-Pe x)` itself, on quadratic elements."""
    z = span / cells
    c = held(driven(line(1.0, cells, "SEG3"), f"{num(span)} * X", 1.0, law=law))
    field(c, "error", f"5. * ('EXP' ({num(-span)} * X))", 5.0, "c0 exp(-K H' x)", tolerance(z, True))
    c.out("end", f"'EXTR' C '{c.primal}' B", 5 * cf.cell_ratio(z, True) ** cells,
          "c0 r^n, r the Pade approximant (2, 2) of exp(-K H' h)", 5.0, unit(c))
    return total(c, "enters", "CL", 0.0, "no flux", 0.7 * span * 5)


def order_1d():
    c = Case()
    for i, n in enumerate((20, 40)):
        c.add(*held(driven(line(1.0, n), "3. * X", 1.0)).lines,
              f"D{i} = 'MAXI' ('ABS' (('EXCO' C 'CO') - (5. * ('EXP' (-3. * X))))) ;")
    return c.out("order", "('LOG' (D0 / D1)) / ('LOG' 2.)", 2.0, "error in h^2", 1.0, "1", tol=0.025)


def pushed():
    """A flux entering at `B`: `C = a + b r^i`, `D K H' a` being that flux."""
    cells, kappa, d, q = 10, 4.0, 0.7, 0.9
    c = driven(line(1.0, cells), "2. * X", 2.0, d)
    c.add("CL = 'BLOQ' 'CO' A ;", f"C = 'RESO' (KT 'ET' CL) (('DEPI' CL 5.) 'ET' ('FORC' 'QCO' {num(q)} B)) ;")
    a = q / (d * kappa)
    ratio = cf.cell_ratio(kappa / cells)
    field(c, "error", f"{num(a)} + ({num(5 - a)} * ({num(ratio)} ** (10. * X)))", 5.0, "a + b r^i, a = q/(D K H')")
    return total(c, "leaves", "CL", -q, "-q", q)


def layers(both_ends):
    """Two layers, each with its `D` and its `K`: without flux only `K` counts."""
    k, d, slope, h = (1.0, 3.0), (0.5, 50.0), 2.0, 0.125
    c = Case(*line(1.0, 8), "P1 = 'POIN' V 'PROC' ('POIN' 0.5) ;", "V1 = 'DROI' 4 A P1 ; V2 = 'DROI' 4 P1 B ;",
             "'ELIM' 1.E-6 (V1 'ET' V2) V ;",
             "M1 = 'MODE' V1 'DIFFUSION' ; M2 = 'MODE' V2 'DIFFUSION' ; MO = M1 'ET' M2 ;",
             f"MA = ('MATE' M1 'KD' {num(d[0])}) 'ET' ('MATE' M2 'KD' {num(d[1])}) ;",
             f"KC = ('MANU' 'CHML' M1 'K' {num(k[0])}) 'ET' ('MANU' 'CHML' M2 'K' {num(k[1])}) ;",
             f"H = 'NOMC' 'H' ({num(slope)} * X) ;", "KT = ('COND' MO MA) 'ET' ('SORET' MO MA KC H) ;")
    c.primal, c.dual = "CO", "QCO"
    first, second = (cf.cell_ratio(x * slope * h) ** 4 for x in k)
    if not both_ends:
        held(c)
        c.out("interface", "'EXTR' C 'CO' P1", 5 * first, "c0 r1^4", 5.0, "mol/m3")
        c.out("end", "'EXTR' C 'CO' B", 5 * first * second, "c0 r1^4 r2^4", 5.0, "mol/m3")
        return total(c, "enters", "CL", 0.0, "no flux", d[1] * k[1] * slope * 5)
    c1, c2 = 1.0, 4.0
    both(c, c1, c2)
    # Of the flux J: a = -J/(D K H') in each layer, C continuous at P1.
    shares = [-1 / (x * y * slope) for x, y in zip(k, d)]
    # c1 -> P1: (c1 - a1) r1 + a1; P1 -> c2 likewise.
    gain = second * shares[0] * (1 - first) + shares[1] * (1 - second)
    flow = (c2 - c1 * first * second) / gain
    c.out("interface", "'EXTR' C 'CO' P1", c1 * first + flow * shares[0] * (1 - first), "a1 + b1 r1^4", 4.0, "mol/m3")
    total(c, "enters", "C1", flow, "the same flux through both layers", flow)
    return total(c, "leaves", "C2", -flow, "the same flux through both layers", flow)


def nothing(which):
    """A null `K`, or a uniform `H`: `COND` alone."""
    c = both(driven(line(1.0, 7), "3. * X" if which == "factor" else "X * 0. + 9.", 0.0 if which == "factor" else 2.0), 1.0, 4.0)
    field(c, "error", "1. + (3. * X)", 4.0, "c1 + (c2 - c1) x")
    return total(c, "enters", "C1", -2.1, "D (c1 - c2)", 2.1)


def scaled(d):
    """The concentration does not depend on `D`, however small or large."""
    return still(0.3, d=d)


def migration():
    """An ion of charge 1 at 300 K in a field: `K = F / (R T)`, 0.1 V across 100 nm."""
    factor, length, volts, cells = 96485.33212 / (8.314462618 * 300.0), 1e-7, 0.1, 40
    c = held(driven(line(length, cells), f"{num(volts / length)} * X", factor, 1e-14), 100.0)
    c.out("end", "'EXTR' C 'CO' B", 100 * cf.cell_ratio(factor * volts / cells) ** cells,
          "c0 r^n, near c0 exp(-F V/(R T))", 100.0 * math.exp(-factor * volts), "mol/m3")
    return total(c, "enters", "CL", 0.0, "no flux", 1e-14 * factor * volts / length * 100)


def reciprocity(peclet):
    """The unknown at `Q` for a source at `P`, over that at `P` for the same at `Q`:
    1 for a symmetric matrix, `r^(j - i)` for this one."""
    ratio = cf.cell_ratio(2 * peclet)
    c = driven(line(1.0, 10), f"{num(20 * peclet)} * X", 1.0)
    c.add("CL = 'BLOQ' 'CO' A ;", "P = 'POIN' V 'PROC' ('POIN' 0.2) ; Q = 'POIN' V 'PROC' ('POIN' 0.7) ;",
          "CP = 'RESO' (KT 'ET' CL) ('FORC' 'QCO' 1. P) ;", "CQ = 'RESO' (KT 'ET' CL) ('FORC' 'QCO' 1. Q) ;")
    return c.out("ratio", "('EXTR' CP 'CO' Q) / ('EXTR' CQ 'CO' P)", ratio**5,
                 "((1 - q)/(1 + q))^(j - i): the matrix is not symmetric" if peclet else "1: symmetric without K", 1.0, "1")


def archive():
    c = driven(line(1.0, 8), "2. * X", 1.5)
    c.add("CL = 'BLOQ' 'CO' A ; F = 'DEPI' CL 5. ;", "'OPTI' 'SAUV' 'soret.sauv' ; 'SAUV' V MO MA KC H S KT CL F B ;",
          *(f"{n} = 0 ;" for n in "V MO MA KC H S KT CL F B".split()), "'OPTI' 'REST' 'soret.sauv' ; 'REST' ;")
    end = 5 * cf.cell_ratio(3 / 8) ** 8
    c.out("matrix_read", "'EXTR' ('RESO' (KT 'ET' CL) F) 'CO' B", end, "c0 r^8, from the archived matrix", 5.0, "mol/m3")
    return c.out("matrix_again", "'EXTR' ('RESO' (('COND' MO MA) 'ET' ('SORET' MO MA KC H) 'ET' CL) F) 'CO' B", end,
                 "c0 r^8, from the archived operands", 5.0, "mol/m3")


# --- two and three dimensions ------------------------------------------------

ORTHO = {"FICK": ("'DIFFUSION' 'FICK' 'ORTHOTROPE'", "", "CO", "QCO"),
         "HEAT": ("'THERMIQUE' 'CONDUCTION' 'ORTHOTROPE'", "", "T", "Q")}


def product(which, space):
    """A potential linear in each coordinate, axes of orthotropy along the mesh:
    the product of the profiles along each axis is exact in the discrete equations."""
    letters, cells = "XYZ"[:space], (4, 3, 2)[:space] if space == 2 else (3, 3, 3)
    sizes, slopes = ((2.0, 1.0), (0.8, -1.5)) if space == 2 else ((1.0,) * 3, (0.8, -1.5, 0.5))
    head = rectangle("QUA4", *sizes, *cells) if space == 2 else box("CUB8", 3)
    name = "KD" if which == "FICK" else "K"
    material = " ".join(f"'{name}{i + 1}' {v}" for i, v in enumerate(("0.7", "0.02", "5.")[:space]))
    factor = 1.2
    c = driven(head, " + ".join(f"({num(s)} * {x})" for s, x in zip(slopes, letters)), factor, law=ORTHO[which],
               material=material)
    held(c, where="A")
    parts = []
    for x, s, size, n in zip(letters, slopes, sizes, cells):
        parts.append(f"({num(cf.cell_ratio(factor * s * size / n))} ** ({num(n / size)} * {x}))")
    peak = 5 * math.exp(factor * 1.5)
    field(c, "error", f"5. * {' * '.join(parts)}", peak, "the product of the discrete profiles of each axis", tol=1e-9)
    return total(c, "enters", "CL", 0.0, "no flux", 5 * factor * peak)


def flux_across(kind, law=FICK):
    """Both faces held, insulated flanks: that of one dimension, times the section."""
    solid = kind in ("CUB8", "CU20")
    quadratic = kind in ("QUA8", "CU20")
    cells, length, height = (2, 1.0, 1.0) if solid else (6, 2.0, 0.5)
    head = box(kind, 2) if solid else rectangle(kind, length, height, cells, 2)
    d, kappa, c1, c2 = 0.7, 1.5, 1.0, 4.0
    c = both(driven(head, "0.75 * X", 2.0, d, law), c1, c2)
    decay = cf.cell_ratio(kappa * length / cells, quadratic) ** cells
    a, b = cf.between(c1, c2, decay)
    flow, section = -d * kappa * a, height
    scale = d * kappa * max(abs(a), abs(b))
    total(c, "enters", "C1", flow * section, "-D K H' a S", scale)
    total(c, "leaves", "C2", -flow * section, "D K H' a S", scale)
    middle = "(0.5 0. 0.)" if solid else "(1. 0.)"
    return c.out("middle", f"'EXTR' C '{c.primal}' ('POIN' V 'PROC' {middle})", a + b * math.sqrt(decay),
                 "a + b r^(n/2)", max(abs(a), abs(b)), unit(c))


def smooth(kind):
    """`exp(-K (H - H0))` in elements whose equations it does not solve exactly."""
    solid, quadratic = kind in ("TET4", "TE10"), kind in ("TRI6", "TE10")
    h, slopes = (0.5, (0.12, -0.08, 0.1)) if solid else (0.1, (0.6, -0.9))
    head = box(kind) if solid else rectangle(kind, 1.0, 1.0, 10, 10)
    c = held(driven(head, " + ".join(f"({num(s)} * {x})" for s, x in zip(slopes, "XYZ")), 2.0), where="A")
    peak = 5 * math.exp(2 * sum(max(-s, 0) for s in slopes))
    exact = " + ".join(f"({num(-2 * s)} * {x})" for s, x in zip(slopes, "XYZ"))
    field(c, "error", f"5. * ('EXP' ({exact}))", peak, "c0 exp(-K H)", tolerance(2 * math.hypot(*slopes) * h, quadratic))
    return total(c, "enters", "CL", 0.0, "no flux", 5 * peak)


def curved(kind):
    """`H = x + xy - y^2/2`, axes turned by 30 degrees: no flux whatever the tensor.
    The order is that of the mean square: the largest error, at a free corner, only
    falls like `h^2 ln h`."""
    axes = f"'DIRECTION' ({num(math.cos(math.pi / 6))} {num(0.5)}) 'KD1' 5. 'KD2' 0.5"
    exact = "5. * ('EXP' (-1. * (X + (X * Y) - (0.5 * Y * Y))))"

    def one(n):
        """The exact values along one side. Held at one corner only, its unknown would
        set the level of the whole field, and a corner has an order of its own."""
        c = driven(rectangle(kind, 1.0, 1.0, n, n), "X + (X * Y) - (0.5 * Y * Y)", 1.0, law=ORTHO["FICK"], material=axes)
        return c.add(f"EX = 'NOMC' 'CO' ({exact}) 'NATU' 'DIFFUS' ;", "CL = 'BLOQ' 'CO' LEFT ;",
                     "C = 'RESO' (KT 'ET' CL) ('DEPI' CL ('REDU' EX LEFT)) ;")
    peak = 5 * math.exp(0.5)
    if kind == "QUA8":
        c = one(10)
        return field(c, "error", exact, peak, "c0 exp(-K H)", tolerance(math.hypot(2, 1) / 10, True))
    c = Case()
    for i, n in enumerate((32, 64)):
        c.add(*one(n).lines, f"D{i} = ('MAXI' ('RESU' ((('EXCO' C 'CO') - ({exact})) ** 2))) / {num(n * n)} ;")
    return c.out("order", "('LOG' (D0 / D1)) / (2. * ('LOG' 2.))", 2.0, "mean square error in h^2", 1.0, "1", tol=0.05)


# --- around an axis ----------------------------------------------------------

def ring(direction, law=FICK):
    """No flux, along the radius or along the axis."""
    r1, width, height, cells, kappa = 1.0, 1.0, 0.5, 5, 3.0
    head = rectangle("QUA4", width, height, cells, 4, "'AXIS'", r1)
    letter = "X" if direction == "radius" else "Y"
    c = driven(head, f"1.5 * {letter}", 2.0, law=law)
    if direction == "axis":
        held(c, where="('POIN' V 'DROI' A B 1.E-6)")
        field(c, "error", f"5. * ({num(cf.cell_ratio(kappa * height / 4))} ** (8. * Y))", 5.0, "the discrete profile")
    else:
        held(c)
        h, value = width / cells, 5.0
        for i in range(cells):
            value *= cf.ring_ratio(kappa * h, r1 + (i + 0.5) * h, h)
            c.out(f"c{i + 1}", f"'EXTR' C '{c.primal}' ('POIN' V 'PROC' ({num(r1 + (i + 1) * h)} 0.))", value,
                  "the integral of (C' + K H' C) r is null over each cell", 5.0, unit(c))
    return total(c, "enters", "CL", 0.0, "no flux", 0.7 * kappa * 5 * 2 * math.pi)


def ring_flux():
    """`H = ln r`: `C = a + b r^-K`, and `-D K a` times `2 pi` times the height goes through."""
    d, factor, c1, c2, height = 0.7, 1.5, 1.0, 4.0, 0.5
    a, b = cf.between(c1, c2, 2.0**-factor)
    exact = f"{num(a)} + ({num(b)} * (X ** {num(-factor)}))"
    scale = max(abs(a), abs(b))
    flow = -d * factor * a * 2 * math.pi * height
    c = both(driven(rectangle("QUA8", 1.0, height, 20, 1, "'AXIS'", 1.0), "'LOG' X", factor, d), c1, c2)
    tol = 1e-5
    field(c, "error", exact, scale, "a + b r^-K", tol)
    total(c, "enters", "C1", flow, "-2 pi h D K a", flow, tol)
    total(c, "leaves", "C2", -flow, "2 pi h D K a", flow, tol)
    c.out("balance", "V_enters + V_leaves", 0.0, "what enters leaves", flow, "mol/s")
    for i, n in enumerate((10, 20)):
        c.add(*both(driven(rectangle("QUA4", 1.0, height, n, 1, "'AXIS'", 1.0), "'LOG' X", factor, d), c1, c2).lines,
              f"D{i} = 'MAXI' ('ABS' (('EXCO' C 'CO') - ({exact}))) ;")
    return c.out("order", "('LOG' (D0 / D1)) / ('LOG' 2.)", 2.0, "error in h^2", 1.0, "1", tol=0.05)


def balance(kind):
    """A flux, a source, a potential that is not linear: the reaction is what comes in."""
    c = driven(rectangle(kind, 2.0, 1.0, 5, 3), "(X * X) - (3. * X * Y)", 0.4)
    c.add("CL = 'BLOQ' 'CO' LEFT ;", "FACE = ('CONT' V) 'ELEM' 'APPUYE' 'STRICTEMENT' RIGHT ;",
          "F = ('FLUX' MO 0.3 FACE) 'ET' ('SOUR' MO 1.5 V) ;", "C = 'RESO' (KT 'ET' CL) (('DEPI' CL 2.) 'ET' F) ;")
    return total(c, "leaves", "CL", -3.3, "-(q h + s S)", 3.3)


# --- lists -------------------------------------------------------------------

def cases():
    for name, q in (("tiny", 1e-6), ("low", 0.01), ("half", 0.5), ("high", 0.95), ("reverse", -0.5), ("above_two", 3.0)):
        yield f"so_still_{name}", still(q)
    yield "so_still_thermal", still(0.2, law=HEAT)
    yield "so_still_iter", still(0.2, solver="'RESO' 'ITER'")
    yield "so_still_kres", still(0.2, solver="'KRES'")
    yield "so_still_d_small", scaled(1e-30)
    yield "so_still_d_large", scaled(1e30)
    yield "so_still_inco", renamed()
    yield "so_still_layers", layers(False)
    for name, q in (("low", 0.01), ("half", 0.5), ("reverse", -0.2)):
        yield f"so_flux_{name}", through(q)
    yield "so_flux_thermal", through(0.1, law=HEAT)
    yield "so_flux_iter", through(0.1, solver="'RESO' 'ITER'")
    yield "so_flux_layers", layers(True)
    yield "so_flux_given", pushed()
    for span, cells in ((0.1, 2), (1, 10), (10, 100), (50, 500)):
        yield f"so_exponential_{str(span).replace('.', '')}", exponential(span, cells)
    yield "so_exponential_thermal", exponential(3, 30, HEAT)
    yield "so_order_1d", order_1d()
    yield "so_zero_factor", nothing("factor")
    yield "so_zero_gradient", nothing("gradient")
    yield "so_migration", migration()
    yield "so_unsymmetric", reciprocity(0.3)
    yield "so_symmetric_without_k", reciprocity(0.0)
    yield "so_archive", archive()
    for which in ORTHO:
        for space in (2, 3):
            yield f"so_ortho_{space}d_{which.lower()}", product(which, space)
    for kind in ("QUA4", "QUA8", "CUB8", "CU20"):
        yield f"so_flux_{kind.lower()}", flux_across(kind)
    yield "so_flux_cub8_thermal", flux_across("CUB8", HEAT)
    for kind in ("TRI3", "TRI6", "TET4", "TE10"):
        yield f"so_smooth_{kind.lower()}", smooth(kind)
    for kind in ("QUA4", "QUA8"):
        yield f"so_turned_{kind.lower()}", curved(kind)
    yield "so_axis_radius", ring("radius")
    yield "so_axis_radius_thermal", ring("radius", HEAT)
    yield "so_axis_axis", ring("axis")
    yield "so_axis_flux", ring_flux()
    for kind in ("QUA4", "TRI3"):
        yield f"so_balance_{kind.lower()}", balance(kind)


def negatives():
    head = driven(line(1.0, 4), "3. * X", 2.0, material="'KD' 0.7 'CDIF' 1.").lines
    heat = driven(line(1.0, 4), "3. * X", 2.0, law=HEAT, material="'K' 0.7 'C' 1. 'RHO' 1.").lines
    operand, model, value = ("invalid_operand", "OPERANDE"), ("contradiction", "MODELE"), ("invalid_parameter", "VALEUR")
    unsupported = ("unsupported", "NON DISPONIBLE")
    for name, lines, (category, kind), *words in (
            ("no_factor", ["S = 'SORET' MO MA H ;"], operand, "SORET", "deux MCHAML"),
            ("three_fields", ["S = 'SORET' MO MA KC KC H ;"], operand, "SORET", "deux MCHAML"),
            ("no_potential", ["S = 'SORET' MO MA KC ;"], operand, "SORE", "CHPOINT"),
            ("no_model", ["S = 'SORET' MA KC H ;"], operand, "SORE", "MMODEL"),
            ("two_factors", ["S = 'SORET' MO MA (KC 'ET' ('MANU' 'CHML' MO 'L' 1.)) H ;"], operand, "une seule composante"),
            ("potential_partial", ["S = 'SORET' MO MA KC ('REDU' H A) ;"], operand, "SORE"),
            ("factor_elsewhere", ["W = 'DROI' 2 B ('POIN' 2.) ;",
                                  "S = 'SORET' MO MA ('MANU' 'CHML' ('MODE' W 'DIFFUSION') 'K' 1.) H ;"], model, "multiplicateur K"),
            ("material_missing", ["S = 'SORET' MO KC KC H ;"], ("missing_parameter", "MODELE"), "KD"),
            ("mechanical", ["M2 = 'MODE' V 'MECANIQUE' 'BARR' ;", "S = 'SORET' M2 MA KC H ;"], model, "THERMIQUE CONDUCTION"),
            ("overflow", ["S = 'SORET' MO MA ('MANU' 'CHML' MO 'K' 1.E200) (1.E200 * H) ;"], value, "SORET"),
            ("unheld", ["C = 'RESO' KT ('FORC' 'QCO' 1. B) ;"], ("singular_system", "MATRICE SINGULIERE"), "RESO"),
            ("unilateral", ["CL = 'BLOQ' 'MAXI' 'CO' A ;", "C = 'RESO' (KT 'ET' CL) ('DEPI' CL 1.) ;"], unsupported, "non symetrique"),
            ("conjugate_gradient", ["CL = 'BLOQ' 'CO' A ;", "C = 'KRES' (KT 'ET' CL) ('DEPI' CL 1.) 'CG' ;"], unsupported, "gradient conjugue"),
            ("in_mode", ["M2 = 'MODE' V 'DIFFUSION' 'SORET' ;"], unsupported, "SORET"),
    ):
        yield f"neg_soret_{name}", Case(*head, *lines), category, [kind, *words]
    yield ("neg_soret_phase", Case(*heat, "M2 = 'MODE' V 'THERMIQUE' 'PHASE' ;", "S = 'SORET' M2 ('MATE' M2 'K' 1.) KC H ;"),
           "unsupported", ["NON DISPONIBLE", "THERMIQUE PHASE"])
    yield ("neg_soret_modes", Case(*heat, "B1 = 'VIBR' 'PROC' ('PROG' 1.) KT ('CAPA' MO MA) ;"),
           "unsupported", ["NON DISPONIBLE", "non symetrique"])
    yield ("neg_soret_inertia", Case(*heat, "N = 'DIAGNEG' KT ;"), "contradiction", ["MODELE", "non symetrique"])
