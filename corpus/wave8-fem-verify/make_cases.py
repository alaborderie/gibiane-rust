#!/usr/bin/env python3
"""Writes the wave8 `.dgibi` cases and `manifest.json`.

Every reference is a closed form computed here, never an engine result.
Usage: corpus/wave8-fem-verify/make_cases.py
"""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
PI = math.pi

E, NU = 2.0e11, 0.3
CASES = []


def metric(value, units, rtol=0.0, atol=0.0, formula=""):
    return {"value": value, "units": units, "rtol": rtol, "atol": atol, "formula": formula}


def out(*names):
    return [f"MESS 'GBM' '{n}' '=' {n} ;" for n in names]


def case(name, item, lines, metrics=None, error=None, ratios=None):
    if metrics:
        lines, metrics = gaps(lines, metrics)
    text = "\n".join([f"* wave8 {name}: original, clean-room.", "OPTI ECHO 0 ;", *lines, "FIN ;", ""])
    (HERE / f"{name}.dgibi").write_text(text)
    entry = {"name": name, "item": item, "file": f"{name}.dgibi",
             "input_sha256": hashlib.sha256(text.encode()).hexdigest()}
    if error:
        entry["expected_error"] = error
    else:
        entry["metrics"] = metrics
        if ratios:
            entry["ratios"] = ratios
    CASES.append(entry)


def gaps(lines, metrics):
    """`MESS` prints six digits: a check tighter than that prints `got - ref`."""
    lines, checked = list(lines), {}
    for name, m in metrics.items():
        if 0 < m["rtol"] < 1e-5:
            lines += [f"G{name} = {name} '-' ({num(m['value'])}) ;", *out(f"G{name}")]
            checked[f"G{name}"] = metric(0.0, m["units"], atol=m["rtol"] * abs(m["value"]),
                                         formula=f"{name} - {m['value']:.16E}; {m['formula']}")
        else:
            checked[name] = m
    return lines, checked


def flexural(h, nu=NU, young=E):
    return young * h**3 / (12.0 * (1.0 - nu**2))


# ---------------------------------------------------------------- COQ2
def coq2_strip(mode, n, h, length, a="0. 0."):
    return [f"OPTI DIME 2 ELEM SEG2 MODE PLAN {mode} ;", f"A = {a} ; B = {length} 0. ; L = DROI {n} A B ;",
            "MO = MODE L MECANIQUE ELASTIQUE COQ2 ;", f"MA = MATE MO YOUN {E} NU {NU} EPAI {h} ;"]


def coq2():
    h, length, m, p = 0.02, 1.0, 5.0, 2.0
    for mode, d, tag in (("DEFO", flexural(h), "cyl"), ("CONT", E * h**3 / 12.0, "beam")):
        case(f"coq2_moment_{tag}", "COQ2", coq2_strip(mode, 4, h, length) + [
            "K = (RIGI MO MA) ET (BLOQ UX UY RZ A) ;", f"U = RESO K (MOME MZ {m} B) ;",
            "W = EXTR U UY B ; T = EXTR U RZ B ;", *out("W", "T")],
            {"W": metric(m * length**2 / (2 * d), "m", rtol=1e-9, formula="M L^2/(2D)"),
             "T": metric(m * length / d, "rad", rtol=1e-9, formula="M L/D")})
    # Thin limit: no locking. Thick: the element has no transverse shear.
    for tag, h in (("thin", 1e-4), ("thick", 0.2)):
        d = E * h**3 / 12.0
        case(f"coq2_tip_{tag}", "COQ2", coq2_strip("CONT", 8, h, 1.0) + [
            "K = (RIGI MO MA) ET (BLOQ UX UY RZ A) ;", f"U = RESO K (FORC FY {p} B) ;",
            "W = EXTR U UY B ;", *out("W")],
            {"W": metric(p / (3 * d), "m", rtol=1e-9,
                         formula="Euler-Bernoulli P L^3/(3EI), also at L/h = 5: no shear strain")})
    # Cylinder under pressure, free to shorten.
    r, length, h, pres = 2.0, 1.5, 0.01, 1.0e5
    case("coq2_cylinder_pressure", "COQ2", [
        "OPTI DIME 2 ELEM SEG2 MODE AXIS ;", f"A = {r} 0. ; B = {r} {length} ; L = DROI 10 A B ;",
        "MO = MODE L MECANIQUE ELASTIQUE COQ2 ;", f"MA = MATE MO YOUN {E} NU {NU} EPAI {h} ;",
        "K = (RIGI MO MA) ET (BLOQ UZ A) ;", f"U = RESO K (PRES COQU MO {pres} (1. 0.)) ;",
        "UR = EXTR U UR B ; UZ = EXTR U UZ B ;", *out("UR", "UZ")],
        {"UR": metric(pres * r**2 / (E * h), "m", rtol=1e-9, formula="p R^2/(E h)"),
         "UZ": metric(-NU * pres * r * length / (E * h), "m", rtol=1e-9, formula="-nu p R L/(E h)")})
    # Circular plates.
    h, radius, q = 0.01, 1.0, 1000.0
    d = flexural(h)
    for tag, held, factor in (("clamped", " ET (BLOQ RT P)", 1.0), ("supported", "", (5 + NU) / (1 + NU))):
        case(f"coq2_circular_{tag}", "COQ2", [
            "OPTI DIME 2 ELEM SEG2 MODE AXIS ;", f"O = 0. 0. ; P = {radius} 0. ; L = DROI 40 O P ;",
            "MO = MODE L MECANIQUE ELASTIQUE COQ2 ;", f"MA = MATE MO YOUN {E} NU {NU} EPAI {h} ;",
            f"K = (RIGI MO MA) ET (BLOQ UR RT O) ET (BLOQ UR UZ P){held} ;",
            f"U = RESO K (PRES COQU MO {q} (0. 1.)) ;", "W = EXTR U UZ O ;", *out("W")],
            {"W": metric(factor * q * radius**4 / (64 * d), "m", rtol=1e-3,
                         formula="clamped q R^4/(64D); supported times (5+nu)/(1+nu)")})
    # Columns: a strip of unit width.
    h, length = 0.02, 2.0
    ei = E * h**3 / 12.0
    for tag, held, coef in (
            ("cantilever", "(BLOQ UX UY RZ A)", PI**2 / 4),
            ("pinned", "(BLOQ UX UY A) ET (BLOQ UY B)", PI**2)):
        pre = "(BLOQ UX UY RZ A)" if tag == "cantilever" else "(BLOQ UX UY A) ET (BLOQ UY B)"
        case(f"ksig_coq2_column_{tag}", "KSIG", coq2_strip("CONT", 40, h, length) + [
            "K = RIGI MO MA ;", f"U = RESO (K ET {pre}) (FORC FX -1. B) ;",
            "KS = KSIG MO (SIGM MO MA U) MA ;",
            f"T = VIBR 'PROCHE' 1. (K ET {held} ET (BLOQ UX L)) (KS * -1.) ;",
            f"F = T.MODES.1.FREQUENCE ; PC = (2. * {PI} * F) ** 2 ;", *out("PC")],
            {"PC": metric(coef * ei / length**2, "N/m", rtol=2e-3, formula="Euler")})
    # Axisymmetric buckling of a cylinder, simply supported ends.
    r, length, h = 1.0, 0.4, 0.01
    d = flexural(h)
    critical = min(d * (m * PI / length)**2 + E * h / (r**2 * (m * PI / length)**2) for m in range(1, 60))
    case("ksig_coq2_cylinder", "KSIG", [
        "OPTI DIME 2 ELEM SEG2 MODE AXIS ;", f"A = {r} 0. ; B = {r} {length} ; L = DROI 80 A B ;",
        "MO = MODE L MECANIQUE ELASTIQUE COQ2 ;", f"MA = MATE MO YOUN {E} NU {NU} EPAI {h} ;",
        "K = RIGI MO MA ; U = RESO (K ET (BLOQ UZ A)) (FORC FZ -1. B) ;",
        "KS = KSIG MO (SIGM MO MA U) MA ;",
        "T = VIBR 'PROCHE' 0.1 (K ET (BLOQ UZ A) ET (BLOQ UR (A ET B))) (KS * -1.) ;",
        f"F = T.MODES.1.FREQUENCE ; NC = ((2. * {PI} * F) ** 2) / (2. * {PI} * {r}) ;", *out("NC")],
        {"NC": metric(critical, "N/m", rtol=1e-3,
                      formula="min over m of D (m pi/L)^2 + E h/(R^2 (m pi/L)^2)")})


# ---------------------------------------------------------------- DKT, COQ4
OUTER = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.5), (0.0, 1.5)]
INNER = [(0.3, 0.3), (1.55, 0.45), (1.3, 1.15), (0.45, 0.9)]
PATCH = [(0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7), (4, 5, 6, 7)]


def patch_mesh(elem):
    pts = OUTER + INNER
    lines = [f"OPTI DIME 3 ELEM {elem} ;"]
    lines += [f"P{i} = {x} {y} 0. ;" for i, (x, y) in enumerate(pts)]
    quads = []
    for q in PATCH:
        if elem == "QUA4":
            quads.append("(MANU 'QUA4' " + " ".join(f"P{i}" for i in q) + ")")
        else:
            a, b, c, d = q
            quads += [f"(MANU 'TRI3' P{a} P{b} P{c})", f"(MANU 'TRI3' P{a} P{c} P{d})"]
    lines.append("S = " + quads[0] + " ;")
    lines += [f"S = S ET {q} ;" for q in quads[1:]]
    lines.append("BO = (MANU 'POI1' P0) ET (MANU 'POI1' P1) ET (MANU 'POI1' P2) ET (MANU 'POI1' P3) ;")
    return lines


def plate_mesh(elem, shell, n, h, a=1.0, nu=NU, young=E):
    return [f"OPTI DIME 3 ELEM {elem} ;",
            f"A = 0. 0. 0. ; B = {a} 0. 0. ; L = DROI {n} A B ; S = L TRAN {n} (0. {a} 0.) ;",
            f"MO = MODE S MECANIQUE ELASTIQUE {shell} ;", f"MA = MATE MO YOUN {young} NU {nu} EPAI {h} ;",
            "CO = CONT S ;"]


def shells():
    h = 0.05
    d = flexural(h)
    for shell, elem in (("DKT", "TRI3"), ("COQ4", "QUA4")):
        low = shell.lower()
        x, y = INNER[2]
        # Constant membrane strain.
        exx, eyy, gxy = 1e-3, -4e-4, 6e-4
        c = E * h / (1 - NU**2)
        n11, n22, n12 = c * (exx + NU * eyy), c * (eyy + NU * exx), E * h / (2 * (1 + NU)) * gxy
        case(f"{low}_patch_membrane", shell, patch_mesh(elem) + [
            f"MO = MODE S MECANIQUE ELASTIQUE {shell} ;", f"MA = MATE MO YOUN {E} NU {NU} EPAI {h} ;",
            "X Y Z = COOR BO ;",
            "BX = BLOQ UX BO ; BY = BLOQ UY BO ; BR = (BLOQ UZ BO) ET (BLOQ ROTA BO) ;",
            f"D1 = DEPI BX (NOMC UX ((X * {exx}) + (Y * {gxy / 2}))) ;",
            f"D2 = DEPI BY (NOMC UY ((Y * {eyy}) + (X * {gxy / 2}))) ;",
            "K = (RIGI MO MA) ET BX ET BY ET BR ; U = RESO K (D1 ET D2) ;",
            "UX = EXTR U UX P6 ; UY = EXTR U UY P6 ;",
            "SG = SIGM MO MA U ; N1 = EXCO SG 'N11' 'SCAL' ; N2 = EXCO SG 'N22' 'SCAL' ; N3 = EXCO SG 'N12' 'SCAL' ;",
            "I1 = N1 + N2 ; I2 = (N1 * N2) - (N3 * N3) ;",
            "TMIN = MINI I1 ; TMAX = MAXI I1 ; DMIN = MINI I2 ; DMAX = MAXI I2 ;",
            *out("UX", "UY", "TMIN", "TMAX", "DMIN", "DMAX")],
            {"UX": metric(exx * x + gxy / 2 * y, "m", rtol=1e-10, formula="linear field"),
             "UY": metric(eyy * y + gxy / 2 * x, "m", rtol=1e-10, formula="linear field"),
             "TMIN": metric(n11 + n22, "N/m", rtol=1e-9, formula="trace of N, frame independent"),
             "TMAX": metric(n11 + n22, "N/m", rtol=1e-9, formula="trace of N"),
             "DMIN": metric(n11 * n22 - n12**2, "N^2/m^2", rtol=1e-9, formula="determinant of N"),
             "DMAX": metric(n11 * n22 - n12**2, "N^2/m^2", rtol=1e-9, formula="determinant of N")})
        # Constant curvature w = (a x^2 + b y^2 + c x y)/2.
        a, b, cxy = 2e-3, -1e-3, 1.4e-3
        m11, m22, m12 = d * (a + NU * b), d * (b + NU * a), d * (1 - NU) / 2 * cxy
        case(f"{low}_patch_bending", shell, patch_mesh(elem) + [
            f"MO = MODE S MECANIQUE ELASTIQUE {shell} ;", f"MA = MATE MO YOUN {E} NU {NU} EPAI {h} ;",
            "X Y Z = COOR BO ;",
            "BZ = BLOQ UZ BO ; BX = BLOQ RX BO ; BY = BLOQ RY BO ;",
            "BR = (BLOQ UX BO) ET (BLOQ UY BO) ET (BLOQ RZ BO) ;",
            f"W = ((X * X) * {a / 2}) + ((Y * Y) * {b / 2}) + ((X * Y) * {cxy / 2}) ;",
            f"D1 = DEPI BZ (NOMC UZ W) ; D2 = DEPI BX (NOMC RX ((Y * {b}) + (X * {cxy / 2}))) ;",
            f"D3 = DEPI BY (NOMC RY ((X * {-a}) + (Y * {-cxy / 2}))) ;",
            "K = (RIGI MO MA) ET BZ ET BX ET BY ET BR ; U = RESO K (D1 ET D2 ET D3) ;",
            "UZ = EXTR U UZ P6 ;",
            "SG = SIGM MO MA U ; M1 = EXCO SG 'M11' 'SCAL' ; M2 = EXCO SG 'M22' 'SCAL' ; M3 = EXCO SG 'M12' 'SCAL' ;",
            "I1 = M1 + M2 ; I2 = (M1 * M2) - (M3 * M3) ;",
            "TMIN = MINI I1 ; TMAX = MAXI I1 ; DMIN = MINI I2 ; DMAX = MAXI I2 ;",
            *out("UZ", "TMIN", "TMAX", "DMIN", "DMAX")],
            {"UZ": metric((a * x * x + b * y * y + cxy * x * y) / 2, "m", rtol=1e-9, formula="quadratic field"),
             "TMIN": metric(-(m11 + m22), "N", rtol=1e-8, formula="-D (1+nu)(a+b), outer-side convention"),
             "TMAX": metric(-(m11 + m22), "N", rtol=1e-8, formula="-D (1+nu)(a+b), outer-side convention"),
             "DMIN": metric(m11 * m22 - m12**2, "N^2", rtol=1e-8, formula="determinant of M"),
             "DMAX": metric(m11 * m22 - m12**2, "N^2", rtol=1e-8, formula="determinant of M")})
        # End moment on a strip held in cylindrical bending.
        length, width, total = 2.0, 0.4, 100.0
        case(f"{low}_moment", shell, [
            f"OPTI DIME 3 ELEM {elem} ;",
            f"A = 0. 0. 0. ; B = {length} 0. 0. ; L = DROI 10 A B ; S = L TRAN 2 (0. {width} 0.) ;",
            f"MO = MODE S MECANIQUE ELASTIQUE {shell} ;", f"MA = MATE MO YOUN {E} NU {NU} EPAI {h} ;",
            "K = (RIGI MO MA) ET (BLOQ DEPL ROTA (COTE 4 S)) ET (BLOQ RX UY S) ;",
            "T = COTE 2 S ;",
            f"F = (MOME MY {-total / 4} (POIN T PROC ({length} 0. 0.))) ET "
            f"(MOME MY {-total / 2} (POIN T PROC ({length} {width / 2} 0.))) ;",
            f"F = F ET (MOME MY {-total / 4} (POIN T PROC ({length} {width} 0.))) ;",
            f"U = RESO K F ; W = EXTR U UZ (POIN T PROC ({length} {width / 2} 0.)) ;", *out("W")],
            {"W": metric(total / width * length**2 / (2 * d), "m", rtol=1e-9, formula="M L^2/(2D), M per width")})
        # Square plates under pressure: series solutions of Kirchhoff theory.
        hp, q = 0.01, 1000.0
        dp = flexural(hp)
        for tag, held, coefficient, h_case, rtol in (
                ("supported", "", 0.00406235, hp, 4e-3),
                ("clamped", " ET (BLOQ RX RY CO)", 0.00126532, hp, 6e-3),
                ("supported_thin", "", 0.00406235, 1e-4, 4e-3)):
            case(f"{low}_plate_{tag}", shell, plate_mesh(elem, shell, 24, h_case) + [
                f"K = (RIGI MO MA) ET (BLOQ UZ CO) ET (BLOQ UX UY RZ S){held} ;",
                f"U = RESO K (PRES COQU MO {q} (0. 0. 1.)) ;",
                "W = EXTR U UZ (POIN S PROC (0.5 0.5 0.)) ;", *out("W")],
                {"W": metric(coefficient * q / flexural(h_case), "m", rtol=rtol,
                             formula=f"{coefficient} q a^4/D (Timoshenko & Woinowsky-Krieger)")})
        # Cantilever, L/h = 5: COQ4 carries transverse shear, DKT does not.
        length, width, ht, load = 1.0, 0.2, 0.2, 1.0
        bend = load * length**3 / (3 * E * width * ht**3 / 12)
        shear = load * length / (5.0 / 6.0 * E / 2 * width * ht)
        wanted = bend + shear if shell == "COQ4" else bend
        case(f"{low}_cantilever_thick", shell, [
            f"OPTI DIME 3 ELEM {elem} ;",
            f"A = 0. 0. 0. ; B = {length} 0. 0. ; L = DROI 32 A B ; S = L TRAN 2 (0. {width} 0.) ;",
            f"MO = MODE S MECANIQUE ELASTIQUE {shell} ;", f"MA = MATE MO YOUN {E} NU 0. EPAI {ht} ;",
            "K = (RIGI MO MA) ET (BLOQ DEPL ROTA (COTE 4 S)) ; T = COTE 2 S ;",
            f"F = (FORC FZ {load / 4} (POIN T PROC ({length} 0. 0.))) ET "
            f"(FORC FZ {load / 2} (POIN T PROC ({length} {width / 2} 0.))) ;",
            f"F = F ET (FORC FZ {load / 4} (POIN T PROC ({length} {width} 0.))) ;",
            f"U = RESO K F ; W = EXTR U UZ (POIN T PROC ({length} {width / 2} 0.)) ;", *out("W")],
            {"W": metric(wanted, "m", rtol=1e-3,
                         formula="P L^3/(3EI)" + (" + P L/(k G A), k = 5/6" if shell == "COQ4" else ""))})
        # Quarter cylinder under internal pressure, free to shorten.
        r, length, hc, pres = 2.0, 1.0, 0.02, 1.0e5
        case(f"{low}_cylinder_pressure", shell, [
            f"OPTI DIME 3 ELEM {elem} ;",
            f"O = 0. 0. 0. ; A = {r} 0. 0. ; B = 0. {r} 0. ; C = CERC 32 A O B ;",
            f"S = C TRAN 16 (0. 0. {length}) ;",
            f"MO = MODE S MECANIQUE ELASTIQUE {shell} ;", f"MA = MATE MO YOUN {E} NU {NU} EPAI {hc} ;",
            f"EA = S POIN 'DROIT' A (A PLUS (0. 0. {length})) 1.E-6 ;",
            f"EB = S POIN 'DROIT' B (B PLUS (0. 0. {length})) 1.E-6 ;",
            "K = (RIGI MO MA) ET (BLOQ UY RX RZ EA) ET (BLOQ UX RY RZ EB) ET (BLOQ UZ C) ;",
            f"U = RESO K (PRES COQU MO {pres}) ;",
            f"UR = EXTR U UX (S POIN 'PROC' ({r} 0. {length / 2})) ;", *out("UR")],
            {"UR": metric(pres * r**2 / (E * hc), "m", rtol=2e-3, formula="p R^2/(E h) at mid-height; facets")})


def buckling():
    h, a = 0.01, 1.0
    d = flexural(h)
    for shell, elem in (("DKT", "TRI3"), ("COQ4", "QUA4")):
        low = shell.lower()
        # Hard simple support: w and the rotation along the edge are zero.
        # N11 and N22 are read in element frames: their trace is N.
        case(f"ksig_{low}_plate", "KSIG", plate_mesh(elem, shell, 24, h) + [
            "X0 = COTE 4 S ; X1 = COTE 2 S ; Y0 = COTE 1 S ; Y1 = COTE 3 S ;",
            "O = POIN S PROC (0. 0. 0.) ; Q = POIN S PROC (1. 0. 0.) ;",
            "K = RIGI MO MA ; PX = BLOQ UX X1 ;",
            "PRE = (BLOQ UX X0) ET PX ET (BLOQ UY O) ET (BLOQ UZ RX RY RZ S) ;",
            "U = RESO (K ET PRE) (DEPI PX -1.E-6) ; SG = SIGM MO MA U ;",
            "NN = (EXCO SG 'N11' 'SCAL') + (EXCO SG 'N22' 'SCAL') ; NMIN = MINI NN ; NMAX = MAXI NN ;",
            "KS = KSIG MO SG MA ;",
            "BC = (BLOQ UZ CO) ET (BLOQ RX (X0 ET X1)) ET (BLOQ RY (Y0 ET Y1)) ;",
            "BC = BC ET (BLOQ UX X0) ET (BLOQ UY (O ET Q)) ET (BLOQ RZ S) ;",
            "T = VIBR 'PROCHE' 0.1 (K ET BC) (KS * -1.) ; F = T.MODES.1.FREQUENCE ;",
            f"NC = (((2. * {PI} * F) ** 2) * NMIN) * -1. ;", *out("NMIN", "NMAX", "NC")],
            {"NMIN": metric(-E * h * 1e-6, "N/m", rtol=1e-8, formula="uniaxial -E h strain"),
             "NMAX": metric(-E * h * 1e-6, "N/m", rtol=1e-8, formula="uniaxial -E h strain"),
             "NC": metric(4 * PI**2 * d / a**2, "N/m", rtol=4e-3, formula="4 pi^2 D/a^2")})
        # Columns made of shells, nu = 0.
        length, width, hc = 2.0, 0.1, 0.02
        ei = E * width * hc**3 / 12
        for tag, coefficient in (("cantilever", PI**2 / 4), ("pinned", PI**2)):
            ends = ("(BLOQ DEPL ROTA AE)" if tag == "cantilever"
                    else "(BLOQ UX UY UZ AE) ET (BLOQ UZ UY BE)")
            case(f"ksig_{low}_column_{tag}", "KSIG", [
                f"OPTI DIME 3 ELEM {elem} ;",
                f"A = 0. 0. 0. ; B = {length} 0. 0. ; L = DROI 24 A B ; S = L TRAN 1 (0. {width} 0.) ;",
                f"MO = MODE S MECANIQUE ELASTIQUE {shell} ;", f"MA = MATE MO YOUN {E} NU 0. EPAI {hc} ;",
                "AE = COTE 4 S ; BE = COTE 2 S ; K = RIGI MO MA ;",
                f"U = RESO (K ET {ends} ET (BLOQ UZ RX RY RZ S)) (FORC FX -1. BE) ;",
                "KS = KSIG MO (SIGM MO MA U) MA ;",
                f"T = VIBR 'PROCHE' 0.1 (K ET {ends} ET (BLOQ UY RX RZ S)) (KS * -1.) ;",
                f"F = T.MODES.1.FREQUENCE ; PC = (2. * {PI} * F) ** 2 ;", *out("PC")],
                {"PC": metric(coefficient * ei / length**2, "N", rtol=3e-3, formula="Euler")})


# ---------------------------------------------------------------- viscoelasticity
YOUNG, ETA = 1000.0, 500.0
TAU = ETA / YOUNG


def bar(extra=()):
    return ["OPTI DIME 2 ELEM SEG2 ;", "A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;",
            "MO = MODE L MECANIQUE ELASTIQUE BARR ;",
            f"MA = MATE MO YOUN {YOUNG} SECT 1. RHO 1.E-9 ;",
            f"C = AMOR MO (MATE MO VISQ {ETA} SECT 1.) ;",
            "CL = (BLOQ DEPL A) ET (BLOQ UY B) ;", *extra]


def pasapas(tab, blocked, times, more):
    return [f"{tab} = TABL ; {tab}.MODELE = MO ; {tab}.CARACTERISTIQUES = MA ;",
            f"{tab}.BLOCAGES_MECANIQUES = {blocked} ; {tab}.AMORTISSEMENT = C ;",
            f"{tab}.DYNAMIQUE = VRAI ; {tab}.TEMPS_CALCULES = {times} ;", *more, f"PASAPAS {tab} ;"]


def viscoelasticity():
    step_load = "TAB{i}.CHARGEMENT = CHAR MECA (FORC FX 1. B) (EVOL MANU T (PROG 0. 10.) F (PROG 1. 1.)) ;"
    lines = bar()
    values, ratios = {}, []
    exact = (1 - math.exp(-0.5 / TAU)) / YOUNG
    for i, steps in enumerate((10, 20, 40), 1):
        lines += pasapas(f"TAB{i}", "CL", f"PROG 0. PAS {0.5 / steps} 0.5", [step_load.format(i=i)])
        lines += [f"W{i} = EXTR (TAB{i}.DEPLACEMENTS.{steps}) UX B ; E{i} = W{i} - {exact} ;"]
    lines += out("W3", "E1", "E2", "E3")
    values["W3"] = metric(exact, "m", rtol=2e-4, formula="(F/E)(1 - exp(-E t/eta))")
    ratios = [{"of": "E1", "over": "E2", "min": 3.9, "max": 4.1}, {"of": "E2", "over": "E3", "min": 3.9, "max": 4.1}]
    case("ve_creep_bar", "viscoelasticity", lines, values, ratios=ratios)
    # Recovery from a strained state.
    u0 = 1.0e-3
    case("ve_recovery_bar", "viscoelasticity", bar([f"U0 = MANU CHPO B 1 UX {u0} ;"]) + pasapas(
        "TAB", "CL", "PROG 0. PAS 0.0125 1.", ["TAB.DEPLACEMENTS = TABL ; TAB.DEPLACEMENTS.0 = U0 ;"]) + [
        "W = EXTR (TAB.DEPLACEMENTS.80) UX B ;", *out("W")],
        {"W": metric(u0 * math.exp(-1.0 / TAU), "m", rtol=3e-4, formula="u0 exp(-t/tau)")})
    # Constant strain rate, started at that rate: sigma = E r t + eta r.
    rate = 2.0e-3
    case("ve_rate_stress", "viscoelasticity", bar([
        "BB = BLOQ UX B ; CR = (BLOQ DEPL A) ET (BLOQ UY B) ET BB ;",
        f"V0 = MANU CHPO B 1 UX {rate} ;"]) + pasapas("TAB", "CR", "PROG 0. PAS 0.1 1.", [
            "TAB.VITESSES = TABL ; TAB.VITESSES.0 = V0 ;",
            "TAB.CHARGEMENT = CHAR DIMP (DEPI BB 1.) (EVOL MANU T (PROG 0. 1.) F (PROG 0. " f"{rate})) ;"]) + [
        "R5 = EXTR (TAB.REACTIONS.5) FX A ; R10 = EXTR (TAB.REACTIONS.10) FX A ;",
        "S10 = MAXI (EXCO EFFX (TAB.CONTRAINTES.10)) ;", *out("R5", "R10", "S10")],
        {"R5": metric(-(YOUNG * rate * 0.5 + ETA * rate), "N", rtol=1e-6, formula="-(E r t + eta r) A"),
         "R10": metric(-(YOUNG * rate * 1.0 + ETA * rate), "N", rtol=1e-6, formula="-(E r t + eta r) A"),
         "S10": metric(YOUNG * rate * 1.0, "N", rtol=1e-9, formula="CONTRAINTES is the elastic part E eps A")})
    # 3D: the viscous stress follows Hooke's law with the same nu.
    nu = 0.3
    eps = (1 - math.exp(-0.5 / TAU)) / YOUNG
    case("ve_creep_3d", "viscoelasticity", [
        "OPTI DIME 3 ELEM CUB8 ;", "A = 0. 0. 0. ; B = 1. 0. 0. ; L = DROI 1 A B ;",
        "F1 = L TRAN 1 (0. 1. 0.) ; V = F1 VOLU 1 TRAN (0. 0. 1.) ;",
        "MO = MODE V MECANIQUE ELASTIQUE ;", f"MA = MATE MO YOUN {YOUNG} NU {nu} RHO 1.E-9 ;",
        f"C = AMOR MO (MATE MO VISQ {ETA} NU {nu}) ;",
        "EN = ENVE V ; X0 = EN POIN 'PLAN' (0. 0. 0.) (0. 1. 0.) (0. 0. 1.) 1.E-6 ;",
        "Y0 = EN POIN 'PLAN' (0. 0. 0.) (1. 0. 0.) (0. 0. 1.) 1.E-6 ;",
        "Z0 = EN POIN 'PLAN' (0. 0. 0.) (1. 0. 0.) (0. 1. 0.) 1.E-6 ;",
        "X1 = EN POIN 'PLAN' (1. 0. 0.) (1. 1. 0.) (1. 0. 1.) 1.E-6 ;",
        "CL = (BLOQ UX X0) ET (BLOQ UY Y0) ET (BLOQ UZ Z0) ;",
        *pasapas("TAB", "CL", "PROG 0. PAS 0.0125 0.5", [
            "TAB.CHARGEMENT = CHAR MECA (FORC FX 1. X1) (EVOL MANU T (PROG 0. 10.) F (PROG 1. 1.)) ;"]),
        "P = POIN V PROC (1. 1. 1.) ; U = TAB.DEPLACEMENTS.40 ;",
        "UX = EXTR U UX P ; UY = EXTR U UY P ;", *out("UX", "UY")],
        {"UX": metric(eps, "m", rtol=3e-4, formula="(s/E)(1 - exp(-t/tau))"),
         "UY": metric(-nu * eps, "m", rtol=3e-4, formula="-nu eps(t)")})
    case("neg_ve_static_amortissement", "viscoelasticity", bar([
        "TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = CL ;",
        "TAB.AMORTISSEMENT = C ; TAB.TEMPS_CALCULES = PROG 0. PAS 0.1 1. ;",
        "TAB.CHARGEMENT = CHAR MECA (FORC FX 1. B) (EVOL MANU T (PROG 0. 10.) F (PROG 1. 1.)) ;",
        "PASAPAS TAB ;"]), error="AMORTISSEMENT en quasi statique")
    case("neg_ve_maxwell", "viscoelasticity", [
        "OPTI DIME 2 ELEM SEG2 ;", "L = DROI 1 (0. 0.) (1. 0.) ;",
        "MO = MODE L MECANIQUE VISCOELASTIQUE MAXWELL ;"], error="comportement VISCOELASTIQUE dans MODE")
    case("neg_ve_no_visq", "viscoelasticity", bar(["C2 = AMOR MO (MATE MO SECT 1. YOUN 1.) ;"]), error="VISQ")


# ---------------------------------------------------------------- orthotropic conduction
def refused_shells():
    for shell, elem, item in (("DKT", "TRI3", "DKT"), ("COQ4", "QUA4", "COQ4")):
        low = shell.lower()
        mesh = plate_mesh(elem, shell, 2, 0.0)
        case(f"neg_{low}_thickness", item, mesh + ["K = RIGI MO MA ;"], error="epaisseur de coque")
        case(f"neg_{low}_orthotropic", item, mesh[:3] + [f"MO = MODE S MECANIQUE ELASTIQUE ORTHOTROPE {shell} ;"],
             error="ORTHOTROPE")
    strip = coq2_strip("CONT", 2, 0.0, 1.0)
    case("neg_coq2_thickness", "COQ2", strip + ["K = RIGI MO MA ;"], error="epaisseur de coque")
    case("neg_ksig_no_stress", "KSIG", coq2_strip("CONT", 2, 0.02, 1.0) + [
        "K = RIGI MO MA ;", "U = RESO (K ET (BLOQ UX UY RZ A)) (FORC FX -1. B) ;",
        "KS = KSIG MO (EPSI MO U) MA ;"], error="contrainte")


def rotation(about_z, about_x):
    cz, sz = math.cos(about_z), math.sin(about_z)
    cx, sx = math.cos(about_x), math.sin(about_x)
    z = [[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]]
    x = [[1, 0, 0], [0, cx, -sx], [0, sx, cx]]
    return [[sum(x[i][k] * z[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def tensor(frame, k):
    """K in global axes; column j of `frame` is material axis j."""
    return [[sum(k[a] * frame[i][a] * frame[j][a] for a in range(len(k))) for j in range(3)] for i in range(3)]


def num(v):
    return f"{v:.16E}" if v >= 0 else f"(0. - {-v:.16E})"


def thermal():
    k = (10.0, 2.0, 0.5)
    grad = (3.0, -2.0, 4.0)
    # 2D: distorted patch, linear T, flux -K grad T.
    theta = math.radians(30)
    tt = tensor(rotation(theta, 0.0), k[:2])
    q = [-(tt[i][0] * grad[0] + tt[i][1] * grad[1]) for i in range(2)]
    x, y = INNER[2]
    pts = OUTER + INNER
    mesh = ["OPTI DIME 2 ELEM QUA4 ;"] + [f"P{i} = {px} {py} ;" for i, (px, py) in enumerate(pts)]
    mesh += ["S = MANU 'QUA4' P0 P1 P5 P4 ;"]
    mesh += ["S = S ET (MANU 'QUA4' " + " ".join(f"P{i}" for i in qd) + ") ;" for qd in PATCH[1:]]
    mesh += ["BO = (MANU 'POI1' P0) ET (MANU 'POI1' P1) ET (MANU 'POI1' P2) ET (MANU 'POI1' P3) ;"]
    case("thermal_ortho_2d_patch", "thermal-orthotropic", mesh + [
        "MO = MODE S THERMIQUE ORTHOTROPE ;",
        f"MA = MATE MO DIRECTION ({num(math.cos(theta))} {num(math.sin(theta))}) K1 {k[0]} K2 {k[1]} ;",
        "CT = BLOQ T BO ; X Y = COOR BO ;",
        f"K = (COND MO MA) ET CT ; U = RESO K (DEPI CT (NOMC T ((X * {grad[0]}) + (Y * ({grad[1]}))))) ;",
        "TI = EXTR U T P6 ; R = REAC CT U ;",
        "XB YB = COOR BO ; QX = XTY R XB (MOTS Q) (MOTS SCAL) ; QY = XTY R YB (MOTS Q) (MOTS SCAL) ;",
        *out("TI", "QX", "QY")],
        {"TI": metric(grad[0] * x + grad[1] * y, "K", rtol=1e-10, formula="linear T"),
         # Boundary reactions weighted by x give area times the conducted flux.
         "QX": metric(-q[0] * 3.0, "W m", rtol=1e-9, formula="sum(R x) = area (K grad T)_x"),
         "QY": metric(-q[1] * 3.0, "W m", rtol=1e-9, formula="sum(R y) = area (K grad T)_y")})
    # 3D: seven distorted bricks, axes turned about z then x.
    for name, turn in (("aligned", (0.0, 0.0)), ("rotated", (30.0, 40.0))):
        patch_3d(name, k, grad, rotation(*map(math.radians, turn)))
    transient(k)
    refusals()


def patch_3d(name, k, grad, frame):
    tt = tensor(frame, k)
    flux = [sum(tt[i][j] * grad[j] for j in range(3)) for i in range(3)]
    corners = [(i, j, l) for l in (0, 1) for j, i in ((0, 0), (0, 1), (1, 1), (1, 0))]
    inner = [(0.2, 0.25, 0.3), (0.75, 0.2, 0.35), (0.7, 0.8, 0.25), (0.3, 0.7, 0.2),
             (0.25, 0.3, 0.7), (0.8, 0.3, 0.75), (0.65, 0.7, 0.8), (0.2, 0.75, 0.65)]
    hexes = [(0, 1, 2, 3, 8, 9, 10, 11), (12, 13, 14, 15, 4, 5, 6, 7), (0, 1, 9, 8, 4, 5, 13, 12),
             (1, 2, 10, 9, 5, 6, 14, 13), (2, 3, 11, 10, 6, 7, 15, 14), (3, 0, 8, 11, 7, 4, 12, 15),
             (8, 9, 10, 11, 12, 13, 14, 15)]
    mesh = ["OPTI DIME 3 ELEM CUB8 ;"]
    mesh += [f"P{i} = {p[0]} {p[1]} {p[2]} ;" for i, p in enumerate(corners + inner)]
    mesh += ["V = MANU 'CUB8' " + " ".join(f"P{i}" for i in hexes[0]) + " ;"]
    mesh += ["V = V ET (MANU 'CUB8' " + " ".join(f"P{i}" for i in hx) + ") ;" for hx in hexes[1:]]
    mesh += ["BO = MANU 'POI1' P0 ;"] + [f"BO = BO ET (MANU 'POI1' P{i}) ;" for i in range(1, 8)]
    v1, v2 = [frame[i][0] for i in range(3)], [frame[i][1] for i in range(3)]
    direction = f"DIRECTION ({' '.join(map(num, v1))}) ({' '.join(map(num, v2))})"
    probe = inner[6]
    case(f"thermal_ortho_3d_patch_{name}", "thermal-orthotropic", mesh + [
        "MO = MODE V THERMIQUE ORTHOTROPE ;",
        f"MA = MATE MO {direction} K1 {k[0]} K2 {k[1]} K3 {k[2]} ;",
        "CT = BLOQ T BO ; X Y Z = COOR BO ;",
        f"TB = (X * {grad[0]}) + (Y * ({grad[1]})) + (Z * {grad[2]}) ;",
        "K = (COND MO MA) ET CT ; U = RESO K (DEPI CT (NOMC T TB)) ;",
        "TI = EXTR U T P14 ; R = REAC CT U ;",
        "QX = XTY R X (MOTS Q) (MOTS SCAL) ; QY = XTY R Y (MOTS Q) (MOTS SCAL) ;",
        "QZ = XTY R Z (MOTS Q) (MOTS SCAL) ;", *out("TI", "QX", "QY", "QZ")],
        {"TI": metric(sum(g * c for g, c in zip(grad, probe)), "K", rtol=1e-10, formula="linear T"),
         "QX": metric(flux[0], "W m", rtol=1e-9, formula="volume (K grad T)_x"),
         "QY": metric(flux[1], "W m", rtol=1e-9, formula="volume (K grad T)_y"),
         "QZ": metric(flux[2], "W m", rtol=1e-9, formula="volume (K grad T)_z")})


def refusals():
    for tag, dim, law, params in (
            ("2d_zero", 2, "ORTHOTROPE", "K1 1. K2 0."), ("2d_negative", 2, "ORTHOTROPE", "K1 -1. K2 2."),
            ("3d_negative", 3, "ORTHOTROPE", "K1 1. K2 2. K3 -0.5"), ("iso_negative", 2, "", "K -1."),
            ("iso_zero", 2, "", "K 0.")):
        mesh = ["OPTI DIME 2 ELEM QUA4 ;", "L = DROI 1 (0. 0.) (1. 0.) ; V = L TRAN 1 (0. 1.) ;"] if dim == 2 else [
            "OPTI DIME 3 ELEM CUB8 ;", "L = DROI 1 (0. 0. 0.) (1. 0. 0.) ;",
            "V = (L TRAN 1 (0. 1. 0.)) VOLU 1 TRAN (0. 0. 1.) ;"]
        case(f"neg_thermal_{tag}", "thermal-orthotropic", mesh + [
            f"MO = MODE V THERMIQUE {law} ;", f"MA = MATE MO {params} ;", "KK = COND MO MA ;"],
            error="conductivite")


def transient(k):
    """Decay of sin sin sin in a box with zero boundary temperature."""
    size, rho, c = (1.0, 0.8, 0.6), 2.0, 3.0
    rate = PI**2 * sum(ki / a**2 for ki, a in zip(k, size)) / (rho * c)
    end, steps = 0.02, 80
    exact = math.exp(-rate * end)

    def run(tag, n, turn):
        frame = rotation(math.radians(turn[0]), math.radians(turn[1]))
        v1, v2 = [frame[i][0] for i in range(3)], [frame[i][1] for i in range(3)]

        def place(p):
            return "(" + " ".join(num(sum(frame[i][j] * p[j] for j in range(3))) for i in range(3)) + ")"

        a, b, d = size
        return [
            f"A = {place((0, 0, 0))} ; B = {place((a, 0, 0))} ; L = DROI {n} A B ;",
            f"V = (L TRAN {n} {place((0, b, 0))}) VOLU {n} TRAN {place((0, 0, d))} ;",
            "MO = MODE V THERMIQUE ORTHOTROPE ;",
            f"MA = MATE MO DIRECTION ({' '.join(map(num, v1))}) ({' '.join(map(num, v2))}) "
            f"K1 {k[0]} K2 {k[1]} K3 {k[2]} RHO {rho} C {c} ;",
            "BO = ENVE V ; CT = BLOQ T BO ;",
            "X Y Z = COOR V ;",
            # Material coordinates of the nodes, whatever the turn of the box.
            *[f"S{j} = SIN (((X * {num(frame[0][j])}) + (Y * {num(frame[1][j])}) + (Z * {num(frame[2][j])})) "
              f"* {num(180.0 / size[j])}) ;" for j in range(3)],
            "T0 = NOMC T (S0 * S1 * S2) ;",
            f"TAB{tag} = TABL ; TAB{tag}.MODELE = MO ; TAB{tag}.CARACTERISTIQUES = MA ;",
            f"TAB{tag}.BLOCAGES_THERMIQUES = CT ; TAB{tag}.RELAXATION_THETA = 0.5 ;",
            f"TAB{tag}.TEMPERATURES = TABL ; TAB{tag}.TEMPERATURES.0 = T0 ;",
            f"TAB{tag}.TEMPS_CALCULES = PROG 0. PAS {end / steps} {end} ;",
            f"PASAPAS TAB{tag} ;",
            f"PM = POIN V PROC {place((a / 2, b / 2, d / 2))} ;",
            f"TM{tag} = EXTR (TAB{tag}.TEMPERATURES.{steps}) T PM ;",
        ]

    lines = ["OPTI DIME 3 ELEM CUB8 ;"]
    lines += run(1, 4, (0, 0)) + run(2, 8, (0, 0)) + run(3, 8, (30, 40))
    lines += [f"E1 = TM1 - {exact} ; E2 = TM2 - {exact} ; TURN = TM3 - TM2 ;",
              *out("TM2", "E1", "E2", "TURN")]
    case("thermal_ortho_3d_transient", "thermal-orthotropic", lines,
         {"TM2": metric(exact, "K", rtol=2e-2, formula="exp(-pi^2 sum(Ki/ai^2) t/(rho c)), h = a/8"),
          "TURN": metric(0.0, "K", atol=1e-9, formula="box and axes turned together: same temperature")},
         ratios=[{"of": "E1", "over": "E2", "min": 3.5, "max": 4.5}])


def main():
    coq2()
    shells()
    buckling()
    refused_shells()
    viscoelasticity()
    thermal()
    manifest = {"schema_version": 1, "corpus_version": "wave8-fem-verify-1",
                "comparison_rule": "|a-b| <= atol + rtol*|b|",
                "output_format": "GBM <metric> = <value>",
                "tolerance_rationale": "1e-8 to 1e-12 where the element is exact; otherwise above the "
                                       "discretisation error expected of a second-order element on that mesh.",
                "cases": CASES}
    (HERE / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    print(len(CASES), "cases")


if __name__ == "__main__":
    main()
