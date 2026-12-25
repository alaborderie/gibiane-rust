#!/usr/bin/env python3
"""Writes the .dgibi inputs, the external data files and manifest.json.

Every reference here comes from the published definition of a format, or from
arithmetic on the input coordinates. Nothing is read from an engine output.
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def mid(a, b):
    return tuple((x + y) / 2 for x, y in zip(a, b))


TRI = [(0, 0, 0), (1, 0, 0), (0, 1, 0)]
QUA = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]
UP = lambda face: [(x, y, 1) for x, y, _ in face]
CORNERS = {
    "POI1": [(0, 0, 0)], "SEG2": [(0, 0, 0), (1, 0, 0)], "SEG3": [(0, 0, 0), (1, 0, 0)],
    "TRI3": TRI, "TRI6": TRI, "QUA4": QUA, "QUA8": QUA,
    "TET4": TRI + [(0, 0, 1)], "TE10": TRI + [(0, 0, 1)],
    "PYR5": QUA + [(0.5, 0.5, 1)], "PRI6": TRI + UP(TRI),
    "CUB8": QUA + UP(QUA), "CU20": QUA + UP(QUA),
}
# Mid-side nodes as VTK numbers them, as pairs of corners.
VTK_EDGES = {
    "SEG3": [(0, 1)], "TRI6": [(0, 1), (1, 2), (2, 0)], "QUA8": [(0, 1), (1, 2), (2, 3), (3, 0)],
    "TE10": [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)],
    "CU20": [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4),
             (0, 4), (1, 5), (2, 6), (3, 7)],
}
VTK_TYPE = {"POI1": 1, "SEG2": 3, "SEG3": 21, "TRI3": 5, "TRI6": 22, "QUA4": 9, "QUA8": 23,
            "TET4": 10, "PYR5": 14, "PRI6": 13, "CUB8": 12, "TE10": 24, "CU20": 25}
UCD_TYPE = {"POI1": "pt", "SEG2": "line", "SEG3": "line", "TRI3": "tri", "TRI6": "tri",
            "QUA4": "quad", "QUA8": "quad", "TET4": "tet", "TE10": "tet", "PYR5": "pyr",
            "PRI6": "prism", "CUB8": "hex", "CU20": "hex"}


def ring(c, mids=True):
    out = []
    for i, p in enumerate(c):
        out += [p, mid(p, c[(i + 1) % len(c)])]
    return out


def gibiane_nodes(kind):
    """Node positions in the order MANU takes them."""
    c = CORNERS[kind]
    if kind == "SEG3":
        return [c[0], mid(*c), c[1]]
    if kind in ("TRI6", "QUA8"):
        return ring(c)
    if kind == "TE10":
        return ring(c[:3]) + [mid(p, c[3]) for p in c[:3]] + [c[3]]
    if kind == "CU20":
        return ring(c[:4]) + [mid(c[i], c[i + 4]) for i in range(4)] + ring(c[4:])
    return c


def vtk_nodes(kind):
    c = CORNERS[kind]
    return c + [mid(c[a], c[b]) for a, b in VTK_EDGES.get(kind, [])]


def ucd_nodes(kind):
    """UCD is linear; only the pyramid lists its apex first (VTK's UCD reader)."""
    c = CORNERS[kind]
    return [c[4]] + c[:4] if kind == "PYR5" else c


def moved(points, shift):
    return [[p[0] + shift, p[1], p[2]] for p in points]


def scalar(p):
    return 1 + p[0] + 2 * p[1] + 3 * p[2]


def vector(p, dim):
    return [0.5 * p[0], -p[1] if dim > 1 else 0.0, 2 * p[2] + 1 if dim > 2 else 0.0]


def number(x):
    text = f"{float(x)}"
    return f"({text})" if x < 0 else text


def mesh_case(name, dim, kinds, mchaml):
    """One element of each kind, side by side, with a scalar, a vector and, on
    request, an element field holding the scalar at the centre of each."""
    lines = [f"OPTI ECHO 0 DIME {dim} ;"]
    elements, names, n = [], [], 0
    for i, kind in enumerate(kinds):
        ids = []
        for p in moved(gibiane_nodes(kind), 3 * i):
            n += 1
            # In one dimension a lone number is a number, not a point.
            point = "POIN " if dim == 1 else ""
            lines.append(f"P{n} = {point}{' '.join(number(x) for x in p[:dim])} ;")
            ids.append(f"P{n}")
        lines.append(f"M{i} = MANU {kind} {' '.join(ids)} ;")
        names.append(f"M{i}")
        corners = moved(CORNERS[kind], 3 * i)
        centre = [sum(c) / len(corners) for c in zip(*corners)]
        elements.append({
            "kind": kind, "color": "DEFA",
            "gibi": moved(gibiane_nodes(kind), 3 * i),
            "vtk_type": VTK_TYPE[kind], "vtk": moved(vtk_nodes(kind), 3 * i),
            "ucd_type": UCD_TYPE[kind], "ucd": moved(ucd_nodes(kind), 3 * i),
            "mean": scalar(centre),
        })
    lines.append("S = " + " ET ".join(names) + " ;" if len(names) > 1 else f"S = {names[0]} ;")
    terms = ["(COOR 1 S)", "((COOR 2 S) * 2.)", "((COOR 3 S) * 3.)"][:dim]
    lines.append(f"T = NOMC 'T' (({' + '.join(terms)}) + 1.) ;" if dim > 1
                 else "T = NOMC 'T' ((COOR 1 S) + 1.) ;")
    parts = ["(NOMC 'UX' ((COOR 1 S) * 0.5))", "(NOMC 'UY' ((COOR 2 S) * (-1.)))",
             "(NOMC 'UZ' (((COOR 3 S) * 2.) + 1.))"][:dim]
    lines.append(f"U = {' ET '.join(parts)} ;")
    extra = ""
    if mchaml:
        lines.append("MO = MODE S 'MECANIQUE' 'ELASTIQUE' ;")
        lines.append("E = CHAN 'CHAM' T MO 'GRAVITE' ;")
        extra = " E 'centre'"
    lines.append(f"OPTI SORT '{name}' ;")
    for fmt in ("VTK", "AVS", "GIBI"):
        # One-component vectors do not exist: in 1D, U stays a scalar.
        lines.append(f"SORT '{fmt}' S T 'temp' U 'depl'{extra} ;")
    nodal = {"T": [], "U": []}
    points = []
    for e in elements:
        for p in e["gibi"]:
            points.append(p)
            nodal["T"].append(scalar(p))
            nodal["U"].append(vector(p, dim))
    check = {"kind": "mesh", "stem": name, "dim": dim, "atol": 1e-12, "points": points,
             "elements": elements, "scalar": nodal["T"], "vector": nodal["U"], "mchaml": mchaml}
    return lines, [check]


SQUARE = ("OPTI ECHO 0 DIME 2 ELEM QUA4 ; P0 = 0. 0. ; P1 = 2. 0. ; P2 = 2. 1. ; P3 = 0. 1. ;\n"
          "S = MANU QUA4 P0 P1 P2 P3 ;")
CASES = []


def case(name, lines, checks, data=None, error=None, note=""):
    CASES.append((name, lines, checks, data or {}, error, note))


for spec in (("kinds_1d", 1, ["POI1", "SEG2", "SEG3"], False),
             ("kinds_2d", 2, ["TRI3", "QUA4", "TRI6", "QUA8"], True),
             ("kinds_3d", 3, list(CORNERS), False),
             ("solids_3d", 3, ["TET4", "PRI6", "CUB8", "TE10", "CU20"], True)):
    lines, checks = mesh_case(*spec)
    case(spec[0], lines, checks, note="exact nodes, cell order and field values")

case("names", [SQUARE,
     "F = MANU CHPO S 'T' 1. ; G = MANU CHPO S 'T' 2. ;",
     "OPTI SORT 'dup' ; SORT VTK S F 'A' G 'A' ; SORT AVS S F 'A' G 'A' ; SORT GIBI S F 'A' G 'A' ;",
     "OPTI SORT 'blank' ; SORT VTK S F '' G 'x,y z' ; SORT AVS S F '' G 'x,y z' ;",
     "U = MANU CHPO S 'UX' 1. 'UY' 0. ; OPTI SORT 'vec' ; SORT VTK S U ' ' U ' ' ;"],
     [{"kind": "names", "expect": {
         "dup.vtk": ["A_T", "A_T_2"], "dup.avs": ["A_T", "A_T_2"], "dup.gibi": ["A T", "A T_2"],
         "blank.vtk": ["CHPOINT1_T", "x_y_z_T"], "blank.avs": ["CHPOINT1_T", "x_y_z_T"],
         "vec.vtk": ["CHPOINT1", "CHPOINT2"]}}],
     note="no namesake data sets, no empty or comma-bearing name")

case("vtk_axisymmetric", [
     "OPTI ECHO 0 DIME 2 ELEM QUA4 ; OPTI MODE AXIS ;",
     "P0 = 1. 0. ; P1 = 3. 0. ; P2 = 3. 1. ; P3 = 1. 1. ; S = MANU QUA4 P0 P1 P2 P3 ;",
     "U = MANU CHPO S 'UR' 0.25 'UZ' (-0.5) ; F = MANU CHPO S 'FR' 2. 'FZ' 3. ;",
     "OPTI SORT 'axis' ; SORT VTK S U 'depl' F 'forc' ;"],
     [{"kind": "vectors", "file": "axis.vtk",
       "expect": {"depl": [0.25, -0.5, 0.0], "forc": [2.0, 3.0, 0.0]}}],
     note="(r, z) components are one VTK vector")

# EXCE: columns as the instruction lists them.
COLUMNS = [["TEMP", [0.0, 0.5, 1.0]], ["A", [1.0, -2.5e-30, 3.0e40]],
           ["TEMP_2", [0.0, 2.0]], ["B", [4.0, 0.1]],
           ["L5", [0.1, 0.2, 0.3, 0.4]], ["L6", [7, -8]], ["L7", ["alpha", "two words", "c;d,e"]]]
SEPARATORS = {"VIRG": ",", "PVIR": ";", "TABU": "\t", "ESPA": " "}
exce = ["OPTI ECHO 0 ;",
        "E1 = EVOL MANU 'TEMP' (PROG 0. 0.5 1.) 'A' (PROG 1. (-2.5E-30) 3.E40) ;",
        "E2 = EVOL MANU 'TEMP' (PROG 0. 2.) 'B' (PROG 4. 0.1) ;",
        "R = PROG 0.1 0.2 0.3 0.4 ; N = LECT 7 (-8) ; W = MOTS 'alpha' 'two words' 'c;d,e' ;"]
for word in SEPARATORS:
    exce += [f"OPTI SORT 'exce_{word}' ; SORT EXCE E1 E2 R N W 'SEPA' '{word}' ;",
             f"T = LIRE 'CSV' 'SEPA' '{word}' 'exce_{word}.csv' ;",
             "A = T . 'A' ; B = T . 'B' ; L = T . 'L5' ; M = T . 'L7' ;",
             f"MESS '{word}' (DIME A) (DIME B) (DIME L) (EXTR A 2) (EXTR B 2) (EXTR L 4) (EXTR M 2) ;"]
case("exce", exce,
     [{"kind": "csv", "file": f"exce_{w}.csv", "separator": s, "columns": COLUMNS}
      for w, s in SEPARATORS.items()] +
     [{"kind": "mess", "label": w, "values": [3, 2, 4, -2.5e-30, 0.1, 0.4], "words": "two words",
       "rtol": 1e-6} for w in SEPARATORS],
     note="columns, headers, values; LIRE reads back its own file")

DATA = {
    "lire_bom_crlf.csv": "\ufeffn,x,name\r\n1,2.5,\"a, b\"\r\n\r\n-7,1.5D3,\"say \"\"hi\"\"\"\r\n",
    "lire_semi.csv": "i;v\n10;-1.25E-3\n20;4\n",
    "lire_blank.txt": "n   word   value\n1   \"two words\"   3.5\n2   plain      \"\"\n",
    "lire_noheader.csv": "1\t2\n3\t4\n5\t6\n",
    "lire_bad_number.csv": "x\n1.0\n1.2.3\n",
    "acqu.txt": "* comment line\n12 -3.5D1\n'two words' VRAI\n1. 2.\n3.\n",
}
case("lire", ["OPTI ECHO 0 ;",
     "T = LIRE 'CSV' 'lire_bom_crlf.csv' ;",
     "N = T . 'n' ; X = T . 'x' ; W = T . 'name' ;",
     "MESS 'BOM' (DIME N) (EXTR N 2) (EXTR X 1) (EXTR X 2) ; MESS 'Q1' (EXTR W 1) ; MESS 'Q2' (EXTR W 2) ;",
     "OPTI LECT 'lire_semi.csv' ; T = LIRE 'CSV' 'SEPA' 'PVIR' ;",
     "MESS 'LECT' (EXTR (T . 'i') 2) (EXTR (T . 'v') 1) (EXTR (T . 'v') 2) ;",
     "T = LIRE 'CSV' 'SEPA' 'ESPA' 'lire_blank.txt' ;",
     "MESS 'BLANK' (DIME (T . 'value')) (EXTR (T . 'value') 1) (EXTR (T . 'n') 2) ; MESS 'BW' (EXTR (T . 'word') 1) ;",
     "T = LIRE 'CSV' 'SEPA' 'TABU' 'lire_noheader.csv' ;",
     "MESS 'NOHEAD' (EXTR (T . 1) 3) (EXTR (T . 2) 1) ;",
     "T = LIRE 'CSV' 'lire_bad_number.csv' ; C = T . 'x' ; MESS 'BADNUM' (TYPE C) ;",
     "OPTI ACQU 'acqu.txt' ;",
     "ACQU I*ENTIER F*FLOTTANT ; ACQU M*MOT B*LOGIQUE ; ACQU L*LISTREEL 3 ;",
     "MESS 'ACQU' I F (EXTR L 3) ; MESS 'AM' M ;"],
     [{"kind": "mess", "label": "BOM", "values": [2, -7, 2.5, 1500.0], "rtol": 1e-6},
      {"kind": "line", "label": "Q1", "text": "a, b"},
      {"kind": "line", "label": "Q2", "text": 'say "hi"'},
      {"kind": "mess", "label": "LECT", "values": [20, -1.25e-3, 4.0], "rtol": 1e-6},
      {"kind": "mess", "label": "BLANK", "values": [1, 3.5, 2], "rtol": 1e-6},
      {"kind": "line", "label": "BW", "text": "two words"},
      {"kind": "mess", "label": "NOHEAD", "values": [5, 2], "rtol": 1e-6},
      {"kind": "line", "label": "BADNUM", "text": "LISTMOTS"},
      {"kind": "mess", "label": "ACQU", "values": [12, -35.0, 3.0], "rtol": 1e-6},
      {"kind": "line", "label": "AM", "text": "two words"}],
     data=DATA, note="external files; a malformed number makes a column of words")

# Refusals. MARK must never be printed.
NEGATIVE = {
    "neg_lire_missing": ("T = LIRE 'CSV' 'absent.csv' ;", "VALEUR", "LIRE", {}),
    "neg_lire_ragged": ("T = LIRE 'CSV' 'ragged.csv' ;", "VALEUR", "LIRE", {"ragged.csv": "a,b\n1\n"}),
    "neg_lire_quote": ("T = LIRE 'CSV' 'quote.csv' ;", "VALEUR", "LIRE", {"quote.csv": "a\n\"open\n"}),
    "neg_lire_empty": ("T = LIRE 'CSV' 'empty.csv' ;", "VALEUR", "LIRE", {"empty.csv": "\n"}),
    "neg_acqu_number": ("OPTI ACQU 'bad.txt' ; ACQU X*FLOTTANT ;", "VALEUR", "ACQU", {"bad.txt": "1.2.3\n"}),
    "neg_acqu_eof": ("OPTI ACQU 'one.txt' ; ACQU X*ENTIER Y*ENTIER ;", "VALEUR", "ACQU", {"one.txt": "1\n"}),
    "neg_exce_table": ("T = TABL ; OPTI SORT 'no' ; SORT EXCE T ;", "OPERANDE", "SORT", {}),
    "neg_trac_field_alone": ("OPTI TRAC 'n.svg' ; F = MANU CHPO S 'T' 1. ; TRAC F ;", "OPERANDE", "TRAC", {}),
    "neg_trac_undefined": ("Q = S PLUS (5. 0.) ; F = MANU CHPO Q 'T' 1. ; OPTI TRAC 'n.svg' ; TRAC F S ;",
                           "OPERANDE", "TRAC", {}),
}
for name, (line, category, operator, data) in NEGATIVE.items():
    case(name, [SQUARE, line, "MESS 'MARK' ;"], [], data=data,
         error={"category": category, "operator": operator})

# Drawings. Model coordinates; check.py maps them to the page on its own.
SQUARE_EDGES = [[[0, 0], [2, 0]], [[2, 0], [2, 1]], [[2, 1], [0, 1]], [[0, 1], [0, 0]]]
MESH_PLOT = {"kind": "plot", "segments": SQUARE_EDGES, "color": "#222222"}
case("trac_mesh", [SQUARE, "OPTI TRAC 'SVG' FTRA 'm.svg' ; TRAC S ;",
     "OPTI TRAC 'PSC' FTRA 'm.ps' ; TRAC S ;", "OPTI TRAC 'PNG' FTRA 'm.png' ; TRAC S ;"],
     [dict(MESH_PLOT, file=f) for f in ("m.svg", "m.ps", "m.png")])

# Two elements: values 0 at x=0, 2 at x=1, 4 at x=2; face means 1 and 3.
FACES = ("OPTI ECHO 0 DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; C = 2. 0. ; D = 2. 1. ;\n"
         "E = 1. 1. ; F = 0. 1. ; S = (MANU QUA4 A B E F) ET (MANU QUA4 B C D E) ;\n"
         "T = NOMC 'T' ((COOR 1 S) * 2.) ;")
QUADS = [{"points": [[0, 0], [1, 0], [1, 1], [0, 1]], "value": 1.0},
         {"points": [[1, 0], [2, 0], [2, 1], [1, 1]], "value": 3.0}]
colour = {"kind": "faces", "faces": QUADS, "range": [1.0, 3.0], "component": "T"}
case("trac_field", [FACES, "OPTI TRAC 'f.svg' ; TRAC T S ;", "OPTI TRAC 'f.ps' ; TRAC S T ;",
     "OPTI TRAC 'f.png' ; TRAC T S ;"],
     [dict(colour, file=f) for f in ("f.svg", "f.ps", "f.png")])
case("trac_mchaml", [FACES, "MO = MODE S 'MECANIQUE' 'ELASTIQUE' ; M = CHAN 'CHAM' T MO 'GRAVITE' ;",
     "OPTI TRAC 'c.svg' ; TRAC M S ;"],
     [dict(colour, file="c.svg", range=[1.0, 3.0])])
# Unit cube: the view looks along (1, 1, -1) and draws all six faces, far first.
case("trac_solid", ["OPTI ECHO 0 DIME 3 ;",
     "A = 0. 0. 0. ; B = 1. 0. 0. ; C = 1. 1. 0. ; D = 0. 1. 0. ;",
     "E = 0. 0. 1. ; F = 1. 0. 1. ; G = 1. 1. 1. ; H = 0. 1. 1. ;",
     "S = MANU CUB8 A B C D E F G H ; T = NOMC 'T' (COOR 3 S) ;",
     "OPTI TRAC 'v.svg' ; TRAC T S ;"],
     [{"kind": "solid", "file": "v.svg", "faces": 6, "top_value": 1.0, "range": [0.0, 1.0]}],
     note="the three faces seen are painted last")

case("trac_defo", [SQUARE, "U = (NOMC 'UX' ((COOR 1 S) * 0.5)) ET (NOMC 'UY' ((COOR 2 S) * 0.)) ;",
     "OPTI TRAC 'd.svg' ; TRAC ((DEFO S U 0. BLEU) ET (DEFO S U 1. ROUG)) ;"],
     [{"kind": "plot", "file": "d.svg", "color": "#1f4fd8", "segments": SQUARE_EDGES,
       "also": {"#d8281f": [[[0, 0], [3, 0]], [[3, 0], [3, 1]], [[3, 1], [0, 1]], [[0, 1], [0, 0]]]}}])
# Largest displacement 1 at x = 2, diagonal sqrt(5): the default factor is
# sqrt(5)/10, so x = 2 is drawn at 2 + sqrt(5)/10.
right = 2 + 5 ** 0.5 / 10
case("trac_defo_auto", [SQUARE, "U = (NOMC 'UX' ((COOR 1 S) * 0.5)) ET (NOMC 'UY' ((COOR 2 S) * 0.)) ;",
     "OPTI TRAC 'a.svg' ; TRAC ((DEFO S U 0. BLEU) ET (DEFO S U ROUG)) ;"],
     [{"kind": "plot", "file": "a.svg", "color": "#1f4fd8", "segments": SQUARE_EDGES,
       "also": {"#d8281f": [[[0, 0], [right, 0]], [[right, 0], [right, 1]],
                            [[right, 1], [0, 1]], [[0, 1], [0, 0]]]}}])
AXIS = ("OPTI ECHO 0 DIME 2 ELEM QUA4 ; OPTI MODE AXIS ;\n"
        "P0 = 1. 0. ; P1 = 3. 0. ; P2 = 3. 1. ; P3 = 1. 1. ; S = MANU QUA4 P0 P1 P2 P3 ;\n"
        "U = (NOMC 'UR' ((COOR 2 S) * 0.5)) ET (NOMC 'UZ' ((COOR 2 S) * 0.)) ;")
RECT = [[[1, 0], [3, 0]], [[3, 0], [3, 1]], [[3, 1], [1, 1]], [[1, 1], [1, 0]]]
case("trac_axisymmetric", [AXIS, "OPTI TRAC 'x.svg' ; TRAC ((DEFO S U 0. BLEU) ET (DEFO S U 1. ROUG)) ;",
     "OPTI TRAC 'xv.svg' ; TRAC (VECT U 1.) ;"],
     [{"kind": "plot", "file": "x.svg", "color": "#1f4fd8", "segments": RECT,
       "also": {"#d8281f": [[[1, 0], [3, 0]], [[3, 0], [3.5, 1]], [[3.5, 1], [1.5, 1]], [[1.5, 1], [1, 0]]]}},
      {"kind": "arrows", "file": "xv.svg", "zeros": [[1, 0], [3, 0]],
       "arrows": [[[3, 1], [0.5, 0]], [[1, 1], [0.5, 0]]]}])
# Arrows of different directions; factor 0.5.
VEC = ("U = (NOMC 'UX' ((COOR 2 S) * 2.)) ET (NOMC 'UY' (((COOR 1 S) * (-1.)) + 1.)) ;")
arrows = []
for x, y in ([0, 0], [2, 0], [2, 1], [0, 1]):
    arrows.append([[x, y], [0.5 * 2 * y, 0.5 * (1 - x)]])
case("trac_vect", [SQUARE, VEC, "OPTI TRAC 'SVG' FTRA 'a.svg' ; TRAC (VECT U 0.5 ROUG) ;",
     "OPTI TRAC 'PSC' FTRA 'a.ps' ; TRAC (VECT U 0.5 ROUG) ;"],
     [{"kind": "arrows", "file": f, "arrows": [a for a in arrows if a[1] != [0, 0]],
       "zeros": [a[0] for a in arrows if a[1] == [0, 0]], "color": "#d8281f"} for f in ("a.svg", "a.ps")])
case("trac_points_colors", ["OPTI ECHO 0 DIME 2 ; A = 0. 0. ; B = 2. 0. ; C = 2. 1. ;",
     "OPTI TRAC 'p.svg' ; TRAC (MANU POI1 A B C) ;", "OPTI TRAC 'p.ps' ; TRAC (MANU POI1 A B C) ;",
     "OPTI TRAC 'p.png' ; TRAC (MANU POI1 A B C) ;",
     "OPTI TRAC 'k.svg' ; TRAC (((MANU SEG2 A B) COUL ROUG) ET ((MANU SEG2 B C) COUL BLEU)) ;"],
     [{"kind": "dots", "file": f, "points": [[0, 0], [2, 0], [2, 1]]} for f in ("p.svg", "p.ps", "p.png")] +
     [{"kind": "plot", "file": "k.svg", "color": "#d8281f", "segments": [[[0, 0], [2, 0]]],
       "also": {"#1f4fd8": [[[2, 0], [2, 1]]]}}])
case("trac_solid_edges", ["OPTI ECHO 0 DIME 3 ;",
     "A = 0. 0. 0. ; B = 1. 0. 0. ; C = 0. 1. 0. ; D = 0. 0. 1. ;",
     "OPTI TRAC 'e.svg' ; TRAC (MANU TET4 A B C D) ;"],
     [{"kind": "isometric", "file": "e.svg", "nodes": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
       "edges": [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]]}])
case("dess", ["OPTI ECHO 0 ;", "E = EVOL MANU 'X' (PROG 0. 1. 4.) 'Y' (PROG 0. 2. 1.) ;",
     "OPTI TRAC 'g.svg' ; DESS E ;", "OPTI TRAC 'g.ps' ; DESS E ;", "OPTI TRAC 'g.png' ; DESS E ;",
     "OPTI TRAC 'h.svg' ; DESS (EVOL MANU (PROG 0. 1.) (PROG 2.E20 2.E20)) ;",
     "OPTI TRAC 'o.svg' ; DESS (EVOL MANU (PROG (-1.E308) 1.E308) (PROG 0. 1.)) ;",
     "OPTI TRAC 'one.svg' ; DESS (EVOL MANU (PROG 3.) (PROG 5.)) ;"],
     [{"kind": "curve", "file": f, "pixels": [[60, 540], [230, 60], [740, 300]]}
      for f in ("g.svg", "g.ps", "g.png")] +
     [{"kind": "curve", "file": "h.svg", "pixels": [[60, 300], [740, 300]]},
      {"kind": "curve", "file": "o.svg", "pixels": [[60, 540], [740, 60]]},
      {"kind": "curve", "file": "one.svg", "pixels": [[400, 300]]}],
     note="axes fill the page; flat, huge and single-point curves stay finite")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    out = []
    for name, lines, checks, data, error, note in CASES:
        source = ("\n".join(lines + ["FIN ;"]) + "\n").encode()
        (HERE / f"{name}.dgibi").write_bytes(source)
        files = []
        for file, text in data.items():
            (HERE / "data").mkdir(exist_ok=True)
            (HERE / "data" / file).write_bytes(text.encode())
            files.append({"name": file, "sha256": sha(text.encode())})
        entry = {"id": name, "path": f"{name}.dgibi", "sha256": sha(source), "checks": checks}
        if files:
            entry["data"] = files
        if error:
            entry["expected_error"] = error
        if note:
            entry["justification"] = note
        out.append(entry)
    manifest = {
        "schema_version": 1, "corpus_version": "wave8-io-vis-1",
        "disclosure": "Format and rendering checks against published format definitions and "
                      "arithmetic. No Cast3M run validates any syntax, file or drawing. The "
                      "PRI6 order is that of VTK 9.7 and later. After the first run the "
                      "trac_defo_auto reference was recomputed: it had scaled the whole side "
                      "instead of adding the displacement.",
        "cases": out,
    }
    (HERE / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")


if __name__ == "__main__":
    main()
