#!/usr/bin/env python3
"""Writes the wave 6 cases and manifest.json: inputs and references, derived by
hand from the mathematics, before any engine run. Deterministic."""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
R2, R5, R13 = math.sqrt(2.0), math.sqrt(5.0), math.sqrt(13.0)
HEAD = ["OPTI ECHO 0 ;", "OPTI DIME 2 ELEM SEG2 ;"]
CASES = []


def case(name, lines, justification, head=HEAD, **checks):
    text = "\n".join(head + lines) + "\n"
    (HERE / f"{name}.dgibi").write_text(text)
    CASES.append({"id": name, "path": f"{name}.dgibi",
                  "sha256": hashlib.sha256(text.encode()).hexdigest(),
                  "justification": justification, **checks})


def nums(*expressions):
    return "(CHAI FORMAT '(E25.16)' " + " ".join(expressions) + ")"


def out(label, *expressions):
    return f"MESS '{label}' {nums(*expressions)} ;"


def value(label, *wanted, atol=1e-12):
    return {"label": label, "values": list(wanted), "atol": atol}


# ---- DIAG ----------------------------------------------------------------
def diag(name, lines, dofs, matrix, values, inertia, justification):
    """`dofs`: (component, point) of the rows of the reference `matrix`."""
    n = len(dofs)
    body = lines + [
        "T = DIAG 'VALP' K ; L = T . 'VALEURS_PROPRES' ;",
        out("VALP", *[f"(EXTR L {i + 1})" for i in range(n)]),
        out("NB", *[f"(FLOT (T . '{k}'))" for k in ("NB_NEGATIVES", "NB_NULLES", "NB_POSITIVES")]),
    ]
    for i in range(n):
        body.append(f"V = T . 'VECTEURS_PROPRES' . {i + 1} ;")
        body.append(out(f"VEC{i + 1}", *[f"(EXTR V '{c}' {p})" for c, p in dofs]))
    case(name, body, justification,
         checks=[value("VALP", *values), value("NB", *inertia)],
         eigen={"matrix": matrix, "values": values, "atol": 1e-12})


BAR = "MO = MODE {0} MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 1. SECT 1. ;"
PAIR = ["A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;", BAR.format("L")]
CHAIN = ["A = 0. 0. ; B = 1. 0. ; C = 2. 0. ; L = (DROI 1 A B) ET (DROI 1 B C) ;", BAR.format("L")]
D2 = [("UX", "A"), ("UY", "A"), ("UX", "B"), ("UY", "B")]
D3 = D2 + [("UX", "C"), ("UY", "C")]


def chain_matrix(springs):
    """UX-UY matrix of unit bars in a row, with springs on UX."""
    n = len(springs)
    k = [[0.0] * (2 * n) for _ in range(2 * n)]
    for e in range(n - 1):
        for i in (e, e + 1):
            for j in (e, e + 1):
                k[2 * i][2 * j] += 1.0 if i == j else -1.0
    for i, s in enumerate(springs):
        k[2 * i][2 * i] += s
    return k


diag("diag_2x2", PAIR + ["K = (RIGI MO MA) ET (RIGI 'UX' 1. A) ET (RIGI 'UX' 1. B) ;"],
     D2, chain_matrix([1.0, 1.0]), [0.0, 0.0, 1.0, 3.0], [0, 2, 2],
     "UX block [[2,-1],[-1,2]] has eigenvalues 1 and 3; the two UY rows of a bar along X are zero.")
diag("diag_3x3", CHAIN + ["K = (RIGI MO MA) ET (RIGI 'UX' 1. A) ET (RIGI 'UX' 1. C) ;"],
     D3, chain_matrix([1.0, 0.0, 1.0]), [0.0, 0.0, 0.0, 2 - R2, 2.0, 2 + R2], [0, 3, 3],
     "Fixed-fixed chain of three unit masses: tridiag(-1,2,-1) has 2-2cos(k pi/4).")
diag("diag_free_bar", CHAIN + ["K = RIGI MO MA ;"],
     D3, chain_matrix([0.0, 0.0, 0.0]), [0.0, 0.0, 0.0, 0.0, 1.0, 3.0], [0, 4, 2],
     "Free FEM bar of two elements: rigid translation, then 1 and 3 EA/L; three zero UY rows.")
diag("diag_indefinite", PAIR + ["K = (RIGI MO MA) ET (RIGI 'UX' 1. A) ET (RIGI 'UX' -3. B) ;"],
     D2, chain_matrix([1.0, -3.0]), [-R5, 0.0, 0.0, R5], [1, 2, 1],
     "UX block [[2,-1],[-1,-2]]: eigenvalues -sqrt5 and sqrt5, one negative.")
SPRINGS = [[5.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
SPRINGS[2][2] = -7.0
diag("diag_repeated", ["A = 0. 0. ; B = 1. 0. ; C = 2. 0. ;",
                       "K = (RIGI 'UX' 5. A) ET (RIGI 'UX' 5. B) ET (RIGI 'UX' -7. C) ;"],
     [("UX", "A"), ("UX", "B"), ("UX", "C")], SPRINGS, [-7.0, 5.0, 5.0], [1, 0, 2],
     "Uncoupled springs: a double eigenvalue 5 and a negative one.")
case("diag_champ", PAIR + [
    "K = (RIGI MO MA) ET (RIGI 'UX' 1. A) ; F = DIAG K ;",
    out("DIAG", "(EXTR F 'UX' A)", "(EXTR F 'UX' B)"),
    "D = DIAG (MANU CHPO B 1 UX 4.) ; U = RESO D (FORC FX 8. B) ;",
    out("RESO", "(EXTR U 'UX' B)")],
    "The former forms of DIAG: diagonal terms (1+1, 1) and a diagonal matrix (8/4).",
    checks=[value("DIAG", 2.0, 1.0), value("RESO", 2.0)])


# ---- POD -----------------------------------------------------------------
# Orthonormal columns of the Hadamard matrix of order 4, halved.
H = [[0.5, 0.5, 0.5, 0.5], [0.5, -0.5, 0.5, -0.5], [0.5, 0.5, -0.5, -0.5]]
SIGMA = [4.0, 2.0, 1.0]


def field(rank):
    """X[j][i] = sum_k sigma_k u_k(i) v_k(j); exact binary numbers."""
    return [[sum(SIGMA[k] * H[k][i] * H[k][j] for k in range(rank)) for i in range(4)]
            for j in range(4)]


def reals(values):
    return "(PROG " + " ".join(f"{v:.6f}" for v in values) + ")"


def pod_outputs(kept, component):
    body = [out("SV", *[f"(EXTR (P . 'VALEURS_SINGULIERES') {k + 1})" for k in range(kept)]),
            out("VALP", *[f"(EXTR (P . 'VALEURS_PROPRES') {k + 1})" for k in range(kept)]),
            out("RANG", "(FLOT (P . 'RANG'))"),
            out("TOTAL", "(P . 'ENERGIE_TOTALE')"),
            out("CUM", *[f"(EXTR (P . 'ENERGIE_CUMULEE') {k + 1})" for k in range(kept)])]
    for k in range(kept):
        body.append(f"M = P . 'MODES' . {k + 1} ; C = P . 'COEFFICIENTS' . {k + 1} ;")
        body.append(out(f"MODE{k + 1}", *[component.format(i + 1) for i in range(4)]))
        body.append(out(f"COEF{k + 1}", *[f"(EXTR C {j + 1})" for j in range(4)]))
    return body


def pod_checks(rank, kept):
    energy = [s * s for s in SIGMA[:rank]]
    total = sum(energy)
    return [value("SV", *SIGMA[:kept]), value("VALP", *energy[:kept]), value("RANG", rank),
            value("TOTAL", total),
            value("CUM", *[sum(energy[:k + 1]) / total for k in range(kept)])]


POINTS = "P1 = 0. 0. ; P2 = 1. 0. ; P3 = 2. 0. ; P4 = 3. 0. ;"
MESH = ["S = 'MANU' 'POI1' P1 ; S = S ET ('MANU' 'POI1' P2) ET ('MANU' 'POI1' P3) ET ('MANU' 'POI1' P4) ;"]


def lists(snapshots):
    return ["X = TABL ;"] + [f"X . {j + 1} = {reals(x)} ;" for j, x in enumerate(snapshots)]


def pod_case(name, lines, call, snapshots, rank, kept, component, metric, justification):
    case(name, lines + [f"P = {call} ;"] + pod_outputs(kept, component), justification,
         checks=pod_checks(rank, kept),
         pod={"snapshots": snapshots, "weights": metric, "modes": H[:kept], "atol": 1e-12,
              "exact": kept == rank})


LIST_MODE = "(EXTR M {0})"
UNIT = [1.0] * 4
for rank in (1, 2, 3):
    pod_case(f"pod_rang{rank}", lists(field(rank)), "POD X", field(rank), rank, rank, LIST_MODE, UNIT,
             f"Rank {rank} space-time field built from Hadamard vectors: singular values "
             f"{SIGMA[:rank]}, distinct, so modes are fixed up to their sign.")
pod_case("pod_nbmo", lists(field(3)), "POD X 'NBMO' 2", field(3), 3, 2, LIST_MODE, UNIT,
         "Two modes of the rank 3 field: the neglected energy is 1 out of 21.")
pod_case("pod_ener", lists(field(3)), "POD X 'ENER' 0.9", field(3), 3, 2, LIST_MODE, UNIT,
         "16/21 < 0.9 <= 20/21, so two modes are kept.")

chpoint = [f"X . {j + 1} = 'MANU' 'CHPO' S 1 'T' 0. ;" for j in range(4)]
for j, x in enumerate(field(2)):
    chpoint[j] = f"X . {j + 1} = " + " + ".join(
        f"('MANU' 'CHPO' P{i + 1} 1 'T' {v:.6f})" for i, v in enumerate(x)) + " ;"
pod_case("pod_chpoint", [POINTS, "X = TABL ;"] + chpoint, "POD X", field(2), 2, 2,
         "(EXTR M 'T' P{0})", UNIT, "The rank 2 field as CHPOINT snapshots on four points.")

# Metric diag(4,1,4,1): modes y_k = D^-1/2 H_k are orthonormal for it, so the
# snapshots D^-1/2 X have the singular values of X.
WEIGHTS = [4.0, 1.0, 4.0, 1.0]
weighted = [[v / math.sqrt(w) for v, w in zip(x, WEIGHTS)] for x in field(2)]
metric_lines = [POINTS, "X = TABL ;"] + [
    f"X . {j + 1} = " + " + ".join(f"('MANU' 'CHPO' P{i + 1} 1 'UX' {v:.6f})"
                                   for i, v in enumerate(x)) + " ;"
    for j, x in enumerate(weighted)] + [
    "K = " + " ET ".join(f"('RIGI' 'UX' {w} P{i + 1})" for i, w in enumerate(WEIGHTS)) + " ;"]
case("pod_metrique", metric_lines + ["P = POD X K ;"]
     + pod_outputs(2, "(EXTR M 'UX' P{0})"),
     "Inner product x^T K y with K = diag(4,1,4,1).",
     checks=pod_checks(2, 2),
     pod={"snapshots": weighted, "weights": WEIGHTS,
          "modes": [[v / math.sqrt(w) for v, w in zip(h, WEIGHTS)] for h in H[:2]],
          "atol": 1e-12, "exact": True})


# ---- OPTI files and CONFIGUR ---------------------------------------------
case("opti_fichiers", PAIR + [
    "OPTI SAUV 'etat.sauv' ; N = 7 ; X = 2.5 ; SAUV N X ;",
    "OUBL N ; OUBL X ; OPTI REST 'etat.sauv' ; REST ;",
    out("REST", "(FLOT N)", "X"),
    "OPTI SORT EXCE 'courbe' ; SORT (PROG 1. 2.) ;",
    "OPTI ACQU 'courbe.csv' ; T = LIRE 'CSV' ;",
    out("ACQU", "(EXTR (T . 'L1') 2)"),
    "OPTI LECT 'courbe.csv' ; OPTI ACQU 'absent.txt' ; T = LIRE 'CSV' ;",
    out("LECT", "(EXTR (T . 'L1') 1)"),
    "OPTI TRAC PSC FTRA 'dessin.ps' ; TRAC L ; TRAC L ;",
    "OPTI TRAC SVG FTRA 'dessin.svg' ; TRAC L ;",
    "MESS 'VALE' (VALE SAUV) (VALE SORT) (VALE TRAC) (VALE FTRA) ;"],
    "Each OPTI file option is used by the operator that takes no file name.",
    checks=[value("REST", 7.0, 2.5, atol=0.0), value("ACQU", 2.0), value("LECT", 1.0)],
    words={"VALE": ["etat.sauv", "courbe", "SVG", "dessin.svg"]},
    files={"etat.sauv": "GIBIANE-SAUV-2", "courbe.csv": "L1", "dessin.ps": "%!PS-Adobe",
           "dessin_2.ps": "%!PS-Adobe", "dessin.svg": "<svg"})
case("configur", [
    "OPTI DENS 0.25 SAUV 'conf.sauv' ;",
    "C = OPTI 'CONF' ; MESS 'TYPE' (TYPE C) ;",
    "OPTI DIME 3 ELEM CUB8 ECHO 0 DENS 2. ; OPTI 'CONF' C ;",
    out("APRES", "(FLOT (VALE DIME))", "(VALE DENS)"),
    "MESS 'ELEM' (VALE ELEM) (VALE MODE) ;",
    "SAUV C ; OPTI DIME 3 ELEM TRI3 ; OPTI REST 'conf.sauv' ; REST ; OPTI 'CONF' C ;",
    out("RELU", "(FLOT (VALE DIME))", "(VALE DENS)"),
    "MESS 'REELEM' (VALE ELEM) (VALE SAUV) ;"],
    "A CONFIGUR keeps the OPTI settings, restores them and survives SAUV/REST.",
    checks=[value("APRES", 2.0, 0.25, atol=0.0), value("RELU", 2.0, 0.25, atol=0.0)],
    words={"TYPE": ["CONFIGUR"], "ELEM": ["SEG2", "PLANDEFO"], "REELEM": ["SEG2", "conf.sauv"]})


# ---- refusals --------------------------------------------------------------
def refuse(name, lines, category, operator, justification):
    case(name, lines + ["MESS 'INTERDIT' 1 ;"], justification,
         expected_error={"category": category, "operator": operator, "forbidden_label": "INTERDIT"})


refuse("neg_pod_vide", ["X = TABL ; P = POD X ;"], "VALEUR", "POD", "No snapshot.")
refuse("neg_pod_tailles", lists([[1.0, 2.0], [1.0]]) + ["P = POD X ;"], "VALEUR", "POD",
       "Snapshots of different lengths.")
refuse("neg_pod_supports", [POINTS, "X = TABL ; X . 1 = 'MANU' 'CHPO' P1 1 'T' 1. ;",
                            "X . 2 = 'MANU' 'CHPO' P2 1 'T' 1. ;", "P = POD X ;"],
       "VALEUR", "POD", "Snapshots on different points.")
refuse("neg_pod_nbmo_zero", lists(field(1)) + ["P = POD X 'NBMO' 0 ;"], "VALEUR", "POD",
       "No mode asked.")
refuse("neg_pod_nbmo_grand", lists(field(1)) + ["P = POD X 'NBMO' 5 ;"], "VALEUR", "POD",
       "More modes than snapshots.")
refuse("neg_diag_bloq", PAIR + ["K = (RIGI MO MA) ET (BLOQ UX A) ;", "T = DIAG 'VALP' K ;"],
       "NON DISPONIBLE", "DIAG", "Multipliers are not diagonalized.")
refuse("neg_rest_absent", ["OPTI REST 'absent.sauv' ; REST ;"], "VALEUR", "REST", "No such file.")
refuse("neg_acqu_absent", ["OPTI ACQU 'absent.txt' ; ACQU N*ENTIER ;"], "VALEUR", "ACQU",
       "No such file.")
refuse("neg_opti_vide", ["OPTI SAUV ' ' ;"], "VALEUR", "OPTI", "A blank file name.")

manifest = {"schema_version": 1, "corpus_version": "wave6-solvers-io-1",
            "comparison_rule": "|got - value| <= atol",
            "disclosure": "References are derived from the mathematics of each case. No Cast3M "
                          "run validates the syntax or any value. After the first engine run the "
                          "error category of the refusals was corrected from ARGUMENT, a word this "
                          "engine does not have, to VALEUR; no numeric reference changed.",
            "cases": CASES}
(HERE / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
print(len(CASES), "cases")
