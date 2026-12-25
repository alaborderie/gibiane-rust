#!/usr/bin/env python3
"""Write manifest.json. References are derived here by hand, never from a run."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
A215 = "local review, worktree t3-215ed39a, target/review/"
C92 = "local review, worktree t3-c92a0d6e, target/review/"
CLI = "tracked CLI program, crates/gibiane-cli/tests/programs/ at e940995"

# Counts are exact. Printed reals keep 6 significant digits.
EXACT = (0, 0)
ZERO = (1e-10, 0)
PRINTED = (0, 1e-5)

TET = ("Two TET4 share face ABC: 5 corners + (6+6-3) edges = 14 nodes; "
       "4+4-2 = 6 boundary faces.")
CUB = ("Two stacked CUB8: 12 corners + 20 edges = 32 nodes; 6+6-2 = 10 faces.")
THERMAL = (" T=0 at z=0, T=2 at z=2, k=1: T=z, so the error is 0; "
           "total flux = k*(2/2)*area 1 = +1 (unit flux).")
CURVE = ("Same topology as the two-TET4 case: 14 nodes, 6 faces. Requires the "
         "linear TET4 to adopt the TE10 mid node M, which is off the straight edge.")


def lines(*groups, tol=EXACT):
    """groups: (label, value, ...) as printed by MESS."""
    return [{"label": g[0], "index": i, "value": v, "atol": tol[0], "rtol": tol[1]}
            for g in groups for i, v in enumerate(g[1:])]


def one(label, value, tol):
    return lines((label, value), tol=tol)


def case(name, origin, why, checks, choice=None):
    data = (HERE / f"{name}.dgibi").read_bytes()
    out = {"id": name, "path": f"{name}.dgibi",
           "sha256": hashlib.sha256(data).hexdigest(), "origin": origin,
           "justification": why, "checks": checks}
    if choice:
        out["rust_choice"] = choice
    return out


mixed = lines(("MIXTE", 14, 6), ("TEMOIN", 14, 6))
cubes = lines(("MIXTE", 32, 10), ("TEMOIN", 32, 10))
thermal = one("ERREUR", 0.0, ZERO) + one("FLUX", 1.0, PRINTED)
ADOPT = ("CHAN QUAD keeps existing mid nodes and gives them to the linear "
         "neighbour. Cast3M behaviour is unverified.")

cases = [
    case("mixed", A215 + "mixed.dgibi", TET, mixed, ADOPT),
    case("reverseTet", C92 + "reverseTet.dgibi", TET + " Operand order must not matter.",
         mixed, ADOPT),
    case("cubes", A215 + "cubes.dgibi", CUB + THERMAL, cubes + thermal, ADOPT),
    case("reverseCub", C92 + "reverseCub.dgibi",
         CUB + THERMAL + " Operand order must not matter.", cubes + thermal, ADOPT),
    case("curve", C92 + "curve.dgibi", CURVE, lines(("RESULT", 14, 6)), ADOPT),
    case("curve2", C92 + "curve2.dgibi", CURVE + " Operand order must not matter.",
         lines(("RESULT", 14, 6)), ADOPT),
    case("slit", C92 + "slit.dgibi",
         "Both parts are already quadratic before the union, so no mid node is "
         "shared: TE10 10 nodes + E + 6 new mid nodes = 17 nodes; no face "
         "cancels, 4+4 = 8 faces (a slit).",
         lines(("RESULT", 17, 8)),
         "Distinct mid nodes are never merged, even when coincident; merging "
         "needs ELIM. Cast3M behaviour is unverified."),
    {**case("rival", C92 + "rival.dgibi",
            "Edge AB carries two different mid nodes (curved M and the straight "
            "one of Q2) and linear V1 can only take one: the input is ambiguous.",
            [], "Refusing is a Gibiane choice; the diagnostic wording is Gibiane's. "
                "Cast3M may accept it."),
     "expected_error": {"category": "MAILLAGE", "operator": "CHAN",
                        "forbidden_label": "RESULT"}},
    case("cu20_flexion_pure", CLI,
         "Pure bending field is quadratic, equilibrated without body force and "
         "lies in the CU20 space, so it is exact: SMXX max = E*k*0.25 = 1.75e7. "
         "3x1x2 CU20: 24 corners + 46 edges = 70 nodes, 6 elements.",
         lines(("NOEUDS", 70), ("ELEMENTS", 6)) + one("SMXX", 1.75e7, PRINTED)),
    case("te10_source_volumique", CLI,
         "T = 20 + q x (L-x)/(2k) is quadratic, hence in the TE10 space: "
         "TMAX = 20 + 500*16/120 = 86.6667 at x=2. Total reaction = -q*V = "
         "-500*0.4 = -200. Each cell split in six tetrahedra fills the half-step "
         "lattice: 9*3*5 = 135 nodes.",
         lines(("NOEUDS", 135)) + one("TMAX", 20 + 500 * 16 / 120, PRINTED)
         + one("QTOT", -200.0, PRINTED),
         "NOEUDS depends on Gibiane splitting each cell in six tetrahedra."),
]

manifest = {"schema_version": 1, "corpus_version": "wave5-quadratic-1",
            "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
            "disclosure": "Logs of earlier Rust runs of these inputs were read "
                          "while collecting them; values are derived from "
                          "geometry and mechanics, not copied from the logs.",
            "cases": cases}
(HERE / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
