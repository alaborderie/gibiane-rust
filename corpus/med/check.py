#!/usr/bin/env python3
"""Checks SORT 'MED' and LIRE 'MED' on this corpus.

usage: check.py ENGINE OUT_DIR
ENGINE is a gibiane-med binary, OUT_DIR is absent or empty.

For each .dgibi, in this order: its SHA-256, the official launcher, the engine
in a directory of its own, then the MED file. meshio reads coordinates,
connectivity and fields; h5py reads all element fields again. Release 5.3.5 of
meshio has two limits, worked around here: it mixes up elements and nodes in
values given at the nodes of several elements, so only h5py judges those, and it
stops on a field that skips a type of element, so it reads a copy without them.
Nothing here uses the engine to judge its own files: expected values come from
manifest.json.

Exit: 0 PASS, 1 FAIL, 2 when all else passes but the oracle is blocked.
"""
import hashlib
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import meshio
import numpy as np

HERE = Path(__file__).resolve().parent
ORACLE = HERE.parent.parent / "scripts" / "run_cast3m_oracle.sh"
TOL = 1e-12
STEP = "-0000000000000000001-0000000000000000001"
CODES = {"vertex": "PO1", "line": "SE2", "line3": "SE3", "triangle": "TR3", "triangle6": "TR6",
         "quad": "QU4", "quad8": "QU8", "tetra": "TE4", "tetra10": "T10", "pyramid": "PY5",
         "wedge": "PE6", "hexahedron": "HE8", "hexahedron20": "H20"}
CORNERS = {"vertex": 1, "line": 2, "triangle": 3, "quad": 4, "tetra": 4, "pyramid": 5, "wedge": 6,
           "hexahedron": 8}
# Corners around each middle, "Connectivites de reference", MED 4.2 documentation.
MIDDLES = {
    "line3": [(1, 2)],
    "triangle6": [(1, 2), (2, 3), (3, 1)],
    "quad8": [(1, 2), (2, 3), (3, 4), (4, 1)],
    "tetra10": [(1, 2), (2, 3), (3, 1), (1, 4), (2, 4), (3, 4)],
    "hexahedron20": [(1, 2), (2, 3), (3, 4), (4, 1), (5, 6), (6, 7), (7, 8), (8, 5),
                     (1, 5), (2, 6), (3, 7), (4, 8)],
}
# Tetrahedra of each solid, from 0. With the base turned as in the figures of
# that page, every one of them has a negative volume.
TETRAHEDRA = {
    "tetra": [(0, 1, 2, 3)],
    "pyramid": [(0, 1, 2, 4), (0, 2, 3, 4)],
    "wedge": [(0, 1, 2, 3), (1, 2, 3, 4), (2, 3, 4, 5)],
    "hexahedron": [(0, 1, 3, 4), (1, 2, 3, 6), (1, 5, 4, 6), (3, 4, 6, 7), (1, 3, 4, 6)],
}


def near(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= TOL * (1 + np.abs(b))))


def linear(coefficients, points):
    """c0 + c1 x + c2 y + c3 z"""
    return coefficients[0] + points @ np.array(coefficients[1:1 + points.shape[-1]])


def base(kind):
    return kind.rstrip("0123456789")


def measure(kind, points):
    """Length, area or volume of each element, from its corners in MED order."""
    p = points[:, :CORNERS[base(kind)]]
    if base(kind) == "vertex":
        return np.zeros(len(p))
    if base(kind) == "line":
        return np.linalg.norm(p[:, 1] - p[:, 0], axis=1)
    if p.shape[2] == 2:
        x, y = p[..., 0], p[..., 1]
        return np.abs((x * np.roll(y, -1, 1) - y * np.roll(x, -1, 1)).sum(axis=1)) / 2
    total = np.zeros(len(p))
    for a, b, c, d in TETRAHEDRA[base(kind)]:
        volume = np.einsum("ij,ij->i", np.cross(p[:, b] - p[:, a], p[:, c] - p[:, a]), p[:, d] - p[:, a]) / 6
        assert base(kind) in ("wedge", "hexahedron") or np.all(volume < 0), f"{kind}: base not turned"
        total += np.abs(volume)
    first = {"wedge": 3, "hexahedron": 4}.get(base(kind))
    if first:
        side = 2 if first == 3 else 3
        up = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, side] - p[:, 0]), p[:, first] - p[:, 0])
        assert np.all(up < 0), f"{kind}: base not turned"
    return total


def check_file(path, want):
    """The list of what was compared; raises AssertionError on a difference."""
    done = []
    partial = [n for n, f in want["fields"].items() if "cells" in f and len(f["cells"]) < len(want["cells"])]
    copy = path.with_suffix(".meshio.med")
    shutil.copyfile(path, copy)
    with h5py.File(copy, "r+") as f:
        for name in partial:
            del f["CHA"][name]
    mesh = meshio.read(copy, file_format="med")
    points = mesh.points
    order = np.lexsort(np.round(points, 9).T[::-1])
    expected = np.array(sorted(map(tuple, want["points"])), float)
    assert near(points[order], expected), "coordinates"
    done.append(f"{len(points)} nodes")

    assert {c.type: len(c.data) for c in mesh.cells} == {k: v[0] for k, v in want["cells"].items()}, "cells"
    for block in mesh.cells:
        at = points[block.data]
        for k, (a, b) in enumerate(MIDDLES.get(block.type, [])):
            middle = at[:, CORNERS[base(block.type)] + k]
            assert near(middle, (at[:, a - 1] + at[:, b - 1]) / 2), f"{block.type}: middle {k}"
        assert near(measure(block.type, at).sum(), want["cells"][block.type][1]), f"{block.type}: measure"
        done.append(f"{len(block.data)} {block.type}")

    with h5py.File(path) as f:
        version = [int(f["INFOS_GENERALES"].attrs[k]) for k in ("MAJ", "MIN", "REL")]
        assert version == [3, 0, 0], "version"
        assert sorted(f["CHA"]) == sorted(want["fields"]), "field names"
        for name, field in want["fields"].items():
            group = f["CHA"][name]
            stored = group.attrs["NOM"].decode()
            names = [stored[i:i + 16].strip() for i in range(0, len(stored), 16)]
            assert names == list(field["components"]), f"{name}: components"
            assert group.id.get_create_plist().get_link_creation_order() == 3, f"{name}: creation order"
            coefficients = list(field["components"].values())
            if field["on"] == "nodes":
                got = np.asarray(mesh.point_data[name]).reshape(len(points), -1)
                held = ~np.isnan(got[:, 0])
                assert held.sum() == field.get("nodes", len(points)), f"{name}: nodes held"
                if "where_y" in field:
                    assert near(points[held][:, 1], np.full(held.sum(), field["where_y"])), f"{name}: where"
                ref = np.stack([linear(c, points[held]) for c in coefficients], axis=1)
                assert near(got[held], ref), f"{name}: values"
                done.append(f"{name}: {held.sum()} nodes x {len(names)}")
                continue
            seen = {}
            (step,) = group.values()
            for k, block in enumerate(mesh.cells):
                code, at = CODES[block.type], points[block.data]
                support = {"elements": "MAI.", "nodes of elements": "NOE."}[field["on"]] + code
                if support not in step:
                    continue
                if field["on"] == "elements":
                    at = centroid(block.type, at)
                ref = np.stack([linear(c, at) for c in coefficients])
                raw = step[support]["MED_NO_PROFILE_INTERNAL"]["CO"][()]
                assert near(raw.reshape(ref.shape), ref), f"{name}: {code} values"
                if field["on"] == "elements" and name not in partial:
                    column = np.asarray(mesh.cell_data[name][k]).reshape(ref.T.shape)
                    assert near(column, ref.T), f"{name}: {code} values, meshio"
                seen[block.type] = len(at)
            assert len(step) == len(seen), f"{name}: supports {list(step)}"
            assert sorted(seen) == sorted(field["cells"]), f"{name}: supports {sorted(seen)}"
            done.append(f"{name}: {field['on']} of {seen}")
    return done


def centroid(kind, at):
    corners = at[:, :CORNERS[base(kind)]]
    if kind == "pyramid":
        return 0.75 * corners[:, :4].mean(axis=1) + 0.25 * corners[:, 4]
    return corners.mean(axis=1)


def run_case(case, engine, out):
    source = HERE / f"{case['id']}.dgibi"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    row = {"id": case["id"], "sha256": digest}
    assert digest == case["sha256"], "input differs from the manifest"
    oracle = subprocess.run([ORACLE, source, out / "oracle" / case["id"]], capture_output=True, text=True)
    row["oracle"] = {"exit": oracle.returncode, "status": "BLOQUE" if oracle.returncode == 77 else "run"}
    assert oracle.returncode in (0, 77), f"official launcher: exit {oracle.returncode}"
    work = out / "engine" / case["id"]
    work.mkdir(parents=True)
    run = subprocess.run([engine, source], cwd=work, capture_output=True, text=True, timeout=60)
    row["engine_exit"] = run.returncode
    row["files"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(work.iterdir())}
    assert sorted(row["files"]) == case["files"], f"files {sorted(row['files'])}"
    if "error" in case:
        lines = run.stdout.splitlines()
        row["message"] = " ".join(x.strip() for x in lines[-2:])
        assert run.returncode == 1 and case["error"] in row["message"], row["message"]
    else:
        assert run.returncode == 0, run.stdout
    for name, value in case.get("metrics", {}).items():
        got = re.search(rf"^ *GBM {name} = +(\S+)", run.stdout, re.M)
        assert got and near(float(got[1]), value), f"metric {name}: {got and got[1]}"
    if "med" in case:
        row["compared"] = check_file(work / case["files"][0], case["med"])
    return row


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    engine, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    if out.exists() and any(out.iterdir()):
        sys.exit(f"not empty: {out}")
    out.mkdir(parents=True, exist_ok=True)
    cases = json.loads((HERE / "manifest.json").read_text())["cases"]
    listed, present = {c["id"] for c in cases}, {p.stem for p in HERE.glob("*.dgibi")}
    if listed != present:
        sys.exit(f"manifest and files differ: {listed ^ present}")
    rows, failed = [], 0
    for case in cases:
        try:
            row = {**run_case(case, engine, out), "verdict": "PASS"}
        except Exception as e:
            row, failed = {"id": case["id"], "verdict": "FAIL", "why": repr(e)}, failed + 1
        rows.append(row)
        print(row["verdict"], case["id"], row.get("why", ""), "; ".join(row.get("compared", [])), sep="\t")
    blocked = sum(r.get("oracle", {}).get("exit") == 77 for r in rows)
    report = {
        "scope": "interoperability only, no Cast3M comparison",
        "engine_sha256": hashlib.sha256(engine.read_bytes()).hexdigest(),
        "engine_version": subprocess.run([engine, "--version"], capture_output=True, text=True).stdout.strip(),
        "readers": {"meshio": meshio.__version__, "h5py": h5py.__version__,
                    "hdf5": h5py.version.hdf5_version, "numpy": np.__version__},
        "passed": len(rows) - failed, "failed": failed, "oracle_blocked": blocked, "cases": rows,
    }
    (out / "results.json").write_text(json.dumps(report, indent=1, ensure_ascii=False) + "\n")
    print(f"{len(rows) - failed}/{len(rows)} PASS, oracle BLOQUE {blocked}/{len(rows)}")
    sys.exit(1 if failed else 2 if blocked else 0)


if __name__ == "__main__":
    main()
