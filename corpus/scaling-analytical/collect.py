#!/usr/bin/env python3
"""Judge one harness run and write compact evidence.

Usage: collect.py RUN_DIR OUT.json
compare.py judges `references` only. This adds `field_references`, which
holds the mesh sizes and the field invariants. Every manifest case stays in the
denominator. Exit: 0 all pass, 1 any failure, 2 nothing failed but blocked.
"""
import hashlib
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def within(a, ref):
    return (a is not None and math.isfinite(a) and abs(a - ref["value"])
            <= ref["atol"] + ref["rtol"] * max(abs(a), abs(ref["value"])))


def judge_side(case, record, side):
    """(status, misses) of one side of one case."""
    run = (record.get("runs") or {}).get(side)
    if not run or run.get("blocked") or run.get("status") == "blocked":
        return "BLOCKED", {}
    got = run.get("metrics", {})
    refs = {**case["references"], **case["field_references"]}
    misses = {m: {"got": got.get(m), "want": r["value"]}
              for m, r in refs.items() if not within(got.get(m), r)}
    if not run.get("ok"):
        return "FAIL", misses
    return ("FAIL" if misses else "PASS"), misses


def collect(cases, run_dir):
    out = []
    for case in cases:
        record = json.loads((run_dir / case["id"] / "result.json").read_text())
        row = {"id": case["id"], "input_sha256": record["input_sha256"],
               "mesh": case["mesh"], "harness_status": record["status"],
               "values": len(case["references"])
               + len(case["field_references"])}
        for side in ("oracle", "engine"):
            status, misses = judge_side(case, record, side)
            run = (record.get("runs") or {}).get(side) or {}
            row[side] = {"status": status, "reason": run.get("reason"),
                         "misses": misses}
        samples = (record.get("timing") or {}).get("engine") or {}
        row["engine_single_sample"] = samples.get("samples")
        if record["input_sha256"] != case["sha256"]:
            row["engine"]["status"] = "FAIL"
        out.append(row)
    return out


def main(argv):
    run_dir, out = Path(argv[0]), Path(argv[1])
    manifest = HERE / "manifest.json"
    summary = json.loads((run_dir / "summary.json").read_text())
    rows = collect(json.loads(manifest.read_text())["cases"], run_dir)
    states = [r[s]["status"] for r in rows for s in ("oracle", "engine")]
    failed = "FAIL" in states or any(r["harness_status"] == "FAIL"
                                     for r in rows)
    out.write_text(json.dumps({
        "manifest_sha256": hashlib.sha256(manifest.read_bytes()).hexdigest(),
        "git": summary["git"], "engines": summary["engines"],
        "timestamp_utc": summary["timestamp_utc"],
        "cases": rows}, indent=1) + "\n")
    for side in ("oracle", "engine"):
        counts = [r[side]["status"] for r in rows]
        print(side, " ".join(f"{s}={counts.count(s)}/{len(rows)}"
                             for s in ("PASS", "FAIL", "BLOCKED")))
    return 1 if failed else 2 if "BLOCKED" in states else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
