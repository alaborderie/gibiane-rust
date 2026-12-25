#!/usr/bin/env python3
"""Judge interior points, reactions, fields and sensitivity witnesses.

Usage: check_fields.py RUN_DIR [--side engine|oracle]
RUN_DIR is the evidence directory written by harness/compare.py. compare.py
only judges `references`; this adds `field_references` from the same run.

Exit: 0 all pass, 1 any failure, 2 a side did not run (blocked).
"""
import argparse
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def within(a, b, ref):
    return (math.isfinite(a) and math.isfinite(b)
            and abs(a - b) <= ref["atol"] + ref["rtol"] * max(abs(a), abs(b)))


def all_refs(case):
    return {**case["references"], **case["field_references"]}


def judge(cases, metrics):
    """Return (failures, checked, witnesses).

    `metrics` maps case id to the metrics that run printed. A witness compares
    a variant's output with the base reference: it must differ exactly when the
    closed forms differ, so a run that ignored the changed parameter fails.
    """
    failures, checked, witnesses = [], 0, []
    bases = {c["family"]: c for c in cases if c["variant"] == "base"}
    for case in cases:
        got = metrics[case["id"]]
        base = all_refs(bases[case["family"]])
        moved = []
        for name, ref in all_refs(case).items():
            checked += 1
            if name not in got:
                failures.append(f"{case['id']} {name}: missing")
                continue
            if not within(got[name], ref["value"], ref):
                failures.append(f"{case['id']} {name}: got {got[name]!r}, "
                                f"want {ref['value']!r} {ref['unit']}")
            if case["variant"] == "base":
                continue
            expect = not within(ref["value"], base[name]["value"], ref)
            seen = not within(got[name], base[name]["value"], ref)
            if seen != expect:
                failures.append(f"{case['id']} {name}: witness expected "
                                f"{'a change' if expect else 'no change'}")
            if expect and seen:
                moved.append(name)
        if case["variant"] != "base":
            if not moved:
                failures.append(f"{case['id']}: no metric moved from base")
            witnesses.append({"case": case["id"],
                              "changed_parameter": case["changed_parameter"],
                              "moved": moved})
    return failures, checked, witnesses


def read_metrics(run_dir, cases, side):
    """Metrics per case id, or None with the first reason a side is absent."""
    out = {}
    for case in cases:
        record = json.loads((run_dir / case["id"] / "result.json").read_text())
        if record["input_sha256"] != case["sha256"]:
            return None, f"{case['id']}: run used another input"
        run = (record.get("runs") or {}).get(side)
        if not run or not run.get("ok"):
            why = run.get("reason") if run else "no run"
            return None, f"{case['id']}: {side} unusable: {why}"
        out[case["id"]] = run["metrics"]
    return out, ""


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("--side", choices=("engine", "oracle"), default="engine")
    opts = ap.parse_args(argv)
    cases = json.loads((HERE / "manifest.json").read_text())["cases"]
    metrics, why = read_metrics(opts.run_dir, cases, opts.side)
    if metrics is None:
        print(f"BLOCKED {why}")
        return 2
    failures, checked, witnesses = judge(cases, metrics)
    for w in witnesses:
        print(f"witness {w['case']} ({w['changed_parameter']}): "
              f"moved {' '.join(w['moved'])}")
    for line in failures:
        print(f"FAIL {line}")
    print(f"{'FAIL' if failures else 'PASS'} side={opts.side} "
          f"cases={len(cases)} values={checked} failures={len(failures)}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
