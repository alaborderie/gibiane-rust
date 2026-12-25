#!/usr/bin/env python3
"""Oracle first, then the engine, on the same bytes.

Usage: corpus/wave8-fem-verify/run.py BINARY [--write]
`--write` records evidence/results.json.
Exit: 0 the engine passes every case (the oracle may be BLOCKED), 1 otherwise.
"""
import hashlib
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BANNER = re.compile(r"^\s*\*{3,}\s*(?:ERREUR|ERROR)\b")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def oracle(path):
    with tempfile.TemporaryDirectory() as tmp:
        done = subprocess.run([str(REPO / "scripts/run_cast3m_oracle.sh"), str(path), tmp],
                              capture_output=True, text=True, timeout=900)
        result = json.loads((Path(tmp) / "result.json").read_text())
    return {"exit": done.returncode, "status": result["status"], "verified": result["oracle_verified"]}


def values(stdout):
    got = {}
    for line in stdout.splitlines():
        t = line.split()
        if len(t) == 4 and t[0] == "GBM" and t[2] == "=":
            if t[1] in got:
                raise ValueError(f"{t[1]} printed twice")
            got[t[1]] = float(t[3])
    return got


def check(case, binary, path):
    done = subprocess.run([binary, str(path)], capture_output=True, text=True, timeout=900)
    banners = [line for line in done.stdout.splitlines() if BANNER.match(line)]
    if "expected_error" in case:
        wanted = case["expected_error"]
        ok = done.returncode != 0 and bool(banners) and wanted in done.stdout
        return ok, {"exit": done.returncode, "diagnostic": wanted}, {}
    if done.returncode or banners:
        return False, {"exit": done.returncode, "output": done.stdout[-600:]}, {}
    got = values(done.stdout)
    failures = {}
    for name, m in case["metrics"].items():
        if name not in got:
            failures[name] = "not printed"
        elif not abs(got[name] - m["value"]) <= m["atol"] + m["rtol"] * abs(m["value"]):
            failures[name] = {"got": got[name], "wanted": m["value"]}
    for r in case.get("ratios", []):
        ratio = got[r["of"]] / got[r["over"]]
        got[f"{r['of']}/{r['over']}"] = ratio
        if not r["min"] <= ratio <= r["max"]:
            failures[f"{r['of']}/{r['over']}"] = ratio
    return not failures, failures or {"exit": 0}, got


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    binary = str(Path(sys.argv[1]).resolve())
    manifest = json.loads((HERE / "manifest.json").read_text())
    results, failed = [], 0
    for case in manifest["cases"]:
        path = HERE / case["file"]
        data = path.read_bytes()
        if sha(data) != case["input_sha256"]:
            sys.exit(f"{case['file']}: SHA-256 differs from the manifest")
        reference = oracle(path)
        ok, detail, got = check(case, binary, path)
        failed += not ok
        print(("pass" if ok else "FAIL"), case["name"], "" if ok else detail)
        results.append({"name": case["name"], "item": case["item"], "input_sha256": case["input_sha256"],
                        "oracle": reference, "engine_pass": ok, "values": got, "detail": detail})
    print(f"{len(results) - failed}/{len(results)} passed")
    if "--write" in sys.argv[2:]:
        report = {"binary_sha256": sha(Path(binary).read_bytes()),
                  "manifest_sha256": sha((HERE / "manifest.json").read_bytes()),
                  "note": "Analytical checks only. The Cast3M oracle is BLOCKED: no parity is claimed.",
                  "passed": len(results) - failed, "total": len(results), "cases": results}
        (HERE / "evidence").mkdir(exist_ok=True)
        (HERE / "evidence/results.json").write_text(json.dumps(report, indent=1) + "\n")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
