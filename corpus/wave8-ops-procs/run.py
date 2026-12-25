#!/usr/bin/env python3
"""Oracle first, then the engine, on the same bytes.

Usage: corpus/wave8-ops-procs/run.py BINARY [--write]
`--write` records evidence/results.json.
Exit: 0 the engine passes every case (the oracle may be BLOCKED), 1 otherwise.
"""
import hashlib
import json
import math
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BANNER = re.compile(r"^\s*\*{3,}\s*(?:ERREUR|ERROR)\b")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def labelled(stdout, label):
    """Tokens after `label` on the only output line that starts with it."""
    hits = [line.split()[1:] for line in stdout.splitlines()
            if not line.lstrip().startswith("$") and line.split()[:1] == [label]]
    if len(hits) != 1:
        raise ValueError(f"{label}: {len(hits)} lines")
    return hits[0]


def check_vectors(spec, work):
    """Arrow shafts of the picture, in units of the reference line, which is horizontal."""
    text = (work / spec["file"]).read_text()
    lines = [(colour, [tuple(map(float, p.split(","))) for p in points.split()]) for colour, points in
             re.findall(r'stroke="([^"]+)" points="([^"]+)"', text)]
    if len({colour for colour, _ in lines}) != spec["colours"]:
        raise ValueError(f"colours: {sorted({colour for colour, _ in lines})}")
    shafts = [points for _, points in lines if len(points) == 3]
    level = [p for _, p in lines if len(p) == 2 and p[0][1] == p[1][1]]
    scale = max(abs(p[1][0] - p[0][0]) for p in level) / spec["reference_length"]
    got = [((p[1][0] - p[0][0]) / scale, (p[0][1] - p[1][1]) / scale) for p in shafts]
    if len(got) != len(spec["arrows"]) or not all(
            math.dist(g, w) <= spec["atol"] for g, w in zip(got, spec["arrows"])):
        raise ValueError(f"arrows: got {got}")


def judge(case, work, stdout, stderr, code):
    text = stdout + "\n" + stderr
    if "panicked at" in text or code < 0 or code >= 101:
        raise ValueError(f"crash (exit {code})")
    banners = [line.strip() for line in text.splitlines() if BANNER.match(line)]
    error = case.get("expected_error")
    if error:
        want = f"***** ERREUR ***** {error['category']} dans l'operateur {error['operator']} "
        if code == 0 or len(banners) != 1 or not banners[0].startswith(want):
            raise ValueError(f"wanted {want!r}, got exit {code} and {banners}")
        if any(line.split()[:1] == [error["forbidden_label"]] for line in stdout.splitlines()):
            raise ValueError("the engine ran past the error")
        return
    if code != 0 or banners:
        raise ValueError(f"exit {code}: {banners}")
    for label in case.get("expected_markers", []):
        labelled(stdout, label)
    for check in case.get("checks", []):
        label, wanted = check["label"], check["values"]
        got = [float(t) for t in labelled(stdout, label)]
        if len(got) != len(wanted) or not all(
                abs(g - w) <= check["rtol"] * abs(w) + check["atol"] for g, w in zip(got, wanted)):
            raise ValueError(f"{label}: got {got}, wanted {wanted}")
    for label, wanted in case.get("words", {}).items():
        if labelled(stdout, label) != wanted:
            raise ValueError(f"{label}: got {labelled(stdout, label)}, wanted {wanted}")
    for name, wanted in case.get("files", {}).items():
        if (work / name).read_bytes() != wanted.encode():
            raise ValueError(f"{name}: got {(work / name).read_bytes()!r}")
    if "vectors" in case:
        check_vectors(case["vectors"], work)


def run_case(binary, case):
    source = (HERE / case["path"]).read_bytes()
    if sha(source) != case["sha256"]:
        sys.exit(f"{case['id']}: input differs from the manifest")
    with tempfile.TemporaryDirectory(prefix="w8-") as temp:
        work = Path(temp) / "work"
        work.mkdir()
        copy = work / case["path"]
        copy.write_bytes(source)
        oracle = subprocess.run(
            [str(REPO / "scripts/run_cast3m_oracle.sh"), str(copy), str(Path(temp) / "oracle")],
            capture_output=True, text=True)
        run = subprocess.run([str(binary), copy.name], cwd=work, capture_output=True, text=True, timeout=60)
        try:
            judge(case, work, run.stdout, run.stderr, run.returncode)
            # Such a case only claims that its input runs: never a PASS.
            verdict, reason = "ACCEPTANCE_ONLY" if case.get("expected_acceptance") else "PASS", ""
        except (ValueError, OSError) as failure:
            verdict, reason = "FAIL", str(failure)
    oracle_word = "BLOCKED" if oracle.returncode == 77 else f"UNCHECKED exit {oracle.returncode}"
    return {"id": case["id"], "input_sha256": case["sha256"],
            "oracle": {"verdict": oracle_word, "runner_exit": oracle.returncode},
            "engine": {"verdict": verdict, "reason": reason, "exit": run.returncode, "stdout": run.stdout}}


def main():
    binary = Path(sys.argv[1]).resolve()
    manifest = json.loads((HERE / "manifest.json").read_text())
    with ThreadPoolExecutor(4) as pool:
        results = list(pool.map(lambda case: run_case(binary, case), manifest["cases"]))
    for r in results:
        print(f"{r['id']:28} oracle={r['oracle']['verdict']:8} engine={r['engine']['verdict']} {r['engine']['reason']}")
    failed = sum(r["engine"]["verdict"] == "FAIL" for r in results)
    accepted = sum(r["engine"]["verdict"] == "ACCEPTANCE_ONLY" for r in results)
    blocked = sum(r["oracle"]["verdict"] == "BLOCKED" for r in results)
    print(f"engine {len(results) - failed - accepted}/{len(results)} PASS, {accepted} ACCEPTANCE_ONLY, "
          f"{failed} FAIL, oracle {blocked} BLOCKED, 0 compared")
    if "--write" in sys.argv:
        (HERE / "evidence").mkdir(exist_ok=True)
        record = {"binary_sha256": sha(binary.read_bytes()),
                  "scope": "analytical checks only; no Cast3M comparison", "cases": results}
        (HERE / "evidence/results.json").write_text(json.dumps(record, indent=2) + "\n")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
