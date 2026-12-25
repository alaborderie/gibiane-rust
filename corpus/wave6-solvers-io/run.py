#!/usr/bin/env python3
"""Oracle first, then the engine, on the same bytes.

Usage: corpus/wave6-solvers-io/run.py BINARY [--write]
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


def labelled(stdout, label):
    """Tokens after `label` on the only output line that starts with it."""
    hits = [line.split()[1:] for line in stdout.splitlines()
            if not line.lstrip().startswith("$") and line.split()[:1] == [label]]
    if len(hits) != 1:
        raise ValueError(f"{label}: {len(hits)} lines")
    return hits[0]


def numbers(stdout, label, count):
    got = [float(t) for t in labelled(stdout, label)]
    if len(got) != count:
        raise ValueError(f"{label}: {len(got)} values, wanted {count}")
    return got


def close(got, wanted, atol, what):
    if not all(abs(g - w) <= atol for g, w in zip(got, wanted)):
        raise ValueError(f"{what}: got {got}, wanted {wanted}")


def dot(a, b, weights=None):
    return sum(x * y * w for x, y, w in zip(a, b, weights or [1.0] * len(a)))


def check_eigen(spec, stdout):
    """Q^T Q = I and Q^T K Q = diag(values), K being the reference matrix."""
    k, values, atol = spec["matrix"], spec["values"], spec["atol"]
    q = [numbers(stdout, f"VEC{i + 1}", len(values)) for i in range(len(values))]
    for i, qi in enumerate(q):
        kq = [dot(row, qi) for row in k]
        for j, qj in enumerate(q):
            same = float(i == j)
            close([dot(qj, qi)], [same], atol, f"Q^T Q {j},{i}")
            close([dot(qj, kq)], [same * values[i]], atol, f"Q^T K Q {j},{i}")


def check_pod(spec, stdout):
    snapshots, weights, atol = spec["snapshots"], spec["weights"], spec["atol"]
    kept = len(spec["modes"])
    modes = [numbers(stdout, f"MODE{k + 1}", 4) for k in range(kept)]
    coefficients = [numbers(stdout, f"COEF{k + 1}", len(snapshots)) for k in range(kept)]
    for k, mode in enumerate(modes):
        for other, reference in enumerate(spec["modes"]):
            close([abs(dot(mode, reference, weights))], [float(k == other)], atol, f"mode {k}")
            close([dot(mode, modes[other], weights)], [float(k == other)], atol, "orthonormality")
        # a_k(j) is the projection of the snapshot on the mode.
        close(coefficients[k], [dot(x, mode, weights) for x in snapshots], atol, "projection")
    error = 0.0
    for j, x in enumerate(snapshots):
        rest = [x[i] - sum(coefficients[k][j] * modes[k][i] for k in range(kept))
                for i in range(len(x))]
        error += dot(rest, rest, weights)
    # What is neglected carries exactly the energy of the omitted modes.
    total = sum(dot(x, x, weights) for x in snapshots)
    held = sum(dot(c, c) for c in coefficients)
    close([error], [0.0 if spec["exact"] else total - held], atol, "reconstruction")


def judge(case, stdout, stderr, code, work):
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
            raise ValueError("went on after the refusal")
        return
    if code != 0 or banners:
        raise ValueError(f"exit {code}: {banners}")
    for check in case.get("checks", []):
        got = numbers(stdout, check["label"], len(check["values"]))
        close(got, check["values"], check["atol"], check["label"])
    for label, wanted in case.get("words", {}).items():
        if labelled(stdout, label) != wanted:
            raise ValueError(f"{label}: got {labelled(stdout, label)}, wanted {wanted}")
    for name, start in case.get("files", {}).items():
        if not (work / name).read_text().startswith(start):
            raise ValueError(f"{name} does not start with {start!r}")
    if "eigen" in case:
        check_eigen(case["eigen"], stdout)
    if "pod" in case:
        check_pod(case["pod"], stdout)


def main():
    binary = Path(sys.argv[1]).resolve()
    manifest = json.loads((HERE / "manifest.json").read_text())
    results = []
    for case in manifest["cases"]:
        source = (HERE / case["path"]).read_bytes()
        if sha(source) != case["sha256"]:
            sys.exit(f"{case['id']}: input differs from the manifest")
        with tempfile.TemporaryDirectory(prefix="w6-") as temp:
            work = Path(temp) / "work"
            work.mkdir()
            copy = work / case["path"]
            copy.write_bytes(source)
            oracle = subprocess.run(
                [str(REPO / "scripts/run_cast3m_oracle.sh"), str(copy), str(Path(temp) / "oracle")],
                capture_output=True, text=True)
            run = subprocess.run([str(binary), copy.name], cwd=work, capture_output=True,
                                 text=True, timeout=60)
            try:
                judge(case, run.stdout, run.stderr, run.returncode, work)
                verdict, reason = "PASS", ""
            except (ValueError, OSError) as failure:
                verdict, reason = "FAIL", str(failure)
        oracle_word = "BLOCKED" if oracle.returncode == 77 else f"UNCHECKED exit {oracle.returncode}"
        results.append({"id": case["id"], "input_sha256": case["sha256"],
                        "oracle": {"verdict": oracle_word, "runner_exit": oracle.returncode},
                        "engine": {"verdict": verdict, "reason": reason, "exit": run.returncode,
                                   "stdout": run.stdout}})
        print(f"{case['id']:22} oracle={oracle_word:8} engine={verdict} {reason}")
    failed = sum(r["engine"]["verdict"] != "PASS" for r in results)
    blocked = sum(r["oracle"]["verdict"] == "BLOCKED" for r in results)
    print(f"engine {len(results) - failed}/{len(results)} PASS, oracle {blocked} BLOCKED, 0 compared")
    if "--write" in sys.argv:
        (HERE / "evidence").mkdir(exist_ok=True)
        record = {"binary_sha256": sha(binary.read_bytes()),
                  "scope": "analytical checks only; no Cast3M comparison", "cases": results}
        (HERE / "evidence/results.json").write_text(json.dumps(record, indent=2) + "\n")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
