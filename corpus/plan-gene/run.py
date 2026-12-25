#!/usr/bin/env python3
"""Official launcher first, then the engine, on the same bytes.

Usage: corpus/plan-gene/run.py [BINARY] [--write]
BINARY defaults to target/release/gibiane. `--write` records
evidence/results.json. Refuses inputs that `generate.py` does not write.
Exit: 0 when the engine passes every case, 1 otherwise. A BLOCKED oracle never
counts as an agreement.
"""
import hashlib
import json
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))

from generate import build  # noqa: E402

BANNER = re.compile(r"^\s*\*{3,}\s*(?:ERREUR|ERROR)\b")
VALUE = re.compile(r"^\s*GBM (\w+) =\s*(\S+)\s*$")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def judge(case, run):
    """Reason of a failure or "", and the values with their verdicts."""
    text = (run.stdout + "\n" + run.stderr).splitlines()
    if any("panicked at" in line for line in text) or run.returncode < 0 or run.returncode >= 101:
        return f"crash (exit {run.returncode})", {}
    banners = [" ".join(text[i:i + 2]) for i, line in enumerate(text) if BANNER.match(line)]
    ended = any(line.strip() == "GBM_END" for line in text)
    error = case.get("expected_error")
    if error:
        start = f"***** ERREUR ***** {error['category']} dans l'operateur {error['operator']} "
        met = run.returncode != 0 and not ended and len(banners) == 1
        met = met and banners[0].strip().startswith(start) and error["contains"] in banners[0]
        return ("" if met else f"wanted {start!r} with {error['contains']!r}, got {banners}"), {}
    if run.returncode != 0 or banners or not ended:
        return f"exit {run.returncode}: {banners}", {}
    found = [m.groups() for m in map(VALUE.match, text) if m]
    got = {name: float(value) for name, value in found}
    if len(found) != len(got) or got.keys() != case["references"].keys():
        return "the metrics differ from the manifest", {}
    # Written so that a NaN fails.
    values = {n: [got[n], r["value"], r["atol"], "PASS" if abs(got[n] - r["value"]) <= r["atol"] else "FAIL"]
              for n, r in case["references"].items()}
    wrong = [n for n, v in values.items() if v[3] != "PASS"]
    return (f"out of tolerance: {wrong}" if wrong else ""), values


def play(case, binary):
    source = (HERE / case["path"]).read_bytes()
    with tempfile.TemporaryDirectory(prefix="plan-gene-") as temp:
        work = Path(temp) / "work"
        work.mkdir()
        copy = work / case["path"]
        copy.write_bytes(source)
        oracle = subprocess.run([str(REPO / "scripts/run_cast3m_oracle.sh"), str(copy), str(Path(temp) / "oracle")],
                                capture_output=True, text=True)
        if copy.read_bytes() != source:
            sys.exit(f"{case['id']}: the oracle changed its input")
        run = subprocess.run([str(binary), copy.name], cwd=work, capture_output=True, text=True, timeout=60)
    reason, values = judge(case, run)
    text = (run.stdout + "\n" + run.stderr).splitlines()
    at = next((i for i, line in enumerate(text) if BANNER.match(line)), None)
    return {"id": case["id"], "input_sha256": sha(source),
            "oracle": {"verdict": "BLOCKED" if oracle.returncode == 77 else "UNCHECKED",
                       "runner_exit": oracle.returncode},
            "engine": {"verdict": "FAIL" if reason else "PASS", "reason": reason, "exit": run.returncode,
                       "diagnostic": [] if at is None else [line.strip() for line in text[at:at + 2]],
                       "values": values}}


def main():
    names = [a for a in sys.argv[1:] if a != "--write"]
    binary = Path(names[0] if names else REPO / "target/release/gibiane").resolve()
    if not binary.is_file():
        sys.exit(f"{binary} is missing: cargo build --release --locked")
    wrong = [n for n, c in build().items() if not (HERE / n).is_file() or (HERE / n).read_text() != c]
    if wrong:
        sys.exit(f"inputs differ from generate.py: {wrong}")
    manifest = (HERE / "manifest.json").read_bytes()
    with ThreadPoolExecutor(4) as pool:
        results = list(pool.map(lambda c: play(c, binary), json.loads(manifest)["cases"]))
    for r in results:
        print(f"{r['id']:26} oracle={r['oracle']['verdict']:9} engine={r['engine']['verdict']} "
              f"{r['engine']['reason']}")
    passed = sum(r["engine"]["verdict"] == "PASS" for r in results)
    blocked = sum(r["oracle"]["verdict"] == "BLOCKED" for r in results)
    values = sum(len(r["engine"]["values"]) for r in results)
    print(f"engine {passed}/{len(results)} PASS ({values} values), oracle {blocked} BLOCKED (exit 77), 0 compared")
    if "--write" in sys.argv:
        record = {"scope": "analytical checks only; no Cast3M comparison",
                  "engine_binary_sha256": sha(binary.read_bytes()), "manifest_sha256": sha(manifest),
                  "counts": {"cases": len(results), "engine_pass": passed, "oracle_blocked": blocked,
                             "values": values, "compared_with_cast3m": 0}, "cases": results}
        (HERE / "evidence").mkdir(exist_ok=True)
        text = json.dumps(record, separators=(",", ":")).replace('{"id":', '\n{"id":')
        (HERE / "evidence/results.json").write_text(text + "\n")
    sys.exit(passed != len(results))


if __name__ == "__main__":
    main()
