#!/usr/bin/env python3
"""Oracle first, then the engine, on the same bytes; then check.py.

Usage: corpus/wave8-io-vis/run.py BINARY [--write]
`--write` records evidence/results.json.
Exit: 0 the engine passes every case (the oracle may be BLOCKED), 1 otherwise.
"""
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))
import check as checks  # noqa: E402

BANNER = re.compile(r"^\s*\*{3,}\s*(?:ERREUR|ERROR)\b")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def judge(case, run, work, used):
    text = run.stdout + "\n" + run.stderr
    if "panicked at" in text or run.returncode < 0 or run.returncode >= 101:
        raise ValueError(f"crash (exit {run.returncode})")
    banners = [line.strip() for line in text.splitlines() if BANNER.match(line)]
    error = case.get("expected_error")
    if error:
        want = f"***** ERREUR ***** {error['category']} dans l'operateur {error['operator']} "
        if run.returncode == 0 or len(banners) != 1 or not banners[0].startswith(want):
            raise ValueError(f"wanted {want!r}, got exit {run.returncode} and {banners}")
        if any(line.split()[:1] == ["MARK"] for line in run.stdout.splitlines()):
            raise ValueError("went on after the refusal")
        return
    if run.returncode != 0 or banners:
        raise ValueError(f"exit {run.returncode}: {banners}")
    for spec in case["checks"]:
        try:
            checks.check(spec, work, run.stdout, used)
        except (ValueError, KeyError, IndexError) as failure:
            where = spec.get("file") or spec.get("label") or spec.get("stem") or spec["kind"]
            raise ValueError(f"{where}: {failure!r}") from failure


def main():
    binary = Path(sys.argv[1]).resolve()
    manifest = json.loads((HERE / "manifest.json").read_text())
    results, used = [], set()
    for case in manifest["cases"]:
        source = (HERE / case["path"]).read_bytes()
        if sha(source) != case["sha256"]:
            sys.exit(f"{case['id']}: input differs from the manifest")
        with tempfile.TemporaryDirectory(prefix="w8-") as temp:
            work = Path(temp) / "work"
            work.mkdir()
            copy = work / case["path"]
            copy.write_bytes(source)
            for data in case.get("data", []):
                shutil.copyfile(HERE / "data" / data["name"], work / data["name"])
                if sha((work / data["name"]).read_bytes()) != data["sha256"]:
                    sys.exit(f"{case['id']}: {data['name']} differs from the manifest")
            oracle = subprocess.run(
                [str(REPO / "scripts/run_cast3m_oracle.sh"), str(copy), str(Path(temp) / "oracle")],
                capture_output=True, text=True)
            run = subprocess.run([str(binary), copy.name], cwd=work, capture_output=True,
                                 text=True, timeout=120)
            try:
                judge(case, run, work, used)
                verdict, reason = "PASS", ""
            except (ValueError, OSError, subprocess.SubprocessError, ET_ERROR) as failure:
                verdict, reason = "FAIL", str(failure)[:600]
        oracle_word = "BLOCKED" if oracle.returncode == 77 else f"UNCHECKED exit {oracle.returncode}"
        results.append({"id": case["id"], "input_sha256": case["sha256"],
                        "data_sha256": {d["name"]: d["sha256"] for d in case.get("data", [])},
                        "oracle": {"verdict": oracle_word, "runner_exit": oracle.returncode},
                        "engine": {"verdict": verdict, "reason": reason, "exit": run.returncode}})
        print(f"{case['id']:22} oracle={oracle_word:8} engine={verdict} {reason}")
    failed = sum(r["engine"]["verdict"] != "PASS" for r in results)
    blocked = sum(r["oracle"]["verdict"] == "BLOCKED" for r in results)
    versions = checks.tools()
    print(f"engine {len(results) - failed}/{len(results)} PASS, oracle {blocked} BLOCKED, 0 compared")
    print("cross-checks used:", {name: versions[name] for name in sorted(used)})
    if "--write" in sys.argv:
        (HERE / "evidence").mkdir(exist_ok=True)
        record = {"binary_sha256": sha(binary.read_bytes()),
                  "checker_sha256": sha((HERE / "check.py").read_bytes()),
                  "manifest_sha256": sha((HERE / "manifest.json").read_bytes()),
                  "cross_checks": {name: versions[name] for name in sorted(used)},
                  "scope": "format and rendering checks only; no Cast3M comparison", "cases": results}
        (HERE / "evidence/results.json").write_text(json.dumps(record, indent=2) + "\n")
    sys.exit(1 if failed else 0)


ET_ERROR = checks.ET.ParseError

if __name__ == "__main__":
    main()
