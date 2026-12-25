#!/usr/bin/env python3
"""Official oracle runner first on every input, then the engine, on the same
files. The harness has no closed form for these cases, hence this runner; it
reads listings with the harness.

Usage: run.py [ENGINE [EVIDENCE_DIR]]   (default: target/release/gibiane)
Exit: 0 PASS, 1 FAIL, 2 BLOCKED (engine agrees with the closed forms but an
oracle run is missing). Nothing is deleted or overwritten.

A negative case passes only on the error it declares, reported once: the engine
by the diagnostic of the manifest, Cast3M by an error line that names the
operator. Any other or further error on either stream, a crash, a timeout or a
success is a FAIL. The streams stay apart, since only stdout may hold a `MESS`
of a quantity named ERREUR.
"""
import datetime
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "harness"))
from compare import RUNNER_EXITS, crash_reason, diagnostic_problem  # noqa: E402
from parse_output import parse_output  # noqa: E402

BLOCKED_EXIT = 77


def close(a, b, ref):
    return abs(a - b) <= ref["atol"] + ref["rtol"] * max(abs(a), abs(b))


def judge_values(case, out, err):
    """Problems of the listing of a run that must succeed."""
    listing = parse_output(out, err)
    problems = [f"error reported: {e}" for e in listing["errors"]] + listing["problems"]
    if not listing["completed"]:
        problems.append("end marker missing")
    for name, ref in case["references"].items():
        value = listing["metrics"].get(name)
        if value is None or not close(value, ref["value"], ref):
            problems.append(f"{name}: got {value}, expected {ref['value']}")
    return problems


def extra_errors(out, err):
    """Problems of a refusal that reports more than one error."""
    errors = parse_output(out, err)["errors"]
    return [f"{len(errors)} errors reported: {errors}"] if len(errors) > 1 else []


def judge_engine(case, out, err, code):
    """Problems of one engine run; `code` is None after a timeout."""
    crash = crash_reason({"exit_code": code, "timed_out": code is None,
                          "panicked": "panicked at" in out + err})
    if crash:
        return [crash]
    expected = 1 if case.get("expected_error") else 0
    problems = [] if code == expected else [f"exit code {code}, expected {expected}"]
    if not expected:
        return problems + judge_values(case, out, err)
    wrong = diagnostic_problem(case, *(s.encode("latin-1", "replace") for s in (out, err)))
    return problems + ([wrong] if wrong else []) + extra_errors(out, err)


def judge_oracle(case, code, out):
    """Verdict and problems of one run of the oracle runner, from its evidence."""
    try:
        result = json.loads((out / "result.json").read_text())
        status = result["status"]
        if status == "blocked" and code == BLOCKED_EXIT:
            return "BLOCKED", [result["reason"]]
        if RUNNER_EXITS[status] != code:
            raise ValueError(f"status {status!r}")
        streams = [Path(result[k]).read_text(encoding="latin-1") for k in ("stdout_log", "stderr_log")]
    except (OSError, ValueError, KeyError, TypeError) as exc:
        return "FAIL", [f"oracle runner exit {code}, unusable result: {exc!r}"]
    problems = [] if result.get("oracle_verified") is True else ["oracle not verified"]
    expected = "cast3m_error" if case.get("expected_error") else "ok"
    if status != expected:
        problems.append(f"Cast3M run: {status}, expected {expected}")
    if not case.get("expected_error"):
        problems += judge_values(case, *streams)
    else:
        errors, operator = parse_output(*streams)["errors"], case["expected_operator"]
        if not any(operator in re.findall(r"\w+", line.upper()) for line in errors):
            problems.append(f"no error names {operator}: {errors}")
        problems += extra_errors(*streams)
    return "FAIL" if problems else "PASS", problems


def main(argv):
    engine = Path(argv[0]) if argv else ROOT / "target/release/gibiane"
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    evidence = Path(argv[1]) if len(argv) > 1 else ROOT / "target/harmonic" / stamp
    evidence.mkdir(parents=True)
    cases = [c for name in ("manifest.json", "negative.json")
             for c in json.loads((HERE / name).read_text())["cases"]]

    oracle = {}
    for case in cases:
        path, out = HERE / case["path"], evidence / "oracle" / case["id"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == case["sha256"], path
        code = subprocess.run([ROOT / "scripts/run_cast3m_oracle.sh", path, out],
                              capture_output=True).returncode
        oracle[case["id"]] = judge_oracle(case, code, out)

    records, statuses = [], []
    for case in cases:
        try:
            run = subprocess.run([engine, HERE / case["path"]], capture_output=True, timeout=60,
                                 encoding="utf-8", errors="replace")
            out, err, code = run.stdout, run.stderr, run.returncode
        except subprocess.TimeoutExpired:
            out, err, code = "", "", None
        for stream, text in (("stdout", out), ("stderr", err)):
            (evidence / f"{case['id']}.engine.{stream}.log").write_text(text)
        problems = judge_engine(case, out, err, code)
        status, why = oracle[case["id"]]
        records.append({"id": case["id"], "input_sha256": case["sha256"],
                        "engine": "FAIL" if problems else "PASS", "engine_problems": problems,
                        "oracle": status, "oracle_problems": why})
        statuses += [records[-1]["engine"], status]
        print(f"{case['id']:32} engine={records[-1]['engine']} oracle={status} {'; '.join(problems + why)}")
    (evidence / "summary.json").write_text(json.dumps(records, indent=1) + "\n")
    print(f"evidence: {evidence}")
    return 1 if "FAIL" in statuses else 2 if "BLOCKED" in statuses else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
