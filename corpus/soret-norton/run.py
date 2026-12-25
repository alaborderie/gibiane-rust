#!/usr/bin/env python3
"""`harness/compare.py` on this corpus, unchanged: the official launcher first
(`BLOCKED`, exit 77, while it has no program to run), then the engine.

Without arguments: the release binary of this checkout, raw evidence in a temporary
directory, and the compact record `evidence/results.json` when there is none yet.
Arguments are those of `compare.py`, plus `--archive FILE` for the compact record.

Exit codes are those of `compare.py`: 0 when everything passes, 1 on a failure, 2
when every assertion passes but the oracle is `BLOCKED`, so that no agreement with
Cast3M is shown. Refuses inputs that `generate.py` does not write."""
import json
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path[:0] = [str(HERE), str(ROOT / "harness")]
sys.dont_write_bytecode = True

from analytical import REFERENCES  # noqa: E402
from compare import main  # noqa: E402
from generate import build, cases  # noqa: E402

EXPECTED = {name: case.refs for name, case in cases()}
REFERENCES["soret-norton"] = lambda p: {k: (v["value"],) for k, v in EXPECTED[p["case"]].items()}


def compact(run_dir):
    summary = json.loads((run_dir / "summary.json").read_text())
    rows = []
    for case in summary["cases"]:
        record = json.loads((run_dir / case["id"] / "result.json").read_text())
        answer = json.loads((run_dir / case["id"] / "oracle.runner.stdout.log").read_text())
        checks = [c for c in record["checks"] if c["check"] == "engine_vs_analytical"]
        text = (run_dir / case["id"] / "engine.stdout.log").read_text(errors="replace").splitlines()
        at = next((i for i, line in enumerate(text) if "ERREUR" in line), None)
        rows.append({
            "id": case["id"], "input_sha256": record["input_sha256"],
            "oracle": answer["status"], "oracle_exit_code": record["runs"]["oracle"]["runner_exit_code"],
            "execute": record["stages"]["execute"],
            "internal_assertions": record["stages"]["internal_assertions"],
            "values": {c["metric"]: [c["left"], c["right"], c["status"]] for c in checks if "left" in c},
            "diagnostic": [] if at is None else [line.strip() for line in text[at:at + 2]]})
    engine = summary["engines"]["engine"]
    return {"git": summary["git"], "timestamp_utc": summary["timestamp_utc"],
            "engine": {k: engine.get(k) for k in ("version", "program_sha256")},
            "manifest_sha256": summary["manifest_sha256"], "stage_counts": summary["stage_counts"],
            "cases": rows}


def take(args, option, default=None):
    """The value of an option, `args` left without it."""
    if option not in args:
        return default
    at = args.index(option)
    value = args[at + 1]
    del args[at:at + 2]
    return value


if __name__ == "__main__":
    wrong = [n for n, c in build().items() if not (HERE / n).is_file() or (HERE / n).read_text() != c]
    if wrong:
        sys.exit(f"inputs differ from generate.py: {wrong}")
    args = sys.argv[1:]
    record = HERE / "evidence" / "results.json"
    archive = take(args, "--archive", None if args or record.exists() else record)
    engine = take(args, "--engine-cmd", str(ROOT / "target" / "release" / "gibiane"))
    with tempfile.TemporaryDirectory() as scratch:
        evidence = Path(take(args, "--evidence-dir", scratch))
        evidence.mkdir(parents=True, exist_ok=True)
        before = set(evidence.glob("*"))
        status = main(["--manifest", str(HERE / "manifest.json"), "--engine-cmd", engine,
                       "--evidence-dir", str(evidence), *args])
        (run_dir,) = set(evidence.glob("*")) - before
        if archive:
            text = json.dumps(compact(run_dir), separators=(",", ":")).replace('{"id":', '\n{"id":') + "\n"
            Path(archive).parent.mkdir(parents=True, exist_ok=True)
            Path(archive).write_text(text)
    sys.exit(status)
