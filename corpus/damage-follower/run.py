#!/usr/bin/env python3
"""`harness/compare.py` on this corpus, unchanged (official launcher first, then
the engine). Same arguments and exit codes, plus `--archive FILE` for a compact
record with the sha256 of the engine and of each input. Refuses inputs that
`generate.py` does not write."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent.parent / "harness")]
sys.dont_write_bytecode = True

from analytical import REFERENCES  # noqa: E402
from compare import main  # noqa: E402
from generate import build, cases  # noqa: E402

EXPECTED = {name: case.refs for name, case in cases()}
REFERENCES["damage_follower"] = lambda p: {k: (v["value"],) for k, v in EXPECTED[p["case"]].items()}


def compact(run_dir):
    summary = json.loads((run_dir / "summary.json").read_text())
    rows = []
    for case in json.loads((HERE / "manifest.json").read_text())["cases"]:
        record = json.loads((run_dir / case["id"] / "result.json").read_text())
        answer = json.loads((run_dir / case["id"] / "oracle.runner.stdout.log").read_text())
        checks = [c for c in record["checks"] if c["check"] == "engine_vs_analytical"]
        text = (run_dir / case["id"] / "engine.stdout.log").read_text(errors="replace").splitlines()
        at = next((i for i, line in enumerate(text) if "ERREUR" in line), None)
        rows.append({
            "id": case["id"], "input_sha256": record["input_sha256"], "oracle": answer["status"],
            "execute": record["stages"]["execute"],
            "internal_assertions": record["stages"]["internal_assertions"],
            "values": {c["metric"]: [c["left"], c["right"], c["status"]] for c in checks if "left" in c},
            "diagnostic": [] if at is None else [line.strip() for line in text[at:at + 2]]})
    engine = summary["engines"]["engine"]
    return {"git": summary["git"], "timestamp_utc": summary["timestamp_utc"],
            "engine": {k: engine.get(k) for k in ("version", "program_sha256")},
            "manifest_sha256": summary["manifest_sha256"], "stage_counts": summary["stage_counts"],
            "cases": rows}


if __name__ == "__main__":
    wrong = [n for n, c in build().items() if not (HERE / n).is_file() or (HERE / n).read_text() != c]
    if wrong:
        sys.exit(f"inputs differ from generate.py: {wrong}")
    args, archive = sys.argv[1:], None
    if "--archive" in args:
        at = args.index("--archive")
        archive = Path(args[at + 1])
        del args[at:at + 2]
    evidence = Path(args[args.index("--evidence-dir") + 1])
    before = set(evidence.glob("*"))
    status = main(["--manifest", str(HERE / "manifest.json"), *args])
    (run_dir,) = set(evidence.glob("*")) - before
    if archive:
        archive.write_text(json.dumps(compact(run_dir), separators=(",", ":")).replace('{"id":', '\n{"id":') + "\n")
    sys.exit(status)
