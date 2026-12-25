#!/usr/bin/env python3
"""`harness/compare.py` on this corpus, unchanged (official launcher first, then
the engine). Same arguments and exit codes, plus `--archive FILE` for a compact
record. Each input must have the sha256 of the manifest before and after the
run, and both the launcher and the engine must have read it."""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent.parent / "harness")]
sys.dont_write_bytecode = True

from analytical import REFERENCES  # noqa: E402
from compare import main  # noqa: E402
from generate import build, references  # noqa: E402

EXPECTED = references()
REFERENCES["depi_support"] = lambda p: {k: (v["value"],) for k, v in EXPECTED[p["case"]].items()}
MANIFEST = HERE / "manifest.json"


def check_inputs():
    wrong = [n for n, c in build().items() if not (HERE / n).is_file() or (HERE / n).read_text() != c]
    cases = json.loads(MANIFEST.read_text())["cases"]
    digest = {c["id"]: hashlib.sha256((HERE / c["path"]).read_bytes()).hexdigest() for c in cases}
    wrong += [c["path"] for c in cases if digest[c["id"]] != c["sha256"]]
    if wrong:
        sys.exit(f"inputs differ from generate.py or the manifest: {wrong}")
    return digest


def compact(run_dir, digest):
    summary = json.loads((run_dir / "summary.json").read_text())
    rows = []
    for name, sha256 in digest.items():
        record = json.loads((run_dir / name / "result.json").read_text())
        answer = json.loads((run_dir / name / "oracle.runner.stdout.log").read_text())
        # The launcher names its input but does not hash it when blocked.
        given = hashlib.sha256(Path(answer["input"]).read_bytes()).hexdigest()
        if record["input_sha256"] != sha256 or given != sha256:
            sys.exit(f"{name}: the launcher or the engine was given another input")
        text = (run_dir / name / "engine.stdout.log").read_text(errors="replace").splitlines()
        at = next((i for i, line in enumerate(text) if "ERREUR" in line), None)
        rows.append({
            "id": name, "input_sha256": sha256, "oracle": answer["status"],
            "execute": record["stages"]["execute"],
            "internal_assertions": record["stages"]["internal_assertions"],
            "printed": [line.strip() for line in text if line.strip().startswith("GBM ")],
            "diagnostic": [] if at is None else [line.strip() for line in text[at:at + 2]]})
    engine = summary["engines"]["engine"]
    return {"git": summary["git"], "timestamp_utc": summary["timestamp_utc"],
            "engine": {k: engine.get(k) for k in ("version", "program_sha256")},
            "manifest_sha256": summary["manifest_sha256"], "stage_counts": summary["stage_counts"],
            "cases": rows}


if __name__ == "__main__":
    digest = check_inputs()
    args, archive = sys.argv[1:], None
    if "--archive" in args:
        at = args.index("--archive")
        archive = Path(args[at + 1])
        del args[at:at + 2]
    evidence = Path(args[args.index("--evidence-dir") + 1])
    before = set(evidence.glob("*"))
    status = main(["--manifest", str(MANIFEST), *args])
    (run_dir,) = set(evidence.glob("*")) - before
    record = compact(run_dir, digest)
    check_inputs()
    if archive:
        archive.write_text(json.dumps(record, separators=(",", ":")).replace('{"id":', '\n{"id":') + "\n")
    sys.exit(status)
