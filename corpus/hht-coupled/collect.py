#!/usr/bin/env python3
"""Compact record of one run of run.py.

usage: collect.py RUN_DIR NAME   (RUN_DIR holds summary.json)
Writes evidence/NAME.tsv: one line per case with the oracle runner exit, the
harness stages, the number of values compared with the reference, those that
fail, the worst share of the tolerance used, and the engine's refusal."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    run, name = Path(sys.argv[1]), sys.argv[2]
    summary = json.loads((run / "summary.json").read_text())
    engine = summary["engines"]["engine"]
    lines = [f"# date\t{summary['timestamp_utc']}",
             f"# commit\t{summary['git']['commit']}\tdirty\t{summary['git']['dirty']}",
             f"# engine_sha256\t{engine['program_sha256']}",
             f"# manifest_sha256\t{summary['manifest_sha256']}",
             f"# status\t{summary['status']}",
             "case\tinput_sha256\toracle_exit\toracle_status\texecute\tinternal\toracle\t"
             "compared\tfailed\tworst_share_of_tolerance\trefusal"]
    for case in json.loads((HERE / "manifest.json").read_text())["cases"]:
        record = json.loads((run / case["id"] / "result.json").read_text())
        first = record["runs"]["oracle"]
        checks = [c for c in record["checks"] if c["check"] == "engine_vs_analytical"]
        shares = [c["abs_diff"] / (c["atol"] + c["rtol"] * max(abs(c["left"]), abs(c["right"])))
                  for c in checks if c.get("abs_diff")]
        refusal = ""
        if case.get("expected_error"):
            out = (run / case["id"] / "engine.stdout.log").read_text("latin-1").splitlines()
            at = next(i for i, x in enumerate(out) if x.startswith(" ***** ERREUR"))
            refusal = " | ".join(x.strip() for x in out[at:at + 2])
        stages = record["stages"]
        lines.append("\t".join(str(x) for x in (
            case["id"], record["input_sha256"], first.get("runner_exit_code"), first.get("status"),
            stages["execute"], stages["internal_assertions"], stages["oracle_numeric_compare"],
            len(checks), sum(c["status"] != "PASS" for c in checks),
            f"{max(shares, default=0.0):.2e}", refusal)))
    (HERE / "evidence").mkdir(exist_ok=True)
    (HERE / "evidence" / f"{name}.tsv").write_text("\n".join(lines) + "\n")


main()
