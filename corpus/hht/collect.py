#!/usr/bin/env python3
"""Compact, raw record of one run of run.py.

usage: collect.py RUN_DIR   (the directory that holds summary.json)
Writes evidence/results.tsv, evidence/oracle.tsv and evidence/PROVENANCE.md."""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    run = Path(sys.argv[1])
    summary = json.loads((run / "summary.json").read_text())
    values = ["case\tinput_sha256\tmetric\tengine\treference\tabs_diff\tallowed\tstatus"]
    oracle = ["case\tinput_sha256\trunner_exit\tstatus\treason"]
    for case in json.loads((HERE / "manifest.json").read_text())["cases"]:
        name, sha = case["id"], case["sha256"]
        record = json.loads((run / name / "result.json").read_text())
        assert record["input_sha256"] == sha, name
        first = record["runs"]["oracle"]
        reason = first["reason"].replace(str(HERE.parent.parent), ".")
        oracle.append(f"{name}\t{sha}\t{first.get('runner_exit_code')}\t{first.get('status')}\t{reason}")
        if case.get("expected_error"):
            lines = (run / name / "engine.stdout.log").read_text("latin-1").splitlines()
            at = next(i for i, x in enumerate(lines) if x.startswith(" ***** ERREUR"))
            said = " | ".join(x.strip() for x in lines[at:at + 2])
            values.append(f"{name}\t{sha}\trefusal\t{said}\t\t\t\t{record['stages']['internal_assertions']}")
            continue
        for c in record["checks"]:
            if c["check"] == "engine_vs_analytical":
                allowed = c["atol"] + c["rtol"] * max(abs(c["left"]), abs(c["right"]))
                values.append(f"{name}\t{sha}\t{c['metric']}\t{c['left']!r}\t{c['right']!r}\t"
                              f"{c['abs_diff']:.3e}\t{allowed:.3e}\t{c['status']}")
    engine = summary["engines"]["engine"]
    out = HERE / "evidence"
    (out / "results.tsv").write_text("\n".join(values) + "\n")
    (out / "oracle.tsv").write_text("\n".join(oracle) + "\n")
    stages = "\n".join(f"- `{k}` : {json.dumps(v)}" for k, v in summary["stage_counts"].items())
    (out / "PROVENANCE.md").write_text(f"""# Provenance

- date : {summary['timestamp_utc']}
- commit : `{summary['git']['commit']}`, arbre modifié : {summary['git']['dirty']}
- moteur SHA256 : `{engine['program_sha256']}` (profil dev)
- manifeste SHA256 : `{summary['manifest_sha256']}`
- statut du harnais : {summary['status']}

{stages}

`run.py` a lancé le lanceur officiel avant le moteur sur chaque fichier
(`oracle.tsv`). `results.tsv` donne chaque valeur brute du moteur.
""")


main()
