#!/usr/bin/env python3
"""Table of the metrics of two runs of harness/compare.py on this corpus.

usage: table.py RUN_BEFORE RUN_AFTER (the directories that hold summary.json)"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(run):
    return {f.parent.name: json.loads(f.read_text()) for f in Path(run).glob("*/result.json")}


def metrics(record):
    return {c["metric"]: c for c in record["checks"] if c["check"] == "engine_vs_analytical"}


def main():
    before, after = map(load, sys.argv[1:3])
    print("cas", "mesure", "reference", "avant", "ecart_avant", "apres", "ecart_apres", sep="\t")
    for case in json.loads((HERE / "manifest.json").read_text())["cases"]:
        old, new = before[case["id"]], after[case["id"]]
        if new["expected_error"]:
            verdicts = [r["stages"]["internal_assertions"] for r in (old, new)]
            print(case["id"], "refus", "diagnostic", verdicts[0], "", verdicts[1], "", sep="\t")
            continue
        for metric, check in metrics(new).items():
            cells = [repr(check["right"])]
            for c in (metrics(old).get(metric, {}), check):
                found = "abs_diff" in c
                cells += [repr(c["left"]), f"{c['abs_diff']:.1e}"] if found else ["pas de resultat", ""]
            print(case["id"], metric, *cells, sep="\t")


main()
