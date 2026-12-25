#!/usr/bin/env python3
"""Replay the three public decks. Evidence is local, including any Cast3M output."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import signal
import subprocess
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
SUITE = ROOT / "corpus/v1"
ENGINE = ROOT / "target/release/gibiane"
MARK = re.compile(r"GBM\s+(\w+)\s*=\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?)")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def measure(a, b, ref):
    limit = ref["atol"] + ref["rtol"] * max(abs(a), abs(b))
    delta = abs(a - b)
    return dict(observed=a, reference=b, unit=ref["unit"], absolute=delta,
                relative=delta / abs(b) if b else None, limit=limit, ok=delta <= limit)


def replay(exe, deck, case, dest):
    dest.mkdir()
    cmd = [str(exe), deck.name]
    trace = dict(command=cmd, input_sha256=digest(deck), files={}, errors=[], values={})
    errors = trace["errors"]
    start = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="gibiane-") as tmp:
        work = Path(tmp)
        local = work / deck.name
        local.write_bytes(deck.read_bytes())
        if digest(local) != case["sha256"]:
            raise ValueError("Unexpected input hash for " + deck.name)
        with (dest / "stdout.txt").open("wb") as out, (dest / "stderr.txt").open("wb") as err:
            try:
                proc = subprocess.Popen(cmd, cwd=work, stdin=subprocess.DEVNULL,
                                        stdout=out, stderr=err, start_new_session=True)
                try:
                    proc.wait(timeout=120)
                except subprocess.TimeoutExpired:
                    errors.append("timeout")
                    try:
                        os.killpg(proc.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    proc.wait()
                trace["exit"] = proc.returncode
                if proc.returncode:
                    errors.append("nonzero exit")
            except OSError as exc:
                errors.append(str(exc))
        trace["seconds"] = time.monotonic() - start
        for path in work.rglob("*"):
            if not path.is_symlink() and path.is_file() and path != local:
                trace["files"][str(path.relative_to(work))] = digest(path)
        if not local.is_file() or local.is_symlink() or digest(local) != case["sha256"]:
            errors.append("input changed")
    stdout, stderr = [(dest / name).read_text(errors="replace") for name in ("stdout.txt", "stderr.txt")]
    if re.search(r"ARRET ANORMAL|\*{3,}\s*(?:ERREUR|ERROR)|\b(?:ERREUR|ERROR)\s+\d+", stdout + "\n" + stderr, re.I):
        errors.append("solver diagnostic")
    end = 0
    values = trace["values"]
    for line in stdout.splitlines():
        line = line.strip()
        if line == "GBM_END":
            end += 1
        elif line.startswith("GBM "):
            match = MARK.fullmatch(line)
            if not match or end or match[1] in values:
                errors.append("invalid, late or duplicate marker")
                continue
            value = float(match[2].upper().replace("D", "E"))
            if math.isfinite(value):
                values[match[1]] = value
            else:
                errors.append("non-finite marker")
    refs = case["references"]
    if end != 1 or set(values) != set(refs):
        errors.append("missing or unexpected markers")
    trace["analytical"] = {key: measure(values[key], ref["value"], ref)
                           for key, ref in refs.items() if key in values}
    if not all(m["ok"] for m in trace["analytical"].values()):
        errors.append("outside analytical tolerance")
    return trace


def write_table(run, report, cases):
    def fmt(x):
        return "—" if x is None else format(x, ".12g")

    rows = ["# " + ENGINE.name + " · essais publics", "",
            "Révision `" + report["revision"] + "` · " + report["platform"] + " " + report["machine"],
            "", "Le comparateur local utilise le lanceur fourni. Vérifier son identité et sa version avant de conclure.",
            "Un tiret indique une valeur indisponible. Les écarts sont calculés par rapport au lanceur local.", "",
            "| Cas | Grandeur | Unité | Théorie | Moteur | Analytique | Lanceur local | Écart abs. | Écart rel. | Seuil | Accord local |",
            "|---|---|---|---:|---:|---|---:|---:|---:|---:|---|"]
    for case in cases:
        key = case["id"]
        result = report["cases"][key]
        for metric, spec in case["references"].items():
            pair = result.get("differences", {}).get(metric)
            engine = result["engine"]
            analytic = engine["analytical"].get(metric, {})
            verdict = "OK" if pair and pair["ok"] else "ÉCART" if pair else result["local_comparison"]
            rows.append("| " + " | ".join([
                key, metric, spec["unit"], fmt(spec["value"]), fmt(engine["values"].get(metric)),
                "OK" if analytic.get("ok") and not engine["errors"] else "À vérifier",
                fmt(result.get("castem", {}).get("values", {}).get(metric)),
                *(fmt((pair or {}).get(k)) for k in ("absolute", "relative", "limit")), verdict]) + " |")
    for key, result in report["cases"].items():
        for label in ("engine", "castem"):
            if label in result and result[label]["errors"]:
                rows.append(f"\n- {key} ({label}) à vérifier dans les journaux locaux.")
    (run / "mesures.md").write_text("\n".join(rows) + "\n", encoding="utf-8")



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--castem", type=Path, help="path to the authorized local castem26 launcher")
    parser.add_argument("--output", type=Path, default=ROOT / "runs")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(dir=args.output.resolve(), prefix="verify-"))
    print("Evidence:", run, flush=True)
    binaries = {"engine": ENGINE}
    if args.castem:
        binaries["castem"] = args.castem.absolute()
    report = dict(platform=platform.system(), machine=platform.machine(),
                  binaries={k: dict(path=str(v), sha256=digest(v) if v.is_file() else None)
                            for k, v in binaries.items()}, cases={})
    report["revision"] = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True,
                                        text=True).stdout.strip() or "uncommitted"
    report["manifest_sha256"] = digest(SUITE / "manifest.json")
    cases = json.loads((SUITE / "manifest.json").read_text())["cases"]
    if [c["id"] for c in cases] != ["bar_axial", "beam_cantilever", "thermal_1d"]:
        raise ValueError("Unexpected case list")
    success = True
    for case in cases:
        key = case["id"]
        result = report["cases"][key] = {}
        for label, exe in binaries.items():
            result[label] = replay(exe, SUITE / case["path"], case, run / (key + "-" + label))
        engine = result["engine"]
        valid = not engine["errors"]
        comparison = "NOT_RUN"
        if args.castem:
            ref = result["castem"]
            comparison = "INCONCLUSIVE"
            if valid and not ref["errors"]:
                pairs = result["differences"] = {
                    k: measure(engine["values"][k], ref["values"][k], spec)
                    for k, spec in case["references"].items()}
                comparison = "MATCH" if all(m["ok"] for m in pairs.values()) else "DIFFER"
            success &= comparison == "MATCH"
        success &= valid
        result["local_comparison"] = comparison
        print(key, "analytical", "PASS" if valid else "FAIL", "local comparison", comparison)
        (run / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    write_table(run, report, cases)
    return 0 if success else 1


if __name__ == "__main__":
    raise SystemExit(main())
