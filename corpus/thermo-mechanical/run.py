#!/usr/bin/env python3
"""`harness/compare.py` on this corpus, unchanged (official launcher first,
then the engine), then what one case alone cannot show: refusal messages and
refinement. Same arguments as compare.py; exit 1 on any FAIL, 2 while the
oracle is BLOCKED, 0 otherwise."""
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent.parent / "harness")]
sys.dont_write_bytecode = True

from analytical import REFERENCES  # noqa: E402
from compare import main  # noqa: E402
from generate import E, A, SECT, build, cases  # noqa: E402

EXPECTED = {name: refs for name, _, refs in cases()}
REFERENCES["thermo_mechanical"] = lambda p: {
    k: (v["value"],) for k, v in EXPECTED[p["case"]].items()}


def metrics(run_dir, case):
    record = json.loads((run_dir / case / "result.json").read_text())
    return {c["metric"]: c["left"] for c in record["checks"]
            if c["check"] == "engine_vs_analytical" and "left" in c}


def finite(x):
    return None if x == math.inf else x


def strict_json(value, **options):
    return json.dumps(value, allow_nan=False, **options)


def invariants(run_dir):
    """Refinement laws, stated before the first run."""
    out = []

    def ratios(name, errors, low, high):
        got = [a / b if b else math.inf for a, b in zip(errors, errors[1:])]
        ok = all(low <= r <= high for r in got)
        # JSON has no infinity: an open bound, or a ratio over an exact value, is null.
        out.append((name, ok, errors, [finite(r) for r in got], [finite(low), finite(high)]))

    m = {n: metrics(run_dir, n) for n in EXPECTED}
    # Trapezoid rule on x**2: the force error is second order.
    limit = -E * A * 100.0 / 3 * SECT
    ratios("bar_quadratic_h2", [abs(m[f"d_bar_quad_n{n:02}"]["r_right"] - limit)
                                for n in (2, 4, 8, 16, 32)], 3.99, 4.01)
    for metric in ("uy_pb", "smxx_max"):
        ref = EXPECTED["d_gradient_qua4_n02"][metric]["value"]
        ratios(f"qua4_locking_{metric}",
               [abs(m[f"d_gradient_qua4_n{n:02}"][metric] - ref) for n in (2, 4, 8, 16)],
               1.8, math.inf)
    # Sine relaxation against the continuum: T = 100 sin(pi x) exp(-r t),
    # r = k pi^2 / (rho c), and N = -E A ALPH (mean T - mean T0).
    r = math.pi ** 2 / 10.0
    force = -E * A * SECT * 200.0 / math.pi * (math.exp(-r) - 1)
    exact = {"t_end": 100.0 * math.exp(-r), "n_end": force}
    for metric, value in exact.items():
        ratios(f"sine_backward_euler_dt_{metric}",
               [abs(m[f"c_sine_time_s{s:03}"][metric] - value) for s in (10, 20, 40, 80)], 1.7, 2.3)
        # h halved with dt divided by four.
        ratios(f"sine_h2_dt4_{metric}",
               [abs(m[f"c_sine_space_n{n:02}"][metric] - value) for n in (4, 8, 16)], 3.4, 4.6)
    return out


def refusals(run_dir):
    out = []
    manifest = json.loads((HERE / "manifest.json").read_text())
    for case in manifest["cases"]:
        if "refusal_words" in case:
            text = "".join(p.read_text(errors="replace")
                           for p in sorted((run_dir / case["id"]).glob("engine.std*.log")))
            missing = [w for w in case["refusal_words"] if w not in text]
            lines = [l.strip() for l in text.splitlines() if l.strip()]
            at = next((i for i, l in enumerate(lines) if "ERREUR" in l), None)
            out.append((case["id"], not missing, missing, lines[at:at + 2] if at is not None else []))
    return out


def compact(run_dir, checks):
    """What a reader needs to trace a verdict: versions, commit, input hashes,
    every measured value, and what the official launcher answered."""
    summary = json.loads((run_dir / "summary.json").read_text())
    cases_out = []
    for case in json.loads((HERE / "manifest.json").read_text())["cases"]:
        record = json.loads((run_dir / case["id"] / "result.json").read_text())
        answer = (run_dir / case["id"] / "oracle.runner.stdout.log").read_text()
        engine = [c for c in record["checks"] if c["check"] == "engine_vs_analytical"]
        cases_out.append({
            "id": case["id"], "input_sha256": record["input_sha256"],
            "status": record["status"], "execute": record["stages"]["execute"],
            "internal_assertions": record["stages"]["internal_assertions"],
            "oracle": json.loads(answer)["status"],
            "values": {c["metric"]: [c["left"], c["right"], c["status"]]
                       for c in engine if "left" in c},
            "failures": sorted({c.get("reason", "value outside tolerance")
                                for c in engine if c["status"] == "FAIL"}),
        })
    engine = summary["engines"]["engine"]
    return {"git": summary["git"], "timestamp_utc": summary["timestamp_utc"],
            "engine": {"version": engine["version"], "sha256": engine["program_sha256"]},
            "manifest_sha256": summary["manifest_sha256"],
            "stage_counts": summary["stage_counts"], **checks, "cases": cases_out}


def stale():
    return [n for n, c in build().items() if not (HERE / n).is_file() or (HERE / n).read_text() != c]


if __name__ == "__main__":
    if stale():
        sys.exit(f"inputs differ from generate.py: {stale()}")
    args = sys.argv[1:]
    archive = None
    if "--archive" in args:
        at = args.index("--archive")
        archive = Path(args[at + 1])
        del args[at:at + 2]
    evidence = Path(args[args.index("--evidence-dir") + 1])
    before = set(evidence.glob("*"))
    status = main(["--manifest", str(HERE / "manifest.json"), *args])
    (run_dir,) = set(evidence.glob("*")) - before
    checks = {"invariants": [dict(zip(("name", "pass", "errors", "ratios", "allowed"), c))
                             for c in invariants(run_dir)],
              "refusals": [dict(zip(("case", "pass", "missing_words", "diagnostic"), c))
                           for c in refusals(run_dir)]}
    (run_dir / "checks.json").write_text(strict_json(checks, indent=1) + "\n")
    if archive:
        archive.write_text(strict_json(compact(run_dir, checks), separators=(",", ":"))
                           .replace('{"id":', '\n{"id":') + "\n")
    bad = [c for group in checks.values() for c in group if not c["pass"]]
    for c in bad:
        print("FAIL", json.dumps(c))
    print(f"run: {run_dir}; extra checks failed: {len(bad)}")
    sys.exit(1 if bad else status)
