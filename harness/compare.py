#!/usr/bin/env python3
"""Run unmodified .dgibi cases on Cast3M and gibiane and compare.

Exit status: 0 every case met what it expects, 1 any FAIL, 2 none failed but some are
BLOCKED (e.g. no real Cast3M run). A BLOCKED case never counts as compatible.

Each case also reports five separate stages (see STAGES). A case that merely
executes is never reported as compatible.
"""
import argparse
import collections
import datetime
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import signal
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import cast3m_vm
from analytical import REFERENCES
from parse_output import PANIC_MARKERS, find_errors, parse_output

REPO = Path(__file__).resolve().parent.parent
PASS, FAIL, BLOCKED = "PASS", "FAIL", "BLOCKED"
# Verdicts met without a number compared, so not a numerical PASS.
ACCEPTANCE_ONLY, REJECTION_ONLY = "ACCEPTANCE_ONLY", "REJECTION_ONLY"
RUNNER_NAME = "run_cast3m_oracle.sh"
# The only program whose JSON may claim a verified oracle.
TRUSTED_RUNNER = (REPO / "scripts" / RUNNER_NAME).resolve()
# Runner status -> its exit code. Anything else (usage, plumbing) is an error.
RUNNER_EXITS = {"ok": 0, "cast3m_error": 1, "crash": 3, "timeout": 4}
PARSE_ONLY_OPTION = "--engine-parse-only-flag"
STAGES = ("inventory", "parse", "execute", "internal_assertions",
          "oracle_numeric_compare")
# The first line of a Gibiane diagnostic; its message is the next line.
_DIAGNOSTIC_HEADER = re.compile(
    r" \*{5} ERREUR \*{5} (?P<category>[^()]+?)"
    r"(?: dans l'operateur (?P<operator>\S+))?(?: \(ligne \d+\))?")
NOT_RUN, INFERRED = "NOT_RUN", "INFERRED_FROM_EXEC"
GNU_TIME = "/usr/bin/time"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def input_problem(path, expected_sha):
    """Why the input at `path` is not the expected bytes, or None."""
    try:
        same = sha256(path) == expected_sha
    except FileNotFoundError:
        return "input file disappeared during run"
    except OSError as exc:
        return f"input file unreadable: {exc}"
    return None if same else "input file modified"


def copy_input(case_file, copy, expected_sha):
    """Copy the case into the run dir; why the copy is unusable, or None."""
    try:
        shutil.copyfile(case_file, copy)
    except OSError as exc:
        return f"cannot copy input: {exc}"
    return input_problem(copy, expected_sha)


def within(a, b, atol, rtol):
    if not (math.isfinite(a) and math.isfinite(b)):
        return False
    return abs(a - b) <= atol + rtol * max(abs(a), abs(b))


def resolve_cmd(template):
    """Split a command template; None if its program cannot be found."""
    if not template:
        return None
    argv = shlex.split(template)
    program = shutil.which(argv[0])
    if program is None:
        return None
    argv[0] = os.path.abspath(program)
    return argv


def _capture(argv, cwd, timeout):
    """Run argv in its own process group so a timeout kills every child."""
    proc = subprocess.Popen(argv, cwd=cwd, stdin=subprocess.DEVNULL,
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            start_new_session=True)
    try:
        out, err = proc.communicate(timeout=timeout)
        return out, err, proc.returncode, False
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        out, err = proc.communicate()
        return out, err, proc.returncode, True


def version_of(argv):
    try:
        out, err, code, _ = _capture(argv + ["--version"], None, 30)
    except OSError:
        return None
    text = (out or err).decode(errors="replace").strip()
    return text.splitlines()[0] if code == 0 and text else None


def read_listing(out, err):
    """Parse the two streams of a listing; return (parsed, failure reasons)."""
    # Cast3M listings are Latin-1; decode each stream separately so markers
    # cannot be glued across them.
    parsed = parse_output(*(b.decode("latin-1") for b in (out, err)))
    reasons = []
    if parsed["errors"]:
        reasons.append(f"business error: {parsed['errors'][0]}")
    if not parsed["completed"]:
        reasons.append("end marker missing")
    parsed["panicked"] = any(m in s for s in (out, err) for m in PANIC_MARKERS)
    return parsed, reasons + parsed["problems"]


def run_oracle_runner(argv, case_file, expected_sha, out_dir, timeout):
    """Drive run_cast3m_oracle.sh and read the Cast3M listing it captured."""
    seconds = max(1, math.ceil(timeout))
    cmd = argv + ["--timeout", str(seconds), str(case_file),
                  str((out_dir / "oracle_run").resolve())]
    # The runner enforces the solver timeout and kills Cast3M's process group;
    # the margin covers its install verification and artifact copy.
    try:
        out, err, code, timed_out = _capture(cmd, None, seconds + 600)
    except OSError as exc:
        return {"ok": False, "reason": f"ERROR: cannot start: {exc}",
                "metrics": {}}
    (out_dir / "oracle.runner.stdout.log").write_bytes(out)
    (out_dir / "oracle.runner.stderr.log").write_bytes(err)
    run = {"ok": False, "command": cmd, "runner_exit_code": code,
           "metrics": {}}
    try:
        result = json.loads(out)
        state = result["status"].lower()
        if state == "blocked" and code == 77 and not timed_out:
            return {**run, "blocked": True, "status": state,
                    "reason": result["reason"]}
        if RUNNER_EXITS[state] != code or timed_out:
            raise ValueError(f"status {state!r} does not match exit code")
        streams = [Path(result[k]).read_bytes()
                   for k in ("stdout_log", "stderr_log")]
        run.update({k: result[k] for k in (
            "status", "exit_code", "business_error", "stdout_log",
            "stderr_log", "wall_time_s", "peak_rss_kib", "oracle_verified",
            "oracle_version", "input_sha256")})
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        tail = err.decode(errors="replace").strip()[:500]
        return {**run, "reason": f"ERROR: oracle runner failed (exit {code}): "
                                 f"{exc!r}; {tail}"}
    parsed, reasons = read_listing(*streams)
    if state != "ok":
        reasons.insert(0, f"oracle {state} (exit code {run['exit_code']})")
    if run["business_error"]:
        reasons.append("business error reported by the runner")
    if run["input_sha256"] != expected_sha:
        reasons.append("input differs from the manifest")
    run.update(parsed, ok=not reasons, reason="; ".join(reasons),
               timed_out=state == "timeout",
               modified=run["input_sha256"] != expected_sha)
    return run


def has_gnu_time():
    try:
        return subprocess.run([GNU_TIME, "-f", "%M", "-o", os.devnull, "true"],
                              capture_output=True).returncode == 0
    except OSError:
        return False


def measure(argv, cwd, timeout, time_file):
    """_capture plus wall time and the peak RSS of the measured process.

    GNU time is a small parent, so its %M is the child's own peak. Without it
    peak_rss_kib is None: a child of this Python process would inherit its
    high-water mark and report a wrong number.
    """
    wrapper = ([GNU_TIME, "-f", "%M", "-o", str(time_file)]
               if has_gnu_time() else [])
    start = time.perf_counter()
    out, err, code, timed_out = _capture(wrapper + argv, cwd, timeout)
    sample = {"wall_time_s": time.perf_counter() - start,
              "peak_rss_kib": None}
    if wrapper and not timed_out:
        lines = time_file.read_text().splitlines()
        sample["peak_rss_kib"] = int(lines[-1])
        # GNU time turns a signal death into exit 128+N; restore -N.
        for line in lines[:-1]:
            if line.startswith("Command terminated by signal "):
                code = -int(line.split()[-1])
    return out, err, code, timed_out, sample


def run_engine(argv, case_file, expected_sha, out_dir, stem, timeout):
    """Run one engine on a byte-identical copy of the case in a fresh dir."""
    with tempfile.TemporaryDirectory(prefix="gbm-") as work:
        copy = Path(work) / case_file.name
        unusable = copy_input(case_file, copy, expected_sha)
        if unusable:
            return {"ok": False, "reason": unusable, "metrics": {}}
        cmd = [a.replace("{file}", str(copy)) for a in argv]
        if cmd == argv:
            cmd = argv + [str(copy)]
        try:
            out, err, code, timed_out, sample = measure(
                cmd, work, timeout, out_dir.resolve() / f"{stem}.time")
        except OSError as exc:
            return {"ok": False, "reason": f"cannot start: {exc}",
                    "metrics": {}}
        changed = input_problem(copy, expected_sha)
    (out_dir / f"{stem}.stdout.log").write_bytes(out)
    (out_dir / f"{stem}.stderr.log").write_bytes(err)
    parsed, reasons = read_listing(out, err)
    if timed_out:
        reasons.insert(0, f"timeout after {timeout}s")
    elif code != 0:
        reasons.insert(0, f"exit code {code}")
    if changed:
        reasons.append(changed)
    return {"ok": not reasons, "reason": "; ".join(reasons),
            "command": cmd, "exit_code": code, "timed_out": timed_out,
            "modified": bool(changed), **sample, **parsed}


def parse_only(argv, flag, case_file, expected_sha, out_dir, stem, timeout):
    """Run `<engine> <flag> <case>`: a syntax check that executes nothing."""
    with tempfile.TemporaryDirectory(prefix="gbm-") as work:
        copy = Path(work) / case_file.name
        unusable = copy_input(case_file, copy, expected_sha)
        if unusable:
            return {"status": FAIL, "reason": unusable, "crash": False,
                    "modified": True}
        # The flag goes just before the file argument.
        at = next((i for i, a in enumerate(argv) if "{file}" in a), len(argv))
        cmd = argv[:at] + [flag] + argv[at:]
        cmd = [a.replace("{file}", str(copy)) for a in cmd]
        if at == len(argv):
            cmd.append(str(copy))
        try:
            out, err, code, timed_out = _capture(cmd, work, timeout)
        except OSError as exc:
            return {"status": FAIL, "command": cmd,
                    "reason": f"cannot start: {exc}", "crash": True,
                    "modified": False}
        changed = input_problem(copy, expected_sha)
    (out_dir / f"{stem}.stdout.log").write_bytes(out)
    (out_dir / f"{stem}.stderr.log").write_bytes(err)
    parsed, _ = read_listing(out, err)
    crash = crash_reason({"exit_code": code, "timed_out": timed_out,
                          "panicked": parsed["panicked"]})
    reasons = [crash] if crash else []
    if code != 0 and not crash:
        reasons.append(f"exit code {code}")
    if parsed["errors"]:
        reasons.append(f"business error: {parsed['errors'][0]}")
    if changed:
        reasons.append(changed)
    return {"status": FAIL if reasons else PASS, "command": cmd,
            "exit_code": code, "reason": "; ".join(reasons),
            "crash": bool(crash), "modified": bool(changed)}


def check(kind, metric, left, right, ref):
    result = {"check": kind, "metric": metric, "left": left, "right": right,
              "atol": ref["atol"], "rtol": ref["rtol"]}
    if left is None or right is None:
        result["status"] = FAIL
        result["reason"] = "metric missing"
    else:
        result["abs_diff"] = abs(left - right)
        ok = within(left, right, ref["atol"], ref["rtol"])
        result["status"] = PASS if ok else FAIL
    return result


def crash_reason(run):
    """Why a run is a panic or crash rather than a clean exit, or None.

    101 is a Rust panic, 126 and 127 mean a wrapper could not start the real
    program, and 128+N is how a shell reports death by signal N.
    """
    code = run.get("exit_code")
    if run.get("timed_out") or run.get("status") == "timeout":
        return "timeout"
    if run.get("status") == "crash":
        return "oracle runner reported a crash"
    if run.get("panicked"):
        return "panic message in the output"
    if code is None:
        return "no exit code"
    if code < 0 or code >= 126 or code == 101:
        return f"crash or panic exit code {code}"
    return None


def expect_error(run):
    """Re-judge a run of a negative case: it is ok only if it reported one.

    An emulated Cast3M that went on to the end marker did not reject the
    input: that run keeps its own status and earns no credit.
    """
    if run.get("blocked"):
        return run
    reported = bool(run.get("errors") or run.get("business_error")
                    or (run.get("exit_code") or 0) > 0)
    crash = crash_reason(run)
    if (not crash and reported and not run.get("modified")
            and run.get("status") != cast3m_vm.CONTINUED):
        return {**run, "ok": True, "reason": ""}
    why = "; ".join(filter(None, (crash, run.get("reason")))) \
        or "no error reported"
    return {**run, "ok": False, "reason": f"expected an error: {why}"}


def expects_parse_error(case):
    """Only a syntax negative case may be rejected by the parse-only check."""
    return bool(case.get("expected_error")) and (
        case.get("error_category") == "syntax"
        or case.get("expected_parse_error") is True)


def satisfies(case, run):
    """Whether one run on its own meets the case's expectation."""
    return run["ok"] and all(
        m in run["metrics"] and within(run["metrics"][m], r["value"],
                                       r["atol"], r["rtol"])
        for m, r in case.get("references", {}).items())


def stats(samples, key):
    values = [s[key] for s in samples if s["ok"] and s[key] is not None]
    if not values:
        return None
    return {"median": statistics.median(values), "min": min(values),
            "max": max(values)}


def read_diagnostic(stream, stdout=False):
    """The structured diagnostic at the first error line of one stream.

    Gibiane prints a header line and one message line. None when the stream
    reports no error; an empty record when its first error line is not such a
    header. Echoed source lines are not error lines.
    """
    lines = stream.decode("latin-1").splitlines()
    for at, line in enumerate(lines):
        if line.lstrip().startswith("$ ") or not find_errors(line, stdout):
            continue
        header = _DIAGNOSTIC_HEADER.fullmatch(line)
        message = lines[at + 1] if at + 1 < len(lines) else ""
        if not header or not message.startswith(" ") \
                or message.lstrip().startswith("$ ") or find_errors(message):
            return {}
        return {**header.groupdict(), "message": message.strip()}
    return None


def diagnostic_problem(case, *streams):
    """Why a rejection by the engine is not the one the case declares.

    `contains` names the category first, then any details. One diagnostic must
    carry them all: the category in its header, each detail as its operator or
    in its message. Every stream that reports an error must do so, since the
    order between streams is unknown.
    """
    declared = case.get("engine_diagnostic")
    if not declared:
        return None
    category, *details = declared["contains"]
    records = [r for r in (read_diagnostic(s, stdout=at == 0)
                           for at, s in enumerate(streams)) if r is not None]
    if not records:
        return f"wrong diagnostic, missing {declared['contains']}"
    for record in records:
        if record.get("category") != category:
            return f"wrong diagnostic, missing {declared['contains']}"
        missing = [d for d in details if d != record["operator"]
                   and d not in record["message"]]
        if missing:
            return f"wrong diagnostic, missing {missing}"
    return None


def rejection_of(case, problem):
    """What an expected rejection by the engine shows.

    "generic" is some error; only a declared diagnostic that names the case's
    category demonstrates it.
    """
    if problem:
        return "wrong"
    named = case.get("engine_diagnostic", {}).get("demonstrates_category")
    return "category_demonstrated" if named else "generic"


def run_once(label, argv, case, path, out_dir, timeout, repeat):
    """Run one side once; return (run, timing sample or None)."""
    suffix = "" if repeat == 1 else f".r{repeat}"
    if argv is cast3m_vm.ORACLE:
        run = cast3m_vm.run(path, case)
    elif label == "oracle" and Path(argv[0]).resolve() == TRUSTED_RUNNER:
        # Never execute through a symlink: the script finds its helpers
        # next to the path it was started from.
        sub_dir = out_dir
        if repeat > 1:
            sub_dir = out_dir / f"oracle{suffix}"
            sub_dir.mkdir()
        run = run_oracle_runner([str(TRUSTED_RUNNER), *argv[1:]], path,
                                case["sha256"], sub_dir, timeout)
    else:
        run = run_engine(argv, path, case["sha256"], out_dir, label + suffix,
                         timeout)
    if case.get("expected_error"):
        run = expect_error(run)
        if label == "engine" and run["ok"]:
            stem = out_dir / f"{label}{suffix}"
            problem = diagnostic_problem(
                case, Path(f"{stem}.stdout.log").read_bytes(),
                Path(f"{stem}.stderr.log").read_bytes())
            run["rejection"] = rejection_of(case, problem)
            if problem:
                run.update(ok=False, reason=problem)
    run["repeat"] = repeat
    sample = None
    if "wall_time_s" in run:
        sample = {"repeat": repeat, "ok": satisfies(case, run),
                  "wall_time_s": run["wall_time_s"],
                  "peak_rss_kib": run.get("peak_rss_kib")}
    # Only a runner-verified Cast3M can ever agree with the engine.
    if (label == "oracle" and run["ok"]
            and run.get("oracle_verified") is not True):
        run.update(ok=False, blocked=True, reason="oracle not verified")
    return run, sample


def parse_problem(case, parsed, out_dir, stem):
    """Why this parse-only result fails the case, or None.

    A parse PASS never makes a case PASS. A negative case is valid syntax
    unless it says not.
    """
    if parsed["crash"] or parsed["modified"]:
        return parsed["reason"]
    if not expects_parse_error(case):
        return parsed["reason"] if parsed["status"] == FAIL else None
    if not case.get("engine_diagnostic"):
        return None
    if parsed["status"] == PASS:
        return "parser accepted a file that must not parse"
    return diagnostic_problem(
        case, (out_dir / f"{stem}.stdout.log").read_bytes(),
        (out_dir / f"{stem}.stderr.log").read_bytes())


def compare_case(case, engine, oracle, blocked, broken):
    """Build the three comparisons for every reference metric.

    A negative case has no metric: its comparisons pass when the runs they
    need are neither blocked nor broken. A case marked `expected_acceptance`
    only claims that the input runs cleanly: its comparisons are then
    ACCEPTANCE_ONLY, never PASS.

    engine/oracle are run results, or None with the reason in `blocked`.
    A run listed in `broken` fails its checks even if its numbers match.
    """
    checks = []
    verdict = next((k for k in ("expected_error", "expected_acceptance")
                    if case.get(k)), None)
    references = {verdict: None} if verdict else case["references"]
    for metric, ref in references.items():
        pairs = (
            ("engine_vs_analytical", ("engine",)),
            ("oracle_vs_analytical", ("oracle",)),
            ("engine_vs_oracle", ("engine", "oracle")),
        )
        for kind, needed in pairs:
            for status, reasons in ((FAIL, broken), (BLOCKED, blocked)):
                why = [reasons[n] for n in needed if n in reasons]
                if why:
                    break
            if why:
                checks.append({"check": kind, "metric": metric,
                               "status": status, "reason": "; ".join(why)})
                continue
            if ref is None:
                met = (ACCEPTANCE_ONLY if verdict == "expected_acceptance"
                       else PASS)
                checks.append({"check": kind, "metric": metric,
                               "status": met})
                continue
            values = [{"engine": engine, "oracle": oracle}[n]["metrics"]
                      .get(metric) for n in needed]
            if len(values) == 1:
                values.append(ref["value"])
            checks.append(check(kind, metric, *values, ref))
    return checks


def worst(statuses):
    statuses = list(statuses)
    for s in (FAIL, BLOCKED, ACCEPTANCE_ONLY):
        if s in statuses:
            return s
    return PASS if statuses else BLOCKED


def case_status(checks):
    """PASS, FAIL or BLOCKED: whether the case met what it expects."""
    status = worst(c["status"] for c in checks)
    return PASS if status == ACCEPTANCE_ONLY else status


def reference_problems(case):
    """Cross-check manifest reference values against the closed forms."""
    params = {k: v["value"] for k, v in case["parameters"].items()}
    computed = REFERENCES[case["kind"]](params)
    out = []
    for metric, ref in case["references"].items():
        if metric not in computed:
            out.append(f"no closed form for {metric}")
            continue
        value = computed[metric][0]
        if not within(value, ref["value"], 0.0, 1e-12):
            out.append(f"manifest {metric}={ref['value']} but "
                       f"closed form gives {value}")
    return out


def compare_repeats(case, runs, unavailable):
    """Judge every repeat on its own, pairing the two sides by repeat."""
    results = []
    for i in range(max((len(r) for r in runs.values()), default=1)):
        pair = {n: r[i] for n, r in runs.items()}
        blocked, broken = dict(unavailable), {}
        for label, run in pair.items():
            if not run["ok"]:
                unusable = blocked if run.get("blocked") else broken
                unusable[label] = f"{label} run unusable: {run['reason']}"
        checks = compare_case(case, pair.get("engine"), pair.get("oracle"),
                              blocked, broken)
        results.append({"repeat": i + 1,
                        "status": case_status(checks),
                        "runs": pair, "checks": checks})
    return results


def merge_checks(results):
    """One check per (kind, metric): the first repeat with the worst status."""
    merged = []
    for same in zip(*(r["checks"] for r in results)):
        status = worst(c["status"] for c in same)
        i = next(i for i, c in enumerate(same) if c["status"] == status)
        merged.append({**same[i], "repeat": results[i]["repeat"]})
    return merged


def stages_of(case, runs, checks):
    """Derive the stages that follow inventory. No stage implies another."""
    engine, oracle = runs.get("engine"), runs.get("oracle")
    negative = bool(case.get("expected_error"))
    stages = {"parse": NOT_RUN, "execute": NOT_RUN,
              "internal_assertions": NOT_RUN}
    if engine is not None:
        ran = all(not crash_reason(r) if negative else r["ok"]
                  for r in engine)
        stages["execute"] = PASS if ran else FAIL
        # There is no parse-only mode: only a clean run shows the file parsed.
        if ran and not negative:
            stages["parse"] = INFERRED
        own = [c["status"] for c in checks
               if c["check"] == "engine_vs_analytical"]
        if own:
            stages["internal_assertions"] = worst(own)
    if oracle is None or all(r.get("status") == "blocked" for r in oracle):
        stages["oracle_numeric_compare"] = BLOCKED
    else:
        compared = worst(c["status"] for c in checks
                         if c["check"] != "engine_vs_analytical")
        if negative and compared == PASS:
            compared = REJECTION_ONLY
        stages["oracle_numeric_compare"] = compared
    return stages


def run_case(case, corpus, engines, out_dir, timeout, repeats,
             parse_flag=None):
    out_dir.mkdir(parents=True)
    record = {"id": case["id"], "input_sha256": case["sha256"],
              "expected_error": bool(case.get("expected_error"))}
    path = corpus / case["path"]
    stages = {"inventory": PASS, "parse": NOT_RUN, "execute": NOT_RUN,
              "internal_assertions": NOT_RUN,
              "oracle_numeric_compare": BLOCKED}
    problems = []
    if not path.is_file():
        problems.append(f"missing input {path}")
    elif sha256(path) != case["sha256"]:
        problems.append(f"SHA256 mismatch for {path.name}")
    if problems:
        stages["inventory"] = FAIL
    if not (case.get("expected_error") or case.get("expected_acceptance")):
        wrong = reference_problems(case)
        if wrong:
            stages["internal_assertions"] = FAIL
            problems += wrong
    if problems:
        record.update(status=FAIL, problems=problems, checks=[])
    else:
        shutil.copyfile(path, out_dir / path.name)
        runs, samples, parses, unavailable = {}, {}, [], {}
        for label, (argv, why_not) in engines.items():
            if argv is None:
                unavailable[label] = why_not
            else:
                runs[label], samples[label] = [], []
        # Within every repeat the oracle goes first, before the engine even
        # parses the file.
        for i in range(1, repeats + 1):
            for label in ("oracle", "engine"):
                if label not in runs:
                    continue
                argv = engines[label][0]
                if label == "engine" and parse_flag:
                    stem = "engine.parse" + ("" if i == 1 else f".r{i}")
                    parsed = parse_only(argv, parse_flag, path.resolve(),
                                        case["sha256"], out_dir, stem, timeout)
                    problem = parse_problem(case, parsed, out_dir, stem)
                    parsed.update(repeat=i, problem=problem)
                    if (expects_parse_error(case)
                            and parsed["status"] == FAIL):
                        parsed["rejection"] = rejection_of(case, problem)
                    parses.append(parsed)
                run, sample = run_once(label, argv, case, path.resolve(),
                                       out_dir, timeout, i)
                runs[label].append(run)
                if sample:
                    samples[label].append(sample)
        timing = {n: {"repeats_requested": repeats, "samples": x,
                      "wall_time_s": stats(x, "wall_time_s"),
                      "peak_rss_kib": stats(x, "peak_rss_kib")}
                  for n, x in samples.items()}
        results = compare_repeats(case, runs, unavailable)
        checks = merge_checks(results)
        stages.update(stages_of(case, runs, checks))
        # A real parse check replaces the inference.
        parse_failed = any(p["problem"] for p in parses)
        if parses:
            for result, parsed in zip(results, parses):
                result["parse_check"] = parsed
                if parsed["problem"]:
                    result["status"] = FAIL
            record["parse_check"] = next(
                (p for p in parses if p["problem"]), parses[0])
            stages["parse"] = worst(p["status"] for p in parses)
            if parse_failed and case.get("expected_error"):
                stages["internal_assertions"] = FAIL
        if case.get("expected_error"):
            seen = [r["rejection"] for r in runs.get("engine", []) + parses
                    if "rejection" in r]
            clean = stages["internal_assertions"] == PASS and seen
            record["engine_rejection"] = (
                next((s for s in seen if s != "category_demonstrated"),
                     seen[0]) if clean else None)
        # `runs` shows one run per side: the first that misses, if any.
        shown = {n: next((r for r in runs[n] if not satisfies(case, r)),
                         runs[n][0]) if n in runs else None
                 for n in engines}
        status = case_status(checks)
        record.update(status=FAIL if parse_failed else status, runs=shown,
                      timing=timing, checks=checks, repeat_results=results)
        warnings = sorted({w for r in runs.get("oracle", [])
                           for w in r.get("warnings", ())})
        if warnings:
            record["oracle_warnings"] = warnings
    record.update(stages=stages,
                  oracle_compatibility=stages["oracle_numeric_compare"])
    if engines["oracle"][0] is cast3m_vm.ORACLE:
        record = cast3m_vm.publishable(record)
        for log in out_dir.glob("*.log"):
            log.write_bytes(cast3m_vm.publishable(
                log.read_bytes().decode("latin-1")).encode("latin-1"))
    (out_dir / "result.json").write_text(json.dumps(record, indent=2) + "\n")
    return record


def git_state():
    def git(*args):
        p = subprocess.run(["git", "-C", str(REPO), *args],
                           capture_output=True, text=True)
        return p.stdout.strip() if p.returncode == 0 else None
    status = git("status", "--porcelain")
    return {"commit": git("rev-parse", "HEAD"),
            "dirty": None if status is None else bool(status)}


def engine_info(template, name):
    argv = resolve_cmd(template)
    if argv is None:
        return None, f"{name} unavailable: {template!r} not found", {
            "available": False, "command": template}
    return argv, "", {
        "available": True, "command": argv, "version": None,
        "program_sha256": sha256(argv[0])}


def main(args=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    source = ap.add_mutually_exclusive_group()
    source.add_argument("--corpus", type=Path, default=REPO / "corpus" / "v1",
                        help="directory holding manifest.json")
    source.add_argument("--manifest", type=Path,
                        help="manifest file; inputs are relative to it")
    ap.add_argument("--engine-cmd", default="gibiane",
                    help="gibiane command; {file} or appended as last arg")
    ap.add_argument(
        "--oracle-cmd",
        help="real Cast3M wrapper; comparisons are BLOCKED if absent "
             f"(default: scripts/{RUNNER_NAME})")
    ap.add_argument(
        "--oracle-mode", choices=("native", "arm64-vm"), default="native",
        help="arm64-vm runs committed corpus/ cases through the pinned local "
             "emulator; see docs/cast3m-arm64-vm-oracle.md")
    ap.add_argument("--case", action="append", help="run only these ids")
    ap.add_argument("--evidence-dir", type=Path, default=REPO / "evidence")
    ap.add_argument("--timeout", type=float, default=300)
    ap.add_argument("--repeats", type=int, default=1,
                    help="timed runs per engine and case")
    ap.add_argument(PARSE_ONLY_OPTION, nargs="?", const="--parse-only",
                    metavar="FLAG",
                    help="check syntax with `<engine> FLAG <case>` first "
                         "(FLAG defaults to --parse-only)")
    # argparse refuses a value that starts with '-', so glue it to the option.
    args = list(sys.argv[1:] if args is None else args)
    for i in range(len(args) - 1):
        value = args[i + 1]
        if (args[i] == PARSE_ONLY_OPTION and value.startswith("-")
                and value.split("=")[0] not in ap._option_string_actions):
            args[i:i + 2] = [f"{PARSE_ONLY_OPTION}={value}", None]
    opts = ap.parse_args([a for a in args if a is not None])
    if opts.repeats < 1:
        ap.error("--repeats must be at least 1")
    emulated = opts.oracle_mode == "arm64-vm"
    if emulated and opts.oracle_cmd is not None:
        ap.error("--oracle-cmd cannot be used with --oracle-mode arm64-vm")
    if opts.oracle_cmd is None:
        opts.oracle_cmd = str(TRUSTED_RUNNER)

    manifest_path = opts.manifest or opts.corpus / "manifest.json"
    corpus = manifest_path.parent
    manifest_bytes = manifest_path.read_bytes()
    if emulated:
        untrusted = cast3m_vm.manifest_problem(manifest_path, manifest_bytes)
        if untrusted:
            ap.error(f"--oracle-mode arm64-vm: {untrusted}")
    manifest = json.loads(manifest_bytes)
    cases = manifest["cases"]
    if opts.case:
        unknown = set(opts.case) - {c["id"] for c in cases}
        if unknown:
            ap.error(f"unknown case ids: {sorted(unknown)}")
        cases = [c for c in cases if c["id"] in opts.case]
    if not cases:
        ap.error("manifest has no cases")

    engines, info = {}, {}
    for label, template in (("oracle", opts.oracle_cmd),
                            ("engine", opts.engine_cmd)):
        argv, why, info[label] = engine_info(template, label)
        engines[label] = (argv, why)
    if emulated:
        engines["oracle"] = (cast3m_vm.ORACLE, "")
        info["oracle"] = {
            "available": cast3m_vm.LAUNCHER.is_file(), "mode": "arm64-vm",
            "emulated": True, "command": [str(cast3m_vm.LAUNCHER)],
            "version": cast3m_vm.VERSION,
            "program_sha256": cast3m_vm.PINS["launcher"]}

    stamp = datetime.datetime.now(datetime.timezone.utc)
    opts.evidence_dir.mkdir(parents=True, exist_ok=True)
    run_dir = Path(tempfile.mkdtemp(
        prefix=stamp.strftime("%Y%m%dT%H%M%SZ-"), dir=opts.evidence_dir))
    records = [run_case(c, corpus, engines, run_dir / c["id"],
                        opts.timeout, opts.repeats,
                        opts.engine_parse_only_flag) for c in cases]
    # Versions are asked last: `--version` runs the engine too.
    for label, (argv, _) in engines.items():
        if argv is not None and argv is not cast3m_vm.ORACLE:
            info[label]["version"] = version_of(argv)
    counts = {s: collections.Counter(r["stages"][s] for r in records)
              for s in STAGES}
    summary = {
        "timestamp_utc": stamp.isoformat(),
        "git": git_state(),
        "corpus": str(corpus.resolve()),
        "corpus_version": manifest["corpus_version"],
        "manifest_sha256": hashlib.sha256(manifest_bytes).hexdigest(),
        "engines": info,
        "repeats": opts.repeats,
        "parse_only_flag": opts.engine_parse_only_flag,
        "stage_counts": counts,
        "status": worst(r["status"] for r in records),
        "cases": [{k: r.get(k) for k in
                   ("id", "input_sha256", "status", "stages",
                    "oracle_compatibility", "engine_rejection")}
                  for r in records],
    }
    if emulated:
        summary["performance_comparison"] = "REFUSED: emulated oracle"
        for case, r in zip(summary["cases"], records):
            case["oracle_warnings"] = r.get("oracle_warnings", [])
        summary = cast3m_vm.publishable(summary)
    (run_dir / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n")
    for r in records:
        print(f"{r['status']:8} {r['id']}  "
              + " ".join(f"{s}={r['stages'][s]}" for s in STAGES))
        if r.get("oracle_warnings"):
            print(f"WARNING  {r['id']}  Cast3M signalled "
                  + " ".join(r["oracle_warnings"]))
    for stage in STAGES:
        print(f"stage {stage}: "
              + " ".join(f"{k}={v}" for k, v in sorted(counts[stage].items())))
    print(f"{summary['status']}  evidence: {run_dir}")
    return {PASS: 0, FAIL: 1, BLOCKED: 2}[summary["status"]]


if __name__ == "__main__":
    sys.exit(main())
