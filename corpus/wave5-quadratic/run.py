#!/usr/bin/env python3
"""Oracle first on the same bytes, then the Gibiane engine of the base commit.

Usage: corpus/wave5-quadratic/run.py [NEW_EVIDENCE_DIR]             (base commit)
       corpus/wave5-quadratic/run.py --current [NEW_EVIDENCE_DIR]   (clean HEAD)
Exit: 0 PASS, 1 any engine or oracle failure, 2 BLOCKED (no oracle, or a
Cast3M refusal that is not validated).
"""
import contextlib
import datetime
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "harness"))
import compare  # noqa: E402

BASE = "e940995"
ENGINE_PATHS = ["crates", "Cargo.toml", "Cargo.lock", "rust-toolchain.toml"]
NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
BANNER = re.compile(r"^\s*\*{3,}\s*(?:ERREUR|ERROR)\b")
CORPUS = "corpus/wave5-quadratic"
# Files of the working tree that run or decide a current-revision campaign.
JUDGE_FILES = [f"{CORPUS}/run.py", "harness/compare.py",
               "scripts/run_cast3m_oracle.sh", "scripts/install_cast3m.sh"]
# Where and why each refusal must happen. The cause is the line under the banner.
# rival.dgibi numbers A..E 1..5 and M 6 (TE10 Q1), then N O U R S 7..11. CHAN QUAD
# on V2 = (A C B E) creates 12 13 14 on edges AC CB BA. Edge AB, nodes 1-2, has
# therefore 6 and 14. Which is named first carries no meaning.
REFUSALS = {"rival": (8, r"\s*CHAN : l'arete 1-2 d'un element lineaire "
                         r"a 2 milieux, (?:6 et 14|14 et 6)(?:\s*;.*)?\s*")}


def labelled(text, label):
    """Numbers after `label` on output (not echo) lines, one list per hit."""
    hits = []
    for line in text.splitlines():
        if line.lstrip().startswith("$") or BANNER.match(line):
            continue
        for m in re.finditer(rf"(?<!\S){label}((?:\s+{NUMBER}(?!\S))+)", line):
            hits.append([float(re.sub("[Dd]", "E", t)) for t in m.group(1).split()])
    return hits


def crashed(text, code):
    return "panicked at" in text or code is None or code < 0 or code >= 126 or code == 101


def judge(case, stdout, stderr, code):
    """Reasons this run fails the case; empty means it passes."""
    text = stdout + "\n" + stderr
    error = case.get("expected_error")
    lines = text.splitlines()
    banners = [i for i, l in enumerate(lines) if BANNER.match(l)]
    if crashed(text, code):
        return [f"crash, panic or timeout (exit {code})"]
    if error:
        why = []
        line, cause = REFUSALS[case["id"]]
        want = (f"***** ERREUR ***** {error['category']} dans l'operateur "
                f"{error['operator']} (ligne {line})")
        if code == 0:
            why.append("exit 0 on an input that must be refused")
        if len(banners) != 1 or lines[banners[0]].strip() != want:
            why.append(f"wanted one diagnostic {want!r}, got {[lines[i] for i in banners]}")
        elif not re.fullmatch(cause, "".join(lines[banners[0] + 1:banners[0] + 2])):
            why.append("the diagnostic does not name the mid-node conflict")
        if labelled(text, error["forbidden_label"]):
            why.append("printed a result after refusing")
        return why
    why = [f"error banner: {lines[i].strip()}" for i in banners]
    if code != 0:
        why.append(f"exit {code}")
    for label in sorted({c["label"] for c in case["checks"]}):
        checks = [c for c in case["checks"] if c["label"] == label]
        hits = labelled(stdout, label)
        if len(hits) != 1 or len(hits[0]) != len(checks):
            why.append(f"{label}: wanted one line with {len(checks)} value(s), got {hits}")
            continue
        for c in checks:
            got = hits[0][c["index"]]
            if not compare.within(got, c["value"], c["atol"], c["rtol"]):
                why.append(f"{label}[{c['index']}]: got {got!r}, want {c['value']!r}")
    return why


def judge_oracle_refusal(case, stdout, stderr, code, status):
    """A Cast3M error is never a PASS: its wording for this conflict is unknown."""
    text = stdout + "\n" + stderr
    if crashed(text, code):
        return "FAIL", [f"crash, panic or timeout (exit {code})"]
    if status != "cast3m_error":
        return "FAIL", [f"no refusal, runner status {status}"]
    if labelled(text, case["expected_error"]["forbidden_label"]):
        return "FAIL", ["printed a result after refusing"]
    return "UNVALIDATED", ["Cast3M reported an error, but nothing verified shows "
                           "it is the mid-node conflict; read the listing"]


def sh(*argv, **kw):
    return subprocess.run(argv, cwd=REPO, capture_output=True, text=True, **kw)


def redact(text):
    return text.replace(str(REPO), "<repo>").replace(str(Path.home()), "~")


def oracle(case, path, work):
    out = work / f"oracle-{case['id']}"
    done = sh(str(REPO / "scripts/run_cast3m_oracle.sh"), str(path), str(out))
    try:
        result = json.loads((out / "result.json").read_text())
    except (OSError, ValueError):
        return {"verdict": "FAIL", "runner_exit": done.returncode,
                "reasons": ["runner wrote no result", redact(done.stderr[-500:])]}
    record = {"runner_exit": done.returncode, "status": result["status"],
              "oracle_verified": result["oracle_verified"]}
    if result["status"] == "blocked" and done.returncode == 77:
        return {**record, "verdict": "BLOCKED", "reasons": [redact(result["reason"])]}
    if not result.get("oracle_verified"):
        return {**record, "verdict": "FAIL", "reasons": ["oracle not verified"]}
    stdout, stderr = (Path(result[k]).read_text(encoding="latin-1")
                      for k in ("stdout_log", "stderr_log"))
    if case.get("expected_error"):
        verdict, why = judge_oracle_refusal(case, stdout, stderr,
                                            result["exit_code"], result["status"])
    else:
        why = judge(case, stdout, stderr, result["exit_code"])
        if result["status"] != "ok":
            why.append(f"runner status {result['status']}")
        verdict = "FAIL" if why else "PASS"
    if result["input_sha256"] != case["sha256"]:
        verdict = "FAIL"
        why.append("oracle ran other bytes")
    return {**record, "verdict": verdict, "reasons": why,
            "stdout": redact(stdout), "stderr": redact(stderr)}


def engine(case, path, binary):
    with tempfile.TemporaryDirectory(prefix="w5-") as work:
        copy = Path(work) / path.name
        copy.write_bytes(path.read_bytes())
        try:
            done = subprocess.run([binary, str(copy)], cwd=work, timeout=120,
                                  capture_output=True)
            out, err, code = done.stdout, done.stderr, done.returncode
        except subprocess.TimeoutExpired as exc:
            out, err, code = exc.stdout or b"", exc.stderr or b"", None
        changed = compare.input_problem(copy, case["sha256"])
    stdout, stderr = out.decode("utf-8", "replace"), err.decode("utf-8", "replace")
    why = judge(case, stdout, stderr, code)
    if changed:
        why.append(changed)
    return {"verdict": "FAIL" if why else "PASS", "exit_code": code,
            "reasons": why, "stdout": stdout, "stderr": stderr}


def overall(records):
    verdicts = [r[side]["verdict"] for r in records for side in ("oracle", "engine")]
    if "FAIL" in verdicts:
        return "FAIL"
    return "BLOCKED" if {"BLOCKED", "UNVALIDATED"} & set(verdicts) else "PASS"


def tally(records):
    count = {side: {v: sum(r[side]["verdict"] == v for r in records)
                    for v in ("PASS", "FAIL", "BLOCKED", "UNVALIDATED")}
             for side in ("oracle", "engine")}
    return overall(records), count


def summarize(ev, status, count, records):
    for r in records:
        print(f"{r['id']}: oracle {r['oracle']['verdict']}, engine {r['engine']['verdict']}")
        for side in ("oracle", "engine"):
            if r[side]["verdict"] == "FAIL":
                print(f"  {side}: {r[side]['reasons']}")
    print(f"cases={len(records)} engine={count['engine']} oracle={count['oracle']}")
    print(f"evidence: {ev.relative_to(REPO) if ev.is_relative_to(REPO) else ev}")
    code = {"PASS": 0, "FAIL": 1, "BLOCKED": 2}[status]
    print(f"result={status} exit={code}")
    return code


class Refused(Exception):
    """A current-revision campaign that must not produce a record."""


def git(*argv):
    done = subprocess.run(["git", "--no-replace-objects", *argv], cwd=REPO,
                          capture_output=True)
    if done.returncode:
        raise Refused(f"git {argv[0]}: {done.stderr.decode('utf-8', 'replace').strip()}")
    return done.stdout


def clean_head():
    """Full SHA of HEAD, refused unless the whole tree matches it."""
    head = git("rev-parse", "--verify", "HEAD").decode().strip()
    dirty = git("status", "--porcelain", "--untracked-files=all").decode("utf-8", "replace")
    if dirty:
        raise Refused(f"working tree is not clean:\n{dirty.rstrip()}")
    return head


def export(commit, paths, dest):
    """Write the committed blobs, byte for byte: no worktree file, no filter."""
    listing = git("ls-tree", "-r", "-z", "--full-tree", commit, "--", *paths)
    for entry in listing.split(b"\0")[:-1]:
        meta, name = entry.split(b"\t", 1)
        mode, _, oid = meta.decode().split()
        if mode not in ("100644", "100755"):
            raise Refused(f"not a regular file in {commit}: {os.fsdecode(name)}")
        out = dest / os.fsdecode(name)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(git("cat-file", "blob", oid))
        out.chmod(int(mode[-3:], 8))


def destination(path):
    """Where creating `path` would write, links followed one component at a time.

    Read only. Refuses a dangling link, `..` out of a missing name or a file, and
    any destination under report/.
    """
    real = Path(path.anchor)
    for part in path.parts[1:]:
        if not real.is_dir() and (real.exists() or part == ".."):
            raise Refused(f"cannot create a new evidence directory: not a directory: {real}")
        if part == "..":
            real = real.parent
            continue
        real /= part
        if real.is_symlink():
            real = Path(os.path.realpath(real, strict=True))  # dangling: OSError
    if real.is_relative_to((REPO / "report").resolve()):
        raise Refused(f"evidence may not be written under report/: {real}")
    return real


def reserve(arg):
    """Create the evidence directory; an existing path is never written into."""
    try:
        if arg is None:
            root = destination(REPO / "target/wave5-quadratic")
            root.mkdir(parents=True, exist_ok=True)
            stamp = datetime.datetime.now(datetime.UTC).strftime("current-%Y%m%dT%H%M%SZ-")
            return Path(tempfile.mkdtemp(prefix=stamp, dir=root))
        ev = destination(REPO / arg)
        ev.mkdir(parents=True)
        return ev
    except OSError as exc:
        raise Refused(f"cannot create a new evidence directory: {exc}") from exc


def built_binary(messages, snapshot, target):
    """The one executable Cargo reports for the exported CLI, inside `target`."""
    found = []
    for line in messages.splitlines():
        try:
            message = json.loads(line)
        except ValueError:
            continue
        if (message.get("reason") == "compiler-artifact" and message.get("executable")
                and message["target"]["name"] == "gibiane"
                and message["target"]["kind"] == ["bin"]):
            found.append(message)
    if len(found) != 1:
        raise Refused(f"wanted one gibiane executable from cargo, got "
                      f"{[m['executable'] for m in found]}")
    crate = (snapshot / "crates/gibiane-cli").resolve()
    if (Path(found[0]["manifest_path"]).resolve() != crate / "Cargo.toml"
            or not Path(found[0]["target"]["src_path"]).resolve().is_relative_to(crate)):
        raise Refused("cargo did not build gibiane from the exported sources")
    reported, private = Path(found[0]["executable"]), target.resolve()
    binary = reported.resolve()
    # release/gibiane, or TRIPLE/release/gibiane when Cargo is given a build target.
    parts = binary.relative_to(private).parts if binary.is_relative_to(private) else ()
    if (len(parts) not in (2, 3) or parts[-2:] != ("release", "gibiane")
            or reported.is_symlink() or not binary.is_file()):
        raise Refused(f"unexpected gibiane executable: {reported}")
    return binary


def build_current(snapshot, target):
    """Build the exported sources into an empty target; (binary, tool versions)."""
    env = {k: v for k, v in os.environ.items()
           if k in ("CARGO_HOME", "RUSTUP_HOME") or not k.startswith(("CARGO", "RUST"))}
    # The variable also overrides a shared build.build-dir from a Cargo config file.
    env.update(CARGO_TARGET_DIR=str(target), CARGO_BUILD_BUILD_DIR=str(target),
               CARGO_INCREMENTAL="0")
    build = ["cargo", "build", "--release", "--locked", "-j", "1", "-p", "gibiane-cli",
             "--message-format=json-render-diagnostics"]
    try:
        done = subprocess.run(build, cwd=snapshot, env=env, stdout=subprocess.PIPE, text=True)
        if done.returncode:
            raise Refused("cargo build failed")
        tools = {name: subprocess.run([name, "--version"], cwd=snapshot, env=env, check=True,
                                      capture_output=True, text=True).stdout.strip()
                 for name in ("rustc", "cargo")}
    except (OSError, subprocess.CalledProcessError) as exc:
        raise Refused(f"toolchain: {exc}") from exc
    return str(built_binary(done.stdout, snapshot, target)), tools


def campaign(commit, work):
    """Oracle then engine on the files of `commit`; (status, count, report)."""
    snapshot = work / "src"
    export(commit, [*ENGINE_PATHS, CORPUS, *JUDGE_FILES], snapshot)
    for name in JUDGE_FILES:
        if (REPO / name).read_bytes() != (snapshot / name).read_bytes():
            raise Refused(f"{name} differs from {commit}")
    corpus = snapshot / CORPUS
    cases = json.loads((corpus / "manifest.json").read_text())["cases"]
    for case in cases:
        if compare.sha256(corpus / case["path"]) != case["sha256"]:
            raise Refused(f"input differs from manifest: {case['path']}")

    listings = work / "oracle"
    listings.mkdir()
    first = {c["id"]: oracle(c, corpus / c["path"], listings) for c in cases}
    binary, tools = build_current(snapshot, work / "target")
    records = [{"id": c["id"], "input_sha256": c["sha256"], "oracle": first[c["id"]],
                "engine": engine(c, corpus / c["path"], binary)} for c in cases]
    status, count = tally(records)

    def rev(path):
        return git("rev-parse", f"{commit}:{path}").decode().strip()

    report = {
        "result": status,
        "mode": "current-revision",
        "cases": len(records),
        "counts": count,
        "compatibility_claimed": 0,
        "versions": {
            "engine_base": commit,
            "engine_crates_tree": rev("crates"),
            "harness_commit": commit,
            "harness_dirty": False,
            **tools,
            "binary_sha256": compare.sha256(binary),
            "manifest_sha256": compare.sha256(corpus / "manifest.json"),
            "run_py_sha256": compare.sha256(snapshot / CORPUS / "run.py"),
            "oracle_runner_sha256": compare.sha256(snapshot / "scripts/run_cast3m_oracle.sh"),
            "source_objects": {p: rev(p) for p in [*ENGINE_PATHS, CORPUS, *JUDGE_FILES]},
        },
        "records": records,
    }
    return status, count, report


def current_main(argv):
    ev = None
    try:
        if len(argv) > 1 or any(a.startswith("-") for a in argv):
            raise Refused("usage: run.py --current [NEW_EVIDENCE_DIR]")
        commit = clean_head()
        ev = reserve(argv[0] if argv else None)
        with tempfile.TemporaryDirectory(prefix="w5-current-") as work:
            status, count, report = campaign(commit, Path(work))
        if clean_head() != commit:
            raise Refused("HEAD moved during the run")
        with (ev / "results.json").open("x") as handle:
            handle.write(json.dumps(report, indent=1) + "\n")
        return summarize(ev, status, count, report["records"])
    except Refused as exc:
        print(f"result=FAIL {exc}", file=sys.stderr)
        return 1
    finally:
        if ev:
            with contextlib.suppress(OSError):
                ev.rmdir()  # only an unused reservation is empty


def main(argv):
    if argv[:1] == ["--current"]:
        return current_main(argv[1:])
    cases = json.loads((HERE / "manifest.json").read_text())["cases"]
    if argv:
        ev = (REPO / argv[0]).resolve()
        ev.mkdir(parents=True, exist_ok=True)
        if any(ev.iterdir()):
            print(f"evidence directory is not empty: {ev}", file=sys.stderr)
            return 1
    else:
        root = REPO / "target/wave5-quadratic"
        root.mkdir(parents=True, exist_ok=True)
        stamp = datetime.datetime.now(datetime.UTC).strftime("%Y%m%dT%H%M%SZ-")
        ev = Path(tempfile.mkdtemp(prefix=stamp, dir=root))

    if (sh("git", "diff", "--quiet", BASE, "--", *ENGINE_PATHS).returncode
            or sh("git", "status", "--porcelain", "--", *ENGINE_PATHS).stdout):
        print(f"engine sources differ from {BASE}", file=sys.stderr)
        return 1
    for case in cases:
        if compare.sha256(HERE / case["path"]) != case["sha256"]:
            print(f"input differs from manifest: {case['path']}", file=sys.stderr)
            return 1

    with tempfile.TemporaryDirectory(prefix="w5-oracle-") as work:
        first = {c["id"]: oracle(c, HERE / c["path"], Path(work)) for c in cases}

    target = REPO / "target/wave5-quadratic/build"
    env = {**os.environ, "CARGO_TARGET_DIR": str(target), "CARGO_INCREMENTAL": "0",
           "CARGO_PROFILE_DEV_DEBUG": "0"}
    build = ["cargo", "build", "--release", "--locked", "-j", "2", "-p", "gibiane-cli"]
    if subprocess.run(build, cwd=REPO, env=env).returncode:
        print("result=FAIL cargo build", file=sys.stderr)
        return 1
    binary = str(target / "release/gibiane")

    records = [{"id": c["id"], "input_sha256": c["sha256"], "oracle": first[c["id"]],
                "engine": engine(c, HERE / c["path"], binary)} for c in cases]
    status, count = tally(records)
    report = {
        "result": status,
        "cases": len(records),
        "counts": count,
        "compatibility_claimed": 0,
        "versions": {
            "engine_base": sh("git", "rev-parse", BASE).stdout.strip(),
            "engine_crates_tree": sh("git", "rev-parse", f"{BASE}:crates").stdout.strip(),
            "harness_commit": sh("git", "rev-parse", "HEAD").stdout.strip(),
            "harness_dirty": bool(sh("git", "status", "--porcelain").stdout),
            "rustc": sh("rustc", "--version").stdout.strip(),
            "binary_sha256": compare.sha256(binary),
            "manifest_sha256": compare.sha256(HERE / "manifest.json"),
            "run_py_sha256": compare.sha256(__file__),
            "oracle_runner_sha256": compare.sha256(REPO / "scripts/run_cast3m_oracle.sh"),
        },
        "records": records,
    }
    (ev / "results.json").write_text(json.dumps(report, indent=1) + "\n")
    return summarize(ev, status, count, records)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
