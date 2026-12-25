#!/usr/bin/env python3
"""New isolated campaign on the current commit, or on --commit. See campaign.md.

This is not tests/third_party_candidates/verify.py, which keeps checking the
historical c072879 binary. A campaign takes no binary: it exports the commit and
builds the engine from that export inside bwrap. The harness, its pins and the
four inputs come from an export of HEAD. It writes into a new directory only.

Exit: 0 passed (the oracle may be BLOCKED), 1 a check failed, 2 refused.
"""
import argparse
import datetime
import importlib.util
import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
CORPUS = "corpus/third-party-candidates"
CAMPAIGNS = f"{CORPUS}/campaigns"
EVIDENCE = HERE / "evidence"
BUILD = ["cargo", "build", "--release", "--locked", "--offline", "-j", "2", "-p", "gibiane-cli"]
BUILD_WALL_S = 900
# Inputs written in the Funz file. The engine must report exactly these.
FUNZ_INPUTS = {"LONG": 0.30, "HAUT": 0.001, "LARG": 0.01, "F": 1.0,
               "SECT": 0.001 * 0.01, "INRZ": 0.01 * 0.001**3 / 12}
INPUT_TOL = 1e-12


def refuse(reason):
    print(f"REFUSED: {reason}", file=sys.stderr)
    sys.exit(2)


def git(repo, *args):
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    done = subprocess.run(["git", "--no-replace-objects", "-C", str(repo), *args],
                          capture_output=True, env=env)
    if done.returncode:
        refuse(f"git {args[0]} failed: {done.stderr.decode(errors='replace').strip()}")
    return done.stdout


def require_clean(repo):
    """Only earlier campaign output may differ from HEAD."""
    dirty = git(repo, "status", "--porcelain", "--untracked-files=all",
                "--", ".", f":(exclude){CAMPAIGNS}").decode()
    if dirty:
        refuse(f"the worktree differs from HEAD, commit first:\n{dirty.rstrip()}")


def check_out(out):
    out = out.resolve()
    if out == EVIDENCE or EVIDENCE in out.parents:
        refuse(f"the historical evidence is never written: {out}")
    if os.path.lexists(out):
        refuse(f"output already exists, a campaign never overwrites: {out}")
    return out


def export(repo, commit, dest):
    with tarfile.open(fileobj=io.BytesIO(git(repo, "archive", "--format=tar", commit))) as tar:
        tar.extractall(dest, filter="data")


def load(path):
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location("verify", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def toolchain(source):
    env = dict(os.environ, RUSTUP_AUTO_INSTALL="0")
    done = subprocess.run(["rustc", "--print", "sysroot"], cwd=source, env=env,
                          capture_output=True, text=True)
    if done.returncode:
        refuse(f"pinned Rust toolchain unavailable: {done.stderr.strip()}")
    return Path(done.stdout.strip())


def build(verify, source, target, sysroot):
    """Fixed sandbox paths, so the same commit and toolchain give the same bytes."""
    command = ["timeout", "--signal=KILL", str(BUILD_WALL_S), *verify.bwrap(
        "--ro-bind-try", "/etc/alternatives", "/etc/alternatives",
        "--ro-bind", str(sysroot), "/toolchain", "--ro-bind", str(source), "/src",
        "--bind", str(target), "/target", "--chdir", "/src",
        "--setenv", "PATH", "/toolchain/bin:/usr/bin", "--setenv", "RUSTC", "/toolchain/bin/rustc",
        "--setenv", "CARGO_HOME", "/tmp/cargo", "--setenv", "CARGO_TARGET_DIR", "/target",
        "--setenv", "CARGO_INCREMENTAL", "0"), *BUILD]
    done = subprocess.run(command, capture_output=True, stdin=subprocess.DEVNULL, text=True, errors="replace")
    if done.returncode:
        print(done.stderr[-4000:], file=sys.stderr)
        refuse(f"confined build failed with exit {done.returncode}")
    version = subprocess.run([str(sysroot / "bin/rustc"), "-vV"], capture_output=True, text=True).stdout
    return target / "release/gibiane", version


def invariants(verify, run, oracle_result):
    """Checks on the one executed case, fixed before any campaign."""
    try:
        summary = json.loads(run["stdout"].strip().splitlines()[-1])
        scalars = summary["scalars"]
    except (IndexError, ValueError, KeyError, TypeError):
        summary, scalars = {}, {}
    printed = verify.displacement(run["stdout"])
    full = scalars.get("DEP_P2")
    checks = {
        "exit_zero": run["exit_code"] == 0,
        "summary_ok_and_finished": summary.get("status") == "ok" and summary.get("finished") is True,
        "no_warning": summary.get("warnings") == [],
        "no_file_created": run["files_created"] == [],
        "inputs_as_written": all(
            name in scalars and abs(scalars[name] - want) <= INPUT_TOL * abs(want)
            for name, want in FUNZ_INPUTS.items()),
        "deflects_with_the_load": full is not None and full < 0,
        "printed_matches_analytical": verify.compare(printed)["pass"],
        "full_precision_matches_analytical": verify.compare(full)["pass"],
    }
    if oracle_result["status"] == "ok":
        reference = oracle_result["numeric"]["value"]
        checks["matches_oracle"] = (printed is not None and bool(reference)
                                    and abs(printed - reference) <= verify.REL_TOL * abs(reference))
    return checks


def resolve(repo, rev):
    return git(repo, "rev-parse", "--verify", "--end-of-options", f"{rev}^{{commit}}").decode().strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, help="new directory, default campaigns/<commit>")
    parser.add_argument("--commit", default="HEAD", help="engine revision to build, default HEAD")
    opts = parser.parse_args()

    for tool in ("bwrap", "prlimit", "timeout", "git", "rustc"):
        if not shutil.which(tool):
            refuse(f"required tool missing: {tool}")
    require_clean(REPO)
    head = resolve(REPO, "HEAD")
    commit = resolve(REPO, opts.commit)
    out = check_out(opts.out or REPO / CAMPAIGNS / commit[:12])

    with tempfile.TemporaryDirectory(prefix="gibiane-campaign-") as tmp:
        harness, source, target = (Path(tmp) / name for name in ("harness", "src", "target"))
        for directory in (harness, source, target):
            directory.mkdir()
        export(REPO, head, harness)
        export(REPO, commit, source)
        if (harness / CORPUS / "campaign.py").read_bytes() != Path(__file__).read_bytes():
            refuse("this campaign.py is not the one committed at HEAD")
        verify = load(harness / "tests/third_party_candidates/verify.py")

        corpus = harness / CORPUS
        pinned = {path: want for path, want, _, _ in verify.CANDIDATES.values()} | verify.LICENSES
        data = {name: verify.checked_bytes(corpus / name, want) for name, want in pinned.items()}
        verify.check_manifest(corpus / "manifest.json")

        sysroot = toolchain(source)
        oracle_result = verify.oracle(data[verify.FUNZ])  # before any run of our engine
        binary, rustc_version = build(verify, source, target, sysroot)
        binary_sha = verify.sha(binary.read_bytes())
        binary.chmod(0o500)
        stated = subprocess.run(
            ["timeout", "--signal=KILL", str(verify.WALL_S), "prlimit", *verify.LIMITS,
             *verify.bwrap("--ro-bind", str(binary), "/gibiane"), "/gibiane", "--version"],
            capture_output=True, text=True)

        results = []
        for name, (path, want, repository, upstream) in verify.CANDIDATES.items():
            entry = {"id": name, "path": path, "sha256": want, "repository": repository, "commit": upstream,
                     "parse": verify.sandboxed(binary, data[path], ["run", "--parse-only"])}
            if path == verify.FUNZ:
                entry["execution"] = verify.sandboxed(binary, data[path], ["run", "--json-summary"])
                entry["invariants"] = invariants(verify, entry["execution"], oracle_result)
                entry["oracle"] = oracle_result["status"]
            else:
                entry["execution"] = {"status": "NOT_EXECUTED", "reason": verify.NOT_EXECUTED[name]}
                entry["invariants"] = None
                entry["oracle"] = "NOT_RUN: same missing resources"
            results.append(entry)
        if verify.sha(binary.read_bytes()) != binary_sha:
            refuse("the built binary changed during the campaign")

        executed = [r for r in results if r["invariants"] is not None]
        summary = {
            "candidates": len(results),
            "parsed": sum(r["parse"]["exit_code"] == 0 for r in results),
            "executed": len(executed),
            "invariants_pass": sum(all(r["invariants"].values()) for r in executed),
            "not_executed": {r["id"]: r["execution"]["reason"] for r in results if r["invariants"] is None},
            "oracle_compared": int("numeric" in oracle_result),
        }
        passed = (summary["parsed"] == len(results) and summary["invariants_pass"] == len(executed) == 1
                  and (oracle_result["status"] == "BLOCKED"
                       or oracle_result["status"] == "ok" and oracle_result["numeric"]["pass"]))
        verdict = "FAIL" if not passed else "PASS" if oracle_result["status"] == "ok" else "PASS_ORACLE_BLOCKED"
        report = {
            "verdict": verdict,
            "date_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
            "source": {"commit": commit, "tree": git(REPO, "rev-parse", f"{commit}^{{tree}}").decode().strip()},
            "harness_commit": head,
            "binary": {"sha256": binary_sha, "version": stated.stdout.strip(), "build": " ".join(BUILD),
                       "rustc": rustc_version.strip().splitlines()},
            "harness_sha256": {p: verify.sha((harness / p).read_bytes()) for p in (
                f"{CORPUS}/campaign.py", "tests/third_party_candidates/verify.py",
                "scripts/run_cast3m_oracle.sh", "scripts/install_cast3m.sh")},
            "inputs_sha256": {name: verify.sha(value) for name, value in data.items()}
            | {"manifest.json": verify.sha((corpus / "manifest.json").read_bytes())},
            "expected_dep_P2": verify.EXPECTED, "rel_tolerance": verify.REL_TOL, "input_tolerance": INPUT_TOL,
            "limits": {"wall_s": verify.WALL_S, "prlimit": verify.LIMITS, "build_wall_s": BUILD_WALL_S,
                       "oracle_wall_s": verify.ORACLE_WALL_S, "oracle_prlimit": verify.ORACLE_LIMITS},
            "oracle": oracle_result, "summary": summary, "results": results,
        }

    require_clean(REPO)
    if resolve(REPO, "HEAD") != head:
        refuse("HEAD moved during the campaign")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.mkdir()
    with open(out / "results.json", "x") as handle:
        handle.write(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"verdict": verdict, "results": str(out / "results.json"), "commit": commit,
                      "binary_sha256": binary_sha, "oracle": oracle_result, "summary": summary}, indent=2))
    sys.exit(0 if passed else 1)


if __name__ == "__main__":
    main()
