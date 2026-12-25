#!/usr/bin/env python3
"""Verify the four third-party candidates against a pinned gibiane binary.

Order: fingerprints (refuse on any mismatch), Cast3M oracle on the standalone
case inside bwrap, --parse-only on all four, then one execution of the
standalone Funz case. The other three are never executed.

Exit: 0 verified (the oracle may be BLOCKED), 1 a check failed, 2 refused.
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
BINARY_SHA = "582faa72e7afd7d1963d89718eb2b8b5b8e558986f1b2cee9b57e67015899989"
BINARY_COMMIT = "c072879fbed48a7d8c8fa7b2d63fe0b27fd41789"
FUNZ = "fz-cast3m/poutre.dgibi"

# Pinned here as well as in manifest.json, so editing both a file and the
# manifest is still refused. Each id owns its whole tuple:
# (path, sha256, repository, commit). This table, not the manifest, drives the run.
CANDIDATES = {
    "fz-cast3m-poutre": (
        FUNZ, "9702f5c333eaa07e1bfc902c97d30d0d0d06d68347a879f650f26971ed527d4c",
        "https://github.com/Funz/fz-Cast3M", "c4038746236f482a9336bd01a76c081d04472b47"),
    "kd-railway-modal": (
        "kd-railway/KD_ModeModal.dgibi", "2e39d9c575302a083164b6c4fc1baa04b2b5a8fd3c1134bbdce2595a5574f9de",
        "https://github.com/lekhuong/KD-Railway", "14bd33d83949a0313df540278d12d804e790d881"),
    "failurecriteria-ct20-2d": (
        "failurecriteria/ct20_2d.dgibi", "d0093725b34e4c400330946883663743de492949503ad05ea5d56f5f6d06400e",
        "https://github.com/thelfer/FailureCriteria", "2a2ece2fce1db8d4c82fa4e2c9c6b27eaff042d5"),
    "failurecriteria-psnt2-shear": (
        "failurecriteria/psnt2_shear.dgibi", "ad4f111a2eee383f15b1498d60c0c172c15827eaab387658ec82f7cc982ae060",
        "https://github.com/thelfer/FailureCriteria", "2a2ece2fce1db8d4c82fa4e2c9c6b27eaff042d5"),
}
LICENSES = {
    "fz-cast3m/LICENSE": "853f9b0852787a85390f3ec3b442ae16a9ac644aa1d0d552c1c1ddc4f3d2cd3c",
    "kd-railway/LICENSE": "a2010f343487d3f7618affe54f789f5487602331c0a8d03f49e9a7c547cf0499",
    "failurecriteria/LICENSE": "20c17d8b8c48a600800dfd14f95d5cb9ff47066a9641ddeab48dc54aec96e331",
}
NOT_EXECUTED = {
    "kd-railway-modal": "undefined inputs: Mk ASEC L Nbe EK IK FMAXK TBAS",
    "failurecriteria-ct20-2d": "missing ../mesh/ct20_2d.med and ./src/libUmatBehaviour.so; no external loading",
    "failurecriteria-psnt2-shear": "missing ../mesh/nt2_10.med and ./src/libUmatBehaviour.so; no external loading",
}

# Analytical reference, fixed before the run: end deflection of a cantilever,
# u = -F L^3 / (3 E I), I = b h^3 / 12, with the constants written in the file.
# The two-node Euler-Bernoulli element is exact at its nodes for an end load, so
# the only expected gap is print rounding: MESS writes 6 significant digits
# (1PE12.5), at most 5e-6 relative. 1e-5 covers it on either engine.
EXPECTED = -(1.0 * 0.30**3) / (3 * 210e9 * (0.01 * 0.001**3 / 12))
REL_TOL = 1e-5

LIMITS = ["--cpu=10", "--as=1073741824", "--fsize=1048576", "--core=0"]
WALL_S = 30
ORACLE_WALL_S = 120
ORACLE_LIMITS = ["--cpu=90", "--as=4294967296", "--fsize=67108864", "--core=0"]
# Copied from scripts/run_cast3m_oracle.sh, which the confined run replaces.
# test_verify.py runs both on the same outputs.
ORACLE_ERRORS = re.compile(
    r"\*{3,}\s*(ERREUR|ERROR)\b|^\s*(ERREUR|ERROR)\b|ARRET\s+ANORMAL|ABNORMAL\s+(STOP|TERMINATION)",
    re.I,
)
REAL = r"[+-]?\d+\.\d*E[+-]\d{2,3}"
ORACLE_MEASURE = re.compile(rf"[ \t]*ERREUR[ \t]+{REAL}(?:[ \t]+[A-Z_]+[ \t]+{REAL})*[ \t]*")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def refuse(reason):
    print(f"REFUSED: {reason}", file=sys.stderr)
    sys.exit(2)


def checked_bytes(path, want):
    try:
        data = path.read_bytes()
    except OSError as error:
        refuse(f"cannot read {path}: {error.strerror}")
    if sha(data) != want:
        refuse(f"SHA256 mismatch for {path}: {sha(data)}")
    return data


def check_manifest(path):
    """Refuse unless the manifest lists each pinned candidate once, unchanged."""
    try:
        entries = json.loads(path.read_text())["candidates"]
        ids = [c["id"] for c in entries]
        if sorted(ids) != sorted(CANDIDATES):
            refuse(f"manifest ids must be each pinned id exactly once, got: {sorted(ids)}")
        for c in entries:
            got = (c["path"], c["sha256"], c["repository"], c["commit"])
            raw = c["repository"].replace("github.com", "raw.githubusercontent.com")
            if got != CANDIDATES[c["id"]] or not c["url"].startswith(f"{raw}/{c['commit']}/"):
                refuse(f"manifest entry differs from the pin: {c['id']}")
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as error:
        refuse(f"unreadable or incomplete manifest: {error!r}")


def sandboxed(binary, script, args):
    """Run the engine on a private copy of one file: no network, no host files
    beyond /usr, a throwaway writable directory, CPU, memory and time limits."""
    with tempfile.TemporaryDirectory(prefix="gibiane-cand-") as tmp:
        work = Path(tmp) / "work"
        work.mkdir()
        (work / "case.dgibi").write_bytes(script)
        command = [
            "timeout", "--signal=KILL", str(WALL_S), "prlimit", *LIMITS,
            "bwrap", "--unshare-all", "--die-with-parent", "--new-session", "--clearenv",
            "--ro-bind", "/usr", "/usr", "--symlink", "usr/lib", "/lib",
            "--symlink", "usr/lib64", "/lib64", "--proc", "/proc", "--dev", "/dev",
            "--ro-bind", str(binary), "/gibiane", "--bind", str(work), "/work", "--chdir", "/work",
            "/gibiane", *args, "case.dgibi",
        ]
        done = subprocess.run(command, capture_output=True, stdin=subprocess.DEVNULL)
        return {
            "exit_code": done.returncode,
            "stdout": done.stdout.decode("latin-1"),
            "stderr": done.stderr.decode("latin-1"),
            "files_created": sorted(p.name for p in work.iterdir() if p.name != "case.dgibi"),
        }


def displacement(text):
    found = re.findall(r"dep_P2=\s*([-+]?\d+\.\d+E[-+]?\d+)", text)
    return float(found[-1]) if found else None


def compare(value):
    if value is None:
        return {"value": None, "rel_error": None, "pass": False}
    error = abs(value - EXPECTED) / abs(EXPECTED)
    return {"value": value, "rel_error": error, "pass": error <= REL_TOL}


def bwrap(*binds):
    """No network, a cleared environment, /usr read-only, plus the given mounts."""
    return ["bwrap", "--unshare-all", "--die-with-parent", "--new-session", "--clearenv",
            "--ro-bind", "/usr", "/usr", "--symlink", "usr/bin", "/bin",
            "--symlink", "usr/lib", "/lib", "--symlink", "usr/lib64", "/lib64",
            "--proc", "/proc", "--dev", "/dev", "--tmpfs", "/tmp", *binds]


def cast3m_failed(stdout_log, stderr_log):
    """Line by line, as the runner reads them. A measured ERREUR quantity is
    accepted on stdout only."""
    for log, measures in ((stdout_log, True), (stderr_log, False)):
        with open(log, encoding="latin-1") as handle:
            for line in handle:
                if ORACLE_ERRORS.search(line) and not (measures and ORACLE_MEASURE.fullmatch(line.rstrip("\n"))):
                    return True
    return False


def within_wall_limit(command, **streams):
    """None means the wall limit expired here. An exit code cannot say so: a
    program may exit 124 or 137, or be killed, well within the limit.

    The expiry kills bwrap. --die-with-parent then takes down the PID namespace,
    so descendants go too, setsid ones included."""
    try:
        return subprocess.run(command, stdin=subprocess.DEVNULL, timeout=ORACLE_WALL_S, **streams)
    except subprocess.TimeoutExpired:
        return None


def oracle(script):
    """Cast3M on these bytes, only ever inside bwrap. Anything short of a verified
    install that runs there is BLOCKED; nothing falls back to the host.

    scripts/run_cast3m_oracle.sh is not used: it gives the launcher a writable
    copy of the input. Here the launcher reads a read-only mount, which it can
    neither write, replace nor remount.

    What is launched is a private copy of the install, mounted read-only at its
    recorded path and verified there, so replacing a file of the install between
    the verification and the launch changes nothing that runs. The copy and the
    install are both verified again afterwards."""
    def blocked(reason, **more):
        return {"status": "BLOCKED", "reason": reason, **more}

    root = Path(os.environ.get("GIBIANE_BENCH_ROOT", Path.home() / ".local/share/gibiane-benchmark"))
    manifest = root / "oracle-manifest.json"
    try:
        raw = manifest.read_bytes()
        record = json.loads(raw)
        status = record["status"]
    except (OSError, ValueError, KeyError, TypeError):
        return blocked(f"no readable oracle manifest at {manifest}; see docs/oracle-status.md")
    traced = {"manifest_sha256": sha(raw)}
    if status != "VERIFIED":
        return blocked(f"oracle manifest status is {status}: {record.get('reason', 'no reason recorded')}", **traced)
    install = Path(str(record.get("install_dir", "")))
    resolved = install.resolve()
    if not install.is_absolute() or not install.is_dir() or resolved == Path.home() or resolved in Path.home().parents:
        return blocked(f"recorded install directory cannot be mounted alone: {install}", **traced)
    launcher = Path(str(record.get("launcher_path")))
    if ".." in launcher.parts or not launcher.is_relative_to(install):
        return blocked(f"recorded launcher is not inside the install directory: {launcher}", **traced)

    with tempfile.TemporaryDirectory(prefix="gibiane-oracle-") as tmp:
        case, copy, log, errors = (Path(tmp) / n for n in ("poutre.dgibi", "manifest.json", "stdout", "stderr"))
        case.write_bytes(script)
        case.chmod(0o444)
        copy.write_bytes(raw)
        snapshot = Path(tmp) / "install"
        try:
            shutil.copytree(install, snapshot, symlinks=True)
        except (OSError, shutil.Error) as error:
            return blocked(f"cannot copy the install: {str(error)[-500:]}", **traced)
        limited = ["prlimit", *ORACLE_LIMITS]

        def sandbox(tree):
            return [*limited, *bwrap(
                "--unshare-user", "--disable-userns",
                "--ro-bind-try", "/etc/alternatives", "/etc/alternatives",
                "--ro-bind", str(copy), "/bench/oracle-manifest.json",
                "--ro-bind", str(tree), str(install),
                "--setenv", "PATH", "/usr/bin", "--setenv", "HOME", "/tmp",
                "--setenv", "GIBIANE_BENCH_ROOT", "/bench")]

        def verify_install(tree):
            return within_wall_limit(
                [*sandbox(tree), "--ro-bind", str(REPO / "scripts"), "/scripts",
                 "/scripts/install_cast3m.sh", "--verify"],
                capture_output=True)

        def verified(tree):
            check = verify_install(tree)
            return check is not None and not check.returncode

        check = verify_install(snapshot)
        if check is None:
            return blocked(f"install check hit the {ORACLE_WALL_S} s wall limit", **traced)
        if check.returncode:
            return blocked("install not verified inside bwrap: "
                           f"{check.stderr.decode(errors='replace').strip()[-500:]}", **traced)
        with open(log, "wb") as out, open(errors, "wb") as err:
            done = within_wall_limit(
                [*sandbox(snapshot), "--tmpfs", "/work", "--ro-bind", str(case), "/work/poutre.dgibi",
                 "--chdir", "/work", str(launcher), "poutre.dgibi"],
                stdout=out, stderr=err)
        try:
            processed = sha(case.read_bytes())
        except OSError:
            processed = None
        report = {"status": "ok", "exit_code": None if done is None else done.returncode,
                  "version": record.get("version"),
                  "input_sha256": processed, "launcher_sha256": record.get("launcher_sha256"),
                  "confined": True, **traced}
        if processed != sha(script):
            return report | {"status": "input_mismatch"}
        if not all(verified(tree) for tree in (snapshot, install)):
            return report | {"status": "install_mismatch"}
        text = log.read_text(encoding="latin-1")
        if done is None:
            report["status"] = "timeout"
        elif cast3m_failed(log, errors):
            report["status"] = "cast3m_error"
        elif done.returncode:
            report["status"] = "crash"
        else:
            report["numeric"] = compare(displacement(text))
        return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--corpus", type=Path, default=REPO / "corpus/third-party-candidates")
    parser.add_argument("--out", type=Path, help="write results.json here")
    opts = parser.parse_args()

    for tool in ("bwrap", "prlimit", "timeout"):
        if not shutil.which(tool):
            refuse(f"isolation tool missing: {tool}")

    pinned = {path: want for path, want, _, _ in CANDIDATES.values()} | LICENSES
    data = {name: checked_bytes(opts.corpus / name, want) for name, want in pinned.items()}
    check_manifest(opts.corpus / "manifest.json")
    binary_bytes = checked_bytes(opts.binary, BINARY_SHA)

    with tempfile.TemporaryDirectory(prefix="gibiane-bin-") as tmp:
        binary = Path(tmp) / "gibiane"  # the hashed bytes are the ones run
        binary.write_bytes(binary_bytes)
        binary.chmod(0o500)

        oracle_result = oracle(data[FUNZ])
        results = []
        for name, (path, want, _, _) in CANDIDATES.items():
            script = data[path]
            entry = {"id": name, "sha256": want,
                     "parse": sandboxed(binary, script, ["run", "--parse-only"])}
            if path == FUNZ:
                run = sandboxed(binary, script, ["run", "--json-summary"])
                entry["execution"] = run
                entry["numeric"] = compare(displacement(run["stdout"]))
            else:
                entry["execution"] = {"status": "NOT_EXECUTED", "reason": NOT_EXECUTED[name]}
                entry["numeric"] = None
            results.append(entry)

    total = len(results)
    executed = [r for r in results if "exit_code" in r["execution"]]
    summary = {
        "candidates": total,
        "parsed": sum(r["parse"]["exit_code"] == 0 for r in results),
        "executed_ok": sum(r["execution"]["exit_code"] == 0 for r in executed),
        "not_executed": total - len(executed),
        "analytical_pass": sum(bool(r["numeric"] and r["numeric"]["pass"]) for r in results),
        "oracle_compared": int("numeric" in oracle_result),
    }
    report = {
        "binary_sha256": BINARY_SHA, "binary_commit": BINARY_COMMIT,
        "expected_dep_P2": EXPECTED, "rel_tolerance": REL_TOL,
        "limits": {"wall_s": WALL_S, "prlimit": LIMITS},
        "oracle": oracle_result, "summary": summary, "results": results,
    }
    text = json.dumps(report, indent=2) + "\n"
    if opts.out:
        opts.out.mkdir(parents=True, exist_ok=True)
        (opts.out / "results.json").write_text(text)
    print(json.dumps({"oracle": oracle_result, "summary": summary}, indent=2))

    ok = (summary["parsed"] == total and summary["executed_ok"] == 1
          and summary["analytical_pass"] == 1
          and oracle_result["status"] in ("BLOCKED", "ok")
          and oracle_result.get("numeric", {"pass": True})["pass"])
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
