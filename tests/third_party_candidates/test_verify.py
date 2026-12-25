#!/usr/bin/env python3
"""Refusal and confinement tests for verify.py. Needs no engine run.

The oracle tests use a shell FAKE: they say nothing about Cast3M. It is only
ever run inside bwrap, its registration included."""
import contextlib
import importlib.util
import io
import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

HERE = Path(__file__).resolve().parent
CORPUS = HERE.parents[1] / "corpus/third-party-candidates"


class Refusals(unittest.TestCase):
    def refused(self, edit, message):
        with tempfile.TemporaryDirectory() as tmp:
            corpus = Path(tmp) / "corpus"
            shutil.copytree(CORPUS, corpus)
            binary = Path(tmp) / "gibiane"
            binary.write_text(f"#!/bin/sh\ntouch {tmp}/ran\n")
            binary.chmod(0o755)
            edit(corpus)
            done = subprocess.run(
                [sys.executable, str(HERE / "verify.py"), "--binary", str(binary), "--corpus", str(corpus)],
                capture_output=True, text=True)
            self.assertEqual(done.returncode, 2, done.stderr)
            self.assertIn(message, done.stderr)
            self.assertFalse((Path(tmp) / "ran").exists())

    def append(self, name):
        def edit(corpus):
            with open(corpus / name, "ab") as handle:
                handle.write(b"\n")
        return edit

    def test_changed_script(self):
        self.refused(self.append("fz-cast3m/poutre.dgibi"), "SHA256 mismatch")

    def test_changed_license(self):
        self.refused(self.append("kd-railway/LICENSE"), "SHA256 mismatch")

    def test_changed_commit(self):
        def edit(corpus):
            manifest = corpus / "manifest.json"
            manifest.write_text(manifest.read_text().replace("c4038746236f", "0000000000ff"))
        self.refused(edit, "differs from the pin")

    def test_wrong_binary(self):
        self.refused(lambda corpus: None, "SHA256 mismatch")


def entries(change):
    """An edit that rewrites the candidate list of the copied manifest."""
    def edit(corpus):
        path = corpus / "manifest.json"
        manifest = json.loads(path.read_text())
        change(manifest["candidates"])
        path.write_text(json.dumps(manifest))
    return edit


def load():
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location("verify", HERE / "verify.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def swap(listed, first, second, *keys):
    for key in keys:
        listed[first][key], listed[second][key] = listed[second][key], listed[first][key]


class Identity(unittest.TestCase):
    """Runs verify.main in process with every launch recorded instead of run, on
    a binary whose hash is accepted, so only the identity checks can stop it."""

    def launches(self, edit):
        verify = load()
        calls = []

        def oracle(script):
            calls.append("oracle")
            return {"status": "BLOCKED"}

        def record(command, **options):
            work = Path(command[command.index("/work") - 1])
            calls.append(("--parse-only" in command, (work / "case.dgibi").read_bytes()))
            return subprocess.CompletedProcess(command, 0, b"dep_P2= -5.14286E-02", b"")

        with tempfile.TemporaryDirectory() as tmp:
            corpus = Path(tmp) / "corpus"
            shutil.copytree(CORPUS, corpus)
            edit(corpus)
            binary = Path(tmp) / "gibiane"
            binary.write_bytes(b"stand-in")
            verify.BINARY_SHA = verify.sha(b"stand-in")
            argv = ["verify.py", "--binary", str(binary), "--corpus", str(corpus)]
            err = io.StringIO()
            with mock.patch.object(sys, "argv", argv), mock.patch.object(verify.subprocess, "run", record), \
                    mock.patch.object(verify, "oracle", oracle), \
                    contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err), \
                    self.assertRaises(SystemExit) as stop:
                verify.main()
        return stop.exception.code, err.getvalue(), calls

    def refused(self, edit, message="manifest"):
        code, err, calls = self.launches(edit)
        self.assertEqual((code, calls), (2, []), err)
        self.assertIn(message, err)

    def accepted(self, edit):
        code, err, calls = self.launches(edit)
        self.assertEqual(code, 0, err)
        self.assertEqual(calls[0], "oracle")
        parsed = [script for parse_only, script in calls[1:] if parse_only]
        executed = [script for parse_only, script in calls[1:] if not parse_only]
        self.assertEqual(len(set(parsed)), 4)
        self.assertEqual(executed, [(CORPUS / "fz-cast3m/poutre.dgibi").read_bytes()])

    def test_intact_corpus(self):
        self.accepted(lambda corpus: None)

    def test_reordered_entries(self):
        self.accepted(entries(list.reverse))

    def test_substituted_path_and_sha(self):
        def change(listed):
            listed[2].update(path=listed[3]["path"], sha256=listed[3]["sha256"])
        self.refused(entries(change), "failurecriteria-ct20-2d")

    def test_swapped_tuples(self):
        self.refused(entries(lambda listed: swap(listed, 2, 3, "path", "sha256", "url")))

    def test_swapped_ids(self):
        self.refused(entries(lambda listed: swap(listed, 2, 3, "id")))

    def test_swapped_file_contents(self):
        def edit(corpus):
            first = corpus / "failurecriteria/ct20_2d.dgibi"
            second = corpus / "failurecriteria/psnt2_shear.dgibi"
            a, b = first.read_bytes(), second.read_bytes()
            first.write_bytes(b)
            second.write_bytes(a)
        self.refused(edit, "SHA256 mismatch")

    def test_changed_repository(self):
        self.refused(entries(lambda listed: listed[0].update(repository="https://github.com/other/repo")))

    def test_url_of_another_repository(self):
        self.refused(entries(lambda listed: listed[0].update(url=listed[1]["url"])))

    def test_duplicate_entry(self):
        self.refused(entries(lambda listed: listed.append(dict(listed[0]))))

    def test_duplicate_replaces_another(self):
        self.refused(entries(lambda listed: listed.__setitem__(2, dict(listed[3]))))

    def test_missing_entry(self):
        self.refused(entries(lambda listed: listed.pop()))

    def test_entry_without_id(self):
        self.refused(entries(lambda listed: listed[0].pop("id")))


GOOD = "echo ' dep_P2= -5.14286E-02'"
BAD = "echo ' dep_P2= -9.00000E-02'"
# Each one tries to change what the launcher processes. $1 is the input.
MUTATIONS = {
    "append": 'echo "* x" >> "$1"',
    "overwrite": 'echo "* x" > "$1"',
    "chmod_then_write": 'chmod u+w "$1" && echo "* x" >> "$1"',
    "sed_in_place": "sed -i 's/0\\.30/0.31/' \"$1\"",
    "replace_by_rename": 'echo x > other && mv -f other "$1"',
    "unlink_and_recreate": 'rm -f "$1" && echo x > "$1"',
    "move_aside": 'mv "$1" aside',
    "rewrite_then_restore": 'cp "$1" /tmp/keep && echo x > "$1" && cat /tmp/keep > "$1"',
    "remount_in_new_namespace": 'echo x > /tmp/other && unshare -Urm mount --bind /tmp/other "$1"',
}


MEASURED = " ERREUR 1.00000E-03"
BANNER = " ***** ERREUR ***** dans l'operateur REPETER"
# name: (stdout after the displacement, stderr, exit code, status)
OUTPUTS = {
    "plain": ("", "", 0, "ok"),
    "measured_quantity": (MEASURED, "", 0, "ok"),
    "measured_with_labels": (" ERREUR 2.66454E-15 FLUX 1.00000E+00", "", 0, "ok"),
    "measured_negative_crlf": (" ERREUR -1.5E-101\r", "", 0, "ok"),
    "echo_of_a_literal": (" $ MESS 'ERREUR' ER 'FLUX' (MAXI Q) ;", "", 0, "ok"),
    "echoed_banner": (" $ ***** ERREUR 5 *****", "", 0, "cast3m_error"),
    "banner": (BANNER, "", 0, "cast3m_error"),
    "error_number": (" ERREUR 5", "", 0, "cast3m_error"),
    "abnormal_stop": (" ARRET ANORMAL", "", 0, "cast3m_error"),
    "banner_after_measure": (f"{MEASURED}\n{BANNER}", "", 0, "cast3m_error"),
    "banner_on_stderr": ("", f"{BANNER}\n", 0, "cast3m_error"),
    "measure_on_stderr": ("", f"{MEASURED}\n", 0, "cast3m_error"),
    "banner_after_page_break": (f"\f{BANNER}", "", 0, "cast3m_error"),
    "measure_after_page_break": (f"\f{MEASURED}", "", 0, "cast3m_error"),
    "page_break_line_before_measure": (f"\f\n{MEASURED}", "", 0, "ok"),
    "stars_on_the_line_before": (f" *****\n{MEASURED}", "", 0, "ok"),
    "stop_split_over_two_lines": (" ARRET\n ANORMAL", "", 0, "ok"),
    "non_zero_exit": ("", "", 3, "crash"),
    "measure_and_non_zero_exit": (MEASURED, "", 3, "crash"),
    "banner_and_non_zero_exit": (BANNER, "", 3, "cast3m_error"),
}
# The codes a wall limit used to be read from, reached well within the limit.
for name, end in {"exit_124": 124, "exit_137": 137, "sigkill": "kill -KILL $$"}.items():
    OUTPUTS |= {name: ("", "", end, "crash"),
                f"{name}_after_error": (" ERREUR 5", "", end, "cast3m_error"),
                f"{name}_after_stderr_error": ("", " ERREUR 5\n", end, "cast3m_error")}


def running(marker):
    """Host processes, outside any sandbox, with `marker` as an argument."""
    found = []
    for cmdline in Path("/proc").glob("[0-9]*/cmdline"):
        try:
            if marker.encode() in cmdline.read_bytes().split(b"\0"):
                found.append(int(cmdline.parent.name))
        except OSError:
            pass
    return found


class Oracle(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.root = self.tmp / "root"
        self.root.mkdir()
        self.verify = load()
        self.script = (CORPUS / "fz-cast3m/poutre.dgibi").read_bytes()

    def install(self, body):
        """Register a fake whose non-smoke run is `body`, without leaving bwrap."""
        fake = self.tmp / "fake"
        (fake / "bin").mkdir(parents=True, exist_ok=True)
        launcher = fake / "bin/castem99"
        launcher.write_text("#!/usr/bin/env bash\n"
                            "if grep -q ORACLE_OK \"$1\"; then echo ' ORACLE_OK'; exit 0; fi\n" + body + "\n")
        launcher.chmod(0o755)
        scripts = HERE.parents[1] / "scripts"
        subprocess.run(self.verify.bwrap(
            "--ro-bind-try", "/etc/alternatives", "/etc/alternatives", "--ro-bind", str(scripts), str(scripts), "--ro-bind", str(fake), str(fake),
            "--bind", str(self.root), str(self.root), "--setenv", "PATH", "/usr/bin",
            "--setenv", "GIBIANE_BENCH_ROOT", str(self.root),
            str(scripts / "install_cast3m.sh"), "--existing", str(fake)), check=True, capture_output=True)
        return launcher

    def run_oracle(self):
        with mock.patch.dict(os.environ, {"GIBIANE_BENCH_ROOT": str(self.root)}):
            return self.verify.oracle(self.script)

    def assert_original_processed(self, result):
        self.assertEqual(result["status"], "ok", result)
        self.assertEqual(result["input_sha256"], self.verify.sha(self.script))
        self.assertTrue(result["numeric"]["pass"], result)

    def test_missing_and_blocked_manifest_launch_nothing(self):
        with mock.patch.object(self.verify.subprocess, "run", side_effect=AssertionError("launched")):
            self.assertEqual(self.run_oracle()["status"], "BLOCKED")
            (self.root / "oracle-manifest.json").write_text('{"status": "BLOCKED", "reason": "none"}')
            result = self.run_oracle()
        self.assertEqual((result["status"], result["reason"]), ("BLOCKED", "oracle manifest status is BLOCKED: none"))

    def test_verified_oracle_never_leaves_bwrap(self):
        self.install(GOOD)
        real, commands = subprocess.run, []

        def record(command, **options):
            commands.append(command)
            return real(command, **options)

        with mock.patch.object(self.verify.subprocess, "run", record):
            self.assert_original_processed(self.run_oracle())
        self.assertEqual(len(commands), 4)  # verify, launch, verify the copy and the install
        for command in commands:
            self.assertEqual(command[0], "prlimit")
            self.assertIn("--disable-userns", command)
            self.assertLess(command.index("bwrap"), next(
                i for i, a in enumerate(command) if a.endswith(("install_cast3m.sh", "castem99")) and i))

    def test_launcher_sees_no_host_and_no_network(self):
        escaped = self.tmp / "escaped"
        self.install(f"touch {escaped} 2>/dev/null\n"  # succeeds only in the private /tmp
                     f"if [ -e {HERE}/verify.py ] || (exec 3<>/dev/tcp/1.1.1.1/53) 2>/dev/null;"
                     f" then {BAD}; else {GOOD}; fi")
        self.assert_original_processed(self.run_oracle())
        self.assertFalse(escaped.exists())

    def test_input_mutations_fail(self):
        for name, mutation in MUTATIONS.items():
            with self.subTest(name):
                shutil.rmtree(self.tmp / "fake", ignore_errors=True)
                self.install(f"if {{ {mutation}; }} 2>/dev/null; then {BAD}; else {GOOD}; fi")
                self.assert_original_processed(self.run_oracle())

    def test_mutations_work_on_an_unprotected_input(self):
        """Control: without the read-only mount each of them takes effect. The
        remount is left out, some hosts already refuse nested user namespaces."""
        for name, mutation in MUTATIONS.items():
            if name == "remount_in_new_namespace":
                continue
            with self.subTest(name):
                work = self.tmp / name
                work.mkdir()
                (work / "poutre.dgibi").write_bytes(self.script)
                done = subprocess.run(
                    [*self.verify.bwrap("--unshare-user", "--bind", str(work), "/work", "--chdir", "/work"),
                     "bash", "-c", mutation, "bash", "poutre.dgibi"], capture_output=True, text=True)
                self.assertEqual(done.returncode, 0, done.stderr)

    def test_input_absent_or_different_after_the_run_is_refused(self):
        self.install(GOOD)
        real = subprocess.run
        for name, change in {"different": lambda p: (p.chmod(0o600), p.write_bytes(b"x")),
                             "absent": lambda p: p.unlink()}.items():
            def tamper(command, **options):
                done = real(command, **options)
                if "/work/poutre.dgibi" in command:
                    change(Path(command[command.index("/work/poutre.dgibi") - 1]))
                return done

            with self.subTest(name), mock.patch.object(self.verify.subprocess, "run", tamper):
                result = self.run_oracle()
                self.assertEqual(result["status"], "input_mismatch", result)
                self.assertNotIn("numeric", result)
                self.assertNotEqual(result["input_sha256"], self.verify.sha(self.script))

    def test_changed_install_is_never_run(self):
        launcher = self.install(GOOD)
        with open(launcher, "a") as handle:
            handle.write("\n")
        real, commands = subprocess.run, []

        def record(command, **options):
            commands.append(command)
            return real(command, **options)

        with mock.patch.object(self.verify.subprocess, "run", record):
            self.assertEqual(self.run_oracle()["status"], "BLOCKED")
        self.assertEqual(len(commands), 1)

    def after(self, marker, change):
        """subprocess.run that calls `change` once the first command holding `marker` is done."""
        real, pending = subprocess.run, [change]

        def run(command, **options):
            done = real(command, **options)
            if marker in command and pending:
                pending.pop()()
            return done

        return mock.patch.object(self.verify.subprocess, "run", run)

    def assert_refused(self, result):
        self.assertEqual(result["status"], "install_mismatch", result)
        self.assertNotIn("numeric", result)

    def test_install_changed_or_absent_after_verify_is_refused(self):
        changes = {
            "launcher_replaced": lambda launcher: launcher.write_text(f"#!/bin/sh\n{BAD}\n"),
            "launcher_absent": lambda launcher: launcher.unlink(),
            "other_file_added": lambda launcher: launcher.with_name("solver").write_text("x"),
            "install_absent": lambda launcher: shutil.rmtree(launcher.parents[1]),
        }
        for name, change in changes.items():
            with self.subTest(name):
                shutil.rmtree(self.tmp / "fake", ignore_errors=True)
                launcher = self.install(GOOD)
                with self.after("--verify", lambda: change(launcher)):
                    self.assert_refused(self.run_oracle())

    def test_the_verified_bytes_are_the_ones_launched(self):
        """Replaced between --verify and the launch, restored right after: the
        host file the manifest names held other bytes when the launch happened."""
        launcher = self.install(GOOD)
        original = launcher.read_bytes()
        with self.after("--verify", lambda: launcher.write_text(f"#!/bin/sh\n{BAD}\n")), \
                self.after("/work/poutre.dgibi", lambda: launcher.write_bytes(original)):
            result = self.run_oracle()
        self.assert_original_processed(result)
        self.assertEqual(result["launcher_sha256"], self.verify.sha(original))

    def test_changed_snapshot_is_refused(self):
        self.install(GOOD)
        real, snapshots = subprocess.run, []

        def tamper(command, **options):
            done = real(command, **options)
            if "/work/poutre.dgibi" in command:
                source = next(Path(a) for a in command if a.endswith("/install"))
                (source / "bin/castem99").write_text("x")
                snapshots.append(source)
            return done

        with mock.patch.object(self.verify.subprocess, "run", tamper):
            self.assert_refused(self.run_oracle())
        self.assertNotEqual(snapshots[0], self.tmp / "fake")

    def test_launcher_outside_the_install_is_never_run(self):
        self.install(GOOD)
        path = self.root / "oracle-manifest.json"
        record = json.loads(path.read_text())
        for launcher in ("/usr/bin/true", f"{record['install_dir']}/../fake/bin/castem99"):
            with self.subTest(launcher):
                path.write_text(json.dumps(record | {"launcher_path": launcher}))
                with mock.patch.object(self.verify.subprocess, "run", side_effect=AssertionError("launched")):
                    self.assertEqual(self.run_oracle()["status"], "BLOCKED")

    def runner_status(self, *options):
        """scripts/run_cast3m_oracle.sh on the registered fake, itself inside bwrap."""
        scripts, fake = HERE.parents[1] / "scripts", self.tmp / "fake"
        case, out = self.tmp / "case.dgibi", self.root / "runner"
        case.write_bytes(self.script)
        shutil.rmtree(out, ignore_errors=True)
        done = subprocess.run(self.verify.bwrap(
            "--unshare-user", "--ro-bind-try", "/etc/alternatives", "/etc/alternatives",
            "--ro-bind", str(scripts), str(scripts), "--ro-bind", str(fake), str(fake),
            "--ro-bind", str(case), str(case), "--bind", str(self.root), str(self.root),
            "--setenv", "PATH", "/usr/bin", "--setenv", "GIBIANE_BENCH_ROOT", str(self.root),
            str(scripts / "run_cast3m_oracle.sh"), *options, "--launcher", str(fake / "bin/castem99"),
            str(case), str(out)), capture_output=True, text=True)
        self.assertTrue((out / "result.json").exists(), done.stderr)
        return json.loads((out / "result.json").read_text())["status"]

    def test_same_status_as_the_runner(self):
        for name, (stdout, stderr, code, status) in OUTPUTS.items():
            with self.subTest(name):
                fake = self.tmp / "fake"
                shutil.rmtree(fake, ignore_errors=True)
                fake.mkdir()
                (fake / "out").write_bytes(f" dep_P2= -5.14286E-02\n{stdout}\n".encode("latin-1"))
                (fake / "err").write_bytes(stderr.encode("latin-1"))
                end = f"exit {code}" if isinstance(code, int) else code
                self.install(f'cat "${{0%/bin/*}}/out"; cat "${{0%/bin/*}}/err" >&2; {end}')
                self.assertEqual(self.runner_status(), status, "runner")
                self.assertEqual(self.run_oracle()["status"], status, "verify.oracle")

    def outlives(self, marker):
        """The kernel reaps a namespace just after bwrap dies, so allow a moment."""
        deadline = time.monotonic() + 5
        while running(marker) and time.monotonic() < deadline:
            time.sleep(0.05)
        left = running(marker)
        for pid in left:
            os.kill(pid, signal.SIGKILL)
        return left

    def test_expired_wall_limit_is_a_timeout_and_leaves_no_process(self):
        """Real delays. A diagnostic printed before the expiry does not change it."""
        self.verify.ORACLE_WALL_S = 4
        for index, (name, (before, status)) in enumerate({
                "silent": ("", "timeout"),
                "after_error": ("echo ' ERREUR 5'", "timeout"),
                "after_stderr_error": ("echo ' ERREUR 5' >&2", "timeout"),
                "term_ignored": ("trap '' TERM HUP INT", "timeout")}.items()):
            with self.subTest(name):
                marker = f"600.{os.getpid()}{index}"
                shutil.rmtree(self.tmp / "fake", ignore_errors=True)
                self.install(f"{before}\nsetsid sleep {marker} &\nsleep {marker}")
                started = time.monotonic()
                result = self.run_oracle()
                self.assertGreaterEqual(time.monotonic() - started, 4)
                self.assertEqual((result["status"], result["exit_code"]), (status, None), result)
                self.assertNotIn("numeric", result)
                self.assertEqual(self.outlives(marker), [])
                self.assertEqual(self.runner_status("--timeout", "4"), status, "runner")
                self.assertEqual(self.outlives(marker), [], "runner")

    def test_immediate_exit_leaves_no_process(self):
        marker = f"601.{os.getpid()}"
        self.install(f"setsid sleep {marker} &\nsleep 0.5\n{GOOD}")
        self.assert_original_processed(self.run_oracle())
        self.assertEqual(self.outlives(marker), [])

    def test_slow_run_within_the_limit_is_not_a_timeout(self):
        self.verify.ORACLE_WALL_S = 8
        self.install(f"sleep 3\n{GOOD}")
        self.assert_original_processed(self.run_oracle())

    def test_expired_install_check_never_launches(self):
        self.install(GOOD)
        self.verify.ORACLE_WALL_S = 0.01
        result = self.run_oracle()
        self.assertEqual(result["status"], "BLOCKED", result)
        self.assertIn("wall limit", result["reason"])


if __name__ == "__main__":
    unittest.main()
