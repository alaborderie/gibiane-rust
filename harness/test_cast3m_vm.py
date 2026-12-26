"""Offline tests of the arm64-vm oracle mode.

OFFLINE SIMULATION: the launcher, the installation and every listing here are
synthetic. No VM starts and nothing below is Cast3M output, so these tests
show how the harness judges a run, not how Cast3M behaves.
"""
import contextlib
import fcntl
import hashlib
import io
import json
import os
import shutil
import sys
import tempfile
import threading
import time
import unittest
from pathlib import Path
from unittest import mock

import cast3m_vm
import compare
from test_harness import FAKE

CORPUS = compare.REPO / "corpus" / "v1"
NEGATIVE = compare.REPO / "corpus" / "negative-cases"
BAR = next(c for c in json.loads((CORPUS / "manifest.json").read_text())[
    "cases"] if c["id"] == "bar_axial")
SECRET = "INTERNAL_PRIVATE_TEXT"
BANNER = " ****     Arret du programme Cast3M. Niveau d'erreur: {}     ****"
FPE = ("Note: The following floating-point exceptions are signalling: "
       "IEEE_INVALID_FLAG")

# Rejects its input as the negative case declares it.
REJECTING_ENGINE = """
import json, sys
from pathlib import Path
path = Path(sys.argv[-1])
if path.suffix == ".dgibi":
    case = next(c for c in json.loads(Path(sys.argv[1]).read_text())["cases"]
                if c["path"] == path.name)
    category, *details = case["engine_diagnostic"]["contains"]
    print(f" ***** ERREUR ***** {category} (ligne 4)")
    print(" " + " ".join(details) + " simulated")
    sys.exit(1)
"""

# argv: the input file. Writes its input's SHA256 next to itself.
LAUNCHER = """#!{python}
import hashlib, json, sys
from pathlib import Path
mode, manifest = {mode!r}, {manifest!r}
path = Path(sys.argv[1])
with open(sys.argv[0] + ".seen", "a") as seen:
    seen.write(hashlib.sha256(path.read_bytes()).hexdigest() + "\\n")
case = next(c for c in json.loads(Path(manifest).read_text())["cases"]
            if c["path"] == path.name)
body = [f" GBM {{k}} =   {{r['value'] * (1.01 if mode == 'wrong' else 1):.15E}}"
        for k, r in case.get("references", {{}}).items()]
body.append(" GBM_END")
start, banner, end = "CAST3M_START", {banner!r}.format(0), "CAST3M_EXIT=0"
after, status, tail, fpe = [], 0, [], {fpe!r}
if mode == "no_end": body.pop()
if mode == "two_ends": body.append(" GBM_END")
if mode == "twice": body.insert(0, body[0])
if mode == "echo_only": body = [" $  * " + line for line in body]
if mode == "stray": body.insert(0, " GBM u_tip")
if mode == "late": after = [body[0]]
if mode == "error": body.insert(0, " ***** ERREUR 27 *****")
if mode == "no_exit": end, status = "", 70
if mode == "two_exits": after = [end]
if mode == "no_banner": banner, status = "", 70
if mode == "level": banner, status = {banner!r}.format(2), 70
if mode == "mismatch": status = 3
if mode == "timeout": end, status = "", 124
if mode == "end_first": body.insert(0, body.pop())
if mode == "private_value": body[0] = " GBM u_tip = {secret}"
if mode == "private_name": body.insert(0, " GBM {secret} = 1.0")
if mode == "private_error": body.insert(0, " ***** ERREUR 27 {secret}")
if mode == "private_flag": fpe += " IEEE_{secret}"
if mode == "fatal": body.insert(0, "fatal runtime error: stack overflow")
if mode == "echo_error": body.insert(0, " $  * * ***** ERREUR 5 *****")
if mode == "rejected":
    body, banner, status = [" ***** ERREUR 5 *****"], {banner!r}.format(2), 70
if mode == "rejected_fatal":
    body = [" ***** ERREUR 5 *****", "fatal runtime error: abort"]
    banner, status = {banner!r}.format(2), 70
if mode.startswith("continued"):
    body.insert(0, " ***** ERREUR 5 *****")
    banner, end, status = {banner!r}.format(2), "CAST3M_EXIT=8", 8
if mode == "continued_modified": path.write_text(path.read_text() + "\\n")
if mode == "neg_echo": body = [" $  * ***** ERREUR 5 *****"]
if mode == "neg_late": body, tail = [], [" ***** ERREUR 5 *****"]
if mode == "bad_exit": end, status = "CAST3M_EXIT=139", 139
if mode == "signed_stop": print("STOP -3", file=sys.stderr)
if mode == "private_stop": print("STOP {secret}", file=sys.stderr)
if mode == "rejected_signed_stop":
    body, banner, status = [" ***** ERREUR 7 *****"], {banner!r}.format(2), 70
    print("STOP +3", file=sys.stderr)
for line in ["CAST3M_START" if start else ""] + [
        " $  * " + s for s in path.read_text().splitlines()
        ] + body + [banner] + after + [fpe, end] + tail:
    print(line)
sys.exit(status)
"""


class VmCase(unittest.TestCase):
    """A fake installation, pinned by its own fingerprints."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)
        vm = self.tmp / "vm"
        (vm / "lib").mkdir(parents=True)
        (vm / "lib" / "fake.so").write_text("simulated")
        (vm / "guest.img").write_text("simulated")
        self.launcher = self.tmp / "launcher"
        (self.tmp / "fake.py").write_text(FAKE)
        for name, value in (("LAUNCHER", self.launcher), ("VM_DIR", vm),
                            ("LOCK", self.tmp / "install.lock"),
                            ("RAW_DIR", self.tmp / "raw")):
            self.patch(name, value)
        self.install("ok")

    def patch(self, name, value):
        patcher = mock.patch.object(cast3m_vm, name, value)
        patcher.start()
        self.addCleanup(patcher.stop)

    def install(self, mode, script=None, corpus=CORPUS):
        self.launcher.write_text(script or LAUNCHER.format(
            python=sys.executable, mode=mode, banner=BANNER, fpe=FPE,
            secret=SECRET, manifest=str(corpus / "manifest.json")))
        self.launcher.chmod(0o755)
        vm = cast3m_vm.VM_DIR
        self.patch("PINS", {
            "launcher": cast3m_vm.file_sha(self.launcher),
            "guest.img": cast3m_vm.file_sha(vm / "guest.img"),
            "lib": cast3m_vm.tree_sha(vm / "lib")})

    def seen(self):
        path = Path(f"{self.launcher}.seen")
        return path.read_text().split() if path.exists() else []

    def compare(self, *extra, corpus=CORPUS, engine=None):
        argv = ["--corpus", str(corpus), "--oracle-mode", "arm64-vm",
                "--engine-cmd",
                engine or
                f"{sys.executable} {self.tmp / 'fake.py'} ok {corpus}",
                "--evidence-dir", str(self.tmp / "evidence"), *extra]
        with contextlib.redirect_stdout(io.StringIO()) as out:
            code = compare.main(argv)
        run_dir = Path(out.getvalue().split("evidence: ")[1].strip())
        records = [json.loads(p.read_text())
                   for p in sorted(run_dir.glob("*/result.json"))]
        return code, run_dir, records, out.getvalue()


class SimulatedVmTests(VmCase):
    def test_complete_simulated_run_passes_and_says_what_it_is(self):
        code, run_dir, records, printed = self.compare()
        self.assertEqual(code, 0, records)
        cases = json.loads((CORPUS / "manifest.json").read_text())["cases"]
        self.assertEqual(self.seen(), [c["sha256"] for c in cases])
        for r in records:
            oracle = r["runs"]["oracle"]
            self.assertEqual(oracle["exit_code"], 0)
            self.assertEqual(oracle["error_level"], 0)
            self.assertTrue(oracle["emulated"])
            self.assertEqual(oracle["input_sha256"], r["input_sha256"])
            self.assertEqual(r["oracle_warnings"], ["IEEE_INVALID_FLAG"])
            self.assertEqual(r["timing"]["oracle"]["samples"], [])
            self.assertIsNone(r["timing"]["oracle"]["wall_time_s"])
            self.assertTrue("CAST3M_START" in (
                cast3m_vm.RAW_DIR / oracle["stdout_log"]).read_text())
        summary = json.loads((run_dir / "summary.json").read_text())
        self.assertEqual(summary["performance_comparison"],
                         "REFUSED: emulated oracle")
        self.assertEqual(summary["engines"]["oracle"]["mode"], "arm64-vm")
        self.assertIn("IEEE_INVALID_FLAG", printed)
        # The raw listing stays outside the evidence folder.
        for path in run_dir.rglob("*"):
            if path.is_file():
                self.assertFalse("CAST3M_START" in path.read_text(),
                                 "the listing was copied to the evidence")

    def test_unreliable_or_wrong_runs_earn_no_credit(self):
        wanted = {
            "wrong": "", "no_end": "end marker missing",
            "two_ends": "printed 2 times", "twice": "printed 2 times",
            "echo_only": "end marker missing", "stray": "ambiguous marker",
            "late": "outside the listing", "error": "codes [27]",
            "no_exit": "exit marker missing",
            "two_exits": "exit marker repeated",
            "no_banner": "end banner missing", "level": "error level 2",
            "mismatch": "does not match", "timeout": "timeout",
            "bad_exit": "exit code 139",
            "end_first": "after the end marker",
            "fatal": "crash message",
            "private_value": "unreadable value for u_tip",
            "private_name": "does not declare",
            "private_error": "codes [27]",
            "signed_stop": "unrecognized STOP line",
            "private_stop": "unrecognized STOP line"}
        for mode, reason in wanted.items():
            with self.subTest(mode):
                self.install(mode)
                code, _, records, _ = self.compare("--case", "bar_axial")
                self.assertEqual(code, 1)
                self.assertIn(reason, records[0]["runs"]["oracle"]["reason"])
                self.assertNotEqual(records[0]["oracle_compatibility"], "PASS")

    def negative(self, mode):
        self.install(mode, corpus=NEGATIVE)
        engine = self.tmp / "rejecting.py"
        engine.write_text(REJECTING_ENGINE)
        code, _, records, _ = self.compare(
            "--case", "neg_div_by_zero", corpus=NEGATIVE,
            engine=f"{sys.executable} {engine} {NEGATIVE / 'manifest.json'}")
        return code, records[0]

    def test_a_rejection_inside_the_listing_is_credited(self):
        code, record = self.negative("rejected")
        self.assertEqual(code, 0, record)
        self.assertEqual(record["oracle_compatibility"], "REJECTION_ONLY")
        self.assertEqual(record["runs"]["oracle"]["cast3m_error_codes"], [5])

    def test_no_rejection_from_an_echo_a_late_line_or_a_crash(self):
        for mode in ("neg_echo", "neg_late", "rejected_fatal", "ok",
                     "rejected_signed_stop"):
            with self.subTest(mode):
                code, record = self.negative(mode)
                self.assertEqual(code, 1)
                self.assertEqual(record["oracle_compatibility"], "FAIL")
                self.assertEqual(record["engine_rejection"],
                                 "category_demonstrated")

    def test_a_run_continued_after_an_error_is_named_and_earns_nothing(self):
        code, record = self.negative("continued")
        self.assertEqual(code, 1)
        oracle = record["runs"]["oracle"]
        self.assertEqual(oracle["status"], "cast3m_error_continued")
        self.assertEqual(oracle["cast3m_error_codes"], [5])
        self.assertEqual(record["oracle_warnings"], ["IEEE_INVALID_FLAG"])
        self.assertNotIn("crash", oracle["reason"])
        self.assertIn("continued to the end marker", oracle["reason"])
        self.assertEqual(record["status"], "FAIL")
        self.assertEqual(record["oracle_compatibility"], "FAIL")
        self.assertEqual({c["check"]: c["status"] for c in record["checks"]},
                         {"engine_vs_analytical": "PASS",
                          "oracle_vs_analytical": "FAIL",
                          "engine_vs_oracle": "FAIL"})

    def test_right_numbers_after_an_error_earn_nothing(self):
        self.install("continued")
        code, _, records, _ = self.compare("--case", "bar_axial")
        self.assertEqual(code, 1)
        self.assertEqual(records[0]["runs"]["oracle"]["status"],
                         "cast3m_error_continued")
        self.assertEqual(records[0]["oracle_compatibility"], "FAIL")

    def test_a_modified_input_establishes_no_continuation(self):
        _, record = self.negative("continued_modified")
        oracle = record["runs"]["oracle"]
        self.assertEqual(oracle["status"], "crash")
        self.assertIn("input file modified", oracle["reason"])
        self.assertEqual(record["oracle_compatibility"], "FAIL")

    def test_only_an_established_error_then_the_marker_is_a_continuation(self):
        start, end = "CAST3M_START", " GBM_END"
        error = " ***** ERREUR 42 ***** dans l'operateur ZZZZ"
        value, last, stop = " GBM reached = 1.0", BANNER.format(2), "STOP 3"

        def judged(lines, code=3, printed=None, timed_out=False, err=b""):
            shown = code if printed is None else printed
            lines = [*lines, f"CAST3M_EXIT={shown}"]
            run = cast3m_vm.read_run("\n".join(lines).encode("latin-1"), err,
                                     code, timed_out, {"reached"})
            self.assertFalse(run["ok"])
            return run["status"], compare.expect_error(run)["ok"]

        good = [start, error, value, end, last, stop]
        for name, lines in {
                "error, metric, marker": good,
                "metric before the error": [start, value, error, end, last],
                "two errors": [start, error, " *** ERROR 9 ***", *good[2:]],
                "unnumbered line too": [start, error, " ERREUR DE CALCUL",
                                        *good[2:]],
                "echo after the marker": [
                    *good[:4], " $  * ***** ERREUR 5 *****", last],
                "other level": [*good[:4], BANNER.format(1)]}.items():
            with self.subTest(name):
                self.assertEqual(judged(lines), (cast3m_vm.CONTINUED, False))

        # Stopped before the marker: a rejection, as before.
        for name, lines in {
                "stopped": [start, error, last, stop],
                "marker only echoed": [
                    start, error, " $  * 'MESS' 'GBM_END' ;", last]}.items():
            with self.subTest(name):
                self.assertEqual(judged(lines), ("cast3m_error", True))

        doubtful = {
            "error only echoed": [start, " $  *" + error, end, last],
            "error after the marker": [start, end, error, last],
            "errors on both sides": [*good[:4], error, last],
            "error on the marker line": [start, error, end + error, last],
            "error after the banner": [*good[:5], error],
            "error before the start": [error, *good],
            "level 0": [*good[:4], BANNER.format(0)],
            "level without error": [start, value, end, last],
            "no numbered diagnostic": [start, " ERREUR DE CALCUL", end, last],
            "number zero": [start, " ***** ERREUR 0 *****", end, last],
            "quoted in a message": [start, " vu ***** ERREUR 5 *****", end,
                                    last],
            "marker twice": [start, error, end, end, last],
            "marker on both sides": [start, end, error, end, last],
            "marker after the banner": [start, error, last, end],
            "ambiguous marker": [start, error, end + " ?", last],
            "metric after the marker": [start, error, end, value, last],
            "metric twice": [start, error, value, *good[2:]],
            "undeclared metric": [start, error, " GBM other = 1.0", end, last],
            "unreadable metric": [start, error, " GBM reached = x", end, last],
            "no start": good[1:], "two starts": [start, *good],
            "no banner": good[:4], "two banners": [*good[:5], last],
            "STOP disagrees": [*good[:5], "STOP 4"],
            "guest failure": [start, "[ 1.0] Kernel panic - not syncing",
                              *good[1:]],
            "crash": [start, error, "Segmentation fault", *good[2:]],
            "fatal": [start, error, "fatal runtime error: x", *good[2:]]}
        for name, lines in doubtful.items():
            with self.subTest(name):
                self.assertEqual(judged(lines), ("crash", False))
        for name, extra in {
                "exit 0": {"code": 70, "printed": 0},
                "launcher disagrees": {"code": 4, "printed": 3},
                "Rust panic code": {"code": 101},
                "signal death": {"code": 139},
                "error on stderr": {"err": error.encode()}}.items():
            with self.subTest(name):
                self.assertEqual(judged(good[:5], **extra), ("crash", False))
        self.assertEqual(judged(good, timed_out=True), ("timeout", False))
        # No exit marker, whatever the launcher returned.
        cut = "\n".join(good).encode()
        self.assertEqual(cast3m_vm.read_run(cut, b"", 70, False, {"reached"})[
            "status"], "crash")

    def judged(self, lines, code=8, err=()):
        out = "\n".join([*lines, f"CAST3M_EXIT={code}"]).encode()
        run = cast3m_vm.read_run(out, "\n".join(err).encode(), code, False,
                                 {"reached"})
        return run["status"], compare.expect_error(run)["ok"], \
            run["cast3m_error_codes"]

    def test_both_streams_must_tell_the_same_story(self):
        start, error = "CAST3M_START", " ***** ERREUR 42 *****"
        banner, end = BANNER.format(2), " GBM_END"
        continued = [start, error, end, banner]
        stopped = [start, error, banner]
        for name, err in {
                "nothing": [], "blank": ["", "  "], "IEEE note": [FPE],
                "same STOP": ["STOP 8"],
                "same STOP, padded": [" STOP 008"]}.items():
            with self.subTest(name):
                self.assertEqual(self.judged(continued, err=err)[:2],
                                 (cast3m_vm.CONTINUED, False))
                self.assertEqual(self.judged(stopped, err=err)[:2],
                                 ("cast3m_error", True))
        for name, line in {
                "other STOP": "STOP 3", "long STOP": "STOP 9999999999",
                "ERROR STOP": "ERROR STOP 8",
                "end marker": end, "metric": " GBM reached = 1.0",
                "bare GBM": "GBM", "start marker": start,
                "exit marker": "CAST3M_EXIT=8", "banner": banner,
                "other level": BANNER.format(1), "diagnostic": error}.items():
            for shape, lines in (("continued", continued),
                                 ("stopped", stopped)):
                with self.subTest(name, shape=shape):
                    self.assertEqual(self.judged(lines, err=[line])[:2],
                                     ("crash", False))
        with self.subTest("other STOP on stdout"):
            self.assertEqual(self.judged([*stopped, "STOP 3"])[:2],
                             ("crash", False))
        clean = [start, end, BANNER.format(0)]
        self.assertEqual(self.judged(clean, 0, ["STOP 0"])[0], "ok")
        for err in ("STOP 3", end):
            with self.subTest("clean run", err=err):
                self.assertEqual(self.judged(clean, 0, [err])[0], "crash")

    def stop_runs(self, out=(), err=(), code=8):
        """Each listing shape with `out` lines before its exit marker."""
        start, error = "CAST3M_START", " ***** ERREUR {} *****"
        for name, number, tail in (("stopped 7", 7, []),
                                   ("continued 7", 7, [" GBM_END"]),
                                   ("continued 1128", 1128, [" GBM_END"])):
            lines = [start, error.format(number), *tail, BANNER.format(2), FPE,
                     *out]
            yield name, self.judged(lines, code, err)[:2], (
                (cast3m_vm.CONTINUED, False) if tail
                else ("cast3m_error", True))

    def test_only_one_plain_stop_line_of_the_exit_code_is_read(self):
        for line in ("STOP 8", " STOP 008", "STOP\t8  ", "  STOP   8",
                     "STOP 000000008"):
            for stream in ("out", "err"):
                for name, got, wanted in self.stop_runs(**{stream: [line]}):
                    with self.subTest(line, stream=stream, shape=name):
                        self.assertEqual(got, wanted)
        refused = (
            "STOP -8", "STOP +8", "STOP -3", "STOP +3", "STOP - 8",
            "STOP 3", "STOP 0", "STOP 0000000008", "STOP 9999999999",
            "STOP " + "0" * 5000 + "8", "STOP", "STOP8", "STOP-8",
            "STOP:8", "STOP=8", "STOP_8", "STOP 8.0", "STOP 8,0",
            "STOP 0x8", "STOP 8e0", "STOP eight", "STOP 8 8", "STOP '8'",
            "STOP 8 STOP 8", "STOP 8\x0cSTOP 3", "STOP\xa08", "\x0cSTOP 8",
            "STOP \xb3", "stop 8", "Stop 3", "ERROR STOP 8",
            "ERROR STOP 3", "ERRORSTOP 8", "error stop", "x STOP 3",
            "[ 1.0] STOP 8", "IEEE_DENORMALSTOP 3", SECRET + " STOP")
        for line in refused:
            for stream in ("out", "err"):
                for name, got, _ in self.stop_runs(**{stream: [line]}):
                    with self.subTest(line[:40], stream=stream, shape=name):
                        self.assertEqual(got, ("crash", False))
        for name, out, err in (
                ("twice on stdout", ["STOP 8"] * 2, []),
                ("twice on stderr", [], ["STOP 8"] * 2),
                ("once on each", ["STOP 8"], ["STOP 8"]),
                ("padded repeat", ["STOP 8", "STOP 008"], []),
                ("contradiction", ["STOP 8"], ["STOP 3"]),
                ("contradiction, reversed", ["STOP 3"], ["STOP 8"]),
                ("good then unknown", ["STOP 8", "STOP -8"], [])):
            for shape, got, _ in self.stop_runs(out, err):
                with self.subTest(name, shape=shape):
                    self.assertEqual(got, ("crash", False))

    def test_a_stop_line_on_stdout_sits_between_banner_and_exit(self):
        start, error = "CAST3M_START", " ***** ERREUR 7 *****"
        banner, exit_ = BANNER.format(2), "CAST3M_EXIT=8"
        for tail in ([], [" GBM_END"]):
            body = [start, error, *tail, banner]
            for name, lines in {
                    "before the start": ["STOP 8", *body, exit_],
                    "before the banner": [*body[:-1], "STOP 8", banner, exit_],
                    "after the exit": [*body, exit_, "STOP 8"]}.items():
                with self.subTest(name, tail=tail):
                    run = cast3m_vm.read_run("\n".join(lines).encode(), b"",
                                             8, False, {"reached"})
                    self.assertEqual(run["status"], "crash")
                    self.assertIn("STOP line out of order", run["reason"])

    def test_other_words_and_echoed_stops_are_not_stop_lines(self):
        for line in (" $  STOP -3 ;", " $ * ERROR STOP 3", " STOPPED",
                     " NONSTOP solver"):
            for name, got, wanted in self.stop_runs(out=[line]):
                with self.subTest(line, shape=name):
                    self.assertEqual(got, wanted)

    def test_a_refused_stop_line_is_not_quoted(self):
        private_stop = f"STOP {SECRET}"
        listing = ["CAST3M_START", " GBM_END", BANNER.format(0)]
        exit_line = "CAST3M_EXIT=0"
        for stream, out, err in (
                ("stdout", [*listing, private_stop, exit_line], []),
                ("stderr", [*listing, exit_line], [private_stop])):
            with self.subTest(stream):
                run = cast3m_vm.read_run("\n".join(out).encode(),
                                         "\n".join(err).encode(), 0, False,
                                         set())
                self.assertEqual(run["status"], "crash")
                self.assertNotIn(SECRET.lower(), json.dumps(run).lower())

    def test_a_launcher_marker_is_exact_and_unique(self):
        start, exit_ = "CAST3M_START", "CAST3M_EXIT=8"
        error, banner = " ***** ERREUR 7 *****", BANNER.format(2)

        def judged(out, err=()):
            run = cast3m_vm.read_run("\n".join(out).encode(),
                                     "\n".join(err).encode(), 8, False,
                                     {"reached"})
            self.assertNotIn(SECRET.lower(), json.dumps(run).lower())
            return run["status"], compare.expect_error(run)["ok"]

        extras = (
            start, exit_, " " + start, "\t" + start, start + " ",
            "  CAST3M_EXIT=3", "\tCAST3M_EXIT=3", "CAST3M_EXIT=3 ",
            "CAST3M_EXIT=8\t", "\x0cCAST3M_EXIT=3", "CAST3M_EXIT = 3",
            "CAST3M_EXIT=-3", "CAST3M_EXIT=+3", "CAST3M_EXIT=",
            "CAST3M_EXIT=\xb3", "cast3m_exit=3", "x CAST3M_EXIT=3",
            f"{exit_} {exit_}", f"{start} {exit_}", "CAST3M_EXIT " + SECRET)
        for tail, wanted in (([], ("cast3m_error", True)),
                             ([" GBM_END"], (cast3m_vm.CONTINUED, False))):
            body = [error, *tail, banner]
            good = [start, *body, exit_]
            echoed = [" $  " + start, " $ CAST3M_EXIT=3", "\t$ " + exit_]
            for name, lines in {
                    "plain": good, "CRLF": [line + "\r" for line in good],
                    "echoed": [start, *echoed, *body, exit_]}.items():
                with self.subTest(name, tail=tail):
                    self.assertEqual(judged(lines), wanted)
            for extra in extras:
                for name, out, err in (
                        ("before", [extra, *good], []),
                        ("inside", [start, extra, *body, exit_], []),
                        ("after", [*good, extra], []),
                        ("stderr", good, [extra])):
                    with self.subTest(extra, where=name, tail=tail):
                        self.assertEqual(judged(out, err), ("crash", False))
            for name, lines in {
                    "start padded": [" " + start, *body, exit_],
                    "exit padded": [start, *body, "\t" + exit_],
                    "swapped": [exit_, *body, start],
                    "exit before banner": [start, error, *tail, exit_,
                                           banner]}.items():
                with self.subTest(name, tail=tail):
                    self.assertEqual(judged(lines), ("crash", False))

    def test_an_error_number_is_extracted_or_the_run_refused(self):
        def lines(header, tail):
            return ["CAST3M_START", header, *tail, BANNER.format(2)]

        for text, number in (("7", 7), ("00007", 7), ("1128", 1128),
                             ("99999", 99999)):
            header = f" ***** ERREUR {text} ***** dans l'operateur ZZZZ"
            with self.subTest(text):
                self.assertEqual(self.judged(lines(header, [" GBM_END"])),
                                 (cast3m_vm.CONTINUED, False, [number]))
                self.assertEqual(self.judged(lines(header, [])),
                                 ("cast3m_error", True, [number]))
        for text in ("000007", "123456", "-7", "+7", "7.5", "7,5", "7A"):
            for word in ("ERREUR", "erreur", "ERROR"):
                header = f" ***** {word} {text} *****"
                for tail in ([], [" GBM_END"]):
                    with self.subTest(header, tail=tail):
                        run = self.judged(lines(header, tail))
                        self.assertEqual(run, ("crash", False, []))

    def test_output_after_an_error_needs_the_end_marker(self):
        start, error = "CAST3M_START", " ***** ERREUR 7 *****"
        value, banner = " GBM reached = 1.0", BANNER.format(2)
        for name, body in {
                "metric after": [error, " message", value],
                "after an unnumbered error": [" ERREUR DE CALCUL", value],
                "between errors": [error, value, error],
                "on the error line": [value + " " + error]}.items():
            with self.subTest(name):
                self.assertEqual(self.judged([start, *body, banner])[:2],
                                 ("crash", False))
        for name, body in {
                "metric before": [value, error],
                "echo after": [error, " $  * 'MESS' 'GBM reached =' x ;"],
                "plain text after": [error, " message"]}.items():
            with self.subTest(name):
                self.assertEqual(self.judged([start, *body, banner])[:2],
                                 ("cast3m_error", True))

    def test_an_error_text_in_the_echo_does_not_fail_a_clean_run(self):
        self.install("echo_error")
        code, _, records, _ = self.compare("--case", "bar_axial")
        self.assertEqual(code, 0, records)

    def test_only_a_reliable_rejection_satisfies_a_negative_case(self):
        def judged(lines, code, timed_out=False, err=b""):
            out = "\n".join(lines).encode("latin-1")
            run = cast3m_vm.read_run(out, err, code, timed_out, {"reached"})
            return compare.expect_error(run)["ok"]

        start, error, end = "CAST3M_START", " ***** ERREUR 5 *****", \
            "CAST3M_EXIT=0"
        rejected = [start, error, BANNER.format(1), end]
        self.assertTrue(judged(rejected, 70))
        self.assertTrue(judged([start, " GBM reached = 1.0", *rejected[1:]],
                               70))
        self.assertTrue(judged([*rejected, "[   51.9] reboot: Power down"],
                               70))
        refused = {
            "no exit": (rejected[:-1], 70), "no banner": (rejected[:2], 1),
            "launcher disagrees": (rejected, 0), "empty": ([], 70),
            "error, level 0": ([start, error, BANNER.format(0), end], 0),
            "level, no error": ([start, BANNER.format(1), end], 70),
            "exit code only": ([start, BANNER.format(0), "CAST3M_EXIT=3"], 3),
            "error before start": ([error, start, BANNER.format(1), end], 70),
            "error after banner": ([start, BANNER.format(1), error, end], 70),
            "error after exit": ([start, BANNER.format(1), end, error], 70),
            "both inside and late": ([*rejected, error], 70),
            "echoed after a control character": (
                [start, " $  * '\x85 ***** ERREUR 5 *****'",
                 BANNER.format(1), end], 70),
            "end marker": ([start, error, " GBM_END", *rejected[2:]], 70),
            "undeclared marker": ([start, " GBM other = 1.0", *rejected[1:]],
                                  70),
            "huge exit": ([*rejected[:3], "CAST3M_EXIT=" + "9" * 5000], 70)}
        for crash in ("fatal runtime error: x", "Segmentation fault",
                      "Program received signal SIGSEGV", "panicked at x",
                      "[ 1.0] Kernel panic - not syncing"):
            refused[crash] = ([start, crash, *rejected[1:]], 70)
        for name, (lines, code) in refused.items():
            with self.subTest(name):
                self.assertFalse(judged(lines, code))
        self.assertFalse(judged(rejected, 124, timed_out=True))
        self.assertFalse(judged(rejected, 70, err=b"fatal runtime error"))
        self.assertFalse(judged(rejected, 70, err=error.encode()))

    def test_no_listing_text_or_private_path_is_published(self):
        for mode in ("ok", "private_value", "private_name", "private_error",
                     "private_flag", "private_stop"):
            with self.subTest(mode):
                self.install(mode)
                _, run_dir, records, printed = self.compare(
                    "--case", "bar_axial")
                texts = [p.read_text() for p in run_dir.rglob("*")
                         if p.is_file() and p.suffix != ".dgibi"]
                self.assertEqual(len(texts), 5)
                for text in [*texts, printed.split("evidence: ")[0]]:
                    self.assertFalse(SECRET.lower() in text.lower(),
                                     "listing text was published")
                    for private in (cast3m_vm.HOME, self.tmp, compare.REPO):
                        self.assertFalse(str(private) in text,
                                         "a private folder was published")
                raw = cast3m_vm.RAW_DIR / records[0]["runs"]["oracle"][
                    "stdout_log"]
                both = raw.read_text() + raw.with_name("stderr.log").read_text()
                self.assertEqual(SECRET in both, mode != "ok")

    def test_publishable_shortens_folders_and_nothing_else(self):
        home, repo = cast3m_vm.HOME, compare.REPO
        self.assertEqual(cast3m_vm.publishable(
            {"a": [f"{home}/x/y", f"{repo}/corpus/v1", 1.5, None],
             "b": "run '/srv/some/where/tool' N/mm 1/2 a/b/c",
             "c": f"{home}2/x"}),
            {"a": ["~/x/y", "./corpus/v1", 1.5, None],
             "b": "run '<path>/tool' N/mm 1/2 a/b/c", "c": "<path>/x"})

    def test_a_folder_digest_sees_links_and_folders(self):
        root = self.tmp / "tree"
        (root / "sub").mkdir(parents=True)
        (root / "lib.so.1.0").write_text("simulated")
        (root / "lib.so.1").symlink_to("lib.so.1.0")
        (root / "sub" / "up").symlink_to("../lib.so.1.0")
        good = cast3m_vm.tree_sha(root)
        self.assertEqual(cast3m_vm.tree_sha(root), good)
        outside = self.tmp / "outside"
        outside.mkdir()

        def linked(target):
            return lambda: (root / "added").symlink_to(target)

        for name, add, refused in (
                ("folder link", linked("sub"), False),
                ("file link", linked("lib.so.1"), False),
                ("empty folder", (root / "added").mkdir, False),
                ("outside folder", linked(outside), True),
                ("outside file", linked(self.launcher), True),
                ("dangling", linked("nowhere"), True),
                ("fifo", lambda: os.mkfifo(root / "added"), True)):
            with self.subTest(name):
                add()
                if refused:
                    with self.assertRaises(OSError):
                        cast3m_vm.tree_sha(root)
                else:
                    self.assertNotEqual(cast3m_vm.tree_sha(root), good)
                added = root / "added"
                added.rmdir() if name == "empty folder" else added.unlink()
                self.assertEqual(cast3m_vm.tree_sha(root), good)
        (root / "lib.so.1").unlink()
        (root / "lib.so.1").write_text("simulated")
        self.assertNotEqual(cast3m_vm.tree_sha(root), good)

    def test_a_folder_link_added_under_lib_blocks_the_run(self):
        lib = cast3m_vm.VM_DIR / "lib"
        (lib / "sub").mkdir()
        (lib / "fake.so.1").symlink_to("fake.so")
        self.install("ok")
        self.assertEqual(self.compare("--case", "bar_axial")[0], 0)
        ran = self.seen()
        (lib / "glibc-hwcaps").symlink_to("sub")
        code, _, records, _ = self.compare("--case", "bar_axial")
        self.assertEqual(code, 2)
        self.assertEqual(records[0]["runs"]["oracle"]["reason"],
                         "fingerprint differs from the pinned one: lib")
        self.assertEqual(self.seen(), ran)

    def test_a_pinned_entry_may_not_become_a_link(self):
        image = cast3m_vm.VM_DIR / "guest.img"
        image.rename(self.tmp / "moved.img")
        image.symlink_to(self.tmp / "moved.img")
        self.assertIn("replaced by a link", cast3m_vm.install_problem())

    def test_changed_installation_is_blocked_and_never_started(self):
        for target in (self.launcher, cast3m_vm.VM_DIR / "lib" / "fake.so",
                       cast3m_vm.VM_DIR / "guest.img"):
            with self.subTest(target.name):
                self.install("ok")
                with open(target, "a") as handle:
                    handle.write("#\n")
                code, _, records, _ = self.compare("--case", "bar_axial")
                self.assertEqual(code, 2)
                self.assertIn("fingerprint differs",
                              records[0]["runs"]["oracle"]["reason"])
                self.assertEqual(self.seen(), [])

    def refused_manifest(self, *args):
        errors = io.StringIO()
        with self.assertRaises(SystemExit) as raised, \
                contextlib.redirect_stderr(errors):
            compare.main(["--oracle-mode", "arm64-vm", "--engine-cmd", "true",
                          "--evidence-dir", str(self.tmp / "evidence"),
                          *args])
        self.assertEqual(raised.exception.code, 2)
        self.assertEqual(self.seen(), [])
        self.assertFalse((self.tmp / "evidence").exists())
        return errors.getvalue()

    def test_only_the_committed_manifest_sets_the_tolerances(self):
        corpus = self.tmp / "corpus"
        shutil.copytree(CORPUS, corpus)
        self.assertIn("corpus/<set>/manifest.json",
                      self.refused_manifest("--corpus", str(corpus)))
        loose = json.loads((CORPUS / "manifest.json").read_text())
        for case in loose["cases"]:
            case["path"] = str(CORPUS / case["path"])
            for ref in case["references"].values():
                ref["rtol"] = 0.1
        (corpus / "loose.json").write_text(json.dumps(loose))
        self.assertIn("corpus/<set>/manifest.json", self.refused_manifest(
            "--manifest", str(corpus / "loose.json")))
        self.assertIn("corpus/<set>/manifest.json", self.refused_manifest(
            "--manifest", str(compare.REPO / "corpus" / "harmonic"
                              / "negative.json")))
        path = CORPUS / "manifest.json"
        self.assertIsNone(cast3m_vm.manifest_problem(path, path.read_bytes()))
        self.assertIn("HEAD", cast3m_vm.manifest_problem(
            path, path.read_bytes().replace(b"1e-06", b"1e-01")))

    def test_only_listed_dgibi_programs_run(self):
        path = CORPUS / BAR["path"]
        self.assertIsNone(cast3m_vm.case_problem(path, BAR))
        loose = json.loads(json.dumps(BAR))
        loose["references"]["u_tip"]["rtol"] = 0.1
        third = next((compare.REPO / "corpus" / "third-party-candidates")
                     .rglob("*.dgibi"))
        for wanted, target, case in (
                ("lists no such case", path, loose),
                ("lists no such case", path, {**BAR, "sha256": "0" * 64}),
                ("lists no such case", CORPUS / "beam_cantilever.dgibi", BAR),
                ("lists no such case", third, {
                    "id": "x", "path": third.name,
                    "sha256": cast3m_vm.file_sha(third)}),
                ("under corpus/", self.launcher, BAR),
                ("only .dgibi", CORPUS / "manifest.json", BAR),
                ("only .dgibi", compare.REPO / "corpus" / "harmonic"
                 / "generate.py", BAR)):
            with self.subTest(target.name, wanted=wanted):
                self.assertIn(wanted, cast3m_vm.case_problem(target, case))
                self.assertTrue(cast3m_vm.run(target, case)["blocked"])
        self.assertEqual(self.seen(), [])

    def test_a_program_that_differs_from_head_is_blocked(self):
        real = cast3m_vm._committed
        self.patch("_committed", lambda p: b"other" if p.suffix == ".dgibi"
                   else real(p))
        self.assertIn("HEAD", cast3m_vm.case_problem(
            CORPUS / BAR["path"], BAR))

    def test_the_mode_is_explicit(self):
        with self.assertRaises(SystemExit), \
                contextlib.redirect_stderr(io.StringIO()):
            self.compare("--oracle-cmd", "true")

    def test_one_vm_at_a_time_through_the_shared_lock(self):
        path = CORPUS / "bar_axial.dgibi"
        results = []
        with open(cast3m_vm.LOCK, "a") as holder:
            fcntl.flock(holder, fcntl.LOCK_EX)
            worker = threading.Thread(target=lambda: results.append(
                cast3m_vm.run(path, BAR)))
            with contextlib.redirect_stderr(io.StringIO()):
                worker.start()
                time.sleep(0.5)
                self.assertEqual(self.seen(), [])
                fcntl.flock(holder, fcntl.LOCK_UN)
                worker.join(30)
        self.assertTrue(results[0]["ok"], results)

    def test_timeout_kills_a_child_in_its_own_process_group(self):
        # GNU `timeout`, which the real launcher uses, does the same.
        pid_file = self.tmp / "child.pid"
        self.install("", script=(
            f"#!{sys.executable}\n"
            "import subprocess, time\n"
            "p = subprocess.Popen(['sleep', '60'], process_group=0)\n"
            f"open({str(pid_file)!r}, 'w').write(str(p.pid))\n"
            "time.sleep(60)\n"))
        self.patch("TIMEOUT", 2)
        path = CORPUS / "bar_axial.dgibi"
        result = cast3m_vm.run(path, BAR)
        self.assertEqual(result["status"], "timeout")
        self.assertFalse(result["ok"])
        stat = Path(f"/proc/{pid_file.read_text()}/stat")
        for _ in range(50):
            if not stat.exists() or b") Z" in stat.read_bytes():
                break
            time.sleep(0.1)
        else:
            self.fail("the child survived the timeout")


# SHA256 of the listings of the five real runs at 07056c3, and the launcher's
# exit code. Published in report/evidence/arm64-vm-07056c3 (commit 19b58c77).
REAL_RUNS = {
    "bar_axial": (
        "b496ff92a799e9e2ea78633106d9c5377dff81c438019d9f5d421fe22221faa8", 0),
    "beam_cantilever": (
        "4373f9147e49dad94d1afe4d0034224f99dc0b3de5d3f95d84fb9fe2535d54f8", 0),
    "thermal_1d": (
        "ad16fab0636947381c4fa56e58c3179234b799b3452b9146dff0c77ae5dfbffd", 0),
    "neg_singular_no_bc": (
        "04413b06ef53329678b0a580af817149a2986e2df45ac596739f7f05de9d83b3", 8),
    "neg_type_mismatch": (
        "16f05ba795b8f512de87ac36a12952c8b71496895d85bee5348d7f71fbfb7d63", 8),
}


@unittest.skipUnless({"CAST3M_VM_REPLAY", "GIBIANE_BIN"} <= set(os.environ),
                     "needs CAST3M_VM_REPLAY (private listings) and "
                     "GIBIANE_BIN")
class RealListingReplay(VmCase):
    """Judge the private listings again, against a real engine. No VM starts:
    `_launch` returns the saved streams."""

    def replay(self, corpus, *names):
        folder = Path(os.environ["CAST3M_VM_REPLAY"])
        engine = Path(os.environ["GIBIANE_BIN"]).resolve()

        def launch(copy, *_):
            sha, code = REAL_RUNS[copy.stem]
            for log in folder.glob(f"{copy.stem}-*/stdout.log"):
                out = log.read_bytes()
                if hashlib.sha256(out).hexdigest() == sha:
                    err = log.with_name("stderr.log").read_bytes()
                    self.assertEqual(len(err), 0,
                                     "a saved stderr is not empty")
                    return out, err, code, False
            self.fail(f"no saved listing of {copy.stem} has the pinned SHA256")

        self.patch("_launch", launch)
        cases = [arg for name in names for arg in ("--case", name)]
        code, _, records, _ = self.compare(*cases, corpus=corpus,
                                           engine=str(engine))
        self.assertEqual({r["id"] for r in records}, set(names))
        return code, records

    def test_the_three_positive_runs_keep_their_42_checks(self):
        code, records = self.replay(CORPUS, "bar_axial", "beam_cantilever",
                                    "thermal_1d")
        self.assertEqual(code, 0)
        self.assertEqual(sum(len(r["runs"]["oracle"]["metrics"])
                             for r in records), 14)
        self.assertEqual([c["status"] for r in records for c in r["checks"]],
                         ["PASS"] * 42)
        for r in records:
            self.assertEqual(r["runs"]["oracle"]["status"], "ok")
            self.assertEqual(r["oracle_warnings"], ["IEEE_INVALID_FLAG"])

    def test_the_two_negative_runs_continued_and_still_fail(self):
        code, records = self.replay(NEGATIVE, "neg_singular_no_bc",
                                    "neg_type_mismatch")
        self.assertEqual(code, 1)
        for r in records:
            self.assertEqual(r["runs"]["oracle"]["status"],
                             cast3m_vm.CONTINUED)
            self.assertEqual((r["status"], r["oracle_compatibility"]),
                             ("FAIL", "FAIL"))
            self.assertIn("IEEE_INVALID_FLAG", r["oracle_warnings"])


if __name__ == "__main__":
    unittest.main()
