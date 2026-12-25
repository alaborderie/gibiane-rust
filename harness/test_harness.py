"""Tests for the comparison harness. Engines here are fakes: they prove the
harness logic, not Cast3M or gibiane behaviour."""
import contextlib
import io
import json
import math
import os
import shlex
import shutil
import sys
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import analytical
import compare
import generate_corpus
import publish_corpus
from parse_output import find_errors, parse_output, parse_real

CORPUS = compare.REPO / "corpus" / "v1"

# Prints the manifest references for the case it is given, after the echoed
# source. argv: mode, file.
FAKE = r'''
import json, sys
from pathlib import Path
mode, path = sys.argv[1], Path(sys.argv[-1])
if mode == "--version":
    sys.exit(0)
manifest = json.loads((Path(sys.argv[2]) / "manifest.json").read_text())
case = next(c for c in manifest["cases"] if c["path"] == path.name)
print(path.read_text())
for name, ref in case["references"].items():
    value = ref["value"] * (1.01 if mode == "wrong" else 1)
    print(f" GBM {name} =   {value:.15E}")
if mode == "error":
    print(" ***** ERREUR 27 *****")
if mode.startswith("banner"):
    print(json.loads(sys.argv[3])[int(mode[6:])])
if mode != "truncated":
    print(" GBM_END")
'''


BANNERS = (" ***** ERROR 27 *****", " ABNORMAL TERMINATION",
           " ***** ERREUR 0", " ***** ERROR 0")


class ParseTests(unittest.TestCase):
    def test_fortran_reals(self):
        self.assertEqual(parse_real("0.952380952380952E-05"),
                         9.52380952380952e-06)
        self.assertEqual(parse_real("-1.0D+03"), -1000.0)
        self.assertEqual(parse_real("0.1-101"), 1e-102)
        for bad in ("NaN", "Infinity", "******", "1.0E999"):
            self.assertIsNone(parse_real(bad))

    def test_echoed_source_is_not_output(self):
        r = parse_output("'MESS' 'GBM u_tip ='\n'MESS' 'GBM_END' ;\n")
        self.assertEqual(r["metrics"], {})
        self.assertFalse(r["completed"])

    def test_metrics_and_conflicts(self):
        r = parse_output(" GBM a = 1.0\n GBM a = 2.0\n GBM b = NaN\nGBM_END")
        self.assertEqual(r["metrics"], {"a": 1.0})
        self.assertEqual(len(r["problems"]), 2)
        self.assertTrue(r["completed"])

    def test_errors(self):
        for line in (" ***** ERREUR  5 *****", "ARRET ANORMAL",
                     "ERREUR dans RESO"):
            self.assertEqual(find_errors(line), [line.strip()])
        for line in BANNERS:
            self.assertEqual(parse_output(line)["errors"], [line.strip()])
        for line in ("NOMBRE D'ERREUR(S): 0", "nombre d'erreurs = 0",
                     " 0 erreur(s)", " 0 ERREUR"):
            self.assertEqual(find_errors(line + "\nOK"), [], line)


# Hand-written listings, NOT Cast3M output: (stdout, stderr, runner, harness),
# the last two saying whether each reports an error.
_MEASURED = " ERREUR 2.66454E-15 FLUX 1.00000E+00"
_ECHO = " $ MESS 'ERREUR' ER 'FLUX' (MAXI Q) ;"
_BANNER = " ***** ERREUR ***** VALEUR dans l'operateur REPETER (ligne 2)"
SIMULATED = (
    (_MEASURED, "", False, False),
    (" ERREUR -1.5E-101", "", False, False),
    (f"{_ECHO}\n{_MEASURED}", "", False, False),
    (_ECHO, "", False, False),
    (f"{_BANNER}\n{_MEASURED}", "", True, True),
    (f"{_MEASURED}\n{_BANNER}", "", True, True),
    (f"{_MEASURED}\n ARRET ANORMAL", "", True, True),
    (_MEASURED, _BANNER, True, True),
    ("", _MEASURED, True, True),
    ("", _ECHO, False, True),
    (" $ ***** ERREUR 5 *****", "", True, True),
    (" $ ERREUR", "", False, True),
    (" ERREUR", "", True, True),
    (" ERREUR 11", "", True, True),
    (" ERREUR 11.", "", True, True),
    (" ERREUR 2.5", "", True, True),
    (" ERREUR 2.66454E-15 dans RESO", "", True, True),
    (" ERREUR 2.66454E-15 LIGNE 4", "", True, True),
    (" ERREUR 2.66454E-15 FLUX", "", True, True),
    (" ERROR 1.00000E+00", "", True, True),
    (" ***** ERREUR 1.00000E+00", "", True, True),
    (" ERREUR dans RESO", "", True, True),
)

# Prints the listing its input file describes. A SIMULATION of a launcher.
SIMULATED_LAUNCHER = f"""#!{sys.executable}
import json, sys
listing = json.load(open(sys.argv[1]))
print(listing[0])
print(listing[1], file=sys.stderr)
"""


class SimulatedListingTests(unittest.TestCase):
    """Runner and parser on the same listings. Says nothing about Cast3M."""

    def test_runner_and_parser_on_simulated_listings(self):
        with tempfile.TemporaryDirectory() as name, mock.patch.dict(
                os.environ, {"GIBIANE_BENCH_ROOT": f"{name}/root"}):
            tmp = Path(name)
            launcher = tmp / "simulated-launcher"
            launcher.write_text(SIMULATED_LAUNCHER)
            launcher.chmod(0o755)
            for at, (out, err, runner, parser) in enumerate(SIMULATED):
                with self.subTest(out=out, err=err):
                    case = tmp / f"{at}.dgibi"
                    case.write_text(json.dumps([out, err]))
                    done = subprocess.run(
                        [str(compare.REPO / "scripts" / compare.RUNNER_NAME),
                         "--launcher", str(launcher), str(case),
                         str(tmp / f"out{at}")], capture_output=True)
                    result = json.loads(done.stdout)
                    self.assertFalse(result["oracle_verified"])
                    self.assertEqual(
                        (done.returncode, result["exit_code"],
                         result["status"]),
                        (1, 0, "cast3m_error") if runner else (0, 0, "ok"))
                    self.assertEqual(
                        bool(parse_output(out, err)["errors"]), parser)
                    # An excused line stays visible in the result.
                    if "ERREUR" in out + err and not runner:
                        self.assertTrue(result["error_mentions"])


class ToleranceTests(unittest.TestCase):
    def test_rule(self):
        self.assertTrue(compare.within(1.0, 1.0 + 5e-7, 0, 1e-6))
        self.assertFalse(compare.within(1.0, 1.0 + 5e-6, 0, 1e-6))
        self.assertTrue(compare.within(0.0, 5e-13, 1e-12, 1e-6))
        self.assertFalse(compare.within(float("nan"), 1.0, 1.0, 1.0))


class HarnessTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)
        (self.tmp / "fake.py").write_text(FAKE)

    def fake(self, mode, corpus=CORPUS):
        banners = shlex.quote(json.dumps(BANNERS))
        return (f"{sys.executable} {self.tmp/'fake.py'} {mode} {corpus} "
                f"{banners}")

    def run_compare(self, engine="ok", oracle=None, corpus=CORPUS):
        argv = ["--corpus", str(corpus),
                "--engine-cmd", self.fake(engine, corpus),
                "--oracle-cmd",
                self.fake(oracle, corpus) if oracle else "/no/such/oracle",
                "--evidence-dir", str(self.tmp / "evidence")]
        with contextlib.redirect_stdout(io.StringIO()) as out:
            code = compare.main(argv)
        run_dir = Path(out.getvalue().split("evidence: ")[1].strip())
        records = [json.loads(p.read_text())
                   for p in sorted(run_dir.glob("*/result.json"))]
        return code, run_dir, records

    def test_no_oracle_is_blocked_never_pass(self):
        code, run_dir, records = self.run_compare()
        self.assertEqual(code, 2)
        for r in records:
            self.assertEqual(r["status"], "BLOCKED")
            self.assertEqual(r["oracle_compatibility"], "BLOCKED")
            self.assertEqual(
                {c["status"] for c in r["checks"]
                 if c["check"] == "engine_vs_analytical"}, {"PASS"})
        summary = json.loads((run_dir / "summary.json").read_text())
        self.assertFalse(summary["engines"]["oracle"]["available"])
        self.assertTrue((run_dir / "bar_axial/engine.stdout.log").is_file())

    def test_unverified_oracle_never_passes(self):
        code, _, records = self.run_compare("ok", "ok")
        self.assertEqual(code, 2, records)
        for r in records:
            self.assertEqual(
                r["stages"]["oracle_numeric_compare"], "BLOCKED")

    def test_wrong_values_fail(self):
        self.assertEqual(self.run_compare("wrong", "ok")[0], 1)

    def test_engine_errors_fail_despite_exit_zero(self):
        for mode in ("error", "truncated"):
            self.assertEqual(self.run_compare(mode, "ok")[0], 1, mode)

    def test_matching_numbers_with_erreur_never_pass(self):
        for engine, oracle, analytical in (
                ("error", "ok", "engine_vs_analytical"),
                ("ok", "error", "oracle_vs_analytical")):
            code, _, records = self.run_compare(engine, oracle)
            self.assertEqual(code, 1)
            for r in records:
                self.assertEqual(r["status"], "FAIL")
                self.assertEqual(r["oracle_compatibility"], "FAIL")
                self.assertEqual(
                    {c["status"] for c in r["checks"]
                     if c["check"] == analytical}, {"FAIL"})

    def test_error_banners_fail_on_either_side(self):
        for i, banner in enumerate(BANNERS):
            for engine, oracle in ((f"banner{i}", "ok"), ("ok", f"banner{i}")):
                code, _, records = self.run_compare(engine, oracle)
                self.assertEqual(code, 1, banner)
                for r in records:
                    self.assertEqual(r["oracle_compatibility"], "FAIL", banner)

    def test_truncated_oracle_fails(self):
        code, _, records = self.run_compare("ok", "truncated")
        self.assertEqual(code, 1)
        self.assertEqual(records[0]["oracle_compatibility"], "FAIL")

    def test_tampered_input_is_not_run(self):
        corpus = self.tmp / "corpus"
        shutil.copytree(CORPUS, corpus)
        with (corpus / "bar_axial.dgibi").open("a") as f:
            f.write("* changed\n")
        code, run_dir, records = self.run_compare("ok", "ok", corpus)
        self.assertEqual(code, 1)
        self.assertIn("SHA256 mismatch", records[0]["problems"][0])
        self.assertFalse((run_dir / "bar_axial/engine.stdout.log").exists())


WAVE2 = compare.REPO / "corpus" / "wave2-analytical"
NEGATIVE = compare.REPO / "corpus" / "negative-cases"

# Shared by the fakes: the diagnostic the manifest declares for a case.
DIAGNOSTIC = r'''
import json
from pathlib import Path
def declared(manifest_dir, name):
    cases = json.loads((Path(manifest_dir) / "manifest.json").read_text())
    case = next(c for c in cases["cases"] if c["path"] == name)
    return case.get("engine_diagnostic", {}).get("contains", [])
def diagnostic(manifest_dir, name):
    category, *details = declared(manifest_dir, name) or ["VALEUR"]
    return f" ***** ERREUR ***** {category} (ligne 4)\n {' '.join(details)}."
'''

# A fake for any manifest. argv: mode, manifest dir, file.
ANY = DIAGNOSTIC + r'''
import json, os, signal, sys, time
from pathlib import Path
mode, path = sys.argv[1], Path(sys.argv[-1])
if sys.argv[-1] == "--version":
    sys.exit(0)
def reject():
    print(diagnostic(sys.argv[2], path.name))
def ran_before():
    seen = Path(sys.argv[2]) / "seen"
    before = seen.exists()
    seen.touch()
    return before
if mode == "banner":
    reject()
elif mode == "exit":
    reject()
    sys.exit(1)
elif mode == "generic":
    print(" ***** ERREUR 27 *****")
    sys.exit(1)
elif mode == "silent_exit":
    sys.exit(1)
elif mode == "early_text":  # the right words, but before the error
    print(" " + " ".join(declared(sys.argv[2], path.name)))
    print(" $" + diagnostic(sys.argv[2], path.name).replace("\n", "\n $"))
    print(" ***** ERREUR 27 *****")
    sys.exit(1)
elif mode == "wrong_later":
    if ran_before():
        print(" ***** ERREUR 27 *****")
    else:
        reject()
    sys.exit(1)
elif mode == "crash_after_diagnostic":
    reject()
    sys.stdout.flush()
    os.kill(os.getpid(), signal.SIGSEGV)
elif mode == "signal":
    os.kill(os.getpid(), signal.SIGSEGV)
elif mode == "hang":
    time.sleep(30)
elif mode == "unstartable":
    sys.exit(127)
elif mode.startswith("status"):
    sys.exit(int(mode[6:]))
elif mode in ("panic", "fatal"):  # a clean-looking exit 1, plus a banner
    print(" ***** ERREUR 27 *****")
    print({"panic": "thread 'main' panicked at src/main.rs:1:1:",
           "fatal": "fatal runtime error: stack overflow"}[mode],
          file=sys.stderr)
    sys.exit(1)
elif mode == "drift":  # right values on the first run only
    seen = Path(sys.argv[2]) / "seen"
    manifest = json.loads((Path(sys.argv[2]) / "manifest.json").read_text())
    case = next(c for c in manifest["cases"] if c["path"] == path.name)
    for name, ref in case["references"].items():
        print(f" GBM {name} = {ref['value'] + seen.exists():.15E}")
    seen.touch()
elif mode == "flaky":  # reports an error on the first run only
    if not ran_before():
        reject()
        sys.exit(1)
elif mode in ("echo", "wrong"):
    manifest = json.loads((Path(sys.argv[2]) / "manifest.json").read_text())
    case = next(c for c in manifest["cases"] if c["path"] == path.name)
    for name, ref in case.get("references", {}).items():
        value = ref["value"] + (1.0 if mode == "wrong" else 0.0)
        print(f" GBM {name} = {value:.15E}")
print(" GBM_END")
'''


class Wave2Tests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)
        (self.tmp / "any.py").write_text(ANY)

    def run_manifest(self, corpus, mode, *extra, state=None):
        argv = ["--manifest", str(corpus / "manifest.json"),
                "--engine-cmd", f"{sys.executable} {self.tmp/'any.py'} {mode} "
                                f"{state or corpus}",
                "--oracle-cmd", "/no/such/oracle",
                "--evidence-dir", str(self.tmp / "evidence"), *extra]
        with contextlib.redirect_stdout(io.StringIO()) as out:
            code = compare.main(argv)
        run_dir = Path(out.getvalue().split("evidence: ")[1].strip())
        summary = json.loads((run_dir / "summary.json").read_text())
        records = [json.loads(p.read_text())
                   for p in sorted(run_dir.glob("*/result.json"))]
        return code, summary, records

    def stages(self, records, stage):
        return {r["stages"][stage] for r in records}

    def test_wave2_runs_directly(self):
        code, summary, records = self.run_manifest(WAVE2, "echo")
        self.assertEqual(code, 2, records)
        self.assertEqual(len(records), 8)
        for stage, value in (("inventory", "PASS"),
                             ("parse", "INFERRED_FROM_EXEC"),
                             ("execute", "PASS"),
                             ("internal_assertions", "PASS"),
                             ("oracle_numeric_compare", "BLOCKED")):
            self.assertEqual(summary["stage_counts"][stage], {value: 8}, stage)

    def test_execution_without_right_numbers_never_passes(self):
        for mode in ("wrong", "silent"):
            code, _, records = self.run_manifest(WAVE2, mode)
            self.assertEqual(code, 1)
            self.assertEqual(self.stages(records, "execute"), {"PASS"})
            self.assertEqual(
                self.stages(records, "internal_assertions"), {"FAIL"})
            self.assertEqual({r["status"] for r in records}, {"FAIL"})
    def test_negative_cases_need_an_error(self):
        for mode in ("banner", "exit"):
            code, summary, records = self.run_manifest(NEGATIVE, mode)
            self.assertEqual(code, 2, records)
            self.assertEqual(
                summary["stage_counts"]["internal_assertions"], {"PASS": 6})
            self.assertEqual(
                self.stages(records, "oracle_numeric_compare"), {"BLOCKED"})
        for mode in ("silent", "signal", "unstartable"):
            code, _, records = self.run_manifest(NEGATIVE, mode)
            self.assertEqual(code, 1, mode)
            self.assertEqual(
                self.stages(records, "internal_assertions"), {"FAIL"}, mode)
        code, _, records = self.run_manifest(
            NEGATIVE, "hang", "--timeout", "0.3",
            "--case", "neg_div_by_zero")
        self.assertEqual(code, 1)
        self.assertEqual(self.stages(records, "execute"), {"FAIL"})

    def test_acceptance_case_needs_a_clean_run(self):
        case = json.loads(
            (NEGATIVE / "manifest.json").read_text())["cases"][0]
        shutil.copy(NEGATIVE / case["path"], self.tmp)
        (Path(self.tmp) / "manifest.json").write_text(json.dumps({
            "corpus_version": "acceptance", "cases": [{
                "id": case["id"], "path": case["path"],
                "sha256": case["sha256"], "expected_acceptance": True}]}))
        for mode, verdict in (("silent_exit", "FAIL"), ("exit", "FAIL"),
                              ("generic", "FAIL"),
                              ("clean", "ACCEPTANCE_ONLY")):
            _, _, records = self.run_manifest(Path(self.tmp), mode)
            self.assertEqual(
                self.stages(records, "internal_assertions"), {verdict}, mode)

    def test_acceptance_never_claims_a_numerical_result(self):
        case = {"expected_acceptance": True}
        clean = [{"ok": True, "metrics": {}}]
        for runs, unavailable, compared in (
                ({"engine": clean, "oracle": clean}, {}, "ACCEPTANCE_ONLY"),
                ({"engine": clean}, {"oracle": "no Cast3M"}, "BLOCKED")):
            [result] = compare.compare_repeats(case, runs, unavailable)
            checks = compare.merge_checks([result])
            stages = compare.stages_of(case, runs, checks)
            self.assertNotIn("PASS", {c["status"] for c in checks})
            self.assertEqual(
                stages["internal_assertions"], "ACCEPTANCE_ONLY")
            self.assertEqual(stages["oracle_numeric_compare"], compared)
            self.assertEqual(
                result["status"],
                "BLOCKED" if unavailable else "PASS")

    def test_panics_and_crashes_never_satisfy_a_negative_case(self):
        for mode in ("status101", "status139", "status134", "status126",
                     "panic", "fatal"):
            code, _, records = self.run_manifest(
                NEGATIVE, mode, "--case", "neg_div_by_zero")
            self.assertEqual(code, 1, mode)
            for stage in ("execute", "internal_assertions"):
                self.assertEqual(
                    self.stages(records, stage), {"FAIL"}, mode)

    def test_every_repeat_is_checked_against_tolerance(self):
        shutil.copy(WAVE2 / "manifest.json", self.tmp)
        case = json.loads(
            (WAVE2 / "manifest.json").read_text())["cases"][0]["id"]
        code, _, records = self.run_manifest(
            WAVE2, "drift", "--repeats", "2", "--case", case, state=self.tmp)
        self.assertEqual(code, 1)
        record = records[0]
        self.assertEqual(record["status"], "FAIL")
        self.assertEqual(record["stages"]["internal_assertions"], "FAIL")
        self.assertEqual(
            [{c["status"] for c in r["checks"]
              if c["check"] == "engine_vs_analytical"}
             for r in record["repeat_results"]], [{"PASS"}, {"FAIL"}])

    def test_repeats_record_timing_and_rss(self):
        code, summary, records = self.run_manifest(
            WAVE2, "echo", "--repeats", "3")
        self.assertEqual(code, 2)
        self.assertEqual(summary["repeats"], 3)
        for r in records:
            timing = r["timing"]["engine"]
            self.assertEqual(len(timing["samples"]), 3)
            for key in ("wall_time_s", "peak_rss_kib"):
                if key == "peak_rss_kib" and not compare.has_gnu_time():
                    self.assertIsNone(timing[key])
                    continue
                values = sorted(s[key] for s in timing["samples"])
                self.assertGreater(values[0], 0)
                self.assertEqual(
                    timing[key], {"median": values[1], "min": values[0],
                                  "max": values[2]})

    def test_one_bad_repeat_fails_the_case(self):
        shutil.copy(NEGATIVE / "manifest.json", self.tmp)
        code, _, records = self.run_manifest(
            NEGATIVE, "flaky", "--repeats", "2", "--case", "neg_div_by_zero",
            state=self.tmp)
        self.assertEqual(code, 1)
        self.assertEqual(self.stages(records, "internal_assertions"), {"FAIL"})
        self.assertEqual(
            [s["ok"] for s in records[0]["timing"]["engine"]["samples"]],
            [True, False])


WAVE3 = compare.REPO / "corpus" / "wave3-advanced"


def build_gibiane():
    """GIBIANE_BIN, else a binary cargo builds now from this checkout: one
    left in target/ may predate the sources."""
    if "GIBIANE_BIN" in os.environ:
        return os.environ["GIBIANE_BIN"]
    if shutil.which("cargo") is None:
        raise unittest.SkipTest("needs cargo or GIBIANE_BIN")
    out = subprocess.run(
        ["cargo", "build", "--bin", "gibiane",
         "--message-format=json-render-diagnostics"],
        cwd=compare.REPO, check=True, stdout=subprocess.PIPE, text=True).stdout
    return next(m["executable"] for m in map(json.loads, out.splitlines())
                if m.get("executable") and m["target"]["name"] == "gibiane")

# Parse-only aware fake. argv: parse mode, manifest, [--parse-only,] file.
PARSER = DIAGNOSTIC + r'''
import os, signal, sys
mode, manifest, path = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[-1])
if sys.argv[-1] == "--version":
    sys.exit(0)
def reject():
    print(diagnostic(manifest, path.name))
if "--parse-only" in sys.argv:
    if mode in ("reject", "reject_all"):
        reject()
        sys.exit(1)
    if mode == "touch":
        path.write_text("changed")
    if mode == "delete":
        path.unlink()
    if mode == "silent_reject":
        sys.exit(1)
    if mode == "crash":
        os.kill(os.getpid(), signal.SIGSEGV)
    if mode == "panic":
        print("thread 'main' panicked at x", file=sys.stderr)
    sys.exit(0)
if mode == "delete_in_run":
    path.unlink()
cases = json.loads((manifest / "manifest.json").read_text())["cases"]
case = next(c for c in cases if c["id"] == path.stem)
if case.get("expected_error"):
    reject()
    sys.exit(1)
if mode in ("parse_ok_run_fails", "reject_all"):
    sys.exit(1)
for name, ref in case["references"].items():
    print(f" GBM {name} = {ref['value']:.15E}")
print(" GBM_END")
'''


class Wave3AnalyticalTests(unittest.TestCase):
    def test_values(self):
        manifest = json.loads((WAVE3 / "manifest.json").read_text())
        got = {(c["id"], m): r["value"] for c in manifest["cases"]
               for m, r in c["references"].items()}
        for case, metric, value in (
                ("axis_thick_cylinder", "ur_a", 9.079365079365079e-6),
                ("axis_thick_cylinder", "ur_b", 5.777777777777778e-6),
                ("axis_thick_cylinder", "stt_a", 50e6 / 3),
                ("axis_thick_cylinder", "srr_a", -10e6),
                ("solid_3d_cube_traction", "ux_l", 1 / 210e3),
                ("solid_3d_cube_traction", "uy_l", -0.3 / 210e3),
                ("solid_3d_tet4_thermal", "t_mid", 350.0),
                ("solid_3d_tet4_thermal", "qx_min", -1000.0),
                ("thermal_1d_convection", "t_l", 1000 / 3),
                ("thermal_1d_convection", "qx", 2000 / 3),
                ("plastic_bar_von_mises", "eps_p", 5e-3),
                ("plastic_bar_von_mises", "u_tip", 3e8 / 210e9 + 5e-3),
                ("dynamics_bar_step", "u_max", 4e4 / 2.1e9),
                ("dynamics_bar_step", "daf", 2.0),
                ("shell_cantilever_bending", "w_tip", 800 / 84000),
                ("contact_unilateral_bar", "u_tip", 5e-6),
                ("contact_unilateral_bar", "r_clamp", -5250.0),
                ("contact_unilateral_bar", "r_stop", -4750.0)):
            self.assertTrue(compare.within(got[case, metric], value, 0, 1e-12),
                            (case, metric, got[case, metric]))

    def test_modal_frequencies_solve_the_characteristic_equation(self):
        for x in analytical.CANTILEVER_ROOTS:
            self.assertLess(abs(math.cos(x) + 1 / math.cosh(x)), 1e-12)
        manifest = json.loads((WAVE3 / "manifest.json").read_text())
        refs = next(c for c in manifest["cases"]
                    if c["id"] == "beam_modal_cantilever")["references"]
        self.assertAlmostEqual(refs["f1"]["value"], 20.53, delta=0.01)
        self.assertAlmostEqual(refs["f2"]["value"], 128.67, delta=0.01)

    def test_fourier_series_limits(self):
        # Initial value inside the slab, zero at the ends, first mode late on.
        self.assertAlmostEqual(
            analytical.fourier_slab(0.5, 100, 1.0, 1e-5, 100), 100, delta=1e-6)
        self.assertEqual(
            analytical.fourier_slab(0.0, 5000, 1.0, 1e-5, 100), 0.0)
        first = 400 / math.pi * math.exp(-1e-5 * math.pi**2 * 4e4)
        self.assertAlmostEqual(
            analytical.fourier_slab(0.5, 4e4, 1.0, 1e-5, 100), first, delta=1e-9)

    def test_contact_stays_open_below_the_gap(self):
        refs = analytical.contact_bar(
            {"L": 2.0, "A": 0.01, "E": 210e9, "F": 100.0, "gap": 5e-6})
        self.assertAlmostEqual(refs["r_stop"][0], 0.0, delta=1e-9)


class Wave3CorpusTests(unittest.TestCase):
    def test_manifest_schema_hashes_and_references(self):
        manifest = json.loads((WAVE3 / "manifest.json").read_text())
        self.assertEqual(manifest["schema_version"], 1)
        cases = manifest["cases"]
        self.assertEqual(len(cases), 10)
        self.assertEqual(sorted(c["path"] for c in cases),
                         sorted(p.name for p in WAVE3.glob("*.dgibi")))
        for case in cases:
            path = WAVE3 / case["path"]
            self.assertEqual(compare.sha256(path), case["sha256"], case["id"])
            self.assertEqual(compare.reference_problems(case), [])
            self.assertTrue(case["tolerance_note"])
            text = path.read_text()
            self.assertTrue(all(len(x) <= 72 for x in text.splitlines()))
            self.assertEqual(case["expected_markers"],
                             [f"GBM {m} =" for m in case["references"]]
                             + ["GBM_END"])
            for marker in case["expected_markers"]:
                self.assertIn(marker, text, case["id"])
            for ref in case["references"].values():
                self.assertEqual(set(ref),
                                 {"value", "unit", "formula", "rtol", "atol"})


class ParseOnlyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)
        (self.tmp / "parser.py").write_text(PARSER)

    def run_compare(self, engine, *extra, corpus=WAVE3):
        argv = ["--manifest", str(corpus / "manifest.json"),
                "--engine-cmd", engine, "--oracle-cmd", "/no/such/oracle",
                "--evidence-dir", str(self.tmp / "evidence"), *extra]
        with contextlib.redirect_stdout(io.StringIO()) as out:
            code = compare.main(argv)
        run_dir = Path(out.getvalue().split("evidence: ")[1].strip())
        records = [json.loads(p.read_text())
                   for p in sorted(run_dir.glob("*/result.json"))]
        summary = json.loads((run_dir / "summary.json").read_text())
        return code, summary["stage_counts"], records

    def fake(self, mode, corpus=WAVE3, suffix=""):
        return f"{sys.executable} {self.tmp/'parser.py'} {mode} {corpus}{suffix}"

    def test_parse_pass_is_real_and_never_compatibility(self):
        for extra, suffix in (
                (("--engine-parse-only-flag", "--parse-only"), ""),
                (("--engine-parse-only-flag=--parse-only",), " {file}"),
                (("--engine-parse-only-flag",), "")):
            code, counts, records = self.run_compare(
                self.fake("ok", suffix=suffix), *extra)
            self.assertEqual(code, 2, records)
            self.assertEqual(counts["parse"], {"PASS": 10})
            self.assertEqual(counts["execute"], {"PASS": 10})
            self.assertEqual({r["status"] for r in records}, {"BLOCKED"})
            for r in records:
                self.assertIn("--parse-only", r["parse_check"]["command"])

    def test_without_the_flag_parse_is_inferred(self):
        _, counts, records = self.run_compare(self.fake("ok"))
        self.assertEqual(counts["parse"], {"INFERRED_FROM_EXEC": 10})
        self.assertNotIn("parse_check", records[0])

    def test_parse_and_execute_are_independent(self):
        _, counts, _ = self.run_compare(
            self.fake("parse_ok_run_fails"), "--engine-parse-only-flag")
        self.assertEqual(counts["parse"], {"PASS": 10})
        self.assertEqual(counts["execute"], {"FAIL": 10})

    def test_rejected_or_crashed_parse_fails(self):
        for mode in ("reject", "silent_reject", "crash", "panic"):
            code, counts, records = self.run_compare(
                self.fake(mode), "--engine-parse-only-flag")
            self.assertEqual(code, 1, mode)
            self.assertEqual(counts["parse"], {"FAIL": 10}, mode)
            self.assertEqual(counts["execute"], {"PASS": 10}, mode)
            self.assertEqual({r["status"] for r in records}, {"FAIL"}, mode)

    def test_negative_case_may_fail_to_parse_but_not_crash(self):
        for mode, status, code_wanted in (("reject_all", "BLOCKED", 2),
                                          ("crash", "FAIL", 1)):
            code, counts, records = self.run_compare(
                self.fake(mode, NEGATIVE), "--engine-parse-only-flag",
                "--case", "neg_syntax_missing_semi", corpus=NEGATIVE)
            self.assertEqual(counts["parse"], {"FAIL": 1})
            self.assertEqual((records[0]["status"], code),
                             (status, code_wanted), records)

    def run_negative(self, mode, case_id):
        code, _, records = self.run_compare(
            self.fake(mode, NEGATIVE), "--engine-parse-only-flag",
            "--case", case_id, corpus=NEGATIVE)
        record = records[0]
        return (code, record["status"],
                record["stages"]["internal_assertions"], record)

    def test_parse_rejection_is_only_expected_for_syntax_cases(self):
        cases = json.loads((NEGATIVE / "manifest.json").read_text())["cases"]
        for case in cases:
            syntax = case["id"] == "neg_syntax_missing_semi"
            code, status, own, record = self.run_negative("reject", case["id"])
            self.assertEqual(record["stages"]["parse"], "FAIL")
            self.assertEqual(record["stages"]["execute"], "PASS")
            self.assertEqual(
                (code, status, own),
                (2, "BLOCKED", "PASS") if syntax else (1, "FAIL", "FAIL"),
                case["id"])

    def test_explicit_expected_parse_error(self):
        self.assertTrue(compare.expects_parse_error(
            {"expected_error": True, "expected_parse_error": True}))
        self.assertFalse(compare.expects_parse_error(
            {"error_category": "syntax"}))

    def test_input_touched_by_parse_fails_a_negative_case(self):
        for mode, reason in (("touch", "input file modified"),
                             ("delete", "input file disappeared during run")):
            for case_id in ("neg_syntax_missing_semi", "neg_div_by_zero"):
                code, status, own, record = self.run_negative(mode, case_id)
                self.assertEqual((code, status, own), (1, "FAIL", "FAIL"))
                self.assertTrue(record["parse_check"]["modified"])
                self.assertIn(reason, record["parse_check"]["reason"])

    def test_input_deleted_during_execution_is_recorded(self):
        for case_id, corpus in (("neg_div_by_zero", NEGATIVE),
                                ("axis_thick_cylinder", WAVE3)):
            code, _, records = self.run_compare(
                self.fake("delete_in_run", corpus), "--case", case_id,
                corpus=corpus)
            self.assertEqual((code, records[0]["status"]), (1, "FAIL"))
            run = records[0]["runs"]["engine"]
            self.assertFalse(run["ok"])
            self.assertTrue(run["modified"])
            self.assertIn("input file disappeared during run", run["reason"])

    def test_real_gibiane_parses_wave3(self):
        _, counts, records = self.run_compare(
            shlex.quote(build_gibiane()), "--engine-parse-only-flag",
            "--parse-only")
        self.assertEqual(counts["parse"], {"PASS": 10},
                         [r["parse_check"] for r in records])


# Logs every start. argv: log, role, [--parse-only,] file or --version.
LOGGER = r'''
import sys
word = ("version" if sys.argv[-1] == "--version"
        else "parse" if "--parse-only" in sys.argv else "run")
with open(sys.argv[1], "a") as log:
    log.write(f"{sys.argv[2]}:{word}\n")
print(" ***** ERREUR ***** ARITHMETIQUE (ligne 4)")
print(" division par zero")
sys.exit(1)
'''


class OracleFirstTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)
        (self.tmp / "log.py").write_text(LOGGER)
        self.log = self.tmp / "calls"

    def fake(self, role):
        return f"{sys.executable} {self.tmp/'log.py'} {self.log} {role}"

    def calls(self, *oracle):
        argv = ["--manifest", str(NEGATIVE / "manifest.json"),
                "--case", "neg_div_by_zero", "--repeats", "3",
                "--engine-cmd", self.fake("engine"),
                "--engine-parse-only-flag",
                "--evidence-dir", str(self.tmp / "evidence"), *oracle]
        with contextlib.redirect_stdout(io.StringIO()):
            compare.main(argv)
        return self.log.read_text().split()

    def test_oracle_precedes_parse_and_execution_in_every_repeat(self):
        self.assertEqual(
            self.calls("--oracle-cmd", self.fake("oracle")),
            ["oracle:run", "engine:parse", "engine:run"] * 3
            + ["oracle:version", "engine:version"])

    def test_blocked_oracle_is_still_asked_before_every_repeat(self):
        real = compare.run_oracle_runner

        def logged(*args):
            with self.log.open("a") as log:
                log.write("oracle:run\n")
            return real(*args)

        root = {"GIBIANE_BENCH_ROOT": str(self.tmp / "no-cast3m")}
        with mock.patch.dict(os.environ, root), \
                mock.patch.object(compare, "run_oracle_runner", logged):
            calls = self.calls()
        self.assertEqual(
            calls, ["oracle:run", "engine:parse", "engine:run"] * 3
            + ["engine:version"])


class RejectionNatureTests(unittest.TestCase):
    setUp = Wave2Tests.setUp
    run_manifest = Wave2Tests.run_manifest
    stages = Wave2Tests.stages

    def one(self, mode, case="neg_unknown_operator", *extra, corpus=NEGATIVE):
        if corpus != self.tmp:
            shutil.copy(corpus / "manifest.json", self.tmp)
        (self.tmp / "seen").unlink(missing_ok=True)
        code, _, records = self.run_manifest(
            corpus, mode, "--case", case, *extra, state=self.tmp)
        return code, records[0]

    def test_the_declared_diagnostic_is_required(self):
        for mode in ("generic", "silent_exit", "early_text"):
            code, record = self.one(mode)
            self.assertEqual(code, 1, mode)
            self.assertIsNone(record["engine_rejection"], mode)
            run = record["runs"]["engine"]
            self.assertEqual(run["rejection"], "wrong", mode)
            self.assertIn("ZZNOOPER", run["reason"], mode)
        code, record = self.one("exit")
        self.assertEqual((code, record["engine_rejection"]),
                         (2, "category_demonstrated"))

    def test_each_repeat_needs_the_diagnostic(self):
        code, record = self.one("wrong_later", "neg_unknown_operator",
                                "--repeats", "3")
        self.assertEqual(code, 1)
        self.assertEqual(
            [r["runs"]["engine"]["rejection"]
             for r in record["repeat_results"]],
            ["category_demonstrated", "wrong", "wrong"])

    def test_a_crash_with_the_right_words_still_fails(self):
        code, record = self.one("crash_after_diagnostic")
        self.assertEqual(code, 1)
        self.assertIn("crash", record["runs"]["engine"]["reason"])

    def test_category_and_details_share_one_diagnostic(self):
        case = {"engine_diagnostic": {"contains": ["OPERANDE", "*", "XNODEF"]}}
        head = b" ***** ERREUR ***** OPERANDE dans l'operateur * (ligne 4)\n"
        good = head + b" impossible avec XNODEF\n"
        bare = head + b" operande en trop\n"
        other = b" ***** ERREUR ***** VALEUR (ligne 4)\n XNODEF\n"
        echo = b" $ ***** ERREUR ***** OPERANDE\n $ XNODEF\n"
        for streams in ((good, b""), (b"", good), (echo + good, b"note\n")):
            self.assertIsNone(compare.diagnostic_problem(case, *streams),
                              streams)
        for streams in (
                (bare, b"XNODEF\n"), (head, b" XNODEF\n"),
                (bare + b" XNODEF\n", b""), (bare + good, b""),
                (bare + other, b""), (other + good, b""), (good, other),
                (other, good), (good, b"ERREUR : OPERANDE XNODEF\n"),
                (echo, b""), (b"ERREUR OPERANDE * XNODEF\n", b""),
                (head + b" $ XNODEF\n", b""), (b"", b"")):
            self.assertIn("wrong diagnostic",
                          compare.diagnostic_problem(case, *streams), streams)

    def test_a_later_banner_and_stray_text_are_not_a_category(self):
        real = compare.measure

        def later(*args):
            out, err, code, timed_out, sample = real(*args)
            if args[-1].name == "engine.r2.time":
                out = (b" ***** ERREUR ***** OPERANDE (ligne 4)\n"
                       b" operande en trop : MOT 'ZZNOOPER'\n")
                err = b"diagnostic attendu mais absent : OPERATEUR INCONNU\n"
            return out, err, code, timed_out, sample

        with mock.patch.object(compare, "measure", later):
            code, record = self.one("exit", "neg_unknown_operator",
                                    "--repeats", "2")
        self.assertEqual((code, record["engine_rejection"]), (1, None))
        self.assertEqual(
            [r["runs"]["engine"]["rejection"]
             for r in record["repeat_results"]],
            ["category_demonstrated", "wrong"])

    def test_generic_rejections_are_not_called_a_category(self):
        self.assertEqual(
            self.one("exit", "neg_type_mismatch")[1]["engine_rejection"],
            "generic")
        manifest = json.loads((NEGATIVE / "manifest.json").read_text())
        for case in manifest["cases"]:
            del case["engine_diagnostic"]
            shutil.copy(NEGATIVE / case["path"], self.tmp)
        (self.tmp / "manifest.json").write_text(json.dumps(manifest))
        code, record = self.one("silent_exit", corpus=self.tmp)
        self.assertEqual((code, record["engine_rejection"]), (2, "generic"))

    def test_real_gibiane_names_the_cause_of_every_negative_case(self):
        argv = ["--manifest", str(NEGATIVE / "manifest.json"),
                "--engine-cmd", shlex.quote(build_gibiane()),
                "--engine-parse-only-flag", "--repeats", "2",
                "--oracle-cmd", "/no/such/oracle",
                "--evidence-dir", str(self.tmp / "evidence")]
        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(compare.main(argv), 2, out.getvalue())
        run_dir = Path(out.getvalue().split("evidence: ")[1].strip())
        summary = json.loads((run_dir / "summary.json").read_text())
        got = {c["id"]: c["engine_rejection"] for c in summary["cases"]}
        self.assertEqual(got.pop("neg_type_mismatch"), "generic")
        self.assertEqual(set(got.values()), {"category_demonstrated"}, got)


class ParseRejectionNatureTests(unittest.TestCase):
    setUp = ParseOnlyTests.setUp
    run_compare = ParseOnlyTests.run_compare
    fake = ParseOnlyTests.fake
    run_negative = ParseOnlyTests.run_negative

    def test_parser_must_reject_a_syntax_case_for_the_declared_reason(self):
        for mode, reason in (("ok", "parser accepted"),
                             ("silent_reject", "wrong diagnostic")):
            code, status, own, record = self.run_negative(
                mode, "neg_syntax_missing_semi")
            self.assertEqual((code, status, own), (1, "FAIL", "FAIL"), mode)
            self.assertIn(reason, record["parse_check"]["problem"])
            self.assertEqual(record["repeat_results"][0]["status"], "FAIL")


# Fake Cast3M for the real runner. Behaviour comes from the FAKE_CASTEM
# variable; the listing goes partly to stderr so both logs must be read.
FAKE_CASTEM = r'''#!/usr/bin/env python3
import json, os, sys
from pathlib import Path
path = Path(sys.argv[1])
if "ORACLE_OK" in path.read_text():
    print(" ORACLE_OK")
    sys.exit(0)
manifest = json.loads(Path(@MANIFEST@).read_text())
case = next(c for c in manifest["cases"] if c["path"] == path.name)
for name, ref in case["references"].items():
    print(f" GBM {name} =   {ref['value']:.15E}")
if os.environ.get("FAKE_CASTEM") == "error":
    print(" ***** ERREUR 27 *****")
print(os.environ.get("FAKE_BANNER", ""))
print(" GBM_END", file=sys.stderr)
'''


class RealRunnerTests(unittest.TestCase):
    """End to end through scripts/run_cast3m_oracle.sh (default oracle)."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)
        (self.tmp / "fake.py").write_text(FAKE)
        env = mock.patch.dict(os.environ,
                              {"GIBIANE_BENCH_ROOT": str(self.tmp / "root")})
        env.start()
        self.addCleanup(env.stop)

    def install_fake(self):
        launcher = self.tmp / "castem" / "bin" / "castem99"
        launcher.parent.mkdir(parents=True)
        launcher.write_text(FAKE_CASTEM.replace(
            "@MANIFEST@", repr(str(CORPUS / "manifest.json"))))
        launcher.chmod(0o755)
        subprocess.run(
            [str(compare.REPO / "scripts" / "install_cast3m.sh"),
             "--existing", str(self.tmp / "castem")],
            check=True, capture_output=True)

    def run_real(self, extra=None, repeats=1):
        argv = ["--corpus", str(CORPUS), "--case", "bar_axial",
                "--repeats", str(repeats),
                "--engine-cmd",
                f"{sys.executable} {self.tmp/'fake.py'} ok {CORPUS}",
                "--evidence-dir", str(self.tmp / "evidence")]
        if extra:
            argv += ["--oracle-cmd", extra]
        with contextlib.redirect_stdout(io.StringIO()) as out:
            code = compare.main(argv)
        run_dir = Path(out.getvalue().split("evidence: ")[1].strip())
        record = json.loads((run_dir / "bar_axial/result.json").read_text())
        return code, record

    def test_blocked_runner(self):
        code, record = self.run_real()
        self.assertEqual(code, 2, record)
        self.assertEqual(record["runs"]["oracle"]["runner_exit_code"], 77)
        self.assertEqual(record["oracle_compatibility"], "BLOCKED")

    def test_installed_oracle_listing_is_parsed(self):
        self.install_fake()
        code, record = self.run_real()
        self.assertEqual(code, 0, record)
        oracle = record["runs"]["oracle"]
        self.assertTrue(oracle["oracle_verified"])
        self.assertIn("u_tip", oracle["metrics"])
        self.assertTrue(Path(oracle["stdout_log"]).is_file())
        self.assertGreater(oracle["peak_rss_kib"], 0)

    def test_negative_case_against_verified_oracle(self):
        self.install_fake()
        manifest = str(NEGATIVE / "manifest.json")
        (self.tmp / "castem" / "bin" / "castem99").write_text(
            "#!/bin/sh\n[ \"$1\" = neg_div_by_zero.dgibi ] || "
            "{ echo ' ORACLE_OK'; exit 0; }\n"
            "[ -n \"$FAKE_CASTEM\" ] && echo ' ***** ERREUR 27 *****'\n"
            "echo ' GBM_END'\n")
        subprocess.run(
            [str(compare.REPO / "scripts" / "install_cast3m.sh"),
             "--existing", str(self.tmp / "castem")],
            check=True, capture_output=True)
        engine = self.tmp / "engine.sh"
        engine.write_text("#!/bin/sh\necho ' ***** ERREUR ***** ARITHMETIQUE'\n"
                          "echo ' division par zero'\nexit 1\n")
        engine.chmod(0o755)
        for castem_errors, expected in (("1", "REJECTION_ONLY"),
                                        ("", "FAIL")):
            argv = ["--manifest", manifest, "--case", "neg_div_by_zero",
                    "--engine-cmd", str(engine), "--repeats", "2",
                    "--evidence-dir", str(self.tmp / "evidence")]
            with mock.patch.dict(os.environ, {"FAKE_CASTEM": castem_errors}), \
                    contextlib.redirect_stdout(io.StringIO()) as out:
                compare.main(argv)
            run_dir = Path(out.getvalue().split("evidence: ")[1].strip())
            record = json.loads(
                (run_dir / "neg_div_by_zero/result.json").read_text())
            self.assertEqual(
                record["stages"]["oracle_numeric_compare"], expected, record)
            self.assertEqual(len(record["timing"]["oracle"]["samples"]), 2)

    def test_crashing_oracle_fails_a_negative_case(self):
        self.install_fake()
        launcher = self.tmp / "castem" / "bin" / "castem99"
        for status in ("3", "139"):  # runner status "crash"
            launcher.write_text(
                "#!/bin/sh\n[ \"$1\" = neg_div_by_zero.dgibi ] || "
                "{ echo ' ORACLE_OK'; exit 0; }\n"
                f"exit {status}\n")
            subprocess.run(
                [str(compare.REPO / "scripts" / "install_cast3m.sh"),
                 "--existing", str(self.tmp / "castem")],
                check=True, capture_output=True)
            argv = ["--manifest", str(NEGATIVE / "manifest.json"),
                    "--case", "neg_div_by_zero", "--engine-cmd", "false",
                    "--evidence-dir", str(self.tmp / "evidence")]
            with contextlib.redirect_stdout(io.StringIO()) as out:
                self.assertEqual(compare.main(argv), 1, status)
            run_dir = Path(out.getvalue().split("evidence: ")[1].strip())
            record = json.loads(
                (run_dir / "neg_div_by_zero/result.json").read_text())
            self.assertEqual(record["runs"]["oracle"]["status"], "crash")
            self.assertEqual(record["oracle_compatibility"], "FAIL")

    def test_fake_runner_cannot_claim_a_verified_oracle(self):
        ref = json.loads((CORPUS / "manifest.json").read_text())
        case = next(c for c in ref["cases"] if c["id"] == "bar_axial")
        listing = self.tmp / "listing"
        listing.write_text("".join(
            f" GBM {n} = {r['value']:.15E}\n"
            for n, r in case["references"].items()) + " GBM_END\n")
        forged = json.dumps({
            "status": "ok", "exit_code": 0, "business_error": False,
            "stdout_log": str(listing), "stderr_log": str(listing),
            "wall_time_s": 1, "peak_rss_kib": 1, "oracle_verified": True,
            "oracle_version": "99", "input_sha256": case["sha256"]})
        script = self.tmp / compare.RUNNER_NAME
        script.write_text(f"#!{sys.executable}\nprint({forged!r})\n")
        script.chmod(0o755)
        trailing = f"{sys.executable} -c 'print({forged!r})' {script}"
        for cmd in (str(script), trailing,
                    f"{sys.executable} {script}"):
            code, record = self.run_real(cmd)
            self.assertNotEqual(code, 0, cmd)
            self.assertNotEqual(record["oracle_compatibility"], "PASS", cmd)
            self.assertNotIn("oracle_verified", record["runs"]["oracle"])

    def test_second_repeat_decides_too(self):
        self.install_fake()
        real = compare.run_oracle_runner
        for change, expected, code_wanted in (
                ({"oracle_verified": False}, "BLOCKED", 2),
                ({"metrics": {"u_tip": 1.0}}, "FAIL", 1)):
            calls = []

            def second_differs(*args):
                calls.append(1)
                run = real(*args)
                if len(calls) == 2:
                    run.update(change)
                return run

            with mock.patch.object(compare, "run_oracle_runner",
                                   second_differs):
                code, record = self.run_real(repeats=2)
            self.assertEqual(code, code_wanted, record)
            self.assertEqual(record["oracle_compatibility"], expected)
            self.assertEqual(
                [r["status"] for r in record["repeat_results"]],
                ["PASS", expected])

    def test_oracle_business_error_fails(self):
        self.install_fake()
        with mock.patch.dict(os.environ, {"FAKE_CASTEM": "error"}):
            code, record = self.run_real()
        self.assertEqual(code, 1, record)
        self.assertEqual(record["runs"]["oracle"]["runner_exit_code"], 1)
        self.assertEqual(record["oracle_compatibility"], "FAIL")

    def test_oracle_error_banners_fail(self):
        self.install_fake()
        for banner in BANNERS:
            with mock.patch.dict(os.environ, {"FAKE_BANNER": banner}):
                code, record = self.run_real()
            self.assertEqual(code, 1, banner)
            self.assertTrue(record["runs"]["oracle"]["business_error"], banner)
            self.assertTrue(record["runs"]["oracle"]["errors"], banner)
            self.assertEqual(record["oracle_compatibility"], "FAIL", banner)

    def test_runner_business_error_is_honored_alone(self):
        self.install_fake()
        clean = {"metrics": {}, "problems": [], "errors": [],
                 "completed": True}
        with mock.patch.dict(os.environ, {"FAKE_CASTEM": "error"}), \
                mock.patch.object(compare, "parse_output",
                                  return_value=clean):
            _, record = self.run_real()
        self.assertIn("business error reported by the runner",
                      record["runs"]["oracle"]["reason"])

    def test_runner_usage_error_is_not_blocked(self):
        runner = compare.REPO / "scripts" / compare.RUNNER_NAME
        code, record = self.run_real(f"{runner} --no-such-option")
        self.assertEqual(code, 1, record)
        self.assertEqual(record["runs"]["oracle"]["runner_exit_code"], 2)
        self.assertEqual(record["oracle_compatibility"], "FAIL")


class CorpusTests(unittest.TestCase):
    def test_manifests_hashes_references_and_columns(self):
        for directory in (CORPUS, CORPUS.parent / "analytical-variants"):
            self.assertEqual(publish_corpus.verify(directory), [])
            manifest = json.loads((directory / "manifest.json").read_text())
            for case in manifest["cases"]:
                self.assertEqual(compare.reference_problems(case), [])
                text = (directory / case["path"]).read_text()
                self.assertTrue(all(len(x) <= 72 for x in text.splitlines()))

    def test_task_reference_values(self):
        manifest = json.loads((CORPUS / "manifest.json").read_text())
        got = {m: r["value"] for c in manifest["cases"]
               for m, r in c["references"].items()}
        for metric, value in {
                "u_tip": 9.523809523809524e-6, "sxx_max": 1.0e6,
                "r_x": -10000.0, "w_tip": 1.5873015873015873e-3,
                "theta_tip": 1.1904761904761905e-3, "m_root": 2000.0,
                "t_0": 300.0, "t_mid": 350.0, "t_l": 400.0,
                "qx_min": -1000.0, "q_mag": 1000.0}.items():
            self.assertTrue(compare.within(got[metric], value, 0, 1e-14),
                            metric)

    def test_generator_reproduces_committed_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            old, generate_corpus.ROOT = generate_corpus.ROOT, Path(tmp)
            try:
                generate_corpus.main()
            finally:
                generate_corpus.ROOT = old
            for new in Path(tmp).rglob("*.*"):
                committed = CORPUS.parent / new.relative_to(tmp)
                self.assertEqual(new.read_bytes(), committed.read_bytes())

    def test_publish_is_read_only_and_never_overwrites(self):
        tmp = Path(tempfile.mkdtemp())
        dest = tmp / "corpus-v1"
        try:
            self.assertEqual(publish_corpus.publish(CORPUS, dest),
                             ("published", []))
            self.assertEqual(dest.stat().st_mode & 0o222, 0)
            before = (dest / "manifest.json").stat().st_mtime_ns
            self.assertEqual(publish_corpus.publish(CORPUS, dest),
                             ("exists", []))
            self.assertEqual((dest / "manifest.json").stat().st_mtime_ns,
                             before)
            self.assertEqual([p.name for p in tmp.iterdir()], ["corpus-v1"])
        finally:
            if dest.exists():
                dest.chmod(0o755)
            shutil.rmtree(tmp)


if __name__ == "__main__":
    unittest.main()
