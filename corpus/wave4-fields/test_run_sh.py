"""Exit status of the whole of run.sh.

The real run.sh, check_fields.py and manifest run in a throwaway checkout. The
oracle runner, cargo and harness/compare.py are stubs driven by environment
variables, so each outcome can be forced.
"""
import json
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent

ORACLE = """#!/usr/bin/env bash
mkdir -p "$2"
rc=${STUB_ORACLE:-0}
[ "$rc" = 0 ] && status=ok verified=true || status=blocked verified=false
echo "{\\"status\\":\\"$status\\",\\"oracle_verified\\":$verified}" > "$2/result.json"
exit "$rc"
"""

COMPARE = """import json, os, sys
from pathlib import Path
args = sys.argv[1:]
cases = json.loads(Path(args[args.index("--manifest") + 1]).read_text())["cases"]
truth = json.loads(Path("truth.json").read_text())
run_dir = Path(args[args.index("--evidence-dir") + 1]) / "run"
rc = int(os.environ.get("STUB_HARNESS", "0"))
for case in cases:
    (run_dir / case["id"]).mkdir(parents=True)
    ok = {"ok": True, "metrics": truth[case["id"]]}
    oracle = ok if os.environ.get("STUB_ORACLE", "0") == "0" else {
        "ok": False, "reason": "no oracle"}
    engine = ok if not os.environ.get("STUB_ENGINE_DOWN") else {
        "ok": False, "reason": "crash"}
    (run_dir / case["id"] / "result.json").write_text(json.dumps(
        {"input_sha256": case["sha256"],
         "runs": {"engine": engine, "oracle": oracle}}))
if os.environ.get("STUB_TOUCH_INPUT"):
    with open("corpus/wave4-fields/w4_bar_base.dgibi", "a") as handle:
        handle.write("* touched\\n")
sys.exit(rc)
"""


class RunScript(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.corpus = self.root / "corpus" / "wave4-fields"
        self.corpus.mkdir(parents=True)
        for path in [*HERE.glob("*.dgibi"), HERE / "manifest.json",
                     HERE / "check_fields.py", HERE / "run.sh"]:
            shutil.copy(path, self.corpus / path.name)
        self.manifest = json.loads((HERE / "manifest.json").read_text())
        (self.root / "truth.json").write_text(json.dumps(
            {c["id"]: {m: r["value"] for m, r in
                       {**c["references"], **c["field_references"]}.items()}
             for c in self.manifest["cases"]}))
        self.stub("scripts/run_cast3m_oracle.sh", ORACLE)
        self.stub("harness/compare.py", COMPARE)
        self.stub("bin/cargo", '#!/bin/sh\nexit "${STUB_CARGO:-0}"\n')

    def stub(self, name, text):
        path = self.root / name
        path.parent.mkdir(exist_ok=True)
        path.write_text(text)
        path.chmod(0o755)

    def falsify_a_field(self):
        self.manifest["cases"][0]["field_references"]["u_mid"]["value"] *= 2
        (self.corpus / "manifest.json").write_text(json.dumps(self.manifest))

    def run_sh(self, *args, **stubs):
        env = dict(os.environ, **stubs)
        env["PATH"] = f"{self.root / 'bin'}{os.pathsep}{env['PATH']}"
        done = subprocess.run(
            ["bash", str(self.corpus / "run.sh"), *args], env=env,
            capture_output=True, text=True, timeout=120)
        return done.returncode, done.stdout + done.stderr

    def assertRun(self, code, *lines, **stubs):
        got, out = self.run_sh(**stubs)
        self.assertEqual(got, code, out)
        for line in lines:
            self.assertIn(line, out)

    def test_everything_passes(self):
        self.assertRun(0, "result=PASS", "inputs unchanged")

    def test_missing_oracle_is_blocked(self):
        self.assertRun(2, "result=BLOCKED", "PASS side=engine",
                       STUB_ORACLE="77", STUB_HARNESS="2")

    def test_false_field_fails(self):
        self.falsify_a_field()
        self.assertRun(1, "FAIL engine fields exit 1", "result=FAIL")

    def test_failure_wins_over_blocked(self):
        self.falsify_a_field()
        self.assertRun(1, "FAIL engine fields exit 1", "inputs unchanged",
                       STUB_ORACLE="77", STUB_HARNESS="2")

    def test_oracle_runner_error_fails_and_checks_go_on(self):
        self.assertRun(1, "FAIL oracle runner w4_bar_base exit 3",
                       "PASS side=engine", STUB_ORACLE="3")

    def test_harness_failure_fails_and_fields_are_still_judged(self):
        self.assertRun(1, "FAIL harness exit 1", "PASS side=engine",
                       STUB_HARNESS="1")

    def test_engine_that_did_not_run_is_not_blocked(self):
        self.assertRun(1, "FAIL engine fields exit 2",
                       STUB_ENGINE_DOWN="1", STUB_ORACLE="77",
                       STUB_HARNESS="2")

    def test_build_failure_fails_and_inputs_are_still_checked(self):
        self.assertRun(1, "FAIL cargo build", "inputs unchanged",
                       STUB_CARGO="101", STUB_ORACLE="77")

    def test_changed_input_fails(self):
        self.assertRun(1, "FAIL inputs changed", STUB_TOUCH_INPUT="1")

    def test_existing_evidence_is_never_overwritten(self):
        kept = self.root / "kept"
        kept.mkdir()
        (kept / "trace.log").write_text("first run\n")
        code, out = self.run_sh("kept")
        self.assertEqual(code, 1, out)
        self.assertEqual((kept / "trace.log").read_text(), "first run\n")
        self.assertEqual([p.name for p in kept.iterdir()], ["trace.log"])


if __name__ == "__main__":
    unittest.main()
