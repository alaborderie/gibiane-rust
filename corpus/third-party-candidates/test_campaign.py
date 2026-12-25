#!/usr/bin/env python3
"""Refusals, mutations and confinement of campaign.py. Builds no engine.

Refusals run on a throwaway clone holding a committed copy of this checkout.
The oracle is tested with verify.py, in tests/third_party_candidates."""
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import campaign  # noqa: E402

verify = campaign.load(REPO / "tests/third_party_candidates/verify.py")
CORPUS = campaign.CORPUS


class Refusals(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.repo = self.tmp / "repo"
        subprocess.run(["git", "clone", "-q", "--shared", str(REPO), str(self.repo)], check=True)
        for name in (f"{CORPUS}/campaign.py", f"{CORPUS}/test_campaign.py",
                     "tests/third_party_candidates/verify.py"):
            shutil.copy(REPO / name, self.repo / name)
        self.commit()

    def commit(self):
        for args in (["add", "-A"], ["-c", "user.name=t", "-c", "user.email=t@example.invalid",
                                     "commit", "-qm", "mutation", "--allow-empty"]):
            subprocess.run(["git", "-C", str(self.repo), *args], check=True)

    def append(self, name, data=b"\n"):
        with open(self.repo / name, "ab") as handle:
            handle.write(data)

    def refused(self, message, out=None, script=None):
        out = out or self.tmp / "out"
        existed = out.exists()
        done = subprocess.run(
            [sys.executable, "-I", str(script or self.repo / CORPUS / "campaign.py"), "--out", str(out)],
            capture_output=True, text=True)
        self.assertEqual(done.returncode, 2, done.stderr)
        self.assertIn(message, done.stderr)
        self.assertEqual(out.exists(), existed)

    def test_uncommitted_engine_change(self):
        self.append("crates/gibiane-cli/src/main.rs")
        self.refused("differs from HEAD")

    def test_untracked_file(self):
        (self.repo / "stray.rs").write_text("")
        self.refused("differs from HEAD")

    def test_change_hidden_from_git_status(self):
        name = f"{CORPUS}/campaign.py"
        subprocess.run(["git", "-C", str(self.repo), "update-index", "--assume-unchanged", name], check=True)
        self.append(name)
        self.refused("not the one committed")

    def test_committed_input_mutation(self):
        self.append(f"{CORPUS}/fz-cast3m/poutre.dgibi")
        self.commit()
        self.refused("SHA256 mismatch")

    def test_committed_license_mutation(self):
        self.append(f"{CORPUS}/kd-railway/LICENSE")
        self.commit()
        self.refused("SHA256 mismatch")

    def test_committed_manifest_mutation(self):
        path = self.repo / CORPUS / "manifest.json"
        path.write_text(path.read_text().replace("c4038746236f", "0000000000ff"))
        self.commit()
        self.refused("differs from the pin")

    def test_existing_output(self):
        out = self.tmp / "out"
        out.mkdir()
        self.refused("never overwrites", out)

    def test_historical_evidence(self):
        before = (self.repo / CORPUS / "evidence/results.json").read_bytes()
        self.refused("historical evidence", self.repo / CORPUS / "evidence")
        self.refused("historical evidence", self.repo / CORPUS / "evidence/new")
        self.assertEqual((self.repo / CORPUS / "evidence/results.json").read_bytes(), before)

    def test_unknown_commit(self):
        done = subprocess.run(
            [sys.executable, "-I", str(self.repo / CORPUS / "campaign.py"), "--commit", "nosuchrev",
             "--out", str(self.tmp / "out")], capture_output=True, text=True)
        self.assertEqual(done.returncode, 2, done.stderr)
        self.assertFalse((self.tmp / "out").exists())

    def test_no_binary_can_be_supplied(self):
        done = subprocess.run([sys.executable, "-I", str(HERE / "campaign.py"), "--binary", "/bin/true"],
                              capture_output=True, text=True)
        self.assertEqual(done.returncode, 2)
        self.assertIn("unrecognized arguments", done.stderr)


def good_run():
    scalars = dict(campaign.FUNZ_INPUTS, DEP_P2=verify.EXPECTED)
    summary = {"status": "ok", "finished": True, "warnings": [], "scalars": scalars}
    return {"exit_code": 0, "files_created": [], "stdout": f"dep_P2= -5.14286E-02\n{json.dumps(summary)}\n"}


class Invariants(unittest.TestCase):
    def failing(self, edit, oracle_result={"status": "BLOCKED"}):
        run = good_run()
        edit(run)
        return {name for name, ok in campaign.invariants(verify, run, oracle_result).items() if not ok}

    def replace(self, old, new):
        def edit(run):
            self.assertIn(old, run["stdout"])
            run["stdout"] = run["stdout"].replace(old, new)
        return edit

    def test_intact(self):
        self.assertEqual(self.failing(lambda run: None), set())

    def test_printed_value_off_by_more_than_tolerance(self):
        self.assertEqual(self.failing(self.replace("-5.14286E-02", "-5.14300E-02")),
                         {"printed_matches_analytical"})

    def test_wrong_sign(self):
        self.assertEqual(
            self.failing(self.replace(f'"DEP_P2": {verify.EXPECTED}', f'"DEP_P2": {-verify.EXPECTED}')),
            {"deflects_with_the_load", "full_precision_matches_analytical"})

    def test_changed_input(self):
        self.assertEqual(self.failing(self.replace('"LONG": 0.3', '"LONG": 0.31')), {"inputs_as_written"})

    def test_unfinished_run_and_warning(self):
        self.assertEqual(self.failing(self.replace('"finished": true', '"finished": false')),
                         {"summary_ok_and_finished"})
        self.assertEqual(self.failing(self.replace('"warnings": []', '"warnings": ["w"]')), {"no_warning"})

    def test_no_output(self):
        self.assertIn("printed_matches_analytical", self.failing(lambda run: run.update(stdout="")))

    def test_disagreement_with_an_oracle(self):
        self.assertEqual(self.failing(lambda run: None, {"status": "ok", "numeric": {"value": -0.06}}),
                         {"matches_oracle"})


if __name__ == "__main__":
    unittest.main()
