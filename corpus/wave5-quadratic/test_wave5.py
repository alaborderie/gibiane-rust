import contextlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from itertools import combinations
from pathlib import Path
from unittest import mock

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run  # noqa: E402

CASES = {c["id"]: c for c in json.loads((HERE / "manifest.json").read_text())["cases"]}
REFUSAL = (" ***** ERREUR ***** MAILLAGE dans l'operateur CHAN (ligne 8)\n"
           " CHAN : l'arete 1-2 d'un element lineaire a 2 milieux, 6 et 14 ; x\n")


def fails(case, stdout, code=0, stderr=""):
    return bool(run.judge(CASES[case], stdout, stderr, code))


class Inputs(unittest.TestCase):
    def test_hashes_and_original_cli_bytes(self):
        self.assertEqual(len(CASES), 10)
        for case in CASES.values():
            self.assertEqual(run.compare.sha256(HERE / case["path"]), case["sha256"])
        programs = run.REPO / "crates/gibiane-cli/tests/programs"
        for name in ("cu20_flexion_pure.dgibi", "te10_source_volumique.dgibi"):
            self.assertEqual((HERE / name).read_bytes(), (programs / name).read_bytes())


class References(unittest.TestCase):
    def test_counts_from_connectivity(self):
        def nodes(elements):
            corners = {p for e, _ in elements for p in e}
            edges = {frozenset((e[i], e[j])) for e, pairs in elements for i, j in pairs}
            return len(corners) + len(edges)

        tet = list(combinations(range(4), 2))
        cube = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4),
                (0, 4), (1, 5), (2, 6), (3, 7)]
        self.assertEqual(nodes([("ABCD", tet), ("ACBE", tet)]), 14)
        self.assertEqual(nodes([("ABCDEFGH", cube), ("EFGHIJLP", cube)]), 32)
        # Slit: the two quadratic tetrahedra share their corners only.
        self.assertEqual(10 + 1 + 6, 17)


class Judge(unittest.TestCase):
    MIXED = " MIXTE 14 6 TEMOIN 14 6\n"
    CUBES = " MIXTE 32 10 TEMOIN 32 10\n ERREUR 2.66454E-15 FLUX 1.00000E+00\n"

    def test_accepts_reference_output(self):
        self.assertFalse(fails("mixed", self.MIXED))
        self.assertFalse(fails("cubes", self.CUBES))

    def test_rejects_outputs_of_the_bug_before_the_fix(self):
        # Observed at bdc89dc in the local review logs.
        self.assertTrue(fails("mixed", " MIXTE 17 8 TEMOIN 14 6\n"))
        self.assertTrue(fails("cubes", " MIXTE 36 12 TEMOIN 32 10\n"
                                       " ERREUR 2.41935E-01 FLUX 6.77419E-01\n"))

    def test_rejects_bad_runs(self):
        self.assertTrue(fails("mixed", ""))
        self.assertTrue(fails("mixed", " $ MIXTE 14 6 TEMOIN 14 6\n"))
        self.assertTrue(fails("mixed", self.MIXED, code=1))
        self.assertTrue(fails("mixed", self.MIXED + " ***** ERREUR ***** X\n"))
        self.assertTrue(fails("mixed", self.MIXED, code=101))
        self.assertTrue(fails("cubes", self.CUBES.replace("1.00000E+00", "-1.00000E+00")))

    def test_negative_case(self):
        self.assertFalse(fails("rival", REFUSAL, code=1))
        self.assertTrue(fails("rival", REFUSAL, code=0))
        self.assertTrue(fails("rival", " RESULT 14 6\n"))
        self.assertTrue(fails("rival", REFUSAL + " RESULT 14 6\n", code=1))

    def test_negative_case_rejects_mutated_refusals(self):
        banner, cause = REFUSAL.splitlines(keepends=True)
        mutants = [
            REFUSAL.replace("ligne 8", "ligne 7"),
            REFUSAL.replace("ligne 8", "ligne 80"),
            REFUSAL.replace("MAILLAGE", "SYNTAXE"),
            REFUSAL.replace("CHAN (", "MANU ("),
            REFUSAL.replace("arete 1-2", "arete 1-3"),
            banner,
            banner + " CHAN : type de maillage inconnu\n",
            banner + " x\n" + cause,
            cause,
            REFUSAL + banner,
        ]
        for mutant in mutants:
            with self.subTest(mutant=mutant):
                self.assertTrue(fails("rival", mutant, code=1))

    def test_negative_case_names_the_two_mid_nodes_of_this_mesh(self):
        for pair in ("6 et 14", "14 et 6"):
            with self.subTest(pair=pair):
                self.assertFalse(fails("rival", REFUSAL.replace("6 et 14", pair), code=1))
        for pair in ("6 et 6", "14 et 14", "6 et 12", "7 et 14", "1 et 2", "0 et 14",
                     "06 et 14", "16 et 14", "6 et 140", "6 et 14.5", "6 et 14, 15",
                     "6 et 14 et 15", "6", "6 et", "6 ou 14", "-6 et 14"):
            with self.subTest(pair=pair):
                self.assertTrue(fails("rival", REFUSAL.replace("6 et 14", pair), code=1))
        self.assertTrue(fails("rival", REFUSAL.replace("arete 1-2", "arete 2-1"), code=1))

    def test_negative_case_rejects_unrelated_errors(self):
        banner = REFUSAL.splitlines(keepends=True)[0]
        for cause in (" CHAN : le milieu 6 de l'arete 1-2 est aussi un sommet de "
                      "l'element lineaire\n",
                      " ELIM : les noeuds 6 et 14 sont confondus\n"):
            with self.subTest(cause=cause):
                self.assertTrue(fails("rival", banner + cause, code=1))

    def test_fortran_exponents(self):
        for mark in "eEdD":
            with self.subTest(mark=mark):
                self.assertFalse(fails("cubes", self.CUBES.replace(
                    "1.00000E+00", f"1.0{mark}+00")))
                self.assertTrue(fails("cubes", self.CUBES.replace(
                    "1.00000E+00", f"1.0{mark}+01")))

    def test_unvalidated_is_not_a_pass(self):
        record = lambda o: {"oracle": {"verdict": o}, "engine": {"verdict": "PASS"}}
        self.assertEqual(run.overall([record("UNVALIDATED")]), "BLOCKED")

    def test_a_failure_wins_over_blocked(self):
        record = lambda o, e: {"oracle": {"verdict": o}, "engine": {"verdict": e}}
        self.assertEqual(run.overall([record("BLOCKED", "PASS")]), "BLOCKED")
        self.assertEqual(run.overall([record("BLOCKED", "FAIL")]), "FAIL")


class SimulatedOracle(unittest.TestCase):
    """Fake runner output. Tests the judge only, never Cast3M compatibility."""

    def verdict(self, case, stdout, status="cast3m_error", code=0, sha=None):
        def runner(*argv):
            out = Path(argv[2])
            out.mkdir()
            (out / "stdout.log").write_text(stdout)
            (out / "stderr.log").write_text("")
            (out / "result.json").write_text(json.dumps({
                "status": status, "exit_code": code, "oracle_verified": True,
                "input_sha256": sha or CASES[case]["sha256"],
                "stdout_log": str(out / "stdout.log"),
                "stderr_log": str(out / "stderr.log")}))
            return subprocess.CompletedProcess(argv, 0, "", "")

        with tempfile.TemporaryDirectory() as work, mock.patch.object(run, "sh", runner):
            path = HERE / CASES[case]["path"]
            return run.oracle(CASES[case], path, Path(work))["verdict"]

    def test_no_error_validates_the_refusal(self):
        for listing in (" ***** ERREUR ***** SYNTAXE (ligne 2)\n",
                        " ***** ERREUR ***** 5\n", REFUSAL):
            with self.subTest(listing=listing):
                self.assertEqual(self.verdict("rival", listing), "UNVALIDATED")

    def test_refusal_failures(self):
        self.assertEqual(self.verdict("rival", " RESULT 14 6\n", "ok"), "FAIL")
        self.assertEqual(self.verdict("rival", "", "ok"), "FAIL")
        self.assertEqual(self.verdict("rival", "", "crash", code=139), "FAIL")
        self.assertEqual(self.verdict("rival", REFUSAL, code=None), "FAIL")
        self.assertEqual(self.verdict("rival", REFUSAL + " RESULT 14 6\n"), "FAIL")
        self.assertEqual(self.verdict("rival", REFUSAL, sha="0"), "FAIL")

    def test_accepted_case(self):
        self.assertEqual(self.verdict("mixed", Judge.MIXED, "ok"), "PASS")
        self.assertEqual(self.verdict("mixed", Judge.MIXED), "FAIL")


class CurrentRevision(unittest.TestCase):
    """--current on a throwaway repository whose stand-in engine only prints a mark.

    The oracle runner is the real script with no Cast3M installed: BLOCKED.
    """

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name).resolve()
        self.repo = self.tmp / "repo"
        for name in (*run.JUDGE_FILES, "rust-toolchain.toml"):
            self.put(name, (run.REPO / name).read_bytes(), (run.REPO / name).stat().st_mode)
        shutil.copytree(HERE, self.repo / run.CORPUS, dirs_exist_ok=True,
                        ignore=shutil.ignore_patterns("evidence", "__pycache__", "run.py"))
        self.put(".gitignore", b"/target\n__pycache__/\n")
        self.put("Cargo.toml", b'[workspace]\nresolver = "3"\nmembers = ["crates/*"]\n')
        self.put("Cargo.lock", b'version = 4\n\n[[package]]\nname = "gibiane-cli"\n'
                               b'version = "0.1.0"\n')
        self.put("crates/gibiane-cli/Cargo.toml",
                 b'[package]\nname = "gibiane-cli"\nversion = "0.1.0"\nedition = "2024"\n'
                 b'[[bin]]\nname = "gibiane"\npath = "main.rs"\n')
        self.source("A")
        self.git("init", "-q")
        self.commit()
        patches = (mock.patch.object(run, "REPO", self.repo),
                   mock.patch.dict(os.environ, {"GIBIANE_BENCH_ROOT": str(self.tmp / "bench")}))
        for patch in patches:
            patch.start()
            self.addCleanup(patch.stop)

    def put(self, name, data, mode=0o644):
        path = self.repo / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        path.chmod(mode & 0o777)

    def source(self, mark):
        self.put("crates/gibiane-cli/main.rs",
                 f'fn main() {{ println!("SOURCE-{mark}"); }}\n'.encode())

    def git(self, *argv):
        return subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@invalid",
                               "-c", "commit.gpgsign=false", *argv], cwd=self.repo,
                              check=True, capture_output=True, text=True).stdout.strip()

    def commit(self):
        self.git("add", "-A")
        self.git("commit", "-qm", "x")
        return self.git("rev-parse", "HEAD")

    def current(self, *argv):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = run.main(["--current", *argv])
        return code, err.getvalue()

    def results(self, name):
        return json.loads((self.tmp / name / "results.json").read_text())

    def refused(self, message, *argv):
        code, err = self.current(*(argv or (str(self.tmp / "no"),)))
        self.assertEqual(code, 1, err)
        self.assertIn(message, err)
        self.assertFalse((self.tmp / "no").exists())

    def test_records_the_commit_and_never_reuses_a_binary(self):
        planted = self.repo / "target/wave5-quadratic/build/release/gibiane"
        self.put(str(planted.relative_to(self.repo)), b"#!/bin/sh\necho FOREIGN\n", 0o755)
        for name, mark in (("first", "A"), ("second", "B")):
            self.source(mark)
            if self.git("status", "--porcelain"):
                self.commit()
            code, err = self.current(str(self.tmp / name))
            self.assertEqual(code, 1, err)  # the stand-in engine fails every case
            report = self.results(name)
            versions = report["versions"]
            head = self.git("rev-parse", "HEAD")
            self.assertEqual((versions["engine_base"], versions["harness_commit"], len(head)),
                             (head, head, 40))
            self.assertEqual(versions["source_objects"]["crates"],
                             self.git("rev-parse", "HEAD:crates"))
            self.assertEqual({r["engine"]["stdout"] for r in report["records"]},
                             {f"SOURCE-{mark}\n"})
            self.assertEqual(report["counts"]["oracle"]["BLOCKED"], 10)
        self.assertNotEqual(self.results("first")["versions"]["binary_sha256"],
                            self.results("second")["versions"]["binary_sha256"])

    def test_takes_the_binary_of_an_explicit_cargo_target(self):
        host = next(line.split()[1] for line in subprocess.run(
            ["rustc", "-vV"], check=True, capture_output=True, text=True).stdout.splitlines()
            if line.startswith("host:"))
        self.put("../cargo-home/config.toml", f'[build]\ntarget = "{host}"\n'.encode())
        with mock.patch.dict(os.environ, {"CARGO_HOME": str(self.tmp / "cargo-home")}):
            code, err = self.current(str(self.tmp / "out"))
        self.assertEqual(code, 1, err)  # the stand-in engine fails every case
        report = self.results("out")
        self.assertEqual({r["engine"]["stdout"] for r in report["records"]}, {"SOURCE-A\n"})
        self.assertEqual(report["versions"]["source_objects"]["crates"],
                         self.git("rev-parse", "HEAD:crates"))

    def test_rejects_dangling_links_without_writing_their_destination(self):
        (self.tmp / "dir").mkdir()
        (self.tmp / "dangling").symlink_to(self.tmp / "destination")
        (self.tmp / "relative").symlink_to("destination")
        (self.tmp / "linked").symlink_to(self.tmp / "dir")
        for name in ("dangling", "dangling/", "relative", "dangling/below", "dangling/../no",
                     "linked"):
            with self.subTest(name=name):
                self.refused("cannot create a new evidence directory", f"{self.tmp}/{name}")
                self.assertFalse((self.tmp / "destination").exists())
        self.assertEqual(list((self.tmp / "dir").iterdir()), [])

    def test_builds_the_commit_even_if_git_hides_an_edit(self):
        self.git("update-index", "--assume-unchanged", "crates/gibiane-cli/main.rs")
        self.source("HIDDEN")
        self.current(str(self.tmp / "out"))
        self.assertEqual(self.results("out")["records"][0]["engine"]["stdout"], "SOURCE-A\n")

    def test_rejects_a_modified_tree(self):
        self.source("DIRTY")
        self.refused("not clean")
        self.git("add", "-A")
        self.refused("not clean")
        self.commit()
        self.put("untracked.txt", b"x")
        self.refused("not clean")

    def test_rejects_a_hidden_judge_edit(self):
        self.git("update-index", "--assume-unchanged", "harness/compare.py")
        with (self.repo / "harness/compare.py").open("a") as handle:
            handle.write("# loosened\n")
        self.refused("harness/compare.py differs")

    def test_rejects_output_collisions(self):
        (self.tmp / "dir").mkdir()
        (self.tmp / "file").write_text("kept")
        for name in ("dir", "file", "file/below"):
            with self.subTest(name=name):
                self.refused("cannot create a new evidence directory", str(self.tmp / name))
        self.assertEqual((self.tmp / "file").read_text(), "kept")
        self.assertEqual(list((self.tmp / "dir").iterdir()), [])
        self.refused("under report/", "report/evidence/new")
        self.refused("usage", str(self.tmp / "no"), "extra")
        self.refused("usage", "--force")

    def test_errors_leave_no_record(self):
        self.put("crates/gibiane-cli/main.rs", b"fn main() { broken }\n")
        self.commit()
        self.refused("cargo build failed")
        self.source("A")
        self.put(f"{run.CORPUS}/mixed.dgibi", b"* other\n")
        self.commit()
        self.refused("input differs from manifest")

    def test_rejects_a_tree_modified_during_the_run(self):
        real = run.engine

        def engine(*argv):
            self.put("late.txt", b"x")
            return real(*argv)

        with mock.patch.object(run, "engine", engine):
            self.refused("not clean")


class Reservation(unittest.TestCase):
    """Evidence paths in an empty temporary tree; no git, compiler or engine."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name).resolve()
        self.repo = self.tmp / "repo"
        (self.repo / "report/evidence").mkdir(parents=True)
        (self.tmp / "outside").mkdir()
        patch = mock.patch.object(run, "REPO", self.repo)
        patch.start()
        self.addCleanup(patch.stop)

    def link(self, name, to):
        path = self.repo / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.symlink_to(to)

    def tree(self):
        return sorted((str(p.relative_to(self.tmp)), p.is_symlink())
                      for p in self.tmp.rglob("*"))

    def refused(self, message, arg):
        before = self.tree()
        with self.assertRaisesRegex(run.Refused, message):
            run.reserve(arg)
        self.assertEqual(self.tree(), before)

    def test_default_output_never_follows_a_link_into_report(self):
        for name, to in (("target", "report"), ("target/wave5-quadratic", "../report/evidence")):
            with self.subTest(name=name):
                self.link(name, to)
                self.refused("under report/", None)
                (self.repo / name).unlink()

    def test_default_output_rejects_a_dangling_link_or_a_file(self):
        for name in ("target", "target/wave5-quadratic"):
            with self.subTest(name=name):
                self.link(name, self.tmp / "destination")
                self.refused("cannot create", None)
                (self.repo / name).unlink()
        (self.repo / "target/wave5-quadratic").write_text("kept")
        self.refused("cannot create", None)

    def test_explicit_output_is_checked_component_by_component(self):
        self.link("dangling", self.tmp / "destination")
        self.link("indirect", "dangling")
        self.link("loop", "loop")
        self.link("into", "report/evidence")
        (self.repo / "file").write_text("kept")
        for arg in ("missing/../dangling", "missing/../dangling/new", "missing/../new",
                    "dangling", "dangling/new", "dangling/../new", "indirect/new",
                    "loop/new", "file/new", "file/../new"):
            with self.subTest(arg=arg):
                self.refused("cannot create", arg)
        # `into/..` is report/, as the kernel reads it, not the repository root.
        for arg in ("report/new", "into/new", "into/../new", "new/below/../../report/x"):
            with self.subTest(arg=arg):
                self.refused("under report/|cannot create", arg)

    def test_follows_live_links_and_parent_steps(self):
        self.link("out", self.tmp / "outside")
        (self.repo / "dir").mkdir()
        self.assertEqual(run.reserve("out/new/below"), self.tmp / "outside/new/below")
        self.assertEqual(run.reserve("dir/../plain"), self.repo / "plain")
        self.assertEqual(run.reserve("out/../sibling"), self.tmp / "sibling")
        self.link("target", self.tmp / "outside")
        self.assertEqual(run.reserve(None).parent, self.tmp / "outside/wave5-quadratic")
        self.assertEqual(list((self.repo / "report").rglob("*")), [self.repo / "report/evidence"])


class CargoIsolation(unittest.TestCase):
    """The environment handed to a simulated cargo; nothing is compiled."""

    def test_private_directories_override_shared_settings(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        work = Path(tmp.name).resolve()
        snapshot, target = work / "src", work / "target"
        crate = snapshot / "crates/gibiane-cli"
        seen = []

        def cargo(argv, **kw):
            seen.append((argv, kw["env"]))
            if argv[1] != "build":
                return subprocess.CompletedProcess(argv, 0, "simulated\n", "")
            binary = target / "release/gibiane"
            binary.parent.mkdir(parents=True)
            binary.write_bytes(b"x")
            message = {"reason": "compiler-artifact", "executable": str(binary),
                       "manifest_path": str(crate / "Cargo.toml"),
                       "target": {"name": "gibiane", "kind": ["bin"],
                                  "src_path": str(crate / "main.rs")}}
            return subprocess.CompletedProcess(argv, 0, json.dumps(message) + "\n", "")

        shared = {"CARGO_HOME": "/h/cargo", "RUSTUP_HOME": "/h/rustup", "PATH": "/bin",
                  "CARGO_TARGET_DIR": "/shared", "CARGO_BUILD_BUILD_DIR": "/shared",
                  "CARGO_BUILD_TARGET_DIR": "/shared", "RUSTFLAGS": "-x", "RUSTC_WRAPPER": "w"}
        with mock.patch.dict(os.environ, shared, clear=True), \
                mock.patch.object(run.subprocess, "run", cargo):
            binary, _ = run.build_current(snapshot, target)
        self.assertEqual(binary, str(target / "release/gibiane"))
        self.assertEqual(len(seen), 3)
        for _, env in seen:
            self.assertEqual(env, {"CARGO_HOME": "/h/cargo", "RUSTUP_HOME": "/h/rustup",
                                   "PATH": "/bin", "CARGO_INCREMENTAL": "0",
                                   "CARGO_TARGET_DIR": str(target),
                                   "CARGO_BUILD_BUILD_DIR": str(target)})


class CargoArtifact(unittest.TestCase):
    """The choice among Cargo's messages; no compiler runs here."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name).resolve()
        self.src, self.target = self.tmp / "src", self.tmp / "target"
        self.binary = self.put("target/release/gibiane")

    def put(self, name):
        path = self.tmp / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"x")
        return path

    def message(self, executable=None, name="gibiane", kind="bin", root=None, src=None):
        crate = (root or self.src) / "crates/gibiane-cli"
        return json.dumps({"reason": "compiler-artifact",
                           "manifest_path": str(crate / "Cargo.toml"),
                           "target": {"name": name, "kind": [kind],
                                      "src_path": str(src or crate / "src/main.rs")},
                           "executable": str(executable or self.binary)})

    def pick(self, *lines):
        return run.built_binary("\n".join(lines), self.src, self.target)

    def test_picks_the_one_executable_among_other_messages(self):
        noise = ('{"reason":"build-finished","success":true}', "not json",
                 self.message(name="gibiane_core", kind="lib"))
        self.assertEqual(self.pick(*noise, self.message()), self.binary)
        crossed = self.put("target/x86_64-unknown-linux-gnu/release/gibiane")
        self.assertEqual(self.pick(self.message(crossed)), crossed)

    def test_rejects_absent_or_ambiguous(self):
        other = self.put("target/other/release/gibiane")
        for lines in ((), (self.message(name="other"),),
                      (self.message(), self.message(other)),
                      (self.message(), self.message())):
            with self.subTest(lines=lines), self.assertRaisesRegex(run.Refused, "wanted one"):
                self.pick(*lines)

    def test_rejects_an_unexpected_executable(self):
        outside = self.put("elsewhere/release/gibiane")
        linked = self.target / "linked/release/gibiane"
        linked.parent.mkdir(parents=True)
        linked.symlink_to(outside)
        for path in (outside, linked, self.target / "missing/release/gibiane",
                     self.put("target/debug/gibiane"), self.put("target/release/other"),
                     self.put("target/a/b/release/gibiane"),
                     self.target / "release/../../elsewhere/release/gibiane"):
            with self.subTest(path=path), self.assertRaisesRegex(run.Refused, "unexpected"):
                self.pick(self.message(path))

    def test_rejects_other_sources(self):
        for message in (self.message(root=self.tmp / "other"),
                        self.message(src=self.tmp / "other/main.rs")):
            with self.subTest(message=message), self.assertRaisesRegex(run.Refused, "sources"):
                self.pick(message)


if __name__ == "__main__":
    unittest.main()
