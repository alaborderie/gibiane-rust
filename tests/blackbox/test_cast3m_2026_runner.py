"""Runner tests on a synthetic suite written here. No Cast3M file is used."""

import contextlib
import hashlib
import importlib.util
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("runner", ROOT / "scripts" / "run_cast3m_2026_blackbox.py")
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)

NAMES = frozenset({"RESO", "VENV", "TRAC", "FACE", "PASAPAS", "ERRE"})
TEMPLATES, WORDS = runner.engine_templates()
VOCAB = runner.Vocabulary(NAMES, TEMPLATES, WORDS, frozenset({"data.med"}))
SECRET = "zz_private_variable"


def error(kind, message, operator=None):
    return {"kind": kind, "message": message, "operator": operator, "line": 3}


def report(err=None, warnings=()):
    body = {"status": "error" if err else "ok", "error": err, "finished": not err,
            "warnings": list(warnings)}
    return " $ echoed source\n" + json.dumps(body) + "\n"


class Classify(unittest.TestCase):
    def check(self, err, expected):
        got = runner.classify(err, VOCAB)
        self.assertEqual(got, expected)
        self.assertNotIn(SECRET, " ".join(got))

    def test_catalogued_operator_is_named(self):
        self.check(error("OPERATEUR INCONNU", "ni operateur ni procedure de ce nom : VENV (nom non defini)"),
                   ("missing_operator", "VENV"))

    def test_declared_missing_operator_is_cut_to_its_catalogue_name(self):
        self.check(error("NON DISPONIBLE", "operateur Cast3M non disponible dans ce moteur", "FACETTE"),
                   ("missing_operator", "FACE"))

    def test_uncatalogued_word_is_withheld(self):
        self.check(error("OPERATEUR INCONNU", f"ni operateur ni procedure de ce nom : {SECRET} (nom non defini)"),
                   ("undefined_word", "<not in the Cast3M catalogue>"))

    def test_erre_keeps_only_a_number(self):
        self.check(error("UTILISATEUR", "erreur numero 5", "ERRE"), ("erre_raised", "ERRE 5"))
        self.check(error("UTILISATEUR", f"{SECRET} a echoue", "ERRE"), ("erre_raised", "ERRE <message>"))

    def test_keyword_is_cut_to_four_letters_and_procedure_name_hidden(self):
        self.check(error("NON DISPONIBLE", "MANU CHML", "MANU"), ("missing_keyword_or_option", "MANU: MANU CHML"))
        category, detail = runner.classify(error("NON DISPONIBLE", f"option {SECRET}", SECRET), VOCAB)
        self.assertEqual(category, "missing_keyword_or_option")
        self.assertEqual(detail, "<script procedure>: option ZZ_P")

    def test_unexpected_character_is_kept(self):
        self.check(error("SYNTAXE", "caractere inattendu : $"), ("parse_syntax", "caractere inattendu : $"))

    def test_unknown_message_is_never_copied(self):
        category, detail = runner.classify(error("VALEUR", f"{SECRET} inedit", "RESO"), VOCAB)
        self.assertNotIn(SECRET, detail)
        self.assertEqual(category, "operator_gap_value")

    def test_missing_file_names_only_known_auxiliaries(self):
        self.check(error("VALEUR", "fichier /x/data.med : absent", "LIRE"), ("missing_file", "data.med"))
        self.check(error("VALEUR", f"fichier {SECRET} : absent", "LIRE"), ("missing_file", "<auxiliary file>"))


class Redaction(unittest.TestCase):
    """No quoted statement, or any run of several tokens, reaches the evidence."""

    MESSAGE = "on attend un operande de type POINT ou ligne, on a : MOT '{}'"

    def detail(self, message, operator="DROI"):
        return runner.classify(error("OPERANDE", message, operator), VOCAB)[1]

    def test_quoted_statement_from_the_review_is_redacted(self):
        # The engine's message for: DROI 'FIN ; FIN ; FIN ;' ;
        detail = self.detail(self.MESSAGE.format("FIN ; FIN ; FIN ;"))
        self.assertTrue(detail.endswith("on a : <STR>"), detail)
        self.assertNotIn("FIN", detail)

    def test_other_multi_token_quotes_are_redacted(self):
        for text in ("FIN ;", "FIN FIN", "DROI ou FIN", "FIN;", ";", "FIN : FIN",
                     "FIN', on a : 'FIN", "FIN ; l'' FIN", " FIN", "FIN\nFIN"):
            for message in (self.MESSAGE.format(text), f"caractere inattendu : '{text}'",
                            f"symbole '{text}' (nom non defini)"):
                detail = self.detail(message)
                self.assertNotIn("FIN", detail, message)
        for text in ("FIN ; FIN ; FIN ;", "DROI ou FIN", "FIN FIN"):
            self.assertIn(VOCAB.capture(f"MOT '{text}'"), ("<STR>",))
            self.assertIn(VOCAB.capture(text), ("<TOKEN>",))

    def test_placeholder_quoted_by_the_template_is_a_quoted_capture(self):
        vocab = runner.Vocabulary(NAMES, [(runner.re.compile("mot '(.*?)' refuse"), "mot '{}' refuse")], WORDS)
        self.assertEqual(vocab.template("mot 'FIN ; FIN' refuse"), "mot '<STR>' refuse")
        self.assertEqual(vocab.template(f"mot '{SECRET}' refuse"), "mot '<STR>' refuse")
        self.assertEqual(vocab.template("mot 'RESO' refuse"), "mot 'RESO' refuse")

    def test_one_approved_token_is_kept_and_an_unknown_quoted_one_is_not(self):
        self.assertEqual(VOCAB.capture("MOT 'RESO'"), "RESO")
        self.assertEqual(VOCAB.capture(f"MOT '{SECRET}'"), "<STR>")

    def test_operator_field_cannot_carry_text(self):
        for name in ("FIN ; FIN", "; ;", ";;"):
            self.assertEqual(VOCAB.operator(name), "<script procedure>")


class Destination(unittest.TestCase):
    def test_out_inside_archive_or_benchmark_is_refused_before_any_write(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            archive = base / "archive"
            (archive / "sub").mkdir(parents=True)
            (archive / "SHA256SUMS").write_text("original\n")
            (base / "elsewhere").mkdir()
            (base / "link").symlink_to(archive / "sub")
            before = sorted(base.rglob("*"))
            for out in (archive, archive / "new", base / "elsewhere" / ".." / "archive",
                        base / "link", base / "link" / "new",
                        runner.BENCHMARK, runner.BENCHMARK / "must_not_exist"):
                with self.subTest(out=out), contextlib.redirect_stderr(io.StringIO()) as stderr:
                    with self.assertRaises(SystemExit) as stop:
                        runner.main(["--archive", str(archive), "--out", str(out)])
                    self.assertEqual(stop.exception.code, 2)
                    self.assertIn("read-only", stderr.getvalue())
            self.assertEqual(sorted(base.rglob("*")), before)
            self.assertEqual((archive / "SHA256SUMS").read_text(), "original\n")
            self.assertEqual(runner.check_destination(base / "elsewhere", archive),
                             (base / "elsewhere").resolve())


class OutputFiles(unittest.TestCase):
    def test_symlinked_output_files_are_refused_before_any_write(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            archive = base / "archive"
            archive.mkdir()
            for name in runner.OUTPUT_FILES:
                (archive / name).write_bytes(f"original {name}\n".encode())
            originals = {p.name: p.read_bytes() for p in archive.iterdir()}
            for name in ("summary.json", "SHA256SUMS", "taxonomy.json"):
                out = base / f"out-{name}"
                out.mkdir()
                (out / name).symlink_to(archive / name)
                with self.subTest(name=name), contextlib.redirect_stderr(io.StringIO()) as stderr:
                    with self.assertRaises(SystemExit) as stop:
                        runner.main(["--archive", str(archive), "--out", str(out)])
                    self.assertEqual(stop.exception.code, 2)
                    self.assertIn("symlink", stderr.getvalue())
                self.assertEqual(sorted(p.name for p in out.iterdir()), [name])
                self.assertTrue((out / name).is_symlink())
                for target, data in originals.items():
                    self.assertEqual((archive / target).read_bytes(), data)

    def test_symlink_outside_the_archive_is_refused(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            archive = base / "archive"
            archive.mkdir()
            victim = base / "victim.txt"
            victim.write_text("untouched\n")
            out = base / "out"
            out.mkdir()
            (out / "PROVENANCE.md").symlink_to(victim)
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as stop:
                runner.main(["--archive", str(archive), "--out", str(out)])
            self.assertEqual(stop.exception.code, 2)
            self.assertEqual(victim.read_text(), "untouched\n")
            self.assertEqual([p.name for p in out.iterdir()], ["PROVENANCE.md"])

    def test_directory_output_path_is_refused_before_any_write(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            archive = base / "archive"
            archive.mkdir()
            out = base / "out"
            (out / "summary.json").mkdir(parents=True)
            with contextlib.redirect_stderr(io.StringIO()) as stderr:
                with self.assertRaises(SystemExit) as stop:
                    runner.main(["--archive", str(archive), "--out", str(out)])
                self.assertEqual(stop.exception.code, 2)
                self.assertIn("directory", stderr.getvalue())
            self.assertEqual([p.name for p in out.iterdir()], ["summary.json"])


class BinaryDestination(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.base = Path(directory.name)
        self.archive = self.base / "archive"
        self.archive.mkdir()
        self.baseline = self.base / "baseline"
        self.baseline.mkdir()
        self.marker = self.baseline / "summary.json"
        self.marker.write_bytes(b"original\n")
        patcher = mock.patch.object(runner, "EVIDENCE", self.baseline)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.binary = self.base / "gibiane"
        self.binary.write_text("#!/bin/sh\nexit 0\n", encoding="ascii")
        self.binary.chmod(0o755)

    def entries(self):
        return sorted((p.relative_to(self.baseline).as_posix(), p.read_bytes() if p.is_file() else None)
                      for p in self.baseline.rglob("*"))

    def refuse(self, out):
        before = self.entries()
        with contextlib.redirect_stderr(io.StringIO()) as stderr:
            with self.assertRaises(SystemExit) as stop:
                runner.main(["--archive", str(self.archive), "--binary", str(self.binary),
                             "--out", str(out)])
        self.assertEqual(stop.exception.code, 2)
        self.assertEqual(self.entries(), before)
        return stderr.getvalue()

    def test_binary_refuses_baseline_nested_descendants_and_traversal(self):
        (self.base / "other").mkdir()
        for out in (self.baseline, self.baseline / "sub", self.baseline / "a" / "b",
                    self.baseline / "sub" / "..", self.base / "other" / ".." / "baseline"):
            with self.subTest(out=out):
                self.assertIn("evidence", self.refuse(out))
        self.assertEqual(self.entries(), [("summary.json", b"original\n")])

    def test_binary_refuses_symlink_aliases_and_a_symlinked_baseline(self):
        alias = self.base / "alias"
        alias.symlink_to(self.baseline)
        for out in (alias, alias / "sub"):
            with self.subTest(out=out):
                self.assertIn("evidence", self.refuse(out))
        link = self.base / "evidence-link"
        link.symlink_to(self.baseline)
        with mock.patch.object(runner, "EVIDENCE", link):
            for out in (self.baseline, link, link / "sub"):
                with self.subTest(evidence_symlink=True, out=out):
                    self.assertIn("evidence", self.refuse(out))
        self.assertEqual(self.entries(), [("summary.json", b"original\n")])

    def test_binary_refuses_output_file_symlink_into_baseline(self):
        out = self.base / "alternate"
        out.mkdir()
        (out / "summary.json").symlink_to(self.marker)
        self.assertIn("symlink", self.refuse(out))
        self.assertTrue((out / "summary.json").is_symlink())
        self.assertEqual([p.name for p in out.iterdir()], ["summary.json"])

    def test_binary_writes_to_an_alternate_destination(self):
        suite = self.base / "suite"
        (suite / "divers").mkdir(parents=True)
        (suite / "notice").mkdir()
        (suite / "dgibi").mkdir()
        case = "FIN ;\n"
        (suite / "dgibi" / "a.dgibi").write_text(case, encoding="ascii")
        digest = hashlib.sha256(case.encode("ascii")).hexdigest()
        (suite / "SHA256SUMS").write_text(f"{digest}  dgibi/a.dgibi\n", encoding="ascii")
        cases = [("dgibi", "dgibi/a.dgibi", digest)]
        meta = {"sha256": "archive-hash", "counts": {"dgibi": 1}}
        out = self.base / "alternate"

        def fake_git(*args):
            return "abc1234" if args[0] == "rev-parse" else ""

        def fake_run_once(command, timeout, divers, wrap=runner.sandbox):
            if "--parse-only" in command:
                return 0, "", "", 0.01
            report = {"status": "ok", "error": None, "finished": True, "warnings": []}
            return 0, " echoed source\n" + json.dumps(report) + "\n", "", 0.02

        with mock.patch.object(runner, "inventory", lambda suite: (cases, meta)), \
                mock.patch.object(runner, "git", fake_git), \
                mock.patch.object(runner, "build", lambda: self.binary), \
                mock.patch.object(runner, "run_once", fake_run_once), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(runner.main(["--archive", str(suite), "--jobs", "1",
                                          "--binary", str(self.binary), "--out", str(out)]), 0)
        self.assertEqual(sorted(p.name for p in out.iterdir()), sorted(runner.OUTPUT_FILES))
        summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["engine_commit"], "abc1234")
        self.assertEqual(summary["binary_sha256"], hashlib.sha256(self.binary.read_bytes()).hexdigest())
        self.assertIn("--binary", (out / "PROVENANCE.md").read_text(encoding="utf-8"))
        self.assertEqual(self.entries(), [("summary.json", b"original\n")])


class Stages(unittest.TestCase):
    def test_exit_0_is_not_a_pass(self):
        row = runner.execute_stage(0, report(), "", VOCAB)
        self.assertEqual((row["execute"], row["internal_check"]), ("EXIT_0", "EXIT_0_UNCHECKED"))
        row = runner.execute_stage(0, report(warnings=["w"]), "", VOCAB)
        self.assertEqual(row["internal_check"], "EXIT_0_WITH_WARNINGS")
        row = runner.execute_stage(0, " ***** ERREUR ***** x\n" + report(), "", VOCAB)
        self.assertEqual(row["internal_check"], "DIAGNOSTIC_IN_OUTPUT")

    def test_erre_timeout_and_crash(self):
        row = runner.execute_stage(1, report(error("UTILISATEUR", "erreur numero 5", "ERRE")), "", VOCAB)
        self.assertEqual((row["execute"], row["internal_check"]), ("RUNTIME_ERROR", "ERRE_RAISED"))
        row = runner.execute_stage(None, "", "", VOCAB)
        self.assertEqual((row["execute"], row["internal_check"]), ("TIMEOUT", "NOT_REACHED"))
        row = runner.execute_stage(134, "", "thread has overflowed its stack", VOCAB)
        self.assertEqual((row["category"], row["detail"]), ("crash", "stack overflow"))

    def test_parse_stage(self):
        head = " ***** ERREUR ***** SYNTAXE (ligne 2)\n caractere inattendu : $\n"
        self.assertEqual(runner.parse_stage(1, head, VOCAB), ("PARSE_ERROR", "caractere inattendu : $"))
        self.assertEqual(runner.parse_stage(0, "", VOCAB), ("PASS", ""))
        self.assertEqual(runner.parse_stage(None, "", VOCAB), ("TIMEOUT", ""))


class Static(unittest.TestCase):
    def test_referenced_names_skip_comments_strings_definitions_and_text_after_fin(self):
        source = ("* VENV in a comment\nX = 'VENV' ;\nDEBPROC FACE ; FINPROC ;\n"
                  "Y = RESO X ; T . TRAC = 1 ;\nFIN ;\nPASAPAS ;\n")
        self.assertEqual(runner.referenced_names(source, NAMES), {"RESO"})


class Inventory(unittest.TestCase):
    def suite(self, directory):
        suite = Path(directory)
        (suite / "dgibi").mkdir()
        (suite / "dgibi" / "a.dgibi").write_bytes(b"FIN ;\n")
        (suite / "inventory.json").write_text(json.dumps({"sha256": "abc", "counts": {"dgibi": 1}}))
        digest = hashlib.sha256(b"FIN ;\n").hexdigest()
        (suite / "SHA256SUMS").write_text(f"{digest}  dgibi/a.dgibi\n")
        return suite

    def test_verifies_count_archive_and_hashes(self):
        with tempfile.TemporaryDirectory() as directory:
            suite = self.suite(directory)
            cases, _ = runner.inventory(suite, {"dgibi": 1}, "abc")
            self.assertEqual([c[1] for c in cases], ["dgibi/a.dgibi"])
            for expected, archive in (({"dgibi": 2}, "abc"), ({"dgibi": 1}, "other")):
                with self.assertRaises(runner.SuiteError):
                    runner.inventory(suite, expected, archive)
            (suite / "dgibi" / "a.dgibi").write_bytes(b"ERRE 5 ;\n")
            with self.assertRaises(runner.SuiteError):
                runner.inventory(suite, {"dgibi": 1}, "abc")


class Sandbox(unittest.TestCase):
    def test_timeout_kills_and_work_directory_is_private_and_removed(self):
        code, out, _, _ = runner.run_once([sys.executable, "-c", "import os; print(os.getcwd())"], 10, "/x")
        self.assertEqual(code, 0)
        self.assertFalse(Path(out.strip()).exists())
        code, _, _, seconds = runner.run_once(["/bin/sleep", "30"], 0.5, "/x")
        self.assertIsNone(code)
        self.assertLess(seconds, 10)

    def test_nothing_outside_the_work_directory_is_writable(self):
        target = ROOT / "tests" / "blackbox" / "must_not_exist"
        code, _, _, _ = runner.run_once(["/usr/bin/touch", str(target)], 10, "/x")
        self.assertNotEqual(code, 0)
        self.assertFalse(target.exists())


if __name__ == "__main__":
    unittest.main()
