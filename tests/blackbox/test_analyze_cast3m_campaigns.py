"""Synthetic refusals and the historical dbac498 -> 6a0d5ac proof. Offline.

    python3 -B -m unittest discover -s tests/blackbox

A public export carries SOURCE_REVISION and no report/evidence: the classes that
read the study evidence are then skipped. Anywhere else, missing evidence fails.
"""

import contextlib
import io
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))

import analyze_cast3m_campaigns as a  # noqa: E402

SCRIPT = a.ROOT / "scripts" / "analyze_cast3m_campaigns.py"
DOC = a.ROOT / "docs" / "campaign-gain-analysis.md"

FOUR = {"dgibi": 4, "verification_Cast3M": 0}


def unpublished(root):
    """An export without the study evidence. A partial report/evidence is a loss,
    not an export."""
    return (root / "SOURCE_REVISION").is_file() and not (root / "report" / "evidence").exists()


needs_evidence = unittest.skipIf(
    unpublished(a.ROOT), "unavailable in this export: report/evidence is not published")

FAIL = dict(execute="RUNTIME_ERROR", internal_check="ENGINE_DIAGNOSTIC", fin_reached=False,
            category="missing_operator", detail="OSCI", line=10, exit_code=1)
OK = dict(execute="EXIT_0", internal_check="EXIT_0_UNCHECKED", fin_reached=True,
          category="", detail="", line="", exit_code=0)
CRASH = dict(FAIL, internal_check="NOT_REACHED", category="crash", detail="no summary", line="",
             exit_code=101)
TIMEOUT = dict(CRASH, execute="TIMEOUT", category="timeout", detail="execute > 8 s",
               exit_code=None, execute_seconds=8.01)


def row(name, state, **over):
    """A row as the runner holds it. `over` may break it."""
    return {"file": f"dgibi/{name}.dgibi", "group": "dgibi", "sha256": format(len(name), "064x"),
            "parse_only": "PASS", "parse_detail": "", "parse_seconds": 0.01,
            "execute_seconds": 0.02, "oracle_cast3m": "BLOCKED", "warnings": 0,
            "has_erre": False, "referenced": frozenset(), **state, **over}


def seal(directory):
    """Recompute every hash of SHA256SUMS, as whoever edits the evidence can."""
    lines = (directory / "SHA256SUMS").read_text().splitlines()
    (directory / "SHA256SUMS").write_text("".join(
        f"{a.digest(directory / Path(path).name)}  {path}\n"
        for _, path in (line.split("  ") for line in lines)))


def pins(campaigns):
    """What `report` expects of campaigns that are not the five committed ones."""
    return [(c.name, a.digest(c / "SHA256SUMS")) for c in campaigns]


def edit(path, change):
    """Rewrite one JSON file in the format of the runner."""
    document = json.loads(path.read_text())
    change(document)
    path.write_text(json.dumps(document, indent=1) + "\n")


class Synthetic(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.base = [row("a", OK), row("bb", FAIL), row("ccc", FAIL), row("dddd", FAIL)]

    def write(self, name, rows, **summary):
        """A campaign whose aggregates all follow from `rows`, by the runner itself."""
        runner, directory = a.runner, self.root / name
        directory.mkdir()
        document = {
            "campaign": "cast3m-2026-blackbox", "engine_commit": "0000000",
            "binary_sha256": "b" * 64, "archive_sha256": runner.ARCHIVE_SHA256,
            "suite_sha256sums_sha256": "c" * 64,
            "limits": {"jobs": 3, "parse_timeout_s": 5.0, "execute_timeout_s": 8.0,
                       "address_space_bytes": 2 * 1024**3, "output_bytes": 32 * 1024**2},
            "catalogue": {"notice_names": 9, "known_to_binary": 5},
            "groups": {"dgibi": runner.totals(rows), "verification_Cast3M": runner.totals([])},
            "all": runner.totals(rows),
            "oracle": {"status": "BLOCKED", "compared": 0, "of": len(rows)},
            "highlights": runner.highlights(rows), **summary}
        provenance = runner.PROVENANCE.format(
            jobs=document["limits"]["jobs"], options="", date="2026-12-26 10:00",
            commit=document["engine_commit"], binary=document["binary_sha256"],
            archive=document["archive_sha256"], host="Linux 7 x86_64", parse=5.0, execute=8.0,
            memory=2, output=32, cases=len(rows), out=f"evidence/{name}")
        for file, text in {
                "summary.json": json.dumps(document, indent=1) + "\n",
                "taxonomy.json": json.dumps(runner.taxonomy(rows, frozenset(), {"LIGN"}),
                                            indent=1) + "\n",
                "dgibi_results.tsv": runner.tsv(rows, frozenset()),
                "verification_results.tsv": runner.tsv([], frozenset()),
                "PROVENANCE.md": provenance}.items():
            (directory / file).write_text(text)
        (directory / "SHA256SUMS").write_text("".join(
            f"0  evidence/{name}/{n}\n" for n in sorted(set(runner.OUTPUT_FILES) - {"SHA256SUMS"})))
        seal(directory)
        return directory

    def refused(self, rows, message, **summary):
        before = self.write("before", self.base)
        after = self.write("after", rows, **summary)
        with self.assertRaisesRegex(a.Refused, message):
            a.compare(before, after, expected=FOUR)

    def test_duplicate(self):
        self.refused(self.base[:3] + [self.base[2]], "duplicate script")

    def test_missing_row(self):
        self.refused(self.base[:3], "3 scripts, expected 4")

    def test_replaced_script(self):
        self.refused(self.base[:3] + [row("eeeee", FAIL)], "scripts missing")

    def test_changed_input(self):
        self.refused(self.base[:3] + [row("dddd", FAIL, sha256="f" * 64)], "inputs changed")

    def test_other_archive_or_limits(self):
        self.refused(self.base, "disagree on archive_sha256", archive_sha256="d" * 64)
        with self.assertRaisesRegex(a.Refused, "differ on suite_sha256sums_sha256"):
            a.compare(self.root / "before", self.write(
                "suite", self.base, suite_sha256sums_sha256="d" * 64), expected=FOUR)

    def test_unknown_status(self):
        self.refused(self.base[:3] + [row("dddd", FAIL, execute="PASS")], "execute='PASS'")

    def test_has_erre_depends_only_on_the_input(self):
        self.refused(self.base[:3] + [row("dddd", FAIL, has_erre=True)], "differ on has_erre")

    def test_edited_evidence(self):
        before = self.write("before", self.base)
        after = self.write("after", self.base)
        with open(after / "dgibi_results.tsv", "a") as stream:
            stream.write("\n")
        with self.assertRaisesRegex(a.Refused, "hash mismatch"):
            a.compare(before, after, expected=FOUR)

    def test_truncated_campaign_is_not_1545(self):
        before = self.write("before", self.base)
        with self.assertRaisesRegex(a.Refused, "expected 1533"):
            a.load(before)

    def test_gains_regressions_and_displacement(self):
        before = self.write("before", self.base)
        after = self.write("after", [
            row("a", FAIL),
            row("bb", OK, internal_check="EXIT_0_WITH_WARNINGS", warnings=2),
            row("ccc", FAIL, line=40, detail="VARI"),
            row("dddd", OK, internal_check="DIAGNOSTIC_IN_OUTPUT")])
        result = a.compare(before, after, expected=FOUR)
        self.assertEqual((result["gross_gains"], result["regressions"], result["net_gain"]),
                         (1, 1, 0))
        self.assertEqual(result["net_gain_without_warning"], -1)
        self.assertEqual([g["file"] for g in result["gains"]], ["dgibi/bb.dgibi"])
        self.assertEqual(result["after"]["success_with_warnings"], 1)
        self.assertEqual(result["after"]["cast3m_validated"], 0)
        self.assertEqual(result["displacements"]["later_line"]["files"], ["dgibi/ccc.dgibi"])
        # "dddd" exits 0 with a diagnostic: not a gain, and still counted as a failure.
        self.assertNotIn("dgibi/dddd.dgibi", [g["file"] for g in result["gains"]])

    def test_states_the_runner_can_write_are_accepted(self):
        gap = dict(FAIL, category="operator_gap_value", detail="EXTR: rang <n>")
        states = {
            "success with warnings": (OK, dict(internal_check="EXIT_0_WITH_WARNINGS", warnings=2)),
            "exit 0 without FIN": (OK, dict(fin_reached=False)),
            "diagnostic in output": (OK, dict(internal_check="DIAGNOSTIC_IN_OUTPUT", warnings=1)),
            # `SI VRAI ; FIN ; FINSI ; X = (1 ;` ends well and does not parse.
            "nested FIN before a syntax error": (
                OK, dict(parse_only="PARSE_ERROR", parse_detail="x")),
            "parse timeout only": (OK, dict(parse_only="TIMEOUT", parse_seconds=5.0)),
            # A `FIN` in a procedure called where one value is needed.
            "error after FIN": (gap, dict(fin_reached=True, warnings=1)),
            "error without line": (gap, dict(line="")),
            "ERRE 5": (gap, dict(internal_check="ERRE_RAISED", category="erre_raised",
                                 detail="ERRE 5")),
            "ERRE message": (gap, dict(internal_check="ERRE_RAISED", category="erre_raised",
                                       detail="ERRE <message>")),
            "syntax error": (gap, dict(category="parse_syntax", detail="x", parse_detail="x",
                                       parse_only="PARSE_ERROR")),
            "undefined word": (gap, dict(category="undefined_word", detail="in ?")),
            "undefined operator": (gap, dict(category="undefined_word",
                                             detail="<not in the Cast3M catalogue>")),
            "missing file": (gap, dict(category="missing_file", detail="<auxiliary file>")),
            "no input file": (gap, dict(category="missing_file",
                                        detail="<no input file declared>")),
            "step limit": (gap, dict(category="step_limit", detail="max-steps")),
            "formulation": (gap, dict(category="unsupported_element_or_formulation",
                                      detail="MODE: formulation NAVI")),
            "keyword": (gap, dict(category="missing_keyword_or_option", detail="-: option X")),
            "crash": (CRASH, {}),
            "crash by signal": (CRASH, dict(exit_code=-9, parse_only="CRASH",
                                            parse_detail="exit 134")),
            "timeout": (TIMEOUT, {}),
        }
        for number, (name, (state, over)) in enumerate(states.items()):
            with self.subTest(name):
                directory = self.write(f"s{number}", [row("a", state, **over), *self.base[1:]])
                a.load(directory, expected=FOUR)

    def test_states_no_run_can_give_are_refused_even_with_fresh_aggregates(self):
        cases = {
            "15wedge: error with exit 0 and FIN": (FAIL, dict(exit_code=0, fin_reached=True)),
            "error with exit 0": (FAIL, dict(exit_code=0)),
            "error with exit 2": (FAIL, dict(exit_code=2)),
            "error without exit code": (FAIL, dict(exit_code=None)),
            "exit code --1": (FAIL, dict(exit_code="--1")),
            "exit code +1": (FAIL, dict(exit_code="+1")),
            "exit code 01": (FAIL, dict(exit_code="01")),
            "exit code 1_0": (CRASH, dict(exit_code="1_0")),
            "exit code out of range": (CRASH, dict(exit_code=4096)),
            "elas19: success with exit 1": (OK, dict(exit_code=1)),
            "success with a line": (OK, dict(line=3)),
            "success with a category": (OK, dict(category="missing_operator", detail="OSCI")),
            "success that does not parse": (OK, dict(parse_only="PARSE_ERROR", parse_detail="x",
                                                     fin_reached=False)),
            "warnings reported unchecked": (OK, dict(warnings=2)),
            "unchecked reported as warnings": (OK, dict(internal_check="EXIT_0_WITH_WARNINGS")),
            "negative warnings": (FAIL, dict(warnings=-1)),
            "warnings 007": (FAIL, dict(warnings="007")),
            "fin_reached true": (OK, dict(fin_reached="true")),
            "oracle PASS on a failure": (FAIL, dict(oracle_cast3m="PASS")),
            "oracle PASS on a success": (OK, dict(oracle_cast3m="PASS")),
            "unknown parse status": (OK, dict(parse_only="BOGUS")),
            "PASS with a parse message": (OK, dict(parse_detail="x")),
            "PARSE_ERROR without message": (FAIL, dict(parse_only="PARSE_ERROR")),
            "parse CRASH with exit 0": (FAIL, dict(parse_only="CRASH", parse_detail="exit 0")),
            "early parse timeout": (FAIL, dict(parse_only="TIMEOUT")),
            "failure without category": (FAIL, dict(category="")),
            "failure without detail": (FAIL, dict(detail="")),
            "unknown category": (FAIL, dict(category="other")),
            "line 0": (FAIL, dict(line=0)),
            "diagnostic of an engine error called ERRE": (FAIL, dict(internal_check="ERRE_RAISED")),
            "ERRE called engine diagnostic": (FAIL, dict(category="erre_raised", detail="ERRE 5")),
            "ERRE --1": (FAIL, dict(internal_check="ERRE_RAISED", category="erre_raised",
                                    detail="ERRE --1")),
            "formulation filed as a keyword": (
                FAIL, dict(category="missing_keyword_or_option", detail="MODE: formulation NAVI")),
            "gap without operator": (FAIL, dict(category="operator_gap_value", detail="free text")),
            "crash with warnings": (CRASH, dict(warnings=1)),
            "crash with FIN": (CRASH, dict(fin_reached=True)),
            "output limit without its signal": (CRASH, dict(detail="output limit")),
            "timeout with an exit code": (TIMEOUT, dict(exit_code=1)),
            "timeout with FIN": (TIMEOUT, dict(fin_reached=True)),
            "early timeout": (TIMEOUT, dict(execute_seconds=0.02)),
            "short hash": (OK, dict(sha256="f" * 63)),
            "upper-case hash": (OK, dict(sha256="F" * 64)),
        }
        for number, (name, (state, over)) in enumerate(cases.items()):
            with self.subTest(name):
                directory = self.write(f"c{number}", [row("a", state, **over), *self.base[1:]])
                with self.assertRaisesRegex(a.Refused, "malformed row|dgibi/a.dgibi: |as the runner"):
                    a.load(directory, expected=FOUR)

    def test_every_aggregate_is_recomputed(self):
        def set_in(*path, value):
            def change(document):
                for key in path[:-1]:
                    document = document[key]
                document[path[-1]] = value
            return change
        rows = [row("poutre1", OK, referenced=frozenset({"LIGN"})), row("t", FAIL),
                row("u", FAIL), row("v", FAIL)]
        self.assertEqual(len(a.load(self.write("good", rows), expected=FOUR)[1]), 4)
        changes = {
            "all": ("summary.json", set_in("all", "stage5_oracle_cast3m", value={"PASS": 4})),
            "groups": ("summary.json", set_in("groups", "dgibi", "stage3_execute",
                                              value={"EXIT_0": 4})),
            "oracle": ("summary.json", set_in("oracle", "compared", value=4)),
            "highlights": ("summary.json", set_in("highlights", 0, "execute",
                                                  value="RUNTIME_ERROR")),
            "limits": ("summary.json", set_in("limits", "execute_timeout_s", value=80.0)),
            "catalogue": ("summary.json", set_in("catalogue", "known_to_binary", value=9)),
            "campaign": ("summary.json", set_in("campaign", value="other")),
            "validated": ("summary.json", set_in("validated", value=63)),
            "categories": ("taxonomy.json", set_in("categories", value={})),
            "first_failure_blockers": ("taxonomy.json", set_in(
                "first_failure_blockers", 0, "scripts", value=2)),
            "static_missing_references": ("taxonomy.json", set_in(
                "static_missing_references", value=[])),
        }
        for number, (key, (file, change)) in enumerate(changes.items()):
            with self.subTest(key):
                directory = self.write(f"k{number}", rows)
                edit(directory / file, change)
                seal(directory)
                with self.assertRaisesRegex(a.Refused, f"disagree on {key}"):
                    a.load(directory, expected=FOUR)

    def test_other_files_are_checked_to_the_byte(self):
        def replaced(file, old, new):
            def change(directory):
                raw = (directory / file).read_bytes()
                self.assertIn(old, raw)
                (directory / file).write_bytes(raw.replace(old, new))
                seal(directory)
            return change
        changes = {
            "summary CRLF": replaced("summary.json", b"\n", b"\r\n"),
            "taxonomy CRLF": replaced("taxonomy.json", b"\n", b"\r\n"),
            "TSV CRLF": replaced("dgibi_results.tsv", b"\n", b"\r\n"),
            "provenance CRLF": replaced("PROVENANCE.md", b"\n", b"\r\n"),
            "provenance commit": replaced("PROVENANCE.md", b"0000000", b"1111111"),
            "provenance oracle": replaced("PROVENANCE.md", b"BLOCKED, 0/4", b"PASS, 4/4"),
            "seconds": replaced("dgibi_results.tsv", b"0.010", b"0.01"),
            "not UTF-8": replaced("dgibi_results.tsv", b"OSCI", b"\xff"),
            "not JSON": replaced("summary.json", b"{", b"["),
        }
        for number, (name, change) in enumerate(changes.items()):
            with self.subTest(name):
                directory = self.write(f"b{number}", self.base)
                change(directory)
                with self.assertRaises(a.Refused):
                    a.load(directory, expected=FOUR)
        directory = self.write("manifest", self.base)
        sums = (directory / "SHA256SUMS").read_text()
        for text in (sums.replace("\n", "\r\n"), sums + sums.splitlines()[0] + "\n",
                     sums.replace("evidence/manifest/summary", "elsewhere/summary")):
            (directory / "SHA256SUMS").write_bytes(text.encode())
            with self.assertRaises(a.Refused):
                a.load(directory, expected=FOUR)

    def test_report_checks_every_campaign_including_the_first(self):
        good = [self.write(f"g{i}", self.base) for i in range(4)]
        short = self.base[:3]
        firsts = {
            "inputs changed": [row("a", OK, sha256="f" * 64), *self.base[1:]],
            "scripts missing": [*short, row("eeeee", FAIL)],
            "3 scripts, expected 4": short,
            "duplicate script": [*short, self.base[2]],
        }
        for number, (message, rows) in enumerate(firsts.items()):
            with self.subTest(message):
                first = self.write(f"f{number}", rows)
                with self.assertRaisesRegex(a.Refused, message):
                    a.report([first, *good], expected=FOUR, runs=pins([first, *good]))
        other = self.write("other", self.base, limits={
            "jobs": 2, "parse_timeout_s": 5.0, "execute_timeout_s": 8.0,
            "address_space_bytes": 2 * 1024**3, "output_bytes": 32 * 1024**2})
        with self.assertRaisesRegex(a.Refused, "differ on limits"):
            a.report([other, *good], expected=FOUR, runs=pins([other, *good]))
        with open(good[0] / "dgibi_results.tsv", "a") as stream:
            stream.write("\n")
        with self.assertRaisesRegex(a.Refused, "hash mismatch"):
            a.report(good, expected=FOUR, runs=pins(good))

    def test_oracle_is_never_credited(self):
        before = self.write("before", self.base)
        after = self.write("after", self.base)
        result = a.compare(before, after, expected=FOUR)
        self.assertEqual((result["after"]["cast3m_validated"], result["cast3m_newly_validated"]),
                         (0, []))


class Availability(unittest.TestCase):
    def test_only_an_export_without_any_evidence_skips(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            self.assertFalse(unpublished(root))
            (root / "SOURCE_REVISION").write_text("0" * 40)
            self.assertTrue(unpublished(root))
            (root / "report" / "evidence").mkdir(parents=True)
            self.assertFalse(unpublished(root))


class Ceilings(unittest.TestCase):
    def test_opaque_stop_is_unknown(self):
        for category, detail in (("parse_syntax", "x"), ("undefined_word", "in ?"),
                                 ("operator_gap_value", "TEMP: <unmatched message>")):
            self.assertIsNone(a.requirements(row("a", FAIL, category=category, detail=detail)))

    def test_requirements_and_chain(self):
        navi = row("a", FAIL, category="unsupported", detail="NAVI",
                   referenced=frozenset({"EXEC"}))
        self.assertEqual(a.requirements(navi), {"gap:NAVI", "op:EXEC"})
        lots = a.plan({"a": a.requirements(navi), "b": frozenset({"gap:NAVI", "op:EXEC"}),
                       "c": frozenset({"op:X", "op:Y", "op:Z"})}, 5)
        self.assertEqual([(items, won) for items, won in lots],
                         [(["gap:NAVI", "op:EXEC"], ["a", "b"]),
                          (["op:X", "op:Y", "op:Z"], ["c"])])


def run(*args, script=SCRIPT):
    return subprocess.run([sys.executable, "-B", str(script), *map(str, args)],
                          capture_output=True, text=True)


@needs_evidence
class Outputs(unittest.TestCase):
    """Writes only ever happen in a temporary copy of the evidence."""

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        for part in ("scripts/analyze_cast3m_campaigns.py",
                     "scripts/run_cast3m_2026_blackbox.py", "report/evidence/inputs",
                     *(f"report/evidence/{c.name}" for c in (*a.CAMPAIGNS, a.OUT))):
            source, target = a.ROOT / part, self.root / part
            target.parent.mkdir(parents=True, exist_ok=True)
            (shutil.copytree if source.is_dir() else shutil.copy)(source, target)
        self.script = self.root / "scripts" / "analyze_cast3m_campaigns.py"
        self.evidence = self.root / "report" / "evidence"

    def snapshot(self):
        return {p: p.read_bytes() for p in sorted(self.root.rglob("*")) if p.is_file()}

    def test_nothing_is_overwritten(self):
        campaign = self.evidence / a.CAMPAIGNS[-1].name
        before = self.snapshot()
        for out in (campaign, self.evidence / a.OUT.name, self.evidence / "inputs",
                    campaign / "SHA256SUMS"):
            with self.subTest(out.name):
                self.assertEqual(run("report", "--out", out, script=self.script).returncode, 2)
        self.assertEqual(run("report", script=self.script).returncode, 2)
        for out in (campaign / "SHA256SUMS", campaign / "summary.json"):
            self.assertEqual(run("compare", campaign, campaign, "--out", out,
                                 script=self.script).returncode, 2)
        self.assertEqual(self.snapshot(), before)

    def test_report_writes_a_new_directory(self):
        out = self.root / "new"
        self.assertEqual(run("report", "--out", out, script=self.script).returncode, 0)
        self.assertEqual(run("report", "--check", "--out", out, script=self.script).returncode, 0)

    def test_check_compares_the_real_bytes(self):
        committed = self.evidence / a.OUT.name
        for file in sorted(committed.iterdir()):
            with self.subTest(file.name):
                raw = file.read_bytes()
                file.write_bytes(raw.replace(b"\n", b"\r\n"))
                done = run("report", "--check", script=self.script)
                self.assertEqual((done.returncode, done.stdout), (1, f"stale: ['{file.name}']\n"))
                file.write_bytes(raw)

    def swapped(self, one, other):
        """A copy of 6a0d5ac where two dgibi lines exchange columns 6 to 15 (cut -f6-15)."""
        campaign = self.evidence / a.CAMPAIGNS[-1].name
        tsv = campaign / "dgibi_results.tsv"
        lines = [line.split("\t") for line in tsv.read_text().split("\n")]
        first, second = lines[one - 1], lines[other - 1]
        first[5:15], second[5:15] = second[5:15], first[5:15]
        tsv.write_text("\n".join("\t".join(line) for line in lines))
        seal(campaign)
        return campaign, first[0], second[0]

    def test_swapped_results_of_poutre1_are_refused(self):
        campaign, *files = self.swapped(420, 995)
        self.assertIn("dgibi/poutre1.dgibi", files)
        with mock.patch.dict(a.FROZEN, clear=True), \
                self.assertRaisesRegex(a.Refused, "disagree on highlights"):
            a.compare(a.CAMPAIGNS[-2], campaign)
        self.assertEqual(run("compare", self.evidence / a.CAMPAIGNS[-2].name, campaign,
                             script=self.script).returncode, 2)

    def test_swap_no_aggregate_shows_is_refused_on_a_frozen_run(self):
        rows = a.load(a.CAMPAIGNS[-1])[1]
        listed = {r["file"] for r in a.runner.highlights(rows.values())}
        names = [f for f in rows if f.startswith("dgibi/")]
        won = next(i for i, f in enumerate(names, 2) if a.success(rows[f]) and f not in listed)
        lost = next(i for i, f in enumerate(names, 2)
                    if not a.success(rows[f]) and f not in listed)
        campaign, *_ = self.swapped(won, lost)
        with self.assertRaisesRegex(a.Refused, "not the frozen 6a0d5ac campaign"):
            a.load(campaign)

    def test_report_refuses_an_intact_campaign_at_another_position(self):
        first, previous, last = (self.evidence / c.name for c in
                                 (a.CAMPAIGNS[0], *a.CAMPAIGNS[-2:]))
        aside = self.root / "aside"

        def replace(target, source):
            shutil.rmtree(target)
            shutil.copytree(source, target)

        def permute(one, other):
            one.rename(aside)
            other.rename(one)
            aside.rename(other)

        changes = {
            "substitution": (5, lambda: replace(last, previous)),
            "duplicate": (4, lambda: replace(previous, last)),
            "permutation": (4, lambda: permute(previous, last)),
            "first and last": (1, lambda: permute(first, last)),
        }
        pristine = self.root / "pristine"
        shutil.copytree(self.evidence, pristine)
        for name, (position, change) in changes.items():
            with self.subTest(name):
                shutil.rmtree(self.evidence)
                shutil.copytree(pristine, self.evidence)
                change()
                before = self.snapshot()
                for args in (("--out", self.root / "new"), ("--check",)):
                    done = run("report", *args, script=self.script)
                    self.assertEqual(done.returncode, 2, done.stdout + done.stderr)
                    self.assertIn(f"campaign {position} is not the run expected there", done.stderr)
                self.assertFalse((self.root / "new").exists())
                self.assertEqual(self.snapshot(), before)

    def test_report_identities_do_not_follow_the_inputs(self):
        campaigns = list(a.CAMPAIGNS)
        wrong = {
            "same manifest, other directory": self.root / "renamed",
            "same directory, other campaign": a.CAMPAIGNS[-2],
        }
        shutil.copytree(a.CAMPAIGNS[-1], wrong["same manifest, other directory"])
        for name, directory in wrong.items():
            with self.subTest(name), self.assertRaisesRegex(a.Refused, "campaign 5 is not"):
                a.report([*campaigns[:-1], directory])
        with self.assertRaisesRegex(a.Refused, "4 campaigns, expected 5"):
            a.report(campaigns[1:])
        # A later pin serves `compare` and leaves the five of the report alone.
        with mock.patch.dict(a.FROZEN, {("0000000", "2027-01-01 00:00"): "0" * 64}):
            a.report()

    def test_check_ignores_the_active_inventory(self):
        frozen = json.loads(a.NOTICES.read_text(encoding="utf-8"))
        for notice in frozen["notices"]:
            notice["dispatch_status"] = "exact_match"
        active = self.root / "inventory" / "notices-2026" / "reconciliation.json"
        active.parent.mkdir(parents=True)
        active.write_text(json.dumps(frozen))
        done = run("report", "--check", script=self.script)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        # Whereas the frozen snapshot itself must not move.
        (self.evidence / "inputs" / a.NOTICES.name).write_text(json.dumps(frozen))
        self.assertEqual(run("report", "--check", script=self.script).returncode, 2)


@needs_evidence
class Replay(unittest.TestCase):
    """The 5cc1dd0 replay, whose directory holds more than its runner wrote."""

    BEFORE = a.CAMPAIGNS[-1]
    AFTER = a.EVIDENCE / "cast3m-2026-blackbox-5cc1dd0"
    ADDED = ("COMPARISON.md", "compare.py", "comparison.json", "load.log")

    def copy(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        return Path(shutil.copytree(self.AFTER, Path(temp.name) / self.AFTER.name))

    def test_6a0d5ac_to_5cc1dd0(self):
        result = a.compare(self.BEFORE, self.AFTER)
        before, after = result["before"], result["after"]
        for key, counts in {"success": (63, 66), "fin_reached": (63, 66),
                            "success_without_warning": (53, 56), "erre_raised": (5, 5),
                            "cast3m_validated": (0, 0)}.items():
            self.assertEqual((before[key], after[key]), counts, key)
        self.assertEqual((result["gross_gains"], result["regressions"],
                          result["net_gain_without_warning"]), (3, 0, 3))
        self.assertEqual([result[k] for k in ("new_erre_raised", "cleared_erre_raised",
                                              "cast3m_newly_validated")], [[], [], []])
        moved = {f for kind, v in result["displacements"].items() if kind != "same_stop"
                 for f in v["files"]}
        rows = a.load(self.AFTER)[1]
        self.assertEqual((len(moved), [f for f in moved if rows[f]["execute"] == "TIMEOUT"]),
                         (21, ["dgibi/channeldie5.dgibi"]))
        # The hand-made comparison of the replay, computed by other code, agrees.
        lists = json.loads((self.AFTER / "comparison.json").read_text())["lists"]
        self.assertEqual([g["file"] for g in result["gains"]],
                         lists["new_exit0_without_warnings"])
        self.assertEqual(moved, {*lists["moved_blocker"],
                                 *lists.get("same_blocker_other_line", [])})

    def test_the_additions_are_held_to_the_byte(self):
        for name in (*self.ADDED, "PROVENANCE.md", "dgibi_results.tsv", "SHA256SUMS"):
            directory = self.copy()
            with open(directory / name, "ab") as stream:
                stream.write(b"\n")
            with self.subTest(name), self.assertRaises(a.Refused):
                a.load(directory)
            # Fresh hashes make another manifest, which may carry no addition.
            if name != "SHA256SUMS":
                seal(directory)
                with self.subTest(f"{name}, resealed"), \
                        self.assertRaisesRegex(a.Refused, "does not list each file once"):
                    a.load(directory)
        for name in self.ADDED:
            directory = self.copy()
            (directory / name).unlink()
            with self.subTest(f"without {name}"), \
                    self.assertRaisesRegex(a.Refused, f"{name} is missing"):
                a.load(directory)

    def test_stripped_of_its_additions_it_is_not_the_frozen_run(self):
        directory = self.copy()
        sums = directory / "SHA256SUMS"
        sums.write_text("".join(line for line in sums.read_text().splitlines(True)
                                if Path(line.split()[1]).name not in self.ADDED))
        seal(directory)
        with self.assertRaisesRegex(a.Refused, "PROVENANCE.md and summary.json disagree"):
            a.load(directory)
        provenance = directory / "PROVENANCE.md"
        provenance.write_bytes(provenance.read_bytes().partition(a.NOTES)[0])
        seal(directory)
        with self.assertRaisesRegex(a.Refused, "not the frozen 5cc1dd0 campaign"):
            a.load(directory)

    def test_no_other_campaign_may_be_extended(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        for name in ("listed file", "notes"):
            directory = Path(shutil.copytree(self.BEFORE, Path(temp.name) / name))
            sums = directory / "SHA256SUMS"
            if name == "notes":
                with open(directory / "PROVENANCE.md", "ab") as stream:
                    stream.write(a.NOTES + b"\n")
            else:
                shutil.copy(self.AFTER / "load.log", directory)
                sums.write_text(sums.read_text() + f"0  {directory}/load.log\n")
            seal(directory)
            with self.subTest(name), self.assertRaisesRegex(
                    a.Refused, "disagree" if name == "notes" else "list each file once"):
                a.load(directory)

    def test_report_does_not_take_the_replay(self):
        with self.assertRaisesRegex(a.Refused, "campaign 5 is not"):
            a.report([*a.CAMPAIGNS[:-1], self.AFTER])


@needs_evidence
class Historical(unittest.TestCase):
    def test_dbac498_to_6a0d5ac(self):
        result = a.compare(a.CAMPAIGNS[-2], a.CAMPAIGNS[-1])
        self.assertEqual((result["before"]["success"], result["after"]["success"]), (53, 63))
        self.assertEqual((result["gross_gains"], result["regressions"]), (10, 0))
        moved = {k: v["scripts"] for k, v in result["displacements"].items()}
        self.assertEqual((moved["later_line"], moved["same_line_other_error"],
                          moved["earlier_line"], moved["same_stop"]), (120, 29, 7, 1326))

    def test_committed_evidence_is_current(self):
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(a.main(["report", "--check"]), 0)

    def test_measured_stops_stay_required_and_doc_matches(self):
        analysis, lots = (json.loads((a.OUT / name).read_text(encoding="utf-8"))
                          for name in ("analysis.json", "lots.json"))
        relaxed = [lot["cumulative_ignoring_harmless_names"] for lot in lots]
        self.assertEqual((relaxed[0], relaxed[-1]), (80, 270))
        calibration = analysis["calibration"]
        self.assertEqual([calibration[k] for k in ("then_success", "diagnostic_changes",
                                                   "distinct_scripts", "to_an_earlier_line")],
                         [37, 1300, 1048, 50])
        noise = analysis["static_bias"]["names_present_in_successful_scripts"]
        poly = next(f["scripts"] for f in analysis["first_failure_families"]
                    if " POLY " in f["name"])
        self.assertEqual((len(noise), poly), (16, 16))
        doc = " ".join(DOC.read_text(encoding="utf-8").split())
        for name in noise:
            self.assertIn(f"`{name}`", doc)
        for text in ("changed 1,300 times, on 1,048 distinct scripts. 37 of those",
                     "50 moved the failure to an earlier line",
                     f"strict ceiling is {lots[-1]['cumulative']}, the relaxed one {relaxed[-1]}"):
            self.assertIn(text, doc)

        history = [a.load(c) for c in a.CAMPAIGNS]
        rows = history[-1][1]
        for family, names in (("NAVI", set()), ("DARC", {"EXEC", "EQEX"})):
            members = [f for f, r in rows.items() if r["detail"].endswith(f"formulation {family}")]
            stops = [[campaign[f]["detail"] for _, campaign in history] for f in members]
            if family == "NAVI":
                steps = [[d for d, before in zip(s, [None, *s]) if d != before] for s in stops]
                met = sum(any("$" in d for d in s) for s in steps)
                last = sum(len(s) > 1 and "$" in s[-2] for s in steps)
                chan = sum(any(d.startswith("CHAN") for d in s) for s in steps)
                self.assertEqual((met, last, chan), (89, 75, 55))
                self.assertIn(f"{met} `NAVI` scripts stopped on `$` at some point, {last} of them "
                              f"just before `NAVI`. {chan} others stopped on `CHAN`", doc)
                self.assertFalse([s for s in stops if any("$" in d for d in s)
                                  and any(d.startswith("CHAN") for d in s)])
            else:
                self.assertFalse([f for f in members if names & rows[f]["referenced"]])


if __name__ == "__main__":
    unittest.main()
