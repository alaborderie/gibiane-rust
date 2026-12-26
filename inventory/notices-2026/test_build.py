#!/usr/bin/env python3
"""Tests for the Cast3M 2026 notice reconciliation builder.

Run with: python3 -I inventory/notices-2026/test_build.py
or:       python3 -B -m unittest discover inventory/notices-2026
"""
import copy
import hashlib
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "build", Path(__file__).with_name("build.py")
)
build = importlib.util.module_from_spec(spec)
spec.loader.exec_module(build)

NOTICE_KEYS = {
    "name",
    "file",
    "sha256",
    "dispatch_status",
    "raw_rust_lookup_kind",
    "raw_rust_lookup_target",
    "v1_ids",
}
V1_KEYS = {"v1_id", "name", "match", "notices"}
STATUSES = {
    "exact_match",
    "exact_name_semantic_conflict",
    "intended_four_letter_alias",
    "refused_prefix_collision",
    "four_letter_prefix_collision",
    "not_in_rust",
}
KINDS = {"exact", "first_four", "refused", "unavailable", "none"}
V1_MATCHES = {"name_match", "shared_name_ambiguous", "no_notice_match"}


def synthetic_archive(directory, count=build.EXPECTED_NOTICES, sentinel="SENTINEL"):
    """Write a metadata-only synthetic archive whose notice files hold a marker."""
    directory = Path(directory)
    notice_dir = directory / "notice"
    notice_dir.mkdir(parents=True)
    lines = []
    for index in range(count):
        filename = f"SYNTH{index:04d}.notice"
        content = f"{sentinel} {index}\n".encode()
        (notice_dir / filename).write_bytes(content)
        digest = hashlib.sha256(content).hexdigest()
        lines.append(f"{digest}  notice/{filename}\n")
    (directory / "SHA256SUMS").write_text("".join(lines), encoding="utf-8")
    inventory = {
        "archive": "synthetic",
        "sha256": "0" * 64,
        "counts": {"notice": count},
    }
    (directory / "inventory.json").write_text(
        json.dumps(inventory), encoding="utf-8"
    )
    return directory


class Reconciliation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.archive = build.read_archive(build.ARCHIVE)
        cls.rust_bytes = build.RUST_OPS.read_bytes()
        cls.coverage_bytes = build.COVERAGE.read_bytes()
        cls.document = build.build_document(
            copy.deepcopy(cls.archive), cls.rust_bytes, cls.coverage_bytes
        )
        cls.rendered = build.render(cls.document)
        cls.committed = build.INVENTORY.read_bytes()

    def fresh_archive(self):
        return copy.deepcopy(self.archive)

    def test_committed_files_agree(self):
        build.check()
        self.assertEqual(self.committed, self.rendered)

    def test_exact_denominators_and_credit(self):
        document = self.document
        self.assertEqual(document["compatibility_credit"], "none")
        self.assertEqual(document["oracle"], "BLOCKED")
        self.assertIs(document["metadata_only"], True)
        self.assertIs(document["notice_text_copied"], False)
        self.assertEqual(document["source"]["archive_sha256"], "dd882fe9af7ad25922c192caf377490ea7d854e616a4659d69a6ac5998a33985")
        denominators = document["denominators"]
        self.assertEqual(denominators["notice_files"], 1099)
        self.assertEqual(len(document["notices"]), 1099)
        self.assertEqual(denominators["v1_items"], 207)
        self.assertEqual(len(document["v1_reconciliation"]), 207)
        self.assertEqual(
            denominators["dispatch_status"],
            {
                "exact_match": 167,
                "exact_name_semantic_conflict": 1,
                "intended_four_letter_alias": 1,
                "refused_prefix_collision": 41,
                "four_letter_prefix_collision": 0,
                "not_in_rust": 889,
            },
        )
        self.assertEqual(sum(denominators["dispatch_status"].values()), 1099)
        self.assertEqual(denominators["intended_name_dispatch"], 168)
        self.assertEqual(denominators["raw_lookup_hits"], 169)
        self.assertEqual(
            denominators["v1_items_with_notice"],
            sum(bool(row["notices"]) for row in document["v1_reconciliation"]),
        )
        self.assertIn("never summed", denominators["rule"])

    def test_notice_rows_hold_only_metadata(self):
        entries = self.document["notices"]
        names = set()
        files = set()
        for entry in entries:
            self.assertEqual(set(entry), NOTICE_KEYS)
            self.assertEqual(entry["file"], entry["name"] + ".notice")
            self.assertRegex(entry["sha256"], r"^[0-9a-f]{64}$")
            self.assertEqual(entry["dispatch_status"] in STATUSES, True)
            self.assertIn(entry["raw_rust_lookup_kind"], KINDS)
            self.assertIsInstance(entry["v1_ids"], list)
            self.assertNotIn("\n", entry["name"])
            self.assertLess(len(entry["name"]), 80)
            names.add(entry["name"].upper())
            files.add(entry["file"])
            self.assertEqual(
                entry["sha256"], self.archive["manifest"][entry["file"]]
            )
        self.assertEqual(len(names), 1099)
        self.assertEqual(len(files), 1099)

    def test_dispatch_matches_rust_registry(self):
        text = self.rust_bytes.decode("utf-8")
        registered, unavailable, refused = build.parse_rust_dispatch(text)
        self.assertIn("POD", registered)
        self.assertIn("DIAG", registered)
        self.assertIn("PREC", registered)
        self.assertIn("PASA", registered)
        self.assertIn("THET", registered)
        for name in ("FACE", "RACC", "LIAI"):
            self.assertIn(name, registered)
        self.assertIn("ACCR", unavailable)
        for name in ("VARI", "VIDE", "MESU", "DEPL", "FORM", "TASS", "BRUI"):
            self.assertIn(name, registered)
            self.assertNotIn(name, unavailable)
            self.assertEqual(
                build.dispatch(name, registered, unavailable, refused),
                ("exact_match", "exact", name),
            )
        # Two notices that the four letters of `VARI` would have caught.
        for name in ("VARIHC", "VARIHCSU"):
            self.assertIn(name, refused)
            self.assertEqual(
                build.dispatch(name, registered, unavailable, refused)[0],
                "refused_prefix_collision",
            )
        self.assertNotIn("NON DISPONIBLE", registered)
        def lookup(name):
            return build.dispatch(name, registered, unavailable, refused)

        self.assertEqual(lookup("POD"), ("exact_match", "exact", "POD"))
        self.assertEqual(lookup("PRECISION"), ("not_in_rust", "none", None))
        self.assertEqual(lookup("THET"), ("exact_match", "exact", "THET"))
        self.assertEqual(lookup("ACCR"), ("not_in_rust", "unavailable", "ACCR"))
        self.assertEqual(lookup("DECONV"), ("exact_match", "exact", "DECONV"))
        self.assertEqual(lookup("SPO"), ("exact_match", "exact", "SPO"))
        self.assertEqual(lookup("DECONV3D"), ("not_in_rust", "none", None))
        for name in ("DIAGNEG", "VENV", "FACE", "RACC", "LIAI", "ARET", "SUIT"):
            self.assertEqual(lookup(name)[0], "exact_match", name)
        for entry in self.document["notices"]:
            self.assertEqual(
                lookup(entry["name"]),
                (
                    entry["dispatch_status"],
                    entry["raw_rust_lookup_kind"],
                    entry["raw_rust_lookup_target"],
                ),
            )

    def rows_by_name(self):
        return {entry["name"].upper(): entry for entry in self.document["notices"]}

    def assert_row(self, name, status, kind, target):
        row = self.rows_by_name()[name]
        self.assertEqual(
            (
                row["dispatch_status"],
                row["raw_rust_lookup_kind"],
                row["raw_rust_lookup_target"],
            ),
            (status, kind, target),
            name,
        )

    def test_prefix_collisions_are_not_dispatch(self):
        for name, target in (
            ("CONTINU", "CONT"),
            ("LIREFLOT", "LIRE"),
            ("TABLO2D", "TABL"),
            ("TRANSFER", "TRAN"),
        ):
            self.assert_row(name, "refused_prefix_collision", "refused", target)

    def test_refused_names_are_the_reviewed_collisions(self):
        """COLLISIONS holds every collision of the notices and nothing else."""
        text = self.rust_bytes.decode("utf-8")
        registered, unavailable, refused = build.parse_rust_dispatch(text)
        found = {
            name
            for name in self.rows_by_name()
            if build.dispatch(name, registered, unavailable, set())[0]
            == "four_letter_prefix_collision"
        }
        self.assertEqual(found, refused)

    def test_a_refused_name_must_collide(self):
        with self.assertRaises(build.Invalid):
            build.dispatch("CONTINU", {"TRAN"}, set(), {"CONTINU"})

    def test_pasapas_is_the_only_intended_alias(self):
        self.assert_row("PASAPAS", "intended_four_letter_alias", "first_four", "PASA")
        aliases = [
            name
            for name, row in self.rows_by_name().items()
            if row["dispatch_status"] == "intended_four_letter_alias"
        ]
        self.assertEqual(aliases, ["PASAPAS"])

    def test_exact_name_semantic_conflicts_are_flagged(self):
        self.assert_row("DIAG", "exact_name_semantic_conflict", "exact", "DIAG")
        # `PREC` runs the operator of its notice; `PRECONT` has no notice.
        self.assert_row("PREC", "exact_match", "exact", "PREC")
        self.assertNotIn("PRECONT", self.rows_by_name())

    def test_unreviewed_prefix_hit_is_a_collision(self):
        self.assertEqual(
            build.dispatch("TRANNEW", {"TRAN"}, set(), set()),
            ("four_letter_prefix_collision", "first_four", "TRAN"),
        )

    def test_real_notice_rows_hold_no_free_text(self):
        """Every row value comes from a file name, a digest or a closed set."""
        registered, unavailable, refused = build.parse_rust_dispatch(
            self.rust_bytes.decode("utf-8")
        )
        targets = registered | unavailable | {None}
        v1_ids = {item["id"] for item in json.loads(self.coverage_bytes)["items"]}
        for row in json.loads(self.committed)["notices"]:
            self.assertEqual(set(row), NOTICE_KEYS)
            self.assertIn(row["file"], self.archive["manifest"])
            self.assertEqual(row["name"] + ".notice", row["file"])
            self.assertEqual(row["sha256"], self.archive["manifest"][row["file"]])
            self.assertIn(row["dispatch_status"], STATUSES)
            self.assertIn(row["raw_rust_lookup_kind"], KINDS)
            self.assertIn(row["raw_rust_lookup_target"], targets)
            self.assertLessEqual(set(row["v1_ids"]), v1_ids)

    def test_v1_reconciliation_is_bidirectional(self):
        rows = self.document["v1_reconciliation"]
        by_id = {}
        for row in rows:
            self.assertEqual(set(row), V1_KEYS)
            self.assertEqual(row["match"] in V1_MATCHES, True)
            self.assertNotIn(row["v1_id"], by_id)
            by_id[row["v1_id"]] = row
        self.assertEqual(len(by_id), 207)
        self.assertEqual(by_id["solvers.VIBR"]["match"], "shared_name_ambiguous")
        self.assertEqual(by_id["dynamics.VIBR"]["match"], "shared_name_ambiguous")
        self.assertEqual(by_id["procedures.DECONV"]["notices"], ["deconv"])
        self.assertEqual(by_id["solvers.POD"]["notices"], ["pod"])
        by_name = {entry["name"]: entry for entry in self.document["notices"]}
        for entry in self.document["notices"]:
            for v1_id in entry["v1_ids"]:
                self.assertIn(entry["name"], by_id[v1_id]["notices"])
        for row in rows:
            for name in row["notices"]:
                self.assertIn(row["v1_id"], by_name[name]["v1_ids"])

    def test_manifest_mismatch_is_rejected(self):
        archive = self.fresh_archive()
        first = next(iter(archive["manifest"]))
        archive["manifest"][first] = "f" * 64
        with self.assertRaises(build.Invalid):
            build.build_document(archive, self.rust_bytes, self.coverage_bytes)

    def test_notice_digest_mismatch_is_rejected(self):
        archive = self.fresh_archive()
        first = next(iter(archive["digests"]))
        archive["digests"][first] = "e" * 64
        with self.assertRaises(build.Invalid):
            build.build_document(archive, self.rust_bytes, self.coverage_bytes)

    def test_missing_notice_file_is_rejected(self):
        archive = self.fresh_archive()
        del archive["digests"][next(iter(archive["digests"]))]
        with self.assertRaises(build.Invalid):
            build.build_document(archive, self.rust_bytes, self.coverage_bytes)

    def test_inventory_edit_is_rejected(self):
        archive = self.fresh_archive()
        inventory = json.loads(archive["inventory"])
        inventory["sha256"] = "not-a-digest"
        archive["inventory"] = json.dumps(inventory).encode()
        with self.assertRaises(build.Invalid):
            build.build_document(archive, self.rust_bytes, self.coverage_bytes)
        archive = self.fresh_archive()
        inventory = json.loads(archive["inventory"])
        inventory["counts"]["notice"] = 207
        archive["inventory"] = json.dumps(inventory).encode()
        with self.assertRaises(build.Invalid):
            build.build_document(archive, self.rust_bytes, self.coverage_bytes)

    def test_sha256sums_parser_rejects_malformed_lines(self):
        good = b"0" * 64 + b"  notice/a.notice\n"
        self.assertEqual(
            build.parse_sha256sums(good), {"a.notice": "0" * 64}
        )
        bad_cases = [
            b"nothex  notice/a.notice\n",
            good + good,
            good + (b"0" * 64 + b"  notice/.notice\n"),
            good + (b"0" * 64 + b"  notice/sub/a.notice\n"),
        ]
        for data in bad_cases:
            with self.assertRaises(build.Invalid):
                build.parse_sha256sums(data)

    def test_coverage_edit_is_rejected(self):
        data = json.loads(self.coverage_bytes)
        data["items"].pop()
        with self.assertRaises(build.Invalid):
            build.build_document(
                self.fresh_archive(),
                self.rust_bytes,
                json.dumps(data).encode(),
            )
        data = json.loads(self.coverage_bytes)
        data["items"].append(copy.deepcopy(data["items"][0]))
        with self.assertRaises(build.Invalid):
            build.build_document(
                self.fresh_archive(),
                self.rust_bytes,
                json.dumps(data).encode(),
            )

    def test_rust_dispatch_change_is_detected(self):
        text = self.rust_bytes.decode("utf-8")
        broken = text.replace("const OPERATORS", "const SOMETHING_ELSE")
        with self.assertRaises(build.Invalid):
            build.build_document(
                self.fresh_archive(),
                broken.encode(),
                self.coverage_bytes,
            )

    def test_notice_text_is_never_copied(self):
        sentinel = "UNIQUE-NOTICE-TEXT-SENTINEL"
        with tempfile.TemporaryDirectory() as tmp:
            directory = synthetic_archive(tmp, sentinel=sentinel)
            archive = build.read_archive(directory)
            document = build.build_document(
                archive, self.rust_bytes, self.coverage_bytes
            )
            rendered = build.render(document).decode("utf-8")
            self.assertNotIn(sentinel, rendered)
            self.assertEqual(len(document["notices"]), 1099)
            self.assertTrue(
                all(set(entry) == NOTICE_KEYS for entry in document["notices"])
            )
            self.assertNotIn("SPEC", document["notices"][0]["name"])
            # A changed notice body no longer matches SHA256SUMS.
            first = sorted((directory / "notice").iterdir())[0]
            first.write_bytes(b"altered notice body")
            altered = build.read_archive(directory)
            with self.assertRaises(build.Invalid):
                build.build_document(
                    altered, self.rust_bytes, self.coverage_bytes
                )

    def test_unexpected_notice_directory_entry_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = synthetic_archive(tmp)
            (directory / "notice" / "README.txt").write_text("x")
            with self.assertRaises(build.Invalid):
                build.read_archive(directory)

    def build_tree(self, tmp, inventory_bytes):
        root = Path(tmp)
        script = root / "inventory/notices-2026/build.py"
        script.parent.mkdir(parents=True)
        script.write_bytes(Path(build.__file__).read_bytes())
        rust_ops = root / build.RUST_OPS.relative_to(build.ROOT)
        rust_ops.parent.mkdir(parents=True, exist_ok=True)
        rust_ops.write_bytes(self.rust_bytes)
        coverage = root / build.COVERAGE.relative_to(build.ROOT)
        coverage.parent.mkdir(parents=True, exist_ok=True)
        coverage.write_bytes(self.coverage_bytes)
        inventory = root / build.INVENTORY.relative_to(build.ROOT)
        inventory.parent.mkdir(parents=True, exist_ok=True)
        inventory.write_bytes(inventory_bytes)
        return script, inventory

    def run_cli(self, script, *args):
        return subprocess.run(
            [sys.executable, str(script), *args],
            capture_output=True,
            text=True,
        )

    def test_cli_check_passes_on_committed_inventory(self):
        result = self.run_cli(Path(build.__file__), "--check")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("OK", result.stdout)

    def test_cli_check_rejects_tampered_inventory_without_writing(self):
        tampered = self.committed.replace(
            b'"compatibility_credit": "none"',
            b'"compatibility_credit": "tampered"',
        )
        self.assertNotEqual(tampered, self.committed)
        with tempfile.TemporaryDirectory() as tmp:
            script, inventory = self.build_tree(tmp, tampered)
            result = self.run_cli(script, "--check")
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("FAIL", result.stderr)
            self.assertNotIn("OK", result.stdout)
            self.assertEqual(inventory.read_bytes(), tampered)

    def test_cli_rejects_check_with_write(self):
        tampered = self.committed + b" "
        with tempfile.TemporaryDirectory() as tmp:
            script, inventory = self.build_tree(tmp, tampered)
            result = self.run_cli(script, "--check", "--write")
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(inventory.read_bytes(), tampered)


if __name__ == "__main__":
    unittest.main()
