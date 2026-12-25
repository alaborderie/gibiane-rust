#!/usr/bin/env python3
"""python3 -I inventory/public-notices/test_build.py"""
import importlib.util
import json
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location("build", Path(__file__).with_name("build.py"))
build = importlib.util.module_from_spec(spec)
spec.loader.exec_module(build)


class Validator(unittest.TestCase):
    def setUp(self):
        self.observations = build.OBSERVATIONS.read_bytes()
        self.coverage = json.loads(build.COVERAGE.read_text(encoding="utf-8"))
        self.inventory = build.INVENTORY.read_bytes()

    def rejected(self, observations=None, coverage=None, inventory=None):
        with self.assertRaises(build.Invalid):
            build.check(observations or self.observations, coverage or self.coverage,
                        inventory or self.inventory)

    def observed(self, change):
        document = json.loads(self.observations)
        change(document)
        return build.render(document)

    def published(self, change):
        document = json.loads(self.inventory)
        change(document)
        return build.render(document)

    def add_link(self, url):
        return self.observed(lambda d: d["queries"][0]["links"].append(url))

    def rows(self):
        return {r["v1_id"]: r for r in json.loads(self.inventory)["v1_reconciliation"]}

    def test_committed_files_agree(self):
        build.check(self.observations, self.coverage, self.inventory)

    def test_every_v1_item_has_one_row(self):
        self.assertEqual(sorted(self.rows()), sorted(i["id"] for i in self.coverage["items"]))

    def test_ambiguity_and_absence_are_explicit(self):
        rows = self.rows()
        self.assertEqual(rows["solvers.VIBR"]["match"], "shared_name_ambiguous")
        self.assertEqual(rows["nonlinear.PASAPAS-thermal"]["match"], "variant_ambiguous")
        self.assertEqual(rows["language_control.SI"]["match"], "no_notice_observed")
        self.assertEqual(rows["language_control.lexer"]["match"], "not_a_keyword")

    def test_status_change_in_v1_changes_nothing(self):
        self.coverage["items"][0]["status"] = "failed"
        build.check(self.observations, self.coverage, self.inventory)

    def test_mirror_link_is_rejected(self):
        with self.assertRaises(build.Invalid):
            build.collect(json.loads(self.add_link(
                "https://www.afs.enea.it/index.php?page=notices&notice=INTK")))

    def test_example_link_is_rejected(self):
        with self.assertRaises(build.Invalid):
            build.collect(json.loads(self.add_link(
                "https://www-cast3m.cea.fr/index.php?page=exemples&exemple=drop")))

    def test_copied_text_is_rejected(self):
        with self.assertRaises(build.Invalid):
            build.collect(json.loads(self.observed(
                lambda d: d["queries"][0].update(summary="notice text"))))

    def test_edited_observations_are_detected(self):
        self.rejected(observations=self.add_link(
            "https://www-cast3m.cea.fr/index.php?page=notices&notice=RIGI"))

    def test_renamed_v1_item_is_detected(self):
        self.coverage["items"][0]["name"] = "renamed"
        self.rejected()

    def test_duplicate_v1_id_is_rejected(self):
        self.coverage["items"].append(self.coverage["items"][0])
        self.rejected()

    def test_compatibility_credit_is_rejected(self):
        self.rejected(inventory=self.published(lambda d: d.update(compatibility_credit="verified")))

    def test_invented_official_total_is_rejected(self):
        self.rejected(inventory=self.published(
            lambda d: d["denominators"].update(official_notice_total=207)))

    def test_upgraded_ambiguity_is_rejected(self):
        def upgrade(d):
            next(r for r in d["v1_reconciliation"]
                 if r["match"] == "variant_ambiguous")["match"] = "name_match"
        self.rejected(inventory=self.published(upgrade))


if __name__ == "__main__":
    unittest.main()
