import contextlib
import copy
import io
import json
import tempfile
import unittest
from pathlib import Path

import campaign as c
import champs
import integrity

EVIDENCE = champs.REPO / "benchmarks/evidence"
PILOT = EVIDENCE / "pilote-v1"
SCALING = EVIDENCE / "scaling-analytical-protocole-1.2"

CASE = {"id": "c", "field_references": {
    "n_el": {"value": 4.0, "atol": 0.0, "rtol": 0.0}}}


def sample(repetition, rust, cast3m="BLOQUE"):
    return {"cas": "c", "repetition": repetition, "rust": rust,
            "cast3m": {"statut": cast3m}}


class Champs(unittest.TestCase):
    def test_wrong_or_missing_field_fails_and_unrun_stays_counted(self):
        rows = [sample(1, {"statut": "OK", "metriques": {"n_el": 4.0}}),
                sample(2, {"statut": "OK", "metriques": {"n_el": 5.0}}),
                sample(3, {"statut": "OK", "metriques": {}}),
                sample(4, {"statut": "NON_TESTE"})]
        got = champs.judge([CASE], rows)["c"]
        self.assertEqual(got["rust"]["statuts"], {
            "OK": 1, "ECHEC": 2, "BLOQUE": 0, "NON_TESTE": 1})
        self.assertEqual([m["repetition"] for m in got["rust"]["ecarts"]],
                         [2, 3])
        self.assertEqual(got["cast3m"]["statuts"]["BLOQUE"], 4)


def run(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = champs.main([str(a) for a in argv])
    return code, out.getvalue(), err.getvalue()


def files(folder):
    return {p: p.read_bytes() for p in folder.rglob("*") if p.is_file()}


class Evidence(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)

    def test_pilot_without_field_references_is_refused_unwritten(self):
        self.assertEqual(integrity.load(PILOT / "campaign.json")["protocole"],
                         "1.0")
        before = files(PILOT)
        code, out, err = run(PILOT / "campaign.json",
                             "--out", self.tmp / "champs.json")
        self.assertEqual((code, out), (3, ""))
        self.assertIn("aucun field_references", err)
        self.assertEqual(list(self.tmp.iterdir()), [])
        self.assertEqual(files(PILOT), before)

    def test_scaling_verdict_is_reproduced_and_no_ratio_is_claimed(self):
        path = SCALING / "campagne/campaign.json"
        target = self.tmp / "champs.json"
        self.assertEqual(run(path, "--out", target)[0], 2)
        self.assertEqual(target.read_bytes(),
                         (SCALING / "champs.json").read_bytes())
        sides = list(json.loads(target.read_text())["cas"].values())
        for side, state, checks in (("rust", "OK", 840),
                                    ("cast3m", "BLOQUE", 0)):
            self.assertEqual(sum(s[side]["statuts"][state] for s in sides), 78)
            self.assertEqual(sum(
                s[side]["references"] * s[side]["statuts"]["OK"]
                for s in sides), checks)
        ratios = [m["ratio_rust_sur_cast3m"]
                  for entry in c.analyse(integrity.load(path))
                  for m in entry["mesures"].values()]
        self.assertEqual(ratios, [None] * 26)

    def test_unwritable_out_is_refused_and_nothing_is_replaced(self):
        kept = self.tmp / "kept.json"
        kept.write_bytes(b"garde")
        (self.tmp / "dir").mkdir()
        (self.tmp / "link").symlink_to(kept)
        (self.tmp / "dangling").symlink_to(self.tmp / "absent")
        before = sorted(self.tmp.rglob("*"))
        for name in ("kept.json", "dir", "link", "dangling",
                     "no-parent/out.json", "kept.json/out.json"):
            with self.subTest(out=name):
                code, out, err = run(SCALING / "campagne/campaign.json",
                                     "--out", self.tmp / name)
                self.assertEqual((code, out), (3, ""))
                self.assertIn("ÉCRITURE REFUSÉE", err)
                self.assertEqual(sorted(self.tmp.rglob("*")), before)
                self.assertEqual(kept.read_bytes(), b"garde")

    def test_each_of_the_840_field_checks_catches_a_mutation(self):
        path = SCALING / "campagne/campaign.json"
        samples = integrity.load(path)["echantillons"]
        archive = integrity.read_archive(
            path.with_name(integrity.ARCHIVE).read_bytes())[0]
        caught = 0
        for case in json.loads(archive["journaux/manifeste.json"])["cases"]:
            for row in (r for r in samples if r["cas"] == case["id"]):
                for name in case["field_references"]:
                    for drop in (False, True):
                        bad = copy.deepcopy(row)
                        got = bad["rust"]["metriques"]
                        if drop:
                            del got[name]
                        else:
                            got[name] += 1 + abs(got[name])
                        side = champs.judge([case], [bad])[case["id"]]["rust"]
                        self.assertEqual(
                            [m["metrique"] for m in side["ecarts"]], [name])
                    caught += 1
        self.assertEqual(caught, 840)


if __name__ == "__main__":
    unittest.main()
