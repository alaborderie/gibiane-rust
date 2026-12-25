"""Campaign logic. Every figure here is SYNTHETIC: nothing is a measurement."""
import contextlib
import copy
import datetime
import io
import json
import os
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import campaign as c  # noqa: E402

CASE = {"id": "SYNTH", "sha256": "0" * 64,
        "references": {"x": {"value": 1.0, "atol": 1e-9, "rtol": 1e-9}}}


LAUNCHER, PROGRAM = "/synthetique/castem", "/synthetique/gibiane"
PILOT = c.REPO / "benchmarks/evidence/pilote-v1"
START = datetime.datetime(2000, 1, 1, tzinfo=datetime.timezone.utc)


def at(seconds):
    return (START + datetime.timedelta(seconds=seconds)).isoformat()


def side(wall, rss, program, start):
    return {"statut": c.OK, "raison": "", "wall_time_s": wall,
            "peak_rss_kib": rss, "charge_1min": 1.0, "metriques": {"x": 1.0},
            "debut_utc": at(start), "exit_code": 0,
            "commande": [program, "/tmp/s.dgibi"],
            "stdout_sha256": "0" * 64, "stderr_sha256": "0" * 64}


def synthetic():
    """A campaign in which every condition for a ratio holds. `nature` is set
    to "mesure" only to reach the ratio branch, in memory."""
    data = {"protocole": c.PROTOCOL_VERSION, "nature": "mesure",
            "sonde": c.PROBE, "debut_utc": at(0), "fin_utc": at(10000),
            "echauffements": 1, "repetitions": 5,
            "corpus_version": "SYNTH", "manifeste_sha256": "0" * 64,
            "moteur": {"commande": [PROGRAM], "sha256": "0" * 64,
                       "version": "SYNTH"},
            "cas": [copy.deepcopy(CASE)],
            "environnement": {
                "coeurs_logiques": 16,
                "processeur": "SYNTH", "gouverneur": None,
                "git": {"commit": "0" * 40, "dirty": False},
                "empreintes": {"gnu_time": "0" * 64},
                "oracle_manifest": {
                    "status": "VERIFIED", "launcher_path": LAUNCHER,
                    "version": "SYNTH"}},
            "echantillons": c.plan([CASE], 1, 5)}
    for i, row in enumerate(data["echantillons"]):
        order = c.integrity.run_order(i + 1)
        start = {name: 1000 * i + 200 * order.index(name) for name in order}
        warm = row["echauffement"]
        row.update(
            temoin_vide={"ok": True, "wall_time_s": 0.001,
                         "peak_rss_kib": 1000},
            ordre=order,
            oracle={"statut": c.OK, "raison": "", "exit_code": 0,
                    "lanceur": LAUNCHER, "version": "SYNTH",
                    "metriques": {"x": 1.0}},
            cast3m=side(99.0 if warm else 4.0, 8000, LAUNCHER,
                        start["cast3m"]),
            rust=side(99.0 if warm else 2.0, 4000, PROGRAM, start["rust"]))
    return data


def measures(data, metric="wall_time_s"):
    return c.analyse(data)[0]["mesures"][metric]


def fail(row, name, status):
    """What a campaign records when this side does not succeed."""
    if name == "rust":
        row["rust"].update(statut=status, raison="SYNTH")
    elif name == "cast3m":
        row["cast3m"].update(statut=status, raison="SYNTH", exit_code=1)
    else:
        row["oracle"] = {"statut": status, "raison": "SYNTH", "lanceur": None,
                         "exit_code": 77 if status == c.BLOQUE else 1,
                         "version": None, "metriques": {}}
        row["cast3m"] = {"statut": status, "raison": "SYNTH"}


class Analysis(unittest.TestCase):
    def test_ratio_of_medians_without_warmups(self):
        data = measures(synthetic())
        self.assertEqual(data["refus"], [])
        self.assertEqual(data["ratio_rust_sur_cast3m"], 0.5)
        self.assertEqual(data["rust"], {"n": 5, "mediane": 2.0, "min": 2.0,
                                        "max": 2.0})

    def no_ratio(self, mutate, expected, metric="wall_time_s"):
        """Sound evidence, but no ratio."""
        data = synthetic()
        mutate(data)
        got = measures(data, metric)
        self.assertIsNone(got["ratio_rust_sur_cast3m"])
        self.assertIn(expected, " ; ".join(got["refus"]))

    @staticmethod
    def every(name, key, value):
        def mutate(data):
            for r in data["echantillons"]:
                r[name][key] = value
        return mutate

    def test_ratio_refusals(self):
        def row(data):
            return data["echantillons"][3]

        def fewer(d):
            d["repetitions"] = 4
            del d["echantillons"][-1]

        for status, name, expected in (
                (c.BLOQUE, "oracle", "vérification oracle : BLOQUE×1"),
                (c.ECHEC, "oracle", "vérification oracle : ECHEC×1"),
                (c.ECHEC, "cast3m", "Cast3M mesuré : ECHEC×1"),
                (c.ECHEC, "rust", "Rust : ECHEC×1")):
            self.no_ratio(lambda d: fail(row(d), name, status), expected)
        self.no_ratio(lambda d: d.update(nature="synthetique"), "synthétiques")
        self.no_ratio(lambda d: d.update(sonde="runner"), "sonde")
        self.no_ratio(lambda d: d.update(protocole="1.0"), "antérieur")
        self.no_ratio(lambda d: d["environnement"]["git"].update(dirty=True),
                      "arbre modifié")
        self.no_ratio(fewer, "moins de 5")
        self.no_ratio(lambda d: row(d)["rust"].update(charge_1min=17.0),
                      "saturée")
        self.no_ratio(lambda d: row(d)["temoin_vide"].update(ok=False),
                      "témoin vide incomplet")
        self.no_ratio(self.every("rust", "peak_rss_kib", 1100), "surcoût",
                      "peak_rss_kib")

    def test_results_that_both_pass_may_still_diverge(self):
        def mutate(d):
            d["cas"][0]["references"]["x"].update(atol=0.1, rtol=0.0)
            d["echantillons"][3]["cast3m"]["metriques"] = {"x": 1.09}
            d["echantillons"][3]["rust"]["metriques"] = {"x": 0.92}
        self.no_ratio(mutate, "divergents sur x")

    def test_short_case_threshold_is_twice_the_empty_program(self):
        for name in ("cast3m", "rust"):
            self.no_ratio(self.every(name, "wall_time_s", 0.00199),
                          f"{name} dominé par le surcoût")
            data = synthetic()
            self.every(name, "wall_time_s", 0.002)(data)
            self.assertIsNotNone(measures(data)["ratio_rust_sur_cast3m"])

    def test_a_failed_warmup_blocks_the_ratio(self):
        data = synthetic()
        fail(data["echantillons"][0], "rust", c.ECHEC)
        self.assertIsNone(measures(data)["ratio_rust_sur_cast3m"])
        self.assertEqual(c.exit_status(data), 1)

    def test_unrun_samples_stay_in_the_counts(self):
        data = synthetic()
        data["echantillons"] = c.plan([CASE], 1, 5)
        statuses = c.analyse(data)[0]["statuts"]
        self.assertEqual(statuses["rust"][c.NON_TESTE], 6)
        self.assertEqual(c.exit_status(data), 2)

    def test_a_side_that_never_ran_holds_only_its_reason(self):
        def blocked(data):
            for row in data["echantillons"]:
                fail(row, "oracle", c.BLOQUE)

        def untested(data):
            data["moteur"].update(commande=None, sha256=None, version=None)
            for row in data["echantillons"]:
                row["rust"] = c.not_tested("SYNTH")

        def interrupted(data):
            data["echantillons"] = c.plan([CASE], 1, 5)

        for setup, name in ((blocked, "cast3m"), (untested, "rust"),
                            (interrupted, "cast3m"), (interrupted, "rust")):
            sound = synthetic()
            setup(sound)
            c.analyse(sound)
            for key, value in (
                    ("debut_utc", at(0)), ("debut_utc", 3),
                    ("wall_time_s", 1.0), ("charge_1min", "x"),
                    ("commande", 3), ("metriques", None),
                    ("peak_rss_kib", 1)):
                with self.subTest(setup=setup.__name__, side=name, key=key,
                                  value=value):
                    data = copy.deepcopy(sound)
                    data["echantillons"][3][name][key] = value
                    with self.assertRaises(c.integrity.Refused) as caught:
                        c.analyse(data)
                    self.assertIn("sans exécution", str(caught.exception))
        for order in (3, ["x"], None):
            with self.subTest(order=order):
                data = synthetic()
                interrupted(data)
                data["echantillons"][3]["ordre"] = order
                with self.assertRaises(c.integrity.Refused):
                    c.analyse(data)

    def test_no_edit_of_any_field_raises_anything_but_a_refusal(self):
        """Delete or retype every field, then build the whole report."""
        def paths(node, here=()):
            items = node.items() if isinstance(node, dict) else \
                enumerate(node) if isinstance(node, list) else ()
            for key, value in items:
                yield (*here, key)
                yield from paths(value, (*here, key))

        blocked, interrupted = synthetic(), synthetic()
        for row in blocked["echantillons"]:
            fail(row, "oracle", c.BLOQUE)
        interrupted["echantillons"] = c.plan([CASE], 1, 5)
        gone = object()
        for sound in (synthetic(), blocked, interrupted):
            sound.update(corpus_version="SYNTH", manifeste_sha256="0" * 64)
            for path in paths(sound):
                if path[0] == "echantillons" and len(path) > 1 and path[1] > 1:
                    continue
                for bad in (gone, None, True, -1, 1.5, "x", [], ["x"], {},
                            {"x": "x"}):
                    data = copy.deepcopy(sound)
                    node = data
                    for key in path[:-1]:
                        node = node[key]
                    if bad is gone:
                        del node[path[-1]]
                    else:
                        node[path[-1]] = bad
                    try:
                        c.analyse(data)  # as load does, before any report
                        c.report(data)
                    except c.integrity.Refused:
                        pass
                    except Exception as exc:
                        self.fail(f"{path} = {bad!r}: {exc!r}")

    def test_contradictory_campaigns_are_refused(self):
        def rows(d):
            return d["echantillons"]

        def put(name, key, value):
            return lambda d: rows(d)[3][name].update({key: value})

        def drop(name, key):
            return lambda d: rows(d)[3][name].pop(key)

        def manifest(value):
            return lambda d: d["environnement"].update(oracle_manifest=value)

        mutations = {
            "oracle OK, code 77": (put("oracle", "exit_code", 77),
                                   "oracle.exit_code"),
            "manifest BLOCKED": (manifest({"status": "BLOCKED"}), "BLOCKED"),
            "no manifest": (manifest(None), "absent"),
            "other launcher": (put("oracle", "lanceur", "/bin/true"),
                               "hors manifeste"),
            "other version": (put("oracle", "version", "0"), "hors manifeste"),
            "oracle without metrics": (put("oracle", "metriques", {}),
                                       "sans ses références"),
            "cast3m without metrics": (drop("cast3m", "metriques"),
                                       "cast3m.metriques : absent"),
            "rust wrong metric": (put("rust", "metriques", {"x": 2.0}),
                                  "sans ses références"),
            "wall time missing": (drop("rust", "wall_time_s"),
                                  "rust.wall_time_s : absent"),
            "load missing": (drop("cast3m", "charge_1min"), "charge_1min"),
            "null probe missing": (lambda d: rows(d)[3].pop("temoin_vide"),
                                   "temoin_vide"),
            "null probe emptied": (lambda d: rows(d)[3].update(
                temoin_vide=None), "temoin_vide"),
            "order": (lambda d: rows(d)[3]["ordre"].reverse(), "ordre"),
            "status": (put("rust", "statut", "PASS"), "statut"),
            "blocked oracle, timed Cast3M": (
                lambda d: rows(d)[3]["oracle"].update(
                    statut=c.BLOQUE, raison="x", exit_code=77, lanceur=None),
                "sans oracle vérifié"),
            "Cast3M run by another program": (
                put("cast3m", "commande", [PROGRAM, "s.dgibi"]), "inattendu"),
            "duplicate repetition": (
                lambda d: rows(d).__setitem__(4, copy.deepcopy(rows(d)[3])),
                "plan non respecté"),
            "extra repetition": (
                lambda d: rows(d).append(copy.deepcopy(rows(d)[3])),
                "plan non respecté"),
            "renumbered duplicate": (
                lambda d: rows(d).__setitem__(
                    5, {**copy.deepcopy(rows(d)[3]), "repetition": 6}),
                "mesure précédente"),
            "warmup deleted": (lambda d: rows(d).pop(0), "plan non respecté"),
            "warmup relabelled": (
                lambda d: rows(d)[0].update(echauffement=False),
                "plan non respecté"),
            "swapped rows": (lambda d: rows(d).reverse(), "plan non respecté"),
            "case deleted": (lambda d: d["cas"].clear(), "cas"),
            "overlong wall time": (put("rust", "wall_time_s", 5000.0),
                                   "mesure précédente"),
            "unfinished": (lambda d: d.update(fin_utc=None), "fin_utc"),
            "no warmup": (lambda d: d.update(
                echauffements=0, repetitions=6, echantillons=[
                    {**r, "echauffement": False}
                    for r in d["echantillons"]]), "echauffements"),
            "engine version missing": (
                lambda d: d["moteur"].pop("version"), "moteur.version"),
            "processor of the wrong type": (
                lambda d: d["environnement"].update(processeur=3),
                "processeur"),
        }
        for bad in (float("nan"), float("inf"), -1.0, 0, True, "2.0", None,
                    10 ** 400):
            for name in ("cast3m", "rust", "temoin_vide"):
                mutations[f"{name} wall {bad!r:.9}"] = (
                    put(name, "wall_time_s", bad), "wall_time_s")
        for bad in (float("nan"), -1, 0, True, 1.5, "2", None):
            mutations[f"rss {bad!r}"] = (put("rust", "peak_rss_kib", bad),
                                         "peak_rss_kib")
        for name, (mutate, expected) in mutations.items():
            with self.subTest(name):
                data = synthetic()
                mutate(data)
                with self.assertRaises(c.integrity.Refused) as caught:
                    c.analyse(data)
                self.assertIn(expected, str(caught.exception))


def rapport(path, *options):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = c.main(["rapport", str(path), *map(str, options)])
    return code, out.getvalue(), err.getvalue()


class Pilot(unittest.TestCase):
    """The published pilot, and altered copies of it."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "campaign.json"
        shutil.copy(PILOT / "journaux.tar.xz", tmp.name)
        self.data = json.loads((PILOT / "campaign.json").read_text())

    def refused(self, *expected):
        self.path.write_text(
            json.dumps(self.data, indent=1, ensure_ascii=False) + "\n")
        code, out, err = rapport(self.path)
        self.assertEqual((code, out), (3, ""))
        for text in expected:
            self.assertIn(text, err)

    def test_the_pilot_report_is_reproduced(self):
        code, out, _ = rapport(PILOT / "campaign.json")
        self.assertEqual(code, 0)
        self.assertEqual(out, (PILOT / "RAPPORT.md").read_text())

    def test_oracle_forged_ok_is_refused(self):
        for row in self.data["echantillons"]:
            row["oracle"]["statut"] = c.OK
            row["cast3m"] = copy.deepcopy(row["rust"])
            row["cast3m"]["peak_rss_kib"] *= 2
        self.refused("oracle.exit_code : valeur invalide 77")

    def test_an_edited_time_is_refused(self):
        self.data["echantillons"][5]["rust"]["wall_time_s"] = 0.0001
        self.refused("seul le pilote historique")

    def test_an_edited_digest_or_tolerance_is_refused(self):
        self.data["environnement"]["empreintes"]["harness/compare.py"] = \
            "0" * 64
        self.data["cas"][0]["references"]["u_tip"]["atol"] = 1.0
        self.refused("empreinte de harness/compare.py",
                     "références différents du manifeste")

    def test_partial_run_fields_are_refused_without_a_traceback(self):
        for name, key, value in (
                ("cast3m", "debut_utc", at(0)),
                ("cast3m", "debut_utc", 3),
                ("cast3m", "charge_1min", "x"),
                ("cast3m", "wall_time_s", None)):
            with self.subTest(name=name, key=key, value=value):
                original = self.data
                self.data = copy.deepcopy(original)
                self.data["echantillons"][3][name][key] = value
                self.refused("sans exécution")
                self.data = original

    def test_an_existing_report_is_kept(self):
        target = self.path.with_name("RAPPORT.md")
        self.assertEqual(
            rapport(PILOT / "campaign.json", "--out", target)[0], 0)
        self.assertEqual(target.read_text(),
                         (PILOT / "RAPPORT.md").read_text())
        target.write_text("ancien")
        self.assertEqual(
            rapport(PILOT / "campaign.json", "--out", target)[0], 3)
        self.data["echantillons"].pop()
        self.path.write_text(json.dumps(self.data))
        self.assertEqual(rapport(self.path, "--out", target)[0], 3)
        self.assertEqual(target.read_text(), "ancien")
        fresh = target.with_name("neuf.md")
        self.assertEqual(rapport(self.path, "--out", fresh)[0], 3)
        self.assertFalse(fresh.exists())


ENGINE = """import sys
print("GBM x = 1.0")
print("GBM_END")
open(sys.argv[0] + ".log", "a").write("rust\\n")
"""


class EndToEnd(unittest.TestCase):
    """The real runner and probe, a synthetic case and engine, no oracle."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        env = mock.patch.dict(os.environ,
                              GIBIANE_BENCH_ROOT=str(self.root / "bench"))
        env.start()
        self.addCleanup(env.stop)
        (self.root / "s.dgibi").write_text("* SYNTHETIQUE\n")
        self.case = {**copy.deepcopy(CASE), "path": "s.dgibi",
                     "sha256": c.compare.sha256(self.root / "s.dgibi")}
        self.engine = self.root / "fake.py"
        self.engine.write_text(ENGINE)

    def campaign(self, cases, engine_cmd=None, *options):
        manifest = self.root / "manifest.json"
        manifest.write_text(json.dumps(
            {"corpus_version": "SYNTH", "cases": cases}))
        out = self.root / "out"
        with contextlib.redirect_stdout(io.StringIO()):
            code = c.main([
                "mesurer", "--synthetic", "--manifest", str(manifest),
                "--out", str(out), "--engine-cmd",
                engine_cmd or shlex.join([sys.executable, str(self.engine)]),
                *options])
        return code, json.loads((out / "campaign.json").read_text()), out

    def test_missing_oracle_is_never_counted(self):
        code, data, out = self.campaign([self.case])
        self.assertEqual(code, 2)
        rows = data["echantillons"]
        self.assertEqual([r["echauffement"] for r in rows],
                         [True] + [False] * 5)
        for row in rows:
            self.assertEqual(row["oracle"]["statut"], c.BLOQUE)
            self.assertEqual(row["oracle"]["exit_code"], 77)
            self.assertEqual(row["cast3m"]["statut"], c.BLOQUE)
            self.assertNotIn("wall_time_s", row["cast3m"])
            self.assertEqual(row["rust"]["statut"], c.OK)
        text = (out / "RAPPORT.md").read_text()
        self.assertIn("SYNTHÉTIQUES", text)
        self.assertIn("REFUSÉ", text)
        self.assertEqual(text, rapport(out / "campaign.json")[1])
        self.assertTrue((out / "journaux.tar.xz").is_file())

    def test_oracle_is_asked_before_rust_every_repetition(self):
        real = c.oracle_check
        seen = []

        def spy(*args):
            log = Path(f"{self.engine}.log")
            seen.append(len(log.read_text().split()) if log.exists() else 0)
            return real(*args)

        with mock.patch.object(c, "oracle_check", spy):
            self.campaign([self.case])
        self.assertEqual(seen, [0, 1, 2, 3, 4, 5])

    def test_wrong_value_fails_and_bad_input_is_not_tested(self):
        wrong = copy.deepcopy(self.case)
        wrong["references"]["x"]["value"] = 2.0
        changed = {**self.case, "id": "SYNTH_SHA", "sha256": "1" * 64}
        code, data, _ = self.campaign([wrong, changed])
        self.assertEqual(code, 1)
        status = {e["cas"]: e["statuts"]["rust"] for e in c.analyse(data)}
        self.assertEqual(status["SYNTH"][c.ECHEC], 6)
        self.assertEqual(status["SYNTH_SHA"][c.NON_TESTE], 6)

    def test_missing_engine_is_not_tested(self):
        code, data, _ = self.campaign([self.case], "no-such-engine-SYNTH")
        self.assertEqual(code, 2)
        self.assertEqual(
            {r["rust"]["statut"] for r in data["echantillons"]},
            {c.NON_TESTE})

    def test_a_missed_oracle_reference_is_reported_as_a_failure(self):
        self.simulate_oracle("2.0")
        code, data, out = self.campaign([self.case])
        self.assertEqual(code, 1)
        self.assertEqual(data["echantillons"][0]["oracle"]["raison"], c.MISSED)
        self.assertTrue((out / "RAPPORT.md").is_file())

    def simulate_oracle(self, value):
        """A SIMULATED launcher registered in this test's own root. It is not
        Cast3M; it only drives the verified branch of the real runner."""
        install = self.root / "bench" / "simulation"
        install.mkdir(parents=True)
        launcher = install / "castem00"
        launcher.write_text(
            f"#!/bin/sh\necho 'GBM x = {value}'\necho GBM_END\n")
        launcher.chmod(0o755)
        tree = subprocess.run(
            ["bash", "-c", "find -L . -type f -print0 | xargs -0r sha256sum --"
             " | sha256sum | cut -d' ' -f1"],
            cwd=install, capture_output=True, text=True, check=True)
        (self.root / "bench" / "oracle-manifest.json").write_text(json.dumps({
            "schema": 1, "status": "VERIFIED", "version": "SIMULATION",
            "launcher_path": str(launcher), "install_dir": str(install),
            "launcher_sha256": c.compare.sha256(launcher),
            "tree_sha256": tree.stdout.strip()}))

    def test_simulated_campaign_and_its_mutations(self):
        self.simulate_oracle("1.0")
        code, data, out = self.campaign([self.case])
        self.assertEqual(code, 0)
        for metric in c.UNITS:
            self.assertEqual(measures(data, metric)["refus"],
                             ["données synthétiques"])
        with tarfile.open(out / "journaux.tar.xz") as archive:
            archive.extractall(self.root / "copie", filter="data")
        logs = self.root / "copie" / "journaux"
        sample = logs / "SYNTH" / "r03"

        def seal(changed):
            """Rebuild archive, inner copy and digest, as a forger would."""
            body = {k: v for k, v in changed.items() if k != "journaux_sha256"}
            (logs / "campaign.json").write_text(json.dumps(body))
            with tarfile.open(logs.parent / "journaux.tar.xz", "w:xz") as tar:
                tar.add(logs, arcname="journaux")
            body["journaux_sha256"] = c.compare.sha256(
                logs.parent / "journaux.tar.xz")
            path = logs.parent / "campaign.json"
            path.write_text(json.dumps(body))
            return path

        code, text, err = rapport(seal(data))
        self.assertEqual((code, err), (0, ""))
        self.assertEqual(text, (out / "RAPPORT.md").read_text())

        def edit(name, key, value):
            def mutate(d):
                d["echantillons"][2][name][key] = value
            return mutate

        def tolerance(d):
            d["cas"][0]["references"]["x"]["atol"] = 1.0

        resealed = {
            "rust rss": (edit("rust", "peak_rss_kib", 1), "GNU time"),
            "cast3m rss": (edit("cast3m", "peak_rss_kib", 1), "GNU time"),
            "null rss": (edit("temoin_vide", "peak_rss_kib", 1), "GNU time"),
            "metric": (edit("rust", "metriques", {"x": 1.0, "y": 2.0}),
                       "différentes du journal"),
            "oracle metric": (edit("oracle", "metriques", {"x": 1.0, "y": 2.}),
                              "différentes du listing"),
            "digest": (edit("cast3m", "stdout_sha256", "0" * 64), "empreinte"),
            "tolerance": (tolerance, "manifeste du corpus"),
            "tool": (lambda d: d["environnement"]["empreintes"].pop(
                "harness/compare.py"), "harness/compare.py absente"),
            "input": (lambda d: d["echantillons"][2]["rust"]["commande"].
                      __setitem__(-1, "/tmp/autre.dgibi"), "fichier d'entrée"),
        }
        for name, (mutate, expected) in resealed.items():
            with self.subTest(resealed=name):
                changed = copy.deepcopy(data)
                mutate(changed)
                code, text, err = rapport(seal(changed))
                self.assertEqual((code, text), (3, ""))
                self.assertIn(expected, err)

        blocked = json.dumps({"status": "blocked", "reason": "x",
                              "exit_code": None, "oracle_verified": False})
        ok = json.loads((sample / "oracle_run" / "result.json").read_text())
        other = json.dumps({**ok, "input_sha256": "1" * 64})
        for name, files, expected in (
                ("runner blocked", dict.fromkeys(
                    ("oracle.runner.stdout.log", "oracle_run/result.json"),
                    blocked), "contredit par le journal du runner"),
                ("other input", dict.fromkeys(
                    ("oracle.runner.stdout.log", "oracle_run/result.json"),
                    other), "autre fichier"),
                ("result differs", {"oracle_run/result.json": other},
                 "différent du runner"),
                ("oracle listing gone", {"oracle_run/stdout.log": None},
                 "listing"),
                ("rust log gone", {"rust.stdout.log": None}, "journal absent"),
                ("rust log edited", {"rust.stdout.log": "GBM_END\n"},
                 "empreinte différente"),
                ("time gone", {"rust.time": None}, "GNU time"),
                ("extra sample", {"../r09/x": ""}, "différents du plan")):
            with self.subTest(journal=name):
                saved = self.root / "sauvegarde"
                shutil.copytree(logs, saved)
                for path, content in files.items():
                    target = sample / path
                    if content is None:
                        target.unlink()
                    else:
                        target.parent.mkdir(exist_ok=True)
                        target.write_text(content)
                code, text, err = rapport(seal(data))
                self.assertEqual((code, text), (3, ""))
                self.assertIn(expected, err)
                shutil.rmtree(logs)
                saved.rename(logs)

        # Without resealing, any edit or loss is caught by the inner copy.
        path = seal(data)
        whole = path.read_text()
        for name, value, expected in (
                ("time", whole.replace('"wall_time_s": 0.0',
                                       '"wall_time_s": 0.00', 1), "copie"),
                ("nature", whole.replace("synthetique", "mesure"), "copie"),
                ("nan", whole.replace('"charge_1min": ',
                                      '"charge_1min": NaN, "z": ', 1),
                 "non finie"),
                ("truncated", whole[:-9], "illisible")):
            with self.subTest(unsealed=name):
                self.assertNotEqual(value, whole)
                path.write_text(value)
                code, text, err = rapport(path)
                self.assertEqual((code, text), (3, ""))
                self.assertIn(expected, err)
        path.write_text(whole)
        archive = path.with_name("journaux.tar.xz")
        archive.write_bytes(archive.read_bytes()[:200])
        self.assertIn("illisibles", rapport(path)[2])
        archive.unlink()
        self.assertEqual(rapport(path)[:2], (3, ""))

    def test_honest_failures_still_get_a_report(self):
        (self.root / "broken").write_text("#!/nonexistent\n")
        (self.root / "broken").chmod(0o755)
        for command, limit, reason in (
                ("sh -c 'exit 3'", "60", "exit code 3"),
                ("sh -c 'kill -9 $$'", "60", "exit code -9"),
                ("sh -c 'sleep 5'", "0.2", "timeout"),
                (str(self.root / "broken"), "60", "exit code 12")):
            with self.subTest(command):
                code, data, out = self.campaign(
                    [self.case], command, "--timeout", limit)
                self.assertEqual(code, 1)
                self.assertIn(reason, data["echantillons"][0]["rust"]["raison"])
                self.assertTrue((out / "RAPPORT.md").is_file())
                shutil.rmtree(out)

    def test_a_campaign_that_fails_verification_leaves_no_report(self):
        real = c.timed_side

        def lying(*args):
            return {**real(*args), "peak_rss_kib": 1}

        err = io.StringIO()
        with mock.patch.object(c, "timed_side", lying), \
                contextlib.redirect_stderr(err):
            code, _, out = self.campaign([self.case])
        self.assertEqual(code, 3)
        self.assertIn("GNU time", err.getvalue())
        self.assertFalse((out / "RAPPORT.md").exists())

    def test_too_few_repeats_or_warmups_are_refused_at_input(self):
        for option in (("--repeats", "4"), ("--warmups", "0"),
                       ("--warmups", "-1")):
            with self.subTest(option), \
                    contextlib.redirect_stderr(io.StringIO()), \
                    self.assertRaises(SystemExit):
                c.main(["mesurer", "--out", str(self.root / "no"), *option])
            self.assertFalse((self.root / "no").exists())


if __name__ == "__main__":
    unittest.main()
