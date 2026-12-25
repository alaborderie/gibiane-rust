"""Tests of the report generator: regeneration, consistency, missing data, links."""
import io
import json
import lzma
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
from html.parser import HTMLParser
from pathlib import Path
from unittest import mock

import build

FILES = build.unpack(build.EVIDENCE / build.ARCHIVE)
INPUTS = build.load_inputs()
PAGE = build.build_page()
W4 = build.read_tree(build.W4_EVIDENCE)
W4_MANIFEST = INPUTS["wave4-manifest.json"]
W5 = build.read_tree(build.W5_EVIDENCE)
W5_MANIFEST = INPUTS["wave5-manifest.json"]
HISTORY = build.read_tree(build.W5_HISTORY)
SCALING = build.read_tree(build.SCALING_EVIDENCE)
SCALING_RAW = build.unpack(build.EVIDENCE / build.SCALING_RAW)
SCALING_MANIFEST = INPUTS["scaling-manifest.json"]
BENCH = build.read_tree(build.BENCH_EVIDENCE)
PHASE = build.read_tree(build.PHASE_EVIDENCE)
DYNE = build.read_tree(build.DYNE_EVIDENCE)
ORIGINALS = build.read_tree(build.DYNE_ORIGINAL)
DYNE_MANIFEST = INPUTS[build.DYNE_MANIFEST]
FOLDER = build.read_tree(build.INTEGRATION_EVIDENCE)
INTEGRATION = {
    **FOLDER,
    **{f"raw/{n}": d
       for n, d in build.unpack(build.INTEGRATION_EVIDENCE / build.INTEGRATION_ARCHIVE).items()},
}
THERMO = (build.THERMO_RESULTS.read_bytes(), build.THERMO_MANIFEST.read_bytes(),
          build.THERMO_NOTE.read_bytes(), INPUTS[build.INVENTORY_PHASE])
HHT = build.read_hht()
FINAL = build.read_tree(build.FINAL_EVIDENCE)
FINAL_BENCH = build.read_tree(build.FINAL_BENCH)


def result_name(case):
    return next(n for n in FILES if re.fullmatch(rf"wave3/[^/]+/{case}/result\.json", n))


class Links(HTMLParser):
    def __init__(self, page):
        super().__init__()
        self.links, self.ids, self.tags = [], set(), []
        self.feed(page)

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        self.tags.append(tag)
        self.links += [attrs[k] for k in ("href", "src") if k in attrs]
        if "id" in attrs:
            self.ids.add(attrs["id"])


class Regeneration(unittest.TestCase):
    def test_committed_page_is_current(self):
        self.assertEqual(build.PAPER.read_text(encoding="utf-8"), PAGE,
                         "lancer python3 report/build.py")

    def test_ingest_of_the_archived_files_reproduces_the_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            source, target = Path(tmp) / "source", Path(tmp) / "evidence"
            for name, data in FILES.items():
                (source / name).parent.mkdir(parents=True, exist_ok=True)
                (source / name).write_bytes(data)
            build.ingest(source, target)
            self.assertEqual(build.unpack(target / build.ARCHIVE), FILES)
            self.assertEqual(build.build_page(target), PAGE)


class IngestCommand(unittest.TestCase):
    """The documented command, run on a throwaway copy of what it reads."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root, self.source = Path(tmp.name) / "repo", Path(tmp.name) / "campaign"
        for part in ("report", "corpus", "benchmarks", "harness", "docs"):
            shutil.copytree(build.ROOT / part, self.root / part,
                            ignore=shutil.ignore_patterns("__pycache__"))
        shutil.copy(build.PAPER, self.root)
        for name, data in FILES.items():
            (self.source / name).parent.mkdir(parents=True, exist_ok=True)
            (self.source / name).write_bytes(data)
        self.evidence = self.root / "report" / "evidence"
        self.inputs = self.evidence / "inputs"

    def run_cli(self, *args):
        # -B: the parent's -B is not inherited, and bytecode written for benchmarks/ and
        # harness/ would change state() without build.py having written anything.
        return subprocess.run([sys.executable, "-B", "report/build.py", *args], cwd=self.root,
                              capture_output=True, text=True)

    def state(self):
        return {p: (p.read_bytes(), p.stat().st_mtime_ns) if p.is_file() else None
                for p in self.root.rglob("*")}

    def refused(self, message):
        # A sentinel shows that a refusal does not replace an existing archive.
        (self.evidence / build.ARCHIVE).write_bytes(b"previous archive")
        shutil.rmtree(self.evidence / build.READABLE, ignore_errors=True)
        before = self.state()
        run = self.run_cli("ingest", str(self.source))
        self.assertEqual(run.returncode, 1, run.stdout)
        self.assertIn(message, run.stderr)
        self.assertNotIn("archivés", run.stdout)
        self.assertEqual(self.state(), before)

    def test_normal_run_then_check(self):
        shutil.rmtree(self.evidence / build.READABLE)
        (self.evidence / build.ARCHIVE).unlink()
        for args in (("ingest", str(self.source)), ("--check",)):
            run = self.run_cli(*args)
            self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(build.unpack(self.evidence / build.ARCHIVE), FILES)

    def test_no_snapshots(self):
        shutil.rmtree(self.inputs)
        self.refused("entrée manquante")

    def test_one_missing_snapshot_is_not_taken_from_the_corpus(self):
        (self.inputs / "wave2-manifest.json").unlink()
        self.refused("entrée manquante")

    def test_current_corpus_manifest_in_place_of_the_snapshot(self):
        shutil.copy(self.root / "corpus" / "negative-cases" / "manifest.json",
                    self.inputs / "negative-manifest.json")
        self.refused("manifeste altéré : negative")

    def test_altered_inventory(self):
        (self.inputs / build.INVENTORY).write_bytes(b"{}")
        self.refused("inventaire altéré")

    def test_empty_wave4_manifest(self):
        (self.inputs / "wave4-manifest.json").write_bytes(b"{}")
        self.refused("manifeste W4")

    def test_altered_wave4_evidence(self):
        (self.root / build.W4_LINK / "rerun" / "run.log").write_bytes(b"")
        self.refused("preuves W4")

    def test_altered_wave5_evidence(self):
        log = self.root / build.W5_LINK / "results.json"
        log.write_bytes(log.read_bytes() + b"\n")
        self.refused("preuves W5")

    def test_altered_wave5_input(self):
        (self.root / build.W5_LINK / "inputs" / "cubes.dgibi").write_bytes(b"FIN ;\n")
        self.refused("preuves W5")

    def test_missing_historical_wave5_record(self):
        (self.root / build.W5_HISTORY_LINK / "results.json").unlink()
        self.refused("preuve historique W5")

    def test_altered_current_inventory_and_notices(self):
        for name, message in ((build.INVENTORY_NOW, "inventaire altéré"),
                              (build.NOTICES, "notices altérée")):
            path = self.inputs / name
            original = path.read_bytes()
            path.write_bytes(original + b" ")
            self.refused(message)
            path.write_bytes(original)

    def test_altered_scaling_evidence(self):
        log = self.root / build.SCALING_LINK / "results.json"
        log.write_bytes(log.read_bytes() + b"\n")
        self.refused("preuves scaling")

    def test_altered_or_missing_raw_scaling_archive(self):
        archive = self.evidence / build.SCALING_RAW
        archive.write_bytes(archive.read_bytes() + b"\0")
        self.refused("archive brute scaling")
        archive.unlink()
        self.refused("archive brute scaling")

    def test_altered_scaling_manifest(self):
        path = self.inputs / "scaling-manifest.json"
        path.write_bytes(path.read_bytes() + b" ")
        self.refused("manifeste altéré : scaling")

    def test_altered_or_missing_protocol_campaign(self):
        folder = self.root / build.BENCH_LINK
        for name in ("campagne/campaign.json", "campagne/journaux.tar.xz", "champs.json",
                     "README.md"):
            with self.subTest(name=name):
                original = (folder / name).read_bytes()
                (folder / name).write_bytes(original + b" ")
                self.refused("campagne 1.2")
                (folder / name).write_bytes(original)
        (folder / "campagne" / "RAPPORT.md").unlink()
        self.refused("campagne 1.2")

    def test_altered_phase_change_evidence_or_inventory(self):
        log = self.root / build.PHASE_LINK / "tests.log"
        original = log.read_bytes()
        log.write_bytes(original + b"\n")
        self.refused("preuves phase-change")
        log.write_bytes(original)
        path = self.inputs / build.INVENTORY_PHASE
        path.write_bytes(path.read_bytes() + b" ")
        self.refused("inventaire altéré : phase-change")

    def test_altered_dyne_evidence_program_or_manifest(self):
        for path, message in (
                (f"{build.DYNE_LINK}/evidence/corpus.tsv", "preuves DYNE"),
                (f"{build.DYNE_LINK}/evidence/PROVENANCE.md", "preuves DYNE"),
                (f"{build.DYNE_LINK}/original/first.dgibi", "programmes DYNE"),
                (f"{build.INTEGRATION_LINK}/PROVENANCE.md", "d'intégration"),
                (f"{build.INTEGRATION_LINK}/{build.INTEGRATION_ARCHIVE}", "d'intégration")):
            with self.subTest(path=path):
                original = (self.root / path).read_bytes()
                (self.root / path).write_bytes(original + b"\0")
                self.refused(message)
                (self.root / path).write_bytes(original)
        manifest = self.inputs / build.DYNE_MANIFEST
        manifest.write_bytes(manifest.read_bytes() + b" ")
        self.refused("manifeste altéré : newmark-dyne")

    def test_altered_or_missing_thermo_evidence(self):
        for path in (f"{build.THERMO_LINK}/evidence/results.json",
                     f"{build.THERMO_LINK}/manifest.json", build.THERMO_NOTE_LINK):
            with self.subTest(path=path):
                original = (self.root / path).read_bytes()
                (self.root / path).write_bytes(original + b" ")
                self.refused("preuve thermo-mécanique absente ou altérée")
                (self.root / path).unlink()
                self.refused("preuve thermo-mécanique absente ou altérée")
                (self.root / path).write_bytes(original)

    def test_altered_unified_replay_or_campaign(self):
        for folder, label, names in (
                (build.FINAL_LINK, "rejeu unifié", ("summary.json", "PROVENANCE.md", "SHA256SUMS",
                                                   "corpora/med.tsv", "gates/test.log", "raw.tar.xz")),
                (build.FINAL_BENCH_LINK, "campagne finale", (
                    "SHA256SUMS", "README.md", "v1/campaign.json",
                    "scaling-analytical/campaign.json", "scaling-analytical/champs.json"))):
            for name in names:
                with self.subTest(folder=folder, name=name):
                    path = self.root / folder / name
                    original = path.read_bytes()
                    path.write_bytes(original + b"\n")
                    self.refused_page(label)
                    path.write_bytes(original)
            with self.subTest(folder=folder, missing=names[0]):
                path = self.root / folder / names[1]
                original = path.read_bytes()
                path.unlink()
                self.refused_page(label)
                path.write_bytes(original)
            with self.subTest(folder=folder, unlisted=True):
                extra = self.root / folder / "extra.log"
                extra.write_bytes(b"")
                self.refused_page("non listés")
                extra.unlink()

    def test_altered_or_missing_final_inventory(self):
        path = self.inputs / build.INVENTORY_FINAL
        original = path.read_bytes()
        path.write_bytes(original.replace(b"not_implemented", b"verified_oracle", 1))
        self.refused_page("inventaire altéré : final")
        path.unlink()
        self.refused_page("entrée manquante")

    def test_a_rewritten_checksum_list_does_not_hide_a_change(self):
        folder = self.root / build.FINAL_LINK
        table = folder / "corpora" / "v1.tsv"
        old = build.sha(table.read_bytes())
        table.write_bytes(table.read_bytes().replace(b"\t77\tBLOCKED", b"\t0\tPASS"))
        sums = folder / "SHA256SUMS"
        sums.write_text(sums.read_text().replace(old, build.sha(table.read_bytes())))
        self.refused_page("SHA256SUMS diffère")

    def refused_page(self, message):
        """Neither command writes anything, and both exit 1."""
        before = self.state()
        for args in ((), ("--check",)):
            run = self.run_cli(*args)
            self.assertEqual(run.returncode, 1, run.stdout)
            self.assertIn(message, run.stderr)
        self.assertEqual(self.state(), before)

    def test_refused_build_keeps_the_page(self):
        (self.root / build.W5_LINK / "extra.log").write_bytes(b"")
        before = self.state()
        run = self.run_cli()
        self.assertEqual(run.returncode, 1, run.stdout)
        self.assertIn("preuves W5", run.stderr)
        self.assertEqual(self.state(), before)

    def test_altered_campaign(self):
        (self.source / "REPORT.md").write_bytes(b"42 PASS Cast3M")
        self.refused("empreinte fausse")


class Content(unittest.TestCase):
    def test_counts(self):
        data = build.analyze(FILES, INPUTS)
        cases = data["cases"]
        self.assertEqual(len(cases), 42)
        self.assertEqual(sum(c["negative"] for c in cases), 6)
        self.assertEqual(
            sum(c["stages"]["oracle_numeric_compare"] == "BLOCKED" for c in cases), 42)
        self.assertEqual(len({c["sha"] for c in cases if not c["negative"]}), 33)
        self.assertEqual((data["rust_passed"], data["rust_failed"], data["harness_tests"]),
                         (216, 0, 49))
        now = sum(build.analyze_inventory(INPUTS)["now"].values(), build.collections.Counter())
        self.assertEqual([now[s] for s in ("verified_analytical", "implemented_unverified",
                                           "not_implemented", "verified_oracle")],
                         [153, 41, 13, 0])
        total = sum(data["coverage"].values(), build.collections.Counter())
        self.assertEqual([total[s] for s in ("verified_analytical", "implemented_unverified",
                                             "not_implemented", "verified_oracle")],
                         [151, 41, 15, 0])

    def test_wave4_counts_deviations_and_sensitivity(self):
        w4 = build.analyze_w4(W4, W4_MANIFEST)
        self.assertEqual((len(w4["cases"]), len(w4["values"]), len(w4["witnesses"])),
                         (15, 210, 12))
        self.assertLess(max(v["diff"] / abs(v["ref"]) for v in w4["values"] if v["ref"]), 2e-13)
        ratios = {x["case"]: round(x["measured"], 9) for x in w4["witnesses"]}
        self.assertEqual([ratios[f"w4_{n}"] for n in (
            "bar_section", "beam_amplitude", "beam_sign", "bar_zero", "thermal_conductivity")],
            [0.4, 2.5, -1, 0, 3.2])
        for x in w4["witnesses"]:
            self.assertAlmostEqual(x["measured"], x["expected"], places=9)

    def test_wave5_counts_each_input_once(self):
        w5 = build.analyze_w5(W5, W5_MANIFEST, HISTORY)
        self.assertEqual((len(w5["cases"]), len(w5["values"]), len(w5["runs"])), (10, 32, 4))
        got = {(v["case"], v["label"], v["index"]): v["engine"] for v in w5["values"]}
        self.assertEqual([got[k] for k in (("mixed", "MIXTE", 0), ("slit", "RESULT", 0),
                                           ("cubes", "FLUX", 0), ("cubes", "ERREUR", 0),
                                           ("te10_source_volumique", "QTOT", 0))],
                         [14, 17, 1, 2.66454e-15, -200])

    def test_partial_notices_are_not_extrapolated(self):
        notices = build.analyze_inventory(INPUTS)["notices"]
        self.assertEqual(notices["observed_notice_names"], 46)
        self.assertIsNone(notices["official_notice_total"])

    def test_known_values_and_limits_are_on_the_page(self):
        for needle in ("36/36", "0/42", "Diagnostic inadapté", "operande en trop",
                       "les cas W4, ajoutés", "DYNE", "33 entrées distinctes",
                       "aucune extrapolation", "passe séparée", "dirty: true", "sont des nœuds",
                       "non ajoutées", "ZZNOOPER", "reste un refus générique",
                       "n'ouvre aucun de ces chemins",
                       "46 noms de notices", "aucune extrapolation n'en est tirée",
                       "W5 compte 10 entrées, pas 40", "nœud courbe", "en simulation seulement",
                       "Aucun résultat de performance comparatif",
                       "aucune valeur calculée", "N=4096 n'est pas testé", "dirty: true",
                       "aucune conclusion de performance", "zéro valeur d'oracle",
                       "Cast3M n'a jamais été lancé", "840 valeurs", "26 ratios",
                       "10,64 à 11,22", "Elle n'est pas vérifiable", "65 mesures",
                       "archivé après coup"):
            self.assertIn(needle, PAGE)


class Offline(unittest.TestCase):
    def test_links_resolve_locally(self):
        page = Links(PAGE)
        self.assertGreater(len(page.links), 60)
        for link in page.links:
            if link.startswith("#"):
                self.assertIn(link[1:], page.ids)
            else:
                self.assertNotRegex(link, r"^(/|[a-z]+:)", "lien non relatif")
                self.assertNotIn("..", link)
                self.assertTrue((build.ROOT / link).is_file(), link)

    def test_page_is_standalone(self):
        page = Links(PAGE)
        self.assertNotIn("script", page.tags)
        self.assertNotIn("link", page.tags)
        self.assertEqual(page.tags.count("svg"), 19)
        self.assertNotRegex(PAGE, r"url\(|@import|/home/|\.t3/")


class Thermo(unittest.TestCase):
    def refused(self, message, results=THERMO[0], manifest=THERMO[1], note=THERMO[2],
                inventory=THERMO[3]):
        with self.assertRaisesRegex(build.EvidenceError, message):
            build.analyze_thermo(results, manifest, note, inventory)

    def edited(self, change):
        data = json.loads(THERMO[0])
        change(data)
        return json.dumps(data).encode()

    def case(self, data, cid):
        return next(c for c in data["cases"] if c["id"] == cid)

    def test_recomposed_verdicts_stops_and_series(self):
        thermo = build.analyze_thermo(*THERMO)
        self.assertEqual((len(thermo["cases"]), thermo["passed"], thermo["measured"]), (48, 330, 333))
        self.assertEqual(thermo["failed"], ["p_history_tref50", "p_plastic", "p_plastic_sub4"])
        self.assertEqual([s["bound"] for s in thermo["stops"]], [1.2509765625, 1.250244140625])
        self.assertEqual([g[2] for g in thermo["groups"]], [22, 7, 11, 8])
        self.assertEqual(len(thermo["convergence"]), 7)
        for needle in ("état historique au commit 8bd002c", "45/48", "330/333", "1,2509765625",
                       "1,250244140625", "ne démontre pas cette antériorité", "Aucune promotion",
                       "48 sur 48"):
            self.assertIn(needle, PAGE)

    def test_non_strict_json(self):
        for token in (b"Infinity", b"NaN", b"1e999"):
            with self.subTest(token=token):
                self.refused("JSON non strict",
                             results=THERMO[0].replace(b"720000.0", token, 1))
        self.refused("JSON non strict",
                     results=THERMO[0].replace(b'{"git":', b'{"git":1,"git":', 1))

    def test_altered_values_and_verdicts(self):
        def repair(data):
            self.case(data, "p_history_tref50")["values"]["r0"][2] = "PASS"

        def moved(data):
            self.case(data, "d_cube")["values"]["ux"][0] *= 1.1

        def drop(data):
            del self.case(data, "d_cube")["values"]["ux"]

        def missing(data):
            data["cases"].pop()

        def claim(data):
            self.case(data, "d_cube")["oracle"] = "pass"

        def other_engine(data):
            data["engine"]["sha256"] = "0" * 64

        def series(data):
            data["invariants"][0]["errors"][0] *= 2

        def refusal(data):
            data["refusals"][0]["diagnostic"] = []

        for change, message in ((repair, "verdict faux"), (moved, "verdict faux"),
                                (drop, "grandeurs manquantes"), (missing, "48 cas"),
                                (claim, "oracle non bloqué"), (other_engine, "binaire"),
                                (series, "série de raffinement fausse"), (refusal, "refus faux")):
            with self.subTest(change=change.__name__):
                self.refused(message, results=self.edited(change))

    def test_every_series_keeps_its_exact_length(self):
        count = len(json.loads(THERMO[0])["invariants"])
        for index in range(count):
            for key in ("errors", "ratios"):
                for name, alter in (("empty", lambda x: []), ("short", lambda x: x[:-1]),
                                    ("long", lambda x: x + x[-1:])):
                    def change(data):
                        series = data["invariants"][index]
                        series[key] = alter(series[key])

                    with self.subTest(series=index, key=key, change=name):
                        self.refused("série de raffinement fausse", results=self.edited(change))

    def test_manifest_note_and_inventory(self):
        self.refused("manifeste altéré", manifest=THERMO[1] + b" ")
        self.refused("note thermo-mécanique", note=THERMO[2].replace(b"1,25097", b"1,25"))
        inventory = json.loads(THERMO[3])
        for item in inventory["items"]:
            if item["id"] == build.THERMO_ITEMS[0]:
                item["status"] = "verified_analytical"
        self.refused("promu", inventory=json.dumps(inventory).encode())


class Hht(unittest.TestCase):
    RESULTS = "corpus/hht/evidence/results.tsv"
    ORACLE = "corpus/hht/evidence/oracle.tsv"
    SUMS = "corpus/hht/evidence/SHA256SUMS"
    RUN = "corpus/hht-coupled/evidence/run2.tsv"
    FIRST = "corpus/hht-coupled/evidence/run1-metric-names.tsv"

    def changed(self, name, old, new):
        """One replacement, with the scalar checksum list kept in step."""
        files = {**HHT, name: HHT[name].replace(old, new, 1)}
        self.assertNotEqual(files[name], HHT[name])
        if name.startswith("corpus/hht/evidence/"):
            files[self.SUMS] = HHT[self.SUMS].replace(build.sha(HHT[name]).encode(),
                                                      build.sha(files[name]).encode())
        return files

    def row(self, name, start):
        return next(x for x in HHT[name].split(b"\n") if x.startswith(start))

    def refused(self, message, files):
        with self.assertRaisesRegex(build.EvidenceError, message):
            build.analyze_hht(files)

    def test_counts_orders_and_limits(self):
        hht = build.analyze_hht(HHT)
        self.assertEqual((hht["scalar"], hht["scalar_refused"], hht["coupled"],
                          hht["coupled_refused"], hht["lost"]), (37, 7, 31, 4, 27))
        order = {(s["unknowns"], round(s["alpha"], 2), s["grid"]): s["orders"][-1]
                 for s in hht["convergence"]}
        self.assertAlmostEqual(order[1, -0.1, "uni"][3], 2.0, delta=0.05)
        self.assertLess(order[1, -0.1, "uni"][2], 1.6)
        self.assertLess(order[3, -0.33, "alt"][1], 1.5)
        self.assertAlmostEqual(order[3, 0, "alt"][1], 2.0, delta=0.1)
        self.assertAlmostEqual(hht["light"]["trapezoidal"], -36.2069, places=4)
        sliver = hht["saved"]["rows"][1]
        self.assertAlmostEqual(sliver["gap"][1], -1.17, delta=5e-3)
        for needle in ("Figure 15", "1,10 %", "-36,2069", "13,7931", "155/207",
                       "n'est pas recalculé ici", "rien n'établit que Cast3M lise",
                       "ne vérifie pas cette antériorité", "68 comparaisons"):
            self.assertIn(needle, PAGE)

    def test_saved_instant_note_states_tolerance_and_nodes(self):
        self.assertIn("<code>1e-9</code> relatif au plus", PAGE)
        self.assertNotIn("à moins de", PAGE)
        self.assertIn("laisse 21 instants", PAGE)
        self.assertIn("en donne 22", PAGE)
        self.assertIn("réaction r au nœud A", PAGE)

    def test_altered_scalar_evidence(self):
        light = self.row(self.RESULTS, b"hht_light_a000\t")
        value = light.split(b"\t")
        moved = b"\t".join([*value[:3], b"1.8", *value[4:]])
        other = b"\t".join([*value[:4], b"1.8", *value[5:]])
        self.refused("empreinte fausse", {**HHT, self.RESULTS: HHT[self.RESULTS] + b"\n"})
        for message, name, old, new in (
                ("hors tolérance", self.RESULTS, light, moved),
                ("référence HHT", self.RESULTS, light, other),
                ("non PASS", self.RESULTS, light, light[:-4] + b"FAIL"),
                ("manquantes ou en trop", self.RESULTS, light + b"\n", b""),
                ("diagnostic attendu", self.RESULTS, b"HHT : alpha = 0.01", b"alpha = 0.01"),
                ("oracle HHT", self.ORACLE, b"\t77\t", b"\t0\t"),
                ("37 entrées", "corpus/hht/manifest.json", b'"expected_error": true',
                 b'"expected_error": false'),
                ("entrée HHT altérée", "corpus/hht/hht_free_a010.dgibi", b"400", b"401")):
            with self.subTest(message=message):
                self.refused(message, self.changed(name, old, new))

    def test_altered_coupled_evidence_and_note(self):
        row = self.row(self.RUN, b"hc_free_a010\t")
        cells = row.split(b"\t")
        cell = lambda i, value: b"\t".join([*cells[:i], value, *cells[i + 1:]])
        for message, name, old, new in (
                ("verdict HHT", self.RUN, row, cell(8, b"1")),
                ("oracle HHT", self.RUN, row, cell(2, b"0")),
                ("comparaisons HHT", self.RUN, row, cell(9, b"2.0")),
                ("manquants ou en trop", self.RUN, row + b"\n", b""),
                ("provenance HHT couplée", self.RUN, build.HHT_BINARY_SHA.encode(), b"0" * 64),
                ("diagnostic attendu", self.RUN, b"TEMPS_CALCULES doit", b"la liste doit"),
                ("première exécution", self.FIRST, b"PASS\tFAIL\tBLOCKED", b"PASS\tPASS\tBLOCKED"),
                ("tableau d'ordres", "docs/hht-coupled.md", b"| Grille |", b"| Maillage |"),
                ("31 entrées", "corpus/hht-coupled/manifest.json", b'"expected_error": true',
                 b'"expected_error": false')):
            with self.subTest(message=message):
                self.refused(message, self.changed(name, old, new))

    def test_the_pin_covers_decks_verifiers_and_notes(self):
        for name in ("corpus/hht/closed_forms.py", "docs/hht.md", "corpus/hht-coupled/hc_free_a010.dgibi"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                for path, data in HHT.items():
                    target = Path(tmp) / path
                    target.parent.mkdir(parents=True, exist_ok=True)
                    target.write_bytes(data + b"\n" if path == name else data)
                with self.assertRaisesRegex(build.EvidenceError, "preuves HHT"):
                    build.render_verified(FILES, INPUTS, hht_root=Path(tmp))

    def test_only_the_hht_item_is_promoted(self):
        self.assertEqual(build.hht_inventory(INPUTS), {"total": 207, "analytical": 155, "oracle": 0})
        for item, status, message in (("dynamics.HHT", "verified_oracle", "autre changement"),
                                      ("dynamics.MASS", "failed", "autre changement")):
            data = json.loads(INPUTS[build.INVENTORY_HHT])
            next(i for i in data["items"] if i["id"] == item)["status"] = status
            raw = json.dumps(data).encode()
            with self.subTest(item=item):
                with self.assertRaisesRegex(build.EvidenceError, "inventaire altéré"):
                    build.hht_inventory({**INPUTS, build.INVENTORY_HHT: raw})
                with mock.patch.object(build, "INVENTORY_HHT_SHA", build.sha(raw)):
                    with self.assertRaisesRegex(build.EvidenceError, message):
                        build.hht_inventory({**INPUTS, build.INVENTORY_HHT: raw})


class BadEvidence(unittest.TestCase):
    def refused(self, message, files=FILES, inputs=INPUTS):
        with self.assertRaisesRegex(build.EvidenceError, message):
            build.analyze(files, inputs)

    def edited(self, case, change):
        name = result_name(case)
        result = json.loads(FILES[name])
        change(result)
        return {**FILES, name: json.dumps(result).encode()}

    def test_altered_missing_or_extra_file(self):
        with self.assertRaisesRegex(build.EvidenceError, "empreinte fausse"):
            build.verify_sums({**FILES, "REPORT.md": b"42 PASS Cast3M"})
        for files in ({n: d for n, d in FILES.items() if n != "run.sh"},
                      {**FILES, "extra.log": b""}):
            with self.assertRaisesRegex(build.EvidenceError, "manquants"):
                build.verify_sums(files)

    def test_rewritten_checksum_list(self):
        with self.assertRaisesRegex(build.EvidenceError, "SHA256SUMS"):
            build.verify_sums({**FILES, "SHA256SUMS": FILES["SHA256SUMS"] + b"\n"})

    def test_missing_case(self):
        self.refused("manquant",
                     {n: d for n, d in FILES.items() if n != result_name("dynamics_bar_step")})

    def test_missing_repeat(self):
        self.refused("répétitions", self.edited("plastic_bar_von_mises",
                                               lambda r: r["repeat_results"].pop()))

    def test_missing_metric(self):
        def drop(result):
            for repeat in result["repeat_results"]:
                repeat["checks"] = [c for c in repeat["checks"] if c["metric"] != "eps_p"]
        self.refused("métrique manquante", self.edited("plastic_bar_von_mises", drop))

    def test_value_outside_tolerance(self):
        def move(result):
            for repeat in result["repeat_results"]:
                for check in repeat["checks"]:
                    if check["metric"] == "eps_p" and "left" in check:
                        check["left"] *= 1.01
        self.refused("hors tolérance", self.edited("plastic_bar_von_mises", move))

    def test_oracle_pass_cannot_be_claimed(self):
        def claim(result):
            for repeat in result["repeat_results"]:
                for check in repeat["checks"]:
                    check["status"] = "PASS"
        self.refused("oracle non bloqué", self.edited("plastic_bar_von_mises", claim))

    def test_inputs_from_another_revision(self):
        for name, message in (("wave3-manifest.json", "manifeste"),
                              (build.INVENTORY, "inventaire")):
            self.refused(message, inputs={**INPUTS, name: INPUTS[name] + b" "})


class BadWave4(unittest.TestCase):
    CASE = "w4_beam_amplitude"

    def refused(self, message, files=W4, manifest=W4_MANIFEST):
        with self.assertRaisesRegex(build.EvidenceError, message):
            build.analyze_w4(files, manifest)

    def name(self, pattern):
        return next(n for n in W4 if re.fullmatch(pattern, n))

    def edited(self, change, case=CASE):
        name = self.name(rf"rerun/harness/[^/]+/{case}/result\.json")
        result = json.loads(W4[name])
        change(result)
        return {**W4, name: json.dumps(result).encode()}

    def test_the_pinned_tree_refuses_any_change(self):
        build.verify_tree(W4)
        for files in ({**W4, "rerun/run.log": W4["rerun/run.log"] + b"\n"},
                      {n: d for n, d in W4.items() if n != "rerun/run.log"},
                      {**W4, "rerun/extra.log": b""}):
            with self.assertRaisesRegex(build.EvidenceError, "altérées"):
                build.verify_tree(files)

    def test_missing_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(build.EvidenceError, "manquantes"):
                build.build_page(w4_evidence=Path(tmp) / "absent")

    def test_altered_input(self):
        name = self.name(rf"rerun/harness/[^/]+/{self.CASE}/{self.CASE}\.dgibi")
        self.refused("empreinte d'entrée", {**W4, name: W4[name] + b"\n"})
        self.refused("entrée copiée", {n: d for n, d in W4.items() if n != name})

    def test_missing_case(self):
        name = self.name(rf"rerun/harness/[^/]+/{self.CASE}/result\.json")
        self.refused("cas manquants", {n: d for n, d in W4.items() if n != name})

    def test_wrong_value(self):
        def move(result):
            result["runs"]["engine"]["metrics"]["w_mid"] *= 1.01
        # The control run no longer agrees with the altered one.
        self.refused("contrôle donne d'autres valeurs", self.edited(move))

    def test_ignored_parameter_in_both_runs(self):
        files = dict(W4)
        for prefix in ("rerun/", ""):
            def result(case):
                name = self.name(rf"{prefix}harness/[^/]+/{case}/result\.json")
                return name, json.loads(W4[name])
            _, base = result("w4_beam_base")
            name, variant = result(self.CASE)
            variant["runs"]["engine"]["metrics"]["w_mid"] = base["runs"]["engine"]["metrics"]["w_mid"]
            files[name] = json.dumps(variant).encode()
        self.refused("hors tolérance", files)

    def test_oracle_pass_cannot_be_claimed(self):
        def claim(result):
            for check in result["checks"]:
                check["status"] = "PASS"
        self.refused("oracle non bloqué", self.edited(claim))

    def test_log_that_contradicts_the_recomputation(self):
        self.refused("fields-engine.log", {**W4, "rerun/fields-engine.log": b"PASS\n"})

    def test_manifest_from_another_revision(self):
        self.refused("manifeste", manifest=W4_MANIFEST + b" ")


class BadWave5(unittest.TestCase):
    def refused(self, message, files=W5, manifest=W5_MANIFEST, history=HISTORY):
        with self.assertRaisesRegex(build.EvidenceError, message):
            build.analyze_w5(files, manifest, history)

    def edited(self, change):
        report = json.loads(W5["results.json"])
        change(report, {r["id"]: r for r in report["records"]})
        return {**W5, "results.json": json.dumps(report).encode()}

    def output(self, case, old, new):
        def change(report, records):
            run = records[case]["engine"]
            self.assertIn(old, run["stdout"])
            run["stdout"] = run["stdout"].replace(old, new)
        return self.edited(change)

    def test_the_pinned_tree_refuses_any_change(self):
        build.verify_tree(W5, build.W5_SHA, "W5")
        for files in ({**W5, "results.json": W5["results.json"] + b"\n"},
                      {n: d for n, d in W5.items() if n != "provenance.json"},
                      {**W5, "extra.log": b""}):
            with self.assertRaisesRegex(build.EvidenceError, "W5"):
                build.verify_tree(files, build.W5_SHA, "W5")

    def test_missing_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(build.EvidenceError, "preuves W5"):
                build.build_page(w5_evidence=Path(tmp) / "absent")

    def test_altered_or_missing_input(self):
        name = "inputs/mixed.dgibi"
        self.refused("entrée W5", {**W5, name: W5[name] + b"\n"})
        self.refused("entrée W5", {n: d for n, d in W5.items() if n != name})

    def test_record_of_other_bytes(self):
        self.refused("empreinte d'entrée", self.edited(
            lambda report, records: records["slit"].update(input_sha256="0" * 64)))

    def test_missing_or_duplicated_case(self):
        for change in (lambda report, records: report["records"].pop(),
                       lambda report, records: report["records"].append(records["mixed"])):
            self.refused("manquants ou en double", self.edited(change))

    def test_wrong_values(self):
        for case, old, new in (("mixed", "MIXTE 14 6", "MIXTE 17 8"),
                               ("cubes", "FLUX 1.00000E+00", "FLUX -1.00000E+00"),
                               ("cubes", "2.66454E-15", "2.66454E-05"),
                               ("te10_source_volumique", "8.66667E+01", "8.66767E+01")):
            with self.subTest(case=case, new=new):
                self.refused("hors tolérance", self.output(case, old, new))
        self.refused("valeur W5 manquante", self.output("curve", "RESULT 14 6", "RESULT 14"))

    def test_altered_refusal(self):
        for old, new in (("ligne 8", "ligne 7"), ("6 et 14", "6 et 12")):
            self.refused("refus W5", self.output("rival", old, new))

    def test_oracle_or_compatibility_cannot_be_claimed(self):
        self.refused("oracle non bloqué", self.edited(
            lambda report, records: records["mixed"]["oracle"].update(verdict="PASS")))
        self.refused("compatibilité", self.edited(
            lambda report, records: report.update(compatibility_claimed=1)))

    def test_other_engine_or_dirty_tree(self):
        for key, value, message in (("engine_base", "e940995", "commit W5"),
                                    ("harness_dirty", True, "commit W5"),
                                    ("binary_sha256", "0" * 64, "binaire W5"),
                                    ("manifest_sha256", "0" * 64, "manifeste")):
            self.refused(message, self.edited(
                lambda report, records: report["versions"].update({key: value})))

    def test_simulation_cannot_pass_for_the_oracle(self):
        name = "simulated-oracle/cubes.result.json"
        claim = W5[name].replace(b'"oracle_verified": false', b'"oracle_verified": true')
        self.assertNotEqual(claim, W5[name])
        self.refused("simulation", {**W5, name: claim})

    def test_history_cannot_be_overwritten(self):
        self.refused("preuve historique W5",
                     history={**HISTORY, "results.json": W5["results.json"]})


class Scaling(unittest.TestCase):
    CASE = "beam_cantilever_n01024"

    def refused(self, message, committed=SCALING, raw=SCALING_RAW, manifest=SCALING_MANIFEST):
        with self.assertRaisesRegex(build.EvidenceError, message):
            build.analyze_scaling(committed, raw, manifest)

    def name(self, file, case=CASE):
        return next(n for n in SCALING_RAW if n.endswith(f"/{case}/{file}"))

    def edited(self, change):
        name = self.name("result.json")
        record = json.loads(SCALING_RAW[name])
        change(record)
        return {**SCALING_RAW, name: json.dumps(record).encode()}

    def moved(self, metric, factor):
        """The same wrong value in result.json and in the printed output."""
        value = json.loads(SCALING_RAW[self.name("result.json")])["runs"]["engine"]["metrics"][metric]
        files = self.edited(lambda r: r["runs"]["engine"]["metrics"].update({metric: value * factor}))
        log = self.name("engine.stdout.log")
        files[log], count = re.subn(rf"(GBM {metric} =\s+)\S+".encode(),
                                    lambda m: m[1] + repr(value * factor).encode(), files[log])
        self.assertEqual(count, 1)
        return files

    def test_counts_mesh_and_deviations(self):
        data = build.analyze_scaling(SCALING, SCALING_RAW, SCALING_MANIFEST)
        self.assertEqual((len(data["cases"]), len(data["values"])), (13, 202))
        got = {(v["case"], v["name"]): v for v in data["values"]}
        self.assertEqual([got["thermal_1d_n16384", k]["engine"] for k in ("n_el", "n_no")],
                         [16384, 32770])
        tip = got["bar_axial_n16384", "u_tip"]
        self.assertEqual(tip["diff"], abs(tip["engine"] - 1e4 * 2 / (210e9 * 0.01)))
        self.assertLess(max(v["ratio"] for v in data["values"]), 0.12)

    def test_atol_dominates_the_quarter_deflection(self):
        # README figures: +0.19 % passes although rtol alone is 0.0158 %.
        self.assertTrue(build.analyze_scaling(SCALING, self.moved("w_q1", 1.0019),
                                              SCALING_MANIFEST))
        self.refused("hors tolérance", raw=self.moved("w_q1", 1.0021))

    def test_raw_run_that_contradicts_itself_or_the_verdicts(self):
        self.refused("sortie brute contredite", raw=self.edited(
            lambda r: r["runs"]["engine"]["metrics"].update(w_tip=1.0)))
        self.refused("relevé versionné", raw=self.edited(
            lambda r: r["timing"]["engine"]["samples"][0].update(wall_time_s=1.0)))
        self.refused("oracle non bloqué", raw=self.edited(
            lambda r: r["runs"]["oracle"].update(runner_exit_code=0)))
        self.refused("NBEL", raw=self.moved("n_el", 2))
        name = self.name(f"{self.CASE}.dgibi")
        self.refused("empreinte d'entrée", raw={**SCALING_RAW, name: b"FIN ;\n"})
        self.refused("fichier brut manquant",
                     raw={n: d for n, d in SCALING_RAW.items() if n != name})
        record = self.name("result.json")
        self.refused("cas manquants", raw={n: d for n, d in SCALING_RAW.items() if n != record})


class Bench(unittest.TestCase):
    """The semantic checks, behind the tree pin: each alteration is re-checksummed."""

    def refused(self, message, files):
        with self.assertRaisesRegex(build.EvidenceError, message):
            build.analyze_bench(files, SCALING_MANIFEST)

    def resummed(self, changes):
        files = {**BENCH, **changes}
        files["SHA256SUMS"] = "".join(
            f"{build.sha(files[n])}  {n}\n" for n in (
                "campagne/campaign.json", "campagne/journaux.tar.xz",
                "campagne/RAPPORT.md", "champs.json")).encode()
        return files

    def edited(self, name, change):
        value = json.loads(BENCH[name])
        change(value)
        return self.resummed({name: json.dumps(value).encode()})

    def test_counts_statistics_and_refused_ratios(self):
        data = build.analyze_bench(BENCH, SCALING_MANIFEST)
        self.assertEqual(
            [data[k] for k in ("rows", "warmups", "checked", "ratios")], [78, 13, 840, 26])
        self.assertEqual([round(v, 2) for v in data["loads"]], [10.64, 11.22])
        rows = data["run"]["echantillons"]
        walls = sorted(r["rust"]["wall_time_s"] for r in rows
                       if r["cas"] == "bar_axial_n16384" and not r["echauffement"])
        stats = next(e for e in data["results"] if e["cas"] == "bar_axial_n16384")
        self.assertEqual(
            [stats["mesures"]["wall_time_s"]["rust"][k] for k in ("n", "min", "mediane", "max")],
            [5, walls[0], walls[2], walls[4]])

    def test_the_evidence_passes_the_full_check_with_git(self):
        path = build.BENCH_EVIDENCE / "campagne" / "campaign.json"
        build.integrity.load(path)

    def test_checksum_list(self):
        self.refused("SHA256SUMS", {**BENCH, "champs.json": BENCH["champs.json"] + b"\n"})
        self.refused("manquant", {n: d for n, d in BENCH.items() if n != "champs.json"})

    def test_contradictions_survive_new_checksums(self):
        campaign = "campagne/campaign.json"
        report = BENCH["campagne/RAPPORT.md"]
        self.refused("RAPPORT.md", self.resummed(
            {"campagne/RAPPORT.md": report.replace(b"0.2529", b"0.1529")}))
        self.refused("champs.json", self.edited(
            "champs.json", lambda c: c["cas"]["bar_axial_n00064"]["rust"].update(references=11)))
        self.refused("copie journalisée", self.edited(
            campaign, lambda c: c["echantillons"][20]["rust"].update(wall_time_s=0.001)))
        self.refused("copie journalisée", self.edited(
            campaign, lambda c: c["environnement"]["git"].update(commit="0" * 40)))
        self.refused("incohérente", self.edited(
            campaign, lambda c: c["echantillons"].pop()))
        self.refused("incohérente", self.edited(
            campaign, lambda c: c["echantillons"][0]["cast3m"].update(statut="OK")))


class PhaseChange(unittest.TestCase):
    """The semantic checks, behind the tree pin."""

    def name(self, case, file):
        return next(n for n in PHASE if n.startswith("harness/") and n.endswith(f"/{case}/{file}"))

    def refused(self, message, files):
        with self.assertRaisesRegex(build.EvidenceError, message):
            build.analyze_phase(files)

    def edited(self, case, change):
        name = self.name(case, "result.json")
        result = json.loads(PHASE[name])
        change(result)
        return {**PHASE, name: json.dumps(result).encode()}

    def test_counts_values_and_convergence(self):
        data = build.analyze_phase(PHASE)
        self.assertEqual((len(data["cases"]), sum(c["negative"] for c in data["cases"])), (12, 5))
        self.assertEqual([s["n"] for s in data["stefan"]], [20, 40, 80])
        self.assertAlmostEqual(data["stefan"][0]["diff"], 0.004757232916768106, places=12)
        for case in data["cases"]:
            for value in case["values"]:
                if case["kind"] == "phase_uniform":
                    self.assertLess(value["diff"], 1e-9)
        self.assertEqual(build.phase_inventory(INPUTS),
                         {"total": 207, "was": "not_implemented", "analytical": 154, "oracle": 0})

    def test_the_pinned_tree_refuses_any_change(self):
        build.verify_tree(PHASE, build.PHASE_SHA, "phase-change")
        for files in ({**PHASE, "tests.log": PHASE["tests.log"] + b"\n"},
                      {n: d for n, d in PHASE.items() if n != "run.sh"},
                      {**PHASE, "extra.log": b""}):
            with self.assertRaisesRegex(build.EvidenceError, "phase-change"):
                build.verify_tree(files, build.PHASE_SHA, "phase-change")

    def test_altered_value_input_refusal_or_oracle(self):
        log = self.name("pc_stefan_n80", "engine.stdout.log")
        moved, count = re.subn(rb"(GBM tq =\s+)\S+", rb"\g<1>0.9E+00", PHASE[log])
        self.assertEqual(count, 1)
        self.refused("hors tolérance", {**PHASE, log: moved})
        name = self.name("pc_melt", "pc_melt.dgibi")
        self.refused("empreinte d'entrée", {**PHASE, name: PHASE[name] + b"\n"})
        self.refused("refus phase-change", {**PHASE, self.name("neg_pc_no_qlat", "engine.stdout.log"): b""})
        self.refused("oracle non bloqué", self.edited(
            "pc_melt", lambda r: r["stages"].update(oracle_numeric_compare="PASS")))
        self.refused("manifeste altéré", {**PHASE, "manifest.json": PHASE["manifest.json"] + b" "})
        self.refused("manquants", {n: d for n, d in PHASE.items()
                                   if n != self.name("pc_freeze", "result.json")})


class Dyne(unittest.TestCase):
    def analyze(self, committed=DYNE, originals=ORIGINALS, integration=INTEGRATION,
                manifest=DYNE_MANIFEST):
        return build.analyze_dyne(committed, originals, integration, manifest,
                                  INPUTS["wave5-manifest.json"])

    def refused(self, message, **changed):
        with self.assertRaisesRegex(build.EvidenceError, message):
            self.analyze(**changed)

    def retabled(self, name, old, new):
        """A changed table whose checksum list was rewritten to match."""
        self.assertIn(old, DYNE[name])
        files = {**DYNE, name: DYNE[name].replace(old, new, 1)}
        files["SHA256SUMS"] = DYNE["SHA256SUMS"].replace(
            build.sha(DYNE[name]).encode(), build.sha(files[name]).encode())
        return files

    def resealed(self, name, change):
        """A changed member of the archive with a matching list and a moved pin."""
        files = {**INTEGRATION, f"raw/{name}": change(INTEGRATION[f"raw/{name}"])}
        self.assertNotEqual(files[f"raw/{name}"], INTEGRATION[f"raw/{name}"])
        files["SHA256SUMS"] = INTEGRATION["SHA256SUMS"].replace(
            build.sha(INTEGRATION[f"raw/{name}"]).encode(),
            build.sha(files[f"raw/{name}"]).encode())
        pin = mock.patch.object(build, "INTEGRATION_SUMS_SHA", build.sha(files["SHA256SUMS"]))
        pin.start()
        self.addCleanup(pin.stop)
        return files

    def member(self, pattern):
        return next(n[4:] for n in INTEGRATION if re.fullmatch("raw/" + pattern, n))

    def test_counts_and_before_after_values(self):
        data = self.analyze()
        self.assertEqual((data["analytic"], data["negative"], len(data["programs"])), (14, 4, 7))
        first = data["programs"][0]
        self.assertEqual((first["avant"]["values"], first["apres"]["values"], first["refs"]),
                         ([0.734609], [1.72414], [1.7241379310342664]))
        self.assertEqual(len(data["light"]), 10)
        metrics = data["metrics"]
        missing = [m for m in metrics if m["avant"] is None]
        off = [m for m in metrics if m["avant"] is not None
               and not build.within(m["avant"], m["ref"]["value"], m["ref"])]
        self.assertEqual((len(metrics), len(missing), len(off)), (101, 45, 22))
        for needle in ("Figure 13", "0,734609", "1,72414", "tirages", "aucun résultat"):
            self.assertIn(needle, PAGE)

    def test_the_tables_are_checked_beyond_their_pin(self):
        self.refused("empreinte fausse", committed={**DYNE, "corpus.tsv": DYNE["corpus.tsv"] + b"\n"})
        self.refused("écart de corpus.tsv", committed=self.retabled(
            "corpus.tsv", b"\t1.724609375\t", b"\t1.72413793\t"))
        self.refused("diffère du relevé", committed=self.retabled(
            "original.tsv", b"apres\t0\tU1 U2 U3 1.72414E+00", b"apres\t0\tU1 U2 U3 7.34609E-01"))
        self.refused("empreinte fausse",
                     originals={**ORIGINALS, "first.dgibi": b"FIN ;\n"})

    def test_the_integration_archive_is_checked_beyond_its_pin(self):
        log = self.member(r"newmark-dyne/harness/[^/]+/nd_light_modal/engine\.stdout\.log")
        self.refused("empreinte fausse", integration={**INTEGRATION, f"raw/{log}": b""})
        self.refused("manquants", integration={**INTEGRATION, "raw/extra.py": b""})
        self.refused("SHA256SUMS", integration={
            **INTEGRATION, "SHA256SUMS": INTEGRATION["SHA256SUMS"] + b"\n"})
        self.refused("sortie brute contredite", integration=self.resealed(
            log, lambda d: d.replace(b"0.172413793103427E+01", b"0.734609000000000E+00")))
        self.refused("commit ou état", integration=self.resealed(
            "head.txt", lambda d: b"0" * 40 + b"\n"))
        self.refused("oracle en premier", integration=self.resealed(
            "newmark-dyne/oracle-first.tsv", lambda d: d.replace(b"\t77\t", b"\t0\t", 1)))
        self.refused("champs W4", integration=self.resealed(
            "wave4-fields/fields-engine.log", lambda d: d.replace(b"failures=0", b"failures=1")))
        self.refused("W5 sur af09dce", integration=self.resealed(
            "w5-current/results.json",
            lambda d: d.replace(b'"compatibility_claimed": 0', b'"compatibility_claimed": 1')))

    def test_archive_members_that_could_escape_are_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "a.tar.xz"
            for name, kind in (("../x", tarfile.REGTYPE), ("/x", tarfile.REGTYPE),
                               ("a/../../x", tarfile.REGTYPE), ("x", tarfile.SYMTYPE)):
                with self.subTest(name=name, kind=kind):
                    raw = io.BytesIO()
                    with tarfile.open(fileobj=raw, mode="w") as tar:
                        info = tarfile.TarInfo(name)
                        info.type = kind
                        tar.addfile(info)
                    path.write_bytes(lzma.compress(raw.getvalue()))
                    with self.assertRaisesRegex(build.EvidenceError, "refusé"):
                        build.unpack(path)


class UnifiedReplay(unittest.TestCase):
    """The recount behind the checksum pin: each change is judged on its content."""

    def refused(self, message, changes):
        with self.assertRaisesRegex(build.EvidenceError, message):
            build.analyze_final({**FINAL, **changes})

    def summary(self, change):
        value = json.loads(FINAL["summary.json"])
        change(value)
        return {"summary.json": json.dumps(value).encode()}

    def test_checksums_cover_both_folders(self):
        self.assertEqual(build.verify_sums(FINAL, build.FINAL_SUMS_SHA), len(FINAL) - 1)
        self.assertEqual(build.verify_sums(FINAL_BENCH, build.FINAL_BENCH_SUMS_SHA),
                         len(FINAL_BENCH) - 1)

    def test_totals_are_recounted(self):
        final = build.analyze_final(FINAL)
        self.assertEqual(final["totals"], build.FINAL_TOTALS)
        self.assertEqual(final["tests"], build.FINAL_TESTS)
        self.assertEqual((len(final["rows"]), final["gates"]), (26, 13))
        self.assertEqual(sum(r["cases"] for r in final["rows"]), 761)
        self.assertEqual(sum(r["values"] for r in final["rows"]), 5002)

    def test_altered_tables_are_refused(self):
        table = FINAL["corpora/v1.tsv"]
        for old, new in ((b"PASS", b"FAIL"), (b"\t77\tBLOCKED", b"\t0\tPASS"), (b"\t4\t4", b"\t4\t3")):
            with self.subTest(new=new):
                self.refused("cas non conforme", {"corpora/v1.tsv": table.replace(old, new, 1)})
        lines = table.splitlines(keepends=True)
        self.refused("contredit", {"corpora/v1.tsv": b"".join(lines[:-1])})
        self.refused("cas répété", {"corpora/v1.tsv": table + lines[-1]})
        self.refused("manquants ou en trop", {"corpora/extra.tsv": table})
        self.refused("PROVENANCE.md contredit", {
            "PROVENANCE.md": FINAL["PROVENANCE.md"].replace(b"| v1 | 3 |", b"| v1 | 4 |")})

    def test_altered_claims_are_refused(self):
        def parity(value):
            value["oracle"].update(cast3m_comparisons=761, parity_claimed=True)

        self.refused("oracle", self.summary(parity))
        self.refused("version", self.summary(lambda v: v.update(revision="0" * 40)))
        self.refused("totaux", self.summary(
            lambda v: v["replay"]["totals"].update(distinct_input_sha256=761)))
        self.refused("entrées identiques", self.summary(
            lambda v: v["replay"].update(identical_inputs_across_cases={})))
        self.refused("contrôle en échec", {
            "gates/exits.tsv": FINAL["gates/exits.tsv"].replace(b"test\t0", b"test\t1", 1)})
        self.refused("journal de tests", {
            "gates/test.log": FINAL["gates/test.log"].replace(b"26 passed; 0 failed",
                                                              b"25 passed; 1 failed", 1)})
        self.refused("arbre ou binaire", {"gates/git-status-after.txt": b" M Cargo.lock\n"})


class FinalBench(unittest.TestCase):
    RECORDED = json.loads(FINAL["summary.json"])["benchmarks"]

    def refused(self, message, changes, recorded=None):
        with self.assertRaisesRegex(build.EvidenceError, message):
            build.analyze_final_bench({**FINAL_BENCH, **changes}, INPUTS, recorded or self.RECORDED)

    def test_counts_and_recomputed_statistics(self):
        data = build.analyze_final_bench(FINAL_BENCH, INPUTS, self.RECORDED)
        self.assertEqual([data[k] for k in ("rows", "warmups", "checked", "ratios")],
                         [96, 16, 840, 32])
        self.assertEqual([round(v, 2) for v in data["loads"]], [3.07, 3.30])
        self.assertEqual({r["rust"]["statut"] for c in data["campaigns"].values()
                          for r in c["run"]["echantillons"]}, {"OK"})
        rows = data["campaigns"]["v1"]["run"]["echantillons"]
        for key in ("wall_time_s", "peak_rss_kib"):
            taken = sorted(r["rust"][key] for r in rows
                           if r["cas"] == "bar_axial" and not r["echauffement"])
            stats = next(e for e in data["results"] if e["cas"] == "bar_axial")["mesures"][key]
            self.assertEqual([stats["rust"][k] for k in ("n", "min", "mediane", "max")],
                             [5, taken[0], taken[2], taken[4]])

    def test_altered_campaign_is_refused(self):
        for name in ("v1", "scaling-analytical"):
            with self.subTest(name=name):
                value = json.loads(FINAL_BENCH[f"{name}/campaign.json"])
                value["echantillons"][1]["rust"]["wall_time_s"] = 0.0001
                self.refused("copie journalisée",
                             {f"{name}/campaign.json": json.dumps(value).encode()})
                report = FINAL_BENCH[f"{name}/RAPPORT.md"]
                self.refused("RAPPORT.md", {
                    f"{name}/RAPPORT.md": report.replace("REFUSÉ".encode(), b"0.5", 1)})
        fields = json.loads(FINAL_BENCH["scaling-analytical/champs.json"])
        fields["cas"]["bar_axial_n00064"]["rust"]["references"] = 11
        self.refused("champs.json", {"scaling-analytical/champs.json": json.dumps(fields).encode()})
        self.refused("summary.json contredit", {}, {
            **self.RECORDED, "v1": {**self.RECORDED["v1"], "ratios_published": 6}})


class FinalInventory(unittest.TestCase):
    def test_counts_baseline_and_progression(self):
        inventory = build.final_inventory(INPUTS)
        self.assertEqual([c[0] for _, c, _ in inventory["history"]],
                         [105, 132, 136, 151, 153, 154, 155, 188])
        self.assertTrue(all(sum(c) == 207 for _, c, _ in inventory["history"]))
        self.assertEqual(len(inventory["coverage"]), 14)
        self.assertEqual((len(build.FINAL_GAPS), list(build.FINAL_MISSING)),
                         (18, ["procedures.DECONV"]))
        baseline = json.loads((build.ROOT / "inventory" / "baseline-v1.json").read_bytes())
        items = json.loads(INPUTS[build.INVENTORY_FINAL])["items"]
        self.assertEqual({i["id"] for i in items}, set(baseline["baseline_ids"]))

    def test_snapshot_and_older_counts_match_git(self):
        def committed(commit):
            run = subprocess.run(["git", "show", f"{commit}:inventory/coverage-v1.json"],
                                 cwd=build.ROOT, capture_output=True)
            if run.returncode:
                self.skipTest(f"historique Git absent : {commit}")
            return run.stdout

        self.assertEqual(committed("a5bf377"), INPUTS[build.INVENTORY_FINAL])
        for commit, counts in build.COVERAGE_FROM_GIT:
            self.assertEqual(build.status_counts(json.loads(committed(commit))["items"]), counts)
        for commit, analytical in build.COVERAGE_LOWERED:
            self.assertEqual(
                build.status_counts(json.loads(committed(commit))["items"])[0], analytical)

    def test_changed_content_is_refused_even_with_its_own_hash(self):
        def promote(items):
            next(i for i in items if i["id"] == "procedures.DECONV")["status"] = "verified_oracle"

        def swap(items):
            a = next(i for i in items if i["id"] == "meshing.SURF")
            b = next(i for i in items if i["id"] == "language_control.lexer")
            a["status"], b["status"] = b["status"], a["status"]

        for change, message in ((promote, "statuts"), (swap, "implemented_unverified inattendus"),
                                (lambda items: items.pop(), "identifiants"),
                                (lambda items: items[0].update(id="invented.item"), "identifiants")):
            with self.subTest(message=message):
                value = json.loads(INPUTS[build.INVENTORY_FINAL])
                change(value["items"])
                raw = json.dumps(value).encode()
                with mock.patch.object(build, "INVENTORY_FINAL_SHA", build.sha(raw)), \
                        self.assertRaisesRegex(build.EvidenceError, message):
                    build.final_inventory({**INPUTS, build.INVENTORY_FINAL: raw})


class FinalPage(unittest.TestCase):
    SECTION = PAGE[PAGE.index('id="synthese"'):PAGE.index('id="historique"')]

    def test_totals_and_reservations_are_stated(self):
        for needle in ("761/761 cas", "5 002/5 002", "758 entrées distinctes", "0/761", "BLOQUÉ",
                       "Aucune compatibilité avec Cast3M n'est démontrée", "596/596", "12/12",
                       "Les 26 corpus rejoués", "Pas de double compte", "octet pour octet",
                       "188 vérifiés analytiquement", "206/207", "99,5 %", "96/96",
                       "32 ratios Rust/Cast3M sur 32 sont REFUSÉS", "3,07 à 3,30", "swap",
                       "Aucune comparaison de vitesse", "~/Downloads/", "HDF5",
                       "31d8b1ab9bf1", "e979e54", "a5bf377"):
            self.assertIn(needle, self.SECTION)

    def test_every_corpus_gap_and_document_is_listed(self):
        links = Links(self.SECTION).links
        for name in build.FINAL_CORPORA:
            self.assertIn(f"{build.FINAL_LINK}/corpora/{name}.tsv", links)
        for item in (*build.FINAL_GAPS, *build.FINAL_MISSING):
            self.assertIn(f"<code>{item}</code>", self.SECTION)
        for path in ("scripts/install_gibiane.sh", "scripts/install_cast3m.sh",
                     "scripts/run_cast3m_oracle.sh", "docs/oracle-status.md",
                     *(doc for doc, _ in build.FINAL_DOCS)):
            self.assertIn(path, links)

    def test_documented_commands_name_existing_files(self):
        commands = "\n".join(re.findall(r"<pre>(.*?)</pre>", self.SECTION, re.S))
        paths = set(re.findall(r"(?:scripts|harness|benchmarks|report|inventory|corpus)/[\w./-]+\.\w+",
                               commands))
        self.assertGreater(len(paths), 8)
        for path in paths:
            self.assertTrue((build.ROOT / path).exists(), path)

    def test_oracle_blind_corpora_have_no_oracle_judge(self):
        for name in build.FINAL_EXIT_ONLY:
            folder = build.ROOT / "corpus" / name
            runner = (folder / ("check.py" if name == "med" else "run.py")).read_text()
            self.assertNotIn("compare.main", runner)
        self.assertIn("354 cas sur 761, dans 7 corpus sur 26", self.SECTION)

    def test_no_address_leaves_the_repository(self):
        self.assertNotRegex(PAGE, r"https?://|//[a-z]+\.")


if __name__ == "__main__":
    unittest.main()
