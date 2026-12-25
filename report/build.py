#!/usr/bin/env python3
"""Build the French report `paper.html` from archived evidence.

Offline, standard library only. Every number in the page comes from
report/evidence/ (W3 campaign, input snapshots, W5 and phase-change replays, raw scaling run) and
from the versioned W4, W5, scaling and DYNE evidence under corpus/, the integrated replay archive
and the protocol 1.2 campaign under benchmarks/evidence/, and from the thermo-mechanical results,
manifest and note of commit 8bd002c, read in place and pinned, and from the two HHT-alpha corpora,
their verifiers and notes, pinned together, and from the unified replay and the two protocol 1.2
campaigns of b825eee, checked against their own SHA256SUMS; the build stops on a missing, altered or inconsistent input. The checks and
statistics of that campaign are those of benchmarks/, without the one that reads Git.

    python3 report/build.py            # verify evidence, write paper.html
    python3 report/build.py --check    # verify evidence and that paper.html is current
    python3 report/build.py ingest DIR # archive an evidence directory
"""
import argparse
import collections
import hashlib
import html
import io
import json
import lzma
import math
import re
import statistics
import sys
import tarfile
import types
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT / "benchmarks"), str(ROOT / "harness")]
import analytical  # noqa: E402
import campaign as bench  # noqa: E402
import champs  # noqa: E402
import compare  # noqa: E402
import integrity  # noqa: E402

EVIDENCE = ROOT / "report" / "evidence"
ARCHIVE = "merge-c072879.tar.xz"
READABLE = "merge-c072879"
PAPER = ROOT / "paper.html"

COMMIT = "c072879fbed48a7d8c8fa7b2d63fe0b27fd41789"
TREE = "e6f645739cb25f128e95b31c558eadea8b8522e2"
BINARY_SHA = "582faa72e7afd7d1963d89718eb2b8b5b8e558986f1b2cee9b57e67015899989"
ENGINE_VERSION = "gibiane 0.1.0"
SUMS_SHA = "8de797b01cf78b35c67b87f1d6e37cdbd7a29d59f3c3c95f78d5527cbdf58c6a"
INVENTORY_COMMIT = "3cb77155c6777b1edd91238042ca4177e5930199"
INVENTORY_SHA = "87674e7a1f4644b96f770c4e2afdee4d466370e84e9468daf8ef3bc3c6caca83"
INVENTORY = "inventory-3cb7715.json"
REPEATS = 5
LATER_COMMIT = "da7896931899e3183f1bea464cf1ae8da7a8d985"  # not measured here

W4_EVIDENCE = ROOT / "corpus" / "wave4-fields" / "evidence"
W4_LINK = "corpus/wave4-fields/evidence"
# Digest of the whole W4 evidence tree (approved rerun and first control run).
W4_SHA = "5a04f3a5c5a18f2a03a85a4097a5c065feb3c402f3bcb1cedbe0ec116dec5ac0"
W4_COMMITS = {"rerun/": "e95ebd8ab5a9749598218cb35ec04867058cb704",  # approved
              "": "e8a3a0e01390c4acedce6c35975450089dc8550a"}        # control
W4_BINARY_SHA = "3aa9e69af53e2b9e93d162a0445eb7e1662455078a46c5b53c7ddf44dcec30ee"
# The signed quantity plotted for each family's sensitivity, with its label.
W4_PROBE = {"w4_bar": ("u_tip", "déplacement en bout"),
            "w4_beam": ("w_tip", "flèche en bout"),
            "w4_thermal": ("qx_min", "flux axial")}

W5_DIR = "w5-f48db0d"
W5_EVIDENCE = EVIDENCE / W5_DIR
W5_LINK = f"report/evidence/{W5_DIR}"
W5_SHA = "362691747334d5fc47e9b8527cc3caf8a7492d665bafa60690e54369f8f86e62"  # whole replay tree
W5_COMMIT = "f48db0ddcf5582339a82bd4ac1cff6da1376a0d7"
W5_BINARY_SHA = "9592dc6b3bcbdcc485170e31ede20347d20a7fea928342c5b77f781c9c0dc18e"
# Earlier runs of the same ten inputs on engine e940995, kept where they were written.
W5_HISTORY = ROOT / "corpus" / "wave5-quadratic" / "evidence"
W5_HISTORY_LINK = "corpus/wave5-quadratic/evidence"
W5_HISTORY_SHA = {
    "results.json": "1c9257e7e57b49dd73cb0897039a5470eb2eaa6cd79ca45c32bf7c4707ad30e6",
    "rerun-c22a7a7/results.json": "678be460fcd477a2669c81009f888ac5c5bf7362c0d511edcc0c83798d19ecc4",
    "rerun-b898e52/results.json": "41b450e3412d87242c7613e24bc92de8de20e1f1d0085b08653d9a9c57a17657",
}
W5_REFUSAL = ("***** ERREUR ***** MAILLAGE dans l'operateur CHAN (ligne 8)",
              r"\s*CHAN : l'arete 1-2 d'un element lineaire a 2 milieux, "
              r"(?:6 et 14|14 et 6)(?:\s*;.*)?\s*")
W5_GEOMETRY = {
    "mixed": "deux TET4 à face commune ; l'un est rendu quadratique avant l'union",
    "reverseTet": "comme <code>mixed</code>, opérandes de l'union inversés",
    "cubes": "deux CUB8 empilés (0 ≤ z ≤ 2), conduction : T=0 en bas, T=2 en haut, k=1",
    "reverseCub": "comme <code>cubes</code>, opérandes de l'union inversés",
    "curve": "TE10 à arête AB courbe (milieu hors de la droite) et TET4 voisin",
    "curve2": "comme <code>curve</code>, opérandes de l'union inversés",
    "slit": "TE10 courbe et TET4 déjà quadratique : milieux distincts, fente",
    "rival": "deux milieux différents proposés pour l'arête AB d'un TET4 linéaire",
    "cu20_flexion_pure": "poutre 4 × 0,2 × 0,5 en 6 CU20, flexion pure imposée sur la peau",
    "te10_source_volumique": "mur 4 × 0,2 × 0,5 en TE10, source volumique, faces d'extrémité à 20",
}
ADOPTS = "CHAN QUAD garde les nœuds milieux existants et les donne au voisin linéaire"
W5_CHOICES = {
    **dict.fromkeys(("mixed", "reverseTet", "cubes", "reverseCub", "curve", "curve2"), ADOPTS),
    "slit": "des milieux distincts ne sont jamais fusionnés, même confondus (il faut ELIM)",
    "rival": "deux milieux rivaux sont refusés, avec un libellé propre à Gibiane",
    "te10_source_volumique": "le nombre de nœuds dépend du découpage en six tétraèdres par maille",
}
# What each printed number is, in the order MESS prints it.
W5_MEANING = {
    ("MIXTE", 0): "nœuds", ("MIXTE", 1): "faces de l'enveloppe",
    ("TEMOIN", 0): "nœuds, témoin", ("TEMOIN", 1): "faces, témoin",
    ("RESULT", 0): "nœuds", ("RESULT", 1): "faces de l'enveloppe",
    ("NOEUDS", 0): "nœuds", ("ELEMENTS", 0): "éléments",
    ("ERREUR", 0): "écart nodal maximal |T − z|", ("FLUX", 0): "flux de réaction maximal",
    ("SMXX", 0): "contrainte σxx maximale", ("TMAX", 0): "température maximale",
    ("QTOT", 0): "valeur maximale du champ de réaction Q",
}
# scaling-analytical: the committed verdicts, read in place, and the raw run they
# summarise. The committed results.json holds no value; the raw directory was
# never tracked and was archived after the run.
SCALING_EVIDENCE = ROOT / "corpus" / "scaling-analytical" / "evidence" / "first"
SCALING_LINK = "corpus/scaling-analytical/evidence/first"
SCALING_SHA = "cf7e4aeaa3e8041a6a335d640d5344f853c4f014782f68df11f6c24f00e765ff"
SCALING_RAW = "scaling-0d6f275-raw.tar.xz"
SCALING_RAW_SHA = "0559d034fde176b6b4733e3b49bb3c8896197b0b5a238517da79bae52b75c9c4"
SCALING_COMMIT = "0d6f2754ffdd964465ef6d85976ee27ea3a3f7a0"
SCALING_BINARY_SHA = W5_BINARY_SHA  # the same executable, by hash
SCALING_FAMILIES = {  # family -> (label, headline quantity)
    "bar_axial": ("Barre en traction", "u_tip"),
    "beam_cantilever": ("Poutre console", "w_tip"),
    "thermal_1d": ("Conduction 1D", "qx_min"),
}
# Scaling campaign of measurement protocol 1.2, read where it was written.
BENCH_LINK = "benchmarks/evidence/scaling-analytical-protocole-1.2"
BENCH_EVIDENCE = ROOT / BENCH_LINK
BENCH_SHA = "2a7817ed4ddd32aa7fac68b31625130c02e8cfb196d4aabc1e2c2eeec04d4339"  # whole tree
BENCH_COMMIT = "c8c3e3c8c3427a8895b4a735054f84471a01b8ad"
BENCH_BINARY_SHA = W5_BINARY_SHA  # the same executable, by hash
BENCH_CASES, BENCH_VALUES = 13, 840
PILOT_LINK = "benchmarks/evidence/pilote-v1"
INVENTORY_NOW = "inventory-f48db0d.json"
INVENTORY_NOW_SHA = "a51b9c0547c8ded05ab21a3009d0e3314a7327c976ffa09534c01ec63a7b9eb3"
NOTICES = "notices-f48db0d.json"
NOTICES_SHA = "4b9dc6a0e03b6732467529f5d6c6090f79d00275775366b2a424a9f3213e5fbc"

# Isothermal phase change: replay of the unchanged corpus on the integrated engine.
PHASE_DIR = "phase-change-3ed85a3"
PHASE_EVIDENCE = EVIDENCE / PHASE_DIR
PHASE_LINK = f"report/evidence/{PHASE_DIR}"
PHASE_SHA = "3314c9897da05c87b41e7d39708a10e60bb1c1f6c73f9c8be80f8a75408bb878"  # whole tree
PHASE_COMMIT = "3ed85a352a58b4beaa6a068dc2b277c73189e1ea"
PHASE_TREE = "d077309dd566a2db997229a36ec8d3a0633152e6"
PHASE_BINARY_SHA = "df02719d614c251d64d0d47047e19a50e49fc2290d5a720f183a3ac17d9d9b85"
INVENTORY_PHASE = "inventory-phase-change.json"
INVENTORY_PHASE_SHA = "f824168905d77d26819b35f397b8de66f2bab39d36259b05414bad119ed8c966"
PHASE_CASES = {  # case -> what it checks
    "pc_melt": "fusion, source uniforme, températures à cinq instants",
    "pc_freeze": "solidification, source uniforme, températures à cinq instants",
    "pc_cross_melt": "fusion : un seul pas de temps traverse toute la transition",
    "pc_cross_freeze": "solidification : un seul pas traverse toute la transition",
    "pc_stefan_n20": "Stefan à une phase, 20 éléments",
    "pc_stefan_n40": "Stefan à une phase, 40 éléments",
    "pc_stefan_n80": "Stefan à une phase, 80 éléments",
    "neg_pc_initial_at_tpha": "refus : température initiale égale à TPHA",
    "neg_pc_no_qlat": "refus : QLAT absente",
    "neg_pc_negative_qlat": "refus : QLAT négative",
    "neg_pc_without_phase": "refus : TPHA sans formulation PHASE",
    "neg_pc_convection": "refus : PHASE sur une convection",
}

# DYNE with light masses: the committed before/after tables and programs, read in place,
# and the integrated replay of af09dce, read from its archive without extracting anything.
DYNE_LINK = "corpus/newmark-dyne"
DYNE_EVIDENCE = ROOT / DYNE_LINK / "evidence"
DYNE_EVIDENCE_SHA = "231c78b302f11889f66ed5711f7f984ef0e2b13e2a17a4c6821ec77512a27462"
DYNE_ORIGINAL = ROOT / DYNE_LINK / "original"
DYNE_ORIGINAL_SHA = "349aa24f23dd15af8629a630c83dfca847280d8cf0e61575373d364a90be398a"
DYNE_MANIFEST = "newmark-dyne-manifest.json"
INTEGRATION_DIR = "integration-af09dce"
INTEGRATION_EVIDENCE = EVIDENCE / INTEGRATION_DIR
INTEGRATION_LINK = f"report/evidence/{INTEGRATION_DIR}"
INTEGRATION_ARCHIVE = "integration-af09dce.tar.xz"
INTEGRATION_SHA = "b553d5615136e39d78acce510a5e16bb9524abeedbee52382aa1c8275fe70d48"  # folder
INTEGRATION_SUMS_SHA = "4bc4f8f4f33a929ea63bb4940ff97e845cd3751fc1b30eb6e3f0983b3b3de167"
INTEGRATION_COMMIT = "af09dce71fcb261f6ae5128cf1d676468ea60320"
INTEGRATION_BINARY_SHA = "bd9c4b530fcb04b924b99059f3c9e5c9c7928ee4ec460010ed85231d5061a529"
ARCHIVE_LIMIT = 64 * 1024 * 1024  # bytes of members read in memory
LIGHT = 2.0**-40
# Program of the review -> manifest case that states the same M, C, K, F and step.
DYNE_PROGRAMS = {"first": "nd_light_damped", "simple": "nd_light_free",
                 "simple-c": "nd_light_damped", "cancel": "nd_light_free",
                 "cancel-c": "nd_light_damped"}
DYNE_REFUSED = ("free-overshoot", "free-damp-lost")

# Thermo-mechanical couplings: the state at 8bd002c, read in place and never re-run.
THERMO_LINK = "corpus/thermo-mechanical"
THERMO_RESULTS = ROOT / THERMO_LINK / "evidence" / "results.json"
THERMO_RESULTS_SHA = "4c753d764441c3e3f1cc7969997850bb10c63c5e33219cf57b2bacddcf286e3c"
THERMO_MANIFEST = ROOT / THERMO_LINK / "manifest.json"
THERMO_MANIFEST_SHA = "47c0659223ebd6165d13702a8573a0f77339f0891e530bdf99ca55144173c75e"
THERMO_NOTE_LINK = "docs/thermo-mechanical-evidence.md"
THERMO_NOTE = ROOT / THERMO_NOTE_LINK
THERMO_NOTE_SHA = "876cab0ad9f9c1c2cc943e764054a417a67e9645c076552fb8b6a48588373bce"
THERMO_COMMIT = "8bd002c3053a6cf0e98212a8d5f63634affe1c15"
THERMO_BINARY_SHA = "9086f0c5e0836094a8a034acc297d76722e45053d820db5e385988694c3c8066"
# MAX_CUTS of crates/gibiane-fem/src/evolution.rs at that commit: a step is halved at most
# ten times. results.json keeps no time of failure.
THERMO_MAX_CUTS = 10
THERMO_GROUPS = (  # id prefix, label, what is checked
    ("d_", "Branche directe <code>EPTH</code>/<code>ELAS</code>/<code>BSIG</code>/<code>RESO</code>",
     "dilatation libre, blocage et réactions, refroidissement, gradients, maillage"),
    ("p_", "<code>PASAPAS</code>, températures données",
     "histoires de température, référence, gradient, plasticité parfaite"),
    ("c_", "<code>PASAPAS</code>, températures calculées",
     "rampe, refroidissement, relaxation sinusoïdale, 2D stationnaire"),
    ("neg_", "Refus", "température, matériau ou état initial manquant ou non pris en charge, reprise"),
)
THERMO_FAILED = ["p_history_tref50", "p_plastic", "p_plastic_sub4"]
THERMO_ITEMS = ("couplings.thermo-mechanical", "couplings.multi-physics-PASAPAS")

# HHT-alpha: two archived runs of one binary, read in place and pinned together.
HHT_SCALAR, HHT_COUPLED = "corpus/hht", "corpus/hht-coupled"
HHT_NOTE, HHT_COUPLED_NOTE = "docs/hht.md", "docs/hht-coupled.md"
HHT_FILES = (
    *(f"{HHT_SCALAR}/{n}" for n in ("manifest.json", "closed_forms.py", "evidence/SHA256SUMS",
                                    "evidence/PROVENANCE.md", "evidence/results.tsv",
                                    "evidence/oracle.tsv")),
    *(f"{HHT_COUPLED}/{n}" for n in ("manifest.json", "closed_forms.py",
                                     "evidence/run1-metric-names.tsv", "evidence/run2.tsv")),
    HHT_NOTE, HHT_COUPLED_NOTE)
HHT_SHA = "03fb6a6cf5b28899fc355f6a39e56f60218ccc1890bf58076fb97e7efbc327b1"  # with the decks
HHT_COMMITS = {"scalar": "bf3289b65c19dd2ce3a3d18c7ed24a8784bf720d",
               "coupled_first": "af6a081c078378a4ccc1fff0399ac65ab985286d",
               "coupled": "2404de5ff4f7304fd054ba42c07f1ae2940f23f0"}
HHT_BINARY_SHA = "0b5a15bead0b76b7de6451bc132d246f32fb5926e38d0a5580a8097dd27b9554"
INVENTORY_HHT = "inventory-hht.json"
INVENTORY_HHT_SHA = "b4b3dda1ff12bc3bce7e4c5ab8c0896b44eb27e4e5d8baa20567e310da62f226"

# Unified replay of Waves 1 to 8 on b825eee, and the inventory audited after it.
FINAL_LINK = "report/evidence/final-b825eee"
FINAL_EVIDENCE = ROOT / FINAL_LINK
FINAL_SUMS_SHA = "da508ab624385a0aa9dfe4db65d7b2287255270931966b22a89a234daa7281e3"
FINAL_BENCH_LINK = "benchmarks/evidence/final-b825eee-protocole-1.2"
FINAL_BENCH = ROOT / FINAL_BENCH_LINK
FINAL_BENCH_SUMS_SHA = "ffe4cd6f93073c5678c618e8665bd7ea6f3dbe1947cc85da9e834c365e5d4eff"
FINAL_COMMIT = "b825eeeab9fe407e57c06904ebe8aadbc7263c00"
FINAL_ARCHIVED = "e979e54"  # commit that added both folders
FINAL_BINARY_SHA = "31d8b1ab9bf18c3d20ecb3dc9cd3dd7e5cf651acf5abe7ed834c2feb765813c3"
FINAL_MED_SHA = "3862cef4db18c92e447392c24e5ad330796a933c6116c7ffac5c0a0e46c5d994"
FINAL_TOTALS = {"cases": 761, "engine_pass": 761, "engine_fail": 0, "oracle_blocked_77": 761,
                "values_checked": 5002, "values_pass": 5002, "distinct_input_sha256": 758}
FINAL_TESTS = {"cargo_test_workspace": 596, "interop_med_debug": 12, "interop_med_release": 12,
               "python_report": 82, "python_harness": 60, "python_benchmarks": 29}
FINAL_CAMPAIGNS = {"v1": (3, "v1-manifest.json", None),  # cases, manifest, field values
                   "scaling-analytical": (13, "scaling-manifest.json", 840)}
FINAL_CORPORA = {  # corpus, in replay order -> what it exercises
    "v1": "barre, poutre console, conduction 1D",
    "analytical-variants": "variantes de maillage et de paramètres de <code>v1</code>",
    "negative-cases": "refus de scripts fautifs",
    "wave2-analytical": "éléments plans, thermique, thermo-mécanique, modes propres",
    "wave3-advanced": "coques, contact, plasticité, transitoires",
    "wave4-fields": "champs, réactions, sensibilités",
    "wave5-quadratic": "solides quadratiques, interfaces mixtes",
    "scaling-analytical": "maillages jusqu'à 16 384 éléments",
    "harmonic": "réponse harmonique amortie",
    "med": "écriture et relecture de fichiers MED",
    "pasapas-statics": "<code>PASAPAS</code> statique, premier état, plasticité parfaite",
    "thermo-mechanical": "dilatation et contraintes thermiques",
    "depi-other-bloq": "déplacements imposés avec d'autres blocages",
    "newmark-dyne": "<code>DYNE</code>, masses très petites",
    "hht": "schéma HHT-α, une inconnue",
    "hht-coupled": "schéma HHT-α, trois inconnues",
    "phase-change": "changement de phase isotherme",
    "phase-multizone": "changement de phase, zones à nœuds partagés",
    "thermal-variable": "<code>K</code> et <code>RHO</code> fonctions de la température",
    "damage-follower": "endommagement de Mazars, chargements suiveurs",
    "wave6-solvers-io": "<code>DIAG</code>, <code>POD</code>, options de fichiers, <code>CONFIGUR</code>",
    "wave7-procedures": "<code>DYN_NL</code>, <code>PRECONT</code>",
    "wave7-couplings": "<code>LIQUIDE</code>, <code>RACCORD</code>, <code>POREUX</code>",
    "wave8-fem-verify": "coques, <code>KSIG</code>, viscoélasticité, conduction orthotrope",
    "wave8-ops-procs": "langage, opérateurs, procédures, maillage",
    "wave8-io-vis": "VTK, AVS, EXCE, GIBI, LIRE, tracés",
}
# Their runners record the launcher's exit code and read no Cast3M value.
FINAL_EXIT_ONLY = ("med", "wave6-solvers-io", "wave7-procedures", "wave7-couplings",
                   "wave8-fem-verify", "wave8-ops-procs", "wave8-io-vis")
INVENTORY_FINAL = "inventory-final-a5bf377.json"
INVENTORY_FINAL_SHA = "aea655dce24251560994e9846e54cbe608fb2502e0e4b1fc2937cde8cab9f011"
# Digest of the sorted IDs of inventory/baseline-v1.json, one per line.
BASELINE_IDS_SHA = "8cbd51cc91a6a93e70b65b1c3d7b21df2334deeb9e2f236f093e6446127c10d1"
STATUSES = ("verified_analytical", "implemented_unverified", "not_implemented", "verified_oracle")
FINAL_COVERAGE = (188, 18, 1, 0)
# Older counts, from inventory/coverage-v1.json in Git: no snapshot of them is archived here.
COVERAGE_FROM_GIT = (("821ebe5", (105, 11, 91, 0)), ("f18477c", (132, 25, 50, 0)),
                     ("923b05e", (136, 32, 39, 0)))
COVERAGE_LOWERED = (("c543463", 109), ("a1cdfe7", 133), ("0d54bc1", 137), ("e1f0ad2", 191))
FINAL_MISSING = {
    "procedures.DECONV": "aucune syntaxe d'appel publique connue ; le moteur répond "
                         "« OPERATEUR INCONNU » au lieu de deviner une interface"}
FINAL_GAPS = {  # implemented_unverified item -> what separates it from its specification
    "language_control.expressions":
        "évaluation de gauche à droite, sans la priorité usuelle des opérateurs que décrit la "
        "spécification : <code>1 + 2 * 3</code> donne 9",
    "language_control.TEMPS":
        "pas de forme table, rien sur la mémoire ; hors Linux, le temps CPU devient un temps écoulé",
    "objects.CONFIGUR":
        "copie des options <code>OPTI</code>, pas une configuration géométrique portant les "
        "coordonnées des nœuds ; <code>FORM</code> n'est pas implémenté",
    "objects.VECTEUR":
        "objet de dessin (flèches) seulement, sans algèbre linéaire ni géométrie",
    "procedures.PASAPAS":
        "reprise d'un calcul et états initiaux (contraintes, déformations inélastiques, variables "
        "internes) refusés ; couplages à sens unique",
    "procedures.@EXCEL1":
        "texte délimité CSV ou TSV seulement, ni <code>.xls</code> ni <code>.xlsx</code>",
    "operators_fields.REDU":
        "réduction d'une <code>RIGIDITE</code> refusée, <code>NUAGE</code> absent",
    "operators_fields.ENLE":
        "rangs numériques sur les listes seulement ; sur un champ, retrait par nom de composante",
    "operators_fields.INSE": "insertion dans un champ refusée, listes seulement",
    "meshing.SURF":
        "contour fermé et plan seulement : ni points séparés en opérandes, ni trous ; triangles "
        "uniquement",
    "meshing.COUT": "couture de deux lignes par une surface ; ni maillage général, ni volume",
    "meshing.COUL": "un <code>CHPOINT</code> n'a pas de couleur et est refusé",
    "materials_constitutive.COQ2":
        "coque mince, sans cisaillement transverse : trop raide à L/h = 5, alors que la "
        "spécification demande une coque épaisse",
    "materials_constitutive.viscoelasticity":
        "Kelvin-Voigt seulement ; Maxwell et le solide linéaire standard sont refusés",
    "nonlinear.large-strains":
        "grands déplacements en lagrangien total, mais lois de comportement en petites déformations",
    "couplings.thermo-mechanical":
        "<code>EPTH</code> et <code>PASAPAS</code> seulement : <code>THET</code> est absent ; pas "
        "de retour de la mécanique vers la thermique",
    "couplings.multi-physics-PASAPAS":
        "thermique puis mécanique, à sens unique ; pas de couplage général dans les deux sens",
    "formats_io.GIBI": "listing texte propre à ce moteur, pas un fichier GIBI de Cast3M",
}
FINAL_DOCS = (
    ("docs/harmonic-response.md", "réponse harmonique"), ("docs/med.md", "fichiers MED"),
    ("docs/pasapas-statics.md", "<code>PASAPAS</code> statique"),
    ("docs/number-provenance.md", "provenance des nombres, <code>VIBR</code>"),
    ("docs/thermal-variable.md", "thermique à propriétés variables"),
    ("docs/damage-follower.md", "endommagement et chargements suiveurs"),
    ("docs/wave6-solvers-io.md", "<code>DIAG</code>, <code>POD</code>, <code>CONFIGUR</code>"),
    ("docs/wave7-procedures.md", "<code>DYN_NL</code>, <code>PRECONT</code>"),
    ("docs/wave7-couplings.md", "fluide, raccord, milieux poreux"),
    ("docs/wave8-fem-verify.md", "coques, viscoélasticité, orthotropie"),
    ("docs/wave8-ops-procs.md", "langage, opérateurs, maillage"),
    ("docs/wave8-io-vis.md", "formats et tracés"),
    ("docs/deconv.md", "<code>DECONV</code>, spécification manquante"))

SUITES = {  # suite -> (corpus directory, expected case count)
    "v1": ("corpus/v1", 3),
    "variants": ("corpus/analytical-variants", 15),
    "negative": ("corpus/negative-cases", 6),
    "wave2": ("corpus/wave2-analytical", 8),
    "wave3": ("corpus/wave3-advanced", 10),
}
STAGES = ("inventory", "parse", "execute", "internal_assertions",
          "oracle_numeric_compare")
STAGE_FR = ("Inventaire de l'entrée", "Analyse syntaxique", "Exécution",
            "Assertions internes", "Comparaison à Cast3M")
READABLE_FILES = ("REPORT.md", "SHA256SUMS", "environment.txt", "run.sh",
                  "suites.log", "summary-timing.tsv", "oracle-first.tsv",
                  "checks/clippy.log", "checks/fmt.log", "checks/test.log",
                  "checks/release.log", "checks/harness-unittest.log",
                  "checks/targeted-regressions.txt")


class EvidenceError(Exception):
    """The archived evidence is missing, altered or inconsistent."""


def need(condition, message):
    if not condition:
        raise EvidenceError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


# Archive -------------------------------------------------------------------

def read_tree(directory):
    directory = Path(directory)
    return {p.relative_to(directory).as_posix(): p.read_bytes()
            for p in sorted(directory.rglob("*")) if p.is_file()}


def pack(files):
    """A deterministic tar.xz of {name: bytes}."""
    raw = io.BytesIO()
    with tarfile.open(fileobj=raw, mode="w", format=tarfile.USTAR_FORMAT) as tar:
        for name in sorted(files):
            info = tarfile.TarInfo(name)
            info.size = len(files[name])
            info.mode = 0o644
            tar.addfile(info, io.BytesIO(files[name]))
    return lzma.compress(raw.getvalue(), preset=9)


def unpack(path):
    """Members of the archive, read in memory, never extracted to disk."""
    need(path.is_file(), f"archive manquante : {path}")
    files, size = {}, 0
    with tarfile.open(path, "r:xz") as tar:
        for member in tar:
            parts = member.name.split("/")
            size += member.size
            need(member.isfile() and member.name not in files and ".." not in parts
                 and "" not in parts and size <= ARCHIVE_LIMIT,
                 f"membre d'archive refusé : {member.name}")
            files[member.name] = tar.extractfile(member).read()
    return files


def verify_sums(files, pin=SUMS_SHA, label=""):
    """SHA256SUMS lists every other file, and each hash matches."""
    need("SHA256SUMS" in files, f"{label}SHA256SUMS absent")
    need(pin is None or sha(files["SHA256SUMS"]) == pin,
         f"{label}SHA256SUMS diffère de l'original attendu")
    listed = {}
    for line in files["SHA256SUMS"].decode().splitlines():
        digest, name = line.split(None, 1)
        listed[name.removeprefix("./")] = digest
    present = set(files) - {"SHA256SUMS"}
    need(present == set(listed),
         f"{label}fichiers manquants {sorted(set(listed) - present)[:5]}, "
         f"non listés {sorted(present - set(listed))[:5]}")
    for name, digest in listed.items():
        need(sha(files[name]) == digest, f"{label}empreinte fausse : {name}")
    return len(listed)


def load_inputs(evidence=EVIDENCE):
    """Manifests and inventory snapshot, archived beside the run evidence."""
    inputs = {}
    for name in [f"{s}-manifest.json" for s in SUITES] + ["wave4-manifest.json", "wave5-manifest.json",
                                                   "scaling-manifest.json", INVENTORY, INVENTORY_NOW,
                                                   INVENTORY_PHASE, INVENTORY_HHT, INVENTORY_FINAL, NOTICES,
                                                   DYNE_MANIFEST]:
        path = evidence / "inputs" / name
        need(path.is_file(), f"entrée manquante : {path}")
        inputs[name] = path.read_bytes()
    return inputs


# Analysis ------------------------------------------------------------------

def tsv(data):
    head, *rows = [line.split("\t") for line in data.decode().splitlines()]
    return [dict(zip(head, row)) for row in rows]


def only(files, pattern):
    found = [n for n in files if re.fullmatch(pattern, n)]
    need(len(found) == 1, f"un fichier attendu pour {pattern}, {len(found)} trouvé(s)")
    return found[0]


def spread(values):
    med = statistics.median(values)
    return {"med": med, "min": min(values), "max": max(values),
            "rel": (max(values) - min(values)) / med}


def analyze_case(files, suite, base, entry, run_dir):
    cid = entry["id"]
    folder = f"{run_dir}/{cid}"
    need(f"{folder}/result.json" in files, f"résultat manquant : {suite}/{cid}")
    result = json.loads(files[f"{folder}/result.json"])
    where = f"{suite}/{cid}"
    negative = entry.get("expected_error", False)
    source = files.get(f"{folder}/{entry['path']}")
    need(source is not None, f"entrée copiée manquante : {where}")
    need(sha(source) == entry["sha256"] == result["input_sha256"] == base["input_sha256"],
         f"empreinte d'entrée incohérente : {where}")
    need(result["expected_error"] == negative, f"attente d'erreur incohérente : {where}")

    repeats = result["repeat_results"]
    need([r["repeat"] for r in repeats] == list(range(1, REPEATS + 1)),
         f"répétitions manquantes : {where}")
    samples = result["timing"]["engine"]["samples"]
    need(len(samples) == REPEATS and all(s["ok"] for s in samples),
         f"mesures manquantes : {where}")

    references = entry.get("references", {})
    expected = set(references) or ({"expected_error"} if negative else set())
    checks = collections.defaultdict(list)
    for rep in repeats:
        seen = set()
        for check in rep["checks"]:
            if check["check"] != "engine_vs_analytical":
                need(check["status"] == "BLOCKED", f"oracle non bloqué : {where}")
                continue
            metric = check["metric"]
            need(check["status"] == "PASS", f"assertion en échec : {where} {metric}")
            seen.add(metric)
            checks[metric].append(check)
        need(expected <= seen, f"métrique manquante : {where} {sorted(expected - seen)}")
        need(rep["runs"]["oracle"]["runner_exit_code"] == 77, f"oracle non 77 : {where}")

    metrics = []
    for name, rows in checks.items():
        if name == "expected_error":
            continue
        first = rows[0]
        keys = ("left", "right", "atol", "rtol")
        need(all(tuple(r[k] for k in keys) == tuple(first[k] for k in keys) for r in rows),
             f"valeur différente entre répétitions : {where} {name}")
        a, b, atol, rtol = (first[k] for k in keys)
        if name in references:
            ref = references[name]
            need(ref["value"] == b and ref.get("atol", atol) == atol
                 and ref.get("rtol", rtol) == rtol,
                 f"référence ou tolérance différente du manifeste : {where} {name}")
        diff, allowed = abs(a - b), atol + rtol * max(abs(a), abs(b))
        need(math.isfinite(diff) and diff <= allowed, f"hors tolérance : {where} {name}")
        metrics.append({"name": name, "engine": a, "ref": b, "atol": atol, "rtol": rtol,
                        "diff": diff, "rel": diff / abs(b) if b else None,
                        "allowed": allowed, "ratio": diff / allowed if allowed else 0.0})

    stages = result["stages"]
    need(tuple(stages) == STAGES, f"étapes inattendues : {where}")
    need(result["status"] == "BLOCKED" and stages["oracle_numeric_compare"] == "BLOCKED",
         f"comparaison non bloquée : {where}")

    diagnostic = []
    if negative:
        run = repeats[0]["runs"]["engine"]
        codes = [r["runs"]["engine"]["exit_code"] for r in repeats]
        need(codes == [1] * REPEATS and run["errors"], f"refus non observé : {where}")
        text = (files[f"{folder}/engine.stderr.log"] + files[f"{folder}/engine.stdout.log"])
        diagnostic = [line.strip() for line in text.decode("latin-1").splitlines()
                      if line.strip() and not line.lstrip().startswith("$")]

    return {"suite": suite, "id": cid, "negative": negative, "path": entry["path"],
            "sha": entry["sha256"], "category": entry.get("error_category", ""),
            "note": entry.get("note", ""), "stages": stages, "metrics": metrics,
            "diagnostic": diagnostic,
            "time": spread([s["wall_time_s"] * 1000 for s in samples]),
            "rss": spread([s["peak_rss_kib"] for s in samples])}


def analyze(files, inputs):
    """Cross-check the evidence and return the data the page shows."""
    env = files["environment.txt"].decode().splitlines()
    need(env[0] == COMMIT and env[3] == TREE, "commit ou arbre inattendu")
    need(env[4].startswith(BINARY_SHA), "empreinte du binaire inattendue")

    cases, suites = [], {}
    for suite, (corpus, count) in SUITES.items():
        raw = inputs[f"{suite}-manifest.json"]
        manifest = json.loads(raw)
        summary_name = only(files, rf"{suite}/[^/]+/summary\.json")
        summary = json.loads(files[summary_name])
        need(summary["git"] == {"commit": COMMIT, "dirty": False}, f"commit : {suite}")
        engine = summary["engines"]["engine"]
        need(engine["program_sha256"] == BINARY_SHA and engine["version"] == ENGINE_VERSION,
             f"version du moteur : {suite}")
        need(summary["repeats"] == REPEATS, f"répétitions : {suite}")
        need(summary["manifest_sha256"] == sha(raw), f"manifeste altéré : {suite}")
        entries = manifest["cases"]
        run_dir = summary_name.rsplit("/", 1)[0]
        ids = [c["id"] for c in entries]
        results = {n.split("/")[2] for n in files
                   if n.startswith(run_dir + "/") and n.endswith("/result.json")}
        need(len(entries) == count == len(set(ids)) and set(ids) == results
             == {c["id"] for c in summary["cases"]}, f"cas manquants ou en trop : {suite}")
        base = {c["id"]: c for c in summary["cases"]}
        cases += [analyze_case(files, suite, base[e["id"]], e, run_dir) for e in entries]
        suites[suite] = {"corpus": corpus, "summary": summary_name, "count": count}

    keys = {(c["suite"], c["id"]) for c in cases}
    negative = sum(c["negative"] for c in cases)
    need(len(cases) == 42 and negative == 6, "attendu : 36 cas analytiques et 6 négatifs")
    need(all(c["metrics"] for c in cases if not c["negative"]), "cas analytique sans métrique")

    first = tsv(files["oracle-first.tsv"])
    need({(r["suite"], r["case"]) for r in first} == keys and len(first) == len(keys)
         and all(r["runner_exit"] == "77" and r["status"] == "blocked" for r in first),
         "passe oracle en premier incomplète ou non bloquée")

    timing = {(r["suite"], r["case"]): r for r in tsv(files["summary-timing.tsv"])}
    need(set(timing) == keys, "tableau des durées incomplet")
    for c in cases:
        row = timing[c["suite"], c["id"]]
        need(row["n_ok"] == f"{REPEATS}/{REPEATS}"
             and abs(float(row["wall_med_s"]) * 1000 - c["time"]["med"]) <= 0.0501
             and abs(float(row["rss_med_kib"]) - c["rss"]["med"]) < 1,
             f"summary-timing.tsv contredit result.json : {c['id']}")

    tests = re.findall(r"test result: ok\. (\d+) passed; (\d+) failed",
                       files["checks/test.log"].decode())
    harness = re.search(r"Ran (\d+) tests.*?\nOK", files["checks/harness-unittest.log"].decode(),
                        re.S)
    need(tests and harness, "journaux de tests illisibles")
    loads = re.findall(r"^(?:start|end) \S+ load=(\S+)",
                       files["suites.log"].decode(), re.M)
    need(len(loads) == 2 * len(SUITES), "charges machine manquantes")

    raw = inputs[INVENTORY]
    need(sha(raw) == INVENTORY_SHA, "inventaire altéré")
    inventory = json.loads(raw)
    return {"cases": cases, "suites": suites, "coverage": coverage_of(inventory), "env": env,
            "rust_passed": sum(int(p) for p, _ in tests),
            "rust_failed": sum(int(f) for _, f in tests),
            "harness_tests": int(harness[1]), "loads": [float(x) for x in loads]}


# Wave 4 --------------------------------------------------------------------

def verify_tree(files, pin=W4_SHA, label="W4"):
    """The evidence has no checksum list of its own, so pin the whole tree."""
    listing = "".join(f"{sha(files[n])}  {n}\n" for n in sorted(files))
    need(sha(listing.encode()) == pin,
         f"preuves {label} manquantes, ajoutées ou altérées")


def within(a, b, ref):
    return (math.isfinite(a) and math.isfinite(b)
            and abs(a - b) <= ref["atol"] + ref["rtol"] * max(abs(a), abs(b)))


def analyze_w4_run(files, prefix, cases, manifest_raw):
    """One run of the chain: inputs, stages, oracle status and engine values."""
    label = "W4" if prefix else "W4 contrôle"
    summary_name = only(files, rf"{prefix}harness/[^/]+/summary\.json")
    run_dir = summary_name.rsplit("/", 1)[0]
    summary = json.loads(files[summary_name])
    engine = summary["engines"]["engine"]
    need(summary["git"] == {"commit": W4_COMMITS[prefix], "dirty": True}, f"commit : {label}")
    need(engine["program_sha256"] == W4_BINARY_SHA and engine["version"] == ENGINE_VERSION,
         f"version du moteur : {label}")
    need(summary["repeats"] == 1 and summary["status"] == "BLOCKED", f"statut : {label}")
    need(summary["manifest_sha256"] == sha(manifest_raw), f"manifeste altéré : {label}")

    ids = [c["id"] for c in cases]
    results = {n[len(run_dir) + 1:].split("/")[0] for n in files
               if n.startswith(run_dir + "/") and n.endswith("/result.json")
               and n.count("/") == run_dir.count("/") + 2}
    base = {c["id"]: c for c in summary["cases"]}
    need(set(ids) == results == set(base), f"cas manquants ou en trop : {label}")

    before = dict(reversed(line.split()) for line in
                  files[f"{prefix}inputs-before.sha256"].decode().splitlines())
    first = tsv(files[f"{prefix}oracle-first.tsv"])
    need(sorted(r["case"] for r in first) == sorted(ids)
         and all(r["runner_exit"] == "77" and r["status"] == "blocked"
                 and r["oracle_verified"] == "false" for r in first),
         f"passe oracle en premier incomplète ou non bloquée : {label}")

    values = {}
    for case in cases:
        cid = case["id"]
        where = f"{label} {cid}"
        need(f"{run_dir}/{cid}/{case['path']}" in files, f"entrée copiée manquante : {where}")
        result = json.loads(files[f"{run_dir}/{cid}/result.json"])
        need(case["sha256"] == sha(files[f"{run_dir}/{cid}/{case['path']}"])
             == result["input_sha256"] == base[cid]["input_sha256"]
             == before.get(f"corpus/wave4-fields/{case['path']}"),
             f"empreinte d'entrée incohérente : {where}")
        need(result["status"] == "BLOCKED"
             and result["stages"] == {**dict.fromkeys(STAGES, "PASS"),
                                      STAGES[-1]: "BLOCKED"},
             f"étapes inattendues : {where}")
        run = result["runs"]["engine"]
        need(run["ok"] and run["exit_code"] == 0, f"moteur en échec : {where}")
        need(result["runs"]["oracle"]["runner_exit_code"] == 77, f"oracle non 77 : {where}")
        got, seen = run["metrics"], set()
        for check in result["checks"]:
            if check["check"] != "engine_vs_analytical":
                need(check["status"] == "BLOCKED", f"oracle non bloqué : {where}")
                continue
            name = check["metric"]
            ref = case["references"].get(name)
            need(ref is not None and check["status"] == "PASS"
                 and (check["left"], check["right"], check["atol"], check["rtol"])
                 == (got.get(name), ref["value"], ref["atol"], ref["rtol"]),
                 f"contrôle incohérent avec le manifeste : {where} {name}")
            seen.add(name)
        need(seen == set(case["references"]), f"métrique manquante : {where}")
        values[cid] = got

    log = files[f"{prefix}fields-oracle.log"].decode().splitlines()
    need(log[0].startswith("BLOCKED ") and log[-1] == "exit=2",
         f"champs oracle non bloqués : {label}")
    return values


def analyze_w4(files, manifest_raw):
    """Recompute the W4 deviations and witnesses, then compare with the logs."""
    run = json.loads(files[only(files, r"rerun/harness/[^/]+/summary\.json")])
    need(run["manifest_sha256"] == sha(manifest_raw),
         "manifeste W4 différent de celui de l'exécution")
    cases = json.loads(manifest_raw)["cases"]
    need(len(cases) == 15 == len({c["id"] for c in cases}), "attendu : 15 cas W4")
    values = analyze_w4_run(files, "rerun/", cases, manifest_raw)
    control = analyze_w4_run(files, "", cases, manifest_raw)
    need(values == control, "l'exécution de contrôle donne d'autres valeurs")

    refs = {c["id"]: {**c["references"], **c["field_references"]} for c in cases}
    bases = {c["family"]: c["id"] for c in cases if c["variant"] == "base"}
    checked, witnesses = [], []
    for case in cases:
        cid = case["id"]
        got, base = values[cid], bases[case["family"]]
        moved, still = [], []
        for name, ref in refs[cid].items():
            need(name in got, f"valeur W4 manquante : {cid} {name}")
            a, b = got[name], ref["value"]
            need(within(a, b, ref), f"valeur W4 hors tolérance : {cid} {name}")
            diff = abs(a - b)
            checked.append({"case": cid, "name": name, "unit": ref["unit"], "engine": a,
                            "ref": b, "atol": ref["atol"], "rtol": ref["rtol"], "diff": diff,
                            "ratio": diff / (ref["atol"] + ref["rtol"] * max(abs(a), abs(b)))})
            if case["variant"] != "base":
                expect = not within(b, refs[base][name]["value"], ref)
                seen = not within(a, refs[base][name]["value"], ref)
                need(expect == seen, f"sensibilité inattendue : {cid} {name}")
                (moved if seen else still).append(name)
        if case["variant"] != "base":
            need(moved, f"aucune grandeur ne bouge : {cid}")
            probe, meaning = W4_PROBE[case["family"]]
            witnesses.append({
                "case": cid, "parameter": case["changed_parameter"], "moved": moved,
                "still": still, "probe": probe, "meaning": meaning,
                "from": case["parameters"][case["changed_parameter"]],
                "was": next(c for c in cases if c["id"] == base)
                       ["parameters"][case["changed_parameter"]]["value"],
                "base": values[base][probe], "value": got[probe],
                "measured": got[probe] / values[base][probe],
                "expected": refs[cid][probe]["value"] / refs[base][probe]["value"]})
    need(len(checked) == 210 and len(witnesses) == 12,
         "attendu : 210 valeurs et 12 sensibilités")

    for prefix in ("rerun/", ""):
        log = files[f"{prefix}fields-engine.log"].decode().splitlines()
        need(log == [f"witness {w['case']} ({w['parameter']}): moved {' '.join(w['moved'])}"
                     for w in witnesses]
             + ["PASS side=engine cases=15 values=210 failures=0", "exit=0"],
             "fields-engine.log contredit le recalcul")
    need("result=BLOCKED exit=2" in files["rerun/run.log"].decode(), "run.log : statut inattendu")
    return {"cases": cases, "values": checked, "witnesses": witnesses}


# Wave 5 --------------------------------------------------------------------

def printed(text, label):
    """Numbers after `label` on output (not echo) lines, one list per line."""
    number = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
    return [[float(re.sub("[Dd]", "E", t)) for t in m[1].split()]
            for line in text.splitlines() if not line.lstrip().startswith(("$", "*"))
            for m in re.finditer(rf"(?<!\S){label}((?:\s+{number}(?!\S))+)", line)]


def w5_records(report, cases, where):
    """The ten records of a run: same inputs, engine passed, oracle blocked."""
    records = {r["id"]: r for r in report["records"]}
    need(len(report["records"]) == len(records) == report["cases"] == len(cases)
         and set(records) == {c["id"] for c in cases}, f"cas manquants ou en double : {where}")
    need(report["result"] == "BLOCKED" and report["compatibility_claimed"] == 0,
         f"statut ou compatibilité inattendu : {where}")
    for case in cases:
        record = records[case["id"]]
        need(record["input_sha256"] == case["sha256"],
             f"empreinte d'entrée incohérente : {where} {case['id']}")
        oracle = record["oracle"]
        need(oracle["verdict"] == "BLOCKED" and oracle["runner_exit"] == 77
             and oracle["oracle_verified"] is False, f"oracle non bloqué : {where} {case['id']}")
        need(record["engine"]["verdict"] == "PASS" and not record["engine"]["reasons"],
             f"moteur en échec : {where} {case['id']}")
    return records


def analyze_w5(files, manifest_raw, history):
    """Recompute every W5 value from the raw listings of the replay."""
    cases = json.loads(manifest_raw)["cases"]
    need(len(cases) == 10 == len({c["id"] for c in cases}), "attendu : 10 entrées W5")
    report = json.loads(files["results.json"])
    versions = report["versions"]
    need(versions["engine_base"] == versions["harness_commit"] == W5_COMMIT
         and versions["harness_dirty"] is False, "commit W5 inattendu ou arbre modifié")
    need(versions["binary_sha256"] == W5_BINARY_SHA, "empreinte du binaire W5 inattendue")
    need(versions["manifest_sha256"] == sha(manifest_raw), "manifeste altéré : W5")
    records = w5_records(report, cases, "W5")

    values, diagnostic = [], []
    for case in cases:
        cid = case["id"]
        source = files.get(f"inputs/{case['path']}")
        need(source is not None and sha(source) == case["sha256"],
             f"entrée W5 absente ou altérée : {cid}")
        need(bool(case.get("rust_choice")) == (cid in W5_CHOICES), f"choix Rust non décrit : {cid}")
        run = records[cid]["engine"]
        output = run["stdout"] + "\n" + run["stderr"]
        lines = output.splitlines()
        banners = [i for i, line in enumerate(lines) if line.strip().startswith("*****")]
        if case.get("expected_error"):
            need(run["exit_code"] == 1 and len(banners) == 1
                 and lines[banners[0]].strip() == W5_REFUSAL[0]
                 and re.fullmatch(W5_REFUSAL[1], "".join(lines[banners[0] + 1:banners[0] + 2]))
                 and not printed(output, case["expected_error"]["forbidden_label"]),
                 f"refus W5 non observé : {cid}")
            diagnostic = [lines[banners[0]].strip(), lines[banners[0] + 1].strip()]
            continue
        need(run["exit_code"] == 0 and not banners, f"moteur en échec : W5 {cid}")
        for ref in case["checks"]:
            label, index = ref["label"], ref["index"]
            hits = printed(run["stdout"], label)
            size = sum(c["label"] == label for c in case["checks"])
            need(len(hits) == 1 and len(hits[0]) == size, f"valeur W5 manquante : {cid} {label}")
            a, b = hits[0][index], ref["value"]
            need(within(a, b, ref), f"valeur W5 hors tolérance : {cid} {label}[{index}]")
            values.append({"case": cid, "label": label, "index": index, "engine": a, "ref": b,
                           "atol": ref["atol"], "rtol": ref["rtol"], "diff": abs(a - b)})
    need(len(values) == 32 and diagnostic, "attendu : 32 valeurs W5 et un refus")

    simulated = []
    for cid in ("cubes", "reverseCub"):
        result = json.loads(files[f"simulated-oracle/{cid}.result.json"])
        need(result["status"] == "ok" and result["exit_code"] == 0
             and result["oracle_verified"] is False
             and result["input_sha256"] == next(c["sha256"] for c in cases if c["id"] == cid),
             f"simulation du lanceur incohérente : {cid}")
        simulated.append(cid)

    runs = []
    for name, digest in W5_HISTORY_SHA.items():
        need(name in history and sha(history[name]) == digest,
             f"preuve historique W5 absente ou altérée : {name}")
        earlier = json.loads(history[name])
        w5_records(earlier, cases, f"W5 {name}")
        runs.append((f"{W5_HISTORY_LINK}/{name}", earlier["versions"]))
    runs.append((f"{W5_LINK}/results.json", versions))
    return {"cases": cases, "values": values, "diagnostic": diagnostic,
            "versions": versions, "runs": runs, "simulated": simulated}


# Scaling -------------------------------------------------------------------

def conditioning(kind, n):
    """b = 2^-53 * kappa, the estimate the manifest tolerances were set from."""
    kappa = 16 * (n / 1.875) ** 4 if kind == "beam" else 16 * n * n / math.pi ** 2
    return 2.0 ** -53 * kappa


def analyze_scaling(committed, raw, manifest_raw):
    """Recompute every deviation from the raw run, checked against the verdicts."""
    cases = json.loads(manifest_raw)["cases"]
    need(len(cases) == 13 == len({c["id"] for c in cases}), "attendu : 13 cas scaling")
    results = json.loads(committed["results.json"])
    summary_name = only(raw, r"[^/]+/summary\.json")
    run_dir = summary_name.rsplit("/", 1)[0]
    summary = json.loads(raw[summary_name])

    need(results["manifest_sha256"] == summary["manifest_sha256"] == sha(manifest_raw),
         "manifeste altéré : scaling")
    need(results["git"] == summary["git"] == {"commit": SCALING_COMMIT, "dirty": True},
         "commit scaling inattendu")
    need(results["engines"] == summary["engines"]
         and results["timestamp_utc"] == summary["timestamp_utc"],
         "relevé brut d'une autre exécution : scaling")
    engine = summary["engines"]["engine"]
    need(engine["program_sha256"] == SCALING_BINARY_SHA and engine["version"] == ENGINE_VERSION
         and committed["engine.sha256"].decode().split()[0] == SCALING_BINARY_SHA,
         "empreinte du binaire scaling inattendue")
    need(summary["repeats"] == 1 and summary["status"] == "BLOCKED", "statut scaling inattendu")
    need(committed["collect.log"].decode().splitlines()
         == ["oracle PASS=0/13 FAIL=0/13 BLOCKED=13/13",
             "engine PASS=13/13 FAIL=0/13 BLOCKED=0/13", "exit=2"],
         "collect.log scaling inattendu")

    ids = [c["id"] for c in cases]
    rows = {r["id"]: r for r in results["cases"]}
    found = [n.split("/")[1] for n in raw if re.fullmatch(rf"{run_dir}/[^/]+/result\.json", n)]
    need(len(results["cases"]) == len(rows) and set(ids) == set(rows) == set(found),
         "cas manquants ou en trop : scaling")

    values, out = [], []
    for case in cases:
        cid, row = case["id"], rows[case["id"]]
        folder, where = f"{run_dir}/{cid}", f"scaling {cid}"
        for name in ("result.json", case["path"], "engine.stdout.log"):
            need(f"{folder}/{name}" in raw, f"fichier brut manquant : {where} {name}")
        record = json.loads(raw[f"{folder}/result.json"])
        need(case["sha256"] == sha(raw[f"{folder}/{case['path']}"]) == record["input_sha256"]
             == row["input_sha256"], f"empreinte d'entrée incohérente : {where}")
        run, oracle = record["runs"]["engine"], record["runs"]["oracle"]
        need(row["oracle"]["status"] == record["status"] == "BLOCKED"
             and oracle["runner_exit_code"] == 77 and not oracle.get("metrics"),
             f"oracle non bloqué : {where}")
        need(row["engine"] == {"status": "PASS", "reason": "", "misses": {}}
             and run["ok"] and run["exit_code"] == 0, f"moteur en échec : {where}")
        samples = record["timing"]["engine"]["samples"]
        need(len(samples) == 1 and samples == row["engine_single_sample"],
             f"mesure brute différente du relevé versionné : {where}")

        refs = {**case["references"], **case["field_references"]}
        got = run["metrics"]
        listing = dict(re.findall(r"^\s*GBM (\w+) =\s+(\S+)\s*$",
                                  raw[f"{folder}/engine.stdout.log"].decode(), re.M))
        need(set(got) == set(listing) == set(refs) and len(refs) == row["values"],
             f"grandeurs manquantes ou en trop : {where}")
        need((got["n_el"], got["n_no"]) == (case["mesh"]["elements"], case["mesh"]["nodes"])
             and case["mesh"] == row["mesh"], f"NBEL ou NBNO inattendu : {where}")

        kind, n = case["kind"], case["parameters"]["N"]["value"]
        b = conditioning(kind, n)
        mine = []
        for name, ref in refs.items():
            a, want = got[name], ref["value"]
            need(float(listing[name]) == a, f"sortie brute contredite : {where} {name}")
            need(within(a, want, ref), f"valeur scaling hors tolérance : {where} {name}")
            exact = name in ("n_el", "n_no")
            need(math.isclose(ref["rtol"], 0.0 if exact else max(1e-6, b), rel_tol=1e-9),
                 f"rtol différent de la règle : {where} {name}")
            diff = abs(a - want)
            allowed = ref["atol"] + ref["rtol"] * max(abs(a), abs(want))
            mine.append({"case": cid, "family": case["family"], "name": name, "unit": ref["unit"],
                         "engine": a, "ref": want, "atol": ref["atol"], "rtol": ref["rtol"],
                         "diff": diff, "rel": diff / abs(want) if want else None,
                         "allowed": allowed, "ratio": diff / allowed if allowed else 0.0})
        values += mine
        out.append({"id": cid, "family": case["family"], "n": n, "path": case["path"],
                    "mesh": case["mesh"], "b": b, "rtol": max(1e-6, b), "values": mine})
    need(len(values) == 202, "attendu : 202 valeurs scaling")
    return {"cases": out, "values": values, "run_dir": run_dir}


# Phase change --------------------------------------------------------------

def analyze_phase(files):
    """Rejudge the replay from its raw bytes; the recorded verdicts are not trusted."""
    need("manifest.json" in files, "manifeste phase-change absent")
    manifest = json.loads(files["manifest.json"])
    summary_name = only(files, r"harness/[^/]+/summary\.json")
    run_dir = summary_name.rsplit("/", 1)[0]
    summary = json.loads(files[summary_name])
    env = files["environment.txt"].decode().splitlines()
    engine = summary["engines"]["engine"]
    need(env[:2] == [PHASE_COMMIT, PHASE_TREE]
         and summary["git"] == {"commit": PHASE_COMMIT, "dirty": False},
         "commit, arbre ou propreté phase-change inattendus")
    need(engine["program_sha256"] == PHASE_BINARY_SHA and env[-1].startswith(PHASE_BINARY_SHA)
         and engine["version"] == ENGINE_VERSION, "binaire phase-change inattendu")
    need(summary["manifest_sha256"] == sha(files["manifest.json"]), "manifeste altéré : phase-change")
    need(summary["status"] == "BLOCKED" and files["harness.exit"].decode().strip() == "2",
         "statut phase-change inattendu")
    entries = {c["id"]: c for c in manifest["cases"]}
    found = {m[1] for n in files
             if (m := re.fullmatch(rf"{re.escape(run_dir)}/([^/]+)/result\.json", n))}
    need(len(manifest["cases"]) == len(PHASE_CASES) and set(entries) == set(PHASE_CASES) == found,
         "cas phase-change manquants ou en trop")
    first = {r["case"]: r for r in tsv(files["oracle-first.tsv"])}
    need(set(first) == set(PHASE_CASES), "passe oracle phase-change incomplète")
    tests = re.findall(r"test result: ok\. (\d+) passed; 0 failed", files["tests.log"].decode())
    need(len(tests) == 2, "tests phase-change en échec ou absents")

    cases = []
    for cid in PHASE_CASES:
        entry, folder = entries[cid], f"{run_dir}/{cid}"
        result = json.loads(files[f"{folder}/result.json"])
        source = files.get(f"{folder}/{entry['path']}")
        need(source is not None and sha(source) == entry["sha256"] == result["input_sha256"]
             == first[cid]["input_sha256"], f"empreinte d'entrée incohérente : {cid}")
        oracle = json.loads(files[f"oracle/{cid}/result.json"])
        need(first[cid]["runner_exit"] == "77" and oracle["status"] == "blocked"
             and oracle["oracle_verified"] is False
             and all(r["runs"]["oracle"]["runner_exit_code"] == 77
                     for r in result["repeat_results"])
             and result["stages"]["oracle_numeric_compare"] == "BLOCKED"
             and all(c["status"] == "BLOCKED" for c in result["checks"]
                     if c["check"] != "engine_vs_analytical"),
             f"oracle non bloqué : {cid}")
        need(all(result["stages"][s] == "PASS" for s in STAGES[:4]), f"étape en échec : {cid}")
        out, err = files[f"{folder}/engine.stdout.log"], files[f"{folder}/engine.stderr.log"]
        run = result["runs"]["engine"]
        negative = entry.get("expected_error", False)
        values, diagnostic = [], []
        if negative:
            need(run["exit_code"] == 1 and result["engine_rejection"] == "category_demonstrated"
                 and compare.diagnostic_problem(entry, out, err) is None,
                 f"refus phase-change non démontré : {cid}")
            diagnostic = [line.strip() for line in (err + out).decode("latin-1").splitlines()
                          if line.strip() and not line.lstrip().startswith("$")]
        else:
            parsed, reasons = compare.read_listing(out, err)
            need(run["exit_code"] == 0 and not reasons, f"exécution en échec : {cid}")
            closed = analytical.REFERENCES[entry["kind"]](
                {k: v["value"] for k, v in entry["parameters"].items()})
            for name, ref in entry["references"].items():
                need(name in parsed["metrics"], f"valeur phase-change manquante : {cid} {name}")
                a, b = parsed["metrics"][name], closed[name][0]
                need(within(b, ref["value"], {"atol": 0.0, "rtol": 1e-12}),
                     f"référence différente de la formule : {cid} {name}")
                need(within(a, b, ref), f"hors tolérance : {cid} {name}")
                values.append({"name": name, "engine": a, "ref": b, "atol": ref["atol"],
                               "rtol": ref["rtol"], "unit": ref["unit"], "diff": abs(a - b)})
        cases.append({"id": cid, "negative": negative, "values": values,
                      "diagnostic": diagnostic, "sha": entry["sha256"],
                      "link": f"{folder}/{entry['path']}", "result": f"{folder}/result.json",
                      "kind": entry.get("kind", ""), "source": source.decode(),
                      "parameters": entry.get("parameters", {})})

    stefan = []
    for c in (c for c in cases if c["kind"] == "phase_stefan"):
        n = c["parameters"]["N"]["value"]
        step = re.search(r"'PAS' (\S+) 0\.25 ;", c["source"])
        need(f"'DROI' {n} P1 P2" in c["source"] and step, f"maillage ou pas illisible : {c['id']}")
        value = c["values"][0]
        stefan.append({**value, "id": c["id"], "n": n, "h": 1 / n, "dt": float(step[1])})
    stefan.sort(key=lambda s: s["n"])
    need([s["n"] for s in stefan] == [20, 40, 80]
         and len({(s["ref"], s["dt"] * s["n"] ** 2) for s in stefan}) <= 2,
         "série de Stefan incomplète")
    for coarse, fine in zip(stefan, stefan[1:]):
        need(0 < fine["diff"] < coarse["diff"], "l'erreur de Stefan ne décroît pas")
        fine["order"] = math.log(coarse["diff"] / fine["diff"]) / math.log(fine["n"] / coarse["n"])
    return {"cases": cases, "stefan": stefan, "env": env, "run_dir": run_dir,
            "rust_tests": sum(map(int, tests))}


def phase_inventory(inputs):
    """The inventory after the replay, against the snapshot the older waves show."""
    raw = inputs[INVENTORY_PHASE]
    need(sha(raw) == INVENTORY_PHASE_SHA, "inventaire altéré : phase-change")
    before = {i["id"]: i for i in json.loads(inputs[INVENTORY_NOW])["items"]}
    after = {i["id"]: i for i in json.loads(raw)["items"]}
    need(set(before) == set(after), "l'inventaire a changé de dénominateur")
    changed = [k for k in after if after[k] != before[k]]
    need(changed == ["thermal.phase-change"]
         and after[changed[0]]["status"] == "verified_analytical",
         "autre changement d'inventaire que thermal.phase-change")
    return {"total": len(after), "was": before[changed[0]]["status"],
            "analytical": sum(i["status"] == "verified_analytical" for i in after.values()),
            "oracle": sum(i["status"] == "verified_oracle" for i in after.values())}


# Inventory -----------------------------------------------------------------

def analyze_bench(files, manifest_raw):
    """The protocol 1.2 campaign, rechecked and recomputed from its raw series."""
    names = ("campagne/campaign.json", "campagne/journaux.tar.xz", "campagne/RAPPORT.md",
             "champs.json")
    need(all(n in files for n in ("SHA256SUMS", *names)), "fichier de campagne 1.2 manquant")
    listed = dict(reversed(line.split()) for line in files["SHA256SUMS"].decode().splitlines())
    need(listed == {n: sha(files[n]) for n in names}, "SHA256SUMS de la campagne 1.2 contredit")
    return check_campaign(*(files[n] for n in names), manifest_raw, BENCH_COMMIT,
                          BENCH_BINARY_SHA, BENCH_CASES, BENCH_VALUES)


def check_campaign(raw, packed, printed_report, fields, manifest_raw, commit, binary, count, values):
    """One protocol 1.2 campaign; `fields` and `values` are None without field references."""
    run = integrity.strict_json(raw)
    problems = integrity.coherence(run)
    need(not problems, f"campagne 1.2 incohérente : {problems[:3]}")
    need(run.get("journaux_sha256") == sha(packed), "journaux 1.2 : empreinte différente")
    logs, folders = integrity.read_archive(packed)
    copy = logs.get("journaux/campaign.json", b"null")
    need(integrity.strict_json(copy) == {k: v for k, v in run.items() if k != "journaux_sha256"},
         "campagne 1.2 différente de sa copie journalisée")
    manifest = logs.get("journaux/manifeste.json")
    need(manifest == manifest_raw and sha(manifest) == run["manifeste_sha256"],
         "manifeste de la campagne 1.2 inattendu")
    problems = (integrity.manifest_problems(run, logs)
                + integrity.journal_problems(run, logs, folders))
    need(not problems, f"journaux 1.2 contradictoires : {problems[:3]}")

    env = run["environnement"]
    need((run["protocole"], run["nature"]) == (bench.PROTOCOL_VERSION, "mesure")
         and env["git"] == {"commit": commit, "dirty": False},
         "provenance de la campagne 1.2 inattendue")
    need(run["moteur"]["sha256"] == binary, "binaire de la campagne 1.2 inattendu")
    rows = run["echantillons"]
    warmups = [r for r in rows if r["echauffement"]]
    need((len(run["cas"]), run["repetitions"], len(warmups), len(rows))
         == (count, REPEATS, count, count * (REPEATS + 1)),
         "plan de la campagne 1.2 incomplet")
    need(all(r["rust"]["statut"] == integrity.OK for r in rows), "échantillon Rust non OK")
    need((env["oracle_manifest"] or {}).get("status") == "BLOCKED"
         and all(r["oracle"]["statut"] == r["cast3m"]["statut"] == integrity.BLOQUE
                 and r["oracle"]["exit_code"] == 77 for r in rows),
         "oracle non bloqué dans la campagne 1.2")

    cases = integrity.strict_json(manifest)["cases"]
    checked = 0
    if fields is not None:
        judged = champs.judge(cases, rows)
        need(integrity.strict_json(fields)
             == {"manifeste_sha256": run["manifeste_sha256"], "cas": judged},
             "champs.json diffère des valeurs recalculées")
        checked = sum(c["rust"]["references"] * c["rust"]["statuts"][integrity.OK]
                      for c in judged.values())
        need(checked == values and not any(c["rust"]["ecarts"] for c in judged.values()),
             "valeurs contrôlées de la campagne 1.2 inattendues")

    results = bench.analyse(run)
    ratios = [m["ratio_rust_sur_cast3m"] for e in results for m in e["mesures"].values()]
    need(ratios == [None] * (count * len(bench.UNITS)), "ratio non refusé")
    need(bench.report(run).encode() == printed_report, "RAPPORT.md diffère des séries brutes")
    elements = {c["id"]: int(c["parameters"]["N"]["value"] if fields is None
                             else c["field_references"]["n_el"]["value"]) for c in cases}
    loads = [r["rust"]["charge_1min"] for r in rows]
    return {"run": run, "results": results, "elements": elements, "rows": len(rows),
            "warmups": len(warmups), "checked": checked, "ratios": len(ratios),
            "loads": (min(loads), max(loads))}


def coverage_of(inventory):
    coverage = {d["id"]: collections.Counter() for d in inventory["domains"]}
    for item in inventory["items"]:
        coverage[item["domain"]][item["status"]] += 1
    return coverage


def analyze_inventory(inputs):
    """The current inventory and notice list, beside the historical 3cb7715 one."""
    need(sha(inputs[INVENTORY_NOW]) == INVENTORY_NOW_SHA, "inventaire altéré : f48db0d")
    need(sha(inputs[NOTICES]) == NOTICES_SHA, "liste de notices altérée")
    now = json.loads(inputs[INVENTORY_NOW])
    old = {i["id"]: i["status"] for i in json.loads(inputs[INVENTORY])["items"]}
    need(set(old) == {i["id"] for i in now["items"]}, "identifiants d'inventaire différents")
    notices = json.loads(inputs[NOTICES])
    counts = notices["denominators"]
    need(notices["compatibility_credit"] == "none" and counts["official_notice_total"] is None
         and counts["observed_notice_names"] == len(notices["notices"])
         and counts["v1_items"] == len(now["items"]), "liste de notices incohérente")
    return {"now": coverage_of(now), "notices": counts,
            "changed": [i["name"] for i in now["items"] if old[i["id"]] != i["status"]]}


# DYNE, light masses ----------------------------------------------------------

def rows_of(data, key):
    out = {}
    for row in tsv(data):
        name = tuple(row[k] for k in key)
        need(name not in out, f"ligne DYNE en double : {name}")
        out[name] = row
    return out


def printed_values(stdout):
    return {m[1]: float(m[2]) for m in re.finditer(r"GBM (\w+) =\s+(\S+)", stdout)}


def dyne_summary(raw, folder, count):
    name = only(raw, rf"{folder}/harness/[^/]+/summary\.json")
    summary = json.loads(raw[name])
    need(summary["git"] == {"commit": INTEGRATION_COMMIT, "dirty": False},
         f"commit d'intégration : {folder}")
    need(summary["engines"]["engine"]["program_sha256"] == INTEGRATION_BINARY_SHA,
         f"binaire d'intégration : {folder}")
    cases = summary["cases"]
    need(len(cases) == count and summary["repeats"] == 1, f"cas manquants : {folder}")
    for case in cases:
        need(all(case["stages"][s] == "PASS" for s in STAGES[:-1])
             and case["stages"][STAGES[-1]] == "BLOCKED" and case["status"] == "BLOCKED",
             f"étape inattendue : {folder}/{case['id']}")
    first = [line.split("\t") for line in raw[f"{folder}/oracle-first.tsv"].decode().splitlines()]
    first = [r for r in first if r[0].endswith(".dgibi")]
    need(sorted(r[0] for r in first) == sorted(f"{c['id']}.dgibi" for c in cases)
         and all(r[1] == "77" for r in first), f"oracle en premier non bloqué : {folder}")
    return name.rsplit("/", 1)[0], summary


def analyze_dyne(committed, originals, integration, manifest_raw, wave5_raw):
    """Cross-check the two sets of DYNE evidence. Nothing is run or extracted."""
    manifest = json.loads(manifest_raw)
    entries = {c["id"]: c for c in manifest["cases"]}
    negative = [c for c in entries.values() if c.get("expected_error")]
    analytic = [c for c in entries.values() if not c.get("expected_error")]
    need((len(entries), len(analytic), len(negative)) == (18, 14, 4),
         "manifeste DYNE : 14 cas analytiques et 4 négatifs attendus")

    # Two formulations of the scheme: the manifest's and the harness's.
    for case in analytic:
        params = {k: v["value"] for k, v in case["parameters"].items()}
        again = analytical.newmark_steps(params)
        for name, ref in case["references"].items():
            need(math.isclose(again[name][0], ref["value"], rel_tol=1e-12),
                 f"référence DYNE non retrouvée : {case['id']} {name}")

    sums = {"SHA256SUMS": committed["SHA256SUMS"], "corpus.tsv": committed["corpus.tsv"],
            "original.tsv": committed["original.tsv"],
            **{f"../original/{n}": d for n, d in originals.items()}}
    verify_sums(sums, None)

    # Before and after, as committed with the fix.
    corpus = rows_of(committed["corpus.tsv"], ("cas", "mesure"))
    expected = {(c["id"], m) for c in analytic for m in c["references"]}
    expected |= {(c["id"], "refus") for c in negative}
    need(set(corpus) == expected, "corpus.tsv : mesures manquantes ou en trop")

    # The integrated replay.
    verify_sums(integration, INTEGRATION_SUMS_SHA)
    raw = {n.removeprefix("raw/"): d for n, d in integration.items() if n.startswith("raw/")}
    need(raw["head.txt"].decode().strip() == INTEGRATION_COMMIT
         and not raw["status-before.txt"] and not raw["status-after.txt"],
         "commit ou état du rejeu d'intégration inattendu")

    run, summary = dyne_summary(raw, "newmark-dyne", 18)
    need(summary["manifest_sha256"] == sha(manifest_raw), "manifeste altéré : newmark-dyne")
    need({c["id"] for c in summary["cases"]} == set(entries), "cas DYNE rejoués différents")
    replay = {}
    for cid, case in entries.items():
        result = json.loads(raw[f"{run}/{cid}/result.json"])
        source = raw[f"{run}/{cid}/{case['path']}"]
        need(sha(source) == case["sha256"] == result["input_sha256"],
             f"empreinte d'entrée incohérente : {cid}")
        need(result["runs"]["oracle"]["runner_exit_code"] == 77
             and all(c["status"] == "BLOCKED" for c in result["checks"]
                     if c["check"] != "engine_vs_analytical"), f"oracle non bloqué : {cid}")
        engine = result["runs"]["engine"]
        stdout = raw[f"{run}/{cid}/engine.stdout.log"].decode()
        if case.get("expected_error"):
            text = stdout + raw[f"{run}/{cid}/engine.stderr.log"].decode()
            need(engine["exit_code"] == 1
                 and all(x in text for x in case["engine_diagnostic"]["contains"]),
                 f"refus DYNE non observé : {cid}")
            row = corpus[cid, "refus"]
            need(row["avant"] == row["apres"] == "PASS", f"refus DYNE du relevé : {cid}")
            continue
        values = printed_values(stdout)
        need(engine["exit_code"] == 0 and values == engine["metrics"]
             and set(values) == set(case["references"]), f"sortie brute contredite : {cid}")
        for name, ref in case["references"].items():
            need(within(values[name], ref["value"], ref), f"hors tolérance : {cid} {name}")
        replay[cid] = values

    metrics = []
    for case in analytic:
        for name, ref in case["references"].items():
            row = corpus[case["id"], name]
            need(float(row["reference"]) == ref["value"], f"référence de corpus.tsv : {name}")
            item = {"case": case["id"], "name": name, "ref": ref, "after_int": replay[case["id"]][name]}
            for key, gap in (("avant", "ecart_avant"), ("apres", "ecart_apres")):
                if row[key] == "pas de resultat":
                    need(key == "avant" and not row[gap], f"résultat après manquant : {case['id']}")
                    item[key] = None
                    continue
                item[key] = float(row[key])
                need(row[gap] == f"{abs(item[key] - ref['value']):.1e}",
                     f"écart de corpus.tsv contredit : {case['id']} {name}")
            need(within(item["apres"], ref["value"], ref), f"hors tolérance après : {name}")
            metrics.append(item)

    # The seven programs of the review.
    before = rows_of(committed["original.tsv"], ("programme", "moteur"))
    after = rows_of(raw["newmark-dyne/replay-original.tsv"], ("programme", "moteur"))
    names = [*DYNE_PROGRAMS, *DYNE_REFUSED]
    need(set(originals) == {f"{n}.dgibi" for n in names}
         and set(before) == {(n, e) for n in names for e in ("oracle", "avant", "apres")}
         and set(after) == {(n, e) for n in names for e in ("oracle", "apres")},
         "sept programmes d'origine attendus")
    programs = []
    for name in names:
        digest = sha(originals[f"{name}.dgibi"])[:16]
        rows = [before[name, e] for e in ("oracle", "avant", "apres")]
        rows += [after[name, e] for e in ("oracle", "apres")]
        need(all(r["sha256"] == digest for r in rows), f"empreinte du programme : {name}")
        need(before[name, "oracle"]["code"] == after[name, "oracle"]["code"] == "77",
             f"oracle non bloqué : {name}")
        need(before[name, "apres"] == after[name, "apres"],
             f"le rejeu d'intégration diffère du relevé : {name}")
        item = {"name": name, "refused": name in DYNE_REFUSED}
        for engine in ("avant", "apres"):
            row = before[name, engine]
            values = None
            if row["code"] == "0":
                need(row["resultat"].startswith("U1 U2 U3 "), f"sortie illisible : {name}")
                values = [float(x) for x in row["resultat"].split()[3:]]
            item[engine] = {"code": row["code"], "values": values, "text": row["resultat"]}
        if item["refused"]:
            need(item["apres"]["code"] == "1" and "structure instable" in item["apres"]["text"],
                 f"refus attendu : {name}")
        else:
            entry = entries[DYNE_PROGRAMS[name]]
            values = item["apres"]["values"]
            need(values and len(values) == (1 if name == "first" else 3),
                 f"valeurs manquantes : {name}")
            item["refs"] = [entry["references"][f"u1_{i + 1}"]["value"] for i in range(len(values))]
            item["case"] = entry["id"]
            # The manifest tolerance, widened by the rounding to six printed digits.
            for i, (value, ref) in enumerate(zip(values, item["refs"])):
                rule = entry["references"][f"u1_{i + 1}"]
                need(abs(value - ref) <= rule["atol"]
                     + (rule["rtol"] + 5e-6) * max(abs(value), abs(ref)),
                     f"hors tolérance : {name}")
        programs.append(item)

    # Other campaigns replayed on the same commit: verdicts read, values not recomputed.
    dyne_summary(raw, "wave4-fields", 15)
    last = raw["wave4-fields/fields-engine.log"].decode().splitlines()[-1]
    need(last == "PASS side=engine cases=15 values=210 failures=0", "champs W4 non conformes")
    _, phase = dyne_summary(raw, "phase-change", 12)
    w5 = json.loads(raw["w5-current/results.json"])
    need(w5["versions"]["engine_base"] == INTEGRATION_COMMIT
         and w5["versions"]["harness_dirty"] is False
         and w5["versions"]["binary_sha256"] == INTEGRATION_BINARY_SHA
         and w5["versions"]["manifest_sha256"] == sha(wave5_raw), "provenance W5 sur af09dce")
    need(w5["compatibility_claimed"] == 0 and len(w5["records"]) == 10
         and all(r["engine"]["verdict"] == "PASS" and r["oracle"]["verdict"] == "BLOCKED"
                 for r in w5["records"]), "rejeu W5 sur af09dce non conforme")

    light = [c["id"] for c in analytic
             if any(x in (LIGHT, 1.0 + LIGHT) for row in c["parameters"]["M"]["value"] for x in row)]
    return {"analytic": len(analytic), "negative": len(negative), "metrics": metrics,
            "programs": programs, "light": light, "entries": entries, "run": run,
            "w4": (15, 210), "w5": len(w5["records"]), "phase": len(phase["cases"])}


# Thermo-mechanical couplings at 8bd002c --------------------------------------

def strict_load(raw):
    """JSON without NaN, Infinity, overflowing numbers or repeated keys."""
    def refuse(token):
        raise EvidenceError(f"JSON non strict : {token}")

    def number(token):
        value = float(token)
        return value if math.isfinite(value) else refuse(token)

    def pairs(items):
        out = dict(items)
        return out if len(out) == len(items) else refuse("clé répétée")

    return json.loads(raw, parse_constant=refuse, parse_float=number, object_pairs_hook=pairs)


def thermo_convergence(values, references):
    """The refinement series of run.py, recomputed from the archived values."""
    def series(prefix, levels, metric, target):
        return [abs(values[prefix % n][metric][0] - target) for n in levels]

    e_a_sect = 200e9 * 1.2e-5 * 0.01
    rate = math.pi ** 2 / 10.0
    t_end = 100.0 * math.exp(-rate)
    n_end = -e_a_sect * 200.0 / math.pi * (math.exp(-rate) - 1)
    out = []

    def add(name, label, unit, target, levels, errors, low, high):
        need(all(errors), f"erreur nulle dans la série {name}")
        ratios = [a / b for a, b in zip(errors, errors[1:])]
        out.append({"name": name, "label": label, "unit": unit, "target": target,
                    "levels": levels, "errors": errors, "ratios": ratios, "low": low, "high": high,
                    "pass": all(low <= r and (high is None or r <= high) for r in ratios)})

    bar = -e_a_sect * 100.0 / 3
    add("bar_quadratic_h2", "Barre bloquée, T quadratique : force", "N",
        "intégrale exacte de T : −E·A·ALPH·100/3", "2, 4, 8, 16, 32 éléments",
        series("d_bar_quad_n%02d", (2, 4, 8, 16, 32), "r_right", bar), 3.99, 4.01)
    for metric, label, unit in (("uy_pb", "QUA4 sous gradient transverse : flèche", "m"),
                                ("smxx_max", "QUA4 sous gradient transverse : contrainte", "Pa")):
        target = references["d_gradient_qua4_n02"][metric]["value"]
        add(f"qua4_locking_{metric}", label, unit, "solution libre de la plaque",
            "2, 4, 8, 16 éléments en hauteur",
            series("d_gradient_qua4_n%02d", (2, 4, 8, 16), metric, target), 1.8, None)
    for metric, label, unit, target, formula in (
            ("t_end", "température au milieu", "K", t_end, "continu : 100·exp(−r)"),
            ("n_end", "force dans la barre", "N", n_end,
             "continu : −E·A·ALPH·(200/π)·(exp(−r) − 1)")):
        add(f"sine_backward_euler_dt_{metric}", f"Relaxation sinusoïdale, Δt : {label}", unit,
            formula, "10, 20, 40, 80 pas",
            series("c_sine_time_s%03d", (10, 20, 40, 80), metric, target), 1.7, 2.3)
        add(f"sine_h2_dt4_{metric}", f"Relaxation sinusoïdale, h (Δt/h² constant) : {label}", unit,
            formula, "4, 8, 16 éléments",
            series("c_sine_space_n%02d", (4, 8, 16), metric, target), 3.4, 4.6)
    return out


def analyze_thermo(raw, manifest_raw, note_raw, inventory_raw):
    """Recompose the verdicts of 8bd002c from the archived values, without running anything."""
    data = strict_load(raw)
    manifest = strict_load(manifest_raw)
    note = " ".join(note_raw.decode().split())
    need(data["git"] == {"commit": THERMO_COMMIT, "dirty": False}, "commit thermo-mécanique")
    need(data["engine"] == {"version": ENGINE_VERSION, "sha256": THERMO_BINARY_SHA},
         "binaire thermo-mécanique")
    need(data["manifest_sha256"] == sha(manifest_raw), "manifeste altéré : thermo-mécanique")
    entries = {c["id"]: c for c in manifest["cases"]}
    cases = {c["id"]: c for c in data["cases"]}
    need(len(data["cases"]) == len(cases) == len(entries) == len(manifest["cases"]) == 48
         and set(cases) == set(entries), "48 cas thermo-mécaniques attendus")

    failed, wrong, passed, measured, failed_execution = [], [], 0, 0, []
    for cid, case in cases.items():
        entry = entries[cid]
        need(case["input_sha256"] == entry["sha256"], f"empreinte d'entrée thermo : {cid}")
        need(case["oracle"] == "blocked", f"oracle non bloqué : {cid}")
        ran = case["execute"] == "PASS"
        need(case["execute"] in ("PASS", "FAIL"), f"exécution inconnue : {cid}")
        references = entry.get("references", {})
        need(set(case["values"]) == (set(references) if ran else set()),
             f"grandeurs manquantes ou en trop : {cid}")
        bad = []
        for name, (value, ref, status) in case["values"].items():
            rule = references[name]
            need(ref == rule["value"], f"référence différente du manifeste : {cid} {name}")
            ok = abs(value - ref) <= rule["atol"] + rule["rtol"] * max(abs(value), abs(ref))
            need(status == ("PASS" if ok else "FAIL"), f"verdict faux : {cid} {name}")
            measured += 1
            passed += ok
            if not ok:
                bad.append(name)
                wrong.append({"case": cid, "name": name, "value": value, "ref": ref,
                              "unit": rule["unit"]})
        verdict = "PASS" if ran and not bad else "FAIL"
        need(case["internal_assertions"] == verdict
             and case["status"] == ("BLOCKED" if verdict == "PASS" else "FAIL"),
             f"verdict du cas faux : {cid}")
        if verdict == "FAIL":
            failed.append(cid)
        if not ran:
            failed_execution.append(cid)
    need(failed == THERMO_FAILED and failed_execution == THERMO_FAILED[1:]
         and (passed, measured) == (330, 333), "bilan thermo-mécanique différent")
    need([(w["case"], w["name"]) for w in wrong]
         == [("p_history_tref50", n) for n in ("u0", "nfree0", "r0")], "écarts inattendus")
    counts = data["stage_counts"]
    need(counts["execute"] == {"PASS": 46, "FAIL": 2}
         and counts["internal_assertions"] == {"PASS": 45, "FAIL": 3}
         and counts["oracle_numeric_compare"] == {"BLOCKED": 48}, "compte d'étapes faux")

    refusals = {r["case"]: r for r in data["refusals"]}
    negative = [i for i, e in entries.items() if e.get("expected_error")]
    need(len(negative) == 8 and len(data["refusals"]) == 8 and set(refusals) == set(negative),
         "refus manquants")
    for cid, refusal in refusals.items():
        text_ = "\n".join(refusal["diagnostic"])
        need(refusal["pass"] is True and refusal["missing_words"] == []
             and all(w in text_ for w in entries[cid]["refusal_words"]), f"refus faux : {cid}")

    values = {i: c["values"] for i, c in cases.items()}
    convergence = thermo_convergence(values, {i: e.get("references", {}) for i, e in entries.items()})
    archived = {i["name"]: i for i in data["invariants"]}
    need(set(archived) == {c["name"] for c in convergence} and len(data["invariants"]) == 7,
         "séries de raffinement manquantes")
    for series in convergence:
        old = archived[series["name"]]
        need(series["pass"] and old["pass"] is True
             and old["allowed"] == [series["low"], series["high"]]
             and len(old["errors"]) == len(series["errors"])
             and len(old["ratios"]) == len(series["ratios"])
             and all(math.isclose(a, b, rel_tol=1e-9)
                     for a, b in zip(old["errors"] + old["ratios"],
                                     series["errors"] + series["ratios"])),
             f"série de raffinement fausse : {series['name']}")

    # Perfect plasticity: the clamped bar yields when ALPH * T reaches SIGY / E, with T = 50 t.
    threshold = 150e6 / 200e9 / 1.2e-5 / 50.0
    stops = [{"case": c, "step": step, "bound": threshold + step * 0.5 ** THERMO_MAX_CUTS}
             for c, step in (("p_plastic", 1.0), ("p_plastic_sub4", 0.25))]
    need(math.isclose(threshold, 1.25)
         and [round(s["bound"], 12) for s in stops] == [1.2509765625, 1.250244140625]
         and "t = 1,25 et t = 1,25097" in note and THERMO_BINARY_SHA in note,
         "note thermo-mécanique incohérente")

    items = {i["id"]: i["status"] for i in json.loads(inventory_raw)["items"]}
    need(all(items[i] == "implemented_unverified" for i in THERMO_ITEMS),
         "un item de couplage a été promu")

    groups = []
    for prefix, label, what in THERMO_GROUPS:
        ids = [i for i in cases if i.startswith(prefix)]
        groups.append((label, what, len(ids), sum(i in failed for i in ids)))
    need([g[2:] for g in groups] == [(22, 0), (7, 3), (11, 0), (8, 0)], "groupes différents")
    return {"cases": cases, "failed": failed, "passed": passed, "measured": measured,
            "wrong": wrong, "groups": groups, "convergence": convergence, "stops": stops}


# HHT-alpha, linear scheme: one and three free unknowns ------------------------

def read_hht(root=ROOT):
    """The listed evidence, verifiers, notes and decks, by repository path."""
    def read(name):
        need((root / name).is_file(), f"preuve HHT absente : {name}")
        return (root / name).read_bytes()

    files = {name: read(name) for name in HHT_FILES}
    for folder in (HHT_SCALAR, HHT_COUPLED):
        for case in strict_load(files[f"{folder}/manifest.json"])["cases"]:
            files[f"{folder}/{case['path']}"] = read(f"{folder}/{case['path']}")
    return files


def pinned_module(files, name):
    """A corpus verifier, run from the very bytes that were pinned."""
    module = types.ModuleType(name.replace("/", "_").replace("-", "_"))
    exec(compile(files[name], name, "exec"), module.__dict__)
    return module


def hht_cases(files, folder, total, refusals):
    cases = {c["id"]: c for c in strict_load(files[f"{folder}/manifest.json"])["cases"]}
    need(len(cases) == total and sum(bool(c.get("expected_error")) for c in cases.values())
         == refusals, f"{total} entrées dont {refusals} refus attendues : {folder}")
    for cid, case in cases.items():
        need(sha(files[f"{folder}/{case['path']}"]) == case["sha256"], f"entrée HHT altérée : {cid}")
    return cases


def hht_refusal(case, said):
    need(all(w in said for w in case["engine_diagnostic"]["contains"]),
         f"refus HHT sans le diagnostic attendu : {case['id']}")


def hht_table(data, columns):
    """Rows of a run record, `#` header lines apart."""
    lines = data.decode().splitlines()
    head = dict((x.split("\t")[0][2:], x.split("\t")[1:]) for x in lines if x.startswith("# "))
    body = [x.split("\t") for x in lines if not x.startswith("# ")]
    need(body and body[0] == columns and all(len(r) <= len(columns) for r in body),
         "colonnes HHT inattendues")
    return head, [dict(zip(columns, r + [""] * (len(columns) - len(r)))) for r in body[1:]]


def hht_scalar(files):
    cases = hht_cases(files, HHT_SCALAR, 37, 7)
    prefix = f"{HHT_SCALAR}/evidence/"
    evidence = {n[len(prefix):]: d for n, d in files.items() if n.startswith(prefix)}
    verify_sums(evidence, pin=None)
    provenance = evidence["PROVENANCE.md"].decode()
    need(f"commit : `{HHT_COMMITS['scalar']}`, arbre modifié : False" in provenance
         and HHT_BINARY_SHA in provenance
         and sha(files[f"{HHT_SCALAR}/manifest.json"]) in provenance, "provenance HHT scalaire")

    values, shares = collections.defaultdict(dict), []
    _, rows = hht_table(evidence["results.tsv"], ["case", "input_sha256", "metric", "engine",
                                                  "reference", "abs_diff", "allowed", "status"])
    for row in rows:
        cid, metric = row["case"], row["metric"]
        need(cid in cases and row["input_sha256"] == cases[cid]["sha256"]
             and metric not in values[cid], f"ligne HHT inattendue : {cid} {metric}")
        need(row["status"] == "PASS", f"verdict HHT non PASS : {cid} {metric}")
        if metric == "refusal":
            need(cases[cid].get("expected_error"), f"refus non attendu : {cid}")
            hht_refusal(cases[cid], row["engine"])
            values[cid][metric] = row["engine"]
            continue
        rule = cases[cid].get("references", {}).get(metric)
        need(rule and float(row["reference"]) == rule["value"], f"référence HHT : {cid} {metric}")
        value = float(row["engine"])
        need(within(value, rule["value"], rule), f"valeur HHT hors tolérance : {cid} {metric}")
        allowed = rule["atol"] + rule["rtol"] * max(abs(value), abs(rule["value"]))
        shares.append(abs(value - rule["value"]) / allowed)
        values[cid][metric] = value
    for cid, case in cases.items():
        want = {"refusal"} if case.get("expected_error") else set(case["references"])
        need(set(values[cid]) == want, f"grandeurs HHT manquantes ou en trop : {cid}")

    _, oracle = hht_table(evidence["oracle.tsv"],
                          ["case", "input_sha256", "runner_exit", "status", "reason"])
    need([(r["case"], r["input_sha256"], r["runner_exit"], r["status"]) for r in oracle]
         == [(i, c["sha256"], "77", "blocked") for i, c in cases.items()], "oracle HHT non bloqué")
    need(values["hht_eq_alpha0"] == values["hht_eq_newmark"] == values["hht_eq_default"],
         "α = 0, Newmark moyen et défaut diffèrent")
    return cases, values, max(shares)


HHT_RUN_COLUMNS = ["case", "input_sha256", "oracle_exit", "oracle_status", "execute", "internal",
                   "oracle", "compared", "failed", "worst_share_of_tolerance", "refusal"]


def hht_coupled(files):
    cases = hht_cases(files, HHT_COUPLED, 31, 4)
    head, rows = hht_table(files[f"{HHT_COUPLED}/evidence/run2.tsv"], HHT_RUN_COLUMNS)
    need(head["commit"] == [HHT_COMMITS["coupled"], "dirty", "False"]
         and head["engine_sha256"] == [HHT_BINARY_SHA] and head["status"] == ["BLOCKED"]
         and head["manifest_sha256"] == [sha(files[f"{HHT_COUPLED}/manifest.json"])],
         "provenance HHT couplée")
    need([r["case"] for r in rows] == list(cases), "cas HHT couplés manquants ou en trop")
    shares = {}
    for row in rows:
        cid, case = row["case"], cases[row["case"]]
        need((row["input_sha256"], row["oracle_exit"], row["oracle_status"], row["oracle"])
             == (case["sha256"], "77", "blocked", "BLOCKED"), f"oracle HHT non bloqué : {cid}")
        need((row["execute"], row["internal"], row["failed"]) == ("PASS", "PASS", "0"),
             f"verdict HHT couplé : {cid}")
        if case.get("expected_error"):
            hht_refusal(case, row["refusal"])
            continue
        shares[cid] = float(row["worst_share_of_tolerance"])
        need(int(row["compared"]) == len(case["references"]) and 0 <= shares[cid] <= 1,
             f"comparaisons HHT couplées : {cid}")

    first, old = hht_table(files[f"{HHT_COUPLED}/evidence/run1-metric-names.tsv"],
                           HHT_RUN_COLUMNS)
    lost = [r["case"] for r in old if r["internal"] == "FAIL"]
    need(first["commit"] == [HHT_COMMITS["coupled_first"], "dirty", "False"]
         and first["status"] == ["FAIL"] and [r["case"] for r in old] == list(cases)
         and lost == [i for i, c in cases.items() if not c.get("expected_error")],
         "première exécution HHT couplée inattendue")
    return cases, shares, len(lost)


def hht_parameters(case):
    return {k: v["value"] for k, v in case["parameters"].items()}


def hht_orders(errors):
    need(all(all(row) for row in errors), "erreur HHT nulle")
    return [[math.log2(a / b) for a, b in zip(coarse, fine)]
            for coarse, fine in zip(errors, errors[1:])]


def hht_convergence(scalar_cf, coupled_cf, scalar, engine, coupled):
    """Errors against the continuous solution, on the grids the engine ran."""
    out = []
    for tag, alpha in (("a000", 0.0), ("a010", -0.1)):
        errors = []
        for count in (32, 64, 128, 256):
            cid = f"hht_ref_{tag}_n{count:03d}"
            p = hht_parameters(scalar[cid])
            need((p["ALPHA"], p["STEPS"], count * p["DT"]) == (alpha, [count], 0.5),
                 f"grille HHT scalaire : {cid}")
            now = scalar_cf.exact(p, 0.5)
            then = scalar_cf.exact(p, 0.5 + alpha * p["DT"])
            u, v, a = (engine[cid][f"{x}_{count}"] for x in "uva")
            errors.append([abs(u - now[0]), abs(v - now[1]), abs(a - now[2]), abs(a - then[2])])
        out.append({"unknowns": 1, "alpha": alpha, "grid": "uni", "steps": [32, 64, 128, 256],
                    "errors": errors, "orders": hht_orders(errors)})
    for tag, alpha in (("a000", 0.0), ("a033", -1 / 3)):
        for kind in ("uni", "alt"):
            errors = []
            for pairs in (32, 64, 128, 256):
                cid = f"hc_ref_{kind}_{tag}_p{pairs:03d}"
                p = hht_parameters(coupled[cid])
                times, last = p["CALC"], 2 * pairs
                need(p["ALPHA"] == alpha and len(times) == last + 1 and times[-1] == 0.75,
                     f"grille HHT couplée : {cid}")
                t = coupled_cf.D(times[-1])
                h = t - coupled_cf.D(times[-2])
                now = coupled_cf.exact(p, t)
                then = coupled_cf.exact(p, t + coupled_cf.D(alpha) * h)
                ref = coupled[cid]["references"]
                found = [[coupled_cf.D(ref[f"{x}{node}_{last}"]["value"]) for node in "bcd"]
                         for x in "uva"]
                r = coupled_cf.D(ref[f"r_{last}"]["value"])
                gap = lambda mine, true: float(max(abs(x - y) for x, y in zip(mine, true[1:])))
                errors.append([gap(found[0], now[0]), gap(found[1], now[1]), gap(found[2], now[2]),
                               gap(found[2], then[2]), float(abs(r - now[3])),
                               float(abs(r - then[3]))])
            out.append({"unknowns": 3, "alpha": alpha, "grid": kind,
                        "steps": [64, 128, 256, 512], "errors": errors,
                        "orders": hht_orders(errors)})
    return out


def hht_note_orders(note):
    """The finer orders, from the schema references alone, as the pinned note states them."""
    lines = note.splitlines()
    start = next((i for i, x in enumerate(lines) if x.startswith("| Grille | `α` |")), None)
    need(start is not None and "4096 et 8192 paires" in " ".join(note.split()),
         "tableau d'ordres de la note HHT absent")
    rows = []
    for line in lines[start + 2:]:
        if not line.startswith("|"):
            break
        rows.append([c.strip().replace("*", "").replace("`", "") for c in line.strip("|").split("|")])
    need(len(rows) == 3 and all(len(r) == 5 for r in rows), "tableau d'ordres de la note HHT")
    return rows


def hht_light(scalar_cf, cases, engine):
    """A very light mass: engine values at m = 2^-40, then the schema and the continuum."""
    out = {"engine": [], "steps": []}
    for tag, alpha in (("a000", 0.0), ("a010", -0.1), ("a033", -1 / 3)):
        cid = f"hht_light_{tag}"
        p = hht_parameters(cases[cid])
        need((p["m"], p["DT"], p["c"], p["k"], p["ALPHA"], p["u0"], p["v0"], p["LOAD"])
             == (LIGHT, 0.25, 8.0, 400.0, alpha, 0.0, 0.0, "step"), f"masse légère : {cid}")
        out["engine"].append({"alpha": alpha, "m": p["m"],
                              **{x: engine[cid][f"{x}_1"] for x in "uva"}})
    free = hht_parameters(cases["hht_light_free_a010"])
    need((free["c"], free["m"], free["DT"], free["ALPHA"]) == (0.0, LIGHT, 0.25, -0.1),
         "masse légère sans amortissement")
    out["free"] = engine["hht_light_free_a010"]["u_1"]

    p = hht_parameters(cases["hht_light_a010"])
    k, c, load = p["k"], p["c"], 400.0
    for h in (0.25, 0.025, 0.0025, 2.5e-5):
        u = float(scalar_cf.history(dict(p, DT=h, STEPS=[1]))[1][0])
        out["steps"].append({"h": h, "scheme": u, "continuous": load / k * -math.expm1(-k * h / c)})
    need(math.isclose(out["steps"][0]["scheme"], out["engine"][1]["u"], rel_tol=1e-9),
         "schéma et moteur divergent à m = 2^-40")
    h = 0.25
    out["trapezoidal"] = (load - k * h / 2 * load / c) / (c + k * h / 2)
    out["continuous_v"] = load / c * math.exp(-k * h / c)
    return out


def hht_saved(scalar_cases, coupled_cf, cases, shares):
    """What one output instant off the grid does at node D and reaction at node A, t = 0.5."""
    base = {a: hht_parameters(cases[n]) for a, n in ((0.0, "hc_eq_alpha0"), (-0.1, "hc_forced_a010"))}
    same = ("CALC", "SAVE", "LOADS", "CM", "CK", "DASH", "U0", "V0")
    need(all(base[0.0][k] == base[-0.1][k] for k in same) and base[0.0]["SAVE"] is None
         and [base[a]["ALPHA"] for a in base] == [0.0, -0.1], "grilles de sortie HHT différentes")

    def at_half(p, extra):
        q = dict(p, CALC=sorted(p["CALC"] + extra))
        u, _, a, r = coupled_cf.history(q)[coupled_cf.instants(q)[0].index(0.5)]
        return float(u[3]), float(a[3]), float(r)

    out = []
    for label, instant in (("22/64 + 2⁻²⁴ s (60 ns après un instant calculé)", 22 / 64 + 2.0**-24),
                           ("6/64 s (au milieu d'un pas)", 6 / 64)):
        for alpha, p in base.items():
            before, after = at_half(p, []), at_half(p, [instant])
            out.append({"label": label, "instant": instant, "alpha": alpha, "base": before,
                        "gap": [y - x for x, y in zip(before, after)]})
    sliver = cases["hc_save_sliver"]
    p = hht_parameters(sliver)
    need(p["ALPHA"] == -0.1 and p["SAVE"] == [22 / 64 + 2.0**-24, 0.5], "cas à pas de 60 ns")
    merged = hht_parameters(cases["hc_save_merged"])
    need(merged["ALPHA"] == -0.1 and merged["SAVE"] == [22 / 64 + 2.0**-36],
         "cas à 2^-36 s d'un instant calculé")
    counts = {"merged": len(coupled_cf.instants(merged)[0]),
              "sliver": len(coupled_cf.instants(p)[0])}
    need(counts == {"merged": 21, "sliver": 22}, "instants retenus inattendus")
    need(math.isclose(sliver["references"]["ad_2"]["value"], out[1]["base"][1] + out[1]["gap"][1],
                      rel_tol=1e-9), "l'écart à 60 ns ne correspond pas au cas rejoué")
    return {"rows": out, "counts": counts, "share": shares["hc_save_sliver"],
            "others": max(v for k, v in shares.items() if k != "hc_save_sliver")}


def analyze_hht(files):
    """Recheck the archived verdicts and compute the figures. No engine is run."""
    scalar_cf = pinned_module(files, f"{HHT_SCALAR}/closed_forms.py")
    coupled_cf = pinned_module(files, f"{HHT_COUPLED}/closed_forms.py")
    scalar, engine, worst = hht_scalar(files)
    coupled, shares, lost = hht_coupled(files)
    notes = [files[n].decode() for n in (HHT_NOTE, HHT_COUPLED_NOTE)]
    need(all("Aucune comparaison avec Cast3M" in n for n in notes)
         and "c6445bd" in notes[0] and "af6a081" in notes[1], "notes HHT incohérentes")
    refined = max(v for k, v in shares.items() if k.startswith("hc_ref_"))
    return {"scalar": len(scalar), "scalar_refused": 7, "coupled": len(coupled),
            "coupled_refused": 4, "scalar_worst": worst, "coupled_worst": max(shares.values()),
            "refined_worst": refined, "lost": lost,
            "convergence": hht_convergence(scalar_cf, coupled_cf, scalar, engine, coupled),
            "note_orders": hht_note_orders(notes[1]),
            "light": hht_light(scalar_cf, scalar, engine),
            "saved": hht_saved(scalar, coupled_cf, coupled, shares)}


def hht_inventory(inputs):
    """The inventory with the HHT proof, against the phase-change snapshot."""
    raw = inputs[INVENTORY_HHT]
    need(sha(raw) == INVENTORY_HHT_SHA, "inventaire altéré : HHT")
    before = {i["id"]: i for i in json.loads(inputs[INVENTORY_PHASE])["items"]}
    after = {i["id"]: i for i in json.loads(raw)["items"]}
    need(set(before) == set(after), "l'inventaire a changé de dénominateur")
    changed = [k for k in after if after[k] != before[k]]
    need(changed == ["dynamics.HHT"] and before[changed[0]]["status"] == "implemented_unverified"
         and after[changed[0]]["status"] == "verified_analytical",
         "autre changement d'inventaire que dynamics.HHT")
    return {"total": len(after),
            "analytical": sum(i["status"] == "verified_analytical" for i in after.values()),
            "oracle": sum(i["status"] == "verified_oracle" for i in after.values())}


# Unified replay on b825eee ---------------------------------------------------

def analyze_final(files):
    """The unified replay: every total recounted from the per-case tables and the logs."""
    names = {n.split("/")[1][:-4] for n in files if n.startswith("corpora/")}
    need(names == set(FINAL_CORPORA), "rejeu unifié : corpus manquants ou en trop")
    summary = strict_load(files["summary.json"])
    replay = summary["replay"]
    need(summary["revision"] == FINAL_COMMIT and summary["binary"]["sha256"] == FINAL_BINARY_SHA
         and summary["med_binary_sha256"] == FINAL_MED_SHA, "rejeu unifié : version inattendue")
    need([c["corpus"] for c in replay["corpora"]] == list(FINAL_CORPORA),
         "rejeu unifié : corpus de summary.json inattendus")

    note = files["PROVENANCE.md"].decode()
    rows, inputs = [], collections.defaultdict(list)
    for corpus in replay["corpora"]:
        name = corpus["corpus"]
        cases = tsv(files[f"corpora/{name}.tsv"])
        need(len({c["case"] for c in cases}) == len(cases), f"rejeu unifié : cas répété, {name}")
        for c in cases:
            need((c["engine"], c["oracle_exit"], c["oracle"]) == ("PASS", "77", "BLOCKED")
                 and c["values"] == c["values_pass"],
                 f"rejeu unifié : cas non conforme, {name}/{c['case']}")
            inputs[c["input_sha256"]].append(f"{name}/{c['case']}")
        values = sum(int(c["values"]) for c in cases)
        counted = {"cases": len(cases), "engine_pass": len(cases), "engine_fail": 0,
                   "oracle_blocked_77": len(cases), "values_checked": values, "values_pass": values}
        need({k: corpus[k] for k in counted} == counted
             and corpus["binary_sha256"] == (FINAL_MED_SHA if name == "med" else FINAL_BINARY_SHA),
             f"rejeu unifié : summary.json contredit corpora/{name}.tsv")
        need(f"| {name} | {len(cases)} | {len(cases)} | 0 | {len(cases)} | {values} | "
             f"{corpus['runner_exit']} |" in note, f"rejeu unifié : PROVENANCE.md contredit {name}")
        rows.append({"corpus": name, "cases": len(cases), "values": values,
                     "without": sum(c["values"] == "0" for c in cases)})
    shared = {k: v for k, v in inputs.items() if len(v) > 1}
    totals = {**{k: sum(c[k] for c in replay["corpora"]) for k in FINAL_TOTALS
                 if k != "distinct_input_sha256"}, "distinct_input_sha256": len(inputs)}
    need(totals == replay["totals"] == FINAL_TOTALS, "rejeu unifié : totaux inattendus")
    need(shared == replay["identical_inputs_across_cases"]
         and sorted(shared.values()) == [[f"v1/{c}", f"analytical-variants/{c}_n10"]
                                         for c in ("bar_axial", "beam_cantilever", "thermal_1d")],
         "rejeu unifié : entrées identiques inattendues")
    need(summary["oracle"] == {"status": "BLOCKED", "exit": 77, "cast3m_comparisons": 0,
                               "parity_claimed": False, "replay_cases_blocked": totals["cases"],
                               "benchmark_samples_blocked": 96}, "rejeu unifié : état de l'oracle")

    exits = {r["gate"]: int(r["exit"]) for r in tsv(files["gates/exits.tsv"])}
    need(exits == summary["gates"] and exits and not any(exits.values()),
         "rejeu unifié : contrôle en échec")
    log = lambda n: files[f"gates/{n}.log"].decode()
    tests = {}
    for key, name in (("cargo_test_workspace", "test"), ("interop_med_debug", "med-test-debug"),
                      ("interop_med_release", "med-test-release")):
        found = re.findall(r"^test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored",
                           log(name), re.M)
        need(found and all((r[0], r[2], r[3]) == ("ok", "0", "0") for r in found),
             f"rejeu unifié : journal de tests, {name}")
        tests[key] = sum(int(r[1]) for r in found)
        need(summary["tests"][key] == {"passed": tests[key], "failed": 0, "ignored": 0},
             f"rejeu unifié : décompte de tests, {name}")
    for name in ("report", "harness", "benchmarks"):
        found = re.search(r"^Ran (\d+) tests in .*\n\nOK$", log(f"{name}-unittest"), re.M)
        need(found, f"rejeu unifié : journal de tests, {name}")
        tests[f"python_{name}"] = int(found[1])
        need(summary["tests"][f"python_{name}"] == int(found[1]),
             f"rejeu unifié : décompte de tests, {name}")
    need(tests == FINAL_TESTS, "rejeu unifié : décompte de tests inattendu")
    need(files["gates/environment.txt"].decode().splitlines()[0] == FINAL_COMMIT
         and not files["gates/git-status-after.txt"]
         and all(files[f"gates/{n}.sha256"].decode().split()[0] == FINAL_BINARY_SHA
                 for n in ("gibiane", "gibiane-after")), "rejeu unifié : arbre ou binaire modifié")
    return {"rows": rows, "totals": totals, "tests": tests, "gates": len(exits),
            "toolchain": summary["toolchain"], "benchmarks": summary["benchmarks"]}


def analyze_final_bench(files, inputs, recorded):
    """Both protocol 1.2 campaigns of b825eee, recomputed and set against summary.json."""
    data, results, elements, loads = {}, [], {}, []
    for name, (count, manifest, values) in FINAL_CAMPAIGNS.items():
        fields = files[f"{name}/champs.json"] if values else None
        one = check_campaign(files[f"{name}/campaign.json"], files[f"{name}/journaux.tar.xz"],
                             files[f"{name}/RAPPORT.md"], fields, inputs[manifest], FINAL_COMMIT,
                             FINAL_BINARY_SHA, count, values)
        told = recorded[name]
        need((told["cases"], told["samples"], told["warmup_samples"], told["ratios_published"],
              told["rust"], told["oracle"], told["cast3m"])
             == (count, one["rows"], one["warmups"], 0, {"OK": one["rows"]},
                 {"BLOQUE": one["rows"]}, {"BLOQUE": one["rows"]}),
             f"campagne finale {name} : summary.json contredit")
        data[name] = one
        results += one["results"]
        elements.update(one["elements"])
        loads += one["loads"]
    before = files["v1/conditions-before.txt"].decode()
    averages = [float(x) for x in re.search(r"load average: (.*)", before)[1].split(", ")]
    memory = {k: [int(x) for x in v.split()]
              for k, v in re.findall(r"^(Mem|Swap):(.*)$", before, re.M)}
    return {"campaigns": data, "results": results, "elements": elements,
            "loads": (min(loads), max(loads)), "averages": averages,
            "available": memory["Mem"][-1] / 1024, "swap": memory["Swap"][1] / 1024,
            **{k: sum(d[k] for d in data.values()) for k in ("rows", "warmups", "checked", "ratios")}}


def status_counts(items):
    count = collections.Counter(i["status"] for i in items)
    need(set(count) <= set(STATUSES), f"statut d'inventaire non affiché : {set(count)}")
    return tuple(count[s] for s in STATUSES)


def final_inventory(inputs):
    """The inventory audited at a5bf377, against the baseline IDs and the older snapshots."""
    raw = inputs[INVENTORY_FINAL]
    need(sha(raw) == INVENTORY_FINAL_SHA, "inventaire altéré : final")
    inventory = strict_load(raw)
    items = inventory["items"]
    ids = [i["id"] for i in items]
    need(len(set(ids)) == len(ids) == 207
         and sha("".join(f"{x}\n" for x in sorted(ids)).encode()) == BASELINE_IDS_SHA,
         "inventaire final : identifiants différents de la référence")
    need(status_counts(items) == FINAL_COVERAGE, "inventaire final : statuts inattendus")
    for status, told in (("not_implemented", FINAL_MISSING), ("implemented_unverified", FINAL_GAPS)):
        need({i["id"] for i in items if i["status"] == status} == set(told),
             f"inventaire final : éléments {status} inattendus")
    history = [(commit, counts, False) for commit, counts in COVERAGE_FROM_GIT]
    for commit, name in ((INVENTORY_COMMIT[:7], INVENTORY), (W5_COMMIT[:7], INVENTORY_NOW),
                         ("78d9e02", INVENTORY_PHASE), ("0e66b93", INVENTORY_HHT),
                         ("a5bf377", INVENTORY_FINAL)):
        older = json.loads(inputs[name])["items"]
        need({i["id"] for i in older} == set(ids), f"identifiants d'inventaire différents : {name}")
        history.append((commit, status_counts(older), True))
    return {"total": len(ids), "coverage": coverage_of(inventory), "history": history}


# Rendering -----------------------------------------------------------------

def esc(value):
    return html.escape(str(value), quote=True)


def num(value, digits=3):
    """French decimal comma, significant digits."""
    return "0" if value == 0 else f"{value:.{digits}g}".replace(".", ",")


def fixed(value, digits):
    return f"{value:.{digits}f}".replace(".", ",")


def table(head, rows, numeric=()):
    def cell(tag, i, value):
        cls = ' class="n"' if i in numeric else ""
        return f"<{tag}{cls}>{value}</{tag}>"
    body = "".join("<tr>" + "".join(cell("td", i, v) for i, v in enumerate(r)) + "</tr>\n"
                   for r in rows)
    top = "".join(cell("th", i, v) for i, v in enumerate(head))
    return (f'<div class="scroll"><table><thead><tr>{top}</tr></thead>\n'
            f"<tbody>\n{body}</tbody></table></div>")


def badge(status):
    icon = {"PASS": "✓", "FAIL": "✗", "BLOCKED": "⏸"}[status]
    return f'<span class="b {status.lower()}">{icon} {status}</span>'


def svg(width, height, label, body):
    return (f'<div class="scroll"><svg viewBox="0 0 {width} {height}" width="{width}" '
            f'role="img" aria-label="{esc(label)}">{"".join(body)}</svg></div>')


def text(x, y, value, anchor="start", cls=""):
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" class="{cls}">{esc(value)}</text>'


def figure(caption, graphic):
    return f"<figure>{graphic}<figcaption>{caption}</figcaption></figure>"


def stacked_bars(rows, label, left=230, width=860):
    """rows: (name, [(css class, count, meaning)]), all on the scale of the longest."""
    total = max(sum(n for _, n, _ in parts) for _, parts in rows)
    scale = (width - left - 60) / total
    body = []
    for i, (name, parts) in enumerate(rows):
        y, x = 8 + i * 28, left
        body.append(text(left - 8, y + 14, name, "end"))
        for cls, count, meaning in parts:
            if not count:
                continue
            w = count * scale
            body.append(f'<rect x="{x:.1f}" y="{y}" width="{max(w - 2, 1):.1f}" height="18" '
                        f'class="{cls}"><title>{esc(name)} : {count} {esc(meaning)}</title></rect>')
            if w >= 24:
                body.append(text(x + w / 2 - 1, y + 14, count, "middle", "on-" + cls))
            x += w
        body.append(text(x + 6, y + 14, sum(n for _, n, _ in parts), cls="muted"))
    return svg(width, 16 + len(rows) * 28, label, body)


def dot_plot(rows, label, ticks, scale_of, tick_label, left=250, width=860):
    """rows: (name, low, mid, high, tooltip); scale_of maps a value to 0..1."""
    span = width - left - 30
    height = 30 + len(rows) * 18
    pos = lambda v: left + span * scale_of(v)
    body = []
    for t in ticks:
        x = pos(t)
        body.append(f'<line x1="{x:.1f}" y1="4" x2="{x:.1f}" y2="{height - 22}" class="grid"/>')
        body.append(text(x, height - 6, tick_label(t), "middle", "muted"))
    for i, (name, low, mid, high, tip) in enumerate(rows):
        y = 14 + i * 18
        body.append(text(left - 10, y + 4, name, "end"))
        body.append(f'<g><title>{esc(tip)}</title>'
                    f'<line x1="{pos(low):.1f}" y1="{y}" x2="{pos(high):.1f}" y2="{y}" class="whisker"/>'
                    f'<circle cx="{pos(mid):.1f}" cy="{y}" r="4.5" class="dot"/></g>')
    return svg(width, height, label, body)


def measure_figure(cases, key, unit, title, digits):
    top = max(c[key]["max"] for c in cases) if key == "time" else \
        max(c[key]["max"] for c in cases) / 1024
    step = 5 if top > 10 else 1
    top = step * math.ceil(top / step)
    div = 1024 if key == "rss" else 1
    rows = []
    for c in cases:
        lo, med, hi = (c[key][k] / div for k in ("min", "med", "max"))
        rows.append((f"{c['suite']}/{c['id']}", lo, med, hi,
                     f"{c['id']} : médiane {fixed(med, digits)} {unit}, "
                     f"min {fixed(lo, digits)}, max {fixed(hi, digits)}"))
    return dot_plot(rows, title, range(0, top + 1, step), lambda v: v / top,
                    lambda t: f"{t} {unit}")


def ratio_figure(witnesses):
    """Measured variant/base ratio (dot) against the closed form (vertical mark)."""
    left, width, low, high = 250, 860, -1.5, 3.5
    height = 30 + len(witnesses) * 22
    pos = lambda v: left + (width - left - 90) * (v - low) / (high - low)
    body = []
    for t in (-1, 0, 1, 2, 3):
        body.append(f'<line x1="{pos(t):.1f}" y1="4" x2="{pos(t):.1f}" y2="{height - 22}" class="grid"/>')
        body.append(text(pos(t), height - 6, f"×{t}", "middle", "muted"))
    for i, w in enumerate(witnesses):
        y = 16 + i * 22
        x, e = pos(w["measured"]), pos(w["expected"])
        body.append(text(left - 10, y + 4, f"{w['case']} ({w['parameter']})", "end"))
        body.append(f'<g><title>{esc(w["case"])} : {esc(w["meaning"])} ×{num(w["measured"], 6)}, '
                    f'formule ×{num(w["expected"], 6)}</title>'
                    f'<line x1="{pos(1):.1f}" y1="{y}" x2="{x:.1f}" y2="{y}" class="whisker"/>'
                    f'<circle cx="{x:.1f}" cy="{y}" r="4.5" class="dot"/>'
                    f'<line x1="{e:.1f}" y1="{y - 9}" x2="{e:.1f}" y2="{y + 9}" class="expected"/></g>')
        body.append(text(width - 80, y + 4, "×" + num(round(w["measured"], 9) + 0), cls="muted"))
    return svg(width, height, "Rapport variante sur base par sensibilité", body)


def render_w4(w4):
    cases, values, witnesses = w4["cases"], w4["values"], w4["witnesses"]
    raw = f"{W4_LINK}/rerun"
    run_dir = "harness/" + w4["run_name"]
    out = []
    add = out.append
    nonzero = max(v["diff"] / abs(v["ref"]) for v in values if v["ref"])
    zero = max(v["diff"] / v["atol"] for v in values if not v["ref"])
    worst = max(values, key=lambda v: v["ratio"])

    add('<h2 id="w4">Campagne W4 : champs, réactions et sensibilités</h2>')
    add(f"<p>Campagne distincte de W3, sur une autre version du moteur (commit "
        f"<code>{W4_COMMITS['rerun/'][:7]}</code>, binaire <code>{W4_BINARY_SHA[:12]}…</code>). "
        "Ses nombres ne sont pas ajoutés à ceux de W3.</p>")
    add(table(["Élément", "Nombre", "Sens"], [
        ["Cas", len(cases), "trois familles de cinq : barre, poutre, conduction"],
        ["Valeurs comparées à une formule", len(values),
         "à ne pas confondre avec les 210 exécutions de W3"],
        ["Sensibilités", len(witnesses), "variantes à un seul paramètre changé"],
        ["Exécutions moteur retenues", len(cases), "une par cas, exécution approuvée"],
        ["Exécution de contrôle", f"{len(cases)}, non ajoutées",
         f"première exécution (<code>{W4_COMMITS[''][:7]}</code>), même binaire, valeurs identiques"],
    ], (1,)))
    add(f"<p class='alert'>Les deux <code>summary.json</code> indiquent <code>dirty: true</code> : "
        "l'arbre de travail n'était pas propre. "
        f"<a href='corpus/wave4-fields/RESULTS.md'>RESULTS.md</a> l'attribue aux preuves en cours "
        "d'écriture ; les fichiers archivés ne permettent pas de le vérifier. Les points intérieurs "
        "(L/4, L/2, 3L/4) sont des nœuds : l'interpolation dans un élément n'est pas testée. "
        f"La comparaison à Cast3M est {badge('BLOCKED')} : lanceur en code 77 sur les "
        f"{len(cases)} entrées et aucune valeur d'oracle.</p>")
    add("<p>Cas linéaires, uniformes et exacts aux nœuds : seule l'erreur d'arrondi est attendue. "
        f"Plus grand écart relatif sur une référence non nulle : {num(nonzero)}. Plus grand écart "
        f"sur une référence nulle : {num(100 * zero)} % de son <code>atol</code>. Plus grand rapport "
        f"écart/tolérance : {num(worst['ratio'])} (<code>{worst['case']}</code>, "
        f"<code>{worst['name']}</code>).</p>")

    floor = 1e-12
    scale = lambda v: (math.log10(max(v, floor)) + 12) / 12
    rows = []
    for c in cases:
        ratios = [v["ratio"] for v in values if v["case"] == c["id"]]
        lo, hi = min(ratios), max(ratios)
        rows.append((c["id"], lo, hi, hi,
                     f"{c['id']} : écart/tolérance de {num(lo)} à {num(hi)}"))
    add(figure("Figure 5. W4, écart rapporté à la tolérance, échelle logarithmique. Point : pire "
               "valeur du cas. Les valeurs sous 10⁻¹², zéro compris, sont au bord gauche.",
               dot_plot(rows, "W4 : écart sur tolérance par cas",
                        [10.0 ** e for e in range(-12, 1, 2)], scale,
                        lambda t: "1" if t == 1 else f"1e{round(math.log10(t))}")))
    add(figure("Figure 6. W4, sensibilité : grandeur de la variante divisée par celle de la base "
               "(déplacement u_tip, flèche w_tip ou flux qx_min). Point : moteur. Trait vertical : "
               "formule. ×1 signifierait un paramètre sans effet.", ratio_figure(witnesses)))
    add(table(["Variante", "Paramètre", "Base → variante", "Grandeur", "Base", "Variante",
               "Rapport moteur", "Rapport formule", "Valeurs qui changent", "Inchangées"],
              [[f"<a href='{raw}/{run_dir}/{w['case']}/{w['case']}.dgibi'><code>{w['case']}</code></a>",
                f"<code>{w['parameter']}</code>",
                f"{num(w['was'], 6)} → {num(w['from']['value'], 6)} {esc(w['from']['unit'])}",
                f"<code>{w['probe']}</code>", num(w["base"], 6), num(w["value"], 6),
                num(w["measured"], 6), num(w["expected"], 6), len(w["moved"]), len(w["still"])]
               for w in witnesses], (4, 5, 6, 7, 8, 9)))
    add(f"<details><summary>Les {len(values)} valeurs W4</summary>")
    add(table(["Cas", "Grandeur", "Unité", "Moteur", "Référence", "Écart absolu", "atol", "rtol",
               "Écart / tolérance"],
              [[f"<code>{v['case']}</code>", f"<code>{v['name']}</code>", esc(v["unit"]),
                num(v["engine"], 12), num(v["ref"], 12), num(v["diff"]), num(v["atol"]),
                num(v["rtol"]), num(v["ratio"])] for v in values], range(3, 9)))
    add("</details>")
    add(f"<p>Preuves de l'exécution approuvée : <a href='{raw}/run.log'>run.log</a>, "
        f"<a href='{raw}/oracle-first.tsv'>oracle-first.tsv</a>, "
        f"<a href='{raw}/harness.log'>harness.log</a>, "
        f"<a href='{raw}/{run_dir}/summary.json'>summary.json</a>, "
        f"<a href='{raw}/fields-engine.log'>fields-engine.log</a>, "
        f"<a href='{raw}/fields-oracle.log'>fields-oracle.log</a>, "
        f"<a href='{raw}/inputs-before.sha256'>inputs-before.sha256</a>. Références : "
        "<a href='report/evidence/inputs/wave4-manifest.json'>manifeste W4</a>. Contrôle : "
        f"<a href='{W4_LINK}/fields-engine.log'>fields-engine.log</a>. Durées et mémoire W4, "
        "mesurées une seule fois par cas, ne sont pas présentées.</p>")
    return out


def nodes_figure(w5):
    """Node count per input: engine (dot) against the derivation (vertical mark)."""
    left, width, top = 250, 860, 140
    height = 30 + len(w5["cases"]) * 22
    pos = lambda v: left + (width - left - 190) * v / top
    body = []
    for t in range(0, top + 1, 20):
        body.append(f'<line x1="{pos(t):.1f}" y1="4" x2="{pos(t):.1f}" y2="{height - 22}" class="grid"/>')
        body.append(text(pos(t), height - 6, t, "middle", "muted"))
    for i, case in enumerate(w5["cases"]):
        y, cid = 16 + i * 22, case["id"]
        body.append(text(left - 10, y + 4, cid, "end"))
        found = {W5_MEANING[v["label"], v["index"]]: v for v in w5["values"] if v["case"] == cid}
        if not found:
            body.append(text(pos(0) + 8, y + 4, "refus attendu, aucun décompte", cls="muted"))
            continue
        nodes = found["nœuds"]
        other = next(k for k in ("faces de l'enveloppe", "éléments", None)
                     if k is None or k in found)
        note = f"{num(nodes['engine'])} nœuds" + (
            f", {num(found[other]['engine'])} {other.split()[0]}" if other else "")
        body.append(f'<g><title>{esc(cid)} : moteur {num(nodes["engine"])}, dérivation '
                    f'{num(nodes["ref"])}</title>'
                    f'<circle cx="{pos(nodes["engine"]):.1f}" cy="{y}" r="4.5" class="dot"/>'
                    f'<line x1="{pos(nodes["ref"]):.1f}" y1="{y - 9}" x2="{pos(nodes["ref"]):.1f}" '
                    f'y2="{y + 9}" class="expected"/></g>')
        body.append(text(width - 175, y + 4, note, cls="muted"))
    return svg(width, height, "W5 : nombre de nœuds par entrée", body)


def render_w5(w5):
    cases, values, versions = w5["cases"], w5["values"], w5["versions"]
    refused = [c for c in cases if c.get("expected_error")]
    out = []
    add = out.append

    add('<h2 id="w5">Campagne W5 : solides quadratiques et interfaces d\'ordres mixtes</h2>')
    add(f"<p>{len(cases)} entrées, rejouées au commit intégré <code>{W5_COMMIT[:7]}</code> "
        f"(binaire <code>{W5_BINARY_SHA[:12]}…</code>), depuis un clone propre. Lanceur Cast3M "
        f"appelé avant le moteur sur les mêmes octets : code 77, {badge('BLOCKED')} sur "
        f"{len(cases)}. Moteur : {len(cases) - len(refused)} entrées conformes et "
        f"{len(refused)} refus attendu. Aucune compatibilité n'est revendiquée. Ses nombres ne "
        "sont pas ajoutés à ceux de W3 ni de W4.</p>")
    add(table(["Entrée", "Géométrie", "Choix Rust", "Moteur", "Cast3M"],
              [[f"<a href='{W5_LINK}/inputs/{c['path']}'><code>{c['id']}</code></a>",
                W5_GEOMETRY[c["id"]], W5_CHOICES.get(c["id"], "aucun déclaré"),
                badge("PASS") + (" (refus)" if c.get("expected_error") else ""),
                badge("BLOCKED")] for c in cases]))
    add(figure("Figure 7. W5, nombre de nœuds par entrée. Point : moteur. Trait vertical : "
               "dérivation géométrique écrite dans le manifeste.", nodes_figure(w5)))

    def row(v):
        allowed = v["atol"] + v["rtol"] * max(abs(v["engine"]), abs(v["ref"]))
        return [f"<code>{v['case']}</code>", W5_MEANING[v["label"], v["index"]],
                num(v["engine"], 7), num(v["ref"], 7), num(v["diff"]),
                num(v["diff"] / allowed if allowed else 0)]
    head = ["Entrée", "Grandeur", "Moteur", "Référence", "Écart absolu", "Écart / tolérance"]
    physical = [v for v in values if v["label"] in ("ERREUR", "FLUX", "SMXX", "TMAX", "QTOT")]
    add("<h3>Flux, champs et écarts</h3>")
    add(table(head, [row(v) for v in physical], range(2, 6)))
    add("<p>Les réels sont lus sur les six chiffres significatifs qu'imprime <code>MESS</code>.</p>")
    add(f"<details><summary>Les {len(values)} valeurs W5, décomptes compris</summary>")
    add(table(head, [row(v) for v in values], range(2, 6)))
    add("</details>")

    add("<h3>Refus et limites de lecture</h3>")
    add("<p><code>rival</code> est refusé à la ligne 8 :</p><pre>"
        + esc("\n".join(w5["diagnostic"])) + "</pre><ul>"
        "<li>Le refus est un choix de Gibiane. Cast3M pourrait accepter cette entrée, et aucun "
        "libellé Cast3M vérifié n'existe : une erreur de l'oracle serait « non validée », jamais "
        "un succès.</li>"
        "<li><code>curve</code> et <code>curve2</code> ne comptent que les nœuds et les faces. Ils "
        "ne montrent pas que le nœud milieu conservé est le nœud courbe.</li>"
        "<li>Les valeurs attendues ont été écrites après lecture de journaux d'exécutions Rust "
        "antérieures : ce n'est pas une prédiction en aveugle.</li></ul>")
    add("<p>La ligne <code>ERREUR …</code> imprimée par <code>"
        + "</code> et <code>".join(w5["simulated"]) + "</code> n'est plus prise pour une erreur "
        "Cast3M depuis <code>3ee7a50</code>. Vérifié en simulation seulement, le moteur jouant le "
        f"lanceur (<code>oracle_verified</code> faux) : "
        + ", ".join(f"<a href='{W5_LINK}/simulated-oracle/{c}.result.json'>{c}</a>"
                    for c in w5["simulated"]) + ".</p>")

    add("<h3>Rejeux des mêmes entrées</h3>")
    add(f"<p>{len(w5['runs'])} exécutions enregistrées des mêmes {len(cases)} entrées. Elles ne "
        f"s'additionnent pas : W5 compte {len(cases)} entrées, pas "
        f"{len(cases) * len(w5['runs'])}. Les preuves antérieures restent inchangées.</p>")
    add(table(["Preuve", "Moteur", "Harnais", "Résultat"],
              [[f"<a href='{link}'>{link.split('evidence/', 1)[1]}</a>",
                f"<code>{v['engine_base'][:7]}</code>", f"<code>{v['harness_commit'][:7]}</code>",
                f"moteur {len(cases)}/{len(cases)}, oracle {badge('BLOCKED')}"]
               for link, v in w5["runs"]]))
    add(f"<p>Reproduction du dernier rejeu : <a href='{W5_LINK}/provenance.json'>"
        f"provenance.json</a>. Références : <a href='report/evidence/inputs/wave5-manifest.json'>"
        "manifeste W5</a>.</p>")
    return out


def render_scaling(scaling):
    cases, values = scaling["cases"], scaling["values"]
    worst = max(values, key=lambda v: v["ratio"])
    nonzero = max((v for v in values if v["ref"]), key=lambda v: v["rel"])
    out = []
    add = out.append

    add('<h2 id="scaling">Campagne scaling-analytical : maillages plus grands</h2>')
    add(f"<p>Les trois cas du corpus v1, mêmes constantes, avec plus d'éléments. Campagne "
        f"distincte, entrées et tolérances figées au commit <code>{SCALING_COMMIT[:7]}</code> avant "
        f"l'exécution, binaire <code>{SCALING_BINARY_SHA[:12]}…</code>. {len(cases)} cas, "
        f"{len(values)} valeurs, une seule exécution par cas. Moteur : {len(cases)}/{len(cases)} "
        f"conformes aux formules. Cast3M : {badge('BLOCKED')} sur {len(cases)}, lanceur en code "
        "77, zéro valeur d'oracle. Ces nombres ne sont pas ajoutés à ceux de W3, W4 ou W5.</p>")
    add("<p class='alert'>Ce premier relevé indique <code>dirty: true</code>. Le "
        "<a href='corpus/scaling-analytical/README.md'>README du corpus</a> l'attribue au "
        "dossier de preuves encore non suivi ; les fichiers ne permettent pas de le vérifier. "
        "Un essai unique sur machine partagée ne permet aucune conclusion de performance : "
        "les durées et la mémoire relevées ne sont pas présentées.</p>")

    add("<h3>Données disponibles</h3>")
    add(f"<p>La preuve versionnée (<a href='{SCALING_LINK}/results.json'>results.json</a>, "
        f"<a href='{SCALING_LINK}/collect.log'>collect.log</a>, "
        f"<a href='{SCALING_LINK}/harness.log'>harness.log</a>, "
        f"<a href='{SCALING_LINK}/engine.sha256'>engine.sha256</a>) donne les statuts, les "
        "empreintes des entrées et les mesures de durée, <strong>aucune valeur calculée</strong>. "
        "Les valeurs de cette section viennent du "
        f"<a href='report/evidence/{SCALING_RAW}'>dossier brut de la même exécution</a>, resté non "
        "suivi par Git et archivé après coup. Le générateur vérifie que ses versions, son "
        "horodatage, son manifeste, ses entrées et ses mesures de durée sont ceux de la preuve "
        "versionnée, et que ses sorties texte donnent les mêmes valeurs que ses "
        "<code>result.json</code>. Limite : aucune empreinte des valeurs n'a été enregistrée au "
        "moment de l'exécution. L'empreinte épinglée les protège depuis l'archivage "
        "seulement.</p>")

    add("<h3>Par famille et par taille</h3>")
    add("<p>« Rapport » vaut écart absolu divisé par <code>atol + rtol·max(|a|,|b|)</code> ; "
        "1 atteindrait la limite. <code>NBEL</code> et <code>NBNO</code> sont imprimés par le "
        "script et comparés sans tolérance.</p>")
    rows = []
    for c in cases:
        w = max(c["values"], key=lambda v: v["ratio"])
        rel = max(v["rel"] for v in c["values"] if v["ref"])
        got = {v["name"]: v for v in c["values"]}
        rows.append([SCALING_FAMILIES[c["family"]][0],
                     f"<a href='corpus/scaling-analytical/{c['path']}'>{c['n']}</a>",
                     num(got["n_el"]["engine"], 6), num(got["n_no"]["engine"], 6), len(c["values"]),
                     num(c["b"]), num(c["rtol"]), num(rel), f"<code>{w['name']}</code>",
                     num(w["ratio"]), badge("PASS"), badge("BLOCKED")])
    add(table(["Famille", "N", "NBEL", "NBNO", "Valeurs", "b estimé", "rtol",
               "Pire écart relatif", "Grandeur au pire rapport", "Pire rapport", "Moteur",
               "Cast3M"], rows, (1, 2, 3, 4, 5, 6, 7, 9)))

    floor = 1e-12
    scale = lambda v: (math.log10(max(v, floor)) + 12) / 12
    rows = []
    for c in cases:
        ratios = [v["ratio"] for v in c["values"]]
        lo, hi = min(ratios), max(ratios)
        label = f"{SCALING_FAMILIES[c['family']][0]}, N={c['n']}"
        rows.append((label, lo, hi, hi, f"{label} : écart/tolérance de {num(lo)} à {num(hi)}"))
    add(figure("Figure 9. Montée en taille, écart rapporté à la tolérance par famille et par N, "
               "échelle logarithmique. Point : pire valeur du cas. Les valeurs sous 10⁻¹², zéro "
               "compris, sont au bord gauche.",
               dot_plot(rows, "Scaling : écart sur tolérance par famille et taille",
                        [10.0 ** e for e in range(-12, 1, 2)], scale,
                        lambda t: "1" if t == 1 else f"1e{round(math.log10(t))}")))
    add(f"<p>Pire rapport des {len(values)} valeurs : {num(worst['ratio'])} "
        f"(<code>{worst['case']}</code>, <code>{worst['name']}</code>). Pire écart relatif sur une "
        f"référence non nulle : {num(nonzero['rel'])} (<code>{nonzero['case']}</code>, "
        f"<code>{nonzero['name']}</code>). Un petit rapport dit que la valeur est loin de la "
        "limite, pas que la limite est stricte.</p>")

    add("<h3>Grandeur principale de chaque cas</h3>")
    rows = []
    for c in cases:
        v = next(v for v in c["values"] if v["name"] == SCALING_FAMILIES[c["family"]][1])
        rows.append([f"<code>{c['id']}</code>", f"<code>{v['name']}</code>", esc(v["unit"]),
                     num(v["ref"], 12), num(v["engine"], 12), num(v["diff"]), num(v["rel"]),
                     num(v["allowed"]), num(v["ratio"])])
    add(table(["Cas", "Grandeur", "Unité", "Référence", "Moteur", "Écart absolu",
               "Écart relatif", "Écart autorisé", "Rapport"], rows, range(3, 9)))

    add("<h3>Le poids de atol : <code>w_q1</code> de la poutre</h3>")
    add("<p><code>atol = max(atol v1, b·S)</code>, où <code>S</code> est la plus grande référence "
        "de la même unité dans le cas. La flèche au quart <code>w_q1</code> est environ douze fois "
        "plus petite que la flèche en bout, mais hérite de son <code>atol</code>. L'excès "
        "accepté est la plus grande surestimation qui passerait encore.</p>")
    rows = []
    for v in (v for v in values if v["family"] == "beam_cantilever" and v["name"] == "w_q1"):
        relative = v["rtol"] * abs(v["ref"])
        excess = (v["ref"] + v["atol"]) / (1 - v["rtol"]) - v["ref"]
        rows.append([f"<code>{v['case']}</code>", num(v["ref"], 8), num(v["atol"], 5),
                     num(relative, 4), num(excess, 5), f"{num(100 * excess / v['ref'])} %",
                     f"{num(100 * v['atol'] / excess)} %", num(v["diff"])])
    add(table(["Cas", "Référence (m)", "atol (m)", "rtol·|réf| (m)", "Excès accepté (m)",
               "Excès relatif", "Part de atol dans l'excès", "Écart observé (m)"],
              rows, range(1, 8)))
    add(f"<p>Au plus grand maillage, une valeur fausse d'environ {rows[-1][5]} passerait, bien "
        f"au-delà des {num(100 * max(c['rtol'] for c in cases if c['family'] == 'beam_cantilever'))} % suggérés par <code>rtol</code> seul. L'écart "
        "observé est beaucoup plus petit, mais la conformité de cette grandeur ne prouve pas "
        "mieux que cette borne.</p>")

    add("<h3>Limites du conditionnement</h3>")
    add("<ul><li><code>b = 2⁻⁵³·κ</code> est un ordre de grandeur de l'erreur d'arrondi "
        "attendue, pas une borne démontrée. κ vaut <code>16N²/π²</code> (barre, conduction) et "
        "<code>16(N/1,875)⁴</code> (poutre) ; il ignore les lignes de multiplicateurs et le "
        "mélange m / rad de la poutre.</li>"
        f"<li>La poutre console s'arrête à N=1024. <strong>N=4096 n'est pas testé</strong> : la "
        f"même règle y donnerait b ≈ {num(conditioning('beam', 4096), 2)}, qui accepterait des "
        "résultats faux. Barre et conduction, elles, vont jusqu'à 16384.</li>"
        "<li>Solutions uniformes 1D, exactes aux nœuds : la taille du système grandit, pas la "
        "physique. Rien ne s'extrapole à un autre modèle ni à Cast3M.</li></ul>")

    add(f"<details><summary>Les {len(values)} valeurs scaling</summary>")
    add(table(["Cas", "Grandeur", "Unité", "Moteur", "Référence", "Écart absolu",
               "Écart relatif", "atol", "rtol", "Écart / tolérance"],
              [[f"<code>{v['case']}</code>", f"<code>{v['name']}</code>", esc(v["unit"]),
                num(v["engine"], 15), num(v["ref"], 15), num(v["diff"]),
                "n/a" if v["rel"] is None else num(v["rel"]), num(v["atol"]), num(v["rtol"]),
                num(v["ratio"])] for v in values], range(3, 10)))
    add("</details>")
    add("<p>Références, formules et tolérances : "
        "<a href='report/evidence/inputs/scaling-manifest.json'>manifeste scaling</a>.</p>")
    return out


def measure_tables(results, elements, captions, label):
    """Time then memory of the Rust process: one figure and one table each."""
    out = []
    rows_of = {"wall_time_s": [], "peak_rss_kib": []}
    shown = {"wall_time_s": (1000, "ms", 2), "peak_rss_kib": (1 / 1024, "MiB", 2)}
    for entry in results:
        for key, (factor, unit, digits) in shown.items():
            stats = entry["mesures"][key]
            mid, lo, hi = (stats["rust"][k] * factor for k in ("mediane", "min", "max"))
            empty = stats["temoin_vide"]["mediane"] * factor
            rows_of[key].append((entry["cas"], stats["rust"]["n"], mid, lo, hi, empty))
    for (key, title, ticks), caption in zip((
            ("wall_time_s", "Durée murale", (2, 5, 10, 20, 50, 100, 200, 500)),
            ("peak_rss_kib", "Pic mémoire RSS", (4, 8, 16, 32, 64, 128))), captions):
        _, unit, digits = shown[key]
        span = math.log(ticks[-1] / ticks[0])
        dots = [(case, lo, mid, hi, f"{case} : médiane {fixed(mid, digits)} {unit}, min "
                 f"{fixed(lo, digits)}, max {fixed(hi, digits)}, n={n}")
                for case, n, mid, lo, hi, _ in rows_of[key]]
        need(all(ticks[0] <= d[1] and d[3] <= ticks[-1] for d in dots), "valeur hors de l'axe")
        out.append(figure(
            f"{caption}. {title} du processus Rust par cas, en {unit}, échelle logarithmique : "
            "médiane (point), minimum et maximum (trait), 5 répétitions, échauffement exclu.",
            dot_plot(dots, f"{title} Rust par cas, {label}", ticks,
                     lambda v: math.log(v / ticks[0]) / span, lambda t: f"{t} {unit}")))
        out.append(table(["Cas", "Éléments", "Répétitions", f"Médiane ({unit})", f"Min ({unit})",
                   f"Max ({unit})", "Étendue / méd.", f"Témoin vide, méd. ({unit})"],
                  [[f"<code>{case}</code>", elements[case], n,
                    *(fixed(v, digits) for v in (mid, lo, hi)),
                    fixed(100 * (hi - lo) / mid, 0) + " %", fixed(empty, digits)]
                   for case, n, mid, lo, hi, empty in rows_of[key]], range(1, 8)))
    return out


def grouped(value):
    """1234567 as 1 234 567."""
    return f"{value:,}".replace(",", " ")


def coverage_bars(counts):
    analytical, unverified, missing, oracle = counts
    return [("pass", oracle, "vérifiés par Cast3M"),
            ("verified", analytical, "vérifiés analytiquement"),
            ("unverified", unverified, "implémentés non vérifiés"),
            ("missing", missing, "non implémentés")]


COVERAGE_LEGEND = ('<p class="legend"><span class="key verified"></span>vérifié analytiquement '
                   '<span class="key unverified"></span>implémenté non vérifié '
                   '<span class="key missing"></span>non implémenté</p>')


def render_final(final, measures, inventory):
    """The unified state first: proof ladder, replayed corpora, coverage."""
    totals, tests, rows = final["totals"], final["tests"], final["rows"]
    cases, values = totals["cases"], grouped(totals["values_checked"])
    analytical, unverified, missing, oracle = FINAL_COVERAGE
    n, done = inventory["total"], analytical + unverified + oracle
    exit_only = sum(r["cases"] for r in rows if r["corpus"] in FINAL_EXIT_ONLY)
    med = next(r["cases"] for r in rows if r["corpus"] == "med")
    out = []
    add = out.append

    add('<h2 id="synthese">Synthèse finale unifiée</h2>')
    add(f"<p>Tous les corpus des vagues 1 à 8 ont été rejoués le 25 décembre 2026 sur une seule "
        f"version du moteur : commit <code>{FINAL_COMMIT[:7]}</code>, arbre propre, binaire principal "
        f"<code>{FINAL_BINARY_SHA[:12]}…</code>. Les preuves sont archivées au commit "
        f"<code>{FINAL_ARCHIVED}</code> et l'inventaire a été audité au commit "
        "<code>a5bf377</code>. Cette section décrit l'état courant. Les "
        "<a href='#historique'>campagnes historiques</a>, plus bas, décrivent chacune un moteur "
        "plus ancien et restent telles quelles.</p>")

    add('<h3 id="echelle">Cinq étapes de preuve</h3>')
    add("<p>Chaque étape demande plus que la précédente. Réussir la quatrième ne dit rien de la "
        "cinquième.</p>")
    add(table(["Étape", "Ce qui est établi", "Résultat"], [
        ["1. Inventaire", f"{n} éléments de référence, tous gardés au dénominateur "
         "(<a href='#couverture-finale'>couverture</a>)",
         f"{done}/{n} implémentés, {missing} non implémenté"],
        ["2. Analyse syntaxique", "Le script est lu sans erreur. Mesurée à part pour "
         "<code>wave4-fields</code> parmi les corpus jugés par le harnais ; ailleurs, déduite de "
         "l'exécution. Certains refus attendus sont des erreurs de syntaxe.",
         "pas de total séparé"],
        ["3. Exécution", "Le moteur va au bout du script, ou s'arrête sur le refus attendu.",
         f"{badge('PASS')} {cases}/{cases}"],
        ["4. Vérifications analytiques et d'interopérabilité",
         "Formes closes, décomptes exacts, invariants, refus attendus, fichiers relus par des "
         "lecteurs indépendants. Références écrites par le projet.",
         f"{badge('PASS')} {cases}/{cases} cas, <span class='nw'>{values}/{values}</span> valeurs, "
         f"{totals['engine_fail']} échec"],
        ["5. Comparaison numérique au vrai Cast3M",
         "Le lanceur officiel a été appelé avant le moteur sur chaque entrée. Il a répondu 77 "
         f"aux {cases} cas : aucun Cast3M n'est installé.",
         f"{badge('BLOCKED')} <strong>0/{cases}</strong> (BLOQUÉ)"],
    ]))
    add("<p class='alert'><strong>Aucune compatibilité avec Cast3M n'est démontrée</strong>, pour "
        "aucun cas ni aucun élément de l'inventaire. La syntaxe acceptée est la lecture de ce "
        "moteur ; plusieurs noms (<code>PSUI</code>, <code>FSUI</code>, <code>HHT_ALPHA</code>) "
        "lui sont propres.</p>")
    add(f"<p>Au même commit, {final['gates']} contrôles sur {final['gates']} réussis : "
        f"{tests['cargo_test_workspace']}/{tests['cargo_test_workspace']} tests Rust ; "
        f"<code>interop/med</code> {tests['interop_med_debug']}/{tests['interop_med_debug']} en "
        f"debug et {tests['interop_med_release']}/{tests['interop_med_release']} en release ; "
        f"tests Python : {tests['python_report']} pour ce rapport (il en compte davantage "
        f"depuis), {tests['python_harness']} pour le harnais, {tests['python_benchmarks']} pour "
        "les bancs ; compilation, clippy et format. Le <code>Cargo.lock</code> racine ne contient "
        "pas HDF5 : seul le binaire séparé <code>gibiane-med</code> en dépend.</p>")

    add(f'<h3 id="corpus-unifies">Les {len(rows)} corpus rejoués</h3>')
    add(table(["Corpus", "Contenu", "Cas", "dont sans valeur", "Valeurs", "Moteur", "Cast3M"],
              [[f"<a href='{FINAL_LINK}/corpora/{r['corpus']}.tsv'><code>{r['corpus']}</code></a>",
                FINAL_CORPORA[r["corpus"]], r["cases"], r["without"], grouped(r["values"]),
                f"<span class='nw'>{badge('PASS')} {r['cases']}/{r['cases']}</span>",
                f"<span class='nw'>{badge('BLOCKED')} 0/{r['cases']}</span>"]
               for r in rows]
              + [["<strong>Total</strong>", f"{totals['distinct_input_sha256']} entrées distinctes",
                  cases, sum(r["without"] for r in rows), values,
                  f"<span class='nw'>{badge('PASS')} {cases}/{cases}</span>",
                  f"<span class='nw'>{badge('BLOCKED')} 0/{cases}</span>"]],
              (2, 3, 4)))
    add(f"<p><strong>Entrées distinctes.</strong> Les 3 entrées de <code>v1</code> figurent aussi "
        "dans <code>analytical-variants</code> (cas <code>_n10</code>), octet pour octet : "
        f"{cases} exécutions portent sur {totals['distinct_input_sha256']} entrées distinctes.</p>")
    add("<p><strong>Pas de double compte.</strong> Ces totaux ne s'ajoutent à aucun nombre des "
        "sections historiques <a href='#resultats'>W3</a>, <a href='#w4'>W4</a>, "
        "<a href='#w5'>W5</a>, <a href='#scaling'>montée en taille</a>, "
        "<a href='#phase'>changement de phase</a>, <a href='#dyne'>DYNE</a>, "
        "<a href='#thermo'>thermo-mécanique</a> et <a href='#hht'>HHT-α</a>. Ce sont les mêmes "
        "corpus, relancés sur un moteur plus récent. Les échantillons des "
        "<a href='#bancs-final'>bancs</a> et les tests unitaires n'y figurent pas non plus.</p>")
    add("<ul><li>Une valeur est une grandeur ou une assertion du manifeste. Les refus, les "
        "invariants et les contrôles de fichiers n'en sont pas, d'où des cas sans valeur.</li>"
        "<li>Pour les corpus qui ont leur propre vérificateur, les valeurs ne sont comptées "
        "conformes que si le cas entier l'est.</li>"
        f"<li>Les {med} cas <code>med</code> tournent sur <code>gibiane-med</code> "
        f"(<code>{FINAL_MED_SHA[:12]}…</code>), les {cases - med} autres sur "
        "<code>gibiane</code>.</li>"
        f"<li>Les trois échecs thermo-mécaniques du commit <code>{THERMO_COMMIT[:7]}</code> "
        "(<a href='#thermo'>état historique</a>) sont corrigés : le même manifeste donne ici "
        "48/48.</li>"
        "<li>Les candidats de tiers (<a href='corpus/third-party-candidates/README.md'>README</a>) "
        "ne font pas partie de ce rejeu, et aucun exemple officiel du CEA n'a été exécuté.</li>"
        "</ul>")

    history = inventory["history"]
    add('<h3 id="couverture-finale">Couverture de l\'inventaire</h3>')
    add(f"<p>Sur {n} éléments : <strong>{analytical} vérifiés analytiquement</strong> "
        f"({fixed(100 * analytical / n, 1)} %), {unverified} implémentés non vérifiés, "
        f"{missing} non implémenté, <strong>{oracle} vérifié par Cast3M</strong>. Soit "
        f"{done}/{n} implémentés ({fixed(100 * done / n, 1)} %). « Vérifié analytiquement » "
        "signifie conforme aux preuves que l'inventaire cite, pas compatible avec Cast3M.</p>")
    add(COVERAGE_LEGEND)
    add(figure(f"Figure A. Progression de l'inventaire, de {history[0][1][0]} à {analytical} "
               f"éléments vérifiés analytiquement sur {n}. Une barre par révision retenue après "
               "relecture.",
               stacked_bars([(commit, coverage_bars(counts)) for commit, counts, _ in history],
                            "Progression de la couverture par révision")))
    add(table(["Révision", "Vérifiés (analytique)", "Non vérifiés", "Non implémentés",
               "Vérifiés (Cast3M)", "Source"],
              [[f"<code>{commit}</code>", *(f"{c}/{n}" for c in counts),
                "instantané épinglé" if pinned else "historique Git"]
               for commit, counts, pinned in history], range(1, 5)))
    add("<p>Les trois premières lignes viennent de l'historique Git et ne sont pas revérifiées "
        "hors ligne. Quatre révisions intermédiaires annonçaient plus : "
        + ", ".join(f"{count} (<code>{commit}</code>)" for commit, count in COVERAGE_LOWERED)
        + ". La relecture les a abaissées à 105, 132, 136 et 188.</p>")

    domains = inventory["coverage"]
    add(figure(f"Figure B. Les {len(domains)} domaines à l'état final.",
               stacked_bars([(d, coverage_bars([c[s] for s in STATUSES]))
                             for d, c in domains.items()], "Couverture finale par domaine")))
    add(table(["Domaine", "Total", "Vérifiés (analytique)", "Vérifiés (Cast3M)", "Non vérifiés",
               "Non implémentés"],
              [[f"<code>{d}</code>", sum(c.values()), c["verified_analytical"], c["verified_oracle"],
                c["implemented_unverified"], c["not_implemented"]] for d, c in domains.items()]
              + [["<strong>Total</strong>", n, analytical, oracle, unverified, missing]],
              range(1, 6)))

    add(f'<h3 id="ecarts">Ce qui manque : {missing} élément absent, {unverified} incomplets</h3>')
    add("<p>Un élément reste « non vérifié » quand le moteur fait moins que sa spécification "
        "d'inventaire, même si ses cas passent.</p>")
    add(table(["Élément", "Statut", "Écart restant"],
              [[f"<code>{esc(k)}</code>", "non implémenté", v] for k, v in FINAL_MISSING.items()]
              + [[f"<code>{esc(k)}</code>", "implémenté non vérifié", v]
                 for k, v in FINAL_GAPS.items()]))
    add(f"<p>Détail et preuves citées : <a href='report/evidence/inputs/{INVENTORY_FINAL}'>"
        "instantané de l'inventaire</a>, <a href='inventory/COVERAGE.md'>COVERAGE.md</a>, "
        "<a href='docs/deconv.md'>DECONV</a>.</p>")

    out += render_final_bench(measures)
    out += render_reproduction(final, cases, exit_only, len(rows))
    return out


def render_final_bench(data):
    run = data["campaigns"]["v1"]["run"]
    env, count = run["environnement"], len(data["results"])
    parts = {k: v["rows"] for k, v in data["campaigns"].items()}
    low, high = data["loads"]
    out = []
    add = out.append
    add('<h2 id="bancs-final">Bancs répétés au protocole 1.2 sur <code>b825eee</code></h2>')
    add(f"<p>Mesures au commit <code>{FINAL_COMMIT[:7]}</code>, même binaire que le rejeu, arbre "
        f"propre. {count} cas, {run['echauffements']} échauffement puis {run['repetitions']} "
        f"répétitions : {data['rows']}/{data['rows']} exécutions Rust OK (<code>v1</code> "
        f"{parts['v1']}, <code>scaling-analytical</code> {parts['scaling-analytical']}), dont "
        f"{data['warmups']} échauffements exclus des statistiques. {data['checked']} valeurs de "
        "champs contrôlées sur <code>scaling-analytical</code>, aucun écart hors tolérance.</p>")
    add("<p class='alert'><strong>Aucune comparaison de vitesse ou de mémoire avec Cast3M.</strong> "
        f"Le côté Cast3M est BLOQUÉ sur les {data['rows']} échantillons et les {data['ratios']} "
        f"ratios Rust/Cast3M sur {data['ratios']} sont REFUSÉS. La machine était partagée et "
        f"chargée : charge à 1 min de {fixed(low, 2)} à {fixed(high, 2)} pendant les mesures, "
        f"moyennes de {', '.join(fixed(x, 2) for x in data['averages'])} sur 1, 5 et 15 min au "
        f"départ, pour {env['coeurs_logiques']} cœurs logiques. "
        f"{fixed(data['swap'], 1)} Gio de swap étaient utilisés et {fixed(data['available'], 1)} "
        "Gio de mémoire restaient disponibles.</p>")
    out += measure_tables(data["results"], data["elements"], ("Figure C", "Figure D"),
                          "b825eee, protocole 1.2")
    add("<ul><li>Sous une dizaine de millisecondes, la mesure porte surtout sur le démarrage du "
        "processus : le témoin vide donne ce coût, non soustrait.</li>"
        "<li>Cinq répétitions donnent une étendue, pas un intervalle de confiance. Ni affinité ni "
        "fréquence fixée.</li>"
        "<li>La <a href='#bancs'>campagne antérieure</a> a tourné sous une autre charge. L'écart "
        "entre les deux ne mesure ni un gain ni une régression.</li></ul>")
    add(f"<p>Preuves : <a href='{FINAL_BENCH_LINK}/README.md'>README.md</a>, "
        + ", ".join(f"<a href='{FINAL_BENCH_LINK}/{n}'>{n}</a>" for n in (
            "v1/campaign.json", "v1/RAPPORT.md", "v1/conditions-before.txt",
            "scaling-analytical/campaign.json", "scaling-analytical/champs.json",
            "scaling-analytical/RAPPORT.md", "SHA256SUMS"))
        + ". Protocole : <a href='benchmarks/PROTOCOLE.md'>PROTOCOLE.md</a>.</p>")
    return out


def render_reproduction(final, cases, exit_only, corpora):
    out = []
    add = out.append
    add('<h2 id="tracabilite">Limites, portée des preuves, traçabilité et reproductibilité</h2>')
    add("<h3>Limites et portée</h3><ul>")
    for item in (
        f"Comparaison au vrai Cast3M : 0/{cases}. L'archive demande une licence qu'une personne "
        "doit accepter (<a href='docs/oracle-status.md'>état de l'oracle</a>).",
        "Les scripts, les références et les tolérances sont écrits par le projet. Ils montrent que "
        "le moteur suit les équations sur ces cas, pas qu'il se comporte comme Cast3M.",
        "Petits modèles académiques, le plus grand à 16 384 éléments en une dimension. Aucun cas "
        "industriel.",
        "Une seule machine Linux x86_64, une seule version de la chaîne Rust.",
        f"{exit_only} cas sur {cases}, dans {len(FINAL_EXIT_ONLY)} corpus sur {corpora}, ont un "
        "vérificateur qui n'enregistre que le code de sortie du lanceur "
        f"({', '.join(f'<code>{c}</code>' for c in FINAL_EXIT_ONLY)}). Une fois Cast3M installé, "
        f"comparer leurs valeurs demandera de compléter ces outils. Les {cases - exit_only} "
        "autres cas ont un outil qui lit la sortie de Cast3M.",
    ):
        add(f"<li>{item}</li>")
    add("</ul>")

    add("<h3>Traçabilité</h3>")
    chain = final["toolchain"]
    add(table(["Élément", "Valeur"], [
        ["Moteur", f"commit <code>{FINAL_COMMIT}</code><br>binaire <code>{FINAL_BINARY_SHA}</code>"],
        ["Outils", "<br>".join(esc(chain[k]) for k in ("rustc", "cargo", "python", "system"))],
        ["Rejeu", ", ".join(f"<a href='{FINAL_LINK}/{n}'>{n}</a>" for n in (
            "PROVENANCE.md", "summary.json", "SHA256SUMS", "gates/exits.tsv", "gates/test.log",
            "raw.tar.xz"))],
        ["Scripts de rejeu", ", ".join(f"<a href='{FINAL_LINK}/{n}'>{n}</a>" for n in (
            "gates.sh", "replay.py", "assemble.py"))],
        ["Bancs", f"<a href='{FINAL_BENCH_LINK}/README.md'>README.md</a>, "
                  f"<a href='{FINAL_BENCH_LINK}/SHA256SUMS'>SHA256SUMS</a>, "
                  f"<a href='{FINAL_BENCH_LINK}/bench.sh'>bench.sh</a>"],
        ["Installation et oracle", ", ".join(f"<a href='{n}'>{n}</a>" for n in (
            "scripts/install_gibiane.sh", "scripts/install_cast3m.sh",
            "scripts/run_cast3m_oracle.sh", "docs/install-gibiane.md", "docs/oracle-status.md"))],
        ["Notes techniques", "<br>".join(f"<a href='{n}'>{n}</a> : {what}"
                                         for n, what in FINAL_DOCS)],
    ]))
    add(f"<p>Avant d'écrire cette page, le générateur compare chaque fichier des deux dossiers à "
        f"son <code>SHA256SUMS</code>, lui-même épinglé (<code>{FINAL_SUMS_SHA[:16]}…</code> et "
        f"<code>{FINAL_BENCH_SUMS_SHA[:16]}…</code>). Il recompte ensuite les totaux depuis les "
        "tableaux par cas et les journaux, recalcule les statistiques des bancs et confronte "
        "l'inventaire aux 207 identifiants de référence. Au premier écart il s'arrête, code 1, "
        "sans rien écrire.</p>")

    add("<h3>Vérifier hors ligne</h3>")
    add("<p>Python 3.15 et sa bibliothèque standard suffisent. Depuis la racine du dépôt :</p>")
    add("<pre>export PYTHONDONTWRITEBYTECODE=1\n"
        f"(cd {FINAL_LINK} &amp;&amp; sha256sum -c --quiet SHA256SUMS)\n"
        f"(cd {FINAL_BENCH_LINK} &amp;&amp; sha256sum -c --quiet SHA256SUMS)\n"
        "python3 report/build.py --check\n"
        "python3 inventory/summarize.py --check-md\n"
        "python3 -m unittest discover report\n"
        "python3 -m unittest discover harness\n"
        "python3 -m unittest discover benchmarks</pre>")
    add("<h3>Reconstruire et rejouer</h3>")
    add("<p>La première partie suffit pour le moteur. La seconde relance les "
        f"{corpora} corpus : elle demande aussi HDF5 et un Python muni des paquets de "
        "<a href='corpus/med/requirements.txt'>corpus/med/requirements.txt</a> "
        "(<a href='docs/med.md'>docs/med.md</a>), un arbre Git propre et un dossier neuf sous "
        "<code>target/</code>.</p>")
    add("<pre>CARGO_INCREMENTAL=0 CARGO_BUILD_JOBS=2 cargo build --release --locked\n"
        "sha256sum target/release/gibiane\n"
        "CARGO_INCREMENTAL=0 CARGO_BUILD_JOBS=2 cargo test --workspace --locked\n"
        "python3 harness/compare.py --manifest corpus/v1/manifest.json \\\n"
        "  --engine-cmd \"$PWD/target/release/gibiane\" --evidence-dir target/verif/v1 --repeats 5\n"
        "# sortie 2 attendue : moteur conforme, Cast3M BLOQUÉ</pre>")
    add("<pre>MED_PYTHON=/chemin/vers/venv/bin/python\n"
        "(cd interop/med &amp;&amp; HDF5_DIR=/chemin/hdf5 cargo build --release --locked)\n"
        f"python3 {FINAL_LINK}/replay.py run target/rejeu \\\n"
        "  target/release/gibiane interop/med/target/release/gibiane-med \"$MED_PYTHON\"\n"
        f"python3 {FINAL_LINK}/replay.py summarize target/rejeu target/rejeu-bilan\n"
        f"bash {FINAL_BENCH_LINK}/bench.sh target/bancs</pre>")

    add('<h3 id="activer-cast3m">Activer la comparaison à Cast3M</h3>')
    add("<p>Télécharger soi-même l'archive Linux x86_64 du CEA, après avoir lu et accepté sa "
        "licence, et la placer dans <code>~/Downloads/</code>. Le dépôt ne la fournit pas et aucun "
        "script n'accepte la licence à votre place. Il faut le paquet exécutable, pas l'archive de "
        "sources : la première commande n'en affiche que la liste.</p>")
    add("<pre>ARCHIVE=~/Downloads/NOM_DE_L_ARCHIVE\n"
        "tar -tf \"$ARCHIVE\" | head -n 40\n"
        "scripts/install_cast3m.sh --tarball \"$ARCHIVE\" --dry-run\n"
        "scripts/install_cast3m.sh --tarball \"$ARCHIVE\"\n"
        "# si le script répond « no castemNN launcher » : lancer soi-même l'installateur extrait, puis\n"
        "# scripts/install_cast3m.sh --existing DOSSIER_INSTALLE\n"
        "scripts/install_cast3m.sh --verify</pre>")
    add("<p>Une fois <code>--verify</code> réussi, le même harnais compare les deux moteurs sur les "
        "mêmes octets, puis les bancs publient des ratios si les deux côtés réussissent :</p>")
    add("<pre>scripts/run_cast3m_oracle.sh corpus/v1/bar_axial.dgibi target/oracle/bar_axial\n"
        "for c in v1 analytical-variants negative-cases wave2-analytical wave3-advanced; do\n"
        "  python3 harness/compare.py --manifest corpus/$c/manifest.json \\\n"
        "    --engine-cmd \"$PWD/target/release/gibiane\" --evidence-dir target/oracle/$c --repeats 5\n"
        "done\n"
        "corpus/wave4-fields/run.sh target/oracle/wave4-fields\n"
        "python3 benchmarks/campaign.py mesurer --manifest corpus/v1/manifest.json \\\n"
        "  --out target/oracle/bancs-v1 --repeats 5 --warmups 1 --timeout 120</pre>")
    add("<p>Sorties de <code>compare.py</code> : 0 conforme, 1 écart ou erreur, 2 comparaison "
        "encore bloquée. Archiver ces résultats dans un nouveau dossier de preuves, sans modifier "
        "les anciens, puis faire évoluer l'inventaire élément par élément.</p>")
    return out


def render_bench(data):
    run, results = data["run"], data["results"]
    env, count = run["environnement"], len(results)
    measured = data["rows"] - data["warmups"]
    low, high = data["loads"]
    out = []
    add = out.append

    add('<h2 id="bancs">Campagne scaling-analytical, protocole 1.2 : temps et mémoire de Rust</h2>')
    add(f"<p>Campagne de mesures répétées, distincte de toutes les autres, au commit "
        f"<code>{BENCH_COMMIT[:7]}</code> (arbre propre), binaire "
        f"<code>{BENCH_BINARY_SHA[:12]}…</code>, début {esc(run['debut_utc'][:19])} UTC. "
        f"{count} cas, {data['rows']} exécutions Rust toutes OK : {data['warmups']} échauffements "
        f"exclus des statistiques et {measured} mesures, soit {run['repetitions']} par cas. "
        f"{data['checked']} valeurs des champs contrôlées (échauffements compris), aucun écart "
        "hors tolérance.</p>")
    add(f"<p class='alert'><strong>Aucun gain, aucune vitesse relative et aucune compatibilité ne "
        f"peuvent être tirés de ces chiffres.</strong> Le lanceur d'oracle a répondu "
        f"{badge('BLOCKED')} (code 77) aux {data['rows']} appels ; Cast3M n'a jamais été lancé. "
        f"Les {data['ratios']} ratios Rust/Cast3M (durée et mémoire de {count} cas) sont refusés."
        "</p>")

    add("<h3>Provenance</h3>")
    add(table(["Élément", "Valeur"], [
        ["Commit mesuré", f"<code>{BENCH_COMMIT}</code>"],
        ["Binaire", f"<code>{BENCH_BINARY_SHA}</code><br>{esc(run['moteur']['version'])}, "
                    f"{esc(env['rustc'])}"],
        ["Corpus", f"{esc(run['corpus_version'])}, manifeste "
                   f"<code>{run['manifeste_sha256']}</code>"],
        ["Machine", f"{esc(env['processeur'])}, {env['coeurs_logiques']} cœurs logiques, "
                    f"gouverneur {esc(env['gouverneur'])}, sans affinité fixée"],
        ["Fichiers", ", ".join(f"<a href='{BENCH_LINK}/{n}'>{n.split('/')[-1]}</a>" for n in (
            "README.md", "campagne/campaign.json", "campagne/journaux.tar.xz",
            "campagne/RAPPORT.md", "champs.json", "SHA256SUMS"))],
        ["Protocole", "<a href='benchmarks/PROTOCOLE.md'>PROTOCOLE.md</a> "
                      f"(version {esc(run['protocole'])})"],
    ]))

    add("<h3>Limites des mesures</h3>")
    add(f"<ul><li>Machine partagée et chargée : charge à 1 min de {fixed(low, 2)} à "
        f"{fixed(high, 2)} pour {env['coeurs_logiques']} cœurs logiques.</li>"
        "<li>La limite de 4 Gio de mémoire d'adressage est déclarée par le "
        f"<a href='{BENCH_LINK}/README.md'>README de la campagne</a>. <strong>Elle n'est pas "
        "vérifiable</strong> : <code>ulimit</code> n'est pas enregistré dans "
        f"<code>campaign.json</code>. Le délai de {num(run['delai_s'])} s par processus, lui, "
        "l'est.</li>"
        "<li>Le témoin vide (<code>true</code> par la même sonde) montre le coût de la mesure. "
        "Les petits cas en sont proches : ils mesurent surtout le démarrage. Il n'est pas "
        "soustrait.</li>"
        "<li>Cinq répétitions : minimum et maximum décrivent ces essais, pas un intervalle de "
        "confiance. Mémoire = pic résident (RSS) du plus gros processus.</li></ul>")

    add("<h3>Tableaux et figures</h3>")
    out += measure_tables(results, data["elements"], ("Figure 10", "Figure 11"), "protocole 1.2")

    add("<h3>Ne pas confondre avec les autres relevés</h3>")
    add(table(["Relevé", "Contenu", "Rapport avec cette section"], [
        ["<a href='#mesures'>W3</a>", "42 cas, commit c072879, durée et RSS du harnais",
         "autre moteur et autres cas, non additionnés"],
        ["<a href='#w4'>W4</a>, <a href='#w5'>W5</a>", "champs, sensibilités, maillages",
         "correction des valeurs, aucune mesure reprise ici"],
        [f"<a href='#scaling'>Montée en taille, premier relevé</a>",
         f"mêmes familles de cas, commit {SCALING_COMMIT[:7]}, un essai par cas, "
         "<code>dirty: true</code>", "ses durées ne sont pas mélangées aux 65 mesures"],
        [f"<a href='{PILOT_LINK}/RAPPORT.md'>Pilote v1</a>",
         "protocole 1.0, trois petits cas du corpus v1",
         "conservé tel quel, ni repris ni additionné"],
    ]))

    add("<h3>Vérifier hors ligne, depuis la racine du dépôt</h3>")
    add("<p>La génération de cette page épingle tout le dossier de preuves "
        f"(<code>{BENCH_SHA[:16]}…</code>), relit les journaux, recalcule valeurs, statistiques et "
        "RAPPORT.md, et s'arrête sans écrire au premier écart. Elle ne lance pas Git : la "
        "comparaison des empreintes d'outils avec le commit mesuré est faite par "
        "<code>campaign.py rapport</code>, qui exige ce commit dans l'historique.</p>")
    add("<pre>export PYTHONDONTWRITEBYTECODE=1\n"
        f"E={BENCH_LINK}\n"
        "(cd $E &amp;&amp; sha256sum -c SHA256SUMS)\n"
        "python3 benchmarks/campaign.py rapport $E/campagne/campaign.json | cmp - $E/campagne/RAPPORT.md\n"
        "python3 benchmarks/champs.py $E/campagne/campaign.json   # sortie 2 : BLOQUE, aucun ECHEC\n"
        "python3 report/build.py --check\n"
        "python3 -m unittest discover report\n"
        "python3 -m unittest discover benchmarks</pre>")
    return out


def stefan_figure(stefan):
    """Error at x=0.25, t=0.25 against h, both logarithmic, with the fixed tolerance."""
    width, height, left, right, top, bottom = 860, 340, 80, 200, 16, 48
    low, high = 1e-4, 1e-1
    x = lambda h: left + (width - left - right) * math.log(h / (1 / 100)) / math.log((1 / 16) / (1 / 100))
    y = lambda v: top + (height - top - bottom) * math.log(high / v) / math.log(high / low)
    body = []
    for v in (1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1):
        body.append(f'<line x1="{left}" y1="{y(v):.1f}" x2="{width - right}" y2="{y(v):.1f}" class="grid"/>')
        body.append(text(left - 8, y(v) + 4, num(v), "end", "muted"))
    for s in stefan:
        body.append(text(x(s["h"]), height - bottom + 18, f"1/{s['n']}", "middle", "muted"))
    body.append(text((left + width - right) / 2, height - 8, "taille de maille h (échelle log)",
                     "middle", "muted"))
    def line(points, cls, dash=""):
        d = " ".join(f"{x(h):.1f},{y(v):.1f}" for h, v in points)
        return f'<polyline points="{d}" fill="none" class="{cls}"{dash}/>'
    tolerance = [(s["h"], s["atol"]) for s in stefan]
    errors = [(s["h"], s["diff"]) for s in stefan]
    first = stefan[0]
    slope = [(s["h"], first["diff"] * (s["h"] / first["h"]) ** 2) for s in stefan]
    body.append(line(tolerance, "expected", ' stroke-dasharray="7 4"'))
    body.append(line(slope, "grid-strong", ' stroke-dasharray="2 4"'))
    body.append(line(errors, "whisker"))
    for s in stefan:
        body.append(f'<g><title>{s["n"]} éléments : écart {num(s["diff"])}, tolérance '
                    f'{num(s["atol"])}</title><circle cx="{x(s["h"]):.1f}" cy="{y(s["diff"]):.1f}" '
                    'r="5" class="dot"/></g>')
        body.append(text(x(s["h"]) - 10, y(s["diff"]) - 8, num(s["diff"]), "end"))
    right_end = x(first["h"]) + 12
    body.append(text(right_end, y(first["atol"]) + 4, "tolérance h/s"))
    body.append(text(right_end, y(first["diff"]) + 4, "écart mesuré"))
    body.append(text(right_end, y(first["diff"]) + 20, "pointillé fin : pente 2", cls="muted"))
    return svg(width, height, "Stefan : écart à la solution de Neumann selon la taille de maille", body)


def render_phase(phase, inventory):
    cases, stefan = phase["cases"], phase["stefan"]
    negative = [c for c in cases if c["negative"]]
    analytic = [c for c in cases if not c["negative"]]
    raw = PHASE_LINK
    out = []
    add = out.append
    add('<h2 id="phase">Changement de phase isotherme</h2>')
    add(f"<p>Campagne distincte, au commit <code>{PHASE_COMMIT[:7]}</code> (arbre propre), binaire "
        f"<code>{PHASE_BINARY_SHA[:12]}…</code>. Les 12 fichiers du corpus sont rejoués sans "
        "modification, une fois chacun. Ses nombres ne sont pas ajoutés à ceux des autres "
        "campagnes.</p>")
    add(f"<p class='alert'><strong>Portée analytique seulement.</strong> Le lanceur Cast3M officiel "
        f"est appelé avant le moteur sur les {len(cases)} entrées et sort en code 77 : "
        f"{badge('BLOCKED')}, aucune valeur d'oracle, aucun crédit de compatibilité.</p>")
    add("<ul><li><strong>Hypothèse non vérifiée :</strong> <code>QLAT</code> est lue par unité de "
        "masse (J/kg), la chaleur latente volumique valant <code>RHO·QLAT</code>. Si Cast3M la lit "
        "en J/m³, un même script donne ici une chaleur latente multipliée par <code>RHO</code>.</li>"
        "<li>Propriétés constantes (<code>K</code>, <code>RHO</code>, <code>C</code>, "
        "<code>TPHA</code>, <code>QLAT</code>). Une <code>EVOLUTION</code> de la température est "
        "refusée.</li>"
        "<li>Transition isotherme à <code>TPHA</code> seulement. La fusion sur un intervalle n'a "
        "pas de syntaxe Gibiane ici et n'est pas couverte.</li>"
        "<li>Cas 1D sur <code>SEG2</code>. La fraction liquide n'est pas rendue en résultat.</li></ul>")

    add(f"<h3>Bilan des {len(cases)} cas</h3>")
    add(f"<p>{len(analytic)} cas analytiques dans leur tolérance et {len(negative)} cas négatifs "
        "refusés avec le diagnostic prévu. Les tolérances sont celles du manifeste, fixées avant "
        "le premier run. Règle : <code>|a-b| ≤ atol + rtol·max(|a|,|b|)</code>.</p>")
    rows = []
    for c in cases:
        if c["negative"]:
            measured = "<br>".join(f"<code>{esc(line)}</code>" for line in c["diagnostic"])
            limit, verdict = "diagnostic du manifeste", "refus observé, code 1"
        else:
            worst = max(c["values"], key=lambda v: v["diff"])
            unit = "K" if worst["unit"] == "K" else "(sans dimension)"
            measured = f"écart max. {num(worst['diff'])} {unit} sur {len(c['values'])} valeur(s)"
            limit = f"atol {num(worst['atol'])}, rtol {num(worst['rtol'])}"
            verdict = "dans la tolérance"
        rows.append([f"<a href='{raw}/{c['link']}'><code>{c['id']}</code></a>",
                     esc(PHASE_CASES[c["id"]]), measured, limit, verdict,
                     badge("BLOCKED"), f"<a href='{raw}/{c['result']}'>brut</a>"])
    add(table(["Cas", "Ce qui est vérifié", "Observé", "Tolérance", "Lecture", "Cast3M",
               "Preuve"], rows))

    add("<h3>Convergence de Stefan</h3>")
    add("<p>Problème de Stefan à une phase (<code>k = ρ = c = L = 1</code>, paroi à 1, solide à 0). "
        "Température en x = 0,25 à t = 0,25, comparée à la solution de Neumann recalculée par le "
        "générateur. Maille et pas de temps sont raffinés ensemble (Δt proportionnel à h²).</p>")
    add(figure("Figure 12. Écart absolu à la solution de Neumann selon h, échelles "
               "logarithmiques. Points : moteur. Tirets : tolérance fixée, un élément sur le front. "
               "Pointillé fin : repère de pente 2 issu du premier point, pas un ajustement.",
               stefan_figure(stefan)))
    add(table(["Éléments", "h", "Δt", "Moteur", "Neumann", "Écart absolu", "Tolérance",
               "Écart / tolérance", "Ordre observé"],
              [[s["n"], num(s["h"], 4), num(s["dt"], 4), num(s["engine"], 8), num(s["ref"], 8),
                num(s["diff"]), num(s["atol"]), num(s["diff"] / s["atol"]),
                num(s["order"]) if "order" in s else "n/a"] for s in stefan], range(9)))
    add("<p>L'ordre observé est <code>log(e₁/e₂)/log 2</code> entre deux lignes successives. Il "
        "porte sur trois maillages et un seul point : il ne prouve pas un ordre de convergence. "
        "La tolérance est large devant l'écart mesuré : un passage seul ne dit pas la précision.</p>")
    add(f"<p>Inventaire après ce rejeu : <code>thermal.phase-change</code> passe de "
        f"<code>{inventory['was']}</code> à <code>verified_analytical</code>, pour la seule portée "
        f"isotherme. Le total devient {inventory['analytical']}/{inventory['total']} vérifiés "
        f"analytiquement et {inventory['oracle']} par Cast3M, sans autre changement de statut. "
        f"<a href='report/evidence/inputs/{INVENTORY_PHASE}'>Instantané après rejeu</a>.</p>")
    add(f"<p>Preuves brutes : <a href='{raw}/run.sh'>run.sh</a>, "
        f"<a href='{raw}/environment.txt'>versions et empreinte du binaire</a>, "
        f"<a href='{raw}/manifest.json'>manifeste et tolérances</a>, "
        f"<a href='{raw}/oracle-first.tsv'>oracle-first.tsv</a>, "
        f"<a href='{raw}/{phase['run_dir']}/summary.json'>summary.json</a>, "
        f"<a href='{raw}/harness.log'>harness.log</a>, "
        f"<a href='{raw}/tests.log'>tests.log</a> ({phase['rust_tests']} tests du changement de "
        f"phase réussis), <a href='{raw}/build.log'>build.log</a>.</p>")
    return out


def dyne_figure(programs):
    """Displacement after each step: reference (bar), before (ring), after (dot)."""
    left, width, top_value = 190, 860, 2.2
    rows = [(p, i) for p in programs if p["name"] in ("first", "simple", "simple-c")
            for i in range(len(p["refs"]))]
    height = 30 + len(rows) * 24
    pos = lambda v: left + (width - left - 230) * v / top_value
    body = []
    for t in (0, 0.5, 1, 1.5, 2):
        body.append(f'<line x1="{pos(t):.1f}" y1="4" x2="{pos(t):.1f}" y2="{height - 22}" class="grid"/>')
        body.append(text(pos(t), height - 6, f"{num(t)} m", "middle", "muted"))
    for row, (p, i) in enumerate(rows):
        y = 16 + row * 24
        ref, new = p["refs"][i], p["apres"]["values"][i]
        old = p["avant"]["values"]
        name = f"{p['name']}, pas {i + 1}"
        body.append(text(left - 10, y + 4, name, "end"))
        was = "aucun résultat" if old is None else f"{num(old[i], 6)} m"
        body.append(f'<g><title>{esc(name)} : avant {was}, après {num(new, 6)} m, référence '
                    f'{num(ref, 6)} m</title>'
                    f'<line x1="{pos(ref):.1f}" y1="{y - 10}" x2="{pos(ref):.1f}" y2="{y + 10}" '
                    'class="expected"/>'
                    f'<circle cx="{pos(new):.1f}" cy="{y}" r="4" class="dot"/>'
                    + ("" if old is None else
                       f'<circle cx="{pos(old[i]):.1f}" cy="{y}" r="7" class="ring"/>')
                    + '</g>')
        body.append(text(width - 220, y + 4, f"avant {was}", cls="muted"))
    return svg(width, height, "Déplacements avant et après correction, et référence", body)


def render_dyne(dyne):
    out = []
    add = out.append
    metrics, programs = dyne["metrics"], dyne["programs"]
    missing = [m for m in metrics if m["avant"] is None]
    had = [m for m in metrics if m["avant"] is not None]
    off = [m for m in had if not within(m["avant"], m["ref"]["value"], m["ref"])]
    ev = f"{DYNE_LINK}/evidence"
    add('<h2 id="dyne">DYNE (Newmark) : masses très petites</h2>')
    add(f"<p>Correction d'un défaut de <code>DYNE</code> avec des masses de 2⁻⁴⁰. « Avant » est le "
        "moteur de la fusion <code>b6da7d3</code>, « après » le même avec le correctif du commit qui "
        "ajoute les preuves, en profil de développement "
        f"(<a href='{ev}/PROVENANCE.md'>provenance</a>). Le rejeu intégré porte sur "
        f"<code>{INTEGRATION_COMMIT[:7]}</code>, en release, une exécution par cas.</p>")
    add(f"<p class='alert'><strong>Portée analytique seulement.</strong> Le lanceur Cast3M sort en "
        f"code 77 sur chaque entrée : {badge('BLOCKED')}, aucun crédit d'oracle ni de "
        "compatibilité.</p>")
    add("<h3>Trois ensembles à ne pas confondre</h3>")
    add(table(["Ensemble", "Contenu", "Moteur", "Résultat"], [
        ["Corpus DYNE, 18 cas",
         f"{dyne['analytic']} analytiques et {dyne['negative']} négatifs",
         f"avant, après, <code>{INTEGRATION_COMMIT[:7]}</code>",
         f"sur <code>{INTEGRATION_COMMIT[:7]}</code> : {dyne['analytic']} dans la tolérance, "
         f"{dyne['negative']} refus avec le diagnostic prévu"],
        ["7 programmes d'origine de la revue",
         f"{len(DYNE_PROGRAMS)} calculs et {len(DYNE_REFUSED)} instabilités voulues",
         f"avant, après, <code>{INTEGRATION_COMMIT[:7]}</code>",
         "les lignes « après » du rejeu intégré sont identiques au relevé d'origine"],
        ["Régressions d'autres campagnes",
         f"W4 {dyne['w4'][0]} cas ({dyne['w4'][1]} valeurs), W5 {dyne['w5']} entrées, "
         f"changement de phase {dyne['phase']} cas",
         f"<code>{INTEGRATION_COMMIT[:7]}</code>",
         "verdicts relus dans les journaux, valeurs non rejugées ici ; aucun ne porte sur DYNE"],
    ]))

    add("<h3>Déplacements avant et après</h3>")
    add("<p>Une masse de 2⁻⁴⁰ (≈ 9,09·10⁻¹³ kg) en B, raideur 400 N/m, force 400 N en échelon, pas "
        "de 0,25 s. <code>first</code> et <code>simple-c</code> ont un amortissement C = 8 N·s/m, "
        "<code>simple</code> n'en a pas (C = 0). La référence est le schéma de Newmark (accélération "
        "moyenne) depuis le repos, calculé en 80 chiffres sans le moteur. Le générateur la retrouve "
        "à 1e-12 près par une seconde formulation "
        "(<a href='harness/analytical.py'>harness/analytical.py</a>). Elle n'est ni la solution "
        "continue en temps ni un résultat de Cast3M.</p>")
    add(figure("Figure 13. Déplacement UX en B après chaque pas. Trait : référence. Anneau : avant. "
               "Point : après, identique au rejeu intégré. Sans anneau, le moteur d'avant "
               "s'arrêtait sur une erreur.", dyne_figure(programs)))
    rows = []
    for p in programs:
        link = f"<a href='{DYNE_LINK}/original/{p['name']}.dgibi'><code>{p['name']}</code></a>"
        if p["refused"]:
            rows.append([link, "n/a", "refus attendu", f"code {p['avant']['code']}, instabilité",
                         f"code {p['apres']['code']}, instabilité", "identique", "n/a", "n/a"])
            continue
        old = p["avant"]["values"]
        for i, ref in enumerate(p["refs"]):
            new = p["apres"]["values"][i]
            rows.append([link, i + 1, num(ref, 6),
                         "erreur, aucun résultat" if old is None else num(old[i], 6),
                         num(new, 6), "identique",
                         "n/a" if old is None else num(abs(old[i] - ref)),
                         num(abs(new - ref))])
    add(table(["Programme", "Pas", "Référence (m)", "Avant (m)", "Après (m)",
               f"Rejeu {INTEGRATION_COMMIT[:7]}", "Écart avant (m)", "Écart après (m)"], rows,
              (1, 2, 3, 4, 6, 7)))
    add("<p>Ces programmes n'impriment que six chiffres. Les écarts de ce tableau contiennent "
        "l'arrondi d'affichage. Après correction, ils restent dans la tolérance du manifeste élargie "
        "de cet arrondi, sans mesurer l'erreur à 1e-8. "
        f"<a href='{ev}/original.tsv'>original.tsv</a>. Le défaut se voit sur <code>first</code> "
        "(un résultat faux avec code 0), sur les variantes amorties (arrêt en erreur), pas sur les "
        "variantes libres.</p>")

    add("<h3>Cas du corpus avec une masse de 2⁻⁴⁰</h3>")
    add(f"<p>Sur les {dyne['analytic']} cas analytiques ({len(metrics)} grandeurs : déplacements, "
        f"vitesses, réactions), le moteur d'avant ne rendait aucun résultat pour {len(missing)} "
        f"grandeurs, en donnait {len(off)} hors tolérance et {len(had) - len(off)} dans la "
        "tolérance. Après correction et au rejeu intégré, les "
        f"{len(metrics)} sont dans la tolérance. Règle : <code>|a-b| ≤ atol + "
        "rtol·max(|a|,|b|)</code>, atol = rtol = 1e-8 (atol = 1e-6 N pour les réactions), "
        "la précision à laquelle <code>DYNE</code> équilibre les forces d'un pas.</p>")
    rows = []
    for m in metrics:
        if m["case"] not in dyne["light"] or not m["name"].startswith("u"):
            continue
        ref, old = m["ref"]["value"], m["avant"]
        entry = dyne["entries"][m["case"]]
        damping = entry["parameters"]["C"]["value"]
        unknown, step = m["name"][1:].split("_")
        rows.append([
            f"<a href='{DYNE_LINK}/{entry['path']}'><code>{m['case']}</code></a><br>C = "
            + esc(" ; ".join(" ".join(num(x) for x in r) for r in damping)),
            f"u{unknown}, {step}", num(ref, 8),
            "aucun" if old is None else num(old, 8), num(m["apres"], 8),
            num(m["after_int"], 8),
            "n/a" if old is None else num(abs(old - ref)), num(abs(m["after_int"] - ref)),
            num(m["ref"]["atol"] + m["ref"]["rtol"] * max(abs(ref), abs(m["after_int"]))),
            "aucun" if old is None else
            "dans" if within(old, ref, m["ref"]) else "<strong>hors</strong>"])
    add(f"<details open><summary>{len(rows)} déplacements sur {len(dyne['light'])} cas</summary>")
    add("<p class='muted'>Grandeur : inconnue et pas. C est donné ligne par ligne. « aucun » : "
        "le moteur d'avant s'est arrêté sur une erreur.</p>")
    add('<div class="tight">' + table(
        ["Cas", "Grand.", "Réf. (m)", "Avant", "Après", INTEGRATION_COMMIT[:7], "Écart avant",
         "Écart rejeu", "Admis", "Avant"], rows, range(2, 9)) + "</div>")
    add("</details>")
    add("<p>Les cas <code>nd_skew_*</code> ont une masse presque singulière [[1+2⁻⁴⁰, 1], "
        "[1, 1+2⁻⁴⁰]] sur deux inconnues. <code>nd_light_and_heavy</code> réunit 2⁻⁴⁰ et 1 kg. "
        "<code>nd_massless_ramp</code> (masse nulle) et les cas ordinaires ne sont pas dans ce "
        "tableau.</p>")

    add("<h3>Limites de ce bilan DYNE</h3><ul>"
        "<li>Cas d'un ou deux degrés de liberté, écrits par le projet, une exécution chacun. Rien "
        "n'est déduit pour d'autres masses, pas, tailles ou chargements.</li>"
        "<li>Les essais ou tirages de la revue qui ne sont pas archivés ne sont ni comptés ni "
        "généralisés.</li>"
        "<li>Les moteurs « avant » et « après » ne sont identifiés par aucune empreinte de binaire "
        "dans le relevé. Seul le rejeu intégré en porte une, et il ne rejoue pas « avant ».</li>"
        "<li>Aucune compatibilité avec Cast3M : l'oracle est bloqué.</li></ul>")
    add(f"<p>Preuves : <a href='{ev}/corpus.tsv'>corpus.tsv</a>, "
        f"<a href='{ev}/original.tsv'>original.tsv</a>, <a href='{ev}/SHA256SUMS'>SHA256SUMS</a>, "
        f"<a href='report/evidence/inputs/{DYNE_MANIFEST}'>manifeste</a>, "
        f"<a href='{INTEGRATION_LINK}/PROVENANCE.md'>provenance du rejeu</a>, "
        f"<a href='{INTEGRATION_LINK}/{INTEGRATION_ARCHIVE}'>archive</a>.</p>")
    return out


def thermo_figure(series):
    """Force errors in newtons against the number of refinements, on a log scale."""
    width, height, left, right, top, bottom = 860, 330, 80, 260, 16, 48
    x = lambda k: left + (width - left - right) * k / 4
    y = lambda v: top + (height - top - bottom) * (5 - math.log10(v)) / 3
    body = []
    for v in (100, 1000, 10000, 100000):
        body.append(f'<line x1="{left}" y1="{y(v):.1f}" x2="{width - right}" y2="{y(v):.1f}" class="grid"/>')
        body.append(text(left - 8, y(v) + 4, f"{v} N", "end", "muted"))
    for k in range(5):
        body.append(text(x(k), height - bottom + 18, k, "middle", "muted"))
    body.append(text(x(2), height - 8, "nombre de raffinements depuis la première valeur",
                     "middle", "muted"))
    for (name, label, dash) in (("bar_quadratic_h2", "barre quadratique, h", ""),
                                ("sine_backward_euler_dt_n_end", "sinus, Δt", "7 4"),
                                ("sine_h2_dt4_n_end", "sinus, h avec Δt/h² fixe", "2 4")):
        s = next(s for s in series if s["name"] == name)
        points = " ".join(f"{x(k):.1f},{y(e):.1f}" for k, e in enumerate(s["errors"]))
        body.append(f'<polyline points="{points}" fill="none" class="whisker" stroke-dasharray="{dash}"/>')
        for k, e in enumerate(s["errors"]):
            body.append(f'<g><title>{esc(label)}, raffinement {k} : {num(e, 5)} N</title>'
                        f'<circle cx="{x(k):.1f}" cy="{y(e):.1f}" r="4.5" class="dot"/></g>')
        last = len(s["errors"]) - 1
        # The middle series ends where the bar line passes: its label goes underneath.
        below = 20 if name == "sine_h2_dt4_n_end" else 4
        body.append(text(x(last) + 10, y(s["errors"][last]) + below, label))
    return svg(width, height, "Erreur sur la force thermo-élastique selon le raffinement", body)


def render_thermo(thermo):
    out = []
    add = out.append
    cases, failed = thermo["cases"], thermo["failed"]
    results = f"{THERMO_LINK}/evidence/results.json"
    total = len(cases)
    add('<h2 id="thermo">Couplages thermo-mécaniques : état historique au commit '
        f'{THERMO_COMMIT[:7]}</h2>')
    add(f"<p class='alert'><strong>Bilan intermédiaire historique.</strong> Il décrit le moteur du "
        f"commit <code>{THERMO_COMMIT[:7]}</code> (arbre propre, binaire "
        f"<code>{THERMO_BINARY_SHA[:12]}…</code>), pas un état ultérieur. Rien n'est rejoué par ce "
        f"générateur. Comparaisons officielles à Cast3M : {total} sur {total} "
        f"{badge('BLOCKED')}, aucune compatibilité démontrée.</p>")
    add(f"<p><strong>{total - len(failed)}/{total}</strong> cas passent leurs assertions internes, "
        f"<strong>{len(failed)} échouent</strong> : "
        + ", ".join(f"<code>{c}</code>" for c in failed)
        + f". <strong>{thermo['passed']}/{thermo['measured']}</strong> valeurs mesurées sont dans la "
        "tolérance. Les deux cas arrêtés avant la fin ne produisent aucune valeur : ils ne sont pas "
        f"dans ces {thermo['measured']}.</p>")
    add(table(["Groupe", "Ce qui est vérifié", "Cas", "Échecs"],
              [[label, what, n, bad] for label, what, n, bad in thermo["groups"]], (2, 3)))
    add("<p>Comptes par groupe recalculés sur les enregistrements. Le tableau de la note de campagne "
        "donne 23 cas directs et 10 à températures calculées ; les identifiants en donnent 22 et 11. "
        "Le total de 48 et les échecs sont les mêmes.</p>")

    add("<h3>Les trois échecs</h3>")
    add("<p><code>p_history_tref50</code> : l'état initial n'est pas équilibré quand "
        "<code>TALPHA_REFERENCE</code> (50) diffère de la température de départ (20). Les rangs 1 à 8 "
        "sont dans la tolérance. La convention de Cast3M pour le rang 0 n'est pas connue ici.</p>")
    what = {"u0": "barre libre, déplacement au bout", "nfree0": "barre libre, force interne",
            "r0": "barre bloquée, réaction"}
    add(table(["Grandeur au rang 0", "Sens", "Moteur", "Référence", "Unité"],
              [[f"<code>{w['name']}</code>", what[w["name"]], num(w["value"], 6), num(w["ref"], 6),
                w["unit"]] for w in thermo["wrong"]], (2, 3)))
    add("<p><code>p_plastic</code> et <code>p_plastic_sub4</code> : barre bloquée parfaitement "
        "plastique avec un nœud libre. La contrainte atteint <code>SIGY</code> = 150 MPa à t = 1,25, "
        "puis <code>PASAPAS</code> s'arrête après ce seuil, faute de convergence. La solution existe "
        "(contrainte uniforme au seuil). La raideur tangente nulle au nœud intérieur est la cause "
        "probable : déduite, non instrumentée.</p>")
    add(table(["Cas", "Pas de calcul", "Arrêt entre t = 1,25 et, au plus"],
              [[f"<code>{s['case']}</code>", num(s["step"]),
                str(s["bound"]).replace(".", ",")] for s in thermo["stops"]], (1, 2)))
    add(f"<p>Ces bornes supérieures sont des temps sans unité physique. <code>results.json</code> "
        "conserve l'échec, pas l'instant : elles sont recalculées comme 1,25 + pas/2¹⁰, dix "
        f"découpages au plus au commit <code>{THERMO_COMMIT[:7]}</code>. La note en cite la première, "
        "tronquée (1,25097…). Les deux cas à un élément, ajoutés après la première mesure comme "
        "diagnostic, passent.</p>")

    add("<h3>Convergence thermo-élastique</h3>")
    add("<p>Références : formes closes et solveur 1D du générateur de cas, sans code commun avec le "
        "moteur. E = 200 GPa, ALPH = 1,2·10⁻⁵ K⁻¹, section 0,01 m² ; relaxation : "
        "r = π²/10 à t = 1 s. Les rapports sont ceux de deux erreurs successives.</p>")
    add(figure("Figure 14. Erreur absolue sur la force (N), échelle logarithmique. Trait plein : "
               "maillage de la barre quadratique. Tirets : pas de temps. Pointillé : maillage et pas "
               "de temps ensemble.", thermo_figure(thermo["convergence"])))
    rows = []
    for s in thermo["convergence"]:
        allowed = (f"≥ {num(s['low'])}" if s["high"] is None
                   else f"{num(s['low'])} à {num(s['high'])}")
        rows.append([esc(s["label"]), s["levels"], esc(s["target"]), s["unit"],
                     f"{num(s['errors'][0], 6)} → {num(s['errors'][-1], 6)}",
                     f"{fixed(min(s['ratios']), 2)} à {fixed(max(s['ratios']), 2)}", allowed])
    add('<div class="tight">' + table(
        ["Série", "Niveaux", "Référence", "Unité", "Erreur, premier → dernier", "Rapports observés",
         "Admis"], rows) + "</div>")

    add("<h3>Limites et statut</h3><ul>"
        "<li>Tolérances et invariants sont dits fixés avant la première mesure. L'historique Git ne "
        "démontre pas cette antériorité : <code>5e5b33f</code> est leur première trace, et des "
        "corrections y avaient déjà suivi une première mesure.</li>"
        "<li>Aucune promotion : "
        + " et ".join(f"<code>{i}</code>" for i in THERMO_ITEMS)
        + " restent <code>implemented_unverified</code>.</li>"
        "<li>Non couverts : route <code>THETA</code>/<code>THET</code>, retour mécanique vers "
        "thermique, reprise, contraintes initiales, propriétés dépendant de la température, coques, "
        "orthotropie, axisymétrie, grands déplacements.</li>"
        f"<li>Aucune extrapolation à d'autres maillages, pas, lois ou chargements. Les listings bruts "
        "ne sont pas archivés.</li></ul>")
    add(f"<p>Preuves : <a href='{results}'>results.json</a>, "
        f"<a href='{THERMO_LINK}/manifest.json'>manifeste et tolérances</a>, "
        f"<a href='{THERMO_NOTE_LINK}'>note de campagne</a>.</p>")
    return out


HHT_GRIDS = {"uni": "pas égaux", "alt": "alternés h, 2h"}


def hht_alpha(value):
    return "-1/3" if math.isclose(value, -1 / 3) else num(value)


def hht_figure(series):
    """Error on the speed of the three-unknown bar against the number of steps."""
    width, height, left, right, top, bottom = 860, 330, 80, 220, 16, 48
    chosen = [s for s in series if s["unknowns"] == 3]
    logs = [math.log10(e[1]) for s in chosen for e in s["errors"]]
    low, high = math.floor(min(logs)), math.ceil(max(logs))
    x = lambda k: left + (width - left - right) * k / 3
    y = lambda v: top + (height - top - bottom) * (high - math.log10(v)) / (high - low)
    body = []
    for power in range(low, high + 1):
        at = y(10.0**power)
        body.append(f'<line x1="{left}" y1="{at:.1f}" x2="{width - right}" y2="{at:.1f}" class="grid"/>')
        body.append(text(left - 8, at + 4, f"1e{power}", "end", "muted"))
    for k, steps in enumerate(chosen[0]["steps"]):
        body.append(text(x(k), height - bottom + 18, steps, "middle", "muted"))
    body.append(text(x(1.5), height - 8, "nombre de pas jusqu'à t = 0,75 s", "middle", "muted"))
    ends = []
    for s, dash in zip(chosen, ("", "7 4", "2 4", "10 3 2 3")):
        label = f"α = {hht_alpha(s['alpha'])}, {HHT_GRIDS[s['grid']]}"
        points = " ".join(f"{x(k):.1f},{y(e[1]):.1f}" for k, e in enumerate(s["errors"]))
        body.append(f'<polyline points="{points}" fill="none" class="whisker" stroke-dasharray="{dash}"/>')
        for k, e in enumerate(s["errors"]):
            body.append(f'<g><title>{esc(label)}, {s["steps"][k]} pas : {num(e[1], 5)} m/s</title>'
                        f'<circle cx="{x(k):.1f}" cy="{y(e[1]):.1f}" r="4.5" class="dot"/></g>')
        ends.append([y(s["errors"][-1][1]), label])
    # Keep the labels at the right end apart.
    previous = -math.inf
    for at, label in sorted(ends):
        previous = max(at, previous + 16)
        body.append(text(x(3) + 10, previous + 4, label))
    return svg(width, height, "Erreur HHT sur la vitesse selon le nombre de pas", body)


def render_hht(hht, inventory):
    out = []
    add = out.append
    total = hht["scalar"] + hht["coupled"]
    add('<h2 id="hht">Schéma HHT-α : contrôle analytique du cas linéaire</h2>')
    add(f"<p class='alert'><strong>Contrôle analytique, pas de compatibilité.</strong> Les {total} "
        f"comparaisons à Cast3M sont {badge('BLOCKED')} (code 77). <code>HHT_ALPHA</code> est le nom "
        "que ce moteur lit : rien n'établit que Cast3M lise cette syntaxe. Aucun cas n'est rejoué par "
        "ce générateur.</p>")
    add("<p>Trois objets distincts sont nommés ci-dessous. Le <strong>moteur</strong> : ses valeurs "
        "archivées (une inconnue) ou ses verdicts (trois inconnues, dont les valeurs brutes ne sont pas "
        "archivées). Le <strong>schéma discret</strong> : des références calculées par deux "
        "résolutions sans code commun. La <strong>solution continue</strong> : forme close ou "
        "exponentielle de matrice. Le schéma vérifié est <code>M a1 + (1+α)(C v1 + K u1) − α(C v0 + "
        "K u0) = (1+α)F1 − αF0</code>, β = (1−α)²/4, γ = 1/2−α, α dans [−1/3, 0].</p>")
    add(table(["Campagne", "Inconnues libres", "Entrées", "Calculées", "Refus", "Commit du moteur",
               "Pire part de la tolérance"],
              [["<code>corpus/hht</code>", 1, hht["scalar"], hht["scalar"] - hht["scalar_refused"],
                hht["scalar_refused"], f"<code>{HHT_COMMITS['scalar'][:7]}</code>",
                num(hht["scalar_worst"], 2)],
               ["<code>corpus/hht-coupled</code>", 3, hht["coupled"],
                hht["coupled"] - hht["coupled_refused"], hht["coupled_refused"],
                f"<code>{HHT_COMMITS['coupled'][:7]}</code>", num(hht["coupled_worst"], 2)]],
              (1, 2, 3, 4, 6)))
    add(f"<p>Binaire <code>{HHT_BINARY_SHA[:12]}…</code> pour les deux. Avec une inconnue, "
        "α = 0, <code>NEWMARK_BETA 0.25</code> + <code>GAMMA 0.5</code> et l'absence de réglage donnent "
        "les mêmes valeurs archivées. Les refus portent sur α hors de l'intervalle, un mot, α avec "
        "β ou γ, et des <code>TEMPS_CALCULES</code> répétés, décroissants ou sans instant après "
        f"0. L'inventaire passe à {inventory['analytical']}/{inventory['total']} : "
        "<code>dynamics.HHT</code> est vérifié analytiquement pour ce schéma linéaire à 1 et 3 "
        "inconnues seulement.</p>")

    add("<h3>Ordres de convergence vers la solution continue</h3>")
    add("<p>Ordre = log₂ du rapport de deux erreurs successives, pour les trois raffinements dans "
        "l'ordre. Une inconnue : valeurs du moteur, t = 0,5 s, 32 à 256 pas. Trois inconnues : "
        "références du schéma que le moteur suit à "
        f"{num(hht['refined_worst'], 2)} de la tolérance au pire, t = 0,75 s, 64 à 512 pas, écart "
        "maximal sur les trois nœuds. <code>a</code> et <code>r</code> sont comparés à t, puis à "
        "t + αh, h étant le dernier pas.</p>")
    rows = []
    for s in hht["convergence"]:
        cells = [" · ".join(fixed(o[i], 2) for o in s["orders"]) for i in range(len(s["errors"][0]))]
        rows.append([s["unknowns"], hht_alpha(s["alpha"]), HHT_GRIDS[s["grid"]], *cells,
                     *["—"] * (6 - len(cells))])
    add('<div class="tight">' + table(["Inconnues", "α", "Grille", "u", "v", "a à t", "a à t+αh",
                                       "r à t", "r à t+αh"], rows, range(3, 9)) + "</div>")
    add(figure("Figure 15. Erreur absolue maximale sur la vitesse (m/s) des trois nœuds, échelle "
               "logarithmique, références du schéma discret contre solution continue.",
               hht_figure(hht["convergence"])))
    add("<p>Jusqu'à 512 pas, les pas alternés avec α &lt; 0 ne sont pas au régime asymptotique, et "
        "<code>r</code> est irrégulier. La note <a href='docs/hht-coupled.md'>hht-coupled.md</a> "
        "donne les ordres suivants, mesurés sur les seules références jusqu'à 8192 paires de pas. Le "
        "moteur n'a pas été exécuté au-delà de 512 pas et ce tableau n'est pas recalculé ici.</p>")
    add(table(["Grille", "α", "u, v", "a à t", "a et r à t + αh"],
              [[esc(c) for c in row] for row in hht["note_orders"]]))
    add("<p>À pas égaux, α &lt; 0 rapporte <code>a</code> et la réaction à t + αh. À pas alternés "
        "h, 2h, le schéma à β et γ constants perd un ordre et le décalage de date ne le rend pas. "
        "α = 0 reste d'ordre 2 sur les deux grilles. C'est le comportement du schéma, que le moteur "
        "suit sur les grilles rejouées.</p>")

    light = hht["light"]
    add("<h3>Limites à masse faible</h3>")
    add("<p>Une inconnue, k = 400, c = 8, force constante de 400 N, départ au repos, h = 0,25. "
        "Valeurs du moteur au premier pas pour m = 2⁻⁴⁰.</p>")
    add(table(["α", "u₁ (m)", "v₁ (m/s)", "m·a₁ (N)"],
              [[hht_alpha(e["alpha"]), num(e["u"], 4), num(e["v"], 4), num(e["m"] * e["a"], 4)]
               for e in light["engine"]], range(4)))
    add("<p>Schéma discret, quand m tend vers 0 à pas et rang fixés : avec α = 0, u et v restent "
        "bornés et a diverge comme (−1)ⁿ R0/m ; avec α &lt; 0 et c &gt; 0, u, v et a divergent au "
        "premier pas, sans règle générale ensuite (des annulations existent pour des α exacts). "
        "Sans amortissement et α &lt; 0, u reste borné, v diverge à tout rang et a sauf un α "
        "exceptionnel par rang n ≥ 2. Ces énoncés sont des contrôles analytiques "
        "(<a href='docs/hht.md'>hht.md</a>) : le moteur n'a été comparé qu'à m = 2⁻⁴⁰, h = 0,25. "
        f"Sans amortissement et α = −0,1, il donne u₁ = {num(light['free'], 4)} m.</p>")
    add(table(["h (s), α = −0,1", "u₁ du schéma, m = 2⁻⁴⁰", "Solution continue sans masse"],
              [[num(s["h"]), num(s["scheme"], 3), num(s["continuous"], 3)] for s in light["steps"]],
              (0, 1, 2)))
    add("<p>Pour α = 0, la référence trapézoïdale sans masse n'est pas non plus la solution "
        "continue.</p>")
    add(table(["v₁ à c = 8, h = 0,25, α = 0", "m/s"],
              [["moteur HHT, m = 2⁻⁴⁰", fixed(light["engine"][0]["v"], 4)],
               ["référence trapézoïdale sans masse", fixed(light["trapezoidal"], 4)],
               ["solution continue sans masse", num(light["continuous_v"], 4)]], (1,)))

    saved = hht["saved"]
    add("<h3>Une sortie demandée hors grille ajoute un pas, sauf à 1e-9 relatif au plus</h3>")
    add("<p>Comportement de ce moteur : un instant de <code>TEMPS_SAUVES</code> entre deux instants "
        "calculés, ou après le dernier, devient un instant calculé de plus. À "
        "<code>1e-9</code> relatif au plus d'un instant déjà calculé, il est confondu avec lui : "
        f"2⁻³⁶ s après un instant calculé laisse {saved['counts']['merged']} instants, "
        f"2⁻²⁴ s en donne {saved['counts']['sliver']}. Écarts à t = 0,5 s sur la grille irrégulière "
        "de la barre à trois inconnues, calculés sur les références du schéma, entre la grille avec "
        "et sans cet instant : u et a au nœud D, réaction r au nœud A. Ce sont des écarts entre deux "
        "grilles, pas des erreurs du moteur.</p>")
    add(table(["Instant ajouté", "α", "écart u<sub>D</sub> (m)", "écart a<sub>D</sub> (m/s²)",
               "a<sub>D</sub> sans ajout", "écart r<sub>A</sub> (N)", "r<sub>A</sub> sans ajout"],
              [[r["label"], hht_alpha(r["alpha"]), num(r["gap"][0], 2), num(r["gap"][1], 3),
                num(r["base"][1], 4), num(r["gap"][2], 3), num(r["base"][2], 4)]
               for r in saved["rows"]], range(1, 7)))
    sliver = saved["rows"][1]
    add(f"<p>À α = −0,1, le pas ajouté de 60 ns déplace l'accélération de "
        f"{fixed(100 * abs(sliver['gap'][1] / sliver['base'][1]), 2)} %. Le moteur suit la référence "
        f"de cette grille à {num(saved['share'], 2)} de la tolérance, contre "
        f"{num(saved['others'], 2)} au pire sur les autres cas couplés. Des pas plus courts ne sont "
        "pas couverts.</p>")

    add("<h3>Échecs initiaux et réserves</h3><ul>"
        f"<li>Première exécution couplée (<code>{HHT_COMMITS['coupled_first'][:7]}</code>) : "
        f"{hht['lost']} cas calculés en <code>FAIL</code>, « metric missing ». Les noms de métriques "
        "avaient des majuscules (<code>uB_0</code>) que le harnais lit en minuscules. Le relevé est "
        "<a href='corpus/hht-coupled/evidence/run1-metric-names.tsv'>conservé</a> ; "
        "<a href='corpus/hht-coupled/evidence/run2.tsv'>le suivant</a> est celui compté ici.</li>"
        "<li>La note couplée rapporte aussi qu'avant toute exécution du moteur, la seconde référence a "
        "révélé une réaction calculée avec les prédicteurs, corrigée avant <code>af6a081</code>.</li>"
        "<li>Les notes disent les tolérances fixées avant le moteur (<code>c6445bd</code>, "
        "<code>af6a081</code>). Ce générateur ne lit pas Git et ne vérifie pas cette antériorité.</li>"
        "<li>Les notes sont datées de leur rédaction : la note couplée dit le travail scalaire « en "
        "revue, non intégré », la note scalaire dit non couverts les inconnues multiples et les pas "
        "variables. Le scalaire est depuis intégré et la seconde campagne couvre ces deux points, "
        "pour le seul cas linéaire.</li>"
        "<li>Non couverts : non-linéarités, contact, pas coupés faute de convergence, vitesses "
        "imposées, <code>DYNE</code>, autres tailles. Hors dynamique, <code>HHT_ALPHA</code> est "
        "ignoré sans avertissement (constat de la note).</li></ul>")
    add(f"<p>Preuves : <a href='{HHT_SCALAR}/evidence/results.tsv'>valeurs à une inconnue</a>, "
        f"<a href='{HHT_SCALAR}/evidence/PROVENANCE.md'>provenance</a>, "
        f"<a href='{HHT_SCALAR}/manifest.json'>manifeste</a>, "
        f"<a href='{HHT_COUPLED}/manifest.json'>manifeste couplé</a>, "
        f"<a href='{HHT_NOTE}'>note scalaire</a>, <a href='{HHT_COUPLED_NOTE}'>note couplée</a>, "
        f"<a href='report/evidence/inputs/{INVENTORY_HHT}'>inventaire après ce contrôle</a>.</p>")
    return out


def render_coverage(data):
    now, inventory = data["inventory"]["now"], data["inventory"]
    notices = inventory["notices"]
    out = []
    add = out.append
    statuses = ("verified_analytical", "verified_oracle", "implemented_unverified", "not_implemented")

    def totals(coverage):
        total = collections.Counter()
        for count in coverage.values():
            need(set(count) <= set(statuses), f"statut d'inventaire non affiché : {set(count)}")
            total += count
        return total

    total, before = totals(now), totals(data["coverage"])
    n = sum(total.values())
    add('<h2 id="couverture">Couverture historique : inventaire déclaré</h2>')
    add(f"<p class='alert'>Inventaire du commit <code>{W5_COMMIT[:7]}</code>. Ses statuts "
        "viennent des preuves qu'il cite, pas d'une mesure de ce bilan. « Vérifié "
        "analytiquement » n'est pas une compatibilité avec Cast3M.</p>")
    add(f"<p>Sur {n} éléments : {total['verified_analytical']} vérifiés analytiquement "
        f"({fixed(100 * total['verified_analytical'] / n, 1)} %), "
        f"{total['implemented_unverified']} implémentés non vérifiés, "
        f"{total['not_implemented']} non implémentés, {total['verified_oracle']} vérifiés par "
        "Cast3M.</p>")
    add(f"<p>L'instantané historique <code>{INVENTORY_COMMIT[:7]}</code>, inchangé, donnait "
        f"{before['verified_analytical']} vérifiés analytiquement, "
        f"{before['implemented_unverified']} non vérifiés et {before['not_implemented']} non "
        "implémentés ; les cas W4, ajoutés après, ne l'ont pas modifié. Statuts changés depuis : "
        + ", ".join(f"<code>{esc(x)}</code>" for x in inventory["changed"])
        + " (Gibiane écrit <code>TE10</code> pour <code>TET10</code>).</p>")
    add('<p class="legend"><span class="key verified"></span>vérifié analytiquement '
        '<span class="key unverified"></span>implémenté non vérifié '
        '<span class="key missing"></span>non implémenté</p>')
    rows = [(d, [("verified", c["verified_analytical"], "vérifiés analytiquement"),
                 ("unverified", c["implemented_unverified"], "implémentés non vérifiés"),
                 ("missing", c["not_implemented"], "non implémentés")])
            for d, c in now.items()]
    after, latest = data["inventory_phase"], data["inventory_hht"]
    add(f"<p>Les tableaux ci-dessous restent ceux du commit <code>{W5_COMMIT[:7]}</code>. Depuis, "
        "<code>thermal.phase-change</code> a changé "
        f"(<a href='#phase'>rejeu isotherme</a>) : {after['analytical']}/{after['total']}, puis "
        "<code>dynamics.HHT</code> (<a href='#hht'>cas linéaire</a>) : "
        f"{latest['analytical']}/{latest['total']}.</p>")
    add(figure(f"Figure 8. Éléments par domaine au commit {W5_COMMIT[:7]}, tous conservés au "
               "dénominateur.",
               stacked_bars(rows, "Couverture par domaine")))
    add(table(["Domaine", "Total", "Vérifiés (analytique)", "Vérifiés (Cast3M)", "Non vérifiés",
               "Non implémentés"],
              [[f"<code>{d}</code>", sum(c.values()), c["verified_analytical"], c["verified_oracle"],
                c["implemented_unverified"], c["not_implemented"]]
               for d, c in now.items()], range(1, 6)))
    add(f"<p>Instantanés avec leurs preuves déclarées : "
        f"<a href='report/evidence/inputs/{INVENTORY_NOW}'>inventaire {W5_COMMIT[:7]}</a>, "
        f"<a href='report/evidence/inputs/{INVENTORY}'>inventaire {INVENTORY_COMMIT[:7]}</a>.</p>")

    match = notices["v1_items_by_match"]
    add("<h3>Notices publiques : liste partielle</h3>")
    add(f"<p>{notices['observed_notice_names']} noms de notices vus dans des liens de résultats "
        f"de recherche, dont {notices['observed_notice_names_without_v1_candidate']} sans élément "
        f"candidat dans l'inventaire, et {notices['observed_procedure_pages']} pages de "
        f"procédures. Côté inventaire : {match['name_match']} éléments sur {n} ont une notice de "
        "même nom. Le nombre total de notices officielles est inconnu. Aucune page n'a été "
        "ouverte : ces noms ne donnent ni taux de couverture de Cast3M, ni crédit de "
        "compatibilité, et aucune extrapolation n'en est tirée. "
        f"<a href='report/evidence/inputs/{NOTICES}'>Instantané des notices</a>.</p>")
    return out


def render(data):
    cases, suites = data["cases"], data["suites"]
    analytic = [c for c in cases if not c["negative"]]
    negative = [c for c in cases if c["negative"]]
    metrics = [(c, m) for c in analytic for m in c["metrics"]]
    worst_case, worst = max(metrics, key=lambda p: p[1]["ratio"])
    times = [c["time"]["med"] for c in cases]
    rss = [c["rss"]["med"] / 1024 for c in cases]
    raw = f"report/evidence/{READABLE}"
    env = data["env"]
    groups = collections.defaultdict(list)
    for c in analytic:
        groups[c["sha"]].append(f"{c['suite']}/{c['id']}")
    twins = "; ".join(" = ".join(g) for g in groups.values() if len(g) > 1)
    final = data["final"]
    out = []
    add = out.append

    add(f"""<!DOCTYPE html>
<html lang="fr">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Gibiane en Rust : synthèse et preuves</title>
<style>{CSS}</style>
</head>
<body>
<main>
<h1>Gibiane en Rust : synthèse et preuves</h1>
<p>Successeur indépendant et libre, écrit en Rust, visant la compatibilité avec Cast3M et le
langage Gibiane. Le moteur passe ses propres vérifications sur {final["totals"]["cases"]} cas, refus attendus compris.
<strong>Aucun résultat n'a encore été comparé au vrai Cast3M</strong> : l'objectif reste ouvert.</p>
<div class="tiles">
<div><b>{final["totals"]["engine_pass"]}/{final["totals"]["cases"]}</b><span>cas conformes au commit {FINAL_COMMIT[:7]}, {final["totals"]["distinct_input_sha256"]} entrées distinctes</span></div>
<div><b>{grouped(final["totals"]["values_pass"])}</b><span>valeurs sur {grouped(final["totals"]["values_checked"])} conformes à leur référence</span></div>
<div><b>{FINAL_COVERAGE[0]}/{data["inventory_final"]["total"]}</b><span>éléments de l'inventaire vérifiés analytiquement</span></div>
<div><b>0/{final["totals"]["cases"]}</b><span>cas comparés à Cast3M (BLOQUÉ, code 77)</span></div>
</div>
<nav><a href="#synthese">Synthèse</a> <a href="#corpus-unifies">Corpus</a>
<a href="#couverture-finale">Couverture</a> <a href="#ecarts">Écarts restants</a>
<a href="#bancs-final">Bancs</a> <a href="#tracabilite">Limites et reproduction</a>
<a href="#activer-cast3m">Activer Cast3M</a> <a href="#historique">Campagnes historiques</a></nav>
""")
    out += render_final(final, data["final_bench"], data["inventory_final"])
    add(f"""<h2 id="historique">Campagnes historiques</h2>
<p>Tout ce qui suit garde les nombres et les limites du commit indiqué. Rien n'est à additionner
avec la <a href="#synthese">synthèse</a>, qui donne l'état courant.</p>
<p class="muted">Dix campagnes distinctes, {ENGINE_VERSION} : W3 au commit
<code>{COMMIT[:7]}</code>, W4 au commit <code>{W4_COMMITS["rerun/"][:7]}</code>, W5 au commit
<code>{W5_COMMIT[:7]}</code>, scaling-analytical au commit <code>{SCALING_COMMIT[:7]}</code>,
mesures répétées (protocole 1.2) au commit <code>{BENCH_COMMIT[:7]}</code>, changement de phase
au commit <code>{PHASE_COMMIT[:7]}</code>, <code>DYNE</code> à masses très petites, rejoué sur
<code>{INTEGRATION_COMMIT[:7]}</code>, et couplages thermo-mécaniques, état historique au commit
<code>{THERMO_COMMIT[:7]}</code>, puis HHT-α linéaire à une inconnue
(<code>{HHT_COMMITS["scalar"][:7]}</code>) et à trois inconnues (<code>{HHT_COMMITS["coupled"][:7]}</code>).
Page générée hors ligne par <a href="report/build.py">report/build.py</a>.</p>
<p class="alert"><strong>Aucune compatibilité avec Cast3M n'est démontrée.</strong>
Cast3M n'est pas installé. Les comparaisons des {len(cases)} cas W3, {len(data["w4"]["cases"])} cas
W4, {len(data["w5"]["cases"])} entrées W5, {len(data["scaling"]["cases"])} cas scaling et {len(data["phase"]["cases"])} cas de changement de phase et {len(data["thermo"]["cases"])} cas thermo-mécaniques sont {badge("BLOCKED")}, comme les
{data["hht"]["scalar"]} et {data["hht"]["coupled"]} entrées HHT-α.
Aucun résultat de performance comparatif n'est présenté : les
<a href="#bancs">mesures répétées</a> ne donnent que des temps et une mémoire Rust.</p>
<div class="tiles">
<div><b>{len(analytic)}/{len(analytic)}</b><span>cas analytiques conformes à leur formule de référence, pour {len(groups)} entrées distinctes</span></div>
<div><b>{len(negative)}/{len(negative)}</b><span>cas négatifs refusés, dont un diagnostic inadapté</span></div>
<div><b>{len(cases) * REPEATS}</b><span>exécutions W3 du harnais ({len(cases)} cas, {REPEATS} répétitions)</span></div>
<div><b>0/{len(cases)}</b><span>comparaisons W3 à Cast3M effectuées</span></div>
<div><b>{len(data["w4"]["values"])}</b><span>valeurs W4 conformes à leur formule, sur {len(data["w4"]["cases"])} cas</span></div>
<div><b>{len(data["w4"]["witnesses"])}</b><span>sensibilités W4 à un paramètre observées</span></div>
<div><b>{len(data["w5"]["cases"])}/{len(data["w5"]["cases"])}</b><span>entrées W5 au résultat attendu, un refus compris</span></div>
<div><b>{data["inventory_hht"]["analytical"]}/{data["inventory_hht"]["total"]}</b><span>éléments de l'inventaire vérifiés analytiquement, {data["inventory_hht"]["oracle"]} par Cast3M</span></div>
<div><b>{len(data["phase"]["cases"])}/{len(data["phase"]["cases"])}</b><span>cas de changement de phase isotherme au résultat attendu, {sum(c["negative"] for c in data["phase"]["cases"])} refus compris</span></div>
<div><b>{data["dyne"]["analytic"]}+{data["dyne"]["negative"]}</b><span>cas DYNE analytiques et négatifs conformes sur {INTEGRATION_COMMIT[:7]}</span></div>
<div><b>{len(data["scaling"]["cases"])}/{len(data["scaling"]["cases"])}</b><span>cas scaling conformes à leurs formules, {len(data["scaling"]["values"])} valeurs, un essai chacun</span></div>
<div><b>{data["hht"]["scalar"]}+{data["hht"]["coupled"]}</b><span>entrées HHT-α à une et trois inconnues au résultat attendu, {data["hht"]["scalar_refused"]} et {data["hht"]["coupled_refused"]} refus compris</span></div>
<div><b>{len(data["thermo"]["cases"]) - len(data["thermo"]["failed"])}/{len(data["thermo"]["cases"])}</b><span>cas thermo-mécaniques aux assertions internes au commit {THERMO_COMMIT[:7]}, {len(data["thermo"]["failed"])} en échec</span></div>
</div>
<nav><a href="#portee">Portée</a> <a href="#methode">Méthode</a> <a href="#resultats">Résultats</a>
<a href="#erreurs">Erreurs numériques</a> <a href="#negatifs">Cas négatifs</a>
<a href="#mesures">Temps et mémoire</a> <a href="#w4">Campagne W4</a> <a href="#w5">Campagne W5</a>
<a href="#scaling">Montée en taille</a> <a href="#bancs">Mesures protocole 1.2</a> <a href="#phase">Changement de phase</a> <a href="#dyne">DYNE Newmark</a> <a href="#thermo">Thermo-mécanique</a> <a href="#hht">HHT-α</a> <a href="#ensuite">Corrections ultérieures</a> <a href="#couverture">Couverture</a>
<a href="#limites">Limites</a> <a href="#preuves">Preuves</a></nav>
""")

    add('<h2 id="portee">Portée de la preuve</h2>')
    add("<p>Ce bilan établit que, sur ces entrées et sur cette machine, le moteur analyse et "
        "exécute les scripts, retrouve les formules analytiques dans les tolérances données et "
        "refuse les scripts fautifs. Les scripts et les formules sont écrits par le projet. "
        "Ils n'établissent ni le comportement de Cast3M, ni la validité hors de ces cas.</p>")
    add(f"<p>Les {len(analytic)} cas analytiques ne sont pas indépendants : ils couvrent "
        f"{len(groups)} entrées distinctes. Doublons octet pour octet : {esc(twins)}.</p>")

    add("<p>Les sections Méthode à Temps et mémoire portent sur la seule campagne W3. "
        "Les campagnes <a href='#w4'>W4</a>, <a href='#w5'>W5</a> et "
        "<a href='#scaling'>scaling-analytical</a> sont présentées ensuite, puis les "
        "<a href='#bancs'>mesures répétées au protocole 1.2</a> et le "
        "<a href='#phase'>changement de phase isotherme</a> et "
        "<a href='#dyne'>DYNE à masses très petites</a>, l'état historique des "
        "<a href='#thermo'>couplages thermo-mécaniques</a> et le "
        "<a href='#hht'>schéma HHT-α linéaire</a>.</p>")

    add('<h2 id="methode">Méthode</h2>')
    add("<p>Le harnais distingue cinq étapes et ne compte jamais une exécution comme une "
        "compatibilité. La règle numérique est <code>|a-b| ≤ atol + rtol·max(|a|,|b|)</code>. "
        f"Chaque cas est exécuté {REPEATS} fois. Une première passe séparée a appelé le lanceur "
        f"Cast3M sur les {len(cases)} entrées avant toute exécution du moteur : le harnais, lui, "
        "lance le moteur avant l'oracle à l'intérieur d'un cas.</p>")
    add(table(["Élément", "Valeur"], [
        ["Commit / arbre", f"<code>{COMMIT}</code><br><code>{TREE}</code>"],
        ["Empreinte du binaire", f"<code>{BINARY_SHA}</code>"],
        ["Outils", "<br>".join(esc(env[i]) for i in (5, 6)) + f"<br>{esc(env[13])}"],
        ["Machine", "<br>".join(esc(" ".join(line.split())) for line in env
                                if line.startswith(("Linux", "Model name", "CPU(s):", "Mem:")))],
        ["Charge système (1 min)",
         f"{num(min(data['loads']), 4)} à {num(max(data['loads']), 4)} aux relevés de début et de fin "
         f"des suites ; 9 à 18 sur toute la vérification (<a href='{raw}/REPORT.md'>REPORT.md</a>)"],
        ["Tests du même commit",
         f"{data['rust_passed']} tests Rust réussis, {data['rust_failed']} en échec "
         f"(<a href='{raw}/checks/test.log'>journal</a>) ; {data['harness_tests']} tests du harnais "
         f"réussis (<a href='{raw}/checks/harness-unittest.log'>journal</a>) ; "
         f"<a href='{raw}/checks/fmt.log'>fmt</a>, <a href='{raw}/checks/clippy.log'>clippy</a>, "
         f"<a href='{raw}/checks/release.log'>build release</a>"],
    ]))

    add('<h2 id="resultats">Résultats</h2>')
    stage_rows = []
    for stage, name in zip(STAGES, STAGE_FR):
        count = collections.Counter(c["stages"][stage] for c in cases)
        stage_rows.append((name, [("pass", count["PASS"], "PASS"), ("fail", count["FAIL"], "FAIL"),
                                  ("blocked", count["BLOCKED"], "BLOCKED")]))
    add('<p class="legend"><span class="key pass"></span>✓ PASS <span class="key fail"></span>✗ FAIL '
        '<span class="key blocked"></span>⏸ BLOCKED</p>')
    add(figure(f"Figure 1. Statut des {len(cases)} cas à chaque étape. Le seul FAIL à l'analyse est "
               "le rejet attendu de <code>neg_syntax_missing_semi</code>.",
               stacked_bars(stage_rows, "Statuts par étape")))
    for suite, info in suites.items():
        rows = []
        for c in (c for c in cases if c["suite"] == suite):
            rows.append([f"<a href='{info['corpus']}/{c['path']}'><code>{esc(c['id'])}</code></a>",
                         f"<code title='{c['sha']}'>{c['sha'][:12]}</code>"]
                        + [badge(c["stages"][s]) for s in STAGES])
        add(f"<h3>Suite {suite} ({info['count']} cas)</h3>")
        add(table(["Cas", "SHA256 de l'entrée", *STAGE_FR], rows))
    add(f"<p>Les liens des cas pointent vers le corpus du dépôt. Les octets exacts exécutés sont "
        f"dans <a href='report/evidence/{ARCHIVE}'>l'archive</a> et leur empreinte est vérifiée.</p>")

    add('<h2 id="erreurs">Erreurs numériques et tolérances</h2>')
    add(f"<p>{len(metrics)} grandeurs sur {len(analytic)} cas, identiques sur les {REPEATS} "
        f"répétitions. Le plus grand rapport écart/tolérance est {num(worst['ratio'])} "
        f"(<code>{esc(worst_case['id'])}</code>, <code>{esc(worst['name'])}</code>). "
        "Un rapport de 1 atteindrait la limite.</p>")
    floor = 1e-12
    scale = lambda v: (math.log10(max(v, floor)) + 12) / 12
    rows = []
    for c in analytic:
        ratios = [m["ratio"] for m in c["metrics"]]
        lo, hi = min(ratios), max(ratios)
        rows.append((f"{c['suite']}/{c['id']}", lo, hi, hi,
                     f"{c['id']} : écart/tolérance de {num(lo)} à {num(hi)}"))
    add(figure("Figure 2. Écart rapporté à la tolérance, échelle logarithmique. Le point est la pire "
               "grandeur du cas, le trait va jusqu'à la meilleure. Les valeurs sous 10⁻¹², zéro "
               "compris, sont placées au bord gauche.",
               dot_plot(rows, "Écart sur tolérance par cas", [10.0 ** e for e in range(-12, 1, 2)],
                        scale, lambda t: "1" if t == 1 else f"1e{round(math.log10(t))}")))
    for suite in suites:
        rows = [[f"<code>{esc(c['id'])}</code>", f"<code>{esc(m['name'])}</code>",
                 num(m["engine"], 12), num(m["ref"], 12), num(m["diff"]),
                 "n/a" if m["rel"] is None else num(m["rel"]), num(m["atol"]), num(m["rtol"]),
                 num(m["ratio"])]
                for c, m in metrics if c["suite"] == suite]
        if rows:
            add(f"<details><summary>Suite {suite} : {len(rows)} grandeurs</summary>")
            add(table(["Cas", "Grandeur", "Moteur", "Référence", "Écart absolu", "Écart relatif",
                       "atol", "rtol", "Écart / tolérance"], rows, range(2, 9)))
            add("</details>")
    add("<p>Les unités et les formules de référence sont dans les manifestes : "
        + ", ".join(f"<a href='report/evidence/inputs/{s}-manifest.json'>{s}</a>" for s in suites)
        + ".</p>")

    add('<h2 id="negatifs">Cas négatifs</h2>')
    add("<p>Refus attendu avec code de sortie 1, observé sur les 5 répétitions. Le harnais vérifie "
        "le refus, pas la pertinence du message.</p>")
    rows = []
    for c in negative:
        verdict = "Refus observé"
        if c["id"] == "neg_unknown_operator":
            verdict = ("<strong>Diagnostic inadapté</strong> : le message parle d'un opérande en trop. "
                       "Il ne montre pas qu'un opérateur inconnu est nommé comme tel.")
        elif c["id"] == "neg_syntax_missing_semi":
            verdict = "Refus observé dès l'analyse (FAIL d'analyse attendu)"
        rows.append([f"<a href='corpus/negative-cases/{c['path']}'><code>{esc(c['id'])}</code></a>",
                     f"<code>{esc(c['category'])}</code>",
                     "<br>".join(f"<code>{esc(line)}</code>" for line in c["diagnostic"]), verdict])
    add(table(["Cas", "Erreur visée", "Message observé", "Lecture"], rows))

    add('<h2 id="mesures">Temps et mémoire</h2>')
    add(f"<p class='alert'>Machine partagée et chargée. Durées murales d'un processus complet et pic "
        f"de mémoire résidente (RSS), {REPEATS} répétitions par cas. Ce ne sont pas des bancs de "
        "performance : aucun classement, aucune comparaison à Cast3M, aucune extrapolation à des "
        "modèles plus grands.</p>")
    add(f"<p>Médianes par cas : {fixed(min(times), 1)} à {fixed(max(times), 1)} ms, "
        f"{fixed(min(rss), 1)} à {fixed(max(rss), 1)} MiB.</p>")
    add(figure("Figure 3. Durée murale par cas : médiane (point), minimum et maximum (trait).",
               measure_figure(cases, "time", "ms", "Durée par cas", 2)))
    add(figure("Figure 4. Pic RSS par cas : médiane (point), minimum et maximum (trait).",
               measure_figure(cases, "rss", "MiB", "Mémoire par cas", 2)))
    rows = [[c["suite"], f"<code>{esc(c['id'])}</code>",
             *(fixed(c["time"][k], 2) for k in ("med", "min", "max")),
             fixed(100 * c["time"]["rel"], 0) + " %",
             *(str(round(c["rss"][k])) for k in ("med", "min", "max")),
             fixed(100 * c["rss"]["rel"], 1) + " %"] for c in cases]
    add("<details open><summary>Tableau des 42 cas</summary>")
    add(table(["Suite", "Cas", "ms méd.", "ms min", "ms max", "Étendue / méd.", "RSS méd. (KiB)",
               "RSS min", "RSS max", "Étendue / méd."], rows, range(2, 10)))
    add("</details>")

    out += render_w4(data["w4"])
    out += render_w5(data["w5"])
    out += render_scaling(data["scaling"])
    out += render_bench(data["bench"])
    out += render_phase(data["phase"], data["inventory_phase"])
    out += render_dyne(data["dyne"])
    out += render_thermo(data["thermo"])
    out += render_hht(data["hht"], data["inventory_hht"])

    add('<h2 id="ensuite">Corrections ultérieures, non mesurées ici</h2>')
    add(f"<p>Au commit <code>{LATER_COMMIT[:7]}</code>, postérieur aux campagnes W3 et W4 : le harnais "
        "appelle désormais l'oracle avant le moteur à chaque répétition, et le moteur nomme "
        "<code>ZZNOOPER</code> comme opérateur inconnu "
        "(<a href='corpus/negative-cases/manifest.json'>diagnostic attendu</a>). Les preuves "
        "historiques ne sont pas réécrites : les messages et l'ordre décrits plus haut restent ceux "
        "des exécutions archivées. <code>neg_type_mismatch</code> reste un refus générique, qui ne "
        "démontre pas la catégorie d'erreur de type.</p>")

    out += render_coverage(data)

    add('<h2 id="limites">Limites</h2><ul>')
    for item in (
        f"Comparaisons à Cast3M : {len(cases)} sur {len(cases)} BLOQUÉES, code 77, « no Cast3M install "
        "found » (<a href='docs/oracle-status.md'>état de l'oracle</a>). La syntaxe des scripts et "
        "les tolérances ne sont pas confirmées par Cast3M.",
        "<code>neg_unknown_operator</code> : diagnostic inadapté dans la campagne W3 (voir "
        "<a href='#ensuite'>Corrections ultérieures</a>). <code>neg_type_mismatch</code> : refus "
        "générique.",
        "L'ordre « oracle en premier » vient d'une passe séparée dans "
        f"<a href='{raw}/run.sh'>run.sh</a>, pas du harnais de comparaison. Il en va de même pour "
        "W4 (<a href='corpus/wave4-fields/run.sh'>run.sh W4</a>).",
        "<code>DYNE</code> : un défaut préexistant sur les fréquences négatives a été signalé par "
        "la contre-revue de W3. Des fréquences de +3 Hz et -3 Hz donnaient le même déplacement. Ce "
        "constat ne fait pas partie des preuves archivées ici et aucun cas du corpus ne le couvre. "
        "Aucun cas W4 ne porte sur <code>DYNE</code>.",
        "W5 : maillages de quelques éléments ; les choix Rust sur les nœuds milieux ne sont pas "
        "confirmés par Cast3M (voir <a href='#w5'>Campagne W5</a>).",
        "Cas écrits par le projet, petits hors <a href='#scaling'>montée en taille</a> (1D uniforme). "
        "Aucun exemple officiel Cast3M n'est exécuté ici.",
        "Mesures sur machine partagée : dispersion brute, sans isolement ni contrôle de fréquence.",
        "Les journaux archivés citent des chemins absolus des postes de mesure. La régénération "
        "n'ouvre aucun de ces chemins. Elle exige en revanche l'archive W3 et les preuves W4 "
        "et W5 versionnées, journaux compris, inchangés, ainsi que la preuve et l'archive brute "
        "scaling. Elle exige aussi la campagne 1.2 inchangée, avec les modules de "
        "<code>benchmarks/</code> et <code>harness/</code> qui la jugent.",
        "Changement de phase : isotherme, propriétés constantes, <code>QLAT</code> massique "
        "supposée, aucune comparaison à Cast3M (voir <a href='#phase'>Changement de phase</a>).",
        "Campagne 1.2 : Rust seul, machine chargée, limite de 4 Gio non vérifiable (voir "
        "<a href='#bancs'>Mesures protocole 1.2</a>).",
        "DYNE : petits cas analytiques, oracle bloqué, rien sur les tirages non archivés (voir "
        "<a href='#dyne'>DYNE Newmark</a>).",
        f"Thermo-mécanique : état du commit {THERMO_COMMIT[:7]}, trois cas en échec, oracle "
        "bloqué (voir <a href='#thermo'>Thermo-mécanique</a>).",
        "HHT-α : linéaire, une et trois inconnues, oracle bloqué, syntaxe <code>HHT_ALPHA</code> non "
        "confirmée (voir <a href='#hht'>HHT-α</a>).",
    ):
        add(f"<li>{item}</li>")
    add("</ul>")

    add('<h2 id="preuves">Preuves et régénération</h2>')
    add(f"<p>L'<a href='report/evidence/{ARCHIVE}'>archive</a> contient les fichiers originaux de la "
        "campagne, dont les journaux par répétition. Le générateur vérifie "
        f"<a href='{raw}/SHA256SUMS'>SHA256SUMS</a> (empreinte <code>{SUMS_SHA[:16]}…</code>) avant "
        "de produire la page. Voir <a href='report/README.md'>le mode d'emploi</a>.</p>")
    add(f"<p>Pour W4, le générateur épingle l'empreinte de tout le dossier "
        f"<code>{W4_LINK}/</code> (<code>{W4_SHA[:16]}…</code>).</p>")
    add(f"<p>Pour W5, il épingle tout le rejeu <code>{W5_LINK}/</code> (<code>{W5_SHA[:16]}…</code>), "
        "chaque preuve antérieure, les deux inventaires et la liste de notices.</p>")
    add(f"<p>Pour scaling, il épingle la preuve <code>{SCALING_LINK}/</code> "
        f"(<code>{SCALING_SHA[:16]}…</code>) et l'archive brute "
        f"(<code>{SCALING_RAW_SHA[:16]}…</code>).</p>")
    add(f"<p>Pour la campagne 1.2, il épingle tout <code>{BENCH_LINK}/</code> "
        f"(<code>{BENCH_SHA[:16]}…</code>).</p>")
    add(f"<p>Pour le changement de phase, il épingle tout <code>{PHASE_LINK}/</code> "
        f"(<code>{PHASE_SHA[:16]}…</code>) et l'inventaire après rejeu.</p>")
    add(f"<p>Pour DYNE, il épingle les dossiers <code>{DYNE_LINK}/evidence/</code> et "
        f"<code>original/</code>, le manifeste, et le dossier <code>{INTEGRATION_LINK}/</code> "
        f"(<code>{INTEGRATION_SHA[:16]}…</code>), dont chaque membre est vérifié en mémoire. Aucun "
        "fichier de l'archive n'est extrait ni exécuté.</p>")
    add(f"<p>Pour le thermo-mécanique, il épingle <code>results.json</code> "
        f"(<code>{THERMO_RESULTS_SHA[:16]}…</code>), le manifeste et la note, lit le JSON en mode "
        "strict et recompose verdicts, comptes et séries. Aucun cas n'est exécuté.</p>")
    add("<p>Pour le rejeu unifié et ses bancs, voir <a href='#tracabilite'>Traçabilité</a>.</p>")
    add(f"<p>Pour HHT-α, il épingle en une empreinte (<code>{HHT_SHA[:16]}…</code>) les manifestes, "
        "les entrées, les relevés, les deux vérificateurs <code>closed_forms.py</code> et les deux "
        "notes, puis l'inventaire après ce contrôle. Les vérificateurs sont exécutés depuis les octets "
        "épinglés ; aucun moteur ne l'est.</p>")
    add("<pre>python3 report/build.py          # réécrit paper.html\n"
        "python3 report/build.py --check  # vérifie preuves et cohérence\n"
        "python3 -m unittest discover report</pre><ul>")
    for name in READABLE_FILES:
        add(f"<li><a href='{raw}/{name}'>{name}</a></li>")
    add("</ul>\n</main>\n</body>\n</html>\n")
    return "\n".join(out)


CSS = """
:root{color-scheme:light dark;--bg:#fcfcfb;--ink:#1a1a19;--muted:#5f5e58;--line:#dddcd6;
--series:#2a78d6;--soft:#a9c9ef;--none:#d5d4ce;--good:#0b7a0b;--bad:#b42f2f;--wait:#fab219}
@media (prefers-color-scheme:dark){:root{--bg:#1a1a19;--ink:#ecebe6;--muted:#a9a89f;--line:#3a3a37;
--series:#3987e5;--soft:#24476f;--none:#46453f;--good:#35b535;--bad:#e46a6a}}
body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 system-ui,sans-serif}
main{max-width:920px;margin:auto;padding:24px 16px}
h1{line-height:1.2}h2{margin-top:2.2em;border-bottom:1px solid var(--line)}
a{color:var(--series)}code,pre{font-size:.86em;overflow-wrap:anywhere}pre{overflow-x:auto}
nav{margin-top:1em}nav a{margin-right:.9em}
.nw{white-space:nowrap}
.muted{color:var(--muted)}.alert{border-left:4px solid var(--wait);padding:.5em 1em}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:12px}
.tiles div{border:1px solid var(--line);border-radius:8px;padding:12px}
.tiles b{display:block;font-size:1.8em}.tiles span{color:var(--muted);font-size:.9em}
.scroll{overflow-x:auto}
table{border-collapse:collapse;width:100%;font-size:.86em;margin:.6em 0}
th,td{border-bottom:1px solid var(--line);padding:4px 8px;text-align:left;vertical-align:top}
td code{overflow-wrap:normal}
.n{text-align:right;font-variant-numeric:tabular-nums}
summary{cursor:pointer;margin:.6em 0}
.b{white-space:nowrap;font-weight:600}.b.pass{color:var(--good)}.b.fail{color:var(--bad)}
.b.blocked{color:var(--muted)}
figure{margin:1.2em 0}figcaption{color:var(--muted);font-size:.9em}
svg{display:block;font-size:12px}svg text{fill:var(--ink)}svg text.muted{fill:var(--muted)}
svg text.on-pass,svg text.on-fail,svg text.on-verified{fill:#fff}
svg text.on-blocked{fill:#1a1a19}
.pass{fill:var(--good)}.fail{fill:var(--bad)}.blocked{fill:var(--wait)}
.verified{fill:var(--series)}.unverified{fill:var(--soft)}.missing{fill:var(--none)}
span.b.pass,span.b.fail,span.b.blocked{background:none}
.key{display:inline-block;width:12px;height:12px;margin:0 4px 0 12px;border-radius:2px}
.key.pass{background:var(--good)}.key.fail{background:var(--bad)}.key.blocked{background:var(--wait)}
.key.verified{background:var(--series)}.key.unverified{background:var(--soft)}
.key.missing{background:var(--none)}
.grid{stroke:var(--line)}.whisker{stroke:var(--series);stroke-width:2;opacity:.6}
.dot{fill:var(--series);stroke:var(--bg);stroke-width:1.5}
.expected{stroke:var(--ink);stroke-width:2}
.grid-strong{stroke:var(--muted)}polyline.whisker{opacity:1}
.ring{fill:none;stroke:var(--ink);stroke-width:2}
.tight table{font-size:.78em}.tight th,.tight td{padding:4px}.tight .n{white-space:nowrap}
"""


# Commands ------------------------------------------------------------------

def render_verified(files, inputs, w4_evidence=W4_EVIDENCE, w5_evidence=W5_EVIDENCE,
                    scaling_evidence=SCALING_EVIDENCE, scaling_raw=EVIDENCE / SCALING_RAW,
                    bench_evidence=BENCH_EVIDENCE, phase_evidence=PHASE_EVIDENCE,
                    dyne_evidence=DYNE_EVIDENCE, integration_evidence=INTEGRATION_EVIDENCE,
                    thermo_results=THERMO_RESULTS, thermo_manifest=THERMO_MANIFEST,
                    thermo_note=THERMO_NOTE, hht_root=ROOT, final_evidence=FINAL_EVIDENCE,
                    final_bench=FINAL_BENCH):
    """The page for a campaign, or EvidenceError. Writes nothing."""
    data = analyze(files, inputs)
    w4_files = read_tree(w4_evidence)
    verify_tree(w4_files)
    data["w4"] = analyze_w4(w4_files, inputs["wave4-manifest.json"])
    data["w4"]["run_name"] = only(w4_files, r"rerun/harness/[^/]+/summary\.json").split("/")[2]
    w5_files = read_tree(w5_evidence)
    verify_tree(w5_files, W5_SHA, "W5")
    data["w5"] = analyze_w5(w5_files, inputs["wave5-manifest.json"], read_tree(W5_HISTORY))
    committed = read_tree(scaling_evidence)
    verify_tree(committed, SCALING_SHA, "scaling")
    need(scaling_raw.is_file() and sha(scaling_raw.read_bytes()) == SCALING_RAW_SHA,
         "archive brute scaling absente ou altérée")
    data["scaling"] = analyze_scaling(committed, unpack(scaling_raw),
                                      inputs["scaling-manifest.json"])
    bench_files = read_tree(bench_evidence)
    verify_tree(bench_files, BENCH_SHA, "de la campagne 1.2")
    data["bench"] = analyze_bench(bench_files, inputs["scaling-manifest.json"])
    data["inventory"] = analyze_inventory(inputs)
    phase_files = read_tree(phase_evidence)
    verify_tree(phase_files, PHASE_SHA, "phase-change")
    data["phase"] = analyze_phase(phase_files)
    data["inventory_phase"] = phase_inventory(inputs)
    committed = read_tree(dyne_evidence)
    verify_tree(committed, DYNE_EVIDENCE_SHA, "DYNE")
    originals = read_tree(DYNE_ORIGINAL)
    verify_tree(originals, DYNE_ORIGINAL_SHA, "des programmes DYNE")
    folder = read_tree(integration_evidence)
    verify_tree(folder, INTEGRATION_SHA, "d'intégration")
    members = unpack(integration_evidence / INTEGRATION_ARCHIVE)
    integration = {"SHA256SUMS": folder["SHA256SUMS"], "PROVENANCE.md": folder["PROVENANCE.md"],
                   INTEGRATION_ARCHIVE: folder[INTEGRATION_ARCHIVE],
                   **{f"raw/{n}": d for n, d in members.items()}}
    data["dyne"] = analyze_dyne(committed, originals, integration,
                                inputs[DYNE_MANIFEST], inputs["wave5-manifest.json"])
    pinned = []
    for path, pin, label in ((thermo_results, THERMO_RESULTS_SHA, "résultats"),
                             (thermo_manifest, THERMO_MANIFEST_SHA, "manifeste"),
                             (thermo_note, THERMO_NOTE_SHA, "note")):
        need(path.is_file() and sha(path.read_bytes()) == pin,
             f"preuve thermo-mécanique absente ou altérée : {label}")
        pinned.append(path.read_bytes())
    data["thermo"] = analyze_thermo(*pinned, inputs[INVENTORY_PHASE])
    hht_files = read_hht(hht_root)
    verify_tree(hht_files, HHT_SHA, "HHT")
    data["hht"] = analyze_hht(hht_files)
    data["inventory_hht"] = hht_inventory(inputs)
    final_files = read_tree(final_evidence)
    verify_sums(final_files, FINAL_SUMS_SHA, "rejeu unifié : ")
    data["final"] = analyze_final(final_files)
    bench_files = read_tree(final_bench)
    verify_sums(bench_files, FINAL_BENCH_SUMS_SHA, "campagne finale : ")
    data["final_bench"] = analyze_final_bench(bench_files, inputs, data["final"]["benchmarks"])
    data["inventory_final"] = final_inventory(inputs)
    return render(data)


def build_page(evidence=EVIDENCE, w4_evidence=W4_EVIDENCE, w5_evidence=W5_EVIDENCE,
               scaling_evidence=SCALING_EVIDENCE, scaling_raw=EVIDENCE / SCALING_RAW,
               bench_evidence=BENCH_EVIDENCE, phase_evidence=PHASE_EVIDENCE,
               dyne_evidence=DYNE_EVIDENCE, integration_evidence=INTEGRATION_EVIDENCE):
    files = unpack(evidence / ARCHIVE)
    verify_sums(files)
    for name in READABLE_FILES:
        copy = evidence / READABLE / name
        need(copy.is_file() and copy.read_bytes() == files[name],
             f"copie lisible absente ou différente de l'archive : {name}")
    return render_verified(files, load_inputs(evidence), w4_evidence, w5_evidence,
                           scaling_evidence, scaling_raw, bench_evidence, phase_evidence,
                           dyne_evidence, integration_evidence)


def ingest(source, evidence=EVIDENCE):
    """Archive an evidence directory, once everything the page needs is verified.

    The inputs are the snapshots in report/evidence/inputs/, never the current
    corpus: the corpus moves on after a run.
    """
    files = read_tree(source)
    count = verify_sums(files)
    inputs = load_inputs()
    render_verified(files, inputs)  # nothing is written before this passes
    for folder, content in (("inputs", inputs),
                            (READABLE, {n: files[n] for n in READABLE_FILES})):
        for name, data in content.items():
            path = evidence / folder / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
    (evidence / ARCHIVE).write_bytes(pack(files))
    print(f"{count} fichiers vérifiés et archivés dans {evidence / ARCHIVE}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", nargs="?", choices=["ingest"])
    parser.add_argument("source", nargs="?")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    try:
        if args.command == "ingest":
            need(args.source, "ingest demande le dossier de preuves")
            ingest(args.source)
            return 0
        page = build_page()
        if args.check:
            need(PAPER.is_file() and PAPER.read_text(encoding="utf-8") == page,
                 "paper.html absent ou périmé : lancer python3 report/build.py")
            print("preuves et paper.html cohérents")
        else:
            PAPER.write_text(page, encoding="utf-8")
            print(f"écrit : {PAPER}")
    except (EvidenceError, integrity.Refused, KeyError, ValueError, OSError, tarfile.TarError, lzma.LZMAError) as exc:
        print(f"échec : {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
