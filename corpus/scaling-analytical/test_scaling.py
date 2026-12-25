"""Run: python3 -m unittest discover corpus/scaling-analytical"""
import hashlib
import json
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))

import collect  # noqa: E402
import generate  # noqa: E402
from compare import reference_problems  # noqa: E402

MANIFEST = json.loads((HERE / "manifest.json").read_text())


def record(case, **changed):
    metrics = {m: r["value"] for m, r in
               {**case["references"], **case["field_references"]}.items()}
    metrics.update(changed)
    return {"runs": {"engine": {"ok": True, "metrics": metrics}}}


class Scaling(unittest.TestCase):
    def test_files_are_what_the_generator_writes(self):
        files, manifest = generate.build()
        self.assertEqual(manifest, MANIFEST)
        self.assertEqual(sorted(files),
                         sorted(p.name for p in HERE.glob("*.dgibi")))
        for name, text in files.items():
            self.assertEqual((HERE / name).read_text(), text)

    def test_harness_accepts_every_case(self):
        for case in MANIFEST["cases"]:
            data = (HERE / case["path"]).read_bytes()
            self.assertEqual(hashlib.sha256(data).hexdigest(), case["sha256"])
            self.assertEqual(reference_problems(case), [])
            self.assertLessEqual(max(map(len, data.split(b"\n"))), 72)

    def test_constants_are_those_of_v1_and_only_n_grows(self):
        v1 = json.loads((HERE.parent / "v1" / "manifest.json").read_text())
        base = {c["id"]: c["parameters"] for c in v1["cases"]}
        sizes = {}
        for case in MANIFEST["cases"]:
            p = dict(case["parameters"])
            sizes.setdefault(case["family"], []).append(p.pop("N")["value"])
            want = {k: v for k, v in base[case["family"]].items() if k != "N"}
            self.assertEqual(p, want)
        self.assertEqual(set(sizes), set(base))
        for values in sizes.values():
            self.assertEqual(values, sorted(set(values)))
            self.assertGreater(values[0], 20)

    def test_tolerances(self):
        tol = {c["id"]: c["references"] for c in MANIFEST["cases"]}
        self.assertEqual(tol["bar_axial_n16384"]["u_tip"]["rtol"], 1e-6)
        self.assertEqual(tol["beam_cantilever_n00256"]["w_tip"]["rtol"], 1e-6)
        wide = tol["beam_cantilever_n01024"]["w_tip"]["rtol"]
        self.assertTrue(1e-4 < wide < 2e-4, wide)

    def test_wrong_mesh_size_and_missing_value_fail(self):
        case = MANIFEST["cases"][0]
        status = lambda r: collect.judge_side(case, r, "engine")[0]
        self.assertEqual(status(record(case)), "PASS")
        self.assertEqual(status(record(case, n_el=63.0)), "FAIL")
        self.assertEqual(status(record(case, u_mid=None)), "FAIL")
        self.assertEqual(
            collect.judge_side(case, record(case), "oracle")[0], "BLOCKED")


if __name__ == "__main__":
    unittest.main()
