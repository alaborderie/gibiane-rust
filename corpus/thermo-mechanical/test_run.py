#!/usr/bin/env python3
"""`python3 -B corpus/thermo-mechanical/test_run.py`: the archived evidence is
strict JSON and identifies the binary it measured."""
import json
import re
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.dont_write_bytecode = True
import run  # noqa: E402

ARCHIVE = Path(__file__).resolve().parent / "evidence" / "results.json"


def refuse(constant):
    raise ValueError(f"not JSON: {constant}")


def strict_loads(text):
    return json.loads(text, parse_constant=refuse)


class Evidence(unittest.TestCase):
    def test_archive_is_strict_json_with_binary_fingerprint(self):
        record = strict_loads(ARCHIVE.read_text())
        self.assertRegex(record["engine"]["sha256"], re.compile(r"\A[0-9a-f]{64}\Z"))
        allowed = {i["name"]: i["allowed"] for i in record["invariants"]}
        self.assertEqual(allowed["qua4_locking_uy_pb"], [1.8, None])
        self.assertEqual(allowed["qua4_locking_smxx_max"], [1.8, None])

    def test_open_bounds_and_exact_values_are_null(self):
        # Exact measurements: every error is zero and every ratio infinite.
        zero = mock.patch.object(run, "metrics", lambda *_: dict.fromkeys(
            ("r_right", "uy_pb", "smxx_max", "t_end", "n_end"), 0.0))
        refs = {"d_gradient_qua4_n02": {m: {"value": 0.0} for m in ("uy_pb", "smxx_max")}}
        with zero, mock.patch.dict(run.EXPECTED, refs):
            results = run.invariants(None)
        locking = next(r for r in results if r[0] == "qua4_locking_uy_pb")
        self.assertTrue(locking[1])
        self.assertEqual(locking[3:], ([None] * 3, [1.8, None]))
        strict_loads(run.strict_json(results))

    def test_non_finite_measurement_is_not_written(self):
        for value in (float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                run.strict_json({"left": value})

    def test_fingerprint_is_the_harness_program_hash(self):
        summary = {"git": {}, "timestamp_utc": "", "manifest_sha256": "", "stage_counts": {},
                   "engines": {"engine": {"version": "v", "program_sha256": "ab" * 32}}}
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = Path(tmp)
            (run_dir / "summary.json").write_text(json.dumps(summary))
            (run_dir / "manifest.json").write_text('{"cases": []}')
            with mock.patch.object(run, "HERE", run_dir):
                record = run.compact(run_dir, {})
        self.assertEqual(record["engine"], {"version": "v", "sha256": "ab" * 32})


if __name__ == "__main__":
    unittest.main()
