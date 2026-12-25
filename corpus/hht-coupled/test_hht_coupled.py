#!/usr/bin/env python3
"""Tests of the coupled HHT corpus. The reference tests need no engine. The
engine tests run when GIBIANE_ENGINE names one."""
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import closed_forms as cf  # noqa: E402
import generate  # noqa: E402

MANIFEST = json.loads((HERE / "manifest.json").read_text())
CASES = {c["id"]: c for c in MANIFEST["cases"]}
SOLVED = [n for n, c in CASES.items() if not c.get("expected_error")]
ENGINE = os.environ.get("GIBIANE_ENGINE")
FULL = "hc_forced_a010"


def parameters(name):
    return {k: v["value"] for k, v in CASES[name]["parameters"].items()}


def differs(name, other):
    """Is some value of `other` out of the tolerance of the case?"""
    return any(abs(other[k] - r["value"]) > r["atol"] + r["rtol"] * abs(r["value"])
               for k, r in CASES[name]["references"].items() if k in other)


def values_of(name, states):
    _, saved = cf.instants(parameters(name))
    out = {}
    for rank in parameters(name)["OUT"]:
        u, v, a, r = states[saved[rank]]
        for i, node in ((1, "b"), (2, "c"), (3, "d")):
            out.update({f"u{node}_{rank}": float(u[i]), f"v{node}_{rank}": float(v[i]),
                        f"a{node}_{rank}": float(a[i])})
        out[f"r_{rank}"] = float(r)
    return out


def study(alpha, kind, levels):
    """Orders between successive grids, per quantity."""
    ps = [generate.case("x", alpha, [0], calc=generate.study_grid(kind, n), loads=generate.RAMP)[1]
          for n in levels]
    errors = cf.orders(ps, True)
    keys = ("u", "v", "a", "a_shifted", "r", "r_shifted")
    return [{k: math.log2(x / y) for k, x, y in zip(keys, first, second)}
            for first, second in zip(errors, errors[1:])]


class References(unittest.TestCase):
    def test_files_are_those_the_generator_writes(self):
        for path, content in generate.build().items():
            self.assertEqual((HERE / path).read_text(), content, path)
        for case in CASES.values():
            data = (HERE / case["path"]).read_bytes()
            self.assertEqual(hashlib.sha256(data).hexdigest(), case["sha256"])

    def test_two_solutions_of_the_scheme_agree(self):
        for name in SOLVED:
            got = cf.references(parameters(name))
            want = CASES[name]["references"]
            self.assertEqual(set(got), set(want), name)
            for key, ref in want.items():
                self.assertTrue(math.isclose(got[key][0], ref["value"], rel_tol=1e-12), (name, key))

    def test_wrong_conventions_are_told_apart(self):
        for name in ("hc_forced_a005", "hc_forced_a010", "hc_forced_a033"):
            for wrong in ({"weight": -1}, {"load_at_shifted_time": True}):
                self.assertTrue(differs(name, values_of(name, cf.history(parameters(name), **wrong))),
                                (name, wrong))

    def test_saved_instants_are_computed_instants(self):
        full = cf.instants(parameters(FULL))[0]
        for name, added, ranks in (("hc_save_subset", [], 3), ("hc_save_merged", [], 1),
                                   ("hc_save_off", [6 / 64, 46 / 64], 3),
                                   ("hc_save_sliver", [22 / 64 + 2.0**-24], 2)):
            times, saved = cf.instants(parameters(name))
            self.assertEqual(sorted(times), sorted(full + added), name)
            self.assertEqual(len(saved), ranks + 1, name)

    def test_uniform_steps_keep_the_shifted_date(self):
        for alpha in (-0.1, generate.THIRD):
            for order in study(alpha, "uni", (256, 512, 1024)):
                for key in ("u", "v", "a_shifted", "r_shifted"):
                    self.assertAlmostEqual(order[key], 2.0, delta=0.1, msg=(alpha, key))
                self.assertLess(order["a"], 1.6, alpha)

    def test_alternating_steps_lose_an_order_when_alpha_is_not_zero(self):
        for order in study(0.0, "alt", (256, 512, 1024)):
            for key, value in order.items():
                self.assertAlmostEqual(value, 2.0, delta=0.1, msg=key)
        for alpha in (-0.1, generate.THIRD):
            for order in study(alpha, "alt", (2048, 4096, 8192)):
                for key in ("v", "a"):
                    self.assertAlmostEqual(order[key], 1.0, delta=0.15, msg=(alpha, key))


@unittest.skipUnless(ENGINE, "GIBIANE_ENGINE is not set")
class Engine(unittest.TestCase):
    cache = {}

    @classmethod
    def run_case(cls, name):
        if name not in cls.cache:
            with tempfile.TemporaryDirectory() as work:
                done = subprocess.run([str(Path(ENGINE).resolve()), str(HERE / CASES[name]["path"])],
                                      cwd=work, capture_output=True, text=True, timeout=120)
            found = dict(re.findall(r"^\s*GBM (\w+) =\s*(\S+)\s*$", done.stdout, re.M))
            cls.cache[name] = (done.returncode, {k: float(v) for k, v in found.items()})
        return cls.cache[name]

    def test_values_follow_the_scheme(self):
        for name in SOLVED:
            code, got = self.run_case(name)
            self.assertEqual(code, 0, name)
            self.assertEqual(set(got), set(CASES[name]["references"]), name)
            self.assertFalse(differs(name, got), name)

    def test_alpha_zero_is_newmark_and_the_default(self):
        runs = [self.run_case(f"hc_eq_{k}")[1] for k in ("alpha0", "newmark", "default")]
        self.assertTrue(runs[0])
        self.assertEqual(runs[0], runs[1])
        self.assertEqual(runs[0], runs[2])

    def test_reaction_balances_the_engine_fields(self):
        """Row of the held node, from the engine's own u, v, a at two steps."""
        m, k = (2.0, 1.0), (600.0, -600.0)  # AA, AB
        for name in SOLVED:
            p = parameters(name)
            if p["SAVE"] is not None or name.startswith("hc_ref"):
                continue
            got = self.run_case(name)[1]
            times = cf.instants(p)[0]
            alpha = p["ALPHA"]
            c_ab = p["CM"] * m[1] + p["CK"] * k[1]
            for n in p["OUT"]:
                if n == 0 or n - 1 not in p["OUT"]:
                    continue

                def held(step):
                    force = float(cf.loads_at(p, cf.D(times[step]))[0])
                    return c_ab * got[f"vb_{step}"] + k[1] * got[f"ub_{step}"] - force

                want = m[1] * got[f"ab_{n}"] + (1 + alpha) * held(n) - alpha * held(n - 1)
                self.assertAlmostEqual(got[f"r_{n}"], want, delta=1e-6, msg=(name, n))

    def test_saved_instants(self):
        full = self.run_case(FULL)[1]
        same = lambda name, rank, step: [
            self.assertEqual(self.run_case(name)[1][f"{x}_{rank}"], full[f"{x}_{step}"], (name, x))
            for x in ("ub", "vc", "ad", "r")]
        for rank, step in ((1, 2), (2, 6), (3, 10)):
            same("hc_save_subset", rank, step)
        same("hc_save_merged", 1, 10)
        # An instant off the computed ones is one more step: later values move.
        off = self.run_case("hc_save_off")[1]
        self.assertGreater(abs(off["ad_2"] - full["ad_10"]), 1e-3)


if __name__ == "__main__":
    unittest.main()
