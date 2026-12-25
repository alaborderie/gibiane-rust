#!/usr/bin/env python3
"""Tests of the HHT corpus. The reference tests need no engine. The engine tests
run when GIBIANE_ENGINE names one; the bounds below come from the references
alone."""
import hashlib
import itertools
import json
import math
import os
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal, localcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import closed_forms as cf  # noqa: E402
import generate  # noqa: E402

MANIFEST = json.loads((HERE / "manifest.json").read_text())
CASES = {c["id"]: c for c in MANIFEST["cases"]}
ENGINE = os.environ.get("GIBIANE_ENGINE")
THIRD = -1.0 / 3.0


def parameters(name):
    return {k: v["value"] for k, v in CASES[name]["parameters"].items()}


def orders(alpha, weight=1, values=None):
    """Orders of the errors on u, v, a at t = 1/2 and on a at t + alpha h."""
    errors = []
    for count in (32, 64, 128, 256):
        name = f"hht_ref_{'a010' if alpha else 'a000'}_n{count:03d}"
        p = parameters(name)
        if values:
            u, v, a = (values(name)[f"{x}_{count}"] for x in "uva")
        else:
            u, v, a = (float(x) for x in cf.history(p, weight)[count][:3])
        now, shifted = cf.exact(p, 0.5), cf.exact(p, 0.5 + alpha * p["DT"])
        errors.append([abs(u - now[0]), abs(v - now[1]), abs(a - now[2]), abs(a - shifted[2])])
    return [[math.log2(errors[i][j] / errors[i + 1][j]) for i in range(3)] for j in range(4)]


def light(alpha, c, h, m, u0=0.0):
    """A constant force of 400 N on a very light mass."""
    return {"m": m, "c": c, "k": 400.0, "ALPHA": alpha, "DT": h, "STEPS": [1, 2, 3, 20],
            "u0": u0, "v0": 0.0, "LOAD": "step", "SUPPORT_LOADED": False}


def massless_leading(alpha, c, h):
    """lim m (u_n, v_n, a_n) when m -> 0 at a fixed step, from rest, n = 0..20.
    The terms in 1/m satisfy c v + k u = 0 and the two Newmark relations."""
    k, beta, gamma = 400.0, (1 - alpha) ** 2 / 4, 0.5 - alpha
    v, a = 0.0, 400.0  # m a0 = F0 - c v0 - k u0
    out = [(0.0, v, a)]
    for _ in range(20):
        new = -(k * v + (k * h * (0.5 - beta) + c * (1 - gamma)) * a) / (k * beta * h + c * gamma)
        v, a = v + h * ((1 - gamma) * a + gamma * new), new
        out.append((-c / k * v, v, a))
    return out


def precise(rational, root=0):
    """rational[0]/rational[1] - sqrt(root), in 80 digits: the values of alpha at
    which a term in 1/m cancels are not floats."""
    with localcontext() as context:
        context.prec = 80
        return Decimal(rational[0]) / Decimal(rational[1]) - Decimal(root).sqrt()


def light_states(alpha, c, h, m):
    """States from rest up to step 20, by both solvers of the scheme."""
    p = dict(light(alpha, c, h, m), STEPS=list(range(1, 21)))
    states, other = cf.history(p), generate.acceleration_form(p)
    for n in p["STEPS"]:
        for x, name in zip(states[n], "uva"):
            assert math.isclose(other[f"{name}_{n}"], float(x), rel_tol=1e-12, abs_tol=1e-12)
    return states


class References(unittest.TestCase):
    def test_files_are_those_the_generator_writes(self):
        for path, content in generate.build().items():
            self.assertEqual((HERE / path).read_text(), content, path)
        for case in CASES.values():
            data = (HERE / case["path"]).read_bytes()
            self.assertEqual(hashlib.sha256(data).hexdigest(), case["sha256"])

    def test_two_solutions_of_the_scheme_agree(self):
        for name, case in CASES.items():
            if case.get("expected_error"):
                continue
            found = cf.references(parameters(name))
            for metric, ref in case["references"].items():
                self.assertLessEqual(abs(found[metric][0] - ref["value"]), 1e-12 * abs(ref["value"]),
                                     f"{name} {metric}")

    def test_second_order_and_the_sign_of_alpha(self):
        u, v, _, shifted = orders(0.0)
        for x in (u, v, shifted):
            self.assertAlmostEqual(x[-1], 2.0, delta=0.2)
        u, v, a, shifted = orders(-0.1)
        for x in (u, v, shifted):
            self.assertAlmostEqual(x[-1], 2.0, delta=0.2)
        # The accelerations belong to t(n) + alpha h, not to t(n).
        self.assertLess(a[-1], 1.6)
        # The shift on the other side loses the second order.
        for x in orders(-0.1, weight=-1)[:2]:
            self.assertAlmostEqual(x[-1], 1.0, delta=0.2)

    def test_damping_of_what_a_step_cannot_follow(self):
        for alpha in (0.0, -0.05, -0.1, THIRD):
            limit = (1 + alpha) / (1 - alpha)
            self.assertAlmostEqual(cf.spectral_radius(alpha, 1000.0), limit, delta=0.01)
            self.assertLessEqual(cf.spectral_radius(alpha, 0.625), 1.0 + 1e-12)

    def test_light_mass_limits(self):
        """Which of u, v, a stays bounded when the mass vanishes at a fixed step."""
        k, load = 400.0, 400.0
        for alpha, c, h in itertools.product((0.0, -0.05, -0.1, THIRD), (0.0, 8.0), (0.25, 0.0025)):
            leading = massless_leading(alpha, c, h)
            for m in (2.0**-30, 2.0**-40, 2.0**-50):
                p, where = light(alpha, c, h, m), f"alpha={alpha} c={c} h={h} m={m}"
                states, other = cf.history(p), generate.acceleration_form(p)
                # The next term is O(m), in F/k, F/(k h) and F/(k h^2) for u, v,
                # a; the factors cover the 20 steps.
                errors = [x * m + 1e-10 for x in (10, 100 / h, 4000 / h**2)]
                # Same for what stays finite: it is v ~ u / h, one power more.
                near_u, near_v = 10 / h**2 * m + 1e-10, 250 / h**3 * m + 1e-10
                for n in p["STEPS"]:
                    for x, name in zip(states[n], "uva"):
                        self.assertAlmostEqual(other[f"{name}_{n}"], float(x),
                                               delta=1e-12 * abs(float(x)), msg=where)
                    for x, limit, error in zip(states[n], leading[n], errors):
                        self.assertAlmostEqual(float(Decimal(m) * x), limit,
                                               delta=error, msg=f"{where} n={n}")
                # What has no term in 1/m has a finite limit.
                u, v = 0.0, 0.0
                for n in range(1, 21):
                    if alpha == 0.0:  # m a_n -> (-1)^n 400, then the trapezoidal rule
                        new = (load - (-1) ** n * load + c * (2 * u / h + v)) / (2 * c / h + k)
                        u, v = new, 2 * (new - u) / h - v
                        found = [float(x) for x in states[n][:2]]
                        for x, limit, error in zip(found, (u, v), (near_u, near_v)):
                            self.assertAlmostEqual(x, limit, delta=error, msg=f"{where} n={n}")
                        # The imbalance of the start alternates and never dies.
                        self.assertAlmostEqual(c * v + k * u, load - (-1) ** n * load,
                                               delta=1e-9 * load / h, msg=f"{where} n={n}")
                    elif not c:
                        u = (load - leading[n][2] + alpha * k * u) / ((1 + alpha) * k)
                        self.assertAlmostEqual(float(states[n][0]), u,
                                               delta=near_u, msg=f"{where} n={n}")
                # Physics: from rest under a constant force, damped or not, the
                # energy bounds |v| by F / sqrt(k m) and u by [0, 2F/k].
                bound = load / math.sqrt(k * m)
                if alpha == 0.0:
                    for n in p["STEPS"]:
                        self.assertLessEqual(abs(states[n][1]), bound, where)
                        self.assertTrue(0 <= states[n][0] <= 2 * load / k + 1e-12, where)
                elif m == 2.0**-50:  # 1/m passes 1/sqrt(m) once m is small enough
                    self.assertGreater(abs(states[1][1]), bound, where)
                    if c:
                        self.assertLess(states[1][0], 0, where)
                    else:
                        self.assertAlmostEqual(float(states[1][0]),
                                               2 * load / (k * (1 + alpha) * (1 - alpha) ** 2),
                                               delta=near_u, msg=where)
                # Nothing diverges from a state already in balance (F0 = k u0).
                for state in cf.history(light(alpha, c, h, m, u0=load / k))[1:]:
                    self.assertEqual(state[:3], (1, 0, 0), where)

    def test_light_mass_recurrence(self):
        """The terms in 1/m follow x(n+1) = T x(n) - P x(n-1); without damping
        the root is double and the closed forms follow."""
        load, h, m = 400.0, 0.25, 2.0**-60
        for alpha, c in itertools.product((-0.01, -0.1, -0.25, THIRD), (0.0, 6.25, 8.0, 93.75)):
            beta, kappa = (1 - alpha) ** 2 / 4, c / (400.0 * h)
            d = kappa * (0.5 - alpha) + beta
            t = -(2 * alpha * kappa + (1 - alpha**2) / 2) / d
            q = ((1 + alpha) ** 2 / 4 - kappa * (0.5 + alpha)) / d
            v = [0.0, alpha**2 * h * load / (4 * d)]
            a = [load, -load * (kappa * (0.5 + alpha) + 0.5 - beta) / d]
            for n in range(1, 20):
                v.append(t * v[n] - q * v[n - 1])
                a.append(t * a[n] - q * a[n - 1])
            states = light_states(alpha, c, h, m)
            for n in range(1, 21):
                where = f"alpha={alpha} c={c} n={n}"
                u, speed, acceleration = (float(Decimal(m) * x) for x in states[n][:3])
                self.assertAlmostEqual(speed, v[n], delta=1e-9, msg=where)
                self.assertAlmostEqual(u, -c / 400.0 * v[n], delta=1e-9, msg=where)
                self.assertAlmostEqual(acceleration, a[n], delta=1e-9, msg=where)
                if not c:
                    root = -(1 + alpha) / (1 - alpha)
                    self.assertAlmostEqual(v[n], n * root ** (n - 1) * alpha**2 * h * load
                                           / (1 - alpha) ** 2, delta=1e-9, msg=where)
                    self.assertAlmostEqual(a[n], root**n * (1 + 2 * alpha * n / (1 - alpha**2))
                                           * load, delta=1e-9, msg=where)

    def test_light_mass_exceptions(self):
        """Steps at which a term in 1/m cancels: the response stays bounded."""
        masses = (2.0**-30, 2.0**-40, 2.0**-50)

        def check(alpha, c, h, bounded, diverging):
            found = [light_states(alpha, c, h, m) for m in masses]
            for n, i in bounded:
                for m, states in zip(masses, found):
                    # What is left is the finite limit plus O(m).
                    self.assertAlmostEqual(float(states[n][i]), float(found[-1][n][i]),
                                           delta=1e6 * m + 1e-9, msg=f"{alpha} c={c} n={n} {i} m={m}")
            for n, i in diverging:
                for m, states in zip(masses, found):
                    self.assertGreater(abs(float(Decimal(m) * states[n][i])), 1e-4,
                                       f"{alpha} c={c} n={n} {i} m={m}")
            return found[-1]

        U, V, A = range(3)
        states = check(-0.25, 6.25, 0.25, [(2, A)], [(2, U), (2, V), (1, A), (3, A)])
        self.assertAlmostEqual(float(states[2][A]), -160.217687075, delta=1e-8)
        states = check(precise((2, 1), 5), 0.0, 0.25, [(2, A), (2, U)], [(1, A), (3, A), (2, V)])
        self.assertAlmostEqual(float(states[2][A]), -199.623058987, delta=1e-8)
        # One such alpha per step n >= 2 without damping.
        for n in (2, 3, 5, 20):
            alpha = precise((n, 1), n * n + 1)
            self.assertTrue(THIRD <= alpha < 0)
            check(alpha, 0.0, 0.25, [(n, A), (n, U)], [(n - 1, A), (n, V)])
        self.assertLess(precise((1, 1), 2), THIRD)
        # T = 0: u and v bounded at every even step.
        check(-0.25, 93.75, 0.25, [(n, i) for n in (2, 4, 20) for i in (U, V)],
              [(1, U), (1, V), (3, U), (3, V), (2, A)])
        # T = P = 0: everything bounded after the first step.
        check(precise((-1, 3)), 100.0, 0.375, [(n, i) for n in range(2, 21) for i in (U, V, A)],
              [(1, U), (1, V), (1, A)])

    def test_trapezoidal_reference_is_not_the_continuous_solution(self):
        """At alpha = 0 the gap R0/c is to the trapezoidal rule of c u' + k u = F,
        itself far from the continuous solution at a coarse step."""
        k, c, load, m = 400.0, 8.0, 400.0, 2.0**-50
        for h in (0.25, 0.0025):
            states = light_states(0.0, c, h, m)
            u, v = 0.0, load / c
            for n in range(1, 21):
                new = (load - k * (u + h / 2 * v)) / (c + k * h / 2)
                u, v = u + h / 2 * (v + new), new
                self.assertAlmostEqual(float(states[n][0]), u, delta=1e-8)
                self.assertAlmostEqual(float(states[n][1]) - v, -((-1) ** n) * load / c, delta=1e-6)
        first = float(light_states(0.0, c, 0.25, m)[1][1])
        self.assertAlmostEqual(first, 13.7931, delta=5e-5)
        self.assertAlmostEqual(first - load / c, -36.2069, delta=5e-5)
        self.assertAlmostEqual(load / c * math.exp(-k * 0.25 / c), 0.0001863, delta=5e-8)
        # Without damping the limit speed grows with the step number.
        states = light_states(0.0, 0.0, 0.25, m)
        for n in range(1, 21):
            self.assertAlmostEqual(abs(float(states[n][1])), 4 * n * load / (k * 0.25), delta=1e-6)

    def test_light_mass_table_of_the_documentation(self):
        for h, documented in ((0.25, -1.57e10), (0.025, -7.03e8), (0.0025, -1.08e7), (2.5e-5, -1.14e3)):
            u = float(cf.history(light(-0.1, 8.0, h, 2.0**-40))[1][0])
            self.assertAlmostEqual(u / documented, 1.0, delta=5e-3)


@unittest.skipUnless(ENGINE, "GIBIANE_ENGINE not set")
class Engine(unittest.TestCase):
    """Behaviour of an engine across cases; values are judged by run.py."""

    def output(self, lines):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "case.dgibi"
            path.write_text(lines)
            run = subprocess.run([os.path.abspath(ENGINE), str(path)], capture_output=True,
                                 text=True, cwd=tmp, timeout=300)
        self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
        found = [x.split() for x in run.stdout.splitlines() if x.strip().startswith("GBM ")]
        return {x[1]: float(x[3]) for x in found}

    def values(self, name):
        return self.output((HERE / f"{name}.dgibi").read_text())

    def test_alpha_zero_is_newmark(self):
        hht, newmark, default = (self.values(f"hht_eq_{x}") for x in ("alpha0", "newmark", "default"))
        self.assertEqual(hht, newmark)
        self.assertEqual(hht, default)

    def test_refinement(self):
        for alpha in (0.0, -0.1):
            u, v, a, shifted = orders(alpha, values=self.values)
            for x in (u, v, shifted):
                self.assertAlmostEqual(x[-1], 2.0, delta=0.2)
            self.assertAlmostEqual(a[-1], 2.0, delta=0.2) if not alpha else self.assertLess(a[-1], 1.6)

    def test_energy(self):
        energy = lambda x: 0.5 * x["v_20"] ** 2 + 200.0 * x["u_20"] ** 2
        self.assertAlmostEqual(energy(self.values("hht_free_a000")), 200.0, delta=1e-6)
        last = 200.0
        for tag in ("a005", "a010", "a033"):
            found = energy(self.values(f"hht_free_{tag}"))
            self.assertLess(found, last)
            last = found

    def test_high_frequency_damping(self):
        self.assertAlmostEqual(abs(self.values("hht_stiff_a000")["u_20"]), 1.0, delta=0.02)
        for tag, alpha in (("a010", -0.1), ("a033", THIRD)):
            found = self.values(f"hht_stiff_{tag}")
            # Ten steps shrink what is left by about rho^10, up to the beat of
            # the two roots, hence the wide bound.
            self.assertLess(abs(found["u_20"]), 2 * ((1 + alpha) / (1 - alpha)) ** 10)

    def test_which_load_is_taken_inside_a_step(self):
        """Published forms differ for a force that bends inside a step: weight
        the two ends (Gavin) or sample at t(n) + (1+alpha) h (Negrut et al.).
        The force here has its peak at 0.9 h."""
        h, alpha = 0.03125, -0.1
        p = dict(parameters("hht_step_a010"), c=0.0, LOAD="none", STEPS=[1])
        lines = generate.deck(p, generate.alpha_line(alpha))[:-2]
        lines += [f"EV = 'EVOL' 'MANU' ('PROG' 0. {0.9 * h!r} {h!r}) ('PROG' 0. 1. 0.) ;",
                  "TAB . 'CHARGEMENT' = 'CHAR' 'MECA' ('FORC' 'FX' 400. B) EV ;",
                  f"TAB . 'TEMPS_CALCULES' = 'PROG' 0. {h!r} ;", "PASAPAS TAB ;",
                  "U = 'EXTR' (TAB . 'DEPLACEMENTS' . 1) 'UX' B ;",
                  "'MESS' 'GBM u =' ('CHAI' 'FORMAT' '(E23.15)' U) ;", "'MESS' 'GBM_END' ;", "'FIN' ;"]
        found = self.output("\n".join(["'OPTI' 'ECHO' 0 ;"] + lines) + "\n")["u"]
        # From rest with no load at the ends: weighting the ends gives nothing,
        # sampling at 0.9 h gives beta h^2 400 / (1 + (1+alpha) beta h^2 400).
        beta = (1 - alpha) ** 2 / 4
        sampled = beta * h * h * 400 / (1 + (1 + alpha) * beta * h * h * 400)
        self.assertGreater(sampled, 0.1)
        self.assertLess(abs(found), 1e-12, "the engine no longer weights the two ends")


if __name__ == "__main__":
    unittest.main()
