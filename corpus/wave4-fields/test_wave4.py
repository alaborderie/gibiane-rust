"""Corpus invariants and an independent check of the closed forms.

The closed forms are re-derived with a small exact finite element solve in
rational arithmetic (bar/conduction: linear elements, beam: Hermite), which
shares no formula with generate.py or harness/analytical.py.
"""
import hashlib
import json
import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True

import check_fields  # noqa: E402
import generate  # noqa: E402

CASES = generate.build()[1]["cases"]


def solve(a, b):
    """Exact Gauss-Jordan elimination."""
    m = [row + [v] for row, v in zip(a, b)]
    for i in range(len(m)):
        p = next(r for r in range(i, len(m)) if m[r][i])
        m[i], m[p] = m[p], m[i]
        for r in range(len(m)):
            if r != i and m[r][i]:
                f = m[r][i] / m[i][i]
                m[r] = [x - f * y for x, y in zip(m[r], m[i])]
    return [m[i][-1] / m[i][i] for i in range(len(m))]


def assemble(n, per_node, element):
    size = (n + 1) * per_node
    k = [[Q(0)] * size for _ in range(size)]
    for e in range(n):
        for i, row in enumerate(element):
            for j, v in enumerate(row):
                k[e * per_node + i][e * per_node + j] += v
    return k


def constrained(k, load, fixed):
    """Return (displacements, reactions) with prescribed dofs `fixed`."""
    free = [i for i in range(len(k)) if i not in fixed]
    rhs = [load[i] - sum(k[i][j] * v for j, v in fixed.items()) for i in free]
    u = dict(fixed)
    u.update(zip(free, solve([[k[i][j] for j in free] for i in free], rhs)))
    u = [u[i] for i in range(len(k))]
    reac = {i: sum(x * y for x, y in zip(k[i], u)) - load[i] for i in fixed}
    return u, reac


def independent(kind, p):
    """Every reference value of one case, from the exact solve."""
    P = {key: Q(repr(float(v))) for key, v in p.items()}
    n = generate.NEL
    h = P["L"] / n
    at = {"q1": n // 4, "mid": n // 2, "q3": 3 * n // 4}
    if kind == "bar":
        c = P["E"] * P["A"] / h
        k = assemble(n, 1, [[c, -c], [-c, c]])
        load = [Q(0)] * (n + 1)
        load[n] = P["F"]
        u, reac = constrained(k, load, {0: Q(0)})
        forces = [c * (u[i + 1] - u[i]) for i in range(n)]
        out = {f"u_{m}": u[i] for m, i in at.items()}
        out.update(u_tip=u[n], r_x=reac[0], ux_min=min(u), ux_max=max(u),
                   n_min=min(forces), n_max=max(forces), r_trans=Q(0),
                   sxx_min=min(forces) / P["A"], sxx_max=max(forces) / P["A"])
        return out
    if kind == "beam":
        c = P["E"] * P["I"] / h**3
        el = [[12, 6 * h, -12, 6 * h], [6 * h, 4 * h * h, -6 * h, 2 * h * h],
              [-12, -6 * h, 12, -6 * h], [6 * h, 2 * h * h, -6 * h, 4 * h * h]]
        el = [[c * v for v in row] for row in el]
        k = assemble(n, 2, el)
        load = [Q(0)] * (2 * n + 2)
        load[2 * n] = P["F"]
        u, reac = constrained(k, load, {0: Q(0), 1: Q(0)})
        ends = [[sum(x * y for x, y in zip(row, u[2 * e:2 * e + 4]))
                 for row in el] for e in range(n)]
        # Section forces: minus the start end force, plus the end one.
        moments = [m for f in ends for m in (-f[1], f[3])]
        shears = [v for f in ends for v in (-f[0], f[2])]
        w, th = u[0::2], u[1::2]
        out = {f"w_{m}": w[i] for m, i in at.items()}
        out.update({f"th_{m}": th[i] for m, i in at.items()})
        out.update(w_tip=w[n], theta_tip=th[n], r_y=reac[0],
                   mz_reac=reac[1], m_root=abs(reac[1]),
                   mz_min=min(moments), mz_max=max(moments),
                   vy_min=min(shears), vy_max=max(shears),
                   uy_min=min(w), uy_max=max(w))
        return out
    c = P["k"] * P["H"] / h  # one conductance per element column
    k = assemble(n, 1, [[c, -c], [-c, c]])
    t, reac = constrained(k, [Q(0)] * (n + 1), {0: P["T0"], n: P["T1"]})
    q = [-P["k"] * (t[i + 1] - t[i]) / h for i in range(n)]
    out = {f"t_{m}": t[i] for m, i in at.items()}
    out.update(t_0=t[0], t_l=t[n], t_min=min(t), t_max=max(t),
               qx_min=min(q), qx_max=max(q), q_mag=abs(q[0]),
               gy_amax=Q(0), r_left=reac[0], r_right=reac[n])
    return out


def exact_metrics():
    return {c["id"]: {m: r["value"]
                      for m, r in check_fields.all_refs(c).items()}
            for c in CASES}


class Corpus(unittest.TestCase):
    def test_files_on_disk_are_generated(self):
        files, manifest = generate.build()
        self.assertEqual(sorted(files),
                         sorted(p.name for p in HERE.glob("*.dgibi")))
        for name, text in files.items():
            self.assertEqual((HERE / name).read_text(), text, name)
        self.assertEqual(json.loads((HERE / "manifest.json").read_text()),
                         manifest)

    def test_no_sha_duplicate_in_the_whole_corpus(self):
        # Run evidence keeps a copy of every input it ran; a copy is not a case.
        corpus = HERE.parent
        shas = [hashlib.sha256(p.read_bytes()).hexdigest()
                for p in corpus.rglob("*.dgibi")
                if "evidence" not in p.relative_to(corpus).parts]
        ours = [c["sha256"] for c in CASES]
        self.assertEqual(len(set(ours)), len(ours))
        self.assertEqual([shas.count(s) for s in ours], [1] * len(ours))

    def test_variant_changes_one_parameter(self):
        bases = {c["family"]: c for c in CASES if c["variant"] == "base"}
        for case in CASES:
            base = bases[case["family"]]["parameters"]
            diff = [k for k, v in case["parameters"].items() if v != base[k]]
            want = [] if case["variant"] == "base" else [
                case["changed_parameter"]]
            self.assertEqual(diff, want, case["id"])

    def test_references_match_exact_solve(self):
        for case in CASES:
            p = {k: v["value"] for k, v in case["parameters"].items()}
            truth = independent(case["kind"], p)
            refs = check_fields.all_refs(case)
            self.assertEqual(sorted(refs), sorted(truth), case["id"])
            for name, ref in refs.items():
                want = float(truth[name])
                self.assertLessEqual(
                    abs(ref["value"] - want), 1e-12 * abs(want),
                    f"{case['id']} {name}")


class Judge(unittest.TestCase):
    def failures(self, metrics):
        return check_fields.judge(CASES, metrics)[0]

    def test_exact_outputs_pass(self):
        self.assertEqual(self.failures(exact_metrics()), [])

    def test_engine_ignoring_a_parameter_fails(self):
        for case in CASES:
            if case["variant"] == "base":
                continue
            metrics = exact_metrics()
            metrics[case["id"]] = metrics[f"{case['family']}_base"]
            self.assertTrue(self.failures(metrics), case["id"])

    def test_near_zero_uses_the_absolute_tolerance(self):
        metrics = exact_metrics()
        metrics["w4_bar_zero"]["u_mid"] = 0.5e-12
        self.assertEqual(self.failures(metrics), [])
        metrics["w4_bar_zero"]["u_mid"] = 2e-12
        self.assertTrue(self.failures(metrics))

    def test_missing_value_fails(self):
        metrics = exact_metrics()
        del metrics["w4_thermal_base"]["r_left"]
        self.assertTrue(self.failures(metrics))


if __name__ == "__main__":
    unittest.main()
