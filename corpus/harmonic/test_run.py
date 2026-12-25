#!/usr/bin/env python3
"""Verdicts of run.py on simulated runs. No engine and no Cast3M run here: these
tests check the judge and prove nothing about compatibility."""
import contextlib
import io
import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import run

CASES = [c for name in ("manifest.json", "negative.json")
         for c in json.loads((run.HERE / name).read_text())["cases"]]
OPERATOR = {"harm_neg_undamped_resonance": "RESO", "harm_neg_mass_with_blocking": "IMPE"}
DIAGNOSTIC = {
    "harm_neg_undamped_resonance":
        " ***** ERREUR ***** MATRICE SINGULIERE dans l'operateur RESO (ligne 12)\n matrice singuliere\n",
    "harm_neg_mass_with_blocking":
        " ***** ERREUR ***** VALEUR dans l'operateur IMPE (ligne 8)\n une matrice avec blocages\n",
}


def values(case, change=0.0):
    return "".join(f" GBM {n} = {r['value'] + change!r}\n" for n, r in case["references"].items())


def success(case):
    return values(case) + " GBM_END\n" if "references" in case else " GBM_END\n"


def expected(case):
    """What a sound run of this case prints, on either side."""
    return DIAGNOSTIC.get(case["id"]) or success(case)


def oracle_error(case):
    return f" ***** ERREUR   21 ***** dans l'operateur {OPERATOR.get(case['id'], 'RESO')}\n"


OTHER = " ***** ERREUR    5 ***** dans l'operateur OPTI\n"
# A MESS of a quantity named ERREUR: excused on stdout, where MESS prints.
MEASURE = " ERREUR 1.0E+00\n"

# name: (exit code, status, stdout[, stderr]) of the simulated oracle runner.
ORACLE = {
    "success": lambda c: (0, "ok", success(c)),
    "identified error": lambda c: (1, "cast3m_error", oracle_error(c)),
    "identified error on stderr": lambda c: (1, "cast3m_error", "", oracle_error(c)),
    "other operator": lambda c: (1, "cast3m_error", OTHER),
    "other error first": lambda c: (1, "cast3m_error", OTHER + oracle_error(c)),
    "other error last": lambda c: (1, "cast3m_error", oracle_error(c) + OTHER),
    "other error on stderr": lambda c: (1, "cast3m_error", oracle_error(c), OTHER),
    "other error on stdout": lambda c: (1, "cast3m_error", OTHER, oracle_error(c)),
    "identified error twice": lambda c: (1, "cast3m_error", 2 * oracle_error(c)),
    "measure on stdout": lambda c: (0, "ok", MEASURE + success(c)),
    "measure on stderr": lambda c: (0, "ok", success(c), MEASURE),
    "banner on stderr": lambda c: (0, "ok", success(c), " ***** ERREUR 0\n"),
    "error and measure on stdout": lambda c: (1, "cast3m_error", MEASURE + oracle_error(c)),
    "error and measure on stderr": lambda c: (1, "cast3m_error", oracle_error(c), MEASURE),
    "unnamed error": lambda c: (1, "cast3m_error", " ARRET ANORMAL\n"),
    "error next to the values": lambda c: (1, "cast3m_error", success(c) + " ***** ERREUR 42\n"),
    "error the runner missed": lambda c: (0, "ok", success(c) + " une ERREUR est survenue\n"),
    "crash": lambda c: (3, "crash", oracle_error(c)),
    "timeout": lambda c: (4, "timeout", oracle_error(c)),
    "usage": lambda c: (2, None, ""),
    "status against exit code": lambda c: (0, "cast3m_error", oracle_error(c)),
    "unverified": lambda c: (0, "ok", success(c)),
    "blocked": lambda c: (77, "blocked", ""),
}
# name: (exit code, stdout[, stderr]) of the simulated engine; None is a timeout.
ENGINE = {
    "expected": lambda c: (int("references" not in c), expected(c)),
    "expected on stderr": lambda c: (int("references" not in c), "", expected(c)),
    "other error first": lambda c: (1, OTHER + expected(c)),
    "other error last": lambda c: (1, expected(c) + OTHER),
    "other error on stderr": lambda c: (1, expected(c), OTHER),
    "other error on stdout": lambda c: (1, OTHER, expected(c)),
    "expected twice": lambda c: (1, 2 * expected(c)),
    "measure on stdout": lambda c: (int("references" not in c), MEASURE + expected(c)),
    "measure on stderr": lambda c: (int("references" not in c), expected(c), MEASURE),
    "banner on stderr": lambda c: (int("references" not in c), expected(c), " ***** ERREUR 0\n"),
    "success": lambda c: (0, success(c)),
    "declared error, exit 0": lambda c: (0, DIAGNOSTIC.get(c["id"], oracle_error(c))),
    "error next to the values": lambda c: (0, success(c) + " ***** ERREUR 42\n"),
    "other error": lambda c: (1, " ***** ERREUR ***** SYNTAXE (ligne 1)\n mot inconnu RESO IMPE\n"),
    "words outside the diagnostic": lambda c: (
        1, " MATRICE SINGULIERE RESO VALEUR IMPE blocages\n ***** ERREUR ***** SYNTAXE\n x\n"),
    "panic": lambda c: (101, DIAGNOSTIC.get(c["id"], "") + "thread main panicked at\n"),
    "signal": lambda c: (-9, expected(c)),
    "timeout": lambda c: None,
    "wrong values": lambda c: (0, (values(c, 1.0) if "references" in c else "") + " GBM_END\n"),
    "end marker missing": lambda c: (0, values(c) if "references" in c else ""),
}


class Verdicts(unittest.TestCase):
    def run_main(self, oracle, engine):
        """Exit code and records of run.py with both programs simulated."""
        by_path = {c["path"]: c for c in CASES}
        calls = []

        def simulate(args, **_):
            case = by_path[Path(args[1]).name]
            if len(args) == 2:
                calls.append("engine")
                answer = ENGINE[engine](case)
                if answer is None:
                    raise subprocess.TimeoutExpired(args, 60)
                return subprocess.CompletedProcess(args, *answer, *[""] * (3 - len(answer)))
            calls.append("oracle")
            code, status, listing, *err = ORACLE[oracle](case)
            out = Path(args[2])
            out.mkdir(parents=True)
            (out / "stdout.log").write_text(listing)
            (out / "stderr.log").write_text("".join(err))
            if status:
                (out / "result.json").write_text(json.dumps({
                    "status": status, "reason": "simulated",
                    "oracle_verified": oracle not in ("unverified", "blocked"),
                    "business_error": status == "cast3m_error",
                    "stdout_log": str(out / "stdout.log"), "stderr_log": str(out / "stderr.log")}))
            return subprocess.CompletedProcess(args, code, "", "")

        with tempfile.TemporaryDirectory() as tmp, patch.object(subprocess, "run", simulate), \
                contextlib.redirect_stdout(io.StringIO()):
            code = run.main(["engine", f"{tmp}/evidence"])
            records = json.loads(Path(tmp, "evidence/summary.json").read_text())
        self.assertEqual(calls, ["oracle"] * len(CASES) + ["engine"] * len(CASES))
        return code, records

    def check(self, side, records, positive, negative):
        for record in records:
            want = negative if record["id"] in OPERATOR else positive
            self.assertEqual(record[side], want, record)
            self.assertEqual(want == "PASS", not record[f"{side}_problems"], record)

    def test_oracle_verdicts(self):
        matrix = {name: ("FAIL", "FAIL") for name in ORACLE} | {
            "success": ("PASS", "FAIL"),
            "identified error": ("FAIL", "PASS"),
            "identified error on stderr": ("FAIL", "PASS"),
            "error and measure on stdout": ("FAIL", "PASS"),
            "measure on stdout": ("PASS", "FAIL"),
            "blocked": ("BLOCKED", "BLOCKED"),
        }
        for name, (positive, negative) in matrix.items():
            with self.subTest(oracle=name):
                code, records = self.run_main(name, "expected")
                self.check("oracle", records, positive, negative)
                self.check("engine", records, "PASS", "PASS")
                self.assertEqual(code, 2 if name == "blocked" else 1)

    def test_engine_verdicts(self):
        matrix = {name: ("FAIL", "FAIL") for name in ENGINE} | {
            "expected": ("PASS", "PASS"), "expected on stderr": ("PASS", "PASS"),
            "measure on stdout": ("PASS", "PASS"), "success": ("PASS", "FAIL")}
        for name, (positive, negative) in matrix.items():
            with self.subTest(engine=name):
                code, records = self.run_main("blocked", name)
                self.check("engine", records, positive, negative)
                self.assertEqual(code, 2 if (positive, negative) == ("PASS", "PASS") else 1)

    def test_everything_as_expected(self):
        sound = lambda c: ORACLE["identified error" if c["id"] in OPERATOR else "success"](c)
        with patch.dict(ORACLE, sound=sound):
            code, records = self.run_main("sound", "expected")
        self.check("oracle", records, "PASS", "PASS")
        self.assertEqual(code, 0)


if __name__ == "__main__":
    unittest.main()
