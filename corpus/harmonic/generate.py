#!/usr/bin/env python3
"""Writes the harmonic inputs and manifest.json. References are closed forms in
complex arithmetic, independent of the engine: with F = Fr cos(wt) + Fi sin(wt)
and U = Ur cos(wt) + Ui sin(wt), Ur + i Ui = (K - w2 M - i w C)^-1 (Fr + i Fi).
"""
import cmath
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent

MASS, STIFF, DAMP, FORCE = 2.0, 800.0, 4.0, 10.0  # kg, N/m, N.s/m, N
W0 = math.sqrt(STIFF / MASS)  # 20 rad/s

HEAD = """* {title}
* Original case of the gibiane-rust project. SI units: kg, N/m, N.s/m, N, m.
* Cast3M syntax and conventions: see docs/harmonic-response.md.
'OPTI' 'ECHO' 0 ;
'OPTI' 'DIME' 2 'ELEM' 'SEG2' ;
"""


def emit(name, variable):
    return f"'MESS' 'GBM {name} =' ('CHAI' 'FORMAT' '(E23.15)' {variable}) ;\n"


def sdof(title, omega, load, outputs):
    """One mass on a spring and a dashpot."""
    body = HEAD.format(title=title) + f"""P1 = 0. 0. ;
MM = {MASS!r} ;
KK = {STIFF!r} ;
CC = {DAMP!r} ;
FF = {FORCE!r} ;
W = {omega} ;
KS = 'RIGI' 'UX' KK P1 ;
MS = 'MASS' 'UX' MM P1 ;
CS = 'AMOR' (CC '/' KK) KS ;
KT = ('IMPE' KS 'RAIDEUR') 'ET' ('IMPE' MS W 'MASSE') 'ET'
  ('IMPE' CS W 'AMORTISSEMENT') ;
U = 'RESO' KT ('FORC' '{load}' FF P1) ;
UR = 'EXTR' U 'UX' P1 ;
UI = 'EXTR' U 'IUX' P1 ;
AMP = ((UR '*' UR) '+' (UI '*' UI)) '**' 0.5 ;
PHA = 'ATG' UI UR ;
"""
    body += "".join(emit(n, v) for n, v in outputs)
    return body + "'MESS' 'GBM_END' ;\n'FIN' ;\n"


def sdof_values(omega, imaginary_load=False):
    force = 1j * FORCE if imaginary_load else FORCE
    u = force / (STIFF - MASS * omega**2 - 1j * DAMP * omega)
    return {
        "ur": (u.real, "m"),
        "ui": (u.imag, "m"),
        "amp": (abs(u), "m"),
        "phase": (math.degrees(math.atan2(u.imag, u.real)), "deg"),
    }


# Chain: wall - k - m1 - k - m2 - k - wall, a dashpot to the ground on m1 only.
M2, K2, C2, F2, W2 = 1.0, 100.0, 3.0, 5.0, 12.0


def chain_values():
    a = K2 * 2 - M2 * W2**2 - 1j * W2 * C2
    d = K2 * 2 - M2 * W2**2
    det = a * d - K2 * K2
    u1, u2 = d * F2 / det, K2 * F2 / det
    wall = -K2 * u1  # force of the wall spring on the blocked node
    wall2 = -K2 * u2
    out = {}
    for name, z, unit in (("u1", u1, "m"), ("u2", u2, "m"),
                          ("r1", wall, "N"), ("r2", wall2, "N")):
        out[name + "r"] = (z.real, unit)
        out[name + "i"] = (z.imag, unit)
    return out


def chain():
    body = HEAD.format(title="Two coupled masses between two walls, one dashpot.")
    body += f"""* Bars of length 1 m and section 1 m2: stiffness E A / L = E.
KK = {K2!r} ;
MM = {M2!r} ;
CC = {C2!r} ;
FF = {F2!r} ;
W = {W2!r} ;
P0 = 0. 0. ;
P1 = 1. 0. ;
P2 = 2. 0. ;
P3 = 3. 0. ;
LIG = ('DROI' 1 P0 P1) 'ET' ('DROI' 1 P1 P2) 'ET' ('DROI' 1 P2 P3) ;
MO = 'MODE' LIG 'MECANIQUE' 'ELASTIQUE' 'BARR' ;
MA = 'MATE' MO 'YOUN' KK 'NU' 0. 'RHO' 0. 'SECT' 1. ;
BL = ('BLOQ' 'UY' LIG) 'ET' ('BLOQ' 'UX' P0) 'ET' ('BLOQ' 'UX' P3) ;
KS = ('RIGI' MO MA) 'ET' BL ;
MS = ('MASS' 'UX' MM P1) 'ET' ('MASS' 'UX' MM P2) ;
CS = 'AMOR' 1. ('RIGI' 'UX' CC P1) ;
KI = 'IMPE' KS 'RAIDEUR' ;
KT = KI 'ET' ('IMPE' MS W 'MASSE') 'ET' ('IMPE' CS W 'AMORTISSEMENT') ;
U = 'RESO' KT ('FORC' 'FX' FF P1) ;
RE = 'REAC' KI U ;
"""
    for name, field, comp, point in (
            ("u1r", "U", "UX", "P1"), ("u1i", "U", "IUX", "P1"),
            ("u2r", "U", "UX", "P2"), ("u2i", "U", "IUX", "P2"),
            ("r1r", "RE", "FX", "P0"), ("r1i", "RE", "IFX", "P0"),
            ("r2r", "RE", "FX", "P3"), ("r2i", "RE", "IFX", "P3")):
        body += f"V = 'EXTR' {field} '{comp}' {point} ;\n" + emit(name, "V")
    return body + "'MESS' 'GBM_END' ;\n'FIN' ;\n"


def cases():
    sweep = [("ur", "UR"), ("ui", "UI"), ("amp", "AMP"), ("phase", "PHA")]
    out = []
    for name, title, omega, w, load in (
            ("static_limit", "Damped oscillator at zero frequency.", "0.", 0.0, "FX"),
            ("below", "Damped oscillator below resonance.", "10.", 10.0, "FX"),
            ("resonance", "Damped oscillator at its natural pulsation.", "20.", W0, "FX"),
            ("above", "Damped oscillator above resonance, frequency given in Hz.",
             "(2. '*' PI) '*' 5.", 2 * math.pi * 5.0, "FX"),
            ("sine_load", "Damped oscillator under a sine load (imaginary part).",
             "10.", 10.0, "IFX")):
        values = sdof_values(w, load == "IFX")
        out.append((f"harm_sdof_{name}", sdof(title, omega, load, sweep), values))
    out.append(("harm_chain_two_dof", chain(), chain_values()))
    return out


NEGATIVE = {
    "harm_neg_undamped_resonance": (
        "Undamped oscillator driven at its natural frequency.",
        f"""P1 = 0. 0. ;
KS = 'RIGI' 'UX' {STIFF!r} P1 ;
MS = 'MASS' 'UX' {MASS!r} P1 ;
F0 = (({STIFF!r} '/' {MASS!r}) '**' 0.5) '/' (2. '*' PI) ;
W = (2. '*' PI) '*' F0 ;
KT = ('IMPE' KS 'RAIDEUR') 'ET' ('IMPE' MS W 'MASSE') ;
U = 'RESO' KT ('FORC' 'FX' 1. P1) ;
""", ["MATRICE SINGULIERE", "RESO"]),
    "harm_neg_mass_with_blocking": (
        "A blocking may only go through IMPE with the stiffness.",
        """P1 = 0. 0. ;
MS = ('MASS' 'UX' 1. P1) 'ET' ('BLOQ' 'UY' P1) ;
MI = 'IMPE' MS 10. 'MASSE' ;
""", ["VALEUR", "IMPE", "blocages"]),
}


def main():
    manifest = {
        "schema_version": 1,
        "corpus_version": "harmonic",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": "Algebraic solutions of at most four unknowns: rtol 1e-12, "
                               "atol 1e-14 for values that are exactly zero.",
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "execution_status": "Never run by Cast3M: syntax and conventions are unconfirmed by the oracle.",
        "cases": [],
    }
    negative = dict(manifest, corpus_version="harmonic-negative", cases=[])
    del negative["comparison_rule"], negative["tolerance_rationale"], negative["output_format"]

    def write(case_id, text):
        (HERE / f"{case_id}.dgibi").write_text(text)
        return {"id": case_id, "path": f"{case_id}.dgibi",
                "sha256": hashlib.sha256(text.encode()).hexdigest()}

    for case_id, text, values in cases():
        entry = write(case_id, text)
        entry.update(
            kind=case_id, parameters={},
            references={n: {"value": v, "unit": u, "rtol": 1e-12, "atol": 1e-14}
                        for n, (v, u) in values.items()},
            expected_markers=[f"GBM {n} =" for n in values] + ["GBM_END"])
        manifest["cases"].append(entry)
    for case_id, (title, body, contains) in NEGATIVE.items():
        entry = write(case_id, HEAD.format(title=title) + body + "'MESS' 'GBM_END' ;\n'FIN' ;\n")
        entry.update(expected_error=True, error_category="execution", expected_operator=contains[1],
                     engine_diagnostic={"contains": contains, "demonstrates_category": True})
        negative["cases"].append(entry)
    for name, data in (("manifest.json", manifest), ("negative.json", negative)):
        (HERE / name).write_text(json.dumps(data, indent=1) + "\n")


if __name__ == "__main__":
    main()
