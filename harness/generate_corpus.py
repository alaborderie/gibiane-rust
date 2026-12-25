#!/usr/bin/env python3
"""Generate corpus/v1 and corpus/analytical-variants (deterministic).

Gibiane only reads the first 72 columns of a line; the generator enforces it.
corpus/v1 is frozen once published: change a case by adding a new version.
"""
import hashlib
import json
from pathlib import Path

from analytical import REFERENCES, RTOL

ROOT = Path(__file__).resolve().parent.parent / "corpus"
END_MARKER = "GBM_END"

BASE = {
    "bar": {"L": 2.0, "A": 0.01, "E": 210.0e9, "F": 10000.0, "N": 10},
    "beam": {"L": 2.0, "A": 0.01, "E": 210.0e9, "I": 8.0e-6,
             "J": 1.6e-5, "NU": 0.3, "F": 1000.0, "N": 10},
    "thermal": {"L": 1.0, "H": 0.1, "k": 10.0, "T0": 300.0,
                "T1": 400.0, "N": 10},
}
ALTERNATE = {
    "bar": {"L": 0.75, "A": 2.5e-3, "E": 70.0e9, "F": -3500.0},
    "beam": {"L": 1.2, "E": 70.0e9, "I": 3.0e-6, "J": 6.0e-6,
             "F": -450.0},
    "thermal": {"L": 0.25, "H": 0.05, "k": 205.0, "T0": 350.0,
                "T1": 290.0},
}
NAMES = {"bar": "bar_axial", "beam": "beam_cantilever",
         "thermal": "thermal_1d"}


def num(x):
    """Gibiane real literal: always carries a decimal point."""
    s = repr(float(x)).upper()
    if "E" in s:
        mant, exp = s.split("E")
        if "." not in mant:
            mant += "."
        s = mant + "E" + str(int(exp))
    return s


def emit(metric, var):
    return [f"'MESS' 'GBM {metric} ='",
            f"  ('CHAI' 'FORMAT' '(E23.15)' {var}) ;"]


def bar_body(p):
    out = [
        "'OPTI' 'DIME' 3 'ELEM' 'SEG2' ;",
        f"LL = {num(p['L'])} ;",
        f"AA = {num(p['A'])} ;",
        f"EE = {num(p['E'])} ;",
        f"FF = {num(p['F'])} ;",
        f"NEL = {p['N']} ;",
        "P1 = 0. 0. 0. ;",
        "P2 = LL 0. 0. ;",
        "LIG = 'DROI' NEL P1 P2 ;",
        "MO1 = 'MODE' LIG 'MECANIQUE' 'ELASTIQUE' 'BARR' ;",
        "MA1 = 'MATE' MO1 'YOUN' EE 'NU' 0.3 'SECT' AA ;",
        "RI1 = 'RIGI' MO1 MA1 ;",
        "CLX = 'BLOQ' 'UX' P1 ;",
        "CLY = 'BLOQ' 'UY' LIG ;",
        "CLZ = 'BLOQ' 'UZ' LIG ;",
        "RTOT = RI1 'ET' CLX 'ET' CLY 'ET' CLZ ;",
        "F1 = 'FORC' 'FX' FF P2 ;",
        "U1 = 'RESO' RTOT F1 ;",
        "UTIP = 'EXTR' U1 'UX' P2 ;",
        "RE1 = 'REAC' CLX U1 ;",
        "RX = 'EXTR' RE1 'FX' P1 ;",
        "SIG = 'SIGM' MO1 MA1 U1 ;",
        "NAX = 'EXCO' SIG 'EFFX' ;",
        "SMIN = ('MINI' NAX) '/' AA ;",
        "SMAX = ('MAXI' NAX) '/' AA ;",
    ]
    for m, v in (("u_tip", "UTIP"), ("r_x", "RX"),
                 ("sxx_min", "SMIN"), ("sxx_max", "SMAX")):
        out += emit(m, v)
    return out


def beam_body(p):
    out = [
        "'OPTI' 'DIME' 3 'ELEM' 'SEG2' ;",
        f"LL = {num(p['L'])} ;",
        f"ASEC = {num(p['A'])} ;",
        f"EE = {num(p['E'])} ;",
        f"XNU = {num(p['NU'])} ;",
        f"XIN = {num(p['I'])} ;",
        f"XJT = {num(p['J'])} ;",
        f"FF = {num(p['F'])} ;",
        f"NEL = {p['N']} ;",
        "P1 = 0. 0. 0. ;",
        "P2 = LL 0. 0. ;",
        "LIG = 'DROI' NEL P1 P2 ;",
        "MO1 = 'MODE' LIG 'MECANIQUE' 'ELASTIQUE' 'POUT' ;",
        "MA1 = 'MATE' MO1 'YOUN' EE 'NU' XNU 'SECT' ASEC",
        "  'INRY' XIN 'INRZ' XIN 'TORS' XJT",
        "  'VECT' (0. 1. 0.) ;",
        "RI1 = 'RIGI' MO1 MA1 ;",
        "CL1 = 'BLOQ' 'DEPL' 'ROTA' P1 ;",
        "F1 = 'FORC' 'FY' FF P2 ;",
        "U1 = 'RESO' (RI1 'ET' CL1) F1 ;",
        "WTIP = 'EXTR' U1 'UY' P2 ;",
        "TTIP = 'EXTR' U1 'RZ' P2 ;",
        "RE1 = 'REAC' CL1 U1 ;",
        "RY = 'EXTR' RE1 'FY' P1 ;",
        "XMZ = 'EXTR' RE1 'MZ' P1 ;",
        "XMR = 'ABS' XMZ ;",
    ]
    # The reference magnitudes are positive for F > 0; signs follow F.
    for m, v in (("w_tip", "WTIP"), ("theta_tip", "TTIP"),
                 ("r_y", "RY"), ("m_root", "XMR")):
        out += emit(m, v)
    return out


def thermal_body(p):
    out = [
        "'OPTI' 'DIME' 2 'ELEM' 'QUA4' ;",
        f"LL = {num(p['L'])} ;",
        f"HH = {num(p['H'])} ;",
        f"KK = {num(p['k'])} ;",
        f"TG = {num(p['T0'])} ;",
        f"TD = {num(p['T1'])} ;",
        f"NEL = {p['N']} ;",
        "P1 = 0. 0. ;",
        "P2 = LL 0. ;",
        "P3 = LL HH ;",
        "P4 = 0. HH ;",
        "LBO = 'DROI' NEL P1 P2 ;",
        "LRI = 'DROI' 1 P2 P3 ;",
        "LTO = 'DROI' NEL P3 P4 ;",
        "LLE = 'DROI' 1 P4 P1 ;",
        "SUR = 'DALL' LBO LRI LTO LLE ;",
        "MO1 = 'MODE' SUR 'THERMIQUE' ;",
        "MA1 = 'MATE' MO1 'K' KK ;",
        "CND = 'CONDUCTIVITE' MO1 MA1 ;",
        "BL0 = 'BLOQ' 'T' LLE ;",
        "BL1 = 'BLOQ' 'T' LRI ;",
        "TI0 = 'DEPI' BL0 TG ;",
        "TI1 = 'DEPI' BL1 TD ;",
        "TE = 'RESO' (CND 'ET' BL0 'ET' BL1) (TI0 'ET' TI1) ;",
        "V0 = 'EXTR' TE 'T' P1 ;",
        "VL = 'EXTR' TE 'T' P2 ;",
    ]
    metrics = [("t_0", "V0"), ("t_l", "VL")]
    if p["N"] % 2 == 0:
        out += ["XM = LL '/' 2. ;",
                "PCT = XM 0. ;",
                "PMID = 'POIN' LBO 'PROC' PCT ;",
                "VM = 'EXTR' TE 'T' PMID ;"]
        metrics.append(("t_mid", "VM"))
    out += [
        "GR = 'GRAD' MO1 TE ;",
        "GX = 'EXCO' GR 'T,X' ;",
        "MK = 0. '-' KK ;",
        "QMIN = MK '*' ('MAXI' GX) ;",
        "QMAX = MK '*' ('MINI' GX) ;",
        "QMAG = 'ABS' QMIN ;",
    ]
    metrics += [("qx_min", "QMIN"), ("qx_max", "QMAX"), ("q_mag", "QMAG")]
    for m, v in metrics:
        out += emit(m, v)
    return out


BODIES = {"bar": bar_body, "beam": beam_body, "thermal": thermal_body}
UNITS = {"L": "m", "H": "m", "A": "m^2", "E": "Pa", "I": "m^4", "J": "m^4",
         "F": "N", "NU": "1", "N": "elements", "k": "W/(m*K)",
         "T0": "K", "T1": "K"}
TITLES = {
    "bar": "Clamped axial bar with tip force",
    "beam": "Euler-Bernoulli cantilever with tip transverse load",
    "thermal": "Steady 1D heat conduction (strip, adiabatic sides)",
}


def source(kind, p):
    lines = [f"* {TITLES[kind]}. SI units.",
             "* Original case of the gibiane-rust project.",
             "'OPTI' 'ECHO' 0 ;"]
    lines += BODIES[kind](p)
    lines += [f"'MESS' '{END_MARKER}' ;", "'FIN' ;"]
    long = [s for s in lines if len(s) > 72]
    assert not long, f"lines over 72 columns: {long}"
    return "\n".join(lines) + "\n"


def case_entry(case_id, path, kind, p, text):
    refs = REFERENCES[kind](p)
    return {
        "id": case_id,
        "kind": kind,
        "path": path,
        "sha256": hashlib.sha256(text.encode()).hexdigest(),
        "parameters": {k: {"value": p[k], "unit": UNITS[k]} for k in p},
        "references": {
            m: {"value": v, "unit": u, "formula": f,
                "rtol": RTOL, "atol": a}
            for m, (v, u, f, a) in refs.items()
        },
        "expected_markers": [f"GBM {m} =" for m in refs] + [END_MARKER],
    }


# Text of the published corpus-v1, which cannot change (F > 0 there).
V1_FORMULAS = {"m_root": "F*L (magnitude of clamp moment)"}


def write_set(directory, version, cases):
    directory.mkdir(parents=True, exist_ok=True)
    entries = []
    for case_id, kind, p in cases:
        text = source(kind, p)
        (directory / f"{case_id}.dgibi").write_text(text)
        entry = case_entry(case_id, f"{case_id}.dgibi", kind, p, text)
        if version == "v1":
            for metric, formula in V1_FORMULAS.items():
                if metric in entry["references"]:
                    entry["references"][metric]["formula"] = formula
        entries.append(entry)
    manifest = {
        "schema_version": 1,
        "corpus_version": version,
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": (
            "Every case is nodally exact for its elements, so deviations are "
            "solver round-off only. rtol=1e-6 leaves margin over double "
            "precision conditioning at N<=20; atol is set per unit, at least "
            "six orders below the reference magnitude, and only governs "
            "near-zero values."),
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "cases": entries,
    }
    (directory / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n")


def main():
    write_set(ROOT / "v1", "v1",
              [(NAMES[k], k, BASE[k]) for k in BASE])
    variants = []
    for k in BASE:
        for n in (1, 4, 10, 20):
            variants.append((f"{NAMES[k]}_n{n:02d}", k, {**BASE[k], "N": n}))
        variants.append((f"{NAMES[k]}_alt_n04", k,
                         {**BASE[k], **ALTERNATE[k], "N": 4}))
    write_set(ROOT / "analytical-variants", "analytical-variants-1", variants)


if __name__ == "__main__":
    main()
