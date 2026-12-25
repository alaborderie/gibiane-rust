#!/usr/bin/env python3
"""Write the wave4-fields .dgibi inputs and manifest.json (deterministic).

Each family is one base case plus four variants. A variant differs from the
base by exactly one parameter. `references` use the metric names the harness
knows (harness/analytical.py); `field_references` hold the interior points,
reactions and field extrema that check_fields.py verifies.
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "harness"))
sys.dont_write_bytecode = True

from analytical import REFERENCES, RTOL  # noqa: E402

NEL = 8  # nodes at x = L/4, L/2, 3L/4
FRACTIONS = (("q1", 0.25), ("mid", 0.5), ("q3", 0.75))
# Absolute tolerance by unit: the only criterion near zero. Fixed before the
# first run. See README.md for the justification.
ATOL = {"m": 1e-12, "rad": 1e-12, "N": 1e-6, "N*m": 1e-6, "Pa": 1e-4,
        "K": 1e-9, "K/m": 1e-9, "W/m": 1e-6, "W/m^2": 1e-6}
UNITS = {"L": "m", "H": "m", "A": "m^2", "E": "Pa", "I": "m^4", "J": "m^4",
         "F": "N", "NU": "1", "N": "elements", "k": "W/(m*K)",
         "T0": "K", "T1": "K"}

# family: (kind, base parameters, {variant: (parameter, value)})
FAMILIES = {
    "w4_bar": ("bar",
               {"L": 1.6, "A": 4.0e-3, "E": 200.0e9, "F": 24000.0, "N": NEL},
               {"section": ("A", 1.0e-2), "amplitude": ("F", 60000.0),
                "sign": ("F", -24000.0), "zero": ("F", 0.0)}),
    "w4_beam": ("beam",
                {"L": 1.5, "A": 6.0e-3, "E": 200.0e9, "I": 5.0e-6,
                 "J": 1.0e-5, "NU": 0.3, "F": 800.0, "N": NEL},
                {"inertia": ("I", 1.25e-5), "amplitude": ("F", 2000.0),
                 "sign": ("F", -800.0), "zero": ("F", 0.0)}),
    "w4_thermal": ("thermal",
                   {"L": 0.8, "H": 0.2, "k": 25.0, "T0": 320.0, "T1": 380.0,
                    "N": NEL},
                   {"conductivity": ("k", 80.0), "amplitude": ("T1", 470.0),
                    "sign": ("T1", 260.0), "equal": ("T1", 320.0)}),
}


def bar_fields(p):
    L, A, E, F = p["L"], p["A"], p["E"], p["F"]
    tip = F * L / (E * A)
    out = {f"u_{n}": (F * s * L / (E * A), "m", "F*x/(E*A)")
           for n, s in FRACTIONS}
    out.update({
        "ux_min": (min(0.0, tip), "m", "min over x of F*x/(E*A)"),
        "ux_max": (max(0.0, tip), "m", "max over x of F*x/(E*A)"),
        "n_min": (F, "N", "N(x)=F"),
        "n_max": (F, "N", "N(x)=F"),
        "r_trans": (0.0, "N", "no transverse load"),
    })
    return out


def beam_fields(p):
    L, E, I, F = p["L"], p["E"], p["I"], p["F"]
    out = {}
    for n, s in FRACTIONS:
        x = s * L
        out[f"w_{n}"] = (F * x**2 * (3 * L - x) / (6 * E * I), "m",
                         "F*x^2*(3L-x)/(6*E*I)")
        out[f"th_{n}"] = (F * x * (2 * L - x) / (2 * E * I), "rad",
                          "F*x*(2L-x)/(2*E*I)")
    tip = F * L**3 / (3 * E * I)
    out.update({
        "uy_min": (min(0.0, tip), "m", "min over x of w(x)"),
        "uy_max": (max(0.0, tip), "m", "max over x of w(x)"),
        "mz_min": (min(0.0, F * L), "N*m", "min of M(x)=F*(L-x)"),
        "mz_max": (max(0.0, F * L), "N*m", "max of M(x)=F*(L-x)"),
        "vy_min": (F, "N", "V(x)=F"),
        "vy_max": (F, "N", "V(x)=F"),
        "mz_reac": (-F * L, "N*m", "-F*L (signed clamp moment)"),
    })
    return out


def thermal_fields(p):
    L, H, k, t0, t1 = p["L"], p["H"], p["k"], p["T0"], p["T1"]
    flow = k * (t1 - t0) * H / L  # per unit thickness
    out = {f"t_{n}": (t0 + (t1 - t0) * s, "K", "T0+(T1-T0)*x/L")
           for n, s in FRACTIONS if n != "mid"}
    out.update({
        "t_min": (min(t0, t1), "K", "min(T0,T1)"),
        "t_max": (max(t0, t1), "K", "max(T0,T1)"),
        "gy_amax": (0.0, "K/m", "adiabatic sides: dT/dy=0"),
        "r_left": (-flow, "W/m", "-k*(T1-T0)*H/L, heat to hold x=0"),
        "r_right": (flow, "W/m", "k*(T1-T0)*H/L, heat to hold x=L"),
    })
    return out


FIELDS = {"bar": bar_fields, "beam": beam_fields, "thermal": thermal_fields}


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


def probes(line, field, comp, prefix, var, point="0. 0."):
    """Read `field` at the three interior abscissas of `line`."""
    out = []
    for name, s in FRACTIONS:
        if prefix == "t" and name == "mid":
            continue  # t_mid is already emitted for the harness
        rest = point.split(" ", 1)[1]
        out += [f"PC = ({num(s)} '*' LL) {rest} ;",
                f"PP = 'POIN' {line} 'PROC' PC ;",
                f"{var} = 'EXTR' {field} '{comp}' PP ;"]
        out += emit(f"{prefix}_{name}", var)
    return out


def bar_body(p):
    out = [
        "'OPTI' 'DIME' 3 'ELEM' 'SEG2' ;",
        f"LL = {num(p['L'])} ;",
        f"AA = {num(p['A'])} ;",
        f"EE = {num(p['E'])} ;",
        f"FF = {num(p['F'])} ;",
        "P1 = 0. 0. 0. ;",
        "P2 = LL 0. 0. ;",
        f"LIG = 'DROI' {p['N']} P1 P2 ;",
        "MOD = 'MODE' LIG 'MECANIQUE' 'ELASTIQUE' 'BARR' ;",
        "MAT = 'MATE' MOD 'YOUN' EE 'NU' 0.3 'SECT' AA ;",
        "CLX = 'BLOQ' 'UX' P1 ;",
        "CLT = ('BLOQ' 'UY' LIG) 'ET' ('BLOQ' 'UZ' LIG) ;",
        "RTOT = ('RIGI' MOD MAT) 'ET' CLX 'ET' CLT ;",
        "SOL = 'RESO' RTOT ('FORC' 'FX' FF P2) ;",
        "UTIP = 'EXTR' SOL 'UX' P2 ;",
        "RX = 'EXTR' ('REAC' CLX SOL) 'FX' P1 ;",
        "SIG = 'SIGM' MOD MAT SOL ;",
        "NAX = 'EXCO' SIG 'EFFX' ;",
        "NMIN = 'MINI' NAX ;",
        "NMAX = 'MAXI' NAX ;",
        "SMIN = NMIN '/' AA ;",
        "SMAX = NMAX '/' AA ;",
        "UXF = 'EXCO' SOL 'UX' ;",
        "UMIN = 'MINI' UXF ;",
        "UMAX = 'MAXI' UXF ;",
        "RT = 'REAC' CLT SOL ;",
        "RTY = 'MAXI' ('EXCO' RT 'FY') 'ABS' ;",
        "RTZ = 'MAXI' ('EXCO' RT 'FZ') 'ABS' ;",
        "RTR = RTY '+' RTZ ;",
    ]
    for m, v in (("u_tip", "UTIP"), ("r_x", "RX"), ("sxx_min", "SMIN"),
                 ("sxx_max", "SMAX"), ("n_min", "NMIN"), ("n_max", "NMAX"),
                 ("ux_min", "UMIN"), ("ux_max", "UMAX"), ("r_trans", "RTR")):
        out += emit(m, v)
    return out + probes("LIG", "SOL", "UX", "u", "UP", "0. 0. 0.")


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
        "P1 = 0. 0. 0. ;",
        "P2 = LL 0. 0. ;",
        f"LIG = 'DROI' {p['N']} P1 P2 ;",
        "MOD = 'MODE' LIG 'MECANIQUE' 'ELASTIQUE' 'POUT' ;",
        "MAT = 'MATE' MOD 'YOUN' EE 'NU' XNU 'SECT' ASEC",
        "  'INRY' XIN 'INRZ' XIN 'TORS' XJT",
        "  'VECT' (0. 1. 0.) ;",
        "CLE = 'BLOQ' 'DEPL' 'ROTA' P1 ;",
        "RTOT = ('RIGI' MOD MAT) 'ET' CLE ;",
        "SOL = 'RESO' RTOT ('FORC' 'FY' FF P2) ;",
        "WTIP = 'EXTR' SOL 'UY' P2 ;",
        "TTIP = 'EXTR' SOL 'RZ' P2 ;",
        "REA = 'REAC' CLE SOL ;",
        "RY = 'EXTR' REA 'FY' P1 ;",
        "MZR = 'EXTR' REA 'MZ' P1 ;",
        "MRA = 'ABS' MZR ;",
        "SIG = 'SIGM' MOD MAT SOL ;",
        "MZF = 'EXCO' SIG 'MOMZ' ;",
        "VYF = 'EXCO' SIG 'EFFY' ;",
        "MZMIN = 'MINI' MZF ;",
        "MZMAX = 'MAXI' MZF ;",
        "VYMIN = 'MINI' VYF ;",
        "VYMAX = 'MAXI' VYF ;",
        "UYF = 'EXCO' SOL 'UY' ;",
        "UMIN = 'MINI' UYF ;",
        "UMAX = 'MAXI' UYF ;",
    ]
    for m, v in (("w_tip", "WTIP"), ("theta_tip", "TTIP"), ("r_y", "RY"),
                 ("m_root", "MRA"), ("mz_reac", "MZR"), ("mz_min", "MZMIN"),
                 ("mz_max", "MZMAX"), ("vy_min", "VYMIN"),
                 ("vy_max", "VYMAX"), ("uy_min", "UMIN"), ("uy_max", "UMAX")):
        out += emit(m, v)
    out += probes("LIG", "SOL", "UY", "w", "WP", "0. 0. 0.")
    return out + probes("LIG", "SOL", "RZ", "th", "TP", "0. 0. 0.")


def thermal_body(p):
    out = [
        "'OPTI' 'DIME' 2 'ELEM' 'QUA4' ;",
        f"LL = {num(p['L'])} ;",
        f"HH = {num(p['H'])} ;",
        f"KK = {num(p['k'])} ;",
        f"TG = {num(p['T0'])} ;",
        f"TD = {num(p['T1'])} ;",
        "P1 = 0. 0. ;",
        "P2 = LL 0. ;",
        "P3 = LL HH ;",
        "P4 = 0. HH ;",
        f"LBO = 'DROI' {p['N']} P1 P2 ;",
        "LRI = 'DROI' 2 P2 P3 ;",
        f"LTO = 'DROI' {p['N']} P3 P4 ;",
        "LLE = 'DROI' 2 P4 P1 ;",
        "SUR = 'DALL' LBO LRI LTO LLE ;",
        "MOD = 'MODE' SUR 'THERMIQUE' ;",
        "MAT = 'MATE' MOD 'K' KK ;",
        "CND = 'CONDUCTIVITE' MOD MAT ;",
        "BL0 = 'BLOQ' 'T' LLE ;",
        "BL1 = 'BLOQ' 'T' LRI ;",
        "IMP = ('DEPI' BL0 TG) 'ET' ('DEPI' BL1 TD) ;",
        "SOL = 'RESO' (CND 'ET' BL0 'ET' BL1) IMP ;",
        "TF = 'EXCO' SOL 'T' 'T' ;",
        "V0 = 'EXTR' TF 'T' P1 ;",
        "VL = 'EXTR' TF 'T' P2 ;",
        "XM = LL '/' 2. ;",
        "PMI = 'POIN' LBO 'PROC' (XM 0.) ;",
        "VM = 'EXTR' TF 'T' PMI ;",
        "GR = 'GRAD' MOD TF ;",
        "GX = 'EXCO' GR 'T,X' ;",
        "GY = 'EXCO' GR 'T,Y' ;",
        "MK = 0. '-' KK ;",
        "QMIN = MK '*' ('MAXI' GX) ;",
        "QMAX = MK '*' ('MINI' GX) ;",
        "QMAG = 'ABS' QMIN ;",
        "GYA = 'MAXI' GY 'ABS' ;",
        "TMIN = 'MINI' TF ;",
        "TMAX = 'MAXI' TF ;",
        "RL = 'MAXI' ('RESU' ('REAC' BL0 SOL)) ;",
        "RR = 'MAXI' ('RESU' ('REAC' BL1 SOL)) ;",
    ]
    for m, v in (("t_0", "V0"), ("t_l", "VL"), ("t_mid", "VM"),
                 ("qx_min", "QMIN"), ("qx_max", "QMAX"), ("q_mag", "QMAG"),
                 ("gy_amax", "GYA"), ("t_min", "TMIN"), ("t_max", "TMAX"),
                 ("r_left", "RL"), ("r_right", "RR")):
        out += emit(m, v)
    return out + probes("LBO", "TF", "T", "t", "TP")


BODIES = {"bar": bar_body, "beam": beam_body, "thermal": thermal_body}
TITLES = {"bar": "Clamped axial bar with tip force",
          "beam": "Euler-Bernoulli cantilever with tip transverse load",
          "thermal": "Uniform steady conduction, adiabatic sides"}


def source(case_id, kind, p):
    lines = [f"* {TITLES[kind]}. SI units.",
             f"* gibiane-rust original case {case_id}.",
             "'OPTI' 'ECHO' 0 ;"]
    lines += BODIES[kind](p) + ["'MESS' 'GBM_END' ;", "'FIN' ;"]
    long = [s for s in lines if len(s) > 72]
    assert not long, f"lines over 72 columns: {long}"
    return "\n".join(lines) + "\n"


def reference(value, unit, formula, atol=None):
    return {"value": value, "unit": unit, "formula": formula,
            "rtol": RTOL, "atol": ATOL[unit] if atol is None else atol}


def cases():
    """Yield (case_id, family, variant, changed parameter, kind, params)."""
    for family, (kind, base, variants) in FAMILIES.items():
        yield f"{family}_base", family, "base", None, kind, base
        for variant, (key, value) in variants.items():
            yield (f"{family}_{variant}", family, variant, key, kind,
                   {**base, key: value})


def build():
    """Return ({file name: text}, manifest)."""
    files, entries = {}, []
    for case_id, family, variant, changed, kind, p in cases():
        text = source(case_id, kind, p)
        files[f"{case_id}.dgibi"] = text
        refs = {m: reference(*r) for m, r in REFERENCES[kind](p).items()}
        fields = {m: reference(*r) for m, r in FIELDS[kind](p).items()}
        entries.append({
            "id": case_id, "kind": kind, "path": f"{case_id}.dgibi",
            "sha256": hashlib.sha256(text.encode()).hexdigest(),
            "family": family, "variant": variant,
            "changed_parameter": changed,
            "parameters": {k: {"value": v, "unit": UNITS[k]}
                           for k, v in p.items()},
            "references": refs,
            "field_references": fields,
            "expected_markers": [f"GBM {m} =" for m in {**refs, **fields}]
            + ["GBM_END"],
        })
    manifest = {
        "schema_version": 1,
        "corpus_version": "wave4-fields-1",
        "comparison_rule": "|a-b| <= atol + rtol*max(|a|,|b|)",
        "tolerance_rationale": (
            "Linear bar, Hermite beam and QUA4 conduction with a linear "
            "solution are nodally exact, so deviations are round-off. "
            "rtol=1e-6 for non-zero values; atol per unit for zero values. "
            "Fixed before the first run; see README.md."),
        "output_format": "GBM <metric> = <E23.15 real>; GBM_END when done",
        "cases": entries,
    }
    return files, manifest


def main():
    files, manifest = build()
    for name, text in files.items():
        (HERE / name).write_text(text)
    (HERE / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
