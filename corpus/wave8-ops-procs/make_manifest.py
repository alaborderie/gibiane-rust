#!/usr/bin/env python3
"""Writes the cases and manifest.json. References come from the closed forms below,
never from an engine: no run is read here."""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = []
AREA = "AIRE = INTG ('MODE' S 'THERMIQUE') ('MANU' 'CHPO' S 1 'T' 1.) ;"


def case(name, items, lines, why, unit="1", checks=(), words=None, files=None, vectors=None, error=None):
    text = "\n".join(["OPTI ECHO 0 ;", *lines, "FIN ;", ""])
    (HERE / f"{name}.dgibi").write_text(text)
    entry = {"id": name, "path": f"{name}.dgibi", "sha256": hashlib.sha256(text.encode()).hexdigest(),
             "items": items.split(), "justification": why, "unit": unit}
    for key, value in [("checks", list(checks)), ("words", words), ("files", files),
                       ("vectors", vectors), ("expected_error", error)]:
        if value:
            entry[key] = value
    CASES.append(entry)


def refuse(name, items, lines, category, operator, why):
    """The last line of `lines` must fail, in `operator`; the engine must not go past it."""
    case(name, items, [*lines, "MESS 'APRES' 1 ;"], why,
         error={"category": category, "operator": operator, "forbidden_label": "APRES"})


def out(label, *values):
    """One line per value would hide a missing one: all values of a label share a line."""
    return f"MESS '{label}' (CHAI 'FORMAT' '(E25.16)' {' '.join(values)}) ;"


def value(label, *values, rtol=1e-12, atol=0.0):
    return {"label": label, "values": list(values), "rtol": rtol, "atol": atol}


def said(label, *expressions):
    return f"MESS '{label}' {' '.join(expressions)} ;"


# --- Expressions -----------------------------------------------------------
EXPR = "language_control.expressions"
case("expr_left_to_right", EXPR, [
    said("ENT", "(1 + 2 * 3)", "(1 + (2 * 3))", "(2 ** 3 ** 2)", "(2 ** (3 ** 2))", "(10 - 4 - 3)",
         "(10 - (4 - 3))", "(-2 ** 2)", "(0 - (2 ** 2))", "(2 + 3 * 4 - 5)"),
    "X = 3 ; Y = - X ; Z = 5 - X ;", said("SIGN", "Y", "Z", "(X-1)", "(X * -2)")],
    "No precedence: the leftmost operator runs first, parentheses change it. A sign glued to a "
    "literal belongs to it, so -2 ** 2 is 4.",
    checks=[value("ENT", 9, 7, 64, 512, 3, 9, 4, -4, 15), value("SIGN", -3, 2, 2, -6)])
case("expr_mixed_numbers", EXPR, [
    said("ENT", "(7 / 2)", "(-7 / 2)", "(7 / -2)", "(1 / 3 * 3)"),
    out("REEL", "(7. / 2)", "(7 / 2.)", "(1 + 0.5)", "(2 ** 0.5)", "(2. ** -2)", "(1.E-3 * 1000)"),
    said("TYPE", "(TYPE (1 + 1))", "(TYPE (1 + 1.))", "(TYPE (7 / 2))"),
    "L = (LECT 1 2 3) ** 2 ; M = 2 ** (LECT 0 1 10) ;",
    said("LIST", "(EXTR L 1)", "(EXTR L 2)", "(EXTR L 3)", "(EXTR M 1)", "(EXTR M 2)", "(EXTR M 3)")],
    "Two ENTIER divide towards zero, one FLOTTANT makes the result one. Powers of a LISTENTI.",
    checks=[value("ENT", 3, -3, -3, 0), value("REEL", 3.5, 3.5, 1.5, math.sqrt(2), 0.25, 1.0),
            value("LIST", 1, 4, 9, 1, 2, 1024)], words={"TYPE": ["ENTIER", "FLOTTANT", "ENTIER"]})
case("expr_logic", EXPR, [
    "V = VRAI ; F = FAUX ;",
    said("ET", "(V ET V)", "(V ET F)", "(F ET V)", "(F ET F)"),
    said("OU", "(V OU V)", "(V OU F)", "(F OU V)", "(F OU F)"),
    said("NON", "(NON V)", "(NON F)", "(NON (V OU F))", "(NON (V ET F))"),
    said("ORDRE", "(1 < 2)", "(2 < 2)", "(2 <EG 2)", "(2 >EG 3)", "(3 > 2)", "(1.5 < 2)", "(2 > 1.5)"),
    said("EGAL", "(1 EGA 1)", "(1 NEG 1)", "(V EGA V)", "('AB' EGA 'AB  ')", "('AB' NEG 'AC')",
         "(1. EGA 1.05 0.1)", "(1. EGA 1.05 0.01)"),
    "DEUX = (1 < 2) ET (3 > 2) OU F ;", said("SUITE", "DEUX")],
    "Truth tables, orders and equalities, with trailing blanks and a tolerance.",
    words={"ET": "VRAI FAUX FAUX FAUX".split(), "OU": "VRAI VRAI VRAI FAUX".split(),
           "NON": "FAUX VRAI FAUX VRAI".split(), "ORDRE": "VRAI FAUX VRAI FAUX VRAI VRAI VRAI".split(),
           "EGAL": "VRAI FAUX VRAI VRAI VRAI VRAI FAUX".split(), "SUITE": ["VRAI"]})
case("expr_large_integers", EXPR, [
    "N = 9007199254740993 ; R = 9007199254740992. ;",
    said("GRAND", "(N > R)", "(R < N)", "(N <EG R)", "(N EGA R)", "(R EGA N)", "(9223372036854775807 < 1.E30)",
         "(9223372036854775807 EGA 1.E30)")],
    "2^53 + 1 is above the double 2^53, although it rounds to it.",
    words={"GRAND": "VRAI VRAI FAUX FAUX FAUX VRAI FAUX".split()})
case("expr_integer_tolerance", EXPR, [
    "N = 9007199254740993 ; M = 9007199254740992 ; R = 9007199254740992. ; G = 9223372036854775807 ; P = 0 - G - 1 ;",
    said("ZERO", "(R EGA N 0.)", "(N EGA M 0.)", "(N EGA R 0.)", "(R EGA M 0.)", "(R NEG N 0.)", "(N NEG M 0.)"),
    said("DEMI", "(R EGA N 0.5)", "(N EGA M 0.5)", "(R EGA N 1.)", "(N EGA M 1.)"),
    said("LOIN", "(G EGA P 1.8E19)", "(G EGA P 1.9E19)")],
    "2^53 + 1 and 2^53 differ by 1, whatever the tolerance and the types. The ends of ENTIER differ by "
    "2^64 - 1, about 1.845E19.",
    words={"ZERO": "FAUX FAUX FAUX VRAI VRAI VRAI".split(), "DEMI": "FAUX FAUX VRAI VRAI".split(),
           "LOIN": ["FAUX", "VRAI"]})
case("expr_exact_distance", EXPR, [
    "N = 9007199254740993 ; R = 4503599627370495.5 ; G = 9223372036854775807 ; P = 9223372036854775808. ;",
    said("DEMI", "(R EGA N 4503599627370496.)", "(R NEG N 4503599627370496.)", "(N EGA R 4503599627370496.)",
         "(R EGA N 4503599627370498.)"),
    said("LOIN", "(1.E40 EGA 1 1.E39)", "(1.E40 NEG 1 1.E39)", "(1 EGA 1.E40 1.E39)", "(1.E40 EGA 1 1.E40)",
         "(1.E40 EGA -1 1.E40)"),
    said("BORD", "(G EGA P 0.5)", "(G EGA P 1.)", "(5.E-324 EGA 0 5.E-324)", "(1.E-323 EGA 0 5.E-324)",
         "(3. EGA 3 (-1.))")],
    "2^53 + 1 is 2^52 + 1.5 away from 2^52 - 0.5. 1E40 - 1 is above 1E39, below 1E40; 1E40 + 1 is above it. "
    "2^63 - 1 is 1 away from 2^63.",
    words={"DEMI": "FAUX VRAI FAUX VRAI".split(), "LOIN": "FAUX VRAI FAUX VRAI FAUX".split(),
           "BORD": "FAUX VRAI VRAI FAUX FAUX".split()})
case("expr_strings", EXPR, [
    "A = 'abc' ; B = A ET 'def' ; C = CHAI 'x' 12 'y' ;",
    said("MOTS", "B", "C", "(EXTR B 2 4)", "(CHAN 'MAJU' B)", "(TYPE B)"),
    said("LONG", "(DIME B)", "(DIME C)")],
    "Concatenation by ET and CHAI, substring, length.",
    words={"MOTS": ["abcdef", "x12y", "bcd", "ABCDEF", "MOT"]}, checks=[value("LONG", 6, 4)])
for name, expression, category, operator, why in [
        ("entier", "1 / 0", "ARITHMETIQUE", "/", "Integer division by zero."),
        ("reel", "1. / 0.", "ARITHMETIQUE", "/", "Real division by zero."),
        ("liste", "(PROG 1. 2.) / 0", "ARITHMETIQUE", "/", "Every value of a list divided by zero."),
        ("court_circuit", "FAUX ET (1 / 0 EGA 1)", "ARITHMETIQUE", "/", "No short-circuit: both sides are evaluated."),
        ("debordement", "9223372036854775807 + 1", "ARITHMETIQUE", "+", "ENTIER overflow never wraps."),
        ("puissance", "2 ** -1", "ARITHMETIQUE", "**", "An ENTIER has no negative power."),
        ("racine", "(-8.) ** 0.5", "ARITHMETIQUE", "**", "Not a real number."),
        ("types", "1 ET 2", "OPERANDE", "ET", "ET joins LOGIQUE or objects, not numbers."),
        ("ou_nombre", "VRAI OU 1", "OPERANDE", "OU", "OU needs two LOGIQUE."),
        ("ordre_mots", "'A' < 'B'", "OPERANDE", "<", "MOT have no order."),
        ("un_cote", "1 +", "OPERANDE", "+", "An infix operator needs both sides.")]:
    refuse(f"neg_expr_{name}", EXPR, [f"X = {expression} ;"], category, operator, why)

# --- TEMPS -----------------------------------------------------------------
TEMPS = "language_control.TEMPS"
case("temps_monotone", TEMPS, [
    "T0 = TEMPS 'CPU' ; X = 0. ; REPE B 60000 ; X = X + 1. ; FIN B ;",
    "T1 = TEMPS 'CPU' ; H1 = TEMPS 'HORL' ; TEMPS 'ZERO' ; T2 = TEMPS 'CPU' ; H2 = TEMPS 'HORL' ; TEMPS ;",
    said("SIGNE", "(T0 >EG 0)", "(T1 >EG T0)", "(T1 > 0)", "(T2 >EG 0)", "(T2 <EG T1)", "(H2 >EG H1)",
         "(H1 > 1700000000)"),
    said("TYPE", "(TYPE T1)", "(TYPE H1)")],
    "Processor time (ms) and clock (s since 1970) never go back, ZERO restarts the first. No duration is "
    "asserted: it depends on the machine.", unit="ms, s",
    words={"SIGNE": ["VRAI"] * 7, "TYPE": ["ENTIER", "ENTIER"]})
refuse("neg_temps_sans_valeur", TEMPS, ["T = TEMPS ;"], "OPERANDE", "TEMP", "Alone, TEMPS prints and returns nothing.")
refuse("neg_temps_place", TEMPS, ["T = TEMPS 'PLACE' ;"], "NON DISPONIBLE", "TEMP", "Memory readout is not provided.")

# --- VECTEUR ---------------------------------------------------------------
VECT = "objects.VECTEUR"
FIELD = ["OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 10. 0. ; L = DROI 1 A B ;",
         "F = ('MANU' 'CHPO' A 2 'UX' 3. 'UY' 4.) ET ('MANU' 'CHPO' B 2 'UX' -4. 'UY' 3.) ;"]
case("vect_arrows", VECT, [
    *FIELD, "V = VECT F 0.5 (MOTS 'UX' 'UY') 'ROUG' ; W = (VECT F 'VERT') ET V ;",
    said("TYPE", "(TYPE V)", "(TYPE W)"), "OPTI TRAC 'SVG' 'FTRA' 'v.svg' ; TRAC (V ET (COUL V 'BLEU')) L ;"],
    "Arrows of 0.5 (3, 4) and 0.5 (-4, 3) in the units of the line drawn from 0 to 10. The picture "
    "rounds to 0.01 point.", unit="m",
    words={"TYPE": ["VECTEUR", "VECTEUR"]},
    vectors={"file": "v.svg", "reference_length": 10.0, "colours": 3,
             "arrows": [[1.5, 2.0], [-2.0, 1.5], [1.5, 2.0], [-2.0, 1.5]], "atol": 1e-3})
refuse("neg_vect_composante", VECT, [*FIELD, "V = VECT F (MOTS 'QX' 'QY') ;"], "VALEUR", "VECT",
       "Unknown components used to give arrows of zero length.")
refuse("neg_vect_scalaire", VECT, [*FIELD, "V = VECT (EXCO F 'UX' 'T') ;"], "VALEUR", "VECT", "No vector component.")
refuse("neg_vect_couleur", VECT, [*FIELD, "V = VECT F 'BIDON' ;"], "VALEUR", "VECT", "Unknown colour.")
refuse("neg_vect_sans_champ", VECT, ["V = VECT 2. ;"], "OPERANDE", "VECT", "A field is needed.")

# --- CHARTHER --------------------------------------------------------------
CHARTHER = "procedures.CHARTHER"
K, H, S0, Q0, TE, LEN = 2.0, 10.0, 50.0, 30.0, 300.0, 1.5
BAR = [f"OPTI DIME 1 ELEM SEG2 ; A = POIN 0. ; B = POIN {LEN} ; M = POIN {LEN / 2} ;",
       "L = (DROI 4 A M) ET (DROI 4 M B) ; PA = 'MANU' 'POI1' A ;",
       "MO = 'MODE' L 'THERMIQUE' ; MV = 'MODE' PA 'THERMIQUE' 'CONVECTION' ;",
       f"MA = 'MATE' MO 'K' {K} ; MH = 'MATE' MV 'H' {H} ; UN = EVOL 'MANU' (PROG 0. 10.) (PROG 1. 1.) ;"]


def bar(x, source, power, outside):
    """-k T'' = s, k T'(L) = q, k T'(0) = h (T(0) - Te)."""
    return outside + (power + source * LEN) / H + (power + source * LEN) * x / K - source * x * x / (2 * K)


case("charther_steady_convection", CHARTHER, [
    *BAR, f"QS = SOUR MO {S0} L ; QF = 'MANU' 'CHPO' B 1 'Q' {Q0} ; QC = CONV MV MH 'T' {TE} ;",
    "RAMPE = EVOL 'MANU' (PROG 0. 2.) (PROG 0. 2.) ;",
    "C = CHARTHER QC UN 'Q' QS RAMPE 'FLUX' QF (PROG 0. 1. 2.) (PROG 0. 1. 0.) ;",
    "KT = (COND MO MA) ET (CONV MV MH) ;",
    "T1 = RESO KT (TIRE C 1.) ; T2 = RESO KT (TIRE C 1.5) ;",
    out("UN", "(EXTR T1 'T' A)", "(EXTR T1 'T' M)", "(EXTR T1 'T' B)"),
    out("DEUX", "(EXTR T2 'T' A)", "(EXTR T2 'T' M)", "(EXTR T2 'T' B)")],
    "T(x) = Te + (q + s L) / h + (q + s L) x / k - s x^2 / 2k, exact at the nodes. At t = 1.5 the source "
    "is 1.5 s and the flux 0.5 q.", unit="K",
    checks=[value("UN", *[bar(x, S0, Q0, TE) for x in (0, LEN / 2, LEN)], rtol=1e-11),
            value("DEUX", *[bar(x, 1.5 * S0, 0.5 * Q0, TE) for x in (0, LEN / 2, LEN)], rtol=1e-11)])
case("charther_imposed_temperature", CHARTHER, [
    *BAR, "BL = BLOQ 'T' A ; FT = DEPI BL 1. ; QF = 'MANU' 'CHPO' B 1 'Q' 1. ;",
    f"C = CHARTHER 'TIMP' FT (PROG 0. 4.) (PROG 280. 320.) QF (PROG 0. 4.) (PROG 0. {Q0}) ;",
    "T1 = RESO ((COND MO MA) ET BL) (TIRE C 1.) ;",
    out("TEMP", "(EXTR T1 'T' A)", "(EXTR T1 'T' M)", "(EXTR T1 'T' B)"),
    out("PART", "(EXTR (TIRE C 1. 'TIMP') 'FLX' (POIN (EXTR FT 'MAIL') 1))", "(EXTR (TIRE C 1. 'Q') 'Q' B)")],
    "T(0) = 290 at t = 1 and T(x) = 290 + q x / k with a quarter of the flux.", unit="K",
    checks=[value("TEMP", *[290 + Q0 / 4 * x / K for x in (0, LEN / 2, LEN)], rtol=1e-11),
            value("PART", 290.0, Q0 / 4, rtol=1e-11)])
# One lump: rho c L dT/dt = q(t) - h (T - Te(t)) with a conductivity that keeps T uniform.
RHOC, KBIG = 4.0, 1e9
RATE = H / (RHOC * LEN)


def lump(t):
    """Te rises as 300 + 20 t from the balanced state 300."""
    return 300 + 20 * t - 20 / RATE * (1 - math.exp(-RATE * t))


case("charther_transient_outside", CHARTHER, [
    *BAR, f"MT = (MATE MO 'K' {KBIG} 'RHO' {RHOC} 'C' 1.) ET MH ; TX = 'MANU' 'CHPO' PA 1 'T' 1. ;",
    "TAB = TABL ; TAB . 'MODELE' = MO ET MV ; TAB . 'CARACTERISTIQUES' = MT ;",
    "TAB . 'TEMPERATURES' = TABL ; TAB . 'TEMPERATURES' . 0 = 'MANU' 'CHPO' L 1 'T' 300. ;",
    "TAB . 'CHARGEMENT' = CHARTHER 'TECO' TX (PROG 0. 1.) (PROG 300. 320.) ;",
    "TAB . 'RELAXATION_THETA' = 0.5 ; TAB . 'TEMPS_CALCULES' = PROG 0. PAS 0.005 1. ;",
    "TAB . 'TEMPS_SAUVES' = PROG 0. 0.5 1. ; PASAPAS TAB ;",
    out("TEMP", "(EXTR (TAB . 'TEMPERATURES' . 1) 'T' B)", "(EXTR (TAB . 'TEMPERATURES' . 2) 'T' B)")],
    "Lumped body under an outside temperature in ramp: T = Te(t) - (dTe/dt / r) (1 - exp(-r t)), "
    "r = h / rho c L. Midpoint rule, relative error (r dt)^2 / 12.", unit="K",
    checks=[value("TEMP", lump(0.5), lump(1.0), rtol=1e-7)])
case("charther_transient_power", CHARTHER, [
    *BAR, f"MT = MATE MO 'K' {K} 'RHO' {RHOC} 'C' 1. ;",
    "TAB = TABL ; TAB . 'MODELE' = MO ; TAB . 'CARACTERISTIQUES' = MT ;",
    "TAB . 'TEMPERATURES' = TABL ; TAB . 'TEMPERATURES' . 0 = 'MANU' 'CHPO' L 1 'T' 20. ;",
    f"TAB . 'CHARGEMENT' = CHARTHER (SOUR MO {S0} L) (PROG 0. 1. 3.) (PROG 0. 2. 0.) ;",
    "TAB . 'RELAXATION_THETA' = 0.5 ; TAB . 'TEMPS_CALCULES' = PROG 0. 0.5 1. 2. 3. ; PASAPAS TAB ;",
    "TT = TAB . 'TEMPERATURES' ;", out("TEMP", *[f"(EXTR (TT . {i}) 'T' {p})" for i, p in [(1, "A"), (2, "M"), (4, "B")]])],
    "Adiabatic body under a uniform source: rho c (T - T0) = s times the area under the time curve, "
    "which the midpoint rule integrates exactly.", unit="K",
    checks=[value("TEMP", *[20 + S0 / RHOC * area for area in (0.25, 1.0, 3.0)], rtol=1e-11)])
P0 = ["OPTI DIME 1 ; P = POIN 0. ; Q = 'MANU' 'CHPO' P 1 'Q' 1. ; T = PROG 0. 1. ; E = EVOL 'MANU' T T ;"]
for name, call, category, why in [
        ("mecanique", "('MANU' 'CHPO' P 1 'FX' 1.) E", "VALEUR", "Not a thermal field."),
        ("nom", "'TECO' Q E", "VALEUR", "Powers are not an outside temperature."),
        ("deux_courbes", "Q (E ET E)", "VALEUR", "The second curve used to be ignored."),
        ("temps_desordonnes", "Q (PROG 0. 2. 1.) (PROG 0. 1. 2.)", "VALEUR", "Times must be ordered."),
        ("sans_evolution", "Q", "OPERANDE", "No function of time."),
        ("vide", "", "OPERANDE", "No field.")]:
    refuse(f"neg_charther_{name}", CHARTHER, [*P0, f"C = CHARTHER {call} ;"], category, "CHARTHER", why)

# --- G_THETA ---------------------------------------------------------------
GTHETA = "procedures.G_THETA"
E0, NU = 210000.0, 0.3


def annulus(mode, elem, kappa, rings=12, sectors=48, turned=False):
    """Annulus around a tip at the origin; the faces are 0.002 degree apart. U is the
    mode I displacement of Williams for KI = 1."""
    a = math.radians(0.001)
    x, y = (math.sin(a), -math.cos(a)) if turned else (-math.cos(a), -math.sin(a))
    local = "XL = Y * 1. ; YL = X * -1. ;" if turned else "XL = X * 1. ; YL = Y * 1. ;"
    back = "UX = V * -1. ; UY = W ;" if turned else "UX = W ; UY = V ;"
    if turned:  # crack along -y, extension along +y
        x, y = math.sin(a), -math.cos(a)
    return [f"OPTI DIME 2 ELEM {elem} {mode} ; O = 0. 0. ; NU = {NU} ;",
            f"A = {0.05 * x!r} {0.05 * y!r} ; B = {x!r} {y!r} ;",
            f"S = (DROI {rings} A B) 'ROTA' {sectors} 359.998 O ;",
            f"MO = 'MODE' S 'MECANIQUE' 'ELASTIQUE' ; MA = 'MATE' MO 'YOUN' {E0} 'NU' NU ;",
            f"X = COOR S 1 ; Y = COOR S 2 ; {local}",
            "R = ((XL * XL) + (YL * YL)) ** 0.5 ; TH = ATG YL XL ;",
            f"MU = {E0} / 2. / (1. + NU) ; KAPPA = {kappa} ;",
            "AMP = ((R / (2. * PI)) ** 0.5) / (2. * MU) ; K1 = KAPPA - (COS TH) ;",
            f"W = AMP * (COS (TH / 2.)) * K1 ; V = AMP * (SIN (TH / 2.)) * K1 ; {back}",
            "U = ('NOMC' 'UX' UX) ET ('NOMC' 'UY' UY) ;"]


STRAIN, STRESS = "3. - (4. * NU)", "(3. - NU) / (1. + NU)"
for name, mode, elem, kappa, exact, rtol in [
        ("strain_qua8", "", "QUA8", STRAIN, (1 - NU ** 2) / E0, 2e-3),
        ("strain_tri6", "", "TRI6", STRAIN, (1 - NU ** 2) / E0, 2e-3),
        ("stress_qua8", "MODE PLAN CONT", "QUA8", STRESS, 1 / E0, 2e-3)]:
    case(f"gtheta_williams_{name}", GTHETA, [
        *annulus(mode, elem, kappa),
        out("J", *[f"(G_THETA MO MA U O {a} {b})" for a, b in [(0.2, 0.5), (0.3, 0.6), (0.5, 0.9)]])],
        "Nodal values of the Williams field for KI = 1: J = KI^2 / E' on three contours, E' = E / (1 - nu^2) "
        "in plane strain and E in plane stress.", unit="N/mm", checks=[value("J", *[exact] * 3, rtol=rtol)])
case("gtheta_williams_turned", GTHETA, [
    *annulus("", "QUA8", STRAIN, turned=True), out("J", "(G_THETA MO MA U O 0.3 0.6 'DIRE' (0. 2.))")],
    "The same crack turned by 90 degrees, extension along DIRE.", unit="N/mm",
    checks=[value("J", (1 - NU ** 2) / E0, rtol=2e-3)])
ANN = annulus("", "QUA4", STRAIN, 6, 24)
loop = ["REPE BOUCLE 3 ;", "N = 2 ** (&BOUCLE - 1) ;"]
lines = annulus("", "QUA4", STRAIN)
body = [line.replace("DROI 12 A B", "DROI (6 * N) A B").replace("'ROTA' 48 ", "'ROTA' (24 * N) ") for line in lines[2:]]
body = [line.replace("(DROI (6 * N) A B) 'ROTA' (24 * N) 359.998 O", "'ROTA' (24 * N) 359.998 (DROI (6 * N) A B) O") for line in body]
case("gtheta_convergence", GTHETA, [
    *lines[:2], "E1 = PROG ; E2 = PROG ;", *loop, *body,
    f"JX = {(1 - NU ** 2) / E0!r} ;",
    "E1 = E1 ET (PROG ((G_THETA MO MA U O 0.25 0.6) / JX - 1.)) ; E2 = E2 ET (PROG ((G_THETA MO MA U O 0.5 0.9) / JX - 1.)) ;",
    "FIN BOUCLE ;",
    out("TAUX", *[f"((EXTR E{c} {i}) / (EXTR E{c} {i + 1}))" for c in (1, 2) for i in (1, 2)]),
    out("FIN", "(EXTR E1 3)", "(EXTR E2 3)")],
    "Linear elements, mesh halved twice: the error of J falls by 4 each time on both contours, below "
    "0.5 % on the last mesh.",
    checks=[value("TAUX", 4, 4, 4, 4, rtol=0.1), value("FIN", 0, 0, atol=5e-3)])


def strip(n, elem, graded):
    """Half of a strip of half height 1 and length 8 with a crack to its middle, edge moved by V0."""
    sizes = [f"{1.7 / n!r}", f"{0.3 / n!r}"] if graded else []
    first = f"DINI {sizes[0]} DFIN {sizes[1]}" if graded else ""
    second = f"DINI {sizes[1]} DFIN {sizes[0]}" if graded else ""
    count = -3 * n if graded else 4 * n
    return [f"OPTI DIME 2 ELEM {elem} ; O = 0. 0. ; G0 = -4. 0. ; D0 = 4. 0. ; H0 = 0. 1. ;",
            f"LG = DROI ({count}) G0 O {first} ; LD = DROI ({count}) O D0 {second} ;",
            f"S = (LG ET LD) TRAN ({-n if graded else n}) H0 {second} ;",
            "MO = 'MODE' S 'MECANIQUE' 'ELASTIQUE' ; MA = 'MATE' MO 'YOUN' 1000. 'NU' 0.25 ;",
            "HAUT = S COTE 3 ; DROITE = S COTE 2 ; BT = BLOQ 'UY' HAUT ;",
            "K = (RIGI MO MA) ET BT ET (BLOQ 'UX' HAUT) ET (BLOQ 'UX' DROITE) ET (BLOQ 'UY' LD) ;",
            "U = RESO K (DEPI BT 0.01) ;"]


# (lambda + 2 mu) v0^2 / h
STRIP = 1000 * 0.75 / (1.25 * 0.5) * 0.01 ** 2
case("gtheta_strip", GTHETA, [
    *strip(8, "QUA8", True), out("J", "(G_THETA MO MA U O 0.2 0.5 'SYME')", "(G_THETA MO MA U O 0.4 0.9 'SYME')")],
    "Rice's strip: rigid edges moved by +-v0, crack to the middle. Far ahead eps_yy = v0 / h alone, far "
    "behind nothing: G = (lambda + 2 mu) v0^2 / h whatever the crack length, so KI^2 = E' G.",
    unit="N/mm", checks=[value("J", STRIP, STRIP, rtol=2e-4)])
case("gtheta_strip_convergence", GTHETA, [
    "E1 = PROG ; E2 = PROG ;", *[line for n in (8, 16, 32) for line in
                                 [*strip(n, "QUA4", False),
                                  *[f"E{c} = E{c} ET (PROG ((G_THETA MO MA U O {a} {b} 'SYME') / {STRIP!r} - 1.)) ;"
                                    for c, a, b in [(1, 0.25, 0.75), (2, 0.3, 0.9)]]]],
    said("BAISSE", *[f"((ABS (EXTR E{c} {i + 1})) < (0.5 * (ABS (EXTR E{c} {i}))))" for c in (1, 2) for i in (1, 2)]),
    out("FIN", "(EXTR E1 3)", "(EXTR E2 3)")],
    "Solved on uniform QUA4 of side h/8, h/16, h/32: on both contours each halving at least halves the error of "
    "J, below 0.05 % at the end.", words={"BAISSE": ["VRAI"] * 4}, checks=[value("FIN", 0, 0, atol=5e-4)])
for name, call, category, why in [
        ("rayons", "MO MA U O 0.6 0.3", "VALEUR", "Inner radius above the outer one."),
        ("bord", "MO MA U O 0.3 3.", "VALEUR", "The edge of the mesh cuts the domain."),
        ("direction", "MO MA U O 0.3 0.6 'DIRE' (0. 1.)", "VALEUR", "The crack is not along DIRE."),
        ("direction_nulle", "MO MA U O 0.3 0.6 'DIRE' (0. 0.)", "VALEUR", "Null vector."),
        ("syme_complet", "MO MA U O 0.3 0.6 'SYME'", "VALEUR", "SYME on both sides of the crack doubled J."),
        ("sans_materiau", "MO U O 0.3 0.6", "OPERANDE", "No material."),
        ("un_rayon", "MO MA U O 0.3", "OPERANDE", "One radius.")]:
    refuse(f"neg_gtheta_{name}", GTHETA, [*ANN, f"J = G_THETA {call} ;"], category, "G_THETA", why)

# --- @EXCEL1 ---------------------------------------------------------------
EXCEL = "procedures.@EXCEL1"
CURVES = ["E = (EVOL 'MANU' 'TEMPS' (PROG 0. 0.5) 'U' (PROG 1. -2.25)) ET (EVOL 'MANU' 'X' (PROG 3.) 'a;b' (PROG 1.E-3)) ;",
          "L = PROG 1. 2. 3. ; N = LECT 4 5 ; W = MOTS 'un' 'deux' 'tr;ois' ;"]
ROWS = [["TEMPS", "U", "X", "a;b", "L5", "L6", "L7"], ["0e0", "1e0", "3e0", "1e-3", "1e0", "4", "un"],
        ["5e-1", "-2.25e0", "", "", "2e0", "5", "deux"], ["", "", "", "", "3e0", "", "tr;ois"]]


def rows(separator):
    cell = lambda c: f'"{c}"' if separator in c else c
    return "".join(separator.join(map(cell, r)) + "\n" for r in ROWS)


case("excel_columns", EXCEL, [
    *CURVES, "@EXCEL1 E L N W 'SEPA' 'PVIR' 'a.csv' ; @EXCEL1 E L N W 'b' ; @EXCEL1 'c.tsv' E L N W ;",
    "T = LIRE 'CSV' 'SEPA' 'PVIR' 'a.csv' ; LL = T . 'L5' ;",
    out("RELU", "(EXTR LL 1)", "(EXTR LL 2)", "(EXTR LL 3)"), said("MOTS", "(EXTR (T . 'L7') 3)")],
    "Two columns a curve, one a list, short columns padded with empty cells, separators quoted. The exact "
    "bytes are compared.", checks=[value("RELU", 1, 2, 3)], words={"MOTS": ["tr;ois"]},
    files={"a.csv": rows(";"), "b.csv": rows(","), "c.tsv": rows("\t")})
case("excel_round_trip", EXCEL, [
    f"L = PROG {1 / 3!r} 1.7976931348623157E308 5.E-324 -{math.pi!r} ; @EXCEL1 L 'r.csv' ;",
    "R = LIRE 'CSV' 'r.csv' ; M = R . 'L1' ;", said("MEME", "(M EGA L)")],
    "Every double is written with enough digits to come back unchanged.", words={"MEME": ["VRAI"]})
for name, call, category, why in [
        ("sans_nom", "L", "OPERANDE", "No file name."),
        ("sans_donnee", "'x.csv'", "OPERANDE", "Nothing to write."),
        ("separateur", "L 'SEPA' 'TRUC' 'x.csv'", "VALEUR", "Unknown separator."),
        ("maillage", "(MOT 'a') 3 'x.csv'", "OPERANDE", "A number is not a column."),
        ("blancs", "E L 'SEPA' 'ESPA' 'x.csv'", "VALEUR", "Blank cells between blanks used to shift columns."),
        ("repertoire", "L 'absent/x.csv'", "VALEUR", "No such directory.")]:
    refuse(f"neg_excel_{name}", EXCEL, [*CURVES, f"@EXCEL1 {call} ;"], category, "@EXCEL1", why)

# --- CHAR ------------------------------------------------------------------
CHAR = "operators_fields.CHAR"
LOAD = ["OPTI DIME 2 ; P = 0. 0. ; F = 'MANU' 'CHPO' P 2 'FX' 3. 'FY' -4. 'NATU' 'DISCRET' ;",
        "R = EVOL 'MANU' (PROG 0. 1. 3.) (PROG 0. 2. -2.) ;"]
case("char_histories", CHAR, [
    *LOAD, "T1 = 'MANU' 'CHPO' P 1 'T' 10. ; C = (CHAR F R) ET (CHAR 'THER' T1 R) ET (CHAR 'DIMP' F R) ;",
    "F1 = TIRE C 0.5 'MECA' ; F2 = TIRE C 2.5 'MECA' ; F3 = TIRE C 9. 'MECA' ; F4 = TIRE ((CHAR F R) ET (CHAR F R)) 1. ;",
    out("MECA", *[f"(EXTR F{i} '{c}' P)" for i in (1, 2, 3, 4) for c in ("FX", "FY")]),
    out("THER", "(EXTR (TIRE C 1. 'T') 'T' P)"), said("DIME", "(DIME C)"),
    said("NATU", "(EXTR F1 'NATU')", "(TYPE C)")],
    "Without a name a load is MECA. The field is scaled by the interpolated curve, constant past its ends, "
    "and loads of one name add up.", unit="N",
    checks=[value("MECA", 3, -4, -3, 4, -6, 8, 12, -16), value("THER", 20), value("DIME", 3)],
    words={"NATU": ["DISCRET", "CHARGEME"]})
for name, call, category, operator, why in [
        ("deux_courbes", "CHAR F (R ET R)", "VALEUR", "CHAR", "The second curve used to be ignored."),
        ("temps", "CHAR F (EVOL 'MANU' (PROG 0. 2. 1.) (PROG 1. 1. 1.))", "VALEUR", "CHAR",
         "Unordered times, once accepted until TIRE."),
        ("sans_evolution", "CHAR F", "OPERANDE", "CHAR", "No function of time."),
        ("nom", "TIRE (CHAR F R) 1. 'T'", "VALEUR", "TIRE", "No load of that name.")]:
    refuse(f"neg_char_{name}", CHAR, [*LOAD, f"C = {call} ;"], category, operator, why)

# --- REDU, CHAN ------------------------------------------------------------
REDU, CHAN, THER = "operators_fields.REDU", "operators_fields.CHAN", "thermal.CHAN-thermal"


def plate(elem, n=2, m=1):
    """[0, 2] x [0, 1] in two halves S1 and S2."""
    return [f"OPTI DIME 2 ELEM {elem} ; A = 0. 0. ; B = 1. 0. ; C = 2. 0. ; V = 0. 1. ;",
            f"S1 = (DROI {n // 2} A B) TRAN {m} V ; S2 = (DROI {n // 2} B C) TRAN {m} V ; ELIM 1.E-6 (S1 ET S2) ; S = S1 ET S2 ;",
            "MO = 'MODE' S 'THERMIQUE' ; M1 = 'MODE' S1 'THERMIQUE' ; M2 = 'MODE' S2 'THERMIQUE' ;",
            "X = COOR S 1 ; Y = COOR S 2 ;"]


case("redu_parts", REDU, [
    *plate("QUA4", 4, 2), "F = ('NOMC' 'T' X) ET ('NOMC' 'V' Y) ; R1 = REDU F S1 ; RT = REDU F (MOTS 'T') ;",
    "TOUT = ('MATE' M1 'K' 3.) ET ('MATE' M2 'K' 5.) ; Z = REDU TOUT S ; Z2 = REDU TOUT M2 ;",
    "H = REDU MO S2 ;",
    "D = CHAN 'CHAM' X M1 'GRAVITE' ; DD = REDU D S ; P = REDU (CHAN 'CHAM' X MO 'STRESSES') S2 ;",
    out("NOEUD", "(MAXI (EXCO R1 'T'))", "(MAXI (EXCO R1 'V'))"),
    said("NB", "(NBNO (EXTR R1 'MAIL'))", "(DIME (EXTR RT 'COMP'))", "(NBNO (EXTR RT 'MAIL'))", "(NBEL (EXTR H 'MAIL'))"),
    out("INTE", "(INTG MO Z)", "(INTG M2 Z2)", "(INTG M1 DD)", "(INTG M2 P)")],
    "On the half [0, 1]: largest x = y = 1, 9 of 15 nodes. K is 3 and 5 on halves of area 1, x integrates to "
    "1/2 and 3/2. A field on several zones, or on a part of the mesh, keeps all its elements.",
    checks=[value("NOEUD", 1, 1), value("NB", 9, 1, 15, 4), value("INTE", 8, 5, 0.5, 1.5)])
refuse("neg_redu_disjoint", REDU, [*plate("QUA4"), "R = REDU (CHAN 'CHAM' X M1) S2 ;"], "VALEUR", "REDU",
       "No common element.")
refuse("neg_redu_modele", REDU, [*plate("QUA4"), "R = REDU M1 S2 ;"], "VALEUR", "REDU", "No common element.")
refuse("neg_redu_composante", REDU, [*plate("QUA4"), "R = REDU X (MOTS 'QQ') ;"], "VALEUR", "REDU", "Unknown component.")
# A refusal until Wave 17-B: the deck keeps its bytes, the case now claims acceptance only.
case("neg_redu_rigidite", REDU, [*plate("QUA4"), "R = REDU (COND MO ('MATE' MO 'K' 1.)) S1 ;", "MESS 'APRES' 1 ;"],
     "Historical refusal kept byte for byte. Since Wave 17-B a RIGIDITE is reduced to a mesh, so the script runs: "
     "only its acceptance is claimed.")
CASES[-1].update(expected_acceptance=True, expected_markers=["APRES"])

case("chan_quadratic_field", CHAN, [
    *plate("QUA8", 4, 2), "MM = 'MODE' S 'MECANIQUE' 'ELASTIQUE' ; F = 'NOMC' 'UX' (X * X) ;",
    "N = CHAN 'CHAM' F MM ; G = CHAN 'CHAM' F MM 'STRESSES' ; B = CHAN 'CHPO' MM G ; C = CHAN 'GRAVITE' MM N ;",
    "C2 = CHAN 'GRAVITE' MM G ; G2 = CHAN 'STRESSES' MM N ;",
    out("INTE", "(INTG MM N 'UX')", "(INTG MM G 'UX')", "(INTG MM C 'UX')"),
    out("ECART", "(MAXI 'ABS' (B - F))", "(MAXI 'ABS' (C - C2))", "(MAXI 'ABS' (G - G2))"),
    out("CENTRE", "(EXTR C 'UX' 1 1 1)", "(MINI C)", "(MAXI C)")],
    "x^2 lies in the QUA8 space: exact at the nodes, integration points and centres whatever the path. "
    "Integral 8/3; 21/8 with one value a cell, at x = 1/4 ... 7/4.", unit="m",
    checks=[value("INTE", 8 / 3, 8 / 3, 0.5 * sum(x * x for x in (0.25, 0.75, 1.25, 1.75))),
            value("ECART", 0, 0, 0, atol=1e-13), value("CENTRE", 1 / 16, 1 / 16, 49 / 16)])
case("chan_jump_between_zones", f"{CHAN} {THER}", [
    *plate("QUA4"), "K = ('MATE' M1 'K' 1.) ET ('MATE' M2 'K' 3.) ;",
    "N = CHAN 'NOEUD' MO K ; G = CHAN 'STRESSES' MO K ; C = CHAN 'GRAVITE' MO N ; Q = CHAN 'CHPO' M1 K ; W = CHAN 'CHPO' K ;",
    out("BORNES", *[f"({m} (REDU {f} {s}))" for f in "NGC" for s in ("S1", "S2") for m in ("MINI", "MAXI")]),
    out("NOEUD", "(EXTR Q 'K' B)", "(EXTR W 'K' B)")],
    "K = 1 beside K = 3. Moved between points of its elements the field keeps the jump, which was smeared "
    "over the neighbours. Only a CHPOINT averages, over the elements of the model when one is given.",
    unit="W/m/K", checks=[value("BORNES", *[1, 1, 3, 3] * 3, rtol=1e-13), value("NOEUD", 1, 2)])
case("chan_attributes", CHAN, [
    *plate("QUA4"), "F = CHAN 'ATTRIBUT' X 'NATURE' 'DISCRET' ; G = CHAN 'COMP' 'UX' X ;",
    "H = CHAN 'COMP' (MOTS 'UX' 'UY') (MOTS 'A' 'B') (G ET ('NOMC' 'UY' Y)) ; T = CHAN 'TYPE' (CHAN 'CHAM' X MO) 'ESSAI' ;",
    said("MOTS", "(EXTR X 'NATU')", "(EXTR F 'NATU')", "(EXTR (EXTR G 'COMP') 1)", "(EXTR (EXTR H 'COMP') 2)",
         "(EXTR T 'TYPE')"),
    out("MEME", "(MAXI 'ABS' (F - X))", "(EXTR H 'A' C)", "(EXTR H 'B' C)")],
    "Names, nature and subtype change, values do not.",
    words={"MOTS": ["DIFFUS", "DISCRET", "UX", "B", "ESSAI"]}, checks=[value("MEME", 0, 2, 0)])
case("chan_elements", CHAN, [
    *plate("QUA4", 4, 2), "Q = CHAN 'QUA8' S ; R = CHAN 'QUA4' Q ; T = CHAN 'TRI3' S ; U = CHAN 'QUAD' T ; L = CHAN 'LIGNE' S ; P = CHAN 'POI1' S ;",
    said("NB", *[f"({n} {m})" for m in "QRTULP" for n in ("NBNO", "NBEL")]),
    "S = Q ;", AREA, "A1 = AIRE ; S = T ;", AREA, "A2 = AIRE ; S = U ;", AREA, out("AIRES", "A1", "A2", "AIRE")],
    "4 x 2 cells: 15 nodes, 22 edges, 8 faces. Middles add one node an edge, and cutting 8 quadrilaterals "
    "adds 8 edges.", unit="m2",
    checks=[value("NB", 37, 8, 15, 8, 15, 16, 45, 16, 15, 22, 15, 15), value("AIRES", 2, 2, 2)])
case("chan_solid", CHAN, [
    "OPTI DIME 3 ELEM CUB8 ; A = 0. 0. 0. ; B = 2. 0. 0. ; S = (DROI 2 A B) TRAN 2 (0. 1. 0.) ; V8 = VOLU S 'TRAN' 2 (0. 0. 3.) ;",
    "V = CHAN 'CU20' V8 ; MO = 'MODE' V 'MECANIQUE' 'ELASTIQUE' ; F = 'NOMC' 'UX' ((COOR V 1) * (COOR V 3)) ;",
    "G = CHAN 'CHAM' F MO 'STRESSES' ;", said("NB", "(NBNO V8)", "(NBNO V)", "(NBEL V)"),
    out("INTE", "(INTG MO G)", "(MAXI 'ABS' ((CHAN 'CHPO' MO G) - F))")],
    "2 x 2 x 2 cells: 27 corners and 54 edges. x z integrates to 2 x 1 x 9/2 = 9 over the box.", unit="m",
    checks=[value("NB", 27, 81, 8), value("INTE", 9, 0, rtol=1e-12, atol=1e-12)])
for name, call, category, why in [
        ("tri6", "CHAN 'TRI6' S", "NON DISPONIBLE", "Two steps are needed: TRI3, then QUAD."),
        ("nature", "CHAN 'ATTRIBUT' X 'NATURE' 'BIDON'", "VALEUR", "Unknown nature."),
        ("doublon", "CHAN 'COMP' (MOTS 'SCAL') (MOTS 'T') (X ET ('NOMC' 'T' Y))", "VALEUR",
         "Two components of one name hid the second."),
        ("doublon_exco", "EXCO (X ET ('NOMC' 'T' Y)) (MOTS 'SCAL' 'T') (MOTS 'A' 'A')", "VALEUR", "The same by EXCO."),
        ("sans_noeud", "CHAN 'CHAM' ('MANU' 'CHPO' (POIN 9. 9.) 1 'T' 1.) MO", "OPERANDE", "The field misses the model."),
        ("hors_modele", "CHAN 'NOEUD' M2 (CHAN 'CHAM' X M1)", "VALEUR", "The field is not on the model."),
        ("incomplet", "CHAN 'NOEUD' MO (CHAN 'CHAM' X M1)", "VALEUR", "The field is on one zone of two."),
        ("recouvre", "CHAN 'NOEUD' MO (('MATE' M1 'K' 1.) ET ('MATE' MO 'K' 3.))", "VALEUR",
         "K is 1 and 3 on the same element: the first zone used to win."),
        ("recouvre_inverse", "CHAN 'NOEUD' MO (('MATE' MO 'K' 3.) ET ('MATE' M1 'K' 1.))", "VALEUR",
         "The same zones the other way round."),
        ("hors_champ", "CHAN 'CHAM' (REDU X S1) MO", "OPERANDE", "No value at some nodes.")]:
    lines = [*plate("QUA4"), f"R = {call} ;"]
    if name == "incomplet":
        lines[2] = "MO = 'MODE' S 'THERMIQUE' ; M1 = 'MODE' (S ELEM 1) 'THERMIQUE' ;"
    refuse(f"neg_chan_{name}", CHAN, lines, category, call.split()[0], why)

case("chan_thermal_flux", THER, [
    *plate("QUA4", 4, 2), "K1 = 2. ; K2 = 6. ; MA = ('MATE' M1 'K' K1) ET ('MATE' M2 'K' K2) ;",
    "GA = S1 COTE 4 ; DR = S2 COTE 2 ; BG = BLOQ 'T' GA ; BD = BLOQ 'T' DR ;",
    "T = RESO ((COND (M1 ET M2) MA) ET BG ET BD) ((DEPI BG 400.) ET (DEPI BD 300.)) ;",
    "MT = M1 ET M2 ; Q = SIGM MT MA T ; GR = GRAD MT T ; TG = CHAN 'CHAM' T MT 'STRESSES' ;",
    "QN = CHAN 'CHPO' MT Q ; GN = CHAN 'NOEUD' MT GR ; TC = CHAN 'GRAVITE' MT TG ;",
    out("FLUX", "(MINI (EXCO QN 'QX'))", "(MAXI (EXCO QN 'QX'))"),
    out("GRAD", *[f"({m} (EXCO (REDU GN {s}) 'T,X'))" for s in ("S1", "S2") for m in ("MINI", "MAXI")]),
    out("TEMP", "(EXTR T 'T' B)", "(MAXI 'ABS' ((CHAN 'CHPO' MT TG) - (EXCO T 'T' 'T')))", "(MAXI TC)", "(MINI TC)")],
    "Two layers in series: q = 100 / (1/2 + 1/6) = 150 everywhere, gradients -75 and -25 that CHAN NOEUD "
    "keeps apart at the interface, T = 325 there, 381.25 and 306.25 in the outer cells.", unit="K, W/m2, K/m",
    checks=[value("FLUX", 150, 150, rtol=1e-11), value("GRAD", -75, -75, -25, -25, rtol=1e-11),
            value("TEMP", 325, 0, 381.25, 306.25, rtol=1e-11, atol=1e-10)])
case("chan_thermal_quadratic", THER, [
    *plate("QUA8", 4, 2), "T = 'NOMC' 'T' ((X * X) - (Y * Y) + 300.) ; MA = 'MATE' MO 'K' 2. ;",
    "TG = CHAN 'CHAM' T MO 'STRESSES' ; Q = SIGM MO MA T ; QN = CHAN 'CHPO' MO Q ;",
    out("ECART", "(MAXI 'ABS' ((CHAN 'CHPO' TG) - T))", "(MAXI 'ABS' ((EXCO QN 'QX') + (X * 4.)))",
        "(MAXI 'ABS' ((EXCO QN 'QY') - (Y * 4.)))"),
    out("MOYEN", "((INTG MO TG) / 2.)", "((INTG MO Q 'QX') / 2.)")],
    "T = x^2 - y^2 + 300 is harmonic: q = (-4 x, 4 y) for k = 2. Mean of T 300 + 4/3 - 1/3, of qx -4.",
    unit="K, W/m2", checks=[value("ECART", 0, 0, 0, atol=1e-10), value("MOYEN", 301, -4, rtol=1e-12)])
refuse("neg_chan_thermal_convection", THER, [
    *plate("QUA4"), "MV = 'MODE' (S1 COTE 4) 'THERMIQUE' 'CONVECTION' ; R = CHAN 'CHAM' ('NOMC' 'T' X) MV ;"],
    "MODELE", "CHAN", "An exchange surface has no field inside.")

# --- MINI ------------------------------------------------------------------
MINI = "operators_fields.MINI"
case("mini_maxi_pairs", MINI, [
    *plate("QUA4"), "L = PROG 3. -7. 5. ; N = LECT 4 -9 2 ; F = X - 0.5 ; G = CHAN 'CHAM' F MO 'STRESSES' ; LO = PROG 1. 8. -5. ;",
    said("NOMB", "(MINI 3 1 2)", "(MAXI 3 1 2)", "(MAXI -7 2 'ABS')", "(MINI N)", "(MAXI N)", "(MAXI N 'ABS')"),
    out("REEL", "(MINI 3 1.5)", "(MAXI 3. 1.5)", "(MINI L)", "(MAXI L)", "(MAXI L 'ABS')", "(MINI L 'ABS')"),
    "A = MINI L LO ; B = MAXI L LO ; C = MAXI L LO 'ABS' ; D = MINI N (LECT 5 -1 1) ;",
    out("LISTE", *[f"(EXTR {x} {i})" for x in "ABC" for i in (1, 2, 3)]), said("ENTI", *[f"(EXTR D {i})" for i in (1, 2, 3)]),
    "H = F ET ('NOMC' 'T' (Y * -9.)) ;",
    out("CHAMP", "(MINI F)", "(MAXI F)", "(MINI H 'AVEC' (MOTS 'T'))", "(MAXI H 'SANS' (MOTS 'SCAL'))", "(MAXI H 'ABS')",
        "(MINI G)", "(MAXI G)"),
    out("SOMME", *[f"((EXTR A {i}) + (EXTR B {i}) - (EXTR L {i}) - (EXTR LO {i}))" for i in (1, 2, 3)])],
    "Smallest and largest of numbers, lists, pairs of lists, fields. min(a,b) + max(a,b) = a + b.",
    checks=[value("NOMB", 1, 3, 7, -9, 4, 9), value("REEL", 1.5, 3, -7, 5, 7, 3),
            value("LISTE", 1, -7, -5, 3, 8, 5, 3, 8, 5), value("ENTI", 4, -9, 1),
            value("CHAMP", -0.5, 1.5, -9, 0, 9, -0.5 + 0.5 * (1 - 1 / math.sqrt(3)), 1.5 - 0.5 * (1 - 1 / math.sqrt(3))),
            value("SOMME", 0, 0, 0)])
case("mini_least_integer", MINI, [
    "P = 0 - 9223372036854775807 - 1 ;",
    said("PETIT", "(MINI 'ABS' P 1)", "(MINI 'ABS' -1 P)", "(MINI 'ABS' (LECT P 1))"),
    out("REEL", "(MAXI 'ABS' P -1.E30)", "(MINI 'ABS' P -2.5)")],
    "The least ENTIER, -2^63, is compared by its magnitude although 2^63 is not an ENTIER.",
    checks=[value("PETIT", 1, 1, 1), value("REEL", 1e30, 2.5)])
refuse("neg_maxi_least_integer", MINI, ["P = 0 - 9223372036854775807 - 1 ;", "R = MAXI 'ABS' P 1 ;"], "ARITHMETIQUE",
       "MAXI", "The answer, 2^63, is not an ENTIER.")
for name, call, category, why in [
        ("vide", "MINI (PROG)", "VALEUR", "Nothing to compare."),
        ("longueurs", "MINI (PROG 1.) (PROG 1. 2.)", "VALEUR", "Lists of two lengths."),
        ("composante", "MINI X 'AVEC' (MOTS 'QQ')", "VALEUR", "No such component."),
        ("mot", "MINI 'A'", "OPERANDE", "A MOT has no order."),
        ("un_nombre", "MINI 3", "OPERANDE", "One number alone.")]:
    refuse(f"neg_mini_{name}", MINI, [*plate("QUA4"), f"R = {call} ;"], category, "MINI", why)

# --- DIV -------------------------------------------------------------------
DIV = "operators_fields.DIV"
case("div_linear", DIV, [
    *plate("QUA4", 4, 2), "MM = 'MODE' S 'MECANIQUE' 'ELASTIQUE' ;",
    "U = ('NOMC' 'UX' ((X * 2.) + (Y * 7.))) ET ('NOMC' 'UY' ((Y * 3.) - X)) ; R = ('NOMC' 'UX' (Y * -1.)) ET ('NOMC' 'UY' X) ;",
    "D = DIV MM U ; E = DIV (GRAD MM U) ; Z = DIV MM R ;",
    out("DIV", "(MINI D)", "(MAXI D)", "(MINI E)", "(MAXI E)", "(INTG MM D)"), out("ROT", "(MAXI 'ABS' Z)")],
    "div (2x + 7y, 3y - x) = 5, a rotation has none.", unit="1",
    checks=[value("DIV", 5, 5, 5, 5, 10), value("ROT", 0, atol=1e-13)])
for elem in ("QUA8", "TRI6"):
    case(f"div_quadratic_{elem.lower()}", DIV, [
        *plate(elem, 4, 2), "MM = 'MODE' S 'MECANIQUE' 'ELASTIQUE' ;",
        "U = ('NOMC' 'UX' ((X * X) + (X * Y))) ET ('NOMC' 'UY' ((Y * Y * 3.) - (X * Y))) ; D = DIV MM U ;",
        "E = CHAN 'CHAM' ((X * 1.) + (Y * 7.)) MM 'STRESSES' ;",
        out("ECART", "(MAXI 'ABS' (D - E))"), out("INTE", "(INTG MM D)")],
        "div (x^2 + xy, 3y^2 - xy) = x + 7y at every integration point; its integral, 2 + 7, is the flux "
        "through the edges.", unit="1", checks=[value("ECART", 0, atol=1e-12), value("INTE", 9, rtol=1e-12)])
for elem, base in [("CUB8", "QUA4"), ("CU20", "QUA8"), ("TE10", "TRI6")]:
    linear = elem == "CUB8"
    field = ("(XX * 2.)", "(YY * -5.)", "(ZZ * 4.)") if linear else ("(XX * XX)", "(YY * ZZ)", "(ZZ * XX)")
    case(f"div_solid_{elem.lower()}", DIV, [
        f"OPTI DIME 3 ELEM {base} ; A = 0. 0. 0. ; B = 2. 0. 0. ; S = (DROI 2 A B) TRAN 2 (0. 1. 0.) ;",
        f"OPTI ELEM {elem} ; V = VOLU S 'TRAN' 2 (0. 0. 3.) ; MM = 'MODE' V 'MECANIQUE' 'ELASTIQUE' ;",
        "XX = COOR V 1 ; YY = COOR V 2 ; ZZ = COOR V 3 ;",
        f"U = ('NOMC' 'UX' {field[0]}) ET ('NOMC' 'UY' {field[1]}) ET ('NOMC' 'UZ' {field[2]}) ; D = DIV MM U ;",
        f"E = CHAN 'CHAM' ({'XX * 0. + 1.' if linear else '(XX * 3.) + ZZ'}) MM 'STRESSES' ;",
        out("ECART", "(MAXI 'ABS' (D - E))"), out("INTE", "(INTG MM D)")],
        "div (2x, -5y, 4z) = 1, integral 6." if linear else
        "div (x^2, yz, zx) = 2x + z + x at every integration point, integral 18 + 9 over the box 2 x 1 x 3.",
        unit="1", checks=[value("ECART", 0, atol=1e-11), value("INTE", 6 if linear else 27, rtol=1e-12)])
case("div_axisymmetric", DIV, [
    "OPTI DIME 2 ELEM QUA8 MODE AXIS ; A = 1. 0. ; B = 3. 0. ; S = (DROI 2 A B) TRAN 2 (0. 1.) ;",
    "MM = 'MODE' S 'MECANIQUE' 'ELASTIQUE' ; R = COOR S 1 ; Z = COOR S 2 ;",
    "D = DIV MM (('NOMC' 'UR' (R * R)) ET ('NOMC' 'UZ' (Z * 4.))) ;",
    "E = CHAN 'CHAM' ((R * 3.) + 4.) MM 'STRESSES' ;", out("ECART", "(MAXI 'ABS' (D - E))")],
    "du/dr + u/r + dw/dz = 3 r + 4 for u = r^2, w = 4 z.", unit="1", checks=[value("ECART", 0, atol=1e-12)])
MECA = [*plate("QUA4"), "MM = 'MODE' S 'MECANIQUE' 'ELASTIQUE' ;"]
for name, call, why in [
        ("thermique", "DIV MO ('NOMC' 'T' X)", "The gradient of a temperature has no divergence."),
        ("composante", "DIV MM ('NOMC' 'UX' X)", "UY is missing."),
        ("contraintes", "DIV (CHAN 'CHAM' X MM)", "Not a gradient.")]:
    refuse(f"neg_div_{name}", DIV, [*MECA, f"D = {call} ;"], "OPERANDE", "DIV", why)

# --- PVEC ------------------------------------------------------------------
PVEC = "operators_fields.PVEC"
P1, P2 = (1.0, 2.0, 3.0), (-4.0, 5.0, 0.5)
CROSS = (P1[1] * P2[2] - P1[2] * P2[1], P1[2] * P2[0] - P1[0] * P2[2], P1[0] * P2[1] - P1[1] * P2[0])


def triple(names, v):
    return " ".join(f"'{n}' {x}" for n, x in zip(names, v))


case("pvec_space", PVEC, [
    "OPTI DIME 3 ELEM CUB8 ; A = 1. 2. 3. ; B = -4. 5. 0.5 ; C = PVEC A B ; D = PVEC B A ; X Y Z = COOR C ; XD YD ZD = COOR D ;",
    out("POINT", "X", "Y", "Z", "XD", "YD", "ZD"), out("ORTHO", "(PSCA A C)", "(PSCA B C)", "(NORM (PVEC A A))"),
    out("LAGR", "((PSCA C C) + ((PSCA A B) ** 2) - ((PSCA A A) * (PSCA B B)))"),
    "S = (DROI 1 (0. 0. 0.) (1. 0. 0.)) TRAN 1 (0. 1. 0.) ; V = VOLU S 'TRAN' 1 (0. 0. 1.) ;",
    f"F = 'MANU' 'CHPO' V 3 {triple(['UX', 'UY', 'UZ'], P1)} ; G = 'MANU' 'CHPO' V 3 {triple(['BX', 'BY', 'BZ'], P2)} ;",
    "NA = MOTS 'UX' 'UY' 'UZ' ; NB = MOTS 'BX' 'BY' 'BZ' ; H = PVEC F G NA NB ; I = PVEC G F NB NA ;",
    out("NOEUD", *[f"({m} (EXCO H '{c}'))" for c in ("UX", "UY", "UZ") for m in ("MINI", "MAXI")]),
    out("ANTI", "(MAXI 'ABS' (H + (NOMC NB NA I)))"),
    "MO = 'MODE' V 'MECANIQUE' 'ELASTIQUE' ; J = PVEC (CHAN 'CHAM' F MO 'STRESSES') (CHAN 'CHAM' G MO 'STRESSES') NA NB ;",
    out("ELEM", *[f"(INTG MO J '{c}')" for c in ("UX", "UY", "UZ")])],
    "(1,2,3) x (-4,5,1/2) = (-14, -12.5, 13), opposite when swapped, orthogonal to both. "
    "|a x b|^2 + (a.b)^2 = |a|^2 |b|^2. The same at nodes and integration points.",
    checks=[value("POINT", *CROSS, *[-c for c in CROSS]), value("ORTHO", 0, 0, 0, atol=1e-13),
            value("LAGR", 0, atol=1e-11), value("NOEUD", *[c for c in CROSS for _ in (0, 1)]),
            value("ANTI", 0, atol=1e-13), value("ELEM", *CROSS, rtol=1e-12)])
case("pvec_plane", PVEC, [
    "OPTI DIME 2 ELEM QUA4 ; A = 3. 1. ; B = 2. 5. ; S = (DROI 1 (0. 0.) (1. 0.)) TRAN 1 (0. 1.) ; P = S POIN 'PROC' (0. 0.) ;",
    "F = 'MANU' 'CHPO' S 2 'UX' 3. 'UY' 1. ; G = 'MANU' 'CHPO' P 2 'UX' 2. 'UY' 5. ;",
    out("PLAN", "(PVEC A B)", "(PVEC B A)", "(EXTR (PVEC F G) 'SCAL' P)", "(EXTR (PVEC G F) 'SCAL' P)")],
    "In the plane only 3 x 5 - 1 x 2 = 13 along z. A field on one point times a field on the square works in "
    "either order.", checks=[value("PLAN", 13, -13, 13, -13)])
CUBE = ["OPTI DIME 3 ; A = 1. 0. 0. ; B = 0. 1. 0. ; F = 'MANU' 'CHPO' A 3 'UX' 1. 'UY' 0. 'UZ' 0. ;"]
for name, call, category, why in [
        ("nombre", "A 2.", "OPERANDE", "A number is not a vector."),
        ("supports", "F ('MANU' 'CHPO' B 3 'UX' 1. 'UY' 0. 'UZ' 0.)", "VALEUR", "Two fields without a common node."),
        ("deux_composantes", "F F (MOTS 'UX' 'UY')", "VALEUR", "Three components are needed in space."),
        ("composante", "F ('MANU' 'CHPO' A 1 'T' 1.)", "VALEUR", "No UX in the second field.")]:
    refuse(f"neg_pvec_{name}", PVEC, [*CUBE, f"C = PVEC {call} ;"], category, "PVEC", why)

# --- ENLE, INSE ------------------------------------------------------------
ENLE, INSE = "operators_fields.ENLE", "operators_fields.INSE"


def items(label, name, count, spell=out):
    return spell(label, f"(DIME {name})" if spell is said else f"(FLOT (DIME {name}))",
                 *[f"(EXTR {name} {i})" for i in range(1, count + 1)])


LISTS = "L = PROG 1. 2. 3. 4. ; N = LECT 10 20 30 ; W = MOTS 'A' 'B' 'C' ;"
case("enle_ranks", ENLE, [
    LISTS, "L1 = ENLE L 1 ; L4 = ENLE L 4 ; LR = ENLE L (LECT 4 2 2) ; N2 = ENLE N 2 ; NR = ENLE N (LECT 1 3) ; W3 = ENLE W 3 ; V = ENLE (PROG 5.) 1 ;",
    items("L1", "L1", 3), items("L4", "L4", 3), items("LR", "LR", 2), items("N2", "N2", 2, said), items("NR", "NR", 1, said),
    said("W3", "(EXTR W3 1)", "(EXTR W3 2)"), said("VIDE", "(DIME V)", "(DIME L)"),
    "T = TABL ; T . 1 = 5 ; T . 'K' = 6 ; T2 = ENLE T 1 ; OPTI DIME 2 ; P = 0. 0. ; F = 'MANU' 'CHPO' P 2 'UX' 3. 'UY' 4. ;",
    "G = ENLE F 'UX' ;", said("RESTE", "(DIME T2)", "(DIME (EXTR G 'COMP'))"), out("UY", "(EXTR G 'UY' P)")],
    "First, last, middle and several ranks of the list as given; the source is unchanged. Key of a TABLE, "
    "component of a CHPOINT.",
    checks=[value("L1", 3, 2, 3, 4), value("L4", 3, 1, 2, 3), value("LR", 2, 1, 3), value("N2", 2, 10, 30),
            value("NR", 1, 20), value("VIDE", 0, 4), value("RESTE", 1, 1), value("UY", 4)], words={"W3": ["A", "B"]})
case("inse_ranks", INSE, [
    LISTS, "L1 = INSE L 1 0.5 ; L5 = INSE L 5 9 ; LL = INSE L 2 (PROG 7. 8.) ; N2 = INSE N 2 15 ; NL = INSE N 4 (LECT 40 50) ;",
    "W2 = INSE W 2 'ZZ' ; V = INSE (PROG) 1 5. ; R = ENLE (INSE L 3 6.) 3 ;",
    items("L1", "L1", 5), items("L5", "L5", 5), items("LL", "LL", 6), items("N2", "N2", 4, said), items("NL", "NL", 5, said),
    said("W2", *[f"(EXTR W2 {i})" for i in (1, 2, 3, 4)]), items("V", "V", 1), said("MEME", "(R EGA L)")],
    "The new value, or the first of a list, takes the rank given, one past the end included. ENLE undoes INSE.",
    checks=[value("L1", 5, 0.5, 1, 2, 3, 4), value("L5", 5, 1, 2, 3, 4, 9), value("LL", 6, 1, 7, 8, 2, 3, 4),
            value("N2", 4, 10, 15, 20, 30), value("NL", 5, 10, 20, 30, 40, 50), value("V", 1, 5)],
    words={"W2": ["A", "ZZ", "B", "C"], "MEME": ["VRAI"]})
for name, call, category, why in [
        ("zero", "ENLE L 0", "VALEUR", "Ranks start at 1."), ("negatif", "ENLE L -1", "VALEUR", "Negative rank."),
        ("apres", "ENLE L 5", "VALEUR", "One past the end."),
        ("apres_valeur", "ENLE L 5 9.", "VALEUR", "This used to append 9 instead of refusing rank 5."),
        ("rangs", "ENLE N (LECT 1 4)", "VALEUR", "One rank of two does not exist."),
        ("reel", "ENLE L 1.5", "OPERANDE", "A rank is an ENTIER.")]:
    refuse(f"neg_enle_{name}", ENLE, [LISTS, f"R = {call} ;"], category, "ENLE", why)
for name, call, category, why in [
        ("zero", "INSE L 0 1.", "VALEUR", "Ranks start at 1."), ("apres", "INSE L 6 1.", "VALEUR", "Two past the end."),
        ("sans_valeur", "INSE L 2", "OPERANDE", "Nothing to insert."),
        ("reel", "INSE N 2 1.5", "OPERANDE", "A FLOTTANT does not enter a LISTENTI."),
        ("mot", "INSE L 2 'A'", "OPERANDE", "Nor a MOT a LISTREEL."),
        ("champ", "INSE (TABL) 1 2.", "OPERANDE", "Only lists have ranks.")]:
    refuse(f"neg_inse_{name}", INSE, [LISTS, f"R = {call} ;"], category, "INSE", why)

# --- Meshes ----------------------------------------------------------------
SURF, REGL, COUT, COUL = "meshing.SURF", "meshing.REGL", "meshing.COUT", "meshing.COUL"
SHAPE = said("NB", "(NBNO S)", "(NBEL S)", "(NBEL (CONT S))")
ELL = [(0, 0), (3, 0), (3, 1), (1, 1), (1, 2), (0, 2)]


def contour(points, count):
    names = [f"P{i}" for i in range(len(points))]
    corners = " ".join(f"{n} = {float(x)} {float(y)} ;" for n, (x, y) in zip(names, points))
    sides = " ".join(f"(DROI {count} {a} {b})" for a, b in zip(names, names[1:] + names[:1]))
    return [corners, f"S = SURF {sides} ;"]


case("surf_concave", SURF, [
    "OPTI DIME 2 ELEM TRI3 ;", *contour(ELL, 4), AREA, out("AIRE", "AIRE"), said("BORD", "(NBEL (CONT S))"),
    said("EULER", "(2 * (NBNO S) - (NBEL S) - (NBNO (CONT S)))"),
    "X = COOR S 1 ; Y = COOR S 2 ; MO = 'MODE' S 'THERMIQUE' ;", out("CENTRE", "((INTG MO X) / 4.)", "((INTG MO Y) / 4.)"),
    "S = SURF (INVE (CONT S)) ;", AREA, out("INVE", "AIRE")],
    "An L of area 4 with centre of gravity (1.25, 0.75), both ways round. A disc cut into triangles has "
    "2 N - E - B = 2.", unit="m2",
    checks=[value("AIRE", 4), value("BORD", 24), value("EULER", 2), value("CENTRE", 1.25, 0.75), value("INVE", 4)])
N, ARC = 20, math.radians(9)
HALF = N * 0.5 * math.sin(ARC)
CURVED = N * 2 / 3 * 2 * math.sin(ARC / 2) * (1 - math.cos(ARC / 2))
DISC = "O = 0. 0. ; A = 1. 0. ; D = 0. 1. ; B = -1. 0. ; S = SURF (CERC 10 A O D) (CERC 10 D O B) (DROI 10 B A) ;"
for elem, exact, why in [
        ("TRI3", HALF, "Half a polygon of 40 sides, 20 sin(9 deg) / 2."),
        ("TRI6", HALF + CURVED, "Three-node arcs keep their middles: 20 parabolic segments of area 2/3 chord "
                                "x sagitta are added.")]:
    case(f"surf_half_disc_{elem.lower()}", SURF, [
        f"OPTI DIME 2 ELEM {elem} ; {DISC}", AREA, out("AIRE", "AIRE"), said("BORD", "(NBEL (CONT S))")],
        why, unit="m2", checks=[value("AIRE", exact), value("BORD", 30)])
CROSSED = [(6.52, 0.4), (0.11, 9.83), (2.96, 5.97), (4.5, 3.13), (0.63, 9.13)]
for name, lines, category, why in [
        ("ouvert", ["A = 0. 0. ; B = 1. 0. ; C = 1. 1. ; S = SURF (DROI 2 A B) (DROI 2 B C) ;"], "MAILLAGE", "Open contour."),
        ("croise", contour(CROSSED, 3), "MAILLAGE", "A crossed contour that used to give overlapping triangles."),
        ("trou", ["A = 0. 0. ; B = 4. 0. ; C = 0. 4. ; D = 1. 1. ; E = 2. 1. ; F = 1. 2. ;",
                  "S = SURF (DROI 4 A B) (DROI 4 B C) (DROI 4 C A) (DROI 2 D E) (DROI 2 E F) (DROI 2 F D) ;"],
         "NON DISPONIBLE", "Holes are not handled.")]:
    refuse(f"neg_surf_{name}", SURF, ["OPTI DIME 2 ELEM TRI3 ;", *lines], category, "SURF", why)
refuse("neg_surf_gauche", SURF, [
    "OPTI DIME 3 ELEM TRI3 ; A = 0. 0. 0. ; B = 1. 0. 0. ; C = 1. 1. 1. ; D = 0. 1. 0. ;",
    "S = SURF (DROI 2 A B) (DROI 2 B C) (DROI 2 C D) (DROI 2 D A) ;"], "NON DISPONIBLE", "SURF", "Contour not flat.")

ARC = "OPTI DIME 2 ELEM TRI6 ; O = 0. 0. ; A = 1. 0. ; B = 0. 1. ; D = 0.6 0.6 ; E = 1. 1. ;"
case("surf_arc_both_sides", SURF, [
    f"{ARC} S = SURF (CERC 1 A O B) (DROI 1 B O) (DROI 1 O A) ;", AREA, out("DEDANS", "AIRE"),
    "S = SURF (DROI 1 A E) (DROI 1 E B) (CERC 1 B O A) ;", AREA, out("DEHORS", "AIRE")],
    "One arc of radius 1 cut in one element, seen from inside and from outside: half a square plus or minus a "
    "parabolic segment, 2/3 x sqrt(2) x (1 - 1/sqrt(2)).", unit="m2",
    checks=[value("DEDANS", 0.5 + 2 / 3 * (math.sqrt(2) - 1)), value("DEHORS", 0.5 - 2 / 3 * (math.sqrt(2) - 1))])
refuse("neg_surf_arc_retourne", SURF, [ARC, "S = SURF (CERC 1 A O B) (DROI 1 B D) (DROI 1 D A) ;"], "MAILLAGE", "SURF",
       "The middle of the arc, (0.707, 0.707), lies beyond D: the TRI6 would turn back.")
refuse("neg_surf_arc_croise", SURF, [
    "OPTI DIME 2 ELEM TRI6 ; O = 2. 0. ; A = 0. 0. ; B = 3. 0. ; C = 3. 1. ; D = 1. 1. ; E = 1. 1.3 ; F = 3. 1.3 ;",
    "G = 3. 3. ; H = 0. 3. ;",
    "S = SURF (DROI 3 A B) (DROI 1 B C) (CERC 1 C O D) (DROI 1 D E) (DROI 1 E F) (DROI 1 F G) (DROI 3 G H) (DROI 3 H A) ;"],
    "MAILLAGE", "SURF", "The arc from C to D rises to 1.414, over the side at 1.3 that its chord does not reach.")

RAD = "O = 0. 0. ; A = 1. 0. ; B = 0. 1. ; C = 3. 0. ; D = 0. 3. ;"
RING = 0.5 * (9 - 1) * 6 * math.sin(math.radians(15))
for elem, nodes, cells in [("QUA4", 28, 18), ("TRI3", 28, 36), ("QUA8", 28 + 45, 18), ("TRI6", 28 + 45 + 18, 36)]:
    quadratic = elem in ("QUA8", "TRI6")
    area = RING + (0 if not quadratic else 6 * 2 / 3 * (9 - 1) * 2 * math.sin(math.radians(7.5)) * (1 - math.cos(math.radians(7.5))))
    case(f"regl_ring_{elem.lower()}", REGL, [
        f"OPTI DIME 2 ELEM {elem} ; {RAD} S = REGL 3 (CERC 6 A O B) (CERC 6 C O D) ;", AREA, out("AIRE", "AIRE"), SHAPE],
        "Between arcs of radii 1 and 3 cut in 6: polygons" + (" plus parabolic segments" if quadratic else "") +
        ". 6 x 3 cells have 28 corners and 45 edges.", unit="m2",
        checks=[value("AIRE", area), value("NB", nodes, cells, 18)])
case("regl_graded", REGL, [
    "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 4. 0. ; C = 1. 3. ; D = 2. 3. ;",
    "S = REGL (-2) (DROI 2 A B) (DROI 2 C D) 'DINI' 1. 'DFIN' 2. ;", AREA, out("AIRE", "AIRE"), SHAPE,
    "OPTI DENS 1. ; S = REGL (DROI 2 A B) (DROI 2 (0. 3.) (4. 3.)) ;", said("DENS", "(NBEL S)")],
    "Trapezium of area 3 (4 + 1) / 2 in two graded layers. With a density of 1, a height of 3 gives 3 layers.", unit="m2",
    checks=[value("AIRE", 7.5), value("NB", 9, 4, 8), value("DENS", 6)])
SIDES = "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 2. 0. ; C = 2. 1. ; D = 0. 1. ;"
for name, call, category, why in [
        ("nombres", "3 (DROI 4 A B) (DROI 5 D C)", "MAILLAGE", "Lines of 4 and 5 elements."),
        ("opposees", "3 (DROI 4 A B) (DROI 4 C D)", "MAILLAGE", "Opposite lines used to give crossed elements."),
        ("zero", "0 (DROI 4 A B) (DROI 4 D C)", "MAILLAGE", "No layer."),
        ("densite", "(DROI 4 A B) (DROI 4 D C)", "MAILLAGE", "Neither a count nor a density."),
        ("reel", "2.5 (DROI 4 A B) (DROI 4 D C) 'DINI' 1. 'DFIN' 1.", "OPERANDE", "A count is an ENTIER.")]:
    refuse(f"neg_regl_{name}", REGL, [SIDES, f"S = REGL {call} ;"], category, "REGL", why)
for elem in ("QUA4", "QUA8"):
    refuse(f"neg_regl_croisees_{elem.lower()}", REGL, [
        f"OPTI DIME 2 ELEM {elem} ; A = 0. 0. ; B = 2. 0. ; C = 0. 1. ; D = 2. -0.1 ;",
        "S = REGL 1 (DROI 1 A B) (DROI 1 C D) ;"], "MAILLAGE", "REGL",
        "The lines cross at x = 20/11: one folded element, whose area 0.9 looks sound.")
    refuse(f"neg_regl_effleure_{elem.lower()}", REGL, [
        f"OPTI DIME 2 ELEM {elem} ; A = 0. 0. ; B = 2.E10 0. ; C = 0. 1.E10 ; D = 2.E10 -1. ;",
        "S = REGL 1 (DROI 1 A B) (DROI 1 C D) ;"], "MAILLAGE", "REGL",
        "D is 1 below B: the Jacobian there is -1/1E10 of that at A, negative however small.")

case("cout_lines", COUT, [
    f"{SIDES} S = COUT 1 (DROI 4 A B) (DROI 7 D C) ;", AREA, out("UNE", "AIRE"), SHAPE,
    "S = COUT 3 (DROI 4 A B) (DROI 7 D C) ;", AREA, out("TROIS", "AIRE"), said("NT", "(NBNO S)", "(NBEL S)"),
    "S = COUT 3 (DROI 4 A B) (DROI 7 A C) ;", AREA, out("COIN", "AIRE"), said("NC", "(NBNO S)", "(NBEL S)")],
    "Rectangle of area 2. One layer has 4 + 7 triangles; rows of 4, 5, 6, 7 segments have 26 nodes and "
    "9 + 11 + 13 triangles. Lines that share A give a triangle of area 1 without the 3 flat elements nor the "
    "3 copies of A.", unit="m2",
    checks=[value("UNE", 2), value("NB", 13, 11, 13), value("TROIS", 2), value("NT", 26, 33), value("COIN", 1),
            value("NC", 23, 30)])
case("cout_arcs", COUT, [
    f"OPTI DIME 2 ELEM TRI3 ; {RAD} S = COUT 4 (CERC 4 A O B) (CERC 7 C O D) ;", AREA, out("AIRE", "AIRE"),
    said("BORD", "(NBEL (CONT S))")],
    "Between arcs of radii 1 and 3 cut in 4 and 7: difference of the two polygonal sectors.", unit="m2",
    checks=[value("AIRE", 0.5 * (9 * 7 * math.sin(math.radians(90 / 7)) - 4 * math.sin(math.radians(22.5)))),
            value("BORD", 4 + 7 + 2 * 4)])
for name, call, category, why in [
        ("opposees", "3 (DROI 4 A B) (DROI 7 C D)", "MAILLAGE", "Opposite lines used to give an area of 1.11 for 2."),
        ("confondues", "1 (DROI 4 A B) (DROI 7 A B)", "MAILLAGE", "No area between the lines."),
        ("zero", "0 (DROI 4 A B) (DROI 7 D C)", "MAILLAGE", "No layer."),
        ("point", "3 A (DROI 7 D C)", "OPERANDE", "A POINT is not a line.")]:
    refuse(f"neg_cout_{name}", COUT, [SIDES, f"S = COUT {call} ;"], category, "COUT", why)
refuse("neg_cout_croisees", COUT, [
    "OPTI DIME 2 ELEM TRI3 ; A = 0. 0. ; B = 2. 0. ; C = 0. 1. ; D = 2. -0.1 ;",
    "S = COUT 1 (DROI 1 A B) (DROI 3 C D) ;"], "MAILLAGE", "COUT", "The lines cross at x = 20/11.")

case("coul_mesh_and_field", COUL, [
    *plate("QUA4", 4, 2), "T = S COUL 'ROUGE' ; F = CHAN 'CHAM' X MO 'STRESSES' ; G = COUL F 'BLEU' ;",
    said("COUL", *[f"(EXTR ({m} ELEM 'COUL') 1)" for m in ("T", "S", "(EXTR G 'MAIL')", "(EXTR F 'MAIL')")]),
    said("NB", "(NBNO T)", "(NBEL T)", "(NBNO (S INTE T))"),
    "MT = 'MODE' T 'THERMIQUE' ;", out("INTE", "(INTG MT X)", "(INTG MO G)", "(MAXI 'ABS' (G - F))"),
    "OPTI COUL 'VERT' ; U = COUL S ;", said("COURANTE", "(EXTR (U ELEM 'COUL') 1)")],
    "The copy takes the colour, the source keeps its own; same nodes, elements and values. Without a name, "
    "the colour of OPTI.", unit="m3",
    checks=[value("NB", 15, 8, 15), value("INTE", 2, 2, 0)],
    words={"COUL": ["ROUG", "DEFA", "BLEU", "DEFA"], "COURANTE": ["VERT"]})
refuse("neg_coul_inconnue", COUL, [*plate("QUA4"), "T = S COUL 'BIDON' ;"], "VALEUR", "COUL", "Unknown colour.")
refuse("neg_coul_chpoint", COUL, [*plate("QUA4"), "T = X COUL 'ROUGE' ;"], "NON DISPONIBLE", "COUL",
       "A CHPOINT has no colour here: refused, not ignored.")
refuse("neg_coul_nombre", COUL, ["T = COUL 3 'ROUGE' ;"], "OPERANDE", "COUL", "A number has no colour.")

manifest = {"schema_version": 1, "corpus_version": "wave8-ops-procs-1",
            "comparison_rule": "|got - value| <= rtol |value| + atol; words and files compare exactly",
            "disclosure": "References are closed forms or exact counts. No Cast3M run validates the syntax or "
                          "any value.", "cases": CASES}
(HERE / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
known = {c["path"] for c in CASES}
stale = [p.name for p in HERE.glob("*.dgibi") if p.name not in known]
print(len(CASES), "cases", *(["stale:", *stale] if stale else []))
