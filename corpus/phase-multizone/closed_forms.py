"""Closed form of the two-zone bar, shared by `generate.py` and `run.py`.

Two elements of unit length on `A M B`: `rho c = 2 * 1.5` on `A M` and
`4 * 0.5` on `M B`, so 5 J/K in all. Their latent energies are `2 * QLAT1` at
`TPHA1 = 0` and `4 * QLAT2` at `TPHA2 = 1`. A conductivity of 1e8 keeps the bar
at one temperature to within `P / K < 1e-6 K`, so that the enthalpy
`H = 5 T + L1 [T > 0] + L2 [T > 1]` grows by the power given at `M`."""

HEAT = 2 * 1.5 + 4 * 0.5


def temperature(h, l1, l2):
    """The temperature at the enthalpy `h`, counted from the solid at 0."""
    taken = 0.0
    for level, width in [(0.0, l1), (1.0, l2)]:
        if h <= HEAT * level + taken:
            break
        if h <= HEAT * level + taken + width:
            return level
        taken += width
    return (h - taken) / HEAT


def references(p):
    l1, l2 = 2 * p["QLAT1"], 4 * p["QLAT2"]
    start = HEAT * p["T_init"] + (l1 if p["T_init"] > 0 else 0) + (l2 if p["T_init"] > 1 else 0)
    return {f"t{n}": (temperature(start + p["P"] * p["DT"] * n, l1, l2), "K",
                      "enthalpy balance", 1e-9)
            for n in range(1, int(p["STEPS"]) + 1)}
