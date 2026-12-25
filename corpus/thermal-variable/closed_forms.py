"""Closed forms of the variable-property cases, shared by `generate.py` and
`run.py`. Nothing here comes from an engine run.

`RHO(T)` stores `RHO(T) C dT` at fixed volume, so the enthalpy of a volume is
`C I(T)`, `I` the integral of `RHO`, plus `RHO(TPHA) QLAT` once melted. Steady
conduction makes the integral of `K` linear along a wall."""
import math

T_AXIS = [250.0, 290.0, 310.0, 350.0]
# Original round numbers, of no real material.
RHO_FALLING = [1100.0, 1000.0, 800.0, 700.0]
RHO_RISING = [700.0, 800.0, 1000.0, 1100.0]
K_FALLING = [2.0, 1.5, 0.5, 0.4]
RHO_TABLES = {0: RHO_FALLING, 1: RHO_RISING}
# `K = RHO = 1 + A T`, one straight line, for the diffusion cases.
A = 0.5
LINE = ([-1.0, 3.0], [0.5, 2.5])


def at(x, y, t):
    for i in range(len(x) - 1):
        if t <= x[i + 1]:
            return y[i] + (y[i + 1] - y[i]) * (t - x[i]) / (x[i + 1] - x[i])
    raise ValueError(t)


def integral(x, y, t):
    """From the start of the table to `t`, exactly."""
    total = 0.0
    for i in range(len(x) - 1):
        end = min(t, x[i + 1])
        if end > x[i]:
            total += (end - x[i]) * (y[i] + at(x, y, end)) / 2
    return total


def bisect(function, low, high):
    """Root of an increasing function."""
    for _ in range(200):
        mid = (low + high) / 2
        if function(mid) > 0:
            high = mid
        else:
            low = mid
    return (low + high) / 2


def at_enthalpy(sensible, plateaus, h, low, high):
    """Temperature of the enthalpy `h`; `plateaus` are `(TPHA, energy)`."""
    taken = 0.0
    for level, energy in sorted(plateaus):
        if h <= sensible(level) + taken:
            break
        if h <= sensible(level) + taken + energy:
            return level
        taken += energy
    return bisect(lambda t: sensible(t) + taken - h, low, high)


def history(sensible, plateaus, start, energies):
    """Temperatures after each of the cumulated `energies`."""
    first = sensible(start) + sum(e for level, e in plateaus if start > level)
    return {f"t{n}": (at_enthalpy(sensible, plateaus, first + q, T_AXIS[0], T_AXIS[-1]),
                      "K", "enthalpy balance", 1e-9)
            for n, q in enumerate(energies, 1)}


def energies(p):
    """Heat given after each step. The source keeps its sign for `TURN` steps,
    then changes it."""
    total, out = 0.0, []
    for n in range(1, int(p["STEPS"]) + 1):
        total += p["DT"] * p["Q"] * (1 if n <= p["TURN"] else -1)
        out.append(total)
    return out


def uniform(p):
    """Bar under a uniform source, per unit of volume."""
    rho = RHO_TABLES[int(p["TABLE"])]
    plateaus = [(p["TPHA"], at(T_AXIS, rho, p["TPHA"]) * p["QLAT"])] if p["QLAT"] else []
    return history(lambda t: p["C"] * integral(T_AXIS, rho, t), plateaus, p["T_init"], energies(p))


# Two elements of unit length kept at one temperature by a large conductivity:
# `(C, RHO, TPHA, QLAT)`. Heat enters at the shared node.
ZONES = [(2.0, RHO_FALLING, 295.0, 50.0), (1.5, RHO_RISING, 305.0, 80.0)]
LARGE_K = [5.0e8, 1.0e9, 5.0e8, 1.5e9]
CONSTANT_RHO = 900.0


def zones(p):
    """`CONSTANT` gives the second zone a constant density."""
    laws = [ZONES[0], ZONES[1]]
    if p["CONSTANT"]:
        c, _, tpha, qlat = ZONES[1]
        laws[1] = (c, [CONSTANT_RHO] * 4, tpha, qlat)
    plateaus = [(tpha, at(T_AXIS, rho, tpha) * qlat) for _, rho, tpha, qlat in laws]
    return history(lambda t: sum(c * integral(T_AXIS, rho, t) for c, rho, _, _ in laws),
                   plateaus, p["T_init"], energies(p))


def wall(p):
    """Wall of unit length between two temperatures: at the quarter points."""
    def total(t):
        return integral(T_AXIS, K_FALLING, t)
    left, right = total(p["T0"]), total(p["T1"])
    out = {}
    for i, x in enumerate([0.25, 0.5, 0.75], 1):
        target = left + (right - left) * x
        out[f"tq{i}"] = (bisect(lambda t: total(t) - target, *T_AXIS[::3]), "K",
                         "the integral of K is linear in x", 1e-9)
    return out


def wall_atol(p):
    """For any engine that samples `K` inside its elements. At an inner point of
    the table of slope change `s`, the middle of an element that spans `dT`
    misses at most `s dT^2 / 8` of the integral of `K`; the nodes then miss at
    most the sum over `min K`. `dT = flux h / K`, `K` falling along the element."""
    x, y = T_AXIS, K_FALLING
    slopes = [(y[i + 1] - y[i]) / (x[i + 1] - x[i]) for i in range(3)]
    low, high = sorted([p["T0"], p["T1"]])
    step = (integral(x, y, high) - integral(x, y, low)) / p["N"]
    missed = 0.0
    for t, before, after in zip(x[1:], slopes, slopes[1:]):
        span = step / at(x, y, min(t + step / min(y), x[-1]))
        missed += abs(after - before) * span ** 2 / 8
    return missed / min(y)


def exchange(p):
    """Wall held at `T0`, exchanging `H (T1 - TE)` at its other end."""
    def total(t):
        return integral(T_AXIS, K_FALLING, t)
    end = bisect(lambda t: p["H"] * (t - p["TE"]) - (total(p["T0"]) - total(t)), *T_AXIS[::3])
    return {"tend": (end, "K", "conducted flux equals exchanged flux", 1e-9)}


def temperature(phi):
    """Inverse of `phi = T + A T^2 / 2`, the integral of `1 + A T`."""
    return (math.sqrt(1 + 2 * A * phi) - 1) / A


def mode(p):
    """With `RHO C = K` the integral of `K` obeys the linear heat equation: a
    half sine between ends at 0 decays as `exp(-pi^2 t)`."""
    phi = p["AMP"] * math.exp(-math.pi ** 2 * p["TIME"])
    return {"tm": (temperature(phi), "1", "half sine of the integral of K", 1e-9)}


def mode_atol(p):
    """Leading errors of implicit Euler and linear elements on the linear
    equation, doubled for what the table adds."""
    decay = abs(p["AMP"]) * math.exp(-math.pi ** 2 * p["TIME"]) * math.pi ** 4 * p["TIME"]
    return 2 * decay * (p["TIME"] / p["STEPS"] / 2 + 1 / p["N"] ** 2 / 12)


def stefan(p):
    """One-phase melting from a wall at 1, transition at 0, `RHO C = K`,
    `RHO(0) QLAT = 1`: Neumann's solution for the integral of `K`."""
    face = 1 + A / 2
    root = bisect(lambda v: v * math.exp(v * v) * math.erf(v) - face / math.sqrt(math.pi), 0.1, 2.0)
    share = math.erf(p["x"] / (2 * math.sqrt(p["t"]))) / math.erf(root)
    return {"tq": (temperature(face * (1 - share)), "1", "Neumann, for the integral of K", 1e-9)}


def stefan_atol(p):
    """One element on the position of the front, `K` being at least 1."""
    face = 1 + A / 2
    root = bisect(lambda v: v * math.exp(v * v) * math.erf(v) - face / math.sqrt(math.pi), 0.1, 2.0)
    return face / p["N"] / (2 * root * math.sqrt(p["t"]))


KINDS = {"tv_uniform": uniform, "tv_zones": zones, "tv_wall": wall, "tv_exchange": exchange,
         "tv_mode": mode, "tv_stefan": stefan}
# Fixed before the first run. Uniform cases are exact at any step. The two zones
# differ by `Q / K = 2e-6 K`, and rounding in `K T` is of the same size.
ATOL = {"tv_uniform": lambda p: 1e-6, "tv_zones": lambda p: 1e-5, "tv_wall": wall_atol,
        "tv_exchange": wall_atol, "tv_mode": mode_atol, "tv_stefan": stefan_atol}
