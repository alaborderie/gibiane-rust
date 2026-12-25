"""Independent verifier of the HHT references. Shares no code with generate.py.

Each step solves at once the three equations in (u1, v1, a1): the two Newmark
relations and the balance shifted to t(n) + (1+alpha) h, in 80 digits. Also the
exact solution of the continuous oscillator, and the amplification matrix."""
import cmath
import math
from decimal import Decimal, localcontext


def forces(p, n):
    """Force on B and on the support at step n."""
    if p["LOAD"] == "none":
        force = 0.0
    elif p["LOAD"] == "step":
        force = 400.0
    else:
        force = 400.0 * math.sin(8.0 * (n * p["DT"]))
    return Decimal(force), Decimal(force if p["SUPPORT_LOADED"] else 0.0)


def solve3(rows):
    """Gauss-Jordan on an augmented 3x4 system."""
    for i in range(3):
        pivot = max(range(i, 3), key=lambda r: abs(rows[r][i]))
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for r in range(3):
            if r != i:
                rows[r] = [x - rows[r][i] * y for x, y in zip(rows[r], rows[i])]
    return [r[3] for r in rows]


def history(p, weight=1, load_at_shifted_time=False):
    """States (u, v, a, r) at the steps 0..N. `weight=-1` puts the shift on the
    wrong side, `load_at_shifted_time` samples the sine at t(n)+(1+al)h instead
    of weighting its two ends; both only serve to tell conventions apart."""
    with localcontext() as context:
        context.prec = 80
        m, c, k = (Decimal(p[x]) for x in ("m", "c", "k"))
        al, h = Decimal(p["ALPHA"]), Decimal(p["DT"])
        beta, gamma, s = (1 - al) ** 2 / 4, Decimal("0.5") - al, weight * al
        zero, one = Decimal(0), Decimal(1)
        u, v = Decimal(p["u0"]), Decimal(p["v0"])
        f0, g0 = forces(p, 0)
        a = (f0 - c * v - k * u) / m
        states = [(u, v, a, m / 2 * a - k * u - g0)]
        for n in range(1, max(p["STEPS"]) + 1):
            f1, g1 = forces(p, n)
            load = (1 + s) * f1 - s * f0
            if load_at_shifted_time and p["LOAD"] == "sine":
                load = Decimal(400.0 * math.sin(8.0 * ((n + p["ALPHA"]) * p["DT"])))
            u1, v1, a1 = solve3([
                [one, zero, -beta * h * h, u + h * v + h * h * (Decimal("0.5") - beta) * a],
                [zero, one, -gamma * h, v + h * (1 - gamma) * a],
                [(1 + s) * k, (1 + s) * c, m, load + s * (c * v + k * u)],
            ])
            r = m / 2 * a1 - k * ((1 + s) * u1 - s * u) - ((1 + s) * g1 - s * g0)
            u, v, a, f0, g0 = u1, v1, a1, f1, g1
            states.append((u, v, a, r))
        return states


def references(p):
    states = history(p)
    why = "(u, v, a) system of HHT-alpha, 80 digits"
    out = {}
    for n in p["STEPS"]:
        u, v, a, r = states[n]
        out.update({f"u_{n}": (float(u), "m", why, 1e-8), f"v_{n}": (float(v), "m/s", why, 1e-8),
                    f"a_{n}": (float(a), "m/s2", why, 1e-6), f"r_{n}": (float(r), "N", why, 1e-6)})
    return out


def exact(p, t):
    """(u, v, a) of m u'' + c u' + k u = F, F constant, underdamped."""
    m, c, k = p["m"], p["c"], p["k"]
    rest = 400.0 / k if p["LOAD"] == "step" else 0.0
    assert p["LOAD"] in ("none", "step") and c * c < 4 * m * k
    root = complex(-c / (2 * m), math.sqrt(4 * m * k - c * c) / (2 * m))
    # u - rest = Re(z exp(root t)), with the initial value and speed.
    y0 = p["u0"] - rest
    z = complex(y0, (root.real * y0 - p["v0"]) / root.imag)
    e = z * cmath.exp(root * t)
    return rest + e.real, (root * e).real, (root * root * e).real


def spectral_radius(alpha, omega_dt):
    """Largest root of the amplification of (u, h v, h^2 a) for u'' + w^2 u = 0."""
    beta, gamma, w = (1 - alpha) ** 2 / 4, 0.5 - alpha, omega_dt**2
    columns = []
    for u, v, a in ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)):
        up, vp = u + v + (0.5 - beta) * a, v + (1 - gamma) * a
        a1 = -w * ((1 + alpha) * up - alpha * u) / (1 + (1 + alpha) * beta * w)
        columns.append((up + beta * a1, vp + gamma * a1, a1))
    (p, q, r), (s, t, x), (y, z, o) = columns
    trace = p + t + o
    minors = p * t - s * q + p * o - y * r + t * o - z * x
    det = p * (t * o - z * x) - s * (q * o - z * r) + y * (q * x - t * r)
    # Roots of l^3 - trace l^2 + minors l - det, by Durand-Kerner.
    roots = [complex(0.4, 0.9) ** i for i in range(3)]
    for _ in range(500):
        for i in range(3):
            value = ((roots[i] - trace) * roots[i] + minors) * roots[i] - det
            other = 1
            for j in range(3):
                if j != i:
                    other *= roots[i] - roots[j]
            if other:
                roots[i] -= value / other
    return max(abs(x) for x in roots)
