"""Exact solutions for `SORET` and `FLUAGE NORTON`, and those of the discrete
equations where a case says so. Nothing here comes from an engine run.

SORET: flux `J = -D (C' + K H' C)`. With `kappa = K H'` constant, the profiles of
constant flux are `a + b exp(-kappa x)`, and `J = -D kappa a`.

Norton: `p = A s^n t^m` under a constant stress. The rate follows the strain
already there, so that `y = p^(1/m)` obeys `dy/dt = (A s^n)^(1/m)`.
"""
import math


# --- SORET -------------------------------------------------------------------

def cell_ratio(z, quadratic=False):
    """`C(x + h) / C(x)` without flux, `z = kappa h`, in the discrete equations:
    the Pade approximant of `exp(-z)` of the degree of the element."""
    if quadratic:
        return (1 - z / 2 + z * z / 12) / (1 + z / 2 + z * z / 12)
    return (1 - z / 2) / (1 + z / 2)


def ring_ratio(z, middle, h):
    """The same for a linear cell of mean radius `middle` across an axis: the
    integral of `(C' + kappa C) r` over the cell is null."""
    shift = z * h / 12
    return (middle * (1 - z / 2) + shift) / (middle * (1 + z / 2) + shift)


def between(c1, c2, decay):
    """`a, b` of the profile `a + b w`, with `w` = 1 at the first end, `decay` at the other."""
    b = (c1 - c2) / (1 - decay)
    return c1 - b, b


# --- Norton ------------------------------------------------------------------

def creep(a, n, m, s, t):
    return a * s**n * t**m


def two_levels(a, n, m, first, t1, second, t2):
    """`p` after `t1` under one stress then `t2` under another, by strain hardening."""
    return ((a * first**n) ** (1 / m) * t1 + (a * second**n) ** (1 / m) * t2) ** m


def relaxation_time(start, modulus, a, n, m, left):
    """Time for `s = start - modulus p` to fall to `left`: `m` is 1 or 1/2.

    With `u = s / start` and `N = n / m`, `dp = -start/modulus du`, and
    `p^(1/m - 1) dp / m = (A s^n)^(1/m) dt`."""
    u, big = left / start, n / m
    speed = (a * start**n) ** (1 / m)
    if m == 1:
        span = -math.log(u) if big == 1 else (u ** (1 - big) - 1) / (big - 1)
        return start / modulus / speed * span
    assert m == 0.5
    if big == 1:
        span = -math.log(u) - (1 - u)
    elif big == 2:
        span = 1 / u - 1 + math.log(u)
    else:
        span = (u ** (1 - big) - 1) / (big - 1) - (u ** (2 - big) - 1) / (big - 2)
    return 2 * (start / modulus) ** 2 / speed * span


def relaxed(start, modulus, a, n, m, t):
    """Stress left at `t`."""
    if m == 1:
        z = modulus * a * start ** (n - 1) * t
        return start * (math.exp(-z) if n == 1 else (1 + (n - 1) * z) ** (1 / (1 - n)))
    low, high = -700.0 / max(n / m, 1), 0.0
    for _ in range(200):
        middle = 0.5 * (low + high)
        if relaxation_time(start, modulus, a, n, m, start * math.exp(middle)) > t:
            low = middle
        else:
            high = middle
    return start * math.exp(0.5 * (low + high))
