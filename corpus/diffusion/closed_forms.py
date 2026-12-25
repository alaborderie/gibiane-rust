"""Closed forms of Fickian diffusion, `CDIF dc/dt = div(D grad c) + s`.

`discrete_mode` is the exact answer of linear elements and of the theta scheme to
the first mode: it tells an error of the engine from the error of the method.
"""
import math


def slab(x, length, d, held, flux=0.0, source=0.0):
    """Held at 0, `flux` entering at `length`, uniform source."""
    return held + (flux + source * length) * x / d - source * x * x / (2 * d)


def annulus(r, r1, r2, c1, c2):
    return c1 + (c2 - c1) * math.log(r / r1) / math.log(r2 / r1)


def annulus_flow(r1, r2, c1, c2, d, height):
    """What crosses every cylinder, outwards."""
    return 2 * math.pi * height * d * (c1 - c2) / math.log(r2 / r1)


def rate(length, d, cdif):
    """Decay of `cos(pi x / 2L)`, insulated at 0 and held to zero at L."""
    return d / cdif * (math.pi / (2 * length)) ** 2


def discrete_mode(length, d, cdif, cells, dt, steps, theta):
    h = length / cells
    a = math.pi * h / (2 * length)
    lam = 6 * d / (cdif * h * h) * (1 - math.cos(a)) / (2 + math.cos(a))
    return ((1 - (1 - theta) * lam * dt) / (1 + theta * lam * dt)) ** steps


def step_slab(x, t, length, d, cdif):
    """Empty slab, insulated at 0, whose face at L is held to 1 from t = 0."""
    total, sign = 1.0, 1
    for n in range(200):
        k = (2 * n + 1) * math.pi / (2 * length)
        total -= sign * 4 / ((2 * n + 1) * math.pi) * math.exp(-d / cdif * k * k * t) * math.cos(k * x)
        sign = -sign
    return total


def step_half_space(x, t, d, cdif):
    return math.erfc(x / (2 * math.sqrt(d / cdif * t)))


def rotated(d1, d2, angle):
    """`Dxx, Dxy, Dyy` for the axis 1 at `angle` from x."""
    c, s = math.cos(angle), math.sin(angle)
    return d1 * c * c + d2 * s * s, (d1 - d2) * c * s, d1 * s * s + d2 * c * c
