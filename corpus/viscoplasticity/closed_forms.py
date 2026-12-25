"""Closed forms of Perzyna and Chaboche viscoplasticity: exact solutions of the
rate equations, not of any scheme in time.

`dp/dt = <F / K>^N` with `F = J(s - X) - SIGY - R`.
"""
import math


def rate(overstress, viscosity, exponent):
    return (max(overstress, 0.0) / viscosity) ** exponent


def relaxed(start, modulus, viscosity, exponent, t):
    """Overstress of `F' = -modulus (F / K)^N` from `start`: exponential for
    `N = 1`, a power of time otherwise (null in a finite time below 1)."""
    if exponent == 1:
        return start * math.exp(-modulus * t / viscosity)
    base = start ** (1 - exponent) + (exponent - 1) * modulus * t / viscosity**exponent
    return base ** (1 / (1 - exponent)) if base > 0 else 0.0


def linear_loading(modulus, viscosity, strain_rate, t):
    """Overstress a time `t` after the threshold, at a constant strain rate, `N = 1`."""
    return viscosity * strain_rate * -math.expm1(-modulus * t / viscosity)


def steady(viscosity, exponent, strain_rate):
    """Overstress that flows at the imposed rate."""
    return viscosity * strain_rate ** (1 / exponent)


def hardening_creep(drive, amplitude, recall, viscosity, t):
    """`p` when `p' = (drive + amplitude exp(-recall p)) / K`, that is `N = 1`
    under a constant stress. `u = exp(recall p)` follows a linear equation. `drive` is
    what the saturated hardening leaves of the overstress; below zero `p` is bounded."""
    if drive == 0:
        return math.log1p(recall * amplitude * t / viscosity) / recall
    grown = math.expm1(recall * drive * t / viscosity)
    return math.log1p((1 + amplitude / drive) * grown) / recall


def saturating(limit, recall, p):
    """`limit (1 - exp(-recall p))`: back stress or isotropic hardening."""
    return -limit * math.expm1(-recall * p)
