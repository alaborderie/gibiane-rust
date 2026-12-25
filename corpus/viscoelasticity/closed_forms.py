"""Closed forms of linear viscoelasticity, from the hereditary (Boltzmann)
integral of a piecewise-linear history. Independent of the engine's recurrence.

A history is `[(t0, v0), (t1, v1), ...]`: the value jumps to `v0` at `t0` and is
linear between the points.
"""
import math


def value(history, t):
    for (a, va), (b, vb) in zip(history, history[1:]):
        if t <= b:
            return va + (vb - va) * (t - a) / (b - a)
    return history[-1][1]


def segments(history, t):
    """`(start, end, rate)` of the parts of the history before `t`."""
    for (a, va), (b, vb) in zip(history, history[1:]):
        if a < t:
            yield a, min(b, t), (vb - va) / (b - a)


def fading(history, tau, t):
    """`integral exp(-(t-s)/tau) dv(s)`, the initial jump included."""
    total = history[0][1] * math.exp(-(t - history[0][0]) / tau)
    for a, b, rate in segments(history, t):
        total += rate * tau * (math.exp(-(t - b) / tau) - math.exp(-(t - a) / tau))
    return total


def maxwell_stress(strain, relaxed, branches, t):
    """`sigma(t) = integral E(t-s) d eps(s)`, `E = relaxed + sum E_i exp(-t/tau_i)`."""
    return relaxed * value(strain, t) + sum(e * fading(strain, tau, t) for e, tau in branches)


def kelvin_strain(stress, young, cells, t):
    """`eps(t) = integral J(t-s) d sigma(s)`, `J = 1/young + sum (1 - exp(-t/tau_i))/E_i`."""
    s = value(stress, t)
    return s / young + sum((s - fading(stress, tau, t)) / e for e, tau in cells)


def sls_creep(stress, relaxed, branch, t):
    """Creep under a step stress of one Maxwell branch beside a spring."""
    e, tau = branch
    instant = relaxed + e
    slow = tau * instant / relaxed
    return stress * (1 / relaxed - (1 / relaxed - 1 / instant) * math.exp(-t / slow))


def kelvin_relaxation(strain, young, cell, t):
    """Stress under a step strain of a spring in series with one Kelvin cell."""
    e, tau = cell
    long_term = 1 / (1 / young + 1 / e)
    # Relaxation time of the cell with the spring in series.
    fast = tau * e / (young + e)
    return strain * (long_term + (young - long_term) * math.exp(-t / fast))


def work(stresses, strains):
    """Trapezoidal `integral sigma d eps` over the computed times."""
    return sum(0.5 * (s0 + s1) * (e1 - e0)
               for s0, s1, e0, e1 in zip(stresses, stresses[1:], strains, strains[1:]))
