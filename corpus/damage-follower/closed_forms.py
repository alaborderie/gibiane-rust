"""Closed forms for corpus/damage-follower. Standard library only; nothing here
calls or reads the engine.

Damage follows the published Mazars model for homogeneous strain states.
Follower loads use exact equilibrium of homogeneous Saint Venant-Kirchhoff blocks
and of bars, and the elastica (Euler-Bernoulli, inextensible) for the cantilever.
"""
import math

# --- damage ------------------------------------------------------------------
E, NU, K0 = 30e9, 0.2, 1e-4
LEFT = 1e-6
AT, BT, AC, BC = 0.9, 1.2e4, 1.2, 2e3


def left(y, a, b, k0=K0):
    """1 - D_i(Y)"""
    return k0 * (1 - a) / y + a * math.exp(-b * (y - k0)) if y > k0 else 1.0


def intact(y, tension=1.0, beta=1.0, k0=K0, at=AT, bt=BT):
    t, c = tension**beta, (1 - tension)**beta
    # The law keeps this share, where the published D would pass one (A > 1).
    return max(1 - t * (1 - left(y, at, bt, k0)) - c * (1 - left(y, AC, BC, k0)), LEFT * k0 / y if y > k0 else 1)


def history(strains, equivalent, stress, tension=1.0, **law):
    """(stress, D, KAPP) for a proportional path: the largest equivalent strain
    met rules the damage."""
    out, largest = [], law.get("k0", K0)
    for e in strains:
        largest = max(largest, equivalent(e))
        k = intact(largest, tension, **law)
        out.append((k * stress(e), 1 - k, largest))
    return out


def stretched(strains, **law):
    """(force over the initial section, D, KAPP) of a bar whose Green strain grows:
    1 - D is that of small strains times sqrt((1 + 2 K0) / (1 + 2 Y)), so the force
    is sqrt(1 + 2 K0) times the stress of small strains once damaged."""
    out = []
    for e in strains:
        k = intact(e, **law) * math.sqrt((1 + 2 * K0) / (1 + 2 * max(e, K0)))
        out.append((k * E * e * math.sqrt(1 + 2 * e), 1 - k, max(e, K0)))
    return out


def rising_strain(force, bt):
    """Strain of the rising branch, before the peak at 1/BT, that carries it."""
    low, high = 0.0, 1 / bt
    for _ in range(200):
        mid = 0.5 * (low + high)
        low, high = (mid, high) if E * mid * intact(max(mid, K0), bt=bt) < force else (low, mid)
    return low


# --- blocks under pressure ---------------------------------------------------
def follower_square(p, c):
    """Stretch in plane strain, `c = C11 + C12`. The Cauchy stress a^2 S / a^2 is
    -p, with S = c (a^2 - 1) / 2."""
    return math.sqrt(1 - 2 * p / c)


def follower_cube(p, c):
    """Stretch of a cube, `c = 3 K`: a^2 S / a^3 = -p."""
    return -p / c + math.sqrt((p / c)**2 + 1)


def dead_block(p, c):
    """a S = -p, on the branch that leaves a = 1."""
    a = 1.0
    for _ in range(100):
        a -= (a * (a * a - 1) * c / 2 + p) / ((3 * a * a - 1) * c / 2)
    return a


# --- bars --------------------------------------------------------------------
def stretch(force, ea):
    """EA (s^2 - 1) s / 2 = force"""
    s = 1.0
    for _ in range(100):
        s -= ((s * s - 1) * s * ea / 2 - force) / ((3 * s * s - 1) * ea / 2)
    return s


def pull(a, b, u, ea):
    """Force that a bar from `a` to `b` needs at its end b displaced by `u`."""
    d0 = (b[0] - a[0], b[1] - a[1])
    d = (d0[0] + u[0], d0[1] + u[1])
    l0 = math.hypot(*d0)
    n = ea * ((d[0]**2 + d[1]**2) / l0**2 - 1) / 2 / l0
    return (n * d[0], n * d[1])


O, P, Q = (0.0, 0.0), (1.0, 0.0), (1.0, -1.0)


def truss_force(u, ea):
    a, b = pull(O, P, u, ea), pull(Q, P, u, ea)
    return (a[0] + b[0], a[1] + b[1])


def truss_dead(force, ea):
    """Displacement of P under a dead force, by continuation from rest."""
    u, steps, h = [0.0, 0.0], 200, 1e-7
    for i in range(1, steps + 1):
        for _ in range(30):
            f = truss_force(u, ea)
            r = [force[k] * i / steps - f[k] for k in (0, 1)]
            col = [[(truss_force((u[0] + h * (j == 0), u[1] + h * (j == 1)), ea)[k]
                     - truss_force((u[0] - h * (j == 0), u[1] - h * (j == 1)), ea)[k]) / (2 * h)
                    for k in (0, 1)] for j in (0, 1)]
            det = col[0][0] * col[1][1] - col[1][0] * col[0][1]
            u[0] += (r[0] * col[1][1] - r[1] * col[1][0]) / det
            u[1] += (col[0][0] * r[1] - col[0][1] * r[0]) / det
    return u


# --- elastica ----------------------------------------------------------------
def _shoot(load, follower, tip):
    """Integrates theta from the free end, where M = 0 and theta = tip, over a
    unit length: theta'(s) = -M, M' = load cos(angle of the section to the
    force). Returns theta at the clamp and the vector from the clamp to the tip."""
    n = 4000
    h = 1.0 / n
    y = [tip, 0.0, 0.0, 0.0]

    def slope(y):
        lever = math.cos(y[0] - tip) if follower else math.cos(y[0])
        return [-y[1], load * lever, math.cos(y[0]), math.sin(y[0])]

    for _ in range(n):
        k1 = slope(y)
        k2 = slope([a + h / 2 * b for a, b in zip(y, k1)])
        k3 = slope([a + h / 2 * b for a, b in zip(y, k2)])
        k4 = slope([a + h * b for a, b in zip(y, k3)])
        y = [a + h / 6 * (p + 2 * q + 2 * r + s) for a, p, q, r, s in zip(y, k1, k2, k3, k4)]
    return y


def elastica(load, follower):
    """Tip displacement over the length and tip rotation of a cantilever along X
    under F L^2 / (E I) = `load`, transverse to the tip or along Y."""
    if follower:
        # Only differences of angles matter: one integration from any tip angle.
        tip = -_shoot(load, True, 0.0)[0]
    else:
        low, high = 0.0, math.pi / 2
        for _ in range(60):
            tip = 0.5 * (low + high)
            low, high = (tip, high) if _shoot(load, False, tip)[0] < 0 else (low, tip)
    y = _shoot(load, follower, tip)
    return y[2] - 1, y[3], tip
