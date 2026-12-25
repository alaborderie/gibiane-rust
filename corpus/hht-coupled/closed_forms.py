"""Independent verifier of the coupled HHT references. Imports nothing of
generate.py: its own instants, matrices, loads and solver.

Each step solves at once, in 50 digits, the two Newmark relations of the three
free UX, their balance shifted to t(n) + (1+alpha) h and the row of the held
node: unknowns (u, v, a, r). Also the exact solution of the continuous system,
by the exponential of its first-order form on each straight piece of the loads."""
from decimal import Decimal as D
from decimal import localcontext

PRECISION = 50
X = (D(0), D(1), D("1.5"), D(3))
# Young 600, section 1, density 6.
M = [[D(0)] * 4 for _ in range(4)]
K = [[D(0)] * 4 for _ in range(4)]
with localcontext() as _context:
    _context.prec = PRECISION
    for left in range(3):
        length = X[left + 1] - X[left]
        for row, column, mass, spring in ((0, 0, 2, 1), (0, 1, 1, -1), (1, 0, 1, -1), (1, 1, 2, 1)):
            M[left + row][left + column] += D(6) * length * mass / 6
            K[left + row][left + column] += D(600) * spring / length


def damping(p):
    c = [[D(p["CM"]) * M[i][j] + D(p["CK"]) * K[i][j] for j in range(4)] for i in range(4)]
    c[3][3] += D(p["DASH"])
    return c


def close(a, b):
    return abs(a - b) <= 1e-9 * max(abs(a), abs(b))


def instants(p):
    """(computed times, computed index of each saved rank)."""
    pool = sorted(list(p["CALC"]) + list(p["SAVE"] or []))
    times = [0.0]
    for t in pool:
        if t > 0.0 and not close(t, times[-1]):
            times.append(t)
    if p["SAVE"] is None:
        return times, list(range(len(times)))
    return times, [0] + [n for n in range(1, len(times)) if any(close(s, times[n]) for s in p["SAVE"])]


def loads_at(p, t):
    out = [D(0)] * 4
    for node, amplitude, points in p["LOADS"]:
        xs = [D(x) for x, _ in points]
        ys = [D(y) for _, y in points]
        value = ys[0] if t <= xs[0] else ys[-1]
        for i in range(len(xs) - 1):
            if xs[i] < t <= xs[i + 1]:
                value = (ys[i] * (xs[i + 1] - t) + ys[i + 1] * (t - xs[i])) / (xs[i + 1] - xs[i])
        out["ABCD".index(node)] += D(amplitude) * value
    return out


def gauss_jordan(rows):
    size = len(rows)
    for i in range(size):
        pivot = max(range(i, size), key=lambda r: abs(rows[r][i]))
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for r in range(size):
            if r != i and rows[r][i]:
                rows[r] = [x - rows[r][i] * y for x, y in zip(rows[r], rows[i])]
    return [row[size] for row in rows]


def initial(p, c):
    u = [D(p["U0"].get(n, 0.0)) for n in "ABCD"]
    v = [D(p["V0"].get(n, 0.0)) for n in "ABCD"]
    f = loads_at(p, D(0))
    # M a + C v + K u = F + r on A, where a = 0, and on B, C, D, where r = 0.
    rows = []
    for i in range(4):
        rest = f[i] - sum(c[i][j] * v[j] + K[i][j] * u[j] for j in range(4))
        rows.append([M[i][1], M[i][2], M[i][3], D(-1 if i == 0 else 0), rest])
    a1, a2, a3, r = gauss_jordan(rows)
    return u, v, [D(0), a1, a2, a3], f, r


def history(p, weight=1, load_at_shifted_time=False):
    """(u, v, a, r) at each computed time. `weight=-1` puts the shift on the
    wrong side, `load_at_shifted_time` samples the loads at t(n)+(1+al)h instead
    of weighting their values at the two ends; both only tell conventions apart."""
    with localcontext() as context:
        context.prec = PRECISION
        times, _ = instants(p)
        c = damping(p)
        al = D(p["ALPHA"])
        s = weight * al
        beta, gamma = (1 - al) ** 2 / 4, D("0.5") - al
        u, v, a, f, r = initial(p, c)
        states = [(u, v, a, r)]
        for t0, t1 in zip(times, times[1:]):
            h = D(t1) - D(t0)
            f1 = loads_at(p, D(t1))
            load = [(1 + s) * f1[i] - s * f[i] for i in range(4)]
            if load_at_shifted_time:
                load = loads_at(p, D(t0) + (1 + al) * h)
            rows = []
            for i in range(3):  # u1 - beta h^2 a1 = ..., v1 - gamma h a1 = ...
                n = i + 1
                row = [D(0)] * 11
                row[i], row[6 + i] = D(1), -beta * h * h
                row[10] = u[n] + h * v[n] + h * h * (D("0.5") - beta) * a[n]
                rows.append(row)
                row = [D(0)] * 11
                row[3 + i], row[6 + i] = D(1), -gamma * h
                row[10] = v[n] + h * (1 - gamma) * a[n]
                rows.append(row)
            for i in range(4):
                row = [(1 + s) * K[i][j] for j in (1, 2, 3)] + [(1 + s) * c[i][j] for j in (1, 2, 3)]
                row += [M[i][j] for j in (1, 2, 3)] + [D(-1 if i == 0 else 0)]
                row.append(load[i] + s * sum(c[i][j] * v[j] + K[i][j] * u[j] for j in range(4)))
                rows.append(row)
            x = gauss_jordan(rows)
            u, v, a, f, r = [D(0)] + x[:3], [D(0)] + x[3:6], [D(0)] + x[6:9], f1, x[9]
            states.append((u, v, a, r))
        return states


def references(p):
    with localcontext() as context:
        context.prec = PRECISION
        states = history(p)
    times, saved = instants(p)
    why = "(u, v, a, r) system of HHT-alpha, 50 digits"
    out = {}
    for rank in p["OUT"]:
        u, v, a, r = states[saved[rank]]
        for i, node in ((1, "b"), (2, "c"), (3, "d")):
            out.update({f"u{node}_{rank}": (float(u[i]), "m", why, 1e-8),
                        f"v{node}_{rank}": (float(v[i]), "m/s", why, 1e-8),
                        f"a{node}_{rank}": (float(a[i]), "m/s2", why, 1e-6)})
        out[f"r_{rank}"] = (float(r), "N", why, 1e-6)
        if p["SAVE"] is not None:
            out[f"t_{rank}"] = (times[saved[rank]], "s", why, 0.0)
    return out


def multiply(a, b):
    return [[sum(x * y for x, y in zip(row, column)) for column in zip(*b)] for row in a]


def exponential(a):
    """exp(a) by scaling, Taylor and squaring."""
    size = len(a)
    norm = max(sum(abs(x) for x in row) for row in a)
    halvings = 0
    while norm > D("0.5"):
        norm /= 2
        halvings += 1
    a = [[x / 2**halvings for x in row] for row in a]
    term = [[D(int(i == j)) for j in range(size)] for i in range(size)]
    total = [row[:] for row in term]
    for k in range(1, 30):
        term = [[x / k for x in row] for row in multiply(term, a)]
        total = [[x + y for x, y in zip(r, s)] for r, s in zip(total, term)]
    for _ in range(halvings):
        total = multiply(total, total)
    return total


def exact(p, t):
    """(u, v, a, r) of M a + C v + K u = F(t) + r at the time t."""
    with localcontext() as context:
        context.prec = PRECISION
        c = damping(p)
        u, v, _, _, _ = initial(p, c)
        free = (1, 2, 3)

        def solve_mass(vector):
            return gauss_jordan([[M[i][j] for j in free] + [vector[k]] for k, i in enumerate(free)])

        t = D(t)
        breaks = sorted({D(x) for _, _, points in p["LOADS"] for x, _ in points if 0 < D(x) < t})
        stiff = [solve_mass([-K[i][j] for i in free]) for j in free]
        damp = [solve_mass([-c[i][j] for i in free]) for j in free]
        y = u[1:] + v[1:]
        start = D(0)
        for end in breaks + [t]:
            if end > start:
                f0, f1 = loads_at(p, start), loads_at(p, end)
                base = solve_mass([f0[i] for i in free])
                slope = solve_mass([(f1[i] - f0[i]) / (end - start) for i in free])
                # y = (u, v, 1, time since start)
                system = [[D(0)] * 8 for _ in range(8)]
                for i in range(3):
                    system[i][3 + i] = D(1)
                    for j in range(3):
                        system[3 + i][j], system[3 + i][3 + j] = stiff[j][i], damp[j][i]
                    system[3 + i][6], system[3 + i][7] = base[i], slope[i]
                system[7][6] = D(1)
                step = exponential([[x * (end - start) for x in row] for row in system])
                state = y + [D(1), D(0)]
                y = [sum(a * b for a, b in zip(step[i], state)) for i in range(6)]
                start = end
        u, v = [D(0)] + y[:3], [D(0)] + y[3:]
        f = loads_at(p, t)
        rest = [f[i] - sum(c[i][j] * v[j] + K[i][j] * u[j] for j in range(4)) for i in range(4)]
        a = [D(0)] + solve_mass([rest[i] for i in free])
        return u, v, a, sum(M[0][j] * a[j] for j in range(4)) - rest[0]


def orders(p_of_level, shifted):
    """Errors at the last computed time for each grid of a family, and their
    orders. `a` and `r` are compared at t and at t + alpha h_last."""
    table = []
    for p in p_of_level:
        with localcontext() as context:
            context.prec = PRECISION
            times, _ = instants(p)
            u, v, a, r = history(p)[-1]
            t, h = D(times[-1]), D(times[-1]) - D(times[-2])
            now = exact(p, t)
            then = exact(p, t + D(p["ALPHA"]) * h) if shifted else now
            table.append([float(max(abs(x - y) for x, y in zip(mine, true)))
                          for mine, true in ((u, now[0]), (v, now[1]), (a, now[2]), (a, then[2]))]
                         + [float(abs(r - now[3])), float(abs(r - then[3]))])
    return table
