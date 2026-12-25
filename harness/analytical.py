"""Closed-form references for the analytical corpora (SI units).

Each reference returns {metric: (value, unit, formula, atol)}. The static
discretisations are exact for their load case, so the only expected deviation
is solver round-off. The modal, transient, dynamic, axisymmetric and shell
cases have discretisation error, covered by the tolerances in their manifest.
"""
import math
from decimal import Decimal, localcontext

PA = 1e-4  # stress atol of the patch cases
RTOL = 1e-6  # round-off head-room for the exact elements above, at N <= 20


def bar(p):
    L, A, E, F = p["L"], p["A"], p["E"], p["F"]
    return {
        "u_tip": (F * L / (E * A), "m", "F*L/(E*A)", 1e-12),
        "r_x": (-F, "N", "-F", 1e-6),
        "sxx_min": (F / A, "Pa", "F/A", 1e-4),
        "sxx_max": (F / A, "Pa", "F/A", 1e-4),
    }


def beam(p):
    L, E, I, F = p["L"], p["E"], p["I"], p["F"]
    return {
        "w_tip": (F * L**3 / (3 * E * I), "m", "F*L^3/(3*E*I)", 1e-12),
        "theta_tip": (F * L**2 / (2 * E * I), "rad", "F*L^2/(2*E*I)", 1e-12),
        "r_y": (-F, "N", "-F", 1e-6),
        "m_root": (abs(F * L), "N*m", "abs(F*L) (magnitude of clamp moment)",
                   1e-6),
    }


def thermal(p):
    L, k, t0, t1, n = p["L"], p["k"], p["T0"], p["T1"], p["N"]
    qx = -k * (t1 - t0) / L
    refs = {
        "t_0": (t0, "K", "T0", 1e-9),
        "t_l": (t1, "K", "T1", 1e-9),
        "qx_min": (qx, "W/m^2", "-k*(T1-T0)/L", 1e-6),
        "qx_max": (qx, "W/m^2", "-k*(T1-T0)/L", 1e-6),
        "q_mag": (abs(qx), "W/m^2", "k*|T1-T0|/L", 1e-6),
    }
    if n % 2 == 0:  # x = L/2 is a node only for even N
        refs["t_mid"] = ((t0 + t1) / 2, "K", "(T0+T1)/2", 1e-9)
    return refs


def _patch(p, strain):
    L, H, E, nu, F = p["L"], p["H"], p["E"], p["NU"], p["F"]
    s = F / H  # unit thickness
    refs = {
        "u_tip": (s * L * (1 - nu**2 if strain else 1) / E, "m",
                  "sxx*L*(1-NU^2)/E" if strain else "sxx*L/E", 1e-12),
        "v_top": (-nu * s * H * (1 + nu if strain else 1) / E, "m",
                  "-NU*(1+NU)*sxx*H/E" if strain else "-NU*sxx*H/E", 1e-12),
        "r_x": (-F, "N", "-F", 1e-6),
        "sxx_min": (s, "Pa", "F/(H*1)", PA),
        "sxx_max": (s, "Pa", "F/(H*1)", PA),
        "syy_amax": (0.0, "Pa", "0", PA),
        "sxy_amax": (0.0, "Pa", "0", PA),
    }
    if strain:
        refs["szz_min"] = refs["szz_max"] = (nu * s, "Pa", "NU*sxx", PA)
    return refs


def thermo_bar(p):
    L, E, al, dt = p["L"], p["E"], p["ALPH"], p["DT"]
    s = -E * al * dt
    return {
        "u_free": (al * dt * L, "m", "ALPH*DT*L", 1e-12),
        "s_free": (0.0, "Pa", "0", 1e-2),
        "sclp_min": (s, "Pa", "-E*ALPH*DT", 1e-2),
        "sclp_max": (s, "Pa", "-E*ALPH*DT", 1e-2),
    }


def bar_modal(p):
    c = math.sqrt(p["E"] / p["RHO"])
    return {f"f{n}": ((2 * n - 1) * c / (4 * p["L"]), "Hz",
                      f"{2 * n - 1}/(4L)*sqrt(E/RHO)", 1e-9)
            for n in (1, 2)}


def beam3d(p):
    L, E, I, F, T = p["L"], p["E"], p["INRZ"], p["F"], p["T"]
    G = E / (2 * (1 + p["NU"]))
    return {
        "w_tip": (F * L**3 / (3 * E * I), "m", "F*L^3/(3*E*INRZ)", 1e-12),
        "thy_tip": (-F * L**2 / (2 * E * I), "rad",
                    "-F*L^2/(2*E*INRZ)", 1e-12),
        "thx_tip": (T * L / (G * p["J"]), "rad",
                    "T*L/(G*J), G=E/(2(1+NU))", 1e-12),
        "r_z": (-F, "N", "-F", 1e-6),
        "my_root": (F * L, "N*m", "F*L", 1e-6),
        "mx_root": (-T, "N*m", "-T", 1e-6),
    }


def language(p):
    closed = {
        "acc": (21, "1+2+...+6"), "br_then": (1, "SI branch"),
        "br_else": (2, "SINON branch"), "proc": (25, "3^2+4^2"),
        "prog_sum": (12, "1.5+2.5+3.5+4.5"), "lect_prd": (210, "2*3*5*7"),
        "mots_dim": (3, "length of MOTS"), "tabl_sum": (42, "10+32"),
        "int_div": (3, "integer 7/2"), "power": (1024, "2^10"),
        "abs": (2.5, "|-2.5|"), "sin30": (0.5, "sin(30 deg)"),
        "cos60": (0.5, "cos(60 deg)"), "exp1": (math.e, "e^1"),
        "log10": (math.log(10), "ln(10)"),
    }
    return {k: (float(v), "1", f, 1e-12) for k, (v, f) in closed.items()}


def axis_cylinder(p):
    """Lame thick cylinder, internal pressure, plane strain (eps_z = 0)."""
    a, b, E, nu, q = p["a"], p["b"], p["E"], p["NU"], p["p"]
    c = q * a**2 / (b**2 - a**2)

    def u(r):
        return (1 + nu) * c * ((1 - 2 * nu) * r + b**2 / r) / E

    f = "(1+NU)*p*a^2/(E*(b^2-a^2))*((1-2NU)*r+b^2/r), r="
    return {
        "ur_a": (u(a), "m", f + "a", 1e-12),
        "ur_b": (u(b), "m", f + "b", 1e-12),
        "stt_a": (q * (a**2 + b**2) / (b**2 - a**2), "Pa",
                  "p*(a^2+b^2)/(b^2-a^2)", 1.0),
        "srr_a": (-q, "Pa", "-p", 1.0),
    }


def cube_traction(p):
    L, E, nu, s = p["L"], p["E"], p["NU"], p["sxx"]
    lateral = (-nu * s * L / E, "m", "-NU*sxx*L/E", 1e-12)
    return {
        "ux_l": (s * L / E, "m", "sxx*L/E", 1e-12),
        "uy_l": lateral,
        "uz_l": lateral,
        "sxx": (s, "Pa", "applied traction", 1e-4),
    }


def thermal_cube(p):
    L, k, t0, t1 = p["L"], p["k"], p["T0"], p["T1"]
    qx = -k * (t1 - t0) / L
    return {
        "t_mid": ((t0 + t1) / 2, "K", "(T0+T1)/2", 1e-9),
        "qx_min": (qx, "W/m^2", "-k*(T1-T0)/L", 1e-6),
        "qx_max": (qx, "W/m^2", "-k*(T1-T0)/L", 1e-6),
    }


def convection(p):
    L, k, t0, h, tinf = p["L"], p["k"], p["T0"], p["h"], p["T_inf"]
    tl = (k / L * t0 + h * tinf) / (k / L + h)
    return {
        "t_l": (tl, "K", "(k/L*T0+h*Tinf)/(k/L+h)", 1e-9),
        "qx": (h * (tl - tinf), "W/m^2", "h*(T(L)-Tinf)", 1e-6),
    }


# Roots of 1 + cos(x)*cosh(x) = 0.
CANTILEVER_ROOTS = (1.875104068711961, 4.694091132974175)


def beam_modal_cantilever(p):
    L, E, I, A, rho = p["L"], p["E"], p["I"], p["A"], p["RHO"]
    base = math.sqrt(E * I / (rho * A)) / (2 * math.pi * L**2)
    return {f"f{n}": (x**2 * base, "Hz",
                      f"(beta{n}L)^2/(2 pi L^2)*sqrt(E*I/(RHO*A))", 1e-9)
            for n, x in enumerate(CANTILEVER_ROOTS, 1)}


def plastic_bar(p):
    """Monotonic uniaxial von Mises with linear isotropic hardening."""
    L, E, sy, H, s = p["L"], p["E"], p["SIGY"], p["H"], p["sigma"]
    eps_p = max(s - sy, 0.0) / H
    eps = s / E + eps_p
    return {
        "u_tip": (eps * L, "m", "(sigma/E+eps_p)*L", 1e-12),
        "eps_p": (eps_p, "1", "(sigma-SIGY)/H", 1e-12),
        "eps_tot": (eps, "1", "sigma/E+eps_p", 1e-12),
    }


def fourier_slab(x, t, L, alpha, t_init):
    """Slab at t_init with both ends held at 0, summed over odd modes."""
    total = 0.0
    for n in range(1, 400, 2):
        total += (4 * t_init / (n * math.pi) * math.sin(n * math.pi * x / L)
                  * math.exp(-alpha * (n * math.pi / L) ** 2 * t))
    return total


def thermal_transient(p):
    L, k, rho, c, ti = p["L"], p["k"], p["rho"], p["c"], p["T_init"]
    return {f"t_{t:.0f}": (fourier_slab(L / 2, t, L, k / (rho * c), ti), "K",
                           f"Fourier sine series at x=L/2, t={t:.0f} s", 1e-9)
            for t in (p["t1"], p["t2"])}


def dynamics_step(p):
    """One bar with consistent mass under a step load: an undamped SDOF."""
    L, A, E, rho, F = p["L"], p["A"], p["E"], p["RHO"], p["F"]
    k, m = E * A / L, rho * A * L / 3
    return {
        "u_max": (2 * F / k, "m", "2*F/k, k=E*A/L", 1e-12),
        "daf": (2.0, "1", "u_max/(F/k)", 1e-12),
        # Half a period; the atol is one Newmark step (period/200).
        "t_peak": (math.pi * math.sqrt(m / k), "s",
                   "pi*sqrt(m/k), m=RHO*A*L/3", math.pi * math.sqrt(m / k)
                   / 100),
    }


def shell_strip(p):
    """Cylindrical-bending strip; equals Euler-Bernoulli only for NU = 0."""
    L, b, h, E, nu, F = p["L"], p["b"], p["h"], p["E"], p["NU"], p["F"]
    D = E * h**3 / (12 * (1 - nu**2))
    return {"w_tip": (F * L**3 / (3 * b * D), "m",
                      "F*L^3/(3*b*D), D=E*h^3/(12(1-NU^2))", 1e-12)}


def contact_bar(p):
    L, A, E, F, g = p["L"], p["A"], p["E"], p["F"], p["gap"]
    u = min(g, F * L / (E * A))
    spring = E * A * u / L
    return {
        "u_tip": (u, "m", "min(g, F*L/(E*A))", 1e-12),
        "r_clamp": (-spring, "N", "-E*A*u/L", 1e-6),
        "r_stop": (-(F - spring), "N", "-(F-E*A*u/L)", 1e-6),
    }


def phase_uniform(p):
    """Adiabatic body under a uniform source: the enthalpy rho*c*T + rho*L*f
    grows by q*t. Metric tN is the temperature after N seconds."""
    heat, latent = p["RHO"] * p["C"], p["RHO"] * p["QLAT"]

    def at(t):
        start = p["T_init"] - p["TPHA"]
        h = heat * start + (latent if start > 0 else 0.0) + p["Q"] * t
        return p["TPHA"] + (h if h <= 0 else max(h - latent, 0.0)) / heat

    times = {f"t{t}": t for t in (10, 20, 120, 230, 240)} | {"tend": 240}
    return {name: (at(t), "K", "enthalpy balance", 1e-9) for name, t in times.items()}


def phase_stefan(p):
    """One-phase Stefan problem, k=rho=c=L=1, solid at 0, wall at 1."""
    low, high = 0.1, 2.0
    for _ in range(200):
        lam = (low + high) / 2
        above = lam * math.exp(lam * lam) * math.erf(lam) > 1 / math.sqrt(math.pi)
        low, high = (low, lam) if above else (lam, high)
    value = 1 - math.erf(p["x"] / (2 * math.sqrt(p["t"]))) / math.erf(lam)
    return {"tq": (value, "1", "Neumann similarity solution", 1e-9)}


def _solve(matrix, right):
    """Gauss-Jordan elimination in the current decimal context."""
    n = len(right)
    rows = [list(r) + [b] for r, b in zip(matrix, right)]
    for i in range(n):
        pivot = max(range(i, n), key=lambda r: abs(rows[r][i]))
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for r in range(n):
            if r != i:
                rows[r] = [x - rows[r][i] * y for x, y in zip(rows[r], rows[i])]
    return [r[-1] for r in rows]


def newmark_steps(p):
    """Average acceleration scheme from rest, by its definition on the
    accelerations, in 80 digits: u1 = u0 + h v0 + h^2/4 (a0 + a1),
    v1 = v0 + h/2 (a0 + a1), M a1 + C v1 + K u1 = F(t1). LOAD is "step" for a
    constant force and "ramp" for F t, which starts without acceleration.
    Metrics: u<i>_<n> and v<i>_<n>, unknown i after n steps, and with REACTION
    r_<n> = -(F + K u) at the support of the first unknown, loaded as it is."""
    with localcontext() as context:
        context.prec = 80
        mass, damping, stiffness = ([[Decimal(x) for x in r] for r in p[k]] for k in "MCK")
        force, dt = [Decimal(x) for x in p["F"]], Decimal(p["DT"])
        size, ramp = len(force), p["LOAD"] == "ramp"

        def times(a, x):
            return [sum(c * y for c, y in zip(r, x)) for r in a]

        effective = [[mass[i][j] + dt / 2 * damping[i][j] + dt * dt / 4 * stiffness[i][j]
                      for j in range(size)] for i in range(size)]
        u, v = [Decimal(0)] * size, [Decimal(0)] * size
        a = [Decimal(0)] * size if ramp else _solve(mass, force)
        out = {}
        for n in range(1, max(p["STEPS"]) + 1):
            x = [q + dt * r + dt * dt / 4 * s for q, r, s in zip(u, v, a)]
            w = [r + dt / 2 * s for r, s in zip(v, a)]
            load = [f * n * dt if ramp else f for f in force]
            held = zip(load, times(damping, w), times(stiffness, x))
            a = _solve(effective, [f - c - k for f, c, k in held])
            u = [q + dt * dt / 4 * s for q, s in zip(x, a)]
            v = [r + dt / 2 * s for r, s in zip(w, a)]
            if n in p["STEPS"]:
                why = f"average acceleration scheme, step {n}"
                for i in range(size):
                    out[f"u{i + 1}_{n}"] = (float(u[i]), "m", why, 1e-8)
                    out[f"v{i + 1}_{n}"] = (float(v[i]), "m/s", why, 1e-8)
                support = -load[0] - stiffness[0][0] * u[0]
                out[f"r_{n}"] = (float(support), "N", why, 1e-6)
        return out


REFERENCES = {
    "newmark_steps": newmark_steps,
    "axis_cylinder": axis_cylinder, "cube_traction": cube_traction,
    "thermal_cube": thermal_cube, "convection": convection,
    "beam_modal_cantilever": beam_modal_cantilever,
    "plastic_bar": plastic_bar, "thermal_transient": thermal_transient,
    "dynamics_step": dynamics_step, "shell_strip": shell_strip,
    "contact_bar": contact_bar,
    "phase_uniform": phase_uniform, "phase_stefan": phase_stefan,
    "bar": bar, "beam": beam, "thermal": thermal,
    "plane_stress": lambda p: _patch(p, False),
    "plane_strain": lambda p: _patch(p, True),
    "thermo_bar": thermo_bar, "bar_modal": bar_modal, "beam3d": beam3d,
    "language": language,
}
