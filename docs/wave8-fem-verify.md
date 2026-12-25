# Wave 8: analytical checks of six FEM items

Corpus: [`corpus/wave8-fem-verify/`](../corpus/wave8-fem-verify/), 54 cases.
`make_cases.py` holds every closed form and writes the inputs and
`manifest.json`. `run.py BINARY --write` runs the Cast3M launcher first, then the
engine, and records [`evidence/results.json`](../corpus/wave8-fem-verify/evidence/results.json).

The Cast3M oracle is `BLOCKED` (exit 77) on every case. Everything below is an
analytical check. No Cast3M parity is claimed.

## Defects fixed

| Defect | Effect before | Now |
|---|---|---|
| `PRES COQU` on `COQ2` gave nodal forces only, without the end moments of the cubic deflection | A free-ended cylinder of 10 elements under pressure moved 30 % too much at its end | Consistent load of the cubic deflection: `p R^2/(E h)` to round-off |
| `PASAPAS` without `DYNAMIQUE` ignored `AMORTISSEMENT` | A Kelvin-Voigt creep run returned the elastic state, with no message | Refused, `AMORTISSEMENT en quasi statique` |
| `COND` took a null or negative conductivity | `K 0.`, `K -1.`, `K2 -2.` built a matrix | Refused for every `K`, `K1`, `K2`, `K3` value |

`PRES COQU` on `COQ2` now also fills the moments `MZ` (plane) or `MT` (axisymmetric).

## Verified domains

`D = E h^3 / (12 (1 - nu^2))`.

### `COQ2`

Thin shell of revolution (`AXIS`) and strip (`PLAN DEFO` with `D`, `PLAN CONT`
with `E h^3/12`, per unit width). Isotropic elastic.

- End moment: `w = M L^2/(2D)`, `theta = M L/D`.
- Cylinder under pressure: `u_r = p R^2/(E h)`, `u_z = -nu p R L/(E h)`.
- Circular plate: `q R^4/(64 D)` clamped, times `(5+nu)/(1+nu)` supported.
  In `AXIS` the rotation unknown is `RT`; blocking `RZ` there clamps nothing.
- `L/h = 1e4`: no locking.
- **Thin only.** At `L/h = 5` the tip deflection is still `P L^3/(3EI)`. The
  element has no transverse shear, so it is too stiff for a thick shell. The
  inventory's "thick shell" wording does not describe this implementation.

### `DKT` and `COQ4`

Flat facets, isotropic elastic.

- Distorted five-quadrangle patch (ten triangles): exact constant membrane
  forces, and exact constant curvature with its moments.
- End moment on a strip in cylindrical bending: `M L^2/(2D)`.
- Square plate under pressure, 24 x 24: `0.00406235 q a^4/D` supported and
  `0.00126532 q a^4/D` clamped, within 0.4 % and 0.6 %. `h/a = 1e-4` does not lock.
- Cantilever `L/h = 5`: `COQ4` gives `P L^3/(3EI) + P L/(k G A)`, `k = 5/6`.
  `DKT` gives the first term only: it is a Kirchhoff element.
- Cylinder under pressure: `p R^2/(E h)`.

Limits:

- `N11`, `N22`, `N12` and the moments are in the frame of each element (first
  side of a triangle). Compare invariants, not components, on triangles.
- A `COQ4` "simple support" that blocks only the deflection is the soft one of
  Mindlin theory, and deflects more than the Kirchhoff series by `O(h/a)`. Also
  block the rotation that keeps `w` null along the edge for the hard one.
- `DKT` under pressure loads translations only. At the free end of a cylinder
  the corner displacement converges at first order only (22 % off for one row of
  32 elements, 3.5 % at 64 x 16). Inside, it converges at second order.
- Curved shells are approximated by facets. No doubly curved benchmark is checked.

### `KSIG`

- Columns: `pi^2 E I/L^2` and `pi^2 E I/(4 L^2)` with `COQ2`, `DKT` and `COQ4`.
- Simply supported square plate, uniaxial: `4 pi^2 D/a^2` with `DKT` and `COQ4`.
- Cylinder, axisymmetric mode, `COQ2`:
  `min_m D (m pi/L)^2 + E h/(R^2 (m pi/L)^2)`.

`KSIG` of a shell keeps the membrane forces only, on the translations. Moments
and transverse shears are ignored. Non-axisymmetric cylinder buckling is not checked.

### Viscoelasticity

Only **Kelvin-Voigt** exists: `AMOR MO MAT` with the modulus `VISQ`, on bars and
continua, used by `PASAPAS` with `DYNAMIQUE = VRAI`. A negligible `RHO` gives the
quasi-static limit.

- Creep: `(s/E)(1 - exp(-E t/eta))`, second order in the time step.
- Recovery: `u0 exp(-t/tau)`.
- Constant strain rate, started at that rate: reaction `(E r t + eta r) A`.
- 3D: the viscous stress follows Hooke's law with the same `nu`.

Limits:

- **Maxwell and standard linear solid are not implemented.** `MODE` refuses them.
- `CONTRAINTES` holds the elastic stress only. The viscous part shows in `REACTIONS`.
- With a negligible mass the default average acceleration leaves an oscillation
  of the velocity and the inertia that does not decay. Displacements stay
  accurate. Reactions and `VITESSES` after a load jump do not.
- A step strain has no relaxation in Kelvin-Voigt: `s = E eps` at once.
- `AMOR` accepts a negative `VISQ`, as `RIGI` accepts a negative `YOUN`: an
  existing cancellation test builds matrices that way.
- Shells and beams refuse `AMOR MO MAT`.

### Orthotropic conduction

- 2D and 3D distorted patch: a linear temperature is exact, and the boundary
  reactions give `K grad T`, `K = sum K_i v_i v_i^T`, for aligned and turned axes.
- 3D transient: `exp(-pi^2 sum(K_i/a_i^2) t/(rho c))` with second-order
  convergence. Turning the box with its axes changes nothing.

Limits: constant conductivities only (a curve of `T` is refused), and no
axisymmetric orthotropic case.

## Not covered

Orthotropic, plastic or large-displacement shells are refused by the engine.
`COQ2` body forces still use nodal forces without moments, like the pressure load
did; no case here measures them.
