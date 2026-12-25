# LIQUIDE, RACCORD and POREUX

Linear acoustics coupled with a structure, and consolidation of saturated porous
solids. The formulations below are textbook ones (displacement, pressure and
potential for the fluid; Biot's equations for the soil), written from the
equations alone. No Cast3M source, nor that of another engine, was read.

No Cast3M installation was available: `scripts/run_cast3m_oracle.sh` answers 77,
`BLOCKED`, on every case. Nothing here shows parity with Cast3M. Names such as
`LSE2`, `RAC2` or `COB` are recalled from public documentation and were not
checked against a run.

## Fluid

```
MF = MODE GEO 'LIQUIDE' ;                          volume, or line for a pipe
MR = MODE FACE 'MECANIQUE' 'LIQUIDE' 'RACCORD' ;   interface; MECANIQUE is optional
MT = MF ET MR ET MS ;                              MS: the structure
CT = (MATE (MF ET MR) RHO r CSON c) ET (MATE MS YOUN ... ) ;
K = RIGI MT CT ;  M = MASS MT CT ;
```

| Item | Accepted |
| --- | --- |
| Fluid elements | `LSE2 LTR3 LQU4 LTE4 LPY5 LPR6 LCU8`, or the ordinary names, quadratic ones included |
| Interface elements | `RAC2 LIA3 LIA4`, or the ordinary names; `POI1` for the end of a pipe |
| `RHO`, `CSON` | positive, required |
| `RORF`, `CREF` | positive, optional, uniform: the unit of `PI` only |
| `SECT`, `EPAI` | section of a pipe, thickness in plane stress |
| Unknowns | `UX UY UZ`, `P` (dual `FP`), `PI` (dual `FPI`); `IP`, `IPI` in a harmonic calculation |

### Equations

The fluid moves around rest by `u_f = grad(psi) / rho`. The harmonic equations are

```
div u_f = -p / (rho c^2)     grad p = w^2 rho u_f     u_f.n = u.n on the interface
```

They give one symmetric system `(K - w^2 M) x = f` on `(u, p, PI)`:

```
    [ Ks   -C    0  ]       [ Ms  0  0  ]    Kf = int( grad N' grad N / rho )
K = [ -Ct  -Mf   Kf ]   M = [ 0   0  0  ]    Mf = int( N' N / (rho c^2) )
    [ 0     Kf   0  ]       [ 0   0  Kf ]    C  = int( Nu' n Np )
```

`n` leaves the fluid. `PI` is `psi / s`, with `s = RORF CREF^2` (1 by default):
`Kf` is multiplied by `s` in `K` and by `s^2` in `M`. Displacements and pressures
do not depend on `s`. Without `psi`, the lines are the usual
`Ks u - C p = w^2 Ms u` and `Kf p = w^2 (Mf p + Ct u)`. At `w = 0` the pressure is
uniform in each volume. The same matrices serve `RESO`, `VIBR` and `IMPE`.

### Conditions

- **Write `'PI'` with quotes.** Without them `PI` is the number 3.14159.
- Fix the level of `PI` at one point of each volume of fluid: `BLOQ 'PI' A`.
  Without it the system is singular and is refused.
- `BLOQ 'P' X` imposes a pressure: zero at a free surface, any value with `DEPI`.
- Where one pressure is imposed at several points, block `PI` at the same points:
  `BLOQ 'PI' SURF` and `BLOQ 'P' SURF`. Otherwise the fluid may flow from one of
  them to another with nothing to bring it back: statics is singular, and `VIBR`
  meets modes at 0 Hz, which count in `NUMERO_MODE`.
- `PI` blocked at several points without `P`, or with unequal pressures, is refused.
- A wall without interface is rigid.
- The interface shares its nodes with the fluid and the structure. Its normal
  leaves the fluid: in 2D the fluid is on the left of the direction of travel.
  The other orientation is refused; use `INVE`.
- Each element of the interface is a whole face of one element of the fluid, and of
  the structure if the model holds one: same type, same nodes. Two `TRI3` on the face
  of a `CUB8`, or a `SEG2` on the side of a `QUA8`, are refused: they would
  interpolate the pressure otherwise than the fluid (4,000 N instead of 6,000 N for a
  pressure of 24 kPa at one corner of a unit square). `TRI3` are right on `TET4` and
  on the triangles of `PRI6` and `PYR5`. A shell or a beam is itself the face. The end
  of a pipe may push any node of the structure.
- `RIGI` of an interface needs the fluid it borders in the same model.
- `FP` in a second member of these matrices is minus an injected volume.

A closed cavity also has a uniform pressure at 0 Hz. The formulation leaves it out.

## Porous solid

```
MO = MODE GEO 'POREUX' ('ELASTIQUE' ('ISOTROPE')) ;
MA = MATE MO YOUN e NU n COB a MOB m PERM k VISQ mu ;
```

Lines, plane strain, axisymmetry and solids, on every element of the engine for
these. `MECANIQUE` may come before `POREUX`.

| Parameter | Meaning |
| --- | --- |
| `YOUN`, `NU` | drained skeleton |
| `COB` | Biot coefficient `a`, in `[0, 1]` |
| `MOB` | Biot modulus `M`, positive |
| `PERM` | intrinsic permeability `k`, not negative; needed by `COND` and `PASAPAS` |
| `VISQ` | viscosity `mu`, positive; 1 by default, `PERM` being then `k / mu` |

### Equations

```
div s + f = 0      s = D e - a p I      a div(u') + p' / M - div(k/mu grad p) = 0

K u - Q p = f      Qt u' + S p' + H p = q
Q = int( B' a m Np )    S = int( Np' Np / M )    H = int( k/mu grad Np' grad Np )
```

The pressure lives at the corners. Quadratic elements are thus Taylor-Hood ones.
Linear elements have both fields of equal order, and get a storage `a^2 / 2G` on
what the mean of the pressure over the element does not see (the pressure
projection of Bochev and Dohrmann). In 1D it is `a^2 / Mo`. It vanishes with the
size of the elements and for a uniform pressure.

- `RIGI` gives `[K, -Q; -Qt, -S]`: `RESO` finds the undrained answer. With `P`
  blocked everywhere it finds the drained one.
- `COND` gives `H`: `RESO` finds a steady flow. `FP` is a rate that enters.
- `SIGM` gives total stresses.

### PASAPAS

```
T . 'MODELE' = MO ;  T . 'CARACTERISTIQUES' = MA ;
T . 'BLOCAGES_MECANIQUES' = (BLOQ UX B) ET (BLOQ P A) ;
T . 'CHARGEMENT' = CHAR 'MECA' F EV ;          and 'DIMP', and 'FLUX' for rates FP
T . 'RELAXATION_THETA' = 1. ;                  from 0.5 to 1, 1 by default
```

Each step solves the balance of forces at its end and the fluid balance

```
-Qt u1 - (S + theta dt H) p1 = -Qt u0 - S p0 + (1 - theta) dt H p0 - dt q
```

`DEPLACEMENTS` holds `U` and `P`, `CONTRAINTES` the total stresses. `FP` in
`REACTIONS` is the mean rate that enters through the conditions over the step.

Rank 0 is the undrained answer to the first loads, before the conditions on `P`
act. Give `T . 'DEPLACEMENTS' . 0` to start from another state. A loaded drained
face makes the pressure jump at the first instant: the scheme is then of first
order even with `RELAXATION_THETA` 0.5.

### Shortest time step

A drained face makes the pressure jump. When the step is too short for the mesh, the
pressure next to that face passes above its initial value instead of falling. This is
a known property of consistent finite elements (Vermeer and Verruijt, 1981), not an
instability: with `RELAXATION_THETA` 1 it decays over the following steps. **No
message is given.** Keep, with `h` the size of the elements across the drained face,

```
dt >= h^2 / (6 theta cv)          cv = (k/mu) / (1/M + a^2/Mo)
```

In 1D the storage matrix couples neighbours by `S h / 6` and the flow by
`- theta dt (k/mu) / h`, with `S = 1/M + a^2/Mo`. The bound is where their sum
vanishes. Below it the first implicit step gives `p_j / p0 = 1 - q^j` at the node `j`
from the drained face, far from the other end, with `q` in `(-1, 0)`:

```
s q^2 + d q + s = 0     s = 1/6 - r     d = 2/3 + 2 r     r = theta cv dt / h^2
```

As `dt` goes to 0, `q` goes to `sqrt(3) - 2`: the overshoot is then at most
`2 - sqrt(3)` = 26.8 %. **This figure holds only for a uniform 1D mesh with many
elements behind the drained face** (semi-infinite approximation). Other meshes can
exceed it: with `dt` = 1e-5 s on the column below, one `SEG2` element of 2 m gives
50 % (128,571 Pa for 85,714 Pa), and one element of 1 m at the drained face followed
by nine of 1/9 m gives 45.6 % (124,809 Pa). Refining a uniform mesh reduces the zone
the overshoot covers, and the bound as `h^2`.

Column of the Terzaghi cases (`cv` = 0.0114286 m2/s), 10 elements, `h` = 0.2 m, one
implicit step. The bound is 0.5833 s. `SEG2` and `SEG3` give the same values.

| `dt` (s) | `dt / bound` | highest pressure / `p0` |
| --- | --- | --- |
| 1e-5 | 1.7e-5 | 1.2679 (108,681 Pa for 85,714 Pa) |
| 0.0583 | 0.1 | 1.2252 |
| 0.35 | 0.6 | 1.0774 |
| 0.525 | 0.9 | 1.0172 |
| 0.5833 | 1 | 1.0000 |

From the bound on, with `RELAXATION_THETA` 1, the pressure is monotonic in depth and
in time. With `theta` below 1 the bound was checked on the first step only.

The bound is a rule for 1D. On one plane strain column, cut in squares of side `h`,
the first implicit step no longer overshoots from 0.82 times the bound with `QUA4`
and from the bound with `QUA8`. **Triangles need more**: at the bound `TRI3` still
overshoots by 7 % and `TRI6` by 8 %, at twice the bound by 0.03 % and 0.4 %, at six
times by nothing. As `dt` goes to 0 they overshoot by 46 % there. Other meshes were not
measured.

To follow shorter times, refine near the drained face until `h^2 < 6 theta cv dt`, or
do not use the pressures of the steps before the bound.

## Checks

`corpus/wave7-couplings/` holds the programs, `manifest.json` (references,
tolerances and hashes of the inputs), `run.py` and `evidence/results.json`. The
references are computed by `make_manifest.py` from formulas, never from a run.
Two things were settled after a first run: the tolerance of the two midpoint
Terzaghi cases went from 1e-3 to 3e-3, for the reason above, and a third Euler
case at 1e-3 was added.

| Case | Reference |
| --- | --- |
| Column, closed or open at each end | `n c / 2L`, `(2n-1) c / 4L` |
| Columns, cavity and tank of linear elements | exact discrete spectrum `w = (c/h) sqrt(6 (1 - cos kh) / (2 + cos kh))` |
| Sprung piston, far end open | `k - w^2 m = rho c A w tan(w L / c)` |
| Sprung piston, far end closed | `k - w^2 m = - rho c A w cot(w L / c)` |
| Nearly incompressible fluid | `w = sqrt(k / (m + rho A L))` |
| Piston at rest and forced | stiffness `k + rho c^2 A / L`; closed form of the response |
| Elastic bar on a cavity | `rs cs w cot(w Ls / cs) = - rho c w cot(w L / c)` |
| Pressure on a bar and on a wall | `u = p0 L / E` or `p0 L / Mo`, `F = p0 A` |
| Uneven pressure on a lid at rest | `p A / 4` on a square, `p A / 6` on two triangles |
| Undrained oedometer | `p0 = a M s0 / (Mo + a^2 M)`, `e = s0 / (Mo + a^2 M)` |
| Drained limit | `u = s0 H / Mo`, `p = 0` |
| First step, too short and at the bound | exact solution of the discrete equations, above |
| Terzaghi at `Tv` = 0.05, 0.2, 0.5, 1 | series, `cv = (k/mu) / (1/M + a^2/Mo)` |

The closed cavity carries a minus sign: at low frequency its fluid is a spring
`rho c^2 A / L` that adds to `k`. The form `k - w^2 m = + rho c A w cot(w L / c)`
is wrong. The Skempton ratio is likewise `a M / (Mo + a^2 M)` with the oedometric
modulus `Mo`.

`crates/gibiane-interp/tests/couplings.rs` adds the other elements, axisymmetry,
other units, archives and the refusals.

## Limits

- Small motions of a fluid at rest: no flow, gravity, sloshing, viscosity or
  radiation condition at infinity. No matching of unlike meshes.
- `VIBR` checks that each fluid mode satisfies its equations to 1e-6, or refuses it.
- `KRES` refuses a fluid; use `RESO`. `SIGM`, `AMOR` and `PASAPAS` refuse it too.
- One section at each interface element.
- Porous: no warning for a step shorter than `h^2 / (6 theta cv)`; see above.
- Porous: isotropic linear skeleton, small strains, saturated, no gravity term, no
  dynamics, no plasticity, no heat. Not in plane stress. `BLOQ MAXI` and `MINI`,
  and relations between `P` and a displacement, are refused.
- `VMIS`, `PRIN`, `GRAD`, `BSIG`, `KSIG` and `KTAN` do not take these models.
