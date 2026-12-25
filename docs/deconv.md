# DECONV: seismic load and absorbing boundary of a soil mesh

`DECONV` turns an accelerogram known at one point of the free field into the load
and the dashpots that make a soil mesh move like that free field.

**Nothing here shows parity with Cast3M.** The official launcher answers `BLOCKED`
(exit 77) on every input: the 2026 binary is a macOS arm64 one and does not run on
this Linux x86_64 machine. The interface follows the notice. The equations and
every choice the notice leaves open are this engine's own.

## Sources and clean-room record

| File of the 2026 distribution | SHA-256 | Use |
| --- | --- | --- |
| `notice/deconv.notice` | `f86ed4db605dba0fe6252a57d9f67f6c5c588179893fa864ce0dc90e89940a7b` | read, as the specification |
| `notice/spo.notice` | `e6de7cdcc61259bc303c1f30c042305930aff67d54f1c52ac0949d5b400a7930` | read after a review, as the specification of `SPO` |
| `dgibi/test_deconv1.dgibi` | `12e617c82ec2cbb30a8160a8fe0bc2bd8492277e941d96fc2547ce4f563ee76c` | run, not opened |
| `dgibi/test_deconv2.dgibi` | `6ac0e61e79fea397713b38b1291a6c1bc59d1d9f422df798f58f05340ff8e2ed` | run, not opened |

- No procedure or other source of the CEA was read, and no other notice than these two. None of
  these files is in the repository.
- The engine echoes what it executes, so running the decks showed parts of them: the
  lines before each stop, then the last 45 lines of each. `DECONV` was complete
  before the echo of a call to it was seen, and was not changed afterwards.
- `TRAN` with `LIGNE` and the meaning of `OPTI MODE FOUR n` are not described in the
  `DECONV` notice. They are read from their use in the decks and from general knowledge
  of the language. So was `SPO` at first; it now follows its own notice.

## Interface

```
TABRESU = DECONV COUCHE FOND_SOL MOD_SOL (SOL) DIR GAMMA0 F1 F2 (FC) (TYP_F) (P_GAMMA) ;
```

| Operand | |
| --- | --- |
| `COUCHE . i` | `FRONTIERE` (vertical line), `MASSE_VOLUMIQUE`, `POISSON`, `YOUNG`, `AMORTISSEMENT`; any order of the layers |
| `FOND_SOL`, `MOD_SOL`, `SOL` | horizontal base, model, optional mesh used only to check the boundary |
| `DIR` | `HORI` (SV waves) or `VERT` (P waves) |
| `GAMMA0` | accelerogram, constant time step |
| `F1 F2` | frequencies (Hz) where the reduced damping is met |
| `FC` | cutoff, 50 Hz by default |
| `TYP_F` | `WHITE` by default, or `LYSMER` |
| `P_GAMMA . i` | points of the vertical boundary whose acceleration is wanted |
| `P_GAMMA . ENTREE` | `NATURE` `INSIDE` with a `CONTROLE` point, or `OUTCROP`; the free surface without it |

| Result | |
| --- | --- |
| `CHAR` | `CHARGEMENT` of name `MECA` |
| `AMOR` | damping matrix of the boundary |
| `DEFO` | largest strain in time against depth, at the middle of each edge |
| `ACCE . i` | accelerograms asked |
| `PAS`, `FCDYN` | time step of the signal, and `1 / (4 PAS)` |

Modes: plane strain; `FOUR 1` with `HORI`; `FOUR 0` or `AXIS` with `VERT`. One call
treats one half of the boundary, as the notice says. The side is found from the
position of `FOND_SOL`. A user `DEBPROC DECONV` replaces the built-in one.

## Equations

Depth `d` points down, `S = M du/dd`, `M = G` (SV) or `lambda + 2 mu` (P). With
`C = a M + b K`, `a = 4 pi z F1 F2 / (F1 + F2)`, `b = z / (pi (F1 + F2))`, in `exp(i w t)`:

```
k = w sqrt( rho (1 - i a/w) / (M (1 + i b w)) )      Z = M (1 + i b w) k / w
v(d+y) = v cos(ky) + i S sin(ky) / Z
S(d+y) = i Z v sin(ky) + S cos(ky)                   S(0) = 0
```

- One undamped layer: `surface / base = 1 / cos(w H / c)`.
- `INSIDE` divides by `v` at the control point, `OUTCROP` by `v + S / Z` at the base
  (twice the upward wave).
- The deepest layer goes on to infinity under the mesh.
- Boundary traction: `t = t0 + C (v0 - v)`. `C v` is `AMOR`, `t0 + C v0` is `CHAR`. On
  the base `t0 = S`; on the side it is the shear `-S`, or `-S nu / (1 - nu)` along X for
  P waves. A mesh that follows the free field meets no dashpot, whatever `TYP_F`.
- Dashpots per unit area: `LYSMER` `rho cp` (normal) and `rho cs` (tangential).
  `WHITE` multiplies them by `8 (5 + 2s - 2s^2) / (15 pi)` and `8 (3 + 2s) / (15 pi)`,
  `s = cs / cp`: the least squares fit of plane P and S waves over all incidences,
  weighted by `cos^2`. A unit test integrates it.

The damping of the ground is not in `AMOR`. Add it with the same coefficients:
`(AMOR a M b K) ET (TABRESU . AMOR)`.

### Numerical choices

- Own radix-2 FFT, no dependency. Frequencies above `FC` are cut sharply; `FC` itself is
  kept, also when it is the last frequency of the samples, `1 / (2 PAS)`, which counts
  once where the others count with their conjugate.
- The signal is extended by at least its own length, with a smooth pulse that brings
  the velocity back to zero; the ground is at rest at the first time. For a control
  point in depth the length doubles until the free vibrations have died out.
- Refused: a rest at the start (under 0.1 % of the peak) shorter than the travel time
  from the control point to the base. Under 100 points at rest, a warning.
- Refused: a gain above `1e8` between the control point and the surface or base, where
  no digit would be left; an undamped column controlled at depth, which resonates.
- Refused: an empty `FRONTIERE` or `FOND_SOL` (`MAILLAGE`); an impedance, a dashpot, a
  history or a force that is not a finite number (`VALEUR`).

## Other additions

| Addition | |
| --- | --- |
| `OPTI MODE FOUR n` | unknowns `UR UZ UT`, amplitudes in `cos(n t)`, `cos(n t)`, `sin(n t)`; integrals over the turn (`2 pi r`, or `pi r` for `n > 0`). A translation is `UR = -UT`. Isotropic elastic solids only: `RIGI MASS AMOR SIGM EPSI ELAS BSIG PRES`, `DYNE`, linear `PASAPAS`. `EPTH` and `THET` refuse a non-zero reference temperature (`TALP`, `TREF`) for `n > 0`, since a uniform temperature belongs to harmonic 0 |
| `P 'LIGNE' TRAN (n) V` | line drawn by a point |
| `SPO EV 'AMOR' l ('FREQ' l) ('TEMP' l) ('COUL' c) MOT` | response spectrum, below |

### SPO

`D` is the largest displacement relative to the base, `w = 2 pi f`.

| `MOT`, required | |
| --- | --- |
| `DEPL` | `D` |
| `VITE` | pseudo-velocity `w D` |
| `ACCE` | pseudo-acceleration `w^2 D` |
| `ACCA` | absolute acceleration; differs from `ACCE` by the force of the dashpot |

- The signal is linear between its samples and each step is solved in closed form
  (Nigam and Jennings), with series under one radian of `w dt` where the closed form
  cancels. The cost of a step does not depend on the frequency.
- The peak is that of the continuous response, not of its samples. In a step of many
  periods it lies in the first or the last one. After the last sample the base stops
  accelerating, and half a damped period more is searched: it holds the largest free
  vibration.
- `TEMP` replaces all that by the response at the given times only. The notice
  describes the times where the displacements are computed; that the result stays a
  spectrum is this engine's reading of it.
- Default frequencies, with `T` the duration, `DT` the mean step and `z` the damping,
  so one list for each damping: from `1/T` to `1/(2 DT)`, `1/T` apart up to `1/(z T)`,
  then `dF / F = z`. The notice prints `1/T` as the start of both ranges; the second is
  taken from the end of the first, where both steps are equal.
- Refused: times that do not increase strictly, or fewer than two; a value that is not
  finite; a frequency that is not positive; a reduced damping outside `[0, 1[`. The
  notice gives no range for the damping.

## Analytical results

[48 original cases](../corpus/deconv/manifest.json), launcher first on each:
48 `BLOCKED`, engine 48/48. [Evidence](../corpus/deconv/evidence/results.json) holds the
SHA-256 of the binary and inputs, and every output.

```sh
cargo build --release --locked
python3 corpus/deconv/generate.py
corpus/deconv/run.py target/release/gibiane
cargo test -p gibiane-interp --test deconv
cargo test -p gibiane-fem --lib -- column absorbing oscillator
```

| Case | Reference | Tolerance |
| --- | --- | --- |
| Uniform column, pulse | `[g(t-d/c) + g(t+d/c)] / 2`; surface recovered; strain; resultants of the load | 1e-9 m/s2; 1e-7 to 1e-6 relative |
| Uniform column, tone | `1 / cos(w H / c)` | 1e-6 |
| Rayleigh damping, tone | complex `cos(k H)`; attenuation `exp(Im(k) H)` and its square | 1e-6; 1e-5 on the energy |
| Two layers, pulse and tone | d'Alembert series; `cos p cos q - Z1/Z2 sin p sin q`; outcrop | 1e-9; 1e-6; 1e-5 |
| `INSIDE` control | surface signal recovered from the motion at 22 m | 1e-3 of the peak |
| Dashpots | boundary moved as one block, plane and `FOUR 1`, both types | 1e-6 |
| Mesh + `AMOR` + `CHAR`, then `DYNE` or `PASAPAS` | surface accelerogram recovered at the axis and the edge, then rest | 2 % of the peak; largest error 0.12 % |
| Samples `1, -1` with `FC = 1 / (2 PAS)` | surface recovered; `[g(i-10) + g(i+10)] / 2` at the base | 1e-9 m/s2 |
| `SPO`: four outputs, `TEMP`, free vibration, 1e-7 and 1e12 Hz, default list | closed forms of a step, a triangle and a ramp | 1e-14 to 1e-7 |
| 24 refusals | category and operator | exact |

Two inputs were corrected after the first run and one format was changed. The
manifest says which. No reference or tolerance moved. Eleven cases were added after a
review found six defects, each now covered by one of them.

## The two decks of Cast3M

Unmodified, in a temporary directory without network, with
`corpus/deconv/blackbox.py`. [Evidence](../corpus/deconv/evidence/blackbox.json).

| Stage | `test_deconv1` | `test_deconv2` |
| --- | --- | --- |
| 2, parse | exit 0 | exit 0 |
| 3, execution | exit 0, `FIN` reached | exit 0, `FIN` reached |
| 4, own check, `ERRE` above 5 % | not raised: 2.4607 for 2.3789, 3.32 % | not raised: 11.214 for 11.654, 3.93 % |
| 5, Cast3M | `BLOCKED`, exit 77 | `BLOCKED`, exit 77 |

Each check compares one number, the peak of an accelerogram, with a curve stored in
the deck and labelled EERA. The first deck goes from the surface down, the second
from an `INSIDE` control up. Both use one layer, `HORI`, `LYSMER` and `FOUR 1`. They do
not check `CHAR`, `AMOR`, `DEFO`, the phase or the spectra. The cause of the 3 to 4 %
gap was not studied, and the values Cast3M itself gives are unknown.

## Limits

- `CHAR` and `AMOR` are verified against closed forms only.
- `DYNAMIC`, the first solver the notice names, does not exist here; use `DYNE` or
  `PASAPAS`. The meaning of `FCDYN` is therefore a guess: `1 / (4 PAS)`.
- The impedance under the base is that of the deepest layer. The notice has no other
  input for it, and does not say what it is.
- Damping is Rayleigh, as the notice says. There is no hysteretic damping, no iteration
  on strain-dependent moduli, no oblique boundary, no inclined wave, no `DECONV3D`.
- The boundary must be made of edges of `MOD_SOL`.
- `CHAR` holds up to two histories per node of the side.
- Harmonics exclude plasticity, heat, shells, follower loads, `GRAD`, `KSIG` and
  large displacements.
