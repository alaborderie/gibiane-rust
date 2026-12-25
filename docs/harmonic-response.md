# Linear damped harmonic response (`IMPE`, `RESO`)

No Cast3M run has checked any of this. The oracle is `BLOCKED`
([oracle-status.md](oracle-status.md)).

## Syntax

```
KI = 'IMPE' K 'RAIDEUR' ;             K may hold BLOQ and RELA
MI = 'IMPE' M W 'MASSE' ;             W: angular frequency in rad/s, 1 by default
CI = 'IMPE' C W 'AMORTISSEMENT' ;     C from AMOR
U  = 'RESO' (KI 'ET' MI 'ET' CI) F ;  F on FX.. (cosine part) and IFX.. (sine part)
UR = 'EXCO' U 'UX' ;   UI = 'EXCO' U 'IUX' ;
R  = 'REAC' KI U ;                    FX.. and IFX..
```

`KRES` also solves the system. A frequency sweep is a `REPE` loop:

```
'OPTI' 'DIME' 2 'ELEM' 'SEG2' ;
P = 0. 0. ;
K = 'RIGI' 'UX' 800. P ;
M = 'MASS' 'UX' 2. P ;
C = 'AMOR' 0.005 K ;
F = 'FORC' 'FX' 10. P ;
KI = 'IMPE' K 'RAIDEUR' ;
'REPE' BCL 3 ;
  W = 10. '*' &BCL ;
  U = 'RESO' (KI 'ET' ('IMPE' M W 'MASSE') 'ET' ('IMPE' C W 'AMORTISSEMENT')) F ;
  'MESS' W ('EXTR' U 'UX' P) ('EXTR' U 'IUX' P) ;
'FIN' BCL ;
'FIN' ;
```

## Conventions

Load `F = Fr cos(wt) + Fi sin(wt)`, response `U = Ur cos(wt) + Ui sin(wt)`:

```
[ K - w2 M     w C    ] [Ur]   [Fr]
[  - w C     K - w2 M ] [Ui] = [Fi]
```

- Under a cosine load the amplitude is `sqrt(Ur2 + Ui2)` and the response is
  `amplitude * cos(wt - p)` with `p = ATG Ui Ur` in degrees. A positive `p` is
  a lag.
- Frequency `f` in Hz is `W = 2. * PI * f`.
- Values are amplitudes, in the units of the inputs. Nothing is converted.

## Sources

| Source | Used for | How it was read |
| --- | --- | --- |
| D. Combescure, *Éléments de dynamique des structures*, CEA, 2006, §3.6 and the operator list. [Official](https://www-cast3m.cea.fr/html/Combescure/DynamiqueCAST3MSeptembre2006.pdf), [public copy](https://mcours.net/cours/pdf/leilclic1/leilclic103.pdf) | the sign convention and the system above; `IMPE` then `RESO`; `IUX`, `IFX` names | the public copy; the official site answers HTTP 403 from Linux |
| [`IMPE` notice](https://www-cast3m.cea.fr/index.php?page=notices&notice=impe) | argument list, subtype keywords, `W` in rad/s with default 1, blockings only with `RAIDEUR` | web search excerpts only (HTTP 403) |

No CEA source code was read.

## What differs or is missing

- The subtype keyword is required. Whether Cast3M guesses it is unknown.
- Not supported: a second matrix (Fourier modes), `QUELCONQUE`, `FLAM`,
  temperatures and other unknowns than displacements and rotations.
- Not supported: `BLOQ` or `RELA` `MAXI`/`MINI` anywhere in a matrix that holds
  a harmonic part, before or after `IMPE`, and a `RELA` that mixes real and
  imaginary unknowns.
- Not implemented: harmonic response on a modal basis (`PJBA`, `VIBC`),
  `PASAPAS` in frequency mode, the `VIBR10`/`VIBR11` procedures, `DYNC`, `HBM`.
- `RESO` factorises symmetric matrices, so the engine negates the imaginary
  equations. The solution and the reactions keep the convention above.
- An undamped system at a natural frequency is reported as a singular matrix.
  It is one when some motion dissipates nothing and meets no force beyond the
  rounding of `K` and `w2 M`, `4 * 2.2e-16` of their terms. So `K = 1E15 + 1`,
  `w2 M = 1E15` without damping is refused. No coefficient is ever dropped: with
  any damping at that point, the same small difference gives its true response.
- `ET` takes the matrices in any order. The terms of a coefficient are summed
  exactly and rounded once, so `K = 1E16 + 1`, `w2 M = 1E16` leaves 1 in every
  order. Each product `w2 M` or `w C` is itself rounded before that sum. Only
  the product must fit in a real number, not `w2`: `M = 1E300`, `W = 1E-200` is
  fine. A product too large is refused with a `VALEUR` error. One below `2.2E-308`
  keeps fewer digits, and is zero below `2.5E-324`: a damping that small is lost,
  and rounding may then hide an undamped resonance.
  Partial sums may exceed the largest real number. If a total does, the matrix
  is refused with a `VALEUR` error.
- The systems are solved in units, powers of two, that bring the coefficients
  near 1. Stiffnesses and loads near `5E-324` give the same digits as larger
  ones. The unit of the loads follows the solution: when the solution or a step
  towards it overflows, the solve starts again with smaller numbers. Loads more
  than `2^400` apart are solved for separately and their solutions added. Parts
  of a structure that only share blocked displacements exchange no rounding, and
  `RESO` converges in each of them. A response beyond the largest real number is
  refused as a singular matrix. So is one whose multipliers `LX` are beyond it,
  even if the displacements are not: nearly
  parallel relations divide the forces by their small difference. `REAC` rounds
  the sum of the actions on an unknown once, and refuses a sum that overflows.
  All this also holds for `RESO` and `KRES` without `IMPE`.
- As for any matrix, a system whose scaled pivots fall below `1e-13` is reported
  as singular. A coupled structure damped that little is refused.
- `KRES` also factorises a harmonic matrix, only to detect such a resonance. It
  then costs at least the memory of `RESO`, and refuses what `RESO` refuses.
- `KRES` solves a harmonic matrix by GMRES restarted every 200 vectors, and may
  not converge: it then stops with an error and gives no solution. Observed on
  bars where `RESO` answers: 10 elements with stiffnesses in a ratio of `1E12`,
  and 300 elements damped by `AMOR 1.E-3 K` above their first resonances. Its
  tolerance bears on the scaled residual, so near a resonance the error of the
  solution may be larger. A component below `1E-12` of the others is not resolved:
  with `K - w2 M = 1` and `w C = 1E-310`, `KRES` may print `UI = -1E-310` where
  `RESO` gives `1E-310`. Prefer `RESO`.
- The direct solver works on twice the unknowns and was only run on small
  systems.

## Cases

`corpus/harmonic/` holds six cases with closed forms and two refusals:

```sh
cargo build --release -j 2
python3 corpus/harmonic/run.py          # oracle first, then gibiane
python3 corpus/harmonic/generate.py     # regenerate inputs and manifests
```

`run.py` exits 2 while the oracle is missing. A refusal passes only on the error
it declares: the diagnostic of the manifest for gibiane, an error line that names
the operator for Cast3M. It must be the only error of both streams. Any other
error, a crash, a timeout or a success fails. The two streams are kept and judged
apart: a line such as `ERREUR 1.0E+00` is a printed value on stdout and an error
on stderr.
How Cast3M words these errors is unconfirmed. `python3 -m unittest discover
corpus/harmonic` checks these verdicts on simulated runs, which say nothing about
compatibility. `negative.json` also runs under
`harness/compare.py`. `manifest.json` does not: the harness has no closed form
for these kinds.
