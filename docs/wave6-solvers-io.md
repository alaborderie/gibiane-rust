# DIAG, POD, OPTI file options, CONFIGUR

None of the syntax or behaviour below has been compared with Cast3M: no verified
oracle is installed. Every signature marked "engine choice" is this engine's own
convention. Do not read any of it as Cast3M compatibility.

## DIAG

```
F = DIAG K ;          diagonal terms of a RIGIDITE, a CHPOINT   (unchanged)
D = DIAG CHPO ;       diagonal matrix from a CHPOINT            (unchanged)
T = DIAG 'VALP' K ;   eigenvalues and eigenvectors              (engine choice)
```

`DIAG 'VALP'` assembles the elements of `K` into a dense symmetric matrix over
its unknowns, ordered by node then component, and solves `Q^T K Q = Λ`
(Householder reduction, then implicit QL, on the matrix scaled to unit size).

| `T . key` | Content |
| --- | --- |
| `SOUSTYPE` | `'DIAGONALISATION'` |
| `VALEURS_PROPRES` | LISTREEL, ascending |
| `VECTEURS_PROPRES` | table `1..n` of CHPOINT, Euclidean norm 1, largest component positive |
| `NB_NEGATIVES`, `NB_NULLES`, `NB_POSITIVES` | inertia |
| `TOLERANCE` | `10 n eps max|λ|`; a smaller magnitude counts as zero |

Limits:

- At most 2000 unknowns. It is a dense solver; use `VIBR` for a large modal problem.
- Matrices with conditions (`BLOQ`, `RELA`) are refused. Their multipliers would
  enter the spectrum.
- A non-symmetric matrix is refused (tolerance `1e-10` of the largest term).
- A damped `IMPE` system is refused. Its skew terms between real and imaginary
  unknowns are compared with each other only, so no stiffness hides them.
- Eigenvalues carry an absolute error of the order of `eps * max|λ|`. A very
  small eigenvalue of a strongly graded matrix has no relative accuracy, and the
  inertia of a nearly singular matrix depends on the tolerance.
- The vectors of a repeated eigenvalue are one orthonormal basis among many.

## POD

```
P = POD X ;
P = POD X 'NBMO' n ;        keep at most n modes
P = POD X 'ENER' e ;        fewest modes holding the share e of the energy, 0 < e <= 1
P = POD X K ;               inner product x^T K y (CHPOINT snapshots)
```

This form is an engine choice; those of the notice are in
[`notice-forms.md`](notice-forms.md). `X` is a TABLE indexed by integers, taken in
increasing order (from 0 or 1; gaps allowed; a `SOUSTYPE` entry is ignored). The
entries are all LISTREEL of one length, or all CHPOINT with the same components
on the same nodes.

With `X = [x_1 ... x_N]`, the decomposition is `x_j = sum_k a_k(j) φ_k`,
`(φ_k, φ_l) = δ_kl`, `σ_1 >= σ_2 >= ...`, `a_k(j) = (x_j, φ_k)`. It is computed
by one-sided Jacobi rotations of the snapshots themselves in the chosen inner
product, not from the Gram matrix, so a small singular value is not squared away.
With a metric `K = L L^T`, the rotations act on `L^T x` in the Euclidean product.
The modes stay `K`-orthonormal for nearly dependent snapshots; the round-off of
`(φ_k, φ_l)` still grows with the condition of `K`.

`'ENER' e` keeps the fewest modes that leave at most `1 - e` of the energy, the
tail being summed from the smallest share. `'ENER' 1` keeps every mode.

| `P . key` | Content |
| --- | --- |
| `SOUSTYPE` | `'POD'` |
| `NOMBRE_MODES`, `RANG` | modes returned, numerical rank |
| `VALEURS_SINGULIERES`, `VALEURS_PROPRES` | `σ_k` and `σ_k^2`, decreasing |
| `MODES` | table `1..r`, same type as the snapshots, largest component positive |
| `COEFFICIENTS` | table `1..r` of LISTREEL `a_k(1..N)` |
| `ENERGIE_TOTALE` | `sum_j (x_j, x_j)`, the squared Frobenius norm |
| `ENERGIE`, `ENERGIE_CUMULEE` | share of each mode and running sum |

Shares are computed on scaled snapshots and hold over the whole float range.
`'ENER'` selects on them, also when the singular values are subnormal.
`VALEURS_PROPRES` and `ENERGIE_TOTALE` are absent from the table when a square
is not a normal float (singular values beyond about `1e154` or below `1e-154`).
A snapshot set is refused when a singular value or a mode itself leaves the
range, or when a coefficient that a snapshot needs underflows to zero.

No mean is subtracted. Modes with `σ <= max(m,N) eps σ_1` are not returned, so
`NBMO` above the rank gives the rank. `NBMO` above `min(m,N)` is refused.

The metric must be symmetric positive definite on the unknowns of the snapshots
(a mass matrix, or a stiffness without rigid modes there). Its terms towards
other unknowns are ignored, as the snapshots are zero there. Conditions are
refused. At most 1000 snapshots, and 2000 unknowns with a metric.

## OPTI file options

| Instruction | Used by, when the operator takes no file name |
| --- | --- |
| `OPTI SAUV 'f'` | `SAUV` |
| `OPTI REST 'f'` | `REST` |
| `OPTI SORT ['VTK'|'EXCE'|'AVS'|'GIBI'|'MED'] 'f'` | `SORT`; the format word also serves a `SORT` without one |
| `OPTI ACQU 'f'` | `ACQU`; `LIRE` when there is no `LECT` |
| `OPTI LECT 'f'` | `LIRE 'CSV'`, `LIRE 'MED'` (engine choice) |
| `OPTI TRAC 'SVG'|'PSC'` | device of `TRAC`/`DESS`; default files `trace.svg`, `trace.ps` |
| `OPTI TRAC 'f.svg'|'f.ps'|'f.eps'` | device and file |
| `OPTI FTRA 'f'` | file of the drawings; it does not turn drawing on |

`FORMAT` and `FORM` are accepted before the name and have no effect. These words
and the format words are read whole, so `format.sauv` is a file.
`VALE` returns `SORT`, `SAUV`, `REST`, `ACQU`, `LECT`, `TRAC` and `FTRA` as words
(empty when unset).

Policies: a blank name is refused; `REST`, `ACQU` and `LIRE` of a missing file
fail with `VALEUR`; output files are overwritten; directories are not created.
The second drawing goes to `f_2.ext`, and a new file restarts the numbering.
The extension follows the device: with `PSC`, a file named `.svg` is written as
`.ps`; with `SVG`, a `.ps` or `.eps` name is written as `.svg`. Other extensions
are kept. The numbering goes on (`a.svg`, then `a_2.ps`), and `VALE` still
returns the name as given.

Changes from the previous behaviour: `OPTI TRAC 'PSC'` used to turn drawing off
and now writes PostScript. `OPTI FTRA` used to be ignored.

## CONFIGUR

```
C = OPTI 'CONF' ;     snapshot of the OPTI settings   (engine choice)
OPTI 'CONF' C ;       restore them
```

`TYPE C` is `'CONFIGUR'`. It holds `DIME`, `ELEM`, `MODE`, `ECHO`, `DENS`,
`COUL`, the recorded options without effect, every file option and the drawing
device. `LIST` prints it. `SAUV`/`REST` keep it under the tag `CF` of
`GIBIANE-SAUV-2`. `REST` refuses a `CONFIGUR` that `OPTI` could not have set:
dimension above 3 or a mode of another dimension (0, before `OPTI DIME`, is
valid), negative or non-finite density, unknown element, mode, format or device,
blank file name. Older `.sauv` files are read as before; an older engine
refuses a file that holds a `CONFIGUR`.

This is **not** a geometric configuration. As far as we know, Cast3M's
`CONFIGURATION` object holds node coordinates and is driven by `FORM`. Since Wave
13-A `FORME` has its own object for them. `TYPE` gives both the same name, but
neither operator takes the object of the other, and `SAUV` keeps them apart.

## Proof

`corpus/wave6-solvers-io/`: 15 analytical cases and 9 refusals, references in
`manifest.json`, checked by `run.py`, which recomputes `Q^T K Q`, mode
orthonormality and snapshot reconstruction outside the engine.
`evidence/results.json` records the binary and input hashes and the oracle
verdict of each case, `BLOCKED`.

```sh
python3 corpus/wave6-solvers-io/run.py target/release/gibiane
```
