# DYN_NL and PRECONT

Nothing below has been compared with Cast3M: the official launcher answers
`BLOCKED` (exit 77) on every input. The syntax and the conventions are this
engine's own, built from textbook mechanics. Do not read any of it as Cast3M
compatibility. A user `DEBPROC DYN_NL` or `DEBPROC PRECONT` replaces the
built-in one.

## DYN_NL: nonlinear transient dynamics of a structure

```
DYN_NL TAB ;
```

It runs the `PASAPAS` steps in dynamics and writes the results into `TAB`.

| Index of `TAB` | |
| --- | --- |
| `MODELE`, `CARACTERISTIQUES` (with `RHO` > 0), `TEMPS_CALCULES` | required |
| `BLOCAGES_MECANIQUES`, `CHARGEMENT` (`MECA`, `DIMP`, `T`), `AMORTISSEMENT` | as in `PASAPAS` |
| `DEPLACEMENT_INITIAL`, `VITESSE_INITIALE` | CHPOINT; or `DEPLACEMENTS . 0`, `VITESSES . 0`, not both |
| `NEWMARK_BETA`, `NEWMARK_GAMMA` or `HHT_ALPHA` | average acceleration by default; unstable schemes refused |
| `GRANDS_DEPLACEMENTS`, `PRECISION`, `TEMPS_SAUVES`, `PROCEDURE_PERSO1` | as in `PASAPAS` |
| `RESTITUTION` | 0 to 1, default 1 (elastic impact) |

Results are those of `PASAPAS` (`TEMPS`, `DEPLACEMENTS`, `VITESSES`,
`ACCELERATIONS`, `CONTRAINTES`, `REACTIONS`, plastic fields) and
`ENERGIES . i`, a table of `CINETIQUE`, `TRAVAIL_EXTERIEUR`, `TRAVAIL_INTERNE`
(elastic energy and plastic dissipation), `TRAVAIL_AMORTISSEMENT` and
`PERTE_IMPACT`. The works are trapezoidal. For a linear structure with the
average acceleration scheme,
`CINETIQUE - CINETIQUE(0) + INTERNE + AMORTISSEMENT + IMPACT = EXTERIEUR`
holds to rounding. With plasticity, large displacements or HHT it holds to the
order of the time step.

### Equations

`M a + C v + R(u) = F(t)`, Newmark or HHT, Newton iterations on each step
(von Mises plasticity, perfect, isotropic or kinematic; Green-Lagrange strains
with `GRANDS_DEPLACEMENTS`).

### Impacts

Holding a `BLOQ MAXI`/`MINI` at the end of the step that reaches it, as
`PASAPAS` does, does not conserve energy. In one bounce of the corpus
oscillator the speed went from 5.0 to 2.7. `DYN_NL` instead

1. moves without the open bounds and finds the first crossing by bisection,
   then puts the nodes that hit exactly on their stop;
2. jumps the velocity there, `J v+ = -e J v-` relative to the stop, in the
   metric of the masses;
3. computes the accelerations again and goes on with the rest of the step.

A structure that would bounce back within a thousandth of the step comes to
rest on the bound, and leaves it when the reaction would pull. A node that
starts on a bound is held only if its velocity, or without one its forces, do
not take it away. `PASAPAS` is unchanged.

### Limits

- Mechanics only; thermal and `POREUX` models are refused.
- A bound crossed and left within one step is not seen. Refine the step.
- More than 100 impacts in a step is an error.
- On a continuum mesh with consistent mass, the restitution applies to the
  nodes that hit. It is not the wave solution of an impacting solid.
- The work a moving stop gives in an impact appears in `PERTE_IMPACT`
  (negative), not in `TRAVAIL_EXTERIEUR`.
- In the step where a resting bound lets go, the linear variation of its
  reaction does a little work, booked in `TRAVAIL_EXTERIEUR`.

## PRECONT: prestressing tendon

```
R = PRECONT CABLE 'TENS' P0 'ANCR' P1 ;
```

| Operand | |
| --- | --- |
| `CABLE` | chain of `SEG2`, in any order, in 2D or 3D |
| `'TENS' P0` | tension at the active anchorages, >= 0 |
| `'ANCR' P1` (`'ANCR' P2`) | one active end, or both |
| `'FROT' mu`, `'PHI' phi` | Coulomb coefficient, wobble loss per unit length, default 0 |
| `'RECU' g 'YOUN' E 'SECT' A` | draw-in of each active anchorage |
| `'AXE' L` | `SEG2` line of the host that receives the forces |

`R . FORCES` is a CHPOINT of nodal forces, `R . TENSION` a CHPOINT `TENS` on
the cable nodes, `R . LONGUEUR_RECUL` a LISTREEL of the lengths felt by the
draw-in, in the order of the `ANCR`.

`PRECONT` is an extension of this engine: Cast3M 2026 has no such notice. `PREC`
is no longer an alias of it but the operator of its notice, on a bar model and
its material field (see [`cast3m-2026-spec-audit.md`](cast3m-2026-spec-audit.md)).

The forces apply to any structure through `RESO` (`RESO K R.FORCES`) or
`PASAPAS` (`CHAR 'MECA' R.FORCES EV`). Without `AXE` they sit on the cable
nodes, which must then be nodes of the structure. With `AXE` each force goes to
the two ends of the nearest segment of the line, with the moment of its arm
(for beams). Resultant and moment are zero in both cases.

### Equations

- `T(s) = P0 exp(-(mu theta(s) + phi s))`, `theta` the angle turned from the
  active end. In the usual notation `mu (theta + k s)`, `phi` is `mu k`.
- Two active ends: the larger of the two profiles.
- Draw-in: friction reverses over `lp`, `T'(s) = T(lp)^2 / T(s)`, with
  `integral of (T - T') / (E A) over [0, lp] = g`. If `lp` would pass the far
  end of a cable stressed from one side, `T' = c / T` over the whole length.
  Wobble only: `P0 (1 - exp(-phi lp))^2 / phi = g E A`.
- Each segment pulls its ends together with the mean of `T` over it, computed
  exactly, so a bar along a straight tendon has exact nodal displacements.

### Assumptions and limits

- The mesh samples a smooth curve: end tangents are continued and arc lengths
  recovered from the chords (exact for a circle of equal chords). A deviator is
  a kink spread over its two segments, not a jump; refine around it.
- Turns of 90 degrees or more between segments are refused.
- Draw-in with two active ends must stay within each anchorage's share of the
  cable, up to where the two profiles meet. Otherwise it is refused, which
  includes any draw-in without friction.
- Immediate losses only: no elastic shortening between tendons, creep,
  shrinkage or relaxation, and no tendon stiffness added to the structure.
- A parabolic drape balances `q = 8 P e / L^2` to the order of the square of
  the slopes, not exactly.
- `FORC` on a line shares its value over the nodes. Give a uniform load node by
  node to compare it with a tendon.

## Verification

```sh
cargo build --release --locked
corpus/wave7-procedures/run.py target/release/gibiane
cargo test -p gibiane-interp --test wave7_procedures
cargo test -p gibiane-fem --lib tendon
```

[The corpus](../corpus/wave7-procedures/manifest.json) states each reference in
closed form. [Its results](../corpus/wave7-procedures/evidence/results.json)
record the SHA-256 of the binary and of the inputs.

| Case | Reference |
| --- | --- |
| Perfectly plastic and kinematic oscillators | peak and plastic set from the energy balance |
| Elastic and inelastic impacts | piecewise cosine, `m v^2 / 2` lost |
| Cubic oscillator (large displacements) | period `7.4162987 / sqrt(k3 w0^2)` |
| Tendon on a bar, quarter circle, two ends, draw-in | closed forms of `T`, `u`, `lp` |
| Eccentric and parabolic tendons on a beam | `P e L^2 / (8 E I)`, load balancing |
| 12 refusals | error category and operator |
