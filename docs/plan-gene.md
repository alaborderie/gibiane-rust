# `OPTI MODE PLAN GENE`: generalized plane strain

A long prism is loaded the same way all along Z. Its sections stay plane but may
move apart and turn: `EPZZ` is linear over the section instead of zero. Three
unknowns describe it, held by one support point `P1`.

**Nothing here shows parity with Cast3M.** The official launcher answers `BLOCKED`
(exit 77) on every input: the 2026 binary is a macOS arm64 one and does not run on
this Linux x86_64 machine. The words and the unknowns follow the notices. The
equations are this engine's own, and so are the signs below.

## Interface

```
OPTI DIME 2 ELEM QUA8 MODE PLAN GENE ;
P1 = 0. 0. ;
MO = MODE S MECANIQUE ELASTIQUE 'DPGE' P1 ;
MA = MATE MO YOUN 200.E9 NU 0.3 ALPH 1.E-5 ;
CL = (BLOQ UX UY A) ET (BLOQ UY B) ET (BLOQ RX RY P1) ;
U  = RESO ((RIGI MO MA) ET CL) (FORC FZ 1.E3 P1) ;
```

- `OPTI MODE PLAN GENE P1` gives the point once for all later models. `DPGE` wins over it.
- `P1` is any point, in the mesh or not. An elastic model without one is an error.
- Several models may share a point: their sections then move together.
- Thermal and diffusion models have no such unknown and take no `DPGE`.

## Equations

With `(x0, y0)` the position of `P1`, in the starting geometry:

```
EPZZ(x, y) = UZ + (y - y0) RX - (x - x0) RY        GAXZ = GAYZ = 0
```

`EPXX`, `EPYY` and `GAXY` come from `UX`, `UY` as in plane strain. The slice has a
unit thickness, so `UZ` is an extension and `RX`, `RY` are curvatures, per unit of
length. `DIM3` is ignored, as in `PLAN DEFO`. The forces at `P1` do work on them:

```
FZ = int SMZZ dA     MX = int SMZZ (y - y0) dA     MY = - int SMZZ (x - x0) dA
```

`BSIG` returns these three, and `REAC` gives them where the unknowns are held.

**The signs are a choice.** The notices name `RX`, `RY`, `MX` and `MY` and say that
the section turns about `P1`, not in which sense. Here both turn by the right-hand
rule. A program that relies on the other sense gets opposite `RX`, `RY`, `MX`, `MY`;
stresses do not depend on it when the section is free or held.

Consequences, all checked:

- `UZ = RX = RY = 0` gives `PLAN DEFO` (the same bits, and to rounding on `TRI3`), and
  `SMZZ = NU (SMXX + SMYY) - E ALPH T`.
- Free, under `T = a + b x + c y`: no stress, `UZ = ALPH T(x0, y0)`, `RX = ALPH c`, `RY = - ALPH b`.
- Loaded at any `P1`: `SMZZ = F/A + Mx y/Ix - My x/Iy` about the centroid, in the
  principal axes, with the moment of `FZ` moved from `P1` to the centroid.

## What to expect of the elements

A `TRI3` carries three integration points here, against one in `PLAN DEFO`,
`PLAN CONT` and `AXIS`. Bending needs degree two, so one point would leave a curvature
free on a coarse mesh. Stresses, strains and internal variables are given at those
three points; to subtract a `PLAN DEFO` field from them, bring it there first with
`CHAN 'STRESSES'` and the generalized model.

Bending also curves the section in its plane, by `NU`. `TRI6` and `QUA8` hold that
field exactly. `TRI3` and `QUA4` only converge, at the second order: with 8 elements
across the height, under 2 % on `UZ`, `RX` and `RY` in the test. They are exact under a
force through the centroid or a uniform temperature, and `QUA4` also in bending with
`NU = 0`.

## Refused

| Case | Error |
| --- | --- |
| dimension 1 or 3 | `VALEUR` |
| no support point; `DPGE` in another mode or for a thermal model | `MODELE` |
| `DPGE` with something else than a point, or twice; `BLOQ 'ROTA'` | `OPERANDE` |
| `MZ` anywhere; `FZ`, `MX`, `MY` at a point that is no support point | `OPERANDE`, by `RESO` |
| bars, beams, shells, reduced integration, porous and fluid media | `NON DISPONIBLE` |
| damage, creep, viscoplasticity | `NON DISPONIBLE` |
| `MASS`, `AMOR` of a model, dynamic `PASAPAS` | `NON DISPONIBLE` |
| `KSIG`, `GRAD`, `GRANDS_DEPLACEMENTS` | `NON DISPONIBLE` |

`MASS` is refused because its notice lists no unknown for this mode: the inertia of
`UZ`, `RX` and `RY` would be a guess. In the two-dimensional slice they are also not
displacements but strains.

`SYMT 'DEPL'` holds the nodes of the line only. The unknown of `P1` that a symmetry
cancels (`RX` for a line along X, `RY` for one along Y) must be held by `BLOQ`.

## Evidence

- `corpus/plan-gene/generate.py` writes the programs and their closed forms;
  `run.py` calls the official launcher first, then the engine, on the same bytes.
  `evidence/results.json` holds the values and the hash of the engine.
- `crates/gibiane-interp/tests/plan_gene.rs` covers the main ones, the convergence of
  linear elements, archives and refusals.

Sources: the notices `opti`, `mode`, `mate`, `bloq`, `forc`, `mome`, `rigi`, `sigm`,
`epsi`, `epth` and `mass` of the 2026 distribution, for the words, the unknowns and
the geometry. No source, procedure or example of the CEA was read for this mode.
