# TE10 and CU20

`TE10` (ten-node tetrahedron) and `CU20` (twenty-node serendipity hexahedron)
are the quadratic counterparts of `TET4` and `CUB8`. The inventory calls the
first one `TET10`; the Gibiane name is `TE10`, as in the public Cast3M notice of
`ORIE`. `OPTI ELEM TET10` is refused with that hint.

## Connectivity

Local nodes, counted from 1 as in `MANU`. Each solid is numbered section by
section: lower face, middles of the rising edges, then apex or upper face.

| Element | Corners | Middles |
| --- | --- | --- |
| `TE10` | 1 3 5 (base), 10 (apex) | 2 = 1-3, 4 = 3-5, 6 = 5-1, 7 = 1-10, 8 = 3-10, 9 = 5-10 |
| `CU20` | 1 3 5 7 (lower), 13 15 17 19 (upper) | 2 4 6 8 (lower), 9 = 1-13, 10 = 3-15, 11 = 5-17, 12 = 7-19, 14 16 18 20 (upper) |

The base turns counterclockwise seen from the apex or the upper face.

## What works

- `OPTI ELEM TE10` cuts lines in `SEG3` and surfaces in `TRI6`; `CU20` gives
  `SEG3` and `QUA8`. `VOLU TRAN` and `VOLU ROTA` then sweep them. Middles follow
  the path, so a rotation gives curved elements.
- `CHAN QUAD`, `CHAN LINE`, `CHAN TE10`, `CHAN CU20`, `MANU`, `ENVE`, `ORIE`,
  `INVE`, `ELIM`, `BARY`, `CHAN LIGNE`. Elements that share an edge share its
  middle.
- `CHAN QUAD` of a mesh that mixes degrees: linear elements take the middles,
  curved or not, that quadratic elements already give to the edges they share.
  Edges are matched by their end nodes, so meshes built apart need `ELIM` first.
- Elasticity (isotropic, orthotropic), plasticity, conduction, `MASS`, `CAPA`,
  `SOUR`, `FLUX`, `PRES MASS`, `SIGM`, `EPSI`, `BSIG`, `INTG`, `CHAN CHPO`.
- `SAUV` and `REST`: codes 11 (`TE10`) and 12 (`CU20`). Codes 0 to 10 and the
  file header are unchanged. An older binary refuses a file holding the new codes.
- `SORT VTK` writes cell types 24 and 25. `SORT AVS` writes corners only, with a
  warning, as for other quadratic elements.

| | `TE10` | `CU20` |
| --- | --- | --- |
| Stiffness, conductivity, stresses | 4 points, degree 2 | 3 x 3 x 3 Gauss |
| Mass, capacity, sources | 15 points, degree 5 | 3 x 3 x 3 Gauss |

These rules are exact on straight-sided `TE10` and parallelepiped `CU20`, not on
curved ones. `CHAN CHPO` extends the four values of a `TE10` linearly, and fits
those of a `CU20` by least squares.

## Refusals

- `VOLU` from `QUA8` with `TE10`, or from a surface that mixes linear and quadratic elements.
- `VOLU` when the surface and `OPTI ELEM` disagree on the degree. A linear surface
  with a linear or surface element keeps its former behaviour.
- `MODE` on `PR15` (from `VOLU` or `CHAN QUAD`), `PY13` and the elements of
  `CHAN QUAF`: these are meshes only.
- `CHAN QUAD` of a linear element on an edge that has two middles, even at the
  same place, or whose middle is a corner of that element. Nothing is merged by
  position: use `ELIM` to close a slit. The slit is kept when only quadratic
  elements touch it.
- An element whose Jacobian changes sign at an integration point or at a node. A
  middle at a quarter of its edge is accepted. The check samples points: it
  proves folding, not its absence.

An element that is inside out as a whole is accepted, like the other solids:
measures are absolute. `ORIE` turns it.

`PROI` interpolates linearly on pieces of these elements and warns. `BARY` uses
flat pieces, exact when faces are plane.

## Not checked against Cast3M

No Cast3M is available (see [oracle-status.md](oracle-status.md)), so these are
this engine's choices:

- the local numbering above, extended from the one of `TRI6` and `QUA8`;
- the number and order of integration points, and the extrapolation to nodes;
- surfaces in `TRI6` under `OPTI ELEM TE10`, and how a prism is cut in three;
- the reuse of existing middles by `CHAN QUAD`, and its two refusals;
- the refusal when `OPTI ELEM` and the swept surface disagree;
- the acceptance of elements that are inside out.

`crates/gibiane-cli/tests/programs/` holds two programs to run on both engines:

```sh
scripts/run_cast3m_oracle.sh crates/gibiane-cli/tests/programs/cu20_flexion_pure.dgibi OUT
```
