# Notice forms added in Wave 13-C

`COUT` with a point, `ARET`, `PRES`, `POD`, `SUIT`, `ENLE` and `INSE`, written from the
Cast3M 2026 notices only. Every check is analytical, in
[`notice_forms.rs`](../crates/gibiane-interp/tests/notice_forms.rs). The Cast3M oracle
is `BLOCKED`: no parity is claimed.

## `COUT mesh point`

| Element of the mesh | Result |
| --- | --- |
| POI1 | SEG2 |
| SEG2 | TRI3 |
| TRI3, QUA4 | TET4, PYR5 |
| SEG3 (extension) | TRI6, straight spokes |

- The operands come in any order. `OPTI ELEM` does not count. A number of layers is refused.
- Elements that hold the point are left out. If none is left, the call is refused.
- In the plane, triangles turn counterclockwise. In space they turn like the line.
  Solids have a positive volume.
- Refused: a point in line with a segment or in the plane of a face, a TRI6 that turns
  back, and triangles laid over each other (a closed line seen from outside).
- Refused as well: an edge that carries more than two faces, or a node that carries more
  than two segments of one plane. The point sees two sides of it only, so a third
  element would lie over another. Elements that hold the point do not count.
- Every element is compared with all the others as the point sees them: two surfaces
  apart, one behind the other, are refused. So are two triangles of one plane in space;
  triangles that only cross each other there are not.
- The fan over one open line has three sides (`COTE`).

`COUT line line`, both closed: the second ring starts at its node closest to the start of
the first, inner rows have no seam, and rings of opposite ways are refused.

## `ARET mesh (angle)`

Edges whose facets have normals more than `angle` degrees apart, 20 by default,
in `]0, 180[`. The mesh is a surface or a volume in `OPTI DIME 3`.

- The result is made of SEG2 only, as the notice says. A quadratic edge gives two, so its
  middle node is kept.
- The rim of an open surface is left out: the notice defines a sharp edge by its two facets.
- The way the facets turn does not count. An angle equal to the bound, within 1e-9
  degree, is not above it. Curved elements count by their corners.

## `PRES`

```
PRES 'MASS' MO P (MESH) (CAR)
PRES 'COQU' MO P ('NORM' | VECTOR | 'POIN' POINT) (CAR)
```

- `P` is a number, a CHPOINT or a MCHAML of one component. A MCHAML of subtype
  `CARACTERISTIQUES` is `CAR`, never a pressure. A number needs `MESH` with `'MASS'`.
- A MCHAML is given on the solids or on the loaded elements themselves. Known at
  integration points, it is extrapolated to the nodes. It must cover what is loaded.
- `'MASS'` without a mesh loads the contour where the field is known, be it zero. A CHPOINT also loads
  the elements it touches by one node, and counts for zero at the others.
- `'NORM'` pushes along the normal that the numbering gives. A vector or a target point
  chooses the side of each element. Null, or within 1 degree of an element, it is refused.
- Extensions: no direction means `'NORM'`; the directions also work in the plane.
- `CAR` does not change the load on a shell, applied to its middle surface.
- Refused by name: `'FISS'`, `'TUYA'`, `'SHB8'`. Not done: the syntax that returns a MCHAML.

## `SUIT` and `POD`

`SUIT CHPO1 CHPO2 ...` builds a `LISTCHPO`. `ET`, `DIME`, `EXTR`, `ENLE`, `INSE`, `LIST`,
`SAUV` and `REST` take it.

```
LMODES LVALUES = POD SIGNAL (LISTENTI) (LISTMOTS) 'SNAPSHOTS'|'CLASSIQUE' (K) NBMOD ;
TAB            = POD SIGNAL ... NBMOD 'TBAS' (MESH) ;
```

- `SIGNAL` is a LISTCHPO, a table of CHPOINT indexed by integers, or a table of results and
  the name of one. Without a name, a table that holds fields under integers is the signal
  itself, whatever its subtype. Other defaults: `DEPLACEMENTS`, `DEPL` for `DYNAMIC`, `UN` for `EXEC`.
- The LISTENTI holds ranks in a LISTCHPO and indices in a table.
- Eigenvalues are those of `sum_j x_j x_j^T K`, not divided by the number of steps.
  The notice does not say which it is.
- The largest component of a mode is 1. `LX` never counts.
- `NBMOD` is at most the number of steps (`'SNAPSHOTS'`) or of unknowns (`'CLASSIQUE'`).
  Modes beyond the rank do not exist and are not returned.
- Both methods give the same modes. `'SNAPSHOTS'` takes 1000 steps, `'CLASSIQUE'` 1000
  unknowns and any number of steps.
- The table has `MODES . i` with `VALEUR_PROPRE`, `DEFORMEE_MODALE`, `MASSE_GENERALISEE`
  and `NUMERO_MODE`. `FREQUENCE` is not written: the notice does not define it here.
- Without a method nor `'TBAS'`, `POD` returns the engine table of
  [`wave6-solvers-io.md`](wave6-solvers-io.md). `NBMOD` works there as well.

## `ENLE` and `INSE`

| Object | `ENLE` | `INSE` |
| --- | --- | --- |
| LISTREEL, LISTENTI, LISTMOTS, LISTCHPO | rank or LISTENTI of ranks | rank and value |
| TABLE | key; the source is unchanged | refused |
| CHPOINT | component or LISTMOTS | refused |
| MCHAML (extension) | component or LISTMOTS | refused |

A rank, a key or a component that is not there is refused. Before this wave an absent key
or component was ignored, and `ENLE` changed the table it was given. The notice gives
`INSE` lists only. `ENLE` on a CHARGEMENT, a MMODEL or a LISTOBJE is not done.
