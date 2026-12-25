# VTK, AVS, EXCE, GIBI, LIRE and headless drawing

Nothing here has been compared with Cast3M: no verified oracle is installed. The
files are checked against public format definitions and independent readers.
`SORT`, `LIRE`, `TRAC` and `VECT` syntax and behaviour are this engine's own
where Cast3M does not document them.

## Supported formats

| Instruction | Writes | Content |
| --- | --- | --- |
| `SORT VTK` | legacy ASCII VTK 3.0 unstructured grid | all 13 element kinds, quadratic ones included; `CHPOINT` as point data; `MCHAML` as one mean per cell |
| `SORT AVS` | ASCII AVS UCD | linear cells only; mid-side nodes are written but not connected |
| `SORT GIBI` | `GIBIANE-RUST SUMMARY 1` text | **this engine's own listing, not a Cast3M file**; all nodes, `CHPOINT` values, `MCHAML` means |
| `SORT EXCE` | CSV with `,` `;` tab or space | `EVOLUTIO`, `LISTREEL`, `LISTENTI`, `LISTMOTS`; not `TABLE`, not `.xlsx` |
| `LIRE 'CSV'` | reads delimited text | columns as `LISTREEL` or `LISTMOTS` |
| `TRAC`, `DESS` | SVG, PostScript (EPS), PNG | see below |

There is no XML VTK (`.vtu`), binary VTK or binary UCD.

### Drawing

`OPTI TRAC 'SVG'|'PSC'|'PNG'`, or a file name ending in `.svg`, `.ps`, `.eps`
or `.png`. The page is 800 x 600.

- `TRAC mesh`: edges, each zone in its colour. Points are dots.
- `TRAC deforme`, `TRAC (VECT ...)`: displaced shapes and arrows, those given to
  `DEFO` from the moved nodes (Wave 17-B). In
  axisymmetric mode `UR`/`UZ` and `FR`/`FZ` are the two plane components.
- `TRAC champ mesh` (either order, a `DEFORME` also): each face takes one flat
  colour from the first component of a `CHPOINT` (mean of the nodes of the face)
  or a `MCHAML` (mean of the element). The ramp goes blue, cyan, green, yellow,
  red between the smallest and largest face value, which the legend gives. Grey
  means undefined. Choose a component with `EXCO`. This is not Cast3M's isovalue
  drawing: no interpolation inside a face and no contour lines.
- Solids are seen from `(-1, -1, 1)`. A field shows the faces held by a single
  element, painted far to near. That ordering is by face centre, so strongly
  non-convex or interpenetrating shapes can overlap wrongly.
- **PNG has no font.** Titles, legends and curve names are absent, with a
  warning. Use SVG or PostScript for them. The image data is stored
  uncompressed, about 1.4 MB per page.
- PostScript replaces non-ASCII characters in texts by `?`.

## Fixed

| Where | Before | Now |
| --- | --- | --- |
| `SORT VTK`, `AVS` wedge | `PRI6` was inside out for VTK 9.7 (volume -0.5) | written in Gibiane order (see below) |
| `SORT VTK`, `AVS`, `GIBI` | two fields of one name gave two data sets of that name; a reader keeps one | suffixes `_2`, `_3` |
| same | name `''` wrote `VECTORS  double`, an unreadable file | default name |
| `SORT AVS` | a comma in a name split the `label, unit` line | replaced by `_` |
| `SORT VTK` | axisymmetric `UR`/`UZ`, `FR`/`FZ` were two scalars | one vector `(r, z, 0)` |
| `SORT EXCE` | curves with one abscissa name wrote a header `LIRE` refuses | suffixes `_2`, `_3` |
| `SORT EXCE 'SEPA' 'ESPA'` | empty cells and quoted words could not be read back | `""`, and quoting is read |
| `LIRE 'CSV'` | a shorter column came back as `LISTMOTS` | trailing empty cells end the `LISTREEL` |
| `LIRE`, `ACQU` | a UTF-8 byte order mark became part of the first word | skipped |
| `TRAC champ mesh` | the field was ignored, a bare mesh was drawn | faces are coloured |
| `TRAC` of `POI1`, single-point `DESS` | zero-length strokes, a blank page | dots |
| `TRAC` of several colours | the first zone's colour for all | each zone its own |
| `TRAC`, `VECT`, `DEFO` axisymmetric | `UR` displacements and arrows were zero | used |
| `DEFO` without factor | size taken between consecutive node numbers | diagonal of the bounding box |
| `DESS` flat curve near `2e20`, or range over `1e308` | `NaN` coordinates | finite |
| `DESS` with an empty and a non-empty curve | panic | the empty curve is skipped |
| `DESS` unit segment at `y = 1e9` | collapsed to a dot | a flat axis takes the span of the other |
| `TRAC` in 3D near `1e308` | `NaN` coordinates | finite |
| `SORT EXCE` headers `X` and ` X` | `LIRE` refused the file | suffix `_2` |
| `LIRE` a column of `""` | empty `LISTREEL` | `LISTMOTS` of empty words |

### The wedge order depends on the reader

VTK changed its `vtkWedge` convention in
[merge request 12988](https://discourse.vtk.org/t/vtk-wedge-cell-types-fix-point-ordering-triangulation-and-volume-correctness/16322),
seen in the 9.7 sources. The file now follows 9.7 and later. **VTK up to 9.6
(and ParaView built on it) and meshio 5.3.5 expect the mirrored order** and show
these wedges with the opposite orientation. To go back, write `PRI6` as
`[0, 2, 1, 3, 5, 4]` in `ops/io/vtk.rs` and `formats.rs`.

### Readers disagree on UCD solids

VTK's AVS reader takes `tet` and `hex` in VTK order, which is what is written
and checked. LaGriT documents, and meshio applies, a mirrored order
(`hex` as 5 6 7 8 1 2 3 4, `tet` as 1 2 4 3). With those tools the two kinds
come out inverted. meshio 5.3.5 also fails on any UCD file with cell data.

## Other limits

- `SORT VTK` and `AVS` write 0 where a field is not defined on a node or cell.
- `MCHAML` is exported as one mean per element, not per integration point.
- `LIRE 'CSV'` has no format strings (`FORMAT` records) and no quoted field over
  several lines (refused). A malformed number makes a column of words, not an
  error; `ACQU` refuses it. Integers come back as reals.
- A trailing unquoted empty cell of an outside file shortens its `LISTREEL`; a
  quoted one (`""`) is an empty word. With `'SEPA' 'ESPA'`, `""` also pads the
  shorter columns, so it ends a list there, except in a one-column file or a
  column of nothing but `""`, which is a `LISTMOTS` of empty words. An empty
  `LISTREEL` written beside a longer list in that mode comes back as such.

## Proof

`corpus/wave8-io-vis/`: 28 cases. `manifest.json` holds the references and input
hashes, `check.py` the readers, which share no code with the engine. VTK,
meshio, Pillow and Ghostscript cross-check when installed; `evidence/results.json`
records which ran, their versions, and the binary hash. Every case records the
oracle verdict, `BLOCKED`.

```sh
python3 corpus/wave8-io-vis/run.py target/release/gibiane
```

`crates/gibiane-interp/tests/io_vis.rs` keeps the main corrections in the test
suite.
