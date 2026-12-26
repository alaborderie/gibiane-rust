# Cast3M 2026 notice syntax audit

Clean-room comparison of our Rust interpreter's accepted syntax with the local
Cast3M 2026 macOS arm64 notices (`dd882fe9…`). `inventory/notices-2026/build.py`
verifies all 1,099 `.notice` files against `SHA256SUMS` and `inventory.json`.
The metadata reconciliation is in
[`reconciliation.json`](../inventory/notices-2026/reconciliation.json). Of the
1,099 notice names, **167 reach the Rust operator of the same name**: 166 by an
exact name and one, `PASAPAS`, by its intended four-letter form `PASA`. The
others are not coverage:

| `dispatch_status` | Notices | Meaning |
| --- | ---: | --- |
| `exact_match` | 166 | Same name as a registered operator. |
| `intended_four_letter_alias` | 1 | `PASAPAS` to `PASA`. |
| `exact_name_semantic_conflict` | 1 | `DIAG`: same name, different operation. |
| `refused_prefix_collision` | 41 | An unrelated name that the four-letter rule would send to another operator, e.g. `CONTINU` to `CONT`, `LIREFLOT` to `LIRE`, `TABLO2D` to `TABL`, `TRANSFER` to `TRAN`. Since Wave 11-A the dispatch refuses each by name as unavailable. |
| `four_letter_prefix_collision` | 0 | The same, not refused. The tests require zero. |
| `not_in_rust` | 890 | No registered operator. |

The raw lookup result (168 hits: 167 exact, 1 by four letters) is kept per
notice in `raw_rust_lookup_kind` and `raw_rust_lookup_target` as a diagnostic.
`exact_match` is a name match only and says nothing about behaviour. Separately,
108 of the 207 v1 baseline items have an exact notice-stem match.

`compatibility_credit` remains `none` and the Cast3M oracle remains `BLOCKED`.
No notice text is reproduced here: the table below is an original engineering
summary using command names, operand names and short syntax shapes only. The
external scripts are 1,533 ordinary `dgibi/` scripts plus 12
`verification_Cast3M/` scripts, **1,545** `.dgibi` files in total. The 1,099
notice files, 207 v1 baseline items and 1,545 scripts remain separate
denominators and are never summed.

Priorities: **P0** means a real Cast3M program is routed to the wrong operation
or has a conflicting public name; **P1** means an official syntax or result
shape is rejected/misinterpreted for work the engine already does; **P2** means
missing coverage or narrower accepted syntax that should be advertised as an
extension/gap rather than compatibility.

## Discrepancy matrix

| Rank | Surface and notices | Current engine syntax/behaviour | Cast3M 2026 notice summary (original prose) | Wave 11 alignment |
| --- | --- | --- | --- | --- |
| P0, done in 15-A | `PREC` vs `PRECONT` (`prec.notice`; no `precont.notice`) | At the time of the audit: `PRECONT` is our tendon prestress result with cable, `'TENS'`, `'ANCR'`, friction and draw-in options; `PREC` is an exact alias for it. | `PREC` is a different operator that computes losses and effective stresses on an armour/bar model, taking a model, a material field and an initial cable force, with optional loss table, support mesh/point and initial stress field. Its loss table uses friction, anchorage slip and steel-relaxation keys. No `PRECONT` notice exists in the 2026 set. | Stop aliasing `PREC` to `PRECONT` before anything else. Implement `PREC` with the notice signature and loss-table names; keep `PRECONT` clearly labelled as an engine extension or rename it. |
| P0, done in 11-A | `DIAGNEG` vs `DIAG` (`diag.notice`) | At the time of the audit: `DIAG` is registered with `'VALP'` eigen-table, matrix-diagonal and field-diagonal forms. Dispatch also truncates longer names to four letters, so `DIAGNEG` resolves to `DIAG` and returns a diagonal field for a stiffness matrix. | The file `diag.notice` documents the distinct operator `DIAGNEG`, whose single operand is a stiffness matrix and whose result is an integer count of negative eigenvalues (after Lagrange multipliers). The set has no separate notice specifying our `DIAG` forms. | Register an exact `DIAGNEG` route (or explicit unavailable refusal) and prevent first-four alias dispatch from capturing it. Do not claim the `diag.notice` file as specification for `DIAG`. |
| P0, partly done in 15-A | `CHAR` and follower loads (`char.notice`, `pasapas.notice`) | At the time of the audit: `CHAR` accepts a node field plus one `EVOLUTION` and an optional name; our follower keywords are the engine names `'PSUI'` and `'FSUI'` with an extra boundary/axis mesh. Standard loads are not transported by default. | `CHAR` accepts optional names, point/element/table/list forms, optional time functions, and modifiers that declare a load free or tied (`LIBRE`/`LIE`), translated, rotated or trajectory-driven. `char.notice` contains no `PSUI`/`FSUI` keyword; the tied/free distinction and geometry transport are part of the load definition. | Align the core `CHAR` forms and `LIBRE`/`LIE` semantics first; remove or quarantine the non-notice `PSUI`/`FSUI` keywords from the compatibility surface and map follower physics onto the notice-compatible load model. |
| P0 | `CONFIGUR` / `FORME` / `CONF` (`form.notice`, `conf.notice`, `opti.notice`) | `CONFIGUR` is an engine `OPTI 'CONF'` snapshot/restore of interpreter options. No `FORME` or `CONF` operator is registered; `FORM` is only tolerated as an ignored format word in file directives. | `FORME` is a function/directive over a coordinate `CONFIGURATION` field, optionally updated by a displacement field and optionally refreshing local frames. `CONF` transports stress/strain/characteristic fields from another configuration. The 47-option `OPTI` notice does not list a `CONF` option. | Keep the options snapshot as a clearly non-Cast3M extension (or rename it); do not bind `CONFIGUR` to Cast3M's geometric configuration. Implement `FORME`/`CONF` later or refuse them explicitly with a clear unavailable status. |
| P1, partly done in 13-C | `POD` (`pod.notice`) | At the time of the audit: `POD` takes a table of snapshots, supports only `'NBMO'` n, `'ENER'` e and an optional metric matrix (a bare integer mode count is rejected), and returns a table with our own keys (`POD`, singular values, coefficients, energy shares). | `POD` accepts either a list of fields or a result table with variable/time-component selection, chooses a method (`SNAPSHOTS` or `CLASSIQUE`), optional metric matrix, a mode count given as a positional integer operand (the notice calls it `NBMOD`; it is not a keyword), and optionally returns a `BASE_MODALE` table (`TBAS`, optional mesh) or list outputs with `VALEUR_PROPRE` per mode. | Done in 13-C: `LISTCHPO` and result tables (`PASAPAS`, `DYNAMIC`, `EXEC` subtypes or a named result), step and component lists, `'SNAPSHOTS'`/`'CLASSIQUE'`, positional `NBMOD`, `'TBAS'` with its mesh, `VALEUR_PROPRE` per mode, unit largest component, multipliers left out. `'NBMO'`, `'ENER'` and the engine table (no method, no `'TBAS'`) stay as extensions. `FREQUENCE` is not written: the notice mentions it without defining it. See [`notice-forms.md`](notice-forms.md). |
| P1 | `DYNE` (`dyne.notice`) | `DYNE` accepts an optional house word `NEWMARK`, then a base/settings table, loadings, step count, time step, save interval and reduced damping; it returns our `RESULTAT_DYNE` table. | `DYNE` has two documented forms: a modal/matrix form with an explicit scheme word (`DE_VOGELAERE`, `DIFFERENCES_CENTREES`, `ACCELERATION_MOYENNE` or `FOX_GOODWIN`), base/matrix tables, damping, link/free-force/initial-condition tables and an output-request table; the second form takes a `PASAPAS`-subtype table with a scheme word. | Replace the `NEWMARK` house entry with the notice scheme keywords and table layout. Align output request/result names before exposing `DYNE` as compatible; refuse unknown scheme words rather than treating them as unsupported after accepting a house name. |
| P1 | `PASAPAS` table keys (`pasapas.notice`) | The engine accepts a small settings set, including its own `NEWMARK_BETA`, `NEWMARK_GAMMA`, `HHT_ALPHA`, `TALPHA_REFERENCE`, `ESTIMATION` and `SOUSTYPE`; it warns and ignores unknown keys. | `pasapas.notice` documents a much larger key vocabulary for mechanics, thermal and diffusion calculations, including `TEMPS_SAUVES` and `TEMPS_SAUVEGARDES` (they are distinct), `PRECDEFO`, `BLOCAGES_DIFFUSIONS`, `CONCENTRATIONS`, adaptive-step and convergence controls. `NEWMARK_*` and `HHT_ALPHA` are not in that notice. | Publish a supported-key table, add official keys needed by next workflows (at least `TEMPS_SAUVEGARDES` and the precision/convergence keys), and make unknown keys fail or warn against the official vocabulary rather than silently accepting house keys as if they were Cast3M. |
| P1 | `DYN_NL` (no notice in the 2026 archive) | `DYN_NL` is a registered house procedure driven by a table and returning `PASAPAS`-style results plus energies; its dynamic keys include `NEWMARK_*`, `HHT_ALPHA`, initial fields and `RESTITUTION`. | No `dyn_nl.notice` or `DYN_NL` reference was found in the local notice set. The documented transient paths are `PASAPAS` and `DYNE`. | Treat `DYN_NL` as an engine extension with no Cast3M 2026 specification; do not count it toward compatibility. Consider whether a notice-compatible `PASAPAS`/`DYNE` fallback or an explicit extension marker is needed. |
| P1, partly done in 13-C | `PRES` (`pres.notice`) | At the time of the audit: `PRES` accepts only `'MASS'` and `'COQU'` with a model, node field or uniform scalar, and a boundary (`'MASS'`) or an optional bare `POINT` (`'COQU'`) read as a direction that only chooses the sign along each element normal; it has no `'FISS'`, `'TUYA'`, `'SHB8'`, `'NORM'`, `'POIN'`, element-pressure field or `'INTERNE'`/`'EXTERNE'` selectors. | `PRES` supports solid, shell, cracked, pipe and SHB8 forms; inputs may be a scalar plus geometry, a nodal pressure field or an element field; the direction options belong to the shell branch (`'COQU'`): `'NORM'`, a positional `VEC1` operand of type `POINT` giving the direction, or `'POIN'` followed by a target point. The internal/external side selectors belong to `'SHB8'`. | Done in 13-C: `CHEL1` for `'MASS'` and `'COQU'`, node or element pressure without a mesh for `'MASS'`, `'NORM'`, `'POIN'`, `CAR1`; a bare point stays `VEC1` and is refused under 1 degree from an element. Remaining: `'FISS'`, `'TUYA'` and `'SHB8'` (refused by name) and the second syntax, which returns an element field. See [`notice-forms.md`](notice-forms.md). |
| P1 | `MODE` fluid/porous formulations (`mode.notice`, `mate.notice`, `racc.notice`, `rigi.notice`) | Fluid/porous detection accepts an optional leading `MECANIQUE`, then `LIQUIDE`, `LIQUIDE RACCORD` (`RACCORD` only after `LIQUIDE`) or `POREUX` with optional `ELASTIQUE` (`ISOTROPE`) qualifiers. It accepts house fluid aliases `LSE2 LTR3 LQU4 LTE4 LPY5 LPR6 LCU8` and interface aliases `RAC2 LIA3 LIA4`; apart from the porous qualifiers, no material-name list is parsed. | `mode.notice` orders the coupled formulation as `LIQUIDE` followed by `MECANIQUE`; simple formulations include `LIQUIDE` and `POREUX`. Fluid elements are named `LITU`, `RAC2`, `RACO`, `LIA3`, `LICO`, `LIA4`, `LIC4` (plus ordinary geometry names); porous elements include `TRIP`, `QUAP`, `CUBP`. `RACCORD` appears there as a mesh/interface role, not a formulation keyword. | Accept both formulation orders (prefer notice order first), map official element aliases, gate the `LIQUIDE RACCORD` form as an extension; parse or explicitly reject material lists in `MODE` according to the notice grammar. |
| P1 | `RACCORD` mesh operator and `RIGI` extra forms (`racc.notice`, `rigi.notice`) | No `RACCORD` operator is registered; fluid-interface physics is exposed only through our model formulation. `RIGI` handles model plus material and simple nodal stiffness, but not the notice's `NOER` error-code keyword, additional nodal-stiffness form, or modal-basis table forms. | `RACCORD` builds a transition line of doubled/tripled points from two or three input meshes, with an optional distance tolerance; it is separate from the fluid-interface model. `RIGI` documents model stiffness with an optional `NOER` result, an additional-stiffness form on selected nodes/DOFs, and modal/structure coupling forms based on modal bases and solution tables. | Implement mesh `RACCORD` independently; add `NOER` and the additional-stiffness branch to `RIGI` before attempting modal-basis stiffness forms. Explicitly refuse unsupported `RIGI` table forms instead of treating them as ordinary materials. |
| P1 | `LIQUIDE` / `POREUX` material names (`mate.notice`) | Accepted liquid parameters are `RHO`, `CSON`, `RORF`, `CREF`; accepted porous parameters are `YOUN`, `NU`, `COB`, `MOB`, `PERM`, `VISQ`. The interface/tube keyword for fluid geometry is not parsed. | `mate.notice` lists liquid density, reference density, sound speed, reference speed, length scale and gravity; porous media use skeleton elasticity plus `RHO`, thermal expansion/reference keys, Biot modulus/coefficient, permeability, fluid dynamic viscosity `VISC`, and pressure-temperature coupling; non-`LITU` coupling elements take a `LIQU` fluid-geometry keyword. The porous viscosity spelling is `VISC`, not `VISQ`. | Fix the porous viscosity name to `VISC` (keeping `VISQ` for elastic viscosity), add `LCAR`, `G` and the porous thermal/coupling keys with clear validation, and parse or reject `LIQU` explicitly. |
| P1 | `ENDOMMAGEMENT MAZARS` (`mode.notice`, `mate.notice`) | `MODE` accepts the `ENDOMMAGEMENT MAZARS` family; damage parameters are `KTR0` (plus our `EPSD0` alias), `ATRA`, `BTRA`, `ACOM`, `BCOM`, `BETA`. `ATRA`/`BTRA` must be non-negative, and `BETA` defaults to 1. | `mate.notice` lists Mazars parameters including `KTR0`, `ACOM`, `BCOM`, `ATRA`, `BTRA` and `BETA` (with a documented reference value 1.06), and describes two negative-`ATRA` traction branches: for -10 < `ATRA` < 0 an exponential law whose `BTRA` can be derived from the fracture energy and the element size; for `ATRA` < -10 a linear law where `BTRA` is the equivalent strain at which damage reaches 1. `LCAR` is not listed as a Mazars input. | Add the two negative-`ATRA` regimes rather than rejecting valid notice inputs; reconsider defaults versus required parameters against the notice; document `EPSD0` as an engine alias or drop it. |
| P1 | `THET`/`THETA` and `EPTH` (`thet.notice`, `epth.notice`) | `THET` is in the Rust `MISSING` list and resolves to the unavailable refusal. `EPTH` takes model, material, a `CHPOINT` temperature and an optional numeric reference temperature that defaults to 0; it does not accept a `MCHAML` temperature field, shell temperature components, or material `TREF`/`TALP` keys. | `thet.notice` documents `THET` as a stress-from-thermal-strain operator taking a model, material field and temperature field (nodal or element, with shell through-thickness temperature components). `epth.notice` documents `EPTH` as the thermal-strain operator from model, material and temperature field; reference temperature belongs to the material/characteristic data, not as an extra operator operand. | Implement `THET` or keep it explicitly unavailable without counting coverage. For `EPTH`, accept `CHPOINT` and `MCHAML` temperature forms and shell components, keep the already optional reference operand only as a marked extension, and add `TREF`/`TALP` material keys. |
| P1 | `SORT` (`sort.notice`) | Registered formats are `VTK`, `EXCE`, `AVS`, `MED` plus our own `GIBI` text form; there is no default standard geometry output. `AVS` ignores `SUIT` but rejects the `TEMP` number form; `EXCE` lacks `NCOL`, `DIGI` and `OBLI`. | `SORT` has a default geometry/object output (with `NOOP`) and documented formats `AVS`, `EXCE`, `ABAQ`, `MED`, `VTK`, `MAT`, `CHAI`, `FER`, `NAS`, `STL`. `AVS` has append and time-value options; `EXCE` has column/separator/digit/oblique options. | Prioritise the default geometry path, `AVS` `SUIT`/`TEMP`, and `EXCE` options; then add `STL`/`NAS`/`MAT`/`CHAI`/`FER`/`ABAQ` or explicit refusals. Stop presenting `GIBI` as an official format keyword. |
| P1 | `LIRE` (`lire.notice`) | `LIRE` exists only as an operator for `CSV` (with `SEPA` and optional file) and `MED`; the directive form is absent; `AVS`, `UNV`, `FEM`, `NAS`, `STL` are absent; CSV lacks `DEBU`, `FIN`, `COLO`, `LIGN`. | `lire.notice` documents both a reading directive (mesh or procedure from the configured unit) and operators for AVS, MED, UNV, FEM, NAS and CSV with range, separator, column and line options, plus a mesh form for STL. | Add the directive form and `AVS`/`STL` readers next; complete CSV range/column/line options; implement or explicitly refuse UNV/FEM/NAS rather than reporting an unknown or unrelated error. |
| P1 | `OPTI` (`opti.notice`) | 47 official option words exist. The engine implements 13, accepts 20 and ignores them, and rejects 14 (`ATTE`, `DONN`, `ECRA`, `GRAN`, `NAVI`, `NBP`, `NORM`, `OMBR`, `PETI`, `PLAC`, `POLI`, `PREC`, `RESO`, `SURV`). It adds `CONF`, `EPSI`, `FOLD` not in the notice. File options take only word paths, not logical-unit integers; `MODE` lacks `PLAN GENE`, `FOUR`, `UNID*`, `FREQ`; `ELEM` lacks `RAC2`, `RAC3`, `PR15`, `PY13`. | `opti.notice` defines general calculation, output, file, parallel and geometry options, including error policy, solver choice (`DIRECTE`/`ITERATIVE`), normalisation, precision, element list, coordinate/axisymmetry/Fourier/unidimensional modes, and logical-unit-or-filename file specifications. `SAUV` also accepts format/binary/size words before the target. | Add `RESO`, `PREC`, `NORM`, `ERRE` handling and the missing `MODE`/`ELEM` values first; accept logical-unit numbers and `SAUV` format/binary keywords; separate house `CONF`/`EPSI`/`FOLD` from the official option set. |
| P1 | `COQ2` and `VISQ`/`VISCO` (`mode.notice`, `mate.notice`, `coq2mas.notice`) | `COQ2` is selectable as a `SEG2` thin-shell formulation in 2D modes; the engine has no `FOUR` mode, no transverse shear for `COQ2`, and no `COQ2MAS` procedure. Elastic viscosity is the material parameter `VISQ`, used by `AMOR MO MAT` for Kelvin-Voigt damping; `POROUS` mistakenly also uses `VISQ`. | `mode.notice` lists `COQ2` on `SEG2` for plane stress/strain, axisymmetry and Fourier options; `mate.notice` defines `VISQ` as the elastic viscosity coefficient and uses `VISC` for fluid viscosity in porous/fluid data. `coq2mas.notice` documents a separate shell-to-volume meshing procedure, not the shell element itself. | Treat `COQ2MAS` as a distinct missing procedure; add `FOUR` support or a clear refusal for `COQ2`, and keep thin-shell limitation explicit. Keep `VISQ` for elastic viscosity, fix porous `VISC`, and state that viscoplastic/viscoelastic constitutive families documented in `mode.notice` are not implemented. |
| P2 | `DECONV` (`deconv.notice`) | No `DECONV` operator is registered (`procedures.DECONV` is `not_implemented`); the name currently errors as unknown. | `DECONV` is a soil-column deconvolution procedure taking a layered-soil table, base/soil meshes and model, direction word, surface accelerogram evolution, two Rayleigh frequencies, optional cutoff frequency, boundary type and optional control-point output table; it returns seismic load, absorbing boundary stiffness, deformation depth profile and derived time step/cutoff data. | Implement only after the exact operand order and output table indices are encoded in Wave 11 tests; keep the notice-derived signature separate from the absent `DECONV3D` variant. |
| P2 | `DYN_NL`, `PASAPAS` warm-start/restart, and `LIRE`/`SORT` broad formats | Engine supports analytical subsets, no restart/resume, no diffusion or thermal-mechanical coupling beyond its current path; no file-format breadth beyond the listed subsets. | Notices list wider procedure and file vocabularies (adaptive steps, diffusion keys, restart states, additional mesh/field formats). | Track as breadth work after the P0/P1 syntax collisions are fixed; add explicit unsupported diagnostics for each notice keyword family not yet implemented. |

## Done in Wave 11-A

The matrix above describes the engine before this wave. What changed since, with
the points where the notice left a choice:

- **`$`** is a plain character of names: the notices use it only that way
  (`$DOM`, `&AA$`), never as a comment or continuation mark.
- **Dispatch**: the 39 colliding names are refused; `DIAGNEG` is its own
  operator. It counts the negative eigenvalues of the matrix on the motions its
  conditions allow. Eigenvalues that round-off does not tell from zero are not
  counted, and a warning gives their number. The units of the conditions do not
  matter: `1.E15 'UX' A - 1.E15 'UX' B` is the same tie as with `1.`. `BLOQ MAXI`/`MINI`, harmonic and
  non-symmetric matrices are refused.
- **`ERRE 0`** raises nothing and the program goes on. `erre.notice` does not
  mention zero; this follows the use in the test scripts, which have
  instructions after it. It is not checked against Cast3M.
- **`VENV`**: one blank for an unset variable, as in `venv.notice`.
- **`*` and `/`** between a point and a number. The notice does not tell the
  density of the new point: it keeps that of the given one, as `PLUS` does.
  All three coordinates are scaled, whatever `DIME` is.
- **`DROI`** already had every form of its notice. The refused scripts chain
  mesh operators (`A DROI 1 B TRAN 4 V`): `DROI`, `CERC`, `REGL`, `COUT`,
  `TRAN`, `VOLU` and `ROTA` now stop at the next operator.
- **`ELIM`** can be assigned. The notice only has the directive; the result, its
  first operand once merged, is an extension. `ELIM P1 P2` merges both points at
  any distance. The distance is a `FLOTTANT`, as in the notice: an `ENTIER` is not
  read, and `ELIM` stops at the next operator too (`A ELIM B DROI 4 C`).
- **`OPTI`/`VALE`**: `RESO` selects the iterative solver of the operator `RESO`
  only. `PREC` is stored for `VALE`. `NORM` is checked and has no effect, since
  the solver always balances its matrix. `ERRE` accepts its four words, but
  `CONTROLE` and `IGNORE` do not keep an error from stopping the program. Each
  option without its full effect gives a warning. The words of `RESO`, `NORM`
  and `ERRE` are read in full or by their first four letters: `ITERBOGUS` is
  refused.

## Done in Wave 11-B

The matrix above records the engine before this wave. Since then:

- `THET` exists. `EPTH` also takes a `MCHAML` temperature, and both take the
  reference from `TALP`, else `TREF`. `TINF`/`TSUP` of shells are refused, and
  `PASAPAS` refuses a material `TREF`.
- `MODE`: `ELASTIQUE ISOTROPE` is the default of `MECANIQUE`, and
  `LIQUIDE MECANIQUE` is read.
- `POREUX` takes `VISC`; `VISQ` is still read there.
- Mazars takes the two negative-`ATRA` laws.
- `MANU CHML` and `MANU RIGI` (from `LISTREEL`) exist. `ANTI`/`QUEL` matrices that
  are not symmetric are built but refused by the linear solvers.

## Done in Wave 10-A

Merged after Waves 11-A and 11-B; details and limits are in
[`deconv.md`](deconv.md).

- `DECONV` and `SPO` exist. `DECONV3D` does not, and the four-letter rule does
  not send it to `DECONV`.
- `OPTI MODE FOUR n` exists for isotropic elastic solids only; `COQ2` is refused
  there.
- `TRAN` takes `LIGNE` to draw the line swept by a point.

## Done in Wave 11-C

Mesh operators, with the points where the notices left a choice. None of it is
checked against Cast3M: the oracle is still `BLOCKED`.

- **`VOLU`** between two surfaces, with a count or densities, and from or towards a
  volume. The elements of both surfaces must be listed in the same order: no other
  match is searched. An element whose Jacobian changes sign anywhere is refused (a
  proof on its Bernstein coefficients, not a sample), and so are neighbours that
  turn opposite ways. Surfaces that share an axis, whose elements are meant to be
  flattened by `ELIM` and `REGE`, are refused, as `VOLU ROTA` does. A volume goes on
  outside itself only: the new elements must share its faces one for one (no
  tetrahedra on `CUB8`), lie on the other side of them, and enter none of its
  elements. Curved elements are compared as their shape functions make them, not as
  their nodes alone would. Overlaps less deep than some 1e-6 of an element may pass.
  Far from zero, faces are first drawn in by the rounding of the coordinates, without
  which closed rings there would be refused. An overlap may then pass if no ball wider
  than about two last digits of the coordinates fits in it (four, if they are large on
  all three axes), or than the lesser of seven digits and 1/128 of the element. At
  1e14 the last digit is 1/64: for elements of size 1, a wedge 0.075 wide and 0.04
  deep may pass, or 0.1 wide and 0.05 deep with three large coordinates. There too, a
  ring closed by three sweeps or more, each of which rounds anew, is refused at times.
  Not done: the inside of an envelope (done since, in Wave 16-A), thickness, `GENE`,
  `PROG`, grids given with their corners.
- **`FACE`**: 1 is the surface `VOLU` started from, 2 the one it ended on, 3 all the
  others in one mesh, outward. Without a number it gives the three. The faces
  belong to the result of `VOLU`: they follow a move, not an `ET` or a `CHAN`.
- **`CHAN 'QUAF'`** gives `SEG3`, `TRI7`, `QUA9`, `TE15`, `PY19`, `PR21` and `CU27`;
  `'QUAD'` now gives `PR15` and `PY13` too. Middles, face centres and cell centres are
  the points of the shape functions, and are shared between neighbours. A script of
  the external suite checks that `INVE` and `ORIE` commute with these conversions,
  and its solids and surfaces pass. The order of the face centres inside an element
  (the order of its faces, then the cell) is ours.
- **No finite element** stands on `PR15`, `PY13`, the `QUAF` elements or the joints:
  `MODE` refuses them by name. `SORT MED` refuses them too. `SORT VTK` leaves the
  centres of `TE15`, `PY19` and `PR21` and the middles of `LIA8` out of the cells,
  with a warning.
- **`CERC`**: `PASS`, `ROTA` (with `ELIM` for a closed circle), and lines at the start,
  at the end or to be closed. The notice gives no tolerance on the radius. The scripts
  have ends up to 9.4e-4 apart in relative distance: up to 1e-3 is accepted, the radius
  going evenly from one to the other, with a warning above 1e-6. An arc with a chord
  over half a turn or more is refused: a full circle takes 3 `SEG2` or 2 `SEG3`.
- **`TRAN`** takes a line in several parts, or whose segments do not all run the same
  way. Its elements are now checked like those of `REGL`, and a line that folds back
  onto itself is refused in space as in the plane. A branching line is refused.
- **`ELEM 'COMP'`** on a closed line follows it from the first point to the second.
  It used to cut the line at its first node, and could go the long way round, which
  made `TRAN` fail. 36 of the 37 such calls that the scripts reach give the shorter way.
- **`RACC`** joins lines (`RAC2`, `RAC3`). The notices give surfaces to another
  operator, **`LIAI`** (`LIA3`, `LIA4`, `LIA6`, `LIA8`), added with it. Each element takes
  the nearest one across, both ways; those left alone are counted in a warning. The
  default distance is a tenth of the density. Three meshes (porous joints), collapsed
  elements and facing elements that share a node are refused.
- **`OPTI ELEM`** `PRI6` and `PR15` now give triangles to the surface operators.

On the 1,545 external scripts, one more runs to its end (`ortho-cu20`) and none
fewer. The others stop further on, mostly at models, not at these operators.

## Done in Wave 13-A

Seven operators, checked against their notices, and forms of three others. Nothing
here was compared with a run of Cast3M: the tests are analytical.

- **`VARI`** gives a law `y(x)` at each value of a `CHPOINT`, or of a `CHPOINT` or
  `MCHAML` with its model at the points of `NOEUD`, `GRAVITE`, `RIGIDITE` (the default)
  or `STRESSES`. A number, a `LISTREEL` and a `MCHAML` without its model are extensions
  of ours. The notice is silent about what lies outside the law: the value at the
  nearest end is taken, as `IPOL` does, with a warning. It is silent too about the order
  of the abscissas: a strictly decreasing law is accepted because `ipol.notice` allows
  increasing or decreasing abscissas for the same interpolation. Abscissas that do neither, laws of several curves and values that are not finite are refused.
  `NUAG`, `LEXT`, the water tables and the points of `MASSE` are refused by name.
  `VARIHC` and `VARIHCSU`, which `VARI` would have caught, are in the refused list.
- **`MATE`**: its notice has the parameters by their short names only. `YOUNG`, `ALPHA`
  and `VISCO`, which scripts write, stand for `YOUN`, `ALPH` and `VISC` through a closed
  list; any other spelling (`YOUNBOGUS`) is refused, and `DIRE` no longer takes any word
  that starts so. `VISC` itself is still unknown to every model but the porous ones.
- **`VIDE`** creates the empty types of the notice, with subtypes, counts and `'TABU'`,
  and tests an object. `ANNOTATI`, `LISTOBJE`, complex evolutions and the
  subtypes of `RIGIDITE` this engine lacks are refused. `ET` with an empty object of no
  nature keeps that of the other operand. A test runs nearly every operator on every empty
  type.
- **`MESU`** measures along the true shape of the elements, middle nodes included, and
  gives the area in a closed line, the volume in a closed surface and the map of
  `'DENS'`. Points, mixed dimensions, null measures, open or multiple outlines and
  shells are refused. Curved surfaces are cut until the Gauss rule changes by less than
  1e-10 of the area, ten times at most. A line that crosses itself is not detected.
- **`DEPL`** moves the nodes in place by `PLUS`, `MOIN`, `TOUR` (vector, angle or
  `CHPOINT`), `HOMO`, `AFFI`, `SYME`, `PROJ`, `COOR`, `MILI` and `DEDU`. Every new place
  is known and finite before a node moves. A node that the `CHPOINT` leaves out stays,
  as four external scripts need. `PROJ` takes the nearest intersection; `TORI`
  and `BARS` are refused, and so is `DEDU` on 2 to `DIME` points, for which the affine map
  is not unique. A reflection turns the elements inside out, as connectivities do not
  change: a warning says so. Assigned, as scripts do, it gives its object.
- **`FORME`** saves, updates and restores the coordinates, and always gives the resulting
  configuration. Nodes created after a snapshot, or that the field does not hold, stay.
  Refreshing local frames (`MODELE` and `MCHAML`) is refused. The object has the type
  name of Cast3M, `CONFIGUR`, which our `OPTI 'CONF'` snapshot had already taken: they
  are two kinds of object, saved under different tags, and each operator refuses the
  other's.
- **`TASS`** gives new numbers to the nodes in use, those of its mesh first, and the
  mesh of points that brings the former numbers back. Only the numbers of `NOEU` and
  `LIST` change: no memory is freed, the numbering is not optimised as the notice says,
  and messages of the solvers keep the rank of creation.
- **`BRUI`** draws `GAUS`, `UNIF`, `EXPO` and `POIS` values into a `LISTREEL`, an
  `EVOLUTIO`, a `CHPOINT` or a `LISTENTI`. The last integer skips that many terms from
  the start of the generator, as in the notice. The generator is ours, so the values are
  not those of Cast3M. The notice has no `MCHAML` result: one is refused. The amplitude
  of `UNIF` is read as the largest distance to the mean.
- **`NOMC`** already had its form with one name. The scripts that failed there had an
  unknown `BRUI` as operand.
- **`PROG`** takes the sign of a repetition between quotes, `PAS ... GEOM`, `LINE`, `EXPO`,
  `LOGA`, `TABL`, and an inner `PROG` for the values of a function. With `GEOM`, a step
  that is null, too long or the wrong way gives the two bounds, as `prog.notice` says of an
  incoherent `PAS`. Stricter than that text, steps that shrink too fast to reach the last
  value are refused, and so are values that are not finite.

## Done in Wave 15-B

- **`MODE ... DIFFUSION`**: Fick's law, isotropic or orthotropic, with `INCO` names,
  `KD`/`KD1..3`/`CDIF`, on the solid elements of `THERMIQUE` and `BARR`. `COND`, `CAPA`,
  `FLUX`, `SOUR`, `GRAD`, `BLOQ`/`DEPI` and `SAUV`/`REST` follow the species.
- **`PASAPAS`**: `BLOCAGES_DIFFUSIONS`, `CONCENTRATIONS`, `REACTIONS_DIFFUSIONS`, loads
  `CIMP` and `QCO`, steady or transient, alone or beside `THERMIQUE`.
- **Refused by name**: `ANISOTROPE`, `ADVECTION`, shells, joints, laws that vary with a
  field, and any coupling with `MECANIQUE`.

See `docs/diffusion.md`. The evidence is analytical (`corpus/diffusion/`); the 18
external scripts stopped by this formulation were not run again.

## Done in Wave 15-A

None of it is checked against Cast3M: the oracle is still `BLOCKED`.

- **`PREC`** is its own operator: `PREC model material F1 (table) (mesh | point)
  (initial stresses)`, on `BARR` models over `SEG2`. Each connected line is a
  cable. It returns an `MCHAML` of subtype `CONTRAINTES` with `EFFX`, the force
  our bar operators read, and `SMXX`, that force over `SECT` (our addition).
- Choices where the notice says nothing:
  - Without a loss table nothing is lost. With one, the keys left out take the
    values of the notice, so friction and relaxation act.
  - Without a support mesh or point, `F1` is applied at the last point of each
    line, in its mesh order.
  - The relaxation is the final one of BPEL 91,
    `0.06 RH10 (sigma / FPRG - RMU0) sigma`, on the stress left by friction and
    draw-in, nothing below `RMU0`. It is taken on the mean force of each element.
  - Initial stresses are added to the result, with a warning. `PRE0` must hold
    finite `EFFX` and `SMXX` with `SMXX = EFFX / SECT` of `MATARM`: a field does
    not record its model and material, so another section is refused but another
    material of the same section is not detected.
  - A draw-in that reaches the elastic elongation of the cable (`F1 L / (E S)`
    without friction) is refused rather than left at zero tension.
  - With `RH10` above zero, a stress above `FPRG` before relaxation is refused.
  - A force or stress beyond `f64`, or a friction exponent that overflows, is a
    `VALEUR` error.
  - Every cable is checked first, with or without a loss table: segments of no
    length, and angles of 90 degrees or more, are refused.
- Refused as `NON DISPONIBLE`: other formulations or elements, table keys not
  in the notice, `SECT` that varies inside an element, a draw-in with `YOUN*SECT`
  that varies along a cable or that goes past the zone of its anchorage when
  both ends are stressed. `ARMATURE` and `MARR` are still refused by `MODE`.
- **`PRECONT`** keeps its syntax and results. It is an engine extension.
- **`CHAR`** reads `LIBRE`/`LIE` (default `LIE`) and series of fields in time as two tables or a `LISTREEL` with a
  `LISTCHPO` (linear between instants, constant outside; `DIME` of the result
  counts one load per instant). The general `LISTOBJE` form is read for
  `LISTCHPO` only. The evolution of one field is optional in the notice and still
  required here: `corpus/wave8-ops-procs/neg_char_sans_evolution` expects the
  refusal.
- A nodal load on the structure moves with its node, direction unchanged: that
  is what `PASAPAS` did and still does for `LIE`, and `LIBRE` on the nodes of the
  model is, in small displacements (`GRANDS_DEPLACEMENTS = FAUX`), the same
  load: reference and deformed configurations coincide. With
  `GRANDS_DEPLACEMENTS = VRAI` any `LIBRE` load is refused, since projecting it
  onto the deformed structure is not done. Imposed values (`DIMP`, `TIMP`, `CIMP`)
  take `LIBRE` under the same limit. `LIBRE` elsewhere, `DYNE` with `LIBRE`,
  `TRAN`/`ROTA`/`TRAJ`, `MCHAML` loads and `MODE`/`MATE`/`MAIL`/`RIGI` loadings are
  refused. `SAUV`/`REST` keep the flag; files without `LIBRE` are written as before.
- **`PSUI`/`FSUI`** keep working, without a warning. They are engine extensions
  for loads whose direction turns with the structure, and refuse `LIBRE`.

## Done in Wave 16-B

None of it is checked against Cast3M: the oracle is still `BLOCKED`.

- **`PASAPAS`** writes `REACTIONS_THERMIQUES` at every saved step of a run with a
  thermal model, alone or beside a structure or species: the nodal `Q` that
  `BLOCAGES_THERMIQUES` bring, positive when heat enters. It is zero at step 0 and,
  with `RELAXATION_THETA` below 1, the mean power over the step, which closes the
  theta balance. Tests assemble that balance by hand to `1e-12`.
- **`EVOL`** takes a colour before the option only; any other word there is
  refused. A colour stays with its curve through `ET`, `COUL`, `DESS` and
  `SAUV`/`REST` (tag `EC`; curves without a colour are still written as `EV`).
  Curves inside a `CHARGEMENT` or a material lose it when saved.
  - `CHPO` without a component gives one curve for each component on the line.
  - `TEMP` is new: a `PASAPAS` table or a `LISTCHPO` with a `LISTREEL`, optional
    steps, components, points or a mesh. Our choices: curves go component by
    component, then point by point, and a list of colours must have one a curve.
    The Gauss point form and `DYNAMIC`/`EXEC` tables are refused.
  - `COMP`, `SOLU`, `RECO` and `PJBA` are refused by name. `MANU` still does not
    interpret `TYPE`, `LEGE`, `STYL`, `MARQ` and `TAIL`.
- **`VECT`** reads component names (words or a `LISTMOTS`) or `DEPL`/`FORC`, then a
  colour. A written component must exist on the field, and there is at most one an
  axis. A negative factor makes arrows end at the nodes. Without a factor the
  longest arrow is a tenth of the box of the points (our choice; it was 1 before).
  The `MCHAML` forms are refused.
- The 31 colours of the 2026 palette are known to every operator that takes one.

## Done in Wave 16-A

`VOLU` of one closed surface, and an audit of `SURF`. Checked against the two
notices and analytically; nothing was compared with a run of Cast3M.

- **Syntax.** `GEO = SURF1 VOLU ('VERB') ;` (either word order). The notice gives
  no element keyword and no density there: `'TET4'`, `'TE10'`, numbers, points,
  `GENE` and `PROG` are refused by name. `OPTI ELEM` chooses the result: `TE10`
  gives TE10, `TET4` or a surface element gives TET4 (TE10 from a TRI6 envelope),
  and any other solid element is refused. `'VERB'` reports the counts.
- **Envelope.** TRI3, QUA4 or TRI6 in `OPTI DIME 3`. It must be closed, manifold
  (two faces at each edge, one fan at each node), orientable, in one piece, free
  of self-intersection and of coincident nodes, and enclose a volume. Faces need
  not be oriented alike. Quadrangles must be flat, to 1e-9 of the size of the
  envelope and never more than 1e-6 of their shortest side, wherever the mesh is;
  so far from the origin that the spacing of the stored coordinates exceeds a
  sixteenth of that side, they are refused (`MAILLAGE`). They are cut by their
  shorter inner diagonal, so `ENVE` of the result then gives twice as many
  triangles.
- **Algorithm.** An advancing front: each face takes the node that a Delaunay
  mesh would give it, among the surface nodes and a jittered centred cubic lattice
  spaced like the surface; a part that one point sees is closed on that point; a
  node is added where a face finds none. On failure other lattices are tried. The
  result is then proved: every tetrahedron of positive volume, and faces that
  cancel in pairs except those of the envelope. That implies no overlap and no
  hole, so a bad choice can only end in a refusal.
- **TE10** shares its mid-side nodes between neighbours and keeps those of a TRI6
  envelope; an element turned back by the curvature is refused, and so is a curved
  envelope that crosses itself. With positive Jacobians, two TE10 can only share
  volume where the curved boundary crosses itself, so the TE10 that carry the
  boundary are compared two by two by the quadratic test of the volume
  continuation, on the nodes as stored. A pair whose curved boundary faces are
  proven apart is not cut: they lie on either side of a plane, or, across a common
  edge, both project one to one. A pair the test cannot settle within its budget
  is `NON DISPONIBLE`, not reported as a crossing.
- **Limits.** At most 5,000 triangles; a mesh near that size takes tens of
  seconds. Success is not guaranteed for every valid polyhedron: the filling may
  give up (`NON DISPONIBLE`). No refinement or size control: interior nodes follow
  the surface spacing and elements may be thin. Shells with cavities (two
  surfaces) are refused. Curved TRI6 walls that only touch, or enter each other
  by about 1e-6 of an element or less, may pass, and two faces of one TE10 are not
  compared with each other. A coarse, strongly curved envelope whose faces are
  not proven apart can take some seconds to check, or be `NON DISPONIBLE`. The corner triangles of a TRI6 envelope must not cross either,
  even where the curved faces do not. The mesh is not that of Cast3M.
- **`SURF`.** Fixed: a contour with a straight side cut in several segments, not
  parallel to an axis, could be refused as crossed because of rounding (a tilted
  triangle was enough). Holes, `SPHERIQUE`, `CYLINDRIQUE`, `CONIQUE`, `TORIQUE`,
  `POLYNOME`, a `CHPOINT` of sizes and the planeity criterion of `'PLAN'` are now
  refused as `NON DISPONIBLE`. It still gives triangles only (`QUA4` gives TRI3,
  `QUA8` gives TRI6), which the notice allows as part of a mixed mesh.

## Done in Wave 17-B

- **`REDU` of a `RIGIDITE`** keeps the element matrices of the elements of the
  mesh (matched by nodes in order), with their multiplier and subtype, and the
  `BLOQ`/`RELA` conditions whose unknowns all lie on its nodes. A condition
  reaching outside is left out whole. Unsymmetric terms stay, so the solvers
  still refuse them. Other second operands and a mesh sharing nothing are refused.
  `corpus/wave8-ops-procs/neg_redu_rigidite.dgibi` predates this and is unchanged:
  its case now claims acceptance only.
- **`DEFO` with `VECTEUR`**: `ET` of two vectors, several vector operands of
  `TRAC` and `SAUV`/`REST` already worked. What was missing is `DEFO` taking
  `VECTEUR` operands: the arrows start at the moved nodes, and `SAUV`/`REST`
  keeps them (a `DEFORME` without arrows is written as before).
- **`COQ2`** is unchanged: a thin shell (`MINCE`), as `mode.notice` classes it,
  without transverse shear.

None of it is checked against Cast3M: the oracle is still `BLOCKED`.

## Done in Wave 17-C

- **`TEMPS 'NOEC'`** gives a TABLE: `DEPART` and `APPEL` (`HORL`, `CPU`, integer
  milliseconds since the start or the last `'ZERO'`, and since the last `TEMPS`
  call, both up to the same reading of the clocks) and `OPERATEURS`,
  indexed by operator, with `APPE` (integer calls) and `HORL` (real
  milliseconds) since `'ZERO'`. These index names are ours.
- **`TEMPS 'IMPR'`** prints calls and elapsed time by operator; `'HORL'` or
  `'APPE'` keeps one column, in increasing order. `TEMPS` alone now prints the
  processor time after the elapsed time, where the system counts it.
- **Refused as `NON DISPONIBLE`:** `'PLAC'` and `'SGAC'` (memory segments),
  and, under `'IMPR'`, `'CPU'`, `'PROC'`, `'BOUC'`, `'MAXI'`, `'SOMM'` and
  `'EFFI'` (not measured). So is any other word, `'ELAP'` included: the notice
  has no such option.
- **Known gaps:** `TEMPS 'HORL'` still gives seconds since 1970, where
  `temp.notice` asks for milliseconds since `'ZERO'`, because the pinned case
  `temps_monotone` requires the date. `TEMPS` alone counts from `'ZERO'`, not
  from the previous call.
- **`SURF` with holes:** the manifest of `corpus/wave8-ops-procs` now expects
  `NON DISPONIBLE` for `neg_surf_trou`, as Wave 16-A made it.

## Done in Wave 17-A

- **`MODE ... VISCOPLASTIQUE`** takes `PARFAIT` and `CHABOCHE`, with the `MATE`
  names and internal variables of the notice, in quasi-static `PASAPAS`. See
  `viscoplasticity.md`.
- Every other law of the group, and `VISCO_EXTERNE`, is refused by its full name.
- Reading choice: the notice writes the flow of `PARFAIT` without the factor `3/2`
  that it gives for `CHABOCHE`. The engine uses it in both, so that the uniaxial
  rate is `((s - SIGY)/K)^N`. Only a Cast3M run can settle this.
- `neg_chaboche` of `corpus/viscoelasticity` expected the refusal of a law now
  available. Its bytes are unchanged, and it is `ACCEPTANCE_ONLY`: it has to run.

## Wave 11 alignment queue

1. **Stop wrong dispatch first.** Done: `PREC` is split from `PRECONT` (15-A),
   `DIAGNEG` and the 41 colliding names (11-A, 13-A).
2. **Quarantine house names and extensions.** `CONFIGUR`/`OPTI CONF`,
   `DYN_NL`, `GIBI`, and `POROUS VISQ` must not masquerade as 2026 names. Rename
   or explicitly mark them as engine extensions; make the notice spelling take
   priority. `PSUI`/`FSUI` and `PRECONT` are documented as extensions (15-A).
3. **Align existing operator contracts.** `POD`, `DYNE`, `PRES`, `SORT` and
   `LIRE` already have real work behind them; add their notice keywords/result
   shapes and remove extra operands that conflict. `CHAR` still lacks the default
   constant evolution, `MCHAML` loads, the moving forms `TRAN`/`ROTA`/`TRAJ`, the `MAIL`/`MODE`/`RIGI`
   loadings and the carrying of an off-structure `LIBRE` load onto the structure.
4. **Align model/material vocabulary.** Add the official fluid/porous element
   aliases, the `ARMATURE`/`MARR` bar formulations of `PREC` and the missing
   `LIQUIDE`/`POREUX` keys. The coupled-formulation order, porous `VISC` and the
   negative-`ATRA` regimes are done.
5. **Then widen coverage.** Implement the
   notice-listed `RIGI`/`OPTI` branches, then the remaining `SORT`/`LIRE`
   formats and `PASAPAS` keys as separate verified units. Keep every new
   syntax case analytical or oracle-gated; do not award compatibility credit
   from notice-name matching alone.

## Verification

Run from the repository root:

```bash
python3 -B -m unittest discover inventory/notices-2026
python3 inventory/summarize.py --check-md
python3 report/build.py --check
```

The notice metadata build checks `SHA256SUMS`, `inventory.json`, every notice
body digest and the Rust dispatch source; tests reject edited manifests,
missing files, changed coverage inputs and copied notice text. The oracle
remains `BLOCKED`, so every entry in this audit is a clean-room specification
gap/alignment note, not a numerical validation result.

## Wave 19-B: `HOMO`, `CER3`, `SYMT`, `POSI`, `INTG` of curves, `RIGIDITE * CHPOINT`

Written from the notices `homo`, `cer3`, `symt`, `posi` and `intg`; no Cast3M
run, so these are not compatibility results. Tests:
`crates/gibiane-interp/tests/wave19b.rs` and one program in
`crates/gibiane-cli/tests/cli.rs`.

| Capability | Accepted | Choices and limits |
| --- | --- | --- |
| `GEO1 = GEO2 HOMO RAPP1 POIN1` | Points or meshes, several at once, sharing their nodes. Prefix order too. | Ratio 0 refused. In 3D a negative ratio reverses surface and volume elements, as `SYME` does, and drops their sides. Densities are not scaled. Each coordinate is rounded once from its exact value. |
| `CER3 (N1) P1 P2 P3 ('DINI' d) ('DFIN' d)` | 2D and 3D, `SEG2` or `SEG3`, a line for P1 or P3 as `CERC` takes it. | Same circle and grading as `CERC 'PASS'`, whose errors it reports. P1 = P3 (a full turn) is refused, and so are points aligned but for the rounding of their coordinates. Nodes are placed from the chord, so a nearly straight arc keeps its rise. |
| `SYMT ('DEPL') ('ROTA') P1 P2 (P3) GEO1 (FLOT1)` | Line in 2D, plane in 3D; `FLOT1` defaults to a tenth of the density. The distance is compared with it exactly. | In `AXIS` and `FOUR` the given line is applied to `UR`, `UZ`; only lines along or across the axis are true symmetries. `'ROTA'` is refused in `FOUR`. |
| `POSI item 'DANS' list (FLOT1 \| 'NOCA') ('TOUS')` | Every form of the notice: integers, reals, words, characters of a word, points of a `POI1` mesh, and lists of items. | Without `FLOT1`, reals match within `4 eps` relative: the notice does not give the factor. In a word, blanks are characters; at the end of an item of a `LISTMOTS` they are ignored, as by `EGA`. |
| `INTG EVOL1 ('ABS') ('BORN' a b \| 'INDI' i j)` | Scalars or lists of bounds; `NUAGE` for several curves over several intervals. | `'ABS'` integrates `\|y\|` exactly over each segment, zero crossings included. A bound outside the abscissas keeps the end value, with a warning. `'BORN'` needs monotonic abscissas. The integral is rounded once from its exact value; beyond 16 zero crossings, each keeps 192 binary digits before the sum. |
| `K * U` and `U * K` | Any `RIGIDITE`, conditions and multipliers (`LX` to `FLX`) included. | Unknowns absent from `U` count as zero. Rows are summed in twice the working precision, exactly when their terms nearly cancel or when a product overflows or underflows. |

With `K` the elements and `C` the conditions, `(K ET C) * U` gives the loads,
`K * U` the loads plus reactions, and `C * U` minus the reactions on the
unknowns. The `mult` notice describes the integer test `MULT`, not this product;
`chan.notice` shows the `CHPOINT * RIGIDITE` order. `MULT` itself is not added.

## Done in Wave 19-C

Each item is checked by analytical tests in
`crates/gibiane-interp/tests/wave19c.rs`; none is compared with Cast3M.

- **`ENTI`** takes `TRONCATURE` (default), `INFERIEUR`, `SUPERIEUR` and `PROCHE`
  (halves away from zero), on `FLOTTANT`, `LISTREEL`, `CHPOINT`, `MOT` and
  `LISTMOTS`. The result must be an `ENTIER` of 64 bits, also in a `CHPOINT`,
  whose values stay doubles.
- **`ECRO 'HPP' | 'TOTAL' | 'REACTUALISE'`** returns the hardening curve and the
  Young modulus. The notice gives no formula: the code uses `(e, s)` for `HPP`,
  `(ln(1+e), s(1+e))` for `REACTUALISE` (constant volume) and
  `(e + e^2/2, s/(1+e))` for `TOTAL`, with a plastic strain of strain less
  stress over `E`, set to zero at the elastic limit. In the last two modes this
  drops a second-order term at that point. Strain and plastic strain must
  increase strictly. `MATE 'ECRO'`, which would take the curve, is not done.
- **`PAVE`** fills six structured faces, all `QUA4` or all `QUA8`, with `CUB8` or
  `CU20` by transfinite interpolation. Faces go in opposite pairs and share the
  nodes of their edges; they may be described from any corner. It refuses
  elements whose Jacobian changes sign, but does not look for two cells that
  overlap. The result has no `FACE` memory.
- **Surfaces under `OPTI ELEM TET4`, `PYR5` or `PY13`** are now made, of `QUA4`
  or `QUA8`. `PRI6`, `PR15` and `TE10` keep giving triangles, as before.
- **`OPTI INCO`** takes the primal and dual names, two `MOT` or two `LISTMOTS`
  of one length, and warns that they have no effect. A single name is now
  refused. That this is the form the 2026 scripts use is inferred from the
  notice and our diagnostic, not read from them.
- **`CHAN CHAM CHPOINT MAILLAGE`** builds the field at the nodes of the elements,
  and **`CHAN SURFACE`** gives every facet of the solids once.
  `CHAN` conversions such as `QUA8` to `TRI6` or `CU27` to `TET4` are still
  refused.

## Done in Wave 19-A (2026-12-25)

- **`SORET`** (dispatched as `SORE`): `RIG1 = SORET MODEL MAT K H`, for
  `THERMIQUE CONDUCTION` and `DIFFUSION FICK`, isotropic or orthotropic, on every
  element and mode that `COND` takes. The flux is `J = -D K grad(H) C`, and the matrix
  adds to that of `COND`. The first `MCHAML` is the material, the second the
  multiplier `K`, of one component. Of a potential with several components the first
  is used, with a warning.
- **Unsymmetric systems:** `RESO` used to keep the symmetric part of a computed
  matrix. It now factorises an unsymmetric one by a sparse LU with pivoting and
  refinement; `RESO ITER` and `KRES` use GMRES. Conjugate gradients, unilateral
  conditions, `VIBR`, `DIAGNEG` and the harmonic and time analyses refuse such a
  matrix instead of using half of it. Unsymmetric matrices given through `MANU` stay
  refused as before.
- **`MODE ... FLUAGE NORTON`**: `AF1`, `AF2`, `AF3`, `SMAX` in `MATE`, quasi-static
  `PASAPAS`, bars, plane stress, plane strain, axisymmetry and solids; `SAUV`/`REST`
  (code 11). The step is implicit and its tangent is the derivative of the discrete
  stress.
- Reading choices, which only a Cast3M run can settle:
  - `AF1 s^AF2 t^AF3` is the creep **strain** under a constant stress, not its rate, and
    the law hardens by the strain. A rate `a s^n t^m` is therefore `AF3 = m + 1`,
    `AF1 = a/(m + 1)`, and `AF3 <= 0` is refused.
  - `SMAX`, a reference stress, is required and checked, but this scheme does not need
    it: it changes no result.
  - `EPSE` holds the cumulated creep strain, as for the other laws of the engine.
- **Limits of `SORET`:** no upwinding, so the solution oscillates when `K |grad H| h / 2`
  exceeds 1 (`so_still_above_two` shows it). Steady only: `PASAPAS` does not assemble
  this matrix, and `MODE DIFFUSION SORET` is still refused. No `PHASE` model.
- **Limits of `NORTON`:** first order in time under a varying stress, exact under a
  constant one. For `AF3 < 1` the first instants of a relaxation need small steps. Refused:
  beams, shells, `FOUR`, porous media, `DYNAMIQUE`, `GRANDS_DEPLACEMENTS`, `KTAN`, an
  initial state, orthotropy, parameters that vary with the temperature, and every
  other creep law.
- **Uniform potential:** the slope of `H` is taken from its differences with the first
  node of each element. A uniform `H`, however large, gives a matrix of exact zeros,
  and `COND` plus it stays symmetric.
- **Creep far beyond the elastic strain:** with `NORTON` in `AXIS`, `PLAN DEFO` and
  solids, the pressure is the bulk modulus `B` times a trace of strains that nearly
  cancel, as creep keeps the volume. Its rounding, relative to the stress, is about
  `1.1e-16 B p / s`, for a creep strain `p` under the stress `s`, whatever the load.
  Once that exceeds `PRECISION`, displacements in double precision cannot show the
  balance asked for, and `PASAPAS` says `pas de convergence`. On the unit ring and cube
  with `E = 1000`, `NU = 0.3`, `AF2 = AF3 = 1` and 8 s, `PRECISION = 1e-10` is reached
  at `AF1 = 100` and refused at `AF1 = 1000`; `1e-6` is reached at `1e6` and refused at
  `1e8`. At `AF1 = 1e10` the rounding is 0.7 % of the stress. The tolerance is not
  relaxed: only another formulation (mixed displacement and pressure) would lift this.
  Bars and plane stress, where the thickness is free, are not concerned.
- `neg_fluage_norton` of `corpus/viscoelasticity` expected the refusal of a law now
  available. It is `ACCEPTANCE_ONLY` there, its bytes unchanged; the archived evidence
  of that corpus still shows the former refusal.
- Evidence: `corpus/soret-norton`, against closed forms or the exact solution of the
  discrete equations. The oracle is `BLOCKED` (exit 77) on every case: nothing here
  shows agreement with Cast3M.

## Done in Wave 20-A

`OPTI MODE PLAN GENE` (generalized plane strain) is no longer refused. The full
description, the formulas and the limits are in [`plan-gene.md`](plan-gene.md).
It is checked by closed forms in `corpus/plan-gene/` and
`crates/gibiane-interp/tests/plan_gene.rs`; none is compared with Cast3M.

| Form | What works | Choices and limits |
| --- | --- | --- |
| `OPTI MODE PLAN GENE (P1)` | Accepted in dimension 2. `P1` serves the models that give no point. | The notice gives `P1` in one of its two languages only; both forms are taken. |
| `MODE ... 'DPGE' P1` | `ELASTIQUE` (isotropic, orthotropic) and `PLASTIQUE` on `TRI3`, `QUA4`, `TRI6`, `QUA8`. | `P1` need not belong to the mesh. No point is an error. `POI1`, `COQ2`, `Q4RI`, `Q8RI` and polygons, which the notice allows, are refused. |
| `UZ`, `RX`, `RY` at `P1` | `BLOQ`, `DEPI`, `RELA`, `RESO`, `REAC`; duals `FZ`, `MX`, `MY` by `FORC` and `MOME`. | `EPZZ = UZ + (y - y0) RX - (x - x0) RY`. **The notices do not give the signs of `RX` and `RY`**: these follow the right-hand rule, so that `MX` and `MY` are moments about X and Y. |
| `RIGI`, `KTAN`, `EPSI`, `SIGM`, `BSIG`, `EPTH`, `THET`, `PASAPAS` | Small displacements, quasi-static, with thermal strains. | `MASS`, `AMOR` of a model, `KSIG`, `GRAD`, `GRANDS_DEPLACEMENTS`, damage, creep, viscoplasticity and porous media are refused. The `mass` notice lists no unknown for this mode. |
| `SAUV`, `REST` | Models, matrices and options keep their support point. | Files that do not use the mode are written as before. |

## Done in Wave 20-C (2026-12-25)

Checked by `crates/gibiane-interp/tests/wave20c.rs`, unit tests in `gibiane-fem`
and one CLI program, against closed forms or the same run with constants. Nothing
is compared with Cast3M.

- **`YOUN`, `NU`, `ALPH` as `EVOLUTIO` of `T`** (`mate.notice` allows an
  `EVOLUTION` value) on bars and isotropic solids, elastic, plastic,
  viscoplastic and `FLUAGE NORTON`. Each table is read at the temperature of
  every stiffness point, linear between its points (rounded once) and flat
  outside them. A constant table is a number, anywhere.
- **Where the temperature comes from:** `PASAPAS` takes it at each time from the
  thermal model, else from `CHARGEMENT 'T'`, else from `TEMPERATURES . 0`.
  `EPTH` and `THET` use their own. `RIGI`, `SIGM` and the others take no
  temperature and refuse a table that is not constant: build the material first
  with `VARI 'NUAG' model temperature material`.
- **Secant expansion:** `a(T) (T - TALP) - a(Tref) (Tref - TALP)`. Without
  `TALP`, `PASAPAS` takes `TALP = Tref`; `EPTH` keeps its reference (`TALP`,
  else `TREF`, else 0). This default is our choice, not the notice's.
- **`TINI`** (thermal models, as `mate.notice` lists it) starts `PASAPAS` when
  `TEMPERATURES . 0` is absent, and is then also the stress-free temperature
  without `TALPHA_REFERENCE`. `TEMPERATURES . 0` wins. Two values at one node,
  or thermal nodes without one, are refused. It is read per element or per node.
- **`ECRO`** is the keyword `mate.notice` gives for isotropic hardening: yield
  stress against cumulated plastic strain, from the elastic limit, flat past the
  last point. It takes the curve of the `ECRO` procedure. `TRAC` (total strain
  against stress, already accepted before) is kept.
- **Limits of the variable material:** refused on beams, shells, orthotropic,
  damaged, Maxwell, Kelvin and porous matter; `SIGY`, `H`, `C`, the parameters of
  the flow laws and the hardening curves do not vary; `VARI 'NUAG'` does not take
  `NUAGE` laws. The whole table is validated, so a bad value that no
  temperature reaches is refused too, and `NU < 0.5` also holds in plane stress.
  Outside a table no warning is given, unlike `VARI`; `K(T)` and `RHO(T)` still
  refuse a solution outside theirs. `PASAPAS` factorises again at every step.
  `DYNAMIQUE` and `GRANDS_DEPLACEMENTS` run but have no test.
- **Limits of the hardening curves:** `TRAC` needs its first slope to be `YOUN`
  everywhere, so a variable `YOUN` needs `ECRO`; `CINEMATIQUE` refuses `ECRO`.

## Wave 20-B: TRIA, on-axis VOLU ROTA, CHAN cuts

Written from the syntax of the `tria`, `volu` and `chan` notices. Checked by
analytical and property tests (`crates/gibiane-interp/tests/wave20b.rs`,
`crates/gibiane-mesh/tests/tria.rs`), never against Cast3M: node placement and
connectivity are our own choices.

- **`SURF = TRIA LIG (N1)`** is a constrained Delaunay triangulation of the
  domain that the closed lines of `LIG` bound (holes by the even-odd rule), with
  exact orientation and circle tests. No node is added on the lines.
  Circumcentres are added inside while a triangle has a smallest angle below
  about 20.7 degrees, except against a line, so sharp or tightly squeezed
  corners stay poor. `N1` is the most nodes of the result. Open lines inside the
  domain are kept. `SEG3` or `OPTI ELEM TRI6` give `TRI6`. Triangles flat within
  the rounding of their coordinates are flipped or dropped, so far from the
  origin the result is Delaunay only to that rounding.
- **`GEO = TRIA MAIL ('CONV')`** of `POI1` in one plane of constant `z`, in 2D,
  gives the Delaunay `TRI3`. `'CONV'` changes nothing: the hull is always convex.
- **Refused**: the 3D forms (`TET4`), a target size (`FLOT1`), `'TOPO'`, a
  surface as operand, lines that touch or branch (a wall from one side to another
  included), crossed, open or non-planar contours.
- **`VOLU ROTA` with nodes on the axis** (surfaces only, lines are still
  refused): `TRI3` gives `PYR5` (one corner) or `TET4` (a side), `QUA4` gives
  `PRI6` (a side) or two `PYR5` (one corner), under `TET4` the empty tetrahedra
  are left out; `TRI6` gives `PY13` or `TE10`, `QUA8` with a side gives `PR15`.
  `FACE 1` and `2` cut a quadrangle with one corner on the axis into two `TRI3`.
  The surface must lie in one meridian half plane and each layer turn by less
  than 180 degrees. Refused: `QUA8` with one corner on the axis, curved sides
  against it, profiles across it. The `PR15` and `PY13` so made have no finite
  element yet. The volume of the linear mesh is that of its flat faces, which
  tends to the theorem of Pappus with the number of layers.
- **`CHAN 'TET4'`** cuts `CUB8` in 6, `PRI6` in 3, `PYR5` in 2 and `CU27` in 48:
  each quadrilateral face is cut through its node of lowest number, so neighbours
  agree. **`CHAN 'TRI6'`** cuts a `QUA8` along its shorter sound diagonal and
  adds one node. Warped faces change the volume by what lies between the cuts.
  Flat, non-convex or too warped cells are refused. `CU20` to `TET4` or `TE10`
  stays refused.

## Wave 22-A: `MODE ... 'BBAR'` and `COMP`

Written from the syntax of the `mode`, `comp` and `mate` notices. Checked by
analytical and property tests (`crates/gibiane-fem/tests/bbar.rs`,
`crates/gibiane-interp/tests/wave22a.rs`, two CLI programs), never against
Cast3M.

- **`'BBAR'`** replaces the dilatation of each solid element by its mean over the
  volume of the element (Hughes, 1980). `ICT3 ICQ4 ICT6 ICQ8` (2D) and `ICC8 ICT4
  ICP6 ICY5 IC20 IC10` (3D) name the same elements; an IC name that the mesh lacks
  or that contradicts another is refused. `RIGI`, `EPSI`, `SIGM`, `BSIG`, the
  tangents and `PASAPAS` all read one corrected strain, so forces and matrices
  agree. `GRAD` and `KSIG` keep the true displacement gradients.
- **Our choices**: `PLAN GENE` is accepted although the notice does not list it.
  In `PLAN CONT` the thickness is free, nothing locks and the element stays the
  standard one. So do `TRI3` and `TET4` with their single Gauss point (`PLAN GENE`
  `TRI3` changes, it has three): they still lock.
- **Accuracy**: one mean per element makes `ICQ8` second order in bending (4.9 %
  too soft with 4 cells through the thickness, 1.2 % with 8), and `ICQ4` keeps the
  parasitic shear of `QUA4` (5 % too stiff with 8 cells).
- **Refused with `BBAR`**: `FOUR`, bars, beams, shells, thermal and porous models,
  `GRANDS_DEPLACEMENTS`, `G_THETA`. `IC15` and `IC13` are refused because `PR15`
  and `PY13` have no finite element here.
- **`SAUV`** gives models with `BBAR` their own tag. Files without it are unchanged
  and old files still open; an older binary refuses the new tag.
- **`CHE1 = COMP MOD1 CHE2 CHE3`** integrates the laws of `PASAPAS` over one step.
  `CHE2` holds the stresses, total strains, internal variables, inelastic strains
  (`EIXX`...), and the temperature and `TEMP` when they matter; `CHE3` the final
  strains, material, temperature and `TEMP`. The result adds what `CHE3` holds, so
  it can be the next `CHE2`. It repeats the stresses of `PASAPAS` to 2e-14.
- **`COMP` conventions**: `PASAPAS` stores inelastic strains as `EPXX`..., to be
  renamed `EIXX`... with `NOMC`. A strain at the start that neither stress,
  inelastic strain nor temperature explains is kept constant over the step.
- **`COMP` refuses** missing, unknown, duplicate or non-finite components, a
  field zone on a mesh outside the model (reduce the field first), a negative
  `EPSE` or time step, `MAZARS`, `MAXWELL`, `KELVIN` and models that are not
  solids or bars.
