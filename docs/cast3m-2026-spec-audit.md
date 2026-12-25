# Cast3M 2026 notice syntax audit

Clean-room comparison of our Rust interpreter's accepted syntax with the local
Cast3M 2026 macOS arm64 notices (`dd882fe9…`). `inventory/notices-2026/build.py`
verifies all 1,099 `.notice` files against `SHA256SUMS` and `inventory.json`.
The metadata reconciliation is in
[`reconciliation.json`](../inventory/notices-2026/reconciliation.json). Of the
1,099 notice names, **146 reach the Rust operator of the same name**: 145 by an
exact name and one, `PASAPAS`, by its intended four-letter form `PASA`. The
others are not coverage:

| `dispatch_status` | Notices | Meaning |
| --- | ---: | --- |
| `exact_match` | 145 | Same name as a registered operator. |
| `intended_four_letter_alias` | 1 | `PASAPAS` to `PASA`. |
| `exact_name_semantic_conflict` | 2 | `PREC` and `DIAG`: same name, different operation. |
| `refused_prefix_collision` | 39 | An unrelated name that the four-letter rule would send to another operator, e.g. `CONTINU` to `CONT`, `LIREFLOT` to `LIRE`, `TABLO2D` to `TABL`, `TRANSFER` to `TRAN`. Since Wave 11-A the dispatch refuses each by name as unavailable. |
| `four_letter_prefix_collision` | 0 | The same, not refused. The tests require zero. |
| `not_in_rust` | 912 | No registered operator. |

The raw lookup result (148 hits: 147 exact, 1 by four letters) is kept per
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
| P0 | `PREC` vs `PRECONT` (`prec.notice`; no `precont.notice`) | `PRECONT` is our tendon prestress result with cable, `'TENS'`, `'ANCR'`, friction and draw-in options; `PREC` is an exact alias for it. | `PREC` is a different operator that computes losses and effective stresses on an armour/bar model, taking a model, a material field and an initial cable force, with optional loss table, support mesh/point and initial stress field. Its loss table uses friction, anchorage slip and steel-relaxation keys. No `PRECONT` notice exists in the 2026 set. | Stop aliasing `PREC` to `PRECONT` before anything else. Implement `PREC` with the notice signature and loss-table names; keep `PRECONT` clearly labelled as an engine extension or rename it. |
| P0, done in 11-A | `DIAGNEG` vs `DIAG` (`diag.notice`) | At the time of the audit: `DIAG` is registered with `'VALP'` eigen-table, matrix-diagonal and field-diagonal forms. Dispatch also truncates longer names to four letters, so `DIAGNEG` resolves to `DIAG` and returns a diagonal field for a stiffness matrix. | The file `diag.notice` documents the distinct operator `DIAGNEG`, whose single operand is a stiffness matrix and whose result is an integer count of negative eigenvalues (after Lagrange multipliers). The set has no separate notice specifying our `DIAG` forms. | Register an exact `DIAGNEG` route (or explicit unavailable refusal) and prevent first-four alias dispatch from capturing it. Do not claim the `diag.notice` file as specification for `DIAG`. |
| P0 | `CHAR` and follower loads (`char.notice`, `pasapas.notice`) | `CHAR` accepts a node field plus one `EVOLUTION` and an optional name; our follower keywords are the engine names `'PSUI'` and `'FSUI'` with an extra boundary/axis mesh. Standard loads are not transported by default. | `CHAR` accepts optional names, point/element/table/list forms, optional time functions, and modifiers that declare a load free or tied (`LIBRE`/`LIE`), translated, rotated or trajectory-driven. `char.notice` contains no `PSUI`/`FSUI` keyword; the tied/free distinction and geometry transport are part of the load definition. | Align the core `CHAR` forms and `LIBRE`/`LIE` semantics first; remove or quarantine the non-notice `PSUI`/`FSUI` keywords from the compatibility surface and map follower physics onto the notice-compatible load model. |
| P0 | `CONFIGUR` / `FORME` / `CONF` (`form.notice`, `conf.notice`, `opti.notice`) | `CONFIGUR` is an engine `OPTI 'CONF'` snapshot/restore of interpreter options. No `FORME` or `CONF` operator is registered; `FORM` is only tolerated as an ignored format word in file directives. | `FORME` is a function/directive over a coordinate `CONFIGURATION` field, optionally updated by a displacement field and optionally refreshing local frames. `CONF` transports stress/strain/characteristic fields from another configuration. The 47-option `OPTI` notice does not list a `CONF` option. | Keep the options snapshot as a clearly non-Cast3M extension (or rename it); do not bind `CONFIGUR` to Cast3M's geometric configuration. Implement `FORME`/`CONF` later or refuse them explicitly with a clear unavailable status. |
| P1 | `POD` (`pod.notice`) | `POD` takes a table of snapshots, supports only `'NBMO'` n, `'ENER'` e and an optional metric matrix (a bare integer mode count is rejected), and returns a table with our own keys (`POD`, singular values, coefficients, energy shares). | `POD` accepts either a list of fields or a result table with variable/time-component selection, chooses a method (`SNAPSHOTS` or `CLASSIQUE`), optional metric matrix, a mode count given as a positional integer operand (the notice calls it `NBMOD`; it is not a keyword), and optionally returns a `BASE_MODALE` table (`TBAS`, optional mesh) or list outputs with `VALEUR_PROPRE` per mode. | Add notice spellings and forms in this order: a positional integer mode count and `SNAPSHOTS`/`CLASSIQUE` recognition, list/table extraction, `TBAS`/`MAIL1`, then result-table keys/subtype. Keep `'NBMO'`/`'ENER'` as documented extensions if retained. |
| P1 | `DYNE` (`dyne.notice`) | `DYNE` accepts an optional house word `NEWMARK`, then a base/settings table, loadings, step count, time step, save interval and reduced damping; it returns our `RESULTAT_DYNE` table. | `DYNE` has two documented forms: a modal/matrix form with an explicit scheme word (`DE_VOGELAERE`, `DIFFERENCES_CENTREES`, `ACCELERATION_MOYENNE` or `FOX_GOODWIN`), base/matrix tables, damping, link/free-force/initial-condition tables and an output-request table; the second form takes a `PASAPAS`-subtype table with a scheme word. | Replace the `NEWMARK` house entry with the notice scheme keywords and table layout. Align output request/result names before exposing `DYNE` as compatible; refuse unknown scheme words rather than treating them as unsupported after accepting a house name. |
| P1 | `PASAPAS` table keys (`pasapas.notice`) | The engine accepts a small settings set, including its own `NEWMARK_BETA`, `NEWMARK_GAMMA`, `HHT_ALPHA`, `TALPHA_REFERENCE`, `ESTIMATION` and `SOUSTYPE`; it warns and ignores unknown keys. | `pasapas.notice` documents a much larger key vocabulary for mechanics, thermal and diffusion calculations, including `TEMPS_SAUVES` and `TEMPS_SAUVEGARDES` (they are distinct), `PRECDEFO`, `BLOCAGES_DIFFUSIONS`, `CONCENTRATIONS`, adaptive-step and convergence controls. `NEWMARK_*` and `HHT_ALPHA` are not in that notice. | Publish a supported-key table, add official keys needed by next workflows (at least `TEMPS_SAUVEGARDES` and the precision/convergence keys), and make unknown keys fail or warn against the official vocabulary rather than silently accepting house keys as if they were Cast3M. |
| P1 | `DYN_NL` (no notice in the 2026 archive) | `DYN_NL` is a registered house procedure driven by a table and returning `PASAPAS`-style results plus energies; its dynamic keys include `NEWMARK_*`, `HHT_ALPHA`, initial fields and `RESTITUTION`. | No `dyn_nl.notice` or `DYN_NL` reference was found in the local notice set. The documented transient paths are `PASAPAS` and `DYNE`. | Treat `DYN_NL` as an engine extension with no Cast3M 2026 specification; do not count it toward compatibility. Consider whether a notice-compatible `PASAPAS`/`DYNE` fallback or an explicit extension marker is needed. |
| P1 | `PRES` (`pres.notice`) | `PRES` accepts only `'MASS'` and `'COQU'` with a model, node field or uniform scalar, and a boundary (`'MASS'`) or an optional bare `POINT` (`'COQU'`) read as a direction that only chooses the sign along each element normal; it has no `'FISS'`, `'TUYA'`, `'SHB8'`, `'NORM'`, `'POIN'`, element-pressure field or `'INTERNE'`/`'EXTERNE'` selectors. | `PRES` supports solid, shell, cracked, pipe and SHB8 forms; inputs may be a scalar plus geometry, a nodal pressure field or an element field; the direction options belong to the shell branch (`'COQU'`): `'NORM'`, a positional `VEC1` operand of type `POINT` giving the direction, or `'POIN'` followed by a target point. The internal/external side selectors belong to `'SHB8'`. | Add notice forms in risk order: accept and validate `CHEL1` element pressure, add `'NORM'` and `'POIN'` for shells and check the existing bare-point handling against the `VEC1` direction semantics, then `FISS`/`TUYA`/`SHB8` with side selectors. Keep a bare point as `VEC1`; a target point needs `'POIN'`. |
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

## Wave 11 alignment queue

1. **Stop wrong dispatch first.** Split `PREC` from `PRECONT`: a script that calls
   the `PREC` of the notice still reaches our tendon operator. `DIAGNEG` and the
   39 colliding names are done.
2. **Quarantine house names and extensions.** `CONFIGUR`/`OPTI CONF`,
   `PSUI`/`FSUI`, `DYN_NL`, `GIBI`, and `POROUS VISQ` must not masquerade as
   2026 names. Rename or explicitly mark them as engine extensions; make the
   notice spelling take priority.
3. **Align existing operator contracts.** `POD`, `DYNE`, `PRES`,
   `SORT`, `LIRE` and `CHAR` already have real work behind them; add their
   notice keywords/result shapes and remove extra operands that conflict.
4. **Align model/material vocabulary.** Add the official fluid/porous element
   aliases and the missing `LIQUIDE`/`POREUX` keys. The coupled-formulation order,
   porous `VISC` and the negative-`ATRA` regimes are done.
5. **Then widen coverage.** Implement mesh `RACCORD` and the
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
