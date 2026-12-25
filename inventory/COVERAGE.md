# Coverage Inventory v1

This is the initial Wave 1D baseline inventory for the Gibiane/Cast3M successor. Every item starts as `not_implemented` before Wave 1 integration.

Authoritative machine-readable data: [`coverage-v1.json`](coverage-v1.json). Accounting rules: [`README.md`](README.md).

## Accounting

- Total denominator is always the number of all inventory items, including `not_implemented`, `failed`, `excluded`, and `blocked_oracle`.
- Verified coverage numerator is `verified_analytical + verified_oracle`.
- Implemented coverage numerator is `implemented_unverified + verified_analytical + verified_oracle`.
- No status removes an item from the denominator.

## Summary

| Domain | Items | not_implemented | implemented_unverified | verified_analytical | verified_oracle | blocked_oracle | failed | excluded | Verified | Verified % | Implemented | Implemented % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `language_control` | 19 | 0 | 2 | 17 | 0 | 0 | 0 | 0 | 17 | 89.5% | 19 | 100.0% |
| `objects` | 22 | 0 | 2 | 20 | 0 | 0 | 0 | 0 | 20 | 90.9% | 22 | 100.0% |
| `procedures` | 9 | 0 | 2 | 7 | 0 | 0 | 0 | 0 | 7 | 77.8% | 9 | 100.0% |
| `operators_fields` | 29 | 0 | 3 | 26 | 0 | 0 | 0 | 0 | 26 | 89.7% | 29 | 100.0% |
| `meshing` | 39 | 0 | 3 | 36 | 0 | 0 | 0 | 0 | 36 | 92.3% | 39 | 100.0% |
| `solvers` | 13 | 0 | 0 | 13 | 0 | 0 | 0 | 0 | 13 | 100.0% | 13 | 100.0% |
| `materials_constitutive` | 23 | 0 | 2 | 21 | 0 | 0 | 0 | 0 | 21 | 91.3% | 23 | 100.0% |
| `nonlinear` | 8 | 0 | 1 | 7 | 0 | 0 | 0 | 0 | 7 | 87.5% | 8 | 100.0% |
| `thermal` | 10 | 0 | 0 | 10 | 0 | 0 | 0 | 0 | 10 | 100.0% | 10 | 100.0% |
| `dynamics` | 7 | 0 | 0 | 7 | 0 | 0 | 0 | 0 | 7 | 100.0% | 7 | 100.0% |
| `couplings` | 4 | 0 | 1 | 3 | 0 | 0 | 0 | 0 | 3 | 75.0% | 4 | 100.0% |
| `formats_io` | 11 | 0 | 1 | 10 | 0 | 0 | 0 | 0 | 10 | 90.9% | 11 | 100.0% |
| `visualization` | 5 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | 5 | 100.0% | 5 | 100.0% |
| `negative_and_edge_cases` | 8 | 0 | 0 | 8 | 0 | 0 | 0 | 0 | 8 | 100.0% | 8 | 100.0% |
| **TOTAL** | **207** | **0** | **17** | **190** | **0** | **0** | **0** | **0** | **190** | **91.8%** | **207** | **100.0%** |

## Items by Domain

### `language_control` (19 items)

Gibiane language lexing, parsing, control flow, procedures, and runtime diagnostics.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `language_control.lexer` | `lexer` | Tokenize Gibiane source: keywords, identifiers, numbers, strings, comments, and operators. | `verified_analytical` |
| `language_control.expressions` | `expressions` | Evaluate numeric, logical, and string expressions with standard operator precedence. | `implemented_unverified` |
| `language_control.assignments` | `assignments` | Assign values and objects to identifiers using the Gibiane assignment syntax. | `verified_analytical` |
| `language_control.multi-LHS` | `multi-LHS` | Support multiple left-hand-side assignment from one expression or procedure call. | `verified_analytical` |
| `language_control.OPTI` | `OPTI` | Parse and execute the OPTI directive for execution-mode control. | `verified_analytical` |
| `language_control.SI` | `SI` | Support SI ... conditional branch construct. | `verified_analytical` |
| `language_control.SINON` | `SINON` | Support SINON alternative conditional branch. | `verified_analytical` |
| `language_control.FINSI` | `FINSI` | Support FINSI closing delimiter for SI blocks. | `verified_analytical` |
| `language_control.REPE` | `REPE` | Support REPE ... FIN counted and conditional loop construct. | `verified_analytical` |
| `language_control.FIN` | `FIN` | Support FIN closing delimiter for REPE loops and general blocks. | `verified_analytical` |
| `language_control.QUIT` | `QUIT` | Support QUIT early loop exit. | `verified_analytical` |
| `language_control.DEBP` | `DEBP` | Support DEBP procedure definition header. | `verified_analytical` |
| `language_control.FINP` | `FINP` | Support FINP procedure definition terminator. | `verified_analytical` |
| `language_control.ARGU` | `ARGU` | Support ARGU procedure argument extraction and declaration. | `verified_analytical` |
| `language_control.RESP` | `RESP` | Support RESP procedure result return. | `verified_analytical` |
| `language_control.MESS` | `MESS` | Support MESS diagnostic message emission and formatting. | `verified_analytical` |
| `language_control.LIST` | `LIST` | Support LIST object literal, listing directive, and list operations. | `verified_analytical` |
| `language_control.ERRE` | `ERRE` | Support ERRE error reporting and handling routine. | `verified_analytical` |
| `language_control.TEMPS` | `TEMPS` | Support TEMPS CPU and wall-clock timing readout. | `implemented_unverified` |

### `objects` (22 items)

Built-in Gibiane data types and finite-element object model.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `objects.ENTIER` | `ENTIER` | Integer scalar object and arithmetic. | `verified_analytical` |
| `objects.FLOTTANT` | `FLOTTANT` | Floating-point scalar object and arithmetic. | `verified_analytical` |
| `objects.MOT` | `MOT` | String/word object and string operations. | `verified_analytical` |
| `objects.LOGIQUE` | `LOGIQUE` | Boolean logical object and truth operations. | `verified_analytical` |
| `objects.POINT` | `POINT` | Point geometry object with 1D/2D/3D coordinates. | `verified_analytical` |
| `objects.MAILLAGE` | `MAILLAGE` | Finite-element mesh with nodes, elements, and connectivity. | `verified_analytical` |
| `objects.LISTREEL` | `LISTREEL` | List of floating-point values. | `verified_analytical` |
| `objects.LISTENTI` | `LISTENTI` | List of integer values. | `verified_analytical` |
| `objects.LISTMOTS` | `LISTMOTS` | List of words/strings. | `verified_analytical` |
| `objects.CHPOINT` | `CHPOINT` | Nodal field (Champ par point) storage and operations. | `verified_analytical` |
| `objects.MCHAML` | `MCHAML` | Element field (Champ par element) storage and operations. | `verified_analytical` |
| `objects.MMODEL` | `MMODEL` | Finite-element model object binding a mesh to formulations and element behaviors. | `verified_analytical` |
| `objects.RIGIDITE` | `RIGIDITE` | Assembled stiffness matrix object. | `verified_analytical` |
| `objects.TABLE` | `TABLE` | Tabular data object keyed by columns or parameters. | `verified_analytical` |
| `objects.EVOLUTIO` | `EVOLUTIO` | Time-history evolution object for transient load and result data. | `verified_analytical` |
| `objects.SOLUTION` | `SOLUTION` | Solution container for displacements and related results. | `verified_analytical` |
| `objects.PROCEDUR` | `PROCEDUR` | Procedure object reference and invocation. | `verified_analytical` |
| `objects.NUAGE` | `NUAGE` | Point cloud object. | `verified_analytical` |
| `objects.CHARGEME` | `CHARGEME` | Load case / loading object. | `verified_analytical` |
| `objects.CONFIGUR` | `CONFIGUR` | Configuration object for analysis options. | `implemented_unverified` |
| `objects.VECTEUR` | `VECTEUR` | Vector object for linear algebra and geometry. | `implemented_unverified` |
| `objects.DEFORME` | `DEFORME` | Deformed-shape postprocessing result object. | `verified_analytical` |

### `procedures` (9 items)

Named Cast3M/Gibiane procedures required for compatibility.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `procedures.PASAPAS` | `PASAPAS` | Incremental nonlinear/time-stepping driver coordinating solve procedures. | `implemented_unverified` |
| `procedures.PERSO1` | `PERSO1` | PERSO1 example/custom procedure contract and invocation compatibility. | `verified_analytical` |
| `procedures.CHARTHER` | `CHARTHER` | Thermal loading procedure for temperature and heat load assembly. | `verified_analytical` |
| `procedures.DECONV` | `DECONV` | Deconvolution procedure for operator inverse applications. | `verified_analytical` |
| `procedures.DYN_NL` | `DYN_NL` | Nonlinear dynamics procedure. | `verified_analytical` |
| `procedures.G_THETA` | `G_THETA` | Energy release rate G (J-integral) by the theta domain method for a straight crack in plane elasticity. | `verified_analytical` |
| `procedures.PRECONT` | `PRECONT` | Precontraint procedure for prestressed assemblies. | `verified_analytical` |
| `procedures.@EXCEL1` | `@EXCEL1` | Excel import/export helper procedure compatibility. | `implemented_unverified` |
| `procedures.EXTR_RESU` | `EXTR_RESU` | Result extraction procedure for postprocessing fields. | `verified_analytical` |

### `operators_fields` (29 items)

Field, table, evolution, and generic operator surface.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `operators_fields.PROG` | `PROG` | Construct a LISTREEL of real values from ENTIER/FLOTTANT operands, supporting PAS/NPAS arithmetic or geometric progressions, repetition (*), and the SINU option. | `verified_analytical` |
| `operators_fields.FORC` | `FORC` | Construct a nodal force field (CHPOINT) from prescribed force components on points or supports. | `verified_analytical` |
| `operators_fields.CHAR` | `CHAR` | Create a CHARGEMENT object combining a spatial load field with a time evolution (and optional name/nature). | `verified_analytical` |
| `operators_fields.CHAI` | `CHAI` | Format or convert scalar/field values into character strings using a format specification (CHAI 'FORMAT' ...). | `verified_analytical` |
| `operators_fields.LECT` | `LECT` | LECT field/data reading operator. | `verified_analytical` |
| `operators_fields.MOTS` | `MOTS` | Create a LISTMOTS of four-character words from string/word operands. | `verified_analytical` |
| `operators_fields.TABL` | `TABL` | TABL table construction and extraction operator. | `verified_analytical` |
| `operators_fields.EVOL` | `EVOL` | EVOL evolution object construction and interpolation. | `verified_analytical` |
| `operators_fields.MANU` | `MANU` | MANU manual field modification operator. | `verified_analytical` |
| `operators_fields.EXTR` | `EXTR` | EXTR field extraction operator. | `verified_analytical` |
| `operators_fields.EXCO` | `EXCO` | Extract a named field component (or component combination) as a new field (EXtraction de COmposante). | `verified_analytical` |
| `operators_fields.REDU` | `REDU` | Reduce a CHPOINT, MCHAML, MMODEL, RIGIDITE, or NUAGE onto a given support, mesh, or component subset. | `implemented_unverified` |
| `operators_fields.CHAN` | `CHAN` | Change field type/support (CHPOINT <-> MCHAML, mesh element type, support points) or attributes such as nature and component names. | `verified_analytical` |
| `operators_fields.PROI` | `PROI` | PROI projection onto mesh or field operator. | `verified_analytical` |
| `operators_fields.INTG` | `INTG` | INTG numerical integration operator. | `verified_analytical` |
| `operators_fields.MAXI` | `MAXI` | MAXI maximum value/extrema operator. | `verified_analytical` |
| `operators_fields.MINI` | `MINI` | MINI minimum value/extrema operator, including MINI/MAXI pair forms. | `verified_analytical` |
| `operators_fields.NORM` | `NORM` | NORM field/vector norm operator. | `verified_analytical` |
| `operators_fields.RESU` | `RESU` | Compute the resultant of a CHPOINT field, or the sum of values in a LISTREEL/LISTENTI. | `verified_analytical` |
| `operators_fields.GRAD` | `GRAD` | GRAD gradient operator on fields. | `verified_analytical` |
| `operators_fields.DIV` | `DIV` | DIV divergence operator on vector fields. | `verified_analytical` |
| `operators_fields.PSCA` | `PSCA` | PSCA scalar product operator. | `verified_analytical` |
| `operators_fields.PVEC` | `PVEC` | Compute the vector (cross) product of POINT vectors or CHPOINT/MCHAML fields. | `verified_analytical` |
| `operators_fields.NOMC` | `NOMC` | NOMC component naming and lookup operator. | `verified_analytical` |
| `operators_fields.ENLE` | `ENLE` | Remove one or more values at given indices from LISTREEL, LISTENTI, LISTMOTS, or field objects. | `implemented_unverified` |
| `operators_fields.INSE` | `INSE` | Insert a value or sublist at a given index into LISTREEL, LISTENTI, LISTMOTS, or field objects. | `implemented_unverified` |
| `operators_fields.DIME` | `DIME` | DIME object dimension query operator. | `verified_analytical` |
| `operators_fields.TYPE` | `TYPE` | TYPE object type query operator. | `verified_analytical` |
| `operators_fields.EXIS` | `EXIS` | EXIS object existence query operator. | `verified_analytical` |

### `meshing` (39 items)

Geometry creation, mesh operations, element families, and mesh queries.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `meshing.POIN` | `POIN` | Create or set mesh points. | `verified_analytical` |
| `meshing.DROI` | `DROI` | Create a line from points. | `verified_analytical` |
| `meshing.CERC` | `CERC` | Create a circular arc or curve. | `verified_analytical` |
| `meshing.DALL` | `DALL` | Construct a regular structured surface mesh (MAILLAGE, QUA4/QUA8 quads when compatible) bounded by four input lines (cotes) forming a closed contour. | `verified_analytical` |
| `meshing.SURF` | `SURF` | Create a surface from curves and points. | `implemented_unverified` |
| `meshing.VOLU` | `VOLU` | Create a volume from surfaces. | `verified_analytical` |
| `meshing.TRAN` | `TRAN` | Translate geometry or mesh. | `verified_analytical` |
| `meshing.ROTA` | `ROTA` | Rotate geometry or mesh. | `verified_analytical` |
| `meshing.SYME` | `SYME` | Apply mirror/symmetry transform. | `verified_analytical` |
| `meshing.PROJ` | `PROJ` | Project geometry or mesh. | `verified_analytical` |
| `meshing.REGL` | `REGL` | Construct a ruled surface mesh between two boundary lines (REGLER). | `verified_analytical` |
| `meshing.COUT` | `COUT` | Build a connecting surface/volume mesh by sewing (coudre) two boundary lines or meshes. | `implemented_unverified` |
| `meshing.ELIM` | `ELIM` | Eliminate mesh entities or nodes. | `verified_analytical` |
| `meshing.ORIE` | `ORIE` | Orient element normals and connectivity. | `verified_analytical` |
| `meshing.INVE` | `INVE` | Invert element orientation or connectivity. | `verified_analytical` |
| `meshing.CONT` | `CONT` | Extract or select the mesh boundary contour (interior, exterior, or all). | `verified_analytical` |
| `meshing.ENVE` | `ENVE` | Extract boundary envelope. | `verified_analytical` |
| `meshing.ELEM` | `ELEM` | Create or query elements. | `verified_analytical` |
| `meshing.NBNO` | `NBNO` | Return number of nodes. | `verified_analytical` |
| `meshing.NBEL` | `NBEL` | Return number of elements. | `verified_analytical` |
| `meshing.COOR` | `COOR` | Query node or element coordinates. | `verified_analytical` |
| `meshing.DENS` | `DENS` | Define mesh density/size field. | `verified_analytical` |
| `meshing.ET` | `ET` | Object union/concatenation for compatible objects such as MAILLAGE, RIGIDITE, MMODEL, MCHAML, CHPOINT, and LISTREEL; also logical AND on LOGIQUE operands. | `verified_analytical` |
| `meshing.DIFF` | `DIFF` | Mesh difference/Boolean operation. | `verified_analytical` |
| `meshing.INTE` | `INTE` | Mesh intersection operation. | `verified_analytical` |
| `meshing.COUL` | `COUL` | Duplicate an object (mesh or field) while assigning it a chosen display color. | `implemented_unverified` |
| `meshing.POI1` | `POI1` | POI1 single-node point element family. | `verified_analytical` |
| `meshing.SEG2` | `SEG2` | SEG2 two-node linear segment element. | `verified_analytical` |
| `meshing.SEG3` | `SEG3` | SEG3 three-node quadratic segment element. | `verified_analytical` |
| `meshing.TRI3` | `TRI3` | TRI3 three-node linear triangle element. | `verified_analytical` |
| `meshing.TRI6` | `TRI6` | TRI6 six-node quadratic triangle element. | `verified_analytical` |
| `meshing.QUA4` | `QUA4` | QUA4 four-node bilinear quadrilateral element. | `verified_analytical` |
| `meshing.QUA8` | `QUA8` | QUA8 eight-node quadratic quadrilateral element. | `verified_analytical` |
| `meshing.TET4` | `TET4` | TET4 four-node linear tetrahedron element. | `verified_analytical` |
| `meshing.TET10` | `TET10` | TET10 ten-node quadratic tetrahedron element. | `verified_analytical` |
| `meshing.PRI6` | `PRI6` | PRI6 six-node linear prism element. | `verified_analytical` |
| `meshing.PYR5` | `PYR5` | PYR5 five-node pyramid element. | `verified_analytical` |
| `meshing.CUB8` | `CUB8` | CUB8 eight-node trilinear hexahedron element. | `verified_analytical` |
| `meshing.CU20` | `CU20` | CU20 twenty-node quadratic hexahedron element. | `verified_analytical` |

### `solvers` (13 items)

Linear, eigen, constraint, and reduced-order solver capabilities.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `solvers.RESO` | `RESO` | Linear system solve driver. | `verified_analytical` |
| `solvers.RIGI` | `RIGI` | Assemble the global stiffness matrix (RIGIDITE) from a finite-element model (MMODEL) and material properties (MATE). | `verified_analytical` |
| `solvers.REAC` | `REAC` | Compute reaction force fields (CHPOINT) from a displacement/temperature solution and the applied blocking conditions (BLOQ). | `verified_analytical` |
| `solvers.BLOQ` | `BLOQ` | Impose displacement/DOF constraints. | `verified_analytical` |
| `solvers.DEPI` | `DEPI` | Build a field with prescribed displacement or temperature values assigned to blocked DOFs (BLOQ). | `verified_analytical` |
| `solvers.RELA` | `RELA` | Relation/constraint elimination operator. | `verified_analytical` |
| `solvers.DIAG` | `DIAG` | Diagonalization/eigenvalue solver. | `verified_analytical` |
| `solvers.VIBR` | `VIBR` | Vibration eigenproblem solver. | `verified_analytical` |
| `solvers.DYNE` | `DYNE` | Dynamic/transient response solver. | `verified_analytical` |
| `solvers.POD` | `POD` | Proper orthogonal decomposition solver. | `verified_analytical` |
| `solvers.KRES` | `KRES` | KRES matrix/solver operator compatibility. | `verified_analytical` |
| `solvers.lagrange-multipliers` | `lagrange-multipliers` | Lagrange multiplier constraint formulation for linear systems. | `verified_analytical` |
| `solvers.sparse-direct-iterative` | `sparse-direct-iterative` | Sparse direct and iterative linear solver backends with convergence checks. | `verified_analytical` |

### `materials_constitutive` (23 items)

Material definitions, structural elements, and constitutive laws.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `materials_constitutive.MODE` | `MODE` | Define a finite-element model (MMODEL) on a mesh, selecting formulation and element behaviors. | `verified_analytical` |
| `materials_constitutive.MATE` | `MATE` | Material property definition. | `verified_analytical` |
| `materials_constitutive.SIGM` | `SIGM` | Compute a stress field (MCHAML) from a displacement field, model, and material using the constitutive law (SIGMA). | `verified_analytical` |
| `materials_constitutive.EPSI` | `EPSI` | Compute a strain field (MCHAML) from a displacement field, model, and element geometry, with optional strain measure keywords. | `verified_analytical` |
| `materials_constitutive.BSIG` | `BSIG` | Compute the equivalent nodal force field resulting from integration of a stress field (BSIG). | `verified_analytical` |
| `materials_constitutive.elastic-isotropic` | `elastic-isotropic` | Linear elastic isotropic constitutive law. | `verified_analytical` |
| `materials_constitutive.elastic-orthotropic` | `elastic-orthotropic` | Linear elastic orthotropic constitutive law. | `verified_analytical` |
| `materials_constitutive.BARR` | `BARR` | BARR bar/truss structural element behavior. | `verified_analytical` |
| `materials_constitutive.POUT` | `POUT` | POUT beam element behavior. | `verified_analytical` |
| `materials_constitutive.TIMO` | `TIMO` | TIMO Timoshenko beam element behavior. | `verified_analytical` |
| `materials_constitutive.COQ2` | `COQ2` | COQ2 thick shell element behavior. | `implemented_unverified` |
| `materials_constitutive.DKT` | `DKT` | DKT Discrete Kirchhoff Triangle shell element. | `verified_analytical` |
| `materials_constitutive.COQ4` | `COQ4` | COQ4 quadrilateral shell element. | `verified_analytical` |
| `materials_constitutive.plane-stress` | `plane-stress` | 2D plane-stress formulation. | `verified_analytical` |
| `materials_constitutive.plane-strain` | `plane-strain` | 2D plane-strain formulation. | `verified_analytical` |
| `materials_constitutive.axisymmetric` | `axisymmetric` | Axisymmetric formulation. | `verified_analytical` |
| `materials_constitutive.solid-3d` | `solid-3d` | Three-dimensional solid continuum formulation. | `verified_analytical` |
| `materials_constitutive.von-mises-plasticity` | `von-mises-plasticity` | Von Mises elastoplastic constitutive integration. | `verified_analytical` |
| `materials_constitutive.kinematic-hardening` | `kinematic-hardening` | Kinematic hardening plasticity extension. | `verified_analytical` |
| `materials_constitutive.viscoelasticity` | `viscoelasticity` | Viscoelastic constitutive behavior. | `implemented_unverified` |
| `materials_constitutive.damage` | `damage` | Continuum damage constitutive behavior. | `verified_analytical` |
| `materials_constitutive.thermal-isotropic` | `thermal-isotropic` | Isotropic thermal conduction material properties. | `verified_analytical` |
| `materials_constitutive.thermal-orthotropic` | `thermal-orthotropic` | Orthotropic thermal conduction material properties. | `verified_analytical` |

### `nonlinear` (8 items)

Nonlinear solution procedures, geometry effects, contact, and geometric stiffness.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `nonlinear.PASAPAS-mechanical` | `PASAPAS-mechanical` | PASAPAS mechanical nonlinear incremental driver. | `verified_analytical` |
| `nonlinear.PASAPAS-thermal` | `PASAPAS-thermal` | PASAPAS thermal nonlinear incremental driver. | `verified_analytical` |
| `nonlinear.newton-raphson` | `newton-raphson` | Newton-Raphson nonlinear equilibrium iterations with convergence criteria. | `verified_analytical` |
| `nonlinear.large-displacements` | `large-displacements` | Geometric nonlinearity for large displacements. | `verified_analytical` |
| `nonlinear.large-strains` | `large-strains` | Finite-strain large-deformation formulation. | `implemented_unverified` |
| `nonlinear.BLOQ-MAXI-MINI-contact` | `BLOQ-MAXI-MINI-contact` | Unilateral contact constraints via BLOQ MAXI/MINI. | `verified_analytical` |
| `nonlinear.follower-loads` | `follower-loads` | Loads whose direction follows deformed geometry. | `verified_analytical` |
| `nonlinear.KSIG` | `KSIG` | Geometric stiffness matrix KSIG assembly. | `verified_analytical` |

### `thermal` (10 items)

Thermal operators, boundary conditions, steady/transient conduction, and phase change.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `thermal.COND` | `COND` | Thermal conduction operator and conductivity assembly. | `verified_analytical` |
| `thermal.CAPA` | `CAPA` | Heat capacity/thermal mass assembly. | `verified_analytical` |
| `thermal.CONV` | `CONV` | Convective boundary condition. | `verified_analytical` |
| `thermal.RAYO` | `RAYO` | Radiation boundary condition. | `verified_analytical` |
| `thermal.FLUX` | `FLUX` | Imposed heat flux load. | `verified_analytical` |
| `thermal.SOUR` | `SOUR` | Volumetric heat source. | `verified_analytical` |
| `thermal.CHAN-thermal` | `CHAN-thermal` | CHAN thermal field/change operator compatibility. | `verified_analytical` |
| `thermal.steady-conduction` | `steady-conduction` | Steady-state heat conduction solve. | `verified_analytical` |
| `thermal.transient-conduction` | `transient-conduction` | Transient heat conduction time integration. | `verified_analytical` |
| `thermal.phase-change` | `phase-change` | Phase-change thermal problem handling. | `verified_analytical` |

### `dynamics` (7 items)

Mass, damping, modal, and transient/harmonic dynamic capabilities.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `dynamics.MASS` | `MASS` | MASS matrix assembly. | `verified_analytical` |
| `dynamics.AMOR` | `AMOR` | AMOR damping matrix assembly. | `verified_analytical` |
| `dynamics.VIBR` | `VIBR` | VIBR modal/dynamic operator availability. | `verified_analytical` |
| `dynamics.transient-newmark` | `transient-newmark` | Newmark transient time integration. | `verified_analytical` |
| `dynamics.HHT` | `HHT` | HHT alpha time integration. | `verified_analytical` |
| `dynamics.DYNE-modal-superposition` | `DYNE-modal-superposition` | DYNE modal superposition response. | `verified_analytical` |
| `dynamics.harmonic-response` | `harmonic-response` | Frequency-domain harmonic response solve. | `verified_analytical` |

### `couplings` (4 items)

Multi-physics and field coupling capabilities.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `couplings.thermo-mechanical` | `thermo-mechanical` | Thermo-mechanical coupling via EPTH/THETA temperature fields. | `verified_analytical` |
| `couplings.fluid-structure` | `fluid-structure` | Fluid-structure coupling interface and load transfer. | `verified_analytical` |
| `couplings.porous-media` | `porous-media` | Porous-media coupled field formulation. | `verified_analytical` |
| `couplings.multi-physics-PASAPAS` | `multi-physics-PASAPAS` | Multi-physics PASAPAS coupled stepping. | `implemented_unverified` |

### `formats_io` (11 items)

Save, restart, import, and export formats including Cast3M formats.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `formats_io.SAUV` | `SAUV` | SAUV save model/results state. | `verified_analytical` |
| `formats_io.REST` | `REST` | REST restart/restore saved state. | `verified_analytical` |
| `formats_io.SORT` | `SORT` | SORT result export dispatch. | `verified_analytical` |
| `formats_io.VTK` | `VTK` | VTK export format compatibility. | `verified_analytical` |
| `formats_io.MED` | `MED` | MED export/import format compatibility. | `verified_analytical` |
| `formats_io.AVS` | `AVS` | AVS export format compatibility. | `verified_analytical` |
| `formats_io.EXCE` | `EXCE` | EXCE export format compatibility. | `verified_analytical` |
| `formats_io.GIBI` | `GIBI` | GIBI export format compatibility. | `implemented_unverified` |
| `formats_io.LIRE` | `LIRE` | LIRE input data/file reader. | `verified_analytical` |
| `formats_io.ACQU` | `ACQU` | ACQU data acquisition/input procedure. | `verified_analytical` |
| `formats_io.OPTI-file-io` | `OPTI-file-io` | OPTI file option/configuration I/O. | `verified_analytical` |

### `visualization` (5 items)

Tracing, drawing, deformation/vector display, and headless exports.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `visualization.TRAC` | `TRAC` | TRAC trace/plot extraction of fields and meshes. | `verified_analytical` |
| `visualization.DESS` | `DESS` | DESS draw/plot rendering operator. | `verified_analytical` |
| `visualization.DEFO` | `DEFO` | DEFO deformed-shape visualization. | `verified_analytical` |
| `visualization.VECT` | `VECT` | VECT vector-field visualization. | `verified_analytical` |
| `visualization.headless-export` | `headless-export` | Headless SVG, PNG, and VTK visualization export. | `verified_analytical` |

### `negative_and_edge_cases` (8 items)

Required failure modes and robustness checks.

| ID | Item | Specification note | Status |
|---|---|---|---|
| `negative_and_edge_cases.syntax-errors` | `syntax-errors` | Deterministic diagnostics for malformed syntax. | `verified_analytical` |
| `negative_and_edge_cases.undefined-identifiers` | `undefined-identifiers` | Clear error for undefined identifiers/variables. | `verified_analytical` |
| `negative_and_edge_cases.type-mismatches` | `type-mismatches` | Type error for incompatible operand/object types. | `verified_analytical` |
| `negative_and_edge_cases.singular-stiffness` | `singular-stiffness` | Detect and report singular stiffness matrices without silent wrong answers. | `verified_analytical` |
| `negative_and_edge_cases.incompatible-mesh-model` | `incompatible-mesh-model` | Reject mesh/model incompatibilities with diagnostics. | `verified_analytical` |
| `negative_and_edge_cases.bad-element-orientation` | `bad-element-orientation` | Detect or correct inverted/negative-Jacobian elements. | `verified_analytical` |
| `negative_and_edge_cases.division-by-zero` | `division-by-zero` | Predictable error handling for division by zero. | `verified_analytical` |
| `negative_and_edge_cases.infinite-loop-guard` | `infinite-loop-guard` | Loop iteration guard or timeout preventing infinite REPE loops. | `verified_analytical` |
