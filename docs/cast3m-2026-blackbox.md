# Cast3M 2026 black-box campaign

> This page holds five campaigns. The text below is the `29d3268` baseline, kept as
> written. The latest results are in [Progression at `6a0d5ac`](#progression-at-6a0d5ac).
> Before it: [`dbac498`](#progression-at-dbac498), [`277b065`](#progression-at-277b065) and
> [`202b609`](#progression-at-202b609).

`gibiane` at `29d3268` was run on the 1,545 test scripts of the Cast3M 2026
distribution. The scripts stay outside this repository, unmodified and
read-only. **26 of 1,545 runs exit 0, and none of them is a validated result.**
No output has been compared with Cast3M.

Evidence: [`report/evidence/cast3m-2026-blackbox/`](../report/evidence/cast3m-2026-blackbox/PROVENANCE.md).
Runner: [`scripts/run_cast3m_2026_blackbox.py`](../scripts/run_cast3m_2026_blackbox.py).

This suite is separate from our own corpora. Its counts must not be added to
theirs.

## Results by stage

| Stage | Outcome | `dgibi` (1,533) | `verification_Cast3M` (12) | Total |
|---|---|---:|---:|---:|
| 1 inventoried | listed, SHA-256 verified | 1533 | 12 | 1545 |
| 2 parse only | `PASS` | 1114 | 10 | 1124 |
| | `PARSE_ERROR` | 419 | 2 | 421 |
| | `TIMEOUT` (5 s) | 0 | 0 | 0 |
| 3 execute | `EXIT_0` | 25 | 1 | 26 |
| | `RUNTIME_ERROR` | 1508 | 11 | 1519 |
| | `TIMEOUT` (8 s) | 0 | 0 | 0 |
| 4 internal check | `EXIT_0_UNCHECKED` | 24 | 0 | 24 |
| | `EXIT_0_WITH_WARNINGS` | 1 | 1 | 2 |
| | `ERRE_RAISED` | 9 | 1 | 10 |
| | `ENGINE_DIAGNOSTIC` | 1499 | 10 | 1509 |
| 5 Cast3M oracle | **`BLOCKED`** | 0/1533 | 0/12 | **0/1545** |

Stage 2 only checks syntax. Stage 3 only says the process ended without an
error. Of the 26 scripts that exit 0, only 2 contain the word `ERRE`, so most of
them check nothing that we can observe.

**Stage 5 is blocked.** The distributed Cast3M binary is Mach-O arm64 and cannot
run on this Linux x86_64 host. Nothing here shows compatibility with Cast3M.

## How to read the blockers

Each script is counted once, under the **first** error that stopped it.
Removing a blocker therefore does not make its scripts run. It moves them to
their next error, which this campaign cannot see.

| Category | Scripts |
|---|---:|
| `missing_operator` | 301 |
| `missing_keyword_or_option` | 276 |
| `unsupported_element_or_formulation` | 266 |
| `operator_gap_operand` | 257 |
| `parse_syntax` | 215 |
| `operator_gap_model` | 69 |
| `operator_gap_mesh` | 61 |
| `operator_gap_value` | 52 |
| `erre_raised` | 10 |
| `undefined_word` | 7 |
| `missing_file` | 4 |
| `operator_gap_arithmetic` | 1 |

No script crashed, hit a time limit or reached `--max-steps`.

The `operator_gap_*` categories mean an operator we have refused what the script
gave it. The cause can be a missing overload or an earlier result that differs
from what the script expects. The campaign does not separate the two.

## Top 25 first-failure blockers

The detail is our engine's own message. `<...>` hides a value.

| # | Scripts | Category | Blocker |
|---:|---:|---|---|
| 1 | 201 | parse | unexpected character `$` |
| 2 | 108 | keyword | `CHAN`: conversion to `QUAF` |
| 3 | 66 | keyword | `VOLU` without `TRAN` or `ROTA` |
| 4 | 50 | operator | `VENV` |
| 5 | 38 | formulation | `MODE`: behaviour or element `VISC` |
| 6 | 33 | model gap | `MODE`: a `MECANIQUE` formulation must start with `ELASTIQUE` |
| 7 | 29 | operator | `FACE` |
| 8 | 25 | operator | `VARI` |
| 9 | 24 | operand gap | `*` between a real and a point |
| 10 | 23 | formulation | `MODE`: behaviour or element `NON_` |
| 11 | 18 | operand gap | `DROI`: one integer operand too many |
| 12 | 17 | model gap | `MATE`: parameter `YOUN` unknown for the model |
| 13 | 17 | formulation | `MODE`: formulation `EULE` |
| 14 | 17 | formulation | `OPTI MODE FOUR` |
| 15 | 16 | mesh gap | `TRAN`: discontinuous or badly oriented line |
| 16 | 15 | mesh gap | `CERC`: end points not equidistant from the centre |
| 17 | 14 | operand gap | `ELIM`: no result to assign |
| 18 | 14 | formulation | `MODE`: formulation `DIFF` |
| 19 | 13 | operator | `BRUI` |
| 20 | 12 | keyword | `MANU CHML` |
| 21 | 11 | keyword | `MANU RIGI` |
| 22 | 11 | keyword | `VALE PREC` |
| 23 | 11 | operator | `HOMO` |
| 24 | 9 | keyword | `OPTI`: option `NORM` |
| 25 | 9 | operator | `DEPL` |

These 25 are the first error of 801 scripts. The full list of 367 blockers is in
`taxonomy.json`.

`$` also fails the syntax check of 372 scripts. 201 of them reach it first at
execution. The others stop on something else before the line that has it.

## Missing operators named in the scripts

This second view is a **static heuristic**, not a run. It counts scripts that
name an operator from the Cast3M notice file names that the binary does not
know. Words that our sources already spell (`MECA`, `CHPO`, `LIGN`, `DEPL` and
others) are often keywords, so they are left out of this table. They stay in
`taxonomy.json`, flagged `engine_word`.

| Operator | Scripts naming it | Scripts where it is the only unknown name |
|---|---:|---:|
| `EXEC` | 179 | 34 |
| `DOMA` | 168 | 17 |
| `KCHT` | 121 | |
| `EQEX` | 106 | |
| `FACE` | 96 | |
| `KOPS` | 78 | |
| `ELNO` | 75 | |
| `VIDE` | 73 | 5 |
| `KBBT` | 57 | |
| `VENV` | 47 | 6 |
| `EXECRXT` | 41 | 21 |

An empty cell means the name is not among the 15 most frequent sole unknown
names. A sole unknown name does not mean the script would run once it exists.

## Highlighted cases

All are `BLOCKED` at stage 5.

| Script | Parse | Execute | First failure (line) |
|---|---|---|---|
| `poutre1` | `PASS` | `RUNTIME_ERROR` | `PLASTIQUE` refused for the element, name redacted (63) |
| `traction` | `PASS` | `RUNTIME_ERROR` | `DROI`: one integer operand too many (79) |
| `waam1` | `PASS` | `RUNTIME_ERROR` | missing `BIBLIO` (109) |
| `waam6` | `PASS` | `RUNTIME_ERROR` | missing `POSI` (135) |
| `test_deconv1` | `PASS` | `RUNTIME_ERROR` | `OPTI MODE FOUR` (30) |
| `test_deconv2` | `PASS` | `RUNTIME_ERROR` | `OPTI MODE FOUR` (30) |

| `verification_Cast3M/` | Parse | Execute | First failure (line) |
|---|---|---|---|
| `HHO_Mooney_LRGTreloar_Traction` | `PASS` | `RUNTIME_ERROR` | `OPTI ELEM POLY` (43) |
| `MPI/A3` | `PARSE_ERROR` | `RUNTIME_ERROR` | undefined word used with `*` (8) |
| `MPI/A3_coll` | `PARSE_ERROR` | `RUNTIME_ERROR` | missing `COLL` (10) |
| `TEST_HHO/NortonHHO` | `PASS` | `RUNTIME_ERROR` | `MODE`: behaviour or element `NON_` (27) |
| `TEST_MFRONT/MaterialProperty/test` | `PASS` | `RUNTIME_ERROR` | `MANU CHML` (37) |
| `TEST_MFRONT/norton/LogarithmicStrainNortonCreepUniaxialTesting` | `PASS` | `RUNTIME_ERROR` | missing `VENV` (23) |
| `mpi` | `PASS` | `RUNTIME_ERROR` | missing `COLL` (1) |
| `test_amplificateur_gui` | `PASS` | `RUNTIME_ERROR` | `MATE`: parameter `TALP` unknown (130) |
| `test_rest` | `PASS` | `RUNTIME_ERROR` | auxiliary file absent (6) |
| `test_sauv` | `PASS` | `RUNTIME_ERROR` | `ERRE 0` (106) |
| `test_trac` | `PASS` | `EXIT_0`, with warnings | none, **not validated** |
| `visco2d` | `PASS` | `RUNTIME_ERROR` | `MODE`: behaviour or element `VISC` (90) |

## Points to check before acting

- `gibiane` stops with an error on `ERRE 0`. Eight scripts end this way. In
  Cast3M test scripts `ERRE 0` may be the success marker. That is a hypothesis
  from the usual test convention, not checked against a specification or Cast3M.
- Each run gets an empty directory. Auxiliary files are not placed beside the
  script, so `missing_file` can be caused by this protocol.
- Timings in the TSV files are single wall-clock values, not a benchmark.

## Progression at `202b609`

The same 1,545 scripts, with the same hashes, limits and isolation, were run on
`202b609` (binary SHA-256
`a1de7d6639cc17c8a6867b3540c44d072ad39b1977920abdc929fb56c301524b`).
**41 of 1,545 runs exit 0, against 26 before. Exit 0 is not validation: no output
has been compared with Cast3M, and stage 5 stays `BLOCKED`, 0/1545.**

Evidence: [`report/evidence/cast3m-2026-blackbox-202b609/`](../report/evidence/cast3m-2026-blackbox-202b609/PROVENANCE.md).
The baseline archive is unchanged. To repeat the run on this revision, use the
command below. `--binary` makes the runner measure `HEAD` instead of the pinned
baseline, and it checks that the file is the locked release build of `HEAD`.

```sh
python3 scripts/run_cast3m_2026_blackbox.py --binary target/release/gibiane \
  --out report/evidence/cast3m-2026-blackbox-202b609
```

### Stages, `29d3268` → `202b609`

| Stage | Outcome | `dgibi` (1,533) | `verification_Cast3M` (12) | Total | Change |
|---|---|---:|---:|---:|---:|
| 1 inventoried | listed, SHA-256 verified | 1533 → 1533 | 12 → 12 | 1545 → 1545 | 0 |
| 2 parse only | `PASS` | 1114 → 1455 | 10 → 12 | 1124 → 1467 | +343 |
| | `PARSE_ERROR` | 419 → 78 | 2 → 0 | 421 → 78 | −343 |
| | `TIMEOUT` (5 s) | 0 → 0 | 0 → 0 | 0 → 0 | 0 |
| 3 execute | `EXIT_0` | 25 → 39 | 1 → 2 | 26 → 41 | +15 |
| | `RUNTIME_ERROR` | 1508 → 1494 | 11 → 10 | 1519 → 1504 | −15 |
| | `TIMEOUT` (8 s) | 0 → 0 | 0 → 0 | 0 → 0 | 0 |
| 4 internal check | `EXIT_0_UNCHECKED` | 24 → 36 | 0 → 1 | 24 → 37 | +13 |
| | `EXIT_0_WITH_WARNINGS` | 1 → 3 | 1 → 1 | 2 → 4 | +2 |
| | `ERRE_RAISED` | 9 → 3 | 1 → 0 | 10 → 3 | −7 |
| | `ENGINE_DIAGNOSTIC` | 1499 → 1491 | 10 → 10 | 1509 → 1501 | −8 |
| 5 Cast3M oracle | **`BLOCKED`** | 0/1533 → 0/1533 | 0/12 → 0/12 | **0/1545 → 0/1545** | 0 |

No script went from `PASS` to `PARSE_ERROR`, or from `EXIT_0` to an error. No run
crashed.

**Parsing.** All 343 gains are scripts that failed on `$`, now accepted in names.
Of the 372 scripts that had this error, 29 fail on another one.

**Execution.** The 15 new exits have two different causes:

- 8 had already reached an `ERRE 0`, which stopped the engine. It now continues.
  This follows our reading of `ERRE 0` as "no error", which is not confirmed by
  Cast3M (see the [specification audit](cast3m-2026-spec-audit.md)).
- 7 needed a missing operator, option, element mode or mesh form.

### Scripts that newly exit 0

| Script | What stopped it at `29d3268` (line) | Stage 4 |
|---|---|---|
| `HHO_Membrane_Cook_HPP_Elas` | missing `VENV` (41) | unchecked |
| `HHO_Mooney_LRGTreloar_Traction` | missing `VENV` (36) | unchecked |
| `elas12` | `ERRE 0` (189) | unchecked |
| `elas15` | `ERRE 0` (94) | unchecked |
| `elas18` | `ERRE 0` (92) | unchecked |
| `formation_pasapas_2_initial` | `CERC`: end points not equidistant (41) | unchecked |
| `normalisation-2` | `OPTI`: option `NORM` (39) | with warnings |
| `ortho-cu20` | `VOLU` without `TRAN` or `ROTA` (58) | unchecked |
| `plas2` | `ERRE 0` (183) | unchecked |
| `test_deconv1` | `OPTI MODE FOUR` (30) | unchecked |
| `test_deconv2` | `OPTI MODE FOUR` (30) | unchecked |
| `ther2` | `ERRE 0` (385) | unchecked |
| `ther8` | `ERRE 0` (149) | unchecked |
| `tran2` | `ERRE 0` (205) | with warnings |
| `verification_Cast3M/test_sauv` | `ERRE 0` (106) | unchecked |

The names are those of `dgibi/`, except the last. The two `HHO_` scripts here are
the `dgibi/` ones: the `verification_Cast3M/` script of the same name still fails.
Of the 41 scripts that exit 0, 14 contain the word `ERRE`. The other 27 check
nothing that we can observe.

### Scripts that still fail

1,504 scripts fail in both campaigns. 744 stop on the same error at the same
line. The other 760 have a new first failure:

| Where the new first failure is | Scripts |
|---|---:|
| on a later line | 577 |
| on the same line | 145 |
| on an earlier line | 38 |

An earlier line is not always a step back. Of these 38 scripts:

- 23 had a parse error on `$`, which hid everything before it in the script.
- 10 now stop inside a procedure written higher in the file and called later.
  Eight of them stop on the missing `ININLIN`.
- 4 now stop on `POINTCYL` or `POINTSPH`, which `29d3268` ran as another operator
  with the same first four letters. That earlier progress was false.
- 1, `xfem02`, now stops on a point rank that `POIN` refuses. `29d3268` went four
  lines further. This campaign cannot say which behaviour is right.

The binary knows fewer notice names, 168 against 200, although operators were
added. `202b609` refuses 39 names that `29d3268` ran as another operator.

### Highlighted cases

All are `BLOCKED` at stage 5. All pass the parse stage at `202b609`.

| Script | Execute | First failure at `29d3268` (line) | First failure at `202b609` (line) |
|---|---|---|---|
| `test_deconv1` | `RUNTIME_ERROR` → **`EXIT_0`** | `OPTI MODE FOUR` (30) | none, **not validated** |
| `test_deconv2` | `RUNTIME_ERROR` → **`EXIT_0`** | `OPTI MODE FOUR` (30) | none, **not validated** |
| `ortho-cu20` | `RUNTIME_ERROR` → **`EXIT_0`** | `VOLU` without `TRAN` or `ROTA` (58) | none, **not validated** |
| `traction` | `RUNTIME_ERROR` | `DROI`: one integer operand too many (79) | missing `ECRO` (144) |
| `poutre1` | `RUNTIME_ERROR` | `PLASTIQUE` refused for the element (63) | unchanged |
| `waam1` | `RUNTIME_ERROR` | missing `BIBLIO` (109) | unchanged |
| `waam6` | `RUNTIME_ERROR` | missing `POSI` (135) | unchanged |

| `verification_Cast3M/` | Execute | First failure at `29d3268` (line) | First failure at `202b609` (line) |
|---|---|---|---|
| `HHO_Mooney_LRGTreloar_Traction` | `RUNTIME_ERROR` | `OPTI ELEM POLY` (43) | unchanged |
| `MPI/A3` | `RUNTIME_ERROR`, now parses | undefined word used with `*` (8) | unchanged |
| `MPI/A3_coll` | `RUNTIME_ERROR`, now parses | missing `COLL` (10) | unchanged |
| `TEST_HHO/NortonHHO` | `RUNTIME_ERROR` | `MODE`: behaviour or element `NON_` (27) | unchanged |
| `TEST_MFRONT/MaterialProperty/test` | `RUNTIME_ERROR` | `MANU CHML` (37) | `MANU CHML`: value of type `TABLE` (40) |
| `TEST_MFRONT/norton/LogarithmicStrainNortonCreepUniaxialTesting` | `RUNTIME_ERROR` | missing `VENV` (23) | `EXTR`: rank out of range (24) |
| `mpi` | `RUNTIME_ERROR` | missing `COLL` (1) | unchanged |
| `test_amplificateur_gui` | `RUNTIME_ERROR` | `MATE`: parameter `TALP` unknown (130) | missing `VARI` (186) |
| `test_rest` | `RUNTIME_ERROR` | auxiliary file absent (6) | unchanged |
| `test_sauv` | `RUNTIME_ERROR` → **`EXIT_0`** | `ERRE 0` (106) | none, **not validated** |
| `test_trac` | `EXIT_0`, with warnings | none | unchanged, **not validated** |
| `visco2d` | `RUNTIME_ERROR` | `MODE`: behaviour or element `VISC` (90) | unchanged |

### Failure categories

| Category | `29d3268` | `202b609` | Change |
|---|---:|---:|---:|
| `unsupported_element_or_formulation` | 266 | 645 | +379 |
| `missing_operator` | 301 | 352 | +51 |
| `operator_gap_operand` | 257 | 207 | −50 |
| `missing_keyword_or_option` | 276 | 89 | −187 |
| `operator_gap_value` | 52 | 67 | +15 |
| `operator_gap_model` | 69 | 53 | −16 |
| `operator_gap_mesh` | 61 | 41 | −20 |
| `parse_syntax` | 215 | 24 | −191 |
| `undefined_word` | 7 | 17 | +10 |
| `missing_file` | 4 | 5 | +1 |
| `erre_raised` | 10 | 3 | −7 |
| `operator_gap_arithmetic` | 1 | 1 | 0 |

A higher count is not a regression in itself. Scripts freed from one blocker are
counted under the next.

### Top 25 remaining first-failure blockers

| # | Scripts | Was | Category | Blocker |
|---:|---:|---:|---|---|
| 1 | 145 | 0 | formulation | `MODE`: formulation `NAVI` |
| 2 | 96 | 17 | formulation | `MODE`: formulation `EULE` |
| 3 | 57 | 38 | formulation | `MODE`: behaviour or element `VISC` |
| 4 | 36 | 0 | formulation | `MODE`: formulation `DARC` |
| 5 | 32 | 23 | formulation | `MODE`: behaviour or element `NON_` |
| 6 | 28 | 25 | operator | `VARI` |
| 7 | 27 | 7 | operator | `EXECRXT` |
| 8 | 26 | 0 | model gap | `MATE`: parameter `YOUNG` unknown for the model |
| 9 | 23 | 13 | operator | `BRUI` |
| 10 | 23 | 6 | formulation | `MODE`: behaviour or element `FLUA` |
| 11 | 18 | 2 | operator | `DOMA` |
| 12 | 18 | 14 | formulation | `MODE`: formulation `DIFF` |
| 13 | 16 | 9 | operator | `DEPL` |
| 14 | 16 | 8 | operator | `TASS` |
| 15 | 15 | 7 | operand gap | `NOMC`: a string where an `MCHAML` is expected |
| 16 | 14 | 8 | operand gap | `PROG`: a string is refused |
| 17 | 13 | 8 | formulation | `MODE`: behaviour or element `CONS` |
| 18 | 12 | 1 | operator | `MESU` |
| 19 | 11 | 11 | operator | `HOMO` |
| 20 | 11 | 7 | operator | `VIDE` |
| 21 | 10 | 9 | operator | `TOPOPTIM` |
| 22 | 10 | 4 | undefined word | name withheld |
| 23 | 9 | 0 | keyword | `VOLU` of one surface without `TRAN` or `ROTA` |
| 24 | 9 | 4 | operator | `ARET` |
| 25 | 9 | 4 | operand gap | `COUT`: a point where a mesh is expected |

These 25 are the first error of 684 scripts. The full list of 429 blockers is in
the new `taxonomy.json`. `EULE`, `NAVI` and `DARC`, three fluid or porous-media
formulations, alone stop 277 scripts.

Of the baseline top 25, 17 no longer appear as a first failure. The other eight
are all still in this table: `VISC`, `VARI`, `NON_`, `EULE`, `DIFF`, `BRUI`,
`HOMO`, `DEPL`.

## Progression at `277b065`

The same 1,545 scripts, with the same hashes, limits and isolation, were run on
`277b065` (binary SHA-256
`638fe533eba2861b7b1ddb311e2b28c3d0fad5e303b18a30f7a44aac0f9c462e`).
**50 of 1,545 runs exit 0, against 41 at `202b609` and 26 at `29d3268`. Exit 0 is
not validation: no output has been compared with Cast3M, and stage 5 stays
`BLOCKED`, 0/1,545.**

Evidence: [`report/evidence/cast3m-2026-blackbox-277b065/`](../report/evidence/cast3m-2026-blackbox-277b065/PROVENANCE.md).
Both earlier archives are unchanged. To repeat the run on this revision:

```sh
python3 scripts/run_cast3m_2026_blackbox.py --binary target/release/gibiane \
  --out report/evidence/cast3m-2026-blackbox-277b065
```

### Stages, `29d3268` → `202b609` → `277b065`

The last column is the change from `202b609` to `277b065`.

| Stage | Outcome | `dgibi` (1,533) | `verification_Cast3M` (12) | Total | Change |
|---|---|---:|---:|---:|---:|
| 1 inventoried | listed, SHA-256 verified | 1533 → 1533 → 1533 | 12 → 12 → 12 | 1545 → 1545 → 1545 | 0 |
| 2 parse only | `PASS` | 1114 → 1455 → 1455 | 10 → 12 → 12 | 1124 → 1467 → 1467 | 0 |
| | `PARSE_ERROR` | 419 → 78 → 78 | 2 → 0 → 0 | 421 → 78 → 78 | 0 |
| | `TIMEOUT` (5 s) | 0 → 0 → 0 | 0 → 0 → 0 | 0 → 0 → 0 | 0 |
| 3 execute | `EXIT_0` | 25 → 39 → 48 | 1 → 2 → 2 | 26 → 41 → 50 | +9 |
| | `RUNTIME_ERROR` | 1508 → 1494 → 1485 | 11 → 10 → 10 | 1519 → 1504 → 1495 | −9 |
| | `TIMEOUT` (8 s) | 0 → 0 → 0 | 0 → 0 → 0 | 0 → 0 → 0 | 0 |
| 4 internal check | `EXIT_0_UNCHECKED` | 24 → 36 → 41 | 0 → 1 → 1 | 24 → 37 → 42 | +5 |
| | `EXIT_0_WITH_WARNINGS` | 1 → 3 → 7 | 1 → 1 → 1 | 2 → 4 → 8 | +4 |
| | `ERRE_RAISED` | 9 → 3 → 4 | 1 → 0 → 0 | 10 → 3 → 4 | +1 |
| | `ENGINE_DIAGNOSTIC` | 1499 → 1491 → 1481 | 10 → 10 → 10 | 1509 → 1501 → 1491 | −10 |
| 5 Cast3M oracle | **`BLOCKED`** | 0/1533 → 0/1533 → 0/1533 | 0/12 → 0/12 → 0/12 | **0/1,545 → 0/1,545 → 0/1,545** | 0 |

**Regressions: none in these stages.** All 41 scripts that exited 0 at `202b609`
still do, with the same stage 4 outcome, and so do the 26 of `29d3268`. No script
went from `PASS` to `PARSE_ERROR`. No run crashed or hit a time limit.

### Scripts that newly exit 0

None of these nine is validated.

| Script (`dgibi/`) | What stopped it at `202b609` (line) | Stage 4 |
|---|---|---|
| `bruipois` | missing `BRUI` (44) | unchecked |
| `dyna9` | `LIST`: no result to assign (90) | unchecked |
| `elas10` | missing `VARI` (186) | unchecked |
| `elas11` | missing `VARI` (164) | unchecked |
| `gdep2ma` | `MATE`: parameter `YOUNG` unknown (18) | with warnings |
| `tran10` | `LIST`: no result to assign (144) | unchecked |
| `tran12` | `LIST`: no result to assign (157) | with warnings |
| `tran13` | `LIST`: no result to assign (158) | with warnings |
| `tran14` | `LIST`: no result to assign (158) | with warnings |

Of the 50 scripts that exit 0, 22 contain the word `ERRE`. The other 28 check
nothing that we can observe.

### Scripts that still fail

1,495 scripts fail in both campaigns. 1,245 stop on the same error at the same
line. The other 250 have a new first failure: 187 on a later line, 58 on the same
line and 5 on an earlier line.

These five now stop inside a procedure written higher in the file and called
later: `kres_cd1`, `kres_cd2`, `kreslap2` and `nlin_te_unstat` on the missing
`ININLIN`, `redumode` on the `MODE` behaviour `CONS`.

The binary knows 177 notice names, against 168 at `202b609`.

The added `ERRE_RAISED` is `tran8`, which stopped on `LIST` before. It now reaches
its own final check and fails it with `ERRE 5` (192): our `PASAPAS` result table has
no `REACTIONS_THERMIQUES` entry. The temperature it also checks is within the
script's own tolerance.

### Highlighted cases

All are `BLOCKED` at stage 5. All pass the parse stage.

| Script | Execute at `277b065` | First failure at `29d3268` (line) | At `202b609` (line) | At `277b065` (line) |
|---|---|---|---|---|
| `test_deconv1` | `EXIT_0` | `OPTI MODE FOUR` (30) | none | none, **not validated** |
| `test_deconv2` | `EXIT_0` | `OPTI MODE FOUR` (30) | none | none, **not validated** |
| `ortho-cu20` | `EXIT_0` | `VOLU` without `TRAN` or `ROTA` (58) | none | none, **not validated** |
| `traction` | `RUNTIME_ERROR` | `DROI`: one integer operand too many (79) | missing `ECRO` (144) | unchanged |
| `poutre1` | `RUNTIME_ERROR` | `PLASTIQUE` refused for the element (63) | unchanged | unchanged |
| `waam1` | `RUNTIME_ERROR` | missing `BIBLIO` (109) | unchanged | unchanged |
| `waam6` | `RUNTIME_ERROR` | missing `POSI` (135) | unchanged | unchanged |

| `verification_Cast3M/` | Execute at `277b065` | First failure at `29d3268` (line) | At `202b609` (line) | At `277b065` (line) |
|---|---|---|---|---|
| `HHO_Mooney_LRGTreloar_Traction` | `RUNTIME_ERROR` | `OPTI ELEM POLY` (43) | unchanged | unchanged |
| `MPI/A3` | `RUNTIME_ERROR` | undefined word used with `*` (8) | unchanged | unchanged |
| `MPI/A3_coll` | `RUNTIME_ERROR` | missing `COLL` (10) | unchanged | unchanged |
| `TEST_HHO/NortonHHO` | `RUNTIME_ERROR` | `MODE`: behaviour or element `NON_` (27) | unchanged | unchanged |
| `TEST_MFRONT/MaterialProperty/test` | `RUNTIME_ERROR` | `MANU CHML` (37) | `MANU CHML`: value of type `TABLE` (40) | unchanged |
| `TEST_MFRONT/norton/LogarithmicStrainNortonCreepUniaxialTesting` | `RUNTIME_ERROR` | missing `VENV` (23) | `EXTR`: rank out of range (24) | unchanged |
| `mpi` | `RUNTIME_ERROR` | missing `COLL` (1) | unchanged | unchanged |
| `test_amplificateur_gui` | `RUNTIME_ERROR` | `MATE`: parameter `TALP` unknown (130) | missing `VARI` (186) | `VECT`: `FX` refused as a colour (207) |
| `test_rest` | `RUNTIME_ERROR` | auxiliary file absent (6) | unchanged | unchanged |
| `test_sauv` | `EXIT_0` | `ERRE 0` (106) | none | none, **not validated** |
| `test_trac` | `EXIT_0`, with warnings | none | none | none, **not validated** |
| `visco2d` | `RUNTIME_ERROR` | `MODE`: behaviour or element `VISC` (90) | unchanged | unchanged |

`visco2d` does not benefit from the viscoelasticity added since `202b609`: the
`VISC` blocker still stops the same number of scripts, 57.

### Failure categories

The last column is the change from `202b609` to `277b065`.

| Category | `29d3268` | `202b609` | `277b065` | Change |
|---|---:|---:|---:|---:|
| `unsupported_element_or_formulation` | 266 | 645 | 686 | +41 |
| `missing_operator` | 301 | 352 | 284 | −68 |
| `operator_gap_operand` | 257 | 207 | 177 | −30 |
| `missing_keyword_or_option` | 276 | 89 | 115 | +26 |
| `operator_gap_value` | 52 | 67 | 89 | +22 |
| `operator_gap_mesh` | 61 | 41 | 54 | +13 |
| `operator_gap_model` | 69 | 53 | 29 | −24 |
| `parse_syntax` | 215 | 24 | 28 | +4 |
| `undefined_word` | 7 | 17 | 21 | +4 |
| `missing_file` | 4 | 5 | 5 | 0 |
| `erre_raised` | 10 | 3 | 4 | +1 |
| `operator_gap_singular` | 0 | 0 | 2 | +2 |
| `operator_gap_arithmetic` | 1 | 1 | 1 | 0 |

As before, a higher count is not a regression in itself: scripts freed from one
blocker are counted under the next.

### Top 25 remaining first-failure blockers

| # | `277b065` | `202b609` | `29d3268` | Category | Blocker |
|---:|---:|---:|---:|---|---|
| 1 | 160 | 145 | 0 | formulation | `MODE`: formulation `NAVI` |
| 2 | 114 | 96 | 17 | formulation | `MODE`: formulation `EULE` |
| 3 | 57 | 57 | 38 | formulation | `MODE`: behaviour or element `VISC` |
| 4 | 36 | 36 | 0 | formulation | `MODE`: formulation `DARC` |
| 5 | 32 | 32 | 23 | formulation | `MODE`: behaviour or element `NON_` |
| 6 | 27 | 27 | 7 | operator | `EXECRXT` |
| 7 | 24 | 18 | 2 | operator | `DOMA` |
| 8 | 16 | 1 | 1 | formulation | `MODE`: behaviour or element `POLY` |
| 9 | 15 | 13 | 8 | formulation | `MODE`: behaviour or element `CONS` |
| 10 | 13 | 4 | 3 | operator | `@REPERE` |
| 11 | 12 | 8 | 0 | operator | `ININLIN` |
| 12 | 12 | 0 | 0 | value gap | `EVOL`: component `BLEU` absent from the `CHPOINT` |
| 13 | 12 | 10 | 4 | undefined word | name withheld |
| 14 | 11 | 11 | 11 | operator | `HOMO` |
| 15 | 11 | 10 | 9 | operator | `TOPOPTIM` |
| 16 | 11 | 7 | 2 | operand gap | `CHAN`: a mesh where an `MMODEL` is expected |
| 17 | 10 | 7 | 4 | formulation | `MODE`: behaviour or element `TUYA` |
| 18 | 9 | 9 | 0 | keyword | `VOLU` of one surface without `TRAN` or `ROTA` |
| 19 | 9 | 7 | 1 | operator | `COMP` |
| 20 | 9 | 8 | 6 | operator | `TRIA` |
| 21 | 9 | 2 | 1 | mesh gap | `COUT`: side not made of the `SEG2` that `OPTI ELEM` requires |
| 22 | 9 | 7 | 6 | mesh gap | `SURF`: branched or badly oriented line |
| 23 | 9 | 1 | 1 | formulation | `MODE`: behaviour or element `NORT` |
| 24 | 9 | 9 | 6 | formulation | `MODE`: formulation `CHAR` |
| 25 | 9 | 9 | 7 | formulation | `OPTI MODE PLAN GENE` |

These 25 are the first error of 645 scripts. The full list of 462 blockers is in
the new `taxonomy.json`. `NAVI`, `EULE` and `DARC` alone stop 310 scripts,
against 277 at `202b609`.

Of the `202b609` top 25, 13 no longer appear as a first failure: `VARI`, the
`YOUNG` parameter, `BRUI`, `FLUA`, `DIFF`, `DEPL`, `TASS`, `NOMC` and `PROG` given a
string, `MESU`, `VIDE`, `ARET`, and `COUT` given a point. The other 12 are all still
in this table. Of the 18 scripts that stopped on the `DIFF` formulation, nine now
stop on `EVOL`, which takes `BLEU` as a component name, and none exits 0.

## Progression at `dbac498`

The same 1,545 scripts, with the same hashes, limits and isolation, were run on
`dbac498` (binary SHA-256
`bdd7fe09d2c2b8adac803d603ae7e5bd8e79d8936215a6bbecff45471e61e41d`).
**53 of 1,545 runs exit 0, against 50 at `277b065`, 41 at `202b609` and 26 at
`29d3268`. Exit 0 is not validation: no output has been compared with Cast3M, and
stage 5 stays `BLOCKED`, 0/1,545.**

Evidence: [`report/evidence/cast3m-2026-blackbox-dbac498/`](../report/evidence/cast3m-2026-blackbox-dbac498/PROVENANCE.md).
The three earlier archives are unchanged. To repeat the run on this revision:

```sh
python3 scripts/run_cast3m_2026_blackbox.py --binary target/release/gibiane \
  --out report/evidence/cast3m-2026-blackbox-dbac498
```

### Stages, `29d3268` → `202b609` → `277b065` → `dbac498`

The last column is the change from `277b065` to `dbac498`.

| Stage | Outcome | `dgibi` (1,533) | `verification_Cast3M` (12) | Total | Change |
|---|---|---:|---:|---:|---:|
| 1 inventoried | listed, SHA-256 verified | 1533 → 1533 → 1533 → 1533 | 12 → 12 → 12 → 12 | 1545 → 1545 → 1545 → 1545 | 0 |
| 2 parse only | `PASS` | 1114 → 1455 → 1455 → 1455 | 10 → 12 → 12 → 12 | 1124 → 1467 → 1467 → 1467 | 0 |
| | `PARSE_ERROR` | 419 → 78 → 78 → 78 | 2 → 0 → 0 → 0 | 421 → 78 → 78 → 78 | 0 |
| | `TIMEOUT` (5 s) | 0 → 0 → 0 → 0 | 0 → 0 → 0 → 0 | 0 → 0 → 0 → 0 | 0 |
| 3 execute | `EXIT_0` | 25 → 39 → 48 → 50 | 1 → 2 → 2 → 3 | 26 → 41 → 50 → 53 | +3 |
| | `RUNTIME_ERROR` | 1508 → 1494 → 1485 → 1483 | 11 → 10 → 10 → 9 | 1519 → 1504 → 1495 → 1492 | −3 |
| | `TIMEOUT` (8 s) | 0 → 0 → 0 → 0 | 0 → 0 → 0 → 0 | 0 → 0 → 0 → 0 | 0 |
| 4 internal check | `EXIT_0_UNCHECKED` | 24 → 36 → 41 → 42 | 0 → 1 → 1 → 1 | 24 → 37 → 42 → 43 | +1 |
| | `EXIT_0_WITH_WARNINGS` | 1 → 3 → 7 → 8 | 1 → 1 → 1 → 2 | 2 → 4 → 8 → 10 | +2 |
| | `ERRE_RAISED` | 9 → 3 → 4 → 3 | 1 → 0 → 0 → 0 | 10 → 3 → 4 → 3 | −1 |
| | `ENGINE_DIAGNOSTIC` | 1499 → 1491 → 1481 → 1480 | 10 → 10 → 10 → 9 | 1509 → 1501 → 1491 → 1489 | −2 |
| 5 Cast3M oracle | **`BLOCKED`** | 0/1533 → 0/1533 → 0/1533 → 0/1533 | 0/12 → 0/12 → 0/12 → 0/12 | **0/1,545 → 0/1,545 → 0/1,545 → 0/1,545** | 0 |

**Regressions against `277b065`: none in these stages.** All 50 scripts that exited
0 still do, with the same stage 4 outcome. No script went from `PASS` to
`PARSE_ERROR`. No run crashed or hit a time limit.

### Scripts that newly exit 0

None of these three is validated.

| Script | What stopped it at `277b065` (line) | Stage 4 |
|---|---|---|
| `precont4` | `EVOL`: `ROUG` taken as a component name (55) | unchecked |
| `tran8` | its own check, `ERRE 5` (192) | with warnings |
| `verification_Cast3M/test_amplificateur_gui` | `VECT`: `FX` refused as a colour (207) | with warnings |

`tran8` used to fail its final check because our `PASAPAS` result table had no
`REACTIONS_THERMIQUES` entry. The entry now exists and the script raises no error.
Its warning says that `PASAPAS` ignores the index `PROCEDURE_THERMIQUE`. The warning
of `test_amplificateur_gui` says that its drawings are skipped, so this run does not
exercise the `VECT` pictures.

Of the 53 scripts that exit 0, 25 contain the word `ERRE`. The other 28 check
nothing that we can observe.

### Scripts that still fail

1,492 scripts fail in both campaigns. 1,395 stop on the same error at the same
line. The other 97 have a new first failure: 29 on a later line, 68 on the same line
and none on an earlier line.

The binary knows 177 notice names, as at `277b065`: this step added options and
behaviours, not operator names.

**Viscoplasticity frees no script yet.** At `277b065`, 57 scripts stopped on the
`MODE` behaviour `VISC`. At `dbac498`:

- 46 ask for a `VISCOPLASTIQUE` law other than `PARFAIT` and `CHABOCHE`, which is
  refused by name.
- 5 are refused because the model already has another behaviour.
- 2 still stop on a behaviour that starts with `VISC`.
- 4 get past the behaviour: `chaboche1` and `chaboche2` stop on the same line on
  `BBAR`, `test_CHAB_SINH_X` on the unknown parameter `RI`, and `vpparf1` on a
  `YOUN` that varies.

The single `VISC` blocker is thus split into smaller ones. Its absence from the table
below does not mean that these scripts run.

**Colours.** The 15 scripts that stopped on `EVOL` reading a colour as a component,
and the 5 that stopped on `VECT` reading a component as a colour, all get past that
error. Twelve of the 15 now stop on the missing `SORE`.

**`VOLU` of a closed envelope.** Of the 9 scripts that stopped there, 5 get further.
The other 4 ask for prisms or hexahedra, which are refused.

### Highlighted cases

All are `BLOCKED` at stage 5. All pass the parse stage at `dbac498`.

| Script | Execute at `dbac498` | First failure at `29d3268` (line) | At `202b609` (line) | At `277b065` (line) | At `dbac498` (line) |
|---|---|---|---|---|---|
| `tran8` | **`EXIT_0`**, with warnings | `LIST`: no result to assign (142) | unchanged | `ERRE 5` (192) | none, **not validated** |
| `test_deconv1` | `EXIT_0` | `OPTI MODE FOUR` (30) | none | none | none, **not validated** |
| `test_deconv2` | `EXIT_0` | `OPTI MODE FOUR` (30) | none | none | none, **not validated** |
| `ortho-cu20` | `EXIT_0` | `VOLU` without `TRAN` or `ROTA` (58) | none | none | none, **not validated** |
| `traction` | `RUNTIME_ERROR` | `DROI`: one integer operand too many (79) | missing `ECRO` (144) | unchanged | unchanged |
| `poutre1` | `RUNTIME_ERROR` | `PLASTIQUE` refused for the element (63) | unchanged | unchanged | unchanged |
| `waam1` | `RUNTIME_ERROR` | missing `BIBLIO` (109) | unchanged | unchanged | unchanged |
| `waam6` | `RUNTIME_ERROR` | missing `POSI` (135) | unchanged | unchanged | unchanged |

| `verification_Cast3M/` | Execute at `dbac498` | First failure at `29d3268` (line) | At `202b609` (line) | At `277b065` (line) | At `dbac498` (line) |
|---|---|---|---|---|---|
| `HHO_Mooney_LRGTreloar_Traction` | `RUNTIME_ERROR` | `OPTI ELEM POLY` (43) | unchanged | unchanged | unchanged |
| `MPI/A3` | `RUNTIME_ERROR` | undefined word used with `*` (8) | unchanged | unchanged | unchanged |
| `MPI/A3_coll` | `RUNTIME_ERROR` | missing `COLL` (10) | unchanged | unchanged | unchanged |
| `TEST_HHO/NortonHHO` | `RUNTIME_ERROR` | `MODE`: behaviour or element `NON_` (27) | unchanged | unchanged | unchanged |
| `TEST_MFRONT/MaterialProperty/test` | `RUNTIME_ERROR` | `MANU CHML` (37) | `MANU CHML`: value of type `TABLE` (40) | unchanged | unchanged |
| `TEST_MFRONT/norton/LogarithmicStrainNortonCreepUniaxialTesting` | `RUNTIME_ERROR` | missing `VENV` (23) | `EXTR`: rank out of range (24) | unchanged | unchanged |
| `mpi` | `RUNTIME_ERROR` | missing `COLL` (1) | unchanged | unchanged | unchanged |
| `test_amplificateur_gui` | **`EXIT_0`**, with warnings | `MATE`: parameter `TALP` unknown (130) | missing `VARI` (186) | `VECT`: `FX` refused as a colour (207) | none, **not validated** |
| `test_rest` | `RUNTIME_ERROR` | auxiliary file absent (6) | unchanged | unchanged | unchanged |
| `test_sauv` | `EXIT_0` | `ERRE 0` (106) | none | none | none, **not validated** |
| `test_trac` | `EXIT_0`, with warnings | none | none | none | none, **not validated** |
| `visco2d` | `RUNTIME_ERROR` | `MODE`: behaviour or element `VISC` (90) | unchanged | unchanged | `MODE`: `VISCOPLASTIQUE` law other than `PARFAIT` and `CHABOCHE` (90) |

### Failure categories

The last column is the change from `277b065` to `dbac498`.

| Category | `29d3268` | `202b609` | `277b065` | `dbac498` | Change |
|---|---:|---:|---:|---:|---:|
| `unsupported_element_or_formulation` | 266 | 645 | 686 | 685 | −1 |
| `missing_operator` | 301 | 352 | 284 | 299 | +15 |
| `operator_gap_operand` | 257 | 207 | 177 | 173 | −4 |
| `missing_keyword_or_option` | 276 | 89 | 115 | 121 | +6 |
| `operator_gap_value` | 52 | 67 | 89 | 68 | −21 |
| `operator_gap_mesh` | 61 | 41 | 54 | 50 | −4 |
| `operator_gap_model` | 69 | 53 | 29 | 35 | +6 |
| `parse_syntax` | 215 | 24 | 28 | 28 | 0 |
| `undefined_word` | 7 | 17 | 21 | 22 | +1 |
| `missing_file` | 4 | 5 | 5 | 5 | 0 |
| `erre_raised` | 10 | 3 | 4 | 3 | −1 |
| `operator_gap_singular` | 0 | 0 | 2 | 2 | 0 |
| `operator_gap_arithmetic` | 1 | 1 | 1 | 1 | 0 |

As before, a higher count is not a regression in itself: scripts freed from one
blocker are counted under the next.

### Top 25 remaining first-failure blockers

| # | `dbac498` | `277b065` | `202b609` | `29d3268` | Category | Blocker |
|---:|---:|---:|---:|---:|---|---|
| 1 | 163 | 160 | 145 | 0 | formulation | `MODE`: formulation `NAVI` |
| 2 | 114 | 114 | 96 | 17 | formulation | `MODE`: formulation `EULE` |
| 3 | 36 | 36 | 36 | 0 | formulation | `MODE`: formulation `DARC` |
| 4 | 32 | 32 | 32 | 23 | formulation | `MODE`: behaviour or element `NON_` |
| 5 | 27 | 27 | 27 | 7 | operator | `EXECRXT` |
| 6 | 24 | 24 | 18 | 2 | operator | `DOMA` |
| 7 | 16 | 16 | 1 | 1 | formulation | `MODE`: behaviour or element `POLY` |
| 8 | 15 | 15 | 13 | 8 | formulation | `MODE`: behaviour or element `CONS` |
| 9 | 13 | 13 | 4 | 3 | operator | `@REPERE` |
| 10 | 13 | 1 | 1 | 0 | operator | `SORE` |
| 11 | 13 | 12 | 10 | 4 | undefined word | name withheld |
| 12 | 12 | 12 | 8 | 0 | operator | `ININLIN` |
| 13 | 11 | 11 | 11 | 11 | operator | `HOMO` |
| 14 | 11 | 11 | 10 | 9 | operator | `TOPOPTIM` |
| 15 | 11 | 11 | 7 | 2 | operand gap | `CHAN`: a mesh where an `MMODEL` is expected |
| 16 | 10 | 10 | 7 | 4 | formulation | `MODE`: behaviour or element `TUYA` |
| 17 | 9 | 9 | 7 | 1 | operator | `COMP` |
| 18 | 9 | 9 | 8 | 6 | operator | `TRIA` |
| 19 | 9 | 9 | 2 | 1 | mesh gap | `COUT`: side not made of the `SEG2` that `OPTI ELEM` requires |
| 20 | 9 | 9 | 7 | 6 | mesh gap | `SURF`: branched or badly oriented line |
| 21 | 9 | 9 | 1 | 1 | formulation | `MODE`: behaviour or element `NORT` |
| 22 | 9 | 9 | 9 | 6 | formulation | `MODE`: formulation `CHAR` |
| 23 | 9 | 9 | 9 | 7 | formulation | `OPTI MODE PLAN GENE` |
| 24 | 8 | 7 | 5 | 4 | keyword | `MATE`: parameter `YOUN` that varies (`EVOLUTIO`) |
| 25 | 8 | 8 | 8 | 6 | operator | `CER3` |

These 25 are the first error of 600 scripts. Six more blockers also stop 8 scripts
each; as in the earlier tables, ties are in the order of `taxonomy.json`, whose full
list has 478 blockers. `NAVI`, `EULE` and `DARC` alone stop 313 scripts, against 310
at `277b065`.

Of the `277b065` top 25, three no longer appear as a first failure: `VISC`, now split
by law, `EVOL` given `BLEU`, and `VOLU` of one surface. The other 22 are all still in
this table. `SORE`, the varying `YOUN` and `CER3` are new to it.

## Progression at `6a0d5ac`

The same 1,545 scripts, with the same hashes, limits and isolation, were run on
`6a0d5ac` (binary SHA-256
`48fdf92026f55fa272a27e3baa622ff86e952107b48ba56f6ef33a051c2fe4a4`).
**63 of 1,545 runs exit 0, against 53 at `dbac498`, 50 at `277b065`, 41 at `202b609`
and 26 at `29d3268`. Exit 0 is not validation: no output has been compared with
Cast3M, and stage 5 stays `BLOCKED`, 0/1,545.**

Evidence: [`report/evidence/cast3m-2026-blackbox-6a0d5ac/`](../report/evidence/cast3m-2026-blackbox-6a0d5ac/PROVENANCE.md).
The four earlier archives are unchanged. To repeat the run on this revision:

```sh
python3 scripts/run_cast3m_2026_blackbox.py --binary target/release/gibiane \
  --out report/evidence/cast3m-2026-blackbox-6a0d5ac
```

### Stages, `29d3268` → `202b609` → `277b065` → `dbac498` → `6a0d5ac`

The last column is the change from `dbac498` to `6a0d5ac`.

| Stage | Outcome | `dgibi` (1,533) | `verification_Cast3M` (12) | Total | Change |
|---|---|---:|---:|---:|---:|
| 1 inventoried | listed, SHA-256 verified | 1533 → 1533 → 1533 → 1533 → 1533 | 12 → 12 → 12 → 12 → 12 | 1545 → 1545 → 1545 → 1545 → 1545 | 0 |
| 2 parse only | `PASS` | 1114 → 1455 → 1455 → 1455 → 1455 | 10 → 12 → 12 → 12 → 12 | 1124 → 1467 → 1467 → 1467 → 1467 | 0 |
| | `PARSE_ERROR` | 419 → 78 → 78 → 78 → 78 | 2 → 0 → 0 → 0 → 0 | 421 → 78 → 78 → 78 → 78 | 0 |
| | `TIMEOUT` (5 s) | 0 → 0 → 0 → 0 → 0 | 0 → 0 → 0 → 0 → 0 | 0 → 0 → 0 → 0 → 0 | 0 |
| 3 execute | `EXIT_0` | 25 → 39 → 48 → 50 → 60 | 1 → 2 → 2 → 3 → 3 | 26 → 41 → 50 → 53 → 63 | +10 |
| | `RUNTIME_ERROR` | 1508 → 1494 → 1485 → 1483 → 1473 | 11 → 10 → 10 → 9 → 9 | 1519 → 1504 → 1495 → 1492 → 1482 | −10 |
| | `TIMEOUT` (8 s) | 0 → 0 → 0 → 0 → 0 | 0 → 0 → 0 → 0 → 0 | 0 → 0 → 0 → 0 → 0 | 0 |
| 4 internal check | `EXIT_0_UNCHECKED` | 24 → 36 → 41 → 42 → 52 | 0 → 1 → 1 → 1 → 1 | 24 → 37 → 42 → 43 → 53 | +10 |
| | `EXIT_0_WITH_WARNINGS` | 1 → 3 → 7 → 8 → 8 | 1 → 1 → 1 → 2 → 2 | 2 → 4 → 8 → 10 → 10 | 0 |
| | `ERRE_RAISED` | 9 → 3 → 4 → 3 → 5 | 1 → 0 → 0 → 0 → 0 | 10 → 3 → 4 → 3 → 5 | +2 |
| | `ENGINE_DIAGNOSTIC` | 1499 → 1491 → 1481 → 1480 → 1468 | 10 → 10 → 10 → 9 → 9 | 1509 → 1501 → 1491 → 1489 → 1477 | −12 |
| 5 Cast3M oracle | **`BLOCKED`** | 0/1533 → 0/1533 → 0/1533 → 0/1533 → 0/1533 | 0/12 → 0/12 → 0/12 → 0/12 → 0/12 | **0/1,545 → 0/1,545 → 0/1,545 → 0/1,545 → 0/1,545** | 0 |

**Regressions against `dbac498`: none in these stages.** All 53 scripts that exited 0
still do, with the same stage 4 outcome. No script went from `PASS` to `PARSE_ERROR`.
No run crashed or hit a time limit.

This compares outcomes, not computed values. On our own corpora, the
[replay of the same revision](../report/evidence/final-6a0d5ac/PROVENANCE.md) has no
failure, again without any comparison with Cast3M.

### Scripts that newly exit 0

None of these ten is validated.

| Script (`dgibi/`) | What stopped it at `dbac498` (line) | Stage 4 | Stage 5 |
|---|---|---|---|
| `elas19` | `OPTI MODE PLAN GENE` (65) | unchecked | `BLOCKED`, **not validated** |
| `plas6` | `INTG`: an `EVOLUTIO` where an `MMODEL` is expected (228) | unchecked | `BLOCKED`, **not validated** |
| `plas7` | `INTG`: an `EVOLUTIO` where an `MMODEL` is expected (234) | unchecked | `BLOCKED`, **not validated** |
| `posi` | missing `POSI` (28) | unchecked | `BLOCKED`, **not validated** |
| `soret_2` | missing `SORE` (82) | unchecked | `BLOCKED`, **not validated** |
| `soret_7` | missing `SORE` (83) | unchecked | `BLOCKED`, **not validated** |
| `soret_8` | missing `SORE` (83) | unchecked | `BLOCKED`, **not validated** |
| `soret_9` | missing `SORE` (83) | unchecked | `BLOCKED`, **not validated** |
| `soret_10` | missing `SORE` (83) | unchecked | `BLOCKED`, **not validated** |
| `test_pres_cham` | `CHAN`: a mesh where an `MMODEL` is expected (81) | unchecked | `BLOCKED`, **not validated** |

Of the 63 scripts that exit 0, 28 contain the word `ERRE`. The other 35 check nothing
that we can observe. Of the ten new ones, only `elas19`, `plas6` and `plas7` contain it.

### Scripts that still fail

1,482 scripts fail in both campaigns. 1,326 stop on the same error at the same line. The
other 156 have a new first failure: 120 on a later line, 29 on the same line and 7 on an
earlier line.

These seven, `drop`, `nlin-mchaml`, `raft1`, `raft2`, `stokes_lagaug`, `trainee_2d` and
`trainee_3d`, now stop inside a procedure written higher in the file and called later.

The binary knows 185 notice names, against 177 at `dbac498`.

**Two scripts now fail their own check.** `soret_1` and `ligne` stopped before on the
missing `SORE` and `CER3`. They now reach an `ERRE 5`, at lines 107 and 210. This
campaign does not say whether our result is wrong or something else differs. They should
be looked at first.

**Diffusion.** The 13 scripts that stopped on the missing `SORE` all get past it: 5 exit
0, `soret_1` fails its own check, and 7 stop on `ERF`, which we do not have as a function.

**Varying `YOUN`.** The 8 scripts that stopped on it still fail, all in `MATE`: 3 on a
value out of bounds, 2 on an element or behaviour that does not accept it, 2 on a
variable other than the temperature, and `vpparf1` on a `RHO` that varies.

**`OPTI MODE PLAN GENE`.** Of the 9 scripts that stopped there, `elas19` exits 0. The
other 8 stop on a behaviour or a material parameter.

**`TRIA`.** None of the 9 scripts that stopped on it exits 0. Five now stop on its
`TOPO` option.

### Highlighted cases

All are `BLOCKED` at stage 5. All pass the parse stage at `6a0d5ac`.

| Script | Execute at `6a0d5ac` | First failure at `29d3268` (line) | At `202b609` (line) | At `277b065` (line) | At `dbac498` (line) | At `6a0d5ac` (line) |
|---|---|---|---|---|---|---|
| `traction` | `RUNTIME_ERROR` | `DROI`: one integer operand too many (79) | missing `ECRO` (144) | unchanged | unchanged | `ET`: a real joined to a `LISTREEL` (195) |
| `waam6` | `RUNTIME_ERROR` | missing `POSI` (135) | unchanged | unchanged | unchanged | `-`: one integer operand too many (186) |
| `vpparf1` | `RUNTIME_ERROR` | `MODE`: behaviour or element `VISC` (48) | unchanged | unchanged | `MATE`: `YOUN` that varies (119) | `MATE`: `RHO` that varies (119) |
| `elas19` | **`EXIT_0`** | `OPTI MODE PLAN GENE` (65) | unchanged | unchanged | unchanged | none, **not validated** |
| `tran8` | `EXIT_0`, with warnings | `LIST`: no result to assign (142) | unchanged | `ERRE 5` (192) | none | none, **not validated** |
| `test_deconv1` | `EXIT_0` | `OPTI MODE FOUR` (30) | none | none | none | none, **not validated** |
| `test_deconv2` | `EXIT_0` | `OPTI MODE FOUR` (30) | none | none | none | none, **not validated** |
| `ortho-cu20` | `EXIT_0` | `VOLU` without `TRAN` or `ROTA` (58) | none | none | none | none, **not validated** |
| `poutre1` | `RUNTIME_ERROR` | `PLASTIQUE` refused for the element (63) | unchanged | unchanged | unchanged | unchanged |
| `waam1` | `RUNTIME_ERROR` | missing `BIBLIO` (109) | unchanged | unchanged | unchanged | unchanged |

| `verification_Cast3M/` | Execute at `6a0d5ac` | First failure at `29d3268` (line) | At `202b609` (line) | At `277b065` (line) | At `dbac498` (line) | At `6a0d5ac` (line) |
|---|---|---|---|---|---|---|
| `HHO_Mooney_LRGTreloar_Traction` | `RUNTIME_ERROR` | `OPTI ELEM POLY` (43) | unchanged | unchanged | unchanged | unchanged |
| `MPI/A3` | `RUNTIME_ERROR` | undefined word used with `*` (8) | unchanged | unchanged | unchanged | unchanged |
| `MPI/A3_coll` | `RUNTIME_ERROR` | missing `COLL` (10) | unchanged | unchanged | unchanged | unchanged |
| `TEST_HHO/NortonHHO` | `RUNTIME_ERROR` | `MODE`: behaviour or element `NON_` (27) | unchanged | unchanged | unchanged | unchanged |
| `TEST_MFRONT/MaterialProperty/test` | `RUNTIME_ERROR` | `MANU CHML` (37) | `MANU CHML`: value of type `TABLE` (40) | unchanged | unchanged | unchanged |
| `TEST_MFRONT/norton/LogarithmicStrainNortonCreepUniaxialTesting` | `RUNTIME_ERROR` | missing `VENV` (23) | `EXTR`: rank out of range (24) | unchanged | unchanged | unchanged |
| `mpi` | `RUNTIME_ERROR` | missing `COLL` (1) | unchanged | unchanged | unchanged | unchanged |
| `test_amplificateur_gui` | `EXIT_0`, with warnings | `MATE`: parameter `TALP` unknown (130) | missing `VARI` (186) | `VECT`: `FX` refused as a colour (207) | none | none, **not validated** |
| `test_rest` | `RUNTIME_ERROR` | auxiliary file absent (6) | unchanged | unchanged | unchanged | unchanged |
| `test_sauv` | `EXIT_0` | `ERRE 0` (106) | none | none | none | none, **not validated** |
| `test_trac` | `EXIT_0`, with warnings | none | none | none | none | none, **not validated** |
| `visco2d` | `RUNTIME_ERROR` | `MODE`: behaviour or element `VISC` (90) | unchanged | unchanged | `MODE`: `VISCOPLASTIQUE` law other than `PARFAIT` and `CHABOCHE` (90) | unchanged |

No `verification_Cast3M` script changed since `dbac498`.

### Failure categories

The last column is the change from `dbac498` to `6a0d5ac`.

| Category | `29d3268` | `202b609` | `277b065` | `dbac498` | `6a0d5ac` | Change |
|---|---:|---:|---:|---:|---:|---:|
| `unsupported_element_or_formulation` | 266 | 645 | 686 | 685 | 702 | +17 |
| `missing_operator` | 301 | 352 | 284 | 299 | 266 | −33 |
| `operator_gap_operand` | 257 | 207 | 177 | 173 | 172 | −1 |
| `missing_keyword_or_option` | 276 | 89 | 115 | 121 | 123 | +2 |
| `operator_gap_value` | 52 | 67 | 89 | 68 | 68 | 0 |
| `operator_gap_mesh` | 61 | 41 | 54 | 50 | 55 | +5 |
| `parse_syntax` | 215 | 24 | 28 | 28 | 31 | +3 |
| `operator_gap_model` | 69 | 53 | 29 | 35 | 28 | −7 |
| `undefined_word` | 7 | 17 | 21 | 22 | 24 | +2 |
| `missing_file` | 4 | 5 | 5 | 5 | 5 | 0 |
| `erre_raised` | 10 | 3 | 4 | 3 | 5 | +2 |
| `operator_gap_singular` | 0 | 0 | 2 | 2 | 2 | 0 |
| `operator_gap_arithmetic` | 1 | 1 | 1 | 1 | 1 | 0 |

As before, a higher count is not a regression in itself: scripts freed from one
blocker are counted under the next.

### Top 25 remaining first-failure blockers

| # | `6a0d5ac` | `dbac498` | `277b065` | `202b609` | `29d3268` | Category | Blocker |
|---:|---:|---:|---:|---:|---:|---|---|
| 1 | 169 | 163 | 160 | 145 | 0 | formulation | `MODE`: formulation `NAVI` |
| 2 | 114 | 114 | 114 | 96 | 17 | formulation | `MODE`: formulation `EULE` |
| 3 | 46 | 36 | 36 | 36 | 0 | formulation | `MODE`: formulation `DARC` |
| 4 | 32 | 32 | 32 | 32 | 23 | formulation | `MODE`: behaviour or element `NON_` |
| 5 | 27 | 27 | 27 | 27 | 7 | operator | `EXECRXT` |
| 6 | 25 | 24 | 24 | 18 | 2 | operator | `DOMA` |
| 7 | 16 | 15 | 15 | 13 | 8 | formulation | `MODE`: behaviour or element `CONS` |
| 8 | 16 | 16 | 16 | 1 | 1 | formulation | `MODE`: behaviour or element `POLY` |
| 9 | 13 | 13 | 13 | 4 | 3 | operator | `@REPERE` |
| 10 | 13 | 12 | 12 | 8 | 0 | operator | `ININLIN` |
| 11 | 13 | 13 | 12 | 10 | 4 | undefined word | name withheld |
| 12 | 11 | 11 | 11 | 10 | 9 | operator | `TOPOPTIM` |
| 13 | 11 | 10 | 10 | 7 | 4 | formulation | `MODE`: behaviour or element `TUYA` |
| 14 | 10 | 6 | 2 | 2 | 1 | formulation | `MODE`: behaviour or element `BBAR` |
| 15 | 9 | 9 | 9 | 7 | 1 | operator | `COMP` |
| 16 | 9 | 9 | 9 | 2 | 1 | mesh gap | `COUT`: side not made of the `SEG2` that `OPTI ELEM` requires |
| 17 | 9 | 9 | 9 | 7 | 6 | mesh gap | `SURF`: branched or badly oriented line |
| 18 | 9 | 9 | 9 | 9 | 6 | formulation | `MODE`: formulation `CHAR` |
| 19 | 8 | 8 | 8 | 4 | 0 | mesh gap | `CERC`: end points not equidistant from the centre |
| 20 | 8 | 0 | 0 | 0 | 0 | operand gap | `-` between a real and the word `ERF` |
| 21 | 8 | 8 | 8 | 8 | 8 | formulation | `MODE`: behaviour or element `CAVI` |
| 22 | 7 | 2 | 2 | 2 | 2 | operator | `REGE` |
| 23 | 7 | 7 | 7 | 7 | 0 | model gap | `MODE`: `ENDO` with a behaviour already given |
| 24 | 7 | 7 | 7 | 6 | 1 | parse | unexpected character `£` |
| 25 | 7 | 6 | 6 | 6 | 4 | formulation | `MODE`: behaviour or element `BETO` |

These 25 are the first error of 604 scripts. One more blocker, the formulation `CONT`, also
stops 7 scripts; as before, ties are in the order of `taxonomy.json`, whose full list has
492 blockers. `NAVI`, `EULE` and `DARC` alone stop 329 scripts, against 313 at `dbac498`.

Of the `dbac498` top 25, seven no longer appear as a first failure: `SORE`, `HOMO`,
`TRIA`, `CER3`, `CHAN` given a mesh, `OPTI MODE PLAN GENE` and the varying `YOUN`.
More specific refusals
replace that of `YOUN`. `NORT` still stops one script,
against 9. The other 17 are all still in this table.
