# Cast3M 2026 black-box campaign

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
