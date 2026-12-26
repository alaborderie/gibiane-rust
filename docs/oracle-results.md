# Cast3M comparison results

State on 2026-12-26. This page replaces the
[2026-12-24 native oracle sheet](oracle-status.md), which is kept as a superseded
historical record of the Linux route. Its statement that no real Cast3M run had
happened was true on that date only.

| Route | State |
| --- | --- |
| Native Linux oracle (`--oracle-mode native`, the default) | `BLOCKED`, exit 77 |
| Direct measurement, emulated macOS ARM64 Cast3M 2026.0 (QEMU and Darling) | 3 `corpus/v1` cases and 1 arithmetic witness within tolerances, one run each |
| Harness adapter `--oracle-mode arm64-vm` (`07056c3c`) | the same 3 `corpus/v1` cases pass 42 of 42 checks on 14 values; the 2 negative cases fail |
| Harness adapter, the 15 `corpus/analytical-variants` (base `7ec6dea`) | 15 cases pass: 69 values, 207 of 207 comparisons, 98 of 98 invariants |

The direct measurement ran the Rust engine `5cc1dd0` on the same bytes, without
the harness. The adapter trials are new runs of the same three cases, not three
more cases.

On the two negative cases Cast3M reports errors 7 and 1128 (level 2, exit 8) and
then continues to `GBM_END`, while Rust stops. They earn no credit. The historical
`07056c3` adapter labelled both runs `crash`, meaning unusable to it, not that
Cast3M or the Rust engine crashed. The current harness, since `de9d350`, names
this behaviour `cast3m_error_continued`. Both are `FAIL`. The archived results
are left intact.

`IEEE_INVALID_FLAG` was raised on every run, cause unknown, and
`IEEE_UNDERFLOW_FLAG` also on the singular negative case.

## The 15 analytical variants

Bar, cantilever beam and 1D conduction, one run per case, the same Rust binary
(`5cc1dd0`) and the same emulated launcher.

| Series | Cases | Values | Comparisons | Invariants | IEEE warnings |
| --- | --- | --- | --- | --- | --- |
| A (`n01`, `alt_n04`) | 6 | 27 | 81 of 81 | 38 of 38 | 6 |
| B (`n04`, `n10`, `n20`) | 9 | 42 | 126 of 126 | 60 of 60 | 9 |

`bar_axial_n10`, `beam_cantilever_n10` and `thermal_1d_n10` are byte for byte
the three `corpus/v1` cases above. Do not add these runs to the earlier ones.

The series A launcher stopped during `thermal_1d_n01`. The surviving harness
process finished that case, and no case was run twice. The offline verifier was
corrected after the runs (`verify2.py`). Cast3M listings are not in the
repository, so a `PASS` on copied data checks consistency only.

The runs were recorded by the harness at `7ec6dea`. `compare.py` and
`cast3m_vm.py` have changed since; the runs are not rejudged with them.

This does not validate any of the 1,545 external scripts (66 reach `FIN` with
exit 0 at `5cc1dd0`, none compared with Cast3M). Three elementary problems,
with their variants, do not show general compatibility. No timing is compared.

## Where to look

- [Emulated oracle protocol](cast3m-arm64-vm-oracle.md): how a run is accepted or
  refused.
- Evidence: `report/evidence/oracle-emulated-5cc1dd0/`,
  `report/evidence/arm64-vm-07056c3/` and
  `report/evidence/arm64-variants-7ec6dea/` in the working repository. The updated
  [`paper.html`](../paper.html) is there too. A published copy of the report or
  the evidence may be older and may not contain these results.
