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

This does not validate any of the 1,545 external scripts (66 reach `FIN` with
exit 0 at `5cc1dd0`, none compared with Cast3M). Three elementary cases do not
show general compatibility.

## Where to look

- [Emulated oracle protocol](cast3m-arm64-vm-oracle.md): how a run is accepted or
  refused.
- Evidence: `report/evidence/oracle-emulated-5cc1dd0/` and
  `report/evidence/arm64-vm-07056c3/` in the working repository. The updated
  [`paper.html`](../paper.html) is there too. A published copy of the report or
  the evidence may be older and may not contain these results.
