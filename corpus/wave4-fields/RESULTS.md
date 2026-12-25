# Wave 4 results, 2026-12-24

Inputs committed in `e8a3a0e`, before the run. `run.sh` produced everything in
`evidence/`. `summary.json` says `dirty: true` because the evidence itself was
being written, untracked, in this folder.

| Step | Result |
| --- | --- |
| Official runner, each of 15 inputs, first | 15 × `blocked`, exit 77 (`evidence/oracle-first.tsv`) |
| Rust release through `harness/compare.py` | parse 15/15, execute 15/15, engine vs closed form 15/15; status `BLOCKED` (exit 2) for lack of an oracle |
| `check_fields.py --side engine` | `PASS`, 210 values, 0 failures, all witnesses (`evidence/fields-engine.log`) |
| `check_fields.py --side oracle` | `BLOCKED` |
| Inputs after the runs | SHA256 unchanged (`evidence/inputs-before.sha256`) |
| `unittest discover corpus/wave4-fields` | 8 tests passed before the evidence was committed; 7 of 8 from a full checkout, see below |
| `unittest discover harness` | 49 tests pass, harness unchanged |

Largest relative deviation on a non-zero value: 1.1e-13. Largest deviation on a
zero value: 0.1 % of its `atol`.

No engine failure appeared. These cases are linear, uniform and nodally exact,
so passing them says little about harder ones, and nothing about Cast3M.

One error was found while writing the checks, in the test's own exact solve:
the shear sign was reversed. It was corrected before the inputs were committed.

## Correction, same day

A second review found two defects in the tooling. Both were reproduced on
`d266024`. The inputs, references and tolerances did not change.

- `run.sh` exited 0 when a field was deliberately false, although
  `check_fields.py` printed `FAIL` and exited 1. It also deleted `evidence/`
  before each run.
- The duplicate test counted the copies of the inputs kept in the evidence, so
  7 of 8 tests passed from a full checkout.

After the fix:

| Step | Result |
| --- | --- |
| `run.sh evidence/rerun`: runner first, then Rust | exit 2 `BLOCKED`; 15 × runner exit 77; engine `PASS`, 210 values, 12 witnesses; inputs unchanged (`evidence/rerun/run.log`) |
| Same chain in a scratch copy, one expected `u_mid` doubled | exit 1 `FAIL engine fields`, oracle still `BLOCKED` |
| `unittest discover corpus/wave4-fields` | 18 tests pass (8 corpus, 10 for `run.sh`) |
| `unittest discover harness` | 49 tests pass, harness unchanged |
