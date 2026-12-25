# Wave 5: quadratic solids and mixed-order interfaces

Ten programs: eight taken byte for byte from local review runs of the
TE10/CU20 work, two from the tracked CLI tests. `rival` is the negative case.
All earlier corpora and their counts are unchanged.

```sh
python3 -B -m unittest discover -s corpus/wave5-quadratic   # judge and references
corpus/wave5-quadratic/run.py [NEW_EVIDENCE_DIR]             # oracle first, then Rust at e940995
corpus/wave5-quadratic/run.py --current [NEW_EVIDENCE_DIR]   # same, at the clean HEAD
python3 corpus/wave5-quadratic/make_manifest.py              # regenerate manifest
```

Without `--current`, `run.py` refuses to run if `crates/`, `Cargo.*` or the toolchain file differ from
`e940995`. It builds in `target/wave5-quadratic/build` with two jobs and writes
`results.json` to a new directory. Exit 0 PASS, 1 FAIL, 2 BLOCKED. A failed or
blocked case stays in the denominator. It never deletes evidence.

The engine must refuse `rival` at line 8 and name the two mid nodes of edge 1-2
on the next line: 6 and 14, in either order, as derived from the deck in
`run.py`. These are Gibiane's internal node numbers. No verified Cast3M wording for that conflict is known, so a
Cast3M error on `rival` is `UNVALIDATED` (overall BLOCKED), never a PASS. A
silent success, a printed `RESULT` or a crash is a FAIL.

## Current revision

`--current` is the regression mode for any later commit.

- It refuses a tree with any modified, staged or untracked file, before the run
  and again before writing. Ignored files are not part of the tree.
- It writes the blobs of the full `HEAD` SHA into a new temporary directory.
  Engine sources, manifest and inputs are read from there. `run.py`,
  `harness/compare.py` and the two oracle scripts run from the working tree and
  must be byte-identical to that commit.
- It always builds into an empty target directory, one job, with the `CARGO*` and
  `RUST*` variables removed except `CARGO_HOME` and `RUSTUP_HOME`. No earlier
  binary can be picked up. `CARGO_BUILD_BUILD_DIR` is set to that directory, so a
  configured `build.build-dir` is not shared. Other settings in
  `$CARGO_HOME/config.toml` still apply, including `build.target`.
- The engine run is the executable named by Cargo's `compiler-artifact` message
  for the exported `gibiane-cli`. It must be the only one, and sit at
  `release/gibiane` or `TRIPLE/release/gibiane` in that target directory.
- The oracle runs first, on the same files as the engine. Without a verified
  Cast3M it is `BLOCKED`, so the result cannot be `PASS`.
- The evidence directory must not exist yet. Without an argument it is new under
  `target/wave5-quadratic/`. Both paths are read component by component before
  anything is created: symbolic links are followed, and a dangling link, `..` out
  of a missing name or a destination under `report/` is refused. A refused run
  writes no record.

`results.json` has the historical fields plus `mode`, the `cargo` version and the
git object of each source path. `engine_base` and `harness_commit` are both the
tested commit. It is not an input of the offline report.

To replay in isolation:

```sh
git clone --no-hardlinks . /new/clone && cd /new/clone
python3 -B corpus/wave5-quadratic/run.py --current /new/evidence
```

## References

`manifest.json` holds each expected value, its tolerance and its derivation,
committed before the first run of this harness. The review logs of earlier Rust
runs had been read, so this is not a blind prediction. Counts are exact, the
discretisation error is judged with `atol 1e-10`, other reals with `rtol 1e-5`
because `MESS` prints six significant digits.

## Limits

- No Cast3M is installed (`docs/oracle-status.md`). Nothing here shows Cast3M
  compatibility. A `PASS` of the engine means it matches the derivation.
- Cases marked `rust_choice` rest on a Gibiane decision: mid nodes given to a
  linear neighbour, coincident mid nodes never merged, rival mid nodes refused,
  six tetrahedra per cell.
- `cubes` and `reverseCub` print a `MESS` line starting with `ERREUR`. The
  runner and the harness read it as a measured value, not a Cast3M error, since
  `3ee7a50`. Checked in simulation only, with the engine standing in as launcher
  (`oracle_verified` false): both cases exit 0 at `f48db0d`. No real Cast3M
  listing has been seen.
- The curve cases count nodes and faces only. They do not show that the kept mid
  node is the curved one.

## Recorded run

`evidence/results.json`, harness commit `cb69159`, engine `e940995`, 2026-12-24:
engine 10/10 PASS, oracle 10/10 BLOCKED, overall BLOCKED (exit 2), 0 cases
compatible. It holds input, binary, manifest and runner hashes and the raw
engine output.

`evidence/rerun-c22a7a7/results.json` replays the same inputs with the corrected
judge (harness `c22a7a7`, clean tree): engine 10/10 PASS, oracle 10/10 BLOCKED,
overall BLOCKED, 0 cases compatible. The first record above is kept unchanged and
was judged by the earlier rules.

`evidence/rerun-b898e52/results.json` replays the same inputs from a clean
detached worktree (harness `b898e52`), with `rival` required to name mid nodes 6
and 14: engine 10/10 PASS, oracle 10/10 BLOCKED, overall BLOCKED, 0 cases
compatible. Earlier records are kept unchanged.

`report/evidence/w5-f48db0d/` replays the same inputs on the integrated commit
`f48db0d`, from a clean clone: engine 10/10 PASS, oracle 10/10 BLOCKED, overall
BLOCKED, 0 cases compatible. `run.py` still pins `e940995`; its `provenance.json`
gives the command that overrides that base. These are four runs of the same ten
inputs, not forty cases.

`evidence/current-9b196c2/results.json` is the first `--current` record, from a
local clone at `9b196c2`: engine 10/10 PASS, oracle 10/10 BLOCKED, overall
BLOCKED (exit 2), 0 cases compatible. A second run on the same output was
refused. It is a fifth run of the same ten inputs.
