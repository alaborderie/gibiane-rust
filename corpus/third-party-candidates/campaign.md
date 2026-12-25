# New campaigns

`verify.py` checks one historical binary and refuses any other, so it cannot catch
a regression in a newer commit. `campaign.py` does that without changing
`verify.py` or `evidence/`.

## Commands

From a committed checkout, at the repository root. Needs `bwrap`, `prlimit`,
`timeout`, `git` and the toolchain of `rust-toolchain.toml`.

```bash
python3 -I corpus/third-party-candidates/test_campaign.py
python3 -I corpus/third-party-candidates/campaign.py                   # engine of HEAD
python3 -I corpus/third-party-candidates/campaign.py --commit 075df92  # older engine
```

The result goes to `campaigns/<commit, 12 characters>/results.json`, or to
`--out DIR`. The directory must not exist. To run the same commit again, pass
another `--out`.

Exit 0 passed, 1 a check failed, 2 refused. `PASS_ORACLE_BLOCKED` means the Rust
checks passed and no Cast3M comparison happened.

## Order of a run

1. Refuse a worktree that differs from HEAD (`campaigns/` apart), an existing
   output, or an output under `evidence/`.
2. Export HEAD and the engine commit with `git archive`. Check the four inputs,
   the licences and the manifest against the pins of `verify.py`.
3. Cast3M first, on the same bytes, through `oracle` of `verify.py`. It copies
   the install to a temporary directory and mounts that copy read-only at the
   recorded path. Inside bwrap it checks the copy with
   `install_cast3m.sh --verify`, then starts the recorded launcher from the same
   copy on a read-only mount of the input. The launcher cannot write, replace or
   remount either, and gets no network and no nested user namespace. If the input
   is missing or differs afterwards, the status is `input_mismatch`. If the copy
   or the install no longer verifies, the status is `install_mismatch`. Both fail
   the run. Without a verified install, or with a launcher outside the install
   directory, the result is `BLOCKED`. Nothing runs outside bwrap. Errors are
   classified as `scripts/run_cast3m_oracle.sh` does, a measured `ERREUR`
   quantity on stdout included.
   `timeout` means the wall limit expired here, which kills the sandbox and its
   descendants. An early exit 124 or 137, or a kill, is `crash`, or
   `cast3m_error` after a diagnostic.
4. Build the engine inside bwrap, without network, with two jobs.
5. Parse the four files and execute the Funz file, each inside bwrap with the
   limits of `verify.py`.

`results.json` records the engine commit and tree, the harness commit and file
hashes, the input hashes, the binary hash and version, the rustc version, the
limits, the tolerances and the raw outputs.

## Criteria, fixed in the code

For the Funz cantilever: exit 0, status ok and finished, no warning, no file
created, `LONG HAUT LARG F SECT INRZ` as written in the file (1e-12 relative), a
negative deflection, and both the printed and the full-precision `DEP_P2` within
1e-5 of `-F L^3 / (3 E I)`. With a working oracle, the two printed values must
also agree within 1e-5.

The denominator is always 4. One file is executed. Three are not, for missing
inputs, meshes or MFront libraries. Each reason is in `summary.not_executed`.

## Limits

- One displacement of one linear elastic beam. `--parse-only` says nothing about
  operator support or meaning.
- No real Cast3M has run here. The confined oracle path is tested with a shell
  fake, which proves nothing about compatibility. A real install may need more
  mounts, or to write to its input, and would then not report `ok`.
- The recorded SHA256 is that of the file the launcher was given. What the
  verified install does with its own copies of it is trusted.
- The copy of the install needs its size in free space under `TMPDIR`.
- What a link of the install reaches under `/usr` is verified but not copied.
- `install_cast3m.sh` still runs its smoke test outside bwrap when an install is
  registered. Neither `verify.py` nor a campaign calls that path.
- The git objects, the toolchain, `/usr` and the kernel are trusted. The harness
  does not defend against someone who can already write to them.
- `results.json` is not signed. Rerun the campaign to check it.
- A commit that needs an external crate cannot be built offline and is refused.
