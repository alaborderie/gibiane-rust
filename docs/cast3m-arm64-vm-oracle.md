# Emulated Cast3M oracle (`--oracle-mode arm64-vm`)

The harness can use the local launcher `~/.local/bin/cast3m-mac-arm64` as its
oracle. It runs the macOS ARM64 Cast3M 2026.0 binary under Darling in a
throwaway QEMU guest. The default stays `native`, which is unchanged.

**Status: run on the real VM once, at `07056c3`,** on five cases
(`report/evidence/arm64-vm-07056c3`). Three `corpus/v1` cases `PASS` and two
negative cases `FAIL`. The rules below are newer than that run. The adapter's
offline tests use a synthetic launcher and synthetic listings.

## The `07056c3` decision and the revised rules

The frozen results keep the decision the `07056c3` harness took. The rules
revised up to `91ef786d` change how a run is named and refused, not the verdict
of these five cases.

| Cases | `07056c3` harness | Revised rules on the same listings | Verdict |
| --- | --- | --- | --- |
| `bar_axial`, `beam_cantilever`, `thermal_1d` | `ok`, 14 metrics, 42 of 42 checks | the same | `PASS` |
| `neg_type_mismatch` (error 7), `neg_singular_no_bc` (error 1128), both level 2, exit 8 | `crash`, end marker printed despite an error | `cast3m_error_continued` | `FAIL` |

Neither name credits a rejection or compatibility. `crash` meant unusable, not
that Cast3M died. Gibiane stops at the error on both inputs. Cast3M reports it
and runs on to `GBM_END`. `report/evidence/arm64-vm-07056c3` is not rewritten.

What the campaign does not settle:

- All five runs signal `IEEE_INVALID_FLAG`, and `neg_singular_no_bc` also
  signals `IEEE_UNDERFLOW_FLAG`. The operation and its effect are unknown. The
  14 metrics agree with closed forms, which clears those numbers only.
- After the exit marker, the guest kernel logged EXT4 errors during shutdown on
  `bar_axial` (bar) and `thermal_1d` (thermal). Both listings were already
  complete. The cause is unknown.
- A listing shows printed lines, not executed statements. Where nothing is
  printed after an error, the harness cannot tell whether execution went on.
  Such a run stays `cast3m_error` and is credited as a rejection.
- Five small cases, one repeat, an emulated binary.

## Commands

```sh
# offline tests, no VM
PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover harness -p test_cast3m_vm.py
# real run, one VM at a time, on the three corpus/v1 cases
cargo build --release
PYTHONDONTWRITEBYTECODE=1 python3 harness/compare.py \
  --oracle-mode arm64-vm --engine-cmd target/release/gibiane
```

`--case ID` works as in native mode. `--corpus` and `--manifest` accept only a
`corpus/<set>/manifest.json` identical to its version at `HEAD`. Any other
manifest stops the command with exit 2 before anything runs, because its
tolerances could make a wrong result pass.
`--oracle-cmd` is refused with this mode.

## What must hold before a VM starts

- The input is a `.dgibi` file under `corpus/<set>/`, equal to its version at
  `HEAD`. The committed manifest of that set lists it with the same entry,
  tolerances included. Third-party candidates have no such entry.
- The launcher, `base.cpio`, `guest.img`, `init`, `linux`, QEMU and the `lib/`
  and `qemu/` trees match the SHA256 pins in `harness/cast3m_vm.py`. A tree
  digest covers files, folders and links with their targets. A link must
  resolve inside its tree. A pinned entry may not itself be a link.
- The harness holds `~/.local/share/gibiane-benchmark/install.lock`. It waits
  for it, and the VM processes inherit it.

Otherwise the case is `BLOCKED`. After a deliberate change to the installation,
review it and update the pins.

## What a run must show

Cast3M gets a byte-identical copy of the case, before the Rust engine gets
its own. The listing must hold, once each and in this order, `CAST3M_START`,
the output, the end banner and `CAST3M_EXIT=N`. The launcher's exit code must
agree. Echoed source lines (` $ ...`) are never read as output. Any other line
naming `CAST3M_START` or `CAST3M_EXIT` must be exactly that marker, without
padding, and stderr may name neither.

| Status | Needs | Credit |
| --- | --- | --- |
| `ok` | level 0, exit 0, no error line, each metric once, then `GBM_END` once | numbers are compared |
| `cast3m_error` | non-zero level and an error line inside the listing, `GBM_END` never reached | rejection |
| `cast3m_error_continued` | a numbered diagnostic, every error line before the single `GBM_END`, a non-zero level, an exit code from 1 to 125 except 101 | none, `FAIL` |
| `crash` | a crash, a guest failure or a listing that cannot be trusted | none |
| `timeout`, `blocked` | stopped by a time limit, or the VM was not started | none |

No case accepts `crash`, `timeout` or `blocked`, negative or not. Examples of
`crash` are an error line before the start or after the banner, an error level
without an error line, a `GBM` name the case does not declare, a `GBM` line
after an error with no `GBM_END`, and a message such as `fatal runtime error`.

A line holding `STOP` can also refuse a run. Echoed source is ignored. At most
one STOP-like line may appear in stdout and stderr together. It must read
`STOP N`, upper case, with only spaces or tabs around, `N` being 1 to 9 digits
equal to the exit code. On stdout it must stand between the end banner and the
exit marker. So `ERROR STOP`, a bare `STOP`, a glued or signed form, a repeated
line, a different code and a `MESS` text with the word `STOP` all give `crash`.
The full rules are in [`harness/README.md`](../harness/README.md#emulated-run-status).

`IEEE_INVALID_FLAG` does not fail a case. It is printed as a `WARNING` and
recorded in `oracle_warnings`. It has been seen on runs with error level 0. The
flag does not say which operation was invalid, nor whether a result depends on
it, so check sensitive numbers independently.

## Limits

- No timing is recorded for the oracle, and the summary says
  `performance_comparison: REFUSED`. Never compare emulated and native times.
- The guest stops after 600 s; the harness kills the whole session at 660 s.
  `--timeout` applies to the engine only.
- Each repeat fingerprints the 3 GiB guest image (about 20 s) and boots a new
  guest (one to two minutes).
- Raw listings are CEA program output. They stay in
  `~/.local/share/gibiane-benchmark/runs-rust/arm64-vm/`, never in git.
  `result.json` holds numbers, error codes, the log's name in that folder and
  its SHA256. It never quotes the listing. In this mode the evidence files and
  the engine logs have absolute folders shortened to `.`, `~` or `<path>`.
- Cast3M's external procedures are not installed and no file leaves the guest.
- The lock only serialises programs that take it. Calling the launcher by hand
  does not; wrap it in `flock` on the same file.
- On the two real rejections recorded at `07056c3`, Cast3M continued past the
  error. Negative cases therefore `FAIL` on these inputs.
- Crash messages are matched by a fixed list. A program that prints one of them
  with `MESS` is refused.

## Replay the `07056c3` campaign without a VM

Both replays read the private listings under
`~/.local/share/gibiane-benchmark/runs-rust/arm64-vm/` and write nothing there.
They answer different questions.

### The frozen evidence, with its own harness

`SOURCES.sha256` pins the harness of `07056c3`, so `extract.py` refuses to run
from a checkout whose harness has changed. Extract revision `8eaa1fd6` into a
temporary folder outside any repository. The throwaway `git init` there is
needed because the harness only accepts manifests committed at `HEAD`. Run from
this repository:

```sh
(
  set -e
  export PYTHONDONTWRITEBYTECODE=1
  d=$(mktemp -d)
  git archive -o "$d.tar" 8eaa1fd63f374d1ab7bad8ca09460d361662b7ef \
    harness corpus/v1 corpus/negative-cases report/evidence/arm64-vm-07056c3
  tar -xf "$d.tar" -C "$d"
  rm "$d.tar"
  cd "$d"
  git init -q
  git add -A
  git -c user.name=replay -c user.email=replay@localhost -c commit.gpgsign=false \
    -c core.hooksPath=/dev/null commit -qm replay
  (cd report/evidence/arm64-vm-07056c3 && sha256sum -c SHA256SUMS)
  sha256sum -c report/evidence/arm64-vm-07056c3/SOURCES.sha256
  python3 report/evidence/arm64-vm-07056c3/extract.py archive
  python3 report/evidence/arm64-vm-07056c3/test_extract.py
)
```

`extract.py` must report `v1: PASS` with 42 of 42 checks, `negative: FAIL`, and
`results.json rebuilt byte for byte`.

### The same listings, with the current harness

```sh
PYTHONDONTWRITEBYTECODE=1 GIBIANE_BIN=/path/to/gibiane \
CAST3M_VM_REPLAY=~/.local/share/gibiane-benchmark/runs-rust/arm64-vm \
  python3 -m unittest discover -v harness -p test_cast3m_vm.py -k RealListing
```

Two tests must pass, not be skipped. The three positive cases keep 42 of 42
checks. The two negative cases are `cast3m_error_continued` and `FAIL`. The
campaign's Rust binary has SHA256
`0f77111136a020b302bba05d3ac8e07169c49bbdaa0430111498eaa5bc449ec5`. This replay
judges saved listings with new rules. It is not a new Cast3M run.
