# Emulated Cast3M oracle (`--oracle-mode arm64-vm`)

The harness can use the local launcher `~/.local/bin/cast3m-mac-arm64` as its
oracle. It runs the macOS ARM64 Cast3M 2026.0 binary under Darling in a
throwaway QEMU guest. The default stays `native`, which is unchanged.

**Status: run on the real VM at `07056c3`** on five cases
(`report/evidence/arm64-vm-07056c3`). The three `corpus/v1` cases pass with all
14 metrics. The two negative cases fail: Cast3M reports the error, then keeps
executing to `GBM_END`, which the rejection rule below does not accept. That
evidence holds for the harness, VM and engine of that campaign only. The
adapter's offline tests use a synthetic launcher and synthetic listings.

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
agree. Echoed source lines (` $ ...`) are never read as output.

| Outcome | Needs |
| --- | --- |
| success | error level 0, exit 0, no error line, each metric once, then `GBM_END` once |
| rejection | non-zero error level and an error line inside the listing, without `GBM_END` |
| unusable | anything else |

An unusable run satisfies no case, negative or not. Examples are an error line
before the start or after the banner, an error level without an error line, a
timeout, a `GBM` name the case does not declare, and a crash message such as
`fatal runtime error`.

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
- The rejection rule does not match the two real rejections recorded so far
  (errors 7 and 1128, level 2, exit 8). With the program on standard input,
  Cast3M continued past the error and printed `GBM_END`. The adapter reports
  such a run as unusable (`crash`), so negative cases cannot pass through it.
- Crash messages are matched by a fixed list. A program that prints one of them
  with `MESS` is refused.
