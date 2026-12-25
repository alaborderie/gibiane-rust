---
name: verify-gibiane-rust
description: "Build and drive the real Gibiane Rust CLI for analytical regression, solver diagnostics and optional local Cast3M comparison on public Gibiane inputs."
---

# Gibiane Rust

Run from the checkout root. [Feature map](features/README.md). Require Git and Python 3.9+. Rustup, Rust 1.99.1 (rust-toolchain.toml) et un éditeur de liens C. Le binaire MED avec HDF5 est séparé.

## Launch

```sh
# Linux ou Mac Apple Silicon, avec rustup et un compilateur C
cargo build --release --locked -p gibiane-cli -j 2
```

```sh
target/release/gibiane corpus/v1/bar_axial.dgibi
```

Ready means exit 0, four numeric GBM lines including a positive u_tip near 9.523809524e-6 m and a final GBM_END. Each CLI exits by itself. There is no daemon, account, port or database. Serialize builds per checkout. Replays use unique working directories.

## Doctor

```sh
target/release/gibiane --version
```

Expect `gibiane 0.1.0` with exit 0. If wrong, check the working directory, pinned compiler and current build before proceeding.

## Drive

```sh
python3 scripts/verify.py
```

Exercise all three features. Expect three analytical PASS results and local comparison NOT_RUN. Only when the authorized official launcher is installed and identified locally, check its usage with `castem26 --aide`. If it accepts a .dgibi path as its argument, use

```sh
CASTEM="$(command -v castem26)" && test -x "$CASTEM" && python3 scripts/verify.py --castem "$CASTEM"
```

Inspect the launcher identity and the Cast3M banner before interpreting any MATCH. The optional local check uses the supplied executable and cannot authenticate it. It does not update the project's audited coverage. Never substitute another engine for Cast3M. Missing markers, diagnostics, timeouts and nonzero exits require investigation. Keep failed runs.

## Evidence

Open the printed `runs/verify-…/report.json`. Record the revision, input and binary hashes, command, status, elapsed time, generated file hashes, units and deviations. Inspect each case’s stdout.txt and stderr.txt beside the report. Require one GBM_END, all 14 finite values exactly once across three cases and no unexpected files from the native engine. Compare each value against `corpus/v1/manifest.json` using absolute error ≤ atol + rtol × max of the two magnitudes. Analytical agreement alone gives no Cast3M verdict. Keep raw logs private.

## Cleanup

The helper waits for each child, stops only its process group after 120 seconds and removes each temporary working directory on exit. Reopen report.json and the six engine transcripts afterwards. Leave runs/ intact. Never delete existing results or kill processes by name.

## Helpers

`scripts/verify.py` is executable and uses the Python standard library. The commands above drive it directly with or without the local reference. To keep evidence elsewhere, run `python3 scripts/verify.py --output "$HOME/Gibiane-results"`. Each invocation creates a distinct subdirectory.
