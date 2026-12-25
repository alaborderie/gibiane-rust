# Provenance: Cast3M 2026 black-box campaign

- Command: `python3 -B scripts/run_cast3m_2026_blackbox.py --jobs 3`
- Run date (UTC): 2026-12-25 09:47
- Engine sources: `29d3268` (`git diff 29d3268 -- crates Cargo.toml Cargo.lock` empty)
- Binary SHA-256: `31d8b1ab9bf18c3d20ecb3dc9cd3dd7e5cf651acf5abe7ed834c2feb765813c3`
- Archive SHA-256 (from `inventory.json`): `dd882fe9af7ad25922c192caf377490ea7d854e616a4659d69a6ac5998a33985`
- Suite: external, local, read-only. No file of it, and no excerpt, is in this directory.
- Host: Linux 7.0.0-48-generic x86_64
- Isolation: one new temporary directory per run, removed after it; `bwrap` with no network
  and a read-only file system outside that directory; `CASTEM_DIVERS` points to the external
  `divers/` (the engine does not read this variable).
- Limits: parse 5 s, execution 8 s wall time, 2 GiB address space,
  32 MiB per output stream, engine default `--max-steps`.
- Execution passes `--json-summary` to read the error kind, operator and line. The message is
  reduced to our own format string before it is written.
- Timings are single wall-clock measurements under 3 workers. They are not a benchmark,
  and a case near a time limit can change category on a rerun.
- Stage 5: **BLOCKED, 0/1545**. The distributed Cast3M binary is Mach-O arm64 and does not
  run here. Nothing in this directory shows agreement with Cast3M.

Verify from the repository root: `sha256sum -c report/evidence/cast3m-2026-blackbox/SHA256SUMS`
