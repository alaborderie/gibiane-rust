# Reference Catalog v1 (`catalog-v1`)

Shared, versioned, **metadata-only** reference catalog of the Cast3M `dgibi/` example
cases for the Gibiane/Rust compatibility work. It records file identity metadata
only. It contains no Cast3M implementation source code and no `.dgibi` file contents.

## Locations

- Shared read-only publication:
  `~/.local/share/gibiane-benchmark/catalog-v1/`
  containing `catalog-v1.json`, `README.md`, and `SHA256SUMS`.
- Repository mirror: `catalog/catalog-v1.json`, `catalog/README.md`, and
  `catalog/build_catalog.py` (stdlib-only validator/summarizer).

The shared copy is staged under a temporary dot-directory, its files are made
non-writable with `chmod a-w`, and the staging directory is moved atomically into
place. An existing `catalog-v1/` is never overwritten; verification reads it only.

## Provenance and clean-room boundary

Only one network request was made, a metadata-only GitHub API call:

```text
GET https://api.github.com/repos/cast3m/cast3m/git/trees/66c53ced90cd00ae9cda59f99693a7b8d7daca39?recursive=1
```

Recorded metadata: repository `cast3m/cast3m`, tree SHA
`66c53ced90cd00ae9cda59f99693a7b8d7daca39`, 9,136 total tree entries, `dgibi/`
tree SHA `fa94ab5eeda47013ef68888b17cd613661a55fc5`. The API response body
(2,575,540 bytes) had SHA-256
`3646fbf8857be15f8851edea969276156966ad9fed5142d6a18af059a4cb89ed`.

- Repository cloned: **no**.
- Source files fetched: **0**.
- Blob contents fetched: **0**.
- `.dgibi` contents fetched: **0** (metadata only: path, blob SHA-1, byte size).

Each entry preserves the exact original filename and casing, relative path
`dgibi/<name>`, git blob SHA-1, and byte size from the tree metadata. The
snapshot contains **1,300** files whose names end in `.dgibi` case-insensitively.
Of these, 241 filenames contain uppercase characters, 1,059 are lowercase, and
there are 0 case-insensitive path collisions. Companion (non-`.dgibi`) files under
`dgibi/`: **0** (recorded separately in `companion_files` if any were observed).

## Rights and version disclaimer

The GitHub mirror establishes **neither** the official Cast3M release version
**nor** reuse/redistribution rights. Authorized distribution files remain required
for execution. Every entry starts with status `inventoried_blocked_source` and
reason `source_rights_and_version_unverified_prefer_official_distribution`.

## Reference counts by version (never summed)

These denominators are independent and must never be added together. They differ
in version, scope, and inclusion criteria; no reconciliation is attempted in v1.

| Reference | Scope / version | Count | Status / provenance |
| --- | --- | ---: | --- |
| A: CEA web examples index (`.../index.php?page=exemples`) | Consulted copy (undated) | 1,578 results | HTTP 403 from Linux; count recorded from task brief |
| B: CEA 2023 test-case classification PDF (`Classification_Cas_tests_Cast3M_2023.pdf#page=4`) | 2023, `dgibi/` directory of distribution | 1,457 cases | Count recorded from task brief |
| C: GitHub tree snapshot `66c53ced...` | `dgibi/*.dgibi` (case-insensitive) in metadata | 1,300 files (+0 companion) | Exact API tree metadata count |

`reference_counts.denominator_integrity` records `reference_counts_kept_separate:
true`, `summed_total_defined: false`, and `reconciliation_status: not_attempted`.

## Five-stage verification ladder

Every entry tracks all five stages under `entries[].stages`. All stages start as
`blocked` (allowed initial states are only `blocked` or `not_run`). Execution
success alone never proves a case: `execute=pass` must never imply
`internal_assertions=pass` or `oracle_numeric_compare=pass`.

1. `inventory` — authorized distribution files present and hash-matched to catalog metadata.
2. `parse` — Cast3M parses the case without syntax or read error.
3. `execute` — Cast3M runs the case to completion without an error banner.
4. `internal_assertions` — the case's own assertions or expected outcomes are verified.
5. `oracle_numeric_compare` — results compare numerically within tolerance against approved oracle outputs.

## Verification

Run from the repository root:

```bash
python3 catalog/build_catalog.py
python3 catalog/build_catalog.py --verify
```

`--verify` validates the schema, source-rights disclaimers, zero-source-fetch
provenance, exact 1,300 count, unique exact paths and blob SHA-1s, casing audit
and sentinels, companion-file metadata, reference denominators, five-stage ladder
initial states, repository layout, byte-identical shared mirror, and `SHA256SUMS`.
It also requires the shared catalog files to be non-writable.
