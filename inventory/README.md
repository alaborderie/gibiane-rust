# Coverage Inventory

This directory holds the versioned Gibiane/Cast3M compatibility inventory for the Rust successor.

## Files

- `coverage-v1.json` — authoritative schema-versioned inventory. Each item records a unique `id`, `domain`, `name`, `spec`, and `status`.
- `baseline-v1.json` — immutable v1 baseline ID list and required domain set; deleting a baseline item or domain fails validation.
- `COVERAGE.md` — human-readable rendering generated from `coverage-v1.json` by `summarize.py --write-md`.
- `public-notices/` — partial list of official notice links, reconciled by name with v1 IDs; it gives no coverage credit.
- `summarize.py` — stdlib-only validator, reporter, and Markdown generator for `coverage-v1.json`.

## Status enum

Every item status is exactly one of:

- `not_implemented` — not yet built.
- `implemented_unverified` — code exists but has no accepted proof yet.
- `verified_analytical` — proven against an analytical solution or exact invariant.
- `verified_oracle` — proven against the real Cast3M oracle.
- `blocked_oracle` — cannot currently be checked against the oracle.
- `failed` — attempted and currently failing.
- `excluded` — intentionally out of scope.

## Accounting rules

1. **Denominator preservation.** The coverage denominator for every domain and for the total is the count of all inventory items. `failed`, `excluded`, `blocked_oracle`, and `not_implemented` always remain in the denominator. They are never subtracted, hidden, or reclassified to improve coverage.
2. **Verified coverage.** Numerator is `verified_analytical + verified_oracle`. Percentage is `100 * verified / total items` per domain and overall.
3. **Implemented coverage.** Numerator is `implemented_unverified + verified_analytical + verified_oracle`. Percentage is `100 * implemented / total items` per domain and overall. This metric is informational only.

   Neither percentage is a Cast3M compatibility figure. `verified_analytical` shows an item against an analytical solution or invariant, not against Cast3M. Only `verified_oracle` items support a compatibility claim, and only for the cases compared.
4. **Stable identity.** Item IDs are unique and stable. Do not delete or rename failing or excluded items to change coverage; update their status instead.
5. **Versioning.** Breaking schema changes require a new file such as `coverage-v2.json` rather than silently changing v1 semantics.
6. **Baseline.** All v1 items begin as `not_implemented` before Wave 1 integration.

## Validation and reporting

Run from the repository root:

```bash
python3 inventory/summarize.py
python3 inventory/summarize.py --check-md
python3 inventory/summarize.py --write-md
```

The script validates the schema, status enum, exact set of 14 required domain IDs, domain references, unique IDs, non-empty fields, baseline ID presence, and denominator accounting, then prints per-domain and total counts and percentages. It exits non-zero with a diagnostic if validation fails. By default (and with `--check-md`) it also verifies that `COVERAGE.md` exactly matches the inventory; run `--write-md` after any inventory change to regenerate it.
