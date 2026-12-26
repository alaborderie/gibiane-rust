# Offline gain analysis of the Cast3M 2026 campaigns

Goal: raise the number of official scripts that end correctly, not move the first
error. The tool reads only committed evidence and the notice name
reconciliation. It opens no file of the external suite, runs nothing and builds
nothing.

## Where each command runs

| Command | Study repository | Public export |
|---|---|---|
| `report --check`, `report --out` | yes | no, exits 2: `report/evidence` is not published |
| `compare` on your own campaigns | yes | yes |
| `python3 -B -m unittest discover -s tests/blackbox` | every test | tests that read `report/evidence` are skipped |

A public export has a `SOURCE_REVISION` file and no `report/evidence`. Its
links into `report/evidence` below lead nowhere, and the figures on this page
cannot be rechecked there. Without that file, or with only part of the
evidence, the tests fail instead of skipping.

## Compare two campaigns of your own

You need Linux with `bwrap`, a git checkout, and your own extracted copy of the
Cast3M 2026 archive the runner pins (`ARCHIVE_SHA256`), with `inventory.json`,
`SHA256SUMS`, `dgibi/`, `verification_Cast3M/`, `notice/` and `divers/`. No
part of it is in this repository.

At each of the two commits to measure:

```sh
CARGO_INCREMENTAL=0 cargo build --release --locked
python3 -B scripts/run_cast3m_2026_blackbox.py --archive SUITE_DIR \
  --binary target/release/gibiane --out CAMPAIGN_DIR
```

Give each run a new `CAMPAIGN_DIR`, outside the suite, and the same `--jobs`
(default 3). Then:

```sh
python3 -B scripts/analyze_cast3m_campaigns.py compare BEFORE_DIR AFTER_DIR [--out NEW.json]
```

Exit 0 means no regression, 1 a regression, 2 a refused campaign.

## Study commands

```sh
python3 -B scripts/analyze_cast3m_campaigns.py report --check
python3 -B scripts/analyze_cast3m_campaigns.py report --out NEW_DIR
python3 -B scripts/analyze_cast3m_campaigns.py compare BEFORE_DIR AFTER_DIR [--out NEW.json]
python3 -B -m unittest discover -s tests/blackbox
```

Outputs are in
[`report/evidence/campaign-gain-analysis-6a0d5ac/`](../report/evidence/campaign-gain-analysis-6a0d5ac/):
`analysis.json` (families, measured histories, calibration, biases),
`lots.json` (15 greedy bundles with their script lists) and
`compare-dbac498-6a0d5ac.json`. Dispatch statuses come from the frozen copy
[`notices-reconciliation-91cb372.json`](../report/evidence/inputs/notices-reconciliation-91cb372.json),
pinned by hash, so a later inventory change does not alter this report.
No command overwrites a file: `report --out` wants a new or empty directory.

## Comparator

A success is exit 0, `FIN` reached and no diagnostic in the output. It is not a
validation. `oracle_cast3m` is counted apart, and is 0 of 1,545 today.

`compare` and `report` exit 2 on a campaign its runner cannot have written, and
on two campaigns that do not measure the same thing. `report` checks all five
campaigns this way.

- Rows. Each TSV line is parsed into typed values and must be the row that
  `execute_stage`, `parse_stage` and `classify` of the runner return for some
  output of the engine. An error with exit code 0 has no such output, nor has a
  success with exit code 1.
- Aggregates. `summary.json` (`all`, `groups`, `oracle`, `highlights`), `taxonomy.json`,
  `PROVENANCE.md` and `SHA256SUMS` are rebuilt from the TSVs by the functions of
  the runner, and compared to the byte. Only facts no TSV holds are read as given:
  commit, hashes, jobs, catalogue counts, date, host.
- Same measure. The 1,545 scripts, their hashes, the archive, suite, limits and
  `has_erre` must match between campaigns.
- Frozen runs. A campaign with the commit and date of one of the five must have
  its exact manifest.
- Report identities. `report` wants the five runs of `REPORT_RUNS`, each with its
  directory name and manifest at its own position. An intact campaign that is
  substituted, permuted or repeated is refused. `compare` accepts new campaigns.

The campaigns hold no number compared with Cast3M, so an `oracle_cast3m` other
than `BLOCKED` is refused.

Two unusual states are accepted because the engine has them. `FIN` inside a `SI`
or a procedure ends a run with exit 0 although a later syntax error fails the
parse stage. `FIN` in a procedure called where a value is needed gives an error,
exit 1, with `fin_reached` true. The second is never a success.

`compare` exits 1 on a regression. It lists gross gains, regressions, net gain
(all and without warnings), new warnings on successes, `ERRE` raised or cleared,
and scripts that still fail at a later, earlier or same line.

Limit: in a new campaign, swapping the results of two scripts of one group that
are not in `highlights`, then recomputing the hashes, contradicts nothing. Only
the pinned manifests of the frozen runs detect it. Pin a new campaign in
`FROZEN` when it is committed. That leaves the five of `REPORT_RUNS` as they are. The runner is imported, so a change of its output
format makes the older campaigns fail here until the change is dealt with.

Historical check, `dbac498` to `6a0d5ac`: 53 to 63, 10 gross gains, no
regression, 156 scripts with another stop (120 later, 29 same line, 7 earlier).
This matches the [campaign page](cast3m-2026-blackbox.md).

Replay `6a0d5ac` to `5cc1dd0` (wave 22-A), with `compare`: success and `FIN`
63 to 66, 3 gains without warnings, no regression, 21 scripts with another stop
(one now times out), 5 `ERRE` on both sides, 0 Cast3M validation. Its directory
also holds notes under `PROVENANCE.md` and four comparison files. `EXTENDED`
accepts them for that manifest only. `report` stays on the five runs above.

## Four kinds of knowledge

| Kind | Source | Meaning |
|---|---|---|
| Missing reference | first stop `missing_operator X` | Measured: the run needed `X` there |
| Static name | `missing_references` | A word of the script names a notice the binary does not know. Uncertain |
| Successive stop | first stops of one script over five campaigns | Measured, but only up to today's stop |
| Unknown | what follows today's stop; 69 opaque stops (31 parse, 24 undefined word, 5 `ERRE`, 5 missing file, 4 unrecognised message) | No estimate |

### Biases of the static names

- 36 of the 63 successful scripts still carry at least one "missing" name:
  16 names in all: `LIGN` 20, `MECA` 19, `CHPO` 14, `PECHE` 5, `PLAS` 4,
  `PROL` 4, `NOMM` 3, then `DANS`, `DOMA`, `EXECRXT`, `GENE`, `INCL`, `ISOV`,
  `JEU`, `ORTH` and `PARA` 1 each. A word can be a keyword, a user name or sit in a branch that never
  runs.
- The scan misses too: of 266 `missing_operator` stops it names 224.
- A first stop reads our message cut to four letters for keywords, so one family
  such as `NON_` may hold several behaviours.
- A `gap:` item is one of our messages. One message can have several causes.

## Calibration: what followed a changed diagnostic

Over the four steps between campaigns, a failing script's diagnostic (category
and detail) changed 1,300 times, on 1,048 distinct scripts. 37 of those changes
were followed by success in the next campaign, and 50 moved the failure to an
earlier line. A changed diagnostic does not show that its old cause was fixed.

| Other static names it had | Diagnostic changes | Then success |
|---|---:|---:|
| 0 | 294 | 11 |
| 1 | 275 | 5 |
| 2 or more | 731 | 21 |

These are not independent trials. They give no forecast for a lot.

## Families

| First stop (`MODE` formulation) | Scripts | No other name | 1 | 2 | 3 or more | Greedy static chain, cumulative ceiling |
|---|---:|---:|---:|---:|---:|---|
| `NAVI` | 169 | 9 | 42 | 26 | 92 | `NAVI`+`EXEC` 38, +`RESI` 50, +`@POMI` 54, +`DOMA` 58 |
| `EULE` | 114 | 62 | 33 | 15 | 4 | `EULE` 62, +`NOMM` 76, +`PRIM` 84, +`COPI`+`KCHT` 93 |
| `DARC` | 46 | 0 | 7 | 11 | 28 | `DARC`+`DOMA`+`TRANGEOL` 12, +`DARCYTRA` 15, +`METH`+`SUPE`+`TRANSGEN` 21, +`KCHA`+`KCHT` 25 |

Other families with many scripts showing nothing else after the stop: `NON_` 26
of 32, `EXECRXT` 18 of 27, `TOPOPTIM` 11 of 11, `DOMA` 10 of 25, `ERF` 8 of 8,
`CONT` 6 of 7, `ONER` 6 of 6.

`NAVI` scripts often name `EXEC` (127 of 169), `DOMA` (81), `KCHT` (74) and
`EQEX` (73). `DARC` scripts often name `DOMA` (38 of 46), `METH` (19) and
`TRANSGEN` (17); none names `EXEC` or `EQEX`. In the measured histories,
89 `NAVI` scripts stopped on `$` at some point, 75 of them just before `NAVI`.
55 others stopped on `CHAN` to `QUAF`. No `NAVI` script has both.

## Recommended lots

Ceilings count scripts, not effort: effort is not measured. "Strict" requires
the first stop and every static name. "Relaxed" keeps the measured first stop
and ignores the other static names that also appear in successful scripts (16
names). Neither is a forecast.

| Order | Lot | Strict ceiling | Scripts stopping there | With `ERRE` | Why |
|---|---|---:|---|---:|---|
| 1 | `ERF` function | 8 | 8 | 0 | No other static name; 7 of them stopped on missing `SORE` before |
| 2 | `MODE EULE` | 62 | 114 | 0 | Largest ceiling for one item. None of the 62 has `ERRE`: success will not show correct values |
| 3 | `MODE NON_` | 26 | 32 | 1 | Split the four-letter family from the notices before sizing |
| 4 | `MODE POLY` (and `MECA` if real) | 12 | 16 | 12 | All 12 contain `ERRE` |
| 5 | `MODE JOI4` | 5 | 5 | 5 | All 5 contain `ERRE` |
| 6 | `TOPOPTIM` | 11 | 11 | 0 | One name, no other name in sight. Check that it is not a procedure |
| 7 | `NAVI`, `EXEC`, then `RESI` | 38 to 50 | 169 (`NAVI`) | 1 of the first 38 | Effort not measured. Plan to finish whole scripts |

After 15 greedy bundles the cumulative strict ceiling is 264, the relaxed one
270, and 458 scripts have their first stop covered. The greedy order counts
items and does not weigh effort. `lots.json` gives each bundle's scripts and the
frozen dispatch status of its names.

Separately, `soret_1` and `ligne` now raise `ERRE 5`: a possible wrong result,
to look at first.

After any lot, rerun the campaign with
[`run_cast3m_2026_blackbox.py`](../scripts/run_cast3m_2026_blackbox.py) and judge
it by `compare`: net gain, not displacements.

Work on a procedure or operator must come from public documentation and our own
design. Nothing here reads or copies CEA source.
