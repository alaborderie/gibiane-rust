# Comparison harness

Python 3 standard library only.

```sh
python3 harness/compare.py --engine-cmd target/release/gibiane
python3 harness/compare.py --corpus corpus/analytical-variants
python3 harness/compare.py --manifest corpus/wave2-analytical/manifest.json
python3 harness/compare.py --manifest corpus/negative-cases/manifest.json --repeats 5
python3 harness/compare.py --manifest corpus/wave3-advanced/manifest.json \
  --engine-cmd target/release/gibiane --engine-parse-only-flag --parse-only
python3 -m unittest discover harness
python3 harness/generate_corpus.py   # regenerate corpus files
python3 harness/publish_corpus.py    # publish or verify corpus-v1
```

Each metric gets three checks: engine vs closed form, Cast3M vs closed form,
and engine vs Cast3M, with `|a-b| <= atol + rtol*max(|a|,|b|)`. Without a
usable real Cast3M run the last two are `BLOCKED`. Only a run that
this repository's `scripts/run_cast3m_oracle.sh` marks `oracle_verified` can
make them `PASS`. Exit status is 0 (every
case met what it expects), 1 (FAIL) or 2 (BLOCKED). Evidence goes to `evidence/<run>/`.

`--oracle-mode arm64-vm` uses the emulated Cast3M launcher instead, on
`.dgibi` cases and tolerances of committed `corpus/<set>/manifest.json` files
only, with no timing. See
[`docs/cast3m-arm64-vm-oracle.md`](../docs/cast3m-arm64-vm-oracle.md) and
[Emulated run status](#emulated-run-status).

Interfaces:

- oracle: `scripts/run_cast3m_oracle.sh [--timeout SEC] <case.dgibi>
  <outdir>`. The harness reads its JSON result, then the listing from the
  `stdout_log` and `stderr_log` it names (`<case>/oracle_run/`). Exit 77 is
  `BLOCKED`; a usage or plumbing failure is `FAIL`. The JSON is read only when
  the program of `--oracle-cmd` is that script. Any other `--oracle-cmd`
  is run like an engine and must print the listing;
- engine: `gibiane <case.dgibi>` (`--engine-cmd` overrides).

A run with a business error, non-zero exit, timeout or missing end marker fails
its checks even when its numbers match.

## Negative cases

A case with `expected_error: true` needs an error banner or an exit code from 1
to 125. A silent exit 0 is a `FAIL`. So is any crash, even with a banner: a
timeout, a signal death, exit 101 (Rust panic) or 126 and above, `panicked at`
or `fatal runtime error` in the output, or the oracle runner's `crash` status.
With a verified Cast3M, Cast3M must report an error too.

`engine_diagnostic.contains` names the category first, then any details. The
engine must print them in one diagnostic of one stream: a header
` ***** ERREUR ***** <category>[ dans l'operateur <op>][ (ligne N)]` and the
message line right after it. The category must equal the header's; each detail
must be the operator or appear in the message. Only the first error line of a
stream counts, and every stream that reports an error must match. This holds in
every repeat and, for a syntax case, in the parse check. The wording is
Gibiane's. It is never applied to Cast3M and states no Cast3M code.
`engine_rejection` in `result.json` is `category_demonstrated` when the
diagnostic names the case's category (`demonstrates_category`), `generic` when
it only shows some error, and `null` when the case did not pass.

## Emulated run status

With `--oracle-mode arm64-vm`, `runs.oracle.status` in `result.json` is one of:

| Status | Meaning | Credit |
| --- | --- | --- |
| `ok` | level 0, exit 0, no error, end marker | numbers are compared |
| `cast3m_error` | error reported, end marker never reached | rejection |
| `cast3m_error_continued` | error reported, then the program ran on to its end marker | none, the case is `FAIL` |
| `crash` | crash, fatal error, guest failure, or a listing that cannot be trusted; `reason` says which | none |
| `timeout` | stopped by a time limit | none |
| `blocked` | the VM was not started | none |

`cast3m_error_continued` needs all of this, else the run is `crash`:

- a numbered diagnostic header (`***** ERREUR N *****`) in the output, and
  every error line before the single `GBM_END`. Echoed source is ignored;
- a non-zero error level and an exit code from 1 to 125 other than 101, equal
  to the launcher's;
- the usual marker, metric, crash and unmodified-input checks.

These refuse any run as `crash`, whatever it would otherwise be:

- a line of stdout, echoed source apart, that names `CAST3M_START` or
  `CAST3M_EXIT` in any case and is not exactly that marker. Padding with spaces
  or tabs, a sign or other text on the line is not allowed;
- a STOP-like line other than the single one allowed below;
- on stderr, a line with the shape of a start, exit, end banner or `GBM`
  marker, or an error line. Blank lines, IEEE notes and the allowed `STOP` pass;
- an error header whose number is not 1 to 5 digits, such as `000007`, `-7`
  or `7.5`;
- a `GBM` line at or after the first error line, with no `GBM_END`. It does not
  say whether the program stopped or went on. Metrics printed before the error
  leave a rejection as it is.

A line is STOP-like when it is not echoed source and holds the word `STOP` or
`ERRORSTOP` in any case, or `STOP` followed by a number, even glued to other
text. One such line may appear in the two streams together. It must read
`STOP N`: upper case, only spaces or tabs around, `N` being 1 to 9 ASCII digits
(leading zeros count in the 9) equal to the exit code. On stdout it must stand
between the end banner and the exit marker. So a signed or non-integer value,
`ERROR STOP`, a bare or glued `STOP`, and a repeated or contradicting line all
refuse the run, as does a `MESS` text with the word `STOP`.

No case name, message or error code is special. Cast3M 2026.0 did this on
`neg_type_mismatch` and `neg_singular_no_bc`, where Gibiane stops at the error.
Results recorded before this status existed show `crash` for them, with the
same `FAIL`. The native mode does not have this status.

Replay the five saved listings of the `07056c3` campaign, without a VM. They
are private and stay outside git; the test checks their SHA256 first:

```sh
export PYTHONDONTWRITEBYTECODE=1 GIBIANE_BIN=/path/to/gibiane
CAST3M_VM_REPLAY=~/.local/share/gibiane-benchmark/runs-rust/arm64-vm \
  python3 -m unittest discover -v harness -p test_cast3m_vm.py -k RealListing
```

Limits:

- A listing shows printed lines, not executed statements. A program that prints
  a diagnostic header itself with `MESS` cannot be told from Cast3M, though the
  error level must still agree.
- A program that goes on after an error but prints no `GBM` line cannot be told
  from one that stopped: it stays `cast3m_error` and is credited as a
  rejection. Echoed source, IEEE notes and `MESS` text are not read as proof
  either way.
- Only two real continued runs exist, both level 2 and exit 8. No real run that
  stops at the error has been seen.

## Stages

Each `result.json` has a `stages` object, and `summary.json` counts each stage
on its own in `stage_counts`.

| Stage | Meaning |
| --- | --- |
| `inventory` | input exists and matches its SHA256 |
| `parse` | with `--engine-parse-only-flag`: `PASS` or `FAIL` from `<engine> --parse-only <case>`. Without it: `INFERRED_FROM_EXEC` after a clean positive run, else `NOT_RUN` |
| `execute` | positive case: clean run. Negative case: the process exited by itself |
| `internal_assertions` | closed forms within tolerance, or the expected error. `ACCEPTANCE_ONLY` for a clean `expected_acceptance` case |
| `oracle_numeric_compare` | `PASS` only for numbers compared with verified Cast3M, else `FAIL`, `BLOCKED`, or one of the two below |

A case with no metric never reaches a numerical `PASS`. When the runs behave as
expected, `oracle_numeric_compare`, and so `oracle_compatibility`, is
`ACCEPTANCE_ONLY` (`expected_acceptance`: the input ran cleanly on both sides)
or `REJECTION_ONLY` (`expected_error`: both sides rejected it). The case
`status` is still `PASS`. The three checks of an `expected_acceptance` case are
`ACCEPTANCE_ONLY` too.

A parse `PASS` never makes a case `PASS`. A parse `FAIL` fails the case, except
a clean rejection of a syntax negative case (`error_category: "syntax"` or
`expected_parse_error: true`). Such a case with a declared diagnostic also fails
if the parser accepts it or rejects it for another reason. A crash, or an input
changed or deleted by the run, fails any case. The check runs in every repeat.

## Wave 3

`corpus/wave3-advanced` has ten cases: axisymmetric, 3D, convection, modal,
plasticity, transient, dynamics, shell and contact. Its `execution_status`
says what has run. Discretised cases state their tolerance in each
`tolerance_note`.

## Timing

`--repeats N` runs each side N times. Each repeat asks the oracle first, then
parses (if asked), then runs the engine, so no engine process starts before the
oracle. Versions are read after the last case. `timing.<side>` holds the raw samples and
median/min/max of the samples that met the expectation. Every repeat is checked
and recorded in `repeat_results`; engine and oracle are paired by repeat number.
One failing repeat fails the case, and one blocked repeat prevents `PASS`. Engine peak RSS comes from GNU `/usr/bin/time`
and is `null` without it. Oracle samples come from the runner.

`corpus/v1` mirrors the published, immutable `corpus-v1`; do not edit it in
place. The Rust engine at `c072879` parsed and executed all three v1 cases, with
closed forms passing over five repeats (`../report/evidence/merge-c072879/suites.log`),
while the Cast3M oracle stayed `BLOCKED` on each case (`../report/evidence/merge-c072879/oracle-first.tsv`).
No Cast3M comparison exists. A fix goes into a new `corpus-v2`.
