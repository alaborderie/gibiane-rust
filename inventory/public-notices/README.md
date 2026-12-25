# Public Cast3M notice links

A partial, metadata-only list of official Gibiane operator and procedure notices,
reconciled by name with the 207 items of `coverage-v1`. It gives **no
compatibility credit**.

## Files

- `observations-2026-12-24.json` records each search query and the official
  notice and procedure links it returned, plus the one direct request.
- `notices-v1.json` is generated. It holds the observed names, their links, the
  queries that returned them, one row per v1 item, and the SHA-256 of the
  observations.
- `build.py` regenerates or checks it offline with the standard library.

```bash
python3 inventory/public-notices/build.py
python3 -I inventory/public-notices/test_build.py
```

## Provenance and limits

- `robots.txt` on `www-cast3m.cea.fr` answered HTTP 403 on 2026-12-24
  (`docs/oracle-status.md` records the same for the rest of the site). No other
  request was made to it, and no mirror, cache or other client was used.
- Links come from search-engine results. No result page was opened, so no link
  is known to resolve and no page fingerprint exists. The SHA-256 covers our
  observation record only.
- The search tool also returns a generated summary. Some summaries quoted notice
  wording or procedure pages. None of that text is stored or used here.
- **The list is incomplete.** The official index was not read, so
  `official_notice_total` is `null`. An absent name (`no_notice_observed`) says
  nothing about whether Cast3M has it.
- The set depends on the queries, which were chosen from v1 names and domains.
  It is not a sample, and reruns may return different links.
- A link does not say whether a name is an operator, a directive or a procedure.
  `procedure_pages` only means the link used the site's `page=procedures` form.

## Reconciliation

| `match` | Meaning |
| --- | --- |
| `name_match` | Same spelling, ignoring case. Meaning not checked. |
| `shared_name_ambiguous` | Same spelling, but several v1 items use that name. |
| `variant_ambiguous` | The item is a variant (`PASAPAS-thermal`) of a notice name. |
| `no_notice_observed` | The item is a keyword and no link was observed. |
| `not_a_keyword` | The item is a behaviour or feature, not a Gibiane name. |

No alias or abbreviation is guessed: `DYN_NL` is not matched to `DYNAMIC`.

## Denominators

Each count in `denominators` is separate. Do not add them to each other, to the
207 v1 items, or to the 1,300 example files of `catalog/catalog-v1.json`. Notice
names with no v1 candidate are the extension beyond v1.

## To complete this

Someone with authorized access has to supply the index page
(`index.php?page=notices`) or the notice file names from a licensed Cast3M
distribution. Names and links are enough; no notice text is needed.
