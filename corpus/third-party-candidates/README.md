# Third-party candidates

To check a newer engine, run a new campaign ([campaign.md](campaign.md)). The
commands below check the historical binary only.

Reproduce from the repository root. The binary must be the c072879 build whose
SHA256 is pinned in `verify.py`. Needs `bwrap`, `prlimit` and `timeout`.

```bash
python3 -I tests/third_party_candidates/test_verify.py
python3 -I tests/third_party_candidates/verify.py --binary <path to gibiane> \
  --out corpus/third-party-candidates/evidence
```

| Candidate | Parse | Execution | Analytical value | Cast3M oracle |
| --- | --- | --- | --- | --- |
| fz-cast3m-poutre | pass | pass | pass | BLOCKED |
| kd-railway-modal | pass | not executed, undefined inputs | none | not compared |
| failurecriteria-ct20-2d | pass | not executed, missing mesh and MFront library | none | not compared |
| failurecriteria-psnt2-shear | pass | not executed, missing mesh and MFront library | none | not compared |
| **Total of 4** | 4 | 1 | 1 | 0 |

`verify.py` pins each candidate's id, path, SHA256, repository and commit, and\nrefuses a manifest that differs before it launches anything.\n\nRaw output is in [evidence/results.json](evidence/results.json).

## What this does not prove

- No Cast3M comparison exists. The oracle is BLOCKED (`docs/oracle-status.md`).
- `--parse-only` checks syntax. It says nothing about operator support or meaning.
- The analytical value covers one displacement of one linear elastic beam.
- The evidence is for the c072879 binary, not for later engine sources.
- Upstream byte identity was recorded at fetch time. The script checks the files
  against that record and does not contact upstream.
- If an oracle becomes VERIFIED, `verify.py` runs it only inside bwrap, as
  described in [campaign.md](campaign.md). The oracle comparison path has never
  run with a real Cast3M.
