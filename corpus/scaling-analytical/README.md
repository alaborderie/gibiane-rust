# Scaling analytical corpus

The three `corpus/v1` cases with larger meshes. Constants are those of v1; only
`N`, the number of elements along the axis, changes.

| Family | N | Elements | Nodes |
| --- | --- | --- | --- |
| `bar_axial` | 64, 256, 1024, 4096, 16384 | N SEG2 | N+1 |
| `beam_cantilever` | 64, 256, 1024 | N SEG2 | N+1 |
| `thermal_1d` | 64, 256, 1024, 4096, 16384 | N QUA4 | 2(N+1) |

13 cases. A failed or timed-out case stays in the denominator.

```sh
python3 corpus/scaling-analytical/generate.py            # regenerate
python3 -m unittest discover corpus/scaling-analytical   # no engine needed
corpus/scaling-analytical/run.sh NEW_EVIDENCE_DIR        # oracle first, then Rust
```

`run.sh` uses the unchanged harness, one case at a time, with 120 s and 4 GiB of
address space per process. It exits 0 on PASS, 1 on failure, 2 when nothing
failed but the oracle is missing (BLOCKED).

## What is checked

`references` hold the metrics of v1; `harness/compare.py` judges them.
`field_references` hold the mesh counts (`NBEL`, `NBNO` printed by the script
itself), interior points, field extrema, reactions and the zero transverse
gradient. The harness ignores that key; `collect.py` judges it from the same run.
Script bodies and closed forms come from `corpus/wave4-fields/generate.py`.

## Tolerances, fixed before the first run

`|a-b| <= atol + rtol*max(|a|,|b|)`. The discretisations are nodally exact for
these loads, so only round-off remains. A backward stable solve in double has a
relative forward error of about `b = 2^-53 * kappa`, `kappa` being the condition
number of the stiffness matrix.

- Bar and conduction: `kappa = 16 N^2 / pi^2`. At N=16384, `b` is about 5e-8.
- Cantilever: `kappa = 16 (N/1.875)^4`. At N=1024, `b` is about 1.6e-4.
- `rtol = max(1e-6, b)`, the v1 value unless conditioning exceeds it.
- `atol = max(atol of v1 for the unit, b * S)`, `S` being the largest reference
  magnitude of that unit in the case. It is not limited to expected zeros: the
  harness adds it to the relative term for every metric of that unit, so small
  nonzero values inherit absolute slack from a larger reference.
- Mesh counts are exact.

`collect.py` applies the same rule to `field_references`. For
`beam_cantilever_n01024` (`b = 1.5802469e-4`, `rtol = b`), `w_q1` has reference
`1.3640873e-4 m` and `atol = 2.5083284e-7 m` from `S = w_tip = 1.5873016e-3 m`.
At that value the relative term is only `2.156e-8 m`, so the allowed absolute
difference is dominated by `atol` (92% of the total at a 0.19% excess). A value
of `1.3666791e-4 m` (+0.19%) differs by `2.5918e-7 m`, below the total tolerance
`2.7243e-7 m`, and passes. The accepted excess reaches about 0.20%, not the
0.0158% suggested by `rtol` alone.

`b` estimates the relative forward error expected from conditioning; it does not
set the precision every metric must meet. The effective requirement on a small
component is looser because `atol` scales with the largest reference of its unit
rather than with that component. The `kappa` estimate ignores the multiplier rows
and the mixed `m` / `rad` scaling of the beam. A miss is reported as a miss; the
bound is not widened afterwards.

The cantilever stops at N=1024: at N=4096 the same bound is about 4e-2, which
would accept wrong results.

## Limits

- No Cast3M run exists (`docs/oracle-status.md`). Every oracle side is
  `BLOCKED`. Nothing here shows Cast3M compatibility or compares speed.
- Each `engine_single_sample` in the evidence is one unrepeated run on a shared
  machine. It is not a benchmark.
- Uniform 1D solutions only. These cases grow the system size, not the physics.

## First run

`evidence/first/`, inputs and tolerances at commit `0d6f275`, committed before
the run. `results.json` records versions, the manifest SHA256 and each input
SHA256; `engine.sha256` identifies the binary.

| Side | PASS | FAIL | BLOCKED |
| --- | --- | --- | --- |
| Cast3M oracle | 0/13 | 0/13 | 13/13 |
| Rust engine against closed forms | 13/13 | 0/13 | 0/13 |

`results.json` says `dirty: true` only because the new evidence directory was
still untracked while the harness ran.
