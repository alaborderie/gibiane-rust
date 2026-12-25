# Wave 4: fields, reactions and one-parameter witnesses

15 original inputs, three families of five. Every variant differs from its
base by one parameter. All earlier corpora and their counts are unchanged.

```sh
corpus/wave4-fields/run.sh [NEW_EVIDENCE_DIR]    # oracle first, then Rust
python3 -m unittest discover corpus/wave4-fields # invariants, references, run.sh
python3 corpus/wave4-fields/generate.py          # regenerate inputs
```

`run.sh` exits 0 on PASS, 1 on any failure or error, 2 when nothing failed but
an oracle is missing (BLOCKED). A failure wins over BLOCKED. A failed step does
not stop the independent ones; only a failed build skips the engine run. Without
Cast3M, exit 2 is the expected result, not a pass.

The script never deletes evidence. It writes to a new directory under
`target/wave4-fields/`, or to `NEW_EVIDENCE_DIR`, which is relative to the
repository root and must be absent or empty.

| Family | Base | `section` / `inertia` / `conductivity` | `amplitude` | `sign` | `zero` / `equal` |
| --- | --- | --- | --- | --- | --- |
| `w4_bar` | L=1.6 m, A=4e-3 m², E=200 GPa, F=24 kN | A=1e-2 m² | F=60 kN | F=-24 kN | F=0 |
| `w4_beam` | L=1.5 m, I=5e-6 m⁴, E=200 GPa, F=800 N | I=1.25e-5 m⁴ | F=2 kN | F=-800 N | F=0 |
| `w4_thermal` | L=0.8 m, H=0.2 m, k=25 W/(m·K), T0=320 K, T1=380 K | k=80 | T1=470 K | T1=260 K | T1=T0 |

The beam `inertia` variant sets `INRY` and `INRZ` together: both take the one
parameter `I`. Meshes have 8 elements along x, so L/4, L/2 and 3L/4 are nodes.

## What is checked

- `manifest.json` `references`: the metrics the harness already knows
  (tip values, reactions, extreme stress or flux). `harness/compare.py`
  judges them without any change.
- `manifest.json` `field_references`: interior points, field extrema, shear and
  moment fields, signed clamp moment, transverse reactions, thermal reactions.
  The harness ignores this key. `check_fields.py` judges it from the metrics of
  the same harness run.
- Sensitivity witnesses: a variant's output must differ from the base reference
  exactly where the closed forms differ. An engine that ignored the changed
  parameter fails. Some values must stay put: a statically determinate
  reaction does not move with section, inertia; temperatures do not move with
  conductivity.

`test_wave4.py` re-derives every reference with an exact rational finite element
solve, and shows that the judge rejects ignored parameters, missing values and
a near-zero value above its absolute tolerance. Its duplicate check skips
`evidence/` folders, which hold copies of the inputs that ran.

`test_run_sh.py` runs the real `run.sh` with a stubbed runner, build and harness
and checks its exit status for the pass, false value, blocked and error cases.

## Tolerances, fixed before the first run

`|a-b| <= atol + rtol*max(|a|,|b|)`, `rtol = 1e-6`.

The discretisations are nodally exact for these loads, so only round-off
remains. A double carries about 1e-16 and these systems are tiny, so 1e-6
relative leaves several orders of margin while still catching any modelling
error. A relative bound is zero when the expected value is zero, so `atol`
decides there:

| Unit | atol | Smallest non-zero magnitude of that unit |
| --- | --- | --- |
| m, rad | 1e-12 | about 1e-5 |
| N, N·m | 1e-6 | 800 |
| Pa | 1e-4 | 2.4e6 |
| K, K/m | 1e-9 | 75 (K/m), 260 (K) |
| W/m, W/m² | 1e-6 | 375 |

These are the values `harness/analytical.py` already uses, extended to the new
units. Before fixing them, the operators were tried on throwaway inputs to
confirm the engine accepts them; no file of this corpus had been run.

## Limits

- No Cast3M run exists (`docs/oracle-status.md`). Every oracle comparison is
  `BLOCKED`. Nothing here shows Cast3M compatibility.
- The Gibiane syntax is unconfirmed by Cast3M, notably `'REAC'` then `'RESU'`
  on a conduction solution, `'MAXI' x 'ABS'` and `'EXCO' x 'T' 'T'`.
- Sign and component names of beam section forces (`EFFY`, `MOMZ`) and of the
  thermal reaction follow this engine's convention. A Cast3M run may disagree.
- Interior probes sit on nodes. They do not test interpolation inside an element.
- Uniform 1D solutions only: no 2D gradient, no mesh convergence.

## Results

See `RESULTS.md`. `evidence/` holds the first run, unchanged, and
`evidence/rerun/` the run after the `run.sh` fix.
