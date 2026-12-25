# Axial bar

## Sub-features

Displacement, support reaction and stress extrema.

## How to get to it (user POV)

Run `target/release/gibiane corpus/v1/bar_axial.dgibi` from the repository root after building.

## Driving it with scripts/verify.py

Run `python3 scripts/verify.py`. In the printed directory check `bar_axial-engine/stdout.txt` and `cases.bar_axial.engine.analytical` in report.json. Expect u_tip ≈ 9.523809524e-6 m, r_x ≈ −10000 N and both stress extrema ≈ 1e6 Pa. Use the full precision manifest for acceptance. Require GBM_END, exit 0 and no diagnostic.

## Gotchas

Check the force sign and the section used to convert force to stress. Missing output or a hash mismatch is a failed journey. Preserve the evidence and report the first cause.
