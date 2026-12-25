# Steady heat conduction

## Sub-features

Boundary and midpoint temperatures, signed flux and magnitude.

## How to get to it (user POV)

Run `target/release/gibiane corpus/v1/thermal_1d.dgibi` from the repository root after building.

## Driving it with scripts/verify.py

Run `python3 scripts/verify.py`. In the printed directory check `thermal_1d-engine/stdout.txt` and `cases.thermal_1d.engine.analytical` in report.json. Expect t_0 = 300 K, t_mid = 350 K, t_l = 400 K, qx_min and qx_max ≈ −1000 W/m² and q_mag ≈ 1000 W/m². Use the full precision manifest for acceptance. Require GBM_END, exit 0 and no diagnostic.

## Gotchas

A positive magnitude does not establish the sign of the flux. Missing output or a hash mismatch is a failed journey. Preserve the evidence and report the first cause.
