# Cantilever

## Sub-features

Tip displacement and rotation, reaction and moment.

## How to get to it (user POV)

Run `target/release/gibiane corpus/v1/beam_cantilever.dgibi` from the repository root after building.

## Driving it with scripts/verify.py

Run `python3 scripts/verify.py`. In the printed directory check `beam_cantilever-engine/stdout.txt` and `cases.beam_cantilever.engine.analytical` in report.json. Expect w_tip ≈ 0.001587301587 m, theta_tip ≈ 0.00119047619 rad, r_y ≈ −1000 N and m_root ≈ 2000 N·m. Use the full precision manifest for acceptance. Require GBM_END, exit 0 and no diagnostic.

## Gotchas

The root moment is a magnitude. Do not compare a signed component to this quantity. Missing output or a hash mismatch is a failed journey. Preserve the evidence and report the first cause.
