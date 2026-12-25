# DECONV: not implemented, specification missing

`procedures.DECONV` stays `not_implemented`. None of the sources consulted
below gives its call syntax; a source not consulted may. The engine reports the
name as unknown instead of guessing an interface. (Checked 2026-12-24.)

## Sources

| Source | What it supports |
| --- | --- |
| [Official notice](https://www-cast3m.cea.fr/index.php?notice=DECONV&page=notices) | Only that a notice link exists. The site answers HTTP 403 to this machine (`oracle-status.md`), so the page was not requested. |
| [Frau and Wang, AFPS 2015](https://cea.hal.science/cea-02491632/document), section 3.5 | About `DECONV3D`, not `DECONV`. A signal prescribed at the free surface is deconvolved to get an equivalent force field on the soil boundary. The same model has a Lysmer absorbing boundary and Rayleigh damping fitted at two frequencies. No operand, type, default or output is given. |
| [Fares et al., NED 2022](https://hal.science/hal-03769716v1/file/R_Fares-el_al-NED2022.pdf) | A column deconvolution used with Cast3M: transfer functions from the response to an impulsive force at the base, with Rayleigh damping. It never names `DECONV`. |

Not opened: the site's `page=procedures` link, which may show CEA source, and an
ENEA copy of the CEA site, because a copy would work around the refusal.

**Exposure to report.** The search tool returned generated summaries that mixed the
notice with the procedure page. They mentioned an operand list, some defaults and
some output names. None of it is recorded here, used in code, or trusted as a
specification. Whoever implements the interface should work from the notice itself.

## What is missing

- Operand names, order, types, units and which ones are optional.
- How soil layers are described, and the accepted analysis modes and directions.
- The output objects, and which damping they already contain.
- The damping law, sampling, padding, frequency cut-off and boundary impedance.
- Whether the input is a free-surface or an outcrop motion. The two differ by a
  factor that depends on the soil profile.
- Error cases and limits.

The layered-column equations are public, but each point above changes the numbers
or the interface. A numerical kernel is therefore not included: no script could
reach it, and its tests would say nothing about `DECONV`.

## Current behaviour

Checked with the CLI at `a15055c`. The oracle was called first on the same files
and was `BLOCKED` (exit 77).

| Script | Engine |
| --- | --- |
| `TR = DECONV 1. 2.;` | Exit 1, `OPERATEUR INCONNU`, naming `DECONV` |
| `DEBP DECONV X*'FLOTTANT'; FINP (2. * X); Y = DECONV 3.;` | Exit 0, `Y` is `6.`: a script may define its own `DECONV` |

## To unblock

Supply the notice text from an authorized Cast3M copy, without the procedure source.
Then write the original `.dgibi` cases and run them on the oracle before the engine.
