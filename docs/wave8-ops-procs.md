# Language, operators, procedures and meshing: 19 items checked

159 cases in `corpus/wave8-ops-procs` compare the engine with closed forms, exact
counts and expected refusals. Everything was written from the equations. No source
of Cast3M or of another engine was read.

No Cast3M installation was available: `scripts/run_cast3m_oracle.sh` ran before the
engine on every case and answered 77, `BLOCKED`. **Nothing here shows parity with
Cast3M.** Names and syntax are recalled from public documentation.

```
python3 corpus/wave8-ops-procs/make_manifest.py                      cases and references
python3 corpus/wave8-ops-procs/run.py target/debug/gibiane --write   evidence/results.json
```

`make_manifest.py` computes the references before any run. A value passes when
`|got - value| <= rtol |value| + atol`; words and written files compare exactly.

## Bugs fixed

Each one was reproduced first. The regression tests are in
`crates/gibiane-interp/tests/ops_procs.rs`, `processor_time.rs` and `language.rs`.

| Item | Before | Now |
| --- | --- | --- |
| expressions | ENTIER against FLOTTANT rounded above 2^53: `9007199254740993 > 9007199254740992.` was false | exact |
| expressions | `LISTENTI ** n` refused | works |
| `TEMPS` | `'CPU'` returned the elapsed time | processor time, in steps of 10 ms on Linux |
| `VECT` | unknown components gave arrows of zero length, an unknown colour was ignored | refused |
| `CHARTHER`, `CHAR` | only the first of several curves was used, without a word; unordered times passed until `TIRE` | refused |
| `CHARTHER` | no way to name an outside temperature | `'TE'`, `'TECO'`, `'TERA'`, `'TIMP'`, `'FLUX'` accepted |
| `G_THETA` | `'SYME'` on a mesh with both sides of the crack doubled G | refused |
| `@EXCEL1` | blank cells between blanks (`'SEPA' 'ESPA'`) shifted the columns | refused |
| `REDU` | a field over several zones, or on part of the mesh, lost elements or was refused | the common elements are kept |
| `CHAN` | `NOEUD`, `STRESSES`, `GRAVITE` averaged between neighbours: K = 1 beside 3 gave 2 at the interface | each element keeps its values |
| `CHAN` | `GRAVITE` from the nodes of a QUA8 took the mean of the nodes | value at the centre |
| `CHAN` | `'CHPO'` ignored the model it was given | restricted to the model |
| `CHAN` | `'CHAM'` refused a solved temperature because of its multipliers `LX` | multipliers left out |
| `CHAN`, `NOMC`, `EXCO` | could give two components the same name | refused |
| `MINI`, `MAXI` | `'ABS'` ignored on a pair of lists; no pair of LISTENTI, no numbers | work |
| `PVEC` | no MCHAML; the product of two CHPOINT depended on the order of supports | both fixed |
| `ENLE`, `REMP` | rank n + 1 appended the value; a second integer was swallowed | refused |
| `ENLE`, `INSE` | no list of ranks, no list to insert | work |
| `SURF` | the mesh changed from run to run | the same every time |
| `SURF` | 20 of 300 random crossed contours gave overlapping triangles | refused |
| `SURF` | three-node contours refused under `TRI6` | their middles are kept |
| `COUT` | lines of opposite directions gave an area of 1.11 for 2 | refused |
| `COUT` | lines sharing an end gave flat triangles | merged there, exact area |
| `REGL` | opposite or identical lines gave crossed or flat elements | refused |
| `REGL` | crossed lines cut in one layer gave a folded QUA4 of area 0.9; a curved line could turn a QUA8 or TRI6 back; lines sharing an end gave a QUA4 with one node twice, whose integral was wrong (1.33 for 1) | refused; `COUT` joins lines that share an end |
| `SURF` | only the chords of a TRI6 contour were checked: a bent side turned elements back, or crossed another side | refused |
| `CHAN` | two overlapping zones with different values: the first won, so `A ET B` and `B ET A` differed | refused |
| `EGA`, `NEG` | a tolerance rounded an ENTIER above 2^53 to a FLOTTANT: `9007199254740992. EGA 9007199254740993 0.` was true; it was not read at all after two ENTIER | exact, and read |
| `EGA`, `NEG` | the difference was rounded beside a fractional FLOTTANT, and a large one was cut to 2^127: `4503599627370495.5 EGA 9007199254740993 4503599627370496.` and `1.E40 EGA 1 1.E39` were true | `\|a - b\| <= tol` in exact arithmetic for any two numbers |
| `REGL`, `SURF` | a QUA8 or TRI6 whose Jacobian was negative by less than 1e-9 of its area passed | the Jacobian must be positive everywhere; one that vanishes at a corner is refused |
| `MINI`, `MAXI` | `'ABS'` overflowed on -2^63 even when another number was the answer | compared by magnitude, refused only as the answer |
| `COUL` | no MCHAML; an unknown colour, or a CHPOINT, was ignored | works, or refused |

## Checked scope

| Item | References |
| --- | --- |
| expressions | left-to-right values, truncated division, truth tables, equalities with a tolerance, strings, 11 refusals (division by zero, overflow, types) |
| `TEMPS` | `'CPU'`, `'HORL'`, `'ZERO'`: types, never negative, never back |
| `VECTEUR` | type, `ET`, scale and direction of arrows read back from the SVG, colours |
| `CHARTHER` | `T = Te + (q + sL)/h + (q + sL)x/k - s x²/2k`; imposed temperature; `ρc(T - T0) = s ∫f dt`; lumped body under an outside ramp, `T = Te - (Te'/r)(1 - exp(-rt))`, `r = h/ρcL` |
| `G_THETA` | see below |
| `@EXCEL1` | exact bytes in `,` `;` and tab, quoting, columns of unequal lengths, several curves and lists, round trip of extreme doubles |
| `CHAR` | default name, interpolation, constant ends, sum, scaling |
| `REDU` | CHPOINT by mesh and components, MCHAML by mesh and model, MMODEL: counts and integrals |
| `CHAN` | `x²` on QUA8 through every support, jumps, nature, names, subtype, QUA4 to QUA8 and back, TRI3, CUB8 to CU20 |
| `CHAN` thermal | two layers in series: `q = ΔT / (e1/k1 + e2/k2)`, both gradients at the interface, T; `T = x² - y²` on QUA8 |
| `MINI`, `MAXI` | numbers, lists, pairs, fields, `AVEC`, `SANS`, `ABS`; `min + max = a + b` |
| `DIV` | linear and quadratic fields on QUA4, QUA8, TRI6, CUB8, CU20, TE10, axisymmetric; integral equal to the flux through the faces |
| `PVEC` | values, antisymmetry, orthogonality, `\|a×b\|² + (a.b)² = \|a\|²\|b\|²`, on POINT, CHPOINT, MCHAML |
| `ENLE`, `INSE` | three list types, first, last and several ranks, sublists; key of a TABLE and component of a CHPOINT for `ENLE` |
| `SURF` | L of area 4 and its centre, both directions; half disc in TRI3 and TRI6; `2N - E - B = 2` |
| `REGL` | sector `(R² - r²) n sin(θ)/2`, plus parabolic segments in QUA8 and TRI6; nodes, elements and edges |
| `COUT` | 4 against 7 elements: rectangle, quarter ring, lines sharing an end |
| `COUL` | colours, same nodes and elements, same values, source unchanged |

### G_THETA

Two independent references:

- **Williams field.** The nodes of a ring around the tip take the exact mode I
  displacement for `K_I = 1`. `G = K_I²/E'`, with `E' = E/(1 - ν²)` in plane strain
  and `E` in plane stress. Three domains agree with it within 0.2 % on QUA8 and
  TRI6. With QUA4, halving the mesh twice divides the error by 4 (within 10 %) each time on two
  domains.
- **Strip.** Half height `h`, rigid edges moved by `±v0`, crack to the middle. The
  problem is solved. Far ahead `ε_yy = v0/h` alone, far behind nothing, hence
  `G = (λ + 2μ) v0²/h` for any crack length. Two domains agree within 2e-4 on graded
  QUA8. On uniform QUA4 each halving at least halves the error, below 5e-4 at `h/32`.

The strip is 8 long for a half height of 1. Its finite length is part of the
remaining difference.

## Limits

- **Expressions:** Gibiane has no operator precedence: `1 + 2 * 3` is 9. The line of
  the inventory that asks for "standard operator precedence" does not describe the
  language. `ET` and `OU` evaluate both sides. Without a tolerance, `ENTIER EGA FLOTTANT`
  truncates the real, as before. With one, the distance to the real itself counts:
  `2 EGA 2.9 0.5` is false.
- **`TEMPS`:** nothing on memory (see Wave 17-C in the spec audit). Outside Linux
  `'CPU'` is the elapsed time.
- **`VECTEUR`:** a drawing object. No linear algebra on it.
- **`CHARTHER`:** one curve a field. A point flux is a power `Q`: `FLUX` refuses POI1.
- **`G_THETA`:** plane, isotropic, linear, straight crack without traction, no body or
  thermal load. It gives G, never K_I and K_II apart.
- **`@EXCEL1`:** delimited text only, no `.xls` nor `.xlsx`.
- **`REDU`:** no NUAGE. A `RIGIDITE` is reduced to a mesh only (Wave 17-B). Elements match by their nodes in order,
  so a reversed element is another one. A CHPOINT without a common node gives an
  empty field.
- **`CHAN`:** no QUA4 to TRI6 in one step, no `SOMM` nor `MASSE`.
- **`COND` and the like** want the zones of the material to be those of the model. A
  material in two zones does not fit a model in one.
- **`INSE`** has no meaning on a field and refuses it. Since Wave 13-C `ENLE` refuses a key
  or a component that is not there, and leaves its TABLE unchanged: see
  [`notice-forms.md`](notice-forms.md).
- **`SURF`:** triangles only, flat contours, no holes. A contour too bent for its
  elements is refused, not cut more finely.
- **`REGL`, `COUT`:** an element that turns back on itself is found on any surface, two
  neighbours folded on each other on a flat one only. `COUT` sews no volume
  between two surfaces, but joins a surface to a point (Wave 13-C).
- **`DALL`, `ROTA`** do not check their elements for folds.
- **`COUL`:** the sides (`COTE`) of a coloured surface keep their colour. A CHPOINT has
  none.
