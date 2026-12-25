# What an instruction does with its results

An instruction runs its operators from left to right, then hands what is left to
the names on the left of `=`. The table lists the cases the tests cover. It does
not claim that every way to lose a value is caught: see the limits.

| Written | Outcome |
| --- | --- |
| `X = 'WORD' ;` `X = WORD ;` | The word itself. An unset name reads as a word. |
| `X Y = 'WORD' 1. + 1. ;` | One value per name, `'WORD'` and `2.` |
| `X = 'WORD' 1. + 1. ;` `'WORD' 1. + 1. ;` | `OPERATEUR INCONNU`. A word stands where the operator should and only infix operators ran. |
| `X = PROC 1. ;` with two results | The first result. The surplus of one call may go unnamed. |
| `PROC 1. ;` | Every result ignored. |
| `X = PROC 1. 'WORD' ;` `X = VRAI (1 EGA 1) ;` `X = (1. 'WORD') ;` | `OPERANDE`, "operande en trop" |
| `X Y = W ;` `X Y = T . 1 ;` | `OPERANDE`, "1 resultat(s) pour 2 nom(s)". A lone variable or table entry is one value. |
| `(PROC 1.) ;` with two real results, `(COOR P) ;` | Ignored like `PROC 1. ;`, even if the parentheses made a `POINT` of them. |
| `(1. 2.) ;` `((1. + 1.) (2. + 2.)) ;` | `OPERANDE`, "operande en trop : POINT". The coordinates do not come from one call. |
| `X = 'WORD' PROC 1. ;` where `PROC` gives nothing | `OPERANDE` on `PROC`, "aucun resultat a affecter" |
| `X = (PROC 1. 'WORD') ;` `FINP (PROC 1. 'WORD') ;` `SI PROC 1. (1 EGA 1) ;` where `PROC` gives nothing | `OPERANDE` on `PROC`, "operande en trop" |
| `FINP A + 1. ;` `RESP A + 1. ;` | `OPERANDE` on the symbol. Results are values, so write `(A + 1.)`. |
| `R = RIGI 'WORD' ;` `R = MASS 'WORD' ;` | `VALEUR`, naming the expected `MMODEL` and the `MOT` found |

## Limits

- **No oracle.** Cast3M is not installed (see `oracle-status.md`). The public
  documentation reached so far gives operands picked by type and `RIGI` applied
  to a model. The other rules are this engine's choices. Which results Cast3M
  drops, and its error wording, are unconfirmed.
- `X Y = 'WORD' 1. + 1. ;` is accepted even if `WORD` was a mistyped operator:
  the counts match, so nothing is lost and nothing tells the two apart.
- Two or three numbers left for one name are a point, even when a call gave
  them: with `OPTI DIME 2`, `X = PROC 1. ;` with two real results makes a
  `POINT`.
- Only the last call is checked for a missing result. `X = PROC 1. 2 + 3 ;` where
  `PROC` gives nothing stores `5`.
- Parentheses around a call without result count for nothing: `X = (PROC 1.) 2 ;`
  stores `2`.
- `X = 1. + 1. 'WORD' ;` is an extra operand, not an unknown operator, because
  the word does not lead the instruction.
- `RIGI 'WORD'` is a type fault reported under `VALEUR`, since the published
  negative corpus pins that category. Its manifest still marks the case as
  generic.
- An unset name in `FINP` or `RESP` still comes back as a word.
