# Where a number comes from

`VIBR` has to tell a mode at 0 Hz from one that round-off hides, and `DYNE` a
mass or a step matrix from what round-off leaves of it. A double cannot say
which: `1.0000000000000002 ** 0.5` and `1. ** 0.5` are both `1.`, but differ by
1e-16. So every `FLOTTANT` and every matrix keeps where it comes from.

| Number | What is known | In a difference |
| --- | --- | --- |
| Written with 38 digits at most, and `+ - *`, whole powers up to 64, quotients with a last digit and exact square roots of such numbers | The exact decimal | Exact: `1.E16` less `9999999999999998.` is 2 |
| Any other operation or function of numbers, longer literals, decimal exponents beyond 1000 | A double, a bound on its error, the operation and its operands | Zero only against the same operation on the same operands. Otherwise uncertain |
| Results of any other operator, and numbers taken from a list, a field or a point | A double, taken as right to its last digits | Zero only against itself, by name or copy |

`VIBR` refuses with `VALEUR` when a mass, or a mode the request depends on, is
under that error. It then says which value and which error. Rewriting the terms
as decimals of at most 38 digits lifts the doubt.

A square root is exact when it is itself a decimal, by `** 0.5` as by `SQRT`:
`SQRT 100000020000001.` is `10000001.`, `0.01 ** 0.5` is `0.1`, and
`((4. ** 0.5) ** 0.) - 1.` is 0. It is judged on the written digits, not on their
doubles. Any other root, such as `SQRT 2.`, is a computed number, the same one for
`2. ** 0.5`.

`DYNE` reads the same numbers, bounds and origins (see `newmark-dyne.md`).

The same operation means the same operands and as many of them: `ATG 1.` (45) is
not `ATG 1. 0.` (90).

A power takes its sign and its exponent from the numbers, not from their doubles.
`X = 9999999999999999. - 1.E16` is -1 with a double of 0, so `X ** 65` is -1 for
`VIBR`, and `2. ** (0. - X)` is 2. `MESS` still prints the double.

A computed number whose error is zero, such as `SIN 180.`, is the number 0: its
positive powers are 0 Hz. A power that underflows, such as `2. ** (-1075)`, is
not: `VIBR` refuses it.

`ATG` takes the side of a zero from its sign, as doubles do: `ATG 0. (-1.)` is 180
and `ATG (-0.) (-1.)` is -180, for `MESS` and for `VIBR`.

These have no bound on their error, and `VIBR` refuses the matrices they enter:

- a negative number, or one of unknown sign, to a power that is itself computed,
  such as `-2. ** (27. ** (1. / 3.))`: nothing says whether the exponent is odd, even or
  whole;
- a negative number to a power that is not whole, when only its double is;
- `TAN` or `LOG` of a number that may be at a pole, a quotient by one that may be
  zero, and `ATG Y X` where the sign of `Y` is unknown and `X` may be negative;
- `ATG Y X` where a zero of `Y` or `X` has a double that is not, such as
  `0.3 - 0.1 - 0.2`, which puts the angle elsewhere: 180 or -180.

## Limits

- **No oracle.** None of this was compared with Cast3M (see `oracle-status.md`).
  The checks are analytical.
- A refusal does not mean that the exact answer is out of reach.
  `(1. + 1.E40) - 1.E40` or a literal of 39 digits could be computed with more
  digits; this engine does not.
- Equal numbers written in two ways, such as `(R + 1.) * 2.` and `2. * R + 2.`
  for a computed `R`, are refused when they cancel, not called zero.
- **Lists, fields and points lose all of this.** They only hold doubles. A
  difference that round-off made zero is read back from them as an exact zero, and
  `VIBR` then gives 0 Hz without refusing. It happens with
  `X = (1.0000000000000002 ** 0.5) - (1. ** 0.5)`, about 1e-16, after
  `EXTR (PROG X) 1`, `EXTR (MANU 'CHPO' P 1 'UX' X) 'UX' P` or `COOR 1 (X 0.)`.
  Operators that reduce lists and fields, such as `MAXI` and `RESU`, do the same.
- `ENTI` and comparisons use the double: `ENTI (9999999999999999. - 1.E16)` is 0.
- An error on a parameter the matrix is not proportional to, such as `NU`, counts
  with its relative size and is not amplified as the formula would.
- `REST` keeps which numbers of one file come from the same computation. It does
  not match them with those of the session or of another file. Files written
  before this rule are still read; their computed numbers match nothing.
- The large plate of 150 by 60 elements is not covered by these checks.

## Changes to the Rust API

- `Value::Real`, `ast::Expr::Real` and the lexer's `Tok::Real` hold a `Real`, not
  an `f64`. Build one with `Value::real(f64)`, `Real::literal(text)` or `From`,
  and read it with `Real::value()`. `Real::estimate()` gives the best double and
  its error, and `Real::base()` a `Base` with a value, an error and a `Source`.
- `ElementBlock` has no `data` field. It is `scale` (a `Real`) times `unit`, with
  the relative `error` and the `source` of `unit`. Read the matrices with
  `ElementBlock::data()`, and build a computed one with `ElementBlock::computed`.
  Two blocks computed apart are never equal, since their sources differ.
- `Real::map` and `Real::map2` also take the bounds of the function over an
  interval, NaN where it has none.
- `Decimal::sum` gives the sum and a bound on its rounding.
- `FieldZone` has a `given` field, the numbers its uniform components were given
  as.
- Matrices are saved under a new `ES` tag. Older builds cannot read these files.
