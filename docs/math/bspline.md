# Exact B-splines

With `alloc`, [`BSpline`](../../crates/numkit/src/reduction/bspline.rs)
borrows rational knots and control coefficients. Use it when a curve
is already given in a B-spline basis. To fit a curve through supplied
samples, see [PCHIP](../../crates/numkit/src/reduction/pchip.rs).

For example, on the two spans below the polynomials are x and 7 − 2x.
The repeated interior knot permits a jump from 1 to 5.

```rust
use numkit::{BSpline, Rational as Q};

let knots = [0, 0, 1, 1, 2, 2].map(Q::from_integer);
let controls = [0, 1, 5, 3].map(Q::from_integer);
let line = BSpline::new(1, &knots, &controls)?;
assert_eq!(line.at(&Q::new(1, 2)?)?, Q::new(1, 2)?);
assert_eq!(
    line.at_with_derivative(&Q::ONE)?,
    (Q::from_integer(5), Q::from_integer(-2))
);
# Ok::<(), numkit::ConversionError>(())
```

## Knots and domain

For degree p and n coefficients, require n ≥ p+1 and exactly n+p+1
nondecreasing knots. Each knot can occur at most p+1 times. Knots
need no particular spacing and the two ends need no clamping.
The active domain is the closed interval from t[p] to t[n], with
t[p] strictly smaller. A query outside this interval returns
`ConversionError::Range`, even on an exterior knot span.

Select the nonempty span to the right at each interior knot. Select
the last nonempty span to the left at t[n], skipping all zero-width
spans. The value and derivative always use the same polynomial piece.
This is a one-sided convention even when the curve is discontinuous.
Degree zero gives a piecewise constant function with slope zero on
each chosen piece. An interior multiplicity m ≤ p leaves at least
p − m continuous derivatives, counting continuity as order zero.

## Local evaluation and derivative

For the selected span s, start with coefficients indexed s−p through s.
At row r from 1 through p, blend adjacent entries a and b in the
previous row. For position i from 0 through p−r, set

```text
l = t[s−p+r+i]
u = t[s+1+i]
v = a + (x−l)(b−a)/(u−l).
```

The interval from l to u contains the positive-width selected span,
so every denominator is positive. The weights are nonnegative and
sum to one. The exact value is consequently within the range of the
local coefficients.

On this span the derivative of v is r(b−a)/(u−l). For the first row
this follows from constant controls. For a later row the two child
blends share a control c from the preceding row. Write them as
a = c + (x−u)β and b = c + (x−l)γ, where β and γ are the corresponding
control differences divided by the child knot widths. By induction
the child derivatives are (r−1)β and (r−1)γ. Their weighted average
contributes (r−1)(b−a)/(u−l) to the derivative of v. Differentiating
the two weights contributes the remaining (b−a)/(u−l). Thus the last
two entries before the final blend suffice for the derivative.

`at_decimal` evaluates the rational value and projects it once into
the supplied context, including the final division flags. An exact
context rejects a nonterminating result with `ConversionError::Inexact`.

## Limits and checks

Construction checks the shape, order, multiplicities and components
in linear time. Each query takes O(log n) knot comparisons, at most
p(p+1)/2 rational blends and one row of p+1 rationals. Degree is
limited to 511, for at most 512 active coefficients and 130,816 blends.
The degree limit applies locally and does not cap the number of spans.

Each knot, coefficient and query, and every reduced arithmetic result
computed during a blend, has a 65,536-bit limit on each numerator
and denominator. This includes knot and control differences, weight
ratios, products, sums and the derivative. A single operation can use
larger temporary integers. A valid value can still have an oversized
derivative. These limits and failure to reserve the row give
`ConversionError::Range`. Malformed splines give `ConversionError::Invalid`.

The [tests](../../crates/numkit/tests/bspline.rs) sum the full rational
Cox–de Boor basis and differentiate using the basis one degree lower.
They cover nonuniform knots, all allowed interior multiplicities for
degrees 0 through 6, an unclamped final span, a cubic identity, rounding
and resource limits.

```sh
cargo test --locked -p numkit --features alloc --test bspline
```
