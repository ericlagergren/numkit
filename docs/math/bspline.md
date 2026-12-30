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

Construction checks the shape, order and multiplicities in linear time.
Each query takes O(log n) knot comparisons, at most p(p+1)/2 rational
blends and one row of p+1 rationals.

The historical `MAX_DEGREE` (511) and `MAX_COMPONENT_BITS` (65,536)
constants are retained for source compatibility and are no longer
enforced. Arbitrary degrees and rational component widths are accepted
within available memory. Shape overflow, extrapolation and failure to
reserve the local row give `ConversionError::Range`. Malformed splines
give `ConversionError::Invalid`.

The [tests](../../crates/numkit/tests/bspline.rs) sum the full rational
Cox–de Boor basis and differentiate using the basis one degree lower.
They cover nonuniform knots, all allowed interior multiplicities for
degrees 0 through 6, an unclamped final span, a cubic identity,
rounding, degrees past 511 and rationals past 65,536 bits.

```sh
cargo test --locked -p numkit --features alloc --test bspline
```

## Tensor products in two or more dimensions

[`TensorBSpline`](../../crates/numkit/src/reduction/bspline/tensor.rs)
takes one degree and one knot vector per axis. For axis i the number
of controls nᵢ is the knot count minus (pᵢ+1), where pᵢ is the degree.
Supply exactly ∏ nᵢ coefficients in row-major order, with the final
axis varying fastest. `shape()` and `domain()` report the control counts
and closed intervals in axis order. One dimension gives the univariate
curve with its derivative as the sole gradient entry.

For example, use degrees [2, 1] on the unit square with knots
[0, 0, 0, 1, 1, 1] and [0, 0, 1, 1]. Controls [0, 0, 0, 0, 1, 3]
give x²(1 + 2y). At (1/2, 1/2) the value is 1/2 and the gradient
is (2, 1/2).

After a binary search on each axis, evaluate the active rows along
the last axis first. For each fixed prefix of control indices the row
reduces to a single coefficient for the preceding axis. Repeating
this operation gives the value. Each partial derivative replaces the
row evaluations on its axis by their derivatives. This works because
the tensor basis is a product of independent univariate factors and
each row evaluation is linear in the coefficients. At simultaneous
jumps the selected piece uses the one-sided convention on **each**
axis. A degree-zero axis contributes a zero partial derivative.
`at_decimal` rounds the completed exact value only once.

### Work and storage limits

The constructor accepts one or more axes and checks every axis and the
full shape product before returning the table. For a value or one partial
derivative, let Aᵢ be the product of the widths pⱼ+1 of all axes
preceding axis i. There are Aᵢ active rows along i, so the total blend
count per pass is at most `Σᵢ Aᵢ pᵢ(pᵢ + 1)/2`. A complete gradient and
value take at most d+1 passes in d dimensions. The same local rows are
reused across passes, storing Σᵢ (pᵢ+1) rationals plus the output and
O(d) metadata and an explicit heap frame stack.

The historical `MAX_DIMENSIONS` (16) and `MAX_BLENDS` (130,816)
constants are retained for source compatibility and are no longer
enforced. A shape or point with missing or extra dimensions, malformed
axis or wrong control count gives `ConversionError::Invalid`.
Extrapolation, shape overflow and failure to reserve evaluation rows or
metadata give `ConversionError::Range`.

The [tensor tests](../../crates/numkit/tests/bspline/tensor.rs)
compare full three-axis basis sums and their first partial derivatives
at 315 points with mixed degrees. A second comparison checks four-axis
linear splines against the [multilinear table](../../crates/numkit/src/reduction/grid.rs)
at 420 points, including knots and upper endpoints, plus 20-axis tables,
high blend counts and rationals past 65,536 bits. The same
`--test bspline` command above runs both suites.
