# Cartesian complex enclosures

With `alloc`, build a [`Complex<Ball<Decimal>>`](../crates/numkit/src/ball/complex.rs)
from independent real and imaginary balls. Each component contains every
point from its center minus its radius to its center plus its radius.
The four corners belong to the box. For example, a box centered at 3 + 4i
with radii 1 and 2 contains 4 + 6i.

```rust
use numkit::{Ball, Complex, Context, Decimal};

let z = Complex::new(
    Ball::new(Decimal::from(3), Decimal::ONE)?,
    Ball::new(Decimal::from(4), Decimal::from(2))?,
);
assert!(z.contains(&Complex::new(Decimal::from(4), Decimal::from(6))));
let mut cx = Context::new(16)?;
assert!(z.abs_with(&mut cx)?.contains(&Decimal::from(5)));
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Principal argument

In `numkit-real`, import
[`ComplexBoxArgument`](../crates/real/src/argument.rs) for directed
argument bounds in radians. `arg_at(p)` selects values in (−π, π],
so −1 + 0i and −1 − 0i both map to π. Use `arg_lower_at(p)` for
[−π, π). This conjugates the input, negates the resulting angles and
reverses the order of any two components.

A principal argument is undefined at zero. Any box containing the
origin, even at a corner, returns `RealError::Domain`. If rounding
alone admits the origin, the result is `RealError::Unresolved`.
Otherwise inspect the [returned intervals](../crates/real/src/argument.rs).

- `ArgumentRange::Single` contains the angles of the whole box when
  there is no jump.
- `ArgumentRange::Split` has one negative and one positive component.
  For example, [−4, −1] × [−1, 0] reaches the principal cut from
  below. Its negative component encloses [−π, −3π/4] and the other
  encloses π. The first component includes the limit −π because
  bounds are closed. Calling `hull()` fills the gap through zero.

### Why the angle bounds hold

For x > 0, compute the range of atan(y/x). The quotient increases
with y. At the smallest y, choose the smallest x for a negative y
and the largest x otherwise. Reverse the denominator choice at the
largest y. For x < 0 the same reasoning gives a tilt t = atan(y/|x|).
Use π − t above the axis and −π − t below. For a box reaching the cut
from below the tilt spans zero. Use its nonpositive part for the
negative angles and its nonnegative part for the positive angles.
The exact imaginary center and radius decide which sides occur.

When x spans zero, reflect to positive y if necessary. The smallest
angle occurs at the rightmost x and the largest at the leftmost x.
Both occur at the lowest height, since increasing y moves each angle
toward π/2. Evaluate the small angle directly at the right edge.

Each slope calculation divides the smaller magnitude by the larger.
For the reciprocal case subtract the acute angle from π/2. This keeps
the arctangent argument in [0, 1] even when the slope itself would
overflow. Intersect the outward result with 0 ≤ atan(u) ≤ u before
restoring the quadrant. The [inverse series](../crates/real/src/series/inverse.rs)
and [π bounds](../crates/real/src/series.rs) include truncation error.
Use 1 through 4096 significant digits. The extra 16 working digits
reduce excess width. Final outward rounding can extend beyond ±π.
Arithmetic and series limits propagate.

### Independent angle checks

The [argument tests](../crates/real/tests/argument.rs) check
[Acb bounds](../crates/real/tests/argument.txt) for 56 points and nine
boxes at 1, 16 and 60 digits. The samples cover all four quadrants,
both axes, corners, interior points and offsets of 10⁻³⁰ from an axis.
Additional tests exercise a lower angle near 10⁻²⁵⁰ and a slope too
large for the decimal exponent range. Regenerate with the
[fixture script](../crates/real/tools/argument.py) and python-flint 0.9.0.

```sh
python3 -B crates/real/tools/argument.py > crates/real/tests/argument.txt
cargo test --locked -p numkit-real --test argument
```

## Natural logarithm

Import [`numkit_real::ComplexBoxLog`](../crates/real/src/complex_log.rs).
The calls `ln_at(p)` and `ln_lower_at(p)` use the branch conventions
of `arg_at(p)` and `arg_lower_at(p)`. Both reject any input containing
the origin and accept 1 through 4096 output digits.

The result is `LogRange::Single` or `LogRange::Split`. Each rectangle
is a `Complex<Interval<Decimal>>`. Keeping directed endpoints preserves
the angular gap even when a rounded midpoint and radius would widen
a component. Calling `hull()` fills the gap. To reuse a rectangle in
ball arithmetic, convert its components with
[`Ball::from_interval_with`](../crates/numkit/src/ball.rs).

For example, take the vertical segment from −1 − 2i to −1. The real
part of the logarithm varies between 0 and ln(5)/2. Under the principal
convention only the point −1 maps to imaginary part π. The rectangle
for this side has real interval [0, 0]. The other rectangle carries
the variation in modulus. This separation retains information that
would be lost by combining the full real range with each angle interval.

### Enclosing the real part

The squared modulus increases with both |x| and |y|. For a rectangle,
take the least magnitudes together and the greatest magnitudes together.
A coordinate crossing zero has least magnitude zero. In a split image
apply this reasoning separately to the two halves of the input, closing
both at the cut for containment.

For magnitudes a ≤ b the origin test ensures b > 0. If a = 0 the
result is ln(b). For 1/2 ≤ b < 1 evaluate ln(a² + b²)/2 with the
[certified logarithm](math/certified-log.md). This avoids cancellation
between two logarithms near the unit circle and preserves exact unit
norms when the sum of the squares is exact.

In the remaining cases write t = (a/b)² and use

```text
ln|z| = ln(b) + ln(1 + t)/2 = ln(b) + atanh(t/(2 + t)).
```

This avoids squaring the larger coordinate near the exponent limits.
It also retains a small correction when adding t to one would erase it.
The argument to the [odd series](../crates/real/src/series.rs) is at
most 1/3. The series bounds the omitted tail by twice the first omitted
term's upper magnitude. Intersect its enclosure with [t/(2 + t), t/2],
using positivity of the remaining terms and ln(1 + t) ≤ t. All operations
round outward with 16 extra working digits before output rounding.
Certified logarithms can exhaust their 100,000-place working budget.
The component ranges can contain pairs that no input attains.

The [tests](../crates/real/tests/complex_log.rs) compare 61
[reference points](../crates/real/tests/complex_log.txt) and eight
rectangles at three output precisions. They include an exact unit norm,
a real part near 5 × 10⁻⁵⁰¹, contact from both sides and inputs scaled by
10 to the power ±9 × 10¹⁷. Regenerate the
[Acb fixtures](../crates/real/tools/complex_log.py) with python-flint 0.9.0.

```sh
python3 -B crates/real/tools/complex_log.py > crates/real/tests/complex_log.txt
cargo test --locked -p numkit-real --test complex_log
```

## Geometry

- `contains`, `contains_zero`, `contains_box` and `overlaps` compare
  both components exactly, without rounding endpoints. Touching counts.
  A nonfinite component excludes a point from every finite box.
- `conj` reflects the imaginary center, including its zero sign.
  It preserves both radii. Both signs of zero denote the same point.
- A box may cross either axis, span the negative real axis, or include
  the origin. Only the divisor in a quotient must exclude the origin.
  This API covers arithmetic and modulus. Argument, logarithms, roots
  and other branch-dependent functions remain separate work.

## Arithmetic and limits

Use `add_with` and `sub_with` for [direct real ball arithmetic](ball-arithmetic.md)
on each component. For `mul_with`, let the operands be a + bi and c + di.
The centers of ac − bd and bc + ad each use one final rounding of two
products. If two factors have centers u, v and radii r, s, the perturbation
of their product has magnitude at most |u|s + |v|r + rs. Add the two
product bounds and the error of the rounded component center upward.

`norm_sqr_with` encloses a² + b² and `abs_with` encloses its square root.
A component containing zero has a minimum square of zero. Keep the squared
modulus as an interval until after any square root or division. Recenter
the result as a real ball. If midpoint rounding would introduce negative
values in a modulus or squared modulus, move the center to the radius.
This puts the lower endpoint at zero and only increases the upper bound.

`div_with` uses (ac + bd) + (bc − ad)i over c² + d². A divisor containing
the origin raises `DIVISION_BY_ZERO` and gives `DivisionByZero`, even if
zero is a corner. A positive lower bound lost to underflow gives `Range`.
The numerator and denominator are bounded separately. This can widen
the result near zero. Using the same uncertain box as both operands
still covers independent draws.

The modulus and quotient calculations use full decimal exponent limits
and up to four extra significant digits internally. Directed rounding
establishes containment. The guard digits reduce excess width. Even when
the answer would fit, a temporary square or product can exceed these
limits. A center or radius outside the destination limits, or exhausted
arithmetic storage, can also prevent an answer. An unlimited context
requires exact arithmetic, including terminating endpoint quotients and
exact endpoint roots. Intermediate flags accumulate without changing the
caller's rounding mode or traps.

## Entire functions

Import [`numkit_real::ComplexBoxFunctions`](../crates/real/src/complex.rs)
to evaluate the exponential, sine and cosine on the same box type. For
z = x + iy, the component formulas are

| Call | Real | Imaginary |
| --- | --- | --- |
| `z.exp_at(p)` | exp(x) cos(y) | exp(x) sin(y) |
| `z.sin_at(p)` | sin(x) cosh(y) | cos(x) sinh(y) |
| `z.cos_at(p)` | cos(x) cosh(y) | −sin(x) sinh(y) |

Use `z.sin_cos_at(p)` to share the four real ranges. Angles use radians.
These functions are defined at every point of a finite box. The Cartesian
output may contain impossible pairs, even the origin for an exponential
over a full turn.

Each real factor encloses its range independently. The exponential uses
certified endpoint rounding. The [real kernels](../crates/real/src/series.rs)
bound the circular and hyperbolic tails before undoing the argument
reduction. For inputs with width, [measured ranges](../crates/real/src/sets/trig.rs)
account for interior extrema, including the minimum of cosh at zero.
An outward interval product therefore contains the corresponding component
for every input. Recentring rounds the radius up from both endpoint distances.

Request 1 through 4096 significant digits per output center and radius.
The internal 24 guard digits reduce widening during repeated doubling.
Neither output width nor correct rounding of an exact point is promised.
A circular or hyperbolic argument can exhaust the 32 halvings needed to
reach magnitude at most 1/2. Wide circular inputs can use [−1, 1] directly.
Invalid precision, exhausted reduction, failed certification and arithmetic
limits return `RealError`. Retry from the original measurement to refine
a successful result.

## Verification

[Tests](../crates/numkit/tests/complex_boxes.rs) compare stored bounds
with Gaussian rational corners and interior points. They check each
modulus bound by squaring it and comparing with an exact rational.
The [Acb generator](../tools/complex_boxes.py) places both components
of selected quotients and each input modulus strictly between adjacent
decimals at 80 fractional places. Both endpoints must belong to the
computed ball at 3, 16, 34 and 52 digits. Regenerate the
[reference cases](../crates/numkit/tests/complex_boxes.txt) with
python-flint 0.9.0.

```sh
python3 -B tools/complex_boxes.py > crates/numkit/tests/complex_boxes.txt
cargo test --locked --features alloc --test complex_boxes
```

The [entire function tests](../crates/real/tests/complex_functions.rs)
check [Acb point bounds](../crates/real/tests/complex_functions.txt) in both
components at 1, 16 and 60 significant digits. The first 25 inputs also
supply corner, edge and interior witnesses for the square [−2, 2]².
Regenerate with the [Acb script](../crates/real/tools/complex_functions.py)
using the same python-flint version.

```sh
python3 -B crates/real/tools/complex_functions.py > crates/real/tests/complex_functions.txt
cargo test --locked -p numkit-real --test complex_functions
```
