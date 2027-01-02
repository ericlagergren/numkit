# Cartesian complex enclosures

Build a [`Complex<Ball<T>>`](../crates/numkit/src/ball/complex.rs)
from independent real and imaginary balls. Enable `apd` for `Decimal`
with `numkit::Context`, `apb` for `binary::Float` with
`numkit::binary::Context`, or `real` for the enclosure functions.
The precision for arithmetic and the `numkit::real` box functions counts
significant digits in the selected radix, so 53 means 53 bits for binary.
Each component contains every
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

Import `numkit::real::ComplexBoxArgument`
[(source)](../crates/numkit/src/real/argument.rs) for directed
argument bounds in radians. `arg_at(p)` selects values in (−π, π],
so −1 + 0i and −1 − 0i both map to π. Use `arg_lower_at(p)` for
[−π, π). This conjugates the input, negates the resulting angles and
reverses the order of any two components.

A principal argument is undefined at zero. Any box containing the
origin, even at a corner, returns `RealError::Domain`. If rounding
alone admits the origin, the result is `RealError::Unresolved`.
Otherwise inspect the [returned intervals](../crates/numkit/src/real/argument.rs).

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
restoring the quadrant. The [inverse series](../crates/numkit/src/real/series/inverse.rs)
and [π bounds](../crates/numkit/src/real/series.rs) include truncation error.
The context sets the output precision. The extra 16 working digits
reduce excess width. Final outward rounding can extend beyond ±π.
Arithmetic and series limits propagate.

### Independent angle checks

The [argument tests](../crates/numkit/tests/real/argument.rs) check
[Acb bounds](../crates/numkit/tests/real/argument.txt) for 56 points and nine
boxes at 1, 16 and 60 digits. The samples cover all four quadrants,
both axes, corners, interior points and offsets of 10⁻³⁰ from an axis.
Additional tests exercise a lower angle near 10⁻²⁵⁰ and a slope too
large for the decimal exponent range. Regenerate with the
[fixture script](../tools/real/argument.py) and python-flint 0.9.0.

```sh
python3 -B tools/real/argument.py > crates/numkit/tests/real/argument.txt
cargo test --locked --features real,solve --test real argument::
```

## Natural logarithm

Import [`numkit::real::ComplexBoxLog`](../crates/numkit/src/real/complex_log.rs).
The calls `ln_at(p)` and `ln_lower_at(p)` use the branch conventions
of `arg_at(p)` and `arg_lower_at(p)`. Both reject any input containing
the origin and use the requested precision in the endpoint radix.

The result is `LogRange::Single` or `LogRange::Split`. Each rectangle
is a `Complex<Interval<T>>`. Keeping directed endpoints preserves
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
The argument to the [odd series](../crates/numkit/src/real/series.rs) is at
most 1/3. The series bounds the omitted tail by twice the first omitted
term's upper magnitude. Intersect its enclosure with [t/(2 + t), t/2],
using positivity of the remaining terms and ln(1 + t) ≤ t. All operations
round outward with 16 extra working digits before output rounding.
The component ranges can contain pairs that no input attains.

The [tests](../crates/numkit/tests/real/complex_log.rs) compare 61
[reference points](../crates/numkit/tests/real/complex_log.txt) and eight
rectangles at three output precisions. They include an exact unit norm,
a real part near 5 × 10⁻⁵⁰¹, contact from both sides and inputs scaled by
10 to the power ±9 × 10¹⁷. Regenerate the
[Acb fixtures](../tools/real/complex_log.py) with python-flint 0.9.0.

```sh
python3 -B tools/real/complex_log.py > crates/numkit/tests/real/complex_log.txt
cargo test --locked --features real,solve --test real complex_log::
```

## Complex powers

Import [`numkit::real::ComplexBoxPower`](../crates/numkit/src/real/complex_power.rs)
for `z.pow_at(&w, p)` and `z.pow_lower_at(&w, p)`. Each input is an
independent Cartesian box. Each returned rectangle uses the requested endpoint precision.

For nonzero z, compute exp(w ln z) with the corresponding
[logarithm convention](#natural-logarithm). Convert each logarithm
rectangle to balls with outward radii, multiply by w and apply the
[complex exponential](#entire-functions). The intermediate precision
uses 16 additional digits. The logarithm and
exponential retain their own arithmetic limits. A wide box or large
argument can give full circular ranges when reduction is inconclusive.

`PowerRange::Single` contains one rectangle. In `PowerRange::Split`,
`lower` and `upper` refer to the **input logarithm branches** near −π
and π respectively. Their images may overlap or exchange vertical
order. For example, a vertical segment from −4 − i to −4 raised to
the power 1/2 has a lower image approaching −2i and an upper image
containing 2i under the principal convention. Calling `hull()` fills
the gap between their bounds. Exact identities for exponents 0 or 1
and base 1 need only one rectangle.

### Powers at zero

The box convention extends 0ʷ continuously to zero for Re(w) > 0,
including complex exponents. This extension covers more exponents
than the scalar [`try_powc`](../crates/numkit/src/pairs/complex_power.rs).
If the base contains zero, any exponent with nonpositive real part
returns `RealError::Domain`, including 0⁰. The exact real center and
radius determine this test before rounding.

For a nontrivial box containing zero, let R be its largest modulus.
The logarithm of R comes from the farthest corner using the scaled
modulus calculation above. For w = a + ib with a > 0 and z ≠ 0,

```text
ln |zʷ| = a ln |z| − b arg z ≤ a ln R + π |b|.
```

Enclose the right side over the entire exponent box. When R < 1,
the smallest a maximizes the first term. Exponentiating the upper
bound gives a radius M that also covers the zero limit. The single
rectangle [−M, M]² loses angular information but avoids evaluating
the logarithm at zero. An exactly zero base returns zero directly.

The [tests](../crates/numkit/tests/real/complex_power.rs) check 53
[640-bit Acb samples](../crates/numkit/tests/real/complex_power.txt) at
1, 16 and 60 significant digits under both branch conventions.
Forty-five samples also check independent base and exponent boxes.
Regenerate with the [fixture script](../tools/real/complex_power.py)
and python-flint 0.9.0.

```sh
python3 -B tools/real/complex_power.py > crates/numkit/tests/real/complex_power.txt
cargo test --locked --features real,solve --test real complex_power::
```

## Geometry

- `contains`, `contains_zero`, `contains_box` and `overlaps` compare
  both components exactly, without rounding endpoints. Touching counts.
  A nonfinite component excludes a point from every finite box.
- `conj` reflects the imaginary center, including its zero sign.
  It preserves both radii. Both signs of zero denote the same point.
- A box may cross either axis, span the negative real axis, or include
  the origin. Only the divisor in a quotient must exclude the origin.
  Square roots have explicit conventions for the negative real axis.

## Inverse sines and cosines

Import [`numkit::real::ComplexBoxInverseSines`](../crates/numkit/src/real/complex_inverse_sines.rs)
for `asin_at(p)`, `acos_at(p)`, `asinh_at(p)` and `acosh_at(p)`. The
input and output are Cartesian boxes. Angles are in radians.
All four functions take finite values at the branch points.

For z = x + iy use the ellipse coordinates

    A = (|z + 1| + |z − 1|) / 2,     B = x / A.

The triangle inequality gives A ≥ 1 and A ≥ |x|. Clip the outward
bounds accordingly before taking roots or real angles. On the real
axis A = max(1, |x|) and B is x clamped to [−1, 1]. These identities
keep the imaginary parts of asin and acos exactly zero on [−1, 1].
For the general case observe that |z + 1| − |z − 1| = 2B by taking
the difference of the squared distances. It follows that

    x = A B,     y² = (A² − 1)(1 − B²).

Write V = acosh(A) = ln(A + sqrt(A − 1) sqrt(A + 1)) and choose
σ = 1 if y ≥ 0 and σ = −1 otherwise. Then

    asin(z)  = asin(B) + i σ V,
    acos(z)  = acos(B) − i σ V,
    acosh(z) = V + i σ acos(B),
    asinh(z) = −i asin(i z).

For example, applying sine to the first expression gives B cosh(V)
for the real part and σ sqrt(1 − B²) sinh(V) for the imaginary part.
These reduce to x and y. The cosine identity follows by complementing
the real angle and negating the imaginary part. Applying cosh to the
third expression gives exactly the same x and y. The stated ranges
of the real inverse functions fix the branches.

The formulas take the **upper limit** on both real cuts outside
[−1, 1] for asin and acos, and on the real axis to the left of 1 for
acosh. Rotation makes asinh take the **right limit** on the imaginary
cuts beyond ±i. Either sign of zero takes the indicated limit. Exact
comparisons on the original balls decide the side. Contact from below
includes both signs, even when the upper edge alone is on the cut.
Returning one box can fill gaps between the two limiting images.

Intermediate intervals use 24 digits beyond the requested precision. Squared distances,
their sums, the logarithm argument and every intermediate bound
must fit the arithmetic range. The existing inverse angle and
logarithm certification limits apply. Correlation loss and rounding
near ±1 can make the lower bound on A equal one even for y ≠ 0.
This can hide a small nonzero height. Retry with the original input
at higher precision or subdivide a wide box.

The [tests](../crates/numkit/tests/real/complex_inverse_sines.rs) apply each
inverse to [Acb sine and cosine enclosures](../crates/numkit/tests/real/complex_functions.txt)
of Gaussian integers. Restrict the sine arguments to real parts in
{−1, 0, 1} and rotate to test asinh. For cosine choose the sign of
the known argument w so that 0 ≤ Re(w) < π and Im(w) ≤ 0 when
Re(w) = 0. The same box tests acosh via cosh(±i w) = cos(w).
Other cases include one-sided contact, signed zeros, an uncertain
box covering both branch points and precision retries near ±1.

```sh
cargo test --locked --features real,solve --test real complex_inverse_sines::
```

## Square roots and the branch cut

Use [`sqrt_with`](../crates/numkit/src/ball/complex/sqrt.rs) for the
principal square root. Its real part is nonnegative. On the negative
real axis the imaginary part is positive. The lower-side convention
`sqrt_lower_with` conjugates both the input and the result, so it
takes the negative imaginary value there. Off the cut the conventions
agree. The origin maps to zero.

The two signs of an imaginary zero select the same geometric point.
For example, at −4 + 0i and −4 − 0i, `sqrt_with` encloses 2i and
`sqrt_lower_with` encloses −2i. The scalar
[`Complex::try_sqrt`](../crates/numkit/src/pairs.rs) uses the zero
sign to select a side. Choose the corresponding box method explicitly.

A box meeting the cut from **below** contains both points below the
axis and points on the axis. With the principal convention, its
image therefore includes the upper value and reaches arbitrarily
close to the lower value. A closed output box must cover both, even
when the cut is just the top edge. The lower convention reverses this
rule. Crossing the cut makes both conventions span the gap. The output
can include zero even when no input has a zero square root.

### Component bounds

For t = |y|, write the upper-side square root of x + it as u + iv.
With r = √(x² + t²), both u and v are nonnegative and

```text
u² = (r + x)/2,    v² = (r − x)/2,    2uv = t.
```

At fixed t, a change in x alters r by at most the magnitude of the
change. Thus u is nondecreasing and v is nonincreasing in x. Both
are nondecreasing in t. On one side of the axis each component is
bounded by two extreme combinations of x and t. Negate the imaginary
range for the lower half-plane. If y ranges from c < 0 through d ≥ 0,
the smallest u is on the axis and the largest uses max(−c, d).
For the signed imaginary range take [−v(a, −c), v(a, d)], where a
is the leftmost x. Determine contact with the cut from the original
imaginary center and radius before using rounded endpoints.

At each extreme, compute the larger component L from L² = (r + |x|)/2.
For t > 0, the smaller component is t/(2L). This avoids subtracting
near-equal quantities for inputs close to the real axis. At t = 0
take the pair √|x| and zero. Near exponent limits factor
√s out of L, with s = max(|x|, t), and calculate r/s by squaring
only the ratio of the smaller input magnitude to s. All steps round
outward at up to four extra digits. Final recentering retains known
component signs. Intermediate arithmetic limits propagate and an
unlimited context requires exact intermediate values.

The [tests](../crates/numkit/tests/complex_box_sqrt.rs) check 67
[Acb point enclosures](../crates/numkit/tests/complex_box_sqrt.txt)
and seven boxes at 1, 16 and 60 significant digits. Samples include
corners, edges and interior points. Other checks use exact integer
squares, a perturbation of 10⁻²⁵⁰ off the axis and decimal exponents
of ±9 × 10¹⁷. Regenerate with the
[Acb script](../tools/complex_box_sqrt.py) under python-flint 0.9.0.

```sh
python3 -B tools/complex_box_sqrt.py > crates/numkit/tests/complex_box_sqrt.txt
cargo test --locked --features apd --test complex_box_sqrt
```

## Inverse tangents

Import [`numkit::real::ComplexBoxInverseTangents`](../crates/numkit/src/real/complex_inverse_tangents.rs)
to call `atanh_at(p)` and `atan_at(p)`. Both operations return a single
`Complex<Ball<T>>` for the entire input. Angles are in radians.

For the inverse hyperbolic tangent use

    atanh(z) = (Log(1 + z) − Log_lower(1 − z)) / 2.

The first logarithm takes argument π on its cut and the second takes
−π. Indeed, when z approaches a real point from above, 1 + z
approaches from above and 1 − z from below. This gives imaginary
part π/2 on **both** real cuts x < −1 and x > 1. Either sign of
imaginary zero selects that value. For the inverse tangent use

    atan(z) = −i atanh(i z).

Rotation by i maps the right side of either imaginary cut to the
upper side of a real cut. The real part is therefore π/2 at points
iy with |y| > 1, for either sign of the real zero.

Exact containment of either logarithmic singularity ±1, or ±i for
`atan_at`, gives `RealError::Domain` even at an edge or corner.
If only the rounded box contains a singularity, the result is
`RealError::Unresolved`. A box meeting a cut from the opposite
side contains both the selected value and points approaching the
other limit. Taking both logarithm hulls and subtracting outward
covers every point. It can fill the gap between branches and lose
correlation between the two logarithms.

The computation uses 24 extra digits, then forms both result balls
outward at the requested precision.
Cancellation can reduce relative accuracy. Retry with the original
box at higher precision. Arithmetic and logarithm limits propagate.

The [tests](../crates/numkit/tests/real/complex_inverse_tangents.rs) reuse
[Acb logarithms](../crates/numkit/tests/real/complex_log.txt) through a
different identity. Choose integer complex w for which
z = (w − 1)/(w + 1) has terminating coordinates in hundredths.
Then atanh(z) = Log(w)/2 with the stated upper limit even when
w is negative. Replacing w by 1/conj(w) reflects the real part
of both z and its image. This supplies 59 exact inputs for both
functions, checked at one, 16 and 60 digits.

```sh
cargo test --locked --features real,solve --test real complex_inverse_tangents::
```

## Arithmetic and limits

Use `add_with` and `sub_with` for [direct real ball arithmetic](ball-arithmetic.md)
on each component. For `mul_with`, let the operands be a + bi and c + di.
In binary, form directed interval bounds for ac − bd and bc + ad and
recenter each component after the products. In decimal, the centers
of ac − bd and bc + ad each use one final rounding of two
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

The modulus and quotient calculations use the full exponent range
and up to four extra significant digits internally. Directed rounding
establishes containment. The guard digits reduce excess width. Even when
the answer would fit, a temporary square or product can exceed these
limits. A center or radius outside the destination limits, or exhausted
arithmetic storage, can also prevent an answer. An unlimited context
requires exact arithmetic, including terminating endpoint quotients and
exact endpoint roots. Intermediate flags accumulate without changing the
caller's rounding mode or traps.

## Hyperbolic sine and cosine

Import [`numkit::real::ComplexBoxHyperbolic`](../crates/numkit/src/real/complex_hyperbolic.rs)
to call `sinh_at(p)`, `cosh_at(p)` or the paired `sinh_cosh_at(p)` on
a `Complex<Ball<T>>`. For z = x + iy, use

    sinh(z) = −i sin(i z) = sinh(x) cos(y) + i cosh(x) sin(y),
    cosh(z) = cos(i z) = cosh(x) cos(y) + i sinh(x) sin(y).

Multiplication by ±i exchanges axes and negates one center, preserving
the corresponding radii. These exact rotations take the whole original
box to the argument of the [circular kernels](#entire-functions).
Their outward bounds therefore enclose both components, including any
interior extrema. The paired method evaluates the four real ranges
once and returns the hyperbolic sine first. Each individual call
computes only the required output.

Both functions are entire. Either sign of zero represents the same
point. A wide imaginary interval can use the full circular range
when reduction at the working precision is inconclusive.

The [tests](../crates/numkit/tests/real/complex_hyperbolic.rs) use independent
[Acb exponential boxes](../crates/numkit/tests/real/complex_functions.txt) at z
and −z. Their half difference and half sum enclose the two reference
values, with analytically zero components set to zero. The same
fixture supplies sine and cosine bounds at 30 rotated arguments.
Other checks include conjugation, parity, signed zeros, large real
arguments and a full turn of imaginary arguments.

```sh
cargo test --locked --features real,solve --test real complex_hyperbolic::
```

## Entire functions

Import [`numkit::real::ComplexBoxFunctions`](../crates/numkit/src/real/complex.rs)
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
certified endpoint rounding. The [real kernels](../crates/numkit/src/real/series.rs)
bound the circular and hyperbolic tails before undoing the argument
reduction. For inputs with width, [measured ranges](../crates/numkit/src/real/sets/trig.rs)
account for interior extrema, including the minimum of cosh at zero.
An outward interval product therefore contains the corresponding component
for every input. Recentring rounds the radius up from both endpoint distances.

Request a precision supported by the endpoint context for each output center and radius.
Precision is in decimal digits for `Decimal` and binary bits for `Float`.
The internal 24 guard places reduce widening during repeated doubling.
If the working precision exceeds the context's capacity, the operation
returns `RealError::Limit`.
Neither output width nor correct rounding of an exact point is promised.
The series halves a reduced argument to magnitude at most 1/2.
Inconclusive circular reduction can use [−1, 1] directly.
Invalid precision, exhausted reduction, failed certification and arithmetic
limits return `RealError`. Retry from the original measurement to refine
a successful result.

## Tangent and hyperbolic tangent

Import [`numkit::real::ComplexBoxTangents`](../crates/numkit/src/real/complex.rs)
to enclose `tan_at(p)` and `tanh_at(p)` on the same Cartesian boxes.
The output precision, guard digits and reduction limits above apply.
A pole anywhere in the closed box prevents a finite enclosure.

For z = x + iy define D = cos² x + sinh² y. This is |cos z|².
It vanishes exactly when y = 0 and x is an odd multiple of π/2.
Directed interval squares include the minimum zero when a factor
changes sign. Adding them avoids cancellation near a pole.

When the lower bound for D is positive, multiply sin z by the
conjugate of cos z and divide by D. Using cosh² y = D + sin² x gives

```text
Re tan z = sin x cos x / D
Im tan z = tanh y (1 + sin² x / D).
```

The measured tanh range keeps the imaginary bound small on long
vertical segments away from poles. On the real axis use the
[monotone tangent branches](../crates/numkit/src/real/sets/trig.rs) directly.
For `tanh_at`, exchange the input axes and the output axes. If
tan(y + ix) = u + iv, then tanh(x + iy) = v + iu. The poles therefore
lie on the imaginary axis at odd multiples of iπ/2.

If the denominator enclosure reaches zero, check the original balls.
For tangent, the y ball must contain zero and the real tangent range
of the x ball must certify a pole to return `RealError::Domain`.
A remaining ambiguity returns `RealError::Unresolved`. Retry from the
original box with more precision. Even successful bounds may be wide
near a pole because separate factors lose correlations.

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
cargo test --locked --features apd,apr --test complex_boxes
```

The [entire function tests](../crates/numkit/tests/real/complex_functions.rs)
check [Acb point bounds](../crates/numkit/tests/real/complex_functions.txt) in both
components at 1, 16 and 60 significant digits. The first 25 inputs also
supply corner, edge and interior witnesses for the square [−2, 2]².
Regenerate with the [Acb script](../tools/real/complex_functions.py)
using the same python-flint version.

```sh
python3 -B tools/real/complex_functions.py > crates/numkit/tests/real/complex_functions.txt
cargo test --locked --features real,solve --test real complex_functions::
```

The [tangent tests](../crates/numkit/tests/real/complex_tangents.rs) compare
both functions with [1024-bit Acb bounds](../crates/numkit/tests/real/complex_tangents.txt)
at 1, 16 and 96 significant digits. Twelve points sample the corners,
edges and interior of [1, 2] × [0.5, 2]. Six additional near-pole cases
use 96 digits only. Regenerate the bounds with the
[fixture script](../tools/real/complex_tangents.py) and python-flint 0.9.0.

```sh
python3 -B tools/real/complex_tangents.py > crates/numkit/tests/real/complex_tangents.txt
cargo test --locked --features real,solve --test real complex_tangents::
```

## High-precision checks

The [independent Acb witnesses](../tools/real/complex_precision.py) enclose
complex exp, ln, atan, asin and power at 4,097 decimal digits. The
[integration tests](../crates/numkit/tests/measured_complex_precision.rs)
also cover a 4,097-bit binary exponential, exact logarithm coefficients,
and a complete cover of the two roots of z² + 1. The timing test reports
the median of five runs on the local architecture.

```sh
python3 -B tools/real/complex_precision.py | cmp - crates/numkit/tests/measured_complex_precision.txt
cargo test --locked -p numkit --features real --test measured_complex_precision
cargo test --locked -p numkit --features real --release --test measured_complex_precision -- --ignored --nocapture
```
