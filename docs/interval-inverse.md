# Inverse trigonometric and hyperbolic intervals

The [word methods](../crates/numkit/src/interval/inverse.rs) use
finite BID or DPD endpoints of any supported width. Angles are in radians.
Each operation requires the entire input to lie in the function's
domain and returns `ConversionError::Invalid` for a domain violation.

| Method | Domain | Where to evaluate the lower and upper bounds |
| --- | --- | --- |
| `try_asin` | [−1, 1] | Left, then right |
| `try_acos` | [−1, 1] | Right, then left |
| `try_atan` | All finite inputs | Left, then right |
| `try_sinh`, `try_tanh`, `try_asinh` | All finite inputs | Left, then right |
| `try_cosh` | All finite inputs | Least magnitude, then greatest magnitude |
| `try_acosh` | [1, +∞) | Left, then right |
| `try_atanh` | (−1, 1) | Left, then right |

The listed functions increase throughout their domains except for
inverse cosine, which decreases, and hyperbolic cosine, which is even
and increases on the nonnegative half-line. Taking the absolute value
of the input interval therefore captures the minimum of hyperbolic
cosine at zero, including when both endpoints are far from zero.

## Decimal arctangent

With `alloc`, [`atan_with`](../crates/numkit/src/interval/atan.rs)
encloses the principal angle in radians for a finite decimal interval,
a decorated decimal interval or a decimal ball. Arctangent is increasing
and odd. Reflect the rounding direction when negating a negative input.
Both signs of zero are exact. A point ball at zero retains its center’s
sign. Other balls use the outward input interval and include midpoint
rounding in their radius.

For a nonnegative finite argument t at most one, use the alternating
series directly through one half. Above one half use

```text
atan(t) = 2 atan(t / (1 + sqrt(1 + t²))).
```

The denominator is at least two. Check the rounded series argument
against [0, 1/2] before evaluating. For t > 1 use π/2 − atan(1/t).
The reciprocal comes before any squaring. If its upper bound is tiny,
subtract the full correction interval from zero to that upper bound,
using 0 ≤ atan(u) ≤ u. This remains valid even for a subnormal
reciprocal. Unbounded input ends use the corresponding outward bounds
of −π/2 and π/2. The result retains its input decoration.

Compute π/2 once per interval as 8 atan(1/5) − 2 atan(1/239).
Indeed, tan(4 atan(1/5)) is 120/119, and subtracting atan(1/239)
gives an angle with tangent one. That angle lies strictly between zero
and 4/5 radians, so it is π/4.

For a series argument z, generate positive powers by multiplying by z²
and divide by the odd index only when forming each term. The exact
magnitudes z^(2n+1)/(2n+1) decrease by a factor of at least four for
nonzero z. The omitted tail lies between zero and the first omitted
term, with its sign. Add or subtract [0, upper magnitude] at the stop,
including if upward rounding of a term stalls at a subnormal. All
arithmetic uses outward bounds. The result can be wider than the
tightest representable interval.

Nonzero inputs and infinite limits require a non-exact context with room
for w = p + 16 working guard digits within `Context::MAX_PRECISION` and
available storage. Other requests give `Range` with
`INSUFFICIENT_STORAGE`. At working precision w = p + 16, each series
uses at most 2w + 2 iterations after the linear term. Each endpoint can
need one series, with two additional series shared for π/2. For
adjusted(t) < −p − 1, use a directed fused multiply-add to bound atan(t)
between t − t² and t. Integrating u²/(1 + u²) from zero to t gives
0 ≤ t − atan(t) ≤ t³/3 in this region. Working and final flags
accumulate in the caller.

The [tests](../crates/numkit/tests/interval_decimal_atan.rs) use the
directed MPFR data and check both reduction thresholds, rays, tiny
arguments and recentering. To verify a positive candidate y ≤ 2
independently, the sign of sin(y) − t cos(y) is the sign of y − atan(t)
because their difference lies in (−π, π).

## Decimal inverse sine and cosine

With `alloc`, [`asin_with` and `acos_with`](../crates/numkit/src/interval/atan/asin_acos.rs)
enclose principal angles in radians. Finite intervals require both
endpoints in [−1, 1]. Extended intervals intersect the original input
with [−1, 1] before rounding and weaken a clipped image to `Trv`.
An empty intersection gives the empty interval. NaI propagates.
Balls use their outward input interval and include the rounding of the
output center in the radius. Inverse cosine decreases, so evaluate the
right endpoint for the lower bound and the left for the upper.

For t = |x| in (0, 1), the two half-angle identities give

```text
asin(t) = 2 atan(t / (1 + sqrt((1 − t)(1 + t))))
acos(t) = 2 atan(sqrt((1 − t)/(1 + t)))
```

Form both factors directly from the original t. Rounding t before
subtraction could change a small positive difference to zero. Both
arctangent arguments lie in [0, 1], including after outward rounding.
For inverse sine the denominator is at least one. For inverse cosine
the numerator is at most one and the denominator is at least one.
For negative inputs reflect the sine angle about zero and subtract the
cosine angle from π. This subtraction leaves a result at least π/2.

At the boundaries, asin(±0) and acos(1) are exact signed and positive
zeros respectively. Other angles there use the shared π/2 enclosure.
For adjusted(t) < −p − 1, bound asin(t) between t and t + t² using
a directed fused multiply-add. Indeed, for 0 ≤ u ≤ t ≤ 1/2,

```text
1 ≤ 1/sqrt(1 − u²) ≤ 1/(1 − u²) ≤ 1 + 2u².
```

Integration bounds the excess by 2t³/3 ≤ t². The precision, iteration
and flag rules for decimal arctangent also apply to nonzero angles here.
The [tests](../crates/numkit/tests/interval_decimal_asin_acos.rs) check
MPFR images, clipped and exact boundaries, a point 10⁻⁵⁰⁰ below one,
and a ball whose outward upper endpoint rounds to one.

## Polar angles

`y.try_atan2(x)` encloses the principal angles of all pairs in the
rectangle. A rectangle containing the origin fails the domain check.
On a continuous branch, the angle increases or decreases along each
horizontal or vertical line. The signs of the partial derivatives are
those of `−y` and `x`, respectively. Evaluating the four corners in each
rounding direction gives the bounds, including when an edge is an axis.

On the negative x-axis, positive zero in `y` selects +π and negative
zero selects −π. A rectangle crossing this cut needs both limiting
angles even when none of its corners lie on the cut. The method returns
the outward hull of [−π, π] if `x` is strictly negative and the signs
of the `y` endpoints differ. This includes a rectangle with `y = [−0, 1]`.
For `y = [+0, 1]`, all angles instead lie in the upper half-plane.
On the positive x-axis the interval [−0, +0] keeps both signs.

### Decimal rectangles and balls

With `alloc`, [`y.atan2_with(&x, cx)`](../crates/numkit/src/interval/atan/polar.rs)
uses the same origin and signed branch rules for finite decimal intervals.
Balls first enclose each coordinate in its outward interval. When the
ordinate ball touches zero, that endpoint takes the sign of its center.
This includes a point ball at zero and prevents directed subtraction
at tangency from adding the opposite side of the cut. The outward rectangle
must exclude the origin. The ball radius includes recentering error.

For a corner off the axes let a = |x| and b = |y|. Compute

```text
α = atan(min(a, b) / max(a, b)).
```

The ratio stays in [0, 1] even after directed rounding, so the evaluation
never needs a quotient larger than one. Reflect the following angle in
the x-axis if the ordinate is negative.

| Condition | Positive x | Negative x |
| --- | --- | --- |
| b ≤ a | α | π − α |
| b > a | π/2 − α | π/2 + α |

For a tiny ratio enclosure [l, h], use [l − l², h] with a directed
fused multiply-add on the lower side. This follows from the small
arctangent bound and monotonicity and still works when l rounds to zero.
A nonzero angle uses the same precision rules as decimal arctangent. The
four corners share the π/2 series. Each corner needs at most one
additional arctangent series.

The [polar tests](../crates/numkit/tests/interval_decimal_polar.rs)
include the directed MPFR rectangles, both signs of zero, and coordinate
pairs whose larger-to-smaller ratio exceeds the exponent range.

### Decorated decimal polar angles

For [`ExtendedInterval<Decimal>::atan2_with`](../crates/numkit/src/interval/atan/polar/extended.rs),
NaI propagates before the empty check. An empty input or a rectangle
containing only the origin has empty image. Omit the origin from any
other rectangle. Apply the first applicable rule in the table, then
cap the result by both input decorations.

| Rectangle | Strongest decoration |
| --- | --- |
| Includes the origin | `Trv` |
| Some x < 0 and y reaches both signed sides of zero | `Def` |
| Some x < 0 and y touches zero from one side | `Dac` |
| Other nonempty inputs | `Com` |

A jump gives the full outward hull of [−π, π] even if the origin also
occurs. Otherwise take the hull of the finite non-origin corner images
and the axis limits of the unbounded sides. With x fixed, y tending to
±∞ gives ±π/2. With y fixed, x tending to −∞ gives π with the sign of y,
and x tending to +∞ gives zero with the sign of y. These limits also
cover rays sharing only the origin as a finite corner. If two coordinates
grow together, their possible directions stay between the two axis
limits in that quadrant. The same argument covers approaches to the
origin inside each quadrant.

The [regressions](../crates/numkit/tests/extended_decimal_polar.rs) cover
these edges and the cut. For comparison with the
[ITF1788 polar vectors][itf-polar],
use +0 at each zero ordinate endpoint to match their unsigned zero
convention. The decimal API keeps the finite interval convention.
At negative x, an ordinate interval [−1, −0] stays on the lower side,
while [−1, +0] includes both limiting angles.

[itf-polar]: https://github.com/JuliaIntervals/ITF1788.jl/blob/ecb6f58fdf0a3106931691f67463f6f75ebdad6a/src/itl/libieeep1788_elem.itl

## Rounding and verification

Each bound uses the [directed word kernels](../crates/numkit/src/interchange/transcendental.rs).
The lower endpoint rounds toward negative infinity and the upper toward
positive infinity. Directed underflow remains valid. Overflow, including
finite saturation, and an unresolved rounding return
`ConversionError::Range`. The word methods use fixed storage.

The [reference generator](../tools/interval_inverse.py) samples dyadic
points with 1024-bit MPFR. The grid includes endpoints, interior points,
zero extrema and both sides of a crossed cut. Both MPFR directions must
agree after rounding to the destination in the required direction.
The [tests](../crates/numkit/tests/interval_inverse.rs) check both bounds
in all ten word formats. Separate cases exercise domain limits, points
adjacent to poles, signed zeros, subnormal inputs and overflow.

```sh
python3 -B tools/interval_inverse.py | diff - crates/numkit/tests/interval_inverse.txt
cargo test --locked --test interval_inverse
cargo run --locked --manifest-path tools/noalloc/Cargo.toml --features count
```

## Decimal intervals and balls

With `alloc`, [`asinh_with`, `acosh_with` and `atanh_with`](../crates/numkit/src/interval/inverse/decimal.rs)
take a mutable `Context`. The domains are all real numbers, [1, +∞)
and (−1, 1), respectively. An invalid finite interval returns `Invalid` before
changing the context. A ball first rounds its endpoints outward, so the
resulting interval can touch a pole even for a point strictly inside
the domain. Round the output midpoint to nearest even and cover both
distances with an upward-rounded radius.

Each function is increasing. Round the lower bound down and the upper
bound up. For negative arguments of the odd functions evaluate the
magnitude with the direction reversed before negating. This preserves
the signs of zero. For a nonnegative argument a use the following
formulas with [certified logarithms](math/certified-log.md) and directed
square roots.

- For a < 1 use asinh(a) = ln(a + √(1 + a²)). For a ≥ 1 use
  ln(a) + ln(1 + √(1 + (1/a)²)). Evaluate both terms at the same
  supplied a. The correction decreases with a, so first compute the
  reciprocal in the required direction. Form 1 + r² with one fused
  operation to avoid a separate rounding of the square.
- For acosh(a) use 2 asinh(√((a − 1)/2)). Subtract one directly from
  the original input. All subsequent operations are increasing.
- For atanh(a) use ln((1 + a)/(1 − a))/2. Round the denominator in
  the opposite direction. The two sums use the original argument
  even arbitrarily close to one.

At precision p the odd functions use p + 24 + max(0, −adjusted(a))
working digits to preserve the displacement from one inside a logarithm.
For adjusted(a) < −p − 1, bound asinh(a) between a − a² and a and
atanh(a) between a and a + a². In this region a < 1/2. The derivatives
of a − asinh(a) and atanh(a) − a lie between zero and 2a², so either
difference is at most 2a³/3. A directed fused multiply-add keeps the
correction on the correct side of a.

The acosh transformation uses 12 extra digits before calling the
asinh formula at that precision. Work uses the full exponent range.
A nontrivial exact-context request or a request beyond working capacity
gives `Range` with `INSUFFICIENT_STORAGE`. The odd functions at zero and
acosh(1) are exact. Working or final overflow gives `Range` with
`OVERFLOW`. Working and final conditions accumulate.
These enclosures can be wider than the tightest representable interval.

[Decimal tests](../crates/numkit/tests/interval_decimal_inverse.rs)
reuse the directed MPFR data and exercise 1 ± 10⁻⁵⁰⁰, extreme exponents,
domain boundaries, signed zeros and ball recentering. The three values
asinh(3/4), acosh(5/4) and atanh(3/5) all equal ln(2).

## Decorated decimal intervals

For `ExtendedInterval<Decimal>`, intersect the input with the real domain
before evaluating any finite bound. The closure of an increasing image
uses the following endpoint rules.

| Operation | Lower end | Upper end |
| --- | --- | --- |
| `asinh_with` | A missing lower bound stays unbounded. | A missing upper bound stays unbounded. |
| `acosh_with` | At or below one the result starts at zero. | Below one the result is empty. A missing bound stays unbounded. |
| `atanh_with` | Approaching −1 gives an unbounded lower end. | Approaching 1 gives an unbounded upper end. |

Contact at one alone gives the singleton zero for acosh. For atanh,
contact at either pole alone gives the empty set. An input reaching
both poles gives the entire real line. Invalid points in a nonempty
measurement reduce the decoration to `Trv`. Otherwise keep the input
decoration, including weaker guarantees. Empty inputs and NaI propagate.

The [decorated tests](../crates/numkit/tests/extended_decimal_inverse.rs)
check directed MPFR images on finite intervals and both rays, signs of
zero, clamped limits, discarded extreme endpoints, 500-place distances
to the poles and overflow of a required finite endpoint.
