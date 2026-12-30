# Sine, cosine and tangent of radian intervals

[`Interval::try_sin`, `try_cos` and `try_tan`](../crates/numkit/src/interval/trig.rs)
accept finite closed intervals of IEEE decimal words in either encoding.
A successful result encloses the whole image, with each endpoint rounded
outward. Tangent returns `ConversionError::Invalid` when a pole is found.
Unresolved scalar rounding or overflow of an image endpoint returns
`ConversionError::Range`.

## Finding the quadrant boundaries

No nonzero multiple of π/2 is a finite decimal. Number the quadrants
0 through 3 in increasing angular order from the positive horizontal
axis. For each endpoint x, determine floor(2x/π) modulo four from the
signs of its sine and cosine. Both signed zeros belong to quadrant zero.

Use [`sin_cos_round`](../crates/numkit/src/interchange/transcendental.rs)
with `Floor` once per distinct endpoint. The floor of a strictly negative
component remains strictly negative even at underflow. A nonnegative
component has nonnegative floor, so these signs identify the quadrant
exactly. When the floor is inexact its successor is the ceiling, including
across decades and at subnormals. Otherwise both bounds equal the floor.

Count axis crossings on the interval open at the left and closed at the
right. The endpoint evaluations already include a possible left zero.
The quadrant difference gives the crossing count modulo four. To recover
the count, subtract the endpoints with rounding toward positive infinity.

- If the rounded width is at least seven, the true width exceeds 2π.
  The decimal predecessor of seven is at least 6.999999 in every format,
  so a width no greater than 2π would round up below seven. Width
  overflow also implies a complete turn. This test precedes either angle
  reduction, so even extremely large endpoints can give a definite answer.
- Otherwise the true width is below seven. Six crossings would span at
  least 5π/2, so only counts zero through five are possible. Residues
  two and three give exact counts.
- Residues zero and one each have two possibilities. At most one
  crossing requires width below π. At least four crossings require
  width above 3π/2. A rounded width of four or more separates these
  cases since the predecessor of four is at least 3.999999.

Four or more crossings reach every axis. For fewer crossings, walk the
quadrants in increasing order from the left endpoint. Entering quadrant
one or three reaches a sine extremum (+1 or −1) and a tangent pole.
Entering quadrant zero or two reaches a cosine extremum (+1 or −1).
Between these axes each component is monotone. Thus the outer endpoint
values together with the attained extrema suffice for sine and cosine.
On an interval free of poles tangent is increasing, so evaluate it directly
at the endpoints with `Floor` and `Ceiling`.

## Decimal intervals and balls

With `alloc`, [`sin_cos_with`](../crates/numkit/src/interval/trig/decimal.rs)
returns the sine enclosure followed by the cosine enclosure. The separate
`sin_with` and `cos_with` methods select one component of the same pair.
A ball first forms its outward input interval. Each output radius covers
both endpoint distances from the rounded center. Point inputs at signed
zero preserve that sign for sine and give exactly one for cosine.

### Short arcs

A separate upward width calculation allows an overflowing width or a
width above 6.28 radians to select both full ranges [−1, 1]. This is a
conservative shortcut even a little below a full turn. It never requires
reduction of those large endpoints. For a shorter interval of width above
3.14, split once near the left endpoint plus 3.14. Check that the split
is strictly interior and that both upward subarc widths are at most
3.141, hence less than π. A failed check uses the full ranges.

On each short arc enclose both endpoint values and their derivatives.
An interior maximum needs positive slope on the left and negative slope
on the right, since consecutive stationary points are π apart. At least
one endpoint value must also be positive, since at least one endpoint
lies within π/2 of the maximum. If the endpoint enclosures permit these
signs, include +1. Reverse all signs for a minimum. Sine's derivative is
cosine and cosine's is negative sine. Take the hull across both arcs.

### Paired endpoint evaluation

Reduce t = |x| ≤ 2⁶³ to z = t/2ⁿ by at most 64 halvings and check the
rounded bounds are in [0, 1/2]. For larger magnitudes fall back to
[`Context::sin_cos_certified`](../crates/numkit/src/math/trig/certified.rs)
at working precision. Starting with 1 and z, generate the nonnegative
terms zᵏ/k! by directed multiplication by z and division by k. Even
and odd terms give alternating series for cosine and sine. In either
series magnitudes decrease, so on stopping include the interval between
zero and the next term with that term's sign. Reconstruct by doubling
both components together and intersect with [−1, 1] after each step.

```text
sin(2z) = 2 sin(z) cos(z)
cos(2z) = 2 cos²(z) − 1
```

For adjusted(t) below minus the working precision, the first two terms
of each series imply t − t² ≤ sin(t) ≤ t and 1 − t² ≤ cos(t) ≤ 1.
Use a fused multiply-add for the lower bounds. Reflect sine for negative
arguments.

Except at zero, nonzero inputs require a non-exact context with room
for w = p + 64 working guard digits within `Context::MAX_PRECISION` and
available storage, using at most w even and odd term pairs after the
initial terms. Magnitudes above 2⁶³ use certified phase reduction at
working precision. Exceeding a precision or storage limit gives `Range`
with `INSUFFICIENT_STORAGE`. Near a zero the returned interval can be
wider than the tightest representable enclosure. Evaluation and final
flags accumulate in the caller. A width probe that selects the full
codomain leaves its own flags private.

The [decimal tests](../crates/numkit/tests/interval_decimal_trig.rs) use
independent values on the half-radian grid. To reproduce those floors,
bound π/2 by 8 atan(1/5) − 2 atan(1/239) with alternating remainders.
Reduce each input by the nearest multiple of π/2, retaining the interval
width as a bound on either output error. On the reduced argument of
magnitude below one, Taylor terms through degree 300 leave a remainder
below 1/301!. Using 480 decimal places gives unambiguous seven-digit
floors for all 15 positive grid points.

To check the supported input range against directed MPFR vectors,
run from the repository root with GNU MPFR installed.

```sh
python3 tools/transcendental.py > /tmp/numkit-angles.txt
MPFR_VECTORS=/tmp/numkit-angles.txt cargo test --locked -p numkit \
    --features alloc --test interval_decimal_trig mpfr -- --ignored
```

## Decimal tangent and unbounded arcs

For `ExtendedInterval<Decimal>`, an unbounded input spans every phase.
The sine and cosine images are both [−1, 1] with the input decoration.
Tangent gives the entire real line with `Trv`. Empty and NaI inputs
propagate unchanged for all three operations.

### Proving poles

The [tangent methods](../crates/numkit/src/interval/trig/decimal/tangent.rs)
use a downward width probe. A lower bound of four proves at least one
full period. An overflowing positive width in the default exponent range
has the same implication. Otherwise the width is below four, since four
is exactly representable. Three poles would require a span of 2π.

At each endpoint enclose cosine by the paired series. A finite decimal
cannot be a pole. An interval containing zero leaves the sign unresolved
and returns `Range` with `INSUFFICIENT_STORAGE`. Opposite certified signs
prove exactly one pole. Equal signs allow zero or two poles.

If an upward width bound is at most 3.14, two poles cannot fit.
Otherwise choose a single representable split point near the left
endpoint plus two. Verify both actual subarc widths have upward bounds
at most 3.14. With equal signs at the original endpoints, a change
at the split proves two poles. No change proves none. Failed split or
sign checks leave the decision unresolved.

### Images and gaps

On a pole-free branch tangent increases, so the left endpoint gives
the lower bound and the right endpoint gives the upper. For t in [0, 1]
also use tan(t) ≥ t, which follows from the derivative 1 + tan²(t).
Reflect this bound for negative arguments. Work and argument reduction
follow the paired series above. The exact zero result and the full-period
shortcut need no series.

Finite intervals and balls reject proved poles with `Invalid`. For a
ball, form both input endpoints exactly before testing them. This avoids
introducing a pole by rounding the input to the caller's precision.
Exceeding the library's endpoint limits gives `Range`.

The decorated `tan_with` returns the entire hull with `Trv` at a pole.
For one pole, `tan_split_with` retains the two outward rays

```text
(−∞, ceil(tan(hi))] and [floor(tan(lo)), +∞).
```

Both carry `Trv`. Merge them when the bounds overlap or meet, including
after rounding. Two poles already cover the entire line. Selected
finite boundaries must fit the caller's exponent range.

The [tests](../crates/numkit/tests/interval_decimal_tangent.rs) cover
rays separated at two digits but merged at one, two nearby endpoints on
opposite sides of π/2, and a point where more precision resolves the sign.

## Verification

[The tests](../crates/numkit/tests/interval_trig.rs) locate the axes on a
half-radian grid independently and compare both image endpoints with the
directed scalar functions. They exercise all word widths, neighbors on
either side of poles, signed zeros, subnormals, a full period, overflowing
widths, the last narrow reduction window and the extended reduction path.

```sh
cargo test --locked --test interval_trig
cargo test --locked --features alloc --test interval_trig
```

## Decorated IEEE decimal intervals

For [`ExtendedInterval` with BID or DPD endpoints](../crates/numkit/src/interval/trig/decorated.rs),
`try_sin` and `try_cos` preserve the input decoration. Unbounded
arguments span both full unit ranges. All four periodic methods propagate
empty intervals and NaI.

For tangent count the entries into quadrants one and three. Four or
more quadrant crossings include both poles, and a single period
already spans the full real line. A failed endpoint reduction still
returns an error. Without a pole, preserve the input decoration and
round tangent down at the lower endpoint and up at the upper endpoint.

At a pole, `try_tan` returns the entire interval with `Trv`.
For a single pole, `try_tan_split` retains the lower ray ending at
the upward tangent of the right endpoint, followed by the upper ray
starting at the downward tangent of the left endpoint. Both carry
`Trv`. If the rounded rays overlap or touch, return the entire interval.
This also covers a one-pole interval wider than π.

The [decorated tests](../crates/numkit/tests/extended_trig.rs) count
poles on a half-radian grid and check the finite limits of each ray.
The interval [0.5000004, 3.641593] at seven digits gives two bounds
that meet at 0.5463030. Increasing the left input by one unit in its
last place leaves a gap.

```sh
cargo test --locked -p numkit --no-default-features --test extended_trig
cargo test --locked -p numkit --features alloc --test extended_trig
```

## Binary64 examples in decimal arithmetic

The [decimal checks](../crates/numkit/tests/interval_decimal_conformance.rs)
use selected ITF1788 examples published with inari 2.0.2. Its
[conformance notes](https://docs.rs/crate/inari/2.0.2/source/src/_docs/conformance.md)
describe a subset of IEEE 1788-2015. These comparisons cover individual
operations shared with IEEE 1788.1. They do not certify conformance.

| Published examples | Additional decimal checks |
| --- | --- |
| [Sine near π/2][isin] and [cosine near π][icos] | At 50 digits, the adjacent binary64 points individually miss the extremum. Their interval reaches it exactly. |
| [Decorated tangent][itan] | Compare both finite singleton bounds, the entire hull at a pole and the two finite boundaries of a split. |
| [Inverse sine and cosine][iinverse] | Check the nearest binary64 neighbors inside and outside ±1, including clipping to a nonempty image with `Trv`. |
| [Oliver Heimlich’s polar examples][ipolar] | Check the branch cut at the smallest normal binary64 magnitude and the decoration change when the rectangle includes the origin. |

[isin]: https://github.com/unageek/inari/blob/a31e78a0779ad6ebcd1878b0d19359d76edc04ab/tests/itf1788_tests/libieeep1788_elem.rs#L7990-L8001
[icos]: https://github.com/unageek/inari/blob/a31e78a0779ad6ebcd1878b0d19359d76edc04ab/tests/itf1788_tests/libieeep1788_elem.rs#L8185-L8196
[itan]: https://github.com/unageek/inari/blob/a31e78a0779ad6ebcd1878b0d19359d76edc04ab/tests/itf1788_tests/libieeep1788_elem.rs#L8437-L8520
[iinverse]: https://github.com/unageek/inari/blob/a31e78a0779ad6ebcd1878b0d19359d76edc04ab/tests/itf1788_tests/libieeep1788_elem.rs#L8582-L8698
[ipolar]: https://github.com/unageek/inari/blob/a31e78a0779ad6ebcd1878b0d19359d76edc04ab/tests/itf1788_tests/atan2.rs#L47-L72

Splitting is a numkit extension. Let b be the first binary64 number
above π. Then 2⁻⁵² < b − π < 2⁻⁵¹. Both [2⁻⁵², b] and [2⁻⁵¹, b] cross
one tangent pole and have the entire hull with `Trv`. Only the first
covers a complete period. The second leaves a gap between the rays.

For the [polar cut](interval-inverse.md), use +0 for an unsigned zero
ordinate in the IEEE examples. For t = 2⁻¹⁰²² and x = −t, the interval
[−t, +0] reaches both sides and gives [−π, π] with `Def`. In numkit,
[−t, −0] stays on the lower side and gives [−π, −3π/4] with `Dac`.

The [generator](../tools/interval_decimal_conformance.py) starts from
exact binary64 inputs and evaluates scalar endpoints in both directions
with 1024-bit MPFR. For the polar endpoints the common positive scale t
cancels. The tests require the decimal bounds to enclose the outward
80-digit references. They also compare the projected binary64 bounds
bit for bit. Regeneration requires Python 3.9 or newer and libmpfr6.

```sh
python3 -B tools/interval_decimal_conformance.py | diff - crates/numkit/tests/interval_decimal_conformance.txt
cargo test --locked --features alloc --test interval_decimal_conformance
```
