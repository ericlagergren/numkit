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
