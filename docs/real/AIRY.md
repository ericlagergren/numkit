# Real Airy functions on measurements

Use `x.airy_ai_at(p)` and `x.airy_bi_at(p)` on intervals or balls.
Both return `SetImage::Defined` on success with nonempty inputs.
Both Airy functions solve y″ = xy. Split an interval crossing zero
there and take the hull of the two images. A singleton uses only
directed scalar evaluation.

## Positive arguments

Bi starts with positive value and slope at zero. While positive it
is convex, so it remains positive and increasing. Ai starts positive
and tends to zero at positive infinity. If it first reached zero at
a positive point, the derivative there would be negative by uniqueness
for the differential equation. The solution would then be negative
and concave and could never tend to zero. Thus Ai remains positive,
and its convexity and decay make it decreasing.

For [a, b] with a ≥ 0, round Ai(b) down and Ai(a) up. For Bi reverse
the endpoint choice.

## Negative arguments

For a < b ≤ 0, let S be the maximum of |y| on [a, b]. The maximum
absolute second derivative is at most (−a)S. At any point t, the
error in the linear interpolant is bounded by

```text
(t−a)(b−t)(−a)S/2 ≤ q S,      q = (−a)(b−a)²/8.
```

The hull of the two directed endpoint intervals contains the whole
chord. If its maximum absolute value is L, then S ≤ L + q S.
For q < 1 this gives S ≤ L/(1−q), useful even when both endpoints
are close to a root. Round q upward, 1−q downward and the quotient
upward. Use the local estimate only if the upper q is below one.

For wider ranges use M(x) = √(Ai(x)² + Bi(x)²).
[DLMF 9.11.4](https://dlmf.nist.gov/9.11.E4) gives

```text
M(x)² = π^(−3/2) ∫₀^∞ exp(xt − t³/12) t^(−1/2) dt.
```

The integrand increases with x, so S ≤ M(b) ≤ M(0) < 1. The last
inequality follows from the [initial bounds](../math/airy.md)
0 < Ai(0) < 0.36 and 0 < Bi(0) < 0.62. At an upper q of at least
1/4, try to tighten the estimate by computing M(b). Square both
directed scalar intervals, add the upper bounds and call `sqrt_round`
with ceiling rounding. If the auxiliary scalar evaluation fails, the
other bounds remain valid.

Use the smallest established cap C on S. Expand the endpoint hull by
q C outward and intersect with [−C, C]. If the expansion is strictly
positive, y″ ≤ 0, so the minimum is at an endpoint and its downward
bound needs no padding. If strictly negative, y″ ≥ 0 and the
analogous statement holds for the maximum. This enclosure can be
conservative on measurements containing many oscillations.

## Work limits and verification

Use 1 through 512 significant output digits and measurements within
[−32, 32]. Preserve exact interval endpoints and zero-radius balls.
For a ball with positive radius, project outward at p + 24 digits
plus the positive adjusted-exponent gap between center magnitude and
radius, capped at 1,024 digits in total. This helps preserve the
width near a root. Both ends of the work window are representable.

The [scalar series](../math/airy.md) permit 1,024 working
digits and 2,048 paired steps per attempt. Use p + 16 digits for
the interpolation arithmetic, then round outward. Empty inputs stay
empty. Exceeding the work limits or failing a required scalar rounding
decision gives `RealError::Limit`. Arithmetic errors propagate.

The [tests](../../crates/numkit/tests/real/airy.rs) use independent [point brackets](../../crates/numkit/tests/airy.txt)
and [windows](../../crates/numkit/tests/real/airy_ranges.txt) that include all interior derivative
zeros. They cover both signs, extrema missed by endpoint evaluation,
adjacent decimals around each first negative root, and refusal near
an unresolved root. Generate the [windows](../../tools/airy_ranges.py)
with python-flint 0.9 from the repository root.

```sh
python3 -B tools/airy_ranges.py | diff -u crates/numkit/tests/real/airy_ranges.txt -
cargo test --locked --features alloc --test real airy::
```
