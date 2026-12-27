# Verified Simpson integration

Use [`Decimal::integrate_simpson`](../../crates/numkit/src/adaptive/simpson.rs)
when a real function has a continuous fourth derivative throughout a
finite closed segment, including the endpoints. Both callbacks must
describe the same function. The value callback encloses its value at a
singleton. The derivative callback encloses its **fourth derivative on
the entire panel**. Each callback receives a fresh context at the chosen
precision. A rounded scalar value alone may miss the exact value.
The [tests](../../crates/numkit/tests/verified_integral.rs) construct both
callbacks using outward decimal intervals.

When a sixth derivative bound is available, [verified Boole
integration](verified-boole.md) uses the same subdivision and stopping
rules with five samples per panel. If only an enclosure of the function
over each panel is available, use
[`Interval<Decimal>::integrate_range`](../../crates/numkit/src/adaptive.rs).
Integrable singularities, improper tails and complex paths need separate
bounds. These methods rely on the caller's mathematical assumptions.
A missed pole or an underestimated derivative can invalidate the result.

## Why the enclosure works

Let a < b, h = b − a and m = (a + b)/2. The cubic Hermite interpolant P
matches f at a, m and b and matches its first derivative at m. Simpson's
rule integrates this cubic exactly, giving

```text
S = h (f(a) + 4f(m) + f(b)) / 6.
```

For any x distinct from the interpolation nodes, the Hermite remainder is

```text
f(x) − P(x) = f⁽⁴⁾(ξₓ) (x − a)(x − m)²(x − b) / 24
```

for some ξₓ in the segment. This follows by subtracting a multiple of
the quartic factor so the difference also vanishes at x, then applying
Rolle's theorem four times, counting the double zero at m. At the
nodes the remainder is zero. The factor multiplying the fourth derivative
is nonpositive throughout the segment and integrates to −h⁵/2880. Thus
a fourth derivative enclosure D gives the panel integral enclosure

```text
S − (h⁵ / 2880) D.
```

For x⁴ on [0, 1], S = 5/24 and D = [24, 24]. The corrected integral is
exactly 1/5. The implementation combines both terms over the denominator
2880 before a single outward division for each endpoint. This preserves
cancellation in the numerator. The bisection nodes, lengths, numerators
and sums of decimal panel endpoints use exact arithmetic within
`Context::UNLIMITED` limits. Large exponent gaps can make them expensive.
The returned endpoint sums can have more digits than the panel precision.

## Refinement and stopping

The [shared scheduler](../../crates/numkit/src/adaptive.rs) splits the
panel with the widest area enclosure. A child inherits its parent’s
fourth derivative bound by intersection. It reuses both endpoint samples,
so the two children need just two new function values. At each split
the scheduler removes the old lower and upper contributions separately
and adds the child bounds. It keeps this running sum separate from the
intersection of all complete enclosures, since outward rounding can
widen a later estimate. Disjoint complete enclosures or inconsistent
ancestor and child bounds return an error.

For s splits on a segment of positive length there are 3 + 2s function
calls, 1 + 2s derivative calls and at most 1 + s active panels.
Reversing the endpoints negates the final enclosure. Equal endpoints
return zero without calling either callback. The split budget limits
calls and storage in panels. The caller chooses trusted precision and
resource limits for the callbacks and exact arithmetic.

Only `IntegralStop::Tolerance` proves the **full width** is at most the
requested absolute tolerance. `IntegralStop::Limit` still returns valid
bounds. Callback or arithmetic errors propagate without a partial result.
One regression test integrates the squared product of (x − k/4) for
k = 0 through 4. All five sampled values after one split are zero.
The algorithm retains an enclosure of the positive integral 5/1419264
and reports a budget stop.

## Independent checks

The [reference generator](../../tools/verified_integral.py) evaluates
closed-form antiderivatives with Arb at 512 bits. It emits a
[decimal cell](../../crates/numkit/tests/verified_integral.txt) of width
10⁻¹⁰⁰ only if the floor of the scaled result is unambiguous. The tests
require containment of the full cell. At 24 working digits on [0, 1]
the following runs met the requested width.

| Integrand | Exact integral | Width goal | Splits | Value calls | Fourth derivative calls |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 / (1 + x²) | π / 4 | 10⁻⁸ | 24 | 51 | 49 |
| 1 / (1 + (32x − 16)²) | atan(16) / 16 | 10⁻⁸ | 130 | 263 | 261 |
| 1 / (x + 0.001) | ln(1001) | 10⁻⁷ | 151 | 305 | 303 |

Run from the workspace root. Only regeneration needs python-flint 0.9.0.

```sh
cargo test --locked --features alloc --test adaptive --test verified_integral -- --nocapture
python3 tools/verified_integral.py | cmp crates/numkit/tests/verified_integral.txt -
```
