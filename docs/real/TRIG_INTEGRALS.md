# Sine and cosine integrals on measurements

`x.si_at(p)` encloses Si(x) = ∫₀ˣ sin(t)/t dt on an interval or ball,
using the continuous value 1 of the integrand at zero.
`x.ci_at(p)` encloses the real cosine integral
Ci(x) = γ + ln(x) + ∫₀ˣ (cos(t) − 1)/t dt on the strictly positive
part of the measurement. The range of Ci on [0, 4] extends down to
−∞ and reaches a maximum of about 0.47200065 at π/2.

## Domain and work limits

Ci uses the original interval or the exact comparison of a ball's
center c and radius r before rounding.

| Original input | Ball condition | Ci result |
| --- | --- | --- |
| Nonpositive | c ≤ −r | `Undefined` |
| Contains zero and positive values | −r < c ≤ r | `Partial(AtMost(upper))` |
| Strictly positive | c > r | `Defined(bounds)` |

In the middle case only the positive upper endpoint needs rounding.
In the last case a positive lower bound can round down to zero at the
working exponent limit. That gives `RealError::Unresolved`. Neither
operation evaluates any endpoint for an empty measurement.

The limits are 1 to 256 significant digits and |x| ≤ 128 on the
defined part of the measurement, including outward working bounds.
Exceeding a limit or failing to certify a scalar result gives
`RealError::Limit`. Other arithmetic failures propagate.

## Interior extrema

Split Si measurements crossing zero, using odd symmetry to evaluate
the negative part. On a nonnegative interval check both defined
endpoints and the first two applicable stationary points. For Si
these points are kπ/2 with positive even k, and for Ci they use
positive odd k. Only k ≤ 81 can occur because 41π > 128.

Between successive turns the derivative sin(t)/t or cos(t)/t has a
fixed sign. Translating that interval by π negates the numerator and
strictly decreases the weight 1/t. Thus the changes in value between
turns alternate and decrease in magnitude. Each later extremum lies
between the previous two. For Ci approaching zero, the logarithm gives
the unbounded lower side and only the upper endpoint of the result is
needed.

At p + 16 working digits, bracket each turn with outward-rounded
products of the integer k and both [directed bounds for π/2](../../crates/numkit/src/math/constants.rs).
Include any bracket meeting the outward interval, even at equality.
The lower bound for π/2 is checked to be at least one. On every
bracket, |sin(t)/t| and |cos(t)/t| are therefore at most one, including
the entire bracket near the first Ci maximum. Evaluate at the left
edge and enlarge both sides by the upward-rounded bracket width.
Extra turns included by rounding only widen the enclosure.

The [scalar kernels](../../crates/numkit/src/math/trig_integrals.rs) enclose the
alternating series and, for Ci, the logarithm and Euler constant.
They certify the rounding decision from strict bounds or refuse after
at most 1,024 working places and 2,048 terms per attempt. Each sampled
point uses separate floor and ceiling contexts. Directed underflow
is allowed. Enlarge and combine the bounds before rounding outward
to p digits.

The [tests](../../crates/numkit/tests/real/trig_integrals.rs) use [point references](../../crates/numkit/tests/trig_integrals.txt)
on both sides of a Ci zero and [range references](../../crates/numkit/tests/real/trig_integral_ranges.txt)
from an [Arb generator](../../tools/trig_integral_ranges.py) evaluating
every applicable turn. To regenerate from the repository root with
python-flint 0.9 installed, run

```sh
python3 tools/trig_integral_ranges.py | diff -u crates/numkit/tests/real/trig_integral_ranges.txt -
cargo test --locked --features real,solve --test real trig_integrals::
```
