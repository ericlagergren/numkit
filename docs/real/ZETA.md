# Riemann zeta on nonnegative measurements

`s.zeta_at(p)` encloses all finite values of ζ on a nonnegative
interval or ball, excluding the pole at one. For example, at seven
significant digits [0, 2] gives (−∞, −0.5] ∪ [1.644934, +∞).

| Measurement | Image |
| --- | --- |
| Empty | `Empty` |
| {1} | `Undefined` |
| [a, b] missing 1 | `Defined` from ζ(b) rounded down to ζ(a) rounded up |
| [a, 1] with a < 1 | `Partial(AtMost(upper))` with upper from ζ(a) |
| [1, b] with b > 1 | `Partial(AtLeast(lower))` with lower from ζ(b) |
| [a, b] crossing 1 | `Partial(Split)` combining these two rays |

## Monotonicity on each side

Above one, each term n⁻ˢ with n ≥ 2 decreases strictly with s.
For 0 < s < 1 write ζ(s) = −η(s)/(2^(1−s) − 1), using the Dirichlet
eta function. This relation follows by subtracting 2^(1−s) times
the first N terms of the zeta sum from the first 2N terms. The
diverging integral terms N^(1−s)/(1−s) cancel, leaving the alternating
sum in the limit.

Let T have a gamma distribution with shape s > 0 and rate one. Integrating
against t^(s−1) exp(−t)/Γ(s) gives E[exp(−kT)] = (k+1)⁻ˢ. Taking
expectations of the first N terms of the geometric series in −exp(−T)
therefore gives the first N terms of η(s). The absolute remainder
before expectation is exp(−NT)/(1 + exp(−T)), whose expectation is
at most (N+1)⁻ˢ. This proves

```text
η(s) = E[1 / (1 + exp(−T))].
```

Increasing the shape by h > 0 is equivalent to adding an independent
Gamma(h, 1) variable to T, as follows by multiplying their Laplace
transforms. The integrand increases strictly. Thus η(s) is positive
and increasing, while 2^(1−s) − 1 decreases and stays positive
below one. Their negative ratio decreases strictly. The value ζ(0)
is −1/2, above every ζ(s) with 0 < s < 1 since η(s) > 1/2.
The one-sided limits at one are −∞ from the left and +∞ from the right.

## Projection and work

Check original membership of one exactly, including for a ball.
Keep interval endpoints and singleton balls unchanged. For other
balls project both endpoints outward starting at p + 16 digits.
If rounding could leave fewer than eight guard digits in a distance
from one, double the precision and project the original ball again,
up to `Context::MAX_PRECISION`. One is exactly representable, so a lower bound
rounded down is strictly below one precisely when the original lower
endpoint is. The corresponding strict upper comparison also holds.
If the measurement excludes one but outward projection still includes
it at the cap, return `RealError::Unresolved`.

Use positive precision within the decimal context's range. Negative
inputs, unsupported precision and scalar rounding refusals give
`RealError::Limit`. Arithmetic
failures propagate. Each required [scalar evaluation](../math/riemann-zeta.md)
uses directed rounding, with a precision-dependent series or one-sided
bounds near the pole, zero and large arguments. A rounding decision
can require unbounded refinement. The binary adapter still uses a
128-digit decimal budget.

The [tests](../../crates/numkit/tests/real/zeta.rs) compare against [mpmath point values](../../crates/numkit/tests/riemann_zeta.txt)
and [Arb windows](../../crates/numkit/tests/real/zeta_ranges.txt). Near the pole,
0 < ζ(s) − 1/(s−1) < 1 gives independent directed endpoint checks
at distances of 10⁻⁵⁰⁰⁰. The [Arb generator](../../tools/riemann_zeta_ranges.py)
also checks seven interior samples per window. From the repository
root with python-flint 0.9 installed, run

```sh
python3 tools/riemann_zeta_ranges.py | diff -u crates/numkit/tests/real/zeta_ranges.txt -
cargo test --locked --features real,solve --test real zeta::
```
