# Poisson distribution

The [Decimal context methods](../../crates/numkit/src/math/incomplete_gamma/poisson.rs)
take a signed integer count or a decimal probability first, followed by the
mean λ. With λ > 0 the support consists of all nonnegative integers. A
zero mean concentrates all probability at zero.

| Method | Result |
| --- | --- |
| `poisson_pmf(k, λ)` | P(X = k) |
| `poisson_cdf(k, λ)` | P(X ≤ k) = Q(k+1, λ) for k ≥ 0 |
| `poisson_sf(k, λ)` | P(X > k) = P(k+1, λ) for k ≥ 0 |
| `poisson_inv(p, λ)` | Least nonnegative integer k with P(X ≤ k) ≥ p |
| `poisson_isf(q, λ)` | Least nonnegative integer k with P(X > k) ≤ q |

For negative counts the mass and CDF are zero and survival is one. With
λ > 0 the lower quantile maps zero to zero and one to positive infinity.
Inverse survival reverses these endpoints. An infinite result signals
`DIVISION_BY_ZERO`. At λ = 0 both quantiles are always zero. The mean
must be finite and nonnegative. Quantile probabilities must be in [0, 1].
Invalid inputs signal `INVALID_OPERATION`. NaNs follow the context rules.

The forward methods take an `i64` count. Quantiles search that same
nonnegative count range and return an exact integer-valued Decimal,
including in an unlimited context. If the count is outside the search
range, the destination would change it or the working arithmetic cannot
resolve the result, the method signals `INSUFFICIENT_STORAGE` and returns
a quiet NaN.

## Mass and tails

At zero the mass is exp(−λ). For positive counts, the unit-scale gamma
density at λ with shape k+1 equals exp(−λ) λ^k/k!. The implementation
uses directed bounds on the logarithm and exponential of this density.
The shape is formed in unsigned arithmetic even at the largest count.

For a tiny mean and an exactly available leading term L = λ^k/k!,
the mass is strictly between L(1−λ) and L. The fast path computes a
lower bound by directed fused multiply-add and compares its rounding
and status against the limit from below at L. If they disagree, the
density calculation resolves the result.

The CDF and survival function use the respective
[regularized incomplete gamma kernels](incomplete-gamma.md) with shape
k+1. Counts 0 through 63 use certified
bounds specialized to small integer shapes. Larger supported counts use
the general directed gamma enclosures.

To recover a rare upper-tail count, pass the small probability to
`poisson_isf` directly. For example, at λ = 2
a survival probability of 10⁻²⁰⁰⁰ is meaningful even when the corresponding
finite-precision CDF rounds to one.

## Quantile decisions

Probe counts 0, 1, 3, 7, … until the requested inequality holds, then
bisect to find the first such count. At each probe use the requested tail
directly, starting at 40 working digits and doubling if the probability
falls inside the enclosure. For a positive decimal rate every finite
Poisson CDF is a nonzero rational multiple of exp(−λ). This is
transcendental, as is its complement. Neither can equal a decimal
threshold, so equality with a directed endpoint decides the side.

For λ ≥ 10²⁰, Markov's inequality applied to 2^(−X) bounds the CDF by
2^k exp(−λ/2), below 10^(−10¹⁹) throughout the signed count range.
This is smaller than any positive decimal input or positive complement,
so the search reports an out-of-range result immediately. Large rates
near the queried count can still make the incomplete gamma evaluation
expensive.

The [tests](../../crates/numkit/tests/poisson_distribution.rs) check
[mpmath references](../../tools/poisson_distribution.py) generated at 180
and 245 digits. They also cover opposite sides of jumps at 400 digits,
a tiny mass crossing a rounding boundary, counts above 16,383 and a
strict survival quantile of 24,276.
