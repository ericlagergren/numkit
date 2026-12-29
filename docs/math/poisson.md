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

For nontrivial results the supported rate range is 10⁻⁴⁰⁹⁶ through 4,096.
The largest supported count is 16,383. Probabilities use up to 512 requested
digits. Quantiles also work in unlimited contexts. They return an exact
integer-valued Decimal. If the destination would change the integer, the
method signals `INSUFFICIENT_STORAGE` and returns a quiet NaN. The same
rule applies to exhausted budgets and unresolved comparisons.

## Tails and quantile decisions

The CDF and survival function use the respective
[regularized incomplete gamma kernels](incomplete-gamma.md) with shape
k+1 and inherit their work limits. Counts 0 through 63 use certified
bounds specialized to small integer shapes. Larger supported counts use
the general directed gamma enclosures.

To recover a rare upper-tail count, pass the small probability to
`poisson_isf` directly. For example, at λ = 2
a survival probability of 10⁻²⁰⁰⁰ is meaningful even when the corresponding
finite-precision CDF rounds to one.

The mass recurrence starts at exp(−λ) and uses pₖ = pₖ₋₁ λ/k. Directed
[exponentials](certified-exp.md) and products bound each mass from both
sides. When λ is very small, the factor exp(−λ) lies strictly between
1−λ and 1. Its effect on the final mass can be determined from its sign
when λ is smaller than the working grid by at least eight digits.
The PMF starts with 24 guard digits and doubles up to 1,024 working
digits if the two endpoint representations or flags differ.

Quantile decisions use directed sums of these masses independently of
the rounded gamma probabilities. If the input probability is greater
than one half, take its complement with directed subtraction and use the
other tail.

- For the lower tail, accumulate from k = 0 upwards until the whole CDF
  interval reaches or exceeds p. Every preceding interval must be below p.
- For survival, find a starting k ≥ 2λ far into the tail. Successive masses
  there shrink by at least a factor of two, so pₖ ≤ P(X ≥ k) ≤ 2pₖ.
  Once the upper bound is at most q, descend using pₖ₋₁ = pₖ k/λ. Stop at
  the first j where P(X ≥ j) is provably greater than q. The preceding
  comparison established P(X > j) ≤ q.

If an interval overlaps a decision threshold, retry at 40, 80, 160 and
320 working digits. Each sweep permits at most 16,384 steps. The
method can exhaust these bounds near a jump or in a very small tail.
There is no formal proof of the implementation's rounding guarantees.

The [tests](../../crates/numkit/tests/poisson_distribution.rs) check
[mpmath references](../../tools/poisson_distribution.py) generated at 180
and 245 digits. Quantile probes are halfway inside a probability jump.
Additional checks include opposite sides of the first jump at 120 digits
and unresolved comparisons at 400 digits.
