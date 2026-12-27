# Log-normal and Weibull distributions

With `alloc`, these [Context methods](../../crates/numkit/src/math/distributions.rs)
accept decimal operands. The first argument is an observation x or a
probability. Two parameters follow. Both parameters must be finite.

| Quantity | Log-normal, parameters μ and σ | Weibull, parameters k and λ |
| --- | --- | --- |
| Density | `lognormal_pdf(x, mu, sigma)` | `weibull_pdf(x, shape, scale)` |
| P(X ≤ x) | `lognormal_cdf(x, mu, sigma)` | `weibull_cdf(x, shape, scale)` |
| P(X > x) | `lognormal_sf(x, mu, sigma)` | `weibull_sf(x, shape, scale)` |
| Quantile for P(X ≤ x) = p | `lognormal_inv(p, mu, sigma)` | `weibull_inv(p, shape, scale)` |
| Quantile for P(X > x) = q | `lognormal_isf(q, mu, sigma)` | `weibull_isf(q, shape, scale)` |

## Parameters and boundaries

For the log-normal distribution, ln X is normal with mean μ and standard
deviation σ > 0. For the Weibull distribution, k > 0 is the shape, λ > 0
the scale and the location is zero.

- Negative observations, including negative infinity, have zero density
  and CDF and survival probability one. Positive infinity gives zero
  density, CDF one and survival zero.
- At either sign of zero the CDF is zero and survival is one. The
  log-normal density is zero. Weibull density is zero for k > 1, 1/λ
  for k = 1 and positive infinity for k < 1.
- Quantile arguments must lie in [0, 1]. The lower quantile maps zero
  to zero and one to positive infinity. Inverse survival reverses them.
  Infinite endpoint results raise `DIVISION_BY_ZERO`.
- Invalid parameters and out-of-domain probabilities yield a quiet NaN
  with `INVALID_OPERATION`. NaNs propagate and signaling NaNs are quieted.
  Validation and exact boundary results precede the working precision limit.

## Tail calculations

For x > 0, set z = (ln x − μ)/σ. The log-normal methods use the
[standard normal](normal.md) density φ(z)/(xσ), CDF Φ(z) and direct
survival Φ(−z). The quantile is exp(μ + σ Φ⁻¹(p)). Inverse survival
negates the normal quantile of q before applying the scale and location.

For Weibull, set t = (x/λ)^k. The CDF uses −expm1(−t) and survival
uses exp(−t). The log density is ln k − ln x + ln t − t.
Near the scale, log1p((x − λ)/λ) preserves a small log ratio.
The lower quantile uses −log1p(−p) for small p. Inverse survival
uses −ln q directly. Both raise this cumulative hazard to 1/k and
multiply by λ. Use the survival methods for small upper probabilities
even when the corresponding CDF rounds to one.

## Accuracy and limits

Nontrivial evaluations allow at most 960 requested digits. A separate
context uses 64 guard digits. Cancellation in the standardized logarithm,
log-normal inverse or Weibull inverse near a hazard of one can trigger
a retry with up to 1,024 working digits. Nontrivial results are approximations
and signal `INEXACT` and `ROUNDED`. The destination applies its rounding
mode and exponent limits. Correct rounding at every boundary is unproven.
The underlying Gaussian and elementary work limits still apply. A failed
evaluation, exhaustion of the guard budget or an exact context for a
nontrivial result yields a quiet NaN with `INSUFFICIENT_STORAGE`.

The [tests](../../crates/numkit/tests/closed_distributions.rs) include
independent [mpmath references](../../tools/closed_distributions.py)
evaluated at 250 and 350 digits and lower and upper round trips down
to probabilities of 10⁻²⁰⁰.
