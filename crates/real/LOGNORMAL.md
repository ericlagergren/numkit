# Log-normal probabilities on measurements

[`lognormal_cdf_at` and `lognormal_sf_at`](src/sets/distributions/lognormal.rs)
enclose Pr(X ≤ x) and Pr(X > x) when ln X has mean μ and standard deviation
σ under a normal law. Supply exact finite decimal parameters with σ > 0
and 1 through 4,096 significant digits. Invalid parameters give a domain
error. Empty measurements remain empty after these checks.

## Support and numerical uncertainty

Every real argument is valid. For x ≤ 0 the two probabilities are zero
and one. The [measurement helper](src/sets/distributions.rs) replaces
the negative part by zero before evaluating a logarithm or rounding an
irrelevant negative endpoint. When an interval reaches zero and extends
to positive x, only its upper endpoint requires a logarithm. Outward
rounding of a positive ball may also introduce zero, safely widening
the image. These cases all retain full domain coverage.

For x > 0, z = (ln x − μ)/σ increases with x. Use the certified interval
logarithm, then interval subtraction and division, with working precision

```text
p + 32 + min(512, max(0, −adjusted(σ))).
```

The extra digits reduce loss when ln x nearly equals μ and division by
a small σ amplifies error. They do not guarantee narrow results. Even a
positive singleton can give [0, 1] if its standardized value is too
uncertain. Arithmetic and certification failures propagate.

## Standard normal limits

Use the [normal kernel](src/erf/normal.rs) directly for each tail on
[−64, 64]. For z > 64, survival lies between zero and the upper bound
on survival at 64. The CDF lies between the lower bound on the CDF at
64 and one. For z < −64, the analogous inequalities hold with the two
tails exchanged. Apply these inequalities to the relevant endpoints
whenever a standardized enclosure extends outside the kernel interval.
No subtraction from a rounded CDF is needed to bound a small survival
probability. Far-tail bounds can remain coarse as precision increases.

## Checks

The [tests](tests/lognormal.rs) include both tails in the
[scalar reference table](../numkit/tests/closed_distributions.txt),
including σ = 10⁻¹⁰⁰. They compare the normal boundary with consecutive
bounds from integration by parts, and exercise support contacts,
cancellation, extreme scales and invalid parameters.

Run `cargo test --locked -p numkit-real --test lognormal`.

## Inverse CDF and inverse survival

[`lognormal_inv_at` and `lognormal_isf_at`](src/sets/distributions/lognormal/inverse.rs)
take measured probabilities and the same fixed μ, σ and output precision.
The real-valued inverse CDF has domain [0, 1) and inverse survival
has domain (0, 1]. Probability zero in the first method and one in the
second give exactly zero. The median equals exp(μ) at every scale.

The [probability helper](src/sets/distributions/quantiles.rs) classifies
the original interval or ball using directed endpoint comparisons.
Crossing only the closed end gives a bounded partial image. Reaching
the open end from inside gives a partial ray unbounded above. An input
meeting only the excluded end is undefined. Ball complements use the
original signed offset with the `DecimalSum` span limit.

At each strictly interior endpoint, invert the smaller probability
with the corresponding [standard normal inverse](src/erf/normal/inverse.rs).
For its enclosure of z form μ + σz by interval multiply-add, then
exponentiate with certified bounds. Normal quantiles must lie in
[−64, 64]. In particular the lower probability 10⁻⁸⁹⁰ is supported and
10⁻⁹⁰⁰ exceeds this limit. Exact zero needs no normal inversion.
Only the endpoints are evaluated, so monotonicity still gives bounds
on an interval from probability zero to 1/2.

Proven normal range excess gives `RealError::Limit`. An inconclusive
range test or positive probability with an outward lower bound of zero
can give `RealError::Unresolved`. Work at p + 32 + max(0, min(512,
adjusted(σ))) digits to reduce error from large σ and cancellation
against μ. The normal inverse receives at most 4,096 digits and has
its own precision and iteration limits. Underflow may give a zero lower
bound. Arithmetic or certification failures propagate. Bounds need
not be adjacent.

The [inverse tests](tests/lognormal_inverse.rs) use nine scalar
references including σ = 10⁹⁰, the symmetry product exp(2μ), measured
complements near one, the normal limit, underflow and overflow.
Run `cargo test --locked -p numkit-real --test lognormal_inverse`.
