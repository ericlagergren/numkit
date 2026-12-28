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
