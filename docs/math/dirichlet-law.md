# Dirichlet density and moments

Use `Context::dirichlet_pdf(&x, &alpha)` or
`Context::dirichlet_log_pdf(&x, &alpha)` with all d coordinates and
all d concentrations. The density uses the first d−1 coordinates as
free variables, with the last equal to one minus their sum. Let A = Σαᵢ.

```text
f(x) = Γ(A) / ∏ Γ(αᵢ) × ∏ xᵢ^(αᵢ−1)
```

For two coordinates this is the Beta density of the first. For unit
concentrations the density is constant at (d−1)!.

## Support and boundary values

Supply at least two positive finite concentrations and nonnegative finite
coordinates with the same length. The [implementation](../../crates/numkit/src/math/distributions/dirichlet.rs)
checks the sum exactly before testing boundary factors. A malformed
point, including a sum other than one, yields NaN and `INVALID_OPERATION`.
Both signs of zero denote the same coordinate. A zero with αᵢ = 1
contributes a factor of one.

| Other factors at zero coordinates | Density | Log density | New flag |
| --- | --- | --- | --- |
| All have αᵢ > 1 | 0 | −∞ | None |
| All have αᵢ < 1 | +∞ | +∞ | `DIVISION_BY_ZERO` |
| Both kinds occur | NaN | NaN | `INVALID_OPERATION` |

The last case is path dependent. Approaching the face at different
relative rates changes the ratio of vanishing factors. If all boundary
factors equal one, evaluate the remaining expression.

## Exact ratios and products

`dirichlet_mean(alpha, i)` and `dirichlet_covariance(alpha, i, j)` use
zero-based indices. Give the same index twice for the variance. For
nonnegative orders kᵢ, `dirichlet_moment(alpha, orders)` gives the raw
moment of the product of powers. Each order is a `u32`.

```text
E[Xᵢ]        = αᵢ / A
Cov[Xᵢ, Xⱼ] = αᵢ (A δᵢⱼ − αⱼ) / (A² (A + 1))
E[∏ Xᵢ^kᵢ]  = ∏ (αᵢ)_(kᵢ) / (A)_(Σkᵢ)
```

Here (a)ₖ is the rising product from a through a+k−1, with empty
product one. Short products use exact decimal arithmetic followed by
one division. Long products can instead use directed bounds on
log Γ(a+k) − log Γ(a). If a later pass has as many working digits as
the total order, it switches to exact products to resolve ties.
For shapes (a,1) the single-coordinate moment of order k simplifies to
a/(a+k), even for the largest `u32`.

A common power of ten cancels in the mean. For a large exponent gap,
the evaluator bounds the quotient, then compares a candidate times the
denominator with the numerator using an exact sparse dot product.
This resolves rounding boundaries without filling the gap with zeros.
Covariances can use the same comparison when the shapes are close
in scale to each other but far from one.

For integer shapes with A ≤ 128 or all shapes one, multiply exact coordinate powers by
(A−1)! / ∏ (αᵢ−1)! before rounding. At a vertex with finite nonzero
density the sole positive coordinate i also gives the exact product
(αᵢ)_(d−1). Log density uses these values before any destination
exponent restriction. For shapes (a,1) or (1,a), test the coordinate
power x^|a−1| for a rational value. If a < 1, divide a by this exact
power. If a > 1, multiply and round once. This avoids forming a larger
intermediate power that cancels against x. For multiplication, every
trailing zero removed from the product costs a factor of two or five
from the shape coefficient because the power has no trailing zeros.
Allowing four extra digits per shape digit and one digit for a midpoint
therefore covers exact results and ties. The intermediate exponent can
lie below the minimum normal exponent when the product still fits.
A unit density on these paths gives exact log zero.

## Directed evaluation and limits

Other positive densities use log gamma and natural logarithms. The log
density remains available even if the density overflows or underflows.
The [tests](../../crates/numkit/tests/dirichlet_law.rs) include direct
[gamma product references](../../crates/numkit/tests/dirichlet_law.txt)
at 200 and 275 decimal digits. The log and its exponential use outward
bounds until both endpoints establish rounding and flags.

- Dimension, coefficient length and concentration magnitude have no
  separate input cutoffs. Simplex checks use a sparse sum and reject
  any nonzero residual, however small.
- Some formulas still require dense alignment. General mixed products
  and densities align shapes with one. Covariance can instead center
  the shapes on a common scale. The dense path accepts adjusted
  exponents within 256 places of the alignment point, extended to
  the widest input shape or the requested finite precision if larger.
- An exact context handles terminating dense ratios through order 64,
  the cancellation above, and exact density products. It cannot use
  the sparse ratio or log-gamma fallback.
- Unavailable work or an unrepresentable intermediate can yield NaN
  with `INSUFFICIENT_STORAGE`, including when the final value would fit.
