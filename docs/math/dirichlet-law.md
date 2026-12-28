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

Supply 2–64 positive finite concentrations and nonnegative finite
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
moment of the product of powers. The total order is at most 64.

```text
E[Xᵢ]        = αᵢ / A
Cov[Xᵢ, Xⱼ] = αᵢ (A δᵢⱼ − αⱼ) / (A² (A + 1))
E[∏ Xᵢ^kᵢ]  = ∏ (αᵢ)_(kᵢ) / (A)_(Σkᵢ)
```

Here (a)ₖ is the rising product from a through a+k−1, with empty
product one. Multiply every concentration by a common power of ten Q
that clears all denominators. Each rising product then advances by Q.
The numerator and denominator contain the same number of factors, so
the powers of Q cancel. The final integer division is the only rounding.

For integer shapes with A ≤ 128, multiply exact coordinate powers by
(A−1)! / ∏ (αᵢ−1)! before rounding. At a vertex with finite nonzero
density the sole positive coordinate i also gives the exact product
(αᵢ)_(d−1). Log density uses these values before any destination
exponent restriction. A unit density on these paths gives exact log zero.

## Approximate values and limits

Other positive densities use log gamma and natural logarithms. The log
density remains available even if the density overflows or underflows.
The [tests](../../crates/numkit/tests/dirichlet_law.rs) include direct
[gamma product references](../../crates/numkit/tests/dirichlet_law.txt)
at 200 and 275 decimal digits. Guarded results raise `INEXACT` and
`ROUNDED` and have no guarantee of correct rounding.

- Nonzero inputs have at most 256 coefficient digits and absolute
  adjusted exponent at most 256. Shapes are at most 10⁶. These limits
  bound the common decimal scale by 511 and the largest lifted sum by
  519 digits. The largest moment uses at most 64 such factors.
- Guarded evaluation allows 96 requested digits, with 48, 128 or 320
  extra digits to mitigate cancellation near unit density. An exact
  context accepts the integer ratios when they terminate and the exact
  density cases described above.
- Size or work exhaustion returns NaN with `INSUFFICIENT_STORAGE`.
  This can happen even for mathematically exact answers, for example
  if the guarded log path cannot resolve a cancellation to zero.
