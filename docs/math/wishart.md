# Wishart density and moments

With `special`, use `Context::wishart_pdf(x, scale, df)` and
`Context::wishart_log_pdf(x, scale, df)`. Supply both the observation X
and the **scale matrix** S as full symmetric positive definite matrices
in row-major order. The dimension d follows from the number of entries.
The degrees of freedom ν can be any supported real value above d−1.

For integral ν, X has the distribution of the sum of ν outer products of
independent zero-mean normal vectors with covariance S. In one dimension
and with scale one the distribution reduces to chi-square. The mean of X
is νS. For zero-based entry indices the methods are

```text
wishart_mean(S, ν, i, j)                  = ν Sᵢⱼ
wishart_covariance(S, ν, (i,j), (k,l))    = ν (Sᵢₖ Sⱼₗ + Sᵢₗ Sⱼₖ).
```

Pass the same index pair twice for an entry variance. These moments use
one destination rounding.

## Density

The density is with respect to the independent upper-triangular entries
of X. For example, doubling both matrices divides the density by
2 raised to d(d+1)/2.

```text
Γ_d(a) = π^(d(d−1)/4) ∏_{j=0}^{d−1} Γ(a − j/2)

                 det(X)^((ν−d−1)/2) exp(−tr(S⁻¹ X)/2)
f(X) = ───────────────────────────────────────────────────────
                   2^(νd/2) det(S)^(ν/2) Γ_d(ν/2)
```

Sum logarithms before applying the caller's exponent range. Form ν−j
and ν−d−1 exactly, including at degrees of freedom just above d−1.
The [tests](../../crates/numkit/tests/wishart.rs) compare against
[direct inverses and gamma products](../../crates/numkit/tests/wishart.txt)
at 330 and 450 decimal digits.

## Trace from integer minors

The [implementation](../../crates/numkit/src/math/distributions/multivariate/wishart.rs)
uses the [same elimination](multivariate-normal.md#density) as the
multivariate normal density. Clear denominators independently, setting
A = Qₛ S and B = Qₓ X. Compute the determinant and first derivative
of A + tB at t = 0. By the determinant derivative identity,

```text
tr(S⁻¹ X) = (Qₛ / Qₓ) det′(A+tB)|ₜ₌₀ / det(A).
```

If a Bareiss update is p u = a b − v w, differentiate it as

```text
p u′ = a′ b + a b′ − v′ w − v w′ − p′ u.
```

Both divisions by the previous pivot p are exact because each minor is
a polynomial in t with integer coefficients. Positive pivots establish
positive definiteness for S, and a separate elimination checks X. The
two determinants and the trace ratio are exact before interval evaluation.
This takes cubic arithmetic work and quadratic matrix storage.

## Limits

- Supply square matrices of positive order d and finite degrees of freedom ν > d−1.
  The [integer lift](multivariate-normal.md#resource-limits-and-tests)
  uses the supplied exponents and matrix dimension to check intermediate
  widths. A derivative of a minor of order k has at most k times as
  many products as the minor itself. The wider of the two lifts covers
  each product even when X and S use different scales. Both triangles
  must match exactly. Malformed inputs and singular or indefinite
  matrices give NaN with `INVALID_OPERATION`. There is no extension to
  a singular boundary here.
- Density methods refine outward bounds on the log and, when requested,
  its exponential. Size limits and arithmetic exhaustion give NaN with
  `INSUFFICIENT_STORAGE`.
