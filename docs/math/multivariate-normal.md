# Multivariate normal density and moments

With `special`, use `Context::multivariate_normal_pdf` or
`Context::multivariate_normal_log_pdf`. Supply the point, mean and
full covariance matrix as decimal slices. Store the matrix in row-major
order. For example, the covariance of two coordinates with variances
4 and 2 and covariance 1 is supplied as [4, 1, 1, 2].

The [implementation](../../crates/numkit/src/math/distributions/multivariate.rs)
requires a symmetric positive definite covariance for all three methods.
It tests symmetry and the signs of leading principal minors exactly.
Singular laws have no joint density with respect to full-dimensional
Lebesgue measure and are outside this API, including for moments.

## Density

Let z = x−μ and let Σ denote the covariance matrix in d dimensions.

```text
q = zᵀΣ⁻¹z
log f(x) = −(d ln(2π) + ln det Σ + q) / 2
```

Multiply every input by Q, a common power of ten that makes every
entry integral. Apply symmetric fraction-free elimination to

```text
B = [ QΣ   Qz ]
    [ Qzᵀ   0 ]
```

After d pivots the last pivot Δ is det(QΣ) and the bottom-right entry
is det B. By the Schur complement identity,

```text
det Σ = Δ / Qᵈ
q = −det B / (Q Δ).
```

Each Bareiss step forms the difference of two products and divides by
the previous pivot. The bordered-minor identity makes the division
exact. This keeps the determinant and distance as exact ratios through
the elimination, including for nearly singular inputs. No inverse or
rounded factor is needed.

The density calculation takes logarithms before applying the user's
exponent range. A very small probability density can therefore underflow
while its log remains representable. Evaluate the log on outward
bounds and refine until the destination value and flags are decided.
For density, include exponentiation in the same enclosure.

## Raw moments

`Context::multivariate_normal_moment(mean, covariance, orders)` computes
the expected product of powers with one nonnegative exponent per
coordinate. For example, orders [1, 1] give μ₀ μ₁ + Σ₀₁.
For a nonzero index k, select i with kᵢ > 0 and write b = k − eᵢ.
Gaussian integration by parts gives

```text
M(0) = 1
M(k) = μᵢ M(b) + Σⱼ bⱼ Σᵢⱼ M(b−eⱼ).
```

Only terms with bⱼ positive contribute. Store Q to the total degree
times each moment as an integer. A mean term multiplies by Qμᵢ and
a covariance term multiplies by bⱼ Q²Σᵢⱼ. The method removes the
common decimal scale at the end and rounds the result once.

## Resource limits and tests

- Use any positive number of coordinates with a square covariance.
  Before expanding Q, bound the integer widths from the supplied
  digits and exponents. Zero cohorts do not affect the scale. Let w
  be the maximum width of Q and a lifted entry. Let k = d + 1 and
  let r be the number of decimal digits of k. A difference in the
  border takes at most w + 1 digits. Since k! ≤ k^k, every minor
  takes at most k(w + 1 + r) digits. Allow another r digits for
  [Wishart derivatives](wishart.md#trace-from-integer-minors) and check
  room for the sum of five products before elimination. Elimination
  uses cubic arithmetic work and quadratic matrix storage.
- For raw moments, check the mixed-radix table length ∏ᵢ(kᵢ+1) before
  allocating it. At total degree j the multiplicities add to j, and
  the lifted mean and covariance factors are smaller than 10^(2w).
  If the requested total degree m has h digits, induction bounds the
  table entries by 1 + m(2w + h) digits. The table can grow
  exponentially even when each individual order is small.
- Both paths check arithmetic width and probe allocation using these
  conservative bounds. A successful probe cannot guarantee that every
  later allocation will succeed. Widely separated exponents can require
  large dense integers even for a small matrix.
- Malformed dimensions, infinities, asymmetry or failed positive
  definiteness yield NaN with `INVALID_OPERATION`. Size and precision
  limits yield NaN with `INSUFFICIENT_STORAGE`. NaNs propagate by the
  usual context rules after dimension checks.

[Tests](../../crates/numkit/tests/multivariate_normal.rs) use
[direct linear solves](../../crates/numkit/tests/multivariate_normal.txt)
at 360 and 440 decimal digits, exact expansion of polynomials in
independent normals and an explicit near-cancellation case.
