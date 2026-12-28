# Weibull probabilities on measurements

[`weibull_cdf_at` and `weibull_sf_at`](../../crates/numkit/src/real/sets/distributions/weibull.rs)
take exact positive finite decimal shape k and scale λ. The argument x
is measured. Precision p is 1 through 4,096 significant digits. Empty
measurements remain empty after validating these parameters.

## Hazard and support

For x ≤ 0 the CDF is zero and strict survival is one. A measurement
crossing zero still has full domain coverage. For positive x define

```text
u = k (ln x − ln λ)
h = exp(u) = (x/λ)^k
S(x) = exp(−h)
F(x) = 1 − S(x).
```

Both u and h increase with x. F increases and S decreases. Form directed
bounds on u from opposite logarithm bounds using certified logarithms,
except at x = λ where u is exactly zero. This avoids overflow or
underflow in a ratio. A large k amplifies cancellation near λ. Allow
p + 48 + min(512, max(0, adjusted(k))) digits for u. If a bound on the
final multiplication overflows, its direction still locates it relative
to the window below. Other arithmetic or certification errors propagate.

Compute h only for u in [−1024, 8]. In particular, do not form an
overflowing exponential when the final survival probability is tiny.
For u above 8, use the limiting probabilities 1 and 0 on one side and
the bounds at 8 on the other. For u below −1024, use the analogous
bounds at −1024 and the limits 0 and 1. Apply this to each relevant
endpoint of the measurement. Intervals spanning both limits can give
[0, 1]. Increasing precision cannot remove uncertainty from these
fixed limits.

## Direct small tails

Always compute S directly. For h > 1/2 the CDF is bounded away from
zero, so subtract the working enclosure of S from one. Otherwise use

```text
F(x) = exp(−h) Σ(j ≥ 1) h^j/j!.
```

If j ≥ 2 is the first omitted index, successive terms have ratio at
most h/(j+1) ≤ 1/6. Twice the first omitted upper bound covers the
remainder. Evaluate each distinct hazard endpoint with w = p + 24
working digits. Stop when the omitted term is smaller than the
leading term by at least w decimal orders, or at index 4w + 8, using
the same proven remainder in either case. Bounds need not be adjacent.

## Checks

The [tests](../../crates/numkit/tests/real/weibull.rs) cover the
[scalar reference table](../../crates/numkit/tests/closed_distributions.txt),
including k = 10¹⁰⁰ and x/λ = 1 + 10⁻¹⁰⁰, the exponential law at the
series boundary, both signs of log-hazard overflow, common rescaling,
nonpositive support and mixed measurements.

Run `cargo test --locked --features alloc --test real weibull::`.

## Inverse CDF and inverse survival

[`weibull_inv_at` and `weibull_isf_at`](../../crates/numkit/src/real/sets/distributions/weibull/inverse.rs)
use the same parameter and precision limits. For real-valued results
the inverse CDF has domain [0, 1) and inverse survival has domain
(0, 1]. CDF probability zero and survival probability one both map
to zero. A set intersecting the domain and reaching the open end
gives a partial ray unbounded above. Crossing only the closed end
gives a bounded partial image. Contact solely at the excluded end
is undefined.

The [probability helper](../../crates/numkit/src/real/sets/distributions/quantiles.rs) checks
original intervals and ball endpoints. Both zero and one are exactly
representable. A negative downward endpoint proves strict negativity,
and an upward endpoint above one proves strict excess. Exact boundary
contact requires agreement in both directions. For an interior point
retain the smaller probability directly. A ball complement uses the
original center and signed offset, with the `DecimalSum` span limit
when all three terms are needed.

Given p = F(x) and q = S(x), evaluate

```text
h = −ln q                    when q is the smaller probability
h = 2 atanh(p / (2 − p))     when p is the smaller probability
x = exp(ln λ + (ln h)/k).
```

The second identity follows from (1+r)/(1−r) = 1/(1−p) at
r = p/(2−p) ≤ 1/3. It avoids forming a near-unit complement.
Use the [odd series](../../crates/numkit/src/real/series.rs) with an outward bound of twice
the first omitted magnitude. The ratio of successive terms is at
most 1/4 even allowing a rounded argument up to 1/2.

For requested precision d let n = d + 48 + min(512, max(0, −adjusted(k))).
Work at w = n + ceil(n/2) digits, with at most 4w + 9 metered terms
per endpoint. This allows extra digits for a small shape and for the
absolute truncation test. A positive probability or hazard whose
lower bound touches zero gives `RealError::Unresolved`. A finite
quantile can underflow to an interval with zero lower bound. Arithmetic
and certification errors, including unrepresentable finite upper bounds,
propagate.

The [inverse tests](../../crates/numkit/tests/real/weibull_inverse.rs) cover both endpoints,
probabilities within 10⁻¹²⁰ of one, all nine scalar inverse references,
the exponential law, overflow and underflow. Run
`cargo test --locked --features alloc --test real weibull_inverse::`.
