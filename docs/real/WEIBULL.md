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

## Measured density

[`weibull_pdf_at`](../../crates/numkit/src/real/sets/distributions/weibull/density.rs) takes the
same positive finite shape k and scale λ at 1 through 256 significant
digits. Negative x contribute zero. At x = 0, k > 1 gives zero and
k = 1 gives 1/λ. For k < 1 the pole has no finite value.

| Input when k < 1 | Image |
| --- | --- |
| Only zero | Undefined |
| Negative values and zero | Partial singleton zero |
| Zero through b > 0 | Partial ray from a lower bound on f(b) |
| Both signs | Partial ray from zero |

Classify the original interval or ball before projection. If rounding
introduces zero into a strictly positive ball, retry its bounds at
8,192 digits. Continued uncertainty gives `RealError::Unresolved`.
Keep positive singleton centers unchanged.

For x > 0 use the log hazard u above and evaluate

```text
ln f(x) = ln k − ln x + g(u)
g(u) = u − exp(u).
```

This permits a representable result even when exp(−exp(u)) underflows.
Enclose g by endpoints, including −1 when u spans zero. The derivative
of ln f with respect to ln x is k − 1 − k exp(u), so the density
decreases for k ≤ 1. When k > 1 it increases and then decreases,
with a maximum at exp(u) = q = (k−1)/k. Include that peak whenever
the endpoint bounds permit it. Its logarithm is
ln k − ln λ + q ln q − q. Evaluate q as (k−1)/k for k < 2 to retain
small differences, otherwise as 1 − 1/k.

The stored exponent alone does not account for coefficient digits.
For positive k and x let d = adjusted(k) − adjusted(x). Since
k < 10^(adjusted(k)+1) and x ≥ 10^adjusted(x), we have
ln k − ln x < (d+1) ln 10. Whenever the remote tail bound is needed,
require d ≤ 2.6 × 10¹⁸ so that (d+1) ln 10 < 6.1 × 10¹⁸.
A larger difference gives `RealError::Limit`. For u ≤ −10¹⁹
we have g(u) ≤ −10¹⁹. For u ≥ 50 use g(u) ≤ 50 − exp(50) < −10¹⁹
since e > 5/2. Thus ln f < −3.9 × 10¹⁸ outside that window, below
the log of the first positive grid value at exponent
−MAX_EXPONENT − w + 1 for w ≤ 816. Use [0, nextPlus(0)] there,
including it in the hull when a bound crosses a cutoff.

Use w = p + 48 + min(512, max(0, adjusted(k))) digits. Project
logarithm inputs near one outward to w digits, preserving u = 0
when x = λ. The interval ln and exp calls use certified scalar
kernels within the context’s precision and storage capacity. Overflow or
failed certification gives `RealError::Limit`. Cancellation near
the scale can widen the result.

The [density tests](../../crates/numkit/tests/real/weibull_pdf.rs) include five scalar checks
and twelve [Arb reference cases](../../crates/numkit/tests/real/weibull_pdf.txt), using
the [direct formula](../../tools/weibull_pdf.py) at endpoints and
interior modes. Reproduce with python-flint 0.9 and run with

```sh
python3 tools/weibull_pdf.py | diff -u crates/numkit/tests/real/weibull_pdf.txt -
cargo test --locked --features real,solve --test real weibull_pdf::
```

## Checks

The [tests](../../crates/numkit/tests/real/weibull.rs) cover the
[scalar reference table](../../crates/numkit/tests/closed_distributions.txt),
including k = 10¹⁰⁰ and x/λ = 1 + 10⁻¹⁰⁰, the exponential law at the
series boundary, both signs of log-hazard overflow, common rescaling,
nonpositive support and mixed measurements.

Run `cargo test --locked --features real,solve --test real weibull::`.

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
`cargo test --locked --features real,solve --test real weibull_inverse::`.
