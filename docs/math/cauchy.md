# Cauchy distribution

With `special`, the [Decimal methods](../../crates/numkit/src/math/cauchy.rs)
take the variate or probability first, followed by the location μ and
scale s. The location is the median. The scale is half the interquartile
range. A Cauchy distribution has no finite mean or variance.

| Method | Result |
| --- | --- |
| `cauchy_pdf(x, μ, s)` | s / (π ((x−μ)² + s²)) |
| `cauchy_cdf(x, μ, s)` | P(X ≤ x) |
| `cauchy_sf(x, μ, s)` | P(X > x) |
| `cauchy_inv(p, μ, s)` | Lower quantile |
| `cauchy_isf(q, μ, s)` | Inverse survival probability |

The location and scale must be finite with s > 0. Probabilities must
lie in [0, 1]. Violations signal `INVALID_OPERATION`. NaNs follow the
context propagation rules. At negative infinity the density and CDF
are zero and survival is one. At positive infinity the density and
survival are zero and the CDF is one. The lower quantile maps zero to
negative infinity and one to positive infinity. Inverse survival reverses
the endpoints. Infinite quantile endpoints raise `DIVISION_BY_ZERO`.

For μ = 3 and s = 2 the first and third quartiles are 1 and 5.
The median and quartiles are evaluated directly before rounding.

## Small tails and cancellation

Compute d = x − μ exactly. The [half-turn methods](half-turn.md)
give the two tails directly as `atan2_pi(s, −d)` and `atan2_pi(s, d)`.
For example, at x = 10²⁰⁰⁰ the standard Cauchy CDF rounds to one at
32 digits, while the survival function still yields about
3.1831 × 10⁻²⁰⁰¹. Pass the small upper probability to `cauchy_isf`.

For either inverse, take the smaller probability r by exact subtraction
when needed. The magnitude of the displacement from μ is s / tan(πr)
for r < 1/4 and s tan(π(1/2 − r)) for r > 1/4. These forms keep the
tangent argument between zero and a quarter turn. For r = 1/4 the
magnitude is exactly s.

The density uses directed sums of squares, [π/2 bounds](constants.md)
and directed division. The inverse evaluates the tangent at both directed
roundings, reverses the bounds for a reciprocal, and scales before
adding the location. Density and inverse start with 48 extra digits.
They refine until both endpoints give the same result and flags.
Storage failures return a quiet NaN with `INSUFFICIENT_STORAGE`.

The [tests](../../crates/numkit/tests/cauchy_distribution.rs) compare
[mpmath references](../../tools/cauchy_distribution.py) generated at
220 and 300 digits. They also check translation by 10⁵⁰⁰, an upper
probability of 10⁻¹²⁰⁰⁰, and cancellation near the median and quartiles.
