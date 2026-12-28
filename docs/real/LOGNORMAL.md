# Log-normal probabilities on measurements

[`lognormal_cdf_at` and `lognormal_sf_at`](../../crates/numkit/src/real/sets/distributions/lognormal.rs)
enclose Pr(X ≤ x) and Pr(X > x) when ln X has mean μ and standard deviation
σ under a normal law. Supply exact finite decimal parameters with σ > 0
and 1 through 4,096 significant digits. Invalid parameters give a domain
error. Empty measurements remain empty after these checks.

## Support and numerical uncertainty

Every real argument is valid. For x ≤ 0 the two probabilities are zero
and one. The [measurement helper](../../crates/numkit/src/real/sets/distributions.rs) replaces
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

## Measured density

[`lognormal_pdf_at`](../../crates/numkit/src/real/sets/distributions/lognormal/density.rs) takes
the same μ and σ, with 1 through 256 significant digits. For x ≤ 0
the density is zero. For x > 0 use

```text
z = (ln x − μ) / σ
c = ln σ + ln(2π)/2
ln f(x) = −z²/2 − ln x − c.
```

Combine the terms before exponentiation. The factor exp(−z²/2)
alone can underflow even when f is representable. The derivative of
ln f is (−σ − z)/(xσ). Hence the minimum on a positive interval is at
an endpoint. Include the maximum at z = −σ whenever endpoint bounds
allow it. Evaluate its logarithm σ²/2 − μ − c directly. This also
works if the abscissa exp(μ−σ²) is too small to represent. When a
measurement includes zero and positive values, zero is the lower bound.

Use directed arithmetic with
w = p + 48 + min(512, max(0, −adjusted(σ))) digits. Preserve positive
singleton ball centers even below the working grid. Project logarithm
inputs in [1/2, 2] outward to w digits to limit work near one. Other
ball projections and cancellation may widen the enclosure too. The π
budget is 8w + 18 series terms and each scalar ln or exp certification
has a 4,096-place limit. A work limit or overflow, including in the
standardized argument or peak, gives `RealError::Limit`.

To avoid squaring an enormous standardized argument, bound the density
directly for |z| ≥ 5 × 10⁹. Each positive Decimal is at least
10^(−MAX_EXPONENT − MAX_PRECISION), so −ln x − ln σ < 6.1 × 10¹⁸
using ln 10 < 3. The quadratic contributes at most −12.5 × 10¹⁸.
Consequently ln f < −6 × 10¹⁸, below the logarithm of the least
positive working value with exponent −MAX_EXPONENT − w + 1, w ≤ 816.
Use [0, nextPlus(0)] for that part. When an enclosure straddles
the cutoff, take its hull with the evaluation inside the window.

The [density tests](../../crates/numkit/tests/real/lognormal_pdf.rs) compare six scalar vectors
and twelve [Arb cases](../../crates/numkit/tests/real/lognormal_pdf.txt), including the scale
extremes, turns and recovery from Gaussian underflow. The
[generator](../../tools/lognormal_pdf.py) evaluates the Gaussian
separately with a wider exponent range. Reproduce with python-flint 0.9
and run the tests with

```sh
python3 tools/lognormal_pdf.py | diff -u crates/numkit/tests/real/lognormal_pdf.txt -
cargo test --locked --features alloc --test real lognormal_pdf::
```

## Standard normal limits

Use the [normal kernel](../../crates/numkit/src/real/erf/normal.rs) directly for each tail on
[−64, 64]. For z > 64, survival lies between zero and the upper bound
on survival at 64. The CDF lies between the lower bound on the CDF at
64 and one. For z < −64, the analogous inequalities hold with the two
tails exchanged. Apply these inequalities to the relevant endpoints
whenever a standardized enclosure extends outside the kernel interval.
No subtraction from a rounded CDF is needed to bound a small survival
probability. Far-tail bounds can remain coarse as precision increases.

## Checks

The [tests](../../crates/numkit/tests/real/lognormal.rs) include both tails in the
[scalar reference table](../../crates/numkit/tests/closed_distributions.txt),
including σ = 10⁻¹⁰⁰. They compare the normal boundary with consecutive
bounds from integration by parts, and exercise support contacts,
cancellation, extreme scales and invalid parameters.

Run `cargo test --locked --features alloc --test real lognormal::`.
