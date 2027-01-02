# Regularized gamma probabilities for measurements

Use [`gamma_p_at` and `gamma_q_at`](../../crates/numkit/src/real/sets/gamma.rs) on a `RealSet`
to enclose the lower and upper probabilities for integer shapes n from
1 to 64 at 1 through 4,096 significant digits. The methods operate on
the nonnegative part of an interval or ball. Empty inputs remain empty.
A wholly negative set is undefined. A set crossing zero has a bounded
partial image, including a singleton when only zero belongs to the domain.

## Endpoint selection

Coverage uses the original measurement. A ball contains negative
points exactly when its center is less than its radius. Exact membership
of zero distinguishes partial coverage from an undefined image.
For a partial input, clip the negative endpoint to zero before rounding.
A ball then needs only its upper endpoint, formed by directed addition.
An overflow on the discarded side cannot hide a representable valid
image. Round the remaining endpoints outward with 16 guard digits.
The density is nonnegative, so P increases and Q decreases. Use the
left endpoint for a lower bound on P and an upper bound on Q, and
the right endpoint for the opposite bounds.

## Directed evaluation

At x = 0 the probabilities are exactly zero and one, respectively.
At positive x use the finite integer-shape identity

```text
Q(n,x) = exp(−x) Σ(j = 0..n−1) x^j/j!.
```

Evaluate the sum by Horner's rule using only positive products,
quotients and sums. The exponential uses `Context::exp_certified`
in the same direction. For x > n form P as one minus the opposite
directed bound on Q. For x ≤ n use the positive series directly,

```text
P(n,x) = exp(−x) Σ(j = n..∞) x^j/j!.
```

For j ≥ 2n every subsequent term ratio is at most x/(j+1) < 1/2.
The omitted tail starting at j lies between zero and twice term j.
Apply this bound when the term falls below the working digits of the
sum, underflows, or reaches j = 2n + 4w at working precision w. The
largest allowed j is 16,576. Either rounding direction can stop at
a different index. Exponential certification has a separate limit of
100,000 working places.

For x ≥ 10¹⁹ avoid the polynomial entirely. Since 2^j ≤ 2^(n−1) for
each j < n, bounding the sum by 2^(n−1) exp(x/2) gives

```text
Q(n,x) ≤ 2^(n−1) exp(−x/2) < 10^19 exp(−5 × 10^18).
```

Using exp(3) > 10, this bound is below 10^(−1.6 × 10^18), smaller than
the least positive working decimal. Enclose Q between zero and its
positive neighbor, and P between one and its predecessor.

Intersect probability bounds with [0, 1] and round outward to the
requested grid. Results need not be adjacent. The methods propagate
certification failures and measurement arithmetic limits. They do
not cover noninteger shapes or lazy `Real` expressions.

## Half-integer shapes

Use [`gamma_p_half_at(n, p)` and `gamma_q_half_at(n, p)`](../../crates/numkit/src/real/sets/gamma/half.rs)
for shape s = n + 1/2. The index n ranges from 0 through 63, so n = 0
uses shape 1/2. The shared domain check clips negative inputs before
rounding. The valid portion must lie within [0, 64]. A representable
endpoint above 64 gives `RealError::Limit`. Arithmetic errors forming
a valid bound propagate. Request 1 to 256 significant digits.

At x = 0 the probabilities are exactly zero and one. For x > 0 write

```text
t₀ = 2√x exp(−x)/√π
tⱼ₊₁ = tⱼ x/(j + 3/2)
Q(n+1/2, x) = erfc(√x) + Σ(0 ≤ j < n) tⱼ
P(n+1/2, x) = Σ(j ≥ n) tⱼ.
```

The substitution t = u² in the density gives Q(1/2, x) = erfc(√x).
Integration by parts adds tⱼ when the shape increases from j + 1/2
to j + 3/2. P tends to zero as the shape grows at fixed x, since
P(s, x) ≤ xˢ/Γ(s+1) by bounding exp(−t) by one in the integral.
The recurrence therefore gives a positive series for P at every x
in the supported range. Neither tail needs subtraction of the other.

Evaluate with directed intervals at w = p + 16 digits, using the
existing certified exponential and a Machin series for π. The
[complementary error function](../../crates/numkit/src/real/erf.rs) uses 72 additional digits
to guard cancellation at √x = 8. For P, once j ≥ 127, all subsequent
ratios are at most 64/128.5 < 1/2. Add [0, 2 sup(tⱼ)] for the
remainder beginning with the first omitted term j. Stop when that
term is small compared with the sum, underflow occurs or j reaches
127 + 4w, at most 1,215. The tail bound holds for every such stop.

The [independent generator](../../tools/measured_gamma_half.mjs)
integrates the alternating exponential series with directed integer
arithmetic. The first term is xˢ/Γ(s+1), and subsequent absolute
ratios are x(s+j−1)/(j(s+j)). Integer square roots bound √(x/π).
The [tests](../../crates/numkit/tests/real/gamma_half.rs) check both tails against the
[reference bounds](../../crates/numkit/tests/real/gamma_half.txt), including Q(1/2, 64)
near 1.12 × 10⁻²⁹ and P(63.5, 10⁻¹²⁰) near 6.32 × 10⁻⁷⁷⁰⁹.

```sh
node tools/measured_gamma_half.mjs > crates/numkit/tests/real/gamma_half.txt
cargo test --locked --features real,solve --test real -- gamma_half:: gamma:: poisson::
```

## Gamma probabilities with a fixed scale

[`gamma_cdf_at` and `gamma_sf_at`](../../crates/numkit/src/real/sets/gamma/distribution.rs)
accept a measured argument x, fixed positive finite decimal shape a and
scale θ, and a precision in significant digits. The scale is the divisor,
consistent with the [scalar gamma law](../../crates/numkit/src/math/incomplete_gamma/distribution.rs).
Nonpositive arguments give zero cumulative probability and one for strict
survival. A measurement crossing zero remains fully defined. An empty
measurement stays empty after parameter and precision validation.

For positive x the CDF is P(a, x/θ) and strict survival is Q(a, x/θ).
Recognize the supported shapes by exact decimal comparisons. In
particular, a nearly half-integral input cannot round to a supported
shape. Zero, negative or nonfinite parameters give a domain error.
Other shapes or work outside the limits give a limit error.

| Shape | Precision | Argument limit |
| --- | --- | --- |
| Integer 1 through 64 | 1 through 4,096 | Integer gamma kernel limits |
| n + 1/2 for n from 0 through 63 | 1 through 256 | Outward upper bound on x/θ ≤ 64 |

Clip negative extent before rounding to the working precision of p + 16
digits, then divide outward by θ. Directed division retains a positive
upper bound even when the lower result underflows to zero. The half-step
test on the scaled upper endpoint can conservatively reject a measurement
near the limit. Unrepresentable measurement bounds, scaling failures and
gamma certification errors propagate. The bounds need not be adjacent.

The [tests](../../crates/numkit/tests/real/gamma_distribution.rs) compare both tails against six
[scalar reference pairs](../../crates/numkit/tests/gamma_distribution.txt) and all
24 [integrated half-integer pairs](../../crates/numkit/tests/real/gamma_half.txt) at scale 3.125.
They check the exponential law at shape one and agreement with chi-square
at scale two on the common domain. Both laws use the same scaling and
tail dispatch. Chi-square keeps its existing limits below.

Run `cargo test --locked --features real,solve --test real -- gamma_distribution:: chi_square::`.

### Densities at integer shapes

[`gamma_pdf_at`](../../crates/numkit/src/real/sets/gamma/distribution.rs) accepts integer shapes
from 1 through 64 and a positive finite scale θ. Use `chi_square_pdf_at`
for even degrees of freedom from 2 through 128, equivalent to shape
df/2 and scale two. Both methods allow 1 through 4,096 significant digits.
Negative arguments contribute zero. At zero the density is 1/θ for
shape one and zero for larger integer shapes. A measurement extending
across zero includes both the exterior zero and the value at zero.

For shape k+1 and u = x/θ the density is the Poisson mass at k with
rate u divided by θ. Apply the [mass envelope](../../crates/numkit/src/real/sets/gamma/mass.rs)
on outward bounds for u, including the mode at u = k if present.
Use 36 guard digits. For θ ≥ 1 divide after the mass calculation.
For θ < 1 divide the initial exponential factor by θ before the
remaining products so a tiny tail can become representable.

In the latter case for 10^18 ≤ u < 10^19, form exp(−u/8) at the exact
eighth of the working argument. This exponential stays normal in the
full context exponent range. Apply the scale division and the k factors
u/j, then multiply by the exponential seven more times. For u ≥ 10^19
the density is bounded by 2^63 exp(−u/2)/θ. Even with the smallest
positive scale, 1/θ ≤ 10^(MAX_EXPONENT + MAX_PRECISION), so this is
below the smallest positive working decimal. Enclose it between zero
and that decimal. Working overflow gives `RealError::Limit`. Scaling
and measurement arithmetic can also fail if an intermediate argument
cannot be enclosed by finite bounds.

The [tests](../../crates/numkit/tests/real/gamma_distribution.rs) include scalar density
references, all 64 even chi-square degrees, a shape-one endpoint and
two cases where scaling recovers a representable far-tail density.

```sh
cargo test --locked -p numkit --features real,solve --test real -- gamma_distribution:: poisson::
```

### Densities at half-integer shapes

The same [density methods](../../crates/numkit/src/real/sets/gamma/distribution.rs) support
Gamma shape n + 1/2 for n = 0 through 63 and chi-square degrees
2n + 1. Use 1 through 256 significant digits. The chi-square density
uses scale θ = 2. All negative arguments give zero. For n ≥ 1 the
density at zero is also zero.

At n = 0 the density tends to infinity from the positive side.
The [implementation](../../crates/numkit/src/real/sets/gamma/distribution/half_density.rs)
classifies zero on the original measurement. For a and b positive,
the singular cases are

| Measurement | Result |
| --- | --- |
| Zero alone | `Undefined` |
| [−a, 0] | `Partial(Bounded([0, 0]))` |
| [0, b] | `Partial(AtLeast(lower))` with a lower bound at b |
| [−a, b] | `Partial(AtLeast(0))`, enclosing zero and the positive ray |

An interval or singleton ball retains its original endpoints. Other
balls project outward at p + 44 digits. When a strictly positive
lower endpoint rounds down to zero, double the precision of the
projection and retry from the original ball. If the endpoint still
vanishes at 8192 digits, return `RealError::Unresolved`.

For x > 0 set u = x/θ, h = n−1/2. The density f satisfies

```text
ln f(x) = h (ln x − ln θ) − u − ln Γ(n+1/2) − ln θ,
Γ(n+1/2) = √π ∏_{j=1..n} (j−1/2).
```

Form ln x − ln θ separately so a positive u rounding down to zero
can still be used. Include the scale in the logarithm before
exponentiation to preserve representable far-tail densities. The
logarithmic derivative is (h−u)/x. In addition to both endpoints,
include the value at u = h if h > 0 and the outward bounds for u
contain it. At n = 0 the density is decreasing for positive x.

For u ≥ 10¹⁹ use 63 ln u ≤ u/10. This holds at the cutoff and the
right side grows faster thereafter. The half-integer gamma factor
is always above 1/2, with its smallest value at n = 1. Consequently
f(x) ≤ 2 exp(−0.9u)/θ. Even the largest possible reciprocal scale
cannot bring this onto the working grid. As for integer shapes, use
zero and the smallest positive working decimal as bounds.

Arithmetic uses w = p + 44 digits. The Machin series for π permits
8w + 18 terms. Each certified logarithm and exponential allows
1024 working places. Failed certification and unrepresentable
finite values can give `RealError::Limit`.

The [tests](../../crates/numkit/tests/real/half_density.rs) compare every odd degree through
127 with [Arb](../../tools/half_density.py), cover the interior
maximum and both contacts at zero, and check two densities restored
by tiny scales. From the workspace root with python-flint 0.9, run

```sh
python3 tools/half_density.py | diff -u crates/numkit/tests/real/half_density.txt -
cargo test --locked -p numkit --features real,solve --test real -- half_density:: gamma_distribution::
```

## Chi-square probabilities for measured arguments

Use [`chi_square_cdf_at(df, p)` and `chi_square_sf_at(df, p)`](../../crates/numkit/src/real/sets/gamma/chi_square.rs)
with 1 through 128 integer degrees of freedom and 1 through 256 digits.
The measured argument x may be negative. Every x ≤ 0 has CDF zero
and strict survival one, following the [scalar distribution](../../crates/numkit/src/math/incomplete_gamma/distribution.rs).
An interval crossing zero gives a fully defined image because all its
nonpositive arguments contribute the same endpoints as zero. Empty
measurements remain empty.

For x > 0, χ² with ν degrees of freedom is a gamma law with shape
ν/2 and scale 2. The CDF is P(ν/2, x/2) and the strict survival
probability is Q(ν/2, x/2). Even ν uses the integer-shape methods.
Odd ν uses the half-integer methods with index (ν−1)/2. Each tail
is evaluated directly. The bounds need not be adjacent on the final grid.

Both parities use the same positive argument limit of 128. Check the
upper bound before halving, then divide the interval outward at p + 16
digits. Underflow may give a zero lower bound and positive upper bound
for a tiny positive argument. The two directed bounds retain that
uncertainty. An unrepresentable measurement bound or an arithmetic
failure propagates as an error. The method returns a set image and
does not expose a scalar status flag.

The [tests](../../crates/numkit/tests/real/chi_square.rs) compare 46 pairs from the two density
integrals above and three scale-two rows of [mpmath references](../../crates/numkit/tests/gamma_distribution.txt)
generated by [the scalar distribution tool](../../tools/gamma_distribution.py).
They check contact at zero from both sides, subnormal halving, and
the argument limit at ν = 1, 2, 127 and 128.

```sh
cargo test --locked --features real,solve --test real chi_square::
```

## Poisson probabilities for measured rates

For an integer count k from 0 to 63 and a nonnegative mean λ, the
Poisson mass at j is exp(−λ) λ^j/j!. Summing from 0 through k gives
the upper gamma identity above.

| Method | Event | Direct probability | As the rate increases |
| --- | --- | --- | --- |
| `poisson_cdf_at(k, p)` | X ≤ k | Q(k+1, λ) | Decreases |
| `poisson_sf_at(k, p)` | X > k | P(k+1, λ) | Increases |

The strict survival probability uses the direct lower gamma series
for small λ. For λ = 10⁻¹²⁰ and k = 63 the survival probability is
about 7.88 × 10⁻⁷⁷⁷⁰, even though a rounded CDF can equal 1. At λ = 0
the probability mass lies entirely at zero. Both methods share the
gamma domain rules for measurements, the 4,096-digit precision ceiling
and the same arithmetic and certification limits.

Use [`poisson_pmf_at(k, p)`](../../crates/numkit/src/real/sets/gamma/mass.rs) to enclose the mass
at k directly. It shares the same count and precision limits and clips
the rate measurement to nonnegative values before rounding. At λ = 0
the mass is one for k = 0 and zero otherwise. At positive rates the
derivative has the sign of k − λ. Thus the minimum occurs at an endpoint
and the maximum at the rate closest to k, possibly in the interior.

Evaluate with 36 guard digits, multiplying by λ/j at each step from
j = 1 through k. For λ below 10^18 start from exp(−λ). From 10^18 up
to 10^19 halve the working endpoint exactly, start from exp(−λ/2)
and multiply by that factor once more at the end. This preserves masses
that can still be represented when exp(−λ) alone underflows. For example
at λ = 2,302,585,092,994,046,200 the exponential has adjusted decimal
exponent −1,000,000,000,000,000,225, while the mass for k = 63 has
exponent −999,999,999,999,999,155.

At λ ≥ 10^19 the mass is at most Q(k+1, λ) ≤ 2^k exp(−λ/2), below
the smallest positive working decimal under the full context exponent
range even at 4,132 working digits. Use zero and that least positive
decimal as directed bounds. Round the result outward again at p digits.
Exponential certification failure gives `RealError::Limit` and endpoint
arithmetic errors propagate.

The [Poisson checks](../../crates/numkit/tests/real/poisson.rs) sum individual masses at 130
digits for every supported k at λ = 2. They also compare with the
[mpmath references](../../crates/numkit/tests/poisson_distribution.txt) from
the [scalar test generator](../../tools/poisson_distribution.py).

```sh
cargo test --locked --features real,solve --test real poisson::
```

### Measured Poisson quantiles

The [count methods](../../crates/numkit/src/real/sets/beta/poisson.rs) take a fixed finite
nonnegative rate λ and measured probability levels. They return an
interval with exact integer endpoints, or a partial ray if valid levels
give arbitrarily large counts. At positive rates use

- `p.poisson_inv(&rate)` for the least k ≥ 0 with Pr(X ≤ k) ≥ p on [0,1).
- `q.poisson_isf(&rate)` for the least k ≥ 0 with Pr(X > k) ≤ q on (0,1].

Touching only the excluded endpoint gives an undefined image. Reaching
it from the interior gives a partial ray. At λ = 0 both methods give zero
throughout [0,1]. Empty, undefined and clipped measurements follow the
[probability-domain conventions](BETA.md).

Compute both the level and its complement directly from the original
endpoint. An upward bound of zero identifies an exact zero coordinate,
including when the downward bound alone could underflow. Compare on
the smaller level by interchanging CDF and survival as needed. For
example, accept a CDF trial only when its lower bound reaches the upper
bound on the level. Discard the trial only when its upper bound is
strictly below the lower bound on the level.

Binary search uses at most seven trials per endpoint per pass. Retry
ambiguous comparisons at 32, 80 and 160 significant digits, then return
`RealError::Unresolved` on continuing overlap. A proven finite count
above 63 gives `RealError::Limit`. The forward probability limits and
the decimal sum span for ball endpoints also apply.

The [tests](../../crates/numkit/tests/real/poisson_inverse.rs) use separate mass sums for all
64 counts at λ = 2 and exercise close jumps, tiny tails, open endpoints,
underflow and ambiguous comparisons.

```sh
cargo test --locked --features real,solve --test real poisson_inverse::
```

## Independent evidence

The [generator](../../tools/measured_gamma.mjs) integrates the density
t^(n−1) exp(−t)/(n−1)! by expanding the exponential. The first absolute
term is x^n/n! and the ratio from term j−1 to term j is
x(n+j−1)/(j(n+j)). Both ends of every term use directed integer
division. Once the terms decrease, the first omitted term bounds the
remaining alternating sum. Subtract the resulting bounds from one to
obtain the complementary [reference intervals](../../crates/numkit/tests/real/gamma.txt).

The [tests](../../crates/numkit/tests/real/gamma.rs) compare both tails at 7, 34 and 68 digits,
including points on either side of the series cutoff, x = 1,000 and
P(64, 10⁻¹²⁰) near 7.88 × 10⁻⁷⁷⁷⁰. They also check signed domains,
intervals and balls, extreme arguments and parameter limits.

```sh
node tools/measured_gamma.mjs > crates/numkit/tests/real/gamma.txt
cargo test --locked --features real,solve --test real gamma::
```

## Inverse probabilities

The [inverse methods](../../crates/numkit/src/real/sets/gamma/inverse.rs) support shapes 1 through
64 and 1 through 34 output digits. The increasing `gamma_p_inv_at`
accepts probabilities in [0, 1). The decreasing `gamma_q_inv_at` accepts
(0, 1]. Both return zero at the closed endpoint.

An empty measurement remains empty. A set meeting only the open endpoint
is undefined. Reaching the open endpoint from inside the domain gives a
partial ray with a finite lower bound and no finite upper bound. Crossing
only the closed endpoint gives a bounded partial image. For balls use
exact membership and the original center and radius. When a ball meets
1, rounding c − r down and c + r up distinguishes contact from crossing
because 1 is exactly representable.

Evaluate only the clipped endpoints. An endpoint strictly between zero
and one must be at least 10⁻¹⁰⁰⁰ from either boundary. This restriction
applies to evaluated endpoints, so a range may still extend to the
closed or open boundary. Use the smaller probability t and its matching
forward function. At a ball endpoint form the complement 1 − c ∓ r
with `DecimalSum` before rounding, subject to the accumulator's span
limit. Check the downward bound against the exactly representable cutoff.
For a lower quantile bound round a lower-tail target down and an upper-tail
target up. Reverse both choices for an upper quantile bound.

### Initial bounds

Let k be minus the adjusted exponent of the rounded target t, so
10^(−k) ≤ t < 10^(1−k) and 1 ≤ k ≤ 1,000. The lower root bound is zero.

- For Q use H = 2(n + 3k). Then Q(n,H) ≤ 2^(n−1) exp(−n−3k) < 10^(−k)
  by the upper-tail inequality above, exp(1) > 2 and exp(3) > 10.
- For P try H = 3n × 10^ceil((1−k)/n). If H ≤ 1, the first positive
  term gives P(n,H) ≥ H^n/(3 × n!) ≥ (H/(3n))^n ≥ t. Otherwise use
  H = 2n since Q(n,2n) ≤ (2/exp(1))^n / 2 < 1/2.

Thus H never exceeds 6,128 and the exponent calculation is bounded.
These inequalities establish a starting bracket independently of any
subsequent convergence test.

### Refinement and limits

For a trial x, prove x ≤ root by bounding P(n,x) from above or Q(n,x)
from below. The opposite directions prove x ≥ root. On an inconclusive
midpoint, accept the two inner quarter probes only when both comparisons
prove a bracket. A missing interior point, indecisive quarter probes or
exhaustion returns `RealError::Unresolved`.

Use w = p + 16 working digits for p requested digits. Stop after at most
4w iterations per endpoint, at most 200. Each iteration uses at most
four directed probability evaluations. Each exponential has a separate
256-place certification cap. A failed certification returns
`RealError::Limit`. The positive series has at most 2n + 4w ≤ 328 terms.
The forward methods retain their original exponential budget.
These caps bound the work without promising convergence.

A successful finite interior solve requires positive bracket endpoints
and an upward width whose adjusted exponent is less than that of the
lower endpoint minus (p + 4). Round the resulting image outward.
The [inverse tests](../../crates/numkit/tests/real/gamma.rs) invert independent density integral
intervals, check the exponential quantile at the probability cutoff,
and cover endpoint-only, unbounded and out-of-window measurements.

### Half-integer Gamma and odd chi-square inversion

For s = n + 1/2 with 0 ≤ n ≤ 63, the
[half-integer solver](../../crates/numkit/src/real/sets/gamma/inverse/half.rs) brackets the
unit-scale root for the smaller tail t. Let a = adjusted(t), so
10^a ≤ t < 10^(a+1) and −1000 ≤ a ≤ −1.

The integral of u^(s−1) from 0 to x is x^s/s. Also,
1/2 ≤ Γ(s+1) ≤ 64^s by the product starting at Γ(3/2) = √π/2.
Consequently P(s,x) ≤ 2 x^s, and on [0,1] the bound exp(−u) ≥ 1/3
gives P(s,x) ≥ (x/64)^s / 3.

- For P take L = 10^floor((a−1)/s). This gives P(s,L) ≤ 2 × 10^(a−1).
  Try H = 64 × 10^ceil((a+2)/s). If H ≤ 1, then P(s,H) ≥ 10^(a+2)/3.
  Otherwise take H = 2s since the unit-scale mean s gives Q(s,2s) ≤ 1/2
  by Markov's inequality.
- For Q take L = 0.01 since P(s,L) ≤ 0.2. The exponential moment
  E[exp(X/2)] = 2^s gives Q(s,x) ≤ 2^64 exp(−x/2). Thus
  H = 2(64−3a) suffices, with H ≤ 6128.

At x ≤ 64 use the existing [half-integer sums](../../crates/numkit/src/real/sets/gamma/half.rs).
Larger inverse probes use the finite Q recurrence. Its initial term
is erfc(√x) = 2 Pr(Z > √(2x)) for standard normal Z. With the
[Mills ratio](../../crates/numkit/src/real/erf/normal.rs) M, this equals
√2 exp(−x) M(√(2x)) / √π. Use the continued fraction on the positive
argument without first forming a rounded normal tail. A request for
P at such a probe uses 1 − Q. The public forward half-integer methods
retain their x ≤ 64 unit-scale limit.

For the increasing residual R(x) = P(s,x) − t or t − Q(s,x), enclose
its derivative exp(−x) x^n / (√x Γ(s)) over the entire positive bracket
X. At an interior midpoint v intersect X with v − R(v) / R′(X). The
mean value theorem retains the root even if the sign at v is uncertain.
A nonpositive slope bound, stalled intersection or work exhaustion
gives `RealError::Unresolved`.

Use w = p + 16 digits and at most 4w steps with the same relative width
test as the integer path. Each step needs one probability evaluation,
using at most 128 + 4w terms for P or at most 63 recurrence terms
for Q. The continued fraction uses depths doubling from 8 up to
4w + 512. Interval exponentials use certified scalar bounds with
the 100,000-place ceiling. Rounded bounds need not be adjacent.

The [half-step tests](../../crates/numkit/tests/real/gamma_half_quantiles.rs) compare twelve
[brackets](../../crates/numkit/tests/real/gamma_half_quantiles.txt) from independent
[Arb bisection](../../tools/gamma_half_quantiles.py), including
both sides of the switch at x = 64 and both tails at 10⁻¹⁰⁰⁰.
Reproduce with python-flint 0.9 and run with

```sh
python3 tools/gamma_half_quantiles.py | diff -u crates/numkit/tests/real/gamma_half_quantiles.txt -
cargo test --locked --features real,solve --test real gamma_half_quantiles::
```

### Scaled Gamma and chi-square quantiles

For fixed positive finite decimal scale θ and shape s = 1/2, 1, 3/2, …
through 64, [`gamma_inv_at` and `gamma_isf_at`](../../crates/numkit/src/real/sets/gamma/inverse/quantiles.rs)
enclose θ times the corresponding unit-scale quantile. Shape selection
uses exact decimal equality. For integer degrees of freedom ν from 1 through
128, use `chi_square_inv_at` and `chi_square_isf_at` with the equivalent
shape ν/2 and scale two.

Use the same support and probability checks as above, with 1 through 34 digits
and keep each interior endpoint at least 10⁻¹⁰⁰⁰ away from zero and one.
CDF probability zero and survival probability one give exactly zero.
A set reaching the open end from inside the domain gives a partial ray
unbounded above. Unsupported shapes give a limit error.
Nonpositive or nonfinite parameters give a domain error.

Positive scaling preserves the order of the proven bracket. Multiply
the working lower endpoint downward and the upper endpoint upward
directly at the requested precision. For an unbounded ray scale only
its finite lower endpoint. Underflow may give a zero lower bound.
Overflow of a finite bound gives an arithmetic error even when the
downward result would be finite.

The [tests](../../crates/numkit/tests/real/gamma_quantiles.rs) invert independent density
integrals at scale 3.125 and check the exponential median at scales
6 and 11, where rounding before scaling would widen opposite endpoints.
They cover even degrees of freedom, endpoint contact, the probability
cutoff, underflow and overflow.

Run `cargo test --locked --features real,solve --test real -- gamma_quantiles:: gamma::`.
