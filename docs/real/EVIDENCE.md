# Evidence for real enclosures

[Issue #435](https://github.com/ericlagergren/numkit/issues/435) · V12, suite 1

For the exact rate 1/20, the balance `100 × exp(1/20)` enclosed to two
places gives [105.12, 105.13]. Those endpoints disagree in cents. At
three places [105.127, 105.128] determines **105.13** under half-even
rounding. With only three significant digits of working precision the
rounding probe returns `Ok(None)`.

For e^π − π^e, one decimal place proves positivity. An enclosure at 36
places determines **0.6815349144182235323019341634048124** in BID128.
The [tests](../../crates/numkit/tests/real/evidence.rs) use `Real::enclose` followed by
`Interval::try_round_to`. Monotonicity and agreement in value and zero
sign justify rounding the entire interval. These tests cover numerical
decisions only. They make no claim about exactness flags or quantum.

## What this suite checks

A successful point enclosure [l, u] must contain **both** endpoints of
its independent reference. The [tests](../../crates/numkit/tests/real/evidence.rs) check all 28
cases in both radices. Decimal widths must satisfy u − l ≤ 10⁻ᵈ for
d = 1, 2, 3, 16, 34, 36, 70 and 100. Binary widths must satisfy
u − l ≤ 2⁻ᵇ for b = 3, 53, 113 and 256. The binary tests compare the
reference and result endpoints as exact fractions to avoid rounding
the reference to the working precision.

The [public accuracy tests](../../crates/numkit/tests/real_absolute.rs)
bound exp(−1/3) with consecutive alternating partial sums evaluated
as exact rationals. They check containment and full width for automatic
enclosures and for completed one-unit refinement passes in both radices.
They also check that a paused pass preserves the previously certified
enclosure and that the result agrees with uninterrupted refinement.
The [Z3 proof](../../proofs/absolute_width.py) checks the interval
obligations assuming each completed enclosure contains the expression's
value. Upward subtraction certifies exact width, outward grid formatting
preserves containment when its own width passes, and intersecting a
completed enclosure with the prior bounds preserves containment and
tightens or retains the width.

The interval column refers to uncertain inputs. A dash means this suite
supplies no evidence for that input.

| Operation | Real points and domain | Intervals | Balls | Complex boxes | Cases and decisions |
| --- | --- | --- | --- | --- | --- |
| +, −, ×, ÷ | Exact finite inputs, nonzero divisor | — | — | — | −3/7, cancellation after adding 1 to 10⁵⁰, cent ties and offsets of ±10⁻²⁰ |
| Square root | Nonnegative, principal root | — | — | — | √2 and the surd (1 + √5)/2 |
| π, e | Constants | — | — | — | Both independently, also in the power difference |
| exp | Finite, result in range | — | — | — | −15, balance to `Fixed64<2>`, power difference to `Bid128` |
| ln | Positive | — | — | — | 1 + 10⁻²⁴ and π in the power difference |
| sin, cos | Radians | Extrema, long arcs | Sine peak and cosine crossing | — | sin(2³¹) after repeated halving, cos(−17/3) |
| tan | Cosine excludes zero | Poles, full periods | Split rays, narrow inputs | — | tan(1), tan(2) and an MPFR check just below π/2 |
| atan, asin, acos | Principal angles in radians | Endpoints and clipped domains | Exact domain tests | atan(−10⁸⁰), asin(−1 + 10⁻³⁶), acos(1 − 10⁻³⁶) |
| sinh, cosh, tanh | Finite, intermediates in range | Endpoints and cosh minimum | — | — | sinh(−17/3), cosh(10⁻¹²), tanh(15) |

All rounding checks here use half-even. Complex and special functions,
general series, root isolation, integration and matrices still need
separate reference suites. Polynomial ranges have exact checks below. Point samples cannot establish
containment across an uncertain set. These tests provide regression
evidence. Machine-checked proofs and comparisons of overall FLINT
coverage remain separate work.

## Polar angles

The [polar kernel](../../crates/numkit/src/real/series/inverse.rs) evaluates each nonzero corner
in the enclosing rectangle for (x, y). On the axes it uses signed zero,
±π/2 or ±π directly. Elsewhere it forms the angle

`a = atan(min(|x|, |y|) / max(|x|, |y|))`.

The ratio is at most one, even near a vertical axis. The bounded
arctangent series and its remainder estimate apply. When |y| exceeds
|x|, the magnitude of the polar angle is π/2 − a for positive x
or π/2 + a for negative x. Otherwise it is a for positive x or π − a
for negative x. Restore the sign of y. All endpoint operations round
outward. The lazy evaluator charges the terms of each series, including
the terms needed for π, against the same cooperative work budget as
both coordinates.

Every ray from the origin through a nonzero point of a closed rectangle
reaches an edge at the same angle. Away from the negative-axis cut
the derivatives along horizontal and vertical edges are −y/(x² + y²)
and x/(x² + y²). Each has constant sign on its edge. An edge containing
the origin has constant angle on each nonzero half. The corners thus
bound every direction unless the rectangle spans the cut. In that
case return one closed interval covering both limits −π and π.
Opposite signed zero endpoints of y also select both sides.

[Measured operations](../../crates/numkit/src/real/sets/trig.rs) check the original inputs for
zero membership before reporting a partial domain. When rounding alone
introduces the origin, retry at higher precision. A lazy point must
exclude the origin and resolve the side of the cut before evaluating.
An exact zero ordinate selects +π when x is negative. If the
ordinate may be strictly positive or strictly negative, the angle can
remain undecided at every precision.

The [tests](../../crates/numkit/tests/real/atan2.rs) compare 30 [Arb references](../../crates/numkit/tests/real/atan2.txt)
at 6 and 60 absolute places on lazy points and at 1, 16 and 70 working
digits on measurements. The first 24 references cover all nonzero
integer grid points in [−2, 2]². All 225 closed rectangles with grid
corners are checked for domain classification and containment of
these samples. Separate cases cover tangent balls, signed zeros,
underflow and budget exhaustion. Regenerate the fixture with the same
python-flint environment as the point suite.

```sh
python3 -B tools/real/atan2.py | diff - crates/numkit/tests/real/atan2.txt
cargo test --locked --features alloc --test real atan2::
```

## Bounds and failure modes

The [evaluator](../../crates/numkit/src/real/mod.rs) starts from exact inputs and uses outward
decimal interval operations. A square root whose argument straddles zero
can require refinement. A definitely negative argument fails. Precision
for `enclose(d)` starts at d + 16 significant digits and doubles as needed. Evaluation and destruction are
iterative, with no separate limit on nesting.

The [series implementation](../../crates/numkit/src/real/series.rs) reduces exp and both circular
and hyperbolic sine and cosine to
|x| ≤ 1/2 by repeated halving. Reconstruction uses squaring
and double-angle identities. Successive square roots reduce ln to
2 atanh((y − 1)/(y + 1)) with 1/2 ≤ y ≤ 3/2, followed by doubling.
Machin's identity gives π from arctangents of 1/5 and 1/239. The absolute
term ratio after reduction is at most 1/2. Twice a bound on the first
omitted term therefore covers the tail, including either component of
the complex exponential used for sin and cos. The odd and even terms
of the real exponential give sinh and cosh with the same tail bound.
For a [small input](#odd-remainders-at-small-arguments) the odd component
also has a one-sided remainder after factoring out the input.
For either pair, doubling maps (s, c) to (2sc, 2c² − 1). Divide only
after excluding zero from the denominator. The term limit is 4p + 8
at working precision p. The argument relies on the underlying decimal
interval kernels rounding outward through reduction and reconstruction.

The [reduction tests](../../crates/numkit/tests/real/reductions.rs) check a relative width of
10⁻³⁵ at 128 significant digits and check the observed reduction count
using internal instrumentation. All 22
enclosures contain both corresponding [Arb endpoints](../../crates/numkit/tests/real/reductions.txt).
Each row below reports steps and series terms per evaluation, including
the first omitted term. Here M = 999999999999999999.

| Expression | Halvings | Square roots | Terms |
| --- | ---: | ---: | ---: |
| exp(±2³²), sinh(±2³²), cosh(±2³²) | 33 | 0 | 75 |
| sin(±2³²), cos(±2³²), tan(±2³²) | 33 | 0 | 75 |
| exp(±2⁶⁰) | 61 | 0 | 75 |
| sin(±10⁴⁰), cos(±10⁴⁰), tan(±10⁴⁰) | 134 | 0 | 73 |
| ln(10^M) | 0 | 63 | 70 |
| ln(10^−M) | 0 | 62 | 104 |

Starting sin(±10⁴⁰) at 16 digits takes four passes through 128 digits
and 536 halvings. Large arguments can require more precision as doubling
amplifies enclosure width. For ln, each exact square root halves the
logarithm. Even (M + 10⁷) ln(10) / 2⁶³ is below 0.25, so 63 exact
steps suffice at the decimal exponent extremes. Directed rounding can
still stall at low precision.

Regenerate the fixtures with python-flint 0.9.0 and FLINT 3.6.0. The
[generator](../../tools/real/reductions.py) normalizes each 896-bit Arb ball by a
power of ten before extracting exact rational endpoints, so huge decimal
exponents do not require expanding the integer part.

```sh
python3 tools/real/reductions.py | diff -u crates/numkit/tests/real/reductions.txt -
cargo test --locked --features alloc --test real reductions::outward_arb_references -- --nocapture
```

The [inverse functions](../../crates/numkit/src/real/series/inverse.rs) use symmetry and
nonnegative magnitudes. For x > 1, atan(x) = π/2 − atan(1/x).
For 0 ≤ t ≤ 1, one half-angle step writes atan(t) as
2 atan(t / (1 + √(1 + t²))). The inner argument is at most 1/2,
even with outward rounding, since its numerator is at most 1 and
its denominator at least 2. Smaller arguments can enter the same
bounded odd series directly. Each invocation, including those for π,
increments the evaluator’s series term count.

On 0 ≤ x ≤ 1 the half-angle formulas are
asin(x) = 2 atan(x / (1 + √((1 − x)(1 + x)))) and
acos(x) = 2 atan(√((1 − x)/(1 + x))). Both arctangent inputs lie
in [0, 1]. Computing acos directly keeps the small difference 1 − x
near the endpoint. Use odd symmetry for asin and atan, and
acos(−x) = π − acos(x). An exact point zero is canonicalized to +0. An input enclosure crossing a domain boundary requires
refinement before evaluating a point.

A proven invalid input yields `Domain`. An inconclusive denominator or
a width still too large at the precision ceiling can yield `Unresolved`.
An unrepresentable working precision can yield `Limit`. Underlying
conversion errors are reported as `Arithmetic`. See also the existing
[evaluator](../../crates/numkit/tests/real/evaluation.rs) and [series](../../crates/numkit/tests/real/series.rs) tests.

## Gaussian error functions

The central [error function kernel](../../crates/numkit/src/real/erf.rs) covers real inputs in [−8, 8].
The restriction limits series work. The functions themselves exist
on the whole real line. For t = |x|, integrate the uniformly convergent
series for exp(−u²) from 0 to t to obtain

```text
erf(t) = 2t / √π · Σ (−1)ⁿ aₙ
aₙ = t²ⁿ / (n! (2n + 1))
aₙ₊₁ / aₙ = t² (2n + 1) / ((n + 1)(2n + 3)) ≤ t² / (n + 1).
```

Handle zero exactly. For t > 0, compute t²ⁿ/n! by recurrence, dividing
by 2n + 1 only for the term itself. At the first omitted index n,
require an **upper** bound on t² no greater than n + 1. All subsequent
terms then decrease to zero. Given an upper bound b on aₙ, the omitted
sum lies in [0, b] for even n or [−b, 0] for odd n. Adding this signed
interval accounts for truncation. The additional check b < 10⁻ᵖ at
working precision p controls when to stop. All arithmetic, including
Machin's formula for π, square root and division, uses outward intervals.

Intersect the result for positive inputs with [0, 1] and use odd
symmetry at negative arguments. Since erf′(x) = 2 exp(−x²)/√π > 0,
the lower endpoint provides a lower bound and the upper endpoint an
upper bound over the full input. Subtract the resulting interval from
one for erfc. Measured inputs get 72 guard digits to reduce cancellation
near 8. The remainder argument holds independently of this choice and
does not guarantee a tight enclosure at every precision.

The maximum omitted index is 4p + 512 at each nonzero endpoint.
The lazy evaluator charges the seed, each new term including the first
omitted one, and the π series against the cooperative work budget. Outside the
central range, lazy points use erfc(x) = 2 Q(√2 x) and erf(x) = 1 − erfc(x).
Measured sets require the entire outward input enclosure to
lie in [−8, 8]. A failed limit check never clips the measurement.

The [tests](../../crates/numkit/tests/real/erf.rs) compare both functions on 15 inputs against
[Arb endpoints](../../crates/numkit/tests/real/erf.txt). They check a width of at most 10⁻⁶⁰
for lazy points and the outward grid at 1, 16 and 70 significant digits
for measured points. Three intervals and matching balls include
interior witnesses. The positive tail at 8 exercises cancellation and
precision exhaustion. To regenerate the independent bounds using the
python-flint environment described below, run

```sh
"$work/venv/bin/python" -B tools/real/erf.py > "$work/erf.txt"
cmp crates/numkit/tests/real/erf.txt "$work/erf.txt"
```

### Standard normal probabilities

The [probability kernel](../../crates/numkit/src/real/erf/normal.rs) computes the survival
function Q(x) = Φ(−x). Reflect the argument for the CDF. Q decreases,
so its value at the upper input endpoint supplies a lower bound and
conversely. For |x| ≤ 10 use Q(x) = erfc(x/√2)/2. All operations
including argument reduction round outward. At low precision the
reduced enclosure may still cross the error function's limit, in
which case the lazy evaluator needs to refine it.

For 10 < x ≤ 64 substitute u = x + t in the Gaussian tail integral.
Writing φ(x) = exp(−x²/2)/√(2π), the result is Q(x) = φ(x) J₀, where

```text
Jₙ = ∫₀^∞ tⁿ exp(−x t − t²/2) dt.
```

These moments are positive and finite. Integrating the derivative of
the integrand gives x J₀ + J₁ = 1 and x Jₙ + Jₙ₊₁ = n Jₙ₋₁ for n ≥ 1.
Thus Rₙ = Jₙ/Jₙ₋₁ satisfies Rₙ = n/(x + Rₙ₊₁), and J₀ = 1/(x + R₁).
At any depth d, 0 < R_d < d/x. Start with the interval [0, d/x] and
work backwards using directed interval operations with positive
denominators. This encloses the complete continued fraction even
when the initial tail interval is wide. Multiply by the outward
density and intersect with [0, 1/2]. For x < −10 use 1 − Q(−x).

The fraction starts at depth 8 and doubles up to 4p + 512 for working
precision p. Each attempt charges one term for the initial bound,
one for each backward step and one for J₀. A width below
10^(−max(1, p − 8)) for J₀ ends refinement early. At the cap the
current rigorous enclosure is used. Precision controls the output
grid, without guaranteeing a tight interval. The π and exponential
series also consume work units during cooperative stepping. Measured sets use 72 guard
digits and require the full outward input in [−64, 64]. Lazy points use the tail
beyond 64. For |x| ≥ 10¹⁰ the bound Q(|x|) < exp(−x²/2) implies
Q(|x|) < 10⁻ᵖ for all supported working precisions p.

The [tests](../../crates/numkit/tests/real/normal.rs) compare both tails at 25 inputs against
[Arb enclosures](../../crates/numkit/tests/real/normal.txt) from direct erfc at 3840 bits,
including both sides of the switch at ±10. The lazy evaluations
meet relative width 10⁻⁴⁸, checked by the test harness. Measured points match the outward reference
grids at 1, 16 and 70 significant digits. Six intervals and matching
balls cover both tails, zero and the full allowed range. At 64 the
upper tail is about 2.28836 × 10⁻⁸⁹². The tests also force precision
and term limits. Regenerate using the same environment as above.

```sh
"$work/venv/bin/python" -B tools/real/normal.py > "$work/normal.txt"
cmp crates/numkit/tests/real/normal.txt "$work/normal.txt"
```

### Standard normal quantiles

The [inverse kernel](../../crates/numkit/src/real/erf/normal/inverse.rs) uses the decreasing
standard normal survival probability Q(x) and density φ(x). For a target
p above 1/2 it reflects the result after forming 1−p exactly at the
current working precision. Apply the opposite sign for Φ⁻¹(p).
Monotonicity makes endpoint evaluation sufficient for a probability
interval. Both functions return zero at 1/2.

For a lazy point choose a power of two u ≥ 64 with u² ≥ 6 |adjusted(q)|.
Then Q(u) < exp(−u²/2) < 10^(−u²/6) ≤ q in either radix.
For measurements the first bracket is [0, 64]. Check
q ≥ Q(64) directly when q < 10⁻⁷⁶⁸. Otherwise use
Q(64) < exp(−2048) < 10⁻⁷⁶⁸ since exp(8) > 1,000. The first inequality
follows by substituting 64 + t in the normal tail integral and dropping
exp(−64t). A probability proved beyond the supported quantile range
gives `RealError::Limit`. Inconclusive comparisons request refinement.

Let m be the rounded midpoint and x the exact root. A strict comparison
of the enclosure of Q(m) with q selects a half of the bracket. On a
short remaining bracket I the mean value theorem gives

```text
x = m + (Q(m) − q)/φ(t),  t between m and x.
```

Enclose φ(I) by exp(−I²/2)/√(2π). When the density enclosure is
strictly positive, intersect the resulting Newton image with I.
The length test only decides when to attempt this contraction.

If Q(m) lies in [a, b] containing q, a sign test cannot select a side.
For t ≥ 0 the Mills ratio Q(t)/φ(t) is at most √(π/2) < 2, by dropping
exp(−tu) in the integral of exp(−tu − u²/2) for u ≥ 0. Between m
and x, Q(t) ≥ a. For a > 0, enclose the reciprocal derivative
magnitude in [0, 2/a] and use the same identity to narrow the bracket.
Otherwise retain the current bracket. No step assumes a rounded
probability equals its target.

A measured endpoint uses at most 64 probes per pass and 72 guard digits.
A lazy point continues until the midpoint stops advancing, a probability
test is inconclusive, or the width meets the pass tolerance. Each probe
consumes a work unit. The caller's accuracy or rounding test still has
to pass before automatic evaluation returns.


The [tests](../../crates/numkit/tests/real/normal_inverse.rs) compare 13 probabilities with
[Arb bounds](../../crates/numkit/tests/real/normal_inverse.txt) using √2 erfcinv(2p) at
4,096 bits. The cases include p = 10⁻⁸⁹¹, 1−10⁻⁴⁰, points on both
sides of the forward switch at 10 and the exact median. Both inverse
functions reach 24 digits of relative accuracy in the test harness. Point measurements
match the 22-digit outward grid in these cases. Other tests include
balls, intervals, inverse compositions at exact probes, adjacent
probabilities around Q(64), ambiguous inputs and interrupted work.

```sh
"$work/venv/bin/python" -B tools/real/normal_inverse.py > "$work/normal_inverse.txt"
cmp crates/numkit/tests/real/normal_inverse.txt "$work/normal_inverse.txt"
cargo test --locked --features alloc --test real normal_inverse::
```

## Ranges of measured inputs

The [range implementation](../../crates/numkit/src/real/sets/trig.rs) covers each sine or cosine
arc of width at most 3.14 using endpoints and possible stationary points.
On such an arc the derivative has at most one zero. An interior maximum
requires a positive slope at the left and a negative slope at the right.
At least one endpoint must be positive since its distance to the maximum
is less than π/2. Reverse the signs for a minimum. Include the extremum
whenever the bounds permit these signs. Split wider arcs at an enclosed
midpoint, or return [−1, 1] for an upper width bound above 6.28.

Tangent has period π. Measure the width from the original endpoints or
twice the radius. A width of at least π gives the entire real line with
partial domain. For smaller widths, enclose the cosine at each original
endpoint. No finite decimal or binary endpoint equals a pole. Opposite signs prove
exactly one pole, and equal signs prove none. Tangent increases on each
branch. Return two outward rays across a pole, merging them if their
bounds overlap. An inconclusive width or sign test returns `Unresolved`.

When the original interval endpoint x is available and its cosine
enclosure contains zero, the [tangent kernel](../../crates/numkit/src/real/sets/trig.rs)
can retry near ±π/2. It forms D = (|x| − H) − [L, U] using the exact
endpoint and two outward subtractions at the requested precision.
H is binary64 π/2 rounded to nearest. L and U are adjacent binary64
values bracketing π/2 − H. All three constants convert exactly to
both endpoint formats. Subtracting H first keeps a small difference
that rounding x before subtraction could lose.

The rational unit test proves H + L < π/2 < H + U using
π/2 = 8 atan(1/5) − 2 atan(1/239). In each alternating arctangent
series the first 32 terms give a lower bound and adding term 33
gives an upper bound. The subtraction uses opposite endpoints.
This verifies the constants independently of any trigonometric
library call.

Require D inside [−1/2, 1/2] excluding zero. Reuse the existing
series budget for sin(D) and cos(D). For d = |x| − π/2,
cos(x) = −sin(d) and tan(|x|) = −cos(d)/sin(d). Require the sine
enclosure to exclude zero before dividing. Reflect tangent at negative
x. This recovery certifies only the original endpoint. Two distinct
endpoints can round into the same interval on opposite sides of a pole,
so check the second separately even when the rounded intervals match.

A successful ordinary sign test always takes precedence. In particular,
the split constant cannot limit high-precision results. A residual
enclosure still touching zero leaves the test unresolved. Balls keep
their original endpoint calculation. The [tests](../../crates/numkit/tests/real/measured_functions.rs)
use four neighboring binary64 angles, both signs, all ten intervals
on each side of zero and [MPFR witnesses](../../crates/numkit/tests/real/tan_pole.txt).
They run at 16 and 70 decimal digits and at 48 and 240 bits.

```sh
PYTHONPATH=tools python3 -B tools/real/measured_odd.py --poles | \
  diff -u crates/numkit/tests/real/tan_pole.txt -
cargo test --locked --features alloc --lib -- real::sets::trig::
cargo test --locked --features alloc --test real -- measured_functions::
```

**Tangent and hyperbolic tangent near zero.**

For a singleton argument x already on the p-place endpoint grid,
write a = |x| and let b be the radix. The [measured tangent
kernels](../../crates/numkit/src/real/sets/trig.rs) check
0 < a ≤ b⁻ᵏ for k = ⌈p/2⌉ by adjusted exponent and comparison with an exact
radix power. This implies a ≤ 1/2 even for p = 1 and b = 2.
The cosine is positive throughout this region.

For 0 < a ≤ 1/2, the derivative of tan(a) − a is tan²(a), positive
away from zero. Using sin(a) ≤ a and cos(a) ≥ 1 − a²/2 gives
tan(a) ≤ a/(1 − a²/2) < a + a³. Similarly, the derivative of
a − tanh(a) is tanh²(a), positive away from zero. Since tanh(t) ≤ t
for t ≥ 0, integration gives a − tanh(a) ≤ a³/3.
Thus each displacement is strictly positive and at most
a³ ≤ a b⁻ᵖ. Round δ = a b⁻ᵖ upward and enclose tan(a) in
[a, a + δ] or tanh(a) in [a − δ, a], with the final operation directed
outward. Reflect the whole range for a negative input.

In the normal range the spacing at a with adjusted exponent e is
b^(e+1−p), strictly greater than a b⁻ᵖ. At a = bᵉ the spacing
immediately below a can instead be b^(e−p), exactly a b⁻ᵖ. These
spacings are representable, so rounding δ upward cannot overshoot
either one. In the subnormal range the minimum spacing applies, and
the upward rounding still covers underflow of δ. The endpoint at a
is a bound, even when a is the smallest positive input and the lower
bound on tanh becomes zero.

The shortcut runs on the singleton enclosures entering the tangent
endpoint test or the individual endpoints selected by hyperbolic
monotonicity. A non-singleton, zero or failed auxiliary calculation
keeps the ordinary path. The outer period and sign checks still apply.
The [tests](../../crates/numkit/tests/real/measured_functions.rs) cover
the two different spacings at the threshold, both signs, balls,
zero-crossing intervals and signed zeros in both radices.

All three inverse circular functions are monotone, so the hull of
the endpoint enclosures covers the whole valid range. For asin and
acos the [range tests](../../crates/numkit/tests/real/measured_functions.rs) check that a
measurement outside [−1, 1] remains undefined at low precision.
Exact interval comparisons or ball endpoint comparisons determine
domain membership and select the intersection before outward rounding.
A shared endpoint is a valid input.

The hyperbolic sine and tangent are increasing. The hyperbolic cosine
also needs its minimum of 1 for an input spanning zero. The
[measurement tests](../../crates/numkit/tests/real/measured_functions.rs) use the Arb values at
1 and 2 to check the finite ends of the tangent rays. The remaining
range checks exercise analytic extrema, domain classifications and
rounding behavior. See [point tests](../../crates/numkit/tests/real/functions.rs) for the
separate MPFR tangent case and hyperbolic identities.

## Polynomial ranges

The [polynomial evaluator](../../crates/numkit/src/real/sets/polynomial.rs) covers a single
measured variable and independent real ball coefficients. It encloses
the complete finite polynomial or its formal derivative. Applying it
to truncated series coefficients would require an additional remainder
bound to enclose an analytic function.

Write x = (1 − t)a + tb for t in [0, 1], where [a, b] encloses the
measurement. Start with the leading coefficient as the sole control.
Suppose P has degree d − 1 with Bernstein controls P₀ through P₍d−1₎.
For the Horner step xP + c, control k of degree d is

    (1 − k/d)(a Pₖ + c) + (k/d)(b Pₖ₋₁ + c).

Omit the zero-weight term at either end. The recurrence follows by
multiplying the Bernstein basis polynomials by 1 − t and t. Both
weights are enclosed by outward division. Their exact sum is one,
so intersecting the weighted sum with the hull of its two inputs is
valid. For the derivative, multiply the coefficient at power k by k
and drop the constant before the same conversion. At singleton inputs,
interval Horner evaluation suffices.

Bernstein basis weights on [0, 1] are nonnegative and sum to one.
The hull of the control intervals therefore encloses the range.
De Casteljau subdivision at t = 1/2 uses repeated averages with
downward-rounded lower bounds and upward-rounded upper bounds. The
left and right edges of the triangle give controls for the two halves.
Intersect the hull of both child results with the parent to preserve
every earlier bound. If the outer controls already span the hull,
further subdivision cannot narrow that hull.

For input degree d, including leading zeros, the initial conversion
requires at most d(d + 1)/2 interior combinations. So does each split.
Depth h permits at most 2ʰ − 1 splits. The evaluator rejects d > 64,
h > 16 or d(d + 1)·2ʰ/2 > 65,536 before constructing controls.
Depth-first recursion retains O((d + 1)(h + 1)) intervals. The cost of
arithmetic on each interval grows with the selected precision. All
intermediate bounds must fit the decimal arithmetic limits.

The [tests](../../crates/numkit/tests/real/ball_polynomial.rs) compare x(1 − x) on [0, 1] with
the interval Horner range [0, 1]. The initial controls 0, 1/2 and 0
give [0, 1/2]. One split gives [0, 1/4] and the derivative range
[−1, 1]. An uncertain cubic is checked at all 16 coefficient corners
and 14 rational inputs each on [−7/4, 5/4], including both endpoints.
The tests compare values and derivatives at 1, 4 and 19 significant
digits and depths 0, 1, 2 and 4 for both interval and ball measurements.

## Real root isolation for ball polynomials

[`BallPolynomial::isolate_roots_at`](../../crates/numkit/src/real/isolation.rs) searches a finite
closed interval breadth first. Fix any choice of coefficients in the
input balls. A [Bernstein range](#polynomial-ranges) excluding zero
discards the whole box. A derivative range excluding zero proves strict
monotonicity and simplicity. Endpoint ranges with ordered opposite
weak signs prove existence, including roots at the original endpoints.
For decreasing functions exchange the endpoints before testing signs.
An exact endpoint zero gives a singleton. A singleton with uncertain
derivative remains unresolved if it may contain a root.

On a monotone box, one [interval Newton step](#scalar-interval-newton-certificates)
can exclude roots, certify a unique root or narrow the candidate. Its
mean value and inclusion arguments apply separately to every fixed
polynomial because all enclosures are uniform. A valid bracket survives
an inconclusive Newton step or an arithmetic range failure. A narrow
candidate alone proves no existence.

If the derivative range contains zero, try interior midpoints down to
sixteenths. At a pivot m, let d > 0 be a lower bound for |P(m)| and
L > 0 an upper bound for |P′| on the original box. The mean value theorem
gives |P(t)| ≥ d − L |t−m| ≥ d/2 for |t−m| ≤ d/(2L) in the box.
Round the left edge of this gap up and the right edge down. Split only
if the rounded edges remain strictly separated around m. Both children
are closed and disjoint. If no gap can be proved, retain the whole box.
This also handles an exact root at a proposed pivot without assigning
that root to both children.

Each visit charges one node, with up to two range tests, one for P and
one for P′, and at most 15 additional point evaluations. These use up
to one Bernstein subdivision per evaluation. At fixed precision, degree
d and v visits, arithmetic takes O((d+1)² v) interval operations and the
final ordering takes O(v log v) comparisons. Storage holds O(d+v+1)
intervals. Degree is at most 64 and precision is 1 through 4,096 digits.

The simple and unresolved boxes together cover every possible root and
remain pairwise disjoint. Only an empty unresolved list certifies a full
count. `exhausted` indicates that the budget left queued boxes, all of
which appear in the unresolved list. Repeated roots or uncertainty can
leave unresolved boxes even with an empty queue. If all coefficient
balls contain zero the family includes the identically zero polynomial,
so the entire domain remains unresolved.

The [tests](../../crates/numkit/tests/real/ball_root_isolation.rs) check exact boundary roots,
weak signs, a failed Newton contraction, zero and low budgets and both
lists against [rational root brackets](../../crates/numkit/tests/real/ball_root_isolation.txt).
SymPy isolates real roots with multiplicities and independently counts
distinct roots on the closed domain. The fixture contains 28 exact
polynomials, including coefficient samples with changing degree, close
roots and repeated roots. Reproduce with SymPy 1.14.0.

```sh
python3 -B tools/real/ball_root_isolation.py > crates/numkit/tests/real/ball_root_isolation.txt
cargo test --locked --features alloc --test real ball_root_isolation::
```

## Refining a simple real root

[`BallPolynomial::refine_simple_root_at`](../../crates/numkit/src/real/isolation/refinement.rs)
starts from a closed candidate interval. Even a box from
[`isolate_roots_at`](#real-root-isolation-for-ball-polynomials) needs a
fresh proof, as the polynomial or the precision may have changed.
The initial range, derivative and endpoint tests use no Newton steps.
The derivative must exclude zero throughout the input. An exact endpoint
zero or a uniform sign bracket suffices for existence. Otherwise the
Newton steps must establish existence within `max_steps`. No steps and
no such initial proof leave the candidate uncertified.

Each step charges one unit before trying to contract, including an
unsuccessful attempt. The original range stays valid on every smaller
box. Intersect successive derivative bounds to keep the original strict
sign. The [Newton inclusion test](#scalar-interval-newton-certificates)
and all contractions apply to every fixed coefficient choice. A later
stall, budget stop or arithmetic range failure during contraction retains
the most recent certificate. The final width must be representable.
At fixed precision, degree d and s attempted steps this costs
O((d+1)² (s+1)) interval operations and O(d+1) temporary intervals.

The certificate includes two different bounds. Round the width of the
final box X up to obtain `width`. For coefficient radii rᵢ, set h to the
minimum of |x| on X and take an upper bound L on |P′| from the derivative
enclosure. Then every interval covering the roots of the entire family
has width at least

```text
2 (r₀ + r₁ h + r₂ h² + … + r_d hᵈ) / L.
```

If X has fixed sign, choose two polynomials with opposite extreme
coefficients. On positive X use all upper endpoints in the first and
all lower endpoints in the second. On negative X reverse the choices
for odd powers. At the first polynomial's root u in X, the second has
absolute value 2 Σ rᵢ |u|ⁱ. Its own root v also lies in X. The mean
value theorem gives L |v−u| ≥ 2 Σ rᵢ hⁱ. On a box containing zero use
only the two opposite constant terms and take identical higher terms.
Their difference is exactly 2 r₀, again proving the bound since h = 0.

Evaluate this nonnegative polynomial by Horner steps rounded down at
the exact minimum magnitude h. Round the doubling and division down
as well to obtain `minimum_width`. Check that this lower bound fits
even the downward-rounded width of X. It can underestimate the spread,
including rounding to zero. Only a value strictly above the tolerance
proves `Uncertainty`. Refinement still attempts to narrow X and reports
the actual number of steps. A stall or limit alone leaves attainability
undecided.

The [tests](../../crates/numkit/tests/real/ball_root_refinement.rs) compare exact rational
extrema of linear families across 200 parameter and budget choices,
verify both signs of uncertain quadratic roots, and exercise equality
at the width threshold, low precision, exact endpoints, zero budgets,
an arithmetic limit and failed recertification.

## Finite polynomial products

The [coefficient operations](../../crates/numkit/src/real/polynomial.rs) take real balls in
descending powers. The empty slice denotes zero. Only leading exact
zeros can be removed. Each interval starts from the two directed bounds
on the input ball. For A and B, coefficient k of AB is the sum of
aᵢ bⱼ for i + j = k. Accumulate each coefficient by interval fused
multiply-add. There is no dependence on higher terms, so stopping at
degree n gives a formal product modulo xⁿ⁺¹. Recenter each final interval
as a ball with a radius covering both endpoints.

For composition A(B(x)), polynomial Horner steps multiply the current
polynomial by B and add the next coefficient to its constant term.
The degree check ensures no truncation. Inductively, every admissible
fixed choice of input coefficients gives a polynomial inside the result.
The interval products may also admit choices where successive copies of
B differ, widening the bounds. For B(x) = x + t, Taylor's polynomial
identity gives coefficient k equal to A⁽ᵏ⁾(t)/k! for each allowed t.

For a bounded truncation let m = n + 1. Define the suffix Aₖ(x) to be
aₖ + aₖ₊₁ x + …, taking missing coefficients as zero. Use the same
convention for Bₖ. The discarded terms are exactly

    xᵐ (Aₘ(x) B₀(x) + Σ_{i=0}^{m−1} aᵢ B_{m−i}(x)).

The first product covers i ≥ m. For i < m, the omitted terms have
j ≥ m − i, giving the remaining sum. Compute the necessary suffix
ranges by interval Horner steps on the specified domain, then multiply
by the interval integer power xᵐ. This needs no division at zero and
only linear work beyond the retained convolution. For example, keeping
degree one of (1 + x)² on [−1, 1] leaves the exact tail range [0, 1].
Add the tail to the Bernstein bounds on the retained polynomial to
cover the full product. This tail applies to values on the supplied
domain only. Any derivative error or analytic remainder of an input
series needs a separate bound.

Inputs have at most 65 coefficients. Full products and compositions
require a degree bound of at most 64. Truncation allows a product of
degree 128, retaining through degree 0 to 64. Precision is 1 to 4,096
significant digits. Arithmetic limits propagate even if a later
cancellation could have reduced an intermediate bound.

The [tests](../../crates/numkit/tests/real/ball_composition.rs) compare shifted and composed
quadratics with explicit expansions for all 64 coefficient corners
at one, four and 18 digits. For each precision and six truncation
orders, 12 rational arguments per corner on [−3/2, 5/4] check both
the discarded terms and full product. Other cases exercise constant
and vanishing terms, asymmetric degrees, degree 128 and overflow.

## Complex product remainders

The [complex product model](../../crates/numkit/src/real/complex_polynomial/product.rs) gives a
uniform additive enclosure over a Cartesian box for two finite factors.
The retained coefficients through degree n come from the same formal
convolution as `mul_truncated_at`. Each input degree and n can reach
64, so the full product can have degree 128.

Let m = n + 1 and write Aₖ(z) = aₖ + aₖ₊₁ z + … and similarly for Bₖ.
An empty suffix is zero. The discarded terms equal

    zᵐ (Aₘ(z) B₀(z) + Σ_{0 ≤ i < m} aᵢ Bₘ₋ᵢ(z)).

Every pair of powers with i ≥ m contributes to the first term.
For i < m, a pair contributes exactly when its right degree j is
at least m − i. The two groups are disjoint and cover all terms
above n. Build the right suffixes once by Horner evaluation from
the highest degree down. Multiply the resulting sum by z a total
of m times. No step divides by z. Beyond the retained convolution
this takes linear work in the degrees and the order.

Outward box operations cover all independent choices of coefficients
and all arguments in the original box. A singleton zero argument gives
a zero tail. Further evaluations may use a sub-box after exact
containment checks. They retain the original tail, which also covers
its boundary. Repeated uses of a box can overestimate the range.
The tail bounds values only and includes no approximation error in
replacing a function by one of the finite factors.

The [tests](../../crates/numkit/tests/real/complex_polynomial/product.rs) expand two quadratics
directly over Gaussian rationals. They compare the omitted terms and
the full product at the centers and corners of four independent boxes
for orders zero through four and three precisions. They also cover
signed components, a degree-128 term, constants, a zero factor and
a sub-box exceeding the domain by 10⁻²⁰ at one digit of precision.

```sh
cargo test --locked --features alloc --test real complex_polynomial::product::
```

## Complex ball polynomials

The [complex polynomial operations](../../crates/numkit/src/real/complex_polynomial.rs) use
[Cartesian box arithmetic](../complex-boxes.md#arithmetic-and-limits).
Every real and imaginary coordinate varies independently in its original
ball. A leading coefficient can be discarded only when both coordinates
are singleton zeros. A box containing zero and other values contributes
to the degree bound even when some choices produce lower degree.

After processing a prefix of the descending coefficients, let V denote
its polynomial and D its derivative evaluated at z. Appending c gives

```text
V′ = z V + c
D′ = z D + V.
```

Here primes denote the next step. Compute the derivative update with
the previous value. Both recurrences start at zero. Outward addition
and multiplication enclose each update, even if a box appears more
than once. Lost correlations may widen a bound.

Coefficient addition and subtraction align constant terms. Convolution
accumulates each product aᵢ bⱼ into degree i + j. Stopping at a requested
order k omits precisely the powers above k. The resulting polynomial
represents the formal product modulo z^(k+1). No error estimate on a
domain follows from that truncation.

Composition uses the same value recurrence with a polynomial argument,
adding each c to the constant coefficient. For degrees m and n, the
degree after processing j ≥ 1 coefficients is at most (j − 1)n ≤ mn.
Checking mn ≤ 64 before evaluation therefore retains all powers.
Substituting z + s gives Taylor coefficients f⁽ᵏ⁾(s)/k! by the binomial
theorem. Supply at most 65 coefficients including leading zeros and retain
through order 64. Precision is in significant decimal digits.
A full product requires the sum of degree bounds to be at most 64.

### Complex root radii

The [radius method](../../crates/numkit/src/real/complex_polynomial/radius.rs) bounds all roots
of all polynomials in the coefficient boxes. For the requested center
c, translate to P(c + w) and write bⱼ for the coefficient of wʲ.
Translation preserves the leading coefficient bₙ. Take L as the
larger of the distances from zero to its two original component
intervals, rounded downward. Thus |bₙ| ≥ L. An empty polynomial, a
leading box containing zero or failure to certify L > 0 gives `None`.
A nonzero constant has no roots and receives radius one.

For each positive degree gap i let Uᵢ bound both component magnitudes
of bₙ₋ᵢ. Use the larger of the two farthest endpoint magnitudes. When
every lower coefficient lies on an axis, |bₙ₋ᵢ| ≤ Uᵢ. Otherwise use
|bₙ₋ᵢ| ≤ sqrt(2) Uᵢ throughout. Component comparisons avoid squaring
very large or tiny numbers. If all Uᵢ vanish, all roots coincide
with c and radius one suffices.

First, an ordinary Cauchy bound is R = 1 + K max Uᵢ / L, rounded
upward, with K = 1 in the axis case and K = 2 otherwise. At any
|w| ≥ R the lower terms, relative to the leading term, sum in
modulus to at most (R − 1) Σ R^(−i) < 1 by the finite geometric sum.

For a bound retaining scale, let adj(x) be the decimal order of a
positive value, so 10^adj(x) ≤ x < 10^(adj(x)+1). Take

    M = max_{i with Uᵢ > 0} ceil((adj(Uᵢ) + 1 − adj(L)) / i).

Then Uᵢ/L < 10^(i M). Use R = 2 × 10^M in the axis case, so the
relative contribution of all lower terms is at most Σ 2^(−i) < 1.
In the general case R = 3 × 10^M gives the bound
sqrt(2) Σ 3^(−i) < sqrt(2)/2. The leading term strictly dominates
on and outside either circle. The signed ceiling calculation uses
wide integer exponents and needs no magnitude quotient. A tiny
exponent can be raised to the smallest subnormal exponent of the
output context, preserving strict containment.

Use the smaller available bound. A scaled radius below one already
beats Cauchy. A coefficient quotient too large for the arithmetic
can still yield a finite scaled bound at degree gap greater than one.
The method propagates failure if neither radius fits. Translation and
component bounds use 24 extra digits. The
translation costs quadratic work in the degree and the scan takes
linear work. Translation itself can widen boxes or exhaust arithmetic
limits.

The [tests](../../crates/numkit/tests/real/complex_polynomial/radius.rs) check prescribed Gaussian
roots by squared distance, uncertain coefficients by exact rational
fourth powers, a cluster at distance 10⁻²⁰ from a translated center,
maximum degree, large exponent gaps, signed ceilings and subnormals.

```sh
cargo test --locked --features alloc --test real complex_polynomial::radius::
```

### Complex polynomial checks

The [tests](../../crates/numkit/tests/real/complex_polynomial.rs) expand a quadratic and a linear
polynomial explicitly over exact Gaussian rationals. The centers and
corners of four independent boxes give 625 choices at each of three
precisions. Each witness is compared directly to the stored rational
center plus and minus the radius. Other cases check a quartic composed
with a quadratic, exact cancellation, uncertain leading zeros, constant
inputs, the maximum degree and formal truncation.

```sh
cargo test --locked --features alloc --test real complex_polynomial::
```

## Complex reciprocal and logarithm remainders

The [analytic methods](../../crates/numkit/src/real/complex_polynomial/guarded.rs) take a
finite complex polynomial P and a closed Cartesian argument box.
They return the [formal coefficients](#complex-formal-series) through
order n together with a uniform modulus bound on the omitted terms.
Keep the original domain. Evaluate the prefix on a sub-box and add
a zero-centered ball of the returned radius to **each** component
using outward arithmetic. The bound covers neither an unknown error
in P nor evaluation outside that domain.

Fix one coefficient choice aᵢ and write Q for the corresponding
exact Taylor prefix with coefficients qⱼ. Let r bound the modulus
of every argument, Aᵢ and Bⱼ the respective coefficient moduli.
Let d be a lower bound on the distance from the constant box to
zero for a reciprocal or to the closed nonpositive real axis for
a logarithm. If the box reaches into the left half-plane or touches
the imaginary axis, its distance to the cut is the distance of its
imaginary projection to zero. Otherwise the nearest cut point is zero.

Require a strictly positive gap

    g = d − Σ_{i≥1} Aᵢ rⁱ.

By the triangle inequality, this lower bound on the distance to
the forbidden set holds everywhere on the disk |z| ≤ r. Thus
|P| ≥ g and the logarithm, when requested, stays on the principal
branch along every segment from zero. Failure of this test gives
`Unresolved` even if the original box itself is safe. For example,
a disk covering −1 also contains the zero of P(z) = 1 − z at 1.
The formal methods check the constant box first, including for
a constant P or a domain containing only zero. Those two cases
have zero tail on success.

For the reciprocal, 1 − P Q has no terms through degree n. Dividing
the remaining terms by P gives

    |1/P − Q| ≤ (Σ_{i≥1, j≥0, i+j>n} Aᵢ Bⱼ r^(i+j)) / g.

For the logarithm, (log P − Q)′ = (P′ − P Q′)/P. The numerator
vanishes through degree n−1. Integrating along t ↦ tz yields

    |log P − Q| ≤ (Σ_{i>n} Aᵢ rⁱ
                 + Σ_{i≥1, j≥1, i+j>n} j/(i+j) Aᵢ Bⱼ r^(i+j)) / g.

The first sum covers P′ itself, even when Q is identically zero.
The second uses the integral of j t^(i+j−1) from zero to one.
These bounds hold for each fixed coefficient choice, with all
coefficient enclosure errors retained in the returned polynomial.

The degree and order limits are 64, with residual terms through
total degree 128. Outward interval arithmetic uses 24 extra digits
for the disk test and sums.
Loose bounds or arithmetic limits can prevent certification.

The [tests](../../crates/numkit/tests/real/complex_series/guarded.rs) expand geometric and
logarithmic series independently over Gaussian rationals. At z = i,
P(z) = c + az² = c(1 − a/c), with c at the four points ±2 ± 2i.
[Acb bounds](../../crates/numkit/tests/real/complex_log.txt) supply the logarithms at c and
c − a. Tests include equality at the cut and pole thresholds and
P(z) = 1 − z⁶⁴/2 at both extreme orders.

```sh
cargo test --locked --features alloc --test real complex_series::guarded::
```

## Complex square root remainders

The [square root series](../../crates/numkit/src/real/complex_polynomial/roots.rs) use the
analytic principal branch on the complement of the closed nonpositive
real axis. The constant coefficient box must avoid this cut. A box
entirely on the cut gives `Domain`, including the zero polynomial.
Partial contact gives `Unresolved`. This branch condition applies
even to order zero. It differs from taking just a scalar value with
a convention for the cut.

Fix a single choice of all coefficients of P = Σ aᵢ zⁱ. Write
F = P^(σ/2) with σ = 1 for the square root and σ = −1 for its
reciprocal. The constant q₀ follows from the
[principal root enclosure](../../crates/numkit/src/ball/complex/sqrt.rs).
Matching coefficients of 2P F′ = σ P′ F gives

    qₖ = Σ_{i+j=k, i≥1} (σi − 2j)(aᵢ/a₀) qⱼ / (2k).

This determines the Taylor polynomial Q through degree n. Coefficient
boxes enclose every choice, including the effects of rounding. For a
constant P or singleton argument zero the omitted terms vanish.

Use the [logarithm disk test](#complex-reciprocal-and-logarithm-remainders)
with V = Σ_{i≥1} |aᵢ| rⁱ on the disk of radius r covering the domain.
The distance from the constant box to the cut must exceed V. Failure
gives `Unresolved`, even if the original argument box is safe. Both
the positive gap and the lower bound on |a₀| minus V bound |P| from
below. Use their maximum L. For example, near −1 the distance to the
cut can be tiny while |P| stays near one.

For E = F − Q the relative error satisfies

    (E/F)′ = (σ P′Q − 2PQ′)/(2PF).

The numerator vanishes through degree n−1 for this exact realization.
Integrate along t ↦ tz. Since E(0) = 0, a uniform modulus bound on E
is a bound on |F(z)/(P(tz)F(tz))| times

    Σ_{i+j>n} |σi − 2j| |aᵢ| |qⱼ| r^(i+j) / (2(i+j)).

For the reciprocal, the prefactor has modulus
1/√(|P(z)| |P(tz)|) ≤ 1/L. For the direct root, use
|P(z)−P(tz)| ≤ V to bound it by √(1+V/L)/L. Enlarge **both**
components of the prefix image by the returned bound when evaluating
on any sub-box of the original domain.

Input degree and order are at most 64. The sum includes all high terms
through i+j = 128. Work is quadratic in degree plus order with linear
storage. Use 24 extra working digits before outward rounding. Unrepresentable intermediates propagate.
The [tests](../../crates/numkit/tests/real/complex_series/roots.rs) compare against exact
Gaussian rational binomial expansions, including uncertain inputs and
both signs across the cut. They also cover constants of order 10⁻¹⁰⁰⁰,
perfect squares and the highest product of two degree-64 terms.

```sh
cargo test --locked --features alloc --test real complex_series::roots::
```

## Complex formal series

The [complex recurrences](../../crates/numkit/src/real/complex_polynomial/formal.rs) operate on
the ordinary power coefficients of f = Σ aⱼ zʲ. Work modulo z^(n+1)
for order n from 0 through 64. A missing term of the input is zero.
Use 24 extra working digits. All box operations
include their own rounding error, irrespective of the guard digits.

The reciprocal requires a₀ ≠ 0 for every allowed input. Start with
q₀ = 1/a₀ and use

    qₖ = −(Σ_{j=1}^k aⱼ qₖ₋ⱼ) / a₀.

This sets every positive-degree coefficient of f q through order n
to zero. For each other function, take the constant term from its
corresponding [complex box operation](../complex-boxes.md).
If y′ = f′ v, compute the next coefficient by

    yₖ = (1/k) Σ_{j=1}^k j aⱼ vₖ₋ⱼ.

Take v = y for the exponential and v = q for the logarithm. For
sine take v = cosine and for cosine take v = −sine. Each step only
needs earlier coefficients. Inducting on k gives enclosures for all
choices of the input coefficients, with possible loss of correlation.

A principal logarithm value at a negative real point alone cannot
justify complex differentiation across its cut. The constant box
must avoid the entire closed nonpositive real axis, including at
order zero. Check intersection with the cut using exact centers and
radii before rounding. A box contained in the forbidden set gives
`Domain`. Partial contact gives `Unresolved`. The reciprocal applies
the same rule to the forbidden set {0}.

These coefficient enclosures require neither a common convergence
radius nor a chosen evaluation domain. They provide no bound for
discarded terms at a nonzero argument.

The [tests](../../crates/numkit/tests/real/complex_series.rs) expand powers of
h = (1+i)z + (−1+2i)z² with the binomial theorem over Gaussian
rationals. Substituting h into the scalar Taylor series about each
constant uses independent [Acb exponential and circular bounds](../../crates/numkit/tests/real/complex_functions.txt)
and [Acb logarithm bounds](../../crates/numkit/tests/real/complex_log.txt). Checks include
four coefficient-box corners, one lower-half-plane point and the
geometric series through degree 64.

```sh
cargo test --locked --features alloc --test real complex_series::
```

## Complex inverse tangent remainders

The [inverse tangent series](../../crates/numkit/src/real/complex_polynomial/inverse_tangents.rs)
use W = P for atanh(P) and W = iP for atan(P) = −i atanh(iP).
Require both 1+W₀ and 1−W₀ to avoid the entire closed nonpositive
real axis. This excludes both real rays starting at ±1 for atanh and
the imaginary rays starting at ±i for atan. A one-sided scalar value
on a cut does not give a local analytic branch there. A shifted box
entirely on the cut gives `Domain`. Partial contact, including contact
from outward rounding, gives `Unresolved`.

Fix one input realization. The principal identity is

    F = atanh(W) = (log(1+W) − log(1−W))/2.

For the constant term, shift each center before rounding. In particular
a point at 1−10⁻⁷⁰ can retain its distance to the pole at low precision.
For tiny W₀, adding to one could erase all significant digits. If both
centers and both radii have magnitude at most τ = 10^(−ceil((p+2)/2)),
then |w|² ≤ 8τ² on the entire box and |atanh′(w)−1| ≤ 16τ².
The real part of atanh vanishes on the imaginary axis and the imaginary
part vanishes on the real axis within this disk. Integrating horizontally
from the first axis and vertically from the second bounds each output
component by the corresponding input component times [1−16τ²,1+16τ²].

For higher coefficients write sᵢ for the coefficient of W² and dₖ for
that of F′. Matching terms of (1−W²)F′ = W′ gives

    dₖ = ((k+1) W_{k+1} + Σ_{i=1}^k sᵢ d_{k−i}) / ((1+W₀)(1−W₀)).

Divide by the two shifted constants separately. A box for 1−W₀²
could include zero even when each factor excludes it. The next
coefficient of F is dₖ/(k+1). This recurrence avoids subtracting
nearly equal logarithmic coefficients.

For the analytic tail use the full input, including degrees above
the prefix order. The [two logarithm disk tests](#complex-reciprocal-and-logarithm-remainders)
must both succeed. For this exact realization the derivative recurrence
and the logarithmic identity give the same Taylor polynomial. Thus
half the sum of the two log tail bounds covers the modulus of the
omitted terms. The final rotation for atan preserves modulus. Enlarge
both Cartesian components by the full bound on any sub-box of the
original domain. A zero argument or constant polynomial has zero tail
once its constant passes the analytic branch test.

The maximum input degree and order are 64. The recurrence and log
models use quadratic work and linear storage. Use 24 extra digits
for the recurrence and increase working precision for the initial
shifts of small constants when needed. The log
models retain their own working limits.

The [tests](../../crates/numkit/tests/real/complex_series/inverse_tangents.rs) compare with
independent Gaussian rational logarithmic expansions. For W = c + az²,
c = (1+2i)/5 and a = (1−i)/5, (1+W)/(1−W) is 1+i at zero and 2+i
at one. [Acb logarithm boxes](../../crates/numkit/tests/real/complex_log.txt) at those two
values verify the constant and the analytic tail. Other cases include
both cuts, a near pole and a 10⁻⁵⁰⁰ constant whose quadratic coefficient
would lose its scale in a direct subtraction of log series.

```sh
cargo test --locked --features alloc --test real complex_series::inverse_tangents::
```

## Complex exponential remainders

The [complex exponential method](../../crates/numkit/src/real/complex_polynomial/exponential.rs)
takes a finite polynomial P and a Cartesian argument box. Its result
is a pair consisting of the formal coefficients through order n and
a uniform upper bound M on the **modulus of the analytic remainder**.
When evaluating the polynomial, keep its coefficient boxes. Add a
zero-centered ball of radius M to each component of the evaluated
box using outward addition. The bound applies only inside the original
domain and covers no error from replacing a function by the input P.

Fix one choice of aᵢ in each input coefficient box. Let Q have the
corresponding exact Taylor coefficients qⱼ of exp(P) through degree n.
For E = exp(P) − Q and R = P′Q − Q′,

    E(0) = 0,      E′ = P′E + R.

The formal recurrence cancels all residual coefficients below degree
n. Each remaining term in R is a sum of contributions i aᵢ qⱼ z^(i+j−1)
with i ≥ 1 and i + j > n. Since P and exp(P) are entire, integrating
along t ↦ tz gives

    E(z) = ∫₀¹ exp(P(z) − P(tz)) R(tz) z dt.

Take r at least the largest modulus of any argument in the box. Let
Aᵢ and Bⱼ bound the moduli in the input and output coefficient boxes,
respectively. For 0 ≤ t ≤ 1 the constant term cancels and

    Re(P(z) − P(tz)) ≤ Σ_{i≥1} Aᵢ rⁱ (1 − tⁱ) ≤ L = Σ_{i≥1} Aᵢ rⁱ.

Taking moduli and integrating powers of t now gives

    |E(z)| ≤ M = exp(L) Σ_{i≥1, j≥0, i+j>n} i/(i+j) Aᵢ Bⱼ r^(i+j).

In particular, input powers above n still contribute with j = 0.
This argument applies to every fixed choice of coefficients. The
returned coefficient boxes bound the retained polynomial separately.
An exactly zero argument or constant P has zero analytic tail.

The method permits order and degree up to 64. It uses separate powers
through degree 64 for the two factors but includes contributions up
to degree 128. Magnitudes and the residual sum use 24 extra digits,
with a certified exponential and final outward rounding. Wide boxes
or large radii may give loose bounds or exhaust arithmetic limits.

The [tests](../../crates/numkit/tests/real/complex_series/exponential.rs) use P(z) = az² with
a and z ranging over the square [−1, 1]². They compare exact Gaussian
rational Taylor prefixes with [Acb exponential values](../../crates/numkit/tests/real/complex_functions.txt)
at centers and corners, checking the squared tail and the enlarged
Cartesian image separately. At unit radius the formula gives e/9!
for P(z) = z through degree eight and e/2 for P(z) = z⁶⁴ through
degree 64.

```sh
cargo test --locked --features alloc --test real complex_series::exponential::
```

## Complex sine and cosine remainders

The [paired method](../../crates/numkit/src/real/complex_polynomial/exponential.rs) returns
the formal sine and cosine prefixes and one uniform upper bound M on
the joint Euclidean norm of the two analytic tails. Keep the Cartesian
coefficient enclosures and use the full M for each component of either
polynomial image. The input is a finite complex polynomial and the
domain is a closed box, as for complex exponentials.

Fix one polynomial P in the input family. Set Y = (sin P, cos P),
let Q = (S, C) consist of its exact Taylor prefixes through degree n,
and write J(u, v) = (v, −u). Then E = Y − Q satisfies

    E(0) = 0,      E′ = P′ J E + R,      R = P′ J Q − Q′.

Since J is constant, the integrating factor exp(−P J) gives

    E(z) = ∫₀¹ exp((P(z) − P(tz)) J) R(tz) z dt.

Even though J preserves the Euclidean norm, the exponential of a
complex multiple of J can amplify errors. For Δ = P(z) − P(tz), the
matrix exponential series gives ||exp(Δ J)||₂ ≤ exp(|Δ|) ≤ exp(L).
Here L is the sum of Aᵢ rⁱ over i ≥ 1 from the exponential proof.
The recurrence cancels every coefficient of R below degree n.
Bound ||J qⱼ||₂ by Bⱼ = sup |sⱼ| + sup |cⱼ| over the corresponding
coefficient boxes. Each missing coefficient of a shorter prefix
contributes zero. Integrating the remaining powers gives

    sqrt(|sin(P(z)) − S(z)|² + |cos(P(z)) − C(z)|²)
        ≤ M = exp(L) Σ_{i≥1, j≥0, i+j>n} i/(i+j) Aᵢ Bⱼ r^(i+j).

The method shares the residual sum, certified exponential, outward
rounding and resource limits of the exponential method. The degree
and order limits are both 64.

The [tests](../../crates/numkit/tests/real/complex_series/circular.rs) use exact Gaussian
rational prefixes for P(z) = az² and pairs of [Acb reference boxes](../../crates/numkit/tests/real/complex_functions.txt).
They exercise both possible degree orderings for P(z) = z through
every supported order. For P(z) = i + iz at z = 1 the order-zero
joint error exceeds e. The formula gives e² because both the
amplification factor and the coefficient sum B₀ equal e.

```sh
cargo test --locked --features alloc --test real complex_series::circular::
```

## Complex hyperbolic remainders

For a finite input polynomial P, [`sinh_cosh_series_at` and
`truncated_sinh_cosh_on`](../../crates/numkit/src/real/complex_polynomial/hyperbolic.rs)
apply the [complex sine and cosine construction](#complex-sine-and-cosine-remainders)
to iP. Multiplying a Cartesian coefficient by i exchanges its two
balls and negates the new real center. This maps every coefficient
box exactly, preserving the choice of P without rotating z or its domain.
Because sinh(P) = −i sin(iP) and cosh(P) = cos(iP), the inverse rotation
on the first prefix gives the requested series. For S = sinh(P) and
C = cosh(P), the transformed recurrences give S′ = P′ C and C′ = P′ S.

Formal coefficients through degree n depend only on terms up to n in P.
The analytic bound requires **all** terms of P in the residual calculation.
If (u, v) are the sine and cosine tails at iP, the hyperbolic tails are
(−iu, v). Their joint norm is exactly sqrt(|u|² + |v|²), so the same
bound covers the omitted terms for each input choice on the entire
original box. The coefficient enclosures account separately for rounding
and uncertain inputs. Keep the domain and enlarge each Cartesian component
of either evaluated prefix on a sub-box by the full bound. Order, precision
and reduction limits are those for the circular pair at iP.

The [tests](../../crates/numkit/tests/real/complex_series/hyperbolic.rs) combine the corners of
[Acb exponential boxes](../../crates/numkit/tests/real/complex_functions.txt) at w and −w to
test the coefficients of sinh(c + az) and cosh(c + az) for nonzero c.
For P(z) = (1 + bi)z² they compare exact Gaussian rational prefixes
with both Acb values jointly on samples of an offset box. A degree-64
monomial at unit radius gives bounds e and e/2 at orders 63 and 64.

```sh
cargo test --locked --features alloc --test real complex_series::hyperbolic::
```

## Complex tangent remainders

The [tangent quotients](../../crates/numkit/src/real/complex_polynomial/tangent.rs) use the
[circular](#complex-sine-and-cosine-remainders) or
[hyperbolic](#complex-hyperbolic-remainders) pair for a complex input P.
Fix **one exact choice** of the input coefficients. Write the exact
functions as S + εₛ and C + ε꜀, with S and C their Taylor polynomials
through degree n. The joint tail bound B covers each error in modulus
on the disk |z| ≤ r, where r is the largest modulus in the argument box.
The proof for the pair uses the domain only through this radius.

The formal quotient T is S times the reciprocal of C modulo zⁿ⁺¹.
It requires the constant enclosure of C to exclude zero. For a uniform
bound also require

    G = lower |C₀| − B − Σⱼ₌₁ⁿ cⱼ > 0,

where cⱼ and tⱼ bound |Cⱼ|rʲ and |Tⱼ|rʲ from above. This proves the
denominator has magnitude at least G. An inconclusive test gives
`Unresolved`. Even a single point away from a pole may require a disk
containing a pole. A constant input or a singleton domain at zero has
zero tail once the formal division succeeds.

For the same exact choice of coefficients the low terms of S − TC
vanish by formal division. No cancellation between independently
rounded coefficient boxes is assumed. Therefore

    (S + εₛ)/(C + ε꜀) − T = (εₛ − T ε꜀ − (TC)_{>n})/(C + ε꜀).

The modulus of the right hand side is at most

    (B (1 + Σᵢ₌₀ⁿ tᵢ) + Σᵢ₊ⱼ>ₙ tᵢ cⱼ) / G.

The code accumulates the high product terms with a running sum of the
last i weighted cosine coefficients for each tᵢ. This costs linear
work after quadratic series arithmetic. The degree and order limits
are 64, so the product can reach degree 128. Paired and quotient
coefficients use 24 extra digits before outward recentering. The modulus bound also uses directed interval
arithmetic. Apply it to both Cartesian components on any sub-box.

The [tests](../../crates/numkit/tests/real/complex_series/tangent.rs) compare against the
independent differential equations T′ = P′(1 ± T²), Acb constants,
and exact Gaussian rational prefixes. For P = 1 + i − z at z = i/2,
Acb at 384 bits and series length 12 gives degree-nine tail moduli
below 0.000314176633 and 0.000162728039, using tan(P) and the
exponential quotient for tanh(P). With P = 1 + z⁶⁴/10 at z = 1, the
degree-64 tangent error exceeds 0.0648. Omitting the degree-128
product would give a bound below 0.05. Other cases include real and
imaginary poles, high input terms and boxes with uncertain constants.

```sh
cargo test --locked --features alloc --test real complex_series::tangent::
```

## Formal power series

The [formal operations](../../crates/numkit/src/real/polynomial/formal.rs) return polynomials
modulo xⁿ⁺¹ for n from 0 through 64. The order is inclusive. For example,
the reciprocal of 1 − x through degree two gives 1 + x + x². Its value
at x = 1/2 is 7/4, whereas the function value is 2. The difference
belongs to the analytic tail and is outside the coefficient guarantee.

Write P = Σ aₖ xᵏ. For a constant interval excluding zero, the
reciprocal Q has q₀ = 1/a₀. Matching coefficients of P Q = 1 gives

    qₖ = −(Σ_{j=1}^k aⱼ q_{k−j}) / a₀.

For the remaining operations, start with the constant enclosure on the
whole interval for a₀. The exponential and logarithm use certified
directed endpoints. The logarithm requires the constant interval to be
strictly positive. An input provably outside a domain gives `Domain`.
A constant interval admitting both valid and invalid values gives
`Unresolved`. The sine and cosine use measured ranges including interior
extrema and inherit the circular argument reduction limits.
The hyperbolic pair uses the corresponding measured ranges, including
the minimum of cosh when the constant interval contains zero.

With D = P′, use the ordinary chain rule to get successive coefficients.

| Series | Derivative |
| --- | --- |
| E = exp(P) | D E |
| L = ln(P) | D Q |
| S = sin(P) | D C |
| C = cos(P) | −D S |
| U = sinh(P) | D V |
| V = cosh(P) | D U |

For coefficient k ≥ 1, divide coefficient k − 1 of the derivative by
k. Each convolution uses input degrees at most k and output degrees
strictly below k. Induction therefore gives containment for any fixed
choice of the ball coefficients. Repeated uses can widen the result.
Interval products, fused sums and divisions use outward rounding with
24 guard digits. Final balls cover both interval endpoints at the
requested 1 to 4,096 digits. The recurrences use quadratic work and
linear storage in n, with arithmetic limits propagated on failure.

The [tests](../../crates/numkit/tests/real/ball_series.rs) independently expand integer powers
of a cubic T with zero constant term. Scaling by 12! makes every
coefficient through degree 12 integral for 1/(1+T), exp(T), ln(1+T),
sin(T), cos(T), sinh(T) and cosh(T). The 27 endpoint and center combinations
at three precisions supply 7,371 rational witnesses. For a cubic with nonzero
constant term, the [Arb fixtures](../../crates/numkit/tests/real/ball_series.txt) cover all seven
series through degree 12 at one, 16 and 80 digits. To regenerate with
python-flint 0.9.0 and FLINT 3.6.0, run

```sh
python3 -B tools/real/ball_series.py > crates/numkit/tests/real/ball_series.txt
cargo test --locked --features alloc --test real ball_series::
```

## Real inverse tangent series

The [inverse tangent methods](../../crates/numkit/src/real/polynomial/inverse_tangents.rs)
enclose F = atan(P) or F = atanh(P) for a finite real polynomial P
of degree d. Fix one admissible choice of coefficients aₖ throughout.
Let D = 1 + P² for atan or 1 − P² for atanh. The constant term q₀
comes from monotone endpoint evaluation. For atanh a constant
enclosure wholly outside (−1, 1) gives `Domain`. A partial overlap
gives `Unresolved`, including when rounding alone reaches an endpoint.
Both the constant projection and the range check use 24 guard digits.
For example, an input distance of 10⁻⁸⁵ from a pole may require more
than 16 requested digits even to certify the domain.

For k = 1 through n solve D F′ = P′ in ascending powers and integrate
to obtain the exact prefix Q = Σ qₖ xᵏ. With bᵢ the coefficients of D,

    k qₖ = (k aₖ − Σ_{i=1}^{k−1} bᵢ (k−i) q_{k−i}) / b₀.

Take missing coefficients as zero. The computation encloses each
derivative coefficient before dividing by k. A formal prefix uses
only coefficients through degree n of P and degree n−1 of D.

For a signed remainder on I, enclose P on the hull of I and zero
using [Bernstein controls](#polynomial-ranges) with at most one split.
Square this interval to bound D, retaining D ≥ 1 for atan across zero.
If the lower bound on D is nonpositive, the atanh model returns
`Unresolved`. Values at zero and on I alone can miss a pole in between.
For constant P or I = {0}, the omitted terms contribute exactly zero.

Since F(0) = Q(0), integrate (F − Q)′ = (P′ − D Q′)/D as in the
[logarithm remainder](#reciprocal-and-logarithm-remainders). For
each exact polynomial the numerator vanishes through degree n−1
by the recurrence. No computed interval needs to cancel exactly.
For x in I the full remaining error is

    Σ_{k=n+1}^{n+2d} (aₖ − Σ_{i+j=k} bᵢ j qⱼ / k) xᵏ ∫₀¹ k t^(k−1)/D(tx) dt.

Each integral is a weighted average of 1/D on the segment. Enclose
the terms separately with this reciprocal range and evaluate using
Horner's rule. This finite identity needs no assumption about the
convergence of the infinite Taylor series. For atan(x) at x = 2
and n = 1, it gives −8/3 ≤ atan(2) − 2 ≤ −8/15.

Degree and order are at most 64. The full residual includes powers
through 192. Convolution and the recurrence use O((d+n)²) interval
operations and O(d+n) storage at 24 digits beyond the requested
1 to 4,096. The scalar functions and range check have their own
costs. Arithmetic limits on intermediate powers still apply.

The [tests](../../crates/numkit/tests/real/inverse_tangent_series.rs) check signs, poles, tiny
constants, degree limits and [Arb enclosures](../../crates/numkit/tests/real/inverse_tangent_series.txt)
of coefficients, values and signed errors for 16 corners of a quintic.
To regenerate using python-flint 0.9.0 with FLINT 3.6.0, run

```sh
python3 -B tools/real/inverse_tangent_series.py > crates/numkit/tests/real/inverse_tangent_series.txt
cargo test --locked --features alloc --test real inverse_tangent_series::
```

## Exponential segment integrals

The [integrator](../../crates/numkit/src/real/complex_polynomial/analytic_integral.rs) accepts a
finite polynomial P with complex box coefficients and exact finite endpoints
a and b. Results enclose the integral along the directed segment for every
fixed choice of coefficients. No derivative or tail bound is required from
the caller.

Set Δ = b − a, m = a/2 + b/2 and z(t) = m + t Δ/2. Composition with this
affine polynomial gives a polynomial H(t) = P(z(t)) whose degree is no
larger than that of P. Compute the Taylor coefficients qⱼ of exp(H) at
zero through degree n and a [uniform remainder bound](#complex-exponential-remainders)
M on the real interval [−1, 1], represented by a box of zero imaginary
width. For each fixed P,

    ∫ₐᵇ exp(P(z)) dz = Δ · (Σ qⱼ/(j+1) + ε),    |ε| ≤ M,

where the sum includes just the even indices j ≤ n. This follows by
averaging on [−1, 1]. Odd powers cancel, the mean of each even power is
1/(j+1), and the modulus of the averaged remainder is at most M.
Enlarge both components of the mean by M before complex multiplication by Δ.

All intermediate boxes include roundoff. The computation of H and its
exponential uses 24 extra significant digits. Final multiplication uses
the requested precision.
The degree and order limits are each 64. Equal finite endpoints give zero
after validation. Intermediate arithmetic or exponential certification
can still fail, and interval dependency can widen the result.

The [tests](../../crates/numkit/tests/real/complex_series/analytic_integral.rs) compare affine
examples with Acb endpoint values of the primitive, including reversed
limits and uncertain slopes. For exp(a z²) from −d to d with a and d in
{1, i}, a separate rational series uses terms through index 24. The
omitted terms have first modulus 2/(51·25!) and successive modulus ratios
at most 1/26, so a bound of 4/(51·25!) suffices. Other cases exercise
a short displacement at large offsets, zero length and input limits.

```sh
cargo test --locked --features alloc --test real complex_series::analytic_integral::
```

## Reciprocal and logarithm segment integrals

The [segment methods](../../crates/numkit/src/real/complex_polynomial/analytic_integral.rs)
also integrate 1/P(z) and the principal logarithm of P(z). Use the
same centered parameterization, averaging formula and limits as the
[exponential integral](#exponential-segment-integrals). Keep
Δ = b − a complex and signed. An empty path returns zero after
checking order, precision and endpoint finiteness, even when P(a)
is zero. This case makes no claim about the integrand at a.

For a nonempty path set H(t) = P((a+b)/2 + t Δ/2). Use the
[reciprocal or logarithm remainder](#complex-reciprocal-and-logarithm-remainders)
on the unit disk around t = 0. For each fixed choice of coefficients
the variation of H on that disk is at most the sum of the nonconstant
coefficient moduli. Require that upper bound to be strictly smaller
than the distance from the enclosed H(0) to zero for the reciprocal
or to the closed nonpositive real axis for the logarithm. This rules
out poles and keeps a single principal log branch. The analytic tail
bound for the full interval also bounds the modulus of its mean.
Apply it to both Cartesian components before multiplying by Δ.

A midpoint box wholly in the excluded set gives `Domain`. Partial
contact or an inconclusive disk check gives `Unresolved`. For
example, H(t) = 1 + it avoids zero on [−1, 1] but touches zero at
t = i. Splitting the segment into halves allows certification. Both
methods use one composition and one series through order 0 to 64.
The working precision for these steps is p + 24 for requested precision p. Arithmetic limits propagate.

The [tests](../../crates/numkit/tests/real/guarded_segments.rs) enclose π/4 from 1/(1+z²)
on [0, 1] and 1 − 2 ln(2) from ln(z) integrated from 2 to 1.
Both component radii are below 10⁻¹⁹ at order 64
and p = 28. Other checks include opposite sides of the cut at
distance 10⁻⁸⁰ and the two half segments above. Independent
[Acb quadrature](../../crates/numkit/tests/real/guarded_segments.txt) covers 16 coefficient
corners of a complex cubic in both orientations. The integration
callback forwards Acb's analyticity flag to the logarithm. To
regenerate with python-flint 0.9.0 and FLINT 3.6.0, run

```sh
python3 -B tools/real/guarded_segments.py > crates/numkit/tests/real/guarded_segments.txt
cargo test --locked --features alloc --test real guarded_segments::
```

## Paired segment integrals

The [paired methods](../../crates/numkit/src/real/complex_polynomial/analytic_integral.rs) use
the same centered path and limits as the [exponential integral](#exponential-segment-integrals).
Compute H once, then take K = iH for circular functions or K = H for
hyperbolic ones. Multiplication by i permutes the Cartesian axes and
negates one center, preserving the radii.

Let A₊ and A₋ denote the averages of exp(K) and exp(−K) over [−1, 1].
Each exponential uses its own Taylor polynomial through the requested
order and its own uniform tail. Include the full tail on both axes of
each average, even at order zero. Then form

    U = A₊/2 − A₋/2,    V = A₊/2 + A₋/2.

The hyperbolic integrals are (Δ U, Δ V), since U averages sinh(H) and
V averages cosh(H) when K = H. For K = iH the circular integrals are
(−i Δ U, Δ V) by the identities sinh(iH) = i sin(H) and cosh(iH) = cos(H).
Here Δ is the signed complex displacement of the original segment.

The same fixed polynomial determines both averages. Independent interval
operations can lose correlations, so nearly cancelling exponentials can
give a wide relative error. Large arguments can exceed the limits of either
exponential. Each method requires two exponential series after one affine
composition. A zero-length path returns two zeros after validation.

The [paired tests](../../crates/numkit/tests/real/complex_series/paired_integrals.rs) compare
diagonal affine paths, reversed limits and uncertain slopes with Acb
values of independent primitives. Quadratic arguments use direct Gaussian
rational series on both coordinate axes with the same bound 4/(51·25!)
as the exponential test. A constant argument of 10⁻¹⁵ checks cancellation
in the odd component. Other cases cover zero inputs and resource limits.

```sh
cargo test --locked --features alloc --test real complex_series::paired_integrals::
```

## Exponential remainder

For a finite ball polynomial P, [`truncated_exp_on`](../../crates/numkit/src/real/polynomial/remainder.rs)
returns the same coefficient balls as `exp_series_at` and an additional
interval enclosing the analytic tail. The degree n is 0 to 64. The
domain is a finite closed interval, possibly away from zero. Let r be
its largest endpoint magnitude. The expansion remains centered at zero.

Fix one choice of input coefficients aᵢ. Write Q for the exact Taylor
polynomial of exp(P) through degree n, with coefficients qⱼ. The returned
balls cover each qⱼ. For E = exp(P) − Q the differential equation gives

    E(0) = 0,       E′ = P′ E + R,       R = P′ Q − Q′.

Coefficients below degree n of R vanish by the formal recurrence.
Only products i aᵢ qⱼ with i+j > n remain. Multiplying by exp(−P)
and integrating along the segment from zero to x gives

    E(x) = ∫₀¹ exp(P(x) − P(tx)) R(tx) x dt.

Let Aᵢ and Bⱼ bound the magnitudes of the corresponding input and
retained coefficients. For |x| ≤ r and 0 ≤ t ≤ 1 the absolute change
in P is at most M = Σ_{i≥1} Aᵢ rⁱ, since 0 ≤ 1−tⁱ ≤ 1. The constant
term cancels. Integrating t^(i+j−1) yields

    |E(x)| ≤ exp(M) Σ_{i≥1, j≥0, i+j>n} (i/(i+j)) Aᵢ Bⱼ r^(i+j).

This finite sum covers powers of the input above n and all omitted
products involving retained coefficients. Its maximum possible degree
is 128. For P(x) = x only the term j = n remains, giving the familiar
exp(r) r^(n+1)/(n+1)! when Bₙ = 1/n!. Constant inputs and r = 0 give
zero analytic tail even when the retained coefficients have uncertainty.

The implementation uses outward-rounded interval Horner evaluation
and a certified exponential. As with the formal method, it accepts
1 to 4,096 digits and uses 24 guard digits. Exponent, intermediate
and certification limits propagate. A large M can cause failure even
when exp(P) is small on the requested interval. On success, add the
symmetric tail interval to the polynomial enclosure on that interval
or a subinterval. The same bound need not apply to derivatives or to
an unknown remainder on the input P.

The [tests](../../crates/numkit/tests/real/exp_remainder.rs) cover degree-128 terms, leading
zeros in Q, intervals excluding zero, overflow and domain checks. For
a degree-five polynomial with four uncertain coefficients, the [Arb
fixtures](../../crates/numkit/tests/real/exp_remainder.txt) enclose all 16 corners at nine points.
The generator evaluates both exp(P(x)) and the difference after direct
evaluation of the degree 0, 2, 5 and 8 prefixes. The Rust tests check
the analytic tail separately and the full value at three precisions.
To regenerate using python-flint 0.9.0 and FLINT 3.6.0, run

```sh
python3 -B tools/real/exp_remainder.py > crates/numkit/tests/real/exp_remainder.txt
cargo test --locked --features alloc --test real exp_remainder::
```

## Positive square roots and reciprocal square roots

The [root operations](../../crates/numkit/src/real/polynomial/roots.rs) require P(0) > 0,
including for the direct square root. A wholly nonpositive constant
box gives `Domain`, and uncertain positivity gives `Unresolved`.
The formal methods enclose the coefficients about zero. The truncated
models additionally require a Bernstein enclosure R of P strictly above
zero on the hull of zero and the domain. This test allows one subdivision
and can be inconclusive. It returns `Unresolved` even for a safe endpoint
if a segment to it reaches zero.

Fix an input polynomial P with coefficients aᵢ. Write σ = 1 for the
positive root and σ = −1 for its reciprocal. Then F = P^(σ/2) satisfies
2P F′ = σP′ F. For its Taylor prefix Q of degree n, take q₀ = F(0)
and define, for k ≥ 1,

    bₖ = Σ_{i+j=k, i≥1, 0≤j≤n} (σi − 2j) (aᵢ/a₀) qⱼ / (2k).

For k ≤ n, matching coefficients gives qₖ = bₖ. Normalization by a₀
removes a common scale before products with qⱼ. Directed arithmetic
encloses each coefficient by induction. For k > n, the residual
σP′Q − 2P Q′ has coefficient 2k a₀ bₖ at degree k−1. Its lower
coefficients vanish. Integrating the derivative of (F − Q)/F from
zero to x gives the exact identity

    F(x) − Q(x) = Σ_{k=n+1}^{n+degree(P)} bₖ xᵏ Wₖ(x),
    Wₖ(x) = ∫₀¹ k t^(k−1) a₀ F(x) / (P(tx) F(tx)) dt.

The weights k t^(k−1) are nonnegative and integrate to one. For the
reciprocal root the other factor is a₀/√(P(x) P(tx)), enclosed by
a₀/R. For the direct root it lies in (a₀/R) · (√R/√R), with the two
square roots ranging independently. Apply the appropriate interval
to each coefficient before Horner evaluation. This includes terms
through degree 128. The sign of Q is unrestricted, and no complex
disk of convergence is required. A constant input or singleton
domain {0} has zero tail.

Use order 0 through 64 and precision 1 through 4,096 digits. Enclosures
use 24 guard digits and propagate arithmetic limits. Work is quadratic
in the input degree and order in units of interval arithmetic.

The [tests](../../crates/numkit/tests/real/root_series.rs) check exact squares, signed degree-128
residuals, scales near both exponent limits, and the negative prefixes
of √(1 + 4x) and 1/√(1 + 4x) at x = 1. [Arb bounds](../../crates/numkit/tests/real/root_series.txt)
cover the coefficients, values and signed errors for 16 coefficient
corners of a degree-five polynomial. Regenerate with python-flint
0.9.0 and FLINT 3.6.0.

```sh
python3 -B tools/real/root_series.py > crates/numkit/tests/real/root_series.txt
cargo test --locked --features alloc --test real root_series::
```

## Inverse sine and cosine series

The [real inverse functions](../../crates/numkit/src/real/polynomial/inverse_sines.rs) use
the following derivatives for a polynomial P. Set R = 1/√D.

| F | D | F′ | Required P for nonconstant inputs |
| --- | --- | --- | --- |
| asin(P) | 1 − P² | P′ R | (−1, 1) |
| acos(P) | 1 − P² | −P′ R | (−1, 1) |
| asinh(P) | 1 + P² | P′ R | all real |
| acosh(P) | P² − 1 | P′ R | (1, ∞) |

Monotone endpoint evaluation bounds F(0). A constant polynomial may
include either endpoint of [−1, 1] for asin or acos and one for acosh.
If P(0) misses the closed domain the result is `Domain`. Partial
overlap gives `Unresolved`. For a nonconstant polynomial, require
the strict condition in the table even at order zero. Check it at
zero for a formal prefix and throughout the hull of zero and the
requested interval I for a signed error. The path check uses
[Bernstein controls](#polynomial-ranges) with at most one split.
Outward rounding or an inconclusive check can give `Unresolved`
even when the true image is strictly inside.

Fix one admissible P of degree d. For n ≥ 1 compute the exact
coefficients rᵢ of R through n−1 using the [reciprocal square root
recurrence](#positive-square-roots-and-reciprocal-square-roots).
Convolving with ±P′ and integrating term by term determines all
coefficients of F through n. For a remainder, keep every term of D
through degree 2d. Apply the same recurrence to this fixed prefix
to get residual coefficients bᵢ, n ≤ i ≤ n−1+2d. For any y between
zero and x in I, the reciprocal square root identity gives

    R(y) = Σ_{i<n} rᵢ yⁱ + Σ_{i≥n} bᵢ yⁱ Wᵢ(y),
    Wᵢ(y) = ∫₀¹ i s^(i−1) D(0) / √(D(y) D(sy)) ds.

Let J enclose D along the full path, with inf J > 0. Both D(y)
and D(sy) belong to J, so their geometric mean belongs to J too.
Thus Wᵢ(y) is in D(0)/J for every y. Enclose each bᵢ Wᵢ(y)
separately before convolution, allowing the factors to vary with y.

Writing P = Σ aⱼ xʲ, each term in x F′(tx) with k = i+j > 0
has the form ±j aⱼ xᵏ t^(k−1) times rᵢ or bᵢ Wᵢ(tx).
Integrate in t from zero to one. Since k t^(k−1) is nonnegative
with integral one, the average of the varying factor stays within
the same enclosure. Divide each convolved coefficient by k, keep
degrees through n and evaluate the remaining terms on I with
Horner's rule. At n = 0 use 1/√J directly in this last integral.
Neither step assumes convergence of an infinite series.

Degrees d and n run through 64, giving integrated terms through
n−1+3d ≤ 255 for n ≥ 1. The recurrence and convolution use
O((d+n)²) interval operations with O(d+n) storage and 24 guard
digits beyond the requested 1 to 4,096. Range and scalar evaluations
have separate costs. Intermediate arithmetic limits propagate.

The [tests](../../crates/numkit/tests/real/inverse_sine_series.rs) cover endpoint policies,
tiny values, real continuation beyond the Taylor disk and an order-64
model of asin(3/5 + (x⁶³+x⁶⁴)/8). At x = 1, the degree-255 term
alone contributes (15875/212795392) times [1,256/111] to the error
bound. [Arb fixtures](../../crates/numkit/tests/real/inverse_sine_series.txt) compare all four
functions at 16 uncertain quintic corners. To regenerate using
python-flint 0.9.0 with FLINT 3.6.0, run

```sh
python3 -B tools/real/inverse_sine_series.py > crates/numkit/tests/real/inverse_sine_series.txt
cargo test --locked --features alloc --test real inverse_sine_series::
```

## Sine and cosine remainders

For the same finite real input and limits as above,
[`truncated_sin_cos_on`](../../crates/numkit/src/real/polynomial/remainder.rs) returns two
polynomials with a shared bound on the Euclidean length of the joint
analytic error. Each component therefore has a valid additive tail on
the entire domain. Coefficient uncertainty stays in the two polynomials.

Fix the input coefficients and let Y = (sin(P), cos(P)), in radians.
Write Q for its degree n Taylor polynomial and J(u,v) = (v,−u).
Then E = Y − Q satisfies

    E(0) = 0,       E′ = P′ J E + R,       R = P′ J Q − Q′.

The recurrence cancels all residual coefficients below degree n.
Integrating gives

    E(x) = ∫₀¹ exp((P(x) − P(tx)) J) R(tx) x dt.

For real arguments the matrix exponential is a rotation, which preserves
length. The same integrated residual sum as above therefore suffices
without amplification,

    ‖E(x)‖₂ ≤ Σ_{i≥1, j≥0, i+j>n} (i/(i+j)) Aᵢ Bⱼ r^(i+j).

Set B₀ = 1, since Y(0) lies on the unit circle. For j ≥ 1, bound the
length of the coefficient vector by the sum of the two component
magnitudes, rounded outward. Missing leading zeros contribute nothing.
If Q is constant then Y and Q are both unit vectors, so their distance
is also at most two. The implementation uses the smaller of the two
bounds in this case. Intermediate arithmetic and argument reduction of
the constant term can still reach their limits.

The [tests](../../crates/numkit/tests/real/trig_remainder.rs) compare with [Arb
fixtures](../../crates/numkit/tests/real/trig_remainder.txt) for the values and squared joint
error across 16 coefficient corners at nine points, at orders 0, 2, 5
and 8. They also check unequal prefix degrees, zero tails, a residual
of degree 127 and rejection of evaluations outside the domain. To
regenerate using python-flint 0.9.0 and FLINT 3.6.0, run

```sh
python3 -B tools/real/trig_remainder.py > crates/numkit/tests/real/trig_remainder.txt
cargo test --locked --features alloc --test real trig_remainder::
```

## Hyperbolic sine and cosine remainders

[`truncated_sinh_cosh_on`](../../crates/numkit/src/real/polynomial/remainder.rs) returns two models
sharing a symmetric additive tail. Use the same finite polynomial P,
domain radius r and Taylor order n as in the [exponential proof](#exponential-remainder).
Set Y = (sinh(P), cosh(P)) and J(u,v) = (v,u). The derivative is P′ J Y.
For its exact prefix Q, the same variation of constants argument as
for [sine and cosine](#sine-and-cosine-remainders) gives

    Y(x) − Q(x) = ∫₀¹ exp((P(x) − P(tx)) J) (P′ J Q − Q′)(tx) x dt.

J preserves Euclidean norms and has eigenvalues ±1. Thus
‖exp(Δ J)‖₂ = exp(|Δ|) for real Δ. With L = Σ_{i≥1} Aᵢ rⁱ and
Aᵢ an upper bound on |aᵢ|, we have |P(x) − P(tx)| ≤ L for every
0 ≤ t ≤ 1. Bound each prefix coefficient vector by the sum Bⱼ of its
component magnitudes, including j = 0. The joint tail then satisfies

    ‖Y(x) − Q(x)‖₂ ≤ exp(L) Σ_{i≥1, j≥0, i+j>n} (i/(i+j)) Aᵢ Bⱼ r^(i+j).

All input coefficients contribute to the majorant even when i > n.
Constant inputs and the singleton domain {0} have zero tail. The bound
can overflow or exceed the available precision or argument reduction
budget. These failures propagate. The order limit is 64 and the supported
precision range is 1 through 4,096 digits.

For P = 4 + x at x = 1 and n = 0, both differences from the constant
values exceed 45 by summing the positive power series differences
through degree 11. Thus the joint error exceeds e⁴. The formula gives
e⁵ from B₀ = e⁴ and amplification e, before outward rounding.

The [tests](../../crates/numkit/tests/real/trig_remainder.rs) check this growth, omitted degree-64
terms, uncertain constants, limits and [Arb samples](../../crates/numkit/tests/real/hyperbolic_remainder.txt)
at 16 coefficient corners and nine points. Regenerate the samples with
python-flint 0.9.0 and FLINT 3.6.0.

```sh
python3 -B tools/real/trig_remainder.py --hyperbolic > crates/numkit/tests/real/hyperbolic_remainder.txt
cargo test --locked --features alloc --test real trig_remainder::
```

## Reciprocal and logarithm remainders

For a finite real ball polynomial P of degree d and an interval I, the
[reciprocal and logarithm methods](../../crates/numkit/src/real/polynomial/quotient.rs) check
the constant term as in the formal methods. The reciprocal accepts
either sign and the logarithm requires a strictly positive value.
For a constant P or I = {0}, the analytic error is zero.

Otherwise, bound P on the hull of I and {0} using [Bernstein
controls](#polynomial-ranges) and at most one subdivision. Call this
range D. If D contains zero, return `Unresolved`. A second interval
away from a pole can still fail this check if the path from zero
passes through the pole. Even a pole-free path can require tighter
bounds than one subdivision provides. On success D certifies the
sign for every point of every segment from zero to x in I.

Fix one choice of coefficients aᵢ in the input balls. Let Q have the
exact coefficients qⱼ through degree n of the corresponding function.
For the reciprocal, P Q = 1 through degree n, so

    1/P(x) − Q(x) = −Σ_{i+j>n} aᵢ qⱼ x^(i+j) / P(x).

Evaluate the discarded terms of the finite product on I, negate and
divide by D. This preserves useful signs, for example the remainder
after degree three for 1/(1−x) on [0, 1/2] lies in [0, 1/8].

For E = ln(P) − Q, we have E(0) = 0 and E′ = (P′ − P Q′)/P. The
coefficients of the numerator below degree n vanish. Write aₖ = 0
for k > d. Integrating each remaining term along t ↦ tx gives

    cₖ = aₖ − (1/k) Σ_{i+j=k} j aᵢ qⱼ,
    E(x) = Σ_{k=n+1}^{n+d} cₖ xᵏ ∫₀¹ k t^(k−1) / P(tx) dt.

The weight k t^(k−1) is nonnegative and integrates to one, so each
integral lies in 1/D. Divide each cₖ enclosure independently by D,
evaluate by Horner's rule and multiply by I^(n+1). The high terms
of P itself contribute even when Q is zero. These finite residual
identities hold outside the radius of convergence of the infinite
series whenever the real path passes the sign check.

Both methods allow d and n through 64, hence powers through 128.
They use 24 guard digits beyond the requested 1 to 4,096 digits and
propagate arithmetic limits. The interval tail covers values on I
and its subintervals. It excludes any error from replacing an
underlying function with the finite input P.

The [tests](../../crates/numkit/tests/real/quotient_remainder.rs) check signs, an interior pole,
zero tails, orders 63 and 64 with a degree-64 input, and intervals
beyond the radius of convergence. [Arb
fixtures](../../crates/numkit/tests/real/quotient_remainder.txt) cover the functions and signed
errors at nine points over 16 coefficient corners, for orders 0, 2, 5
and 8 at three working precisions. To regenerate using python-flint
0.9.0 and FLINT 3.6.0, run

```sh
python3 -B tools/real/quotient_remainder.py > crates/numkit/tests/real/quotient_remainder.txt
cargo test --locked --features alloc --test real quotient_remainder::
```

## Tangent and hyperbolic tangent remainders

The [formal quotients](../../crates/numkit/src/real/polynomial/tangent.rs) use either the
[circular](#sine-and-cosine-remainders) or the
[hyperbolic](#hyperbolic-sine-and-cosine-remainders) pair. Fix one
input polynomial P and let S and C be the exact degree-n prefixes
of the pair evaluated at P. If c₀ is nonzero the formal quotient Q
exists uniquely. Its coefficients satisfy

    qₖ = (sₖ − Σ_{i=1}^k cᵢ q_{k−i}) / c₀.

Absent coefficients contribute zero. Interval induction encloses all
coefficients of Q. For the hyperbolic pair the constant divisor is at
least one and q₀ lies in [−1,1]. If the circular constant enclosure
cannot exclude zero, division returns `RealError::Unresolved`.

Write εs and εc for the analytic tails of S and C. For each x in the
real domain the exact error is

    (S + εs)/(C + εc) − Q = (εs − (CQ)_{>n} − εc Q)/(C + εc).

All powers through n in S − CQ cancel. The [discarded product](#finite-polynomial-products)
includes powers n+1 through 2n, up to 128. The two symmetric tail
enclosures and a Horner enclosure of Q bound the rest of the numerator.
Exact constant inputs and the singleton domain {0} have zero tail.

For tangent, bound P over the hull of zero and the domain using Bernstein
controls with one subdivision. Enclose the cosine over this range before
inverting. If the enclosure contains zero the result is `Unresolved`,
even if a requested subinterval beyond a pole is itself safe. A strictly
negative cosine is admissible. For hyperbolic tangent the reciprocal
of the true denominator always lies in [0,1]. These are direct real
error bounds on finite prefixes. They imply no convergence disk in
the complex plane. For example a model for tanh(x) at x = 2 bounds
the error even though the poles ±iπ/2 are closer to the origin.

Use order 0 through 64 and precision 1 through 4,096 digits. The quotient
and denominator test use up to 24 extra digits within this precision
range. The paired kernels retain their own guard digits, reduction and
growth limits. The computation uses quadratic arithmetic work in the
input degree and retained order. Unrepresentable bounds propagate.

The [tests](../../crates/numkit/tests/real/tangent_series.rs) cover rational odd coefficients,
poles, a low-precision ambiguity, both signs of cosine, a signed
degree-128 product, wide inputs and limits. [Arb bounds](../../crates/numkit/tests/real/tangent_series.txt)
cover coefficients, values and signed errors for 16 choices of input
coefficients. The references use Arb's tangent series and the ratio
(exp(2P) − 1)/(exp(2P) + 1) for hyperbolic tangent. Regenerate with
python-flint 0.9.0 and FLINT 3.6.0.

```sh
python3 -B tools/real/tangent_series.py > crates/numkit/tests/real/tangent_series.txt
cargo test --locked --features alloc --test real tangent_series::
```

## Integrals of ball polynomials

For a finite real polynomial P = Σ cₖ xᵏ, each admissible choice of
the ball coefficients is fixed throughout integration. A
`TruncatedPolynomial` also supplies a uniform interval T enclosing the
additive error on its entire domain. For a finite `BallPolynomial` take
T = {0}. All the functions represented by these models are integrable
on their certified intervals.

The [integrator](../../crates/numkit/src/real/polynomial/integral.rs) checks that both endpoints
a, b are finite and lie in the certified domain, then returns zero if
they coincide. Otherwise the mean value of the additive error lies
in T. The monomial average follows by factoring the difference of
endpoint powers. Thus the signed integral lies in

    (b − a) (T + Σ cₖ Dₖ/(k+1)),      Dₖ = Σ_{j=0}^k aʲ b^(k−j).

Multiplication by the signed width accounts for reversed endpoints,
including reversal of an asymmetric remainder. This avoids subtracting
nearly equal rounded antiderivative values. For endpoints u, v ordered
by |u| ≤ |v|, set G₁ = 1 and D₀ = 1. Pair consecutive powers using

    D₂ₘ₋₁ = (u + v) Gₘ,
    D₂ₘ = v D₂ₘ₋₁ + u^(2m),
    Gₘ₊₁ = v² Gₘ + u^(2m).

These identities follow by grouping the even and odd powers of u.
Since v(u + v) ≥ 0, both additions involving u^(2m) have nonnegative
terms. The sum u + v is taken directly from the supplied endpoints,
so odd powers over a symmetric interval cancel exactly. Every operation
uses outward rounding at 24 digits beyond the requested 1 to 4,096,
with a final outward rounding. The cost is linear in the retained
degree, at most 64. Arithmetic limits can still affect intermediate
powers. Higher integration precision leaves the original coefficient
and tail uncertainty in place.

The [tests](../../crates/numkit/tests/real/model_integral.rs) compare all 65 monomial degrees
with integer witnesses in both orientations. They include close and
nearly opposite endpoints, signed tails, domain checks and arithmetic
limits. [Arb references](../../crates/numkit/tests/real/model_integral.txt) use antiderivative
differences for exp(x), sin(x), cos(x), 1/(1+x) and ln(1+x).
For 1/(1+x²) on [0,1], shift the denominator to each half's midpoint,
form two order-64 reciprocal models on [−1/4,1/4] and add the two
integral enclosures. The result includes the independently computed
π/4 interval with width below 10⁻³⁵. To regenerate the references with
python-flint 0.9.0 and FLINT 3.6.0, run

```sh
python3 -B tools/real/model_integral.py > crates/numkit/tests/real/model_integral.txt
cargo test --locked --features alloc --test real model_integral::
```

## Reproduce the endpoints

Run from the workspace root. Rust tests read [committed decimal
endpoints](../../crates/numkit/tests/real/reference-v1.txt) and require no Python installation.

```sh
cargo test --locked --features alloc --test real
cargo test --locked -p numkit --features alloc --test interval --test interval_context --test interval_round --test rational
```

To regenerate the fixture in an isolated Python environment, use the
python-flint 0.9.0 wheel with FLINT 3.6.0.

```sh
work=$(mktemp -d)
python3 -m venv "$work/venv"
"$work/venv/bin/python" -m pip install --only-binary=:all: python-flint==0.9.0
"$work/venv/bin/python" tools/real/reference.py > "$work/reference-v1.txt"
cmp crates/numkit/tests/real/reference-v1.txt "$work/reference-v1.txt"
```

The [generator](../../tools/real/reference.py) uses Python fractions for five exact
cases and Arb at 640 bits for 23 more. Inputs are deterministic integers
and ratios. It computes the power difference with Arb powers while Rust
uses exp and ln. Each binary lower and upper endpoint is converted to an
exact fraction. Integer division rounds outward to 140 decimal places,
including for negative values. The generator parses the exported strings
back as fractions, verifies both inequalities and rejects a width above
10⁻¹⁴⁰. No binary64 conversion or midpoint formatting enters this path.

## Complex segment integrals

The [segment integrator](../../crates/numkit/src/real/complex_polynomial/integral.rs) applies to
finite polynomials f(z) = Σ cₖ zᵏ with complex box coefficients.
Fix one choice of all coefficients throughout the segment. Every such
polynomial is entire and has the global primitive Σ cₖ z^(k+1)/(k+1).
This avoids any hypothesis about analyticity of a user callback.

For exact finite complex endpoints a and b use the identity

    ∫ₐᵇ f(z) dz = (b − a) Σ cₖ Dₖ/(k+1),
    Dₖ = Σ_{j=0}^k aʲ b^(k−j).

This follows by factoring b^(k+1) − a^(k+1). The complex displacement
b − a includes the orientation and is formed directly from the given
points. The computation never subtracts two rounded primitive values.
If the endpoints coincide the result is zero.

To use the same arithmetic for either orientation, order the endpoints
lexicographically by real and then imaginary part, calling them u and v.
Each Dₖ is symmetric in its arguments. Group even and odd powers of u
with G₁ = 1 to obtain

    D₂ₘ₋₁ = (u + v) Gₘ,
    D₂ₘ = v D₂ₘ₋₁ + u^(2m),
    Gₘ₊₁ = v² Gₘ + u^(2m).

Here Gₘ = Σ_{j=0}^{m−1} u^(2j) v^(2m−2−2j). These polynomial identities
hold over the complex numbers. Opposite endpoints give D₂ₘ₋₁ = 0 even
at finite precision. Each operation uses outward complex boxes, with
positive real integer division on the individual components. The method
uses 24 extra digits and rounds outward to the requested precision.
It requires linear work in the degree and constant additional boxes.
Cancellation and repeated use of boxes may widen the result. Intermediate
powers can still exhaust arithmetic limits.

The [tests](../../crates/numkit/tests/real/complex_polynomial/integral.rs) use direct Gaussian
rational differences of primitive values for all degrees through 64
in both orientations. They also include 125 choices of independent
quadratic coefficients, exact odd cancellation, a short translated
segment, invalid precision and nonfinite coordinates.

```sh
cargo test --locked --features alloc --test real complex_polynomial::integral::
```

## Piecewise polynomial paths

The [path integrator](../../crates/numkit/src/real/complex_polynomial/integral.rs) accepts m + 1
exact finite complex vertices z₀ through zₘ and m finite polynomials.
The polynomial fⱼ uses the **global** coordinate z on the oriented
straight edge from zⱼ to zⱼ₊₁. Each coefficient is chosen independently
per piece and remains fixed on its edge. The vertices specify a
continuous path. The values of neighboring polynomials need not agree
at a join since changing the integrand at a point does not affect the
integral. A repeated vertex contributes a zero-length edge. With only
one vertex the empty sum gives zero.

Apply the [segment identity](#complex-segment-integrals) separately
on each edge. For a primitive Fⱼ of fⱼ the exact result is

    Σ_{j=0}^{m−1} (Fⱼ(zⱼ₊₁) − Fⱼ(zⱼ)).

Reversing both slices negates this value. With one fixed polynomial
throughout, the sum telescopes. With different pieces, even a closed
path can give a nonzero result. For example, traveling from 0 to 1 + i
with f = 1 and returning with f = i gives 2. Repeating the same box
on two edges still admits independent coefficient choices, so exact
cancellation of a shared uncertain polynomial can be lost.

The method checks the path shape and finiteness before integration.
It permits 0 to 64 pieces and degree at most 64 on each edge. The
segment evaluations and the two directed
interval sums use 24 additional digits. Convert the sums to balls at
the requested precision only at the end. The arithmetic work is linear
in the number of vertices and total number of coefficients with
constant additional box storage. Arithmetic limits still apply.
No quadrature error estimate or global analytic continuation across
joins is required for this finite polynomial model.

The [tests](../../crates/numkit/tests/real/complex_polynomial/integral.rs) independently evaluate
Gaussian rational primitive differences on a triangle. The three
polynomials are az² + b, cz and d with five samples per coefficient,
giving 625 choices in both orientations at each of three precisions.
Other cases cover a nonzero closed integral, repeated vertices,
cancellation, malformed paths and the segment, degree and precision
limits.

```sh
cargo test --locked --features alloc --test real complex_polynomial::integral::
```

## Improper integrals on rays

[`integrate_ray`](../../crates/numkit/src/real/ray.rs) assumes one locally integrable function
throughout the run. Given a positive-length initial interval [a,b],
the right ray covers [a,+∞) and the left ray covers (−∞,b]. Both
integrals use increasing orientation. The panel callback must bound
the **integral** over every requested closed interval. One option is
a certified function range times an enclosure of the panel length.
For a smoother function use a validated rule with a proved derivative
bound or a Taylor model with a uniform remainder.

At the current cutoff c, put x = c + t on the right and x = c − t on
the left. The caller must establish f(x) ∈ E w(t) for every t ≥ 0, for
one finite signed envelope E and one of these nonnegative weights.

| Tail | Weight w(t) | Conditions | Integrated weight |
| --- | --- | --- | --- |
| `Power` | (1 + t/s)⁻ⁿ | s > 0, integer n ≥ 2 | s/(n−1) |
| `Exponential` | exp(−r t) | r > 0 | 1/r |

Both weights imply absolute convergence. Integrate the two endpoint
inequalities with outward arithmetic. On the left ray the reversed
t limits cancel the minus sign in dx. The power exponent enters only
as n−1 and can use the full supported `u32` range. Finite samples
cannot establish the unbounded estimate. The result is conditional
on both callbacks satisfying these obligations.

Refine the widest contribution that allows progress, prioritizing the
tail on a tie. Split a finite panel at a rounded strictly interior mean,
or move c to twice its distance from the fixed endpoint, rounded away
from that endpoint. Evaluate the new slab between the cutoffs and
recompute the tail. Check that the two replacement integrals together
overlap the previous contribution, even when the rest of the integral
has much wider uncertainty. Reject disjoint bounds. Sum finite panels
outward with twelve extra digits. At the requested precision add the
current tail and intersect with all previous complete enclosures.
Only the upward width of this intersection determines success.

A zero budget still evaluates both initial contributions. At most 255
steps add one panel each, using at most two more callbacks per step.
After s steps, storage is O(s+1) intervals and scanning the contributions
and recomputing sums costs O((s+1)²) arithmetic operations, excluding
callback work. Precision is 1 through 4,096. Nonzero arguments and
callback values need at most 4,096 digits and absolute adjusted exponent
at most 16,384, bounding the input scale by 20,479. Zeros are normalized.
When no uncertain contribution can be refined within those coordinate
limits, return `Stalled`. A callback returning `RealError::Unresolved`
after initialization retains the last complete certificate. Without
an initial proof this error propagates.

The [tests](../../crates/numkit/tests/real/ray.rs) check both orientations of the Cauchy integral
against π/2, signed exponential integrals, exact cancellation, overlapping
totals with contradictory local contributions, callback counts, stalls,
invalid decay laws and incomplete refinements.

## Finite endpoint singularities

[`integrate_endpoint`](../../crates/numkit/src/real/ray/endpoint.rs) takes a closed panel [l,r]
with l < r. A singular endpoint e < l gives the integral over (e,r],
and e > r gives the integral over [l,e). Both run from left to right.
The caller supplies certified finite panel integrals for one locally
integrable function f. At cutoff c let h = |c−e| and x = e + t on
the right of e or x = e − t on the left. For every 0 < t ≤ h the
caller must prove

```text
f(x) ∈ E × (t/h)^(−a/b),   0 ≤ a < b.
```

Here E is a finite signed interval and a, b are `u32` integers. The
weight is positive and integrates to h b/(b−a), proving absolute
convergence. On the left of e, reversing the limits cancels the
minus sign in dx. The solver subtracts the exact coordinates in both
rounding directions and multiplies E by that interval before applying
the positive factor b/(b−a). If h enters the caller's proof, use exact
arithmetic or enclose it. A rounded estimate can invalidate the bound.
For instance, to integrate 1/√t use a/b = 1/2 and enclose 1/√h in E.

The [half-line refinement rules](#improper-integrals-on-rays), limits
and stopping conditions apply with one change. Each extension requires
a rounded mean strictly between c and e. The solver never asks for a
panel containing e or a bound at zero distance. A new slab and tail must
together overlap the previous tail. The [tests](../../crates/numkit/tests/real/endpoint_integral.rs)
check both signs and sides, verify the two contributions by exact
rational squaring, and exercise rounded distances, cancellation,
near-divergent powers, stalled midpoints and interrupted extensions.

## Scalar interval Newton certificates

The [solver](../../crates/numkit/src/real/newton.rs) assumes a continuously differentiable real
function on the closed domain. For each current interval X = [a, b],
the callbacks must supply inclusion bounds for f(X) and f′(X). A range
excluding zero eliminates X. Otherwise choose m in X by rounding the
mean and clamping to the original endpoints. Use the intersection F of
the enclosures for f(X) and f({m}) as a bound for f(m). Let D enclose
the derivative on X. When D excludes zero, every root in X lies in
N = m − F / D by the mean value theorem. Outward rounding of the
interval quotient and subtraction preserves containment. Replacing X
by its intersection with N therefore retains all original roots.

To see why strict inclusion suffices, reverse the signs of f and D
if necessary so D has lower bound d > 0. If N lies strictly inside X,
then a < m − f(m)/d < b. Consequently f(a) ≤ f(m) − d(m − a) < 0
and f(b) ≥ f(m) + d(b − m) > 0. Continuity gives existence and strict
monotonicity gives uniqueness. An exact zero at m also suffices when D
excludes zero. On a singleton candidate an exact zero proves a single
distinct root regardless of multiplicity. A singleton intersection
without an existence proof may be spurious, as the
[boundary test](../../crates/numkit/tests/real/newton.rs) demonstrates with loose bounds on x − 2.

For cos(x) − x on [0, 1], the derivative −sin(x) − 1 is negative.
The tests require each certificate at 16, 34 and 64 significant digits
to contain a separate bracket at adjacent 80-place decimals. Reproduce
the bracket sign check with the python-flint environment described above.

```python
from flint import arb, ctx

ctx.prec = 512
n = 73908513321516064165531208767387340401341175890075746496568063577328465488354759
a, b = arb(n) / 10**80, arb(n + 1) / 10**80
if not (a.cos() - a > 0 and b.cos() - b < 0):
    raise ValueError("Arb did not establish opposite signs")
```

## Rectangular winding counts

The [rectangle test](../../crates/numkit/src/real/complex_polynomial/winding.rs) follows the
bottom, right, top and left edges counterclockwise. Each edge has
one exact fixed coordinate. Enclose the varying coordinate by a ball,
then evaluate P by complex interval Horner arithmetic. If the resulting
box leaves either component strictly positive or strictly negative,
the image lies in an open half-plane avoiding zero. If neither this
nor the optional variation test below proves a sign, split the
original closed segment at a common interior decimal point. The
reverse traversal on top and left also reverses the order of the
children. Rounding can widen an argument box but cannot open a gap.

Choose one label for each accepted piece. Use 0, 1, 2 and 3 for
positive real, positive imaginary, negative real and negative
imaginary component, respectively. Each label ℓ describes arguments
within one quarter turn of ℓπ/2. The inequalities are strict. For
every fixed admissible polynomial, consecutive pieces share a
nonzero endpoint image. Their labels therefore agree or are adjacent
modulo four, including the last and first labels.

Lift the angle on the first piece to its open interval of length π.
Continue on each following piece by lifting the new center direction
by the unique step −1, 0 or 1 quarter turn giving overlapping intervals.
The angle at the shared endpoint belongs to both lifted intervals.
After closing the cycle, the same starting value has a lifted angle
shifted by the sum of the steps in quarter turns. Thus the sum divided
by four is the winding number. By the argument principle it counts
the roots inside with multiplicity, even if the leading coefficient
can vanish. All coefficient choices share this certificate. The test
returns `None` if the family admits the zero polynomial.

The degree limit is 64. The context sets the precision.
For a shared budget of s ≤ 1,024 splits, at most 4 + 2s pieces are
visited and at most 4 + s labels stored. The work is O((1+s)(1+d))
interval operations for degree d, with O(1+s+d) extra storage.
If no split remains or rounding prevents a strict midpoint, `None`
leaves the count undecided. Arithmetic errors in the ordinary test
propagate.

### Variation on high-degree pieces

Reusing the same interval argument in Horner's rule can widen the
image considerably. At degree eight or above, try a [second
enclosure](../../crates/numkit/src/real/complex_polynomial/winding/variation.rs) on each
inconclusive piece before splitting it. This threshold limits extra
work for small polynomials. The test needs no additional splits.

Write m for the represented center of the argument box and r for
the radius of its varying coordinate. Outward ball conversion covers
both endpoint distances even if m differs from the exact midpoint.
Thus |w−m| ≤ r on the whole piece. Enclose |m| from above by U
using the complex modulus. For a fixed realization of the current
Horner prefix A, let M bound |A(m)| and δ bound |A(w)−A(m)|.
Starting from zero, B(w) = w A(w) + a gives

    B(w) − B(m) = w (A(w) − A(m)) + (w − m) A(m),
    δ_new = (U + r) δ + r M,
    M_new = U M + C,

where C bounds |Re a| + |Im a|. Compute the nonnegative majorants
once per coefficient and round every operation upward. Perform a
point Horner evaluation at m with the original coefficient boxes
and enlarge each component by δ. If the resulting image has a
strict sign in either coordinate, its label certifies the entire
piece. If δ ≥ M even an exact center cannot give a strict sign by
this rule, so the extra evaluation can be skipped. Any arithmetic
failure in this optional test leaves ordinary bisection available.

For zᵈ on [−1,1]² the exact variation bound is
(|m| + r)ᵈ − |m|ᵈ. With 2d equal pieces per edge, r/|m| ≤ 1/(2d).
The bound divided by |m|ᵈ is at most exp(1/2) − 1 < 1/√2, so at
least one component has a strict sign before rounding. The tests
verify that 20-digit enclosures suffice at d = 16 and 64 with
budgets 124 and 508. Interval Horner alone can exhaust all 1,024
splits at d = 16. Loose coefficient bounds or cancellation can
still make both tests inconclusive. Midpoint evaluation retains
the full coefficient uncertainty, which can prevent a sign proof
even as the piece shrinks.

The [tests](../../crates/numkit/tests/real/complex_polynomial/winding.rs) expand Gaussian
integer factors and compare 125 rectangles with the prescribed
roots, including multiplicities. They also check rotations, roots on
edges and corners, a vanishing leading term, degree 64 and the
global limit. For z² on [−1,1]², 11 splits are insufficient and
12 certify two roots.

```sh
cargo test --locked --features alloc --test real complex_polynomial::winding::
```

## Complex disk root counts

The [disk test](../../crates/numkit/src/real/complex_polynomial/disk.rs) applies Rouché's theorem
to each polynomial P in the coefficient boxes. The center c has exact
finite decimal coordinates and the radius r is positive and finite.
Use the [Taylor shift](#complex-ball-polynomials) to enclose the
coefficients bⱼ of P(c + w), keeping the originals when c = 0.

On |w| = r, outward modulus bounds and interval products give

    Lⱼ ≤ |bⱼ wʲ| = |bⱼ| rʲ ≤ Uⱼ.

A degree k passes only if Lₖ > Σ_{j≠k} Uⱼ. On the circle, the sum
of all other terms has strictly smaller modulus than bₖ wᵏ. Thus
P(c + w) never vanishes there, and Rouché's theorem gives the same
number of zeros in the open disk as the single nonzero term, namely
k with multiplicity. This proof is uniform over the coefficient
boxes even when the leading coefficient can vanish.

Only a term with the largest lower bound can pass. Keep its interval
and degree while adding all other bounds outward. When a new candidate
takes the lead, include the previous one in the sum. This avoids
subtraction of nearly equal totals. A zero initial candidate handles
the empty polynomial and the case of all zero lower bounds. Equality,
a genuine circle root and insufficient precision can all give `None`.
In particular `None` cannot establish a boundary root. A positive
degree-zero certificate `Some(0)` excludes roots on the entire closed
disk.

### Graeffe root squaring

The [optional extension](../../crates/numkit/src/real/complex_polynomial/disk/graeffe.rs) starts
with the direct test and returns any certificate immediately. With
a zero budget it returns that result even when inconclusive. If all
coefficient boxes contain zero, the family includes the zero polynomial
and the result is inconclusive.

After an inconclusive test, substitute z = c + r w. For positive r
this sends the unit disk and its boundary to the requested disk
and its boundary. Write the new polynomial as

    P(w) = E(w²) + w O(w²).

For t = w² the next polynomial is

    G(t) = E(t)² − t O(t)² = P(w) P(−w).

For each fixed nonzero polynomial P of degree d with leading coefficient
a and roots λⱼ, factorization gives

    G(t) = (−1)ᵈ a² ∏ⱼ (t − λⱼ²).

Thus every root inside the unit disk stays inside, every exterior
root stays outside and every boundary root stays on the boundary.
Coincident squares retain their combined multiplicity, including
repeated zeros. The identity holds at each actual degree even if
the input leading box contains zero. Outward polynomial operations
enclose the transformed coefficients for every original choice.
Any strict dominance certificate for G therefore applies to the
original disk. A count of zero certifies an empty closed disk.
Failure to certify within the budget makes no boundary claim.

For roots 0.6 and 0.7 on the unit disk, neither the original monic
quadratic nor the first transformed polynomial has a dominant term.
After two squarings the two roots are 0.1296 and 0.2401 and the
leading term dominates. The [tests](../../crates/numkit/tests/real/complex_polynomial/graeffe.rs)
also cover 192 translated disks with prescribed Gaussian roots,
two colliding double roots, zero clusters, both degree parities,
uncertain leading degree and boundary cases.

Each step squares polynomials of degree at most 32. The odd part has
degree at most 31, so even after multiplication by t its square has
degree at most 63. The transformed degree stays at most 64. There are
at most eight steps, each with quadratic work and linear storage in
the original degree bound. Squaring can amplify interval widths and
coefficient magnitudes rapidly. Arithmetic limits propagate.

```sh
cargo test --locked --features alloc --test real complex_polynomial::graeffe::
```

### Direct test costs and checks

The maximum degree is 64. The translation takes quadratic work and linear storage. The
dominance scan uses a linear number of operations and constant
additional interval storage. Unrepresentable powers or intermediate
bounds propagate arithmetic errors.

### Fixed-center disk refinement

The [refinement method](../../crates/numkit/src/real/complex_polynomial/disk.rs) starts with
the same single-disk test. If the initial circle is inconclusive,
return `None`. A certified count of zero gives `Empty` with the
original radius. Otherwise, each trial uses the lower endpoint of
outward division of the retained radius by two. This allows a
downward rounding step at the requested precision. The next disk is
strictly nested once the trial radius is positive and smaller.

Certify the count again using the same translated coefficient boxes.
Every fixed polynomial has exactly the original roots inside the
trial disk if the new count equals the old one. Indeed, a root
lost by shrinking cannot be replaced by a root outside the original
disk. Both boundary circles are free of zeros. Induction proves the
retained root set and multiplicities after every accepted step.

A smaller certified count gives `FewerRoots` with the rejected radius
and count. A failed dominance test gives `Inconclusive` with the trial
radius and no assertion about that circle. If the next downward
radius is zero or fails to shrink, return `Resolution` and retain
the previous positive radius. Subnormal trials use the same rules.
Exhausting the budget, even a budget of zero, gives `Budget` for a
nonempty certified disk. All stops retain the last accepted disk.
Arithmetic errors still propagate. There is no claim that the
retained radius is minimal.

There is one initial test and at most 64 trials. For degree bound n
and budget b the single translation and repeated scans use O(n² + bn)
operations and O(n) storage. The tests cover a repeated root through
64 reductions, a trial losing just one of two roots, uncertain
coefficients, a boundary root and downward halving to the smallest
positive subnormal at two digits.

### Disk checks

The [tests](../../crates/numkit/tests/real/complex_polynomial/disk.rs) form cubics from known
Gaussian integer roots and check 432 disks by squared distances,
including repeated roots. They also cover a translated quartic with
a perturbed constant, an uncertain leading term, degree 64 and two
equality cases. Both z + 1 and z² + z + 2 are undecided on the unit
circle, although only the first has a boundary root.

```sh
cargo test --locked --features alloc --test real complex_polynomial::disk::
```

## Complete complex root covers

The [cover method](../../crates/numkit/src/real/disk_cover.rs) checks up to 64 caller-supplied
disks and retains every result of the [single-disk test](#complex-disk-root-counts)
in input order. A count of zero is an exclusion certificate and a
missing count leaves that disk unresolved. Neither an overlap nor a
missing count invalidates an individual certificate on another disk.

For centers a, b and positive radii r, s, require the outward lower
bound on |a − b|² to exceed the outward upper bound on (r + s)².
The `disjoint` flag requires this strict test for every pair, including
zero-count disks. Contact, overlap and insufficient precision all
leave this flag false. In particular, z² − 1 on the two unit disks
centered at ±1 has certified counts [1, 1] but the closed disks
touch at zero.

The `complete` flag also requires a leading coefficient box excluding
zero, a count for every disk and a sum equal to the polynomial degree.
Every fixed coefficient choice then has that degree. By the fundamental
theorem of algebra, the disjoint interior counts exhaust all roots with
multiplicity. Each disk with count one isolates a simple root. Larger
counts can include multiple roots or clusters of distinct roots. A
constant family excluding zero has a complete empty cover. An empty
coefficient list, a family containing the zero polynomial or a leading
box containing zero cannot pass.

For m disks and degree bound n the work is O(m n² + m²) arithmetic
operations with O(m + n) storage. The method neither chooses the disks
nor refines them. An incomplete report leaves the caller free to adjust
the disks or repeat with higher precision. Both input limits are 64.
The squared distances and radius sums must be representable.

### Natural root clusters

The [cluster method](../../crates/numkit/src/real/disk_cover/clusters.rs) keeps the original
cover report. It repeats the disk count at each center c using the
upper endpoint R of the outward product 3r, so R ≥ 3r. Both sets of
counts include multiplicity. A successful outer count applies at the
reported R. When R exceeds 3r, that count alone cannot determine the
count or boundary behavior at the exact triple.

For a fixed polynomial, increasing the radius preserves every interior
root. If both counts equal the same positive k, no extra root entered
the open disk. Strict dominance excluded every root on both circles,
so the entire closed annulus r ≤ |z − c| ≤ R is root-free. This also
proves the claim on the circle of radius 3r. The argument applies to
every polynomial in the coefficient boxes. A cluster of size k can
contain several distinct roots or a root of multiplicity k.

Missing or differing counts give no isolation certificate. An original
count of zero proves an empty disk without forming a cluster. Original
disks must be certified disjoint for complete coverage, including
empty ones. Every positive count must be isolated for `is_complete()`
to succeed. Expanded disks can overlap, and an empty disk's outer
count can be unknown or positive. The original cover's conditions on
constant families and common degree still apply. The additional m
outer tests preserve the work and storage bounds above.

The [cluster tests](../../crates/numkit/tests/real/complex_polynomial/clusters.rs) use 64
prescribed cubic factorizations with exact integer distance checks.
They also exercise both boundary circles, uncertain coefficients,
missing roots, overlapping disks and a two-digit rounding regression.
For z⁴ − 1.1z the three nonzero roots have modulus ∛1.1, strictly
between 1 and 1.035. With input radius 0.345, rounding the triple
down to 1 would incorrectly certify isolation of the root at zero.
The outward radius 1.1 gives a count of four and prevents this error.

### Cover and cluster verification

The [tests](../../crates/numkit/tests/real/complex_polynomial/disk.rs) check a quartic with
an uncertain constant and counts [2, 1, 1]. Omitting its last disk
still certifies the first two counts. Further cases cover duplicated
disks, repeated roots, a boundary root, close separation resolved at
higher precision, uncertain degree and the 64-disk limit.

```sh
cargo test --locked --features alloc --test real complex_polynomial::disk::
```

## Simple-root disks from approximate centers

The [automatic disk search](../../crates/numkit/src/real/disk_cover/simple_roots.rs) accepts one
finite decimal center for every root of a polynomial family of known
degree. It returns positive radii in the original center order only if
the [cover test](#complete-complex-root-covers) proves full coverage and
every disk has count one. Multiplicity is included in those counts, so
the roots are simple and strictly interior. This proves the result for
all coefficient choices, even when the supplied approximations came from
an unvalidated solver. A nonzero constant has an empty certificate.

For at least two centers, compute the nearest neighbor distance per
center in the maximum norm. Round each absolute coordinate difference
downward before taking the maximum, the minimum over neighbors and a
downward division by four. Every pair of proposed radii then sums to at
most half of the Euclidean distance between their centers. A duplicate
or a radius rounded to zero gives no certificate. The final cover check
also verifies strict separation with rounded squared distances.

For one center c and P(z) = a z + b the exact root distance is
|P(c)| / |a|. Require a positive lower bound on the denominator.
Use twice the upper bound on this ratio, or one if the upper bound is
zero. Both formulas put the root strictly inside the proposed disk.

The [dominance test](#complex-disk-root-counts) can fail even at a good
approximation. On an unresolved or multiple count, try up to eight
downward halvings. A certified empty disk cannot recover a root by
shrinking. A failure to reach one root or to prove complete coverage
returns `None`. This also covers a wrong number of centers and a leading
box containing zero. The search never moves a center.

With degree n and budget B, each center reuses one Taylor shift for its
trials. The final cover check repeats the translation independently.
The cost is O(n³ + B n²) arithmetic operations with O(n) extra storage.
The method supports 64 centers and up to eight halvings per center. Nonfinite coordinates and arithmetic failures are errors.

The [tests](../../crates/numkit/tests/real/complex_polynomial/disk.rs) include five shuffled
centers with initial radii differing by a factor of 97. The distant
center needs one halving. Further tests include uncertain coefficients,
a boundary root and one just outside, repeated roots, linear and constant
families, vanishing subnormal separation and invalid inputs.

```sh
cargo test --locked --features alloc --test real complex_polynomial::disk::
```

## Newton corrections for complex root candidates

The [correction method](../../crates/numkit/src/real/disk_cover/simple_roots/correction.rs) first
checks the supplied centers with the [simple-root disk search](#simple-root-disks-from-approximate-centers).
If this fails, a bounded Newton iteration proposes new centers. A small
step, small residual or apparent convergence cannot certify a root. Every
successful vector has passed the complete independent cover test against
the original coefficient boxes, with one simple root per disk.

For every old center z, enclose P(z) and P′(z) by simultaneous Horner
evaluation. Require the derivative box and its squared modulus to exclude
zero before division. Compute the quotient box D = P(z) / P′(z). Select
the center of the box z − D as a new estimate. Keep z unchanged if the
quotient is centered at zero. Uncertainty and rounding can change the
estimate and the eventual ordering of roots. Each output slot follows
one numerical iterate, with no assertion about a particular root or
basin of attraction.

All proposals are formed together from the old vector. An unresolved
derivative discards the sweep. One stationary seed can coexist with
moving seeds. Total stagnation, duplicate centers, a failed final cover
or exhaustion of the sweep budget leaves the result inconclusive.
Repeated roots cannot pass the cover test. Invalid inputs and arithmetic
failures are errors.

For degree n, sweep budget S and halving budget B, the algorithm attempts
at most S + 1 covers. Each cover makes at most n(B + 1) individual disk
tests, including its final verification. At the limits n = 64 and
S = B = 8, this is at most 5,184 disk tests and 512 simultaneous value
and derivative evaluations. Reusing Taylor shifts keeps the arithmetic
cost at O((S + 1)(n³ + B n²)) with O(n) extra storage.

The [tests](../../crates/numkit/tests/real/complex_polynomial/disk.rs) include a nonreal quadratic,
a stationary exact root, a case requiring three sweeps, an uncertain
constant coefficient and a collision after an update. They also exercise
singular derivatives, repeated roots, stagnation, invalid parameters
and zero budgets.

```sh
cargo test --locked -p numkit --features alloc --test real complex_polynomial::disk::
```

## Optional cost report

```sh
rustc -Vv
cargo test --release --locked --features alloc --test real evidence:: -- --ignored --nocapture
```

Each row reports the requested places and precision ceiling, achieved
width or failure, setup time, first evaluation and the minimum, median
and maximum of five further evaluations on the same expression. The
timings in the command output are nanoseconds. The harness checks repeat
agreement and successful widths outside the timed region. The 1,000 and
4,096 place runs exercise cost and width only, beyond the reference grid.

Here are sample **median microseconds** for evaluator `76ec3a4`, rustc
1.101.0 on shared x86-64 Linux, AMD EPYC 9V74. These timings vary with
machine load. Each success had width 10⁻ᵈ except cancellation, which gave
the exact singleton −2. U means `Unresolved` and includes time to failure.

| d | Ceiling | √2 | Cancellation | Balance | e^π − π^e |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 4096 | 1.03 | 2.90 | 25.9 | 213 |
| 34 | 4096 | 1.63 | 3.10 | 77.3 | 955 |
| 70 | 4096 | 4.13 | 1.77 | 133 | 1,478 |
| 100 | 4096 | 3.26 | 1.25 | 142 | 1,509 |
| 1000 | 4096 | 22.4 | 1.81 | 3,146 | 107,751 |
| 4096 | 4096 | 138 U | 2.10 | 36,316 U | 1,988,703 U |
| 4096 | 4112 | 115 | — | 35,295 | 2,340,055 |

Peak resident memory for the whole test process reached 2,468 KiB
(Linux `VmHWM`). The harness also measures two deliberately insufficient
budgets. This baseline records ceilings and outcomes. For per-operation
allocations, historical precision and pass counts, and exact relative
widths on both radices, see the [adaptive refinement study](REFINEMENT-COST.md).

## Measured odd functions

The [single-threaded probe](../../tools/noalloc/examples/measured_odd.rs)
compares decimal `RealSet` and `Interval` on sine, tangent, hyperbolic
sine and hyperbolic tangent. Both paths receive the same decimal
endpoints and requested precision p. Their internal guard digits and
reduction limits differ. These are one-shot calls with no adaptive
passes. A success means containment, with no specific width promised.

```sh
rustc -Vv
cargo run --release --locked --manifest-path tools/noalloc/Cargo.toml \
  --features count --example measured_odd -- --extended > measured.csv
PYTHONPATH=tools python3 -B tools/real/measured_odd.py < measured.csv
```

The default covers 16, 34, 70 and 100 digits. `--extended` also runs the
tiny cases at 1,000 and 4,096. For each p use both signs of 10⁻ᵐ, with
m equal to ⌈p/2⌉ and ⌈p/3⌉. The first small term in the exponential
majorant can then be even or odd. Also cross zero symmetrically at
m = ⌈p/2⌉. The remaining cases exercise [0.25, 0.5], a narrow interval
just below π/2, one straddling π/2 and [−4, 4].

The [checker](../../tools/real/measured_odd.py) uses GNU/Linux
`libmpfr.so.6` at 8p + 256 bits. It brackets each exact decimal endpoint
in binary, evaluates the required directed function bound at both ends
of that bracket and rounds the reported decimal output bound inward for
comparison. The high precision distinguishes a tiny x from a result
differing by order x³. No conversion bracket touches an extremum or pole.
The decimal inequalities 1.570796326794896619 < π/2 <
1.570796326794896620 separate the two near-pole cases.

Sine increases up to π/2 on the short arcs. Across π/2 its minimum
comes from an endpoint and its maximum is one. The wide arc contains
both extrema. Hyperbolic sine and hyperbolic tangent increase throughout.
Tangent increases on each branch. When a < π/2 < b on the short arc,
its two rays end at tan(b) and start at tan(a). The wide interval covers
a full period. The bounded interval API rejects either pole crossing,
while the set API can return both rays or the entire line. A low-precision
unresolved pole test is recorded separately.

The CSV reports setup (parsing, constructing the measurement or interval
and preparing any explicit context), the first call per row, then the
minimum, median and maximum of five more calls on that input. Times are
nanoseconds. The first call shares process state with previous rows.
Calls count allocations and reallocations. Bytes measure peak additional
live requested heap storage, including the result and excluding stack
and allocator overhead. Warm counts and peak bytes accompany the median
sample. Every run uses the same counting allocator. Formatting, exact
decimal width subtraction and repeat comparisons are outside the timer.
The interval path records context flags. Set operations do not expose
flags. For split rays `lo` and `hi` delimit the open gap. The checker
prints the set width divided by the interval width for bounded pairs.

### Baseline on df83805f1

One release run on shared x86-64 Linux (AMD EPYC 9V74, Rust 1.94.0,
MPFR 4.2.2) checked all 368 rows. The set path returned 175 bounded
results, four entire ranges, three split ranges and two unresolved
tangents at p = 16 (near and across π/2). The interval path returned
176 bounded results and rejected eight pole crossings. All finite
endpoints and ray boundaries passed. These checks cover the listed
families only.

The largest width gaps occurred at tiny arguments. For sine at
x = 10⁻⁽ᵖ⁄²⁾, the set series used a common absolute remainder of
order x² for both components. The first omitted odd power was x³.
At 34 digits the widths were 2 × 10⁻³⁴ and 10⁻⁵¹. The following
warm medians illustrate the tradeoff. Timings depend on machine load.
Each pair lists set first and interval second.

| p | Width ratio | Median ns | Calls | Peak bytes |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 2 × 10⁸ | 1,082 / 9,565 | 0 / 90 | 0 / 712 |
| 34 | 2 × 10¹⁷ | 1,181 / 6,039 | 0 / 50 | 0 / 880 |
| 70 | 2 × 10³⁵ | 1,212 / 4,727 | 2 / 33 | 80 / 840 |
| 100 | 2 × 10⁵⁰ | 1,462 / 4,447 | 6 / 35 | 208 / 984 |
| 1,000 | 2 × 10⁵⁰⁰ | 1,843 / 9,014 | 8 / 40 | 1,344 / 6,744 |
| 4,096 | 2 × 10²⁰⁴⁸ | 5,429 / 35,904 | 8 / 40 | 5,248 / 26,304 |

### Odd remainders at small arguments

For an input Y inside [−1/2, 1/2] the paired series needs no halving.
For each y in Y let tₙ = yⁿ/n! and r bound |tₙ| over Y. The first n ≥ 2
with r below radix⁻ᵖ (including zero) ends the sum. As before the even
component uses [−2r, 2r] to cover all omitted terms starting at n.
For the odd component the [kernel](../../crates/numkit/src/real/series.rs)
reuses the same n and tₙ.

* If n is even the first omitted odd index is n + 1.
* If n is odd include tₙ with its series sign, negative for sine when
  n ≡ 3 mod 4. The remaining odd terms start at n + 2.

All terms strictly after n have total absolute value at most 2r|y|.
The first is bounded by r|y|/(n+1) and subsequent ratios are at most
1/2. Factor y out of the remaining odd terms. Their coefficient is
nonnegative for sinh. For sin the alternating magnitudes decrease,
so the coefficient is nonpositive if its first odd index is 3 mod 4
(n ≡ 1 or 2 mod 4), and nonnegative otherwise. At y = 0 the remaining
sum vanishes. Multiplying [−2r, 0] or [0, 2r] by Y encloses this
remainder even across zero. For n = 2 and y ≥ 0 this gives sin(y) ≤ y
and sinh(y) ≥ y. Neither function is replaced by y.

The additional outward arithmetic runs on a context copy and its
result intersects the old remainder. The old bound remains available
if this computation fails. The series uses the same terms and
reduction steps. After any halving it retains the original bound.
For tan and tanh the paired quotient still requires a denominator
enclosure excluding zero.

At 16 decimal digits and 53 binary bits, x = 2⁻ᵏ for k = 27, 20, 13,
10 gives n = 2, 3, 4, 5 respectively. The paired kernel tests the
exact term budget on [−x, x] and verifies failure with one fewer term.
The [range tests](../../crates/numkit/tests/real/series.rs) check
each sign and both sides of zero against [directed MPFR endpoints](../../crates/numkit/tests/real/odd_tail.txt).
These dyadics are exact at the reference precision of 1,024 bits.
The checker rounds the witnesses outward to 40 decimal digits and
compares the binary outputs after exact conversion to decimal.

```sh
PYTHONPATH=tools python3 -B tools/real/measured_odd.py --witnesses | \
  diff -u crates/numkit/tests/real/odd_tail.txt -
cargo test --locked --features alloc --lib -- real::series::
cargo test --locked --features alloc --test real -- series::odd_remainders
```

### Width and cost after separating the odd remainder

Repeat the [extended comparison](#measured-odd-functions) at baseline
15e6197f6 and with the tighter remainder. All 368 rows passed the
same MPFR checks on the same Linux host and toolchain. All 96 tiny
singleton set cases narrowed. Of the other 79 bounded set cases,
40 narrowed (24 crossing zero and 16 ordinary) and 39 were unchanged.
These counts compare exact decimal widths before rounding ratios for
display. Checking for strict movement of at least one endpoint gives
the same counts. Every new bounded result lay inside its old range. The domain outcomes, ray endpoints and interval results
were unchanged. The two unresolved tangents at p = 16 remained.

For x = 10⁻⁽ᵖ⁄²⁾ the set widths for sine and hyperbolic sine now
matched the corresponding interval widths at all six precisions.
Quotients can still be wider. At p = 34, tan was 2.1 times as wide
and tanh was 20 times as wide as the interval result.

For the following set sine measurements, alternate the order of the
two release executables over five runs. Each time is the median of
the five warm medians in nanoseconds. Each pair lists baseline first.
Across all 96 tiny singleton cases the median time ratio was 1.09.
The largest observed slowdown was 1.77 for sin(10⁻¹³⁶⁶) at p = 4,096.
That row used 32 allocation calls and 29,392 peak bytes, up from 22
and 24,208. Timings varied with load. The cost of the extra directed
operations can outweigh the benefit for applications needing only a
loose enclosure.

| p | Sine width at x = 10⁻⁽ᵖ⁄²⁾ | Warm ns | Calls | Peak bytes |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 2 × 10⁻¹⁶ / 10⁻²⁴ | 1,262 / 1,733 | 0 / 0 | 0 / 0 |
| 34 | 2 × 10⁻³⁴ / 10⁻⁵¹ | 1,502 / 1,672 | 0 / 0 | 0 / 0 |
| 70 | 2 × 10⁻⁷⁰ / 10⁻¹⁰⁵ | 1,562 / 1,602 | 2 / 3 | 80 / 120 |
| 100 | 2 × 10⁻¹⁰⁰ / 10⁻¹⁵⁰ | 1,482 / 1,912 | 6 / 6 | 208 / 200 |
| 1,000 | 2 × 10⁻¹⁰⁰⁰ / 10⁻¹⁵⁰⁰ | 2,624 / 2,875 | 8 / 6 | 1,344 / 1,328 |
| 4,096 | 2 × 10⁻⁴⁰⁹⁶ / 10⁻⁶¹⁴⁴ | 3,405 / 4,007 | 8 / 6 | 5,248 / 5,240 |

### Recovery at the first tangent poles

The [split π/2 retry](#ranges-of-measured-inputs) resolves the two
formerly inconclusive 16-digit tangent cases. The rerun
of the [comparison](#measured-odd-functions) gives the following
bounds on the set path.

| Input | Outcome | Lower endpoint or end of left ray | Upper endpoint or start of right ray |
| --- | --- | ---: | ---: |
| [1.57079632679489661, 1.570796326794896618] | Bounded | 1.083268499792005 × 10¹⁷ | 8.121354531392300 × 10¹⁷ |
| [1.57079632679489661, 1.57079632679489663] | Split | −9.286190666719510 × 10¹⁶ | 1.083268499792005 × 10¹⁷ |

The checker now requires both successes. Use each revision's checker
with its own CSV. The 368 rows include 352 bounded outcomes, four
splits, four entire images and eight bounded-interval pole rejections.
The table concerns measured intervals near ±π/2. Other poles and
inputs inside the split constant's uncertainty may still need retries.

### Width and cost for tiny tangents

Repeat the [extended comparison](#measured-odd-functions) at dbbbdb6d4
and with the small-argument bounds, using the same five alternating
release runs as for the odd remainder. All 368 rows passed the directed
MPFR 4.2.2 checks. The 24 singleton set images at ±10⁻⁽ᵖ⁄²⁾ narrowed,
as did the six zero-crossing tanh images. Every other endpoint and
outcome stayed unchanged. For those singleton cases, set widths now
match interval widths at all six precisions. Previously the set widths
were 2.1 times as large for tan and 20 times as large for tanh.

On a shared x86-64 Linux host (AMD EPYC 9V74, Rust 1.94.0), the median
ratio of new to old warm times was 0.12 across those 24 singletons
and 1.01 across the other 68 set tangent and hyperbolic tangent cases.
Some controls slowed down. The largest observed ratio was 1.58 for
tan(10⁻¹³⁶⁶) at p = 4,096. Timings vary with
load. The table uses x = 10⁻⁽ᵖ⁄²⁾ and lists baseline first in each pair.
Calls count allocations.

| p | tan warm ns | tan calls | tanh warm ns | tanh calls |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 2,614 / 551 | 0 / 0 | 2,304 / 281 | 0 / 0 |
| 34 | 3,025 / 601 | 0 / 0 | 2,564 / 301 | 0 / 0 |
| 70 | 3,705 / 641 | 21 / 1 | 2,804 / 340 | 11 / 1 |
| 100 | 5,949 / 681 | 24 / 2 | 4,056 / 410 | 14 / 2 |
| 1,000 | 33,000 / 1,192 | 30 / 2 | 12,499 / 791 | 16 / 2 |
| 4,096 | 506,455 / 1,802 | 30 / 2 | 111,007 / 1,342 | 16 / 2 |
