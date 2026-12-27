# Evidence for decimal real enclosures

[Issue #435](https://github.com/ericlagergren/numkit/issues/435) · V12, suite 1

For the exact rate 1/20, the balance `100 × exp(1/20)` enclosed to two
places gives [105.12, 105.13]. Those endpoints disagree in cents. At
three places [105.127, 105.128] determines **105.13** under half-even
rounding. With only three significant digits of working precision the
same request returns `RealError::Unresolved`.

For e^π − π^e, one decimal place proves positivity. An enclosure at 36
places determines **0.6815349144182235323019341634048124** in BID128.
The [tests](tests/evidence.rs) use `Real::enclose` followed by
`Interval::try_round_to`. Monotonicity and agreement in value and zero
sign justify rounding the entire interval. These tests cover numerical
decisions only. They make no claim about exactness flags or quantum.

## What this suite checks

A successful point enclosure [l, u] must contain **both** endpoints of
its independent reference and satisfy u − l ≤ 10⁻ᵈ. The tests check all
28 cases at d = 1, 2, 3, 16, 34, 36, 70 and 100. The interval column
refers to uncertain inputs. All point results use closed decimal
intervals. A dash means this suite supplies no evidence for that input.

| Operation | Real points and domain | Intervals | Balls | Complex boxes | Cases and decisions |
| --- | --- | --- | --- | --- | --- |
| +, −, ×, ÷ | Exact finite inputs, nonzero divisor | — | — | — | −3/7, cancellation after adding 1 to 10⁵⁰, cent ties and offsets of ±10⁻²⁰ |
| Square root | Nonnegative, principal root | — | — | — | √2 and the surd (1 + √5)/2 |
| π, e | Constants | — | — | — | Both independently, also in the power difference |
| exp | Finite, within reduction limits | — | — | — | −15, balance to `Fixed64<2>`, power difference to `Bid128` |
| ln | Positive, within reduction limits | — | — | — | 1 + 10⁻²⁴ and π in the power difference |
| sin, cos | Radians, within reduction limits | Extrema, long arcs | Sine peak and cosine crossing | — | sin(2³¹) at the halving limit, cos(−17/3) |
| tan | Cosine excludes zero | Poles, full periods | Split rays, narrow inputs | — | tan(1), tan(2) and an MPFR check just below π/2 |
| atan, asin, acos | Principal angles in radians | Endpoints and clipped domains | Exact domain tests | atan(−10⁸⁰), asin(−1 + 10⁻³⁶), acos(1 − 10⁻³⁶) |
| sinh, cosh, tanh | Within reduction limits | Endpoints and cosh minimum | — | — | sinh(−17/3), cosh(10⁻¹²), tanh(15) |

All rounding checks here use half-even. Complex and special functions,
general series, root isolation, integration and matrices still need
separate reference suites. Polynomial ranges have exact checks below. Point samples cannot establish
containment across an uncertain set. These tests provide regression
evidence. Machine-checked proofs and comparisons of overall FLINT
coverage remain separate work.

## Bounds and failure modes

The [evaluator](src/lib.rs) starts from exact inputs and uses outward
decimal interval operations. A square root whose argument straddles zero
can require refinement. A definitely negative argument fails. Precision
starts at d + 16 significant digits, capped by the budget, and doubles
up to the ceiling (4,096 by default). Nesting stops at 256 operations.

The [series implementation](src/series.rs) reduces exp and both circular
and hyperbolic sine and cosine to
|x| ≤ 1/2 using up to 32 halvings. Reconstruction uses squaring and
double-angle identities. Up to 64 square roots reduce ln to
2 atanh((y − 1)/(y + 1)) with 1/2 ≤ y ≤ 3/2, followed by doubling.
Machin's identity gives π from arctangents of 1/5 and 1/239. The absolute
term ratio after reduction is at most 1/2. Twice a bound on the first
omitted term therefore covers the tail, including either component of
the complex exponential used for sin and cos. The odd and even terms
of the real exponential give sinh and cosh with the same tail bound.
For either pair, doubling maps (s, c) to (2sc, 2c² − 1). Divide only
after excluding zero from the denominator. The term limit is 4p + 8
at working precision p. The argument relies on the underlying decimal
interval kernels rounding outward through reduction and reconstruction.

The [inverse functions](src/series/inverse.rs) use symmetry and
nonnegative magnitudes. For x > 1, atan(x) = π/2 − atan(1/x).
For 0 ≤ t ≤ 1, one half-angle step writes atan(t) as
2 atan(t / (1 + √(1 + t²))). The inner argument is at most 1/2,
even with outward rounding, since its numerator is at most 1 and
its denominator at least 2. Smaller arguments can enter the same
bounded odd series directly. Each invocation, including those for π,
charges the evaluation's series term budget.

On 0 ≤ x ≤ 1 the half-angle formulas are
asin(x) = 2 atan(x / (1 + √((1 − x)(1 + x)))) and
acos(x) = 2 atan(√((1 − x)/(1 + x))). Both arctangent inputs lie
in [0, 1]. Computing acos directly keeps the small difference 1 − x
near the endpoint. Use odd symmetry for asin and atan, and
acos(−x) = π − acos(x). Both signs of zero are retained for the odd
functions. An input enclosure crossing a domain boundary requires
refinement before evaluating a point.

A proven invalid input yields `Domain`. An inconclusive denominator or
a width still too large at the precision ceiling can yield `Unresolved`.
Invalid budgets, depth and reduction limits can yield `Limit`. Underlying
conversion errors are reported as `Arithmetic`. See also the existing
[evaluator](tests/evaluation.rs) and [series](tests/series.rs) tests.

## Gaussian error functions

The [error function kernel](src/erf.rs) covers real inputs in [−8, 8].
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
omitted one, and the π series to the shared work budget. It retries a
point enclosure crossing an argument limit, reports `Limit` once the
argument is proved outside and can return `Unresolved` at the precision
ceiling. Measured sets require the entire outward input enclosure to
lie in [−8, 8]. A failed limit check never clips the measurement.

The [tests](tests/erf.rs) compare both functions on 15 inputs against
[Arb endpoints](tests/erf.txt). They check a width of at most 10⁻⁶⁰
for lazy points and the outward grid at 1, 16 and 70 significant digits
for measured points. Three intervals and matching balls include
interior witnesses. The positive tail at 8 exercises cancellation and
precision exhaustion. To regenerate the independent bounds using the
python-flint environment described below, run

```sh
"$work/venv/bin/python" -B crates/real/tools/erf.py > "$work/erf.txt"
cmp crates/real/tests/erf.txt "$work/erf.txt"
```

## Ranges of measured inputs

The [range implementation](src/sets/trig.rs) covers each sine or cosine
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
endpoint. No finite decimal endpoint equals a pole. Opposite signs prove
exactly one pole, and equal signs prove none. Tangent increases on each
branch. Return two outward rays across a pole, merging them if their
bounds overlap. An inconclusive width or sign test returns `Unresolved`.

All three inverse circular functions are monotone, so the hull of
the endpoint enclosures covers the whole valid range. For asin and
acos the [range tests](tests/measured_functions.rs) check that a
measurement outside [−1, 1] remains undefined at low precision.
Exact interval comparisons or ball endpoint comparisons determine
domain membership and select the intersection before outward rounding.
A shared endpoint is a valid input.

The hyperbolic sine and tangent are increasing. The hyperbolic cosine
also needs its minimum of 1 for an input spanning zero. The
[measurement tests](tests/measured_functions.rs) use the Arb values at
1 and 2 to check the finite ends of the tangent rays. The remaining
range checks exercise analytic extrema, domain classifications and
rounding behavior. See [point tests](tests/functions.rs) for the
separate MPFR tangent case and hyperbolic identities.

## Polynomial ranges

The [polynomial evaluator](src/sets/polynomial.rs) covers a single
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

The [tests](tests/ball_polynomial.rs) compare x(1 − x) on [0, 1] with
the interval Horner range [0, 1]. The initial controls 0, 1/2 and 0
give [0, 1/2]. One split gives [0, 1/4] and the derivative range
[−1, 1]. An uncertain cubic is checked at all 16 coefficient corners
and 14 rational inputs each on [−7/4, 5/4], including both endpoints.
The tests compare values and derivatives at 1, 4 and 19 significant
digits and depths 0, 1, 2 and 4 for both interval and ball measurements.

## Finite polynomial products

The [coefficient operations](src/polynomial.rs) take real balls in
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

The [tests](tests/ball_composition.rs) compare shifted and composed
quadratics with explicit expansions for all 64 coefficient corners
at one, four and 18 digits. For each precision and six truncation
orders, 12 rational arguments per corner on [−3/2, 5/4] check both
the discarded terms and full product. Other cases exercise constant
and vanishing terms, asymmetric degrees, degree 128 and overflow.

## Reproduce the endpoints

Run from the workspace root. Rust tests read [committed decimal
endpoints](tests/reference-v1.txt) and require no Python installation.

```sh
cargo test --locked -p numkit-real
cargo test --locked -p numkit --features alloc --test interval --test interval_context --test interval_round --test rational
```

To regenerate the fixture in an isolated Python environment, use the
python-flint 0.9.0 wheel with FLINT 3.6.0.

```sh
work=$(mktemp -d)
python3 -m venv "$work/venv"
"$work/venv/bin/python" -m pip install --only-binary=:all: python-flint==0.9.0
"$work/venv/bin/python" crates/real/tools/reference.py > "$work/reference-v1.txt"
cmp crates/real/tests/reference-v1.txt "$work/reference-v1.txt"
```

The [generator](tools/reference.py) uses Python fractions for five exact
cases and Arb at 640 bits for 23 more. Inputs are deterministic integers
and ratios. It computes the power difference with Arb powers while Rust
uses exp and ln. Each binary lower and upper endpoint is converted to an
exact fraction. Integer division rounds outward to 140 decimal places,
including for negative values. The generator parses the exported strings
back as fractions, verifies both inequalities and rejects a width above
10⁻¹⁴⁰. No binary64 conversion or midpoint formatting enters this path.

## Scalar interval Newton certificates

The [solver](src/newton.rs) assumes a continuously differentiable real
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
[boundary test](tests/newton.rs) demonstrates with loose bounds on x − 2.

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

## Optional cost report

```sh
rustc -Vv
cargo test --release --locked -p numkit-real --test evidence -- --ignored --nocapture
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
budgets. This baseline records ceilings and outcomes. Per-operation
allocations, actual precision and pass counts still need instrumentation.
