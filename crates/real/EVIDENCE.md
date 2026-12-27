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
20 cases at d = 1, 2, 3, 16, 34, 36, 70 and 100. The interval column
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

A proven invalid input yields `Domain`. An inconclusive denominator or
a width still too large at the precision ceiling can yield `Unresolved`.
Invalid budgets, depth and reduction limits can yield `Limit`. Underlying
conversion errors are reported as `Arithmetic`. See also the existing
[evaluator](tests/evaluation.rs) and [series](tests/series.rs) tests.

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
cases and Arb at 640 bits for fifteen more. Inputs are deterministic integers
and ratios. It computes the power difference with Arb powers while Rust
uses exp and ln. Each binary lower and upper endpoint is converted to an
exact fraction. Integer division rounds outward to 140 decimal places,
including for negative values. The generator parses the exported strings
back as fractions, verifies both inequalities and rejects a width above
10⁻¹⁴⁰. No binary64 conversion or midpoint formatting enters this path.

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
