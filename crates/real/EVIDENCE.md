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
polynomials and series as inputs, root isolation, integration and matrices
still need separate reference suites. Point samples cannot establish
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

The hyperbolic sine and tangent are increasing. The hyperbolic cosine
also needs its minimum of 1 for an input spanning zero. The
[measurement tests](tests/measured_functions.rs) use the Arb values at
1 and 2 to check the finite ends of the tangent rays. The remaining
range checks exercise analytic extrema, domain classifications and
rounding behavior. See [point tests](tests/functions.rs) for the
separate MPFR tangent case and hyperbolic identities.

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
