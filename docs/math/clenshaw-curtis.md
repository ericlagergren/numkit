# Nested Clenshaw–Curtis quadrature

Use [`Decimal::clenshaw_curtis`](../../crates/numkit/src/math/clenshaw_curtis.rs)
for deterministic integrands with finite values on a closed interval.
It evaluates **both endpoints**. Supply the limiting value explicitly
at a removable singularity. A divergent endpoint requires a different
rule or a change of variables.

```rust
use numkit::{ClenshawCurtisStop, Decimal};

let report = Decimal::clenshaw_curtis(
    Decimal::ZERO, Decimal::ONE, 30, &Decimal::new(1, 18), 129,
    |cx, x| Ok(cx.exp(x)),
)?;
assert_eq!(report.stop, ClenshawCurtisStop::Converged);
assert_eq!(report.evaluations, 65);
assert_eq!(report.estimate.unwrap().to_string(), "1.71828182845904523536028747135");
# Ok::<(), numkit::ConversionError>(())
```

Choose positive output precision p with p + 24 ≤ `Context::MAX_PRECISION`.
Each call gets a fresh half-even context with 24 guard digits.
The initial sequence is lower endpoint, midpoint and upper endpoint,
even when limits are reversed.
Later passes visit only new points, in increasing order within each
pass. Reversal negates the estimate. Equal limits give zero without
evaluation.

## Reading a report

At degree n, exactly n + 1 samples have been taken across all passes.
The degree starts at 2 and doubles on each refinement. A budget of 16
pays for the 9-point grid. The next grid would need 17, so the last
seven calls stay unused.

Set the absolute tolerance to zero to disable early convergence. The
evaluation budget then selects the largest complete grid that fits,
subject to storage and numerical checks. **Zero-tolerance calls no
longer stop automatically at degree 256.** Pass 257 to retain that
degree, or 513 for degree 512. With a budget of 257 the stop is now
`EvaluationLimit` when the last grid is reached without convergence.
Choose a practical budget even with positive tolerance. The weight
calculation takes quadratic work and the stopping test can fail to
trigger.

| Stop | Interpretation |
| --- | --- |
| `ZeroWidth` | Exact zero from equal limits |
| `Converged` | Two successive absolute changes and the latest roundoff indicator are at most the positive tolerance |
| `EvaluationLimit` | The next whole grid would exceed the budget |
| `DegreeLimit` | Doubling degree 2³¹ would overflow the report’s `u32` degree |
| `Resolution` | The nodes could not be separated or the estimate stabilized with excessive arithmetic noise |

The estimate belongs to the last complete grid. It is absent if no grid
could be formed on a nonempty interval. The change compares successive
estimates at working precision. The roundoff indicator multiplies the
weighted absolute sample sum by 10 raised to 1 − p, where p is the
output precision. Both are heuristic.

For example, the Chebyshev polynomial T₁₆ takes the value 1 at every
node on [−1, 1] through degree 8. These grids all give an estimate of
2. Degree 16 recovers the actual integral −2/255 to the requested
precision. The [regression test](../../crates/numkit/tests/clenshaw_curtis.rs)
reproduces this early stop. For a certified result, use
[`Interval::integrate_range`](../../crates/numkit/src/adaptive.rs) with
an outward range on each entire panel.

## Construction and cost

Write m and h for the midpoint and positive half-width. For j from 0
to n, take cⱼ = cos(jπ/n) and xⱼ = m − h cⱼ. When n doubles, the even
indices are old nodes. Form each new positive cosine from its cached
double-angle value using the positive square root of (1 + cⱼ)/2.
Reflect the remaining cosines exactly. Check that every new coordinate
lies strictly between its two neighbors before sampling that pass.
For a short translated interval, coordinates gain one digit for each
place by which the largest endpoint’s adjusted exponent exceeds that
of h. The resulting precision must fit `Context::MAX_PRECISION`.

The integral of an odd Chebyshev mode vanishes. For even index 2k the
integral on [−1, 1] is 2/(1 − 4k²). Apply these moments to the discrete
cosine interpolant, halving the highest frequency. The two endpoint
weights are h/(n² − 1). At an interior index j the weight is

```text
(2h/n) [1 − Σ 2 cos(2kjπ/n)/(4k² − 1) − cos(jπ)/(n² − 1)]
```

where k runs from 1 through n/2 − 1. Fold the cosine arguments by
periodicity and reflection to reuse the existing grid. Compute 2kj
and the squared frequencies in 64 bits. With n ≤ 2³¹ and k, j ≤ n/2
on the computed half-grid, all these products are at most 2⁶².
For even n, interpolation and symmetry give exactness through degree
n + 1 for the ideal rule. Decimal nodes, weights and callback results
are approximate.
[`DecimalDot`](../../crates/numkit/src/reduction/big/stream.rs) accumulates
the computed products exactly before one final half-even rounding.

Through degree n, all levels together require O(n²) decimal operations,
O(n) stored samples and n + 1 callback evaluations. Check the budget
before reserving each grid. The initial grid needs just three samples
even with a very large budget. Failed buffer reservations return
`ConversionError::Range`. Decimal arithmetic still has its own storage
requirements, including the default digit-span policy of `DecimalDot`.
Nonfinite data, negative tolerance, invalid precision, arithmetic
limits and callback failures return an error.

## Independent checks

The [reference generator](../../tools/clenshaw_curtis.py) uses 640-bit
Arb to construct nodes by direct cosines. It solves a Vandermonde system
for the monomial moments to obtain the weights independently. The
[fixture](../../crates/numkit/tests/clenshaw_curtis.txt) covers all 67
nodes and weights through degree 32. Tests also compare 216 integrals
of monomials on [0, 1] with exact fractions. At degree 512 an additional
test checks the 24-digit integral of x⁵¹² against the rounded value of
1/513. A workspace test compares the largest allocation at budgets of
9 and `u32::MAX` when both runs converge after nine evaluations.

Each run allowed up to 257 calls.
Errors compare with 100-place references for e − 1, π/2 and √π erf(1).

| Integrand | Interval | Digits | Tolerance | Calls used | Stop | Absolute error |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| exp(x) | [0, 1] | 30 | 1e−18 | 65 | Converged | 2.66e−30 |
| exp(x) | [0, 1] | 68 | 1e−55 | 129 | Converged | 2.34e−68 |
| 1/(1 + x²) | [−1, 1] | 30 | 1e−18 | 257 | Converged | 2.49e−31 |
| 1/(1 + x²) | [−1, 1] | 68 | 1e−55 | 257 | EvaluationLimit | 8.20e−69 |
| exp(−x²) | [−1, 1] | 30 | 1e−18 | 129 | Converged | 3.71e−30 |
| exp(−x²) | [−1, 1] | 68 | 1e−55 | 257 | Converged | 1.07e−68 |

Regenerate with python-flint 0.9.0 and FLINT 3.6.0. Rust tests use
the committed file and run without Python.

```sh
python3 -B tools/clenshaw_curtis.py > crates/numkit/tests/clenshaw_curtis.txt
cargo test --locked --features alloc --test clenshaw_curtis
```
