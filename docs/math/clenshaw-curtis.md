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

Choose 1 through 4,096 significant output digits. Each call gets a fresh
half-even context with 24 guard digits. The initial sequence is lower
endpoint, midpoint and upper endpoint, even when limits are reversed.
Later passes visit only new points, in increasing order within each
pass. Reversal negates the estimate. Equal limits give zero without
evaluation.

## Reading a report

At degree n, exactly n + 1 samples have been taken across all passes.
The degrees are 2, 4, 8, …, 256. A budget of 16 pays for the 9-point
grid. The next grid would need 17, so the last seven calls stay unused.
Set the absolute tolerance to zero to disable early convergence. For
example, a budget of 33 then selects degree 32.

| Stop | Interpretation |
| --- | --- |
| `ZeroWidth` | Exact zero from equal limits |
| `Converged` | Two successive absolute changes and the latest roundoff indicator are at most the positive tolerance |
| `EvaluationLimit` | The next whole grid would exceed the budget |
| `DegreeLimit` | The last complete grid has degree 256 |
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
Coordinates retain up to 512 extra digits for narrow translated intervals.

The integral of an odd Chebyshev mode vanishes. For even index 2k the
integral on [−1, 1] is 2/(1 − 4k²). Apply these moments to the discrete
cosine interpolant, halving the highest frequency. The two endpoint
weights are h/(n² − 1). At an interior index j the weight is

```text
(2h/n) [1 − Σ 2 cos(2kjπ/n)/(4k² − 1) − cos(jπ)/(n² − 1)]
```

where k runs from 1 through n/2 − 1. Fold the cosine arguments by
periodicity and reflection to reuse the existing grid. With even n,
the ideal rule integrates through degree n + 1 by interpolation and
symmetry. Decimal nodes, weights and callback results are approximate.
[`DecimalDot`](../../crates/numkit/src/reduction/big/stream.rs) accumulates
the computed products exactly before one final half-even rounding.

Through degree n, all levels together require O(n²) decimal operations,
O(n) stored samples and n + 1 callback evaluations. Large coefficient
sizes and the digit span of weighted products affect cost. Nonfinite
data, negative tolerance, invalid precision, arithmetic limits and
callback failures return an error.

## Independent checks

The [reference generator](../../tools/clenshaw_curtis.py) uses 640-bit
Arb to construct nodes by direct cosines. It solves a Vandermonde system
for the monomial moments to obtain the weights independently. The
[fixture](../../crates/numkit/tests/clenshaw_curtis.txt) covers all 67
nodes and weights through degree 32. Tests also compare 216 integrals
of monomials on [0, 1] with exact fractions.

Each run allowed up to 257 calls.
Errors compare with 100-place references for e − 1, π/2 and √π erf(1).

| Integrand | Interval | Digits | Tolerance | Calls used | Stop | Absolute error |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| exp(x) | [0, 1] | 30 | 1e−18 | 65 | Converged | 2.66e−30 |
| exp(x) | [0, 1] | 68 | 1e−55 | 129 | Converged | 2.34e−68 |
| 1/(1 + x²) | [−1, 1] | 30 | 1e−18 | 257 | Converged | 2.49e−31 |
| 1/(1 + x²) | [−1, 1] | 68 | 1e−55 | 257 | DegreeLimit | 8.20e−69 |
| exp(−x²) | [−1, 1] | 30 | 1e−18 | 129 | Converged | 3.71e−30 |
| exp(−x²) | [−1, 1] | 68 | 1e−55 | 257 | Converged | 1.07e−68 |

Regenerate with python-flint 0.9.0 and FLINT 3.6.0. Rust tests use
the committed file and run without Python.

```sh
python3 -B tools/clenshaw_curtis.py > crates/numkit/tests/clenshaw_curtis.txt
cargo test --locked --features alloc --test clenshaw_curtis
```
