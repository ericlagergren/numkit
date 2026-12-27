# Simultaneous complex root estimates

With `alloc`, call
[`Polynomial<Decimal>::complex_roots`](../../crates/numkit/src/complex_roots.rs)
with a method, working precision, absolute tolerance, maximum number of
sweeps and optional initial points. Supply real coefficients in descending
order. Leading zeros are ignored. The zero polynomial has no finite list
of roots. A nonzero constant has an empty list.

The default initial points lie near a circle of radius
1 + max |aᵢ / a₀| for i from 1 to the degree n. Their angles are
(8k + 1)π/(4n) for k from 0 to n − 1. The phase offset avoids an
exactly conjugate starting pair for a quadratic with real roots.
For custom starts, supply n finite complex numbers. Return order
follows the initial points.

## Iteration

At each point z, evaluate P by Horner's rule. Subtract one of the
following corrections, where w runs over the other points.

| Method | Correction |
| --- | --- |
| Durand–Kerner | P(z) / (a₀ ∏(z − w)) |
| Aberth–Ehrlich | P(z) / (P′(z) − P(z) ∑ 1/(z − w)) |

All corrections use the same input points. A point with computed zero
residual stays fixed. A zero denominator or colliding proposal leaves the
entire previous sweep intact. Arithmetic uses the specified precision
with nearest-even rounding. A sweep takes O(n²) complex operations and
O(n) storage for points, residuals, derivatives and trial values. The
degree limit is 64 and precision ranges from 1 to 4,096 digits.

## Interpreting a result

Inspect the stopping reason, the complex residual at each point and
the largest component of the last correction. A small correction is an
estimate of progress. It gives no bound on distance to a root. A zero
residual can result from rounding. For (z − 1)², both 0.999 and 1.001
give zero with four-digit Horner evaluation. With sixteen digits the
residual in each case is 0.000001. Reevaluate the original polynomial
at higher precision when roots are clustered. Certification of isolation,
multiplicity and root counts requires separate bounds.

## Comparison on clustered roots

The [tests](../../crates/numkit/tests/complex_roots.rs) include
(z² + 1)(z² + 1.00000001²). The two positive imaginary roots are
10⁻⁸ apart, as are their conjugates. With default seeds, 64 digits
and an absolute component tolerance of 10⁻⁴⁵, Durand–Kerner took
38 sweeps and Aberth–Ehrlich took 24. Each result matched all four
known roots once to within 10⁻⁵⁰ in each coordinate. Evaluating the
factored form at 96 digits gave residual magnitudes below 10⁻⁵⁸.
Sweep costs differ between methods. These counts describe this input.

```sh
cargo test --locked -p numkit --features alloc --test complex_roots -- --nocapture
```
