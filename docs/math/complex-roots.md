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

## Certifying the number of roots in a disk

Use [`RationalPolynomial::count_roots_in_disk`](../../crates/numkit/src/polynomial/rational/sturm/disk.rs)
with a rational center in each coordinate and a positive rational radius.
The result `Certified(k)` proves there are exactly k roots inside, counted
with multiplicity, and none on the circle. `BoundaryRoot` means at least
one root lies on the circle. Choose another radius to obtain a count.

For example, use a rational approximation to an estimated root as the
center. A count of one isolates a simple root. To certify a complete
set of isolating disks, check that they are pairwise disjoint and that
their counts sum to the degree. A count above one alone cannot distinguish
repeated roots from several nearby simple roots.

### Why the count is exact

As real t increases from −∞ to +∞, the point
`z(t) = c + r (1 + it)/(1 − it)` traverses the circle counterclockwise,
omitting only c − r. For degree n, form the polynomial
`H(t) = (1 − it)^n P(z(t))` by homogeneous Horner steps. Its coefficient
of degree n is `(−i)^n P(c − r)`. If that coefficient vanishes, the
omitted point is a root.

Otherwise multiply H by the conjugate of its leading coefficient.
This constant preserves winding and gives real and imaginary polynomials
U and V with deg U = n and deg V < n. A finite point of the contour is
a root precisely when U and V have a common real zero. The last nonzero
signed remainder is a scalar multiple of their gcd. Sturm variations at
both infinities test that gcd for real roots. For example, reciprocal
roots 1/2 and 2 yield a common factor without any real zero for the
unit circle, so rejecting every nonconstant gcd would miss a valid count.

Let S₋ and S₊ be the sign variations at −∞ and +∞ in the signed
remainder sequence starting with U and V, skipping zeros. At an
intermediate zero the two neighbors have opposite signs. The net drop
S₋ − S₊ thus counts jumps of V/U from −∞ to +∞ minus jumps in the
other direction. Even-order poles give no jump. Since V/U tends to
zero at both ends, a continuous argument of H changes by
`π (S₊ − S₋)`. Dividing by `(1 − it)^n` adds nπ. By the argument
principle the root count is `(n − S₋ + S₊)/2`.

All computations use exact rational or integer arithmetic. The chain
can store quadratically many coefficients and large integers can make
a single query expensive. Bound input degree and sizes before accepting
untrusted queries. The [tests](../../crates/numkit/tests/disk_counts.rs)
cover roots on the circle, a cluster at separation 10⁻¹²⁰, the
perturbed Wilkinson polynomial and 486 disks with known root distances.
