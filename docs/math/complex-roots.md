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
O(n) storage for points, residuals, derivatives and trial values. Degree
is limited only by available memory and precision runs up to
`Context::MAX_PRECISION` (guarded by storage availability).

## Interpreting a result

Inspect the stopping reason, the complex residual at each point and
the largest component of the last correction. A small correction is an
estimate of progress. It gives no bound on distance to a root. A zero
residual can result from rounding. For (z − 1)², both 0.999 and 1.001
give zero with four-digit Horner evaluation. With sixteen digits the
residual in each case is 0.000001. Reevaluate the original polynomial
at higher precision when roots are clustered. Certification of isolation,
multiplicity and root counts requires separate bounds.

## Certifying clusters from estimates

Call [`report.certify(&p)`](../../crates/numkit/src/complex_roots/certificate.rs)
with the original `Polynomial<Decimal>`. This uses only the reported points
and the supplied polynomial. It works with either method, even after zero
sweeps. Passing a different polynomial certifies that polynomial. For
rational coefficients and coordinates use
`RationalPolynomial::certify_root_estimates` directly.

The result lists closed disks in estimate order. Its components contain
the **indices** of disks connected by overlap or tangency. A component
of k disks contains exactly k roots with multiplicity. A singleton
component proves a simple root. A group of two can contain two simple
roots or one double root. Even a disk of radius zero can touch a larger
disk. Individual members of a connected group may contain no roots.

### Why the component counts hold

For distinct estimates zᵢ let Q(x) = ∏(x − zᵢ) and compute
wᵢ = P(zᵢ)/(a₀ Q′(zᵢ)) with rational real and imaginary parts. Then

```text
P(x)/a₀ = Q(x) + Σᵢ wᵢ ∏ⱼ≠ᵢ (x − zⱼ).
```

Both sides are monic of degree n and agree at the n distinct estimates.
The right side is the characteristic polynomial of the matrix
diag(z) − w 1ᵀ by the determinant lemma. Row i has diagonal zᵢ − wᵢ
and n − 1 off-diagonal entries −wᵢ. The Gershgorin theorem gives a disk
of radius (n − 1)|wᵢ| about that diagonal. Scaling the off-diagonals
continuously from zero to one keeps all eigenvalues inside the final
disks. The count in each connected component therefore equals the
number of its original diagonal entries, including multiplicities.

Exact squared radii suffice. For radii r and s and center distance d,
the disks meet if g = d² − r² − s² is nonpositive or g² ≤ 4r²s².
The [tests](../../crates/numkit/tests/root_certificates.rs) include a
chain of tangent disks and perturbations by 10⁻⁸⁰. For (z − 1)²
and the guesses 0.999 and 1.001, the radii are both 0.0005. The
disks touch at 1, even when the solver reports two zero residuals.

### Certificate limits

Certificates have no fixed degree cap, no 1,024-bit rational or LCD cap,
and no 308-digit/exponent decimal cap. Inputs are validated for finiteness,
nonvanishing polynomial, matching estimate count, and distinct estimates.
Decimal expansion checks `coeff::fits` before allocating powers of ten,
and vector allocations use `try_reserve_exact`, returning
`ConversionError::Range` on arithmetic or storage limits. Signed zeros
agree at every exponent. The work is quadratic in the number of estimates
and uses linear storage in rational numbers. Integer bit lengths can grow
well beyond the inputs.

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
cargo test --locked -p numkit --features alloc --test root_certificates simultaneous_cluster_progress -- --nocapture
```

The second command checks certificates for (z² + 1)(z² + b²) with
b = 1 + gap. Each run uses default seeds, 64 digits, tolerance 10⁻⁴⁵,
and a sweep limit from 0, 8, 16, 24, 32, 40, 52 and 80. Both methods
gave a single component of four disks at zero sweeps and two components
of two disks at eight sweeps. The table gives the first **tested limit**
that isolated four simple roots and the actual sweep count when allowed
up to 80 sweeps. These measures can differ because a cluster can separate
before the correction meets the tolerance.

| Gap | Durand–Kerner first limit | Durand–Kerner sweeps | Aberth–Ehrlich first limit | Aberth–Ehrlich sweeps |
| --- | ---: | ---: | ---: | ---: |
| 10⁻⁴ | 24 | 24 | 16 | 16 |
| 10⁻⁸ | 32 | 38 | 24 | 24 |
| 10⁻¹² | 52 | 51 | 32 | 32 |
| 0 | None | 80 | None | 80 |

With zero gap the two double roots remained in separate components
of two disks each at the final limit. Each test independently verifies
the multiplicity in each component against the known roots.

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

## Exact rectangle counts and isolation

[`RationalPolynomial::count_roots_in_rectangle`](../../crates/numkit/src/polynomial/rational/sturm/rectangle.rs)
takes the bottom left and top right corners as `Complex<Rational>`.
Both coordinates must increase strictly. `RectangleRootCount::Certified(k)`
proves that the open rectangle contains exactly k roots with multiplicity
and that all four edges are free of roots. A root on an edge or at a
corner gives `BoundaryRoot`. The zero polynomial also gives this result.

### Orientation and boundary checks

Write P = A + iB along the counterclockwise contour. Choose k in 1
through 5 so U = A + kB is nonzero at all four corners. A nonzero
corner image rules out at most one k. If all five choices fail, there
is a corner root. The shear from (A, B) to (U, B) has determinant one
and preserves winding about zero.

Substitute each edge as `z(t) = from + (to − from)t` for t in [0, 1].
The leading coefficient is real on horizontal edges and on vertical
edges of even degree. Here use V = B. Otherwise it is purely imaginary
and take V = −A. Then V/U = kB/U − 1 has exactly the jumps of B/U.
In both cases U has full degree and V has smaller degree.

The signed remainder chain of U and V ends in a multiple of their
gcd. Test that gcd for real zeros **on the segment** with a second
Sturm chain. Only these common zeros put a root on the contour.
If there are none, the variation drop along the edge is the Cauchy
index of B/U. Summing around the contour cancels the corner values
of arctan(B/U). To keep the argument continuous, subtract π at each
jump from −∞ to +∞ and add π for a reverse jump. Thus half the sum of **end minus
start** variations gives the root count. For P(z) = z on the square
with corners ±1 ± i the result is one, as required by the orientation.

### Keeping every root under a split budget

[`isolate_roots_in_rectangle`](../../crates/numkit/src/polynomial/rational/sturm/rectangle/isolate.rs)
returns `None` for a root on the initial contour. Otherwise, the report
contains disjoint open rectangles, each with exact distinct and weighted
counts. To count distinct roots, divide P by gcd(P, P′) and count the
roots of that square-free polynomial. A complete report has one distinct
root per region and both side lengths within the requested positive
width. An incomplete report can still locate a whole cluster.

Work breadth first. For degree d, cut the longest side at a fraction
`1/2 + j/(4d)` for j = 0 through d. A root can block only one of those
parallel lines. Each attempted cut consumes one unit of the global
budget. Once one child's contour is certified root-free, the shared
edge and the other child's contour are also root-free. Subtract counts
to get the sibling's counts. When the budget expires, keep every
remaining nonempty region, including one whose last cut met a root.

A standalone count has the same input-growth caveats as a disk count.
Isolation needs at most two counts for the outer rectangle and two per
attempted cut. The caller supplies the cut budget as a `u32`. The degree
follows the polynomial's storage width. Each cut multiplies a common
coordinate denominator by at most 4d. Intermediate integer polynomials
can be much larger than the inputs.

[Tests](../../crates/numkit/tests/rectangle_counts.rs) exercise all five
shear choices, irrational boundary roots, 225 rectangles with known
multiplicities, and a cluster separated by 10⁻⁶⁰. They check the exact
multiplicity at degree 17, root coverage with more than 128 attempted
cuts, and coefficients, corners, and widths wider than 256 bits.

Run the isolation benchmark with
`cargo test --release --locked -p numkit --features poly --test rectangle_counts benchmark_rectangle_isolation -- --ignored --exact --nocapture`.
