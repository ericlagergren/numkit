# Isolating real roots of rational polynomials

Use [`RationalPolynomial::isolate_real_roots`](../../crates/numkit/src/roots/rational.rs)
for one bounded search. For several searches, build a
[`RealRootCounter`](../../crates/numkit/src/polynomial/rational/sturm.rs)
once and call `isolate` on it. The counter stores integer Sturm chains
for the square-free factors grouped by multiplicity. All comparisons
and subdivisions use exact arithmetic.

When a closed interval already isolates a single distinct root, use
[`AlgebraicReal`](algebraic-real.md) for exact equality, rational
comparison and refinement of that root.

```rust
use numkit::{Rational as Q, RationalPolynomial as P, RealRootRegion};

let f = P::new([Q::ONE, Q::ZERO, Q::from_integer(-2)]);
let square = &f * &f;
let counter = square.real_root_counter().unwrap();
let result = counter.isolate(Q::ZERO..=Q::from_integer(2), &Q::new(1, 8)?, 4)?;
assert!(result.is_complete());
assert_eq!(result.count.distinct, 1);
assert_eq!(result.count.with_multiplicity, 2);
assert_eq!(result.regions, [RealRootRegion::Isolated {
    lower: Q::new(11, 8)?,
    upper: Q::new(3, 2)?,
    multiplicity: 2,
}]);
# Ok::<(), numkit::ConversionError>(())
```

The example encloses the double root √2 in (11/8, 3/2). The
polynomial is positive at both endpoints. Uniqueness follows from
the Sturm count even without a sign change.

## Searching the whole real line

Use `RationalPolynomial::isolate_all_real_roots` with the same width
target and budget to search the entire real line. For leading
coefficient a let M be the largest magnitude of any remaining
coefficient, or zero for a constant. The exact rational Cauchy radius
R = 1 + M/|a| provides a finite search interval [−R,R].

Indeed, if t = |x| > R then the sum of the magnitudes of all lower
terms is at most M(tⁿ − 1)/(t − 1), strictly less than |a|tⁿ.
The leading term cannot cancel. This bound can be conservative,
so a known smaller domain may reduce the number of splits.

## Interpreting the result

The input is a closed rational interval [a,b]. The output regions
are ordered, pairwise disjoint and cover all roots in [a,b]. There
are three possible kinds.

- `Exact` records a root found at an input endpoint or a midpoint.
- `Isolated` records one distinct root in an open interval of width
  at most the requested target, with its exact multiplicity.
- `Unresolved` records an open interval that needs more work. It
  contains several distinct roots or is wider than the target.
  Its two root counts are still exact.

Use `region.bounds()` to preserve endpoint inclusion when passing
the region to `counter.count`. Replacing the open intervals with
closed ones could count a neighboring exact root twice. Use
`result.is_complete()` to require individual isolation at the
requested width. The total count is available at every budget.

An exact [minimax certificate](rational-minimax.md) uses these
inclusion flags to identify the signs of successive error contacts.

A width of zero requests exact points only. A rational root can
remain unresolved in a bisection that never lands on it. A reversed
range or negative width returns `ConversionError::Invalid`. The
zero polynomial vanishes everywhere, so it has no finite counter
and the direct method returns the same error.

## Why coverage is preserved

Let L(x) and U(x) count the roots strictly below x and at or below x.
Each formula applies to both distinct and multiplicity-weighted counts.
The difference U(x) − L(x) counts just the point x. For a < b,
L(b) − U(a) counts the open interior (a,b), and U(b) − L(a) counts
the entire input [a,b]. A singleton input is tested once.

At a midpoint m the interior count decomposes exactly as

    L(b) − U(a) = (L(m) − U(a)) + (U(m) − L(m)) + (L(b) − U(m)).

The three summands describe disjoint sets. Emit a point when the
middle term is positive and queue each nonempty open child.
On reaching the budget, classify every remaining region by its
count and width. Summing the final region counts therefore recovers
the input count. Subdivision uses breadth-first order.

## Cost and checks

With s actual splits, at most s + 2 points need two rank queries
each. Initial endpoints consume no split budget. Each queued region
or output region contains a distinct root, so at most degree(P)
such regions need storage at once. Sorting the final regions takes
O(k log k) endpoint comparisons for k returned regions. Endpoint bit
lengths can grow with depth and Sturm chains can store quadratically
many integers of growing size. Limit degree, operand sizes and split
budget for untrusted inputs.

[Tests](../../crates/numkit/tests/rational_isolation.rs) check every
budget from 0 to 14 on a polynomial with repeated endpoint and midpoint
roots. They also cover irrational roots of even multiplicity, roots
spaced by 10⁻¹²⁰ and all 20 double roots of the squared Wilkinson
polynomial. Run from the workspace root.

```sh
cargo test --locked -p numkit --features alloc --test rational_isolation --test sturm_counts
```
