# Regularized incomplete beta for measured probabilities

The [two methods](src/sets/beta.rs) accept a measured x, positive integer
shapes a and b with n = a + b − 1 ≤ 64, and 1 through 4,096 significant
digits. `regularized_beta_at` encloses Iₓ(a,b). The decreasing
`regularized_beta_complement_at` encloses 1 − Iₓ(a,b) directly.

## Coverage before rounding

The domain is the closed unit interval. Empty measurements remain empty.
Disjoint inputs are undefined. Inputs crossing either boundary give a
bounded partial image, including a singleton if only one endpoint is
valid. Both methods reject invalid shapes or precision even for an
empty measurement.

Interval endpoints compare directly with 0 and 1. For a ball with center
c and radius r, exact membership at 0 and 1 decides whether the center
can reach the domain and which endpoints to clip. If c < r or c > 1,
an intersecting ball extends outside. Otherwise 0 ≤ r ≤ c ≤ 1. If the
ball contains 1 then c ≥ 0.5, so we can form 1 − c exactly and compare
it with r to distinguish contact from crossing. A rounded interval
touching 1 alone cannot establish membership.

## Fisher F distribution

[`f_cdf_at` and `f_sf_at`](src/sets/beta/fisher.rs) take fixed positive
even numerator and denominator degrees of freedom 2a and 2b, with their
sum at most 130. Precision is 1 through 4,096 significant digits. All real
x are in the domain. For x ≤ 0 the CDF is zero and the strict survival
probability is one. A measurement crossing zero is fully defined, and
an empty measurement stays empty. Invalid parameters and precision are
checked first. Arithmetic errors, including overflow while bounding a
positive measurement, propagate.

For x > 0 let z = ax/(ax+b) and w = b/(ax+b). The CDF is I_z(a,b) and
the survival probability is I_w(b,a). These follow by substituting z
in the F density. Since z increases with x, the CDF uses the measured
endpoints in increasing order and survival uses them in reverse.

Use weights (ax, b) up to x = 1 and (a, b/x) above one. Both weights
stay below 65 and their sum is at least one. Divide each lower weight
by the upper total for lower coordinates, and each upper weight by
the lower total for upper coordinates. Evaluate the positive polynomial
below at these directed coordinates with 16 guard digits. Neither tail
requires subtracting a rounded probability or a rounded coordinate
from one. Underflow can give a zero lower bound. The methods retain
outward upper bounds and do not promise adjacent endpoints.

The [tests](tests/fisher.rs) compare both tails with exact integrals
and check reciprocal symmetry, mixed measurements and exponent limits.
Run `cargo test --locked -p numkit-real --test fisher`.

## Bounds

For nonnegative x and y = 1 − x, the lower probability equals

```text
Σ(j = 0..b−1) C(n,j) x^(n−j) y^j.
```

Differentiating cancels consecutive terms, leaving
a C(n,a) x^(a−1) (1−x)^(b−1), the normalized density. The sum vanishes
at x = 0. Interchanging x with y and a with b gives the upper tail.
Thus the lower probability increases and the upper decreases, and
each range requires only the two clipped endpoints.

The implementation starts with S = 1 and successively forms
S ← Sx + C(n,j)y^j for j from 1 to b−1. Multiplying by x a more times
completes the sum. All terms are nonnegative. Rounding both coordinates,
powers, products and sums downward bounds an endpoint from below.
Rounding everything upward bounds it from above. The binomial recurrence
uses exact integer arithmetic. For balls the complement coordinate is
a single rounding of 1 − c ∓ r using `DecimalSum`, subject to its
`MAX_PRECISION` span. This retains distances much smaller than one
working unit at 1.

The working precision is the requested precision plus 16 digits.
Intersect the result with [0, 1] and round outward to the requested
grid. The bounds need not be adjacent. Neither tail calls a scalar
special-function estimate. The methods are eager and do not support
noninteger shapes or lazy `Real` expressions.

## Independent checks

The [tests](tests/beta.rs) expand (1−t)^(b−1) before integration and
evaluate the alternating polynomial with exact rational arithmetic.
They cover both tails for all 2,080 shape pairs at x = 1/2, a grid
including both extremes, direct probabilities down to 10⁻⁷⁶⁸⁰, and
balls separated from 1 by less than a working unit.

```sh
cargo test --locked -p numkit-real --test beta
```
