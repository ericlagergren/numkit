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

## Binomial tails for a measured probability

For n independent trials with a common success probability x, let
X count the successes. Use `x.binomial_cdf_at(n, k, p)` for Pr(X ≤ k)
and `x.binomial_sf_at(n, k, p)` for the strict survival probability
Pr(X > k). Both methods allow 0 through 64 trials, any signed 64-bit
count and 1 through 4,096 output digits.

For 0 ≤ k < n, take a = k + 1 and b = n − k. The lower beta
probability sums the cases with at least k + 1 successes. The
complementary beta probability sums at most k successes. Thus the
CDF decreases in x and survival increases. Both are evaluated directly,
including small tails when the other probability rounds to one.

For k < 0 the CDF is zero and survival is one. For k ≥ n those
values reverse. This covers zero trials without constructing a beta
distribution with a zero shape. Both methods still classify the
original input in [0, 1]. A measurement just touching the unit
interval can give a partial singleton even for a constant probability.
An empty input stays empty and an entirely invalid one is undefined.
The constant cases require no arithmetic on complement coordinates.

The [tests](tests/binomial.rs) use independent rational Bernoulli
convolutions at 1/4, 1/2 and 3/4 for every trial count through 64
and every k from 0 through n. They also check measured tails down
to 10⁻⁷⁶⁸⁰, extreme signed counts, partial domains and limits.

```sh
cargo test --locked -p numkit-real --test binomial --test beta
```

## Independent checks

The [tests](tests/beta.rs) expand (1−t)^(b−1) before integration and
evaluate the alternating polynomial with exact rational arithmetic.
They cover both tails for all 2,080 shape pairs at x = 1/2, a grid
including both extremes, direct probabilities down to 10⁻⁷⁶⁸⁰, and
balls separated from 1 by less than a working unit.

```sh
cargo test --locked -p numkit-real --test beta
```
