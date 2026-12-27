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

### Mass over a measured success probability

Use [`x.binomial_pmf_at(n, k, p)`](src/sets/beta/binomial.rs) for
Pr(X = k) with the same trial and precision limits as the tails.
For 0 ≤ k ≤ n form the mass C(n,k) x^k (1−x)^(n−k) directly using
the original coordinates and 16 guard digits. Empty products equal one,
including at x = 0 or 1. Counts outside the support have zero mass.
The zero-trial and out-of-range constant cases still check the domain.

In the open unit interval the derivative has the sign of k − n x.
The minimum therefore occurs at an endpoint. For 0 < k < n include
the peak whenever the outward enclosure of k/n overlaps the measured
range. Round k/n and (n−k)/n upward separately to bound this maximum.
For example, n = 3 and k = 1 over [1/4, 3/4] gives a maximum of 4/9
at 1/3. Both endpoint masses are smaller.

The [tests](tests/binomial.rs) check all 6,435 masses from independent
Bernoulli convolutions, interior peaks, signed count limits, clipped
measurements and masses down to 10^−7680.

### Quantiles for a fixed binomial law

The [count methods](src/sets/beta/binomial.rs) take a fixed
`numkit::discrete::Binomial` with rational success probability and
up to 4,096 trials. The measurement supplies the requested probability
levels. Both methods return a closed interval with exact integer endpoints
covering all requested counts. There is no precision parameter.

- `levels.binomial_quantile(&law)` gives the first support count k
  satisfying Pr(X ≤ k) ≥ level.
- `levels.binomial_isf(&law)` gives the first support count k satisfying
  Pr(X > k) ≤ level. Replace the level by its exact rational complement,
  including at jumps, and reverse the endpoints.

Clip the original levels to [0,1] before converting them. Empty,
undefined and partially valid inputs follow the forward methods.
A law with only one support point needs no endpoint conversion.
Otherwise each nonzero term of a clipped endpoint, including a center
and signed radius before cancellation, must have stored scale and
adjusted exponent at most 16,384. This bounds alignment work and keeps
the exact denominator within the law's 65,536-bit budget. Excess work
gives `RealError::Limit`.

The [tests](tests/binomial.rs) check both inverse conventions at 6,435
exact cumulative levels from Bernoulli convolutions and across each
of the 6,240 nonterminal jumps. Additional tests cover a probability of
10^−7680, the trial limit, exterior contacts and remote exponents.

## Beta density

Use [`x.beta_pdf_at(a, b, p)`](src/sets/beta/density.rs) for the density
of a beta law with positive integer shapes a + b − 1 ≤ 64 at 1 through
4,096 significant digits. Every finite argument is valid. The density
is zero outside [0,1], so a measurement crossing the support boundary
includes zero in its image. At x = 0 use b if a = 1 and zero otherwise.
At x = 1 use a if b = 1 and zero otherwise. Thus the uniform density
is one throughout the closed unit interval, including its endpoints.

On [0,1] put n = a + b − 2 and k = a − 1. The identity

```text
x^(a−1) (1−x)^(b−1) / B(a,b) = (n+1) C(n,k) x^k (1−x)^(n−k)
```

reduces the problem to the binomial mass above, including the check
for an interior maximum. Scale the working interval with its 16 guard
digits before the final outward rounding. The [tests](tests/beta_density.rs)
check every supported shape pair at one half through the recurrence
B(a+1,b−1) = a B(a,b)/(b−1), support contacts, interior extrema,
reflection and small values.

```sh
cargo test --locked -p numkit-real --test beta_density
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
