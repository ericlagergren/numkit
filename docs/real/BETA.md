# Regularized incomplete beta for measured probabilities

The [two methods](../../crates/numkit/src/real/sets/beta.rs) accept a measured x, positive integer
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

## Beta distribution probabilities

[`beta_cdf_at` and `beta_sf_at`](../../crates/numkit/src/real/sets/beta/distribution.rs) take
fixed positive decimal shapes a and b in steps of 1/2 with a + b ≤ 65.
Compare each shape to the exact half steps before any arithmetic, even
on empty input. Both integer shapes allow 1 through 4,096 significant
digits. A nonintegral shape limits the request to 1 through 256.

Every real x is valid here. The CDF is zero for x ≤ 0 and one for
x ≥ 1. Strict survival reverses these constants. Hence the endpoints
of the measurement clamped to [0, 1] suffice, in increasing order
for the CDF and decreasing order for survival. A nonempty measurement
disjoint from [0, 1] gives the appropriate constant. Empty input
remains empty. For two integer shapes use the same directed sums and
16 guard digits as the regularized beta methods.

For the other shapes use the [positive series](#fisher-f-probabilities-with-one-or-two-odd-degrees)
with z = x, w = 1 − x and the same 40 guard digits, ratio check and
term cap. For a singleton retain the original x until taking its
square root. Likewise retain the raw offset for a ball centered at one
when forming √w. Either root can be representable even when its square
would underflow. For remaining ball endpoints at or below 1/2 use
interval subtraction from one for w. Above that threshold form w from
the original center and signed offset with a decimal sum, subject to
its span limit. This preserves small differences near one.

If projection encloses both zero and a positive coordinate, double
its precision up to 8,192 digits and return `RealError::Unresolved`
if still undecided. A proven zero coordinate gives an exact endpoint
probability. For equal shapes at x = 1/2 symmetry gives exactly 1/2.
The final bounds can be wider than adjacent grid points.

The [tests](../../crates/numkit/tests/real/beta_distribution.rs) compare both tails to
[Arb references](../../tools/beta_distribution.py) and check the exact
identity Iₓ(i/2, 1)² = x^i and its reflection for every supported odd i
with second shape one. With python-flint 0.9 run

```sh
python3 tools/beta_distribution.py | diff -u crates/numkit/tests/real/beta_distribution.txt -
cargo test --locked -p numkit --features real,solve --test real -- beta_distribution:: beta:: f_odd_tails::
```

### Beta quantiles and inverse survival

[`beta_inv_at` and `beta_isf_at`](../../crates/numkit/src/real/sets/beta/distribution/quantiles.rs)
accept the same shapes and 1 through 128 significant digits. Clip
measured probability levels to the closed interval [0, 1] before
rounding. A disjoint measurement gives an undefined image. A clipped
measurement gives a bounded partial image, including singleton contact
at zero or one. The increasing quantile maps zero to zero and one to
one. The decreasing inverse survival function reverses these values.
Two integer shapes use the [integer inverses](#inverting-either-probability).

Otherwise work at w = precision + 52 digits. Form both probability
coordinates from the original data as above. A singleton zero
coordinate certifies an exact endpoint. At each interior endpoint
require the lower bound on the smaller probability r to be at least
10^(−10¹²). A smaller bound gives `RealError::Limit`, even if the
upper bound reaches the cutoff or the lower bound underflows.

When converting a level above 1/2 to its complement, exchange the
roles of CDF and survival. For a remaining survival level, exchange
the shapes as well and reflect the result. Put i and j equal to twice
the resulting shapes and enclose the [Fisher quantile](#fisher-quantiles-with-one-or-two-odd-degrees)
X at r. The beta coordinates are

```text
z = iX / (iX+j),    1−z = j / (iX+j).
```

Use z directly for an increasing root and the second weight for a
reflected root, which decreases with r. Thus a lower bound needs
downward rounding of r in the first case and upward rounding in the
second. Both weights use interval division with denominator at least
j. Each endpoint takes at most 4(w + 8) interval Newton steps with
the same term cap and `RealError::Unresolved` behavior as Fisher
inversion. The bounds need not be adjacent.

The [tests](../../crates/numkit/tests/real/beta_quantiles.rs) check both directions against
[Arb bisection](../../tools/beta_quantiles.py), exact endpoints,
tiny distances from one and both sides of the work cutoff. With
python-flint 0.9 run

```sh
python3 tools/beta_quantiles.py | diff -u crates/numkit/tests/real/beta_quantiles.txt -
cargo test --locked -p numkit --features real,solve --test real -- beta_quantiles:: beta:: f_odd_quantiles::
```

## Fisher F distribution

[`f_cdf_at` and `f_sf_at`](../../crates/numkit/src/real/sets/beta/fisher.rs) take fixed positive
integer numerator and denominator degrees of freedom 2a and 2b, with
their sum at most 130. Precision is 1 through 4,096 significant digits
for two even degrees and 1 through 256 if either is odd. All real
x are in the domain. For x ≤ 0 the CDF is zero and the strict survival
probability is one. A measurement crossing zero is fully defined, and
an empty measurement stays empty. Invalid parameters and precision are
checked first. Arithmetic errors, including overflow while bounding a
positive measurement, propagate.

For x > 0 let z = ax/(ax+b) and w = b/(ax+b). The CDF is I_z(a,b) and
the survival probability is I_w(b,a). These follow by substituting z
in the F density. Since z increases with x, the CDF uses the measured
endpoints in increasing order and survival uses them in reverse.

For two even degrees use (ax, b) up to x = 1 and (a, b/x) above one. Both weights
stay below 65 and their sum is at least one. Divide each lower weight
by the upper total for lower coordinates, and each upper weight by
the lower total for upper coordinates. Evaluate the positive polynomial
below at these directed coordinates with 16 guard digits. Neither tail
requires subtracting a rounded probability or a rounded coordinate
from one. Underflow can give a zero lower bound. The methods retain
outward upper bounds and do not promise adjacent endpoints.

The [tests](../../crates/numkit/tests/real/fisher.rs) compare both tails with exact integrals
and check reciprocal symmetry, mixed measurements and exponent limits.
Run `cargo test --locked --features real,solve --test real fisher::`.

### Fisher F probabilities with one or two odd degrees

For at least one odd degree the [implementation](../../crates/numkit/src/real/sets/beta/fisher/odd.rs)
uses the [density's square-root coordinates](#fisher-f-density-with-one-or-two-odd-degrees)
and its normalization factor C = (a/b)/B(a,b). Select the smaller of
the two upper bounds for √z and √w. When selecting √w, exchange the
roles of z and w, and of a and b, in the formula below. Verify that
the squared upper bound on the selected coordinate is at most 0.51.

Integration by parts gives

```text
I_z(a,b) − I_z(a+1,b) = z^a w^b / (a B(a,b)).
```

The remainder after k steps is I_z(a+k,b). Its numerator is at most
z^k B(a,b). Its denominator B(a+k,b) is at least (3/4)^k times the
positive integral of t^(a−1)(1−t)^(b−1) over [3/4, 7/8]. Hence the
remainder vanishes. With rising factorials the result is

```text
I_z(a,b) = (√z)^(2a) (√w)^(2b) / (a B(a,b))
           × Σ_{k≥0} (a+b)_k z^k / (a+1)_k.
```

For k ≥ 160 the ratio to the next term is at most
0.51 (65+k)/(1.5+k) < 3/4. If the upper bound on the argument is
at most 0.01, the ratio is at most 0.01 × 65/1.5 < 1/2 for all
k ≥ 0 and the same stopping test can start immediately.
Add zero through four times the first
omitted term to the partial sum. Work at d = p + 40 digits with at
most 160 + 6d recurrence steps per endpoint, including the omitted
term. The series stop changes the width only. Using the roots directly
for the powers keeps half powers available even when z itself rounds
down to zero.

For the opposite probability, subtract the resulting working
interval from one before rounding outward. Its beta coordinate is
at least 0.49. On [0.48, 0.49] the beta integrand is at least
0.48^(a+b) ≥ 0.48^65, while B(a,b) ≤ B(1/2,1/2) = π < 4. Thus a
probability obtained by complement is at least 0.48^65/400.
The very small probabilities always use the direct series. Equal
degrees at x = 1 give 1/2 exactly by symmetry. The projection and
π budgets match the density method at the indicated working precision.
An unproved coordinate bound gives `RealError::Unresolved`.

The [tests](../../crates/numkit/tests/real/f_odd_tails.rs) check 56 [Arb pairs](../../tools/f_odd_tails.py)
including the switch at 1:129 and 129:1 and the decimal exponent
limits. They verify reciprocal tail squares by exact rational
arithmetic at all 64 odd degrees paired with two. From the root
with python-flint 0.9, run

```sh
python3 tools/f_odd_tails.py | diff -u crates/numkit/tests/real/f_odd_tails.txt -
cargo test --locked -p numkit --features real,solve --test real -- f_odd_tails:: fisher:: f_odd_density::
```

## Student t distribution

[`student_t_cdf_at` and `student_t_sf_at`](../../crates/numkit/src/real/sets/beta/student.rs)
enclose cumulative and strict survival probabilities of the standard
Student t distribution for measured t and fixed integer degrees of freedom
ν from 1 through 64. They accept 1 through 4,096 significant digits for
even ν and 1 through 256 for odd ν. Every real argument is valid. Empty
input stays empty after parameter checks. Measurement arithmetic errors
propagate.

### Even ν = 2m

Put s = t/√(ν + t²). The Student density is proportional to
(1 + t²/ν)^(−m−1/2). Since t = √ν s/√(1−s²), the transformed density
is proportional to (1−s²)^(m−1) on [−1, 1]. Therefore z = (1+s)/2
has the beta distribution with shapes m and m. The CDF is I_z(m,m),
the strict survival probability is I_(1−z)(m,m), and both are exactly
1/2 at zero. The CDF increases throughout and survival decreases, so
opposite endpoints give their lower bounds.

For x = |t| ≤ 1 set v = x, r = ν. Otherwise scale by x, setting v = 1
and computing r = (ν/x)/x without forming x². Write h = √(v²+r). The
two coordinates in decreasing order are (h+v)/(2h) and r/(2h(h+v)).
The identity (h−v)(h+v) = r avoids subtraction in the smaller one.
Take interval bounds throughout with 16 guard digits. Swap tails for
negative t, then evaluate the positive polynomial below with directed
rounding. Underflow may produce a zero lower bound, and bounds need
not be adjacent.

The [tests](../../crates/numkit/tests/real/student.rs) integrate the transformed density exactly
when √(ν + t²) is rational. They also verify an algebraic identity for
ν = 2, reflection, measurements spanning zero and extreme inputs.
Run `cargo test --locked --features real,solve --test real student::`.

### Odd ν = 2m + 1

The [odd-degree kernel](../../crates/numkit/src/real/sets/beta/student/odd.rs) changes variables
to θ = atan(t/√ν). The density in θ is cos(θ)^(2m)/(π C_m) where
C_j = choose(2j,j)/4^j. Integration by parts gives the integral of
cos(θ)^(2m) over [−π/2, π/2] as π C_m. Reflect negative inputs, then
compute the small tail at x = |t|. At zero both tails are exactly 1/2.

Up to the outward upper bound for √ν, put s = x/√ν. The integral from
0 to atan(s) starts at A_0 = atan(s). The same integration by parts gives

```text
A_j = ((2j−1) A_(j−1) + s/(1+s²)^j) / (2j).
Pr(T > x) = 1/2 − A_m/(π C_m).
```

For larger x put r = √ν/x and y = r²/(1+r²). The remaining area is
the integral of sin(θ)^(2m) from 0 to atan(r). Substitution z = sin(θ)
and expansion of (1−z²)^(−1/2) give

```text
Pr(T > x) = √y y^m / (π C_m) · Σ(j ≥ 0) C_j y^j / (ν+2j).
```

Since x > √ν, intersect the outward enclosure of y with [0, 1/2].
The ratio of successive terms is at most 1/2, so twice the upper bound
of the first omitted term bounds the remainder. Form √y as r/√(1+r²)
to preserve very small Cauchy tails when squaring r underflows. The
probability itself can still underflow, giving a zero lower bound.
The larger tail uses the complementary interval.

Work at w = precision + 32 digits with at most 31 recurrence steps and
4w + 9 terms per series including the first omitted term. Evaluate π
once by Machin's formula and at most one additional series per endpoint.
The [tests](../../crates/numkit/tests/real/student_odd.rs) compare against 72 incomplete beta
references across all odd degrees, including neighbors of √63. They
also compare ν = 1 with the standard Cauchy polar angle.

```sh
python3 tools/student_odd.py | diff -u crates/numkit/tests/real/student_odd.txt -
cargo test --locked --features real,solve --test real student_odd::
```

## Fisher F and Student t densities

The [density methods](../../crates/numkit/src/real/sets/beta/pdf.rs) for Student t and Fisher F
with two even degrees use the same degrees of freedom and precision
budgets as their respective tails. These paths use 16 guard digits
and round outward. For Fisher F with one or two odd degrees see below.

For `f_pdf_at(2a, 2b, p)` with integer a, b, put z = ax/(ax+b) and
w = b/(ax+b) at nonnegative x. The derivative of z is (a/b) w²,
so the density is

```text
a C(a+b−1,b) z^(a−1) w^(b+1).
```

Use the scaled weights from the tail calculation for x > 1. The
density is zero at negative arguments. At zero use one if a = 1 and
zero otherwise. For a > 1 the peak occurs at x = b(a−1)/(a(b+1)).
If the mode may lie inside the measured range, include the density
at weights a−1 and b+1. The remaining extrema occur at the endpoints.

For `student_t_pdf_at(ν, p)`, let m = floor(ν/2) and
C_m = choose(2m,m)/4^m. The peak at zero equals m C_m / √ν for
even degrees of freedom and 1/(π C_m √ν) for odd degrees of freedom.
Multiply by (ν/(ν+t²))^((ν+1)/2) at each measured endpoint. For
|t| > 1 divide ν by |t| twice before forming this fraction. A range
crossing zero includes the peak. Underflow may give a zero lower
bound even at a positive density.

The [tests](../../crates/numkit/tests/real/beta_law_density.rs) check all 2,080 even Fisher F modes
against exact rational densities. They also check Student t values
using a recurrence for the squared peak and 100 decimal places of π.

```sh
cargo test --locked --features real,solve --test real beta_law_density::
```

### Fisher F density with one or two odd degrees

For `f_pdf_at(i, j, p)` with at least one odd degree use positive
integers i and j with i + j ≤ 130 and 1 through 256 digits. Write
a = i/2 and b = j/2. At x > 0 the
[odd-degree calculation](../../crates/numkit/src/real/sets/beta/fisher/odd.rs) uses

```text
f(x) = (a/b) Γ(a+b)/(Γ(a) Γ(b)) (√z)^(i−2) (√w)^(j+2).
```

Reduce each gamma factor by steps of one to Γ(1) = 1 or Γ(1/2) = √π.
When one degree is odd the square roots of π cancel. With two odd
degrees the denominator includes π. For i = 2 the constant is one.

For x ≤ 1 use D = ix+j and compute √z = √x √(i/D), √w = √(j/D).
For x > 1 use D = i+j/x and compute √z = √(i/D), √w = √(j/D)/√x.
These identities keep D between 1 and 130 and retain the smaller
square root even if the weight itself underflows. Each square root
uses directed rounding. The logarithmic derivative has the sign of
j(i−2) − i(j+2)x. For i > 2 include the interior mode as above using
z = (i−2)/(i+j) and w = (j+2)/(i+j) if it may lie in the measurement.
For i ≤ 2 the density decreases on positive arguments.

All negative arguments give zero. At zero the density is one for
i = 2 and zero for i > 2. When i = 1, zero alone is undefined.
A negative interval ending at zero has a bounded partial image
containing just zero. A measurement starting at zero and extending
to a positive argument gives a partial ray with its lower bound
at the right endpoint. If the measurement also extends below zero,
use zero as the lower bound of the ray.

Work at d = p + 24 digits, with at most 8d + 18 terms for π.
Interval endpoints and singleton balls use exact inputs. A ball
projection that loses a strictly positive lower endpoint retries
up to 8192 digits, then gives `RealError::Unresolved`. Directed
products can widen the bounds, including near decimal powers.

The [tests](../../crates/numkit/tests/real/f_odd_density.rs) check 253 interior modes by a
squared beta recurrence, 57 independent [Arb values](../../tools/f_odd_density.py)
and the reciprocal law x² f(i,j,x) = f(j,i,1/x). Run from the root
with python-flint 0.9.

```sh
python3 tools/f_odd_density.py | diff -u crates/numkit/tests/real/f_odd_density.txt -
cargo test --locked --features real,solve --test real -- f_odd_density:: beta_law_density::
```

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

The [tests](../../crates/numkit/tests/real/binomial.rs) use independent rational Bernoulli
convolutions at 1/4, 1/2 and 3/4 for every trial count through 64
and every k from 0 through n. They also check measured tails down
to 10⁻⁷⁶⁸⁰, extreme signed counts, partial domains and limits.

```sh
cargo test --locked --features real,solve --test real -- binomial:: beta::
```

### Mass over a measured success probability

Use [`x.binomial_pmf_at(n, k, p)`](../../crates/numkit/src/real/sets/beta/binomial.rs) for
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

The [tests](../../crates/numkit/tests/real/binomial.rs) check all 6,435 masses from independent
Bernoulli convolutions, interior peaks, signed count limits, clipped
measurements and masses down to 10^−7680.

### Quantiles for a fixed binomial law

The [count methods](../../crates/numkit/src/real/sets/beta/binomial.rs) take a fixed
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

The [tests](../../crates/numkit/tests/real/binomial.rs) check both inverse conventions at 6,435
exact cumulative levels from Bernoulli convolutions and across each
of the 6,240 nonterminal jumps. Additional tests cover a probability of
10^−7680, the trial limit, exterior contacts and remote exponents.

## Beta density

Use [`beta_density_at`](../../crates/numkit/src/real/sets/beta/distribution/density.rs) with
the same fixed decimal shapes and precision as the [distribution
tails](#beta-distribution-probabilities). Two integer shapes delegate
to the integer method below. For other shapes put i = 2a and j = 2b.
Recover 1/B(a,b) by multiplying the [Fisher constant](../../crates/numkit/src/real/sets/beta/fisher/odd.rs)
by j/i. With 24 guard digits, form both coordinates as for the tails
and evaluate

```text
f(x) = (√x)^(i−2) (√(1−x))^(j−2) / B(a,b).
```

Use repeated multiplication or, for an exponent of −1, divide by a
strictly positive root. The derivative in (0, 1) has the sign of
(i−2)(1−x) − (j−2)x. For both i,j > 2 include the maximum at
x = (i−2)/(i+j−4) whenever its outward bounds overlap the measured
range. Form 1−x independently as (j−2)/(i+j−4). For i = j = 1 the
interior critical point is a minimum of 2/π at x = 1/2. Otherwise
the endpoint values suffice.

Exterior points give zero. At x = 0 use b when a = 1 and zero when
a > 1. At x = 1 use a when b = 1 and zero when b > 1. A measurement
touching a finite jump from outside includes both zero and the limit.
A shape of 1/2 excludes the corresponding endpoint. A pole alone gives
an undefined image and contact only from outside gives a partial zero.
Approaching a pole from inside gives a partial ray bounded below by
the finite minimum, including zero if there are exterior points.

The [tests](../../crates/numkit/tests/real/beta_half_density.rs) compare 44 density values
with [Arb](../../tools/beta_half_density.py), check 124 reflected peak
bounds against exact rational squares and cover both singularities
and finite jumps. With python-flint 0.9 run

```sh
python3 tools/beta_half_density.py | diff -u crates/numkit/tests/real/beta_half_density.txt -
cargo test --locked -p numkit --features real,solve --test real -- beta_half_density:: beta_density::
```

### Integer shape method

Use [`x.beta_pdf_at(a, b, p)`](../../crates/numkit/src/real/sets/beta/density.rs) for the density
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
digits before the final outward rounding. The [tests](../../crates/numkit/tests/real/beta_density.rs)
check every supported shape pair at one half through the recurrence
B(a+1,b−1) = a B(a,b)/(b−1), support contacts, interior extrema,
reflection and small values.

```sh
cargo test --locked --features real,solve --test real beta_density::
```

## Independent checks

The [tests](../../crates/numkit/tests/real/beta.rs) expand (1−t)^(b−1) before integration and
evaluate the alternating polynomial with exact rational arithmetic.
They cover both tails for all 2,080 shape pairs at x = 1/2, a grid
including both extremes, direct probabilities down to 10⁻⁷⁶⁸⁰, and
balls separated from 1 by less than a working unit.

```sh
cargo test --locked --features real,solve --test real beta::
```

## Inverting either probability

The [inverse methods](../../crates/numkit/src/real/sets/beta/inverse.rs) accept the same shapes
and measured domain, with 1 through 128 output digits. Use
`regularized_beta_inv_at(a, b, precision)` for the increasing lower
probability and `regularized_beta_complement_inv_at` for the decreasing
upper probability. A small upper probability enters the solve directly.
Both methods share the original endpoint clipping rules above.

At each endpoint use the smaller probability t. A target above 1/2
is replaced by its complement formed from the original data. Use
I₁₋ₓ(b,a) = 1 − Iₓ(a,b) to select the shapes and whether to reflect the
result. A lower bound on 1 − x needs an upper bound on x and conversely.
Round t toward the required bound on its increasing inverse, then solve
for that rounded target. This preserves the requested inequality.

For 0 < t ≤ 1/2 let F(x) = Iₓ(a,b) with the selected shapes. Interpreting
F as the probability of at least a successes in n independent trials,
the event that the first a succeed gives the lower bound and the union
over a-subsets gives the upper bound

```text
x^a ≤ F(x) ≤ C(n,a) x^a < 10^20 x^a.
```

If e is the adjusted exponent of t, start with L = 0 and
H = 10^ceil((e+1)/a). This encloses the root and H is less than
10^22 times its value, independent of e. Use the full signed 64-bit
decimal exponent. By Bernoulli's inequality, x^a ≤ 1/2 also implies
1 − x ≥ 1/(2a), limiting relative accuracy loss on reflection.

At a strictly interior trial m, compute directed bounds on F(m). If
the upper bound is at most t, m can replace L. If the lower bound is
at least t, m can replace H. Equality of both with t certifies a root.
Otherwise try two more points between L and m and between m and H.
Keep this inner bracket only after proving both endpoint inequalities.
Rounded trial locations need not be exact midpoints.

For p output digits the solver uses p + 16 digits and at most
4(p + 24) iterations per endpoint, at most 608. Each iteration makes
at most four directed polynomial evaluations. Apart from exact cases,
stop when L is positive and the upward width has adjusted exponent
strictly below the adjusted exponent of L minus (p + 4), meaning
the width is less than L × 10^−(p+4). Indecisive comparisons, a missing
interior trial and iteration exhaustion return `RealError::Unresolved`.
The final grid enclosure need not be adjacent.

The [tests](../../crates/numkit/tests/real/beta.rs) invert both exact rational polynomial values
at 56 combinations of shapes and roots. Additional cases cover ties,
an unresolvable subnormal root, a probability of 10⁻⁷⁶⁸⁰ and a root
whose exponent is below the signed 32-bit range.

## Fisher F quantiles

The [inverse Fisher methods](../../crates/numkit/src/real/sets/beta/inverse/fisher.rs) take
positive integer degrees of freedom with sum at most 130. Use
`f_inv_at(df1, df2, precision)` for a cumulative probability p on
[0, 1) and `f_isf_at(df1, df2, precision)` for a survival probability q
on (0, 1]. Both accept 1 through 128 significant digits.

The endpoints p = 0 and q = 1 give zero. A measurement reaching the
open probability endpoint from within has a partial image extending to
positive infinity. A measurement touching only that endpoint is undefined.
For exterior tangent balls the remaining endpoint can still be expressed
as a sum of center and signed radius. Detect exact contact by rounding
a clipped endpoint downward at one or upward at zero. A strictly interior
value cannot round to the tested boundary in that direction.

### Even-degree Fisher quantiles

For degrees 2a and 2b use the solver and iteration limits of the beta inverse.

The change of variable z = aX/(aX + b) gives the beta density with
shapes a and b. If the solver returns z, form X = b z / (a (1−z)).
If it returns the complementary coordinate w, form X = b (1−w) / (a w).
This retains a tiny denominator even when 1−w rounds to one. For a lower
bound, round the numerator down and denominator up. Reverse these choices
for the upper bound. A zero denominator or nonrepresentable working ratio
gives `RealError::Limit`. Arithmetic errors and unresolved comparisons
propagate. The final enclosure need not be adjacent.

### Fisher quantiles with one or two odd degrees

The [mixed solver](../../crates/numkit/src/real/sets/beta/fisher/odd/inverse.rs) uses the
smaller tail, with original endpoints or their direct complements.
Since 1/X has the law with swapped degrees, invert a small upper
probability by swapping degrees and taking the reciprocal of the
resulting lower-tail root. Reverse the rounding direction for this
step. Equal degrees give median one exactly.

For the resulting degrees i, j and small probability r ≤ 1/2,
start in the coordinate t = √(iX/j). Its CDF is

```text
G(t) = (2/B) ∫₀ᵗ v^(i−1) (1+v²)^(−(i+j)/2) dv,
B = B(i/2,j/2).
```

For 1 ≤ i,j and i+j ≤ 130, B ≤ π since both beta parameters
are at least 1/2. Restrict the beta integral to u in [0, 1/128].
Here (1−u)^(j/2−1) ≥ (1−u)^64 ≥ 1−64u ≥ 1/2, so
B ≥ 128^(−i/2)/i. This gives G(t) ≤ 2 (√128 t)^i for all t ≥ 0.
For 0 ≤ t ≤ 1/10 the integrand factor (1+v²)^(−(i+j)/2)
is at least 1−65v² ≥ 0.35, giving G(t) ≥ 10^−3 t^i.

Write a = adjusted(r), so 10^a ≤ r < 10^(a+1). Take

```text
L = 10^(floor(a/i)−2)
H = 10^ceil((a+4)/i) if this is at most 1/10, otherwise 64.
```

Then G(L) ≤ 2 (√128/100)^i 10^a < r. The small choice of H
gives G(H) ≥ 10^(a+1). At H = 64 use the swapped upper bound
1−G(64) ≤ 2 (√128/64)^j < 1/2. Map the bracket outward to
X = (j/i) [L,H]², with a strictly positive lower endpoint.

At interior midpoint v intersect X with
`v − (CDF(v) − r) / PDF(X)`. The mean value theorem retains the
root, including when the residual overlaps zero. Use the full
density envelope with a possible interior maximum. Check that
its lower bound is positive before division.

Work at w = precision + 52 digits. Require the working r ≥ 10^(−10¹²)
so the starting powers, positive densities and reciprocals stay within
the exponent range. A smaller interior value gives `RealError::Limit`.
Take at most 4(w + 8) steps, each with at most 160 + 6w series terms
after the seed. Stop at a singleton or a width below 10^(−precision−4)
times the lower bound. An invalid, stalled or exhausted bracket gives
`RealError::Unresolved`.

The [mixed tests](../../crates/numkit/tests/real/f_odd_quantiles.rs) use twelve
[independent brackets](../../crates/numkit/tests/real/f_odd_quantiles.txt) from
[incomplete beta bisection](../../tools/f_odd_quantiles.py).
They also check closed forms, reciprocal symmetry, both sides of the
half-probability switch, support contacts and the series cutoff.
Reproduce with python-flint 0.9 and run with

```sh
python3 tools/f_odd_quantiles.py | diff -u crates/numkit/tests/real/f_odd_quantiles.txt -
cargo test --locked --features real,solve --test real f_odd_quantiles::
```

### Even-degree checks

The [tests](../../crates/numkit/tests/real/beta.rs) include 105 exact comparisons from rational
integrals and reciprocal symmetry, a survival probability of
10^−5,000,000,000, and clipped, tangent and unbounded images.

```sh
cargo test --locked --features real,solve --test real beta::fisher
```

## Student t quantiles

The [inverse Student methods](../../crates/numkit/src/real/sets/beta/inverse/student.rs) accept
fixed integer ν from 1 through 64 and 1 through 128 significant digits.
Both `student_t_inv_at` and `student_t_isf_at` use the open probability
interval (0, 1). Approaching an endpoint from the interior gives an
unbounded partial image, while contact only at zero or one gives an
undefined image. The inverse survival function reverses the direction.

### Even-degree inverse

For ν = 2m work with w = precision + 20 digits. Away from the center, invert the
smaller probability using the symmetric beta distribution with shapes
m and m. Its coordinate z = (1 + t/√(ν+t²))/2 is increasing, so apply
the increasing transform

```text
t = √ν (z−1/2) / (√z √(1−z)).
```

For a complementary coordinate negate the result and reverse the
direction of the bound. Taking separate square roots avoids underflow
of the product before the division. The beta solver uses at most
4(w + 8) iterations per endpoint and can return `RealError::Unresolved`
on inconclusive comparisons.

#### Close to the median

Compute the directed shift p−1/2 from the original endpoint, using
`DecimalSum` for balls. This preserves offsets smaller than one unit at
the median, subject to the decimal span and exponent limits. For a
shift of magnitude at most 1/128 put r = 2|p−1/2| and v = |t|/√(ν+t²).
The normalized central mass satisfies

```text
r = v M(v),    M(v) = Σ(j = 0..m−1) choose(2j,j) ((1−v²)/4)^j.
```

Indeed, differentiate v M(v). Successive terms cancel by the coefficient
ratio (2j−1)/(2j), leaving a constant times (1−v²)^(m−1). The values at
zero and one fix the normalization. Since M ≥ 1, start with [0,r].
Intersect the current interval V with r/M(V) up to w times. Every step
retains the true solution. In exact arithmetic the derivative of r/M
on [0,r] is nonnegative and at most 2(m−1)r²/(1−r²) < 1/64. Even when
rounding stops contraction the remaining interval is valid. Convert
back using |t| = v √(ν/(1−v²)) and apply the requested sign.

The [tests](../../crates/numkit/tests/real/beta.rs) check squared quantiles using exact rational
density integrals, offsets as small as 10^−120 in measured balls,
a survival probability of 10^−7680 and both open boundaries.

```sh
cargo test --locked --features real,solve --test real beta::student
```

### Odd-degree inverse

For ν = 2m + 1 the [solver](../../crates/numkit/src/real/sets/beta/inverse/student/odd.rs)
brackets s = |t|/√ν. Write N = π C_m. The normalized central mass
from zero to s is

```text
D(s) = (1/N) ∫₀ˢ (1+v²)^(−m−1) dv.
```

First shift the original probability by −1/2 at p + 20 digits,
directing the rounding by the requested bound and tail. Recover the
sign from this shift and the choice of CDF or survival. Let δ denote
its magnitude. A zero shift gives zero.

For δ ≤ 1/8, solve D(s) = δ directly on [0, 4δ]. At s = 1
the recurrence for A_m above gives A_m ≥ C_m A_0 = C_m π/4,
so D(1) ≥ 1/4. The derivative of D decreases, hence D(s) ≥ s/4 on
[0, 1]. This bracket preserves even very small offsets from the median.

Otherwise use the smaller tail q, rounding the original probability or
its exact complement down for a larger magnitude and up for a smaller
one. For s ≥ 1 bound the integrand above by v^(−ν−1) for v ≥ s.
The normalized tail is at most s^−ν/(νN) ≤ s^−ν, since the largest
of 2m + 1 binomial coefficients is at least their average and thus
ν C_m ≥ 1. Start on [0, 10^ceil(−adjusted(q)/ν)]. Require a working
tail at least 10^(−10¹²), otherwise return `RealError::Limit`. This
keeps all powers well inside the Decimal exponent range, including
the reciprocal derivative below. At ν = 1 and q = 1/4 the magnitude
is exactly one by the Cauchy identity atan(1) = π/4.

Multiply the residual D(s) − δ or q − (1/2 − D(s)) by N. Up to s = 1
evaluate the integral by the recurrence for A_m. For s > 1 subtract
the direct reciprocal tail integral from q N, retaining the small
coordinate. Both forms have derivative (1+s²)^(−m−1). For bracket X
and its rounded interior midpoint v update with interval arithmetic

```text
X ← X ∩ (v − residual(v) (1+X²)^(m+1)).
```

By the mean value theorem the root remains enclosed even if the
residual sign is inconclusive. A proven sign excludes the opposite
half. Stop on a singleton or once the width is less than
10^(−p−4) times the positive lower bound. Multiply by √ν and apply
the selected sign and outward final rounding. Bounds need not be
adjacent.

Use w = p + ceil(p/2) + 48 digits for the inversion, allowing extra
places for the absolute truncation bound near zero. Per endpoint
evaluate π once and take at most 4(p + 16) steps. Each step uses
one of the two series above, with at most 4w + 9 terms, and at most
31 recurrence steps. An empty intersection, stalled refinement or
iteration exhaustion gives `RealError::Unresolved`.

The [tests](../../crates/numkit/tests/real/student_odd_quantiles.rs) compare to twelve
[brackets](../../crates/numkit/tests/real/student_odd_quantiles.txt) obtained by
[independent incomplete beta bisection](../../tools/student_odd_quantiles.py).
They exercise both switches, Cauchy identities, the exponent limit,
small measured median offsets and open endpoints. Reproduce with
python-flint 0.9 and run with

```sh
python3 tools/student_odd_quantiles.py | diff -u crates/numkit/tests/real/student_odd_quantiles.txt -
cargo test --locked --features real,solve --test real student_odd_quantiles::
```
