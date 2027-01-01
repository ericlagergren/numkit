# Regularized incomplete beta probabilities

Both [decimal methods](../../crates/numkit/src/math/beta.rs) take arguments
in the order **(x, a, b)**. The first argument is the evaluation point.
The second and third are the shape parameters.

- `Context::regularized_beta(x, a, b)` gives I_x(a,b), the integral of
  t^(a−1) (1−t)^(b−1) from 0 to x divided by the same integral from 0 to 1.
- `Context::regularized_beta_complement(x, a, b)` gives the upper tail
  1 − I_x(a,b). Request this directly to retain small probabilities
  when the lower tail rounds to one.

These operations require `special`. NaNs propagate first, with signaling
NaNs quieted and `INVALID_OPERATION` raised. Otherwise x must be finite
and in [0,1], and both shapes must be finite and strictly positive.
Violations return a quiet NaN and signal `INVALID_OPERATION`.

## Exact paths

At either sign of zero the lower tail is positive zero and the upper
tail is one. At one the results reverse. For a = b = 1 the probabilities
are x and 1 − x. At x = 1/2 with a = b both are 1/2.

Integer shapes give binomial tails. For an integer second shape the
series reduces to a polynomial times x^a. Test the reduced rational
exponent for an exact power, including square and higher roots.
Reflect the arguments to handle the opposite orientation. The budget for
these exact tests grows with working precision.

## Enclosing the probability

Use the positive series with prefactor `x^a (1−x)^b / (a B(a,b))`.
The first term is one. The ratio at index n is
`x(a+b+n)/(a+1+n)`. Its distance from x decreases monotonically.
When the larger of the ratio and x is below one, it supplies a geometric
bound on all omitted terms. Evaluate the prefactor, series and optional
complement using outward arithmetic. Increase precision until both ends
prove the destination value and flags. See [probability.rs](../../crates/numkit/src/math/probability.rs).

[The reference generator](../../tools/decimal_beta.py) computes both
tails with mpmath 1.3.0 at 220 and 300 decimal digits and requires
agreement after nearest-even decimal rounding. [Tests](../../crates/numkit/tests/decimal_beta.rs)
also exercise symmetry, exact ties, directed tails, underflow, invalid
inputs, former precision boundaries and repeated traps.

```sh
python3 -B tools/decimal_beta.py > crates/numkit/tests/decimal_beta.txt
cargo test --locked --features special --test decimal_beta
```

## Inverse probabilities

The [inverse methods](../../crates/numkit/src/math/beta/inverse.rs)
use the same parameter order, replacing x by a probability.

- `Context::regularized_beta_inv(p, a, b)` solves I_x(a,b) = p.
- `Context::regularized_beta_complement_inv(q, a, b)` solves
  1 − I_x(a,b) = q. Pass the upper probability directly when it is
  small enough that 1 − q would round to one.

Both take finite probabilities in [0, 1] and finite positive shapes.
They follow the same NaN and invalid-operation rules as the forward
methods. The lower quantile maps zero to zero and one to one. The
upper quantile reverses these endpoints. The uniform distribution and
symmetry center have direct paths. For the two square-root identities,
the corresponding squared probabilities are evaluated exactly before
rounding or enclosed with outward arithmetic.

### Numerical search

Keep the smaller of the two probabilities without rounding. Only
probabilities above 1/2 need subtraction from one. A comparison at 1/2
selects the nearer endpoint of the answer. For the right endpoint,
exchange a and b and switch tails, so that the search variable t is
always the distance to an endpoint. This preserves relative precision
when t is very small.

Search in z = ln(t). Start at ln(1/2), doubling the magnitude of z
until the two values bracket the target or reach the representable endpoint.
For a lower tail P use the increasing residual ln(P) − ln(target).
For an upper tail reverse its sign. Cache the log-gamma normalization
and evaluate a continued fraction for the proposal. If H is
the direct probability and f is the beta density at t, the reciprocal
slope of this residual for P = H is

```text
H / (t f(t)) = (1 − t) F/u.
```

For P = 1 − H, multiply this by P/H. When H < exp(−1), P exceeds
every smaller target. The sign alone suffices here and the next trial
bisects the bracket. Also bisect if the Newton proposal is outside
the open bracket. The trial budget grows with precision. For working
precision w, stop at zero correction or a logarithmic correction of
magnitude less than 10^(34−w). Apply this last small correction to t
to first order, reflecting the answer only at the end.

### Verification

The root search proposes a value. A terminating expression can prove
an exact root. Otherwise evaluate the forward probability on both sides
of the proposal and require strict inequalities enclosing the target.
Increase precision if the bracket or destination rounding is unresolved.

The [reference generator](../../tools/inverse_beta.py) bisects directly
in x using mpmath 1.3.0 at 155 and 210 digits. The two runs must agree
after decimal rounding. [Tests](../../crates/numkit/tests/inverse_beta.rs)
also check monotonicity, round trips in both tails, directed rounding,
underflow, endpoints and work limits.

```sh
python3 -B tools/inverse_beta.py > crates/numkit/tests/inverse_beta.txt
cargo test --locked --features special --test inverse_beta --test decimal_beta
```

## Beta, Student t and F distributions

The [distribution methods](../../crates/numkit/src/math/beta/distributions.rs)
accept the variate or probability first, then the parameters. Each row
supports the suffixes `_pdf`, `_cdf`, `_sf`, `_inv` and `_isf`. The last two
take the lower or upper probability directly.

| Prefix | Parameters | Support |
| --- | --- | --- |
| `beta` | Positive shapes a, b | 0 ≤ x ≤ 1 |
| `student_t` | Positive degrees of freedom ν | All real x |
| `f` | Positive numerator and denominator degrees of freedom d, e | x ≥ 0 |

Outside the support, the density is zero and the tails are zero or one.
At a finite endpoint, the density is its one-sided limit. An infinite
density or infinite quantile raises `DIVISION_BY_ZERO`. Parameters must be
finite. Invalid parameters or probabilities raise `INVALID_OPERATION`.

For Student t at nonnegative x, the survival function is half the beta
CDF with shapes ν/2 and 1/2 at ν/(ν+x²). Negative x exchanges the tails.
For F, the CDF is the beta CDF with shapes d/2 and e/2 at dx/(dx+e).
Evaluate the smaller beta coordinate directly. Reflection exchanges the
shapes and selects the opposite tail. Quantiles recover the odds from
the beta root and its complement. When the root exceeds one half, solve
for the small complementary coordinate independently. For example,
`f_isf(1e−80, 2, 2)` remains finite at 18 digits even though the matching
CDF rounds to one.

The coordinates, probabilities, inverse roots, complementary coordinates
and Jacobians are enclosed throughout. Use a finite product for the
normalization when one shape is an affordable integer. For other shapes
use directed log gamma. Refine until the outer result and flags agree,
or report insufficient storage if intermediate values cannot be represented.
A plain Student t with one degree of freedom uses the Cauchy formulas.
For F(2,2) the coordinate is uniform and direct division suffices.

### Rounding near F boundaries

For equal degrees, the lower tail is 1/2 at x = 1. Its slope stays
between 10⁻¹⁴ and 10⁶ within 10⁻⁷ of that point for equal degrees
10⁻¹² ≤ d < 10⁶. In this range the [median check](../../crates/numkit/src/math/beta/distributions/fisher.rs)
uses the side of the exact input to round very small displacements
from 1 for the probabilities and from 1/2 for the quantiles. Other
degrees use the general enclosure.

For even integer degrees 2a, 2b with a+b ≤ 65, the guarded estimate
selects a possible rounding boundary. If rounding to p+8 digits and
removing trailing zeros gives a value c with at most p+1 significant
digits, compare the exact result with c. With U = ax, V = b and
n = a+b−1, the CDF is the sum of terms j ≥ a of (U+V)ⁿ divided by
(U+V)ⁿ. The survival function sums j < a instead. For the density,

```text
x f(x) (U+V)^(n+1) = a binomial(n,a) U^a V^b.
```

Clear denominators and determine the sign of the resulting sum.
For a quantile, compare the original probability with the appropriate
tail evaluated at c. A direct match uses ordinary context rounding,
including exact results and ties. Otherwise check another point
10^(adjusted(c)−p−3) toward the answer. This lies closer than the
next grid point or midpoint, even across a power of ten. A failed
bracket gives `INSUFFICIENT_STORAGE`.

Each comparison uses at most 131 signed terms. For an input with r
significant digits and destination precision p, check capacity for a
conservative width of 67(max(r,p)+8)+32 digits before forming the
terms. Accumulate by descending adjusted exponent. Stop when the
current sum dominates all remaining terms, avoiding dense shifts
across extreme exponent gaps. These checks protect selected rounding
decisions. The initial estimate remains approximate.

[Boundary tests](../../crates/numkit/tests/fisher_cuts.rs) cover the
median, asymmetric ties, very small probabilities and their inverse
tails, clamping and traps.

[Distribution tests](../../crates/numkit/tests/beta_laws.rs) compare both
tails and densities to [mpmath at 160 digits](../../tools/beta_laws.py),
invert the reference probabilities and exercise endpoints and limits.

```sh
python3 -B tools/beta_laws.py | cmp - crates/numkit/tests/beta_laws.txt
cargo test --locked --features special --test beta_laws --test inverse_beta --test decimal_beta
```

### Exact tail and density checks

The [reference generator](../../tools/continuous_tails.py) integrates
the beta polynomial over rational numbers for positive integer shapes.
It evaluates each tail separately and differentiates the change of
variable for the density. For F it uses even degrees and the coordinate
dx/(dx+e). For Student t with even d, choose a positive rational r and set

```text
x = (d/r − r)/2
z = d/(d+r²) = (1 + x/sqrt(d+x²))/2.
```

Then z follows a symmetric beta law with both shapes d/2, and the
density multiplier dz/dx is d/(2(x+r)³). Choosing both r and d/r
exercises both signs of x.

The [Rust test](../../crates/numkit/tests/continuous_tails.rs) compares
135 direct results at 24 digits, including an F tail below 10⁻¹⁵⁸⁷.
The generator verifies that recording results at 140 digits preserves
their 24-digit rounding. For each of 82 interior probabilities it also
brackets the inverse between two rational variates that round to the same
24-digit value. Eight probabilities round to one in the file. The test
still inverts their small opposite tails.

SciPy 1.17 and [Boost.Math 1.83](../../tools/continuous_tails.cpp) each
check 178 results with a relative tolerance of 10⁻¹¹. Binary64 underflows
the smaller tail in eight rows. For the remaining 37 rows both libraries
check the density and both tails, and invert each probability up to
0.999999 to limit the loss of precision near one.

```sh
data=crates/numkit/tests/continuous_tails.txt
python3 tools/continuous_tails.py | diff -u "$data" -
cargo test --locked --features special --test continuous_tails
# Optional comparisons require SciPy and Boost headers.
python3 tools/continuous_tails.py --scipy
c++ -std=c++17 tools/continuous_tails.cpp -o /tmp/continuous-tails
/tmp/continuous-tails < "$data"
```

## BID and DPD words

The word methods use the same order (x, a, b). All ten formats provide
const `x.regularized_beta(a,b)` and `x.regularized_beta_complement(a,b)`
for ties to even. Their `_round` variants take an explicit rounding mode
and return flags. The `DecimalInterchange` and `InterchangeContext` methods
accept either encoding for each shape at the width of x.

The [word implementation](../../crates/numkit/src/interchange/transcendental/gamma/beta.rs)
requires no allocation. It checks NaNs and the same mathematical domain
as the decimal context. After endpoints, symmetry and the exact laws
below, the shape range is **10^−16 through 64 inclusive** for each shape.
Exceeding these limits or failing to resolve a rounding returns a quiet
NaN with `INSUFFICIENT_STORAGE`.

### Exact probabilities and scales

At either signed zero return (0,1) and at one return (1,0). The uniform
law keeps the input quantum for x and forms 1−x before rounding.
At x = 1/2 and a = b both probabilities are 0.5. For shapes (1/2,1)
or (1,1/2) test the integer radicand for a perfect square after making
the exponent even. The reflected radicand uses at most 300 fractional
places. When the square root terminates, preserve the square-root quantum
and form its complement before rounding. For a terminating
probability of scale above 150 handled here, at most 70 coefficient
digits give a probability below 10^−80. Its complement is strictly
within half a spacing below one.

For integral shapes let n = a+b−1 and write x = m × 10^−s after
removing trailing coefficient zeros. When n ≤ 64 and ns ≤ 300, use the
binomial identity from the decimal method. Every term and partial sum
is at most 10^(ns), which fits in 1024 bits. Strip trailing zeros from
the result. When necessary remove groups of 75 low digits, retaining
at least 76 digits and a sticky remainder. The resulting coefficient
fits in 512 bits for final rounding at up to 70 digits.

For a requested tail x^n or (1−x)^n, the bound on ns is unnecessary
if the base coefficient has at most floor(300/n) digits. Keep the
denominator entirely in the exponent. For example, the upper tail at
x = 0.99999 and (a,b) = (1,64) is 10^−320, exact on decimal64.

### Positive series

Use (t,u,v) = (x,a,b) for x ≤ 1/2 and (1−x,b,a) otherwise. The latter
subtraction is exact at the workspace scale. For smaller x use its
original mantissa and exponent in ln x. Write

    I_t(u,v) = t^u (1−t)^v S(t) / [u B(u,v)],
    S(t) = Σ cₖ t^k,     c₀ = 1,     cₖ₊₁/cₖ = (u+v+k)/(u+1+k).

Indeed, the coefficient recurrence gives
t(1−t)S′ + [u−(u+v)t]S = u. Differentiating the probability formula
then gives the beta density and the initial value at zero is zero.

The ratios of coefficients are at most (64+k)/(1+k), so the sum
is bounded by (1−t)^−64 ≤ 2^64. From k = 126 onward, each term ratio
is at most (1+63/127)/2 < 3/4. After at most 1,536 steps add three
times the last upper term to the upper sum. This geometric bound
applies even if the terms have stopped decreasing on the working grid.

### Rounding and verification

Compute the negative logarithm of the prefactor via

    D = −u ln t − v ln(1−t) + ln Γ(1+u) + ln Γ(1+v)
        − ln Γ(1+u+v) + ln((u+v)/v).

Use [shifted log-gamma enclosures](log-gamma.md) on the three positive
arguments. The sum u+v is at most 128. As S(t) ≥ 1, D is nonnegative.
Use the [incomplete gamma](incomplete-gamma.md) exponential reduction
and keep its decade separate. Even with the larger multiplier, for
D ≥ 4,200,000 the direct probability is below half the smallest
positive subnormal of any word. For an exponential decade of at least
100 the direct probability is below 10^−79. Either condition places
its complement strictly within half a spacing below one.

Elsewhere, require agreement of the outward endpoint projections
and strict exclusion of exact results before reporting inexactness.
For example I_(1/16)(1/4,1) = 1/2 lies outside the recognized exact
paths. That case returns `INSUFFICIENT_STORAGE`.

The [generator](../../tools/word_beta.py) integrates integer shapes
as exact rational polynomials. Other inputs use Arb through
python-flint 0.9.0 and libmpdec for final projections. The
[tests](../../crates/numkit/tests/word_beta.rs) cover both encodings,
all ten modes, exact ties, subnormals, and mixed encodings.

```sh
python3 -B tools/word_beta.py | diff - crates/numkit/tests/word_beta.txt
cargo test --locked -p numkit --no-default-features --test word_beta --test word_gamma_pq
```
