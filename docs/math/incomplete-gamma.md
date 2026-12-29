# Regularized incomplete gamma functions

With `alloc`, [`Context::gamma_p(a, x)` and `Context::gamma_q(a, x)`](../../crates/numkit/src/math/incomplete_gamma.rs)
return the lower and upper regularized incomplete gamma functions.
Their common density is `t^(a−1) exp(−t) / Γ(a)`. P integrates from
zero to x and Q from x to infinity. Each method rounds separately
in the caller's context. The two rounded answers can sum to a value
different from one.

The shape a must be finite and strictly positive. The argument x must
be nonnegative, with either sign of zero accepted. NaNs follow context
propagation rules. Invalid arguments raise `INVALID_OPERATION`.
The exact endpoint pairs are (0, 1) at zero and (1, 0) at +∞.
Both zero and one respect exponent clamping.

See [Poisson probabilities and quantiles](poisson.md) for integer-count
applications of the two direct tails.

## Shape one

The density becomes exp(−t). Thus Q(1,x) = exp(−x) and
P(1,x) = −expm1(−x). For positive finite x both tails use the
[certified exponential bounds](certified-exp.md). Subtracting a
rounded Q from one can discard the entire lower tail.

Both kernels default to 100,000 working places and honor a smaller
`Context::with_work_limit`. A larger limit can extend the budget for Q.
The expm1 kernel for P caps work at 100,000 places. The exact endpoints
need no workspace.

To round P, exchange floor with ceiling and half-floor with half-ceiling
before evaluating expm1. Negating the result then gives the requested
direction, including positive zero when P underflows. This sign change
preserves all range conditions and does not affect NaN propagation.
The same bounds apply to the Poisson CDF and survival probability at
count zero within their supported range.

## Integer shapes 2 through 64

For positive integer n, integration by parts gives
`Q(n,x) = exp(−x) Σ x^j/j!` for 0 ≤ j < n. Evaluate this positive
polynomial by Horner's rule in both directions and multiply by the
corresponding exponential bounds. Keep the exponential's scale separate
until after multiplication. At x = 2,302,585,092,994,046,200, exp(−x)
alone underflows even in the widest context, while Q(64,x) is normal.

For P above the shape, subtract the opposite bounds on Q from one.
For x ≤ n, compute P directly by summing the positive terms starting
at j = n and multiplying by exp(−x). From j ≥ 2n onward, each true
ratio x/(j+1) is less than 1/2. Even if x rounds up past n in the
workspace, twice the upper bound on the first omitted term covers
the remaining sum. The stopping test only controls the width. The same
[recurrences](../../crates/numkit/src/math/incomplete_gamma/integer.rs)
also enclose measured inputs. Since the integrand is strictly less
than t^(n−1)/(n−1)! for t > 0, P lies strictly below x^n/n!. Keep
this extra upper bound for tiny x when the leading term is exactly
on a grid point or midpoint.

For positive finite decimal x the polynomial is positive and rational,
and exp(−x) is transcendental. Both tails therefore lie strictly between
their decimal bounds. Round each bound from the interior, accepting only
agreement on the representation and all status flags. Start with p+16
working places plus the nonnegative part of the adjusted exponent of x.
Double until agreement or the smaller of the caller's work limit and
100,000 places. These guarantees also cover Poisson counts 1 through 63
in the supported range.

To reproduce the [near-boundary tests](../../crates/numkit/tests/incomplete_gamma.rs),
use Arb at 205 decimal places. Bisect integer m in [0, 2n × 10^125]
at x = m × 10^−125 until consecutive integers give P on opposite
sides of a target r. Use r = 0.45 at n = 2 and r = 0.55 at n = 64.
Independently check that the upper integral Q straddles 1 − r.
The probability changes by less than the argument step because
`exp(−x) x^(n−1)/(n−1)! < 1`.

## Choosing a tail for other shapes

Let `L = a ln x − ln Γ(a+1)`. The [gamma recurrence and Stirling correction](../../crates/numkit/src/math/gamma.rs)
provide the log term. Keep the exponent of each exponential separate
through the final multiplication. This allows a tiny tail to remain
available even when the other probability rounds to one.

* For a ≥ 1 and x < a+1, evaluate P directly as `exp(L−x)` times the
  sum starting at one with successive ratios `x/(a+k)` for k ≥ 1.
  The terms are positive and the ratios decrease. After k ≥ 2 the
  remaining tail is bounded by the last term times
  `x/(a+k+1−x)`, less than a million in the supported range.
* For a < 1 and x ≤ 1, integrate the alternating exponential series.
  Put `D = Σ (-1)^(k+1) x^k / (k! (a+k))` for k ≥ 1. Then
  `P = exp(L) (1−a D)`. If L < −1, use this formula directly.
  Otherwise compute `Q = (1−exp(L)) + exp(L) a D`, retaining extra
  places for the leading zeros in a. The alternating terms decrease
  and the next term bounds the omitted series.
* Otherwise compute `Q = exp(L−x) a h` with the continued fraction
  `h = 1 / (b₀ + c₁/(b₁ + c₂/(b₂ + …)))` where `bₖ = x+1−a+2k` and
  `cₖ = k(a−k)`. Ratios of successive numerators and denominators
  keep the convergents in range. A zero numerator terminates the
  fraction. Otherwise three consecutive steps must have the two ratios
  within the working tolerance. This is a convergence heuristic.

If a complement is needed, subtract before rounding. When the direct
tail has adjusted exponent below −(p+8), round a value just below one
so directed modes can still distinguish the side. For tiny x and a ≥ 1,
P is positive and at most x.

## Guard digits and resource limits

Outside integer shapes 1 through 64 and the exact endpoints, the methods
return guarded approximations. The convergence tests and guard digits do
not establish correct rounding for every input.

* After exact endpoints, the methods require a finite precision
  p ≤ 512, a ≤ 1,000,000 and at most 65,536 terms or continued fraction
  steps per evaluation. If the result cannot be resolved within these
  limits the caller receives quiet NaN with `INSUFFICIENT_STORAGE`.
* For the guarded paths, try n = p+40 significant digits, then
  2p+80 when a rounding boundary remains close. Series and fraction
  tests use tolerance `10^(−n−8)`.
  Fixed-point work uses n+48 decimal places plus the number of decades
  by which a lies below one, capped at n+24 extra places.
* If a is still smaller, scale it up to an adjusted exponent of −n−24
  and undo that shift in Q. This uses the linear behavior
  `Q(a,x) = a E₁(x) + O(a²)` at fixed x > 0. Even the largest
  magnitude of ln x for a decimal input costs at most 19 digits.
* For x ≥ 10¹⁹, Markov's inequality applied to exp(t/2) gives
  `Q ≤ 2^a exp(−x/2)`, below every supported context's least subnormal.
  The range and rounding rules still determine whether Q becomes zero
  or a positive subnormal. Other finite non-endpoint results also
  report `INEXACT | ROUNDED` with the applicable range conditions.

## Inverse probabilities

[`Context::gamma_p_inv(a, p)` and `Context::gamma_q_inv(a, q)`](../../crates/numkit/src/math/incomplete_gamma/inverse.rs)
solve for x in P(a,x) = p and Q(a,x) = q. The first quantile increases
with its probability and the second decreases. Supply the small tail
directly when possible. For example, `gamma_q_inv(1, 1e-1000)` gives
approximately 2302.585. Subtracting that probability from one at 34
digits first would give exactly one and lose the finite quantile.

The shape must be finite and positive. Both probabilities include the
endpoints of [0, 1]. NaNs follow context propagation rules. Invalid
inputs signal `INVALID_OPERATION`. At p = 0 or q = 1 the result is
positive zero, subject to exponent clamping. At p = 1 or q = 0 the
result is positive infinity with `DIVISION_BY_ZERO`.

For a probability above one half, take the exact complement of the
original input and switch tails. Use y = ln x to keep a tiny positive
quantile away from zero during iteration. In real arithmetic,

    (ln p + ln Γ(a+1)) / a ≤ y ≤ ln(2(a − ln q)).

The lower bound follows from P ≤ xᵃ/Γ(a+1). Markov's inequality gives
Q ≤ 2ᵃ exp(−x/2), and ln 2 < 1 gives the upper bound. Evaluate the
increasing residual ln(P/p) or ln(q/Q) with the forward kernels and a
cached ln Γ(a+1). Its derivative in y is x times the gamma density
divided by the selected tail. Bisect when the Newton step would leave
the bracket or the reciprocal derivative would be too large to expand.
The computed bracket uses approximate comparisons. It provides a
safeguard during iteration, without certifying the returned digits.

Each pass allows 96 steps, with the forward series and fraction budgets
per step. Start with n = p+40 for context precision p and retry with
2p+80 if necessary. Use n+48 fractional places plus one per decade of
shape below one. Stop when the absolute Newton correction in y is
below 10⁻ⁿ. Keep n−8 significant digits and check the distance to a
rounding boundary before finalization. Interior results use the caller's
rounding mode and signal `INEXACT | ROUNDED` with any range conditions.
Exact contexts, precision above 512, shapes outside [10⁻⁵¹², 10⁶],
exhaustion or unresolved rounding signal `INSUFFICIENT_STORAGE` and give
quiet NaN after endpoint handling.

For an integer shape k a tiny lower quantile can almost coincide with
a representable number or midpoint L. If the leading term Lᵏ/k! equals
the input exactly and 0 < L < 1/4, the quantile lies strictly between
L and L + 2L². Indeed at the upper point the integral divided by the
leading term at L is at least (1+2L)ᵏ exp(−L−2L²), greater than one
since ln(1+2L) ≥ 2L−2L². When this correction is smaller than the guard
digits, preserve its positive direction. At k = 1 the sharper estimate
p < −ln(1−p) < p+p² also applies for 0 < p < 1/2.

## Verification

The [generator](../../tools/incomplete_gamma.py) uses exact dyadic
arguments at 2048 bits. It divides directed MPFR enclosures of the
upper incomplete gamma and gamma, then subtracts in the opposite
direction to enclose P. Python's libmpdec checks both ends against the
stored references at 7, 34 and 70 digits in all ten modes.
The [tests](../../crates/numkit/tests/incomplete_gamma.rs) include
transition points, tiny shapes, very small tails, exponent limits,
traps, work limits and clamped endpoints.

```sh
python3 -B tools/incomplete_gamma.py | diff - crates/numkit/tests/incomplete_gamma.txt
cargo test --locked --features alloc --test incomplete_gamma --test gamma
```

For the inverses, [python-flint 0.9.0](../../tools/inverse_gamma.py)
evaluates each regularized tail directly at 1,024 bits. Decimal bisection
uses only strict Arb comparisons to locate and verify both ends of each
[bracket](../../crates/numkit/tests/inverse_gamma.txt). The [tests](../../crates/numkit/tests/inverse_gamma.rs)
require those ends to agree after rounding at 7, 34 and 70 digits.
The cases cover both tails down to 10⁻¹⁰⁰⁰ and a shape of 10⁻³⁰.

```sh
python3 -B tools/inverse_gamma.py | diff - crates/numkit/tests/inverse_gamma.txt
cargo test --locked --features alloc --test inverse_gamma
```

## Gamma and chi-square distributions

The [distribution methods](../../crates/numkit/src/math/incomplete_gamma/distribution.rs)
use a positive shape a and positive scale b. For a chi-square law with ν
degrees of freedom, a = ν/2 and b = 2. Fractional degrees of freedom are
allowed. The argument comes first.

| Quantity | Gamma method | Chi-square method | Interior formula |
| --- | --- | --- | --- |
| Density | `gamma_pdf(x, a, b)` | `chi_square_pdf(x, ν)` | exp((a − 1) ln(x/b) − x/b − ln Γ(a) − ln b) |
| Cumulative probability | `gamma_cdf(x, a, b)` | `chi_square_cdf(x, ν)` | P(a, x/b) |
| Survival probability | `gamma_sf(x, a, b)` | `chi_square_sf(x, ν)` | Q(a, x/b) |
| Quantile | `gamma_inv(p, a, b)` | `chi_square_inv(p, ν)` | b times the lower-tail inverse |
| Inverse survival | `gamma_isf(q, a, b)` | `chi_square_isf(q, ν)` | b times the upper-tail inverse |

For a negative argument, the density and CDF are zero and survival is one.
At zero the density is infinite for a < 1, 1/b for a = 1 and zero for a > 1.
At positive infinity the density and survival are zero. The inverse CDF
maps zero to zero and one to positive infinity. Inverse survival reverses
these endpoints. Infinite values at finite inputs raise division by zero.

Both tails are computed directly. For instance, at x = 200 and ν = 2,
the CDF rounds to 1 at eight digits while survival is 3.7200760 × 10⁻⁴⁴.
Supply the small probability unchanged to the matching inverse.

The distribution methods reserve 48 guard digits for scaling and the log
density. Nontrivial evaluations therefore allow up to 464 output digits.
The incomplete gamma work limits above apply. Failure to represent the
scaled argument or an intermediate quantile gives insufficient storage.
Results are guarded approximations. The [reference generator](../../tools/gamma_distribution.py)
evaluates the two integrals independently with mpmath at 145 and 210 digits.

## BID and DPD words

All ten formats provide allocation-free const `a.gamma_p(x)` and
`a.gamma_q(x)` (ties to even), with `gamma_p_round` and `gamma_q_round`
for explicit rounding and status. Generic `DecimalInterchange` and
`InterchangeContext` methods accept either encoding of x at the same
width. The result keeps the encoding of the shape a.

These methods use the same domain, endpoint pairs and NaN rules
described above. After endpoints, they require **10^−16 ≤ a ≤ 256**.
An unsupported interior shape or unresolved rounding gives a quiet NaN
with `INSUFFICIENT_STORAGE`. The
[word kernel](../../crates/numkit/src/interchange/transcendental/gamma/incomplete.rs)
uses a fixed workspace with a bounded number of steps.

### Common factor

For finite nonzero inputs, put

    D = x + ln Γ(1+a) − a ln x.

Use the 128-place [shifted log-gamma enclosure](log-gamma.md) for
ln Γ(1+a), and enclose ln x from the original significand and exponent.
Since the lower series starts at one, exp(−D) ≤ P ≤ 1, so D ≥ 0.
Compute exp(D) = m × 10^k and divide the selected multiplier below
by m. Retain the scale 10^−k separately until projection. The opposite
tail uses subtraction from one before final rounding.

### Lower tail for x ≤ a + 16

Compute P = exp(−D) Σ tⱼ with t₀ = 1, tⱼ/tⱼ₋₁ = x/(a+j).
Through j = 16 the ratio is at most 16/j. Afterward it is at most
one, and from j = 288 it is at most 1/2. Thus the whole sum is below
290 × 16^16 / 16! < 10^10. Stop after at most 832 terms beyond t₀.
At every stop j ≥ 16. The remaining positive terms sum to at most
tⱼ x/(a+j+1−x) ≤ 272 tⱼ. Add this bound to the upper endpoint.

For an integer shape n and tiny x, the leading term Y = x^n/n! can be
an exact rounding boundary. The integrand bound 1−x < exp(−t) ≤ 1 on
[0,x] gives (1−x)Y < P < Y. For x < 10^(−p−4) and n ≤ 64, remove
trailing zeros from the coefficient of x and adjust its exponent.
If n times the remaining digit count is at most 150, evaluate Y by
exact integer division with p+3 or p+4 quotient digits, where p is
the destination precision. The strict loss from Y is then less than
one quotient unit.
At zero remainder decrement the quotient. For a nonzero remainder require
that it covers the upper bound on the loss, otherwise use the general
enclosure. In either successful case keep a sticky remainder to record
that the true value is strictly between successive quotient integers.
Here the power uses at most 150 digits, n! at most 90 and the scaled
numerator and denominator at most 164. This path also places Q strictly
below one within half the adjacent spacing.

### Upper tail for x > a + 16

Change variables in the integral from x to infinity by writing its
integration variable as x(1+t). Then Q = exp(−D) a I₀, where

    Iₖ = ∫₀^∞ exp(−xt) t^k (1+t)^(a−k−1) dt,
    Jₖ = ∫₀^∞ exp(−xt) t^k (1+t)^(a−k) dt.

We have Iₖ = Jₖ − Jₖ₊₁. Integration by parts gives
x J₀ = 1 + a I₀ and x Jₖ = k Iₖ₋₁ + (a−k) Iₖ for k ≥ 1.
Eliminating J gives a continued fraction with Rₖ = Iₖ/Iₖ₋₁,

    Rₖ = k / (x + 2k + 1 − a + (a−k−1) Rₖ₊₁),
    I₀ = 1 / (x + 1 − a + (a−1) R₁).

Each ratio is strictly between zero and one because the integrands
differ by the factor t/(1+t). Start at R₅₁₃ ∈ [0,1] and intersect every
new ratio with [0,1]. When a is integral the coefficient vanishes at
k = a−1, so start there instead. At every step including k = 0,
the denominator is at least x+k if a < k+1 and at least x+2k+1−a
otherwise. Both are above 16. This proves positivity and a I₀ ≤ 16
without assuming convergence of successive approximations.

### Extreme tails and checks

For x ≥ 4,200,000, Markov's inequality applied to exp(0.9t) gives
Q ≤ 10^a exp(−0.9x). This lies below half the least positive decimal256
subnormal. The same bound on magnitude holds for the selected direct
tail when D ≥ 4,200,000 because both multipliers are below 10^10.
In these cases place the direct tail strictly above zero and the
complement strictly below one, with the requested rounding and flags.
For k ≥ 100 the omitted tail is below 10^−89 and the complement
can be rounded directly from below one. Other cases require strict
exclusion of exact results and matching endpoint projections.

The [generator](../../tools/word_gamma_pq.py) uses python-flint 0.9.0
for the smaller probability and libmpdec for the final rounding or
complement. At tiny x with n ≤ 3 it uses the integral inequalities
above and exp(−t) ≤ 1−t/2 on [0,1/2]. These give bounds on the loss
from Y between xY/4 and xY. The
[tests](../../crates/numkit/tests/word_gamma_pq.rs) exercise both sides
of the switch, all ten rounding modes, subnormal tails and shape limits.

```sh
python3 -B tools/word_gamma_pq.py | diff - crates/numkit/tests/word_gamma_pq.txt
cargo test --locked -p numkit --no-default-features --test word_gamma_pq
```
