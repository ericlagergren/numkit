# Real exponential integrals

With `alloc`, [`Context::ei(x)` and `Context::expint(n, x)`](../../crates/numkit/src/math/exp_integral.rs)
take decimal arguments and return a `Decimal`. The notation distinguishes
two integrals with different limits and signs.

| Method | Definition | Finite domain | At infinity |
| --- | --- | --- | --- |
| `ei(x)` | Principal value of ∫ exp(t)/t dt from −∞ to x | x ≥ −128 | −0 at −∞ and +∞ at +∞ |
| `expint(n, x)` | Eₙ(x) = ∫ exp(−xt)/tⁿ dt from 1 to ∞ | 0 ≤ x ≤ 128, integer 0 ≤ n ≤ 64 | +0 at +∞ |

At either signed zero, Ei returns −∞ and E₀ and E₁ return +∞, all
with `DIVISION_BY_ZERO`. For n ≥ 2, Eₙ(0) uses context division for
1/(n−1). Negative nonzero arguments to Eₙ, including −∞, raise
`INVALID_OPERATION` and return quiet NaN. NaNs propagate and signaling
NaNs raise `INVALID_OPERATION`.

Nonzero finite evaluations require 1 to 256 significant digits. Values
beyond the argument, order or precision limits and unresolved rounding
give quiet NaN with `INSUFFICIENT_STORAGE`. A positive Ei argument has
no fixed upper limit. The result can overflow the destination context.

## Taylor bounds

For u > 0, use the real expansion

```text
Ei(±u) = γ + ln(u) + sum_(k≥1) (±u)^k / (k k!).
```

Use the existing integer bounds on [Euler's constant](constants.md)
and the [natural logarithm](certified-log.md). With w working places,
take scale T = 10ʷ. Enclose u between adjacent multiples of 1/T or
use its exact value on the grid. Starting with one, advance a bound
on uᵏ/k! by multiplying by u and dividing by k with outward rounding.
Divide by k once more to enclose the magnitude of each integrated term.

At the first omitted index k require the upper bound on uᵏ/k! to be at
most two grid units and 2u ≤ k+1. Successive integrated terms then
decrease by a factor strictly below 1/2. For positive arguments the
tail is strictly between zero and twice the first omitted term. For
negative arguments it lies strictly between zero and the first omitted
signed term, since the signs alternate.

For |x| ≤ 128 allow 2,048 terms. For larger positive Ei arguments
below B = 6(w+6), the Taylor budget grows with w. Write v ≤ B for
the upper grid argument. The upward recurrence starts at T and
satisfies qₙ ≤ v qₙ₋₁/n + 1. Unrolling gives qₙ ≤ (T+1) exp(v),
because the product of any j consecutive denominators is at least
j!. After 2B terms each multiplier is at most 1/2. Another
k = 4w+2B+4 steps give q_(2B+k) < 2 + (T+1) exp(B)/2ᵏ < 3, using
10 < 16 and e < 4. Thus the integer upper bound reaches the stopping
criterion within 4B+4w+4 steps.

## Positive Ei for x ≥ B

Let F = x exp(−x) Ei(x). Splitting at x/2 and changing variables gives

```text
F = x exp(−x) Ei(x/2) + ∫₀^(x/2) exp(−t)/(1−t/x) dt.
```

The first term is positive and at most x exp(−x/2). Indeed,
0 < Ei(1) < e by the Taylor expansion, and Ei′(y) ≤ exp(y) for
y ≥ 1. Expand the geometric series in the integral through degree
N−1 with N = 2(w+1). Integrating this polynomial against exp(−t)
on the entire positive half-line gives S = Σₖ₌₀^(N−1) k!/xᵏ.

* On [0,x/2] the omitted tail contributes at most 2 N!/xᴺ since
  1/(1−t/x) ≤ 2. By the arithmetic-geometric mean inequality,
  N!/xᴺ ≤ ((N+1)/(2x))ᴺ < (1/5)ᴺ < 10⁻ʷ/25.
* On [x/2,∞), put r = t−x/2. For k < N < x/3, each excess polynomial
  term satisfies (t/x)ᵏ ≤ 2⁻ᵏ exp(2kr/x) ≤ 2⁻ᵏ exp(2r/3). Integrating
  against exp(−t) and summing over k bounds this excess by 6 exp(−x/2).

Since e³ > 10 and x exp(−x/2) decreases here, both x exp(−x/2)
and 6 exp(−x/2) are below B·10⁻⁽ʷ⁺⁶⁾ ≤ 0.005·10⁻ʷ for w ≤ 768.
Consequently |F−S| < 10⁻ʷ. Evaluate S by directed Horner steps,
widen by one unit of 10⁻ʷ, then multiply by the directed
[exponential bounds](certified-exp.md) and divide by x. Keep the
exponential's decimal exponent separate through this division since
exp(x) can overflow when Ei(x) still fits.

For x > 128, the integral over [x−1,x] alone gives Ei(x) >
exp(x−1)/x > exp(3x/4) > 10^(x/4), using 1+ln(x) < x/4. At
x ≥ 4(Emax+1) this proves overflow before any argument expansion.
Otherwise x < 4·10¹⁸ and the saved exponent fits a signed 64-bit integer.

## Generalized integrals

For x > 0 use E₀(x) = exp(−x)/x, E₁(x) = −Ei(−x), and

```text
j E_(j+1)(x) = exp(−x) − x E_j(x).
```

The [exponential](certified-exp.md) uses floor and ceiling at w
significant digits with a 1,200-place kernel limit. At a nonzero
decimal argument its exact value lies strictly inside these bounds.
Use interval arithmetic through the recurrence. Tight cancellation
at large x or high order can cause the first attempt to lose many
digits.

## Rounding

Start w at the requested precision plus 32 and double as needed up
to 768. Reconsider the Ei cutoff at each attempt. When the bounds exclude
zero, round from the interior at both endpoints. Require identical
representations and flags and a rounded result outside the open bounds
to establish inexactness. Only the agreed flags reach the caller.

## Independent checks

The [generator](../../tools/exp_integrals.py) uses python-flint 0.9.0
at 540 decimal digits. The [tests](../../crates/numkit/tests/exp_integrals.rs)
round both [Arb bounds](../../crates/numkit/tests/exp_integrals.txt)
in all ten modes at 40 digits and check 256-digit results at |x| ≥ 128.
Cases cover both sides of Ei's positive zero, cancellation in E₆₄,
tiny corrections, recurrence identities, exponent limits, traps and
deliberately unresolved rounding. The positive inputs include 256,
the cutoffs 468 and 1764, and consecutive integers straddling the
overflow boundary at the maximum exponent. Two arguments near 500
land on opposite sides of a 40-digit midpoint and force refinement
from the asymptotic bound to the Taylor series in nearest modes.

```sh
python3 -B tools/exp_integrals.py
cargo test --locked -p numkit --features alloc --test exp_integrals
```
