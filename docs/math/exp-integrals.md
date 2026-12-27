# Real exponential integrals

With `alloc`, [`Context::ei(x)` and `Context::expint(n, x)`](../../crates/numkit/src/math/exp_integral.rs)
take decimal arguments and return a `Decimal`. The notation distinguishes
two integrals with different limits and signs.

| Method | Definition | Finite domain | At infinity |
| --- | --- | --- | --- |
| `ei(x)` | Principal value of ∫ exp(t)/t dt from −∞ to x | −128 ≤ x ≤ 128 | −0 at −∞ and +∞ at +∞ |
| `expint(n, x)` | Eₙ(x) = ∫ exp(−xt)/tⁿ dt from 1 to ∞ | 0 ≤ x ≤ 128, integer 0 ≤ n ≤ 64 | +0 at +∞ |

At either signed zero, Ei returns −∞ and E₀ and E₁ return +∞, all
with `DIVISION_BY_ZERO`. For n ≥ 2, Eₙ(0) uses context division for
1/(n−1). Negative nonzero arguments to Eₙ, including −∞, raise
`INVALID_OPERATION` and return quiet NaN. NaNs propagate and signaling
NaNs raise `INVALID_OPERATION`.

Nonzero finite evaluations require 1 to 256 significant digits. Values
beyond the argument, order or precision limits and unresolved rounding
give quiet NaN with `INSUFFICIENT_STORAGE`. The implementation has no
large-argument asymptotic expansion or formal proof of correct rounding.

## Bounds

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

Start w at the requested precision plus 32 and double as needed up
to 768. Each series attempt allows 2,048 terms. When the bounds exclude
zero, round from the interior at both endpoints. Require identical
representations and flags and a rounded result outside the open bounds
to establish inexactness. Only the agreed flags reach the caller.

## Independent checks

The [generator](../../tools/exp_integrals.py) uses python-flint 0.9.0
at 540 decimal digits. The [tests](../../crates/numkit/tests/exp_integrals.rs)
round both [Arb bounds](../../crates/numkit/tests/exp_integrals.txt)
in all ten modes at 40 digits and check 256-digit results at |x| = 128.
Cases cover both sides of Ei's positive zero, cancellation in E₆₄,
tiny corrections, recurrence identities, exponent limits, traps and
deliberately unresolved rounding.

```sh
python3 -B tools/exp_integrals.py
cargo test --locked -p numkit --features alloc --test exp_integrals
```
