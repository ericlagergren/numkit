# Ordinary annuities

The [three Context methods](../../crates/numkit/src/math/compound/annuity.rs)
take a rate per period, a `u32` count and an amount. Payments are equal
and due at the **end** of each period. The first payment is one period
after the valuation date. The final balance after repayment is zero.

| Method | Amount supplied | Result |
| --- | --- | --- |
| `payment(rate, n, principal)` | Principal at time zero | Level payment |
| `present_value(rate, n, payment)` | Level payment | Value at time zero |
| `future_value(rate, n, payment)` | Level payment | Value immediately after payment n |

Amounts keep their sign. A positive principal gives a positive payment.
The rate must be finite and greater than −1. The amount must be finite.
Zero periods give positive zero for either value and are invalid for
`payment`. With a positive period count, a zero amount preserves its
sign. NaNs propagate first. Other invalid inputs give a quiet NaN with
`INVALID_OPERATION`.

For example, at 0.005 monthly over six months, a principal of 1000
requires a level payment of 169.5954556… or 169.60 rounded to five
significant digits. The [loan example](../../crates/numkit/examples/loan.rs)
uses a different schedule with payments of up to 175 and interest
posted to cents each month. The annuity functions round only the
final value. They apply no calendar conventions or installment rounding.

## Exact quotients

Write r for the rate and B = 1 + r. The multiplier F for a future value
is the sum of B^j for 0 ≤ j < n. The multiplier P for a present value is
the sum of B^(−j) for 1 ≤ j ≤ n. Divide the principal by P to find the
payment. For either sign of zero rate both multipliers equal n.

For nonzero r compute V = B^n using the [exact compound path](compound.md)
when it fits. Then F = (V−1)/r and P = (V−1)/(rV). Form products before
the one final division. None of the intermediate powers or differences
have to fit the destination exponent range. For one period the future
value is the payment and a principal L requires payment Lr+L, computed
as one fused multiply-add.

## Long schedules

Use outward geometric sums when the exact power exceeds the work budget.
Start with the pair (1,B) for future value or (1/B,1/B) for present
value. The coordinates of a block are its sum S and growth G. Concatenating
blocks of lengths m and k gives

```text
S_(m+k) = S_m G_k + S_k
G_(m+k) = G_m G_k.
```

These operations are monotone in every nonnegative argument. Start with
outward bounds, reversing endpoints for the reciprocal. Doubling and
combining blocks according to the bits of n takes at most 32 steps in
each direction. This avoids cancellation between nearby powers.

Apply the final multiplication or division to both bounds in copies
of the destination context. Equal bounds determine the multiplier
exactly. Otherwise require identical representations and flags including
inexactness. To exclude an exact answer, divide the result by the amount
(or the principal by the payment) outwards and require the implied
multiplier to lie outside the original bounds. A zero or infinite answer
cannot be exact for nonzero finite amounts. A sufficiently large lower
bound alone can prove overflow of a sum or underflow of a payment.

## Small departures from a rational limit

Two extreme cases can stay very close to a rounding boundary through
many refinements. In these cases determine a strict direction and a
bound on the relative change from a rational limit z. Let p be the
destination precision and let w be p plus the digit counts of both
inputs plus 16.

- If the adjusted exponent of |r| is below −w−12, then n|r| is below
  10^(−w−2). For |j| ≤ n the mean value theorem bounds |B^j−1| by
  2n|r|. Indeed the derivative magnitude is at most
  n/(1−|r|)^(n+1) and (1−|r|)^(n+1) ≥ 1−(n+1)|r| > 1/2.
  Both multipliers therefore differ from n by a relative change of
  at most 2n|r|. Taking the reciprocal for payment gives a relative
  change below 4n|r|. For positive rates F and the payment magnitude
  increase, while P decreases. Negative rates reverse these directions.
  The one-period future value was already handled.
- For positive rates in P, or negative rates in F, let T be B^(−n)
  or B^n respectively. When an outward upper bound proves
  T < 10^(−w−2), the multiplier (1−T)/|r| is just below 1/|r|.
  The payment magnitude is just above the principal magnitude times
  |r|, with relative difference T/(1−T).

In either case write the limit magnitude z = (A/D) × 10^e. The
positive integers A and D each have at most the combined input digit
counts plus 10 digits, since n fits ten digits. Any neighboring grid
point, midpoint or exponent threshold t = C × 10^f needs at most
p+1 digits in C. If z ≠ t and e < f then |z−t|/z ≥ 1/A by integer
subtraction. If e ≥ f and |z−t|/z < 1/2, the same argument gives
|z−t|/z ≥ 1/(A × 10^(e−f)) > 1/(2DC). Both lower bounds exceed
10^(−w). Consequently moving z in the known direction by a relative
10^(−w) cannot cross another boundary. Round this exact rational proxy
with the original sign. It has the same inexactness, tininess and
destination as the true answer, even when z itself is a midpoint.

## Resources and tests

The combined operand digit count, finite precision and adaptive working
width are each capped at 100,000. Adaptive sums start at p+18 digits
and double up to that cap. Exact products, rational proxies, final
division and arithmetic scratch require additional digits. Exhaustion
returns a quiet NaN with `INSUFFICIENT_STORAGE`. Exact contexts also
report exhaustion outside the exact paths and reject repeating exact
quotients with `INVALID_OPERATION`.

[Tests](../../crates/numkit/tests/annuity.rs) sum individual payments
as exact rationals. [Reference vectors](../../crates/numkit/tests/annuity.txt)
use directed MPFR 4.2 powers and exact fraction transformations for all
ten rounding modes. [The generator](../../tools/decimal_annuity.py)
requires agreement on each destination before emitting it.

```sh
python3 -B tools/decimal_annuity.py > crates/numkit/tests/annuity.txt
cargo test --locked --features alloc --test annuity
```
