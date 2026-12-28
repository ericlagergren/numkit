# Ordinary annuities and annuities due

The 100,000-place work budget below is the default. Use
`Context::with_work_limit` to set a different budget.

The [Context methods](../../crates/numkit/src/math/compound/annuity.rs)
take a rate per period, a `u32` count n and an amount. An ordinary
annuity pays in arrears at times 1 through n. An annuity due pays in
advance at times 0 through n−1. Both use equal payments and value them
at the same dates. For an annuity due the last payment earns interest
for one full period before maturity.

| End of each period | Start of each period | Result |
| --- | --- | --- |
| `payment(rate, n, principal)` | `payment_due(rate, n, principal)` | Level payment for the principal at time zero |
| `present_value(rate, n, payment)` | `present_value_due(rate, n, payment)` | Value at time zero, including any immediate payment |
| `future_value(rate, n, payment)` | `future_value_due(rate, n, payment)` | Value at time n |

Amounts keep their sign. A positive principal gives a positive payment.
The rate must be finite and greater than −1. The amount must be finite.
Zero periods give positive zero for either value and are invalid for
both payment methods. With a positive period count, a zero amount preserves its
sign. NaNs propagate first. Other invalid inputs give a quiet NaN with
`INVALID_OPERATION`.

For example, at 0.005 monthly over six months, a principal of 1000
requires end-of-month payments of 169.60 or start-of-month payments
of 168.75 at five significant digits. Dividing the already rounded
169.60 by 1.005 gives 168.76, a cent too high.

The [loan example](../../crates/numkit/examples/loan.rs)
uses a different schedule with payments of up to 175 and interest
posted to cents each month. The annuity functions round only the
final value. They apply no calendar conventions or installment rounding.

## Exact quotients

Write r for the rate and B = 1 + r. For payments in arrears, the future
value multiplier F is the sum of B^j for 0 ≤ j < n. The present value
multiplier P is the sum of B^(−j) for 1 ≤ j ≤ n. Divide the principal by P
to find the payment. Moving payments one period earlier multiplies both
F and P by B.
For either sign of zero rate all four multipliers equal n.

For nonzero r compute V = B^n using the [exact compound path](compound.md)
when it fits. Then F = (V−1)/r and P = (V−1)/(rV). For an annuity due,
replace V−1 in both formulas with B(V−1). Form products before the one
final division. None of the intermediate powers or differences have to
fit the destination exponent range. For one period the ordinary future
value is the payment and a principal L requires payment Lr+L. With an
immediate payment, principal and payment coincide and the future value
is Lr+L. Use one fused multiply-add in either case.

## Long schedules

Use outward geometric sums when the exact power exceeds the work budget.
The coordinates of a block are its sum S and growth G. Start with the
following one-period blocks.

| Timing | Future value | Present value or payment |
| --- | --- | --- |
| Ordinary | (1, B) | (1/B, 1/B) |
| Due | (B, B) | (1, 1/B) |

Concatenating blocks of lengths m and k gives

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

Several extreme cases can stay very close to a rounding boundary through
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
  The one-period cases that are independent of the rate were already handled.
- For an annuity due with n ≥ 2 and positive r, the present multiplier
  lies strictly between 1 and 1 + 1/r by the infinite geometric sum.
  When the adjusted exponent of r exceeds w, the present value magnitude
  is just above the amount and the payment magnitude just below it.
  Both relative changes are below 10^(−w). This avoids forming B across
  an unbounded exponent gap.
- For positive rates in P, or negative rates in F, let T be B^(−n)
  or B^n respectively. When an outward upper bound proves
  T < 10^(−w−2), the ordinary multiplier (1−T)/|r| is just below 1/|r|.
  The payment magnitude is just above the principal magnitude times
  |r|, with relative difference T/(1−T). For an annuity due use the
  limit B/|r| for the multiplier and |r|/B times the principal magnitude
  for the payment. Include the number of digits of B in w before testing
  the tail against 10^(−w−2). The preceding cases bound the exponent
  gap in the exact addition that forms B.

In each case write the limit magnitude z = (A/D) × 10^e. The
positive integers A and D each have at most the combined input digit
counts (including B where used) plus 10 digits, since n fits ten digits.
Any neighboring grid point, midpoint or exponent threshold t = C × 10^f
needs at most p+1 digits in C. If z ≠ t and e < f then |z−t|/z ≥ 1/A by integer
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
