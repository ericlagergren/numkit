# Correct rounding of natural and base-ten logarithms

With `alloc`, [`Context::ln_certified` and `Context::log10_certified`](../../crates/numkit/src/math/certified_log.rs)
use the caller's rounding mode. The existing `ln` and `log10` keep their
guarded half-even contract. The `_certified_with_limit` variants let the
caller reduce the default limit of 100,000 fractional working places.

## Domain and exactness

- Propagate NaNs, quieting signaling NaNs and raising `INVALID_OPERATION`.
  Either zero gives negative infinity without a flag. Negative nonzero
  inputs, including negative infinity, raise `INVALID_OPERATION` and give
  a quiet NaN. Positive infinity gives positive infinity.
- Both logarithms of one are positive zero. For a power of ten the base-ten
  logarithm is the integer exponent. Round these exact answers in the
  destination context, including its exponent clamp. All cases above
  bypass the working precision limit.
- Every other answer is irrational. A nonzero algebraic natural logarithm
  would have a transcendental exponential by the Hermite–Lindemann theorem,
  whereas the input is rational. If the decimal logarithm is a reduced
  fraction a/b, then x^b = 10^a. Counting factors of two on each side gives
  b times an integer equal to a, forcing b = 1 and x a power of ten.

## Reduction and series bounds

Write x = m × 10^k with 1 ≤ m < 10 and k the adjusted decimal exponent.
For w working places take T = 10^w and S = 2^bits, where bits is the bit
length of T. Then T < S ≤ 2T. The logarithm's slope on [1, 10] is at most
one. Replacing m by floor(Tm)/T can lower its logarithm by less than 1/T.
Add two units of 1/S to the upper bound if any nonzero digit was discarded.

Divide this truncated mantissa by 2^j for j in 0 through 3 to put the
quotient y in [1, 2). Its logarithm is 2 atanh(z), where z = (y−1)/(y+1).
The same series gives ln(2) at z = 1/3 and ln(5/4) at z = 1/9.
In every case 0 ≤ z ≤ 1/3. Compute lower bounds in integer units of 1/S.

1. Set P₀ = floor(Sz) by integer division and Q = floor(P₀²/S).
   Then 0 ≤ Sz² − Q < 2/3 + 1 < 2.
2. Form Pᵢ₊₁ = floor(Pᵢ Q/S). Each Pᵢ underestimates S z^(2i+1)
   by less than two units. This holds initially, and the next error
   is less than 2/9 + 2/3 + 1 < 2 by the bounds on z and Q.
3. Add floor(Pᵢ/(2i+1)) until the first zero power Pₙ. Each of the n
   terms loses less than three units. The scaled omitted tail is bounded
   by 2/(1−1/9) < 3 since the first omitted scaled power is below two.
   Double the sum to get the lower bound on the logarithm and add
   6(n+1) for its upper bound.

Restore j ln(2) to get the mantissa logarithm. Use
ln(10) = 3 ln(2) + ln(5/4). For ln(x), add k ln(10), exchanging
the constant's endpoints if k is negative. Convert to units of 1/T
by multiplying by T and dividing by S outwards, including for negative
values. For log10(x), add k to ln(m)/ln(10). The numerator is nonnegative
and the lower bound on ln(10) is positive even at w = 1. Divide the
lower numerator by the upper denominator downwards and the upper
numerator by the lower denominator upwards on the decimal grid.

## Rounding, status and budget

Round both endpoints in copies of the destination context with cleared
flags. Require identical representations, including sign and exponent,
and identical flags including `INEXACT`. All ten rounding modes are
monotone, including `ZeroFiveUp`, which selects one neighbor throughout
each open gap. The matching signs exclude a crossing of zero. On each
side of zero, pre-rounding tininess and overflow each have a single
threshold for the chosen mode. The exact answer is irrational, so it
must raise `INEXACT` and `ROUNDED`, and tininess implies underflow.
An inexact zero is clamped at the minimum exponent. A nonzero finite
inexact answer already fits the upper exponent limit after rounding.
Only the agreed flags reach the caller, where normal trap handling applies.

Start at the smaller of the limit and the destination precision plus
16. On disagreement double w up to the limit and recompute from the
original input. An exact context, a budget below destination precision,
or unresolved bounds at the limit give a quiet NaN and raise only
`INSUFFICIENT_STORAGE`. Cancellation near one can consume many working
places. Each series uses O(w) integer products because Pᵢ contracts by at
least a factor of nine. Working integers have O(w) digits, with extra
space for exact products and the adjusted exponent. Actual memory consumption
and runtime depend on the integers and arithmetic scratch space.

## Independent checks

[The generator](../../tools/certified_log.py) encloses inputs at 22,000
binary bits, evaluates both endpoints with directed MPFR operations at
1,024 bits and converts outwards to 160 decimal digits. It checks exact
powers of ten separately. Python's libmpdec must agree on both rounded
representation and status at the two bounds. Cases cover all ten modes,
near-one cancellation, inputs on both sides of rounding boundaries,
tininess, overflow and large decimal exponents. [The tests](../../crates/numkit/tests/certified_log.rs)
also cover exact inputs, signed zeros, domains, traps and exhausted budgets.

Regenerate the vectors from the repository root on GNU/Linux with
`libmpfr.so.6` installed.

```sh
python3 -B tools/certified_log.py > crates/numkit/tests/certified_log.txt
cargo test --locked --features alloc --test certified_log
```

## Natural logarithms of intervals and balls

`Interval<Decimal>::ln_with` requires a strictly positive interval.
A zero or negative lower endpoint gives `ConversionError::Invalid`
before any scalar logarithm is evaluated. On the positive half-line
ln increases, so the method rounds ln(lo) down and ln(hi) up. Overflow
or an unresolved endpoint gives `ConversionError::Range`. Each bound
uses fresh conditions and adds them to the caller's status, preserving
its rounding mode and traps.

`Ball<Decimal>::ln_with` rounds the input endpoints outward first. If
the lower bound rounds down to zero, the method rejects the enclosure
even when the exact lower endpoint is positive. With a strictly positive
lower bound, it encloses the logarithm interval in a new ball. The
radius covers both distances from the rounded midpoint.
