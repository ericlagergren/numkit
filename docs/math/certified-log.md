# Correct rounding of decimal logarithms

With `apd`, [`Context::ln_certified` and `Context::log10_certified`](../../crates/numkit/src/math/certified_log.rs)
use the caller's rounding mode. The existing `ln` and `log10` keep their
half-even rounding rule and use the same directed bounds.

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

For a fixed base of two, [`Context::log2_certified`](certified-log2.md)
classifies powers of two directly before enclosing a logarithm ratio.

## Reduction and series bounds

Write x = m × 10^k with 1 ≤ m < 10 and k the adjusted decimal exponent.
For w working places take T = 10^w and S = 2^bits, where bits is the bit
length of T. Then T < S ≤ 2T. The logarithm's slope on [1, 10] is at most
one. Replacing m by floor(Tm)/T can lower its logarithm by less than 1/T.
Add two units of 1/S to the upper bound if any nonzero digit was discarded.

Divide this truncated mantissa by 2^j for j in 0 through 3 to put the
quotient y in [1, 2). Its logarithm is 2 atanh(z), where z = (y−1)/(y+1).
The same series gives ln(2) at z = 1/3 and ln(5/4) at z = 1/9.
In every case 0 ≤ z ≤ 1/3. Short rational arguments can use
[binary splitting](odd-rational-series.md), and dense mantissas can use
[multiplicative prefix reduction](log-bit-burst.md). Both enclose the same
logarithm in integer units of 1/S. The sequential recurrence computes the
lower bound as follows.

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

Restore j ln(2) to get the mantissa logarithm. At working widths up to
34,048 bits for ln(2) and 34,046 bits for ln(10), take the leading
bits of the packed floors for ln(2) and ln(10)/4. The floor and the next
integer enclose the constant on the working grid. A test certifies both
full-width floors using wider integer bounds from the atanh series.
Beyond its packed width, compute ln(2) directly from its series. For
ln(10) beyond its packed width, use ln(10) = 3 ln(2) + ln(5/4) and
evaluate the ln(5/4) series. For ln(x), add k ln(10), exchanging
the constant's endpoints if k is negative. Convert to units of 1/T
by multiplying by T and dividing by S outwards, including for negative
values. For log10(x), add k to ln(m)/ln(10). The numerator is nonnegative
and the lower bound on ln(10) is positive even at w = 1. Divide the
lower numerator by the upper denominator downwards and the upper
numerator by the lower denominator upwards on the decimal grid.

## Rounding, status and refinement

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

Start at the destination precision plus 16. On disagreement double w and
recompute from the original input. The irrational result has a positive
distance from each rounding boundary. The implementation can refine within
`Context::MAX_PRECISION` and available storage. An exact context or an
unresolved decision at those limits gives a quiet NaN and raises only
`INSUFFICIENT_STORAGE`. Cancellation near one can consume many working
places. The sequential recurrence uses O(w) integer products because Pᵢ
contracts by at least a factor of nine. Working integers have O(w) digits, with extra
space for exact products and the adjusted exponent. Actual memory consumption
and runtime depend on the integers and arithmetic scratch space.

## Logarithm of one plus x

[`Context::ln_1p_certified`](../../crates/numkit/src/math/certified_log/plus_one.rs)
rounds ln(1 + x) in the caller's mode. Signed zeros keep their sign
and quantum within the destination exponent limits. The pole at −1
gives negative infinity and `DIVISION_BY_ZERO`. Inputs below −1 give a
quiet NaN and `INVALID_OPERATION`. Positive infinity gives infinity.
NaNs propagate as for `ln_certified`.

For every other input the exact argument 1 + x is positive, algebraic
and different from one. Its logarithm is transcendental. The same
decision rule and failure flags apply.

Let a be the adjusted exponent of x. At precision p, start with
p + 16 + max(0, −a) places. At w working places
the following rules enclose the result.

1. If a ≥ w, then x ≥ 10^w. Use ln(1 + x) = ln(x) + ln(1 + 1/x).
   The second term lies strictly between zero and 1/x ≤ 10⁻ʷ. Keep
   the lower bound for ln(x) and add one decimal fixed-point unit to
   the upper bound. This avoids overflow of 1 + x even at the largest
   supported exponent.
2. Otherwise round x down to w significant digits and add one rounding
   downward. Round x up and add one rounding upward for the other
   endpoint. Bringing x to working precision before addition bounds
   the cost of alignment near −1. If the lower argument is positive,
   apply the logarithm bounds to the two arguments in increasing order.
   Internal flags stay in the work contexts.
3. If the lower argument touches zero, retry with more places. For
   example, at x = −1 + 10⁻⁹⁰ the lower argument stays at zero while
   w < 90. The pole check uses the original input.

For tiny x, first check the [grid spacing criterion](certified-expm1.md#small-positive-corrections)
2(a + 1) ≤ min(q, a − p − 1), where q is the input exponent.
Here |x| < 1/2. Integrating t/(1 + t) from zero to x proves
0 < x − ln(1 + x) < x², using |t/(1 + t)| < 2|t| away from zero.
The [shared helper](../../crates/numkit/src/math/correction.rs) selects
an interior point of the same grid cell, moving an exact grid point
in the negative direction. If this test fails, −a is at most about p or
the number of input digits.

## Arbitrary base

[`Context::log_base_certified(x, b)`](../../crates/numkit/src/math/certified_log/base.rs)
also implements `Context::log_base`. Both follow the context rounding mode
even for base ten. GDA `Context::log10` uses nearest-even.
The base must be finite, positive and
different from one. As for `Context::log_base`, when x is either signed
zero the result is infinity without a flag. Its sign is negative when
b > 1 and positive when b < 1. For x = +∞ the signs are reversed.
At x = 1 the zero result is negative exactly when b < 1.
NaNs propagate before the domain checks. Invalid bases and negative
nonzero arguments signal `INVALID_OPERATION`.

Classify rational results before refining. The [same decomposition as
for the word formats](../log-base.md#exact-classification) writes each
input as an integer coprime to ten times signed powers of two and five.
If x and b are powers of ten, divide the adjusted exponents directly.
The stored decimal exponents contribute only to the two prime counts. The
test for a common integer power divides out all factors of the smaller
residual at once, which is one step of Euclid's algorithm on the two
exponents. Cross products of the counts fit in signed 128-bit integers
under the representational limits.

An exact rational logarithm needs one final context division. For
example, log₈(2) rounds as 1/3 without any logarithm. Exact contexts
follow their division rules for repeating quotients.
For an irrational result, bound |ln x| and |ln b| in the same integer
units of 10⁻ʷ. If either lower bound is zero, increase w. Otherwise divide
the lower numerator by the upper denominator and vice versa. Apply the
sign before both divisions and require the same inexact representation
and status at the two endpoints. The scale cancels. The integer bounds
allow one rounding per quotient, including when the final result is tiny.

The same starting precision and doubling rule as for ln apply.
The [tests](../../crates/numkit/tests/certified_base.rs)
use [directed MPFR references](../../tools/log_base.py) in all ten modes
and exercise exact quotients, midpoint ties, reciprocal bases, clamping,
extreme exponents, traps and cancellation near one. A separate test
classifies 2,450 pairs of tenths by direct integer power identities.

## Independent checks

[The generator](../../tools/certified_log.py) encloses inputs at 22,000
binary bits, evaluates both endpoints with directed MPFR operations at
1,024 bits and converts outwards to 160 decimal digits. It checks exact
powers of ten separately. Python's libmpdec must agree on both rounded
representation and status at the two bounds. Cases cover all ten modes,
near-one cancellation, inputs on both sides of rounding boundaries,
tininess, overflow and large decimal exponents. For ln(1 + x) the
generator calls MPFR's `log1p` directly, including near −1 and near zero.
[The tests](../../crates/numkit/tests/certified_log.rs)
also cover exact inputs, signed zeros, domains, traps and exact contexts.

Regenerate the vectors from the repository root on GNU/Linux with
`libmpfr.so.6` installed.

```sh
python3 -B tools/certified_log.py > crates/numkit/tests/certified_log.txt
cargo test --locked --features apd --test certified_log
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

## Interval logarithms with a fixed base

Use [`try_log_base`](../../crates/numkit/src/interval/logarithm.rs) on BID
or DPD endpoints. On `Decimal`, use `log_base_with`, `log2_with` or
`log10_with`. The base is a single positive finite number other than one.
The base-ten method uses `Context::log10_certified`, including when
`log_base_with` receives ten. Other decimal bases use
`Context::log_base_certified`. Word endpoints use the existing directed scalar
kernels.

On finite intervals every point must be positive. A nonpositive lower
bound gives `ConversionError::Invalid`. Extended intervals clip to
positive arguments and give `Trv` if any points were removed. Empty
sets and NaI pass through before checking the base.

For a base greater than one evaluate the lower input downward and the
upper input upward. For a base between zero and one evaluate the upper
input downward and the lower input upward. For example, in base 0.5
the image of [0, 4] is [−2, +∞) with `Trv`. The upper limit comes from
approaching zero from above. No scalar evaluation is needed at either
open limit.

The [interval tests](../../crates/numkit/tests/interval_logarithm.rs)
check rays, clipped arguments, reversed endpoints, signed zero, flags
and directed MPFR bounds on all ten word formats and `Decimal`.

## Fixed-base logarithms on balls

Use [`Ball::try_log_base`](../../crates/numkit/src/interval/logarithm.rs)
for BID and DPD or `log_base_with`, `log2_with` and `log10_with` for
`Decimal`. Check the scalar base before rounding the ball's endpoints.
The outward input interval must be strictly positive. Even a positive
singleton can fail this check if its lower endpoint rounds to zero.

After taking the interval image, round the midpoint to nearest even
and round the larger distance to the endpoints up. A singleton whose
logarithm falls between two adjacent numbers needs the full gap as
its radius. The [tests](../../crates/numkit/tests/interval_logarithm.rs)
check that both directed MPFR bounds are enclosed.
