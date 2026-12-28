# Real roots of decimals

With `alloc`, [`Context::nth_root` and `Context::recip_nth_root`](../../crates/numkit/src/math/roots.rs)
use the caller's rounding mode. The reciprocal is rounded directly, even when
the root itself would overflow or underflow the context. Existing square and
cube root methods keep their rounding rules.

## Domain and conditions

NaNs propagate first, quieting signaling NaNs and raising
`INVALID_OPERATION`. Degree zero and even roots of negative nonzero
values are invalid. Odd roots of negative inputs and their reciprocals
are negative. Valid infinite roots retain their sign. Signed zeros
retain their sign for every positive degree.

Reciprocals of signed zeros give signed infinities and `DIVISION_BY_ZERO`.
Reciprocals of valid infinities give signed zeros at the minimum exponent
and `CLAMPED`, as for division. Conditions accumulate on the context and
participate in its ordinary trap handling.

## Integer certificate

Write the magnitude as C × 10^a. Divide a by the degree n using Euclidean
division, so a = ne + r with 0 ≤ r < n. Set M = C × 10^r. The desired
root magnitude is the nth root of M times 10^e. This separates even an
extreme input exponent from the size of the integer calculation.

Compute the integer nth root b of M, rounded down. If b^n = M, return
the context-rounded coefficient b with preferred exponent e. A reciprocal
uses one division of 1 by this exact root, with preferred exponent −e.
A rational nth root of an integer in lowest terms must have denominator
one. Therefore this test detects every rational root. In an exact context,
an irrational root or a nonterminating reciprocal is invalid.

## Directed rounding for irrational results

Let p be the context precision and w the digit count of M divided by n,
rounded up. The nth root of M lies strictly between 10^(w−1) and 10^w,
since exact powers have already been handled.

- For the ordinary root, choose s = max(0, p + 1 − w). Take the integer
  nth root of M × 10^(ns) with output exponent e − s. If s = 0, reuse b.
- For the reciprocal, choose s = p + w. Take the integer nth root of
  floor(10^(ns) / M) with output exponent −e − s. This is the floor of
  10^s divided by the nth root of M. Indeed, comparing an integer power
  against a rational number gives the same answer after flooring that
  number when testing whether the power is at most the number.

Either integer has at least p + 1 digits. The omitted fraction is strictly
between zero and one because both answers are irrational. Pass the sign,
integer, exponent and a nonzero sticky bit to the ordinary context rounding
step. It applies the precision and minimum exponent cuts together. This
also distinguishes exact midpoints from nearby values for subnormal
results. No intermediate rounding conditions reach the caller.

## Limits and verification

The default degree budget for finite nonzero inputs is 1024. The degree bound limits the
cost of integer root iteration. Finite context precision, M, the scaled
radicand and the reciprocal numerator each default to 100,000
decimal digits. `Context::with_work_limit(n)` sets both budgets to n. The numerator and scaled radicand limits apply only
when needed. An exceeded limit yields a quiet NaN and
`INSUFFICIENT_STORAGE`. These bounds describe the root calculation.
Integer arithmetic needs additional scratch space and final division
and context clamping can require additional digits.

[The test vectors](../../crates/numkit/tests/decimal_roots.txt) cover all ten
rounding modes, signed midpoints and their neighbors, exponent limits and
100-digit results. [Their generator](../../tools/decimal_roots.py) uses
GNU MPFR 4.2 with directed rounding at 1024 bits. A negative degree in
the file denotes a reciprocal. Input rounding reverses for reciprocals
because they decrease on each branch. Decimal conversions round outwards.
Both ends must agree under libmpdec on the destination and its flags.
Exact ties are checked separately using rational powers.
[Additional tests](../../crates/numkit/tests/decimal_roots.rs) exercise
diagnostics, exact contexts, resource exhaustion and traps.

Regenerate on GNU/Linux with `libmpfr.so.6` installed.

```sh
python3 -B tools/decimal_roots.py > crates/numkit/tests/decimal_roots.txt
cargo test --locked --features alloc --test decimal_roots
```

## Interchange words

`x.nth_root_round(n, mode)` and `x.recip_nth_root_round(n, mode)` round
once on all ten BID and DPD words and return `Status`, without an
allocator. `DecimalInterchange` has both for generic code and
`InterchangeContext` has `nth_root` and `recip_nth_root`. Domain, signs,
conditions and preferred exponents are those above. The degree is any
nonzero `u32`, since the cost does not depend on it.

IEEE 754 defines rootn(±0, n) as +0 for even n. These functions keep
the sign of zero at every degree, like the `Context` methods and IEEE
squareRoot.

A finite result is correctly rounded in every mode. An error interval
that leaves the rounding open gives quiet NaN with
`INSUFFICIENT_STORAGE`. The
[kernel](../../crates/numkit/src/interchange/transcendental/root.rs)
works as follows.

1. Strip the trailing zeros and write |x| = m × 10^a. Now m lacks the
   factor two or the factor five, so a is the exponent of that prime in
   |x|. A rational root requires n to divide a and m to be a perfect nth
   power. Test the latter with integer arithmetic. No m below 2^233 other
   than one is a power of degree 233 or more.
2. A rational root fits the format. Its reciprocal is one integer
   division with a sticky remainder.
3. Any other root is irrational, neither representable nor a midpoint.
   Enclose exp(±|ln|x|| / n) with the [two workspaces](../power.md#bounds-for-the-two-working-precisions)
   of the power function. Dividing by n only shrinks the error of the
   logarithm, so the bounds for |y| ≤ 1 apply.

The second workspace is needed near one. The square root of 1 − u at the
last place u lies next to the midpoint 1 − u/2 by about u²/8, or
10^−141 in decimal256. The
[word vectors](../../crates/numkit/tests/word_functions.txt) include such
inputs and the neighbors of inverse images of midpoints, against
`mpfr_rootn_ui` and `mpfr_rootn_si`. The [commands](stable-logs.md#interchange-words)
are in another guide.

## Exact rational exponents

`Context::pow_ratio(x, numerator, denominator)` takes an `i32` numerator
and a `u32` denominator. NaN propagation precedes domain checks. A zero
denominator and zero to the zeroth power are invalid. For other bases a
zero numerator yields the context-rounded value one.

Reduce the fraction and write its absolute value as m/n. For example,
(−8)^(2/6) = −2, while (−8)^(4/6) = 4. Negative nonzero bases,
including negative infinity, require odd n. A negative input, including
negative zero, gives a negative answer when m is odd. Negative exponents
apply the reciprocal root rules, including signed infinities and
`DIVISION_BY_ZERO` at zero.

For finite nonzero inputs, form C^m exactly and divide am by n using
Euclidean division. Apply the integer certificate above to C^m × 10^r,
where r is the remainder. The preferred exponent for a positive power is
floor(am/n). For a negative power divide by the exact root if it exists
or use the irrational reciprocal rule. Only the final answer rounds.

Compute am in a signed 128-bit integer. Only after division by n may the
quotient be bounded to twice the global exponent limit. Beyond this
limit, even a shift by the full working digit count or by the context's
maximum precision leaves the magnitude beyond overflow or below half
the smallest subnormal. The remainder r is always computed exactly.

The 1024 degree limit applies to the reduced denominator. Before forming
C^m require m times the digit count of C, plus r, to fit the digit budget.
This conservative bound can return `INSUFFICIENT_STORAGE` even if the
actual power would be shorter. For a power of ten with a large numerator,
move all coefficient zeros into the exponent instead. On an exact positive
power, restore preferred trailing zeros up to one digit beyond the
destination precision so a cut still signals `ROUNDED`. An exact context
rejects a required coefficient of more than the configured digit budget on this path.

[The rational power tests](../../crates/numkit/tests/pow_ratio.rs)
raise adjacent directed results and their midpoint to n using exact
rational arithmetic. Comparing each against x^m independently establishes
the correct half-gap or tie for all ten modes. Additional cases cover
unreduced signs, extreme exponent products and the full signed numerator
range.

### Rational powers on interchange words

All ten BID and DPD formats provide the const methods `pow_ratio(m, n)`
(ties to even) and `pow_ratio_round(m, n, mode)` (value and status).
`InterchangeContext::pow_ratio` records the flags. The domain, reduced
sign and preferred exponent follow the Decimal rules above. For example,
(−8.0000)^(4/6) yields 4.000 because floor(−4 × 2/3) = −3.

The [word implementation](../../crates/numkit/src/interchange/transcendental/root.rs)
accepts the full signed 32-bit numerator and unsigned 32-bit denominator
range, excluding zero denominators. It uses bounded storage throughout.
Write m and n for the magnitudes after reduction. For nonzero finite x,
if |x|^(m/n) is rational, every prime exponent of |x| times m must be
divisible by n. Coprimality then makes |x| a rational nth power, whose
root terminates since its denominator can only contain factors 2 and 5.

Test for that root exactly. Strip its trailing zeros before applying
the [integer power](../../crates/numkit/src/elementary.rs), restoring
the preferred exponent floor(am/n) for positive powers with one extra
digit to record a cut. For negative powers the kernel can invert the
root before powering when the reciprocal terminates. This catches every
representable result and midpoint. They need at most 71 significant
digits, while the integer kernel retains up to 153. Its exponent cutoff
of 2^40 is far outside all destination ranges. In particular, even a
short coefficient with such an exponent cannot be a rounding boundary.

For all other inputs enclose exp(±m ln|x| / n) using the
[power workspaces](../power.md#bounds-for-the-two-working-precisions).
Scale each logarithm endpoint by m exactly and divide outwards. The
first workspace uses 128 decimal places. In the second, |ln|x|| < 2^22
and m ≤ 2^31, so the product scaled by 2^960 fits in 1013 bits. The
error after division is below 2^34 m + 1 units, so B = m suffices in
the exponential bound. If endpoint projections disagree, return a quiet
NaN with `INSUFFICIENT_STORAGE`.

The [word tests](../../crates/numkit/tests/word_ratio.rs) check exact
midpoints, preferred exponents, the Decimal integer certificate and
[fixtures](../../crates/numkit/tests/word_ratio.txt) from directed
2048-bit MPFR roots and powers. Regenerate on Linux with GNU MPFR 4.2
using the [generator](../../tools/word_ratio.py).

```sh
python3 -B tools/word_ratio.py > crates/numkit/tests/word_ratio.txt
cargo test --locked -p numkit --features alloc --test word_ratio --test word_functions
```
