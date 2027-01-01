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

The general integer certificate handles degrees through 1,024 when
the estimated radicand size fits 100,000 digits. The estimate counts
the digits of M plus n(p + 1) for rounded contexts. Larger requests
switch to the following method. Square and cube roots also have
specialized integer kernels.

Write |x| = 2^u 5^v a with gcd(a, 10) = 1. The
[classification](../../crates/numkit/src/math/certified_exp/pow/exact.rs) finds
a rational root exactly when n divides u and v and a is a perfect nth power.
Its result is exact and is rounded once. A root with more than p + 1 digits, or
one that repeats or is irrational, is neither representable nor a midpoint.
Enclose exp(±ln|x|/n) with directed logarithms, outward integer division
and exponential bounds. Double the working precision until both endpoints
agree on destination representation and flags. The value lies at a positive distance from
every rounding boundary, so sufficiently narrow enclosures decide it.

The degree can be any nonzero `u32`. The context bounds precision,
and intermediate sizes must fit the target and available memory.
Exhausting working storage or precision gives a quiet NaN with
`INSUFFICIENT_STORAGE`.

[The test vectors](../../crates/numkit/tests/decimal_roots.txt) cover all ten
rounding modes, signed midpoints and their neighbors, exponent limits and
100-digit results. [Their generator](../../tools/decimal_roots.py) uses
GNU MPFR 4.2 with directed rounding at 1024 bits. A negative degree in
the file denotes a reciprocal. Input rounding reverses for reciprocals
because they decrease on each branch. Decimal conversions round outwards.
Both ends must agree under libmpdec on the destination and its flags.
Exact ties are checked separately using rational powers.
[Additional tests](../../crates/numkit/tests/decimal_roots.rs) exercise
diagnostics, exact contexts, large degrees and traps.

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

## Signed fixed and runtime roots

All five signed `Fixed*` widths, `Numeric`, `Compact64`, `Scaled96`,
`Scaled128`, `Scaled256` and `DotNetDecimal` expose const
`checked_nth_root(n, mode)` and `checked_recip_nth_root(n, mode)`.
Both accept any positive `u32` degree. Each rounds the exact answer
once at the destination. For example, on `Fixed64<2>` the cube root
of 0.01 rounds to 0.22. The reciprocal cube root rounds to 4.64.
Dividing by the rounded 0.22 would give 4.55.

The [checked methods](../../crates/numkit/src/fixed/roots.rs) use the
declared scale on fixed formats. A runtime nth root prefers the input
scale divided by n and rounded up. Its reciprocal prefers the opposite
scale. Exact results extend that scale if needed for the terminating
coefficient and may shorten it to fit. Inexact results use the finest
scale whose rounded coefficient fits. An ordinary root of zero uses
the declared or preferred scale and retains the sign on `DotNetDecimal`.

Degree zero and an even root of a negative nonzero input give
`ConversionError::NonFinite`. A reciprocal at zero with positive degree
gives `DivisionByZero`. Proven overflow gives `Range`. An irrational
result with unresolved rounding gives `Inexact`.

### Square roots with context flags

[`InterchangeContext::fixed_sqrt(x)`](../../crates/numkit/src/fixed/context.rs)
uses the context's rounding mode on all eleven signed formats above.
It returns the same checked result as `x.try_sqrt_round(mode)`. Flags
accumulate and traps are deferred as for the context's IEEE operations.

| Outcome | New conditions |
| --- | --- |
| Exact zero, or exact nonzero at the preferred or finer scale | None |
| Exact nonzero at a coarser scale than ceil(input scale / 2) | `ROUNDED` |
| A returned value different from the exact root | `INEXACT` and `ROUNDED` |
| Negative nonzero input, returning `NonFinite` | `INVALID_OPERATION` |
| Rounded coefficient outside the format, returning `Range` | `OVERFLOW` |

On failure there is no substitute numerical result. The context
records only the failure condition. Fixed-point formats have no
subnormal range. An inexact result rounded to zero has the same
conditions as any other inexact result.

For a returned y compare x with the exact square y². Two coefficient
magnitudes at most 2²⁵⁵ give a product at most 2⁵¹⁰, so eight 64-bit
limbs suffice. Double the exponent in a signed 64-bit integer. The
[existing scale comparison](../../crates/numkit/src/fixed/scaled/conditions.rs)
strips trailing zeros across at most 153 places. A wider gap between
nonzero coefficients proves inequality immediately. Thus 1.42 rounds
correctly for √2.02 in cents and raises `INEXACT` even though rounding
1.42² = 2.0164 back to cents would reproduce the input. When y² = x
and x is nonzero, 2eᵧ > eₓ exactly when eᵧ > floor(eₓ/2). This detects
discarded zeros relative to the preferred root exponent.

The [context tests](../../crates/numkit/tests/fixed_context.rs) check
ties, signed zeros, extreme runtime scales and repeated traps.
The [allocation probe](../../crates/numkit/tests/workspace.rs) checks
the same bounded path when `alloc` is enabled.

```sh
cargo test --locked -p numkit --no-default-features --test fixed_context --test fixed_roots
cargo test --locked -p numkit --features alloc --test workspace fixed_sqrt_allocates_nothing
```

### Rounding argument

Ordinary square roots delegate to `try_sqrt_round`. For other nonzero
operands, strip coefficient zeros before applying the exact integer
test above. The magnitude of every coefficient is at most 2^255.
If the root is rational, the stripped exponent must be divisible by
n and the stripped integer must be a perfect nth power. Restoring
the preferred scale needs at most the removed zeros. For reciprocals
divide one directly by this exact root. Keep at least 78 significant
digits and a sticky remainder unless the division terminates sooner.

For an irrational root evaluate exp(±ln|x| / n) in the
[power workspace](../power.md#bounds-for-the-two-working-precisions)
with unit 2^−960. Use an error allowance of 2^53 units at the reduced
output mantissa. To verify this for every scale, let e be the exponent
of the leading decimal digit. Then |e| ≤ 2^31 + 76 and |ln|x|| < 2^33.
The scaled logarithm needs at most 994 bits, with double-width products
before division. The earlier bound of 8,192 units on ln 10 gives less
than 2^46 units for the logarithm including the mantissa. Dividing by
n shrinks that bound and adds less than one unit. The exponential
reduction uses fewer than 2^32 copies of ln 10 even after reflection,
so it costs less than another 2^46 units. The reduced exponential
has derivative below 11. Including the power kernel's Taylor and
squaring errors of less than 2^41 units leaves the total below 2^53.

Transfer each endpoint with 100 fractional mantissa digits and a sticky
bit. This reaches beyond the guard digit for every coefficient of at
most 77 digits. Accept only matching signs, coefficients and scales,
or overflow at both ends. At each fixed candidate scale rounding is
monotone. If both endpoints select the same finest scale, every finer
scale already overflowed at the smaller magnitude. The chosen scale
fits at the larger magnitude and gives the same rounding throughout.

### Verification

The [directed vectors](../../crates/numkit/tests/fixed_roots.rs)
check all ten modes at coefficient boundaries, adjacent values around
one, reciprocal ties, the largest degree and extreme scales. The
[generator](../../tools/fixed_roots.py) uses integer powers and rational
division on exact inputs. For irrational results both directed MPFR
4.2 endpoints must give the same coefficient and scale.

```sh
python3 -B tools/fixed_roots.py | diff - crates/numkit/tests/fixed_roots.txt
cargo test --locked -p numkit --no-default-features --test fixed_roots
```

### Checked powers with rational exponents

The same eleven formats provide const `checked_pow_ratio(numerator,
denominator, mode)`. The numerator is an `i32` and the denominator
a nonzero `u32`. Reduce the fraction to ±m/n before deciding parity.
A negative nonzero input requires odd n. A negative input, including
a signed zero, gives a negative result exactly when m is odd.
For example, (−8.0000)^(2/6) gives −2.00 and (−8.0000)^(4/6) gives
4.000 at runtime scale.

A zero denominator, zero to the zeroth power and nonreal powers give
`ConversionError::NonFinite`. Other bases to the zeroth power give one
rounded at the destination. Zero to a negative power gives
`DivisionByZero`. Overflow gives `Range`. If bounded storage cannot
decide rounding, the result is `Inexact`.

For input exponent a, an exact positive power prefers exponent
floor(am/n). Reciprocal powers use the opposite preference. The product
am fits in a signed 64-bit integer even at the scale and numerator
limits. Restore at most 78 digits including padding, since one more
digit than the largest coefficient suffices to locate any cut.

The reduced power is rational only if |x| has a rational nth root,
since each prime exponent of |x| times m must be divisible by n.
Strip the exact root's trailing zeros. For powers of ten multiply
the exponent directly. Beyond ±2^40 a same-side substitute with
exponent ±2^40 preserves overflow or the side of zero below half of
the smallest quantum. Otherwise use the
[integer power kernel](../../crates/numkit/src/elementary.rs), inverting
a terminating reciprocal before raising it to a power. A representable
answer or a midpoint has at most 78 significant digits. The kernel
retains powers through 153 digits, and 2^509 already has 154. For
m ≤ 508 even the stripped exponent with up to 255 additional places
from inversion stays below 2^40 in magnitude after multiplication
by m. A nonterminating reciprocal cannot be a midpoint.

For other powers use the [logarithm and exponential bounds](../../crates/numkit/src/interchange/transcendental/power.rs)
above. Multiplying by m before dividing by n fits the workspace because
|ln|x|| < 2^33 and m ≤ 2^31, with 960 fractional bits. Scale the
2^53-unit allowance by m. Division by n adds less than one unit to
the argument error. When the computed argument magnitude reaches 2^33
the true magnitude exceeds 2^33−1, far beyond every scale's overflow
and underflow thresholds. Use the same extreme substitute as for a
power of ten. Otherwise reduction subtracts fewer than 2^32 decades,
so the preceding exponential error bound applies. Compare endpoint
representations including their scales as for roots.

The [test vectors](../../crates/numkit/tests/fixed_ratio.txt) use exact
fractions or directed 2048-bit MPFR powers of directed roots. Both ends
must agree in every mode. [Additional tests](../../crates/numkit/tests/fixed_roots.rs)
exercise signed zeros, midpoint ties and full-width exponents.

```sh
python3 -B tools/fixed_ratio.py | diff - crates/numkit/tests/fixed_ratio.txt
cargo test --locked -p numkit --no-default-features --test fixed_roots
```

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

The same two methods apply to C^m, with the degree bound on the reduced
denominator and the digit bound on m times the digit count of C, plus r.
For a power of ten with a large numerator, move all coefficient zeros into
the exponent instead. On an exact positive power, restore preferred
trailing zeros up to one digit beyond the destination precision so a cut
still signals `ROUNDED`. An exact context keeps all of them.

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
