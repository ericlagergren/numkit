# Certified Decimal powers

With `alloc`, [`Context::pow_certified(x, y)`](../../crates/numkit/src/math/certified_exp/pow.rs)
rounds x^y in all ten modes. `pow_certified_with_limit(x, y, w)`
sets a working budget, capped at 100,000. This is also the default.
An inconclusive calculation returns a quiet NaN and adds only
`INSUFFICIENT_STORAGE` to the caller's flags.

## Decimal semantics

The domain and preferred exponents follow [Decimal power](../../crates/numkit/src/math/mod.rs).
NaNs propagate first. Zero to zero is invalid. Other zero exponents
return one at exponent zero. A negative nonzero base requires an
integral exponent, including when the base is negative infinity.
A signed zero or infinity gives zero or infinity according to the
exponent sign. A negative sign survives exactly for odd integral
exponents. In particular zero to a negative power is an exact
infinity without a division-by-zero condition.

For a positive finite base other than one, an infinite exponent gives
zero or infinity according to the side of one and the exponent sign.
Positive one to a nonintegral power, including an infinite exponent,
gives a full-width one with `INEXACT` and `ROUNDED`.

Integer powers preserve their preferred exponent. Fractional powers
always signal `INEXACT` and `ROUNDED` for finite nonzero arguments,
even at a representable answer. Pad a finite result to the context
precision p, stopping at Etiny. Suppress clamping on intermediate exact
roots since this padding already meets the final exponent constraint.
If the unrounded result was subnormal also signal underflow, including
when rounding carries into the normal range. For the distinct domain
and exact-result rules of rational exponents, see [`pow_ratio`](roots.md).

## Integer decision

The [integer path](../../crates/numkit/src/math/certified_exp/pow/exact.rs)
strips t trailing coefficient zeros to write |x| = m 10^e with m
an integer of d digits, not divisible by ten. Let n = |y| be a positive
integer. The exponent-one case is a single destination rounding.
For m = 1 keep just the product of exponents. Otherwise form m^n
exactly if nd ≤ min(w, 4p). Multiply exponents in a wider integer.
Clipping beyond twice the global exponent limit cannot change the
final projection because every retained coefficient is much shorter
than the resulting gap.

For positive powers restore up to nt preferred zeros before rounding.
At most one zero past p digits is needed to retain a precision cut and
its `ROUNDED` condition. For negative powers divide one by the exact
product. Stripping the base first cannot remove preferred quotient
zeros. A terminating reciprocal of m^n has a coefficient with no
trailing zeros and exponent at most −ne, already no greater than the
preferred exponent −n(e−t).

If m > 1, then m ≥ 2^d. When nd ≥ 4p the power m^n is greater than
10^p and has no trailing zeros. A terminating reciprocal requires
m to equal 2^r or 5^r, with r ≥ d. Its stripped coefficient is then
5^(rn) or 2^(rn), also greater than 10^p. Thus an integer power
that misses the product budget can use the enclosure path once this
inequality holds. Otherwise return insufficient storage since an exact
answer could be hidden between two inexact endpoints.

## Fractional powers

When x = 10^k and ky is an integer, the result is an exact power of
ten before applying the fractional-power flags. The symbolic test
retains at most min(w,84) exponent coefficient digits after removing
trailing zeros. It handles at most 63 remaining fractional places.
A longer reduced denominator would exceed |k| because at least one
of 2 or 5 is absent from the stripped coefficient.

For a reduced exponent ±m/n with positive m fitting a signed 32-bit
integer and n ≤ 1024, try the [integer root certificate](roots.md).
Require the powered and aligned radicand to fit w digits. If its size
bound is D, at most max(D, n(p+1)) digits suffice for the positive
irrational root. A reciprocal root needs a power of ten with at most
n(p+ceil(D/n))+1 digits. When that extra scaling exceeds the budget,
the exact context can still prove a perfect root of the positive
power. Use it only when finite, nonzero and lossless. Perform any
reciprocal division in the destination context.

## Logarithm and exponential bounds

At j places set B = 10^j. Use [directed logarithms](certified-log.md)
to enclose B ln |x|. The exact comparison of |x| with one determines
the sign, so reflect if needed and clip the lower magnitude at zero.
With a the adjusted exponent of |y|, its leading j+1 digits give
integer bounds on B |y| 10^−a, rounding up for a nonzero discarded
tail. Multiply corresponding magnitude endpoints and attach exponent
a−2j. No full power of ten for a is materialized.

Restore the sign of y ln |x| and apply the [exponential bounds](certified-exp.md)
monotonically. A proved argument magnitude of at least 10^19 puts the
result outside every destination range. If the upper argument magnitude
is below 10^(−p−2), the result differs from one in magnitude by less
than twice that amount. It lies strictly on the known side of one and
within half the smaller adjacent spacing. A proxy one unit of
10^(−p−1) to that side has the same rounded value and flags.

Restore the result sign before projection. Require both endpoints
to agree on the full representation and all flags, including
inexactness. Decimal fractional powers require that flag by contract.
Integer powers reaching this stage satisfy the digit proof above.
Monotonicity of all ten rounding modes and the single pre-rounding
tininess threshold make the agreement sufficient. Double j from p+16
up to the budget. An exact tie or directed boundary outside the
supported root path may remain inconclusive.

## Resource limits and reproduction

Ordinary finite-precision calls require p ≤ w. The exact context accepts
bounded integral products, including all their preferred zeros, and
rejects nonintegral exponents. Input storage and scans are separate.
Logarithm and exponential products can occupy twice the working digits
plus guard space. Integer coefficients are bounded before exponentiation.
Reciprocal division has its own scaled dividend and exact contexts
can require additional space for a terminating expansion.

The [generator](../../tools/certified_pow.py) applies directed GNU MPFR
power to the corners of each decimal input enclosure. Each operand
map is monotone with the other fixed on the positive-base domain.
Negative bases use exactly represented integral exponents. Require
libmpdec agreement on both endpoint projections. The
[tests](../../crates/numkit/tests/certified_pow.rs) separately check
exact products by repeated multiplication, algebraic midpoint cases,
subnormal carries, both sides of the product cutoff, huge odd
exponents, signed zeros and cancellation beside one.

```sh
python3 -B tools/certified_pow.py | cmp - crates/numkit/tests/certified_pow.txt
cargo test --locked -p numkit --features alloc --test certified_pow
```
