# Certified Decimal powers

With `alloc`, [`Context::pow_certified(x, y)`](../../crates/numkit/src/math/certified_exp/pow.rs)
rounds x^y in all ten modes. Exact results and midpoints are recognized
first. For all others the working places grow until the rounding is
certain. If the allocator refuses the space, the result is a quiet NaN
that adds only `INSUFFICIENT_STORAGE` to the caller's flags.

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
exactly if nd ≤ 4p, or for any n in an exact context. Multiply exponents in a
wider integer. Clipping beyond twice the global exponent limit cannot change
the final projection because every retained coefficient is much shorter
than the resulting gap.

For positive powers restore up to nt preferred zeros before rounding.
At most one zero past p digits is needed to retain a precision cut and
its `ROUNDED` condition. For negative powers divide one by the exact
product. Stripping the base first cannot remove preferred quotient
zeros. A terminating reciprocal of m^n has a coefficient with no
trailing zeros and exponent at most −ne, already no greater than the
preferred exponent −n(e−t).

If m > 1, then m ≥ 2^d. When nd > 4p the power m^n is greater than
10^p and has no trailing zeros. A terminating reciprocal requires
m to equal 2^r or 5^r, with r ≥ d. Its stripped coefficient is then
5^(rn) or 2^(rn), also greater than 10^p. Thus an integer power beyond
this bound is not representable, and it can use the enclosure path.

## Fractional powers

Reduce |y| to m/n in lowest terms and write x = 2^u 5^v a with
gcd(a, 10) = 1. Since m and n are coprime, x^(m/n) is rational exactly
when x is the nth power of a rational number. By unique factorization this
means that n divides u and v and that a = b^n for an integer b. If b > 1,
a negative exponent then gives a repeating decimal.

- With k fractional digits in y after removing trailing zeros, n is at
  least 2^k, because the stripped coefficient lacks one of the primes 2
  and 5. The counts u and v stay below 2^62, so for k > 62 n divides them
  only if both are zero. Then x is an integer above one coprime to ten,
  its coefficient has fewer than 2^62 bits, and no b exists.
- Any b above one needs n below the bit length of a. Compare the integer
  nth root raised to n with a. For large degrees and short roots, bisect
  the possible integers using exact powers. Both branches prove a negative
  answer as well as a positive one.
- The result is 2^i 5^j b^m with integers i and j. Removing the common
  power of ten leaves a coefficient that does not end in zero. If a lower
  bound on its bit length exceeds 4(p+1), it has more than p + 1 digits
  and is neither representable nor a midpoint. Otherwise build it and
  round it once.

Every other result is at a positive distance from all rounding boundaries.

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
tininess threshold make the agreement sufficient. Start with j = p+16 and
double. The exact tests above leave only values between boundaries, so the
refinement ends. A base within 10^−g of one needs about g places for its
logarithm. The exponential of that small argument needs only about p, so
its places grow separately, up to j.

## Storage and reproduction

The exact context accepts integral exponents, keeps all preferred zeros,
and rejects nonintegral exponents. Before forming a power, ask the
allocator for its digits. Logarithm and exponential products can occupy
twice the working digits plus guard space. Reciprocal division has its own
scaled dividend and exact contexts can require additional space for a
terminating expansion.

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
