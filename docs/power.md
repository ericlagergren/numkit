# Native power rounding

Use `x.pow_round(y, mode)` in const expressions for two words with the
same encoding. For equal widths and either encoding, use
`DecimalInterchange::pow_round(x, y, mode)` or `cx.pow(x, y)` with an
`InterchangeContext`. The base determines the result encoding. The
[implementation](../crates/numkit/src/interchange/transcendental/power.rs)
checks enclosures in the general case. The checked `try_pow_round`
method retains its guarded approximation.

## IEEE 754 powr

Use `x.powr_round(y, mode)`, `DecimalInterchange::powr_round(x, y, mode)`
or `cx.powr(x, y)` for the real power defined by exp(y ln x). The same
width and encoding rules apply. The implementation rounds the result once,
using the exact powers and enclosures below.

NaNs propagate first with the same precedence as GDA power. A negative
nonzero base, including −∞, signals invalid operation even for integer
exponents. The other invalid forms are (±0)^(±0), (+∞)^(±0) and 1^(±∞).
Each invalid form returns a quiet NaN.

Both zero signs behave alike. Positive exponents give +0. A finite
negative exponent gives +∞ and signals division by zero. An exponent
of −∞ gives +∞ without a flag. For a base of +∞, positive exponents
give +∞ and negative exponents give +0. For other positive bases, the
infinite-exponent limits follow the same rules as GDA.

A fractional exponent does not by itself raise any flags. For example,
4^0.5 gives 2 exactly. For an exact coefficient the kernel strips trailing
fractional zeros before rounding, including padding used for GDA roots.
[Tests](../crates/numkit/tests/powr.rs) cover the domain and exact cases.
The [MPFR comparisons](../crates/numkit/tests/native_power.rs) exercise
both operations on positive bases with inexact results.

## General Decimal Arithmetic conditions

The [initial classification](../crates/numkit/src/elementary.rs) is shared
with the guarded implementation. Apply these rules in order.

| Inputs | Result and conditions |
| --- | --- |
| NaN | First signaling NaN, otherwise first quiet NaN. Preserve sign and payload. Quieting signals invalid operation. |
| Exponent ±0 | One, except 0⁰ gives invalid operation and quiet NaN. |
| Negative nonzero base, including −∞, and nonintegral exponent | Invalid operation and quiet NaN. |
| ±0 or infinity as base | Zero or infinity for positive exponents, reversed for negative exponents. No division-by-zero flag. Retain a minus only for odd integers. |
| Unit magnitude | Unit magnitude with the same sign rule and the preferred exponent of the power. |
| Infinite exponent | For +∞, infinity above one and zero below one. Reverse for −∞. |
| Remaining finite operands | Negative only for a negative base with an odd integer exponent. Round the magnitude with the result sign. |

GDA signals rounded and inexact on finite nonzero results with fractional
exponents, even when the mathematical result terminates. An inexact tiny
result signals underflow. Integer powers retain the preferred quantum and
can signal rounded without inexact. The status-bearing operation requires
agreement on rounding even where GDA permits a weaker numerical guarantee.

## Exact powers and midpoints

Remove trailing zeros before raising an integer coefficient. For a
terminating reciprocal, invert powers of two or five first. Otherwise
keep the remainder of division as a sticky bit. The exact path covers
153 digits, more than twice the 70-digit format precision. A stripped
coefficient above one raised to a power above 512 already has at least
155 digits. A terminating answer that shortens to a representable value
or a midpoint therefore cannot escape the integer path. Powers of ten
outside its exponent limit exceed the range of every word.

For reduced fractional exponent a/b the result is rational only when
every prime valuation of the base is divisible by b. Test the two and
five valuations separately and check the remaining integer root exactly.
The exponent of any prime in a nonunit word has magnitude below 2³².
Larger denominators cannot give rational results. Numerators above the
exact search limit give out-of-range powers of ten or coefficients too
large for exactness or a tie. Square roots also have a direct integer
kernel. Thus every finite result left for interval evaluation is inexact.

## Bounds for the two working precisions

A nonunit positive word has 10⁻⁷¹ < |ln x| < 4,000,000. The two closest
neighbors of one differ from it by at least 10⁻⁷⁰. The widest adjusted
exponents have magnitude below 1,573,000. If |y| ≥ 10⁷⁹ the product
magnitude exceeds six million, beyond both range limits after exponentiation.
Below 10⁻⁹⁰ the answer lies strictly on a known side of one, less than
half the smaller adjacent spacing. The same shortcut applies if the
upper product bound is below 10⁻⁸⁰.

First use the existing [128-place log and exp bounds](../crates/numkit/src/interchange/transcendental.rs).
Multiply the unsigned logarithm endpoints by the exact exponent coefficient,
then shift outward by its quantum. This needs at most 214 decimal digits
before shifting and 215 afterwards. The width is below 10⁻⁴⁰ even for
the largest admitted y. If the lower endpoint exceeds six million, round
a magnitude beyond the corresponding range limit. Otherwise evaluate the
positive exponential, inverting the enclosure for a negative argument.

If rounding or a range condition is ambiguous, recompute with integer
unit Q = 2⁹⁶⁰. The following errors are in units of 1/Q.

1. Write the normalized decimal mantissa as 2ʲ m with 1 ≤ m < 2.
   Evaluate ln m = 2 atanh((m−1)/(m+1)). The initial quotient is low
   by less than one unit and its square by less than two. Each subsequent
   odd power has error below two since 2/9 + 2/3 + 1 < 2. At most 304
   powers survive truncation since each step contracts by 1/9 or more.
   The discarded series begins below two units, with ratio at most 1/9.
   Including division and doubling, 2,048 units suffice. The same bound
   applies to ln 2 and ln(5/4), computed with arguments 1/3 and 1/9.
2. The error in ln 10 is below 8,192 units from 3 ln 2 + ln(5/4).
   Recombining at most three halvings and 1,573,000 decades costs less
   than 2³⁴ units. Multiplication by |y| and one truncation give an error
   below 2³⁴ B + 1, where B is the next power of ten above |y| or one,
   whichever is larger. The argument fits in 984 bits. Products before
   division use at most 2,048 bits.
3. Subtract q copies of the same ln 10 and keep q as the output decade.
   For negative arguments use the complementary remainder and decade
   −q−1. This identity works even if the true remainder crosses zero.
   At most 2,700,000 copies cost less than 2³⁵ units. On the resulting
   interval the exponential derivative is below 11.
4. Divide the remainder by 256. At an argument below 0.01, each Taylor
   term contracts the preceding error by at least 100 and adds less
   than two units from multiplication and division. Fewer than 150 terms
   survive. With argument truncation and the omitted tail, 512 units
   suffice before squaring. Each of eight squarings amplifies error by
   less than seven and adds less than one unit. Together with reduction
   and logarithm errors the total is below 2⁴¹ B units.

Transfer each endpoint with 100 fractional decimal places and the exact
sticky bit. All destination boundaries need at most 71 significant digits.
Accept only matching representations and range conditions, including
tininess before rounding. Disagreement gives quiet NaN and
`INSUFFICIENT_STORAGE`. No heap allocation is required.

## Reproduction

Run the [regressions](../crates/numkit/tests/native_power.rs) and the
[directed MPFR generator](../tools/native_power.py) on Linux with libmpfr6.
The generator checks every corner of the input rectangle, rounds outwards
in binary and decimal, then requires libmpdec agreement in all ten modes.

```sh
cargo test --locked --features alloc --test native_power --test const_powers --test review_regressions --test gda_native
python3 tools/native_power.py > /tmp/power.txt
POWER_VECTORS=/tmp/power.txt cargo test --locked --test native_power -- --ignored
```

On x86-64 Linux with Rust 1.101, a release probe of decimal256 with
range extremes and a quartic cancellation touched 11,816 bytes of
thread stack including 6,392 bytes of pthread startup. This sample
depends on the compiler and target. All 7,240 generated decisions
resolved without storage exhaustion.
