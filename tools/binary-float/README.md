# Finite binary arithmetic experiment

[This standalone crate](src/lib.rs) evaluates an allocator-backed Rust
representation for [the numeric roadmap](https://github.com/ericlagergren/numkit/issues/435).
It leaves the main workspace, public API and dependencies unchanged.
The default library uses `no_std`, `num-bigint`, `num-integer` and
`num-traits`. Tests use numkit's exact rationals. The optional host
comparisons use Rug and MPFR, with Dashu for arithmetic.

## Arithmetic and limits

A nonzero value is a sign, an odd integer significand and a power of two.
The significand uses `BigUint`, with native 64-bit digits on this x86-64
target. `limbs()` exposes little-endian 64-bit words on every target.
Canonicalizing trailing zeros makes equality independent of precision.
Zero has a positive sign and exponent zero. This experiment covers finite
values only, without signed zero, infinities, NaNs or a subnormal range.

A context chooses 1–8,192 significant bits and one of nearest ties-to-even,
toward zero, away from zero, toward negative infinity or toward positive
infinity. Each result reports its ordering relative to the exact answer for
the supplied operands. Use `from_ratio` for a signed integer over a positive
integer, `from_parts` for an integer times a power of two and `to_ratio`
to recover the represented value exactly. Changing precision rounds the
represented value. It cannot recover digits discarded in an earlier conversion.

Addition and subtraction align both integers exactly before cancellation.
Multiplication keeps the full product. These operations inspect the first
discarded bit and whether any lower bit is nonzero. For division and ratio
conversion, an integer comparison locates the leading bit. Shifting the
numerator or denominator yields exactly the requested number of quotient
bits. Compare twice the remainder with the divisor to resolve ties.
All operations round once, using the result sign and rounding mode.

Each external input integer is limited to 131,072 bits. The leading bit
of a rounded nonzero result must lie between −32,768 and +32,768 inclusive,
including any carry. These limits bound exact alignment to 73,728 bits
before addition, products to 16,384 bits and scaled ratio operands to
139,264 bits. Lower-level integer kernels may use more temporary space.
Out-of-range results and division by zero return errors. Large exponent
gaps can still be expensive.

## Square root, fused multiply-add and hypotenuse

The [integer kernels](src/roots.rs) provide `cx.sqrt(&x)`,
`cx.mul_add(&x, &y, &z)` and `cx.hypot(&x, &y)`. They accept operands
from other precisions and return the rounded value and its comparison
with the exact answer. Negative square roots give `Error::Domain`.
The exponent check applies to the final rounded result. For example,
with h = 2³²⁷⁶⁸, the fused result h × 2 − h is exactly h although
the product alone would be out of range. The norm of (h, h) fits
at three bits even though both squares exceed the exponent bound.

For the root of a positive dyadic N × 2^e, divide the leading exponent
by two and round down, including for negative odd exponents. This gives
the leading exponent of the exact root. Let u be the target spacing
there. Compute the integer floor of twice the root in units of u, using
integer Newton iteration on the scaled radicand. Truncating the radicand
to an integer preserves its integer square root because consecutive
integer squares are integers. The scaled integer uses at most 2p + 2
bits for precision p.

An odd floor means the discarded fraction is at least one half.
Equality at the half step requires both a perfect square and no bits
lost while scaling. An even floor gives an exact target value under
those same two conditions. All other cases have a strict direction.
The usual signed rounding kernel handles carries and reports the
comparison with the exact result.

For the norm, let a and b be positive magnitudes with leading exponents
A ≥ B. Write a as an odd integer times 2^e and let p be the target
precision. The increment from a to r = √(a² + b²) satisfies

    0 < r − a = b² / (r + a) < 2^(2B + 1 − A).

The second inequality uses b < 2^(B+1) and r + a > 2^(A+1).
The target spacing at a is u = 2^(A+1−p). Both a and every half-step
of this grid are multiples of 2^min(e, A−p). If 2B + 1 − A is at most
min(e, A−p), r cannot reach the next strictly larger grid point or
midpoint, including the next power of two. Truncate a in units of u,
retain its half-step bit and mark a strictly positive remainder below
that bit. This resolves all rounding modes even when a itself is a
grid point or midpoint. Retaining e in the test protects inputs finer
than the output grid. The shortcut needs only the significand of a
and the leading exponent of b.

Otherwise the norm uses the root algorithm on the exact sum of two
aligned squares. The fused operation adds the unrounded product to z
at their common lowest exponent. The lowest possible operand bit is
−40,959 and the highest is 32,768. Each magnitude is strictly below
2^32769, so each product is strictly below 2^65538. Its bits lie
between −81,918 and 65,537. A sum of squares can carry into bit
65,538. Aligning arbitrary squares thus takes at most 147,457 bits.
When the shortcut fails, 2B + 1 − A > min(e, A−p) ≥ A−8192,
so A−B ≤ 4096. The aligned sum's span from 2(B−8191) through
2A + 2 then fits in at most 24,577 bits.

For multiply-add only one term is a product.
The two possible spans before a carry have at most 65,537 + 40,959 + 1
or 32,768 + 81,918 + 1 bits. Allowing for one carry gives an upper
bound of 114,688 bits. These bounds describe
integer widths, excluding lower-level arithmetic scratch storage.

The [grid tests](tests/roots.rs) make 2,520 checks with exact rational
values, squared neighbors and squared midpoints at 14 precisions from
1 to 8,192 bits. The optional MPFR comparison checks 4,265 finite
values and ternary directions plus 145 final range errors across all
five modes. See [measured costs](roots-cost.md) for the effect of wide
exponent gaps.

## Exponential and logarithm

The [native implementation](src/transcendental.rs) accepts a grid budget
of 1–16,448 fractional bits. `cx.exp(&x, budget)` and `cx.ln(&x, budget)`
return `Ok(Some(result))` for a decided value and direction, or
`Ok(None)` when the budget leaves either uncertain. A nonpositive
logarithm argument gives `Error::Domain`. The same finite result limits
apply as for arithmetic. The budget measures the grid precision.
Multiplication temporaries and integer parts can be wider.

After the exact cases exp(0) and ln(1), use an initial grid with the
smaller of the budget or the output precision plus 24 fractional bits.
Enclose each nonnegative intermediate between two integers times 2⁻ʷ
using floor and ceiling at every division or shift.

* For exp, reduce the magnitude by h ≤ 16 halvings to z ≤ 1/2. After
  a positive term the remaining tail is strictly smaller than that
  term, since subsequent ratios are at most 1/4. Add the last upper
  term once more to the upper sum. Square the bounds h times and
  reciprocate in reverse order for negative inputs. Magnitudes at
  least 32,768 exceed the result exponent range in either direction.
  For |x| < 2^(-p-2) at output precision p, |exp(x) − 1| < 2|x|.
  This puts the answer strictly between 1 and the nearest midpoint on
  the indicated side. Rounding any interior point there gives the same
  value and direction. This shortcut uses no series.
* For ln below one, take the exact reciprocal and negate at the end.
  Write the magnitude as k ln(2) + 2 atanh((a−b)/(a+b)) with
  1 ≤ a/b < 2 and k ≥ 0. Use 2 atanh(1/3) for ln(2). The remaining
  odd powers after the current one sum to at most 1/8 of its magnitude
  before division by the odd denominators. A zero argument contributes
  exactly zero.

Stop each series when the upper term (the upper power for atanh)
is at most one grid unit. At each step the upper integer is at most
half its predecessor rounded up. This needs at most w+1 terms.
The positive omitted tails and strict upper estimates put the exact
nontrivial result strictly inside the bounds. Only accept a common
rounded endpoint value at or outside this open interval. A rounded
value strictly between the bounds leaves the direction undecided.
Double w up to the budget and retry when needed.

[Tests](tests/transcendental.rs) check limited grids against wider
ones, domain errors, exponent limits and tiny perturbations of one.
The optional `compare` test checks 3,450 values and directions against
MPFR at 15 precisions from 1 to 1,024 bits and all five modes, including
inputs on both sides of one and at the extreme exponents.

The [exp and ln comparison](transcendental-cost.md) verifies a common
binary rounding target before timing this lab, MPFR and numkit Decimal.

## Verification and reproduction

From this directory, run

```sh
cargo test --locked
cargo check --locked --lib --target wasm32-unknown-unknown
cargo run --locked --release --features compare --bin compare -- --check
cargo run --locked --release --features compare --bin compare
```

The last two commands need a host C toolchain and the GMP and MPFR build
prerequisites. With compatible GMP and MPFR development files installed,
replace `compare` after `--features` with `system-libs` to link the installed
libraries. The test suite also runs the adapters with
`cargo test --locked --features system-libs`.

The [rational tests](tests/exact.rs) find the spacing by comparing exact
fractions with powers of two. They round to an integer on that grid using
`Rational::round` and compare both the value and rounding direction.
They cover 12 precisions, five rounding modes, ties and carries, limb
boundaries, zero denominators, cancellation and resource limits.

The [comparison program](src/bin/compare.rs) checks eight pairs of signed
ratios at 24, 53, 63, 64, 65, 128, 256 and 1,024 bits in all five modes.
Two conversions and four arithmetic operations per pair give 1,920
comparisons. All values and directions matched MPFR. The Dashu adapter
matched all values.

**Dashu addition and subtraction.** Direct finite-precision
`Context::add` and `Context::sub` in dashu-float 0.6.3 differed from the
exact-sum-then-round procedure in 61 of the 640 additions and subtractions.
The program reports this comparison separately. For example, rounding
65,537/8,191 and 17/4,294,967,291 downward to 24 bits gives
65,545 × 2⁻¹³ and 17 × 2⁻³². Their difference is just below the first
operand. The next lower 24-bit value is 8,389,759 × 2⁻²⁰. The direct
Dashu subtraction returned 16,779,519 × 2⁻²¹, which has 25 significant
bits. The timed Dashu adapter uses unlimited precision for each sum or
difference and then calls `with_precision` once. The other operations
use the requested precision directly.

## Public binary conversions

The [conversion tests](tests/conversions.rs) exercise
[numkit’s public binary API](../../crates/numkit/src/binary/float/convert.rs).
Run them from this directory with compatible GMP and MPFR development
files installed, or use `--features compare` to build those libraries.

```sh
cargo test --locked --features system-libs --test conversions
```

For 3, 24, 53, 113 and 257 bits and five shared rounding modes, the
tests pass the same exact integers to Rug (MPFR), Dashu and numkit.
The 600 cases cover both signs, repeating fractions, exact values,
midpoints with either low bit, nearby values and carries. Cross
multiplication compares the rounded values and checks the direction
against MPFR. Each case checks conversion from an integer ratio and
a rational. The 550 cases with finite decimal expansions also check
decimal input. The tests check inexact and rounded flags and recover
the represented value through exact rational and decimal conversions.

A further 72 cases compare direct binary32 and binary64 results with
MPFR, including both signs of zero, subnormals, the smallest normal
boundary and overflow. The exact inputs include midpoints and values
one low bit to either side. The tests check the IEEE bits, exactness,
rounding direction and the value decoded from each result.

## Binary balls and boxes

The [compact radius experiment](radius.md) pairs a binary midpoint with
an upward-rounded 30-bit radius. It covers real sums, differences and
products, and products of Cartesian complex boxes.

## Measurements

The [full table](results.csv) reports nanoseconds per operation, rounded
to one decimal place. The host was an AMD EPYC 9V74 guest running Rust
1.101.0 with Rug 1.31.0, GMP 6.3.0, MPFR 4.2.2 and dashu-float 0.6.3.
I used the release profile, system libraries and a generic x86-64 build.
Each entry takes the median of five process medians, using
`taskset -c 4 target/release/compare`. Within a process, each median covers
nine samples of at least 10 ms with rotating backend order.

| Bits | Operation | Rust prototype | Rug / MPFR | Dashu adapter |
| ---: | --- | ---: | ---: | ---: |
| 63 | Divide | 118.8 | 45.9 | 81.3 |
| 64 | Divide | 95.7 | 43.0 | 69.1 |
| 65 | Divide | 252.3 | 61.8 | 123.4 |
| 256 | Convert ratio | 119.5 | 78.7 | 148.9 |
| 256 | Add | 134.3 | 35.6 | 235.8 |
| 256 | Multiply | 102.5 | 49.2 | 285.1 |

Timings use nearest ties-to-even, include result construction and disposal,
and exclude setup and verification. Ratio conversion starts from exact
integer operands already in each backend. Arithmetic uses the same
previously rounded values in each backend. The fixed corpus favors warm
caches. Virtual CPU scheduling, allocator behavior and backend-specific
return types affect the results. MPFR was faster throughout this sample.
The increase in division time around the first limb boundary warrants
a wider operand study before selecting a production representation.

## Finite Taylor series

The [directed series comparison](series-cost.md) uses independent exact
sums to check both endpoints at a common binary target before measuring
the lab, Rug/MPFR and numkit Decimal.
