# Full MPFR consumer suites

This experiment builds three complete shared libraries and runs their
default upstream C tests on LP64 Linux with 64-bit GMP limbs. It uses
the numkit Decimal C API to evaluate arithmetic. The `numkit` backend replaces
MPFR only. GMP still supplies integer arithmetic, rational interchange,
random bits and binary rounding. The `combined` FLINT backend also
[wraps selected GMP calls](../../gmp/wrap.c) in the library and test
drivers separately. GMP retains ownership of their storage. FLINT, MPC and MPFI still implement
their own algorithms.

**Test builds only.** The public MPFR header includes layout-dependent
macros. MPC, MPFI and FLINT can also inspect significands directly.
[adapter.c](adapter.c) therefore uses the installed MPFR declarations
and limb layout. The smaller [gawk adapter](../README.md) has a private
layout. Both share the [conversion code](../convert.h). Build these
adapters in separate directories and never mix their objects.

The [native build](../../gmp/upstream/README.md) runs the upstream GMP
and MPFR suites and allows the consumers to link to a rebuilt MPFR.
The [combined report](../../gmp/README.md) distinguishes completed
integer, rational and Decimal operations in FLINT tests.

## Testing numkit directly

Three tests exercise different parts of the implementation.

| Test | What runs | What a pass establishes |
| --- | --- | --- |
| Direct Decimal comparison | A C program built with only `numkit.h` and the numkit library, compared with a separate stock MPFR process | The public Decimal operation returned the expected decimal value for these inputs and rounding modes. |
| Hybrid upstream suite | The 80 replacements inside the upstream MPFR library | The combined library satisfied the test. MPFR gamma and zeta exercise lower-level numkit arithmetic. |
| Standalone upstream suite | Original MPFR test objects and test support linked to our C adapter, numkit, GMP and libm | The program passed without any MPFR implementation objects or shared library. Some programs exercise only compatibility code. |

The [direct test](direct.py) runs 4,680 comparisons across 33 functions,
including gamma and zeta. Each input is exactly representable in both
radices. Stock MPFR computes 512-bit lower and upper bounds. They must
agree after rounding to 7, 16 or 34 decimal digits in the requested mode.
The reference uses MPFR's widest upper exponent bound to compare
finite values at −400000001 and −400000003. The test checks numerical
values in five modes. The comparison includes degree-based angles,
Bessel functions of order three, cube roots and reciprocal square roots.
It also compares the real part of Li₂ on both sides of 1. The
[C API tests](../../capi/tests/c/decimal.c) cover flags and exceptional cases.
Run with a stock MPFR development package and the release C API library.

```bash
python3 integrations/mpfr/upstream/direct.py /path/to/target/release
```

For the [standalone run](standalone.py), start with the out-of-tree
[GNU suite build](../../gmp/upstream/README.md#build) on LP64 Linux.
Keep the configured MPFR 4.2.1 source and test objects after stock
`make check`. The runner uses the configured test list and rejects any
executable whose dependencies include libmpfr. It also checks that
the selected numkit library was loaded. No unsupported-function stubs
are linked. The standalone implementation reports the header version
for the test harness compatibility check. It requires the MPFR public
layout, private test declarations, thread-local caches and GMP.

```bash
python3 integrations/mpfr/upstream/standalone.py "$root/gnu" "$root/sample" \
    --tests tadd_ui tlog1p ttan
python3 integrations/mpfr/upstream/standalone.py "$root/gnu" "$root/full"
```

Every output directory must be new. A full run returns failure for any
missing symbol, timeout, skipped program, unsupported operation or failed
check. The runner also checks [adapter regressions](regression.c) at the
standalone exponent limits, separately from the upstream counts.
Inspect `results.tsv` for unresolved symbols and completed Rust
operations per program. The list includes calls from test setup and
indirect calls. A conversion alone can set `decimal_conversion`. Use
`rust_arithmetic` to see which arithmetic functions actually ran.
The [GNU workflow](../../../.github/workflows/gnu-arithmetic.yml) defaults
to `--subset`, which requires 15 upstream programs to pass and each one
to reach its expected Rust arithmetic function. The full run also checks
for the corresponding Rust calls in the longer special-function, root,
rounding and angle tests listed in `EXPECTED`. Select `full` to inventory
outstanding failures. The workflow defaults to 300 seconds per program.

### Large-order J underflow

For a finite nonzero argument y with binary exponent e and order
m = |n| > 0, take k = floor(log₂ m). If 2e−2 ≤ k, the first ratio
y²/(4(m+1)) is below one. The ratios of the [J series](../../../docs/math/bessel.md#power-series)
decrease thereafter. The leading term and m! > (m/3)^m give

```text
0 < Jₘ(|y|) < (|y|/2)^m / m! < (3|y|/(2m))^m < 2^(m(e+1−k)).
```

The last inequality uses |y| < 2^e and m ≥ 2^k. When m(e+1−k)
is at most emin−2, the result is strictly below half the minimum,
including at equality of the exponents. Restore the sign by odd-order
parity in the input and order, then round once. Only the outward
directions give the signed minimum. Nearest gives signed zero.

The [adapter](standalone-special.inc) forms m by unsigned subtraction
before any narrowing, including for `LONG_MIN`. Since m ≤ 2^63,
k ≤ 63 and |e| < 2^62, both exponent comparisons fit signed 128-bit
arithmetic. This shortcut uses neither an order-sized allocation nor a
Decimal call. An inconclusive bound retains the existing evaluation
path and its order limits.

The [regression](regression.c) checks both signs, the extreme signed
orders, and exponent equality for m = 257, |y| = 17 and emin = −512.
At y = 1/8 and y = 1/8 + 2^−12 the first two alternating terms give
y²/8 − y⁴/96 < J₂(y) < y²/8, placing the two results on opposite
sides of 2^−9. The ordinary path checks both the normal and half-minimum
thresholds there.

### Tiny J₀ inputs

For either sign of a regular input y with binary exponent e below
−143067 and e < −p − q − 4 for p destination and q source bits, the
[alternating series](../../../docs/math/bessel.md#power-series) has
strictly decreasing magnitudes. Thus

```text
0 < 1 − J₀(y) < y²/4 < 2^(2e−2) < 2^(−p−1).
```

The last bound is half the gap to the predecessor of one. Round from
just below one with [the existing helper](adapter.c), then enforce
the caller's exponent bounds. When emax is zero, only the modes that
would reach one overflow. Signed zeros still give one exactly. The
[regression](regression.c) checks the smallest inputs at 84 bits with
aliasing and sticky flags. This path makes no Decimal call. The
historical `tj0` program below still stops earlier at the scalar J
argument limit on this branch.

### Tiny J₁ inputs

The [standalone J₁ path](standalone-special.inc) handles regular y
below the ordinary dyadic conversion range when its binary exponent
e satisfies e < −p − q − 4 for p destination and q source bits.
The [alternating series](../../../docs/math/bessel.md#power-series)
has decreasing magnitudes here. The first two terms are y/2 and
−y³/16, so the result has the sign of y and

```text
0 < |y/2| − |J₁(y)| < |y|³/16 < 2^(3e−4).
```

Reverse the sign for order −1. Decrement the copied exponent to
form the exact half without rounding. Even at the smallest exponent,
the new exponent −2⁶² lies above the special-value sentinels.
[The rounding helper](adapter.c) unpacks the significand first and
uses one inward bit at weight 2^(e−max(p,q)−4). This shift fits
a signed long for both precisions through the adapter's million-bit
limit. The true displacement is strictly smaller than that bit.

The half has a q-bit significand. Even immediately below a power
of two, its distance from a distinct p-bit midpoint or rounding
boundary is at least 2^(e−max(p,q)−3) in the adjacent binades.
The inward bit therefore preserves the side of every boundary,
including at an exact halfway input. Apply the binary range test
only once, after significand rounding. At the smallest positive y
the result falls just below half the minimum, so nearest gives +0.
At twice that input, nearest returns the minimum without underflow.

The [regression](regression.c) checks both signs, orders ±1, both
midpoint parities, aliasing, sticky flags and the underflow boundary.
This analytical shortcut records no Decimal call. The historical
`tj1` blocker in the inventory below is resolved by this path. On
the same scalar base the program next stops near 127.9843769, beyond
the J₁ argument limit of 64. This still counts as unsupported.

### Standalone coverage on MPFR 4.2.1

### Native binary128 in the standalone adapter

The runner checks whether the MPFR test objects were configured with
`MPFR_WANT_FLOAT128`. The [compiler guard](standalone-native.h)
also requires IEEE binary128 with subnormals, a 16-byte integer and
matching native word order. Otherwise the adapter reports no float128
support. This capability applies only to the private test build.

The [conversion code](standalone-float128.inc) copies native bits and
keeps the exponent separate. Import rounds the exact dyadic value at the
destination precision and applies the MPFR exponent range. Export rounds
once on the final binary128 grid, including the fixed 2⁻¹⁶⁴⁹⁴ spacing
for subnormals. Faithful rounding may choose either neighbor.

With the MPFR 4.2.1 test objects on x86-64 Linux, the following three
programs passed without libmpfr. The standalone regressions also passed
with the compiler's binary128 capability disabled.

```sh
python3 integrations/mpfr/upstream/standalone.py ROOT OUT \
    --tests tset_float128 tset_d tset_ld
```

The [regressions](regression.c) use exact dyadic inputs for both signs,
five rounding directions and faithful rounding. At the high end, they
check the largest finite number, the next three quarter-spacing steps
and powers 2¹⁶³⁸⁴ through 2¹⁶³⁸⁶. At those powers an inward direction
must return the largest finite magnitude. A separate comparison used
the same seven magnitudes, both signs and the four C rounding directions.
The adapter and glibc `strtof128` agreed with all 56 expected bit patterns.
Stock MPFR 4.2.1 and 4.2.2 each returned infinity in 12 inward cases on
this host. For example, convert exact 2¹⁶³⁸⁴ using `mpfr_get_float128`
with `MPFR_RNDZ`. The expected positive word is
`7ffeffffffffffffffffffffffffffff`. Enabling the native checks in a
stock regression build with `-DMPFR_WANT_FLOAT128` exposes this discrepancy.

### Native decimal64 and decimal128 in the standalone adapter

The runner enables both C decimal types together when the configured
tests request decimal floats with BID encoding and little-endian IEEE
decimal128. The compiler must also support the corresponding decimal
precisions and exponents, little-endian BID and a 16-byte integer.
Other configurations report no decimal support. The standalone
regressions also passed without that feature and with the compiler's
BID macro disabled. DPD is outside this adapter's scope.

The [private C conversions](standalone-decimal.inc) use GMP integers.
Import splits the decimal scale into powers of two and five and rounds
the exact ratio to the destination precision. Noncanonical finite BID
coefficients become signed zeros. Export rounds the dyadic value once at
the final decimal spacing. As in MPFR 4.2.1, decimal rounding can set
the inexact flag. Exponents far beyond the decimal range take a shortcut
that preserves flags and avoids shifting by the input exponent.

These four MPFR 4.2.1 programs passed on x86-64 Linux without libmpfr.

```sh
python3 integrations/mpfr/upstream/standalone.py ROOT OUT \
    --tests tget_set_d64 tget_set_d128 tbuildopt tset_float128
```

The [regressions](regression.c) check signed zeros, infinities, NaNs,
binary halfway cases, powers bracketing half the least decimal subnormal
and quarter spacings above the largest finite value. Both signs, all five
rounding directions and faithful rounding are covered for finite inputs.
These decimal checks also passed when compiled against stock MPFR 4.2.1
with `-DMPFR_WANT_DECIMAL_FLOATS`. In a separate run, `tversion` recognized
both decimal and float128 support. It still exits nonzero because the
adapter reports its own `numkit` tuning label.

### Earlier standalone baseline on MPFR 4.2.1

On x86-64 Linux with GMP 6.3.0, 171 of 198 programs passed without
libmpfr. Of those 171, 137 recorded at least one Rust arithmetic call.
The other 34 tested behavior such as conversion, flags, storage and
diagnostic output. The full run still exits nonzero.

- 17 programs could not link, with 29 distinct unresolved symbols.
  The gaps include beta and incomplete gamma, formatted output, random
  distributions, binary interchange and native floating-point conversions.
- Two programs failed build configuration checks. At that point the
  adapter lacked both C decimal and float128 conversions.
  `tversion` also expects MPFR's architecture-specific tuning profile.
- Eight programs stopped at unsupported inputs. The first observed
  blockers are listed below. Later cases may expose other limits.

| Program | First blocker |
| --- | --- |
| `tai` | Ai(96) exceeds the Rust series limit of 32 in magnitude. |
| `teint` | Ei(256) exceeds the Rust argument limit of 128. |
| `tj0` | J₀ at approximately 255.25 exceeds the argument limit of 64. |
| `tjn` | Order 65,536 exceeds the Rust limit of 256. |
| `ty0`, `ty1` | Y₀ and Y₁ at 96 exceed the argument limit of 64. |
| `tj1`, `tli2` | The adapter cannot expand a dyadic at the minimum or maximum MPFR exponent, respectively. |

The [tiny-argument regression](standalone-origin.md) covers Ai, Ei,
Y₀ and Y₁ below the ordinary dyadic conversion range. It runs
separately from these program counts. The scalar argument limits
listed above still prevent their first large test inputs.

For [extreme Ei arguments](#ei-at-the-largest-binary-exponents), the
adapter applies the range result directly when the integral bounds
settle it for every supported exponent range.

The [large-exponent Li₂ path](standalone-li2.md) resolves the historical
`tli2` blocker using real inversion and directed bounds. The separate
MPFR 4.2.1 run of `tli2` passes with `decimal_conversion=yes` and
`rust_arithmetic=dilog,log`. The full program inventory above has
not been rerun.

The [private interchange adapter](standalone-fpif.inc) subsequently
passed `tfpif` without libmpfr. To reproduce, use a new output directory.

```sh
python3 integrations/mpfr/upstream/standalone.py ROOT OUT --tests tfpif
```

The field layout comes from stock MPFR 4.2.1 exports on x86-64 Linux
with GMP 6.3.0 and 64-bit limbs. The [regressions](regression.c) compare
literal records for mixed-width limbs, extended exponents, signed zero,
infinity and a signed NaN. To check those same records against stock
MPFR, compile the regression program with `-DNUMKIT_TEST_FPIF` and link
to libmpfr and GMP. A separate two-way check on this host transferred
3,948 records at 47 precisions from 1 to 1,000,000 bits. Both programs
produced identical bytes and read the other's output with matching
precision, sign, exponent and significand. Other systems are untested.

Import rejects a missing or excessive precision before modifying the
destination. The adapter's existing limit is 1,000,000 bits. Failures
after the precision is decoded set the destination to NaN. The adapter
also rejects unnormalized significands and nonzero padding that stock
MPFR 4.2.1 accepted in local probes. This avoids constructing invalid
operands for subsequent arithmetic.

Standalone angle functions use [Rust angle reduction](../../../docs/math/half-turn.md)
and the C adapter translates MPFR's exceptional conventions, including
`atan2u` at zero scale. The [real dilogarithm](../../../docs/math/polylog.md)
uses Rust interval arithmetic above 1. The standalone root path uses
numkit's integer roots and Rust arithmetic for the logarithmic fallback.
It reports unsupported when the fallback cannot establish exactness.
Private MPFR entry points such as `mpfr_exp_2` and `mpfr_exp_3` share the
same Rust implementation. Agreement between those aliases provides no
independent check of the numerical result.

The [standalone beta implementation](standalone-beta.inc) subsequently
let `tbeta` link and pass the deterministic cases. It uses GMP integers
to round the exact ratio (n−1)! / ∏(x+k) for 0 ≤ k < n when one argument
n is a positive integer. The product is limited to 4,096 factors and a
conservative size estimate of 1,000,000 bits. For n = 1 the reciprocal
keeps the exponent separate. At negative integer x = −m, n > m returns
NaN and n < m uses the product. At n = m this adapter follows the
observed MPFR 4.2.1 convention +1/n for the joint pole, including odd n.
When neither argument is integral but the sum is a nonpositive integer,
the result is +0. Comparing reduced dyadic denominators avoids expanding
the exponent gap. This path does not call a Rust beta kernel.

For 0 < a,b < 1, split the integral of t^(a−1) (1−t)^(b−1) at ½ and
substitute 1−t on the upper half. This gives B(a,b) = H(a,b) + H(b,a).
On the lower half the binomial series for (1−t)^(b−1) has positive
terms. Integrating term by term gives

```text
H(a,b) = 2^(−a) Σ_{k≥0} c_k/(a+k)
c₀ = 1
c_k = c_{k−1} (k−b)/(2k).
```

Each coefficient ratio is below ½. Truncating after k = m leaves
less than Σ_{k>m} 2^(−k) = 2^(−m) before scaling. Use a grid of m
fractional bits, with integer arithmetic rounded outward at each
division. Add one grid unit to the upper sum for the tail. To bound
2^(−a) from below, round ln 2 and a ln 2 upward, negate and round
the exponential downward. Reverse the directions for the upper bound.
The [C API](../../capi/src/decimal.rs) uses certified Rust logarithms
and exponentials for these factors. Combine the two positive halves
before rounding to the destination.

The series accepts reduced denominators through 2⁵¹² and at most
256 result bits. Check these limits before expanding the dyadics.
Start with m large enough to represent both inputs exactly and at
least 32 bits above the requested precision. Double m up to 2,048,
stopping as unsupported if the two bounds still disagree on the
binary result, nonzero direction or new flags. Faithful rounding
selects nearest with ties to even.

To repeat, run `standalone.py ROOT OUT --tests tbeta`. With the default
MPFR 4.2.1 test seed on x86-64 Linux, B(½, 2⁻¹⁶) now resolves at 21
bits rounded down. The program still exits 86 on call 139, a pair of
negative nonintegers at 21 bits rounded up. The [regressions](regression.c)
include aliases, joint poles, restricted ranges, sparse exponents,
neighboring inputs on opposite sides of a midpoint and arguments near
both ends of (0,1). Compile the common cases against stock MPFR with
`-DNUMKIT_TEST_BETA`. A separate comparison with stock MPFR 4.2.1
matched values, ternary signs and flags on 51,600 cases using quarters
from −16 to 16, n from 1 to 16, precisions 1, 3, 16, 53 and 113, and
all five rounding directions.

The private conversion table `__gmpfr_l2b` remains unsupported. Among
the 198 MPFR 4.2.1 test objects and their test support archive, only
`tl2b.o` referenced it.

The default subset requires `tzeta` and `tgamma` to call Rust zeta and gamma,
respectively. The adapter converts exact dyadic inputs, rounds the decimal
result to binary and translates status flags. It bounds large powers of ten
with integer arithmetic to avoid expanding the exponent. At binary exponent
extremes outside the conversion range it handles the limiting zeta values
near −1/2 or 1 and the trivial zeros. Rust handles the negative odd integers
and negative fractions by [reflection](../../../docs/math/riemann-zeta.md)
or an exact Bernoulli ratio. Both `tlgamma` and `tlngamma` exercise the Rust
log-gamma operation.

In the hybrid run, 198 programs passed and 158 invoked at least one of
23 Rust arithmetic operations. With the original algorithms in place,
`tgamma` used ten of these operations and `tzeta` used eleven. Both used
addition, subtraction, multiplication and division. Direct Decimal tests
separately covered 150 gamma and 210 zeta comparisons.

### Standalone numeric output

The [private formatter](standalone-printf.inc) implements a C-locale
subset of `mpfr_printf`, `mpfr_fprintf`, `mpfr_sprintf`, `mpfr_snprintf`,
`mpfr_asprintf` and their `va_list` counterparts. All ten entries use
one renderer. It accepts literal text, `%%`, fixed-point `%Rf`, scientific
`%Re`, general `%Rg` and hexadecimal `%Ra` fields, including their
upper-case variants. Binary `%Rb` uses lower case only.
Supported flags are `-`, `+`, space, `0` and `#`. Width and
precision can be literal or supplied with `*`. Rounding defaults to
nearest with ties to even. Use `N`, `Z`, `U`, `D`, `Y` after `R` or
supply one of those five modes with `R*`.

For `%Rf` with p decimal places, scale the exact binary significand by 5^p,
add p to the binary shift and round the resulting ratio once using the
original sign. For MPFR exponent e < −4p, the scaled magnitude is below
one half because |x| < 2^e and 10^p ≤ 2^(4p). This case only needs the
rounding direction. Preserve the sign when rounding to zero and leave
the caller's sticky flags untouched.

For `%Re` with p decimal places, obtain p+1 significant digits using
`mpfr_get_str` in base ten. If p is omitted, use the round-trip digit
count for the input precision. For `%Rg`, request p significant digits,
defaulting to six and treating zero precision as one. Select scientific
notation if the rounded leading digit has decimal exponent below −4
or at least p. Thus `%.3Rg` rounds 999.5 to `1e+03` while `%.3RDg`
prints `999`. Remove trailing fractional zeros for general notation
unless `#` is present. Restore sticky flags after digit conversion.

For `%Ra` and `%Rb`, factor out the displayed power of two before
shifting the significand. This keeps storage independent of the input
exponent. Binary has one leading bit. Hexadecimal aligns the exponent
to a multiple of four except when the precision is explicitly zero,
which uses four leading bits. Thus 1 prints as `0x1p+0` for `%Ra` and
`0x8p-3` for `%.0Ra`. An omitted precision preserves every nonzero bit
and omits trailing fractional zeros. Otherwise round the exact dyadic
once to the requested number of fractional digits.

At zero precision, a midpoint across exponents rounds away from zero
because the previous digit is odd. Within one exponent ties round to
even. The adapter follows the documented MPFR rule here. MPFR 4.2.1
and 4.2.2 on x86-64 Linux both print `0x9p+0` for 8 with `%.0RUa` and
8.5 with `%.0RNa`. The adapter preserves the exact 8 in the former case
and rounds the latter tie to 8, printing `0x8p+0` for both.

Fields and total output are capped at 1,000,000 bytes. Unsupported
fields, malformed conversions and over-budget requests stop with
status 86 before any output. The adapter never forwards the template
to a native formatter. Ordinary stream errors return a negative value.
With the MPFR 4.2.1 test objects on x86-64 Linux, `tprintf` and
`tfprintf` reach the first mixed field list and stop at the native
`%u` conversion. `tsprintf` passes its first `%.20RNg` carry check,
then stops at the native `%c` conversion.

String lengths exclude the terminating null byte. Supply a separate
destination with enough space for the full string when using
`mpfr_sprintf`. For `mpfr_snprintf` a capacity of zero leaves the
destination untouched and permits a null pointer. A positive capacity
reserves one byte for termination. The return value gives the full
length even when truncated. The output limit applies to the full
result, including length-only queries. `mpfr_asprintf` uses the GMP
allocation hook for exactly the length plus one. Release its result
with `mpfr_free_str`, including for an empty string.

Run `standalone.py ROOT OUT --tests tvalist terandom`. The original
`tvalist` program checks the variadic entry point with an empty format.
Run `OUT/terandom 10` to exercise its optional fixed-point diagnostics.
The [regressions](regression.c) check exact bytes, counts, rounding
ties, special values, tiny inputs at the minimum exponent, repeated
numeric arguments, notation changes near powers of ten and every
truncation point of a fixed-point example.

### Standalone exponential draws

The private [`mpfr_erandom` implementation](standalone-erandom.inc)
samples a unit-rate exponential distribution. For a uniform variate U
in (0,1), the probability that −ln U exceeds y is exp(−y) for y ≥ 0.
After drawing b bits with GMP, a prefix K places U between K/2^b and
(K+1)/2^b. Evaluate the [certified logarithm](../../capi/src/decimal.rs)
upward at the right endpoint and downward at the left. Negating gives
lower and upper bounds. Convert both decimal bounds as exact ratios
to the requested binary range and precision. Return only if the values,
nonzero rounding directions and newly raised flags agree. Faithful
rounding uses nearest with ties to even.

Start with b = p+16 for a p-bit destination. Double b by appending
bits whenever rounding is ambiguous or an endpoint is zero or one.
Discarding the prefix and starting over would bias the distribution.
The final step clips b to 65,536. The adapter stops as unsupported
above 65,520 requested bits or if that final cell remains ambiguous.
The pseudo-random stream and number of consumed bits differ from stock
MPFR. Reproduction requires the same GMP generator and seed, adapter
version, precision, rounding mode and exponent limits.

Run `standalone.py ROOT OUT --tests terandom terandom_chisq` to exercise
the original sampler and chi-square tests. Both must call the Rust
logarithm. Both pass with the stock MPFR 4.2.1 test objects on x86-64
Linux without libmpfr.
The [adapter regressions](regression.c) use a deterministic GMP state
to check the second prefix block at a rounding midpoint, near both
ends of the distribution and under restricted exponent limits.

### Standalone normal draws

The private [`mpfr_nrandom` implementation](standalone-nrandom.inc)
uses the Marsaglia polar method. Draw independent uniform coordinates
U and V in (−1,1) and keep points with S = U² + V² < 1. Within this
disk, the fraction of the area with S ≤ s is s for 0 ≤ s ≤ 1. The angle
is uniform and independent of S. Replacing the radius with √(−2 ln S)
therefore gives a radius with density r exp(−r²/2) for r ≥ 0. Dividing
by the polar area factor 2πr yields the joint density of two independent
standard normals. Return the first component U √(−2 ln S / S).

A pair of b-bit prefixes gives a rectangle. Compare the squared distances
of its nearest and farthest corners with one using exact integers. Reject
only rectangles wholly outside the disk. Extend both prefixes if the
rectangle crosses the circle, touches the U = 0 axis or gives uncertain
rounding. For 0 < S < 1, (−ln S)/S is positive and decreasing. Pair the
smallest |U| with the largest S and an upward-rounded logarithm for the
lower magnitude bound. Reverse these choices for the upper bound. Convert
both squared magnitudes to units of 2^(−2b) as exact ratios. Integer
division followed by integer square root gives the floor in units of
2^(−b). Add one unit for the upper bound. Round with the original sign
and require agreement of the values, nonzero directions and new flags.

The same prefix precision limits and faithful choice as for exponential
draws apply per coordinate. Squaring needs at most 131,070 bits of
denominator shift. The adapter stops as unsupported after 128 rejected
pairs or on exhausted refinement. With independent uniform bits the
probability of 128 consecutive rejections is at most (1−π/4)^128.

Run `standalone.py ROOT OUT --tests tnrandom_chisq terandom_chisq` to
exercise both stock chi-square programs and check for Rust logarithm
calls. Both pass with MPFR 4.2.1 test objects on x86-64 Linux without
libmpfr. The separate `tnrandom` program checks a fixed sequence
specific to the upstream generator. This adapter uses a different
sequence.

The deprecated `mpfr_grandom` entry draws from this same sampler in
destination order, once if the second pointer is null and twice
otherwise. Each draw uses its own destination precision and preserves
flags from earlier draws. The result packs the two directions as a + 4b,
with 1 for a rounded value above the draw and 2 for one below. An
omitted second draw contributes zero and consumes no bits.

The original `tgrandom` program also needs `mpfr_printf` for its optional
diagnostics. With standalone fixed-point stream support available, run
`standalone.py ROOT OUT --tests tgrandom` to exercise the legacy entry
and require a Rust logarithm call. The [regressions](regression.c)
independently check packed directions, mixed precisions, state advancement
and sticky underflow and overflow flags.

## Results from the full run

[Six jobs](https://github.com/ericlagergren/numkit/actions/runs/52170416450)
on [a6d6af4](https://github.com/ericlagergren/numkit/commit/a6d6af4a63ff1dbf9c68f0ba54bdaab8cf34b448)
used Ubuntu 24.04 ARM64, GMP 6.3.0 and the MPFR 4.2.1 headers.
The two middle columns count passing programs out of all programs run.
The last counts only shim tests that recorded a completed Decimal
arithmetic result.

| Upstream suite | System MPFR | Numkit shim | Passed among tests reaching Decimal |
| --- | ---: | ---: | ---: |
| GNU MPC 1.3.1 | [74/74](https://github.com/ericlagergren/numkit/actions/runs/52170416450/job/161324010976) | [69/74](https://github.com/ericlagergren/numkit/actions/runs/52170416450/job/161324010983) | 52/57 |
| MPFI 1.5.3+ds | [151/151](https://github.com/ericlagergren/numkit/actions/runs/52170416450/job/161324011011) | [151/151](https://github.com/ericlagergren/numkit/actions/runs/52170416450/job/161324010982) | 106/106 |
| FLINT 2.9.0 | [2246/2247](https://github.com/ericlagergren/numkit/actions/runs/52170416450/job/161324011039) | [2242/2247](https://github.com/ericlagergren/numkit/actions/runs/52170416450/job/161324010692) | 8/11 |

All six builds passed the additional adapter regression checks. Only
11 FLINT tests reached the Decimal result conversion. Most of the
2,242 passing FLINT tests therefore say little about the shim's
arithmetic. The [separate C API checks](https://github.com/ericlagergren/numkit/actions/runs/52170416434/job/161324106242)
exercised all 218 functions, including the BID and rational families.

## What still fails

### GNU MPC

- `texp` and `tfr_div` hit the shim's direct dyadic-to-decimal expansion
  limit. Each stopped with code 86 before the test could finish.
- `tmul` and `tsqr` stopped on unsupported rounding modes. The
  [multiplication](https://github.com/NetBSD/src/blob/a0acf24867f7aeb40fc1e1a21ec57e93d85067fd/external/lgpl3/mpc/dist/tests/tmul.c#L90)
  and [squaring](https://github.com/NetBSD/src/blob/a0acf24867f7aeb40fc1e1a21ec57e93d85067fd/external/lgpl3/mpc/dist/tests/tsqr.c#L180)
  test sources pass packed mode 24. The low four bits select mode 8
  for the real part, outside the MPFR rounding enum.
- `tagm` reached the 180-second limit. Its numerical result is unknown.

### MPFI

All 151 passed. Among the shared library's 109 MPFR imports,
`mpfr_printf` still resolves to a diagnostic stub. No test called
it. The MPC and FLINT shared libraries had 107 and 59 MPFR imports
respectively, all with implementations in the adapter.

### FLINT

- `arith/test/t-cyclotomic_cos_polynomial` and
  `arith/test/t-number_of_partitions` stopped on unsupported rounding
  modes. The pinned FLINT sources pass a precision as the rounding
  argument to [mpfr_const_pi](https://github.com/flintlib/flint/blob/e143df4b0f19d2f841e36234a12b69f48c4359b9/arith/cyclotomic_cos_polynomial.c#L203)
  and [mpfr_exp](https://github.com/flintlib/flint/blob/e143df4b0f19d2f841e36234a12b69f48c4359b9/arith/number_of_partitions_mpfr.c#L440).
  The adapter rejects an unknown mode. The runner leaves these sources unchanged.
- `arith/test/t-bernoulli_number` and `arith/test/t-euler_number_zeta`
  reached the 300-second limit. Neither produced a verdict.
- `test/t-sdiv_qrnnd` failed the signed division identity with both
  backends on ARM64. Both printed the same inputs and intermediate
  values, including `nh = -9223372036854775808` and `d = 17592186044414`.

An exit at a limit or invalid call can hide later failures. The first
priorities for follow-up are to trace precision growth in the two MPC
expansion failures and profile the three timeouts. The unusual rounding
arguments warrant separate checks with the respective upstream projects.

## Reproduce

Use Ubuntu 24.04 with source package indexes enabled. The
[workflow](../../../.github/workflows/mpfr-upstream.yml) lists dependencies
and runs the six original jobs plus combined FLINT on manual dispatch.
Pull requests targeting the MPFR suite branch with GMP adapter changes
run just the three FLINT jobs. To reproduce all seven locally, install
the same dependencies, including Rust, and use a fresh work area.

```bash
work=$(mktemp -d)
status=0
for package in mpc mpfi flint
do
    for backend in reference numkit
    do
        integrations/mpfr/upstream/run.sh "$package" "$backend" \
            "$work/$package-$backend" || status=1
    done
done
integrations/mpfr/upstream/run.sh flint combined "$work/flint-combined" || status=1
echo "Results in $work"
test "$status" -eq 0
```

The runner builds and executes third-party source code. Use a disposable
environment without credentials. The script verifies the SHA-256 hashes
of the original GNU MPC 1.3.1 and MPFI 1.5.3+ds source archives obtained
via APT. It extracts the original archives without distribution patches.
FLINT [2.9.0](https://github.com/flintlib/flint/tree/e143df4b0f19d2f841e36234a12b69f48c4359b9)
is pinned by commit. The reference jobs link the system MPFR library.

- For GNU MPC and MPFI, `make -k check` runs the entire Automake suite.
  The default limit per program is 180 seconds.
- For FLINT, `make tests` builds the default executables. Upstream
  `make check` stops on the first failing module. [flint.py](flint.py)
  runs every built test from its module directory and records its exit
  status. The default limit per program is 300 seconds. The optional NTL
  interface is disabled. No test multiplier or test vector is changed.
- Set `JOBS` to change concurrency (default 4) or `TEST_TIMEOUT` to
  change the per-test limit in seconds. A timeout is a failure.
- [regression.c](regression.c) adds focused checks for ties, cancellation,
  aliasing, large exponents, inexact flags and constants. Its results
  are separate from the upstream counts.

## How to read the results

In a numkit build, [build.sh](build.sh) creates a private linker symlink
named `libmpfr.so`. The actual library has SONAME `libnumkit_probe.so`
and depends on `libnumkit_capi.so`. The runner checks the library's
runtime dependencies with `ldd`. [audit.py](audit.py) checks every
test executable with `readelf` and rejects a direct system MPFR dependency.
There is no fallback to system MPFR.

[unsupported.py](unsupported.py) extracts prototypes from the installed
header with Clang. For any missing entry point it generates a diagnostic
stub with the declared signature. This allows the entire library to link.
Calling a stub or reaching an explicit adapter limit prints
`NUMKIT_UNSUPPORTED` and terminates that test with status 86.
A linked library alone does not establish API coverage.

Each build writes `results/` under its work directory. The manually triggered workflow
uploads it for seven days, including on failed jobs.

| File | Contents |
| --- | --- |
| `dependencies.txt`, `imports.txt` | Shared library dependencies and imported MPFR symbols |
| `implemented.txt`, `stubs.txt` | Shim exports and the library imports served by diagnostic stubs |
| `check.log`, `*.trs`, `*.log` | Automake results, build output and diagnostics |
| `tests.tsv` | Exit status and executable for each FLINT test. Negative numbers denote signals, 124 denotes timeout |
| `coverage.tsv` | One row per shim test with success and arithmetic markers |
| `combined.csv` | Combined FLINT results with separate library and driver markers for GMP wrappers |

The marker records the first completed Decimal result conversion in
each process using `/proc/self/exe`. It distinguishes tests that
reached the Decimal kernels from tests that may only have used MPFR
conversions, predicates, GMP, or the consumer's own code. These counts measure test coverage of that conversion path. The separate
C API checks measure which numkit functions were called.

## Standalone upper incomplete gamma

The [private implementation](standalone-gamma-inc.inc) passes
`tgamma_inc` without libmpfr using stock MPFR 4.2.1 test objects
on x86-64 Linux. The default run completed 4145 calls, counted by
relinking with `-Wl,--wrap=mpfr_gamma_inc` and incrementing a counter
before each call. Previously call 628 stopped at Γ(−½, ½). At one
bit, nearest returns ½ with negative ternary and the inexact flag.
Repeat the uninstrumented test with
`standalone.py ROOT OUT --tests tgamma_inc`.
Either sign of zero for x delegates to the existing complete gamma
function, with its existing limitations.

### Large positive integer shapes

For integers 1024 ≤ n < 2³², 0 < x ≤ 1 and up to 64 result bits, bound
Γ(n,x) using the complete gamma ratio to a fixed reference. This keeps
the largest factorial at 1023! even for Γ(2²⁵, 2⁻²⁵), whose one-bit
nearest result is finite at 2^790451976 in the default MPFR range.

Write C(z) for the correction to (z−½) ln z − z + ½ ln(2π) in ln Γ(z).
For real z > 0, the [Stirling remainder theorem](https://dlmf.nist.gov/5.11#ii)
gives the remainder the sign of the first omitted term and bounds its
magnitude by that term. In particular,

```text
T(z) = 1/(12z) − 1/(360z³) + 1/(1260z⁵) − 1/(1680z⁷)
T(z) ≤ C(z) ≤ T(z) + 1/(1188z⁹).
```

Subtract ln Γ(1024) to cancel the constant. Since ln 1024 = 10 ln 2,

```text
L = ln(Γ(n)/1023!)
  = (n−½) ln n − 10235 ln 2 − (n−1024) + C(n) − C(1024).
```

Use the [certified logarithm and exponential](../../capi/src/decimal.rs)
at 64 decimal digits. Round logarithms and correction terms outward on
a grid with 192 fractional bits. Reverse directions for subtractions.
For a lower bound v on L use an upper bound h on ln 2. Set
k = max(0, floor(v/h)). Then v − kh ≤ L − k ln 2. The inequality reverses
for the other bound, which can use its own k. Exponentiate the dyadic
remainder outward, multiply the exact resulting ratio by 1023! and
retain k as a separate binary shift. The rounded logarithm of n is
below 32 and each correction has magnitude below 1. Thus v < 2³⁸
and h > ½ give k < 2³⁹. No shift by k is materialized.

The omitted integral from zero to x is positive and less than
x^n/n ≤ 1/n. Since Γ(n) = (n−1)! ≥ 2^(n−2), its relative contribution
is below 2^−192. Multiply the lower ratio exactly by (2¹⁹²−1)/2¹⁹²
before binary rounding and keep the upper ratio unchanged. This also
covers a sparse x at the minimum exponent without expanding its digits.
Require equal values, nonzero directions and new flags on both sides.
Stop as unsupported if the enclosure does not decide rounding.

### General real shapes

For finite positive x, define Γ(a,x) by integrating t^(a−1) exp(−t)
from x to infinity. The integrand is positive for every real shape.
The general path accepts |a| ≤ 256, with |a| ≥ 2⁻¹⁰²⁴ when nonzero,
2⁻²⁵⁶ ≤ x < 4096, up to 4096 significant input bits after removing
trailing zeros and up to 512 output bits. These are work limits.
An undecided rounding still reports unsupported (exit 86).

Reduce a > 1 to 0 < s ≤ 1 by subtracting integers. When x < 1, also
raise a ≤ −½ to −½ < s ≤ ½ by adding integers. In all other cases
set s = a. First compute Γ(s,y) at y = max(x,1).

#### Positive continued fraction

Substitute t = y(1+u). Then Γ(s,y) = y^s exp(−y) F₀. Define

```text
fⱼ(u) = exp(−yu) u^j / (1+u)^(1−s+j)
Fⱼ = ∫₀^∞ fⱼ(u) du
Gⱼ = ∫₀^∞ fⱼ(u)/(1+u) du
dⱼ = (1−s+j) Gⱼ/Fⱼ
```

Splitting 1+u in the numerator gives Fⱼ = Gⱼ + Fⱼ₊₁. The derivative
of fⱼ is j fⱼ₋₁/(1+u) − y fⱼ − (1−s+j) fⱼ/(1+u), omitting the first
term at j = 0. The boundary at infinity vanishes. At zero only f₀
contributes. Integrating the derivative gives

```text
(y+d₀) F₀ = 1
(y+dⱼ₊₁) Fⱼ₊₁ = (j+1) Gⱼ
dⱼ = (1−s+j)(y+dⱼ₊₁)/(y+dⱼ₊₁+j+1).
```

Since s ≤ 1 and 0 < Gⱼ < Fⱼ, the interval [0,1−s+D] encloses d_D
at any depth D. Each step is nondecreasing in y, 1−s and the previous
bound. On the grid S = 2^bits, round all three down for a lower bound
and up for an upper bound. The integer step multiplies two scaled
numerators and divides by one scaled denominator, retaining scale S.
Taking the reciprocal reverses the bounds. At s = 1, d₀ = 0 exactly.

For x^s, multiply directed bounds on ln x by the exact s, reversing
them for negative s, then exponentiate outward. Handle x = 1 and
s = 0 or 1 directly. At s = ±½ use integer square root after scaling
x by an even power of two. The floor and its successor bracket the
scaled root. Inversion exchanges endpoints for s = −½. The
[C API](../../capi/src/decimal.rs) uses certified logarithms and
exponentials. Decode directed Decimal results as exact rationals.
Only the final binary rounding uses the caller's exponent limits.

#### Small arguments and the erfc recurrence

For x < 1 add the integral from x to 1 to Γ(s,1). The alternating
Taylor polynomials of exp(−t) of odd and even degree bound it below
and above throughout this interval. Multiply by the positive weight
t^(s−1) and integrate each term. Its contribution is

```text
(−1)^k Mₖ / k!
Mₖ = (1 − x^(s+k))/(s+k)   if s+k ≠ 0
M₀ = −ln x                 if s = 0.
```

Update both grid bounds for x^(s+k) by multiplication by the exact
positive x and outward division. The coefficient of that power is
negative precisely when (s+k > 0) differs from the parity bit of k.
Use the opposite endpoint in that case. For s zero or very close
to zero, bound M₀ by multiplying −ln x by the smaller and larger of
1 and x^s, since these enclose t^s on [x,1]. This avoids division by
a vanishing shape. Stop the lower sum at the first odd k with k! > S
and the upper sum one term earlier. The inequalities hold for every
such pair, independently of the stopping rule.

Integration by parts gives Γ(r+1,x) = r Γ(r,x) + Eᵣ, where
Eᵣ = x^r exp(−x). Upward steps have r > 0 and add positive terms.
For downward steps, use (Eᵣ − Γ(r+1,x))/(−r), pairing opposite
endpoints. In particular, substituting t = v² gives

```text
Γ(½,x)  = √π erfc(√x)
Γ(−½,x) = 2 (exp(−x)/√x − √π erfc(√x)).
```

The fraction and integral enclose the erfc product directly. The
subtraction is used only when x < 1. For every downward step r ≤ −½,
the fraction identity at x gives

```text
Eᵣ − Γ(r+1,x) = (−r) Γ(r,x) ≥ (−r) Eᵣ/(x+1−r) ≥ Eᵣ/5.
```

Thus the difference retains at least a fifth of the leading term.
For larger x and negative shapes evaluate the positive fraction at
the requested shape. Within the recurrence align both intervals on
a common binary grid with extra fractional bits for a small Eₛ.
Multiplication or division by x updates Eᵣ. Round each step outward
to bound denominator growth.

#### Rounding and limits

Import both inputs before writing the destination. The
[endpoint check](standalone-origin.inc) requires equal binary
values, equal nonzero ternary signs and equal newly raised flags.
Monotonicity of rounding and the common sign put the rounded value
strictly outside the enclosure. The range flags agree throughout
that interval. Restore prior flags on every retry and merge only
the accepted flags. Faithful rounding uses nearest. Increase the
grid precision and fraction depth up to 2048 bits and 32768 steps.
No rate of convergence or fixed guard count certifies the result.

For nonpositive integers −n with 0 ≤ n ≤ 256 and ¼ ≤ x < 4096,
retain the exact power path. It uses the same fraction at y = x
with s = −n. In lowest terms x = m × 2^e with at most 2048 bits
in m and e ≥ −2048, so m^n uses at most 524288 bits. Below ¼ the
integrated series also resolves Γ(0,1/256) at 64 bits, which used to
exhaust the depth limit.

Two checks avoid expanding sparse exponents. For |a| < 512 and
x ≥ 2⁶³, t^511 ≤ exp(t/4) throughout the tail since ln(t)/t decreases
there. Thus Γ(a,x) ≤ (4/3) exp(−3x/4) < 2^(−x), below half the
minimum even at the widest exponent range. For a ≤ 0 and x < ¼ set
m = floor(−2a). Integrating only over [x,2x], where exp(−t) > ½ and
t^(a−1) ≥ (2x)^(−m/2−1), gives Γ(a,x) > 2^(−2) (2x)^(−m/2).
Use this bound only when it proves overflow.

Run `python3 integrations/mpfr/upstream/gamma_inc_proof.py` with
`z3-solver==4.15.4.0` to check the [real-algebra implications](gamma_inc_proof.py)
for the fraction, square root, signed moments, shifts and cancellation
bound. These checks assume the analytic identities above and leave the
correspondence to C and GMP for review.

The [regressions](regression.c) include neighboring dyadics on two
sides of a binary midpoint, aliases, sparse exponents, restricted
ranges, sticky flags and exceptional values. Define
`NUMKIT_TEST_GAMMA_INC` when compiling the shared cases against
stock MPFR. The sparse exponent checks run only in the private build.

## Limitations

This profile allocates memory and is intended for trusted tests.
It rounds via decimal intermediates and uses guard digits for division,
roots, transcendental functions and series. It cannot guarantee correct
binary rounding, all MPFR flags, or rigorous interval enclosures.
Large significands and arguments can be expensive. The adapter limits
precision to one million bits and the Euler and Catalan series to 4,096
bits. Direct conversion of a binary input bounds the extra power of
two or five to 100,000 decimal digits. Addition and multiplication
use integer significands with a separate binary scale. Remainder
reduces large exponent gaps modulo twice the integer divisor before
calling the Decimal kernel. Individual operations have further range
limits. Do not install the private library
or use it in production.

## Ei at the largest binary exponents

Let M = 2⁶². The standalone LP64 adapter allows emin ≥ 1−M and
emax ≤ M−1. A regular MPFR input with exponent at least 63 has
magnitude u ≥ M. The [Ei routine](standalone-special.inc) tests that
exponent before any decimal conversion.

For u ≥ M, Ei(1) > 0 and the integral over the last unit of [1,u]
gives Ei(u) > exp(u−1)/u. This lower bound increases for u > 1,
since its derivative is exp(u−1)(u−1)/u². As exp(3) > 16,

```text
Ei(u) > exp(M−1)/M > 2^(4(M−1)/3 − 62) > 2^(M−1) ≥ 2^emax.
```

The positive result overflows. Nearest and outward rounding give
positive infinity. Inward rounding gives the largest finite value.

For the negative argument, −Ei(−u) is the integral of exp(−t)/t
from u to infinity. Since 1/t < 1/u for t > u,

```text
0 < −Ei(−u) < exp(−u)/u ≤ exp(−M)/M < 2^(−4M/3 − 62)
             < 2^(−M−1) ≤ 2^(emin−2).
```

This is strictly below half the smallest positive value. Round to
negative zero for nearest, toward zero or toward positive infinity.
Round to the negative minimum magnitude for the other directed modes.
Preserve the inexact flag, signed ternary result and range flag in
each case. No exponent-sized integer or approximation to exp(u) is
needed.

The [standalone regression](regression.c) checks both signs in place
at input exponents 63, 64 and the configured maximum with all five
deterministic modes, sticky flags, and both wide and narrow exponent
ranges. Stock MPFR 4.2.1 at its widest range returns the negative
minimum for nearest at −2⁶². The bound above determines the expected
negative zero and positive ternary result.
