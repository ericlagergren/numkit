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

### Standalone coverage on MPFR 4.2.1

On x86-64 Linux with GMP 6.3.0, 171 of 198 programs passed without
libmpfr. Of those 171, 137 recorded at least one Rust arithmetic call.
The other 34 tested behavior such as conversion, flags, storage and
diagnostic output. The full run still exits nonzero.

- 17 programs could not link, with 29 distinct unresolved symbols.
  The gaps include beta and incomplete gamma, formatted output, random
  distributions, binary interchange and native floating-point conversions.
- Two programs failed build configuration checks. The test objects expect
  C decimal and float128 conversions, which are missing from the adapter.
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

Standalone angle functions use [Rust angle reduction](../../../docs/math/half-turn.md)
and the C adapter translates MPFR's exceptional conventions, including
`atan2u` at zero scale. The [real dilogarithm](../../../docs/math/polylog.md)
uses Rust interval arithmetic above 1. The standalone root path uses
numkit's integer roots and Rust arithmetic for the logarithmic fallback.
It reports unsupported when the fallback cannot establish exactness.
Private MPFR entry points such as `mpfr_exp_2` and `mpfr_exp_3` share the
same Rust implementation. Agreement between those aliases provides no
independent check of the numerical result.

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
