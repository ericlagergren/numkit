# numkit-capi

Use [numkit.h](include/numkit.h) and link with `-lnumkit_capi`. This is the
single C interface to numkit. Rebuild all callers and bindings together
with the library. The new signatures **break binary compatibility** even
where symbol names are unchanged. See [the ABI decision](ABI.md) for the
comparison with the two previous packages, example declarations and
migration steps.

## Round a payment

```c
#include <inttypes.h>
#include <stdio.h>

#include "numkit.h"

int main(void) {
    const int32_t even = NUMKIT_ROUNDING_HALF_EVEN;
    numkit_bid64_checked price = numkit_bid64_parse_quantum("19.99", 5);
    numkit_bid64_checked rate = numkit_bid64_parse_quantum("1.0825", 6);
    if (price.error || rate.error) return 1;

    numkit_bid64_result product = numkit_bid64_mul(price.value, rate.value, even);
    numkit_bid64_result total =
        numkit_bid64_quantize_scale(product.value, 2, NUMKIT_ROUNDING_HALF_UP);
    uint32_t flags = product.flags | total.flags;
    const uint32_t traps = NUMKIT_STATUS_INVALID_OPERATION | NUMKIT_STATUS_OVERFLOW |
                           NUMKIT_STATUS_INTERNAL;
    if (flags & traps) return 1;

    char text[NUMKIT_BID64_TEXT_SIZE];
    size_t n = numkit_bid64_format(total.value, text, sizeof text);
    if (!n || n >= sizeof text) return 1;
    printf("%s 0x%016" PRIx64 "\n", text, total.value.bits);
    printf("inexact: %d\n", (flags & NUMKIT_STATUS_INEXACT) != 0);
    return 0;
}
```

```text
21.64 0x3180000000000874
inexact: 1
```

## Linking

`cargo build --release` writes `libnumkit_capi.a` and the shared library to
`target/release` at the repository root. The file name of the shared library depends on the
platform. Build from this directory with Rust 1.94 or newer.

```sh
cc -Iinclude example.c -L../../target/release -lnumkit_capi -o example
cc -Iinclude example.c ../../target/release/libnumkit_capi.a -lpthread -ldl -lm -o example
```

`cargo rustc --release --crate-type staticlib -- --print native-static-libs`
lists the system libraries that the static library needs on your platform.

### Bounded arithmetic

BID and `Scaled128` arithmetic, parsing and formatting and the four bounded
fraction types use no heap storage. This includes wider results returned in caller-provided storage.
To omit `numkit_decimal_*` and `numkit_rational_*` and build the core
with `alloc` disabled, use `cargo build --locked --release --no-default-features`.
The same header declares the full API. Only call the bounded functions with
that build. The adapter still links Rust's standard library for panic
containment. See [allocation checks](ABI.md#allocation-checks).

## Interface

`numkit_bid32`, `numkit_bid64` and `numkit_bid128` are structs passed by
value. Each holds an IEEE 754 word in the binary integer encoding. The
128-bit word is two `uint64_t` halves with the low one first, since C has no
portable 128-bit integer.

| Functions | Result |
| --- | --- |
| `from_bits`, `to_bits` | The word unchanged. For BID128 read `lo` and `hi` directly. |
| `parse`, `format` | Text with an explicit length. Parsing rounds once. |
| `parse_quantum` | Checked conversion. Even dropping trailing zeros gives an error. |
| `quantize_scale` | Round to a signed number of decimal places. Use 2 for cents, −2 for hundreds. |
| `add`, `sub`, `mul`, `div`, `fma`, `sqrt`, `quantize` | The value and this call’s flags. `quantize` takes the exponent of the second operand. |
| `cbrt`, `exp`, `exp2`, `expm1`, `log`, `log1p`, `log2`, `log10`, `log_base`, `pow`, `powr` | The same |
| `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2` in radians, `sinpi`, `cospi` in half turns | The same. `sincos` returns `sin`, `cos` and the union of their flags. |
| `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh` | The same |
| `compare`, `compare_signaling`, `total_order` | Numerical comparisons return an order and flags. NaNs are unordered. Total order returns just an order. |
| `class`, `is_negative`, `is_canonical`, `canonical` | A `numkit_class`, a `bool` or a word |

- **Flags.** The library has no global or thread-local state.
  Floating-point arithmetic and rounded parsing return `value` and
  `flags` for this call. Division by zero can return an infinity with
  `NUMKIT_STATUS_DIVISION_BY_ZERO`. To accumulate, initialize a local
  `uint32_t sticky = 0` and use `sticky |= result.flags` after each call.
- **Traps.** Nothing interrupts a calculation. Keep a mask next to your
  flags and test `flags & traps` after one or more calls, as numkit does
  with `InterchangeContext::check`.
- **Rounding.** A mode is an `int32_t`. For floating point, a number outside
  `numkit_rounding` gives a quiet NaN with `NUMKIT_STATUS_INVALID_CONTEXT` and
  `NUMKIT_STATUS_INVALID_OPERATION`. Fixed point returns
  `NUMKIT_ERROR_INVALID_ROUNDING`.
- **Elementary functions** check their error bound against the rounding
  boundary. In the rare case that they cannot decide, they return a NaN with
  `NUMKIT_STATUS_INSUFFICIENT_STORAGE`. See the
  [guarantees](../../SUPPORT.md#directed-elementary-functions) in the
  reference.
- **Text.** Supply a pointer and a byte length excluding any terminator.
  Null reads as empty. Non-null input must stay readable in one object
  and unchanged for the call. Embedded zero bytes and invalid UTF-8 give
  syntax errors. No pointers to text are retained.
- **Buffers.** `format` returns the length of the text without its
  terminator. If the text does not fit, the buffer receives an empty string
  instead of the first digits of a number. `NUMKIT_BID64_TEXT_SIZE` bytes
  hold every value of the type.

### Fixed point

`numkit_scaled128` holds a signed 128-bit coefficient in two 64-bit halves
and an `int32_t` scale chosen at run time. The value is
`coefficient * 10^(-scale)`. It is the `Scaled128` type of numkit.

```c
numkit_scaled128 amount = numkit_scaled128_new(10000, 2);
numkit_scaled128_result share =
    numkit_scaled128_div_to(amount, numkit_scaled128_new(3, 0), 2, NUMKIT_ROUNDING_DOWN);
/* share.error == NUMKIT_ERROR_NONE, share.value represents 33.33 */
```

| Functions | Rounding |
| --- | --- |
| `add`, `sub`, `rem`, `neg` | Never |
| `mul_exact`, `div_exact`, `rescale_exact`, `parse_exact` | Returns `NUMKIT_ERROR_INEXACT` instead |
| `mul`, `div`, `parse` | Only if the digits do not fit |
| `div_to`, `mul_div_to`, `rescale` | Once, to the given scale |

These functions and BID `parse_quantum` return `value` and `error` without
flags. Only use `value` when `error == NUMKIT_ERROR_NONE`. Fixed-point
`compare` returns an order directly. `format` works as above.

### Exact fractions

`numkit_rational32`, `numkit_rational64`, `numkit_rational128` and
`numkit_rational256` hold a signed numerator and an unsigned denominator,
each of the indicated width. For 128 and 256 bits use arrays of native
`uint64_t` limbs, least significant first, with a two's complement
numerator. Inputs may be unreduced. The checked operations `reduce`,
`add`, `sub`, `mul`, `div` and `rem` return the reduced fraction or an
error. Range checking follows cancellation. A zero denominator or
division by zero gives `NUMKIT_ERROR_DIVISION_BY_ZERO`. A zero denominator
in a comparison gives `NUMKIT_ORDER_UNORDERED`. Remainder truncates the
quotient toward zero.

```c
numkit_rational64 a = {6, 8}, b = {1, 2};
numkit_rational64_result r = numkit_rational64_add(a, b);
if (r.error) return 1;
/* r.value.numerator == 5 and r.value.denominator == 4 */
```

The default `decimal` feature also provides `numkit_rational` for
unbounded components. Parse an integer or a fraction such as `-3/7`.
Only ASCII digits, a leading minus and the optional slash are accepted.
Formatting always includes the denominator. Handles are immutable, and
each successful parse or arithmetic operation returns a new owner.
Release it once with `numkit_rational_free`. Checked errors give a null
pointer. Null arithmetic operands give `NUMKIT_ERROR_INVALID`. A null
operand makes comparison unordered. Limit input sizes for untrusted data.

### Arbitrary precision decimals

`numkit_decimal` is opaque. `parse`, `clone` and every calculation return a
new value that the caller owns. They never return null, and a NaN from a
failed call must be released as well.

```c
numkit_decimal_result two = numkit_decimal_parse("2", 1);
numkit_decimal_result root = numkit_decimal_sqrt(two.value, 50, NUMKIT_ROUNDING_HALF_EVEN);
/* 1.4142135623730950488016887242096980785696718753769 */
numkit_decimal_free(root.value);
numkit_decimal_free(two.value);
```

- Arithmetic and parsing return the owned pointer in `value` alongside
  per-call `flags`. Copying the result struct copies the pointer. To obtain
  another independently owned handle use `numkit_decimal_clone`.
- `parse` keeps every digit. `round`, `add`, `sub`, `mul`, `div`, `fma`,
  `sqrt` and `quantize` round once to a precision from 1 to
  `NUMKIT_MAX_PRECISION` digits (the full unsigned 32-bit range on
  64-bit targets). On smaller targets the native indexing range also
  applies. Invalid precisions are handled like an unknown rounding mode.
  Use trusted precision values as some operations allocate for every digit.
- `rem` uses a truncated quotient. The math functions also accept
  precision and rounding mode. `exp` and `log` use the certified decimal
  kernels. For small `x`, use `expm1` and `log1p` to compute `exp(x) - 1`
  and `log(1 + x)` directly. Other functions include `pow`, `sin`, `cos`,
  `tan`, `atan`, `atan2(y, x)`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh` and
  `atanh`. Angles are in radians unless the name ends in `_u`.
- `sin_u`, `cos_u`, `tan_u`, `asin_u`, `acos_u`, `atan_u` and `atan2_u`
  accept a `uint64_t` giving the number of units per full turn.
  See [angle units](../../docs/math/half-turn.md#specifying-the-units-of-a-full-turn).
- `rem_near` uses a nearest-integer quotient with ties to even.
  `nth_root` and `recip_nth_root` accept unsigned 32-bit degrees.
  `compound` computes (1 + x) raised to a signed 32-bit power.
- `log2p1`, `log10p1`, `exp2m1` and `exp10m1` preserve small corrections.
  Other functions include `erf`, `erfc`, `digamma`, `ei`, `airy_ai` and
  `dilog` (the real part on either side of the branch cut). The integer
  order of `bessel_j` and `bessel_y` follows the argument. Each function
  has the domain and working limits of the corresponding Rust method.
- `gamma` handles nonintegers using the corresponding Rust limits.
  `log_gamma` returns ln|Γ(x)|; its `sign` field gives the sign of Γ(x),
  or zero for a NaN result.
- `zeta` uses [directed reflection](../../docs/math/riemann-zeta.md)
  for negative arguments outside the exact cases. It refines at increasing
  precision until the result and flags are decided. If the required
  workspace is unavailable, it can return a NaN with
  `NUMKIT_STATUS_INSUFFICIENT_STORAGE`. See the
  [MPFR adapter experiment](../mpfr/README.md) for a real consumer.
- Calculations never change their operands. A null operand reads as a quiet
  NaN and raises `NUMKIT_STATUS_INVALID_OPERATION`.
- Adjusted exponents reach ±999,999,999,999,999,999. There is no clamping
  and no setting for narrower limits.
- Memory use grows with the length of the input and the precision. Limit
  both for untrusted input. Rust aborts the process if an allocation fails.

## Panics

The adapter catches unwinding panics in arithmetic, parsing and formatting.
A caught panic returns a NaN with `NUMKIT_STATUS_INTERNAL`, a checked
`NUMKIT_ERROR_INTERNAL`, or length zero and an empty string if the buffer
has room. Rust's panic hook still runs. A panic in an unguarded function
such as comparison, classification or cloning aborts the process at the
boundary. Building with `panic = "abort"` turns every panic into an abort.

## Stability

This is version 0.1 and unpublished. Functions and layouts can still change,
so build your program with the header of the library it loads. The shared
library has no version in its name. Tests fix the numeric values of flags,
rounding modes, errors, classes and orders.

## Header

[cbindgen](https://github.com/mozilla/cbindgen) expands the macros in
[`src/`](src) and writes the header. The variable lets the stable compiler
do that. Add `--verify` to compare the committed file instead.

```sh
cargo install cbindgen --version 0.29.4 --locked
RUSTC_BOOTSTRAP=1 cbindgen --output include/numkit.h
```

## Verification

```sh
cargo test --locked --no-default-features
cargo test --locked
CC=clang CXX=clang++ cargo test --locked --release
cargo build --locked --release
python3 tests/bindings.py ../../target/release/libnumkit_capi.so
python3 tests/rational.py ../../target/release/libnumkit_capi.so
python3 tests/calls.py ../../target/release
NUMKIT_CAPI_RUNNER="valgrind -q --leak-check=full --error-exitcode=1" cargo test --locked
python3 -m pip install mpmath==1.3.0
python3 tests/c/vectors.py --check
```

[The tests](tests/c.rs) compile [C programs](tests/c) as C and C++ with
strict warnings and run them against both libraries Cargo built for the
test. This preserves the chosen target, profile and output directory. Set `CC`, `CXX`, `CFLAGS` and `NUMKIT_CAPI_RUNNER` as needed
for the target. The separate `cargo build` step places libraries at the
paths used by the Python scripts.

On x86-64 Linux, check the [i686 layouts](tests/c/layout.h) without
linking or running 32-bit code.

```sh
cc -m32 -ffreestanding -std=c11 -x c -Iinclude -fsyntax-only tests/c/layout.h
c++ -m32 -ffreestanding -std=c++17 -x c++ -Iinclude -fsyntax-only tests/c/layout.h
```

[A script](tests/c/vectors.py) generates the expected words, text and
conditions with Python's `decimal` module and its own BID encoder. They cover
all ten rounding modes, signed zeros, NaN payloads and both ends of the
exponent range. mpmath checks a few points of each elementary function and a
model on Python fractions checks fixed point. [Hand-written
checks](tests/c/abi.c) cover published numbers, known IEEE 754 encodings,
null pointers and invalid modes.

On Linux, [calls.py](tests/calls.py) derives typed wrappers from the
generated header, checks the export list with `nm`, then uses the GNU
linker's `--wrap` to record calls from the C executables. An exported
function that no passing test invoked fails the check. This measures
function coverage only. [rational.py](tests/rational.py) independently
checks exact values, reduction and overflow with Python's `Fraction`.
