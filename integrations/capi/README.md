# numkit-capi

A C interface to the decimal types in numkit. This standalone package builds
a static and a shared library and ships the header
[`numkit.h`](include/numkit.h).

```c
#include <inttypes.h>
#include <stdio.h>
#include <string.h>

#include "numkit.h"

static numkit_bid64 read(const char *text, uint32_t *flags) {
    return numkit_bid64_parse(text, strlen(text), NUMKIT_ROUNDING_HALF_EVEN, flags);
}

int main(void) {
    uint32_t flags = 0;
    char text[NUMKIT_BID64_TEXT_SIZE];

    /* 19.99 * 1.0825, rounded once to cents. */
    numkit_bid64 total = numkit_bid64_mul(read("19.99", &flags), read("1.0825", &flags),
                                          NUMKIT_ROUNDING_HALF_EVEN, &flags);
    total = numkit_bid64_quantize(total, read("0.01", &flags), NUMKIT_ROUNDING_HALF_UP, &flags);
    numkit_bid64_format(total, text, sizeof text);
    printf("%s 0x%016" PRIx64 "\n", text, numkit_bid64_to_bits(total));
    printf("inexact: %d\n", (flags & NUMKIT_STATUS_INEXACT) != 0);

    /* Division by zero raises a flag and returns an infinity. */
    const uint32_t traps = NUMKIT_STATUS_DIVISION_BY_ZERO | NUMKIT_STATUS_INVALID_OPERATION;
    flags = 0;
    total = numkit_bid64_div(total, read("0", &flags), NUMKIT_ROUNDING_HALF_EVEN, &flags);
    if (flags & traps) {
        numkit_bid64_format(total, text, sizeof text);
        printf("trapped: %s\n", text);
    }
    return 0;
}
```

```text
21.64 0x3180000000000874
inexact: 1
trapped: Infinity
```

## Linking

`cargo build --release` writes `libnumkit_capi.a` and the shared library to
`target/release`. The file name of the shared library depends on the
platform.

```sh
cc -Iinclude example.c -Ltarget/release -lnumkit_capi -o example
cc -Iinclude example.c target/release/libnumkit_capi.a -lpthread -ldl -lm -o example
```

`cargo rustc --release --crate-type staticlib -- --print native-static-libs`
lists the system libraries that the static library needs on your platform.

## Interface

`numkit_bid32`, `numkit_bid64` and `numkit_bid128` are structs passed by
value. Each holds an IEEE 754 word in the binary integer encoding. The
128-bit word is two `uint64_t` halves with the low one first, since C has no
portable 128-bit integer.

| Functions | Result |
| --- | --- |
| `from_bits`, `to_bits` | The word unchanged. The struct members hold the same bits. |
| `parse`, `format` | Text with an explicit length. Parsing rounds once. |
| `add`, `sub`, `mul`, `div`, `fma`, `sqrt`, `quantize` | The value, with conditions added to `flags` |
| `cbrt`, `exp`, `exp2`, `expm1`, `log`, `log1p`, `log2`, `log10`, `log_base`, `pow`, `powr` | The same |
| `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2` in radians, `sinpi`, `cospi` in half turns | The same. `sincos` stores two values. |
| `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh` | The same |
| `compare`, `compare_signaling`, `total_order` | A `numkit_order`. A NaN is `NUMKIT_ORDER_UNORDERED` except in the total order. |
| `class`, `is_negative`, `is_canonical`, `canonical` | A `numkit_class`, a `bool` or a word |

- **Flags.** The library has no global or thread-local state. Functions add
  `NUMKIT_STATUS_*` bits to `*flags` and never clear any. Set the word to
  zero before the first call.
- **Traps.** Nothing interrupts a calculation. Keep a mask next to your
  flags and test `flags & traps` after one or more calls, as numkit does
  with `InterchangeContext::check`.
- **Rounding.** A mode is an `int32_t`. A number outside `numkit_rounding`
  gives a quiet NaN with `NUMKIT_STATUS_INVALID_CONTEXT` and
  `NUMKIT_STATUS_INVALID_OPERATION`.
- **Elementary functions** check their error bound against the rounding
  boundary. In the rare case that they cannot decide, they return a NaN with
  `NUMKIT_STATUS_INSUFFICIENT_STORAGE`. See the
  [guarantees](../../SUPPORT.md#directed-elementary-functions) in the
  reference.
- **Null pointers.** `flags` may always be null, which discards the
  conditions. The header states the rule for every other pointer.
- **Buffers.** `format` returns the length of the text without its
  terminator. If the text does not fit, the buffer receives an empty string
  instead of the first digits of a number. `NUMKIT_BID64_TEXT_SIZE` bytes
  hold every value of the type.

### Fixed point

`numkit_scaled128` holds a signed 128-bit coefficient in two 64-bit halves
and an `int32_t` scale chosen at run time. The value is
`coefficient * 10^(-scale)`. It is the `Scaled128` type of numkit.

```c
numkit_scaled128 share;
numkit_scaled128 amount = numkit_scaled128_new(10000, 2);
numkit_error error = numkit_scaled128_div_to(amount, numkit_scaled128_new(3, 0), 2,
                                             NUMKIT_ROUNDING_DOWN, &share);
/* NUMKIT_ERROR_NONE and 33.33 */
```

| Functions | Rounding |
| --- | --- |
| `add`, `sub`, `rem`, `neg` | Never |
| `mul_exact`, `div_exact`, `rescale_exact`, `parse_exact` | Returns `NUMKIT_ERROR_INEXACT` instead |
| `mul`, `div`, `parse` | Only if the digits do not fit |
| `div_to`, `mul_div_to`, `rescale` | Once, to the given scale |

These functions return a `numkit_error` and raise no flags. On error the
destination keeps its value. A null destination is an error. `compare` and
`format` work as above.

### Arbitrary precision

`numkit_decimal` is opaque. `parse`, `clone` and every calculation return a
new value that the caller owns. They never return null, and a NaN from a
failed call must be released as well.

```c
uint32_t flags = 0;
numkit_decimal *two = numkit_decimal_parse("2", 1, &flags);
numkit_decimal *root = numkit_decimal_sqrt(two, 50, NUMKIT_ROUNDING_HALF_EVEN, &flags);
/* 1.4142135623730950488016887242096980785696718753769 */
numkit_decimal_free(root);
numkit_decimal_free(two);
```

- `parse` keeps every digit. `round`, `add`, `sub`, `mul`, `div`, `fma`,
  `sqrt` and `quantize` round once to a precision from 1 to
  `NUMKIT_MAX_PRECISION` digits. Another precision is handled like an
  unknown rounding mode.
- Calculations never change their operands. A null operand reads as a quiet
  NaN and raises `NUMKIT_STATUS_INVALID_OPERATION`.
- Adjusted exponents reach ±999,999,999,999,999,999. There is no clamping
  and no setting for narrower limits.
- Memory use grows with the length of the input and the precision. Limit
  both for untrusted input. Rust aborts the process if an allocation fails.

## Panics

numkit reports errors as values. If a defect causes a panic, the library
catches it, so that a server or a language runtime survives. The call then
returns a NaN with `NUMKIT_STATUS_INTERNAL`, or `NUMKIT_ERROR_INTERNAL`, or
an empty string from `format`. Rust still prints the panic message to
standard error. Comparison, classification and bit access cannot report a
condition of this kind. There Rust aborts the process at the boundary.
Building with `panic = "abort"` turns every panic into an abort.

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
cargo test --locked
CC=clang CXX=clang++ cargo test --locked --release
NUMKIT_CAPI_RUNNER="valgrind -q --leak-check=full --error-exitcode=1" cargo test --locked
python3 -m pip install mpmath==1.3.0
python3 tests/c/vectors.py --check
```

[The tests](tests/c.rs) build both libraries, compile [C programs](tests/c)
as C and C++ with strict warnings and run them against each library. They
also run the example above and compare the exported symbols with the header.

[A script](tests/c/vectors.py) generates the expected words, text and
conditions with Python's `decimal` module and its own BID encoder. They cover
all ten rounding modes, signed zeros, NaN payloads and both ends of the
exponent range. mpmath checks a few points of each elementary function and a
model on Python fractions checks fixed point. [Hand-written
checks](tests/c/abi.c) cover published numbers, known IEEE 754 encodings,
null pointers and invalid modes.
