# decimal64 from C

This standalone crate exports nine functions for BID decimal64. It builds
against numkit with default features disabled and uses Rust's standard library
in the adapter. It has no runtime dependency on a header generator. The ABI
is experimental. Use the [header](include/numkit_bid64.h) and the library
from the same revision. The `numkit_value_bid64_*` prefix distinguishes this
by-value interface from functions that receive pointers to status flags.

## Round a payment

```c
#include "numkit_bid64.h"
#include <stdio.h>

int main(void) {
    NumkitBid64Text input = { .bytes = "12.345" };
    NumkitBid64Result price = numkit_value_bid64_parse_exact(input);
    if (price.error != NUMKIT_VALUE_OK) return 1;
    NumkitBid64Result paid =
        numkit_value_bid64_quantize(price.bits, 2, NUMKIT_VALUE_ROUND_HALF_EVEN);
    if (paid.error != NUMKIT_VALUE_OK) return 1;
    if (paid.flags & NUMKIT_VALUE_STATUS_INVALID_OPERATION) return 1;
    NumkitBid64Text amount = numkit_value_bid64_format(paid.bits);
    puts((const char *)amount.bytes);  /* 12.34 */
    return 0;
}
```

## Contract

- Pass decimal64 as a `uint64_t` BID interchange word in host byte order.
  Keep the word intact when passing it between calls. A C `double` or an
  implementation using DPD for `_Decimal64` has a different encoding.
- All arguments and results pass by value. Initialize **all 64 bytes**
  of each text argument, including the bytes after the first zero. The
  initializer above zero-fills the remainder. Inputs can contain up to
  63 ASCII bytes before the required zero terminator. Output is zero-padded.
  Formatting preserves sign, stored exponent and NaN diagnostic. Redundant
  BID encodings round-trip through text as canonical words.
- Exact parsing requires an unchanged value and quantum. Rounded parsing
  accepts a `NUMKIT_VALUE_ROUND_*` code like arithmetic. Only use the result word
  when `error == NUMKIT_VALUE_OK`. An invalid mode, malformed input or failed exact
  conversion returns an error code and zero flags.
- Check `flags` after each successful call. Each bit reports a condition
  for that call only. For instance, rounding the sample sets both
  `NUMKIT_VALUE_STATUS_INEXACT` and `NUMKIT_VALUE_STATUS_ROUNDED`. Dividing one by zero
  returns infinity with `NUMKIT_VALUE_STATUS_DIVISION_BY_ZERO` and `NUMKIT_VALUE_OK`.
  Accepted modes and condition masks appear in the header.
- Addition, subtraction, multiplication and division take two words. Fused
  multiply-add takes three and rounds once. Quantization takes a signed
  scale, so `2` means hundredths and `-2` means hundreds.

## Build and verify

From this directory, build the shared and static libraries and run the
[caller](tests/caller.c) against both. The script targets native Linux and
has been exercised on x86-64. It requires Rust 1.94 or newer and a C11 compiler.

```sh
cargo install cbindgen --version '=0.29.4' --locked
cargo test --locked
tests/run.sh
```

The script builds in release mode, verifies the checked-in header using
cbindgen and checks field sizes, offsets, text boundaries, exceptional values
and rounding. To refresh the header after modifying the Rust interface, run

```sh
cbindgen --config cbindgen.toml --output include/numkit_bid64.h
```
