# Fixed-point scaling and rounding with context flags

These [`InterchangeContext` methods](../../crates/numkit/src/fixed/context.rs)
use the same [rounding rules](../../crates/numkit/src/traits/round.rs)
as the checked fixed-point types. The context supplies the rounding
mode and accumulates status. All eleven signed `DecimalFixed` formats
work without an allocator.

| Operation | Exact target |
| --- | --- |
| `fixed_scaleb(x, power)` | x × 10^power, with preferred scale `x.scale() - power` |
| `fixed_quantize(x, scale)` | A multiple of 10^−scale |
| `fixed_round_to_int(x)` | A whole number, retaining an already nonpositive scale |

Scaling by a power of ten changes the value. Quantizing changes the
requested precision. For example, from 1.20 in `Fixed32<2>`, scaling
by −1 gives 0.12. Quantizing to tenths gives 1.20 because the type
stores cents. Both operations discard a zero and raise only `ROUNDED`.

## How the format affects the result

* `Fixed*` and `Numeric` always retain their declared scale. A coarser
  requested quantum first removes places and then restores the
  storage scale exactly. The restored coefficient must still fit.
* `Scaled*` and `Compact64` store the requested quantization scale.
  Reject a request outside the supported range even for zero.
* `DotNetDecimal` can round to tens or larger multiples while keeping a
  nonnegative scale. Requests beyond 28 fractional places are capped
  at 28. Exact expansion stops when the coefficient limit requires it.
  A negative value rounded to zero retains its sign.

## Conditions

A numerical change due to rounding raises `INEXACT` and `ROUNDED`.
If a nonzero input loses only trailing zeros, raise `ROUNDED` alone.
An exact zero stays quiet, even if its scale or sign representation
changes. Adding zeros without losing any digits is also quiet.

For scaling, shift the exponent in an `i64` before comparing the exact
value with the stored result. For quantization, compare the requested
scale with the input scale as well as comparing values. This detects
zero digits that a declared scale restores during storage. Comparing
scales directly avoids negating the minimum `i64` request.

Both an unsupported scale and an unrepresentable coefficient return
`ConversionError::Range`. On this error, try the requested quantization
on zero. If the format cannot quantize even zero at that scale, raise
`INVALID_OPERATION`. Otherwise raise `OVERFLOW` for the coefficient.
No floating-point exponent conditions are raised.

## Verification

An [integer reference](../../crates/numkit/tests/fixed_context_round.rs)
uses the quotient and remainder of division by 100 to predict the
result and flags of all three operations. It covers both signs, ten
modes and the eleven formats, including zeros, ties and carry into a
new digit. Additional tests exercise extreme scales and powers, signed
zero, coefficient limits, repeated traps and
[heap allocations](../../crates/numkit/tests/workspace.rs).

```sh
cargo test --locked -p numkit --no-default-features --test fixed_context_round
cargo test --locked -p numkit --features alloc --test workspace fixed_rounding_allocates_nothing
```
