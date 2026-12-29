# Fixed-point addition and subtraction with context flags

[`InterchangeContext::fixed_add` and `fixed_sub`](../../crates/numkit/src/fixed/context.rs)
accept two values of the same signed `DecimalFixed` type. For example,
adding 1.25 to 0.2 gives 1.45. Subtracting 1.25 from 1.250 gives 0.000.
Both preserve the finer input scale and raise no conditions.

The declared scales of `Fixed*` and `Numeric` leave no choice of output
scale. Runtime formats start from the finer input scale and reduce it
only as far as the coefficient limit requires. They round in the
context's direction. The exact-only `checked_add` and `checked_sub`
methods of `Compact64` and `Scaled*` retain their existing behavior.
`DotNetDecimal` returns positive zero for exact cancellation, including
a sum of two negative zeros.

| Outcome | New conditions |
| --- | --- |
| Exact zero or exact sum at the preferred scale | None |
| Exact nonzero sum at a coarser scale | `ROUNDED` |
| Numerical change | `ROUNDED` and `INEXACT` |
| Result out of range | `OVERFLOW` and a checked `ConversionError::Range` |

Even zero contributes its scale to the preferred scale. A finer zero
can force a large nonzero operand to discard trailing zeros. The
[context](fixed-products.md) records sticky conditions before checking
traps.

## Precision and cancellation

The [alignment kernel](../../crates/numkit/src/bounded/terms.rs) works
with magnitudes and signs, so subtraction never has to negate a
minimum signed coefficient in its storage type. Let h be the larger
leading decimal exponent. Each coefficient has at most 77 digits,
and the kernel keeps positions h through h − 80 when the input scales
span more than 81 positions.

If the alignment discards a nonzero digit, its operand's least
significant exponent is at most h − 81. Its leading exponent is at
most h − 81 + 76 = h − 5, so its magnitude is below 10^(h − 4).
Subtracting it from a magnitude of at least 10^h can lose at most
one leading digit. At least 80 positions remain for a result with at
most 77 stored digits. Closer cancellation is exact in the window.

When subtraction discards a fraction, the kernel borrows one unit
at the last retained position and marks the remaining positive
fraction with a sticky bit. Together the extra positions and this
bit distinguish all midpoint cases. A nonzero tail cannot be exact
in the result format. Otherwise, compare the retained exact sum with
the stored value and check the original preferred scale separately.
No intermediate grows with the gap between the input scales.

## Verification

The [tests](../../crates/numkit/tests/fixed_context_sums.rs) compare
signed rational sums with fractions 49/100, 50/100 and 51/100 across
all ten modes, both as sums and as differences. They also cover
carry across a power of ten, cancellation of 77-digit numbers,
coefficient and scale limits, directed rounding across extreme
scales, and repeated traps. An [allocation probe](../../crates/numkit/tests/workspace.rs)
checks cancellation and a gap from `i32::MIN` through `i32::MAX`.

```sh
cargo test --locked -p numkit --no-default-features --test fixed_context_sums
cargo test --locked -p numkit --features alloc --test workspace fixed_sums_allocate_nothing
```
