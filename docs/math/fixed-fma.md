# Fused fixed-point products with context flags

[`InterchangeContext::fixed_fma`](../../crates/numkit/src/fixed/context.rs)
computes `x * y + z` for three values of the same signed `DecimalFixed`
type. It rounds once in the context's direction. The exact value of
`1.25 × 0.50 + 0.01` is 0.635, which rounds half-even to 0.64 at the
cent scale. Rounding the product first would give 0.62 + 0.01 = 0.63.

`fixed_mul_add_mul` and `fixed_mul_sub_mul` compute `x * y + z * w` and
`x * y - z * w` for four values of the same type. Both products remain
exact until they are combined. Two half-cent products therefore sum
to one cent even when rounding each separately would give zero.

Only the final result has to fit. For `Fixed32<0>`, twice the largest
positive value plus its negative gives that largest value without
overflow. A result out of range after rounding raises `OVERFLOW` and
returns `ConversionError::Range`. The [context](fixed-products.md)
records conditions before checking traps.

## Scale and zero

The preferred scale is the finer of the two term scales, even when
one or both terms are zero. Each product scale is the sum of its
factor scales. Scale arithmetic uses `i64` throughout alignment.
The declared-scale types use their declared scale. Runtime types
start at the preferred scale subject to the format limits. If the
rounded coefficient would overflow, fitting tries a coarser scale
from the original sum.

An exact nonzero result at a coarser scale raises `ROUNDED`.
A numerical change raises both `ROUNDED` and `INEXACT`.
Exact zero is quiet even if its scale has to change. For example,
multiplying 1.00 by 2.00 and adding −1.00 at a declared scale of 2
gives 1.00 and raises only `ROUNDED`. Adding −2.00 instead gives 0.00
with no new conditions.

`DotNetDecimal` follows its fused operation's signed-zero rule. The
product sign is the exclusive or of the factor signs. Subtraction
flips the right product sign before combining terms. Two zeros of
the same sign keep that sign. Exact cancellation of opposite signs
gives negative zero only under `Floor`. A negative nonzero sum that
rounds to zero keeps its negative sign.

## How much alignment suffices

Each [product](../../crates/numkit/src/fixed/products.rs) has magnitude
at most 2^510 and therefore at most 154 decimal digits. The second
term can be another such product or an addend of at most 77 digits.
The [alignment kernel](../../crates/numkit/src/fixed/scaled256.rs) keeps
157 leading positions plus room for a carry in nine 64-bit limbs.
When both magnitudes fit in 256 bits, each has at most 78 digits and
the [shorter window](../../crates/numkit/src/bounded/terms.rs) keeps
81 positions.

Let h be the greater leading decimal exponent of the nonzero terms,
D the digit bound (154 or 78), and W = D + 3 the window width.
The leading term fits exactly. If the other term loses a nonzero
digit, its lowest exponent is at most h − W and its leading exponent
is at most h − W + D − 1 = h − 4. Its magnitude is below 10^(h − 3).
Subtraction can then lose at most one leading digit. At least W − 1
positions remain, more than the 77 digits any destination can store.
Closer cancellation is exact in the window.

A discarded fraction in subtraction borrows one unit at the bottom
of the window and leaves a strictly positive fraction. A sticky bit
records the presence of this fraction. The wide window can contain
up to 158 digits with the carry. When the integer exceeds 512 bits,
it has at least 155 digits. Dropping four digits then leaves 151 to
154 digits, and any nonzero remainder also sets the sticky bit.

Thus whenever the sticky bit is set, there are enough extra digits
to distinguish a midpoint from values on either side and the exact
sum cannot fit. Otherwise the retained value is exact. Compare it to
the stored result and check the original preferred scale separately,
since alignment can discard only zeros. Neither the accumulator size
nor the work to align the terms grows with an unbounded scale gap.

Two products can require all 155 decimal positions in a 512-bit
comparison even when their sum is exact in the destination. Let M
be the maximum scale of `Scaled256`. At scale M + 154, a coefficient
of 10^152 plus another of 99 × 10^150 shifted left by two decimal
places gives 10^154. The sum fits as a single unit at scale M, so
discarding 154 zeros raises only `ROUNDED`.

## Verification

The [tests](../../crates/numkit/tests/fixed_context_fma.rs) use exact
integer expectations for fractions 49/100, 50/100 and 51/100 on both
sides of zero in all eleven formats and ten rounding modes for all
three operations. They also check a 78-digit product near a tie,
cancellation to one unit after a 152-digit product, extreme scales,
signed zeros, coefficient limits, and repeated traps. A separate
[allocation probe](../../crates/numkit/tests/workspace.rs) exercises
wide cancellation and a distant addend.

```sh
cargo test --locked -p numkit --no-default-features --test fixed_context_fma
cargo test --locked -p numkit --features alloc --test workspace fixed_fma_allocates_nothing
```
