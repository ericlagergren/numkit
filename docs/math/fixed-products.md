# Fixed-point products and quotients with context flags

[`InterchangeContext::fixed_mul` and `fixed_div`](../../crates/numkit/src/fixed/context.rs)
accept two values of the same signed `DecimalFixed` type. This includes
all five widths of `Fixed*`, `Numeric`, `Compact64`, `Scaled96`,
`Scaled128`, `Scaled256` and `DotNetDecimal`. Runtime scales may differ.
As for [square roots](roots.md#square-roots-with-context-flags), use
`check` to inspect accumulated trapped conditions or `checked` to trap
only conditions raised within a block.

The existing directed kernels choose the result and its quantum
according to the context's rounding mode. A product prefers the sum
of the input scales. A quotient prefers their difference, dividend
scale minus divisor scale. `fixed_mul_div(x, y, d)` computes `x * y / d`
with one rounding, and prefers the scale of x plus the scale of y
minus the scale of d. For example, in cents, 0.05 × 0.50 / 0.20
rounds half-even to 0.12. Rounding the product first would give 0.10.
The product may exceed the destination's coefficient or scale limits.

| Outcome | New conditions |
| --- | --- |
| Exact zero or exact value at the preferred or finer scale | None |
| Exact nonzero value at a coarser scale | `ROUNDED` |
| Numerical change, including rounding to zero | `ROUNDED` and `INEXACT` |
| Rounded coefficient out of range | `OVERFLOW` |
| Nonzero divided by zero | `DIVISION_BY_ZERO` |
| Zero divided by zero | `DIVISION_UNDEFINED` and `INVALID_OPERATION` |

The last three cases return checked errors. Overflow gives
`ConversionError::Range`. Both zero-divisor cases give
`ConversionError::DivisionByZero`. A failed operation returns no
substitute value. No floating-point exponent conditions are applied.

## Exact comparison

For a product z, compare the exact product xy with z. For a quotient z,
compare x with the exact product zy, since x/y = z precisely when
x = zy for y ≠ 0. Keep the signs and decimal exponents of both terms.
For example, the quotient has a coarser quantum than preferred if
e_z > e_x − e_y, equivalently e_z + e_y > e_x. This lets the same
[comparison](../../crates/numkit/src/fixed/scaled/conditions.rs)
detect the loss of trailing zeros. For multiply-divide compare xy
with zd instead. Both are exact, including when the residual after
subtracting two very large magnitudes is a single unit.

A coefficient magnitude fits in 256 bits, so the exact product fits
in eight 64-bit limbs. Keep the sum of exponents in an i64. A nonzero
product has at most 154 decimal digits. If a gap exceeds 153 places
the terms cannot be equal, otherwise the comparison only needs to
strip trailing zeros. No power of ten proportional to the runtime
scale is allocated.

## Guarding the quotient

The [division kernel](../../crates/numkit/src/traits/integer.rs)
starts by dividing the full 512-bit product coefficient by the
nonzero divisor coefficient. Let A and B be the numbers of digits
in these positive coefficients. The divisor has at most 77 digits.
The zero numerator case is exact at the preferred scale.

For a nonzero numerator, append at most max(0, 78 + B − A) decimal
places by long division, stopping earlier on a zero remainder.
If the remainder is still nonzero, the retained magnitude is at
least 10^77 since the original coefficient ratio exceeds
10^(A − 1 − B). Every destination stores at most 77 digits.
The extra digit and sticky remainder therefore decide all midpoint
cases. When digits are appended, the retained quotient is less than
10^79. Each remainder grows by at most 19 digits before division,
so the scaled remainder is below 10^96. Neither bound depends on
the input scales. The sum and difference of three signed 32-bit
scales and up to 154 extra places fit in an `i64`.

An exact quotient drops only extra zeros introduced by the division.
The result format then applies its coefficient and scale limits.
`DotNetDecimal` also removes trailing zeros of rounded quotients down
to the preferred scale or the units place, whichever is finer. The
quotient sign includes all three input signs, even for zero.

## Exact remainder

`fixed_rem(x, y)` computes x − trunc(x/y) × y without requiring the
integer quotient to fit. For a nonzero divisor, the result is exact
at the finer input scale and raises no conditions in any rounding
mode. Its sign follows the dividend, including zero for `DotNetDecimal`.
The magnitude is no greater than that of the dividend and strictly
less than that of the divisor. At the finer scale, one of those two
bounds therefore guarantees a representable coefficient.

A zero divisor returns `ConversionError::DivisionByZero` and raises
`INVALID_OPERATION`. A zero dividend in that case also raises
`DIVISION_UNDEFINED`. These are the zero-divisor conditions of
`InterchangeContext::rem`.

The [tests](../../crates/numkit/tests/fixed_context_remainder.rs)
cover signs and traps on all eleven types, a quotient beyond the
format range and the largest possible gap between two stored scales.

## Verification

The [tests](../../crates/numkit/tests/fixed_context_products.rs) check
positive and negative midpoint ties in ten modes on all eleven formats,
including ties at the finest runtime scale. They also exercise a
wide exact product, extreme scale gaps, signed zero, repeated traps
and checked errors. The [allocation probe](../../crates/numkit/tests/workspace.rs)
runs with `alloc` enabled.

```sh
cargo test --locked -p numkit --no-default-features --test fixed_context_products --test fixed_context_remainder --test runtime_status
cargo test --locked -p numkit --features alloc --test workspace fixed_products_allocate_nothing
```
