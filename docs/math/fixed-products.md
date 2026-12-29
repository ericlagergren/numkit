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
scale minus divisor scale.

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
detect the loss of trailing zeros for both operations.

A coefficient magnitude fits in 256 bits, so the exact product fits
in eight 64-bit limbs. Keep the sum of exponents in an i64. A nonzero
product has at most 154 decimal digits. If a gap exceeds 153 places
the terms cannot be equal, otherwise the comparison only needs to
strip trailing zeros. No power of ten proportional to the runtime
scale is allocated.

## Verification

The [tests](../../crates/numkit/tests/fixed_context_products.rs) check
positive and negative midpoint ties in ten modes on all eleven formats,
including ties at the finest runtime scale. They also exercise a
wide exact product, extreme scale gaps, signed zero, repeated traps
and checked errors. The [allocation probe](../../crates/numkit/tests/workspace.rs)
runs with `alloc` enabled.

```sh
cargo test --locked -p numkit --no-default-features --test fixed_context_products --test runtime_status
cargo test --locked -p numkit --features alloc --test workspace fixed_products_allocate_nothing
```
