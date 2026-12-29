# Fixed scale with a growing coefficient

With `alloc`, [`BigFixed<S>`](../../crates/numkit/src/fixed/big.rs) stores a
signed integer n in units of 10^−S. A raw integer 123 means 1.23 at scale 2,
123 at scale 0 and 12,300 at scale −2. The scale is a signed 16-bit type
parameter. The implementation works without `std`.

The value uses the integer storage of `Decimal`. Magnitudes up to
`u128::MAX` fit inline. Larger coefficients use base-10¹⁹ words. The stored
exponent is always −S. There are no infinities or NaNs, and zero has
only one representation. Equality, ordering and hashing therefore agree
for every way of constructing a value at the same scale.

The separate [512-bit storage experiment](wide-storage.md) measures the
cost of reserving space for eight words in every row.

## Conversion

- `from_i128` and `from_raw` accept already scaled integers. The latter
  takes a `BigInt`. Calling `raw` converts the coefficient back to `BigInt`.
- `as_decimal` borrows the exact value. `Decimal::from` consumes it.
  `BigFixed::try_from(&decimal)` requires an exact numerical fit.
  `round_from` takes an explicit rounding mode.
- Widen `Fixed32` through `Fixed256` with `BigFixed::from` at the same scale.
  Convert back with `Fixed64::<S>::try_from(&value)` or another fixed width.
  Both scale and range must fit exactly.
- Parsing via `FromStr` or `parse_exact` allows redundant trailing zeros.
  `parse_quantum` also requires the original exponent and sign of zero.
  `parse_round` permits an explicit rounding mode. The default display
  prints the fixed-point expansion.

## Arithmetic

Addition and subtraction are exact at a common scale. To change scale
use `rescale_exact` or `checked_rescale`. Multiplication and division have
same-scale exact and rounded methods. Use `checked_mul_to` and
`checked_div_to` for operands at different scales or to choose the output
scale independently.

Given raw integers a and b at scales S and B, respectively, the raw results
at scale T before rounding are

    product   = a × b × 10^(T − S − B)
    quotient  = (a / b) × 10^(T + B − S)

The product uses the full integer intermediate. Division computes the
integer quotient and remainder at the requested scale. Both round once.
For instance, multiplying 3.23 by 0.14 gives 0.4522. With ties to even,
the result at scale 1 is 0.5. An intermediate rounding to 0.45 would
change the answer to 0.4.

## Limits

Every stored coefficient may have up to `MAX_PRECISION` digits. The
scale determines how many of these are fractional. A short decimal
literal with a positive exponent can require millions of digits on
conversion. Limit input length and exponents for untrusted data.

A product may need as many digits as the two inputs combined. The method
rejects a product before multiplying when even its minimum digit count
would overflow the output scale. The final range check also catches
rounding carries. Exact conversions reject discarded nonzero digits with
`Inexact`. Excessive growth gives `Range` and division by zero gives
`DivisionByZero`.

The [tests](../../crates/numkit/tests/big_fixed.rs) cover the full signed
scale span, large products and cancellation, coefficient limits and
comparison with bounded decimal kernels. The prototype exposes checked
methods. Arithmetic operators, the decimal trait suite and adapters are
outside its current scope.
