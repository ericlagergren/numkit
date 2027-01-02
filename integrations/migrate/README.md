# numkit-migrate

This standalone adapter exchanges decimal and rational components with
numkit. Enable any combination of features. The default enables none.
No conversion passes through a binary float or a formatted string.

| Feature | Types | Exactness |
| --- | --- | --- |
| `rust_decimal` | `rust_decimal::Decimal` and `numkit::DotNetDecimal` | Both represent a 96-bit coefficient, scale 0 through 28 and a separate sign. The adapter preserves signed zero and trailing zeros. |
| `bigdecimal` | `bigdecimal::BigDecimal` and `numkit::Decimal` | Finite values within the destination exponent range retain their exact coefficient and scale. BigDecimal has no negative zero. |
| `num-rational` | `num_rational::BigRational` and `numkit::Rational` | Exact reduced fractions with a positive denominator. Zero becomes 0/1. |

## Fixed-width migration

`from_rust_decimal(value)` imports the mantissa, scale and explicit sign.
`to_rust_decimal(value)` copies the three coefficient words, then sets
the sign to preserve negative zeros even when the constructor normalizes
them. This path needs neither a standard library nor allocation.

## Arbitrary coefficients

The `bigdecimal` feature enables `numkit/alloc`. The two crates use
different versions of num-bigint. `from_bigdecimal(&value)` and
`to_bigdecimal(&value)` exchange unsigned little-endian magnitude bytes
and a sign, retaining the scale without expanding powers of ten.

The importer rejects a scale whose magnitude exceeds
`MAX_EXPONENT + Context::MAX_PRECISION`, even on zero. The exporter rejects NaNs
and infinities with `ConversionError::NonFinite` and negative zero with
`ConversionError::Inexact`. Applications that explicitly allow losing a
zero sign can pass a positive zero of the same scale instead.

## Arbitrary fractions

The `num-rational` feature enables `numkit/alloc` and works without `std`.
`from_num_rational(&value)` accepts unreduced pairs created by
`BigRational::new_raw`. It rejects a zero denominator with
`ConversionError::DivisionByZero` and moves any negative denominator sign
to the numerator. For example, 6/−8 becomes −3/4.

`to_num_rational(&value)` returns a `BigRational` directly. It reuses
the reduction guarantee of `Rational`. Both directions exchange base-2³²
magnitude digits between num-bigint 0.4 and 0.5 using public APIs.

## Verification

Run these commands from this directory.

```sh
cargo test --locked --features rust_decimal
cargo test --locked --features bigdecimal
cargo test --locked --features num-rational
cargo test --locked --all-features
```

[Word tests](tests/words.rs) check both signs and all 29 scales.
[Arbitrary-precision tests](tests/arbitrary.rs) cover 5,000-digit
coefficients, boundary exponents, sign and scale, and invalid inputs.
[Fraction tests](tests/ratios.rs) cover invalid raw pairs, sign changes,
large common factors and components exceeding 16,000 bits.
