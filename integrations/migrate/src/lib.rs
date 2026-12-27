//! Exact decimal migration without text or floating-point intermediates.
//!
//! Enable `rust_decimal` for the 96-bit pair, `bigdecimal` for arbitrary
//! coefficients or both. The second feature enables numkit allocation.
#![no_std]

#[cfg(any(feature = "rust_decimal", feature = "bigdecimal"))]
use numkit::ConversionError;
#[cfg(feature = "rust_decimal")]
use numkit::DotNetDecimal;
#[cfg(feature = "bigdecimal")]
use numkit::{BigUint, Decimal, MAX_EXPONENT, MAX_PRECISION};

/// Copy a rust_decimal value, including the sign of zero and trailing zeros.
///
/// # Errors
///
/// Rejects an invalid source scale.
#[cfg(feature = "rust_decimal")]
pub fn from_rust_decimal(value: rust_decimal::Decimal) -> Result<DotNetDecimal, ConversionError> {
    DotNetDecimal::new(
        value.is_sign_negative(),
        value.mantissa().unsigned_abs(),
        u8::try_from(value.scale()).map_err(|_| ConversionError::Range)?,
    )
}

/// Copy the three coefficient words, scale and sign into rust_decimal.
///
/// ```
/// use numkit::DotNetDecimal;
/// use numkit_migrate::{from_rust_decimal, to_rust_decimal};
/// let value = DotNetDecimal::new(true, 0, 28)?;
/// let other = to_rust_decimal(value);
/// assert!(other.is_sign_negative());
/// assert_eq!(from_rust_decimal(other)?.to_bits(), value.to_bits());
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[cfg(feature = "rust_decimal")]
pub fn to_rust_decimal(value: DotNetDecimal) -> rust_decimal::Decimal {
    let [lo, mid, hi, _] = value.to_bits();
    // from_parts normalizes negative zero. Set the sign after construction.
    let mut out = rust_decimal::Decimal::from_parts(lo, mid, hi, false, u32::from(value.scale()));
    out.set_sign_negative(value.is_sign_negative());
    out
}

/// Import a BigDecimal with its full coefficient and scale.
///
/// # Errors
///
/// Rejects any scale whose negation is outside the stored decimal exponent
/// range, even for zero. The scale is checked before copying the coefficient.
#[cfg(feature = "bigdecimal")]
pub fn from_bigdecimal(value: &bigdecimal::BigDecimal) -> Result<Decimal, ConversionError> {
    let (digits, scale) = value.as_bigint_and_scale();
    if scale.unsigned_abs() > (MAX_EXPONENT + MAX_PRECISION as i64) as u64 {
        return Err(ConversionError::Range);
    }
    // bigdecimal and numkit use different versions of num-bigint.
    let (sign, bytes) = digits.to_bytes_le();
    Decimal::from_parts(
        sign == bigdecimal::num_bigint::Sign::Minus,
        BigUint::from_bytes_le(&bytes),
        -scale,
    )
}

/// Export a finite decimal without changing its scale.
///
/// ```
/// use numkit::Decimal;
/// use numkit_migrate::{from_bigdecimal, to_bigdecimal};
/// let value = Decimal::new(-1200, 3);
/// let other = to_bigdecimal(&value)?;
/// assert_eq!(other.fractional_digit_count(), 3);
/// assert!(from_bigdecimal(&other)?.total_cmp(&value).is_eq());
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// # Errors
///
/// Returns [ConversionError::NonFinite] for infinities and NaNs. BigDecimal
/// cannot encode a negative zero, so it yields [ConversionError::Inexact].
#[cfg(feature = "bigdecimal")]
pub fn to_bigdecimal(value: &Decimal) -> Result<bigdecimal::BigDecimal, ConversionError> {
    use bigdecimal::num_bigint::{BigInt, Sign};
    if !value.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if value.is_zero() && value.is_sign_negative() {
        return Err(ConversionError::Inexact);
    }
    let sign = if value.is_sign_negative() {
        Sign::Minus
    } else {
        Sign::Plus
    };
    let digits = BigInt::from_bytes_le(sign, &value.coefficient().to_bytes_le());
    Ok(bigdecimal::BigDecimal::new(digits, value.scale()))
}
