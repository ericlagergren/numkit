//! Exact ClickHouse Decimal(P,S) row fields.
//!
//! ```
//! use clickhouse::Row;
//! use numkit::{Decimal, Fixed64};
//! use numkit_clickhouse::ClickHouseDecimal;
//! use serde::{Deserialize, Serialize};
//!
//! #[derive(Row, Serialize, Deserialize)]
//! struct Entry {
//!     amount: Option<ClickHouseDecimal<12, 2>>,
//! }
//!
//! let amount = ClickHouseDecimal::new(&Fixed64::<3>::from_raw(-12340))?;
//! let row = Entry { amount: Some(amount) };
//! assert_eq!(row.amount.unwrap().to_decimal(), Decimal::new(-1234, 2));
//! # Ok::<(), numkit::ConversionError>(())
//! ```
//!
//! The wire value contains only the signed coefficient. Match the scale
//! and precision to the SQL schema even when client validation is enabled.
//! The official client validates the storage width for Decimal32/64/128.
//! Its 0.15.3 validator does not support Decimal256. For that width use
//! plain RowBinary only with a known, matching schema and field order.
#![forbid(unsafe_code)]

use std::{fmt, str::FromStr};

use numkit::{ConversionError, Decimal, DecimalOperand, Numeric, NumericPrecision};
use serde::{Deserialize, Deserializer, Serialize, Serializer, de::Error};

/// A ClickHouse `Decimal(P,S)` field with 1 ≤ P ≤ 76 and 0 ≤ S ≤ P.
///
/// ClickHouse selects its signed storage width from the declared precision.
/// Use precisions 9, 18, 38 and 76 for the explicit Decimal32, Decimal64,
/// Decimal128 and Decimal256 aliases respectively. Wrap a field in `Option`
/// for a nullable column.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct ClickHouseDecimal<const P: i16, const S: i16>(Numeric<P, S>)
where
    (): NumericPrecision<P>;

impl<const P: i16, const S: i16> ClickHouseDecimal<P, S>
where
    (): NumericPrecision<P>,
{
    fn validate() -> Result<(), ConversionError> {
        if !(0..=P).contains(&S) {
            return Err(ConversionError::Invalid);
        }
        Ok(())
    }

    /// Convert a finite numkit decimal operand exactly to the column scale.
    ///
    /// # Errors
    ///
    /// Rejects invalid scales, nonfinite inputs, coefficients requiring
    /// more than P digits and changes to the numeric value.
    pub fn new(value: &impl DecimalOperand) -> Result<Self, ConversionError> {
        Self::validate()?;
        Numeric::try_from(value.as_decimal().as_ref()).map(Self)
    }

    /// Extract the exact, precision-constrained numkit value.
    pub const fn into_numeric(self) -> Numeric<P, S> {
        self.0
    }

    /// Return the exact decimal at exponent −S.
    pub fn to_decimal(self) -> Decimal {
        self.0.into()
    }
}

impl<const P: i16, const S: i16> TryFrom<Numeric<P, S>> for ClickHouseDecimal<P, S>
where
    (): NumericPrecision<P>,
{
    type Error = ConversionError;

    fn try_from(value: Numeric<P, S>) -> Result<Self, Self::Error> {
        Self::validate()?;
        Ok(Self(value))
    }
}

impl<const P: i16, const S: i16> FromStr for ClickHouseDecimal<P, S>
where
    (): NumericPrecision<P>,
{
    type Err = ConversionError;

    fn from_str(text: &str) -> Result<Self, Self::Err> {
        Self::validate()?;
        Numeric::from_str(text).map(Self)
    }
}

impl<const P: i16, const S: i16> fmt::Display for ClickHouseDecimal<P, S>
where
    (): NumericPrecision<P>,
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

impl<const P: i16, const S: i16> Serialize for ClickHouseDecimal<P, S>
where
    (): NumericPrecision<P>,
{
    fn serialize<T: Serializer>(&self, serializer: T) -> Result<T::Ok, T::Error> {
        // In particular, a SQL bind must never interpolate an unscaled integer.
        if serializer.is_human_readable() {
            return serializer.serialize_str(&self.to_string());
        }
        // Numeric's decimal precision bound guarantees that dropping the
        // sign extension is lossless at each RowBinary width. Arrays serialize
        // as tuples of words, with no length prefix.
        let words @ [lo, hi, ..] = self.0.raw();
        match P {
            1..=9 => serializer.serialize_i32(lo as i32),
            10..=18 => serializer.serialize_i64(lo as i64),
            19..=38 => serializer.serialize_i128((i128::from(hi) << 64) | i128::from(lo)),
            _ => words.serialize(serializer),
        }
    }
}

impl<'de, const P: i16, const S: i16> Deserialize<'de> for ClickHouseDecimal<P, S>
where
    (): NumericPrecision<P>,
{
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        Self::validate().map_err(D::Error::custom)?;
        if deserializer.is_human_readable() {
            return String::deserialize(deserializer)?
                .parse()
                .map_err(D::Error::custom);
        }
        let value = match P {
            1..=9 => Numeric::from_i128(i32::deserialize(deserializer)?.into()),
            10..=18 => Numeric::from_i128(i64::deserialize(deserializer)?.into()),
            19..=38 => Numeric::from_i128(i128::deserialize(deserializer)?),
            _ => Numeric::from_raw(<[u64; 4]>::deserialize(deserializer)?),
        };
        value.map(Self).map_err(D::Error::custom)
    }
}
