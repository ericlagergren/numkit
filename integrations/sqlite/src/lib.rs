//! Exact numkit decimals in SQLite TEXT columns.
//!
//! Bind a [`SqliteDecimal`] to a column declared `TEXT`. A `DECIMAL` or
//! `NUMERIC` column can convert numeric strings to integers or binary
//! floats before the adapter sees them. Both drivers reject other storage
//! classes. Use `Option<SqliteDecimal>` for SQL NULL.
//!
//! ```
//! use numkit_sqlite::SqliteDecimal;
//! let value: SqliteDecimal = "-0.000".parse()?;
//! assert_eq!(value.to_string(), "-0.000");
//! assert!(value.as_decimal().is_sign_negative());
//! # Ok::<(), numkit::ConversionError>(())
//! ```
#![forbid(unsafe_code)]

use std::{fmt, str::FromStr};

use numkit::{ConversionError, Decimal, DecimalOperand, MAX_EXPONENT, MAX_PRECISION};

/// A decimal stored as exact text. Retains trailing zeros, the sign of
/// zero, infinities and signed quiet or signaling NaNs with their payloads.
/// Enable `rusqlite`, `sqlx`, or both to use the corresponding driver.
#[derive(Debug, Clone, PartialEq)]
pub struct SqliteDecimal(Decimal);

impl SqliteDecimal {
    /// Convert a decimal operand without intermediate rounding.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] when the coefficient, payload or
    /// exponent would exceed the decimal parser's limits.
    pub fn new(value: &impl DecimalOperand) -> Result<Self, ConversionError> {
        Self::try_from(value.as_decimal().into_owned())
    }

    /// Borrow the stored decimal.
    pub fn as_decimal(&self) -> &Decimal {
        &self.0
    }

    /// Take the stored decimal without cloning it.
    pub fn into_decimal(self) -> Decimal {
        self.0
    }
}

impl TryFrom<Decimal> for SqliteDecimal {
    type Error = ConversionError;

    fn try_from(value: Decimal) -> Result<Self, Self::Error> {
        if value.precision() > MAX_PRECISION
            || value.exponent().unsigned_abs() > (MAX_EXPONENT + MAX_PRECISION as i64) as u64
        {
            return Err(ConversionError::Range);
        }
        Ok(Self(value))
    }
}

impl FromStr for SqliteDecimal {
    type Err = ConversionError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        // Leave room for the sign, decimal point, exponent or NaN tag.
        if s.len() > MAX_PRECISION + 32 {
            return Err(ConversionError::Range);
        }
        Self::try_from(s.parse::<Decimal>().map_err(|_| ConversionError::Invalid)?)
    }
}

impl fmt::Display for SqliteDecimal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

#[cfg(feature = "rusqlite")]
mod rusqlite_impl {
    use rusqlite::types::{FromSql, FromSqlError, FromSqlResult, ToSql, ToSqlOutput, ValueRef};

    use super::SqliteDecimal;

    impl ToSql for SqliteDecimal {
        fn to_sql(&self) -> rusqlite::Result<ToSqlOutput<'_>> {
            Ok(ToSqlOutput::from(self.to_string()))
        }
    }

    impl FromSql for SqliteDecimal {
        fn column_result(value: ValueRef<'_>) -> FromSqlResult<Self> {
            value
                .as_str()?
                .parse()
                .map_err(|e| FromSqlError::Other(Box::new(e)))
        }
    }
}

#[cfg(feature = "sqlx")]
mod sqlx_impl {
    use sqlx::{
        Decode, Encode, Sqlite, Type, ValueRef,
        encode::IsNull,
        error::BoxDynError,
        sqlite::{SqliteArgumentsBuffer, SqliteTypeInfo, SqliteValueRef},
    };

    use super::SqliteDecimal;

    impl Type<Sqlite> for SqliteDecimal {
        fn type_info() -> SqliteTypeInfo {
            <String as Type<Sqlite>>::type_info()
        }
    }

    impl Encode<'_, Sqlite> for SqliteDecimal {
        fn encode_by_ref(&self, buf: &mut SqliteArgumentsBuffer) -> Result<IsNull, BoxDynError> {
            <String as Encode<Sqlite>>::encode(self.to_string(), buf)
        }
    }

    impl<'r> Decode<'r, Sqlite> for SqliteDecimal {
        fn decode(value: SqliteValueRef<'r>) -> Result<Self, BoxDynError> {
            // Enforce TEXT even for direct Decode and unchecked row reads.
            if value.is_null() || *value.type_info() != Self::type_info() {
                return Err("expected SQLite TEXT for a numkit decimal".into());
            }
            Ok(<&str as Decode<Sqlite>>::decode(value)?.parse()?)
        }
    }
}
