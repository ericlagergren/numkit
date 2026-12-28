//! Native DuckDB DECIMAL parameters and columns.
//!
//! ```
//! use duckdb::Connection;
//! use numkit::Decimal;
//! use numkit_duckdb::DuckDecimal;
//!
//! type Price = DuckDecimal<12, 2>;
//! let db = Connection::open_in_memory()?;
//! let value = Price::new(&Decimal::new(12340, 3))?;
//! let out: Price = db.query_row("SELECT ?", [value], |row| row.get(0))?;
//! assert_eq!(out.to_string(), "12.34");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Use `Option<DuckDecimal<W,S>>` for nullable columns. Reads require the
//! exact declared width and scale. An explicit cast in SQL may change a
//! value before the adapter sees it.
#![forbid(unsafe_code)]

use std::fmt;

use duckdb::{
    ToSql,
    types::{Decimal as Native, FromSql, FromSqlError, FromSqlResult, ToSqlOutput, ValueRef},
};
use numkit::{Context, ConversionError, Decimal, DecimalOperand, Fixed128, Rounding, Status};

/// A DuckDB `DECIMAL(W,S)` value with width 1–38 and scale 0–W.
///
/// [`Self::new`] is exact. To allow rounding at the column scale and
/// inspect its conditions, use [`Self::round_from`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct DuckDecimal<const W: i16, const S: i16>(Native);

impl<const W: i16, const S: i16> DuckDecimal<W, S> {
    fn validate() -> Result<(), ConversionError> {
        if !(1..=38).contains(&W) || !(0..=W).contains(&S) {
            return Err(ConversionError::Invalid);
        }
        Ok(())
    }

    /// Convert exactly at the declared scale. Discarding redundant
    /// fractional zeros is allowed. Either sign of zero becomes positive.
    ///
    /// # Errors
    ///
    /// Rejects invalid metadata, nonfinite values, nonzero discarded
    /// digits and coefficients outside the declared width.
    pub fn new(value: &impl DecimalOperand) -> Result<Self, ConversionError> {
        Self::validate()?;
        let x = Fixed128::<S>::try_from(value.as_decimal().as_ref())?;
        Native::new(W as u8, S as u8, x.raw())
            .map(Self)
            .map_err(|_| ConversionError::Range)
    }

    /// Round once at scale S and report per-conversion numkit flags.
    ///
    /// # Errors
    ///
    /// Rejects invalid metadata, nonfinite values and overflow, including
    /// a rounding carry past the declared width.
    pub fn round_from(
        value: &impl DecimalOperand,
        mode: Rounding,
    ) -> Result<(Self, Status), ConversionError> {
        Self::validate()?;
        let x = value.as_decimal();
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        let mut ctx = Context::new(W as usize)
            .map_err(|_| ConversionError::Invalid)?
            .with_rounding(mode);
        let rounded = ctx.quantize(&x, i64::from(S));
        if !rounded.is_finite() {
            return Err(ConversionError::Range);
        }
        Ok((Self::new(&rounded)?, ctx.status()))
    }

    /// Return the driver's native decimal, including width and scale.
    pub const fn into_native(self) -> Native {
        self.0
    }

    /// Return the exact signed coefficient in units of 10^(-S).
    pub const fn into_fixed(self) -> Fixed128<S> {
        Fixed128::from_raw(self.0.value())
    }

    /// Return the exact decimal with exponent −S.
    pub fn to_decimal(self) -> Decimal {
        self.into_fixed().into()
    }
}

impl<const W: i16, const S: i16> TryFrom<Native> for DuckDecimal<W, S> {
    type Error = ConversionError;

    fn try_from(x: Native) -> Result<Self, Self::Error> {
        Self::validate()?;
        if i16::from(x.width()) != W || i16::from(x.scale()) != S {
            return Err(ConversionError::Invalid);
        }
        Native::new(x.width(), x.scale(), x.value())
            .map(Self)
            .map_err(|_| ConversionError::Range)
    }
}

impl<const W: i16, const S: i16> fmt::Display for DuckDecimal<W, S> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

impl<const W: i16, const S: i16> ToSql for DuckDecimal<W, S> {
    fn to_sql(&self) -> duckdb::Result<ToSqlOutput<'_>> {
        self.0.to_sql()
    }
}

impl<const W: i16, const S: i16> FromSql for DuckDecimal<W, S> {
    fn column_result(value: ValueRef<'_>) -> FromSqlResult<Self> {
        // The driver's generic Decimal decoder also accepts integers, dates
        // and times. Only DECIMAL values carry the required column metadata.
        let ValueRef::Decimal(x) = value else {
            return Err(FromSqlError::InvalidType);
        };
        Self::try_from(x).map_err(|e| FromSqlError::Other(Box::new(e)))
    }
}
