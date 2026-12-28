//! Exact SQL Server DECIMAL and NUMERIC values for Tiberius.
//!
//! ```
//! use numkit::{Decimal, Fixed64};
//! use numkit_tiberius::SqlDecimal;
//! use tiberius::Query;
//!
//! type Amount = SqlDecimal<10, 2>;
//! let x = Amount::new(&Fixed64::<3>::from_raw(-12340))?;
//! assert_eq!(x.to_decimal(), Decimal::new(-1234, 2));
//! let mut query = Query::new("SELECT CAST(@P1 AS decimal(10,2)), CAST(@P2 AS decimal(10,2))");
//! query.bind(x);
//! query.bind(Amount::parameter(None)?);
//! # Ok::<(), numkit::ConversionError>(())
//! ```
//!
//! Match the declared precision and scale to the destination column.
//! Use an explicit SQL cast when the parameter type matters. Tiberius
//! infers precision from each individual value. At scale 38 this adapter
//! binds fixed-point text to avoid Tiberius inferring precision 39.
#![forbid(unsafe_code)]

use std::fmt;

use numkit::{ConversionError, Decimal, DecimalOperand, Fixed128};
use tiberius::{ColumnData, FromSql, FromSqlOwned, IntoSql, ToSql, error::Error, numeric::Numeric};

/// A signed SQL Server decimal with precision 1–38 and scale 0–P.
///
/// Use [`Self::parameter`] for nullable parameters. Reading a numeric
/// column with `Row::try_get` yields `Option<Self>`. Column values with
/// a different scale are accepted only if the conversion is exact.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct SqlDecimal<const P: i16, const S: i16>(Fixed128<S>);

impl<const P: i16, const S: i16> SqlDecimal<P, S> {
    fn validate() -> Result<(), ConversionError> {
        if !(1..=38).contains(&P) || !(0..=P).contains(&S) {
            return Err(ConversionError::Invalid);
        }
        Ok(())
    }

    /// Convert exactly, collapsing both signs of zero to the same coefficient.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision or scale, nonfinite operands, lost nonzero
    /// digits and coefficients that require more than P digits.
    pub fn new(value: &impl DecimalOperand) -> Result<Self, ConversionError> {
        Self::validate()?;
        let fixed = Fixed128::try_from(value.as_decimal().as_ref())?;
        if fixed.raw().unsigned_abs() >= 10_u128.pow(P as u32) {
            return Err(ConversionError::Range);
        }
        Ok(Self(fixed))
    }

    /// Return the exact fixed-point value at scale S.
    pub const fn into_fixed(self) -> Fixed128<S> {
        self.0
    }

    /// Return the exact decimal with exponent −S.
    pub fn to_decimal(self) -> Decimal {
        self.0.into()
    }

    /// Encode a nullable query parameter for `Query::bind` or `Client::query`.
    /// Use `CAST(@P1 AS decimal(38,38))` at scale 38 to convert the bound
    /// fixed-point string to the intended SQL numeric type.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision or scale even for SQL NULL.
    pub fn parameter(value: Option<Self>) -> Result<ColumnData<'static>, ConversionError> {
        Self::validate()?;
        Ok(match value {
            Some(x) => x.encode(),
            None if S == 38 => ColumnData::String(None),
            None => ColumnData::Numeric(None),
        })
    }

    fn encode(self) -> ColumnData<'static> {
        // Tiberius 0.13 uses 1 + scale digits for values below one.
        // All legal scale-38 values would bind as invalid numeric(39,38).
        if S == 38 {
            ColumnData::String(Some(self.to_string().into()))
        } else {
            ColumnData::Numeric(Some(Numeric::new_with_scale(self.0.raw(), S as u8)))
        }
    }
}

impl<const P: i16, const S: i16> fmt::Display for SqlDecimal<P, S> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

impl<const P: i16, const S: i16> TryFrom<Numeric> for SqlDecimal<P, S> {
    type Error = ConversionError;

    /// Check the source coefficient before any rescaling. The driver type
    /// can contain 39 digits even though SQL Server permits only 38.
    fn try_from(value: Numeric) -> Result<Self, Self::Error> {
        if value.scale() > 38 || value.value().unsigned_abs() >= 10_u128.pow(38) {
            return Err(ConversionError::Range);
        }
        Self::new(&Decimal::new(value.value(), i32::from(value.scale())))
    }
}

impl<const P: i16, const S: i16> ToSql for SqlDecimal<P, S> {
    fn to_sql(&self) -> ColumnData<'_> {
        self.encode()
    }
}

impl<'a, const P: i16, const S: i16> IntoSql<'a> for SqlDecimal<P, S> {
    fn into_sql(self) -> ColumnData<'a> {
        self.encode()
    }
}

impl<'a, const P: i16, const S: i16> FromSql<'a> for SqlDecimal<P, S> {
    fn from_sql(data: &'a ColumnData<'static>) -> tiberius::Result<Option<Self>> {
        let value = Numeric::from_sql(data)?;
        Self::validate()
            .and_then(|()| value.map(Self::try_from).transpose())
            .map_err(|e| {
                Error::Conversion(format!("decimal({P},{S}) conversion failed ({e})").into())
            })
    }
}

impl<const P: i16, const S: i16> FromSqlOwned for SqlDecimal<P, S> {
    fn from_sql_owned(data: ColumnData<'static>) -> tiberius::Result<Option<Self>> {
        Self::from_sql(&data)
    }
}
