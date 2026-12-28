//! Exact Oracle NUMBER(P,S) reads and checked parameter text.
//!
//! ```no_run
//! use numkit::Decimal;
//! use numkit_oracle::OracleNumber;
//! use oracle::Connection;
//!
//! type Money = OracleNumber<12, 2>;
//! # fn example(db: &Connection) -> Result<(), Box<dyn std::error::Error>> {
//! let x = Money::new(&Decimal::new(-12340, 3))?;
//! let row = db.query_row("SELECT CAST(:1 AS NUMBER(12,2)) FROM dual", &[&x])?;
//! let out: Option<Money> = row.get(0)?;
//! assert_eq!(out, Some(x));
//! # Ok(())
//! # }
//! ```
//!
//! Bind parameters as VARCHAR2 and explicitly cast them to the intended
//! NUMBER type in SQL. The parameter contains a signed integer coefficient
//! and a power of ten, with no locale-dependent separator. Reads consume
//! the driver's native NUMBER text or exact integer representation.
#![forbid(unsafe_code)]

use std::fmt;

use numkit::{ConversionError, Decimal, DecimalOperand, Fixed128};
use oracle::{
    Connection, Error, ErrorKind, SqlValue,
    sql_type::{FromSql, InnerValue, OracleType, ToSql, ToSqlNull},
};

// Optional minus sign, 38 coefficient digits, E and the exponent -127.
const PARAMETER_SIZE: u32 = 44;

/// A value exactly representable in Oracle NUMBER(P,S).
///
/// Precision is 1 through 38. Scale is −84 through 127 and may exceed
/// precision. Use `Option<Self>` for SQL NULL.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct OracleNumber<const P: i16, const S: i16>(Fixed128<S>);

impl<const P: i16, const S: i16> OracleNumber<P, S> {
    fn validate() -> Result<(), ConversionError> {
        if !(1..=38).contains(&P) || !(-84..=127).contains(&S) {
            return Err(ConversionError::Invalid);
        }
        Ok(())
    }

    /// Convert exactly. Trailing zeros may be removed. Both signs of
    /// zero produce a zero coefficient.
    ///
    /// # Errors
    ///
    /// Rejects invalid type parameters, nonfinite operands, loss of
    /// nonzero digits and coefficients requiring more than P digits.
    pub fn new(value: &impl DecimalOperand) -> Result<Self, ConversionError> {
        Self::validate()?;
        let fixed = Fixed128::<S>::try_from(value.as_decimal().as_ref())?;
        if fixed.raw().unsigned_abs() >= 10_u128.pow(P as u32) {
            return Err(ConversionError::Range);
        }
        Ok(Self(fixed))
    }

    /// Return the exact coefficient in units of 10^(-S).
    pub const fn into_fixed(self) -> Fixed128<S> {
        self.0
    }

    /// Recover the exact decimal at the declared scale.
    pub fn to_decimal(self) -> Decimal {
        self.0.into()
    }

    /// Return the parameter sent to a SQL `CAST(:1 AS NUMBER(P,S))`.
    /// The longest possible representation uses 44 ASCII bytes.
    pub fn parameter_text(self) -> String {
        format!("{}E{}", self.0.raw(), -S)
    }

    fn parameter_type() -> oracle::Result<OracleType> {
        Self::validate().map_err(conversion_error)?;
        Ok(OracleType::Varchar2(PARAMETER_SIZE))
    }
}

fn conversion_error(e: ConversionError) -> Error {
    let kind = match e {
        ConversionError::Range => ErrorKind::OutOfRange,
        _ => ErrorKind::InvalidTypeConversion,
    };
    Error::with_source(kind, e)
}

// ODPI-C expands NUMBER to a plain decimal string in a buffer of
// DPI_NUMBER_AS_TEXT_CHARS bytes. Do not accept free-form SQL text here.
fn read_number(text: &str) -> Result<Decimal, ConversionError> {
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    if text.len() > 172 {
        return Err(ConversionError::Range);
    }
    let body = text.strip_prefix('-').unwrap_or(text);
    let valid = match body.split_once('.') {
        Some((integer, fraction)) => digits(integer) && digits(fraction),
        None => digits(body),
    };
    if !valid {
        return Err(ConversionError::Invalid);
    }
    text.parse().map_err(|_| ConversionError::Invalid)
}

impl<const P: i16, const S: i16> TryFrom<InnerValue<'_>> for OracleNumber<P, S> {
    type Error = ConversionError;

    fn try_from(value: InnerValue<'_>) -> Result<Self, Self::Error> {
        match value {
            InnerValue::Number(text) => Self::new(&read_number(text)?),
            // The driver fetches small integral NUMBER columns as i64.
            InnerValue::Int64(n) => Self::new(&Decimal::from(n)),
            _ => Err(ConversionError::Invalid),
        }
    }
}

impl<const P: i16, const S: i16> FromSql for OracleNumber<P, S> {
    fn from_sql(value: &SqlValue<'_>) -> oracle::Result<Self> {
        let inner = value.as_inner_value()?;
        if !matches!(
            value.oracle_type()?,
            OracleType::Number(_, _) | OracleType::Int64
        ) {
            return Err(Error::new(
                ErrorKind::InvalidTypeConversion,
                "expected Oracle NUMBER",
            ));
        }
        Self::try_from(inner).map_err(conversion_error)
    }
}

impl<const P: i16, const S: i16> ToSqlNull for OracleNumber<P, S> {
    fn oratype_for_null(_: &Connection) -> oracle::Result<OracleType> {
        Self::parameter_type()
    }
}

impl<const P: i16, const S: i16> ToSql for OracleNumber<P, S> {
    fn oratype(&self, _: &Connection) -> oracle::Result<OracleType> {
        Self::parameter_type()
    }

    fn to_sql(&self, value: &mut SqlValue<'_>) -> oracle::Result<()> {
        // oracle 0.6.3 validates strings bound directly as NUMBER with a
        // u64 digit accumulator. Keep the 38-digit input on the text path.
        if !matches!(value.oracle_type()?, OracleType::Varchar2(_)) {
            return Err(Error::new(
                ErrorKind::InvalidTypeConversion,
                "expected VARCHAR2 parameter",
            ));
        }
        self.parameter_text().to_sql(value)
    }
}

impl<const P: i16, const S: i16> fmt::Display for OracleNumber<P, S> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

#[cfg(test)]
mod tests {
    use super::{ErrorKind, OracleNumber, OracleType};

    #[test]
    fn parameter_type_covers_every_checked_value() {
        assert_eq!(
            OracleNumber::<38, 127>::parameter_type().unwrap(),
            OracleType::Varchar2(44)
        );
        assert_eq!(
            OracleNumber::<1, -84>::parameter_type().unwrap(),
            OracleType::Varchar2(44)
        );
        let err = OracleNumber::<0, 0>::parameter_type().unwrap_err();
        assert_eq!(err.kind(), ErrorKind::InvalidTypeConversion);
    }
}
