//! Exact MySQL DECIMAL columns for SQLx and Diesel.
//!
//! Choose precision and scale to match the column, including trailing zeros.
//! ```
//! use numkit::Decimal;
//! use numkit_mysql::MysqlDecimal;
//!
//! type Amount = MysqlDecimal<8, 2>;
//! let amount = Amount::new(&Decimal::new(1230, 3))?;
//! assert_eq!(amount.to_string(), "1.23");
//! assert!(Amount::new(&Decimal::new(1234, 3)).is_err());
//! # Ok::<(), numkit::ConversionError>(())
//! ```
#![forbid(unsafe_code)]
#![deny(missing_docs)]

use std::fmt;

use numkit::{Context, ConversionError, Decimal, Operand, Status};

/// A finite signed DECIMAL(P,S) with 1 ≤ P ≤ 65 and 0 ≤ S ≤ min(P,30).
/// The server has no signed zero, so either zero becomes positive.
/// Use `Option<MysqlDecimal<P,S>>` for nullable columns.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(
    feature = "diesel",
    derive(diesel::expression::AsExpression, diesel::deserialize::FromSqlRow)
)]
#[cfg_attr(feature = "diesel", diesel(sql_type = diesel::sql_types::Numeric))]
pub struct MysqlDecimal<const P: u8, const S: u8>(Decimal);

impl<const P: u8, const S: u8> MysqlDecimal<P, S> {
    /// Convert an operand exactly, allowing removal of redundant trailing zeros.
    ///
    /// # Errors
    ///
    /// Rejects invalid metadata, nonfinite values, discarded nonzero digits
    /// and coefficients that need more than P digits.
    pub fn new(value: &impl Operand) -> Result<Self, ConversionError> {
        if !(1..=65).contains(&P) || S > 30 || S > P {
            return Err(ConversionError::Invalid);
        }
        let value = value.as_decimal();
        if !value.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if !value.is_zero() && value.adjusted() >= i64::from(P - S) {
            return Err(ConversionError::Range);
        }
        let mut cx = Context::new(usize::from(P)).map_err(|_| ConversionError::Invalid)?;
        let z = cx.quantize(&value, i64::from(S));
        if cx.status().contains(Status::INEXACT) {
            return Err(ConversionError::Inexact);
        }
        if !z.is_finite() {
            return Err(ConversionError::Range);
        }
        Ok(Self(if z.is_zero() { z.with_sign(false) } else { z }))
    }

    // A signed DECIMAL field has at most 65 digits plus a point and
    // a sign. Do not pass huge or exponential input into the general parser.
    #[cfg(any(feature = "diesel", feature = "sqlx"))]
    fn decode_text(text: &str) -> Result<Self, ConversionError> {
        if text.len() > 67 {
            return Err(ConversionError::Range);
        }
        let body = text.strip_prefix('-').unwrap_or(text);
        if body.is_empty() || !body.bytes().all(|b| b.is_ascii_digit() || b == b'.') {
            return Err(ConversionError::Invalid);
        }
        let x = text
            .parse::<Decimal>()
            .map_err(|_| ConversionError::Invalid)?;
        Self::new(&x)
    }

    /// Borrow the exact value, with exponent −S.
    pub const fn as_decimal(&self) -> &Decimal {
        &self.0
    }

    /// Extract the exact value, with exponent −S.
    pub fn into_decimal(self) -> Decimal {
        self.0
    }
}

impl<const P: u8, const S: u8> fmt::Display for MysqlDecimal<P, S> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:.*}", usize::from(S), self.0)
    }
}

#[cfg(feature = "diesel")]
mod diesel_impl {
    use std::io::Write;

    use diesel::{
        deserialize::{self, FromSql},
        mysql::{Mysql, MysqlType, MysqlValue},
        serialize::{self, IsNull, Output, ToSql},
        sql_types::Numeric,
    };

    use super::MysqlDecimal;

    impl<const P: u8, const S: u8> ToSql<Numeric, Mysql> for MysqlDecimal<P, S> {
        fn to_sql<'a>(&'a self, out: &mut Output<'a, '_, Mysql>) -> serialize::Result {
            write!(out, "{self}")?;
            Ok(IsNull::No)
        }
    }

    impl<const P: u8, const S: u8> FromSql<Numeric, Mysql> for MysqlDecimal<P, S> {
        fn from_sql(value: MysqlValue<'_>) -> deserialize::Result<Self> {
            if !matches!(value.value_type(), MysqlType::Numeric) {
                return Err("expected MySQL DECIMAL".into());
            }
            Ok(Self::decode_text(std::str::from_utf8(value.as_bytes())?)?)
        }
    }
}

#[cfg(feature = "sqlx")]
mod sqlx_impl {
    use sqlx::{
        Decode, Encode, MySql, Type,
        encode::IsNull,
        error::BoxDynError,
        mysql::{MySqlTypeInfo, MySqlValueRef},
        types::BigDecimal,
    };

    use super::MysqlDecimal;

    impl<const P: u8, const S: u8> Type<MySql> for MysqlDecimal<P, S> {
        fn type_info() -> MySqlTypeInfo {
            <BigDecimal as Type<MySql>>::type_info()
        }

        fn compatible(ty: &MySqlTypeInfo) -> bool {
            <BigDecimal as Type<MySql>>::compatible(ty)
        }
    }

    impl<const P: u8, const S: u8> Encode<'_, MySql> for MysqlDecimal<P, S> {
        fn encode_by_ref(&self, buf: &mut Vec<u8>) -> Result<IsNull, BoxDynError> {
            // DECIMAL parameters use length-encoded, fixed-point ASCII.
            <String as Encode<MySql>>::encode(self.to_string(), buf)
        }
    }

    impl<'r, const P: u8, const S: u8> Decode<'r, MySql> for MysqlDecimal<P, S> {
        fn decode(value: MySqlValueRef<'r>) -> Result<Self, BoxDynError> {
            let raw = <&str as Decode<MySql>>::decode(value)?;
            Ok(Self::decode_text(raw)?)
        }
    }
}

#[cfg(all(test, any(feature = "sqlx", feature = "diesel")))]
mod tests {
    use numkit::ConversionError;

    use super::MysqlDecimal;

    #[test]
    fn exact_result_text() -> Result<(), ConversionError> {
        type Cents = MysqlDecimal<5, 2>;
        for (field, expected) in [
            ("00012.340", "12.34"),
            ("-012.340", "-12.34"),
            ("-0.000", "0.00"),
            ("0", "0.00"),
            ("999.99", "999.99"),
        ] {
            let amount = Cents::decode_text(field)?;
            assert_eq!(amount.to_string(), expected);
            assert_eq!(amount.as_decimal().scale(), 2);
        }
        // A result expression can have more places than a declared column.
        let wide = format!("1.{}", "0".repeat(31));
        assert_eq!(Cents::decode_text(&wide)?.to_string(), "1.00");
        let unit = format!("-0.{}1", "0".repeat(29));
        assert_eq!(
            MysqlDecimal::<30, 30>::decode_text(&unit)?.to_string(),
            unit
        );
        let max = format!("-{}.{}", "9".repeat(35), "9".repeat(30));
        assert_eq!(MysqlDecimal::<65, 30>::decode_text(&max)?.to_string(), max);
        assert_eq!(Cents::decode_text("1.001"), Err(ConversionError::Inexact));
        assert_eq!(Cents::decode_text("1000"), Err(ConversionError::Range));
        Ok(())
    }

    #[test]
    fn reject_malformed_fields() {
        type Amount = MysqlDecimal<65, 30>;
        for field in [
            "", "-", "+1", ".", "1.2.3", "NaN", "-sNaN42", "Infinity", "1e3", " 1.2", "1\0",
        ] {
            assert_eq!(
                Amount::decode_text(field),
                Err(ConversionError::Invalid),
                "{field:?}"
            );
        }
        assert_eq!(
            Amount::decode_text(&"0".repeat(68)),
            Err(ConversionError::Range)
        );
    }
}
