//! Exact conversion and storage boundaries independent of the driver.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]

use numkit::{ConversionError, Decimal, Fixed32, Numeric, NumericPrecision};
use numkit_clickhouse::ClickHouseDecimal;

#[test]
fn declared_scale_and_exactness() {
    type Price = ClickHouseDecimal<5, 2>;
    let x = Price::new(&Fixed32::<3>::from_raw(-12340)).unwrap();
    assert_eq!(x.into_numeric(), Numeric::<5, 2>::from_i128(-1234).unwrap());
    assert_eq!(x.to_decimal().scale(), 2);
    assert_eq!(x.to_string(), "-12.34");
    assert_eq!(Price::new(&-Decimal::ZERO).unwrap().to_string(), "0.00");
    assert_eq!(
        Price::new(&Decimal::new(1, 3)),
        Err(ConversionError::Inexact)
    );
    assert_eq!(
        Price::new(&Decimal::from(1000)),
        Err(ConversionError::Range)
    );
    for v in [Decimal::NAN, Decimal::INFINITY, -Decimal::INFINITY] {
        assert_eq!(Price::new(&v), Err(ConversionError::NonFinite));
    }
    assert_eq!(
        ClickHouseDecimal::<5, -1>::new(&Decimal::ZERO),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        ClickHouseDecimal::<5, 6>::try_from(Numeric::ZERO),
        Err(ConversionError::Invalid)
    );
    assert!("0".parse::<ClickHouseDecimal<5, 6>>().is_err());
    for text in ["", "NaN", "inf", "-", "1.2.3", "1.234", "-1000"] {
        assert!(text.parse::<Price>().is_err(), "{text}");
    }
}

fn boundary<const P: i16, const S: i16>()
where
    (): NumericPrecision<P>,
{
    for x in [Numeric::<P, S>::MAX, Numeric::MIN, Numeric::ZERO] {
        let field = ClickHouseDecimal::try_from(x).unwrap();
        assert_eq!(
            ClickHouseDecimal::<P, S>::new(&field.to_decimal()).unwrap(),
            field
        );
        assert_eq!(
            field
                .to_string()
                .parse::<ClickHouseDecimal<P, S>>()
                .unwrap(),
            field
        );
    }
    for sign in [-1, 1] {
        let overflow = Decimal::new(sign, i32::from(S - P));
        assert_eq!(
            ClickHouseDecimal::<P, S>::new(&overflow),
            Err(ConversionError::Range)
        );
    }
}

#[test]
fn precision_boundaries() {
    boundary::<1, 1>();
    boundary::<9, 0>();
    boundary::<10, 1>();
    boundary::<18, 18>();
    boundary::<19, 2>();
    boundary::<38, 37>();
    boundary::<39, 3>();
    boundary::<76, 76>();
}

#[test]
fn human_readable_fields_use_decimal_strings() {
    use serde::{
        Deserialize,
        de::value::{Error, StrDeserializer},
    };

    type Field = ClickHouseDecimal<5, 2>;
    let parse = |s| Field::deserialize(StrDeserializer::<Error>::new(s));
    assert_eq!(parse("-1.230").unwrap().to_string(), "-1.23");
    for bad in ["1.231", "1000", "NaN"] {
        assert!(parse(bad).is_err());
    }
}
