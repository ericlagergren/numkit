//! Driver columns and parameters without a running server.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]

use numkit::{ConversionError, Decimal, Fixed64, Fixed128, Numeric as KitNumeric};
use numkit_tiberius::SqlDecimal;
use tiberius::{
    ColumnData, ColumnType, FromSql, FromSqlOwned, IntoSql, Row, ToSql, error::Error,
    numeric::Numeric,
};

type Price = SqlDecimal<5, 2>;
const LIMIT: i128 = 10_i128.pow(38);

#[test]
fn declared_type_and_exact_rescaling() {
    assert_eq!(
        SqlDecimal::<0, 0>::new(&Decimal::ZERO),
        Err(ConversionError::Invalid)
    );
    assert!(SqlDecimal::<39, 2>::new(&Decimal::ZERO).is_err());
    assert!(SqlDecimal::<3, -1>::new(&Decimal::ZERO).is_err());
    assert!(SqlDecimal::<3, 4>::new(&Decimal::ZERO).is_err());
    assert!(SqlDecimal::<3, 4>::parameter(None).is_err());
    assert!(SqlDecimal::<0, 0>::from_sql(&ColumnData::Numeric(None)).is_err());

    let price = Price::new(&Fixed64::<3>::from_raw(-12340)).unwrap();
    assert_eq!(price.to_string(), "-12.34");
    assert_eq!(price.into_fixed(), Fixed128::<2>::from_raw(-1234));
    assert_eq!(price.to_decimal().scale(), 2);
    assert_eq!(Price::new(&-Decimal::ZERO).unwrap().to_string(), "0.00");
    assert_eq!(
        Price::new(&KitNumeric::<5, 1>::from_i128(42).unwrap())
            .unwrap()
            .to_string(),
        "4.20"
    );
    for x in [Decimal::INFINITY, -Decimal::INFINITY, Decimal::NAN] {
        assert_eq!(Price::new(&x), Err(ConversionError::NonFinite));
    }
    for x in [Decimal::new(-1, 3), Decimal::new(1, 999999)] {
        assert_eq!(Price::new(&x), Err(ConversionError::Inexact));
    }
    for x in [
        Decimal::from(-1000),
        Decimal::from(1000),
        Decimal::new(1, -999999),
    ] {
        assert_eq!(Price::new(&x), Err(ConversionError::Range));
    }
}

fn round_trip<const P: i16, const S: i16>(coefficient: i128) {
    let value = SqlDecimal::<P, S>::new(&Fixed128::<S>::from_raw(coefficient)).unwrap();
    for field in [
        value.to_sql(),
        value.into_sql(),
        SqlDecimal::parameter(Some(value)).unwrap(),
    ] {
        let ColumnData::Numeric(Some(n)) = field else {
            panic!("expected a native numeric parameter")
        };
        assert_eq!(n.value(), coefficient);
        assert_eq!(i16::from(n.scale()), S);
        assert!(n.precision() <= 38);
    }
    let row = Row::builder()
        .column("price", ColumnType::Decimaln, value.into_sql())
        .column(
            "null",
            ColumnType::Numericn,
            SqlDecimal::<P, S>::parameter(None).unwrap(),
        )
        .build();
    assert_eq!(
        row.try_get::<SqlDecimal<P, S>, _>("price").unwrap(),
        Some(value)
    );
    assert_eq!(row.try_get::<SqlDecimal<P, S>, _>("null").unwrap(), None);
    assert_eq!(
        SqlDecimal::from_sql_owned(value.into_sql()).unwrap(),
        Some(value)
    );
}

#[test]
fn native_parameters_and_nullable_decimal_rows() {
    for sign in [-1, 1] {
        round_trip::<1, 0>(sign * 9);
        round_trip::<1, 1>(sign);
        round_trip::<5, 2>(sign * 99999);
        round_trip::<9, 8>(sign * (10_i128.pow(9) - 1));
        round_trip::<19, 3>(sign * (10_i128.pow(19) - 1));
        round_trip::<28, 16>(sign * (10_i128.pow(28) - 1));
        round_trip::<38, 0>(sign * (LIMIT - 1));
        round_trip::<38, 37>(sign * (LIMIT - 1));
        round_trip::<38, 37>(sign);
    }
    round_trip::<38, 37>(0);
    assert_eq!(
        Price::from_sql_owned(ColumnData::Numeric(None)).unwrap(),
        None
    );
}

#[test]
fn scale_38_binds_plain_text_and_decodes_native_results() {
    type Fraction = SqlDecimal<38, 38>;
    for raw in [0, -1, 1, LIMIT - 1, 1 - LIMIT] {
        let numeric = Numeric::new_with_scale(raw, 38);
        let value = Fraction::from_sql(&ColumnData::Numeric(Some(numeric)))
            .unwrap()
            .unwrap();
        assert_eq!(value.into_fixed().raw(), raw);
        let sign = if raw < 0 { "-" } else { "" };
        let expected = format!("{sign}0.{:038}", raw.unsigned_abs());
        assert_eq!(
            value.to_sql(),
            ColumnData::String(Some(expected.clone().into()))
        );
        assert_eq!(value.into_sql(), ColumnData::String(Some(expected.into())));
    }
    assert_eq!(Fraction::parameter(None).unwrap(), ColumnData::String(None));
    assert_eq!(
        Fraction::new(&Decimal::from(1)),
        Err(ConversionError::Range)
    );
}

#[test]
fn reject_malformed_source_before_rescaling() {
    type Whole = SqlDecimal<38, 0>;
    for raw in [LIMIT, -LIMIT, i128::MAX, i128::MIN] {
        // 10^38 at scale 38 would otherwise become exactly 1.
        let malformed = Numeric::new_with_scale(raw, 38);
        assert_eq!(Whole::try_from(malformed), Err(ConversionError::Range));
        assert!(matches!(
            Whole::from_sql_owned(ColumnData::Numeric(Some(malformed))),
            Err(Error::Conversion(_))
        ));
    }
    for field in [
        ColumnData::String(Some("1.20".into())),
        ColumnData::I64(None),
        ColumnData::F64(Some(1.2)),
    ] {
        assert!(Price::from_sql(&field).is_err());
    }
    for (raw, scale, err) in [
        (1000, 0, ConversionError::Range),
        (12341, 3, ConversionError::Inexact),
    ] {
        assert_eq!(
            Price::try_from(Numeric::new_with_scale(raw, scale)),
            Err(err)
        );
    }
    for (raw, scale) in [(12340, 3), (1234, 2)] {
        let x = Price::try_from(Numeric::new_with_scale(raw, scale)).unwrap();
        assert_eq!(x.to_string(), "12.34");
    }
}
