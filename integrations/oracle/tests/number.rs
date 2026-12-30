//! Exact driver input and parameter text without an Oracle installation.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]

use numkit::{ConversionError, Decimal, Fixed64, Fixed128, Numeric};
use numkit_oracle::OracleNumber;
use oracle::sql_type::{FromSql, InnerValue, ToSql, ToSqlNull};

type Money = OracleNumber<5, 2>;
const LIMIT: i128 = 10_i128.pow(38);

#[test]
fn driver_representations() {
    fn read_and_write<T: FromSql + ToSql>() {}
    fn nullable<T: ToSqlNull>() {}
    read_and_write::<Money>();
    read_and_write::<Option<Money>>();
    nullable::<Money>();
    let x = Money::try_from(InnerValue::Number("-12.340")).unwrap();
    assert_eq!(x.into_fixed(), Fixed128::<2>::from_raw(-1234));
    assert_eq!(x.parameter_text(), "-1234E-2");
    assert_eq!(x.to_decimal().scale(), 2);
    assert_eq!(x.to_string(), "-12.34");
    assert_eq!(Money::new(&Fixed64::<3>::from_raw(-12340)).unwrap(), x);
    assert_eq!(
        Money::new(&Numeric::<4, 2>::from_i128(-1234).unwrap()).unwrap(),
        x
    );
    assert_eq!(
        Money::try_from(InnerValue::Int64(-12)).unwrap().to_string(),
        "-12.00"
    );
    assert_eq!(Money::new(&-Decimal::ZERO).unwrap().to_string(), "0.00");
    assert_eq!(
        Money::try_from(InnerValue::Number("12.341")),
        Err(ConversionError::Inexact)
    );
    assert_eq!(
        Money::try_from(InnerValue::Int64(1000)),
        Err(ConversionError::Range)
    );
}

#[test]
fn negative_and_extended_scales() {
    type Hundreds = OracleNumber<3, -2>;
    type Tiny = OracleNumber<2, 5>;
    let h = Hundreds::try_from(InnerValue::Number("-99900")).unwrap();
    assert_eq!(h.parameter_text(), "-999E2");
    assert_eq!(h.to_decimal().scale(), -2);
    assert_eq!(
        Hundreds::try_from(InnerValue::Int64(101)),
        Err(ConversionError::Inexact)
    );
    assert_eq!(
        Hundreds::try_from(InnerValue::Int64(100000)),
        Err(ConversionError::Range)
    );
    let t = Tiny::try_from(InnerValue::Number("0.00099")).unwrap();
    assert_eq!(t.parameter_text(), "99E-5");
    assert_eq!(
        Tiny::try_from(InnerValue::Number("0.001")),
        Err(ConversionError::Range)
    );
    assert_eq!(
        Tiny::try_from(InnerValue::Number("0.000001")),
        Err(ConversionError::Inexact)
    );
}

fn check_scale<const S: i16>() {
    for raw in [0, 1, -1, LIMIT - 1, 1 - LIMIT] {
        let x = OracleNumber::<38, S>::new(&Fixed128::<S>::from_raw(raw)).unwrap();
        let parameter = x.parameter_text();
        assert!(parameter.len() <= 44);
        assert!(
            parameter
                .bytes()
                .all(|b| b.is_ascii_digit() || b == b'-' || b == b'E')
        );
        assert_eq!(parameter.parse::<Decimal>().unwrap(), x.to_decimal());
        let plain = x.to_string();
        assert!(!plain.contains(['E', 'e']));
        assert_eq!(
            OracleNumber::try_from(InnerValue::Number(&plain)).unwrap(),
            x
        );
    }
    for raw in [LIMIT, -LIMIT, i128::MAX, i128::MIN] {
        assert_eq!(
            OracleNumber::<38, S>::new(&Fixed128::<S>::from_raw(raw)),
            Err(ConversionError::Range)
        );
    }
}

#[test]
fn coefficient_limits() {
    check_scale::<-84>();
    check_scale::<-1>();
    check_scale::<0>();
    check_scale::<19>();
    check_scale::<38>();
    check_scale::<127>();
    let largest = format!("-{}{}", "9".repeat(38), "0".repeat(84));
    let x = OracleNumber::<38, -84>::try_from(InnerValue::Number(&largest)).unwrap();
    assert_eq!(x.into_fixed().raw(), 1 - LIMIT);
    let tiny = format!("-0.{}1", "0".repeat(126));
    let y = OracleNumber::<1, 127>::try_from(InnerValue::Number(&tiny)).unwrap();
    assert_eq!(y.into_fixed().raw(), -1);
    let bound = OracleNumber::<38, 127>::new(&Fixed128::<127>::from_raw(1 - LIMIT)).unwrap();
    assert_eq!(bound.parameter_text().len(), 44);
}

#[test]
fn reject_malformed_values_and_metadata() {
    let zero = Decimal::ZERO;
    assert!(OracleNumber::<0, 0>::new(&zero).is_err());
    assert!(OracleNumber::<39, 0>::new(&zero).is_err());
    assert!(OracleNumber::<1, -85>::new(&zero).is_err());
    assert!(OracleNumber::<1, 128>::new(&zero).is_err());
    for x in [Decimal::NAN, Decimal::INFINITY, -Decimal::INFINITY] {
        assert_eq!(Money::new(&x), Err(ConversionError::NonFinite));
    }
    for field in [
        InnerValue::Char(b"0.01"),
        InnerValue::Float(0.01),
        InnerValue::Double(0.01),
        InnerValue::Raw(b"1"),
    ] {
        assert_eq!(Money::try_from(field), Err(ConversionError::Invalid));
    }
    for malformed in [
        "", "-", ".5", "1.", "1.2.3", "1e2", "NaN", " 1", "0,1", "+1", "1_2", "1\0",
    ] {
        assert_eq!(
            Money::try_from(InnerValue::Number(malformed)),
            Err(ConversionError::Invalid)
        );
    }
    assert_eq!(
        Money::try_from(InnerValue::Number(&"0".repeat(173))),
        Err(ConversionError::Range)
    );
}
