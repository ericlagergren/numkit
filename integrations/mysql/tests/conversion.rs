//! Validate columns before they are handed to a server.
use numkit::{ConversionError, Decimal, Fixed64};
use numkit_mysql::MysqlDecimal;

type Money = MysqlDecimal<5, 2>;

#[test]
fn exact_scale_only() {
    let x = Money::new(&Fixed64::<3>::from_raw(-12340)).unwrap();
    assert_eq!(x.to_string(), "-12.34");
    assert_eq!(x.as_decimal().exponent(), -2);
    assert_eq!(x.into_decimal(), Decimal::new(-1234, 2));
    assert_eq!(Money::new(&-Decimal::ZERO).unwrap().to_string(), "0.00");
    assert_eq!(
        Money::new(&Decimal::new(1, 3)),
        Err(ConversionError::Inexact)
    );
    assert_eq!(
        Money::new(&Decimal::from(1000)),
        Err(ConversionError::Range)
    );
    assert_eq!(
        Money::new(&Decimal::new(1, -999999)),
        Err(ConversionError::Range)
    );
    assert!(Money::new(&Decimal::new(1, 999999)).is_err());
    for invalid in [Decimal::NAN, Decimal::INFINITY, -Decimal::INFINITY] {
        assert_eq!(Money::new(&invalid), Err(ConversionError::NonFinite));
    }
}

#[test]
fn server_limits() {
    let zero = Decimal::ZERO;
    assert!(MysqlDecimal::<0, 0>::new(&zero).is_err());
    assert!(MysqlDecimal::<66, 0>::new(&zero).is_err());
    assert!(MysqlDecimal::<65, 31>::new(&zero).is_err());
    assert!(MysqlDecimal::<1, 2>::new(&zero).is_err());
    let tiny = MysqlDecimal::<30, 30>::new(&Decimal::new(1, 30)).unwrap();
    assert_eq!(tiny.to_string(), format!("0.{}1", "0".repeat(29)));
    let max = format!("-{}.{}", "9".repeat(35), "9".repeat(30));
    assert_eq!(
        MysqlDecimal::<65, 30>::new(&max.parse::<Decimal>().unwrap())
            .unwrap()
            .to_string(),
        max
    );
}

#[cfg(feature = "sqlx")]
#[test]
fn binary_parameter() {
    use sqlx::{Encode, MySql, Type};
    let x = Money::new(&Decimal::new(-1234, 2)).unwrap();
    let mut out = Vec::new();
    assert!(
        !<Money as Encode<MySql>>::encode_by_ref(&x, &mut out)
            .unwrap()
            .is_null()
    );
    assert_eq!(out, b"\x06-12.34");
    assert!(!<Money as Type<MySql>>::compatible(
        &<f64 as Type<MySql>>::type_info()
    ));
}
