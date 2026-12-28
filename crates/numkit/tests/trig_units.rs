//! Circular functions measured in user-specified units per full turn.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn rational_angles_and_periodicity() -> Test {
    let mut c = Context::new(24)?;
    let half = Decimal::new(5, 1);
    for offset in [-360, 0, 360] {
        assert_eq!(c.sin_u(&Decimal::from(offset + 30), 360), half);
        assert_eq!(c.cos_u(&Decimal::from(offset + 120), 360), -half.clone());
        assert_eq!(c.tan_u(&Decimal::from(offset + 45), 360), Decimal::ONE);
    }
    assert_eq!(c.asin_u(&half, 360), Decimal::from(30));
    assert_eq!(c.acos_u(&-half, 360), Decimal::from(120));
    assert_eq!(
        c.atan2_u(&Decimal::ONE, &-Decimal::ONE, 360),
        Decimal::from(135)
    );
    assert_eq!(c.status(), Status::EMPTY);
    assert_eq!(c.tan_u(&Decimal::from(270), 360), Decimal::NEG_INFINITY);
    assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    assert!(c.sin_u(&Decimal::ZERO, 0).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.acos_u(&Decimal::from(2), 0).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.asin_u(&-Decimal::ONE, 0).is_sign_negative());
    Ok(())
}

#[test]
fn rounded_angles() -> Test {
    let mut c = Context::new(15)?;
    let input = Decimal::from(2);
    assert_eq!(
        c.atan_u(&input, 360),
        "63.4349488229220".parse::<Decimal>()?
    );
    assert_eq!(c.sin_u(&input, 7), "0.974927912181824".parse::<Decimal>()?);
    assert_eq!(c.cos_u(&input, 7), "-0.222520933956314".parse::<Decimal>()?);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    c.rounding = Rounding::Ceiling;
    assert_eq!(
        c.atan_u(&input, 360),
        "63.4349488229221".parse::<Decimal>()?
    );
    Ok(())
}
