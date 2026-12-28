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

#[test]
fn exact_twelfth_after_large_scale_reduction() -> Test {
    let mut c = Context::new(4)?.with_rounding(Rounding::Floor);
    // 10^1000 mod 24 is 16, so the residue modulo a 12-unit turn is 4.
    let x = "1e1000".parse::<Decimal>()?;
    assert_eq!(c.cos_u(&x, 12), Decimal::new(-5, 1));
    assert_eq!(c.clear_status(), Status::EMPTY);
    Ok(())
}

#[test]
fn near_diagonal_preserves_direction() -> Test {
    let mut c = Context::new(4)?.with_rounding(Rounding::Ceiling);
    let greater = Decimal::ONE + Decimal::new(1, 100);
    assert_eq!(c.atan_u(&greater, 360), Decimal::new(4501, 2));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(
        c.atan2_u(&Decimal::ONE, &-greater, 360),
        Decimal::new(1351, 1)
    );
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn near_negative_endpoint_preserves_direction() -> Test {
    let mut c = Context::new(4)?.with_rounding(Rounding::Floor);
    let x = Decimal::new(1, 200) - Decimal::ONE;
    assert_eq!(c.acos_u(&x, 360), Decimal::new(1799, 1));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}
