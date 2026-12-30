//! Circular functions measured in user-specified units per full turn.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn exact_angles_in_the_largest_turn_unit() -> Test {
    let units = u64::MAX;
    let half = Decimal::new(5, 1);
    // The angle expressions are exact fractions of u64::MAX.
    let twelfth: Decimal = "1537228672809129301.25".parse()?;
    let sixth: Decimal = "3074457345618258602.5".parse()?;
    let third: Decimal = "6148914691236517205".parse()?;
    let seven_twelfths: Decimal = "10760600709663905108.75".parse()?;
    let five_sixths: Decimal = "15372286728091293012.5".parse()?;
    let mut exact = Context::UNLIMITED;
    assert_eq!(exact.sin_u(&seven_twelfths, units), -&half);
    assert_eq!(exact.sin_u(&-&seven_twelfths, units), half);
    assert_eq!(exact.cos_u(&five_sixths, units), half);
    assert_eq!(exact.cos_u(&third, units), -&half);
    assert_eq!(exact.asin_u(&-&half, units), -twelfth);
    assert_eq!(exact.acos_u(&half, units), sixth);
    assert_eq!(exact.acos_u(&-&half, units), third);
    assert_eq!(exact.clear_status(), Status::EMPTY);

    let zero = -Decimal::ZERO;
    assert!(
        exact
            .atan2_u(&zero, &Decimal::ONE, 0)
            .total_cmp(&zero)
            .is_eq()
    );
    assert!(exact.atan_u(&Decimal::new(7, 1), units).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(exact.tan_u(&Decimal::ONE, units).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    let signaling: Decimal = "-sNaN17".parse()?;
    assert_eq!(exact.sin_u(&signaling, 0).to_string(), "-NaN17");
    assert_eq!(exact.clear_status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn inexact_angles_in_the_largest_turn_unit() -> Test {
    let units = u64::MAX;
    let mut c = Context::new(24)?;
    // Arb: u · asin(1/4) / (2π).
    let reference: Decimal = "741841561438501776.268804206860791241764972964708680".parse()?;
    let quarter: Decimal = "4611686018427387903.75".parse()?;
    let tiny: Decimal = "1e-1000".parse()?;
    let flags = Status::ROUNDED | Status::INEXACT;
    for mode in [Rounding::Floor, Rounding::Ceiling] {
        c.rounding = mode;
        let mut oracle = c;
        let got = c.asin_u(&Decimal::new(25, 2), units);
        assert_eq!(got, oracle.round(&reference));
        assert_eq!(c.clear_status(), flags);

        let expected = if mode == Rounding::Floor {
            quarter.clone()
        } else {
            c.next_plus(&quarter)
        };
        assert_eq!(c.atan2_u(&Decimal::ONE, &-&tiny, units), expected);
        assert_eq!(c.clear_status(), flags);
    }

    let quiet: Decimal = "-NaN17".parse()?;
    assert_eq!(
        c.atan2_u(&quiet, &Decimal::ONE, units).to_string(),
        "-NaN17"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    Ok(())
}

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
