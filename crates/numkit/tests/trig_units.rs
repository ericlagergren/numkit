//! Circular functions measured in user-specified units per full turn.
#![cfg(feature = "apd")]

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

#[test]
fn exact_half_values_in_each_quadrant() {
    let mut c = Context::UNLIMITED;
    let half = Decimal::new(5, 1);
    for (degrees, negative) in [
        (30, false),
        (150, false),
        (210, true),
        (330, true),
        (-30, true),
        (-150, true),
        (-210, false),
        (-330, false),
    ] {
        assert_eq!(
            c.sin_u(&Decimal::from(degrees), 360),
            half.clone().with_sign(negative)
        );
    }
    for (degrees, negative) in [(60, false), (120, true), (240, true), (300, false)] {
        let expected = half.clone().with_sign(negative);
        assert_eq!(c.cos_u(&Decimal::from(degrees), 360), expected);
        assert_eq!(c.cos_u(&Decimal::from(-degrees), 360), expected);
    }
    assert_eq!(c.asin_u(&-&half, 360), Decimal::from(-30));
    assert_eq!(c.acos_u(&half, 360), Decimal::from(60));
    assert_eq!(c.status(), Status::EMPTY);
}

#[test]
fn special_arguments_and_exact_context() -> Test {
    let mut c = Context::new(4)?;
    let quiet: Decimal = "-NaN17".parse()?;
    let signaling: Decimal = "sNaN23".parse()?;
    assert_eq!(c.cos_u(&quiet, 0).to_string(), "-NaN17");
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(c.atan2_u(&Decimal::ONE, &signaling, 0).to_string(), "NaN23");
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.sin_u(&Decimal::INFINITY, 360).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);

    let negative_zero = -Decimal::ZERO;
    assert!(
        c.acos_u(&-Decimal::ONE, 0)
            .total_cmp(&Decimal::ZERO)
            .is_eq()
    );
    assert!(
        c.atan_u(&negative_zero, 0)
            .total_cmp(&negative_zero)
            .is_eq()
    );
    assert_eq!(c.asin_u(&Decimal::ONE, 360), Decimal::from(90));
    assert_eq!(c.clear_status(), Status::EMPTY);

    let mut exact = Context::UNLIMITED;
    assert!(exact.tan_u(&Decimal::ONE, 7).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(exact.atan_u(&Decimal::from(2), 360).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn inverse_angles_near_quadrant_axes() -> Test {
    let tiny = Decimal::new(1, 100);
    let mut c = Context::new(4)?.with_rounding(Rounding::Ceiling);
    let flags = Status::INEXACT | Status::ROUNDED;
    let above_quarter = Decimal::new(9001, 2);
    assert_eq!(c.acos_u(&-&tiny, 360), above_quarter);
    assert_eq!(c.clear_status(), flags);
    assert_eq!(c.atan2_u(&Decimal::ONE, &-&tiny, 360), above_quarter);
    assert_eq!(c.clear_status(), flags);

    c.rounding = Rounding::Floor;
    assert_eq!(c.atan2_u(&tiny, &-Decimal::ONE, 360), Decimal::new(1799, 1));
    assert_eq!(c.clear_status(), flags);
    assert_eq!(c.atan2_u(&-Decimal::ONE, &-&tiny, 360), -above_quarter);
    assert_eq!(c.clear_status(), flags);
    Ok(())
}

#[test]
fn tangent_preserves_the_side_of_a_pole_after_conversion() -> Test {
    let mut c = Context::new(4)?;
    let error = Decimal::new(1, 100);
    let below = Decimal::from(90) - &error;
    let above = Decimal::from(90) + &error;
    // |tan(90° ± 10⁻¹⁰⁰°)| differs from (180/π) × 10¹⁰⁰ by less
    // than 10⁻¹⁰⁰, placing it strictly between these neighbors.
    let lower = Decimal::new(5729, -98);
    let upper = Decimal::new(5730, -98);
    for (angle, rounding, expected) in [
        (&below, Rounding::Floor, lower.clone()),
        (&below, Rounding::Ceiling, upper.clone()),
        (&above, Rounding::Floor, -upper),
        (&above, Rounding::Ceiling, -lower),
    ] {
        c.rounding = rounding;
        assert_eq!(c.tan_u(angle, 360), expected);
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn directed_rounding_with_a_long_residue() -> Test {
    let mut c = Context::new(24)?;
    let error = Decimal::new(1, 100_000);
    let below = Decimal::from(90) - &error;
    let above = Decimal::from(90) + &error;
    // Directed MPFR and libmpdec bounds from tools/trig_units.py.
    let cos_floor: Decimal = "1.74532925199432957692369e-100002".parse()?;
    let cos_ceiling: Decimal = "1.74532925199432957692370e-100002".parse()?;
    let tan_floor: Decimal = "5.72957795130823208767981e100001".parse()?;
    let tan_ceiling: Decimal = "5.72957795130823208767982e100001".parse()?;
    let flags = Status::INEXACT | Status::ROUNDED;
    for (mode, angle, cos, tan) in [
        (
            Rounding::Floor,
            &below,
            cos_floor.clone(),
            tan_floor.clone(),
        ),
        (
            Rounding::Ceiling,
            &below,
            cos_ceiling.clone(),
            tan_ceiling.clone(),
        ),
        (Rounding::Floor, &above, -cos_ceiling, -tan_ceiling),
        (Rounding::Ceiling, &above, -cos_floor, -tan_floor),
    ] {
        c.rounding = mode;
        assert_eq!(c.cos_u(angle, 360), cos);
        assert_eq!(c.clear_status(), flags);
        assert_eq!(c.tan_u(angle, 360), tan);
        assert_eq!(c.clear_status(), flags);
        // sin(π/2 ± t) = cos(t), and 0 < 1 − cos(t) < t²/2.
        let sin = if mode == Rounding::Floor {
            c.next_minus(&Decimal::ONE)
        } else {
            Decimal::ONE
        };
        assert_eq!(c.sin_u(angle, 360), sin);
        assert_eq!(c.clear_status(), flags);
    }
    Ok(())
}

#[test]
fn pole_cancellation_preserves_destination_digits() -> Test {
    // Independently rounded by tools/trig_units.py. Merely keeping the
    // longer of the input and result widths loses the last 18 digits.
    let mut c = Context::new(50)?;
    let x = Decimal::from(90) + Decimal::new(1, 100_000);
    let cos: Decimal = "-1.7453292519943295769236907684886127134428718885417e-100002".parse()?;
    let tan: Decimal = "-5.7295779513082320876798154814105170332405472466564e100001".parse()?;
    assert_eq!(c.cos_u(&x, 360), cos);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(c.tan_u(&x, 360), tan);
    assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn directed_rounding_with_a_wide_destination() -> Test {
    let mut c = Context::new(100_000)?;
    let tiny = Decimal::new(1, 100_100);
    let below_one = Decimal::ONE - Decimal::new(1, 200_100);
    let above_one = Decimal::ONE + &tiny;
    let one = Decimal::ONE;
    let quarter = Decimal::from(90);
    let eighth = Decimal::from(45);
    let flags = Status::INEXACT | Status::ROUNDED;
    for mode in [Rounding::Floor, Rounding::Ceiling] {
        c.rounding = mode;
        let floor = mode == Rounding::Floor;
        let below = |c: &mut Context, exact: &Decimal| {
            if floor {
                c.next_minus(exact)
            } else {
                exact.clone()
            }
        };
        let above = |c: &mut Context, exact: &Decimal| {
            if floor {
                exact.clone()
            } else {
                c.next_plus(exact)
            }
        };

        // The cosine's displacement is quadratic. For asin, the
        // endpoint displacement in radians is less than 2√(1 − x).
        let expected = below(&mut c, &one);
        assert_eq!(c.cos_u(&tiny, 360), expected);
        assert_eq!(c.clear_status(), flags);
        let expected = below(&mut c, &quarter);
        assert_eq!(c.asin_u(&below_one, 360), expected);
        assert_eq!(c.clear_status(), flags);

        // Each displacement is positive and less than 360 · tiny
        // using the slopes of asin near zero and atan on the real line.
        let expected = above(&mut c, &quarter);
        assert_eq!(c.acos_u(&-&tiny, 360), expected);
        assert_eq!(c.clear_status(), flags);
        assert_eq!(c.atan2_u(&one, &-&tiny, 360), expected);
        assert_eq!(c.clear_status(), flags);
        let expected = above(&mut c, &eighth);
        assert_eq!(c.atan_u(&above_one, 360), expected);
        assert_eq!(c.clear_status(), flags);
    }
    assert_eq!(c.atan_u(&one, 360), eighth);
    assert_eq!(c.clear_status(), Status::EMPTY);
    Ok(())
}

#[test]
fn guard_digits_must_fit_the_context() -> Test {
    let mut c = Context::new(Context::MAX_PRECISION - 31)?;
    assert!(c.sin_u(&Decimal::ONE, 7).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(c.atan_u(&Decimal::from(2), 360).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(c.sin_u(&Decimal::from(30), 360), Decimal::new(5, 1));
    assert_eq!(c.asin_u(&Decimal::new(5, 1), 360), Decimal::from(30));
    assert_eq!(c.clear_status(), Status::EMPTY);
    Ok(())
}

#[test]
fn units_below_guarded_grid_keep_direction_and_flags() -> Test {
    let x: Decimal = "1e-1000000000000000800".parse()?;
    for mode in [Rounding::Ceiling, Rounding::Floor] {
        let mut c = Context::new(16)?.with_rounding(mode);
        let mut oracle = c;
        let expected = oracle.signal_underflow(false);
        assert_eq!(c.atan_u(&x, 360), expected);
        assert_eq!(c.clear_status(), oracle.status());
        assert_eq!(c.tan_u(&x, 360), expected);
        assert_eq!(c.clear_status(), oracle.status());
    }
    Ok(())
}
