//! Check rational powers by exact comparisons on the destination grid.
#![cfg(all(feature = "apd", feature = "apr"))]

use core::cmp::Ordering;

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn rational_certificates() -> Test {
    // All fractions are reduced and the last three answers are exact ties.
    for (p, value, m, n) in [
        (3, "2", 5, 2),
        (6, "-2.1", 5, 3),
        (18, "-0.75", -7, 5),
        (30, "-2", 4, 7),
        (71, "1.00000001", -13, 8),
        (2, "3.375", 2, 3),
        (5, "4.096", -2, 3),
        (6, "-3.0517578125", 3, 5),
    ] {
        let x: Decimal = value.parse()?;
        let target = x.to_rational()?.checked_powi(m)?;
        let mut cx = Context::new(p)?.with_rounding(Rounding::Floor);
        let lo = cx.pow_ratio(&x, m, n);
        cx.rounding = Rounding::Ceiling;
        let hi = cx.pow_ratio(&x, m, n);
        assert_eq!(cx.next_plus(&lo), hi);
        // Raising to n is strictly increasing on this branch.
        assert!(lo.to_rational()?.checked_powi(n as i32)? < target);
        assert!(hi.to_rational()?.checked_powi(n as i32)? > target);
        let mid = Decimal::mean_exact(&[lo.clone(), hi.clone()])?;
        let comparison = mid.to_rational()?.checked_powi(n as i32)?.cmp(&target);
        // Select an exact decimal in the same half-gap as the answer.
        let proxy = match comparison {
            Ordering::Equal => mid,
            Ordering::Less => Decimal::mean_exact(&[mid, hi])?,
            Ordering::Greater => Decimal::mean_exact(&[lo, mid])?,
        };
        for mode in [
            Rounding::HalfEven,
            Rounding::HalfUp,
            Rounding::HalfDown,
            Rounding::HalfFloor,
            Rounding::HalfCeiling,
            Rounding::Down,
            Rounding::Up,
            Rounding::Floor,
            Rounding::Ceiling,
            Rounding::ZeroFiveUp,
        ] {
            cx.rounding = mode;
            let expected = cx.round(&proxy);
            cx.clear_status();
            let got = cx.pow_ratio(&x, m, n);
            assert_eq!(got, expected, "{value} ^ ({m}/{n}) {mode:?}");
            assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}

#[test]
fn reduced_sign_and_exact_context() -> Test {
    let mut cx = Context::UNLIMITED;
    let x = Decimal::from(-8);
    assert_eq!(cx.pow_ratio(&x, 2, 6), Decimal::from(-2));
    assert_eq!(cx.pow_ratio(&x, 4, 6), Decimal::from(4));
    assert_eq!(cx.pow_ratio(&x, -4, 6), Decimal::new(25, 2));
    assert_eq!(cx.pow_ratio(&x, i32::MIN, 1 << 31), Decimal::new(-125, 3));
    assert_eq!(cx.pow_ratio(&x, 0, 2), Decimal::ONE);
    // The exponent of (-8.0000)^2 is -8. Its third root prefers -3.
    assert_eq!(
        cx.pow_ratio(&Decimal::new(-80000, 4), 2, 3).to_string(),
        "4.000"
    );
    assert_eq!(cx.clear_status(), Status::EMPTY);
    for (x, m, n) in [
        (x, 2, 4),
        (Decimal::ZERO, 0, 5),
        (Decimal::ONE, 0, 0),
        (Decimal::ONE, 1, 0),
        (Decimal::from(2), 2, 3),
        (Decimal::from(27), -2, 3),
    ] {
        assert!(cx.pow_ratio(&x, m, n).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn exceptional_values() -> Test {
    let mut cx = Context::new(4)?;
    let z = -Decimal::ZERO;
    assert!(cx.pow_ratio(&z, 2, 6).is_sign_negative());
    assert!(!cx.pow_ratio(&z, 4, 6).is_sign_negative());
    assert_eq!(cx.pow_ratio(&z, -2, 6), -Decimal::INFINITY);
    assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    let inf = -Decimal::INFINITY;
    assert_eq!(cx.pow_ratio(&inf, 4, 6), Decimal::INFINITY);
    let tiny = cx.pow_ratio(&inf, -3, 5);
    assert!(tiny.is_zero() && tiny.is_sign_negative());
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    assert!(cx.pow_ratio(&inf, 2, 4).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let nan: Decimal = "NaN7".parse()?;
    assert_eq!(cx.pow_ratio(&nan, 0, 0).to_string(), "NaN7");
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn oversized_powers_and_exponent_products() -> Test {
    let mut cx = Context::new(6)?;
    let x: Decimal = "1e999999999999999998".parse()?;
    // The product of the input exponent and 17 exceeds i64::MAX.
    let z = cx.pow_ratio(&x, 17, 19);
    let exponent = 999_999_999_999_999_998i128 * 17 / 19;
    assert_eq!(i128::from(z.adjusted()), exponent);
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(cx.pow_ratio(&x, 17, 3), Decimal::INFINITY);
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    assert_eq!(cx.pow_ratio(&x, -17, 3), Decimal::ZERO);
    assert!(cx.clear_status().contains(Status::UNDERFLOW));

    assert_eq!(
        cx.pow_ratio(&Decimal::new(1, 2), i32::MIN, 2).exponent(),
        2_147_483_648
    );
    assert_eq!(
        cx.pow_ratio(&Decimal::new(-100, 2), i32::MAX, 1)
            .to_string(),
        "-1.00000"
    );
    assert_eq!(cx.clear_status(), Status::ROUNDED);
    let z = cx.pow_ratio(&Decimal::from(-10), i32::MAX, 3);
    assert_eq!(z.to_string(), "-2.15443E+715827882");
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);

    cx.traps = Status::INSUFFICIENT_STORAGE;
    for (m, n, want) in [
        (i32::MIN, 3, "3.84323E-215485665"),
        (i32::MAX, 1, "8.80807E+646456992"),
        (1, u32::MAX, "1.00000"),
    ] {
        assert_eq!(cx.pow_ratio(&Decimal::from(2), m, n).to_string(), want);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}
