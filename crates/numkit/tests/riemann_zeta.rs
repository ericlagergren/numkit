//! Real Riemann zeta, including both sides of the pole.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn independent_mpmath_values() -> Test {
    let mut count = 0;
    for line in include_str!("riemann_zeta.txt").lines() {
        let (input, reference) = line.split_once(' ').unwrap();
        let s: Decimal = input.parse()?;
        let expected: Decimal = reference.parse()?;
        for r in [Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling] {
            let precision = if input == "-1025" { 256 } else { 40 };
            let mut cx = Context::new(precision)?.with_rounding(r);
            let mut exact = cx;
            assert_eq!(
                cx.zeta(&s),
                exact.round(&expected),
                "{s} {r:?} {:?}",
                cx.status()
            );
            assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
        }
        count += 1;
    }
    assert_eq!(count, 34);
    Ok(())
}

#[test]
fn near_pole_and_destination_range() -> Test {
    let mut c = Context::new(12)?;
    assert_eq!(c.zeta(&Decimal::ONE), Decimal::INFINITY);
    assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    for (s, principal) in [
        (format!("0.{}", "9".repeat(5000)), "-1e5000"),
        (format!("1.{}1", "0".repeat(4999)), "1e5000"),
    ] {
        let s: Decimal = s.parse()?;
        let principal: Decimal = principal.parse()?;
        c.rounding = Rounding::Floor;
        assert_eq!(c.zeta(&s), principal);
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
        c.rounding = Rounding::Ceiling;
        assert_eq!(c.zeta(&s), c.next_plus(&principal));
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
        let mut narrow = Context::new(5)?.with_exponents(-2, 2)?;
        assert_eq!(narrow.zeta(&s), Decimal::INFINITY.copy_sign(&principal));
        assert_eq!(
            narrow.status(),
            Status::OVERFLOW | Status::ROUNDED | Status::INEXACT
        );
    }
    Ok(())
}

#[test]
fn large_and_small_positive_s() -> Test {
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    let huge: Decimal = "1e999999999999999999".parse()?;
    let mut c = Context::new(16)?.with_rounding(Rounding::Ceiling);
    let half = Decimal::new(-5, 1);
    assert_eq!(c.zeta(&huge), c.next_plus(&Decimal::ONE));
    assert_eq!(c.zeta(&tiny), half);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    c.rounding = Rounding::Floor;
    assert_eq!(c.zeta(&huge), Decimal::ONE);
    assert_eq!(c.zeta(&tiny), c.next_minus(&half));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn special_cases_and_limits() -> Test {
    let mut c = Context::UNLIMITED;
    for s in [Decimal::ZERO, -Decimal::ZERO] {
        assert_eq!(c.zeta(&s), Decimal::new(-5, 1));
    }
    for s in ["-2", "-4.00", "-1024", "-1e999999999999999999"] {
        assert_eq!(c.zeta(&s.parse::<Decimal>()?), Decimal::ZERO);
    }
    assert_eq!(c.zeta(&Decimal::INFINITY), Decimal::ONE);
    assert_eq!(c.zeta(&"-NaN7".parse::<Decimal>()?).to_string(), "-NaN7");
    assert_eq!(c.status(), Status::EMPTY);
    assert_eq!(c.zeta(&"sNaN5".parse::<Decimal>()?).to_string(), "NaN5");
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.zeta(&Decimal::NEG_INFINITY).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    for mut c in [Context::UNLIMITED, Context::new(129)?] {
        assert!(c.zeta(&Decimal::from(3)).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for mut c in [Context::UNLIMITED, Context::new(257)?] {
        for s in [Decimal::from(-1025), Decimal::new(-15, 1)] {
            assert!(c.zeta(&s).is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok(())
}

#[test]
fn reflection_range_and_rounding() -> Test {
    let flags = Status::OVERFLOW | Status::INEXACT | Status::ROUNDED;
    let mut c = Context::new(12)?.with_exponents(-2, 2)?;
    let largest: Decimal = "999.999999999".parse()?;
    for (s, negative) in [
        ("-1025", true),
        ("-1027", false),
        ("-9223372036854775809", true),
        ("-9223372036854775811", false),
    ] {
        let s: Decimal = s.parse()?;
        c.rounding = Rounding::HalfEven;
        assert_eq!(c.zeta(&s), Decimal::INFINITY.with_sign(negative));
        assert_eq!(c.clear_status(), flags);
        c.rounding = Rounding::Down;
        assert_eq!(c.zeta(&s), largest.clone().with_sign(negative));
        assert_eq!(c.clear_status(), flags);
    }

    let tiny: Decimal = "-1e-999999999999999999".parse()?;
    let half = Decimal::new(-5, 1);
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.zeta(&tiny), c.next_plus(&half));
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    c.rounding = Rounding::Floor;
    assert_eq!(c.zeta(&tiny), half);
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}

#[test]
fn all_roundings_and_maximum_precision() -> Test {
    let expected: Decimal = include_str!("riemann_zeta.txt")
        .lines()
        .find_map(|line| line.strip_prefix("2 "))
        .unwrap()
        .parse()?;
    for r in [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
        Rounding::Up,
        Rounding::Down,
        Rounding::Ceiling,
        Rounding::Floor,
        Rounding::ZeroFiveUp,
    ] {
        let mut c = Context::new(128)?.with_rounding(r);
        let mut reference = c;
        assert_eq!(c.zeta(&Decimal::from(2)), reference.round(&expected));
        assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
        assert_eq!(c.rounding, r);
    }
    Ok(())
}
