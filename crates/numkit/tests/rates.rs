//! Verify both conversion directions by raising exact rational factors.
#![cfg(feature = "alloc")]

use numkit::{Context, ConversionError, Decimal, Rational, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

fn effective(j: &Rational, m: u32) -> Result<Rational, ConversionError> {
    let factor = Rational::ONE + j.checked_div(&Decimal::from(m).to_rational()?)?;
    Ok(factor.checked_powi(m as i32)? - Rational::ONE)
}

#[test]
fn compare_fractional_powers() -> Test {
    for (j, m) in [
        ("0.12", 12),
        ("-0.06", 52),
        ("1e-45", 3),
        ("-1e-45", 7),
        ("-1.99999", 2),
        ("51", 365),
    ] {
        let j: Decimal = j.parse()?;
        let expected = effective(&j.to_rational()?, m)?;
        for mode in MODES {
            let mut cx = Context::new(16)?.with_rounding(mode);
            let value = expected.to_decimal(&mut cx);
            let flags = cx.clear_status();
            assert_eq!(cx.effective_rate(&j, m), value, "{j} {m} {mode:?}");
            assert_eq!(cx.status() & Status::INEXACT, flags & Status::INEXACT);
        }
    }
    Ok(())
}

#[test]
fn invert_with_exact_midpoint_comparison() -> Test {
    for (i, m) in [
        ("0.12", 12),
        ("-0.06", 52),
        ("1e-45", 2),
        ("-1e-45", 7),
        ("-0.99999999", 3),
        ("0.01", 365),
    ] {
        let i: Decimal = i.parse()?;
        let target = i.to_rational()?;
        let mut cx = Context::new(16)?.with_rounding(Rounding::Floor);
        let lo = cx.nominal_rate(&i, m);
        let hi = cx.next_plus(&lo);
        let (a, b) = (lo.to_rational()?, hi.to_rational()?);
        assert!(effective(&a, m)? < target);
        assert!(effective(&b, m)? > target);
        let mid = (&a + &b).checked_div(&Decimal::from(2).to_rational()?)?;
        let center = effective(&mid, m)?;
        assert_ne!(center, target);
        // Pick a rational strictly in the same half of the adjacent gap.
        let same_side = if center < target { b } else { a };
        let proxy = (mid + same_side).checked_div(&Decimal::from(2).to_rational()?)?;
        for mode in MODES {
            let mut cx = Context::new(16)?.with_rounding(mode);
            let expected = proxy.to_decimal(&mut cx);
            cx.clear_status();
            assert_eq!(cx.nominal_rate(&i, m), expected, "{i} {m} {mode:?}");
            assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}

#[test]
fn exact_and_boundary_rates() -> Test {
    let mut cx = Context::UNLIMITED;
    let j = Decimal::new(12, 2);
    let i = cx.effective_rate(&j, 12);
    assert_eq!(i, "0.126825030131969720661201".parse()?);
    assert_eq!(cx.nominal_rate(&i, 12), j);
    assert_eq!(cx.effective_rate(&Decimal::from(-12), 12), -Decimal::ONE);
    assert_eq!(cx.nominal_rate(&-Decimal::ONE, 12), Decimal::from(-12));
    assert_eq!(cx.nominal_rate(&j, 1), j);
    assert_eq!(cx.effective_rate(&j, 1), j);
    assert!(cx.clear_status().is_empty());
    assert!(cx.nominal_rate(&j, 12).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert!(cx.effective_rate(&Decimal::ONE, 3).is_nan());
    assert!(cx.clear_status().contains(Status::INVALID_OPERATION));
    for n in [1, 12, 1024] {
        let zero: Decimal = "-0.00".parse()?;
        assert!(cx.nominal_rate(&zero, n).total_cmp(&zero).is_eq());
        assert!(cx.effective_rate(&zero, n).total_cmp(&zero).is_eq());
    }
    Ok(())
}

#[test]
fn domains_and_limits() -> Test {
    let mut cx = Context::new(6)?;
    for (v, m) in [("-4", 3), ("Infinity", 12), ("1", 0), ("sNaN", 12)] {
        let rate: Decimal = v.parse()?;
        assert!(cx.nominal_rate(&rate, m).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        assert!(cx.effective_rate(&rate, m).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    cx.traps = Status::INSUFFICIENT_STORAGE;
    for (v, m) in [("1e-100001", 12), ("1e100001", 12), ("0.02", 1025)] {
        let rate: Decimal = v.parse()?;
        assert!(cx.nominal_rate(&rate, m).is_nan());
        assert_eq!(cx.check(), Err(Status::INSUFFICIENT_STORAGE));
        cx.clear_status();
        assert!(cx.effective_rate(&rate, m).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn restricted_context() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-3, 3)?;
    let rate = Decimal::new(-1, 10);
    cx.raise(Status::DIVISION_BY_ZERO);
    let nominal = cx.nominal_rate(&rate, 12);
    assert!(nominal.is_zero() && nominal.is_sign_negative());
    assert!(
        cx.clear_status()
            .contains(Status::UNDERFLOW | Status::DIVISION_BY_ZERO)
    );
    assert!(cx.effective_rate(&Decimal::from(1000), 12).is_infinite());
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn bound_aligned_power_difference() -> Test {
    // Squaring (10^30000 + 1) * 10^30000 needs 60001 coefficient
    // digits. Subtracting 2^2 would expand 120001 decimal positions.
    let mut exact = Context::UNLIMITED;
    let base = exact.add(
        &"1e60000".parse::<Decimal>()?,
        &"1e30000".parse::<Decimal>()?,
    );
    let j = exact.sub(&base, &Decimal::from(2));
    assert!(exact.effective_rate(&j, 2).is_nan());
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    let mut cx = Context::new(100_001)?;
    assert!(cx.effective_rate(&Decimal::ONE, 3).is_nan());
    assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}
