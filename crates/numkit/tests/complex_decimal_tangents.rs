//! Inverse tangent branches, poles and independent GNU MPC checks.
#![cfg(feature = "alloc")]

use numkit::{Complex, Context, ConversionError, Decimal, MAX_EXPONENT, Rounding, Status};

type Z = Complex<Decimal>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn mpc_components_and_signed_cuts() -> Test {
    let mut count = 0;
    for line in include_str!("complex_decimal_tangents.txt").lines() {
        let numbers = line
            .split_ascii_whitespace()
            .map(str::parse::<Decimal>)
            .collect::<Result<Vec<_>, _>>()?;
        let [x, y, expected @ ..] = numbers.as_slice() else {
            panic!("missing input")
        };
        assert_eq!(expected.len(), 4);
        let z = Z::new(x.clone(), y.clone());
        for p in [7, 34, 68] {
            for mode in [
                Rounding::HalfEven,
                Rounding::Floor,
                Rounding::Ceiling,
                Rounding::ZeroFiveUp,
            ] {
                let mut cx = Context::new(p)?.with_rounding(mode);
                let a = z.atanh_with(&mut cx)?;
                let b = z.atan_with(&mut cx)?;
                for (i, (v, reference)) in [a.re, a.im, b.re, b.im].iter().zip(expected).enumerate()
                {
                    assert_eq!(
                        *v,
                        cx.round(reference),
                        "{z} part {i} at {p} digits {mode:?}"
                    );
                    assert_eq!(
                        v.is_sign_negative(),
                        reference.is_sign_negative(),
                        "{z} part {i}"
                    );
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 24 * 4 * 3 * 4);
    Ok(())
}

#[test]
fn signed_origins_and_poles() -> Test {
    let mut cx = Context::new(30)?;
    for x in [Decimal::ZERO, -Decimal::ZERO] {
        for y in [Decimal::ZERO, -Decimal::ZERO] {
            let z = Z::new(x.clone(), y.clone());
            for result in [z.atanh_with(&mut cx)?, z.atan_with(&mut cx)?] {
                assert!(result.re.is_zero() && result.im.is_zero());
                assert_eq!(result.re.is_sign_negative(), x.is_sign_negative());
                assert_eq!(result.im.is_sign_negative(), y.is_sign_negative());
            }
        }
        for one in [Decimal::ONE, -Decimal::ONE] {
            assert_eq!(
                Z::new(one.clone(), x.clone()).atanh_with(&mut cx),
                Err(ConversionError::DivisionByZero)
            );
            assert_eq!(
                Z::new(x.clone(), one).atan_with(&mut cx),
                Err(ConversionError::DivisionByZero)
            );
        }
    }
    for bad in [Decimal::INFINITY, Decimal::NAN] {
        assert_eq!(
            Z::new(Decimal::ONE, bad.clone()).atanh_with(&mut cx),
            Err(ConversionError::NonFinite)
        );
        assert_eq!(
            Z::new(bad, Decimal::ONE).atan_with(&mut cx),
            Err(ConversionError::NonFinite)
        );
    }
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn signed_origin_obeys_exponent_limits() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    for (input, exponent) in [("-0e-99", -4), ("-0e99", 2)] {
        let zero: Decimal = input.parse()?;
        let z = Z::new(Decimal::ZERO, zero.clone());
        let w = Z::new(zero, Decimal::ZERO);
        let im = z.atanh_with(&mut cx)?.im;
        assert_eq!(cx.clear_status(), Status::CLAMPED);
        let re = w.atan_with(&mut cx)?.re;
        assert_eq!(cx.clear_status(), Status::CLAMPED);
        for value in [im, re] {
            assert!(value.is_zero() && value.is_sign_negative());
            assert_eq!(value.exponent(), exponent);
        }
    }
    Ok(())
}

#[test]
fn scaling_and_status() -> Test {
    let mut cx = Context::new(30)?;
    let large: Decimal = format!("1e{}", MAX_EXPONENT - 1).parse()?;
    let tiny: Decimal = format!("5e-{}", MAX_EXPONENT).parse()?;
    let z = Z::new(large.clone(), -large);
    let a = z.atanh_with(&mut cx)?;
    let b = z.atan_with(&mut cx)?;
    assert_eq!(a.re, tiny);
    assert_eq!(b.im, -tiny);
    assert_eq!(a.im, -b.re);
    assert!(cx.status().contains(Status::INEXACT));
    let z = Z::new(Decimal::ONE, Decimal::new(1, 60));
    let mut narrow = Context::new(10)?.with_exponents(-2, 2)?;
    let a = z.atanh_with(&mut narrow)?;
    assert!(a.re.is_finite() && a.im.is_finite());
    assert!(
        !narrow
            .status()
            .intersects(Status::UNDERFLOW | Status::OVERFLOW)
    );
    Ok(())
}

#[test]
fn work_limits_and_reuse() -> Test {
    let z = Z::new(Decimal::ONE, Decimal::ONE);
    for mut cx in [Context::UNLIMITED, Context::new(100_001)?] {
        assert_eq!(z.atan_with(&mut cx), Err(ConversionError::Range));
        assert!(cx.clear_status().contains(Status::INSUFFICIENT_STORAGE));
    }
    let mut cx = Context::new(10)?.with_exponents(-2, 2)?;
    cx.rounding = Rounding::Floor;
    let small = Z::new(-Decimal::new(1, 60), Decimal::ONE);
    assert_eq!(small.atanh_with(&mut cx)?.re, -Decimal::new(1, 11));
    assert!(cx.status().contains(Status::UNDERFLOW));
    assert!(z.atanh_with(&mut cx).is_ok());
    assert_eq!(cx.exponents(), (-2, 2));
    assert_eq!(cx.rounding, Rounding::Floor);
    assert_eq!(cx.precision(), 10);
    Ok(())
}

#[test]
fn directed_cubic_corrections() -> Test {
    for p in [7, 34] {
        let mut floor = Context::new(p)?.with_rounding(Rounding::Floor);
        let mut ceiling = Context::new(p)?.with_rounding(Rounding::Ceiling);
        for e in [144, 197, 245, 256] {
            let t = Decimal::new(1, e);
            let below = floor.next_minus(&t);
            let above = ceiling.next_plus(&t);
            // atanh(t + it) = (t - 2t³/3) + i(t + 2t³/3) + O(t⁵).
            let z = Z::new(t.clone(), t.clone());
            assert_eq!(z.atanh_with(&mut floor)?.re, below);
            assert_eq!(z.atanh_with(&mut ceiling)?.im, above);
            assert_eq!(z.atan_with(&mut floor)?.im, below);
            assert_eq!(z.atan_with(&mut ceiling)?.re, above);
            // On the cut the real part is atanh(t) = t + t³/3 + O(t⁵).
            let large: Decimal = format!("1e{e}").parse()?;
            let cut = Z::new(large, -Decimal::ZERO);
            assert_eq!(cut.atanh_with(&mut ceiling)?.re, above);
            // The cubic term of Re atanh(t + iy) has the sign of 1 − 3y².
            let z = Z::new(t.clone(), Decimal::ONE);
            assert_eq!(
                z.atanh_with(&mut floor)?.re,
                floor.next_minus(&Decimal::new(5, e + 1))
            );
            let z = Z::new(t, Decimal::new(5, 1));
            assert_eq!(
                z.atanh_with(&mut ceiling)?.re,
                ceiling.next_plus(&Decimal::new(8, e + 1))
            );
        }
    }
    Ok(())
}
