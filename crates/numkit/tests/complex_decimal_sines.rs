//! Complex inverse branches, signed axes and fixed-point reference values.
#![cfg(feature = "alloc")]

use numkit::{Complex, Context, ConversionError, Decimal, Rounding, Status};

type Z = Complex<Decimal>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn reference_components_and_signed_cuts() -> Test {
    let mut count = 0;
    for line in include_str!("complex_decimal_sines.txt").lines() {
        let numbers = line
            .split_ascii_whitespace()
            .map(str::parse::<Decimal>)
            .collect::<Result<Vec<_>, _>>()?;
        let [x, y, expected @ ..] = numbers.as_slice() else {
            panic!("missing input")
        };
        assert_eq!(expected.len(), 8);
        let z = Z::new(x.clone(), y.clone());
        for p in [7, 34, 68] {
            for mode in [
                Rounding::HalfEven,
                Rounding::Floor,
                Rounding::Ceiling,
                Rounding::ZeroFiveUp,
            ] {
                let mut cx = Context::new(p)?.with_rounding(mode);
                let a = z.asin_with(&mut cx)?;
                let b = z.acos_with(&mut cx)?;
                let c = z.asinh_with(&mut cx)?;
                let d = z.acosh_with(&mut cx)?;
                let values = [a.re, a.im, b.re, b.im, c.re, c.im, d.re, d.im];
                for (i, (v, reference)) in values.iter().zip(expected).enumerate() {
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
    assert_eq!(count, 48 * 8 * 3 * 4);
    Ok(())
}

#[test]
fn signed_origin_obeys_exponent_limits() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    for (input, exponent) in [("-0e-99", -4), ("-0e99", 2)] {
        let zero: Decimal = input.parse()?;
        let z = Z::new(zero.clone(), Decimal::ZERO);
        let w = Z::new(Decimal::ZERO, zero);
        let re = z.asin_with(&mut cx)?.re;
        assert_eq!(cx.clear_status(), Status::CLAMPED);
        let im = w.asinh_with(&mut cx)?.im;
        assert_eq!(cx.clear_status(), Status::CLAMPED);
        for value in [re, im] {
            assert!(value.is_zero() && value.is_sign_negative());
            assert_eq!(value.exponent(), exponent);
        }
    }
    Ok(())
}

#[test]
fn cosine_zeros_obey_clamping() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let z = Z::new(Decimal::ONE, "-0.00".parse()?);
    let a = z.acos_with(&mut cx)?;
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    let b = z.acosh_with(&mut cx)?;
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    for value in [&a.re, &a.im, &b.re, &b.im] {
        assert!(value.is_zero());
        assert_eq!(value.exponent(), -2);
    }
    assert!(!a.im.is_sign_negative() && b.im.is_sign_negative());
    let origin = Z::new(Decimal::ZERO, Decimal::ZERO);
    assert_eq!(origin.acosh_with(&mut cx)?.re.exponent(), -2);
    assert!(cx.status().contains(Status::CLAMPED));
    Ok(())
}

#[test]
fn rejects_nonfinite_coordinates_before_evaluation() -> Test {
    let mut cx = Context::new(16)?;
    for bad in [Decimal::NAN, Decimal::INFINITY, -Decimal::INFINITY] {
        let a = Z::new(bad.clone(), Decimal::ONE);
        let b = Z::new(Decimal::ONE, bad);
        for z in [a, b] {
            assert_eq!(z.asin_with(&mut cx), Err(ConversionError::NonFinite));
            assert_eq!(z.acos_with(&mut cx), Err(ConversionError::NonFinite));
            assert_eq!(z.asinh_with(&mut cx), Err(ConversionError::NonFinite));
            assert_eq!(z.acosh_with(&mut cx), Err(ConversionError::NonFinite));
        }
    }
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn caller_limits_and_sticky_flags() -> Test {
    let mut cx = Context::new(8)?
        .with_exponents(-2, 2)?
        .with_rounding(Rounding::Floor);
    cx.raise(Status::DIVISION_BY_ZERO);
    // asin(x+i) has real part x/sqrt(2) + O(x³) near x = 0.
    // At this exponent the caller's least positive quantum is 10⁻⁹.
    let z = Z::new(Decimal::new(-1, 60), Decimal::ONE);
    let value = z.asin_with(&mut cx)?;
    assert_eq!(value.re, Decimal::new(-1, 9));
    assert!(value.im > Decimal::ZERO && value.im < Decimal::ONE);
    let flags = Status::DIVISION_BY_ZERO | Status::UNDERFLOW | Status::INEXACT;
    assert!(cx.status().contains(flags));
    assert_eq!(cx.precision(), 8);
    assert_eq!(cx.exponents(), (-2, 2));
    assert_eq!(cx.rounding, Rounding::Floor);
    Ok(())
}
