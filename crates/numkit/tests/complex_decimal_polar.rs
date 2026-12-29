//! Context polar coordinates and independent reference values.
#![cfg(feature = "alloc")]

use numkit::{Complex, Context, ConversionError, Decimal as D, Rounding, Status};

type Z = Complex<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn both_directions_against_fixed_point_series() -> Test {
    let mut count = 0;
    for row in include_str!("complex_decimal_polar.txt").lines() {
        let numbers = row
            .split_ascii_whitespace()
            .map(str::parse::<D>)
            .collect::<Result<Vec<_>, _>>()?;
        let [x, y, r, t, radius, angle, a, b] = numbers.as_slice() else {
            panic!("missing field")
        };
        let z = Z::new(x.clone(), y.clone());
        for precision in [7, 34, 68] {
            for mode in [
                Rounding::HalfEven,
                Rounding::Floor,
                Rounding::Ceiling,
                Rounding::ZeroFiveUp,
            ] {
                let mut cx = Context::new(precision)?.with_rounding(mode);
                let (magnitude, phase) = z.to_polar_with(&mut cx)?;
                let w = Z::from_polar_with(r, t, &mut cx)?;
                let values = [magnitude, phase, w.re, w.im];
                let expected = [radius, angle, a, b];
                for (v, reference) in values.iter().zip(expected) {
                    assert_eq!(*v, cx.round(reference), "{row} at {precision} {mode:?}");
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 12 * 4 * 3 * 4);
    Ok(())
}

#[test]
fn signed_cuts_and_zero_radius() -> Test {
    let mut cx = Context::new(18)?;
    for lower in [false, true] {
        let im = D::ZERO.with_sign(lower);
        for re in [D::ZERO, D::from(4)] {
            let positive = Z::new(re.clone(), im.clone());
            let negative = Z::new(-&re, im.clone());
            let (r, t) = positive.to_polar_with(&mut cx)?;
            assert_eq!(r, re);
            assert!(t.is_zero());
            assert_eq!(t.is_sign_negative(), lower);
            let (r, t) = negative.to_polar_with(&mut cx)?;
            assert_eq!(r, re);
            assert_eq!(t, cx.pi().with_sign(lower));
        }
        let z = Z::from_polar_with(&-D::ZERO, &im, &mut cx)?;
        assert!(z.re.is_zero() && !z.re.is_sign_negative());
        assert!(z.im.is_zero());
        assert_eq!(z.im.is_sign_negative(), lower);
    }
    let zero = D::new(0, 7);
    let z = Z::from_polar_with(&(-zero), &D::from(2), &mut cx)?;
    assert!(z.re.is_zero() && z.re.is_sign_negative());
    assert!(z.im.is_zero() && !z.im.is_sign_negative());
    assert_eq!((z.re.exponent(), z.im.exponent()), (-7, -7));
    Ok(())
}

#[test]
fn both_outputs_obey_the_context() -> Test {
    let mut cx = Context::new(3)?
        .with_exponents(-2, 2)?
        .with_rounding(Rounding::Floor);
    cx.traps = Status::INEXACT;
    cx.raise(Status::DIVISION_BY_ZERO);
    let r = D::from(1234);
    let z = Z::from_polar_with(&r, &D::new(785398, 6), &mut cx)?;
    assert_eq!(z, Z::new(D::from(872), D::from(872)));
    assert_eq!(cx.exponents(), (-2, 2));
    assert_eq!(cx.check(), Err(Status::INEXACT));
    let flags = Status::DIVISION_BY_ZERO | Status::INEXACT | Status::ROUNDED;
    assert_eq!(cx.clear_status(), flags);

    let large = D::from(10000);
    let z = Z::new(large.clone(), D::new(1, 8));
    assert_eq!(z.to_polar_with(&mut cx), Err(ConversionError::Range));
    let flags = cx.clear_status();
    assert!(flags.contains(Status::OVERFLOW | Status::UNDERFLOW));
    let result = Z::from_polar_with(&large, &D::new(1, 15), &mut cx);
    assert_eq!(result, Err(ConversionError::Range));
    let flags = cx.clear_status();
    assert!(flags.contains(Status::OVERFLOW | Status::UNDERFLOW));

    let angle = -D::new(0, 99);
    let z = Z::from_polar_with(&D::ONE, &angle, &mut cx)?;
    assert_eq!(z.re, D::ONE);
    assert!(z.im.is_zero() && z.im.is_sign_negative());
    assert_eq!(z.im.exponent(), -4);
    assert_eq!(cx.status(), Status::CLAMPED);
    Ok(())
}

#[test]
fn validation_and_storage() -> Test {
    let mut cx = Context::new(12)?;
    cx.raise(Status::ROUNDED);
    for bad in [D::INFINITY, D::NAN, D::SNAN] {
        let z = Z::new(bad.clone(), D::ONE);
        assert_eq!(z.to_polar_with(&mut cx), Err(ConversionError::NonFinite));
        let a = Z::from_polar_with(&bad, &D::ONE, &mut cx);
        let b = Z::from_polar_with(&D::ONE, &bad, &mut cx);
        assert_eq!(a, Err(ConversionError::NonFinite));
        assert_eq!(b, Err(ConversionError::NonFinite));
    }
    let invalid = Z::from_polar_with(&-D::ONE, &D::ZERO, &mut cx);
    assert_eq!(invalid, Err(ConversionError::Invalid));
    assert_eq!(cx.clear_status(), Status::ROUNDED);
    let huge: D = "1e999999999999999".parse()?;
    let exhausted = Z::from_polar_with(&D::ZERO, &huge, &mut cx);
    assert_eq!(exhausted, Err(ConversionError::Range));
    assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}
