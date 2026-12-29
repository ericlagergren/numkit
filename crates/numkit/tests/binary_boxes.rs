//! Exact comparisons and outward rounding in binary ball arithmetic.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, BigUint, Complex, ConversionError, MAX_EXPONENT, Status,
    binary::{Context, Float},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn dyadic_distances() -> Test {
    let eighths = |n: i32| Float::from(f64::from(n) / 8.);
    for c in -8i32..=8 {
        for r in 0..=8 {
            let a = Ball::new(eighths(c), eighths(r))?;
            for p in -12..=12 {
                let b = Ball::new(eighths(p), eighths(3))?;
                let d = (p - c).abs();
                assert_eq!(a.contains(b.center()), d <= r);
                assert_eq!(a.contains_ball(&b), d + 3 <= r);
                assert_eq!(a.overlaps(&b), d <= r + 3);
            }
        }
    }
    let tiny = Float::from_parts(false, BigUint::ONE, -MAX_EXPONENT + 1)?;
    let unit = Ball::new(Float::ONE, Float::ONE)?;
    assert!(unit.contains(&tiny));
    assert!(!unit.contains(&-tiny));
    Ok(())
}

#[test]
fn binary_box_arithmetic_and_cut() -> Test {
    let mut cx = Context::new(16)?;
    let point = |x| Ball::new(Float::from(x), Float::ZERO);
    let z = Complex::new(point(3)?, point(4)?);
    assert!(z.abs_with(&mut cx)?.contains(&Float::from(5)));
    assert!(z.norm_sqr_with(&mut cx)?.contains(&Float::from(25)));
    let w = z.sqrt_with(&mut cx)?;
    assert!(w.contains(&Complex::new(Float::from(2), Float::ONE)));
    assert!(w.mul_with(&w, &mut cx)?.contains_box(&z));
    assert!(z.div_with(&w, &mut cx)?.overlaps(&w));
    let cut = Complex::new(point(-4)?, point(0)?);
    assert!(cut.sqrt_with(&mut cx)?.im.contains(&Float::from(2)));
    assert!(cut.sqrt_lower_with(&mut cx)?.im.contains(&Float::from(-2)));
    let unit = Ball::new(Float::ONE, Float::ONE)?;
    let origin = Complex::new(unit.clone(), unit);
    assert_eq!(
        z.div_with(&origin, &mut cx),
        Err(ConversionError::DivisionByZero)
    );
    assert!(cx.status().intersects(Status::DIVISION_BY_ZERO));
    Ok(())
}

#[test]
fn independent_corners_at_low_precision() -> Test {
    let mut cx = Context::new(4)?;
    let axis = |x: i32| Ball::new(Float::from(x), Float::ONE);
    let z = Complex::new(axis(5)?, axis(-2)?);
    let w = Complex::new(axis(-3)?, axis(4)?);
    let sum = z.add_with(&w, &mut cx)?;
    let diff = z.sub_with(&w, &mut cx)?;
    let prod = z.mul_with(&w, &mut cx)?;
    let quot = z.div_with(&w, &mut cx)?;
    let point = |x: i32, y: i32| Complex::new(Float::from(x), Float::from(y));
    for (a, b) in [(4, -3), (4, -1), (6, -3), (6, -1)] {
        for (c, d) in [(-4, 3), (-4, 5), (-2, 3), (-2, 5)] {
            assert!(sum.contains(&point(a + c, b + d)));
            assert!(diff.contains(&point(a - c, b - d)));
            assert!(prod.contains(&point(a * c - b * d, a * d + b * c)));
            // Clear the positive denominator to test the exact quotient.
            let norm = Float::from(c * c + d * d);
            for (axis, n) in [(&quot.re, a * c + b * d), (&quot.im, b * c - a * d)] {
                let scaled = Ball::new(axis.center() * &norm, axis.radius() * &norm)?;
                assert!(scaled.contains(&Float::from(n)));
            }
        }
    }
    assert!(z.im.powi_with(2, &mut cx)?.contains(&Float::from(9)));
    assert!(z.im.intersection_with(&w.re, &mut cx)?.is_some());
    assert!(z.im.hull_with(&w.re, &mut cx)?.contains(Float::from(-4)));
    Ok(())
}

/// The previous endpoint path also specifies the intermediate flags
/// and the first unrepresentable bound.
fn projected(
    a: &Ball<Float>,
    b: &Ball<Float>,
    subtract: bool,
    cx: &mut Context,
) -> Result<Ball<Float>, ConversionError> {
    let x = a.interval_with(cx)?;
    let y = b.interval_with(cx)?;
    let interval = if subtract {
        x.sub_with(&y, cx)?
    } else {
        x.add_with(&y, cx)?
    };
    Ball::from_interval_with(interval, cx)
}

#[test]
fn exact_centers_preserve_narrow_radii() -> Test {
    for p in [8, 24, 53, 113, 257, 512] {
        for exp in [-300, 0, 340] {
            let shift = exp - p as i64 - 8;
            let dyadic = |m: i32, e| Float::from_parts(m < 0, m.unsigned_abs().into(), e);
            let x = Ball::new(dyadic(3, exp)?, dyadic(2, shift)?)?;
            let y = Ball::new(dyadic(7, exp)?, dyadic(1, shift)?)?;
            for subtract in [false, true] {
                let mut cx = Context::new(p)?
                    .with_rounding(numkit::Rounding::Floor)
                    .with_traps(Status::INEXACT);
                assert_eq!(cx.div(&Float::ONE, &Float::ZERO), Float::INFINITY);
                let mut reference = cx;
                let wide = projected(&x, &y, subtract, &mut reference)?;
                let z = if subtract {
                    x.sub_with(&y, &mut cx)?
                } else {
                    x.add_with(&y, &mut cx)?
                };
                assert_eq!(z.center(), &dyadic(if subtract { -4 } else { 10 }, exp)?);
                assert_eq!(z.radius(), &dyadic(3, shift)?);
                assert!(wide.contains_ball(&z) && z.radius() < wide.radius());
                assert_eq!(cx.status(), reference.status());
                assert!(cx.status().contains(Status::DIVISION_BY_ZERO));
                assert_eq!(cx.check(), Err(Status::INEXACT));
                assert_eq!(cx.rounding, numkit::Rounding::Floor);
            }
        }
    }
    Ok(())
}

#[test]
fn exact_chain_with_sticky_inexact() -> Test {
    let mut cx = Context::new(8)?;
    let step = Ball::new(Float::from(3), Float::from_parts(false, BigUint::ONE, -15)?)?;
    let mut z = Ball::new(Float::ZERO, Float::ZERO)?;
    for n in 1..=64u32 {
        z = z.add_with(&step, &mut cx)?;
        assert_eq!(z.center(), &Float::from(3 * n));
        assert_eq!(z.radius(), &Float::from_parts(false, n.into(), -15)?);
        assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
    }
    let difference = step.sub_with(&step, &mut cx)?;
    assert_eq!(difference.center(), &Float::ZERO);
    assert_eq!(
        difference.radius(),
        &Float::from_parts(false, BigUint::ONE, -14)?
    );
    Ok(())
}

#[test]
fn rounded_subnormal_and_overflow_keep_endpoint_behavior() -> Test {
    let normal = Context::new(8)?;
    let narrow = normal.with_exponents(-4, 4)?;
    let point = |x: f64| Ball::new(Float::from(x), Float::ZERO);
    let unit = |e| Ball::new(Float::ONE, Float::from_parts(false, BigUint::ONE, e)?);
    for (a, b, subtract, mut cx) in [
        (point(1.)?, point(2f64.powi(-9))?, false, normal),
        (unit(-14)?, unit(-26)?, true, normal),
        (unit(-11)?, unit(-11)?, false, narrow),
        (point(1.)?, point(1. - 2f64.powi(-10))?, true, narrow),
        // The endpoint radius itself becomes subnormal despite an exact zero center.
        (
            point(1. + 2f64.powi(-9))?,
            point(1. + 2f64.powi(-9))?,
            true,
            narrow,
        ),
        (point(24.)?, point(24.)?, false, narrow),
        (unit(-15)?, unit(-16)?, false, Context::UNLIMITED),
    ] {
        let mut reference = cx;
        let want = projected(&a, &b, subtract, &mut reference);
        let got = if subtract {
            a.sub_with(&b, &mut cx)
        } else {
            a.add_with(&b, &mut cx)
        };
        assert_eq!(got, want);
        assert_eq!(cx.status(), reference.status());
    }
    Ok(())
}

#[test]
fn exact_cancellation_still_checks_intermediate_bounds() -> Test {
    let mut cx = Context::new(8)?.with_exponents(-16, 4)?;
    let point = Ball::new(Float::from(1. + 2f64.powi(-9)), Float::ZERO)?;
    let result = point.sub_with(&point, &mut cx)?;
    assert_eq!(result.center(), &Float::ZERO);
    assert!(result.is_singleton());
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);

    // The exact nominal difference is zero, but the upper endpoint 32
    // exceeds the context before subtraction.
    let high = Ball::new(Float::from(31), Float::ONE)?;
    assert_eq!(high.sub_with(&high, &mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}
