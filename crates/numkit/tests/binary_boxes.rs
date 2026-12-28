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
