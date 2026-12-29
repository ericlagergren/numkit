//! Inverse hyperbolic images on finite decimal intervals.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, Context, ConversionError, Decimal as D, Interval, MAX_EXPONENT, Rounding, Status,
};

type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn mpfr_images() -> Test {
    let mut count = 0;
    for line in include_str!("interval_inverse.txt").lines() {
        let mut fields = line.split_whitespace();
        let [op, a, b, _, _, lo, hi] = [(); 7].map(|_| fields.next().unwrap_or_default());
        let evaluate = match op {
            "asinh" => I::asinh_with,
            "acosh" => I::acosh_with,
            "atanh" => I::atanh_with,
            _ => continue,
        };
        let x = I::new(a.parse()?, b.parse()?)?;
        let (lo, hi) = (lo.parse()?, hi.parse()?);
        for p in [7, 16, 34, 70] {
            let mut cx = Context::new(p)?
                .with_rounding(Rounding::Down)
                .with_traps(Status::INEXACT);
            cx.raise(Status::OVERFLOW);
            let lower = cx.with_rounding(Rounding::Floor).round(&lo);
            let upper = cx.with_rounding(Rounding::Ceiling).round(&hi);
            let expected = I::new(lower, upper)?;
            assert_eq!(evaluate(&x, &mut cx)?, expected, "{p} {line}");
            assert_eq!(cx.rounding, Rounding::Down);
            assert_eq!(cx.check(), Err(Status::INEXACT));
            assert!(cx.status().contains(Status::OVERFLOW | Status::ROUNDED));
            count += 1;
        }
    }
    assert_eq!(count, 12);
    Ok(())
}

#[test]
fn domains_and_exact_cases() -> Test {
    let mut cx = Context::UNLIMITED;
    let half = D::new(5, 1);
    let below = I::new(half.clone(), D::from(2))?;
    assert_eq!(below.acosh_with(&mut cx), Err(ConversionError::Invalid));
    let left = I::new(-D::ONE, half.clone())?;
    let right = I::new(half, D::ONE)?;
    for invalid in [left, right, below] {
        let result = invalid.atanh_with(&mut cx);
        assert_eq!(result, Err(ConversionError::Invalid));
    }
    let zero = I::new(-D::ZERO, D::ZERO)?;
    let one = I::singleton(D::ONE)?;
    assert_eq!(one.acosh_with(&mut cx)?, zero);
    for value in [zero.asinh_with(&mut cx)?, zero.atanh_with(&mut cx)?] {
        let (lo, hi) = value.into_bounds();
        assert!(lo.is_zero() && lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
    }
    assert!(cx.status().is_empty());

    let two = I::singleton(D::from(2))?;
    let small = I::singleton(D::new(5, 1))?;
    for mut limited in [cx, Context::new(Context::MAX_PRECISION)?] {
        assert_eq!(one.asinh_with(&mut limited), Err(ConversionError::Range));
        assert_eq!(limited.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert_eq!(two.acosh_with(&mut limited), Err(ConversionError::Range));
        assert_eq!(limited.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert_eq!(small.atanh_with(&mut limited), Err(ConversionError::Range));
        assert_eq!(limited.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn tiny_corrections() -> Test {
    let mut cx = Context::new(5)?;
    for k in [5, 500] {
        let a = D::new(1, k);
        let positive = I::singleton(a.clone())?;
        let negative = I::singleton(-&a)?;
        let asinh = I::new(D::new(99999, k + 5), a.clone())?;
        let atanh = I::new(a, D::new(10001, k + 4))?;
        assert_eq!(positive.asinh_with(&mut cx)?, asinh);
        assert_eq!(positive.atanh_with(&mut cx)?, atanh);
        assert_eq!(negative.asinh_with(&mut cx)?, asinh.try_neg()?);
        assert_eq!(negative.atanh_with(&mut cx)?, atanh.try_neg()?);
    }
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let tiny = I::singleton(D::new(-1, 500))?;
    let (lo, hi) = tiny.asinh_with(&mut cx)?.into_bounds();
    assert_eq!(lo, D::new(-1, 4));
    assert!(hi.is_zero() && hi.is_sign_negative());
    assert!(cx.status().contains(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn cancellation_and_range() -> Test {
    let mut cx = Context::new(8)?;
    // Preserve distances of 10^-500 on opposite sides of one.
    let above = I::singleton(format!("1.{}1", "0".repeat(499)).parse()?)?;
    let below = I::singleton(format!("0.{}", "9".repeat(500)).parse()?)?;
    let acosh = I::new(D::new(14142135, 257), D::new(14142136, 257))?;
    let atanh = I::new(D::new(57599284, 5), D::new(57599285, 5))?;
    assert_eq!(above.acosh_with(&mut cx)?, acosh);
    assert_eq!(below.atanh_with(&mut cx)?, atanh);
    let negative = below.try_neg()?;
    assert_eq!(negative.atanh_with(&mut cx)?, atanh.try_neg()?);

    // The input fits, its square does not. Both results lie between
    // the same neighbors of MAX_EXPONENT * ln(10) + ln(2).
    let huge = I::singleton(format!("1e{MAX_EXPONENT}").parse()?)?;
    let expected = I::new(D::new(23025850, -11), D::new(23025851, -11))?;
    assert_eq!(huge.asinh_with(&mut cx)?, expected);
    assert_eq!(huge.acosh_with(&mut cx)?, expected);
    assert!(!cx.status().contains(Status::OVERFLOW));

    let mut narrow = Context::new(3)?.with_exponents(-2, 1)?;
    let result = huge.asinh_with(&mut narrow);
    assert_eq!(result, Err(ConversionError::Range));
    assert!(narrow.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn recenter_and_check_ball_domains() -> Test {
    let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    // All three values equal ln(2). At four digits the midpoint
    // 0.69315 rounds to 0.6932 and a full gap is needed.
    let x = Ball::new(D::new(75, 2), D::ZERO)?;
    let y = Ball::new(D::new(125, 2), D::ZERO)?;
    let z = Ball::new(D::new(6, 1), D::ZERO)?;
    for image in [
        x.asinh_with(&mut cx)?,
        y.acosh_with(&mut cx)?,
        z.atanh_with(&mut cx)?,
    ] {
        assert!(image.contains(&D::new(6931, 4)));
        assert_eq!(image.into_parts(), (D::new(6932, 4), D::new(1, 4)));
    }
    assert_eq!(cx.rounding, Rounding::Floor);
    let invalid = Ball::new(D::ONE, D::ONE)?;
    assert_eq!(invalid.acosh_with(&mut cx), Err(ConversionError::Invalid));
    // The outward upper endpoint reaches the pole at one.
    let near = Ball::new(D::new(99999, 5), D::ZERO)?;
    assert_eq!(near.atanh_with(&mut cx), Err(ConversionError::Invalid));

    let mut cx = Context::new(5)?;
    let tiny = Ball::new(D::new(1, 500), D::ZERO)?;
    assert_eq!(tiny.asinh_with(&mut cx)?.radius(), &D::new(1, 505));
    assert_eq!(tiny.atanh_with(&mut cx)?.radius(), &D::new(1, 504));
    Ok(())
}

#[test]
fn odd_functions_keep_point_zero_signs() -> Test {
    for x in [D::ZERO, -D::ZERO] {
        for r in [D::ZERO, -D::ZERO] {
            let point = Ball::new(x.clone(), r)?;
            for f in [Ball::<D>::asinh_with, Ball::<D>::atanh_with] {
                let mut cx = Context::UNLIMITED;
                let image = f(&point, &mut cx)?;
                assert!(image.is_singleton() && image.center().is_zero());
                assert_eq!(image.center().is_sign_negative(), x.is_sign_negative());
                assert!(cx.status().is_empty());

                let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
                let (center, radius) = f(&point, &mut cx)?.into_parts();
                assert!(center.is_zero() && radius.is_zero());
                assert_eq!(center.is_sign_negative(), x.is_sign_negative());
                assert!(!radius.is_sign_negative());
                assert_eq!((center.exponent(), radius.exponent()), (-2, -2));
                assert_eq!(cx.status(), Status::CLAMPED);
            }
        }
    }
    Ok(())
}
