//! Directed hyperbolic functions on finite decimal intervals.
#![cfg(feature = "alloc")]

use numkit::{Ball, Context, ConversionError, Decimal as D, Interval, Rounding, Status};

type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn directed_mpfr_images() -> Test {
    let mut count = 0;
    for line in include_str!("interval_inverse.txt").lines() {
        let mut row = line.split_whitespace();
        let [op, a, b, _, _, lo, hi] = [(); 7].map(|_| row.next().unwrap_or_default());
        let evaluate = match op {
            "sinh" => I::sinh_with,
            "cosh" => I::cosh_with,
            "tanh" => I::tanh_with,
            _ => continue,
        };
        let x = I::new(a.parse()?, b.parse()?)?;
        let (lo, hi) = (lo.parse()?, hi.parse()?);
        for p in [7, 16, 34, 70] {
            let mut cx = Context::new(p)?
                .with_rounding(Rounding::ZeroFiveUp)
                .with_traps(Status::INEXACT);
            cx.raise(Status::OVERFLOW);
            let lower = cx.with_rounding(Rounding::Floor).round(&lo);
            let upper = cx.with_rounding(Rounding::Ceiling).round(&hi);
            let expected = I::new(lower, upper)?;
            assert_eq!(evaluate(&x, &mut cx)?, expected, "{p} {line}");
            assert_eq!(cx.rounding, Rounding::ZeroFiveUp);
            assert_eq!(cx.check(), Err(Status::INEXACT));
            assert!(cx.status().contains(Status::OVERFLOW | Status::ROUNDED));
            count += 1;
        }
    }
    assert_eq!(count, 20);
    Ok(())
}

#[test]
fn signed_zero_and_tiny_arguments() -> Test {
    let mut exact = Context::UNLIMITED;
    let zero = I::new(-D::ZERO, D::ZERO)?;
    let (lo, hi) = zero.sinh_with(&mut exact)?.into_bounds();
    assert!(lo.is_zero() && lo.is_sign_negative());
    assert!(hi.is_zero() && !hi.is_sign_negative());
    assert_eq!(zero.cosh_with(&mut exact)?, I::singleton(D::ONE)?);
    let (lo, hi) = zero.tanh_with(&mut exact)?.into_bounds();
    assert!(lo.is_zero() && lo.is_sign_negative());
    assert!(hi.is_zero() && !hi.is_sign_negative());
    assert!(exact.status().is_empty());

    let mut cx = Context::new(5)?;
    for k in [5, 500] {
        let a = D::new(1, k);
        let next = D::new(10001, k + 4);
        let positive = I::singleton(a.clone())?;
        let negative = I::singleton(-&a)?;
        let prev = D::new(99999, k + 5);
        let tanh = I::new(prev, a.clone())?;
        assert_eq!(positive.tanh_with(&mut cx)?, tanh);
        assert_eq!(negative.tanh_with(&mut cx)?, tanh.try_neg()?);
        let bounds = I::new(a.clone(), next.clone())?;
        assert_eq!(positive.sinh_with(&mut cx)?, bounds);
        assert_eq!(negative.sinh_with(&mut cx)?, I::new(-next, -a)?);
        let cosh = I::new(D::ONE, D::new(10001, 4))?;
        assert_eq!(positive.cosh_with(&mut cx)?, cosh);
        assert_eq!(negative.cosh_with(&mut cx)?, cosh);
    }
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn range_and_precision_limits() -> Test {
    // exp(7) exceeds 999.999 but both half sums fit.
    let x = I::singleton(D::from(7))?;
    let mut cx = Context::new(6)?.with_exponents(-2, 2)?;
    let sinh = I::new(D::new(548316, 3), D::new(548317, 3))?;
    let cosh = I::new(D::new(548317, 3), D::new(548318, 3))?;
    assert_eq!(x.sinh_with(&mut cx)?, sinh);
    assert_eq!(x.cosh_with(&mut cx)?, cosh);
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(cx.exponents(), (-2, 2));

    let tiny = I::singleton(D::new(-1, 500))?;
    let (lo, hi) = tiny.sinh_with(&mut cx)?.into_bounds();
    assert_eq!(lo, D::new(-1, 7));
    assert!(hi.is_zero() && hi.is_sign_negative());
    assert!(cx.clear_status().contains(Status::UNDERFLOW));

    let (lo, hi) = tiny.tanh_with(&mut cx)?.into_bounds();
    assert_eq!(lo, D::new(-1, 7));
    assert!(hi.is_zero() && hi.is_sign_negative());
    assert!(cx.clear_status().contains(Status::UNDERFLOW));

    let large = I::singleton(D::from(10))?;
    assert_eq!(large.sinh_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let huge = I::singleton(D::new(1, -19))?;
    assert_eq!(huge.cosh_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::OVERFLOW));

    for mut limited in [Context::UNLIMITED, Context::new(100_001)?] {
        assert_eq!(x.cosh_with(&mut limited), Err(ConversionError::Range));
        assert_eq!(limited.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert_eq!(x.tanh_with(&mut limited), Err(ConversionError::Range));
        assert_eq!(limited.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn tangent_near_one() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-1, 1)?;
    // The large-argument shortcut starts at 10 for this precision.
    for a in [D::from(7), D::new(999, 2), D::from(10), D::new(1, -19)] {
        let positive = I::singleton(a.clone())?;
        let negative = I::singleton(-a)?;
        let expected = I::new(D::new(999, 3), D::ONE)?;
        assert_eq!(positive.tanh_with(&mut cx)?, expected);
        assert_eq!(negative.tanh_with(&mut cx)?, expected.try_neg()?);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }

    let mut cx = Context::new(3)?.with_exponents(0, 0)?.with_clamp(true);
    let huge = I::singleton(D::new(1, -19))?;
    let (lo, hi) = huge.tanh_with(&mut cx)?.into_bounds();
    assert_eq!(lo, D::new(99, 2));
    assert_eq!(hi, D::ONE);
    assert_eq!(hi.exponent(), -2);
    assert!(!cx.status().contains(Status::OVERFLOW));
    let mut exact = Context::UNLIMITED;
    assert_eq!(huge.tanh_with(&mut exact), Err(ConversionError::Range));
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn recenter_hyperbolic_images() -> Test {
    let mut cx = Context::new(4)?
        .with_rounding(Rounding::Floor)
        .with_traps(Status::INEXACT);
    let unit = Ball::new(D::ZERO, D::ONE)?;
    let sinh = unit.sinh_with(&mut cx)?;
    let cosh = unit.cosh_with(&mut cx)?;
    let tanh = unit.tanh_with(&mut cx)?;
    assert_eq!(sinh.into_parts(), (D::ZERO, D::new(1176, 3)));
    assert_eq!(cosh.into_parts(), (D::new(1272, 3), D::new(272, 3)));
    assert_eq!(tanh.into_parts(), (D::ZERO, D::new(7616, 4)));

    // Each midpoint is a tie. The nearest-even center is the upper
    // endpoint, so the radius must cover the entire gap.
    let point = Ball::new(D::ONE, D::ZERO)?;
    for (y, lo, hi, gap) in [
        (point.sinh_with(&mut cx)?, 1175, 1176, 3),
        (point.cosh_with(&mut cx)?, 1543, 1544, 3),
        (point.tanh_with(&mut cx)?, 7615, 7616, 4),
    ] {
        assert!(y.contains(&D::new(lo, gap)));
        assert_eq!(y.into_parts(), (D::new(hi, gap), D::new(1, gap)));
    }
    assert_eq!(cx.rounding, Rounding::Floor);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    Ok(())
}

#[test]
fn tiny_balls_and_exponent_limits() -> Test {
    let mut cx = Context::new(5)?;
    for sign in [-1, 1] {
        let a = D::new(sign, 500);
        let x = Ball::new(a.clone(), D::ZERO)?;
        let sinh = x.sinh_with(&mut cx)?;
        let cosh = x.cosh_with(&mut cx)?;
        let tanh = x.tanh_with(&mut cx)?;
        assert_eq!(sinh.into_parts(), (a.clone(), D::new(1, 504)));
        assert_eq!(cosh.into_parts(), (D::ONE, D::new(1, 4)));
        assert_eq!(tanh.into_parts(), (a, D::new(1, 505)));
    }

    let mut cx = Context::new(3)?.with_exponents(-1, 1)?;
    let x = Ball::new(D::from(7), D::ZERO)?;
    assert_eq!(x.sinh_with(&mut cx), Err(ConversionError::Range));
    assert_eq!(x.cosh_with(&mut cx), Err(ConversionError::Range));
    let y = x.tanh_with(&mut cx)?;
    assert!(y.contains(&D::new(999, 3)) && y.contains(&D::ONE));
    assert_eq!(y.into_parts(), (D::ONE, D::new(1, 3)));
    assert!(cx.clear_status().contains(Status::OVERFLOW));

    // The upper input endpoint is 100, beyond the caller's range.
    let wide = Ball::new(D::from(99), D::ONE)?;
    assert_eq!(wide.tanh_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn odd_functions_keep_point_zero_signs() -> Test {
    for x in [D::ZERO, -D::ZERO] {
        for r in [D::ZERO, -D::ZERO] {
            let point = Ball::new(x.clone(), r)?;
            for f in [Ball::<D>::sinh_with, Ball::<D>::tanh_with] {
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
