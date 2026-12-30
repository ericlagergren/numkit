//! Directed principal angles, including both sides of the branch cut.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, Context, ConversionError, Decimal as D, Interval, MAX_EXPONENT, Rounding, Status,
};

type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn directed_mpfr_rectangles() -> Test {
    let mut count = 0;
    for line in include_str!("interval_inverse.txt").lines() {
        let mut fields = line.split_whitespace();
        let [op, a, b, c, d, lo, hi] = [(); 7].map(|_| fields.next().unwrap_or_default());
        if op != "atan2" {
            continue;
        }
        let y = I::new(a.parse()?, b.parse()?)?;
        let x = I::new(c.parse()?, d.parse()?)?;
        let (lo, hi) = (lo.parse()?, hi.parse()?);
        for p in [7, 16, 34, 70] {
            let mut cx = Context::new(p)?
                .with_rounding(Rounding::Down)
                .with_traps(Status::INEXACT);
            let lower = cx.with_rounding(Rounding::Floor).round(&lo);
            let upper = cx.with_rounding(Rounding::Ceiling).round(&hi);
            let expected = I::new(lower, upper)?;
            cx.raise(Status::OVERFLOW);
            assert_eq!(y.atan2_with(&x, &mut cx)?, expected, "{p} {line}");
            assert_eq!(cx.rounding, Rounding::Down);
            assert_eq!(cx.check(), Err(Status::INEXACT));
            let flags = cx.status();
            assert!(flags.contains(Status::OVERFLOW | Status::ROUNDED));
            count += 1;
        }
    }
    assert_eq!(count, 28);
    Ok(())
}

#[test]
fn both_sides_of_the_cut() -> Test {
    let mut cx = Context::new(5)?;
    let x = I::new(D::from(-3), -D::ONE)?;
    let end = D::new(31416, 4);
    let cut = I::new(-&end, end.clone())?;
    for y in [
        I::new(D::from(-3), D::ZERO)?,
        I::new(-D::ZERO, D::from(3))?,
        I::new(-D::ONE, D::ONE)?,
        I::new(-D::ZERO, D::ZERO)?,
    ] {
        assert_eq!(y.atan2_with(&x, &mut cx)?, cut);
    }
    let above = I::new(D::ZERO, D::from(3))?;
    let expected = I::new(D::new(18925, 4), end.clone())?;
    assert_eq!(above.atan2_with(&x, &mut cx)?, expected);
    let below = I::new(D::from(-3), -D::ZERO)?;
    assert_eq!(below.atan2_with(&x, &mut cx)?, expected.try_neg()?);

    let pi = I::new(D::new(31415, 4), end)?;
    let positive = I::singleton(D::ZERO)?;
    let negative = I::singleton(-D::ZERO)?;
    assert_eq!(positive.atan2_with(&x, &mut cx)?, pi);
    assert_eq!(negative.atan2_with(&x, &mut cx)?, pi.try_neg()?);
    Ok(())
}

#[test]
fn signed_extrema_and_origins() -> Test {
    let mut cx = Context::new(5)?;
    let x = I::new(D::ONE, D::from(3))?;
    let both = I::new(-D::ZERO, D::ZERO)?;
    let upper = I::new(-D::ZERO, D::from(3))?;
    let lower = I::new(D::from(-3), D::ZERO)?;
    let (lo, hi) = upper.atan2_with(&x, &mut cx)?.into_bounds();
    assert!(lo.is_zero() && lo.is_sign_negative());
    assert_eq!(hi, D::new(12491, 4));
    let (lo, hi) = lower.atan2_with(&x, &mut cx)?.into_bounds();
    assert_eq!(lo, D::new(-12491, 4));
    assert!(hi.is_zero() && !hi.is_sign_negative());

    for mut cx in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        let (lo, hi) = both.atan2_with(&x, &mut cx)?.into_bounds();
        assert!(lo.is_zero() && lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
        let invalid = Err(ConversionError::Invalid);
        assert_eq!(upper.atan2_with(&lower, &mut cx), invalid);
        assert_eq!(both.atan2_with(&both, &mut cx), invalid);
        assert!(cx.status().is_empty());
        let range = Err(ConversionError::Range);
        assert_eq!(x.atan2_with(&both, &mut cx), range);
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        let left = I::singleton(-D::ONE)?;
        assert_eq!(both.atan2_with(&left, &mut cx), range);
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }

    let p = 4100;
    let mut cx = Context::new(p)?;
    let hundred = D::from(100);
    let angle = I::singleton(D::ONE)?.atan2_with(&I::singleton(hundred.clone())?, &mut cx)?;
    let lo_200 = Context::new(200)?
        .with_rounding(Rounding::Floor)
        .atan2_certified(&D::ONE, &hundred);
    let hi_200 = Context::new(200)?
        .with_rounding(Rounding::Ceiling)
        .atan2_certified(&D::ONE, &hundred);
    assert!(I::new(lo_200, hi_200)?.encloses(angle.clone()));
    assert!(angle.width_with(&mut Context::new(16)?)? <= D::new(1, p as i32));

    let cut = both.atan2_with(&I::singleton(-D::ONE)?, &mut cx)?;
    let (c_lo, c_hi) = cut.into_bounds();
    assert_eq!(c_lo, -&c_hi);
    let pi_lo_200 = Context::new(200)?
        .with_rounding(Rounding::Floor)
        .atan2_certified(&D::ZERO, &-D::ONE);
    let pi_hi_200 = Context::new(200)?
        .with_rounding(Rounding::Ceiling)
        .atan2_certified(&D::ZERO, &-D::ONE);
    assert!(c_hi >= pi_lo_200 && c_hi <= pi_hi_200);
    Ok(())
}

#[test]
fn tiny_and_unrepresentable_ratios() -> Test {
    let mut cx = Context::new(5)?;
    let tiny = I::singleton(D::new(1, 500))?;
    let one = I::singleton(D::ONE)?;
    let expected = I::new(D::new(99999, 505), D::new(1, 500))?;
    assert_eq!(tiny.atan2_with(&one, &mut cx)?, expected);
    let negative = tiny.try_neg()?;
    assert_eq!(negative.atan2_with(&one, &mut cx)?, expected.try_neg()?);

    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let huge = I::singleton(D::from_parts(false, 1u8.into(), MAX_EXPONENT)?)?;
    let tiny = I::singleton(D::from_parts(false, 1u8.into(), -MAX_EXPONENT)?)?;
    let first = I::new(D::ZERO, D::new(1, 4))?;
    let axis = I::new(D::new(157, 2), D::new(158, 2))?;
    let diagonal = I::new(D::new(785, 3), D::new(786, 3))?;
    assert_eq!(tiny.atan2_with(&huge, &mut cx)?, first);
    assert_eq!(huge.atan2_with(&tiny, &mut cx)?, axis);
    assert_eq!(huge.atan2_with(&huge, &mut cx)?, diagonal);
    assert!(cx.status().contains(Status::UNDERFLOW));
    assert!(!cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn point_balls_select_a_branch_and_recenter() -> Test {
    let right = Ball::new(D::ONE, D::ZERO)?;
    let left = Ball::new(-D::ONE, D::ZERO)?;
    for y in [D::ZERO, -D::ZERO] {
        let point = Ball::new(y.clone(), D::ZERO)?;
        let mut cx = Context::new(5)?;
        let (center, radius) = point.atan2_with(&left, &mut cx)?.into_parts();
        assert_eq!(center.abs(), D::new(31416, 4));
        assert_eq!(center.is_sign_negative(), y.is_sign_negative());
        assert_eq!(radius, D::new(1, 4));

        let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
        let (center, radius) = point.atan2_with(&right, &mut cx)?.into_parts();
        assert!(center.is_zero() && radius.is_zero());
        assert_eq!(center.is_sign_negative(), y.is_sign_negative());
        assert_eq!((center.exponent(), radius.exponent()), (-2, -2));
        assert!(cx.status().contains(Status::CLAMPED));
    }
    let mut cx = Context::new(5)?;
    let span = Ball::new(D::ZERO, D::ONE)?;
    let angle = span.atan2_with(&left, &mut cx)?;
    assert_eq!(angle.into_parts(), (D::ZERO, D::new(31416, 4)));
    let invalid = Err(ConversionError::Invalid);
    assert_eq!(span.atan2_with(&span, &mut cx), invalid);
    Ok(())
}

#[test]
fn tangent_balls_keep_their_side_of_the_cut() -> Test {
    let mut cx = Context::new(5)?;
    let left = Ball::new(-D::ONE, D::ZERO)?;
    for y in [D::ONE, -D::ONE] {
        let tangent = Ball::new(y.clone(), D::ONE)?;
        let (center, radius) = tangent.atan2_with(&left, &mut cx)?.into_parts();
        assert_eq!(center.abs(), D::new(25880, 4));
        assert_eq!(center.is_sign_negative(), y.is_sign_negative());
        assert_eq!(radius, D::new(5536, 4));
    }
    Ok(())
}
