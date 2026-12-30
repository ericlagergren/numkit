//! Arctangent reduction, alternating remainders and limiting angles.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, Interval,
    MAX_EXPONENT, MAX_PRECISION, Rounding, Status,
};

type E = ExtendedInterval<D>;
type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn mpfr_images_and_status() -> Test {
    let mut count = 0;
    for line in include_str!("interval_inverse.txt").lines() {
        let mut fields = line.split_whitespace();
        let [op, a, b, _, _, lo, hi] = [(); 7].map(|_| fields.next().unwrap_or_default());
        if op != "atan" {
            continue;
        }
        let x = I::new(a.parse()?, b.parse()?)?;
        let (lo, hi) = (lo.parse()?, hi.parse()?);
        for p in [7, 16, 34, 70] {
            let mut cx = Context::new(p)?
                .with_rounding(Rounding::Down)
                .with_traps(Status::INEXACT);
            cx.raise(Status::OVERFLOW);
            let lower = cx.with_rounding(Rounding::Floor).round(&lo);
            let upper = cx.with_rounding(Rounding::Ceiling).round(&hi);
            let y = I::new(lower, upper)?;
            assert_eq!(x.atan_with(&mut cx)?, y, "{p} {line}");
            assert_eq!(cx.rounding, Rounding::Down);
            assert_eq!(cx.check(), Err(Status::INEXACT));
            assert!(cx.status().contains(Status::ROUNDED | Status::OVERFLOW));
            count += 1;
        }
    }
    assert_eq!(count, 4);
    Ok(())
}

#[test]
fn reductions_and_reflection() -> Test {
    // The arguments exercise the direct series, half angle, reciprocal
    // and an argument whose correction to π/2 is below working precision.
    let mut cx = Context::new(20)?;
    for (x, lower, places) in [
        ("0.5", 46_364_760_900_080_611_621, 20),
        ("0.500001", 46_364_840_900_048_611_617, 20),
        ("1", 78_539_816_339_744_830_961, 20),
        ("1.000001", 78_539_866_339_719_830_969, 20),
        ("2", 11_071_487_177_940_905_030, 19),
        ("10", 14_711_276_743_037_345_918, 19),
        ("1e80", 15_707_963_267_948_966_192, 19),
    ] {
        let point = I::singleton(x.parse()?)?;
        let y = I::new(D::new(lower, places), D::new(lower + 1, places))?;
        assert_eq!(point.atan_with(&mut cx)?, y, "{x}");
        let negative = point.try_neg()?;
        assert_eq!(negative.atan_with(&mut cx)?, y.try_neg()?, "-{x}");
    }
    Ok(())
}

#[test]
fn tiny_arguments_and_subnormal_reciprocal() -> Test {
    let mut cx = Context::new(5)?;
    for k in [5, 6, 7, 500] {
        let a = D::new(1, k);
        let point = I::singleton(a.clone())?;
        let expected = I::new(D::new(99999, k + 5), a)?;
        assert_eq!(point.atan_with(&mut cx)?, expected);
        let negative = point.try_neg()?;
        let y = expected.try_neg()?;
        assert_eq!(negative.atan_with(&mut cx)?, y);
    }
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let tiny = I::singleton(D::new(-1, 500))?;
    let (lo, hi) = tiny.atan_with(&mut cx)?.into_bounds();
    assert_eq!(lo, D::new(-1, 4));
    assert!(hi.is_zero() && hi.is_sign_negative());
    assert!(cx.clear_status().contains(Status::UNDERFLOW));

    // Even the working reciprocal rounds to zero on one side. A
    // nonnegative correction still encloses the displacement from π/2.
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + MAX_PRECISION as i64)?;
    let x = I::singleton(huge)?;
    let expected = I::new(D::new(157, 2), D::new(158, 2))?;
    assert_eq!(x.atan_with(&mut cx)?, expected);
    assert!(cx.status().contains(Status::UNDERFLOW));
    assert!(!cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn rays_and_decorations() -> Test {
    let mut cx = Context::new(6)?;
    let limit = D::new(157080, 5);
    let both = E::new(Some(-&limit), Some(limit.clone()));
    let expected = both.weaken(Decoration::Dac);
    assert_eq!(E::entire().atan_with(&mut cx)?, expected);
    let left = E::new(None, Some(-D::ONE));
    let right = E::new(Some(D::ONE), None).weaken(Decoration::Def);
    let y = E::new(Some(-&limit), Some(D::new(-785398, 6)));
    let z = E::new(Some(D::new(785398, 6)), Some(limit));
    assert_eq!(left.atan_with(&mut cx)?, y.weaken(Decoration::Dac));
    assert_eq!(right.atan_with(&mut cx)?, z.weaken(Decoration::Def));
    let zero = E::new(Some(-D::ZERO), Some(D::ZERO));
    let weak = zero.weaken(Decoration::Trv);
    assert_eq!(weak.atan_with(&mut cx)?, weak);
    Ok(())
}

#[test]
fn signed_zero_and_work_limits() -> Test {
    let zero = I::new(-D::ZERO, D::ZERO)?;
    let one = I::singleton(D::ONE)?;
    for mut cx in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        let (lo, hi) = zero.atan_with(&mut cx)?.into_bounds();
        assert!(lo.is_zero() && lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
        for x in [E::empty(), E::nai()] {
            assert_eq!(x.atan_with(&mut cx)?, x);
        }
        assert!(cx.status().is_empty());
        assert_eq!(one.atan_with(&mut cx), Err(ConversionError::Range));
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        let result = E::entire().atan_with(&mut cx);
        assert_eq!(result, Err(ConversionError::Range));
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }

    let p = 4100;
    let mut cx = Context::new(p)?;
    let small = D::new(1, 2);
    let y = I::singleton(small.clone())?.atan_with(&mut cx)?;
    let atan_lo_200 = Context::new(200)?
        .with_rounding(Rounding::Floor)
        .atan_certified(&small);
    let atan_hi_200 = Context::new(200)?
        .with_rounding(Rounding::Ceiling)
        .atan_certified(&small);
    assert!(I::new(atan_lo_200, atan_hi_200)?.encloses(y.clone()));
    assert!(y.width_with(&mut Context::new(16)?)? <= D::new(1, p as i32));

    let full = E::entire().atan_with(&mut cx)?;
    let (Some(e_lo), Some(e_hi)) = full.into_bounds().ok_or("missing bounds")? else {
        return Err("expected bounded range for atan(entire)".into());
    };
    assert_eq!(e_lo, -&e_hi);
    let half_pi_lo_200 = Context::new(200)?
        .with_rounding(Rounding::Floor)
        .atan2_certified(&D::ONE, &D::ZERO);
    let half_pi_hi_200 = Context::new(200)?
        .with_rounding(Rounding::Ceiling)
        .atan2_certified(&D::ONE, &D::ZERO);
    assert!(e_hi >= half_pi_lo_200 && e_hi <= half_pi_hi_200);
    Ok(())
}

#[test]
fn recenter_and_clamp_balls() -> Test {
    let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    let point = Ball::new(D::ONE, D::ZERO)?;
    let y = point.atan_with(&mut cx)?;
    assert!(y.contains(&D::new(7853, 4)));
    assert_eq!(y.into_parts(), (D::new(7854, 4), D::new(1, 4)));
    let unit = Ball::new(D::ZERO, D::ONE)?;
    let z = unit.atan_with(&mut cx)?;
    assert_eq!(z.into_parts(), (D::ZERO, D::new(7854, 4)));
    assert_eq!(cx.rounding, Rounding::Floor);
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    for center in [-D::ZERO, D::ZERO] {
        let point = Ball::new(center.clone(), D::ZERO)?;
        let (c, r) = point.atan_with(&mut cx)?.into_parts();
        assert!(c.is_zero() && r.is_zero());
        assert_eq!(c.is_sign_negative(), center.is_sign_negative());
        assert_eq!((c.exponent(), r.exponent()), (-2, -2));
        assert_eq!(cx.clear_status(), Status::CLAMPED);
    }
    Ok(())
}
