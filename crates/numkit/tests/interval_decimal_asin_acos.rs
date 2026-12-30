//! Principal angles from exact decimal endpoints and rounded balls.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, Interval,
    MAX_EXPONENT, Rounding, Status,
};

type E = ExtendedInterval<D>;
type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn directed_mpfr_images() -> Test {
    let mut count = 0;
    for line in include_str!("interval_inverse.txt").lines() {
        let mut fields = line.split_whitespace();
        let [op, a, b, _, _, lo, hi] = [(); 7].map(|_| fields.next().unwrap_or_default());
        if !matches!(op, "asin" | "acos") {
            continue;
        }
        let x = I::new(a.parse()?, b.parse()?)?;
        let (lo, hi) = (lo.parse()?, hi.parse()?);
        for p in [7, 16, 34, 70] {
            let mut cx = Context::new(p)?;
            let lower = cx.with_rounding(Rounding::Floor).round(&lo);
            let upper = cx.with_rounding(Rounding::Ceiling).round(&hi);
            let expected = I::new(lower, upper)?;
            let actual = if op == "asin" {
                x.asin_with(&mut cx)?
            } else {
                x.acos_with(&mut cx)?
            };
            assert_eq!(actual, expected, "{p} {line}");
            count += 1;
        }
    }
    assert_eq!(count, 16);
    Ok(())
}

#[test]
fn cancellation_near_one_and_zero() -> Test {
    let mut cx = Context::new(5)?;
    let x = I::singleton(format!("0.{}", "9".repeat(500)).parse()?)?;
    let small = I::new(D::new(14142, 254), D::new(14143, 254))?;
    let half = I::new(D::new(15707, 4), D::new(15708, 4))?;
    let pi = I::new(D::new(31415, 4), D::new(31416, 4))?;
    assert_eq!(x.acos_with(&mut cx)?, small);
    assert_eq!(x.asin_with(&mut cx)?, half);
    let negative = x.clone().try_neg()?;
    assert_eq!(negative.acos_with(&mut cx)?, pi);
    assert_eq!(negative.asin_with(&mut cx)?, half.clone().try_neg()?);

    let t = I::singleton(D::new(1, 500))?;
    let y = I::new(D::new(1, 500), D::new(10001, 504))?;
    assert_eq!(t.asin_with(&mut cx)?, y);
    assert_eq!(t.acos_with(&mut cx)?, half);
    assert_eq!(t.try_neg()?.asin_with(&mut cx)?, y.try_neg()?);

    let mut narrow = Context::new(3)?.with_exponents(-2, 2)?;
    let subnormal = I::new(D::ZERO, D::new(1, 4))?;
    assert_eq!(x.acos_with(&mut narrow)?, subnormal);
    assert!(narrow.status().contains(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn principal_limits_and_flags() -> Test {
    let mut cx = Context::new(5)?
        .with_rounding(Rounding::Down)
        .with_traps(Status::INEXACT);
    for x in [D::ZERO, -D::ZERO, D::ONE, -D::ONE] {
        cx.raise(Status::OVERFLOW);
        let point = I::singleton(x.clone())?;
        let angle = if x.is_zero() {
            point.acos_with(&mut cx)?
        } else {
            point.asin_with(&mut cx)?
        };
        let half = I::new(D::new(15707, 4), D::new(15708, 4))?;
        if x < D::ZERO {
            assert_eq!(angle, half.try_neg()?);
        } else {
            assert_eq!(angle, half);
        }
        assert_eq!(cx.rounding, Rounding::Down);
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert!(
            cx.clear_status()
                .contains(Status::OVERFLOW | Status::ROUNDED)
        );
    }
    Ok(())
}

#[test]
fn exact_results_and_work_limits() -> Test {
    let zero = I::new(-D::ZERO, D::ZERO)?;
    let one = I::singleton(D::ONE)?;
    for mut cx in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        let (lo, hi) = zero.asin_with(&mut cx)?.into_bounds();
        assert!(lo.is_zero() && lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
        let (lo, hi) = one.acos_with(&mut cx)?.into_bounds();
        for y in [lo, hi] {
            assert!(y.is_zero() && !y.is_sign_negative());
        }
        assert!(cx.status().is_empty());
        assert_eq!(one.asin_with(&mut cx), Err(ConversionError::Range));
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert_eq!(zero.acos_with(&mut cx), Err(ConversionError::Range));
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }

    let p = 4100;
    let mut cx = Context::new(p)?;
    let small = D::new(1, 2);
    let small_i = I::singleton(small.clone())?;

    let s = small_i.asin_with(&mut cx)?;
    let asin_lo_200 = Context::new(200)?
        .with_rounding(Rounding::Floor)
        .asin_certified(&small);
    let asin_hi_200 = Context::new(200)?
        .with_rounding(Rounding::Ceiling)
        .asin_certified(&small);
    assert!(I::new(asin_lo_200, asin_hi_200)?.encloses(s.clone()));
    assert!(s.width_with(&mut Context::new(16)?)? <= D::new(1, p as i32));

    let near_one = D::new(99, 2);
    let c = I::singleton(near_one.clone())?.acos_with(&mut cx)?;
    let acos_lo_200 = Context::new(200)?
        .with_rounding(Rounding::Floor)
        .acos_certified(&near_one);
    let acos_hi_200 = Context::new(200)?
        .with_rounding(Rounding::Ceiling)
        .acos_certified(&near_one);
    assert!(I::new(acos_lo_200, acos_hi_200)?.encloses(c.clone()));
    assert!(c.width_with(&mut Context::new(16)?)? <= D::new(1, p as i32 - 2));
    Ok(())
}

#[test]
fn clip_exact_endpoints_and_reverse_extrema() -> Test {
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let x = I::new(-D::ONE, huge.clone())?;
    let mut cx = Context::UNLIMITED;
    assert_eq!(x.asin_with(&mut cx), Err(ConversionError::Invalid));
    assert_eq!(x.acos_with(&mut cx), Err(ConversionError::Invalid));
    for a in [E::empty(), E::nai()] {
        assert_eq!(a.asin_with(&mut cx)?, a);
        assert_eq!(a.acos_with(&mut cx)?, a);
    }
    let lo = E::new(None, Some(-&huge));
    let hi = E::new(Some(huge.clone()), None);
    for a in [lo, hi] {
        assert_eq!(a.asin_with(&mut cx)?, E::empty());
        assert_eq!(a.acos_with(&mut cx)?, E::empty());
    }
    let right = E::new(Some(D::ONE), Some(huge));
    let zero = E::new(Some(D::ZERO), Some(D::ZERO));
    assert_eq!(right.acos_with(&mut cx)?, zero.weaken(Decoration::Trv));
    assert!(cx.status().is_empty());

    let mut cx = Context::new(5)?;
    let end = D::new(15708, 4);
    let sine = E::new(Some(-&end), Some(end));
    let cosine = E::new(Some(D::ZERO), Some(D::new(31416, 4)));
    let entire = E::entire();
    assert_eq!(entire.asin_with(&mut cx)?, sine.weaken(Decoration::Trv));
    assert_eq!(entire.acos_with(&mut cx)?, cosine.weaken(Decoration::Trv));

    let unit = E::new(Some(D::ZERO), Some(D::ONE)).weaken(Decoration::Def);
    let expected = E::new(Some(D::ZERO), Some(D::new(15708, 4)));
    assert_eq!(unit.acos_with(&mut cx)?, expected.weaken(Decoration::Def));
    let clipped = E::new(Some(D::ZERO), None);
    let expected = E::new(Some(D::ZERO), Some(D::new(15708, 4)));
    assert_eq!(
        clipped.asin_with(&mut cx)?,
        expected.weaken(Decoration::Trv)
    );
    Ok(())
}

#[test]
fn outward_ball_input_touches_the_boundary() -> Test {
    let mut cx = Context::new(5)?;
    let b = Ball::new(D::new(999998, 6), D::new(1, 6))?;
    let x = I::new(D::new(99999, 5), D::ONE)?;
    assert_eq!(b.interval_with(&mut cx)?, x);
    let sine = b.asin_with(&mut cx)?;
    assert_eq!(sine.into_parts(), (D::new(15686, 4), D::new(23, 4)));
    let cosine = b.acos_with(&mut cx)?;
    assert_eq!(cosine.into_parts(), (D::new(22361, 7), D::new(22361, 7)));
    let wide = Ball::new(D::ONE, D::new(1, 500))?;
    assert_eq!(wide.asin_with(&mut cx), Err(ConversionError::Invalid));
    assert_eq!(wide.acos_with(&mut cx), Err(ConversionError::Invalid));

    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let zero = Ball::new(-D::ZERO, D::ZERO)?;
    let (center, radius) = zero.asin_with(&mut cx)?.into_parts();
    assert!(center.is_zero() && center.is_sign_negative());
    assert!(radius.is_zero() && !radius.is_sign_negative());
    assert_eq!((center.exponent(), radius.exponent()), (-2, -2));
    assert_eq!(cx.status(), Status::CLAMPED);
    Ok(())
}
