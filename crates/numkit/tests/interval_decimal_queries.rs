//! Directed measurements and decimal subdivision at a chosen precision.
#![cfg(feature = "alloc")]

use numkit::{Context, ConversionError, Decimal as D, Interval, MAX_EXPONENT, Rounding, Status};

type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn rational_tenths_grid() -> Test {
    // Endpoints are tenths. In twentieths, the exact mean is a+b.
    // At two significant digits every twentieth below one is exact.
    // Above it the grid has spacing two, and multiples of four win ties.
    let mut cx = Context::new(2)?.with_rounding(Rounding::Up);
    let mut count = 0;
    for a in -39i128..=39 {
        for b in a..=39 {
            let x = I::new(D::new(a, 1), D::new(b, 1))?;
            let mut m = a + b;
            if m.abs() >= 20 && m % 2 != 0 {
                m += if m.rem_euclid(4) == 1 { -1 } else { 1 };
            }
            let mut r = (m - 2 * a).max(2 * b - m);
            if r >= 20 && r % 2 != 0 {
                r += 1;
            }
            let mid = D::new(5 * m, 2);
            assert_eq!(x.midpoint_with(&mut cx)?, mid, "{x}");
            assert_eq!(x.radius_with(&mut cx)?, D::new(5 * r, 2), "{x}");
            let far = a.abs().max(b.abs());
            let near = a.max(-b).max(0);
            let abs = I::new(D::new(near, 1), D::new(far, 1))?;
            assert_eq!(x.abs_with(&mut cx)?, abs);
            let Some((left, right)) = x.bisect_with(&mut cx)? else {
                assert!(m == 2 * a || m == 2 * b);
                count += 1;
                continue;
            };
            assert!(2 * a < m && m < 2 * b);
            assert_eq!(left.as_bounds().1, &mid);
            assert_eq!(right.as_bounds().0, &mid);
            assert_eq!(left.hull(right), x);
            count += 1;
        }
    }
    assert_eq!(count, 3160);
    assert_eq!(cx.rounding, Rounding::Up);
    Ok(())
}

#[test]
fn selected_absolute_extrema() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    for hi in [-D::ONE, D::ONE] {
        let tie = I::new(D::new(-100, 2), hi)?;
        assert_eq!(tie.magnitude_with(&mut cx)?.exponent(), -2);
        assert_eq!(tie.abs_with(&mut cx)?.as_bounds().1.exponent(), -2);
    }
    let x = I::new(D::new(-12345, 3), D::new(-12345, 4))?;
    let reflected = x.clone().try_neg()?;
    for interval in [x, reflected] {
        let abs = I::new(D::new(123, 2), D::new(124, 1))?;
        assert_eq!(interval.abs_with(&mut cx)?, abs);
        assert!(cx.clear_status().contains(Status::INEXACT));
    }
    let huge = D::new(-1, -200);
    let x = I::new(huge, -D::ONE)?;
    assert_eq!(x.mignitude_with(&mut cx)?, D::ONE);
    assert!(cx.status().is_empty());
    assert_eq!(x.magnitude_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let tiny = I::new(D::new(1, 200), D::ONE)?;
    assert_eq!(tiny.magnitude_with(&mut cx)?, D::ONE);
    assert!(cx.status().is_empty());
    let near = tiny.mignitude_with(&mut cx)?;
    assert!(near.is_zero() && !near.is_sign_negative());
    assert!(cx.status().contains(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn adjacent_endpoints_and_missing_midpoint() -> Test {
    let mut cx = Context::new(2)?
        .with_rounding(Rounding::Floor)
        .with_traps(Status::INEXACT);
    let x = I::new(D::new(101, 2), D::new(102, 2))?;
    for y in [&x, &I::singleton(D::new(101, 2))?] {
        assert_eq!(y.midpoint_with(&mut cx), Err(ConversionError::Range));
        assert_eq!(y.radius_with(&mut cx), Err(ConversionError::Range));
        assert_eq!(y.bisect_with(&mut cx), Err(ConversionError::Range));
    }
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.rounding, Rounding::Floor);
    let mut cx = Context::new(3)?.with_rounding(Rounding::Floor);
    assert_eq!(x.midpoint_with(&mut cx)?, D::new(102, 2));
    assert_eq!(x.radius_with(&mut cx)?, D::new(1, 2));
    assert!(x.bisect_with(&mut cx)?.is_none());

    let x = I::new(D::from(100), D::from(103))?;
    assert_eq!(x.midpoint_with(&mut cx)?, D::from(102));
    assert_eq!(x.radius_with(&mut cx)?, D::from(2));
    let Some((a, b)) = x.bisect_with(&mut cx)? else {
        return Err(ConversionError::Invalid.into());
    };
    assert!(b.bisect_with(&mut cx)?.is_none());
    assert_eq!(a.hull(b), x);
    Ok(())
}

#[test]
fn midpoint_and_radius_need_neither_sum_nor_width() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let pos = I::new(D::from(997), D::from(999))?;
    assert_eq!(pos.midpoint_with(&mut cx)?, D::from(998));
    assert_eq!(pos.radius_with(&mut cx)?, D::ONE);
    assert!(!cx.status().contains(Status::OVERFLOW));
    let span = I::new(D::from(-999), D::from(999))?;
    assert_eq!(span.width_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    assert_eq!(span.midpoint_with(&mut cx)?, D::ZERO);
    assert_eq!(span.radius_with(&mut cx)?, D::from(999));
    assert!(cx.clear_status().contains(Status::OVERFLOW));

    let v = D::new(1, -400);
    let x = I::new(-&v, v.clone())?;
    assert_eq!(x.midpoint_with(&mut cx)?, D::ZERO);
    // Exact cancellation leaves a zero whose preferred exponent
    // exceeds the destination's maximum exponent.
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    assert_eq!(x.radius_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let displaced = I::new(v, D::new(2, -400))?;
    assert_eq!(
        displaced.midpoint_with(&mut cx),
        Err(ConversionError::Range)
    );
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn distant_scales_and_ties() -> Test {
    let tiny = D::from_parts(false, 1u8.into(), -MAX_EXPONENT)?;
    let huge = D::from_parts(false, 2u8.into(), MAX_EXPONENT)?;
    let x = I::new(-&tiny, huge.clone())?;
    let mut cx = Context::new(3)?;
    let mid = D::from_parts(false, 1u8.into(), MAX_EXPONENT)?;
    let rad = D::from_parts(false, 101u8.into(), MAX_EXPONENT - 2)?;
    assert_eq!(x.midpoint_with(&mut cx)?, mid);
    assert_eq!(x.radius_with(&mut cx)?, rad);
    let Some((left, right)) = x.bisect_with(&mut cx)? else {
        return Err(ConversionError::Invalid.into());
    };
    assert_eq!(left.hull(right), x);
    assert!(cx.status().contains(Status::INEXACT));

    let mut exact = Context::UNLIMITED;
    assert_eq!(x.midpoint_with(&mut exact), Err(ConversionError::Range));
    assert!(exact.clear_status().contains(Status::INSUFFICIENT_STORAGE));
    let half = I::new(D::ZERO, huge)?;
    assert_eq!(half.midpoint_with(&mut exact)?, mid);
    assert_eq!(half.radius_with(&mut exact)?, mid);
    let neg = half.try_neg()?;
    assert_eq!(neg.midpoint_with(&mut exact)?, -&mid);
    assert_eq!(neg.radius_with(&mut exact)?, mid);
    assert!(exact.status().is_empty());

    let mut cx = Context::new(2)?;
    for (lo, expected) in [(-&tiny, D::ONE), (tiny, D::new(11, 1))] {
        let x = I::new(lo, D::new(21, 1))?;
        assert_eq!(x.midpoint_with(&mut cx)?, expected);
    }
    Ok(())
}

#[test]
fn adjacent_subnormals_and_clamped_signed_zeros() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let x = I::new(D::new(-1, 4), D::ZERO)?;
    let mid = x.midpoint_with(&mut cx)?;
    assert!(mid.is_zero() && mid.is_sign_negative());
    assert_eq!(x.radius_with(&mut cx)?, D::new(1, 4));
    assert!(x.bisect_with(&mut cx)?.is_none());
    assert!(cx.status().contains(Status::UNDERFLOW));

    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    for (a, b) in [(true, true), (true, false), (false, true), (false, false)] {
        let x = I::new(D::ZERO.with_sign(a), D::ZERO.with_sign(b))?;
        let mid = x.midpoint_with(&mut cx)?;
        assert!(mid.is_zero());
        assert_eq!(mid.is_sign_negative(), a && b);
        let (lo, hi) = x.abs_with(&mut cx)?.into_bounds();
        for y in [
            lo,
            hi,
            x.magnitude_with(&mut cx)?,
            x.mignitude_with(&mut cx)?,
            x.radius_with(&mut cx)?,
        ] {
            assert!(y.is_zero() && !y.is_sign_negative());
            assert_eq!(y.exponent(), -2);
        }
        assert!(x.bisect_with(&mut cx)?.is_none());
        assert_eq!(cx.clear_status(), Status::CLAMPED);
    }
    Ok(())
}
