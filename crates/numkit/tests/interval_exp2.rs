//! Base-two exponential interval and ball enclosures.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, Context, ConversionError, Decimal as D, Decoration, ExtendedInterval as E, Interval,
    MAX_EXPONENT, MAX_PRECISION, Rational as Q, Rounding, Status,
};

type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn rational_witnesses() -> Test {
    // 2^(n/d) is the unique positive d-th root of the exact ratio 2^n.
    for p in [1, 4, 16, 50] {
        let mut cx = Context::new(p)?.with_rounding(Rounding::ZeroFiveUp);
        for den in [2, 4, 5, 8, 10] {
            for n in -20..=20 {
                let x = I::singleton(D::new(i128::from(n * 1000 / den), 3))?;
                let image = x.exp2_with(&mut cx)?;
                let (lo, hi) = image.as_bounds();
                let exact = Q::from_integer(2).checked_powi(n)?;
                assert!(*lo > D::ZERO);
                assert!(lo.to_rational()?.checked_powi(den)? <= exact);
                assert!(hi.to_rational()?.checked_powi(den)? >= exact);
                assert_eq!(E::from(x).exp2_with(&mut cx)?, E::from(image));
                if n % den != 0 {
                    assert!(cx.status().contains(Status::INEXACT | Status::ROUNDED));
                }
                cx.clear_status();
            }
        }
        assert_eq!(cx.rounding, Rounding::ZeroFiveUp);
    }
    Ok(())
}

#[test]
fn mpfr_images() -> Test {
    let mut count = 0;
    for line in include_str!("interval_functions.txt").lines() {
        let mut fields = line.split_whitespace();
        let [op, _, a, b, lo, hi] = [(); 6].map(|_| fields.next().unwrap_or_default());
        if op != "exp2" {
            continue;
        }
        let x = I::new(a.parse()?, b.parse()?)?;
        let (lo, hi) = (lo.parse()?, hi.parse()?);
        for p in [7, 16, 34, 70] {
            let mut cx = Context::new(p)?;
            let lower = cx.with_rounding(Rounding::Floor).round(&lo);
            let upper = cx.with_rounding(Rounding::Ceiling).round(&hi);
            let expected = I::new(lower, upper)?;
            assert_eq!(x.exp2_with(&mut cx)?, expected, "{line} at {p}");
            count += 1;
        }
    }
    assert_eq!(count, 24);
    Ok(())
}

#[test]
fn explicit_work_limits() -> Test {
    let mut exact = Context::UNLIMITED.with_work_limit(3);
    for n in [-16, 16] {
        let x = I::singleton(D::from(n))?;
        assert_eq!(x.exp2_with(&mut exact), Err(ConversionError::Range));
        assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert!(x.exp2_with(&mut exact.with_work_limit(16))?.is_singleton());
    }

    let mut cx = Context::new(12)?.with_work_limit(3);
    let half = I::singleton(D::new(5, 1))?;
    assert_eq!(half.exp2_with(&mut cx), Err(ConversionError::Range));
    assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn exact_powers_and_limits() -> Test {
    let mut exact = Context::UNLIMITED;
    for n in [-4096, -3, 0, 4096] {
        let x = I::singleton(D::from(n))?;
        let image = x.exp2_with(&mut exact)?;
        let y = Q::from_integer(2).checked_powi(n)?;
        assert!(image.is_singleton());
        assert_eq!(image.as_bounds().0.to_rational()?, y);
        assert!(exact.status().is_empty());
    }
    let beyond = D::from(MAX_PRECISION + 1);
    for x in [-&beyond, beyond, D::new(5, 1)] {
        let result = I::singleton(x)?.exp2_with(&mut exact);
        assert_eq!(result, Err(ConversionError::Range));
        assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    }

    // At eight digits, ±50,001 use certified logarithms and exponentials.
    let mut cx = Context::new(8)?;
    for n in [-50_001, -50_000, 50_000, 50_001] {
        let x = I::singleton(D::from(n))?;
        let (lo, hi) = x.exp2_with(&mut cx)?.into_bounds();
        let y = Q::from_integer(2).checked_powi(n)?;
        assert!(lo.to_rational()? <= y && hi.to_rational()? >= y);
        assert!(cx.clear_status().contains(Status::INEXACT));
    }
    let mut work = Context::new(100_001)?;
    let half = I::singleton(D::new(5, 1))?;
    assert_eq!(half.exp2_with(&mut work), Err(ConversionError::Range));
    assert_eq!(work.clear_status(), Status::INSUFFICIENT_STORAGE);
    let one = I::singleton(D::ONE)?;
    assert_eq!(one.exp2_with(&mut work)?, I::singleton(D::from(2))?);
    Ok(())
}

#[test]
fn rays_decorations_and_clamp() -> Test {
    let mut cx = Context::new(5)?.with_traps(Status::INEXACT);
    cx.raise(Status::OVERFLOW);
    let left = E::new(None, Some(D::new(5, 1)));
    let expected = E::new(Some(D::ZERO), Some(D::new(14143, 4)));
    assert_eq!(left.exp2_with(&mut cx)?, expected.weaken(Decoration::Dac));
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(cx.status().contains(Status::OVERFLOW));
    let right = E::new(Some(D::new(-5, 1)), None).weaken(Decoration::Def);
    let expected = E::new(Some(D::new(70710, 5)), None);
    assert_eq!(right.exp2_with(&mut cx)?, expected.weaken(Decoration::Def));
    for x in [E::<D>::empty(), E::nai()] {
        assert_eq!(x.exp2_with(&mut cx)?, x);
    }

    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let all = E::<D>::entire().exp2_with(&mut cx)?;
    let (lo, hi) = all.into_bounds().ok_or("missing image")?;
    assert_eq!(lo.ok_or("missing limit")?.exponent(), -2);
    assert_eq!(hi, None);
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    let zero = I::new(-D::ZERO, D::ZERO)?;
    let (a, b) = zero.exp2_with(&mut cx)?.into_bounds();
    assert_eq!((a.exponent(), b.exponent()), (-2, -2));
    assert_eq!(cx.status(), Status::CLAMPED);
    Ok(())
}

#[test]
fn finite_saturation_underflow_and_tiny_arguments() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    for x in [D::from(10), D::new(999, 2), D::new(1, -100)] {
        let right = E::new(Some(x), None);
        assert_eq!(right.exp2_with(&mut cx), Err(ConversionError::Range));
        assert!(cx.clear_status().contains(Status::OVERFLOW));
    }
    let narrow = I::new(D::new(9, 4), D::new(1, 3))?;
    let x = I::singleton(D::from(-10))?;
    assert_eq!(x.exp2_with(&mut cx)?, narrow);
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    for x in [D::from(i64::MIN), D::new(-500005, 1), D::new(-1, -100)] {
        let image = I::singleton(x)?.exp2_with(&mut cx)?;
        assert_eq!(image, I::new(D::ZERO, D::new(1, 4))?);
        assert!(cx.clear_status().contains(Status::UNDERFLOW));
    }

    // Even the full working exponent range can lose the product x ln(2).
    let tiny = D::from_parts(false, 1u8.into(), -MAX_EXPONENT - MAX_PRECISION as i64)?;
    let pos = I::singleton(tiny.clone())?;
    let neg = I::singleton(-tiny)?;
    let above = I::new(D::ONE, D::new(101, 2))?;
    let below = I::new(D::new(999, 3), D::ONE)?;
    assert_eq!(pos.exp2_with(&mut cx)?, above);
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(neg.exp2_with(&mut cx)?, below);
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn ball_midpoint_and_radius() -> Test {
    let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    let half = Ball::new(D::new(5, 1), D::ZERO)?;
    let a = half.exp2_with(&mut cx)?;
    let b = half.exp10_with(&mut cx)?;
    assert_eq!(a.into_parts(), (D::new(1414, 3), D::new(1, 3)));
    assert_eq!(b.into_parts(), (D::new(3162, 3), D::new(1, 3)));
    assert_eq!(cx.rounding, Rounding::Floor);
    let x = Ball::new(D::new(-5, 1), D::new(5, 1))?;
    let a = x.exp2_with(&mut cx)?;
    let b = x.exp10_with(&mut cx)?;
    assert_eq!(a.into_parts(), (D::new(75, 2), D::new(25, 2)));
    assert_eq!(b.into_parts(), (D::new(55, 2), D::new(45, 2)));

    let mut narrow = Context::new(3)?.with_exponents(-2, 2)?;
    let high = Ball::new(D::from(10), D::ZERO)?;
    let low = Ball::new(D::from(-123), D::ZERO)?;
    for f in [Ball::<D>::exp2_with, Ball::<D>::exp10_with] {
        assert_eq!(f(&high, &mut narrow), Err(ConversionError::Range));
        assert!(narrow.clear_status().contains(Status::OVERFLOW));
        let tiny = f(&low, &mut narrow)?;
        assert_eq!(tiny.into_parts(), (D::ZERO, D::new(1, 4)));
        assert!(narrow.clear_status().contains(Status::UNDERFLOW));
    }
    Ok(())
}
