//! Shifted exponentials and logarithms on finite decimal intervals and balls.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, Context, ConversionError, Decimal as D, Interval, MAX_EXPONENT, Rounding, Status,
};

type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn mpfr_images() -> Test {
    let mut count = 0;
    for line in include_str!("interval_functions.txt").lines() {
        let mut fields = line.split_whitespace();
        let [op, _, a, b, lo, hi] = [(); 6].map(|_| fields.next().unwrap_or_default());
        let evaluate = match op {
            "expm1" => I::exp_m1_with,
            "log1p" => I::ln_1p_with,
            _ => continue,
        };
        let x = I::new(a.parse()?, b.parse()?)?;
        let (lo, hi) = (lo.parse()?, hi.parse()?);
        for p in [7, 16, 34, 70] {
            let mut cx = Context::new(p)?
                .with_rounding(Rounding::Up)
                .with_traps(Status::INEXACT);
            cx.raise(Status::OVERFLOW);
            let lower = cx.with_rounding(Rounding::Floor).round(&lo);
            let upper = cx.with_rounding(Rounding::Ceiling).round(&hi);
            let expected = I::new(lower, upper)?;
            assert_eq!(evaluate(&x, &mut cx)?, expected, "{line} at {p}");
            assert_eq!(cx.rounding, Rounding::Up);
            assert_eq!(cx.check(), Err(Status::INEXACT));
            assert!(cx.status().contains(Status::OVERFLOW | Status::ROUNDED));
            count += 1;
        }
    }
    assert_eq!(count, 44);
    Ok(())
}

#[test]
fn tiny_displacements() -> Test {
    let mut cx = Context::new(5)?;
    for k in [5, 7, 500] {
        let a = D::new(1, k);
        let pos = I::singleton(a.clone())?;
        let neg = I::singleton(-&a)?;
        let below = I::new(D::new(99999, k + 5), a.clone())?;
        let above = I::new(a, D::new(10001, k + 4))?;
        assert_eq!(pos.exp_m1_with(&mut cx)?, above);
        assert_eq!(pos.ln_1p_with(&mut cx)?, below);
        assert_eq!(neg.exp_m1_with(&mut cx)?, below.try_neg()?);
        assert_eq!(neg.ln_1p_with(&mut cx)?, above.try_neg()?);
    }
    let mut narrow = Context::new(3)?.with_exponents(-2, 2)?;
    let tiny = I::singleton(D::new(-1, 500))?;
    for f in [I::exp_m1_with, I::ln_1p_with] {
        let (lo, hi) = f(&tiny, &mut narrow)?.into_bounds();
        assert_eq!(lo, D::new(-1, 4));
        assert!(hi.is_zero() && hi.is_sign_negative());
        assert!(narrow.clear_status().contains(Status::UNDERFLOW));
    }
    Ok(())
}

#[test]
fn near_minus_one_and_extreme_arguments() -> Test {
    let mut cx = Context::new(8)?;
    // Add one before rounding, even against 500 leading nines.
    let close = I::singleton(format!("-0.{}", "9".repeat(500)).parse()?)?;
    let y = I::new(D::new(-11512926, 4), D::new(-11512925, 4))?;
    assert_eq!(close.ln_1p_with(&mut cx)?, y);
    let huge: D = format!("1e{MAX_EXPONENT}").parse()?;
    let pos = I::singleton(huge.clone())?;
    let y = I::new(D::new(23025850, -11), D::new(23025851, -11))?;
    assert_eq!(pos.ln_1p_with(&mut cx)?, y);
    // Rounding 1 + x upwards at the working precision would overflow.
    let last = format!("{}e{}", "9".repeat(40), MAX_EXPONENT - 39);
    let edge = I::singleton(last.parse()?)?;
    assert_eq!(edge.ln_1p_with(&mut cx)?, y);
    assert!(!cx.status().contains(Status::OVERFLOW));

    // At p = 4 the shortcut starts at -15. The same two neighbors
    // apply just above the cutoff and for the most negative test input.
    let mut cx = Context::new(4)?;
    let y = I::new(-D::ONE, D::new(-9999, 4))?;
    for x in [D::new(-1499, 2), D::from(-15), -&huge] {
        assert_eq!(I::singleton(x)?.exp_m1_with(&mut cx)?, y);
    }
    assert!(!cx.status().intersects(Status::OVERFLOW | Status::UNDERFLOW));
    let mut limited = Context::new(3)?.with_exponents(0, 0)?;
    let neg = I::singleton(-huge)?;
    let y = I::new(-D::ONE, D::new(-99, 2))?;
    assert_eq!(neg.exp_m1_with(&mut limited)?, y);

    // exp(2.35) exceeds 9.99, while exp(2.35) - 1 fits.
    let x = I::singleton(D::new(235, 2))?;
    let y = I::new(D::new(948, 2), D::new(949, 2))?;
    assert_eq!(x.exp_m1_with(&mut limited)?, y);
    assert_eq!(pos.exp_m1_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn domain_zeros_and_budgets() -> Test {
    let mut cx = Context::UNLIMITED;
    for lo in [-D::ONE, D::from(-2)] {
        let x = I::new(lo, D::ONE)?;
        assert_eq!(x.ln_1p_with(&mut cx), Err(ConversionError::Invalid));
    }
    let zero = I::new(-D::ZERO, D::ZERO)?;
    let one = I::singleton(D::ONE)?;
    for f in [I::exp_m1_with, I::ln_1p_with] {
        let (lo, hi) = f(&zero, &mut cx)?.into_bounds();
        assert!(lo.is_zero() && lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
        assert!(cx.status().is_empty());
        for mut limited in [cx, Context::new(Context::MAX_PRECISION)?] {
            assert_eq!(f(&one, &mut limited), Err(ConversionError::Range));
            assert_eq!(limited.status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok(())
}

#[test]
fn point_balls_keep_the_sign_of_zero() -> Test {
    let mut cx = Context::new(4)?;
    for x in [D::ZERO, -D::ZERO] {
        let point = Ball::new(x.clone(), D::ZERO)?;
        for y in [point.exp_m1_with(&mut cx)?, point.ln_1p_with(&mut cx)?] {
            assert!(y.is_singleton() && y.center().is_zero());
            assert_eq!(y.center().is_sign_negative(), x.is_sign_negative());
        }
    }
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn recenter_at_ties_and_check_the_outward_domain() -> Test {
    let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    let one = Ball::new(D::ONE, D::ZERO)?;
    let e = one.exp_m1_with(&mut cx)?;
    assert!(e.contains(&D::new(1719, 3)));
    assert_eq!(e.into_parts(), (D::new(1718, 3), D::new(1, 3)));
    let log = one.ln_1p_with(&mut cx)?;
    assert!(log.contains(&D::new(6931, 4)));
    assert_eq!(log.into_parts(), (D::new(6932, 4), D::new(1, 4)));
    assert_eq!(cx.rounding, Rounding::Floor);
    let near = Ball::new(D::new(-99999, 5), D::ZERO)?;
    assert_eq!(near.ln_1p_with(&mut cx), Err(ConversionError::Invalid));

    let mut cx = Context::new(5)?;
    let tiny = Ball::new(D::new(1, 500), D::ZERO)?;
    assert_eq!(tiny.exp_m1_with(&mut cx)?.radius(), &D::new(1, 504));
    assert_eq!(tiny.ln_1p_with(&mut cx)?.radius(), &D::new(1, 505));
    Ok(())
}

#[test]
fn clamp_zero_radii_on_point_balls() -> Test {
    // For a center at exponent −2 only the radius needs clamping.
    for x in [D::ZERO, -D::ZERO, D::new(0, 2), -D::new(0, 2)] {
        for r in [D::ZERO, -D::ZERO] {
            let point = Ball::new(x.clone(), r)?;
            for f in [Ball::<D>::exp_m1_with, Ball::<D>::ln_1p_with] {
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
