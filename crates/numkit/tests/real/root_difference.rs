//! Independent polynomial witnesses for a square root near one.

use core::{cmp::Ordering, fmt::Debug};

use numkit::{
    Bid32, ConversionError, Decimal, FloatContext, Rational, Rounding, Status,
    binary::{Context, Float},
    real::{Accuracy, Bounds, Real, RealEndpoint, RealError},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn polynomial(y: &Rational) -> Rational {
    y * (y + Rational::from_integer(2))
}

fn difference<T: RealEndpoint>(x: Real<T>, reverse: bool) -> Real<T> {
    let one = Real::from(1);
    (if reverse { x + &one } else { &one + x }).sqrt() - one
}

fn polynomial_witness<T: RealEndpoint>(
    bounds: &Bounds<T>,
    x: &Rational,
    exact: impl Fn(&T) -> Result<Rational, ConversionError>,
) -> Result<(Rational, Rational), ConversionError> {
    let (lo, hi) = bounds.as_bounds();
    let (lo, hi) = (exact(lo)?, exact(hi)?);
    assert!(lo >= -Rational::ONE && lo <= hi);
    assert!(polynomial(&lo) <= *x && *x <= polynomial(&hi));
    Ok((lo, hi))
}

#[test]
fn all_tight_relative_widths() -> Test {
    fn check<T: RealEndpoint>(
        cast: impl Fn(&Float) -> Result<T, ConversionError>,
        exact: impl Fn(&T) -> Result<Rational, ConversionError>,
        precision: impl Fn(usize) -> usize,
    ) -> Test {
        let x = Rational::new(1, 1 << 80)?;
        let point = difference::<T>(Real::from(x.clone()), false);
        for bits in [32, 54, 113, 233, 256, 333, 512, 3322, 13607] {
            let tolerance = Float::unit(bits as i64)?;
            let goal = Accuracy::relative(cast(&tolerance)?);
            let tolerance = tolerance.to_rational()?;
            let mut p = precision(16);
            let cap = precision(bits + 32);
            let mut eval = point.evaluator();
            loop {
                let mut cx = T::Context::new(p)?;
                eval.refine_with(&cx)?;
                assert_eq!(eval.progress().precision, p);
                let bounds = eval.bounds().ok_or("missing enclosure")?;
                let (lo, hi) = polynomial_witness(bounds, &x, &exact)?;
                assert!(lo > Rational::ZERO && lo < hi);
                let certified = &hi - &lo <= lo * &tolerance;
                assert_eq!(goal.satisfied(bounds, &mut cx)?, certified);
                if certified {
                    break;
                }
                assert!(p < cap, "missed {bits}-bit target at precision {cap}");
                p = (2 * p).min(cap);
            }
        }
        Ok(())
    }
    check(Float::to_decimal_exact, Decimal::to_rational, |n| {
        (n * 30103).div_ceil(100000)
    })?;
    check(|x| Ok(x.clone()), Float::to_rational, |n| n)
}

#[test]
fn displacements_and_domain_contact() -> Test {
    fn check<T: RealEndpoint + Debug>(
        exact: impl Fn(&T) -> Result<Rational, ConversionError>,
    ) -> Test {
        let cx = T::Context::new(8)?;
        let epsilon = Rational::new(1, 1 << 80)?;
        for (x, sign) in [
            (epsilon.clone(), Ordering::Greater),
            (-&epsilon, Ordering::Less),
            (Rational::ZERO, Ordering::Equal),
            (-Rational::ONE, Ordering::Less),
        ] {
            for reverse in [false, true] {
                let expr = difference::<T>(Real::from(x.clone()), reverse);
                let bounds = expr.bounds_with(&cx)?;
                let _ = polynomial_witness(&bounds, &x, &exact)?;
                if x == Rational::ZERO {
                    assert!(bounds.is_singleton() && !bounds.as_bounds().0.is_sign_negative());
                }
                assert_eq!(expr.sign()?, sign);
            }
        }
        assert_eq!(
            difference::<T>(Real::from(-2), false).bounds_with(&cx),
            Err(RealError::Domain)
        );
        let below = difference::<T>(Real::from(-Rational::ONE - &epsilon), false);
        assert_eq!(below.bounds_with(&cx), Err(RealError::Unresolved));
        assert_eq!(below.sign(), Err(RealError::Domain));
        // This radicand approaches zero through cancellation in a shared
        // expression. A coarse pass cannot prove which side of zero it is on.
        let root = Real::<T>::from(2).sqrt();
        let displacement = (&root - (&root - Real::from(epsilon.clone()))) - Real::from(1);
        let near = difference::<T>(displacement, false);
        assert_eq!(near.bounds_with(&cx), Err(RealError::Unresolved));
        let _ = polynomial_witness(&near.enclose(50)?, &(-Rational::ONE + epsilon), &exact)?;
        Ok(())
    }
    check(Decimal::to_rational)?;
    check(Float::to_rational)
}

#[test]
fn signed_rounding_and_flags() -> Test {
    fn check<T: RealEndpoint + Debug>(midpoint: Rational, delta: Rational, p: usize) -> Test {
        for y in [&midpoint - &delta, midpoint.clone(), midpoint + delta] {
            for signed in [y.clone(), -y] {
                let x = polynomial(&signed);
                let expr = difference::<T>(Real::from(x), false);
                for mode in [
                    Rounding::HalfEven,
                    Rounding::HalfUp,
                    Rounding::HalfDown,
                    Rounding::HalfCeiling,
                    Rounding::HalfFloor,
                    Rounding::Floor,
                    Rounding::Ceiling,
                    Rounding::Up,
                    Rounding::Down,
                    Rounding::ZeroFiveUp,
                ] {
                    let mut reference = T::Context::new(p)?.with_rounding(mode);
                    let expected = reference.rational(&signed);
                    let mut target = T::Context::new(p)?.with_rounding(mode);
                    target.raise(Status::CLAMPED);
                    assert_eq!(expr.round_with(&target)?, expected);
                    assert_eq!(target.status(), Status::CLAMPED);
                }
            }
        }
        let tiny = Float::unit(400)?.to_rational()?;
        for sign in [false, true] {
            let expr = difference::<T>(Real::from(if sign { -&tiny } else { tiny.clone() }), false);
            let rounded = expr.round_to::<Bid32>(Rounding::HalfEven)?;
            assert!(rounded.is_zero());
            assert_eq!(rounded.is_sign_negative(), sign);
        }
        Ok(())
    }
    check::<Decimal>(
        Decimal::new(100005, 85).to_rational()?,
        Decimal::new(1, 86).to_rational()?,
        5,
    )?;
    check::<Float>(
        Rational::from_integer(65) * Float::unit(86)?.to_rational()?,
        Float::unit(90)?.to_rational()?,
        6,
    )
}

#[test]
fn displacement_is_shared_with_another_parent() -> Test {
    let large = Real::from_exact(Float::unit(-132)?)?;
    let third = Rational::new(1, 3)?;
    let x = (&large + Real::from(third.clone())) - large;
    let expr = difference(x.clone(), false) + x;
    let bounds = expr.enclose(16)?;
    let (lo, hi) = bounds.as_bounds();
    let lo = lo.to_rational()? - &third;
    let hi = hi.to_rational()? - &third;
    assert!(lo >= Rational::ZERO);
    assert!(polynomial(&lo) <= third && third <= polynomial(&hi));
    Ok(())
}

#[test]
fn equal_precision_request_finishes_a_paused_local_kernel() -> Test {
    let point = Real::<Float>::e() - Real::from(Rational::new(2783, 1024)?);
    let mut resumed = point.evaluator();
    resumed.step()?;
    let first = resumed.progress();
    assert!(!resumed.step_with_budget(6)?);
    let paused = resumed.progress();
    assert!(paused.series_terms > first.series_terms);
    assert_eq!(paused.precision, 32);
    let target = Context::new(paused.precision)?;
    resumed.refine_with(&target)?;

    let mut uninterrupted = point.evaluator();
    uninterrupted.step()?;
    uninterrupted.step()?;
    uninterrupted.refine_with(&target)?;
    assert_eq!(resumed.progress().passes, 3);
    assert_eq!(resumed.progress(), uninterrupted.progress());
    assert_eq!(resumed.bounds(), uninterrupted.bounds());
    Ok(())
}
