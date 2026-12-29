//! Lazy and measured shifted functions, cancellation, poles and budgets.

use numkit::{
    Ball, Decimal as D, MAX_EXPONENT,
    real::{Bounds, DecimalReal as Real, DecimalSet as RealSet, PartialRange, RealError, SetImage},
};

use super::Probe;

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

#[test]
fn point_grids_and_reductions() -> Test {
    let two = Real::from(2);
    let one = Real::from(1);
    let log = two.clone().ln().enclose(32)?;
    let negative = Real::try_from(D::new(-5, 1))?;
    assert_eq!(one.clone().ln_1p().enclose(32)?, log);
    assert_eq!(negative.ln_1p().enclose(32)?, log.try_neg()?);
    let shifted = (Real::e() - Real::from(1)).enclose(32)?;
    assert_eq!(one.exp_m1().enclose(32)?, shifted);

    let x = Real::try_from(D::new(-75, 2))?;
    let lo = "-1.386294361119890619".parse()?;
    let hi = "-1.386294361119890618".parse()?;
    assert_eq!(x.ln_1p().enclose(18)?, Bounds::new(lo, hi)?);
    let lo = "6.389056098930650227".parse()?;
    let hi = "6.389056098930650228".parse()?;
    assert_eq!(two.exp_m1().enclose(18)?, Bounds::new(lo, hi)?);
    let big = Real::try_from(D::new(1, -80))?;
    let lo = "184.206807439523654721".parse()?;
    let hi = "184.206807439523654722".parse()?;
    assert_eq!(big.ln_1p().enclose(18)?, Bounds::new(lo, hi)?);
    Ok(())
}

#[test]
fn retain_relative_accuracy_near_zero() -> Test {
    for sign in [-1, 1] {
        let input = D::new(sign, 500);
        let x = Real::try_from(input.clone())?;
        for f in [Real::exp_m1, Real::ln_1p] {
            let goal = numkit::real::Accuracy::relative(D::new(1, 10));
            let mut report = f(x.clone()).evaluator();
            report.step()?;
            assert!(goal.satisfied(
                report.bounds().ok_or("missing bounds")?,
                &mut numkit::Context::new(16)?
            )?);

            assert_eq!(report.progress().passes, 1);
            assert!(report.progress().series_terms >= 2);
            let image = report.bounds().ok_or("bounds")?.clone();
            assert!(!image.contains_zero());
            assert!(image.contains(input.clone()));
        }
    }
    Ok(())
}

#[test]
fn lazy_domain_and_shared_work() -> Test {
    for n in [-1, -2] {
        let y = Real::from(n).ln_1p();
        assert_eq!(y.enclose(4), Err(RealError::Domain));
    }
    // The rounded lower end of exp(-50) - 1 initially reaches -1.
    let x = Real::from(-50).exp_m1().ln_1p();
    let short = x.at_width(2, 12);
    assert_eq!(short, Err(RealError::Unresolved));
    assert!(x.at_width(2, 64)?.contains(D::from(-50)));

    let goal = numkit::real::Accuracy::absolute(D::new(1, 8));
    for f in [Real::exp_m1, Real::ln_1p] {
        let z = f(Real::try_from(-D::ZERO)?);
        let mut report = z.evaluator();
        report.step()?;
        assert!(goal.satisfied(
            report.bounds().ok_or("missing bounds")?,
            &mut numkit::Context::new(16)?
        )?);
        assert_eq!(report.progress().series_terms, 0);
        let (lo, hi) = report.bounds().ok_or("bounds")?.clone().into_bounds();
        assert!(lo.is_zero() && !lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
    }
    let large = Real::from(-1000).exp_m1();
    let mut report = large.evaluator();
    report.step()?;
    assert!(goal.satisfied(
        report.bounds().ok_or("missing bounds")?,
        &mut numkit::Context::new(16)?
    )?);
    assert_eq!(report.progress().series_terms, 0);
    assert!(report.bounds().ok_or("bounds")?.clone().contains(-D::ONE));

    for f in [Real::exp_m1, Real::ln_1p] {
        for n in [1, 2] {
            let x = f(Real::from(n));

            let mut full = x.evaluator();
            full.step()?;
            assert!(goal.satisfied(
                full.bounds().ok_or("missing bounds")?,
                &mut numkit::Context::new(16)?
            )?);

            assert_eq!(full.progress().passes, 1);

            let mut sum = (&x + &x).evaluator();
            sum.step()?;
            assert!(goal.satisfied(
                sum.bounds().ok_or("missing bounds")?,
                &mut numkit::Context::new(16)?
            )?);

            assert_eq!(sum.progress().nodes_evaluated, 3);
            assert_eq!(sum.progress().series_terms, full.progress().series_terms);
        }
    }
    Ok(())
}

/// Endpoints, center and radius describe the same measurement.
fn measurements(lo: i128, hi: i128, scale: i32) -> Test<[RealSet; 2]> {
    let interval = Bounds::new(D::new(lo, scale), D::new(hi, scale))?;
    let center = D::new(5 * (lo + hi), scale + 1);
    let radius = D::new(5 * (hi - lo), scale + 1);
    Ok([interval.into(), Ball::new(center, radius)?.into()])
}

#[test]
fn measured_pole_and_rounding() -> Test {
    for x in measurements(-2, -1, 0)? {
        assert_eq!(x.ln_1p_at(1)?, SetImage::Undefined);
    }
    for x in measurements(-1, -1, 0)? {
        assert_eq!(x.ln_1p_at(1)?, SetImage::Undefined);
    }
    for x in measurements(-2, -1, 1)? {
        assert!(matches!(x.ln_1p_at(1)?, SetImage::Defined(_)));
    }
    for x in measurements(-1, 0, 0)? {
        let ray = PartialRange::AtMost(D::ZERO);
        assert_eq!(x.ln_1p_at(1)?, SetImage::Partial(ray));
    }
    for x in measurements(-99999, -50000, 5)? {
        assert_eq!(x.ln_1p_at(4), Err(RealError::Unresolved));
        let y = Bounds::new(D::new(-11513, 3), D::new(-69314, 5))?;
        assert_eq!(x.ln_1p_at(5)?, SetImage::Defined(y));
    }
    // Only the output includes -1 here. The entire input is valid.
    for x in measurements(-63212, -63212, 5)? {
        let y = Bounds::new(D::new(-101, 2), D::new(-999, 3))?;
        assert_eq!(x.ln_1p_at(3)?, SetImage::Defined(y));
    }
    // Output rounding can reach -1 without a domain failure. If the
    // output interval is reused, every point in it becomes possible.
    for x in measurements(-50, -50, 0)? {
        let y = Bounds::new(-D::ONE, D::new(-99999, 5))?;
        assert_eq!(x.exp_m1_at(5)?, SetImage::Defined(y.clone()));
        let ray = PartialRange::AtMost(D::new(-11512, 3));
        let image = RealSet::from(y).ln_1p_at(5)?;
        assert_eq!(image, SetImage::Partial(ray));
    }
    Ok(())
}

#[test]
fn clip_before_enclosing_and_keep_tiny_corrections() -> Test {
    // Both discarded lower endpoints exceed the arithmetic range.
    let outside = D::from_parts(true, 1u8.into(), MAX_EXPONENT + 1)?;
    let interval = Bounds::new(outside.clone(), D::ZERO)?;
    let m: D = format!("9e{MAX_EXPONENT}").parse()?;
    let ball = Ball::new(-&m, m)?;
    for x in [RealSet::from(interval), RealSet::from(ball)] {
        let ray = PartialRange::AtMost(D::ZERO);
        assert_eq!(x.ln_1p_at(3)?, SetImage::Partial(ray));
        let y = Bounds::new(-D::ONE, D::ZERO)?;
        assert_eq!(x.exp_m1_at(3)?, SetImage::Defined(y));
    }
    let far = Bounds::singleton(outside.clone())?;
    let ball = Ball::new(outside, D::ZERO)?;
    for x in [RealSet::from(far), RealSet::from(ball)] {
        let y = Bounds::new(-D::ONE, D::new(-999, 3))?;
        assert_eq!(x.exp_m1_at(3)?, SetImage::Defined(y));
    }
    for lo in [-30, -13] {
        for x in measurements(lo, 2, 0)? {
            let y = Bounds::new(-D::ONE, D::new(639, 2))?;
            assert_eq!(x.exp_m1_at(3)?, SetImage::Defined(y));
        }
    }
    for x in measurements(1, 1, 500)? {
        let a = D::new(1, 500);
        let above = Bounds::new(a.clone(), D::new(1001, 503))?;
        let below = Bounds::new(D::new(9999, 504), a)?;
        assert_eq!(x.exp_m1_at(4)?, SetImage::Defined(above));
        assert_eq!(x.ln_1p_at(4)?, SetImage::Defined(below));
    }
    for f in [RealSet::exp_m1_at, RealSet::ln_1p_at] {
        assert_eq!(f(&RealSet::Empty, 3), Ok(SetImage::Empty));
        assert_eq!(f(&RealSet::Empty, 0), Err(RealError::Limit));
    }
    Ok(())
}
