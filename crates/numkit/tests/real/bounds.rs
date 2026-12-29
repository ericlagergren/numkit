//! A single pass at the caller's precision, including exact identities.
use numkit::{
    Context, ConversionError, Decimal, FloatContext, MAX_EXPONENT, Rational, Rounding, Status,
    binary::Float,
    real::{Accuracy, Bounds, Limits, Real, RealEndpoint, RealError, ReductionLimits, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn one_pass_matches_the_work_report() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let r = Real::<T>::from;
        let two = r(2);
        let x = two.clone().sqrt();
        let gap = &x - r(2).sqrt();
        for p in [8, 24, 64] {
            let limits = Limits {
                initial_precision: p,
                ..Limits::new(p)
            };
            let cx = T::Context::new(p)?.with_rounding(Rounding::Down);
            for expr in [
                &x,
                &gap,
                &Real::pi(),
                &two.clone().ln(),
                &(&x * &x),
                &two.clone().ln().exp(),
            ] {
                let reference = expr.evaluate(Accuracy::absolute(T::ZERO), limits);
                assert_eq!(reference.passes, 1);
                let got = expr.bounds_with(&cx)?;
                assert_eq!(reference.bounds.as_ref(), Some(&got));
                let (lo, hi) = got.as_bounds();
                assert!(lo.precision() <= p && hi.precision() <= p);
            }
            assert!(cx.status().is_empty());
        }
        let coarse = gap.bounds_with(&T::Context::new(1)?)?;
        assert!(coarse.contains_zero() && !coarse.is_singleton());
        let fine = gap.bounds_with(&T::Context::new(64)?)?;
        assert!(fine.is_singleton() && fine.contains_zero());
        assert!(fine.as_bounds().0.is_sign_negative());
        assert!(!fine.as_bounds().1.is_sign_negative());
        let near = gap + Real::from(Rational::new(1, 10_u128.pow(10))?);
        assert!(near.bounds_with(&T::Context::new(4)?)?.contains_zero());
        assert!(near.bounds_with(&T::Context::new(64)?)?.as_bounds().0 > &T::ZERO);
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn intermediate_domain_and_exact_context() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let r = Real::<T>::from;
        let cx = T::Context::new(8)?;
        let negative = r(-1).sqrt();
        assert_eq!(
            (&negative - &negative).bounds_with(&cx),
            Err(RealError::Domain)
        );
        assert_eq!((r(1) / r(0)).bounds_with(&cx), Err(RealError::Domain));
        let gap = Real::<T>::from(Rational::new(1, 3)?) * r(3) - r(1);
        assert!(gap.clone().sqrt().bounds_with(&cx)?.is_singleton());
        let uncertain = gap + Real::from(Rational::new(1, 10_u128.pow(25))?);
        assert_eq!(
            uncertain.sqrt().bounds_with(&cx),
            Err(RealError::Unresolved)
        );
        let exact = T::Context::UNLIMITED;
        assert_eq!(
            (r(3) / r(2)).bounds_with(&exact)?,
            Bounds::singleton(T::from(1.5))?
        );
        assert!(matches!(
            (r(1) / r(3)).bounds_with(&exact),
            Err(RealError::Arithmetic(_))
        ));
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn exponent_projection_and_caller_status() -> Test {
    let mut cx = Context::new(3)?
        .with_exponents(-2, 2)?
        .with_rounding(Rounding::Down);
    cx.traps = Status::INEXACT;
    cx.raise(Status::CLAMPED);
    let large = Real::<Decimal>::from(1_000);
    assert_eq!(
        large.bounds_with(&cx),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    assert_eq!(
        (&large / &large).bounds_with(&cx)?,
        Bounds::singleton(Decimal::ONE)?
    );
    let tiny = Real::<Decimal>::from_exact(Decimal::new(1, 12))?;
    let range = tiny.bounds_with(&cx)?;
    assert!(range.contains_zero() && range.contains(Decimal::new(1, 12)));
    assert!(!range.is_singleton());
    assert_eq!(cx.status(), Status::CLAMPED);
    assert_eq!(cx.traps, Status::INEXACT);
    assert_eq!(cx.check(), Ok(()));
    Ok(())
}

#[test]
fn reductions_beyond_default_and_outside_the_count_type() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let cx = T::Context::new(64)?;
        let large = Real::<T>::from_exact(T::from(1_u64 << 32))?.sin();
        let goal = Accuracy::absolute(T::ZERO);
        let limits = Limits {
            initial_precision: 64,
            ..Limits::new(64)
        };
        assert_eq!(
            large.evaluate(goal.clone(), limits).stop,
            Stop::Error(RealError::Limit)
        );
        let policy = ReductionLimits {
            max_halvings: 33,
            ..ReductionLimits::default()
        };
        let expected = large.evaluate_with_reductions(goal, limits, policy);
        assert_eq!(expected.halvings, 33);
        assert_eq!(Some(large.bounds_with(&cx)?), expected.evaluation.bounds);
        for x in [T::unit(-MAX_EXPONENT)?, -T::unit(-MAX_EXPONENT)?] {
            let huge = Real::<T>::from_exact(x)?.sin();
            assert_eq!(huge.bounds_with(&cx), Err(RealError::Limit));
            // An explicit budget still counts the steps actually taken.
            let budget = ReductionLimits {
                max_halvings: u32::MAX,
                max_steps: 1,
                ..ReductionLimits::default()
            };
            let report = huge.evaluate_with_reductions(Accuracy::absolute(T::ZERO), limits, budget);
            assert_eq!(report.evaluation.stop, Stop::Work);
            assert_eq!(report.halvings, 1);
            assert_eq!(report.evaluation.work.terms, 0);
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}
