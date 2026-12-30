//! A single pass at the caller's precision, including exact identities.
use numkit::{
    Context, ConversionError, Decimal, FloatContext, MAX_EXPONENT, Rational, Rounding, Status,
    binary::Float,
    real::{Bounds, Real, RealEndpoint, RealError},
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
            let cx = T::Context::new(p)?.with_rounding(Rounding::Down);
            for expr in [
                &x,
                &gap,
                &Real::pi(),
                &two.clone().ln(),
                &(&x * &x),
                &two.clone().ln().exp(),
            ] {
                let mut reference = expr.evaluator();
                reference.refine_with(&cx)?;
                assert_eq!(reference.progress().passes, 1);
                let got = expr.bounds_with(&cx)?;
                assert_eq!(reference.bounds(), Some(&got));
                let (lo, hi) = got.as_bounds();
                assert!(lo.precision() <= p && hi.precision() <= p);
            }
            assert!(cx.status().is_empty());
        }
        let coarse = gap.bounds_with(&T::Context::new(1)?)?;
        assert!(coarse.contains_zero() && !coarse.is_singleton());
        let fine = gap.bounds_with(&T::Context::new(64)?)?;
        assert!(fine.is_singleton() && fine.contains_zero());
        assert!(!fine.as_bounds().0.is_sign_negative());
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
        let root = r(2).sqrt();
        let epsilon = Real::from(Rational::new(1, 10_u128.pow(25))?);
        assert!((gap + &epsilon).sqrt().bounds_with(&cx)?.as_bounds().0 > &T::ZERO);
        let uncertain = &root - (&root - epsilon);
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
fn large_arguments_use_the_same_kernels() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let cx = T::Context::new(64)?;
        let large = Real::<T>::from_exact(T::from(1_u64 << 32))?.exp();
        let mut evaluation = large.evaluator();
        evaluation.refine_with(&cx)?;
        assert_eq!(evaluation.progress().reductions, 33);
        assert_eq!(Some(&large.bounds_with(&cx)?), evaluation.bounds());
        for x in [T::unit(-MAX_EXPONENT)?, -T::unit(-MAX_EXPONENT)?] {
            let negative = x.is_sign_negative();
            let huge = Real::<T>::from_exact(x)?;
            assert_eq!(
                huge.clone().sin().bounds_with(&cx)?,
                Bounds::new(-T::ONE, T::ONE)?
            );
            let range_error = Err(RealError::Arithmetic(ConversionError::Range));
            assert_eq!(huge.clone().cosh().round_with(&cx), range_error);
            if negative {
                let enclosure = huge.exp().bounds_with(&cx)?;
                assert!(enclosure.contains_zero() && enclosure.as_bounds().1 > &T::ZERO);
            } else {
                assert_eq!(huge.exp().round_with(&cx), range_error);
            }
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}
