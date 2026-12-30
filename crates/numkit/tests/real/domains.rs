//! Prove zero at a domain boundary without bypassing unresolved operands.
use core::cmp::Ordering::{Equal, Greater, Less};

use numkit::{
    Decimal, FloatContext, Rational, Rounding,
    binary::Float,
    real::{Real, RealEndpoint, RealError},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn proven_boundary_and_nearby_nonzeros() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let r = Real::<T>::from;
        let gap = r(2).sqrt() * (r(8) / r(4)).sqrt() - r(2);
        let cx = T::Context::new(64)?;
        for degree in [2, 3, 4] {
            let root = gap.clone().nth_root(degree);
            assert_eq!(root.sign()?, Equal);
            let (lo, hi) = root.bounds_with(&cx)?.into_bounds();
            assert!(lo.is_zero() && !lo.is_sign_negative());
            assert!(hi.is_zero() && !hi.is_sign_negative());
            assert_eq!(root.round_with(&cx)?, T::ZERO);
        }
        for invalid in [
            r(1) / &gap,
            gap.clone().ln(),
            gap.clone().ln().exp(),
            (r(-1).sqrt() - &gap).sqrt(),
        ] {
            assert_eq!(invalid.bounds_with(&cx), Err(RealError::Domain));
        }
        let epsilon = Real::<T>::from(Rational::new(1, 10_u128.pow(24))?);
        let above = &gap + &epsilon;
        let below = &gap - epsilon;
        let coarse = T::Context::new(8)?;
        for x in [&above, &below] {
            assert_eq!(
                x.clone().sqrt().bounds_with(&coarse),
                Err(RealError::Unresolved)
            );
        }
        assert_eq!(above.clone().sqrt().sign()?, Greater);
        assert_eq!((r(1) / above).sign()?, Greater);
        assert_eq!(below.sqrt().sign(), Err(RealError::Domain));
        let unsupported = Real::<T>::pi().ln() - Real::pi().ln();
        assert_eq!(
            unsupported.sqrt().bounds_with(&cx),
            Err(RealError::Unresolved)
        );
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn shared_uses_keep_domain_checks_in_either_order() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let r = Real::<T>::from;
        let gap = r(2).sqrt() - r(2).sqrt();
        let root = gap.clone().sqrt();
        let angle = gap.clone().atan2(r(-1));
        for x in [&root + &angle, &angle + &root] {
            assert_eq!(x.sign()?, Greater);
        }
        let invalid = r(1) / &gap;
        for x in [&root + &invalid, &invalid + &root] {
            assert_eq!(x.sign(), Err(RealError::Domain));
        }
        let cx = T::Context::new(16)?;
        for zero in [-T::ZERO, T::ZERO] {
            let zero = Real::<T>::from_exact(zero)?;
            let root = zero.clone().sqrt();
            let value = (&root + &zero).round_with(&cx)?;
            assert!(value.is_zero() && !value.is_sign_negative());
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn charge_nodes_before_proving_the_boundary() -> Test {
    let mut gap = Real::<Decimal>::from(2).sqrt() - Real::from(2).sqrt();
    let negative = Real::from(-1);
    for _ in 0..1024 {
        gap *= &negative;
    }
    let root = gap.sqrt().nth_root(3);
    // Five nodes for the difference, one shared multiplier, then
    // 1024 products and two roots.
    let mut evaluation = root.evaluator();
    assert!(!evaluation.step_with_budget(1031)?);
    assert_eq!(evaluation.progress().nodes_evaluated, 1031);
    assert_eq!(evaluation.try_sign()?, None);
    evaluation.step()?;
    assert_eq!(evaluation.progress().nodes_evaluated, 1032);
    assert_eq!(evaluation.try_sign()?, Some(Equal));
    Ok(())
}

#[test]
fn zero_products_round_to_canonical_zero_in_every_mode() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let r = Real::<T>::from;
        let root = r(2).sqrt();
        let gap = &root - r(2).sqrt();
        let third = Real::<T>::from(Rational::new(1, 3)?);
        for x in [
            r(1) - r(1),
            &root - &root,
            gap.clone(),
            third * r(3) - r(1),
            gap.nth_root(3),
        ] {
            for mode in [
                Rounding::HalfEven,
                Rounding::HalfUp,
                Rounding::HalfDown,
                Rounding::HalfCeiling,
                Rounding::HalfFloor,
                Rounding::Down,
                Rounding::Up,
                Rounding::Ceiling,
                Rounding::Floor,
                Rounding::ZeroFiveUp,
            ] {
                let cx = T::Context::new(8)?.with_rounding(mode);
                for product in [&x * &x, &x * -&x, -&x * &x] {
                    let value = product.round_with(&cx)?;
                    assert!(value.is_zero() && !value.is_sign_negative());
                }
                assert!(cx.status().is_empty());
            }
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn zero_products_preserve_domain_errors_and_nearby_nonzeros() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let r = Real::<T>::from;
        let cx = T::Context::new(8)?;
        let x = r(2).sqrt() - r(2).sqrt();
        let independent = r(2).sqrt() - r(2).sqrt();
        for product in [&x * &independent, -&x * independent, &x * -&x] {
            assert_eq!(product.round_with(&cx)?, T::ZERO);
            assert_eq!((r(1) / &product).sign(), Err(RealError::Domain));
            assert_eq!(product.atan2(r(-1)).sign()?, Greater);
        }
        let invalid = r(-1).sqrt();
        assert_eq!(
            (&invalid * -&invalid).round_with(&cx),
            Err(RealError::Domain)
        );
        let epsilon = Real::from(Rational::new(1, 10_u128.pow(24))?);
        let near = r(2).sqrt() - (r(2).sqrt() - epsilon);
        assert!((&near * &near).bounds_with(&cx)?.contains_zero());
        assert_eq!((&near * &near).sign()?, Greater);
        assert_eq!((&near * -&near).sign()?, Less);
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn shared_zero_product_charges_each_node() -> Test {
    let gap = Real::<Decimal>::from(2).sqrt() - Real::from(2).sqrt();
    let product = -&gap * gap;
    let mut evaluator = product.evaluator();
    assert!(!evaluator.step_with_budget(6)?);
    assert!(evaluator.bounds().is_none());
    assert_eq!(evaluator.progress().nodes_evaluated, 6);
    evaluator.step()?;
    assert_eq!(evaluator.progress().nodes_evaluated, 7);
    let (lo, hi) = evaluator.bounds().ok_or("zero enclosure")?.as_bounds();
    for x in [lo, hi] {
        assert!(x.is_zero() && !x.is_sign_negative());
        assert_eq!(x.scale(), 0);
    }
    Ok(())
}
