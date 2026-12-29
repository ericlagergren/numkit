//! Independent radicals, close nonzero values, domains and precision limits.

use core::cmp::Ordering::{Equal, Greater, Less};

use numkit::{
    Decimal, FloatContext, Rational,
    binary::Float,
    real::{Real, RealEndpoint, RealError},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn nested_radicals_and_close_offsets() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let r = Real::<T>::from;
        for (a, b) in [(2, 3), (5, 5), (11, 37), (25, 61)] {
            let lhs = (r(a + b) + r(2) * r(a * b).sqrt()).sqrt();
            let rhs = r(a).sqrt() + r(b).sqrt();
            assert_eq!(lhs.compare(&rhs)?, Equal);
            let gap = lhs - rhs;
            assert_eq!(gap.sign()?, Equal);
            for (offset, expected) in [(1, Greater), (-1, Less)] {
                let epsilon = Real::<T>::from(Rational::new(offset, 10_u128.pow(24))?);
                let nearby = &gap + epsilon;
                assert!(nearby.bounds_with(&T::Context::new(8)?)?.contains_zero());
                assert_eq!(nearby.sign()?, expected);
            }
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn quotients_negation_and_canonical_zero() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let two = Real::<T>::from(2);
        let left = Real::<T>::from(Rational::new(2, 3)?).sqrt();
        let right = two.clone() / Real::<T>::from(6).sqrt();
        assert_eq!((-left + right).sign()?, Equal);
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let rational = third * Real::from(3) - Real::from(1);
        assert_eq!(rational.sign()?, Equal);
        let cancellation = two.clone().sqrt() * Real::from(2).sqrt() - two;
        assert_eq!(cancellation.sign()?, Equal);
        let cx = T::Context::new(8)?;
        let (lo, hi) = cancellation.bounds_with(&cx)?.into_bounds();
        assert!(lo.is_zero() && !lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
        assert_eq!(cancellation.round_with(&cx)?, T::ZERO);
        assert!(cx.status().is_empty());
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn domain_checks_and_interruption_still_apply() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let r = Real::<T>::from;
        for bad in [r(-1).sqrt(), r(0) / r(0), r(1) / r(0)] {
            assert_eq!((&bad - &bad).sign(), Err(RealError::Domain));
        }
        let gap = r(2).sqrt() - r(2).sqrt();
        assert!(!gap.bounds_with(&T::Context::new(1)?)?.is_singleton());
        // The proof also runs at interior nodes, proving a zero divisor.
        assert_eq!((r(1) / &gap).sign(), Err(RealError::Domain));
        let mut e = gap.evaluator();
        assert!(!e.step_with_budget(4)?);
        assert!(e.bounds().is_none());
        e.step()?;
        assert_eq!(e.progress().nodes_evaluated, 5);
        assert_eq!(e.try_sign()?, Some(Equal));
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn shared_nodes_and_deep_negation() -> Test {
    let root = Real::<Float>::from(2).sqrt();
    let mut value = root.clone();
    for _ in 0..32 {
        value = &value + &value;
    }
    // The shared root contributes just one factor of two to the degree.
    let mut gap = value - Real::<Float>::from(Rational::from_integer(1_i128 << 32)) * root;
    for _ in 0..2048 {
        gap = -gap;
    }
    assert_eq!(gap.sign()?, Equal);
    Ok(())
}
