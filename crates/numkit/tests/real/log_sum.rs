//! Cancellation proofs for rational multiples of logarithms.
use core::cmp::Ordering;

use numkit::{
    Decimal, Fixed64, FloatContext, Rational, Rounding,
    binary::Float,
    real::{Real, RealEndpoint, RealError},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn rational_logarithms_cancel_with_proven_domain_and_work() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let pair = Real::<T>::from(2).ln() + Real::from(3).ln();
        let six = Real::from(6).ln();
        assert_eq!(pair.compare(&six)?, Ordering::Equal);
        let zero = pair - six;
        let mut e = zero.evaluator();
        assert!(!e.step_with_budget(7)?);
        assert!(e.bounds().is_none());
        e.step()?;
        assert_eq!(e.progress().passes, 1);
        assert!(e.progress().series_terms > 0);
        assert!(e.progress().reductions > 0);
        assert_eq!(e.try_sign()?, Some(Ordering::Equal));
        assert_eq!(zero.round_to::<Fixed64<2>>(Rounding::Floor)?.raw(), 0);
        let z = zero.round_with(&T::Context::new(8)?)?;
        assert!(z.is_zero() && !z.is_sign_negative());
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn rational_weights_and_shared_sums_do_not_expand_powers() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        // (12/5)(15/4) = 9. Both multiplication orders and division
        // by a rational leaf contribute weights.
        let half = Real::<T>::from(Rational::new(1, 2)?);
        let a = Real::from(Rational::new(12, 5)?).ln();
        let b = Real::from(Rational::new(15, 4)?).ln();
        let c = Real::from(3).ln();
        let gap = &half * a + b * half + (-c / Real::from(1));
        assert_eq!(gap.sign()?, Ordering::Equal);

        // Different bases share divisors, but no pair of bases agrees.
        let log = |n: i32| Real::<T>::from(n).ln();
        let gap = log(12) + log(18) - log(8) - log(27);
        assert_eq!(gap.sign()?, Ordering::Equal);
        let mut left = log(2);
        let mut right = log(4) / Real::from(2);
        for _ in 0..256 {
            left = &left + &left;
            right = &right + &right;
        }
        let mut proof = (left - right).evaluator();
        proof.step()?;
        assert_eq!(proof.try_sign()?, Some(Ordering::Equal));
        assert_eq!(proof.progress().nodes_evaluated, 519);
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn invalid_or_nearby_inputs_do_not_prove_equality() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let log = |n: i32| Real::<T>::from(n).ln();
        for invalid in [
            log(-2) + log(-3) - log(6),
            log(0) - log(0),
            log(2) / Real::from(0) - log(2),
        ] {
            assert_eq!(invalid.sign(), Err(RealError::Domain));
        }
        let d = 10_i128.pow(22);
        let larger = Real::from(Rational::new(6 * d + 1, d as u128)?).ln();
        let gap = log(2) + log(3) - larger;
        assert!(gap.bounds_with(&T::Context::new(16)?)?.contains_zero());
        assert_eq!(gap.sign()?, Ordering::Less);
        // An unsupported input expression keeps the ordinary enclosure.
        let unresolved = (Real::<T>::from(1) + Real::from(1)).ln() - log(2);
        assert!(
            unresolved
                .bounds_with(&T::Context::new(32)?)?
                .contains_zero()
        );
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}
