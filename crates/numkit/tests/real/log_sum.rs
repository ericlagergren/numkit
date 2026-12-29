//! Cancellation proofs for rational multiples of logarithms.
use core::cmp::Ordering;

use numkit::{
    Decimal, Fixed64, FloatContext, Rational, Rounding,
    binary::Float,
    real::{Accuracy, Limits, Real, RealEndpoint, RealError, ReductionLimits, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn rational_logarithms_cancel_with_proven_domain_and_work() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let pair = Real::<T>::from(2).ln() + Real::from(3).ln();
        let six = Real::from(6).ln();
        assert_eq!(pair.compare(&six, 32)?.value, Ordering::Equal);
        let zero = pair - six;
        let goal = Accuracy::absolute(T::ZERO);
        let result = zero.evaluate(goal.clone(), Limits::new(32));
        assert_eq!(result.passes, 1);
        assert_eq!(result.work.nodes, 8);
        assert_eq!(result.work.scratch, 8);
        assert!(result.work.terms > 0);
        let (lo, hi) = result.result()?.into_bounds();
        assert!(lo.is_zero() && lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
        assert_eq!(zero.sign(32)?.value, Ordering::Equal);
        assert_eq!(
            zero.round_to::<Fixed64<2>>(Rounding::Floor, 32)?
                .value
                .raw(),
            0
        );
        assert_eq!(
            zero.round_with(&T::Context::new(8)?, 32),
            Err(RealError::Unresolved)
        );

        let limits = Limits::new(32);
        for short in [
            Limits {
                max_nodes: 7,
                ..limits
            },
            Limits {
                max_scratch: 7,
                ..limits
            },
            Limits {
                max_terms: 0,
                ..limits
            },
        ] {
            assert_eq!(zero.evaluate(goal.clone(), short).stop, Stop::Work);
        }
        let policy = ReductionLimits {
            max_steps: 0,
            ..ReductionLimits::default()
        };
        assert_eq!(
            zero.evaluate_with_reductions(goal, limits, policy)
                .evaluation
                .stop,
            Stop::Work
        );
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
        assert_eq!(gap.sign(32)?.value, Ordering::Equal);

        // Different bases share divisors, but no pair of bases agrees.
        let log = |n: i32| Real::<T>::from(n).ln();
        let gap = log(12) + log(18) - log(8) - log(27);
        assert_eq!(gap.sign(32)?.value, Ordering::Equal);
        let mut left = log(2);
        let mut right = log(4) / Real::from(2);
        for _ in 0..256 {
            left = &left + &left;
            right = &right + &right;
        }
        let proof = (left - right).decide_sign(Limits::new(32));
        assert_eq!(proof.value, Some(Ordering::Equal));
        assert_eq!(proof.evaluation.work.nodes, 519);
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
            assert_eq!(invalid.sign(32), Err(RealError::Domain));
        }
        let d = 10_i128.pow(22);
        let larger = Real::from(Rational::new(6 * d + 1, d as u128)?).ln();
        let gap = log(2) + log(3) - larger;
        assert_eq!(gap.sign(16), Err(RealError::Unresolved));
        assert_eq!(gap.sign(160)?.value, Ordering::Less);
        // An unsupported input expression keeps the ordinary enclosure.
        let unresolved = (Real::<T>::from(1) + Real::from(1)).ln() - log(2);
        assert_eq!(unresolved.sign(32), Err(RealError::Unresolved));
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}
