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
        let unresolved = Real::<T>::from(4).sqrt().ln() - log(2);
        assert_eq!(unresolved.sign(32), Err(RealError::Unresolved));
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn exact_arithmetic_inside_logs_reuses_shared_operands() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let log = |n: i32| Real::<T>::from(n).ln();
        let shared = Real::<T>::from(1) + Real::from(2);
        assert_eq!(
            shared.clone().ln().compare(&log(3), 32)?.value,
            Ordering::Equal
        );

        // A separate use of the same addition still means 3, not ln(3).
        let mixed = &shared + shared.clone().ln();
        assert_eq!(mixed.enclose(8)?, (Real::from(3) + log(3)).enclose(8)?);

        // The same node is both a coefficient and part of a log argument.
        // 2 ln(1 + 2) = ln(9).
        let two = Real::<T>::from(2);
        let gap = &two * (Real::from(1) + &two).ln() - log(9);
        assert_eq!(gap.sign(32)?.value, Ordering::Equal);

        // The two logarithms share an arithmetic subtree. Each doubling
        // followed by division keeps its exact value unchanged.
        let mut x = shared;
        for _ in 0..256 {
            x = (&x + &x) / Real::from(2);
        }
        let a = -(&x * Real::from(-2));
        let b = Real::from(2) * (&x - Real::from(1));
        let product = a.ln() + b.ln();
        assert_eq!(product.compare(&log(24), 32)?.value, Ordering::Equal);
        let mut limits = Limits::new(32);
        limits.max_nodes = 256;
        assert_eq!(
            product.decide_compare(&log(24), limits).evaluation.stop,
            Stop::Work
        );
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn arithmetic_arguments_retain_domain_and_refinement_failures() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let two = Real::<T>::from(2);
        let one = Real::<T>::from(1);
        for arg in [&one - &two, &two - &two, &two / Real::from(0)] {
            let invalid = arg.ln();
            assert_eq!((&invalid - &invalid).sign(32), Err(RealError::Domain));
        }
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let tiny = Real::from(Rational::new(1, 1_000_000_000_000_000_000)?);
        // Keep the argument positive but indistinguishable from zero at
        // low precision, even when an exact zero can be proved separately.
        let uncertain = (third * Real::from(3) - &one + &tiny).ln();
        assert_eq!(
            (&uncertain - &uncertain).sign(16),
            Err(RealError::Unresolved)
        );
        let gap = (&two + tiny).ln() - two.clone().ln();
        assert_eq!(gap.sign(8), Err(RealError::Unresolved));
        assert_eq!(gap.sign(128)?.value, Ordering::Greater);

        // A product with two computed operands remains outside the proof.
        let x = &one + &one;
        let gap = (&x * &x).ln() - Real::from(4).ln();
        assert_eq!(gap.sign(32), Err(RealError::Unresolved));
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}
