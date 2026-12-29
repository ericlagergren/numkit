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
fn distinct_radix_scales_in_a_shared_graph_use_a_bounded_proof() -> Test {
    for (depth, precision, expected) in [(3, 64, Some(Ordering::Equal)), (30, 10, None)] {
        let mut a = Real::<Decimal>::from(2).ln();
        let mut b = Real::<Decimal>::from(4).ln() / Real::from(2);
        for k in 0..depth {
            let scale = 1_u64 << k;
            let x = Real::from_exact(format!("1e-{scale}").parse::<Decimal>()?)?;
            a = &a + &a * &x;
            b = &b + &b * &x;
        }
        // The common factors preserve ln(2) = ln(4)/2, but distributing
        // them would generate 2^depth different radix shifts on each side.
        let mut proof = (a - b).evaluator();
        proof.refine_with(&numkit::Context::new(precision)?)?;
        assert_eq!(proof.try_sign()?, expected);
        assert!(proof.progress().nodes_evaluated <= 5 * depth + 7);
        let bounds = proof.bounds().ok_or(RealError::Unresolved)?;
        assert!(bounds.contains_zero());
        assert_eq!(bounds.is_singleton(), expected.is_some());
    }
    Ok(())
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
        let log_sin = || Real::<T>::from(1).sin().ln();
        let bounds = (log_sin() - log_sin()).bounds_with(&T::Context::new(32)?)?;
        assert!(bounds.contains_zero() && !bounds.is_singleton());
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
        assert_eq!(shared.clone().ln().compare(&log(3))?, Ordering::Equal);

        // A separate use of the same addition still means 3, not ln(3).
        let mixed = &shared + shared.clone().ln();
        assert_eq!(mixed.enclose(8)?, (Real::from(3) + log(3)).enclose(8)?);

        // The same node is both a coefficient and part of a log argument.
        // 2 ln(1 + 2) = ln(9).
        let two = Real::<T>::from(2);
        let gap = &two * (Real::from(1) + &two).ln() - log(9);
        assert_eq!(gap.sign()?, Ordering::Equal);

        // The two logarithms share an arithmetic subtree. Each doubling
        // followed by division keeps its exact value unchanged.
        let mut x = shared;
        for _ in 0..256 {
            x = (&x + &x) / Real::from(2);
        }
        let a = -(&x * Real::from(-2));
        let b = Real::from(2) * (&x - Real::from(1));
        let product = a.ln() + b.ln();
        let mut proof = (product - log(24)).evaluator();
        assert!(!proof.step_with_budget(256)?);
        assert!(proof.bounds().is_none());
        proof.step()?;
        assert_eq!(proof.try_sign()?, Some(Ordering::Equal));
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
            assert_eq!((&invalid - &invalid).sign(), Err(RealError::Domain));
        }
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let product = third * Real::from(3);
        let argument = &product - &one;
        let zero = argument.clone().ln();
        assert_eq!((&zero - &zero).sign(), Err(RealError::Domain));
        let tiny = Real::from(Rational::new(1, 1_000_000_000_000_000_000)?);
        let positive = (argument + &tiny).ln();
        assert_eq!((&positive - &positive).sign()?, Ordering::Equal);
        // This argument is positive but still reaches zero at low precision.
        let uncertain = (product - (&one - &tiny)).ln();
        assert_eq!(
            (&uncertain - &uncertain).bounds_with(&T::Context::new(8)?),
            Err(RealError::Unresolved)
        );
        let gap = (&two + tiny).ln() - two.clone().ln();
        let mut trial = gap.evaluator();
        trial.refine_with(&T::Context::new(8)?)?;
        assert_eq!(trial.try_sign()?, None);
        assert_eq!(gap.sign()?, Ordering::Greater);
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}
