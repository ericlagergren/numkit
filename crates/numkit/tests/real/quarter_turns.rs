//! Exact quarter turns of an explicit π and a reduced rational leaf.
use core::cmp::Ordering::{Equal, Greater, Less};

use numkit::{
    BigInt, BigUint, Decimal, FloatContext, Rational,
    binary::Float,
    real::{Real, RealEndpoint, RealError},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn all_quadrants_in_both_radices() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let pi = Real::<T>::pi();
        assert_eq!(pi.clone().sin().sign()?, Equal);
        assert_eq!(pi.clone().cos().compare(&Real::from(-1))?, Equal);
        for k in -8_i128..=8 {
            if k == 0 {
                continue;
            }
            let q = Rational::new(k, 2)?;
            let inverse = Real::from(q.checked_recip()?);
            let r = Real::from(q);
            let phase = k.rem_euclid(4) as usize;
            let s = Real::from([0, 1, 0, -1][phase]);
            let c = Real::from([1, 0, -1, 0][phase]);
            for x in [&r * &pi, &pi * &r, &pi / inverse] {
                assert_eq!(x.clone().sin().compare(&s)?, Equal);
                assert_eq!(x.clone().cos().compare(&c)?, Equal);
                if phase.is_multiple_of(2) {
                    assert_eq!(x.tan().sign()?, Equal);
                } else {
                    assert_eq!(x.tan().sign(), Err(RealError::Domain));
                }
            }
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn inspect_low_bits_only_after_checking_the_denominator() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let pi = Real::<T>::pi();
        let large = BigUint::from(1_u8) << 8192_usize;
        let q = Rational::from_ratio(BigInt::from(&large + 3_u8), 2_u8.into())?;
        let angle = &pi * Real::from(q.clone());
        assert_eq!(angle.sin().sign()?, Less);
        let reverse = &pi / Real::from(-q.checked_recip()?);
        assert_eq!(reverse.sin().sign()?, Greater);
        let even = Real::from(Rational::from_ratio(
            BigInt::from(large.clone()),
            1_u8.into(),
        )?);
        assert_eq!((&pi * even).cos().compare(&Real::from(1))?, Equal);
        // These denominators have low word 1 or 2, but neither divides 2.
        for low in [1_u8, 2] {
            let tiny = Rational::from_ratio(1.into(), &large + low)?;
            let inverse = Real::from(tiny.checked_recip()?);
            let arg = &pi * Real::from(tiny);
            assert_eq!(arg.sin().sign()?, Greater);
            assert_eq!((&pi / inverse).sin().sign()?, Greater);
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn charge_the_argument_and_preserve_exact_zeros_and_errors() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let pi = Real::<T>::pi();
        let half = &pi / Real::from(2);
        let cx = T::Context::new(4)?;
        for zero in [pi.clone().sin(), half.clone().cos(), pi.clone().tan()] {
            assert_eq!(zero.sign()?, Equal);
            let rounded = zero.round_with(&cx)?;
            assert!(rounded.is_zero() && !rounded.is_sign_negative());
        }
        let zero = (&pi * Real::from(0)).sin().round_with(&cx)?;
        assert!(zero.is_zero() && !zero.is_sign_negative());
        for invalid in [&pi / Real::from(0), &pi * Real::from(-1).sqrt()] {
            assert_eq!(invalid.sin().sign(), Err(RealError::Domain));
        }
        let mut angle = pi.evaluator();
        angle.step()?;
        let terms = angle.progress().series_terms;
        let pair = half.clone().cos() + half.sin();
        let mut evaluator = pair.evaluator();
        assert!(!evaluator.step_with_budget(terms + 5)?);
        assert!(evaluator.bounds().is_none());
        evaluator.step()?;
        assert_eq!(evaluator.try_round_with(&cx)?, Some(T::ONE));
        let progress = evaluator.progress();
        assert_eq!(progress.reductions, 0);
        assert_eq!(progress.nodes_evaluated, 6);
        assert_eq!(progress.series_terms, terms);
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn exact_quarter_turns_take_part_in_cancellation_proofs() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let pi = Real::<T>::pi();
        let half = &pi / Real::from(2);
        let cx = T::Context::new(32)?;
        for zero in [pi.clone().sin(), half.clone().cos(), pi.tan()] {
            for op in [Real::ln, Real::sqrt] {
                let expr = &zero + op(Real::from(2)) - op(Real::from(2));
                let mut evaluator = expr.evaluator();
                evaluator.refine_with(&cx)?;
                assert_eq!(evaluator.try_sign()?, Some(Equal));
                assert_eq!(evaluator.try_round_with(&cx)?, Some(T::ZERO));
                assert!(evaluator.progress().nodes_evaluated >= 8);
            }
        }
        let pole = half.tan();
        assert_eq!((&pole - &pole).bounds_with(&cx), Err(RealError::Domain));
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}
