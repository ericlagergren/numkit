//! Exact quarter turns of an explicit π and a reduced rational leaf.
use core::cmp::Ordering::{Equal, Greater, Less};

use numkit::{
    BigInt, BigUint, Decimal, FloatContext, Rational,
    binary::Float,
    real::{Accuracy, Limits, Real, RealEndpoint, RealError, ReductionLimits, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn all_quadrants_in_both_radices() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let pi = Real::<T>::pi();
        assert_eq!(pi.clone().sin().sign(16)?.value, Equal);
        assert_eq!(pi.clone().cos().compare(&Real::from(-1), 16)?.value, Equal);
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
                assert_eq!(x.clone().sin().compare(&s, 16)?.value, Equal);
                assert_eq!(x.clone().cos().compare(&c, 16)?.value, Equal);
                if phase.is_multiple_of(2) {
                    assert_eq!(x.tan().sign(16)?.value, Equal);
                } else {
                    assert_eq!(x.tan().sign(16), Err(RealError::Domain));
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
        assert_eq!(angle.sin().sign(32)?.value, Less);
        let reverse = &pi / Real::from(-q.checked_recip()?);
        assert_eq!(reverse.sin().sign(32)?.value, Greater);
        let even = Real::from(Rational::from_ratio(
            BigInt::from(large.clone()),
            1_u8.into(),
        )?);
        assert_eq!((&pi * even).cos().compare(&Real::from(1), 32)?.value, Equal);
        // These denominators have low word 1 or 2, but neither divides 2.
        for low in [1_u8, 2] {
            let tiny = Rational::from_ratio(1.into(), &large + low)?;
            let inverse = Real::from(tiny.checked_recip()?);
            let arg = &pi * Real::from(tiny);
            assert_eq!(arg.sin().sign(32)?.value, Greater);
            assert_eq!((&pi / inverse).sin().sign(32)?.value, Greater);
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn charge_the_argument_and_preserve_zero_signs_and_errors() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let pi = Real::<T>::pi();
        let half = &pi / Real::from(2);
        let cx = T::Context::new(4)?;
        for zero in [pi.clone().sin(), half.clone().cos(), pi.clone().tan()] {
            assert_eq!(zero.sign(16)?.value, Equal);
            assert_eq!(zero.round_with(&cx, 16), Err(RealError::Unresolved));
        }
        let zero = (&pi * Real::from(0)).sin().round_with(&cx, 16)?.value;
        assert!(zero.is_zero() && !zero.is_sign_negative());
        for invalid in [&pi / Real::from(0), &pi * Real::from(-1).sqrt()] {
            assert_eq!(invalid.sin().sign(16), Err(RealError::Domain));
        }
        let limits = Limits::new(16);
        let terms = pi.decide_sign(limits).evaluation.work.terms;
        let pair = half.clone().cos() + half.sin();
        let run = |limits| {
            pair.evaluate_with_reductions(
                Accuracy::absolute(T::ZERO),
                limits,
                ReductionLimits {
                    max_steps: 0,
                    ..ReductionLimits::default()
                },
            )
        };
        let report = run(limits);
        assert_eq!(report.halvings, 0);
        assert_eq!(report.evaluation.work.nodes, 6);
        assert_eq!(report.evaluation.work.terms, terms);
        assert_eq!(report.evaluation.stop, Stop::Satisfied);
        for short in [
            Limits {
                max_terms: terms - 1,
                ..limits
            },
            Limits {
                max_nodes: 5,
                ..limits
            },
            Limits {
                max_scratch: 5,
                ..limits
            },
        ] {
            assert_eq!(run(short).evaluation.stop, Stop::Work);
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}
