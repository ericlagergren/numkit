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
            let (s, c) = match phase {
                0 => (0, 1),
                1 => (1, 0),
                2 => (0, -1),
                _ => (-1, 0),
            };
            let (s, c) = (Real::from(s), Real::from(c));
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

#[test]
fn small_offsets_survive_large_negative_quarter_turns() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let x = Real::<T>::from(Rational::new(-1, 3)?);
        for k in 0..4 {
            let q = Rational::new(-(1_i128 << 100) + k, 2)?;
            let turn = Real::from(q) * Real::<T>::pi();
            for (angle, sign, phase) in [
                (&x + &turn, -1, k),
                (&turn + &x, -1, k),
                (&x - &turn, -1, (4 - k) % 4),
                (&turn - &x, 1, k),
            ] {
                let (s, c) = match phase {
                    0 => (sign, 1),
                    1 => (1, -sign),
                    2 => (-sign, -1),
                    _ => (-1, sign),
                };
                assert_eq!(angle.clone().sin().sign()?, s.cmp(&0));
                assert_eq!(angle.clone().cos().sign()?, c.cmp(&0));
                assert_eq!(angle.tan().sign()?, (s * c).cmp(&0));
            }
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn resolve_both_sides_of_a_pole_without_losing_the_residual() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let pi = Real::<T>::pi();
        let turn = &pi / Real::from(Rational::new(2, (1_u128 << 100) + 1)?);
        let tiny = Real::from(Rational::new(1, 1_u128 << 100)?);
        let bound = Real::from(Rational::new(1_i128 << 99, 1)?);
        // For positive x = 2^-100, cos x > 1/2 and 0 < sin x < x.
        assert_eq!((&turn - &tiny).tan().compare(&bound)?, Greater);
        let negative = -bound;
        for angle in [&turn + &tiny, &tiny - &turn] {
            assert_eq!(angle.tan().compare(&negative)?, Less);
        }
        let half = &pi / Real::from(2);
        assert_eq!((half + Real::from(0)).tan().sign(), Err(RealError::Domain));
        for invalid in [&pi / Real::from(0) + &tiny, &turn - Real::from(-1).sqrt()] {
            assert_eq!(invalid.sin().sign(), Err(RealError::Domain));
        }
        for other in [&turn + Real::from(1), &turn + (&tiny * Real::from(2))] {
            let coarse = other.cos().bounds_with(&T::Context::new(16)?)?;
            assert_eq!(coarse.into_bounds(), (-T::ONE, T::ONE));
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn shifted_siblings_share_one_series_and_charge_the_angle() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let turn = Real::<T>::pi() * Real::from(Rational::new((1_i128 << 100) + 1, 2)?);
        let angle = turn - Real::from(Rational::new(1, 2)?);
        let sin = angle.clone().sin();
        let cos = angle.cos();
        let mut one = sin.evaluator();
        one.step()?;
        let terms = one.progress().series_terms;
        for pair in [&sin - &cos, &cos - &sin] {
            let mut evaluation = pair.evaluator();
            // One less unit than the eight nodes plus the series terms.
            assert!(!evaluation.step_with_budget(terms + 7)?);
            assert!(evaluation.bounds().is_none());
            evaluation.step()?;
            assert!(evaluation.bounds().is_some());
            assert_eq!(evaluation.progress().nodes_evaluated, 8);
            assert_eq!(evaluation.progress().series_terms, terms);
            assert_eq!(evaluation.progress().reductions, 0);
        }
        assert_eq!((&sin - &cos).sign()?, Greater);
        assert_eq!((&cos - &sin).sign()?, Less);
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}
