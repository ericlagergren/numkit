//! Certification boundaries for zero signs, working precision and expression depth.
use core::cmp::Ordering;

use numkit::{
    Bid32, Context, ConversionError, Decimal, MAX_EXPONENT, Rounding,
    real::{Accuracy, DecimalReal as Real, Limits, RealError, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn multiplication_preserves_an_undecided_zero_sign() -> Test {
    let one = Real::from(1);
    let zero = &one - &one;
    let round = |x: Real| x.decide_round_to::<Bid32>(Rounding::HalfEven, Limits::new(64));
    for x in [zero.clone(), &zero * &one, &one * &zero, &zero * -&one] {
        let decision = round(x);
        assert!(decision.value.is_none());
        assert_eq!(decision.evaluation.stop, Stop::Precision);
        let bounds = decision.evaluation.bounds.ok_or("missing bounds")?;
        let (lo, hi) = bounds.as_bounds();
        assert!(lo.is_zero() && lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
    }
    let negative = Real::try_from(-Decimal::ZERO)?;
    let z = round(negative * one).result()?.value;
    assert!(z.is_zero() && z.is_sign_negative());
    Ok(())
}

#[test]
fn division_preserves_an_undecided_zero_sign() -> Test {
    let one = Real::from(1);
    let zero = &one - &one;
    let cx = Context::new(7)?;
    for x in [zero.clone(), &zero / &one, &zero / -&one] {
        assert_eq!(x.round_with(&cx, 64), Err(RealError::Unresolved));
    }
    let z = (Real::try_from(-Decimal::ZERO)? / one).round_with(&cx, 64)?;
    assert!(z.value.is_zero() && z.value.is_sign_negative());
    Ok(())
}

#[test]
fn exact_input_fits_after_refining_the_upper_endpoint() -> Test {
    // The first 16-digit upper bound overflows. At 17 digits the input fits.
    let value = Decimal::from_parts(false, 99_999_999_999_999_999u64.into(), MAX_EXPONENT - 16)?;
    for (x, sign) in [(value.clone(), Ordering::Greater), (-value, Ordering::Less)] {
        let point = Real::try_from(x.clone())?;
        let decision = point.decide_sign(Limits::new(64));
        assert_eq!(decision.value, Some(sign));
        assert_eq!(decision.evaluation.passes, 2);
        assert_eq!(point.round_with(&Context::new(18)?, 64)?.value, x);
        let exact = point.evaluate(Accuracy::absolute(Decimal::ZERO), Limits::new(17));
        assert!(exact.result()?.contains(x));
        assert_eq!(
            point.sign(16),
            Err(RealError::Arithmetic(ConversionError::Range))
        );
        let mut limits = Limits::new(64);
        limits.max_nodes = 1;
        assert_eq!(point.decide_sign(limits).evaluation.stop, Stop::Work);
    }
    Ok(())
}

#[test]
fn provisional_intermediate_overflow_can_cancel() -> Test {
    let digits = 12_345_678_901_234_567u64;
    let value = Decimal::from_parts(false, digits.into(), MAX_EXPONENT - 16)?;
    let a = Real::try_from(value.clone())?;
    // Sharing proves cancellation before the product can overflow.
    assert_eq!(((&a - &a) * &a).sign(16)?.value, Ordering::Equal);
    // At 16 digits independently built inputs straddle zero on
    // subtraction and the product overflows. One more digit suffices.
    let x = (&a - Real::try_from(value)?) * a;
    let decision = x.decide_sign(Limits::new(17));
    assert_eq!(decision.evaluation.passes, 2);
    assert_eq!(decision.result()?.value, Ordering::Equal);
    Ok(())
}

#[test]
fn genuine_range_error_is_terminal() -> Test {
    let x = Decimal::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let report = Real::try_from(x)?.decide_sign(Limits::new(64));
    assert_eq!(report.evaluation.passes, 1);
    assert_eq!(
        report.result(),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    Ok(())
}

#[test]
fn refine_after_unresolved_log_reduction() -> Test {
    let x = Real::from(2).ln();
    let goal = Accuracy::absolute(Decimal::new(1, 10));
    let mut limits = Limits::new(64);
    limits.initial_precision = 1;
    let report = x.evaluate(goal.clone(), limits);
    assert!(report.passes > 1);
    assert!(report.result()?.contains("0.69314718055994530942".parse()?));
    let coarse = x.evaluate(goal, Limits::new(1));
    assert_eq!(coarse.stop, Stop::Precision);
    assert_eq!(coarse.work.terms, 0);
    Ok(())
}

#[test]
fn compare_at_the_supported_expression_depth() -> Test {
    let mut one = Real::from(1);
    let mut two = Real::from(2);
    for _ in 0..256 {
        one = -one;
        two = -two;
    }
    assert_eq!(one.sign(64)?.value, Ordering::Greater);
    assert_eq!(one.compare(&Real::from(0), 64)?.value, Ordering::Greater);
    let less = one.compare(&two, 64)?;
    assert_eq!(less.value, Ordering::Less);
    assert!(less.bounds.contains(-Decimal::ONE));
    assert_eq!(two.compare(&one, 64)?.value, Ordering::Greater);
    assert_eq!((-one).compare(&two, 64)?.value, Ordering::Less);
    Ok(())
}

#[test]
fn comparison_shares_nodes_and_charges_the_difference() {
    let a = Real::from(2).sqrt();
    let b = &a + Real::from(1);
    let mut limits = Limits::new(64);
    // Four expression nodes, plus the final subtraction.
    limits.max_nodes = 4;
    assert_eq!(a.decide_compare(&b, limits).evaluation.stop, Stop::Work);
    limits.max_nodes = 5;
    let comparison = a.decide_compare(&b, limits);
    assert_eq!(comparison.value, Some(Ordering::Less));
    assert_eq!(comparison.evaluation.work.nodes, 5);
}

#[test]
fn shared_differences_prove_zero_after_evaluating_the_input() -> Test {
    use numkit::{
        FloatContext, Rational,
        real::{Real, RealEndpoint},
    };

    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let root = Real::<T>::from(2).sqrt();
        let zero = &root - &root;
        let result = zero.sign(8)?;
        assert_eq!(result.value, Ordering::Equal);
        let (lo, hi) = result.bounds.as_bounds();
        assert!(lo.is_zero() && lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
        let exact = zero.evaluate(Accuracy::absolute(T::ZERO), Limits::new(8));
        assert_eq!(exact.passes, 1);
        assert_eq!(exact.work.nodes, 3);
        assert!(exact.result()?.is_singleton());
        assert_eq!(
            zero.round_with(&T::Context::new(4)?, 16),
            Err(RealError::Unresolved)
        );
        assert_eq!((Real::from(1) / zero).sign(16), Err(RealError::Domain));

        let independent = &root - Real::from(2).sqrt();
        assert_eq!(independent.sign(1), Err(RealError::Unresolved));
        assert_eq!(independent.sign(16)?.value, Ordering::Equal);
        let near = Real::from(Rational::new(10_001, 10_000)?);
        let below = Real::from(Rational::new(10_002, 10_000)?);
        let gap: Real<T> = near - below;
        assert_eq!(gap.sign(3), Err(RealError::Unresolved));
        assert_eq!(gap.sign(32)?.value, Ordering::Less);

        let invalid = Real::<T>::from(-1).sqrt();
        assert_eq!((&invalid - &invalid).sign(8), Err(RealError::Domain));
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let gap = third * Real::from(3) - Real::from(1);
        let proven = gap.clone().sqrt();
        assert_eq!((&proven - &proven).sign(16)?.value, Ordering::Equal);
        let uncertain = (gap + Real::from(Rational::new(1, 10_u128.pow(25))?)).sqrt();
        assert_eq!(
            (&uncertain - &uncertain).sign(16),
            Err(RealError::Unresolved)
        );
        let mut limits = Limits::new(8);
        limits.max_terms = 0;
        let pi = Real::<T>::pi();
        assert_eq!((&pi - &pi).decide_sign(limits).evaluation.stop, Stop::Work);

        let mut deep = root;
        for _ in 0..1024 {
            deep = -deep;
        }
        let gap = &deep - &deep;
        limits.max_nodes = 1026;
        assert_eq!(gap.decide_sign(limits).evaluation.stop, Stop::Work);
        limits.max_nodes += 1;
        assert_eq!(gap.decide_sign(limits).result()?.value, Ordering::Equal);
        Ok(())
    }
    check::<Decimal>()?;
    check::<numkit::binary::Float>()
}

#[test]
fn shared_exact_decimal_difference_retains_its_quantum() -> Test {
    let x = Real::try_from(Decimal::new(12345, 3))?;
    let (lo, hi) = (&x - &x).enclose(8)?.into_bounds();
    assert_eq!((lo.scale(), hi.scale()), (3, 3));
    assert!(lo.is_zero() && lo.is_sign_negative());
    assert!(hi.is_zero() && !hi.is_sign_negative());
    Ok(())
}
