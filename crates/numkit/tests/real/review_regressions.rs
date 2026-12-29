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
    let a = Real::try_from(Decimal::from_parts(
        false,
        digits.into(),
        MAX_EXPONENT - 16,
    )?)?;
    // At 16 digits the subtraction straddles zero and the product
    // overflows. One more digit makes the cancellation exact.
    // Keep the two operands structurally distinct to exercise the retry.
    let x = (&a - (-(-&a))) * a;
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
