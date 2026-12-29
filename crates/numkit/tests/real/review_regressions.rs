//! Certification boundaries for zero signs, working precision and expression depth.
use core::cmp::Ordering;

use numkit::{
    Bid32, Context, ConversionError, Decimal, MAX_EXPONENT, Rounding,
    real::{DecimalReal as Real, RealError},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn mathematical_zero_rounds_consistently() -> Test {
    let one = Real::from(1);
    let zero = &one - &one;
    let neg = Real::try_from(-Decimal::ZERO)?;
    for x in [
        zero.clone(),
        &zero * &one,
        &one * &zero,
        &zero / -&one,
        neg,
        -zero,
    ] {
        let z = x.round_to::<Bid32>(Rounding::HalfEven)?;
        assert!(z.is_zero() && !z.is_sign_negative());
        let z = x.round_with(&Context::new(7)?)?;
        assert!(z.is_zero() && !z.is_sign_negative());
    }
    Ok(())
}

#[test]
fn exact_input_fits_after_refining_the_upper_endpoint() -> Test {
    // The first 16-digit upper bound overflows. At 17 digits the input fits.
    let value = Decimal::from_parts(false, 99_999_999_999_999_999u64.into(), MAX_EXPONENT - 16)?;
    for (x, sign) in [(value.clone(), Ordering::Greater), (-value, Ordering::Less)] {
        let point = Real::try_from(x.clone())?;
        let mut e = point.evaluator();
        e.step()?;
        assert_eq!(e.try_sign()?, None);
        e.refine_with(&Context::new(17)?)?;
        assert_eq!(e.try_sign()?, Some(sign));
        assert_eq!(e.progress().passes, 2);
        assert_eq!(point.round_with(&Context::new(18)?)?, x);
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
    assert_eq!(((&a - &a) * &a).sign()?, Ordering::Equal);
    // At 16 digits the subtraction straddles zero and the product
    // overflows. One more digit makes the cancellation exact.
    // Keep the two operands structurally distinct to exercise the retry.
    // Construct a distinct expression which fits even near Emax.
    let b = Real::from(numkit::Rational::new(2, 1)?);
    let x = (&a - (&a / &b) * b) * a;
    let mut e = x.evaluator();
    e.step()?;
    assert_eq!(e.try_sign()?, None);
    e.refine_with(&Context::new(18)?)?;
    assert_eq!(e.try_sign()?, Some(Ordering::Equal));
    Ok(())
}

#[test]
fn genuine_range_error_is_terminal() -> Test {
    let x = Decimal::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let mut e = Real::try_from(x)?.evaluator();
    assert_eq!(e.step(), Err(RealError::Arithmetic(ConversionError::Range)));
    assert_eq!(e.progress().passes, 1);
    Ok(())
}

#[test]
fn provable_overflow_does_not_retry() -> Test {
    let big = Real::try_from(Decimal::from_parts(false, 1u8.into(), MAX_EXPONENT)?)?;
    let tiny = (-&big).exp().bounds_with(&Context::new(16)?)?;
    assert!(tiny.contains_zero() && !tiny.is_singleton());
    for x in [
        &big * Real::from(10),
        &big / Real::try_from(Decimal::new(1, 2))?,
        big.exp(),
    ] {
        assert_eq!(x.sign()?, Ordering::Greater);
        let mut e = x.evaluator();
        assert_eq!(e.step(), Err(RealError::Arithmetic(ConversionError::Range)));
        assert_eq!(e.step(), Err(RealError::Arithmetic(ConversionError::Range)));
        assert_eq!(e.progress().passes, 1);
    }
    Ok(())
}

#[test]
fn sum_and_hyperbolic_overflow_are_terminal() -> Test {
    let y = Real::try_from(Decimal::from_parts(false, 9_u8.into(), MAX_EXPONENT)?)?;
    let t = Real::from(numkit::Rational::from_integer(
        3_000_000_000_000_000_000_i128,
    ));
    let range = Err(RealError::Arithmetic(ConversionError::Range));
    for x in [
        &y + &y,
        &y - -&y,
        -&y + -&y,
        -&y - &y,
        t.clone().sinh(),
        (-&t).sinh(),
        t.cosh(),
    ] {
        let mut evaluator = x.evaluator();
        assert_eq!(evaluator.step(), range);
        assert_eq!(evaluator.step(), range);
        assert_eq!(evaluator.progress().passes, 1);
    }
    Ok(())
}

#[test]
fn sum_overflow_from_a_far_endpoint_can_refine() -> Test {
    let exponent = MAX_EXPONENT - 16;
    let value = Decimal::from_parts(false, 49_999_999_999_999_999_u64.into(), exponent)?;
    let expected = Decimal::from_parts(false, 99_999_999_999_999_998_u64.into(), exponent)?;
    let point = Real::try_from(value)?;
    let cx = Context::new(18)?;
    for (x, expected) in [
        (&point + &point, expected.clone()),
        (&point - -&point, expected.clone()),
        (-&point + -&point, -&expected),
        (-&point - &point, -expected),
    ] {
        let mut evaluator = x.evaluator();
        evaluator.step()?;
        assert!(evaluator.bounds().is_none());
        evaluator.refine_with(&cx)?;
        assert_eq!(evaluator.try_round_with(&cx)?, Some(expected));
    }
    Ok(())
}

#[test]
fn refine_after_unresolved_log_reduction() -> Test {
    let x = Real::from(2).ln();
    let mut e = x.evaluator();
    e.refine_with(&Context::new(1)?)?;
    assert!(e.bounds().is_none());
    assert_eq!(e.progress().series_terms, 0);
    e.refine_with(&Context::new(16)?)?;
    assert!(
        e.bounds()
            .ok_or("no bounds")?
            .contains("0.69314718055994530942".parse()?)
    );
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
    assert_eq!(one.sign()?, Ordering::Greater);
    assert_eq!(one.compare(&Real::from(0))?, Ordering::Greater);
    let less = one.compare(&two)?;
    assert_eq!(less, Ordering::Less);
    assert!(
        (&one - &two)
            .bounds_with(&Context::new(64)?)?
            .contains(-Decimal::ONE)
    );
    assert_eq!(two.compare(&one)?, Ordering::Greater);
    assert_eq!((-one).compare(&two)?, Ordering::Less);
    Ok(())
}

#[test]
fn comparison_shares_nodes_and_charges_the_difference() -> Test {
    let a = Real::from(2).sqrt();
    let b = &a + Real::from(1);
    let mut e = (&a - &b).evaluator();
    e.step()?;
    assert_eq!(e.try_sign()?, Some(Ordering::Less));
    assert_eq!(e.progress().nodes_evaluated, 5);
    Ok(())
}

#[test]
fn shared_differences_prove_zero_after_domain_checks() -> Test {
    use numkit::{
        FloatContext, Rational,
        real::{Real, RealEndpoint},
    };

    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let root = Real::<T>::from(2).sqrt();
        let zero = &root - &root;
        assert_eq!(zero.sign()?, Ordering::Equal);
        let rounded = zero.round_with(&T::Context::new(4)?)?;
        assert!(rounded.is_zero() && !rounded.is_sign_negative());
        assert_eq!((Real::from(1) / zero).sign(), Err(RealError::Domain));
        let independent = &root - Real::from(2).sqrt();
        assert_eq!(independent.sign()?, Ordering::Equal);
        let near = Real::from(Rational::new(10_001, 10_000)?);
        let below = Real::from(Rational::new(10_002, 10_000)?);
        let gap: Real<T> = near - below;
        assert!(gap.bounds_with(&T::Context::new(3)?)?.contains_zero());
        assert_eq!(gap.sign()?, Ordering::Less);

        let invalid = Real::<T>::from(-1).sqrt();
        assert_eq!((&invalid - &invalid).sign(), Err(RealError::Domain));
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let product = third * Real::from(3);
        let gap = product - Real::from(1);
        let proven = gap.clone().sqrt();
        assert_eq!((&proven - &proven).sign()?, Ordering::Equal);
        let epsilon = Real::from(Rational::new(1, 10_u128.pow(25))?);
        let positive = (gap + &epsilon).sqrt();
        assert_eq!((&positive - &positive).sign()?, Ordering::Equal);
        let uncertain = (&root - (&root - epsilon)).sqrt();
        assert_eq!(
            (&uncertain - &uncertain).bounds_with(&T::Context::new(16)?),
            Err(RealError::Unresolved)
        );
        let mut deep = root;
        for _ in 0..1024 {
            deep = -deep;
        }
        assert_eq!((&deep - &deep).sign()?, Ordering::Equal);
        Ok(())
    }
    check::<Decimal>()?;
    check::<numkit::binary::Float>()
}

#[test]
fn exact_decimal_cancellation_has_one_canonical_zero() -> Test {
    let x = Real::try_from(Decimal::new(12345, 3))?;
    let (lo, hi) = (&x - &x).enclose(8)?.into_bounds();
    assert!(lo.is_zero() && !lo.is_sign_negative());
    assert!(hi.is_zero() && !hi.is_sign_negative());
    Ok(())
}

#[test]
fn shared_fraction_growth_does_not_expand_an_exact_power() -> Test {
    // Each squaring doubles the denominator's decimal scale. The
    // expanded denominator would have over 32 trillion digits.
    let d = 10_i128.pow(30);
    let mut y = Real::from(numkit::Rational::new(d + 1, d as u128)?);
    for _ in 0..40 {
        y = &y * &y;
    }
    // Cross-checked using 100-digit decimal arithmetic.
    let cx = Context::new(24)?;
    assert_eq!(
        Real::from(2).pow(y.clone()).round_with(&cx)?,
        "2.00000000000000000152425".parse::<Decimal>()?
    );
    assert_eq!(
        y.log(Real::from(2)).round_with(&cx)?,
        "1.58625997279218703409961e-18".parse::<Decimal>()?
    );
    Ok(())
}

#[test]
fn cancellation_before_exponential_reduction_retries_at_higher_precision() -> Test {
    let a = Real::try_from("1.2345678901234567e5000".parse::<Decimal>()?)?;
    let b = Real::from(2);
    let gap = &a - (&a / &b) * b;
    for (expr, exact) in [
        (gap.clone().exp(), Decimal::ONE),
        (gap.clone().sinh(), Decimal::ZERO),
        (gap.cosh(), Decimal::ONE),
    ] {
        let mut e = expr.evaluator();
        assert!(e.step_with_budget(64)?);
        assert!(e.bounds().is_none());
        assert_eq!(e.progress().reductions, 0);
        e.step()?;
        assert_eq!(e.try_round_with(&Context::new(8)?)?, Some(exact));
    }
    Ok(())
}
