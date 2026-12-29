//! Round only once and keep independent evidence of each decision.
use core::cmp::Ordering;

use numkit::{
    Bid32, Bid128, Context, ConversionError, Decimal, Dpd32, Dpd128, Fixed64, Numeric, Rational,
    Rounding, Status,
    real::{DecimalReal as Real, Limits, RealError, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;
type Cents = Fixed64<2>;
const EVEN: Rounding = Rounding::HalfEven;
const MODES: [Rounding; 10] = [
    EVEN,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

#[test]
fn balance_retains_the_deciding_interval() -> Test {
    let balance = Real::from(100) * Real::from(Rational::new(1, 20)?).exp();
    assert_eq!(balance.enclose(2)?.try_round_to::<Cents>(EVEN)?, None);
    let result = balance.decide_round_to::<Cents>(EVEN, Limits::new(128));
    assert_eq!(result.evaluation.stop, Stop::Satisfied);
    assert_eq!(result.evaluation.passes, 1);
    assert!(result.evaluation.precision < 128);
    let proof = result.result()?;
    assert_eq!(proof.value.raw(), 10513);
    assert!(
        proof
            .bounds
            .contains("105.127109637602403969751763633564522".parse()?)
    );
    assert_eq!(proof.bounds.try_round_to::<Cents>(EVEN)?, Some(proof.value));

    let tight = balance.decide_round_to::<Cents>(EVEN, Limits::new(3));
    assert_eq!(tight.value, None);
    assert_eq!(tight.evaluation.stop, Stop::Precision);
    assert!(
        tight
            .evaluation
            .bounds
            .as_ref()
            .is_some_and(|b| !b.is_singleton())
    );
    assert_eq!(tight.result(), Err(RealError::Unresolved));
    let mut limits = Limits::new(128);
    limits.max_terms = 0;
    let interrupted = balance.decide_round_to::<Cents>(EVEN, limits);
    assert_eq!(interrupted.value, None);
    assert_eq!(interrupted.evaluation.stop, Stop::Work);
    assert_eq!(interrupted.result(), Err(RealError::Limit));
    Ok(())
}

#[test]
fn modes_ties_and_direct_rounding() -> Test {
    for (n, d) in [
        (249, 200),
        (-249, 200),
        (1, 3),
        (-1, 3),
        (1999, 200),
        (21, 20),
        (-51, 1000),
    ] {
        let ratio = Rational::new(n, d)?;
        let expr = Real::from(ratio.clone());
        for mode in MODES {
            let proof = expr.round_to::<Cents>(mode, 64)?;
            assert_eq!(proof.value, Cents::from_big_rational_round(&ratio, mode)?.0);
            assert_eq!(proof.bounds.try_round_to::<Cents>(mode)?, Some(proof.value));
            let numeric = expr.round_to::<Numeric<5, 2>>(mode, 64)?;
            assert_eq!(
                numeric.value,
                Numeric::<5, 2>::from_big_rational_round(&ratio, mode)?.0
            );
        }
    }
    for (offset, cents) in [(-1, 124), (0, 124), (1, 125)] {
        let n = 124_500_000_000_000_000_000_i128 + offset;
        let expr = Real::from(Rational::new(n, 100_000_000_000_000_000_000)?);
        let proof = expr.round_to::<Cents>(EVEN, 64)?;
        assert_eq!(proof.value.raw(), cents);
        if offset == 1 {
            let intermediate = expr.round_with(&Context::new(4)?, 64)?;
            assert_eq!(intermediate.value, Decimal::new(1245, 3));
            assert_eq!(
                Real::try_from(intermediate.value)?
                    .round_to::<Cents>(EVEN, 64)?
                    .value
                    .raw(),
                124
            );
            assert_eq!(expr.round_to::<Cents>(EVEN, 16), Err(RealError::Unresolved));
        }
    }
    Ok(())
}

#[test]
fn signs_subnormals_and_carry() -> Test {
    for x in [
        Decimal::ZERO,
        -Decimal::ZERO,
        Decimal::new(1, 110),
        Decimal::new(-1, 110),
    ] {
        let negative = x.is_sign_negative();
        let expr = Real::try_from(x)?;
        let z = expr.round_to::<Dpd32>(EVEN, 32)?.value;
        assert!(z.is_zero());
        assert_eq!(z.is_sign_negative(), negative);
    }
    let tiny = Real::try_from(Decimal::new(1, 101))?;
    assert_eq!(
        tiny.round_to::<Bid32>(EVEN, 32)?.value,
        Bid32::MIN_POSITIVE_SUBNORMAL
    );
    let carry = Real::try_from(Decimal::new(99_999_995, 7))?;
    assert_eq!(
        carry.round_to::<Dpd32>(EVEN, 32)?.value,
        Dpd32::parse_exact("10")?
    );
    let big = Real::try_from(Decimal::new(1, -100))?;
    assert_eq!(
        big.round_to::<Bid32>(Rounding::Down, 32),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    // A low-precision upper endpoint of 1000 is out of range. The
    // original value is just below the overflow midpoint.
    let near = Real::try_from(Decimal::new(99949, 2))?;
    type Three = Numeric<3, 0>;
    let mut limits = Limits::new(16);
    limits.initial_precision = 2;
    let result = near.decide_round_to::<Three>(EVEN, limits);
    assert!(result.evaluation.passes > 1);
    assert_eq!(result.result()?.value, Three::parse_exact("999")?);
    Ok(())
}

#[test]
fn context_flags_stay_local() -> Test {
    let mut cx = Context::new(3)?
        .with_exponents(-2, 3)?
        .with_rounding(Rounding::Down);
    cx.traps = Status::INEXACT;
    cx.raise(Status::CLAMPED);
    let third = Real::from(Rational::new(1, 3)?);
    assert_eq!(third.round_with(&cx, 32)?.value, Decimal::new(333, 3));
    assert_eq!(
        Real::from(10_000).round_with(&cx, 32),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    assert_eq!(cx.status(), Status::CLAMPED);
    assert_eq!(cx.check(), Ok(()));
    Ok(())
}

#[test]
fn sign_before_decimal128_rounding() -> Test {
    let pi = Real::pi();
    let left = pi.clone().exp();
    let right = (Real::e() * pi.ln()).exp();
    let gap = &left - &right;
    let sign = gap.decide_sign(Limits::new(128));
    assert_eq!(sign.value, Some(Ordering::Greater));
    assert_eq!(left.compare(&right, 128)?.value, Ordering::Greater);
    assert_eq!(right.compare(&left, 128)?.value, Ordering::Less);
    let rounded = gap.decide_round_to::<Bid128>(EVEN, Limits::new(128));
    assert!(rounded.evaluation.precision > sign.evaluation.precision);
    let reference = "0.6815349144182235323019341634048124";
    assert_eq!(rounded.result()?.value, Bid128::parse_exact(reference)?);
    assert_eq!(
        gap.round_to::<Dpd128>(EVEN, 128)?.value,
        Dpd128::parse_exact(reference)?
    );
    Ok(())
}

#[test]
fn identity_requires_a_defined_value() -> Test {
    let root = Real::from(2).sqrt();
    let same = root.compare(&root.clone(), 16)?;
    assert_eq!(same.value, Ordering::Equal);
    assert!(same.bounds.contains_zero() && same.bounds.is_singleton());
    assert_eq!(
        root.compare(&Real::from(2).sqrt(), 32)?.value,
        Ordering::Equal
    );
    let invalid = Real::from(-1).sqrt();
    assert_eq!(invalid.compare(&invalid, 16), Err(RealError::Domain));
    assert_eq!(Real::from(0).sign(16)?.value, Ordering::Equal);
    assert_eq!(root.sign(0), Err(RealError::Limit));
    Ok(())
}

#[test]
fn exact_identities_retain_domain_checks() -> Test {
    let cx = Context::new(5)?.with_rounding(Rounding::Floor);
    let root = Real::from(2).sqrt();
    let square = &root * Real::from(2).sqrt();
    let two = Decimal::from(2);
    for expr in [square, Real::from(2).ln().exp()] {
        let bounds = expr.bounds_with(&cx)?;
        assert_eq!(bounds.as_bounds(), (&two, &two));
        assert_eq!(expr.round_with(&cx, 5)?.value, two);
    }
    let gap = &root - &root;
    assert_eq!(gap.sign(5)?.value, Ordering::Equal);
    assert_eq!(
        (Real::from(1) / gap).bounds_with(&cx),
        Err(RealError::Domain)
    );

    let bad = Real::from(-1).sqrt();
    for expr in [
        &bad * &bad,
        &bad - &bad,
        Real::from(0).ln().exp(),
        Real::from(-1).ln().exp(),
    ] {
        assert_eq!(expr.bounds_with(&cx), Err(RealError::Domain));
        assert_eq!(expr.sign(16), Err(RealError::Domain));
    }
    let negative_zero = Real::try_from(-Decimal::ZERO)?.sqrt();
    let squared = (&negative_zero * &negative_zero).bounds_with(&cx)?;
    assert!(squared.is_singleton() && squared.contains_zero());
    assert!(!squared.as_bounds().0.is_sign_negative());
    Ok(())
}

#[test]
fn one_pass_keeps_uncertainty_and_uses_the_target_precision() -> Test {
    let cx = Context::new(3)?.with_rounding(Rounding::Up);
    let third = Real::from(Rational::new(1, 3)?);
    assert_eq!(third.bounds_with(&cx)?.to_string(), "[0.333, 0.334]");
    let x = Real::try_from("1.000001".parse::<Decimal>()?)? - Real::from(1);
    let bounds = x.bounds_with(&cx)?;
    assert!(bounds.contains_zero() && !bounds.is_singleton());
    assert_eq!(
        x.clone().ln().exp().bounds_with(&cx),
        Err(RealError::Unresolved)
    );
    assert_eq!(x.ln().exp().sign(16)?.value, Ordering::Greater);
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(
        third.bounds_with(&Context::UNLIMITED),
        Err(RealError::Limit)
    );

    let root = numkit::real::BinaryReal::from(2).sqrt();
    let bounds = (&root * &root).bounds_with(&numkit::binary::Context::BINARY64)?;
    assert!(bounds.is_singleton() && bounds.contains(numkit::binary::Float::from(2)));
    Ok(())
}

#[test]
fn radical_separation_proves_zero_only_inside_the_bound() -> Test {
    let left = Real::from(2).sqrt() * Real::from(3).sqrt();
    let right = Real::from(6).sqrt();
    let gap = &left - &right;
    let coarse = gap.bounds_with(&Context::new(4)?)?;
    assert!(coarse.contains_zero() && !coarse.is_singleton());
    let fine = gap.bounds_with(&Context::new(64)?)?;
    assert!(fine.contains_zero() && fine.is_singleton());
    assert_eq!(left.compare(&right, 64)?.value, Ordering::Equal);
    assert_eq!((Real::from(1) / gap).sign(64), Err(RealError::Domain));

    // The perturbation disappears from both rounded operands at 64 digits.
    let tiny = Real::try_from(Decimal::new(1, 90))?;
    let near = (&left + tiny) - &right;
    assert!(!near.bounds_with(&Context::new(64)?)?.is_singleton());
    assert_eq!(near.sign(128)?.value, Ordering::Greater);

    let nested = Real::from(2).sqrt().sqrt();
    let identity = (&nested * &nested) / Real::from(2).sqrt() - Real::from(1);
    assert_eq!(identity.sign(128)?.value, Ordering::Equal);
    Ok(())
}

#[test]
fn radical_products_on_rounding_boundaries() -> Test {
    let four = Real::from(2).sqrt() * Real::from(8).sqrt();
    let tie = &four / Real::from(32);
    for mode in MODES {
        let mut cx = Context::new(2)?.with_rounding(mode);
        assert_eq!(four.round_with(&cx, 64)?.value, Decimal::from(4));
        assert_eq!(
            tie.round_with(&cx, 128)?.value,
            cx.round(&Decimal::new(125, 3))
        );
    }
    Ok(())
}

#[test]
fn log_relations_use_exact_weights_and_preserve_domains() -> Test {
    let cx = Context::new(16)?;
    let ln = |n| Real::from(n).ln();
    let half = Real::from(Rational::new(1, 2)?);
    let ratio = Real::from(Rational::new(2, 3)?);
    for x in [
        ln(2) + ln(3) - ln(6),
        Real::try_from(Decimal::new(1, -5000))?.ln() - Real::from(5000) * ln(10),
        half * ln(36) - ln(6),
        ln(8) / Real::from(3) - ln(2),
        ratio.ln() + ln(3) - ln(2),
        ln(12) - ln(18) + ln(3) - ln(2),
    ] {
        let bounds = x.bounds_with(&cx)?;
        assert!(bounds.contains_zero() && bounds.is_singleton());
        assert_eq!(x.sign(16)?.value, Ordering::Equal);
    }
    let near = Real::try_from("6.000000000000000000000000001".parse::<Decimal>()?)?;
    let diff = ln(2) + ln(3) - near.ln();
    assert!(!diff.bounds_with(&cx)?.is_singleton());
    assert_eq!(diff.sign(64)?.value, Ordering::Less);
    assert_eq!(
        (ln(-2) + ln(-3) - ln(6)).bounds_with(&cx),
        Err(RealError::Domain)
    );
    Ok(())
}
