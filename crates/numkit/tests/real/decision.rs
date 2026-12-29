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
fn shared_square_roots_decide_products_in_both_radices() -> Test {
    use numkit::{
        FloatContext,
        real::{Bounds, Real, RealEndpoint},
    };

    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let two = Real::<T>::from(2);
        let root = two.clone().sqrt();
        for product in [&root * &root, &root * two.clone().sqrt()] {
            let proof = product.compare(&two, 8)?;
            assert_eq!(proof.value, Ordering::Equal);
            assert!(proof.bounds.is_singleton() && proof.bounds.contains_zero());
            for mode in MODES {
                let cx = T::Context::new(3)?.with_rounding(mode);
                let rounded = product.round_with(&cx, 8)?;
                assert_eq!(rounded.value, T::from(2));
                assert_eq!(rounded.bounds, Bounds::singleton(T::from(2))?);
                assert!(cx.status().is_empty());
            }
        }
        // 5/4 is exactly representable in both radices and ties at one decimal place.
        let r = Real::<T>::from(Rational::new(5, 4)?).sqrt();
        let tie = &r * &r;
        for (mode, expected) in [(EVEN, 12), (Rounding::HalfUp, 13)] {
            assert_eq!(tie.round_to::<Fixed64<1>>(mode, 8)?.value.raw(), expected);
        }
        let mut limits = Limits::new(8);
        limits.max_nodes = 2;
        let product = &root * &root;
        assert_eq!(product.decide_sign(limits).evaluation.stop, Stop::Work);
        limits.max_nodes = 3;
        let report = product.decide_sign(limits).evaluation;
        assert_eq!(report.stop, Stop::Satisfied);
        assert_eq!(report.work.nodes, 3);

        // Equal-looking bounds do not prove that the radicands agree.
        let separate = &root * Real::<T>::from(2).sqrt();
        assert!(!separate.enclose(8)?.is_singleton());
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let r = third.clone().sqrt();
        assert_eq!((&r * &r).enclose(8)?, third.enclose(8)?);
        Ok(())
    }
    check::<Decimal>()?;
    check::<numkit::binary::Float>()
}

#[test]
fn shared_square_roots_require_a_valid_domain() -> Test {
    use numkit::{
        FloatContext,
        real::{Real, RealEndpoint},
    };

    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let negative = Real::<T>::from(-1).sqrt();
        assert_eq!((&negative * &negative).sign(16), Err(RealError::Domain));
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let gap = third * Real::from(3) - Real::from(1);
        let root = gap.clone().sqrt();
        let product = &root * &root;
        let value = product.round_with(&T::Context::new(8)?, 16)?.value;
        assert!(value.is_zero() && !value.is_sign_negative());
        let uncertain = (gap + Real::from(Rational::new(1, 10_u128.pow(25))?)).sqrt();
        assert_eq!(
            (&uncertain * &uncertain).sign(16),
            Err(RealError::Unresolved)
        );
        let one = Real::<T>::from(1);
        for zero in [Real::from_exact(-T::ZERO)?, Real::from(0), &one - &one] {
            let root = zero.sqrt();
            let cx = T::Context::new(8)?;
            let z = (&root * &root).round_with(&cx, 16)?.value;
            assert!(z.is_zero() && !z.is_sign_negative());
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<numkit::binary::Float>()
}

#[test]
fn exp_of_log_certifies_the_input_without_reductions() -> Test {
    use numkit::{
        FloatContext,
        real::{Accuracy, Real, RealEndpoint, ReductionLimits},
    };

    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let two = Real::<T>::from(2);
        let identity = two.clone().ln().exp();
        let mut limits = Limits::new(1);
        limits.max_nodes = 2;
        limits.max_terms = 0;
        let reductions = ReductionLimits {
            max_square_roots: 0,
            max_halvings: 0,
            max_steps: 0,
        };
        let report =
            identity.evaluate_with_reductions(Accuracy::absolute(T::ZERO), limits, reductions);
        assert_eq!((report.halvings, report.square_roots), (0, 0));
        assert_eq!(report.evaluation.work.nodes, 2);
        assert_eq!(report.evaluation.work.terms, 0);
        let bounds = report.evaluation.result()?;
        assert!(bounds.is_singleton() && bounds.contains(T::from(2)));
        limits.max_nodes = 1;
        assert_eq!(identity.decide_sign(limits).evaluation.stop, Stop::Work);
        limits.max_nodes = 2;
        limits.max_scratch = 1;
        assert_eq!(identity.decide_sign(limits).evaluation.stop, Stop::Work);
        assert_eq!(identity.compare(&two, 8)?.value, Ordering::Equal);
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let same = third.clone().ln().exp();
        for mode in MODES {
            let cx = T::Context::new(8)?.with_rounding(mode);
            assert_eq!(same.round_with(&cx, 32)?, third.round_with(&cx, 32)?);
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<numkit::binary::Float>()
}

#[test]
fn exp_of_log_preserves_domains_and_shared_logarithms() -> Test {
    use numkit::real::{Real, RealEndpoint};

    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        for x in [
            Real::<T>::from(-1),
            Real::from(0),
            Real::from_exact(-T::ZERO)?,
            Real::from(-1).sqrt(),
            Real::from(1) / Real::from(0),
        ] {
            assert_eq!(x.ln().exp().sign(32), Err(RealError::Domain));
        }
        let big = Real::<T>::from(100_000);
        let one = (&big + Real::from(1)) - big;
        let identity = one.ln().exp();
        assert_eq!(identity.sign(3), Err(RealError::Unresolved));
        assert_eq!(identity.sign(32)?.value, Ordering::Greater);

        let mut limits = Limits::new(32);
        limits.max_terms = 0;
        let pi = Real::<T>::pi().ln().exp();
        assert_eq!(pi.decide_sign(limits).evaluation.stop, Stop::Work);

        let log = Real::<T>::from(2).ln();
        let exp = log.clone().exp();
        for (gap, sign) in [
            (&exp - &log, Ordering::Greater),
            (&log - &exp, Ordering::Less),
        ] {
            let result = gap.decide_sign(Limits::new(32));
            assert_eq!(result.value, Some(sign));
            assert_eq!(result.evaluation.work.nodes, 4);
            assert!(result.evaluation.work.terms > 0);
            assert_eq!(gap.decide_sign(limits).evaluation.stop, Stop::Work);
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<numkit::binary::Float>()
}

#[test]
fn asymmetric_operations_keep_operand_order_and_domain_checks() -> Test {
    use numkit::real::{Real, RealEndpoint};

    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let a = Real::<T>::from(2);
        let b = Real::<T>::from(8);
        for (expr, expected) in [
            (&a - &b, T::from(-6)),
            (&b - &a, T::from(6)),
            (&a / &b, T::from(0.25)),
            (&b / &a, T::from(4)),
        ] {
            let bounds = expr.enclose(8)?;
            assert!(bounds.is_singleton() && bounds.contains(expected));
        }
        let small = a.clone().atan2(b.clone()).enclose(8)?;
        let large = b.atan2(a).enclose(8)?;
        assert!(small.as_bounds().0 > &T::ZERO && small.as_bounds().1 < &T::ONE);
        assert!(large.as_bounds().0 > &T::ONE && large.as_bounds().1 < &T::from(2));

        let zero = Real::<T>::from(0);
        let one = Real::<T>::from(1);
        assert_eq!((&one / &zero).sign(32), Err(RealError::Domain));
        assert_eq!((&zero / &one).sign(32)?.value, Ordering::Equal);
        assert_eq!(zero.clone().atan2(zero).sign(32), Err(RealError::Domain));
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let gap = third * Real::from(3) - &one;
        assert_eq!((&one / &gap).sign(16), Err(RealError::Domain));
        let uncertain = gap + Real::from(Rational::new(1, 10_u128.pow(25))?);
        assert_eq!((&one / &uncertain).sign(16), Err(RealError::Unresolved));
        assert_eq!(uncertain.atan2(-one).sign(16), Err(RealError::Unresolved));
        Ok(())
    }
    check::<Decimal>()?;
    check::<numkit::binary::Float>()
}

#[test]
fn separated_products_round_on_nonzero_boundaries() -> Test {
    use numkit::{
        FloatContext,
        real::{Real, RealEndpoint},
    };

    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        // Two independent radicals force ordinary intervals to straddle 2.
        let two = Real::<T>::from(2).sqrt() * Real::<T>::from(2).sqrt();
        for sign in [-1, 1] {
            let product = if sign < 0 { -&two } else { two.clone() };
            for mode in [
                Rounding::Floor,
                Rounding::Ceiling,
                Rounding::Down,
                Rounding::Up,
                Rounding::ZeroFiveUp,
            ] {
                let cx = T::Context::new(2)?.with_rounding(mode);
                let proof = product.round_with(&cx, 128)?;
                assert_eq!(proof.value, T::from(sign * 2));
                assert_eq!(proof.bounds.try_round_in(&cx)?, Some(proof.value));
            }
            // At a radix transition ZeroFiveUp can skip the exact grid
            // point in both directions and the step sizes are unequal.
            let unit = &product / Real::from(2);
            for precision in [2, 4, 7] {
                let cx = T::Context::new(precision)?.with_rounding(Rounding::ZeroFiveUp);
                let proof = unit.round_with(&cx, 256)?;
                assert_eq!(proof.value, T::from(sign));
                assert_eq!(proof.bounds.try_round_in(&cx)?, Some(proof.value));
            }
            // At precision 2, 1.25 and 1.75 are exact halfway cases
            // with opposite last-digit parity in both radices.
            for n in [5, 7] {
                let tie = &product * Real::from(Rational::new(n, 8)?);
                let exact = Rational::new(i128::from(sign) * n, 4)?;
                for mode in [
                    EVEN,
                    Rounding::HalfUp,
                    Rounding::HalfDown,
                    Rounding::HalfCeiling,
                    Rounding::HalfFloor,
                ] {
                    let cx = T::Context::new(2)?.with_rounding(mode);
                    let mut reference = cx;
                    let expected = reference.rational(&exact);
                    let proof = tie.round_with(&cx, 192)?;
                    assert_eq!(proof.value, expected);
                    assert!(proof.bounds.is_singleton());
                    assert_eq!(proof.bounds.try_round_in(&cx)?, Some(proof.value));
                    assert!(cx.status().is_empty());
                }
            }
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<numkit::binary::Float>()
}

#[test]
fn boundary_proof_preserves_flags_and_nearby_values() -> Test {
    let product = Real::from(2).sqrt() * Real::from(2).sqrt();
    let tie = product * Real::from(Rational::new(5, 8)?);
    let mut cx = Context::new(2)?.with_rounding(EVEN);
    cx.traps = Status::INEXACT;
    cx.raise(Status::CLAMPED);
    assert_eq!(tie.round_with(&cx, 128)?.value, Decimal::new(12, 1));
    for (offset, result) in [(-1, 12), (1, 13)] {
        let nearby = &tie + Real::from(Rational::new(offset, 10_u128.pow(30))?);
        assert_eq!(nearby.round_with(&cx, 16), Err(RealError::Unresolved));
        assert_eq!(nearby.round_with(&cx, 96)?.value, Decimal::new(result, 1));
    }
    assert_eq!(cx.status(), Status::CLAMPED);
    assert_eq!(cx.traps, Status::INEXACT);
    assert_eq!(cx.check(), Ok(()));
    Ok(())
}
