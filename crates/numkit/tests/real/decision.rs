//! Round only once and keep independent evidence of each decision.
use core::cmp::Ordering;

use numkit::{
    Bid32, Bid128, Context, ConversionError, Decimal, Dpd32, Dpd128, Fixed64, Numeric, Rational,
    Rounding, Status,
    real::{DecimalReal as Real, RealError},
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
    let mut eval = balance.evaluator();
    eval.refine_with(&Context::new(3)?)?;
    assert_eq!(eval.try_round_to::<Cents>(EVEN)?, None);
    let coarse = eval.bounds().ok_or("no coarse bounds")?.clone();
    eval.refine_with(&Context::new(16)?)?;
    assert_eq!(eval.progress().passes, 2);
    let value = balance.round_to::<Cents>(EVEN)?;
    assert_eq!(value.raw(), 10513);
    assert_eq!(eval.try_round_to::<Cents>(EVEN)?, Some(value));
    let bounds = eval.bounds().ok_or("no bounds")?;
    assert!(coarse.encloses(bounds.clone()));
    assert!(bounds.contains("105.127109637602403969751763633564522".parse()?));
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
            let proof = expr.round_to::<Cents>(mode)?;
            assert_eq!(proof, Cents::from_big_rational_round(&ratio, mode)?.0);
            assert_eq!(
                expr.bounds_with(&Context::new(64)?)?
                    .try_round_to::<Cents>(mode)?,
                Some(proof)
            );
            let numeric = expr.round_to::<Numeric<5, 2>>(mode)?;
            assert_eq!(
                numeric,
                Numeric::<5, 2>::from_big_rational_round(&ratio, mode)?.0
            );
        }
    }
    for (offset, cents) in [(-1, 124), (0, 124), (1, 125)] {
        let n = 124_500_000_000_000_000_000_i128 + offset;
        let expr = Real::from(Rational::new(n, 100_000_000_000_000_000_000)?);
        let proof = expr.round_to::<Cents>(EVEN)?;
        assert_eq!(proof.raw(), cents);
        if offset == 1 {
            let intermediate = expr.round_with(&Context::new(4)?)?;
            assert_eq!(intermediate, Decimal::new(1245, 3));
            assert_eq!(
                Real::try_from(intermediate)?.round_to::<Cents>(EVEN)?.raw(),
                124
            );
            let mut e = expr.evaluator();
            e.step()?;
            assert_eq!(e.try_round_to::<Cents>(EVEN)?, None);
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
        let negative = !x.is_zero() && x.is_sign_negative();
        let expr = Real::try_from(x)?;
        let z = expr.round_to::<Dpd32>(EVEN)?;
        assert!(z.is_zero());
        assert_eq!(z.is_sign_negative(), negative);
    }
    let tiny = Real::try_from(Decimal::new(1, 101))?;
    assert_eq!(tiny.round_to::<Bid32>(EVEN)?, Bid32::MIN_POSITIVE_SUBNORMAL);
    let carry = Real::try_from(Decimal::new(99_999_995, 7))?;
    assert_eq!(carry.round_to::<Dpd32>(EVEN)?, Dpd32::parse_exact("10")?);
    let big = Real::try_from(Decimal::new(1, -100))?;
    assert_eq!(
        big.round_to::<Bid32>(Rounding::Down),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    // A low-precision upper endpoint of 1000 is out of range. The
    // original value is just below the overflow midpoint.
    let near = Real::try_from(Decimal::new(99949, 2))?;
    type Three = Numeric<3, 0>;
    let mut e = near.evaluator();
    e.refine_with(&Context::new(2)?)?;
    assert_eq!(e.try_round_to::<Three>(EVEN)?, None);
    e.step()?;
    e.step()?;
    assert_eq!(
        e.try_round_to::<Three>(EVEN)?,
        Some(Three::parse_exact("999")?)
    );
    Ok(())
}

#[test]
fn binary_tails_project_to_decimal_targets_in_one_pass() -> Test {
    use numkit::{Bid256, BigUint, MAX_EXPONENT, binary::Float, real::BinaryReal};

    let x = Float::from(-20_000_000_000_000_000_000i128);
    let tail = BinaryReal::try_from(x)?.exp();
    let exact = BinaryReal::try_from(Float::from_parts(false, BigUint::ONE, -MAX_EXPONENT)?)?;
    for tail in [tail, exact] {
        for negative in [false, true] {
            let expr = if negative { -&tail } else { tail.clone() };
            let sign = if negative { -1 } else { 1 };
            let mut eval = expr.evaluator();
            eval.step()?;
            let bounds = eval.bounds().ok_or("no enclosure")?.clone();
            for mode in MODES {
                let away = matches!(mode, Rounding::Up | Rounding::ZeroFiveUp)
                    || (mode == Rounding::Ceiling && !negative)
                    || (mode == Rounding::Floor && negative);
                let raw = if away { sign } else { 0 };
                assert_eq!(
                    eval.try_round_to::<Cents>(mode)?,
                    Some(Cents::from_raw(raw))
                );
                assert_eq!(
                    eval.try_round_to::<Fixed64<{ i16::MAX }>>(mode)?,
                    Some(Fixed64::from_raw(raw))
                );
                let expected = if away {
                    Bid256::MIN_POSITIVE_SUBNORMAL
                } else {
                    Bid256::ZERO
                };
                let rounded = eval.try_round_to::<Bid256>(mode)?.ok_or("undecided")?;
                assert_eq!(rounded, expected.with_sign(negative));
                assert_eq!(rounded.is_sign_negative(), negative);
            }
            assert_eq!(eval.bounds(), Some(&bounds));
            assert_eq!(
                expr.round_to::<Cents>(Rounding::Ceiling)?.raw(),
                i64::from(!negative)
            );
        }
    }
    Ok(())
}

#[test]
fn tiny_projection_preserves_endpoint_order() -> Test {
    use numkit::{
        BigUint,
        binary::Float,
        real::{BinaryReal, RealEndpoint},
    };

    fn check<T: RealEndpoint>(point: numkit::real::Real<T>) -> Test {
        for (point, mode, cents) in [
            (point.clone(), Rounding::Ceiling, 1),
            (-&point, Rounding::Floor, -1),
        ] {
            let mut eval = point.evaluator();
            eval.step()?;
            assert!(!eval.bounds().ok_or("no enclosure")?.is_singleton());
            assert_eq!(
                eval.try_round_to::<Cents>(mode)?,
                Some(Cents::from_raw(cents))
            );
            assert_eq!(point.round_to::<Cents>(mode)?, Cents::from_raw(cents));
        }
        Ok(())
    }

    // The first pass straddles the cutoff for cents with both endpoint radices.
    check(Real::try_from(Decimal::new(10_000_000_000_000_001, 28))?)?;
    let x = Float::from_parts(false, (BigUint::ONE << 17usize) + 1u8, -12 - 17)?;
    check(BinaryReal::try_from(x)?)?;
    check(Real::try_from(Decimal::new(
        10_000_000_000_000_001,
        6_291_748,
    ))?)
}

#[test]
fn context_flags_stay_local() -> Test {
    let mut cx = Context::new(3)?
        .with_exponents(-2, 3)?
        .with_rounding(Rounding::Down);
    cx.traps = Status::INEXACT;
    cx.raise(Status::CLAMPED);
    let third = Real::from(Rational::new(1, 3)?);
    assert_eq!(third.round_with(&cx)?, Decimal::new(333, 3));
    assert_eq!(
        Real::from(10_000).round_with(&cx),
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
    let mut e = gap.evaluator();
    e.step()?;
    assert_eq!(e.try_sign()?, Some(Ordering::Greater));
    assert!(e.try_round_to::<Bid128>(EVEN)?.is_none());
    assert_eq!(left.compare(&right)?, Ordering::Greater);
    assert_eq!(right.compare(&left)?, Ordering::Less);
    e.refine_with(&Context::new(128)?)?;
    let reference = "0.6815349144182235323019341634048124";
    assert_eq!(
        e.try_round_to::<Bid128>(EVEN)?.ok_or("undecided")?,
        Bid128::parse_exact(reference)?
    );
    assert_eq!(
        gap.round_to::<Dpd128>(EVEN)?,
        Dpd128::parse_exact(reference)?
    );
    Ok(())
}

#[test]
fn identity_requires_a_defined_value() -> Test {
    let root = Real::from(2).sqrt();
    let same = root.compare(&root.clone())?;
    assert_eq!(same, Ordering::Equal);

    assert_eq!(root.compare(&Real::from(2).sqrt())?, Ordering::Equal);
    let invalid = Real::from(-1).sqrt();
    assert_eq!(invalid.compare(&invalid), Err(RealError::Domain));
    assert_eq!(Real::from(0).sign()?, Ordering::Equal);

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
        assert_eq!(expr.round_with(&cx)?, two);
    }
    let gap = &root - &root;
    assert_eq!(gap.sign()?, Ordering::Equal);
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
        assert_eq!(expr.sign(), Err(RealError::Domain));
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
    assert_eq!(x.ln().exp().sign()?, Ordering::Greater);
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(
        third.bounds_with(&Context::UNLIMITED),
        Err(RealError::Arithmetic(ConversionError::Invalid))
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
    assert_eq!(left.compare(&right)?, Ordering::Equal);
    assert_eq!((Real::from(1) / gap).sign(), Err(RealError::Domain));

    // The perturbation disappears from both rounded operands at 64 digits.
    let tiny = Real::try_from(Decimal::new(1, 90))?;
    let near = (&left + tiny) - &right;
    assert!(!near.bounds_with(&Context::new(64)?)?.is_singleton());
    assert_eq!(near.sign()?, Ordering::Greater);

    let nested = Real::from(2).sqrt().sqrt();
    let identity = (&nested * &nested) / Real::from(2).sqrt() - Real::from(1);
    assert_eq!(identity.sign()?, Ordering::Equal);
    Ok(())
}

#[test]
fn radical_products_on_rounding_boundaries() -> Test {
    let four = Real::from(2).sqrt() * Real::from(8).sqrt();
    let tie = &four / Real::from(32);
    for mode in MODES {
        let mut cx = Context::new(2)?.with_rounding(mode);
        assert_eq!(four.round_with(&cx)?, Decimal::from(4));
        assert_eq!(tie.round_with(&cx)?, cx.round(&Decimal::new(125, 3)));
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
        assert_eq!(x.sign()?, Ordering::Equal);
    }
    let near = Real::try_from("6.000000000000000000000000001".parse::<Decimal>()?)?;
    let diff = ln(2) + ln(3) - near.ln();
    assert!(!diff.bounds_with(&cx)?.is_singleton());
    assert_eq!(diff.sign()?, Ordering::Less);
    assert_eq!(
        (ln(-2) + ln(-3) - ln(6)).bounds_with(&cx),
        Err(RealError::Domain)
    );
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
            let proof = product.compare(&two)?;
            assert_eq!(proof, Ordering::Equal);
            for mode in MODES {
                let cx = T::Context::new(3)?.with_rounding(mode);
                let rounded = product.round_with(&cx)?;
                assert_eq!(rounded, T::from(2));
                assert_eq!(product.bounds_with(&cx)?, Bounds::singleton(T::from(2))?);
                assert!(cx.status().is_empty());
            }
        }
        // 5/4 is exactly representable in both radices and ties at one decimal place.
        let r = Real::<T>::from(Rational::new(5, 4)?).sqrt();
        let tie = &r * &r;
        for (mode, expected) in [(EVEN, 12), (Rounding::HalfUp, 13)] {
            assert_eq!(tie.round_to::<Fixed64<1>>(mode)?.raw(), expected);
        }
        let mut product = (&root * &root).evaluator();
        assert!(!product.step_with_budget(1)?);
        product.step()?;
        assert_eq!(product.try_sign()?, Some(Ordering::Greater));

        // Equal leaves denote the same radicand. Equal-looking
        // enclosures of distinct rationals do not.
        let separate = &root * Real::<T>::from(2).sqrt();
        assert!(separate.enclose(8)?.is_singleton());
        let nearby = Real::<T>::from(Rational::new(2_000_001, 1_000_000)?).sqrt();
        assert_eq!((&root * nearby).compare(&two)?, Ordering::Greater);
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
        assert_eq!((&negative * &negative).sign(), Err(RealError::Domain));
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let gap = third * Real::from(3) - Real::from(1);
        let uncertain = gap.clone().sqrt();
        assert_eq!((&uncertain * &uncertain).sign()?, Ordering::Equal);
        let cx = T::Context::new(8)?;
        assert_eq!((&uncertain * &uncertain).round_with(&cx)?, T::ZERO);
        let epsilon = Real::from(Rational::new(1, 10_u128.pow(25))?);
        let positive = (gap + &epsilon).sqrt();
        assert!((&positive * &positive).bounds_with(&cx)?.as_bounds().0 > &T::ZERO);
        let root = Real::<T>::from(2).sqrt();
        let near = (&root - (&root - epsilon)).sqrt();
        assert_eq!((&near * &near).bounds_with(&cx), Err(RealError::Unresolved));
        let one = Real::<T>::from(1);
        for zero in [Real::from_exact(-T::ZERO)?, Real::from(0), &one - &one] {
            let root = zero.sqrt();
            let cx = T::Context::new(8)?;
            let z = (&root * &root).round_with(&cx)?;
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
        real::{Real, RealEndpoint},
    };

    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let two = Real::<T>::from(2);
        let identity = two.clone().ln().exp();
        let mut e = identity.evaluator();
        assert!(!e.step_with_budget(1)?);
        e.step()?;
        assert_eq!(e.progress().reductions, 0);
        assert_eq!(e.progress().series_terms, 0);
        assert_eq!(e.try_sign()?, Some(Ordering::Greater));
        assert_eq!(identity.compare(&two)?, Ordering::Equal);
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let same = third.clone().ln().exp();
        for mode in MODES {
            let cx = T::Context::new(8)?.with_rounding(mode);
            assert_eq!(same.round_with(&cx)?, third.round_with(&cx)?);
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
            assert_eq!(x.ln().exp().sign(), Err(RealError::Domain));
        }
        let big = Real::<T>::from(100_000);
        let one = (&big + Real::from(1)) - big;
        let identity = one.ln().exp();
        assert_eq!(identity.sign()?, Ordering::Greater);

        let mut pi = Real::<T>::pi().ln().exp().evaluator();
        assert!(!pi.step_with_budget(2)?);

        let log = Real::<T>::from(2).ln();
        let exp = log.clone().exp();
        for (gap, sign) in [
            (&exp - &log, Ordering::Greater),
            (&log - &exp, Ordering::Less),
        ] {
            let mut e = gap.evaluator();
            assert!(!e.step_with_budget(2)?);
            e.step()?;
            assert_eq!(e.try_sign()?, Some(sign));
            assert!(e.progress().series_terms > 0);
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<numkit::binary::Float>()
}

#[test]
fn asymmetric_operations_keep_operand_order_and_domain_checks() -> Test {
    use numkit::{
        FloatContext,
        real::{Real, RealEndpoint},
    };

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
        assert_eq!((&one / &zero).sign(), Err(RealError::Domain));
        assert_eq!((&zero / &one).sign()?, Ordering::Equal);
        assert_eq!(zero.clone().atan2(zero).sign(), Err(RealError::Domain));
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let product = third * Real::from(3);
        let gap = &product - &one;
        assert_eq!((&one / &gap).sign(), Err(RealError::Domain));
        assert_eq!(gap.clone().atan2(-&one).sign()?, Ordering::Greater);
        let epsilon = Real::from(Rational::new(1, 10_u128.pow(25))?);
        let cx = T::Context::new(16)?;
        assert!((&one / (gap + &epsilon)).bounds_with(&cx)?.as_bounds().0 > &T::ZERO);
        let nearby = product - (&one - epsilon);
        assert_eq!(
            (&one / &nearby).bounds_with(&cx),
            Err(RealError::Unresolved)
        );
        assert_eq!(
            nearby.atan2(-one).bounds_with(&cx),
            Err(RealError::Unresolved)
        );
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
        let two = Real::<T>::from(2).sqrt() * (Real::from(8) / Real::from(4)).sqrt();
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
                assert_eq!(product.round_with(&cx)?, T::from(sign * 2));
            }
            // At a radix transition ZeroFiveUp can skip the exact grid
            // point in both directions and the step sizes are unequal.
            let unit = &product / Real::from(2);
            for precision in [2, 4, 7] {
                let cx = T::Context::new(precision)?.with_rounding(Rounding::ZeroFiveUp);
                assert_eq!(unit.round_with(&cx)?, T::from(sign));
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
                    assert_eq!(tie.round_with(&cx)?, expected);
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
    let product = Real::from(2).sqrt() * (Real::from(8) / Real::from(4)).sqrt();
    let tie = product * Real::from(Rational::new(5, 8)?);
    let mut cx = Context::new(2)?.with_rounding(EVEN);
    cx.traps = Status::INEXACT;
    cx.raise(Status::CLAMPED);
    assert_eq!(tie.round_with(&cx)?, Decimal::new(12, 1));
    for (offset, result) in [(-1, 12), (1, 13)] {
        let nearby = &tie + Real::from(Rational::new(offset, 10_u128.pow(30))?);
        let mut evaluator = nearby.evaluator();
        evaluator.step()?;
        assert_eq!(evaluator.try_round_with(&cx)?, None);
        assert_eq!(nearby.round_with(&cx)?, Decimal::new(result, 1));
    }
    assert_eq!(cx.status(), Status::CLAMPED);
    assert_eq!(cx.traps, Status::INEXACT);
    assert_eq!(cx.check(), Ok(()));
    Ok(())
}
