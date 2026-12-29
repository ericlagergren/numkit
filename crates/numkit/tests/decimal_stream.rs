//! Exact decimal streams, final context flags and resource limits.
#![cfg(feature = "alloc")]

use numkit::{
    Context,
    ConversionError::{NonFinite, Range},
    Decimal, DecimalDot, DecimalSum, MAX_EXPONENT, MAX_PRECISION, Rounding, Status,
};

type Result = core::result::Result<(), Box<dyn std::error::Error>>;

#[test]
fn zeros_and_cancellation() -> Result {
    let mut cx = Context::DEFAULT;
    let mut sum = DecimalSum::new();
    let mut dot = DecimalDot::default();
    assert!(sum.is_empty() && dot.is_empty());
    assert_eq!(sum.finish_round(&mut cx).to_string(), "0");
    assert_eq!(dot.finish_round(&mut cx).to_string(), "0");
    let z: Decimal = "-0.00".parse()?;
    sum.push(&z)?;
    dot.add_product(&z, &Decimal::new(1, 1))?;
    assert_eq!(sum.finish_round(&mut cx).to_string(), "-0.00");
    assert_eq!(dot.finish_round(&mut cx).to_string(), "-0.000");
    sum.push(&Decimal::ONE)?;
    let mut rhs = DecimalSum::new();
    rhs.push(&Decimal::from(-1))?;
    sum.merge(&rhs)?;
    assert_eq!(sum.finish_round(&mut cx).to_string(), "0.00");
    cx.rounding = Rounding::Floor;
    assert_eq!(sum.finish_round(&mut cx).to_string(), "-0.00");
    assert_eq!(sum.occupied_bins(), 0);
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn products_and_partitions() -> Result {
    let huge: Decimal = format!("{}e5000", "9".repeat(80)).parse()?;
    let terms = [huge.clone(), Decimal::from(19), -&huge, Decimal::from(-5)];
    let factors = [huge.clone(), Decimal::from(-13), huge, Decimal::from(4)];
    let expected: Decimal = terms.iter().sum();
    assert_eq!(expected, Decimal::from(14));
    for order in [[0usize, 1, 2, 3], [3, 1, 0, 2], [1, 2, 0, 3], [2, 0, 3, 1]] {
        for cut in 0..=order.len() {
            let (mut sum, mut dot) = (DecimalSum::new(), DecimalDot::new());
            for part in [&order[..cut], &order[cut..]] {
                let (mut s, mut d) = (DecimalSum::new(), DecimalDot::new());
                for &i in part {
                    s.push(&terms[i])?;
                    d.add_product(&terms[i], &factors[i])?;
                }
                sum.merge(&s)?;
                dot.merge(&d)?;
                assert_eq!(s.len(), part.len() as u64);
                assert_eq!(d.len(), part.len() as u64);
            }
            let mut cx = Context::UNLIMITED;
            assert_eq!(sum.len(), 4);
            assert_eq!(dot.len(), 4);
            assert_eq!(sum.finish_round(&mut cx), expected);
            assert_eq!(dot.finish_round(&mut cx), Decimal::from(19 * -13 - 5 * 4));
            assert_eq!(cx.status(), Status::EMPTY);
        }
    }
    Ok(())
}

#[test]
fn distant_tail_and_direct_scale() -> Result {
    for delta in [-1, 0, 1] {
        let terms = [Decimal::new(1245, 3), Decimal::new(delta, 5000)];
        let mut dot = DecimalDot::new();
        let mut sum = DecimalSum::new();
        for x in &terms {
            dot.add_product(x, &Decimal::ONE)?;
            sum.push(x)?;
        }
        let exact = &terms[0] + &terms[1];
        for mode in [
            Rounding::HalfEven,
            Rounding::HalfUp,
            Rounding::HalfDown,
            Rounding::HalfCeiling,
            Rounding::HalfFloor,
            Rounding::Up,
            Rounding::Down,
            Rounding::Ceiling,
            Rounding::Floor,
            Rounding::ZeroFiveUp,
        ] {
            let mut cx = Context::new(4)?.with_rounding(mode);
            let mut oracle = cx;
            assert_eq!(dot.finish_round(&mut cx), oracle.round(&exact));
            assert_eq!(cx.clear_status(), oracle.clear_status());
            assert_eq!(sum.finish_round(&mut cx), oracle.round(&exact));
            assert_eq!(cx.clear_status(), oracle.clear_status());
            for scale in [2, -1, 4, i64::MIN] {
                let expected = oracle.quantize(&exact, scale);
                let flags = oracle.clear_status();
                assert!(dot.finish_to(scale, &mut cx).total_cmp(&expected).is_eq());
                assert_eq!(cx.clear_status(), flags);
                assert!(sum.finish_to(scale, &mut cx).total_cmp(&expected).is_eq());
                assert_eq!(cx.clear_status(), flags);
            }
        }
    }
    Ok(())
}

#[test]
fn rejected_updates_preserve_state() -> Result {
    assert!(DecimalSum::with_limits(0, 1).is_err());
    assert!(DecimalDot::with_limits(MAX_PRECISION + 1, 1).is_ok());
    let mut wide = DecimalSum::with_limits(usize::MAX, 2)?;
    let high = "1e10000000".parse::<Decimal>()?;
    wide.push(&high)?;
    wide.push(&Decimal::ONE)?;
    let mut rounded = Context::DEFAULT.with_rounding(Rounding::Up);
    assert_eq!(
        wide.finish_round(&mut rounded),
        "1.000000000000001e10000000".parse()?
    );
    assert_eq!(rounded.status(), Status::ROUNDED | Status::INEXACT);
    let mut exact = Context::UNLIMITED;
    assert_eq!(
        wide.finish_round(&mut exact),
        exact.add(&high, &Decimal::ONE)
    );
    assert_eq!(exact.status(), Status::EMPTY);
    assert!(DecimalDot::with_limits(1, 0).is_err());
    let mut sum = DecimalSum::with_limits(4096, 1)?;
    sum.push(&Decimal::ONE)?;
    assert_eq!(sum.push(&Decimal::INFINITY), Err(NonFinite));
    assert_eq!(sum.push(&Decimal::new(0, 4096)), Err(Range));
    let mut far = DecimalSum::new();
    far.push(&Decimal::new(-1, 2000))?;
    assert_eq!(sum.push(&Decimal::new(-1, 2000)), Err(Range));
    assert_eq!(sum.merge(&far), Err(Range));
    assert_eq!((sum.len(), sum.occupied_bins()), (1, 1));
    let mut cx = Context::DEFAULT;
    assert_eq!(sum.finish_round(&mut cx).to_string(), "1");
    sum.push(&Decimal::from(-1))?;
    sum.merge(&far)?;
    assert_eq!(sum.finish_round(&mut cx), Decimal::new(-1, 2000));

    let mut dot = DecimalDot::with_limits(3, 1)?;
    dot.add_product(&Decimal::from(10), &Decimal::from(10))?;
    assert_eq!(
        dot.add_product(&Decimal::NAN, &Decimal::ZERO),
        Err(NonFinite)
    );
    assert_eq!(
        dot.add_product(&Decimal::from(99), &Decimal::from(99)),
        Err(Range)
    );
    assert_eq!(
        dot.add_product(&Decimal::from(100), &Decimal::from(10)),
        Err(Range)
    );
    let mut other = DecimalDot::new();
    other.add_product(&Decimal::new(1, 2), &Decimal::ONE)?;
    assert_eq!(dot.merge(&other), Err(Range));
    assert_eq!(dot.len(), 1);
    assert_eq!(dot.finish_round(&mut cx).to_string(), "100");
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn count_overflow() -> Result {
    let mut sum = DecimalSum::new();
    let mut block = DecimalSum::new();
    block.push(&Decimal::ONE)?;
    for i in 0..64 {
        sum.merge(&block)?;
        if i != 63 {
            block.merge(&block.clone())?;
        }
    }
    assert_eq!(sum.len(), u64::MAX);
    assert_eq!(sum.push(&Decimal::new(-1, 2)), Err(Range));
    assert_eq!(sum.merge(&block), Err(Range));
    assert_eq!(sum.len(), u64::MAX);
    let mut cx = Context::UNLIMITED;
    assert_eq!(sum.finish_round(&mut cx).to_string(), u64::MAX.to_string());
    Ok(())
}

#[test]
fn deferred_exponent_limits_and_sparse_merge() -> Result {
    let mut left = DecimalDot::new();
    let mut right = DecimalDot::new();
    // The product would overflow decimal32, but the aligned bins cancel.
    left.add_product(&Decimal::new(1, -5001), &Decimal::ONE)?;
    left.add_product(&Decimal::new(1, 50), &Decimal::new(5, 52))?;
    right.add_product(&Decimal::new(-10, -5000), &Decimal::ONE)?;
    left.merge(&right)?;
    assert_eq!(left.occupied_bins(), 1);
    let mut cx = Context::DECIMAL32.with_traps(Status::UNDERFLOW);
    let mut oracle = cx;
    let x = left.finish_round(&mut cx);
    let y = oracle.round(&Decimal::new(5, 102));
    assert!(x.total_cmp(&y).is_eq());
    assert_eq!(cx.status(), oracle.status());
    assert_eq!(cx.check(), Err(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn products_outside_decimal_exponent_limits() -> Result {
    let huge = Decimal::from_parts(false, 1u8.into(), MAX_EXPONENT)?;
    let tiny = Decimal::from_parts(false, 1u8.into(), -MAX_EXPONENT)?;
    let mut dot = DecimalDot::new();
    dot.add_product(&huge, &huge)?;
    let mut cx = Context::DEFAULT;
    assert_eq!(dot.finish_round(&mut cx), Decimal::INFINITY);
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    dot.add_product(&huge, &(-&huge))?;
    assert!(dot.finish_round(&mut cx).is_zero());
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    let mut dot = DecimalDot::new();
    dot.add_product(&tiny, &(-&tiny))?;
    let y = dot.finish_round(&mut cx);
    assert!(y.is_zero() && y.is_sign_negative());
    assert_eq!(
        cx.status(),
        Status::UNDERFLOW | Status::SUBNORMAL | Status::CLAMPED | Status::INEXACT | Status::ROUNDED
    );
    Ok(())
}

#[test]
fn promote_cancel_and_reuse_bins() -> Result {
    let mut xs = Vec::new();
    for exp in [0, 510, -511, 8000, -8000] {
        let a = Decimal::from_parts(false, u128::MAX.into(), exp)?;
        let b = Decimal::from_parts(true, (numkit::BigUint::from(u128::MAX) * 3u8) + 1u8, exp)?;
        xs.extend([a.clone(), a.clone(), a, b]);
    }
    let mut sum = DecimalSum::new();
    let mut dot = DecimalDot::new();
    for x in &xs {
        sum.push(x)?;
        dot.add_product(x, &Decimal::ONE)?;
    }
    let expected = xs.iter().fold(Decimal::ZERO, |a, b| a + b);
    for mode in [Rounding::Floor, Rounding::Ceiling, Rounding::HalfEven] {
        let mut cx = Context::new(21)?.with_rounding(mode);
        let want = cx.round(&expected);
        assert!(sum.finish_round(&mut cx).total_cmp(&want).is_eq());
        assert!(dot.finish_round(&mut cx).total_cmp(&want).is_eq());
    }
    Ok(())
}

#[test]
fn unbounded_span_is_independent_of_pointer_width() -> Result {
    let tiny = Decimal::from_parts(false, 1u8.into(), -MAX_EXPONENT)?;
    let one = Decimal::ONE;
    let mut sum = DecimalSum::new();
    let mut far = DecimalSum::new();
    sum.push(&one)?;
    far.push(&tiny)?;
    sum.merge(&far)?;

    let mut dot = DecimalDot::new();
    dot.add_product(&tiny, &one)?;
    dot.add_product(&one, &one)?;
    assert_eq!((sum.len(), dot.len()), (2, 2));

    let mut rounded = Context::new(3)?.with_rounding(Rounding::Ceiling);
    for value in [
        sum.finish_round(&mut rounded),
        dot.finish_round(&mut rounded),
    ] {
        assert_eq!(value, Decimal::new(101, 2));
    }
    assert_eq!(rounded.status(), Status::INEXACT | Status::ROUNDED);

    let mut exact = Context::UNLIMITED;
    assert!(sum.finish_round(&mut exact).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(dot.finish_round(&mut exact).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    sum.push(&-Decimal::ONE)?;
    dot.add_product(&-Decimal::ONE, &one)?;
    assert!(sum.finish_round(&mut exact).total_cmp(&tiny).is_eq());
    assert!(dot.finish_round(&mut exact).total_cmp(&tiny).is_eq());
    assert_eq!(exact.status(), Status::EMPTY);
    Ok(())
}

#[cfg(target_pointer_width = "32")]
#[test]
fn explicit_maximum_span_is_still_bounded() -> Result {
    // The inclusive width of [1, edge] is usize::MAX on this target.
    let edge = Decimal::from_parts(false, 1u8.into(), 1 - i64::from(u32::MAX))?;
    let outside = Decimal::from_parts(false, 1u8.into(), -i64::from(u32::MAX))?;
    let one = Decimal::ONE;
    let mut sum = DecimalSum::with_limits(usize::MAX, 2)?;
    let mut far = DecimalSum::new();
    sum.push(&one)?;
    sum.push(&edge)?;
    far.push(&outside)?;
    assert_eq!(sum.push(&outside), Err(Range));
    assert_eq!(sum.merge(&far), Err(Range));

    let mut dot = DecimalDot::with_limits(usize::MAX, 2)?;
    let mut far_dot = DecimalDot::new();
    dot.add_product(&one, &one)?;
    far_dot.add_product(&edge, &one)?;
    dot.merge(&far_dot)?;
    assert_eq!(dot.add_product(&outside, &one), Err(Range));
    let mut outside_dot = DecimalDot::new();
    outside_dot.add_product(&outside, &one)?;
    assert_eq!(dot.merge(&outside_dot), Err(Range));

    assert_eq!((sum.len(), sum.occupied_bins()), (2, 2));
    assert_eq!((dot.len(), dot.occupied_bins()), (2, 2));
    let mut cx = Context::new(3)?.with_rounding(Rounding::Ceiling);
    assert_eq!(sum.finish_round(&mut cx), Decimal::new(101, 2));
    assert_eq!(dot.finish_round(&mut cx), Decimal::new(101, 2));
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}
