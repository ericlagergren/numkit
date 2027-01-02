//! Exact decimal streams, final context flags and resource limits.
#![cfg(feature = "apd")]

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

fn assert_same_dot(dot: &DecimalDot, sparse: &DecimalDot) -> Result {
    assert_eq!(dot.len(), sparse.len());
    assert_eq!(dot.occupied_bins(), sparse.occupied_bins());
    for mode in [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
        Rounding::Down,
        Rounding::Up,
        Rounding::Floor,
        Rounding::Ceiling,
        Rounding::ZeroFiveUp,
    ] {
        for cx in [Context::UNLIMITED, Context::DECIMAL32, Context::new(34)?] {
            let mut cx = cx.with_rounding(mode);
            let mut oracle = cx;
            let actual = dot.finish_round(&mut cx);
            let expected = sparse.finish_round(&mut oracle);
            assert!(
                actual.total_cmp(&expected).is_eq(),
                "{mode:?}: {actual} vs {expected}"
            );
            assert_eq!(cx.clear_status(), oracle.clear_status());
            for scale in [i64::MIN, -3, 0, 5, 39] {
                let actual = dot.finish_to(scale, &mut cx);
                let expected = sparse.finish_to(scale, &mut oracle);
                assert!(
                    actual.total_cmp(&expected).is_eq(),
                    "{mode:?} at scale {scale}: {actual} vs {expected}"
                );
                assert_eq!(cx.clear_status(), oracle.clear_status());
            }
        }
    }
    Ok(())
}

#[test]
fn inline_dot_matches_sparse_at_each_prefix() -> Result {
    const EMPTY: DecimalDot = DecimalDot::new();
    const SPARSE: core::result::Result<DecimalDot, numkit::ConversionError> =
        DecimalDot::with_limits(usize::MAX, usize::MAX);
    let mut dot = EMPTY;
    let mut sparse = SPARSE?;
    let max = Decimal::from_parts(false, u128::MAX.into(), -11)?;
    let one = Decimal::ONE;
    let coarse = Decimal::new(27, -6);
    let positive = Decimal::from_parts(false, u128::MAX.into(), 8)?;
    let finer = Decimal::new(1, 3);
    let fine = Decimal::new(1, 13);
    let negative_zero = Decimal::new(0, 40).with_sign(true);
    let positive_zero = Decimal::new(0, -44);
    let large = Decimal::from_parts(false, numkit::BigUint::from(u128::MAX) + 1u8, 2)?;

    assert_same_dot(&dot, &sparse)?;
    for (x, y) in [
        (&negative_zero, &large),
        (&max, &positive),
        (&max, &coarse),
        (&max, &max),
        (&positive_zero, &one),
        (&max, &-&max),
        (&max, &-&coarse),
        (&max, &-&positive),
        (&fine, &one),
        (&finer, &one),
        (&finer, &-Decimal::ONE),
    ] {
        dot.add_product(x, y)?;
        sparse.add_product(x, y)?;
        assert_same_dot(&dot, &sparse)?;
    }
    Ok(())
}

#[test]
fn inline_dot_migration_matches_sparse() -> Result {
    let one = Decimal::ONE;
    let promoted = Decimal::from_parts(true, numkit::BigUint::from(u128::MAX) + 1u8, 0)?;
    for (before, outlier) in [
        (Decimal::new(11, 1), Decimal::new(-11, 21)),
        (Decimal::new(11, -511), Decimal::new(-11, -512)),
        (Decimal::new(11, 512), Decimal::new(-11, 513)),
        (Decimal::new(11, 1), promoted),
    ] {
        let mut dot = DecimalDot::new();
        let mut sparse = DecimalDot::with_limits(usize::MAX, usize::MAX)?;
        for x in [&before, &outlier, &-&before, &-&outlier, &one] {
            dot.add_product(x, &one)?;
            sparse.add_product(x, &one)?;
            assert_same_dot(&dot, &sparse)?;
        }
    }
    Ok(())
}

#[test]
fn inline_merge_preserves_limits_and_source() -> Result {
    let one = Decimal::ONE;
    let max = Decimal::from_parts(false, u128::MAX.into(), 0)?;
    let mut source = DecimalDot::new();
    let mut sparse_source = DecimalDot::with_limits(100, 1)?;
    for dot in [&mut source, &mut sparse_source] {
        dot.add_product(&max, &max)?;
        dot.add_product(&-&max, &max)?;
    }
    assert_eq!((source.len(), source.occupied_bins()), (2, 0));

    // The occupied bin disappeared, but its 78 input digits still count.
    let mut receiver = DecimalDot::with_limits(77, 1)?;
    receiver.add_product(&one, &one)?;
    let before = receiver.clone();
    for source in [&source, &sparse_source] {
        assert_eq!(receiver.merge(source), Err(Range));
        assert_same_dot(&receiver, &before)?;
    }

    let negative_zero = Decimal::new(0, 25).with_sign(true);
    let mut zero = DecimalDot::new();
    zero.add_product(&negative_zero, &one)?;
    let mut only_zero = DecimalDot::with_limits(1, 1)?;
    only_zero.merge(&zero)?;
    assert_same_dot(&zero, &only_zero)?;
    let mut too_narrow = DecimalDot::with_limits(25, 1)?;
    too_narrow.add_product(&one, &one)?;
    assert_eq!(too_narrow.merge(&zero), Err(Range));
    assert_eq!(too_narrow.len(), 1);

    let mut far = DecimalDot::new();
    far.add_product(&Decimal::new(-11, -512), &one)?;
    let mut receiver = DecimalDot::with_limits(600, 1)?;
    receiver.add_product(&one, &one)?;
    let before = receiver.clone();
    assert_eq!(receiver.merge(&far), Err(Range));
    // The merge must fit before cancellation. This would end with one bin.
    let mut both_bins = far.clone();
    both_bins.add_product(&-Decimal::ONE, &one)?;
    assert_eq!(receiver.merge(&both_bins), Err(Range));
    assert_same_dot(&receiver, &before)?;
    let mut opposite = DecimalDot::new();
    opposite.add_product(&-Decimal::ONE, &one)?;
    receiver.merge(&opposite)?;
    receiver.merge(&far)?;
    receiver.merge(&source)?;
    receiver.merge(&zero)?;
    assert_eq!((receiver.len(), receiver.occupied_bins()), (6, 1));

    let mut inline_receiver = DecimalDot::new();
    let mut oracle = DecimalDot::with_limits(usize::MAX, usize::MAX)?;
    for dot in [&mut inline_receiver, &mut oracle] {
        dot.add_product(&one, &one)?;
        dot.merge(&zero)?;
        dot.merge(&source)?;
        dot.merge(&receiver)?;
        dot.add_product(&one, &one)?;
    }
    assert_same_dot(&inline_receiver, &oracle)?;
    assert_same_dot(&source, &sparse_source)?;
    assert_eq!(
        (
            far.len(),
            far.occupied_bins(),
            zero.len(),
            zero.occupied_bins()
        ),
        (1, 1, 1, 0)
    );
    Ok(())
}

#[test]
#[ignore = "streaming dot benchmark, run with --release"]
fn bench_streaming_dot() -> Result {
    use std::{hint::black_box, time::Instant};

    const PAIRS: usize = 1024;
    const REPEATS: usize = 1000;
    let coefficient = 10i128.pow(33);
    let pairs: Vec<_> = (0..PAIRS)
        .map(|i| {
            let i = i as i128;
            let a = if i % 3 == 0 {
                -coefficient - i
            } else {
                coefficient + i
            };
            (Decimal::new(a, 9), Decimal::new(coefficient + i * 11, 9))
        })
        .collect();
    let mut cx = Context::new(34)?;
    let mut elapsed = [0.0; 2];
    for (path, time) in elapsed.iter_mut().enumerate() {
        let start = Instant::now();
        for _ in 0..REPEATS {
            let mut dot = if path == 0 {
                DecimalDot::new()
            } else {
                DecimalDot::with_limits(usize::MAX, usize::MAX)?
            };
            for (a, b) in black_box(&pairs) {
                dot.add_product(a, b)?;
            }
            let _ = black_box(dot.finish_round(&mut cx));
        }
        *time = start.elapsed().as_secs_f64();
    }
    let ns_per_pair = |time| time * 1e9 / (PAIRS * REPEATS) as f64;
    eprintln!(
        "{} pairs per dot, {} repeats, {} bytes per DecimalDot: inline {:.2} ns/pair, sparse {:.2} ns/pair",
        PAIRS,
        REPEATS,
        size_of::<DecimalDot>(),
        ns_per_pair(elapsed[0]),
        ns_per_pair(elapsed[1]),
    );
    Ok(())
}
