//! Differential tests and an opt-in comparison with the public accumulator.

use core::hint::black_box;
use std::time::Instant;

use super::{Context, ConversionError, Decimal, DecimalDot, Rounding, inline_dot};
use crate::{MAX_EXPONENT, Small, Status};

/// Fallible fixture construction.
type Test = Result<(), Box<dyn std::error::Error>>;

/// Signature of a dot product timed by the benchmark.
type DotKernel = fn(&[Decimal], &[Decimal], &mut Context) -> Result<Decimal, ConversionError>;

/// Every rounding mode supported by a context.
pub(super) const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Ceiling,
    Rounding::Floor,
    Rounding::ZeroFiveUp,
];

/// The public streaming sequence that this dispatch replaces.
pub(super) fn streaming(
    x: &[Decimal],
    y: &[Decimal],
    cx: &mut Context,
) -> Result<Decimal, ConversionError> {
    let mut dot = DecimalDot::new();
    for (a, b) in x.iter().zip(y) {
        dot.add_product(a, b)?;
    }
    Ok(dot.finish_round(cx))
}

/// Compare the complete representation, errors and accumulated flags.
pub(super) fn compare(x: &[Decimal], y: &[Decimal], mut cx: Context) {
    cx.raise(Status::DIVISION_BY_ZERO);
    let mut reference = cx;
    match (
        DecimalDot::round_slices(x, y, &mut cx),
        streaming(x, y, &mut reference),
    ) {
        (Ok(actual), Ok(expected)) => {
            assert!(
                actual.total_cmp(&expected).is_eq(),
                "{actual:?} vs {expected:?}"
            );
        }
        (actual, expected) => assert_eq!(actual, expected),
    }
    assert_eq!(cx.status(), reference.status());
}

/// Use exact, rounded and exponent-limited contexts on the same fixture.
fn compare_modes(x: &[Decimal], y: &[Decimal]) -> Test {
    for mode in MODES {
        for cx in [
            Context::UNLIMITED,
            Context::new(1)?,
            Context::new(3)?.with_exponents(-7, 7)?.with_clamp(true),
            Context::DECIMAL128,
        ] {
            compare(x, y, cx.with_rounding(mode));
        }
    }
    Ok(())
}

/// Deterministic digits and signs for tests and timings. Individual
/// exponents vary independently of the spread of the product exponents.
fn vectors(n: usize, digits: u32, spread: i64, mut state: u128) -> (Vec<Decimal>, Vec<Decimal>) {
    let mut next = || {
        state = state
            .wrapping_mul(0x2360_ed05_1fc6_5da4_4385_df64_9fcc_f645)
            .wrapping_add(1);
        state.rotate_left(29) ^ (state >> 61)
    };
    let base = 10u128.pow(digits - 1);
    let mut x = Vec::with_capacity(n);
    let mut y = Vec::with_capacity(n);
    for i in 0..n as i64 {
        let (a, b) = (next(), next());
        let e = 100 * i - digits as i64;
        let f = i * 17 % (spread + 1) - e - 2 * digits as i64;
        x.push(Decimal::raw(
            (a >> 127) != 0,
            Small(base + a % (9 * base)),
            e,
        ));
        y.push(Decimal::raw(
            (b >> 127) != 0,
            Small(base + b % (9 * base)),
            f,
        ));
    }
    (x, y)
}

#[test]
fn inline_products() -> Test {
    for (n, digits, spread, seed) in [
        (4, 16, 0, 1),
        (13, 16, 19, 2),
        (16, 34, 0, 3),
        (56, 34, 8, 4),
        (125, 34, 19, 5),
        (1024, 34, 19, 6),
    ] {
        let (x, y) = vectors(n, digits, spread, seed);
        assert!(inline_dot(&x, &y, Rounding::HalfEven).is_some());
        compare_modes(&x, &y)?;
    }
    Ok(())
}

#[test]
fn carry_into_sixth_word() -> Test {
    // Each aligned square almost fills five words. Two force a carry into
    // the sixth, and the following cancellation borrows it back.
    let x = [
        Decimal::raw(false, Small(u128::MAX), 19),
        Decimal::raw(false, Small(u128::MAX), 19),
        Decimal::raw(true, Small(u128::MAX), 19),
        Decimal::raw(true, Small(u128::MAX), 0),
    ];
    let y = [const { Decimal::raw(false, Small(u128::MAX), 0) }; 4];
    assert!(inline_dot(&x, &y, Rounding::HalfEven).is_some());
    compare_modes(&x, &y)?;
    let mut cx = Context::UNLIMITED;
    let square = num_bigint::BigUint::from(u128::MAX).pow(2);
    let expected = Decimal::from_parts(false, square * (10u64.pow(19) - 1), 0)?;
    assert!(
        DecimalDot::round_slices(&x, &y, &mut cx)?
            .total_cmp(&expected)
            .is_eq()
    );
    Ok(())
}

#[test]
fn signed_zeros_and_quantum() -> Test {
    let y = [const { Decimal::ONE }; 4];
    for x in [
        ["-0", "-0.0", "-0.00", "-0.000"],
        ["-0", "0.0", "-0.00", "-0.000"],
        ["12e4", "-120e3", "0.000", "0.00000"],
        ["1.230", "0.00", "0.0000", "0"],
        ["1.245", "0.00", "0.0000", "0"],
        ["-1.245", "0.00", "0.0000", "0"],
        ["1.0e-8", "-0e-10", "0e-12", "0e-9"],
        ["1.555e-8", "-0e-10", "0e-12", "0e-9"],
        ["123e4", "123e5", "-123e5", "0e4"],
        ["1e511", "-10e510", "0e512", "1e511"],
    ] {
        let x = x
            .into_iter()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?;
        assert!(inline_dot(&x, &y, Rounding::HalfEven).is_some());
        compare_modes(&x, &y)?;
    }
    // Both input exponents can be near the decimal exponent limit. The
    // exact product then lies beyond the context range in either direction.
    for e in [-MAX_EXPONENT, MAX_EXPONENT] {
        let x = [
            Decimal::raw(false, Small(1), e),
            Decimal::raw(true, Small(1), e - 1),
        ];
        assert!(inline_dot(&x, &x, Rounding::HalfEven).is_some());
        compare(&x, &x, Context::UNLIMITED);
        for mode in MODES {
            compare(&x, &x, Context::DECIMAL128.with_rounding(mode));
        }
    }
    Ok(())
}

#[test]
fn replay_and_zip() -> Test {
    let empty = [];
    let x = [Decimal::ONE, Decimal::ONE, Decimal::SNAN];
    let y = [Decimal::ONE, Decimal::ONE];
    let singleton = [Decimal::ONE];
    assert!(inline_dot(&x, &y, Rounding::HalfEven).is_some());
    for (a, b) in [
        (&x[..], &empty[..]),
        (&empty, &x),
        (&x, &singleton),
        (&x, &y),
        (&y, &x),
    ] {
        compare_modes(a, b)?;
    }

    let promoted = "12345678901234567890123456789012345678901".parse()?;
    let y = [const { Decimal::ONE }; 4];
    for x in [
        [Decimal::ONE, Decimal::ONE, Decimal::ONE, promoted],
        [Decimal::ONE, Decimal::ONE, Decimal::ONE, Decimal::INFINITY],
        [Decimal::ONE, Decimal::ONE, Decimal::ONE, Decimal::SNAN],
        [
            Decimal::ONE,
            Decimal::new(1, -10),
            Decimal::new(1, 10),
            Decimal::ONE,
        ],
        [
            Decimal::ONE,
            Decimal::ONE,
            Decimal::ONE,
            Decimal::raw(false, Small(0), -20),
        ],
        [
            Decimal::new(1, -90),
            Decimal::new(1245, 3),
            Decimal::new(-1, -90),
            Decimal::new(1, 5000),
        ],
    ] {
        assert!(inline_dot(&x, &y, Rounding::HalfEven).is_none());
        compare_modes(&x, &y)?;
        compare_modes(&y, &x)?;
    }
    // A gap that would truncate to zero in a 32-bit table index.
    let x = [
        Decimal::ONE,
        Decimal::raw(false, Small(1), i64::from(u32::MAX) + 1),
    ];
    assert!(inline_dot(&x, &y, Rounding::HalfEven).is_none());
    compare(&x, &y, Context::DECIMAL128);
    Ok(())
}

#[test]
#[ignore = "timing, run alone with --release --ignored --exact --nocapture"]
fn measure_inline_dot() -> Test {
    println!("pairs,digits,spread,late_outlier,stream_ns,slices_ns,speedup");
    for (n, digits, spread, late_outlier) in [
        (1, 34, 0, false),
        (4, 34, 0, false),
        (16, 34, 0, false),
        (256, 34, 8, false),
        (256, 34, 8, true),
        (1024, 16, 0, false),
        (1024, 34, 0, false),
    ] {
        let (mut x, y) = vectors(n, digits, spread, 1);
        if late_outlier && let Some(last) = x.last_mut() {
            last.exp += 5000;
        }
        let cx = Context::new(digits as usize)?;
        compare(&x, &y, cx);
        let repetitions = (131_072 / n).max(64);
        let time = |dot: DotKernel| {
            let start = Instant::now();
            for _ in 0..repetitions {
                let mut cx = cx;
                let _ = black_box(dot(black_box(&x), black_box(&y), &mut cx)?);
                black_box(cx.status());
            }
            Ok::<_, ConversionError>(start.elapsed().as_nanos() as f64 / repetitions as f64)
        };
        let (mut stream_times, mut slice_times) = ([0.0; 7], [0.0; 7]);
        for (i, (stream, slice)) in stream_times.iter_mut().zip(&mut slice_times).enumerate() {
            if i % 2 == 0 {
                *stream = time(streaming)?;
                *slice = time(DecimalDot::round_slices)?;
            } else {
                *slice = time(DecimalDot::round_slices)?;
                *stream = time(streaming)?;
            }
        }
        stream_times.sort_by(f64::total_cmp);
        slice_times.sort_by(f64::total_cmp);
        let [_, _, _, stream, ..] = stream_times;
        let [_, _, _, slices, ..] = slice_times;
        println!(
            "{n},{digits},{spread},{late_outlier},{stream:.1},{slices:.1},{:.2}",
            stream / slices
        );
    }
    Ok(())
}
