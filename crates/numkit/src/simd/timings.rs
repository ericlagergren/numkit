//! Reproducible comparison through the same public batch call. Run alone
//! in a generic release test binary so the detected backend can vary.

use std::{hint::black_box, time::Instant};

use super::{AVX2, COMPILED, Relaxed, SCALAR, SSE42, SSSE3, STATE, VBMI2, detected, has_sse42};
use crate::{Bid64, Bid128, ConversionError, Rounding, Status, batch::BatchError};

/// Time a batch, including rounding and stores. Keep the verification
/// against constant evaluation out of the timed region.
fn sample(fields: &[&str]) -> f64 {
    let mut out = vec![(Bid128::ZERO, Status::EMPTY); fields.len()];
    let round = Rounding::HalfEven;
    let mut run = || {
        let result = Bid128::batch_parse_round(black_box(fields), &mut out, round);
        let _ = black_box(result);
        black_box(&out);
    };
    run();
    let start = Instant::now();
    let mut rows = 0;
    loop {
        for _ in 0..64 {
            run();
            rows += fields.len();
        }
        let elapsed = start.elapsed();
        if elapsed.as_millis() >= 10 {
            return elapsed.as_secs_f64() * 1e9 / rows as f64;
        }
    }
}

/// Vary the field alignment and first failure in a 12-row batch. Six
/// widths surround both scanner boundaries. The remaining valid fields
/// exercise long and special fallbacks, inexact results and overflow.
#[test]
fn first_errors() {
    let digits = "1234567890".repeat(7);
    let zero = format!("-0.{}", "0".repeat(256));
    for offset in 0..32 {
        let field = |n| digits.get(offset..offset + n).unwrap();
        let good = [
            field(15),
            field(16),
            field(17),
            field(31),
            field(32),
            field(33),
            &zero,
            "sNaN12",
            "-1000000000000000.5",
            "1234567890123456e+999",
        ];
        for first in 0..=good.len() {
            let mut fields = good.to_vec();
            fields.insert(first, "00000000\0.000000");
            fields.push("1234567890123456E-");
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
                let sentinel = (Bid64::SNAN, Status::INVALID_OPERATION);
                let mut out = [sentinel; 12];
                assert_eq!(
                    Bid64::batch_parse_round(&fields, &mut out, mode),
                    Err(BatchError::Row {
                        index: first,
                        error: ConversionError::Invalid
                    }),
                );
                for (i, (field, (x, flags))) in fields.iter().zip(out).enumerate() {
                    let (want, status) = if i < first {
                        Bid64::const_parse_round(field, mode).unwrap()
                    } else {
                        sentinel
                    };
                    assert_eq!(
                        (x.to_bits(), flags),
                        (want.to_bits(), status),
                        "offset {offset}, failure {first}, row {i}, {mode:?}"
                    );
                }
            }
        }
    }
}

/// Exercise each supported instruction set without changing target flags.
#[test]
#[ignore = "timing, run alone with --release --ignored --exact --nocapture"]
fn batch_parse() {
    let available = detected();
    if COMPILED || available == SCALAR {
        println!("Build for generic x86-64 and run on an SSSE3 or AVX2 processor");
        return;
    }
    let mut modes = vec![SCALAR, SSSE3, AVX2, VBMI2, SSE42];
    modes.retain(|&kernel| match kernel {
        SSSE3 => std::is_x86_feature_detected!("ssse3"),
        SSE42 => has_sse42(),
        _ => kernel <= available,
    });
    for &kernel in &modes {
        STATE.store(kernel, Relaxed);
        first_errors();
    }
    STATE.store(available, Relaxed);
    println!("corpus,rows,backend,median_ns_per_row");
    for (label, examples) in [
        (
            "short",
            ["123", "-12.50", "17", "0.0705", "+1234", "-0", "78e-2"],
        ),
        (
            "medium",
            [
                "12345678",
                "-321.001270",
                "3.1415926535897",
                "+12345678.123",
                "-2322.234",
                "000001.000000",
                "2012470345",
            ],
        ),
        (
            "digits",
            [
                "1234567890123456",
                "-113456789012345678901",
                "1010101010101010111",
                "+000987654321987654321987",
                "12345678901234567890123456789012",
                "77777777777777777777777777",
                "-2027010112300101",
            ],
        ),
        (
            "point",
            [
                "12345678901234.56",
                "-30000123456789.120000",
                ".010001234567890000",
                "1234567890123456789012345678901.",
                "3.141592653589793238462643383279",
                "+1111111.55555555555555",
                "27182818284590.45",
            ],
        ),
        (
            "mixed",
            [
                "-23.17",
                "0",
                "-30000123456789.120000",
                "+000987654321987654321987",
                "22e4",
                "1234567890123456789012345678901.",
                "3.141592653589793e-12",
            ],
        ),
        (
            "exponent",
            [
                "1.23456789012345e-2",
                "98765432109876E20",
                "1234567890123456e0",
                "-11.99999999999E+2",
                "1234567890123456789e123456789",
                "00123456789012345e-9",
                "3.141592653589793e-12",
            ],
        ),
    ] {
        let fields: Vec<_> = examples.into_iter().cycle().take(1025).collect();
        let mut samples = [const { Vec::new() }; 5];
        for _ in 0..9 {
            for &kernel in &modes {
                STATE.store(kernel, Relaxed);
                let mut out = vec![(Bid128::ZERO, Status::EMPTY); fields.len()];
                let mode = Rounding::HalfEven;
                Bid128::batch_parse_round(&fields, &mut out, mode).unwrap();
                for (text, (actual, flags)) in fields.iter().zip(out) {
                    let (expected, status) = Bid128::const_parse_round(text, mode).unwrap();
                    assert_eq!((actual.to_bits(), flags), (expected.to_bits(), status));
                }
                samples
                    .get_mut(usize::from(kernel - 1))
                    .unwrap()
                    .push(sample(&fields));
            }
            modes.rotate_left(1);
        }
        STATE.store(available, Relaxed);
        for (backend, mut times) in ["scalar", "ssse3", "avx2", "vbmi2", "sse4.2"]
            .into_iter()
            .zip(samples)
        {
            times.sort_unstable_by(f64::total_cmp);
            if let Some(median) = times.get(4) {
                println!("{label},{},{backend},{median:.3}", fields.len());
            }
        }
    }
}
