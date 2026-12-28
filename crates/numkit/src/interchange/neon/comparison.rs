//! Check direct hits, fallback and the outputs consumed by the native timing run.

use std::{hint::black_box, time::Instant};

use crate::{
    Bid32, Bid128, ConversionError, ParseError, Rounding, Status, batch::BatchError,
    interchange::reference::MODES, literal,
};

/// Exact result representation including the sign of zero and NaN payloads.
type Output = Result<(u128, Status), ParseError>;

/// Compare a candidate with fallback to the ordinary ARM runtime parser.
#[inline]
fn parse<const NEON: bool>(text: &str, mode: Rounding) -> Output {
    let result = if NEON && let Some(z) = super::short(text) {
        Ok(Bid128::scanned(z, mode))
    } else {
        Bid128::parse_round(text, mode)
    };
    result.map(|(value, flags)| (value.to_bits(), flags))
}

/// Labels, inputs and expected direct hits per cycle.
const CORPORA: [(&str, [&str; 4], usize); 6] = [
    ("short", ["-0", "12.50", "-12.123456789012", "+133e-123"], 0),
    (
        "digits",
        [
            "1234567890123456",
            "-0000000000000000",
            "1111111111111111111111",
            "+12345678901234567890123456789012",
        ],
        4,
    ),
    (
        "point",
        [
            ".001234567890123",
            "123456789012345.",
            "-1234567.500000000",
            "+1.234567890123456789012345678901",
        ],
        4,
    ),
    (
        "exponent",
        [
            "1.23456789012345e-2",
            "-0.000000000E+999999999",
            "00000000005e-6177",
            "001234567890E123456789",
        ],
        4,
    ),
    (
        "mixed",
        [
            "+12.00",
            "-1.234567890123456",
            "1234567890123456e0",
            "123456789012345678901234567890123",
        ],
        2,
    ),
    (
        "fallback",
        [
            "-sNaN123456789012345",
            "1234567890123456E+0000000003",
            "123456789.0123.456",
            "123456789012345é",
        ],
        0,
    ),
];

/// Check signs, flags, ties, overflow and subnormal rounding at two widths.
#[test]
fn rounded_words() {
    for (label, texts, expected) in CORPORA {
        let mut hits = 0;
        for text in texts {
            let z = super::short(text);
            if z.is_some() {
                assert_eq!(z, literal::short(text), "{text}");
                hits += 1;
            }
            for mode in MODES {
                let wide = Bid128::read_general(text, false, mode).map(|(v, f)| (v.to_bits(), f));
                assert_eq!(parse::<true>(text, mode), wide, "{text}, {mode:?}");
                assert_eq!(parse::<false>(text, mode), wide, "{text}, {mode:?}");
                if let Some(z) = z {
                    let (narrow, flags) = Bid32::scanned(z, mode);
                    let (expected, status) = Bid32::read_general(text, false, mode).unwrap();
                    assert_eq!(
                        (narrow.to_bits(), flags),
                        (expected.to_bits(), status),
                        "{text}, {mode:?}"
                    );
                }
            }
        }
        assert_eq!(hits, expected, "{label}");
    }
}

/// Check short tails and every first failure against the shipping batch contract.
#[test]
fn batch_prefix() {
    let zeroes = format!("-0.{}1", "0".repeat(1024));
    let cycle = [
        "00000000005e-6177",
        "-0000000000000000",
        "+3.141592653589793",
        "0",
        &zeroes,
        "00000000001e+999999999",
        "1234567890123456e-0000000003",
    ];
    for len in (0..8).chain(64..72) {
        let valid: Vec<_> = cycle.into_iter().cycle().take(len).collect();
        for stop in 0..=len {
            let mut fields = valid.clone();
            if let Some(field) = fields.get_mut(stop) {
                *field = "1234567890123456E-";
            }
            if let Some(field) = fields.get_mut(stop + 1) {
                *field = "12345678901234é";
            }
            let sentinel = (Bid128::ZERO, Status::INVALID_OPERATION);
            let mut out = vec![sentinel; len];
            let mut expected = vec![(sentinel.0.to_bits(), sentinel.1); len];
            let result: Result<(), BatchError> = fields
                .iter()
                .zip(&mut expected)
                .enumerate()
                .try_for_each(|(index, (s, slot))| {
                    *slot = parse::<true>(s, Rounding::HalfEven).map_err(|_| BatchError::Row {
                        index,
                        error: ConversionError::Invalid,
                    })?;
                    Ok(())
                });
            assert_eq!(
                Bid128::batch_parse_round(&fields, &mut out, Rounding::HalfEven),
                result
            );
            assert!(
                out.iter()
                    .map(|(v, flags)| (v.to_bits(), *flags))
                    .eq(expected)
            );
        }
    }
}

/// Use the same writes for both paths, leaving even malformed rows observable.
fn run<const NEON: bool>(fields: &[&str], out: &mut [Output]) {
    for (text, slot) in black_box(fields).iter().zip(out.iter_mut()) {
        *slot = parse::<NEON>(text, Rounding::HalfEven);
    }
    black_box(out);
}

/// Warm the buffer, sample at least 10 ms and recheck every result outside the timer.
fn sample<const NEON: bool>(fields: &[&str], expected: &[Output]) -> f64 {
    let mut out = vec![Err(ParseError); fields.len()];
    run::<NEON>(fields, &mut out);
    assert_eq!(out, expected);
    let start = Instant::now();
    let mut rows = 0;
    loop {
        for _ in 0..64 {
            run::<NEON>(fields, &mut out);
            rows += fields.len();
        }
        let elapsed = start.elapsed();
        if elapsed.as_millis() >= 10 {
            assert_eq!(out, expected);
            return elapsed.as_secs_f64() * 1e9 / rows as f64;
        }
    }
}

/// Verify the timing driver even when skipping native measurements.
#[test]
fn output_buffers() {
    for (_, texts, _) in CORPORA {
        let fields: Vec<_> = texts.into_iter().cycle().take(1025).collect();
        let mut scalar = vec![Err(ParseError); fields.len()];
        let mut candidate = vec![Ok((0, Status::EMPTY)); fields.len()];
        run::<false>(&fields, &mut scalar);
        run::<true>(&fields, &mut candidate);
        assert_eq!(candidate, scalar);
    }
}

/// Alternate order over ten paired samples. Run on native hardware only.
#[test]
#[ignore = "native AArch64 timing, run alone with --release --ignored --exact --nocapture"]
fn paired() {
    rounded_words();
    println!("corpus,sample,first,rows,scalar_ns_per_row,candidate_ns_per_row");
    for (label, texts, _) in CORPORA {
        let fields: Vec<_> = texts.into_iter().cycle().take(1025).collect();
        let expected: Vec<_> = fields
            .iter()
            .map(|text| {
                Bid128::const_parse_round(text, Rounding::HalfEven).map(|(v, f)| (v.to_bits(), f))
            })
            .collect();
        for i in 0..10 {
            let (first, scalar, candidate) = if i % 2 == 0 {
                (
                    "scalar",
                    sample::<false>(&fields, &expected),
                    sample::<true>(&fields, &expected),
                )
            } else {
                let candidate = sample::<true>(&fields, &expected);
                ("candidate", sample::<false>(&fields, &expected), candidate)
            };
            println!(
                "{label},{i},{first},{},{scalar:.3},{candidate:.3}",
                fields.len()
            );
        }
    }
}
