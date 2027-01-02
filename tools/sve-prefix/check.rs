//! Generic AArch64 driver. Only the separately linked kernel requires SVE.
#![forbid(unsafe_code)]

use numkit::{Bid32, Bid64, Bid128, ConversionError, Rounding, Status, batch::BatchError};

#[cfg(target_feature = "sve")]
compile_error!("compile this driver without SVE so its runtime guard is meaningful");

type Scan = fn(&[u8]) -> bool;

fn scalar(bytes: &[u8]) -> bool {
    bytes.iter().all(|&b| b == b'0')
}

// Keep one zero even if the tail starts with a point, an exponent, or text
// such as "NaN" that might become a valid special value without that zero.
fn compact<'a>(field: &str, buf: &'a mut [u8; 34], scan: Scan) -> Option<&'a str> {
    let bytes = field.as_bytes();
    let sign = usize::from(matches!(bytes.first(), Some(b'-' | b'+')));
    let (head, body) = bytes.split_at(sign);
    let (prefix, tail) = body.split_at(body.len().checked_sub(32)?);
    if prefix.len() < 2 || !scan(prefix) {
        return None;
    }
    buf[..sign].copy_from_slice(head);
    buf[sign] = b'0';
    buf[sign + 1..sign + 33].copy_from_slice(tail);
    // All removed bytes were ASCII, so the cut is a UTF-8 boundary.
    str::from_utf8(&buf[..sign + 33]).ok()
}

fn check_bytes(scan: Scan) {
    // Guard bytes catch a reduction that includes either neighbor.
    let mut data = [b'0'; 1024 + 33];
    for n in 0..=1024 {
        let start = 1 + n % 32;
        let end = start + n;
        data[start - 1] = 1;
        data[end] = 1;
        assert!(scan(&data[start..end]), "length {n}");
        if n != 0 {
            data[end - 1] = 0;
            assert!(!scan(&data[start..end]), "missed last lane at {n}");
            data[end - 1] = b'0';
        }
        data[start - 1] = b'0';
        data[end] = b'0';
    }
    // 257 bytes cover at least one full vector and a partial final vector
    // for every SVE width. Include embedded NULs and all non-ASCII bytes.
    let mut bytes = [b'0'; 257];
    for i in 0..bytes.len() {
        for b in 0..=255 {
            bytes[i] = b;
            assert_eq!(scan(&bytes), scalar(&bytes), "lane {i}, byte {b}");
        }
        bytes[i] = b'0';
    }
}

fn check_batch(fields: &[&str], first: Option<usize>, scan: Scan) {
    let mut buffers = vec![[0; 34]; fields.len()];
    let transformed: Vec<_> = fields
        .iter()
        .zip(&mut buffers)
        .map(|(&field, buf)| {
            let candidate = compact(field, buf, scan);
            assert_eq!(candidate, compact(field, &mut [0; 34], scalar));
            candidate.unwrap_or(field)
        })
        .collect();
    let expected_error = first.map(|index| BatchError::Row {
        index,
        error: ConversionError::Invalid,
    });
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
        macro_rules! compare {
            ($bid:ty) => {{
                let sentinel = (<$bid>::SNAN, Status::INVALID_OPERATION);
                let mut actual = vec![sentinel; fields.len()];
                let mut expected = actual.clone();
                let result = <$bid>::batch_parse_round(&transformed, &mut actual, mode);
                let oracle = fields.iter().zip(&mut expected).enumerate().try_for_each(
                    |(index, (text, out))| {
                        *out =
                            <$bid>::const_parse_round(text, mode).map_err(|_| BatchError::Row {
                                index,
                                error: ConversionError::Invalid,
                            })?;
                        Ok(())
                    },
                );
                assert_eq!(oracle.as_ref().err(), expected_error.as_ref());
                assert_eq!(result, oracle);
                for (i, ((x, flags), (y, status))) in actual.into_iter().zip(expected).enumerate() {
                    assert_eq!(
                        (x.to_bits(), flags),
                        (y.to_bits(), status),
                        "row {i} {mode:?}"
                    );
                    if first.is_some_and(|first| i >= first) {
                        assert_eq!((x.to_bits(), flags), (sentinel.0.to_bits(), sentinel.1));
                    }
                }
            }};
        }
        compare!(Bid32);
        compare!(Bid64);
        compare!(Bid128);
    }
}

fn check_parser(scan: Scan) {
    for n in [
        2, 15, 16, 17, 31, 32, 33, 47, 48, 49, 127, 255, 256, 257, 1024,
    ] {
        let zeros = "0".repeat(n + 32);
        let tie = format!("-{zeros}1000000000000000.5");
        let signed = format!("-{zeros}.000e-12");
        let frac = format!("+{zeros}123.4500");
        let under = format!("{zeros}5e-6177");
        let over = format!("{zeros}1e+999999999");
        let nonzero = format!("1{zeros}.00");
        let point = format!("0.{zeros}1");
        let bad_prefix = format!("0\0{zeros}1");
        let bad_tail = format!("{zeros}1E-");
        let special_tail = format!("{}NaN{}", "0".repeat(n), "0".repeat(29));
        let split_utf8 = format!("0é{}", "0".repeat(31));
        let exponent_tail = format!("{zeros}e-{}", "0".repeat(30));
        let digits = format!("{}12345678901234567890123456789012", "0".repeat(n));
        let cases = [
            &zeros,
            &digits,
            &tie,
            &signed,
            &frac,
            &under,
            &over,
            &exponent_tail,
        ];
        for field in cases {
            assert!(compact(field, &mut [0; 34], scan).is_some());
        }
        for field in [&nonzero, &point, &bad_prefix, &split_utf8] {
            assert!(compact(field, &mut [0; 34], scan).is_none());
        }
        let mut fields: Vec<&str> = cases.into_iter().map(String::as_str).collect();
        fields.extend([nonzero.as_str(), &point, "sNaN7", "-0", "Inf"]);
        check_batch(&fields, None, scan);
        let invalid = [&bad_prefix, &bad_tail, &special_tail, &split_utf8];
        for i in 0..=fields.len() {
            let mut rows = fields.clone();
            rows.insert(i, invalid[i % invalid.len()]);
            rows.push(invalid[(i + 1) % invalid.len()]);
            check_batch(&rows, Some(i), scan);
        }
    }
}

fn main() {
    let sve = std::arch::is_aarch64_feature_detected!("sve");
    let mode = if sve { "sve" } else { "scalar" };
    assert_eq!(std::env::args().nth(1).as_deref(), Some(mode));
    let scan: Scan = if sve { sve_prefix::ascii_zeros } else { scalar };
    check_bytes(scan);
    check_parser(scan);
    println!("{mode}: byte and BID batch checks passed");
}
