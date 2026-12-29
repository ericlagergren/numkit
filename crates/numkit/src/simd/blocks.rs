//! Run identical checks on the 16–32 byte scanners, even on VBMI2 hosts.

use crate::literal;

/// Direct calls avoid cached dispatch and exercise every supported backend.
#[cfg(target_arch = "x86_64")]
fn check(bytes: &[u8], expected: Option<(u128, i64)>) {
    if std::is_x86_feature_detected!("ssse3") {
        // SAFETY: checked SSSE3 above.
        let actual = unsafe { super::ssse3::read(bytes) };
        assert_eq!(actual, expected, "ssse3: {bytes:?}");
    }
    if super::has_sse42() {
        // SAFETY: checked SSSE3 and SSE4.2 above.
        let actual = unsafe { super::ssse3::read_sse42(bytes) };
        assert_eq!(actual, expected, "sse4.2: {bytes:?}");
    }
    if std::is_x86_feature_detected!("avx2") {
        // SAFETY: checked AVX2 above.
        let actual = unsafe { super::avx2::read(bytes) };
        assert_eq!(actual, expected, "avx2: {bytes:?}");
    }
}

/// The test-only AArch64 module requires NEON at compile time.
#[cfg(target_arch = "aarch64")]
fn check(bytes: &[u8], expected: Option<(u128, i64)>) {
    assert_eq!(super::read(bytes), expected, "neon: {bytes:?}");
}

/// Cover each overlap and alignment with all possible point positions,
/// especially the shift across the two 128-bit lanes.
#[test]
fn offsets_and_points() {
    let mut buf = [b'0'; 66];
    for (i, byte) in buf.iter_mut().enumerate() {
        *byte += (i % 10) as u8;
    }
    for offset in 0..32 {
        for n in 0..=34 {
            let Some(bytes) = buf.get_mut(offset..offset + n) else {
                continue;
            };
            for dot in 0..=n {
                let old = bytes.get(dot).copied();
                if let Some(b) = bytes.get_mut(dot) {
                    *b = b'.';
                }
                let text = core::str::from_utf8(bytes).unwrap();
                let expected = if (16..=32).contains(&n) {
                    literal::short(text).map(|(_, m, e)| (m, e))
                } else {
                    None
                };
                check(bytes, expected);
                if let (Some(b), Some(prev)) = (bytes.get_mut(dot), old) {
                    *b = prev;
                }
            }
        }
    }
}

/// Check every possible exponent shift and decimal point, including
/// invalid signed suffixes and the mantissa crossing the lane boundary.
#[test]
fn exponent_widths() {
    let digits = "90817263544453627180908172635444";
    for suffix in [
        "",
        "0",
        "03",
        "456",
        "1234",
        "00009",
        "543210",
        "9081726",
        "00000001",
        "987654321",
        "1234567890",
        "1e2",
        "3.",
        "+-2",
        "7é",
    ] {
        for marker in ["e", "E+", "e-"] {
            for n in 16..=32 {
                let len = n - suffix.len() - marker.len();
                for point in 0..len {
                    let (a, b) = digits.get(..len - 1).unwrap().split_at(point);
                    let s = format!("{a}.{b}{marker}{suffix}");
                    let expected = if (1..=9).contains(&suffix.len())
                        && suffix.bytes().all(|b| b.is_ascii_digit())
                    {
                        literal::short(&s).map(|(_, m, e)| (m, e))
                    } else {
                        None
                    };
                    check(s.as_bytes(), expected);
                }
            }
        }
    }
}

/// A second point, a letter or any other stray byte must never turn
/// into a digit, including in the overlap of the two reads.
#[test]
fn every_byte() {
    for n in 16..=32 {
        let mut digits = vec![b'9'; n];
        for i in 0..n {
            for b in 0..=u8::MAX {
                *digits.get_mut(i).unwrap() = b;

                let marker = matches!(b, b'e' | b'E') && (1..=9).contains(&(n - 1 - i));
                if b.is_ascii_digit() || b == b'.' || marker {
                    let text = core::str::from_utf8(&digits).unwrap();
                    check(&digits, literal::short(text).map(|(_, m, e)| (m, e)));
                } else {
                    check(&digits, None);
                }
            }
            *digits.get_mut(i).unwrap() = b'.';
            for j in 0..i {
                *digits.get_mut(j).unwrap() = b'.';
                check(&digits, None);
                *digits.get_mut(j).unwrap() = b'9';
            }
            *digits.get_mut(i).unwrap() = b'9';
        }
    }
}
