//! Test-only leading zero scan before the fixed-width NEON parser.

use crate::{
    Bid32, Bid64, Bid128, ConversionError, ParseError, Status, batch::BatchError,
    interchange::reference::MODES, literal, traits::integer::extend,
};

/// Compare fixed-size blocks, then check the remaining bytes individually.
/// The last pair of blocks is reserved for the NEON number scanner.
fn zero_prefix(bytes: &[u8]) -> bool {
    let (blocks, tail) = bytes.as_chunks::<32>();
    blocks.iter().all(|block| *block == [b'0'; 32]) && tail.iter().all(|&b| b == b'0')
}

/// Only leading integer zeros may be discarded. The point, any exponent
/// and every significant digit must fit the last block pair.
fn read(text: &str) -> Option<(bool, u128, i64)> {
    let (neg, bytes) = literal::parse::sign(text.as_bytes());
    let (prefix, tail) = bytes.split_at(bytes.len().checked_sub(32)?);
    if prefix.is_empty() || !zero_prefix(prefix) {
        return None;
    }
    let (m, e) = super::read(tail)?;
    Some((neg, m, e))
}

/// Compare the entire unrounded coefficient and quantum before testing
/// rounding, status and the bit representation at two destination widths.
fn hit(text: &str) -> Result<(), ParseError> {
    let z @ (neg, m, e) = read(text).ok_or(ParseError)?;
    let (_, value) = literal::general(text, false)?;
    assert_eq!(
        (value.neg, value.m, value.e, value.tail),
        (neg, extend(m), e, false)
    );
    for mode in MODES {
        let (x, flags) = Bid32::scanned(z, mode);
        let (y, expected) = Bid32::read_general(text, false, mode)?;
        assert_eq!(
            (x.to_bits(), flags),
            (y.to_bits(), expected),
            "{text} {mode:?}"
        );
        let (x, flags) = Bid128::scanned(z, mode);
        let (y, expected) = Bid128::read_general(text, false, mode)?;
        assert_eq!(
            (x.to_bits(), flags),
            (y.to_bits(), expected),
            "{text} {mode:?}"
        );
    }
    Ok(())
}

/// Exercise 32 starting offsets and both sides of common vector widths,
/// including incomplete chunks and prefixes longer than a kilobyte.
#[test]
fn widths_and_alignment() {
    for n in [1, 15, 31, 63, 127, 255, 1023] {
        let digits = format!("{}12345678901234567890123456789012", "0".repeat(n + 31));
        for offset in 0..32 {
            hit(digits.get(offset..).unwrap()).unwrap();
        }
        let zeros = "0".repeat(n + 32);
        hit(&zeros).unwrap();
        for tail in [
            "",
            ".000",
            "e-57",
            ".000E+000000005",
            "12345675",
            "1e-6177",
            "1e+999999999",
        ] {
            hit(&format!("-{zeros}{tail}")).unwrap();
        }
        hit(&format!("+{zeros}123.4500")).unwrap();
    }
}

/// No failed lane can be discarded, even for an otherwise valid number.
/// A point before the last pair would change the preferred exponent.
#[test]
fn reject_nonzero_prefix() {
    let mut bytes = [b'0'; 257 + 32];
    assert!(read("12345678901234567890123456789012").is_none());
    for i in 0..257 {
        for b in [b'1', b'.', b'e', 0] {
            *bytes.get_mut(i).unwrap() = b;
            assert!(
                read(core::str::from_utf8(&bytes).unwrap()).is_none(),
                "byte {b} at {i}"
            );
        }
        *bytes.get_mut(i).unwrap() = b'0';
    }
}

/// Mix direct hits with ordinary fallbacks. Check the first failure and
/// every untouched output slot against the const batch parser.
#[test]
fn first_errors() {
    let zeros = "0".repeat(257);
    let tie = format!("-{zeros}1000000000000000.5");
    let signed = format!("-{zeros}.000e-10");
    let long = format!("1{zeros}.00");
    let exponent = format!("{zeros}1e+0000000001");
    let bad_prefix = format!("0\0{zeros}1");
    let bad_tail = format!("{zeros}1E-");
    hit(&tie).unwrap();
    hit(&signed).unwrap();
    assert!(read(&long).is_none() && read(&exponent).is_none());
    let cycle = [tie.as_str(), &signed, "sNaN7", &long, "1", &exponent];
    for len in [2, 3, 7, 8, 9, 12, 15, 16, 17] {
        for first in 0..len - 1 {
            let mut fields: Vec<_> = cycle.into_iter().cycle().take(len - 2).collect();
            let (early, late) = if first % 2 == 0 {
                (&bad_prefix, &bad_tail)
            } else {
                (&bad_tail, &bad_prefix)
            };
            fields.insert(first, early);
            fields.push(late);
            for mode in MODES {
                let sentinel = (Bid64::SNAN, Status::INVALID_OPERATION);
                let mut actual = vec![sentinel; len];
                let mut expected = actual.clone();
                let result = fields.iter().zip(&mut actual).enumerate().try_for_each(
                    |(index, (text, out))| {
                        *out = match read(text) {
                            Some(z) => Bid64::scanned(z, mode),
                            None => {
                                Bid64::parse_round(text, mode).map_err(|_| BatchError::Row {
                                    index,
                                    error: ConversionError::Invalid,
                                })?
                            }
                        };
                        Ok(())
                    },
                );
                let want = fields.iter().zip(&mut expected).enumerate().try_for_each(
                    |(index, (text, out))| {
                        *out =
                            Bid64::const_parse_round(text, mode).map_err(|_| BatchError::Row {
                                index,
                                error: ConversionError::Invalid,
                            })?;
                        Ok(())
                    },
                );
                assert_eq!(
                    want,
                    Err(BatchError::Row {
                        index: first,
                        error: ConversionError::Invalid
                    })
                );
                assert_eq!(result, want);
                for ((x, flags), (y, status)) in actual.into_iter().zip(expected) {
                    assert_eq!((x.to_bits(), flags), (y.to_bits(), status));
                }
            }
        }
    }
}
