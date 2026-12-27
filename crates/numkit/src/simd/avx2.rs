//! An AVX2 fast path for medium-length decimal fields.

use core::arch::x86_64::{
    __m256i, _mm_add_epi8, _mm_loadu_si128, _mm_set1_epi8, _mm_setr_epi8, _mm_shuffle_epi8,
    _mm_xor_si128, _mm256_add_epi8, _mm256_alignr_epi8, _mm256_blendv_epi8, _mm256_cmpeq_epi8,
    _mm256_cmpgt_epi8, _mm256_movemask_epi8, _mm256_or_si256, _mm256_permute2x128_si256,
    _mm256_set_m128i, _mm256_set1_epi8, _mm256_setr_epi8, _mm256_shuffle_epi8, _mm256_sub_epi8,
    _mm256_xor_si256,
};

use crate::literal::parse::{load, sign, sixteen};

/// Delete `count` trailing bytes, zeroing the leading bytes. A shuffle can
/// only read its own lane. Negative indices select the preceding lane with
/// the same low four index bits, or padding in the first lane.
#[target_feature(enable = "avx2")]
fn delete_suffix(x: __m256i, count: u32) -> __m256i {
    let lanes = _mm256_setr_epi8(
        0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11,
        12, 13, 14, 15,
    );
    let index = _mm256_sub_epi8(lanes, _mm256_set1_epi8(count as i8));
    let previous = _mm256_permute2x128_si256::<0x08>(x, x);
    let across = _mm256_xor_si256(index, _mm256_set1_epi8(i8::MIN));
    _mm256_or_si256(
        _mm256_shuffle_epi8(x, index),
        _mm256_shuffle_epi8(previous, across),
    )
}

/// Read 16 to 32 bytes. The caller has removed any leading sign.
/// Other lengths, long exponents and invalid input go to the scalar parser.
#[target_feature(enable = "avx2")]
pub(super) fn read(bytes: &[u8]) -> Option<(u128, i64)> {
    if bytes.len() > 32 {
        return None;
    }
    // The last 16 bytes occupy the second lane. Take the others from
    // the first 16 bytes and discard any overlap. Negative shuffle
    // indices zero the padding after conversion to digit values.
    let first = bytes.first_chunk::<16>()?;
    let last = bytes.last_chunk::<16>()?;
    // SAFETY: both references cover exactly 16 bytes inside the slice.
    // These reads have no alignment requirement.
    let (a, b) = unsafe {
        (
            _mm_loadu_si128(first.as_ptr().cast()),
            _mm_loadu_si128(last.as_ptr().cast()),
        )
    };
    let shift = _mm_set1_epi8(bytes.len() as i8 - 32);
    let index = _mm_setr_epi8(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
    let zero = _mm_set1_epi8(b'0' as i8);
    let high = _mm_shuffle_epi8(_mm_xor_si128(a, zero), _mm_add_epi8(index, shift));
    let mut x = _mm256_set_m128i(_mm_xor_si128(b, zero), high);

    // Bit 7 is set in x for 128..=255 and in x + 118 for 10..=127.
    let flags = _mm256_or_si256(x, _mm256_add_epi8(x, _mm256_set1_epi8(118)));
    let other = _mm256_movemask_epi8(flags) as u32;
    let mut e = 0;
    let mut dots = _mm256_movemask_epi8(_mm256_cmpeq_epi8(x, _mm256_set1_epi8(0x1e))) as u32;
    let extra = other & !dots;
    if extra != 0 {
        // The first extra byte must begin a valid exponent. At most eleven
        // bytes are removed, leaving at least five for the mantissa.
        let count = 32 - extra.trailing_zeros();
        let at = bytes.len().checked_sub(count as usize)?;
        let [b'e' | b'E', suffix @ ..] = bytes.get(at..)? else {
            return None;
        };
        let (down, suffix) = sign(suffix);
        if suffix.is_empty() || suffix.len() > 9 {
            return None;
        }
        let magnitude = sixteen(load(suffix))? as i64;
        e = if down { -magnitude } else { magnitude };
        x = delete_suffix(x, count);
        dots <<= count;
    }
    if dots != 0 {
        if !dots.is_power_of_two() {
            return None;
        }
        // Prefix ending at the point takes the preceding byte, even at
        // the 128-bit boundary. Keep all digits to its right in place.
        let at = dots.trailing_zeros() as i8;
        let lanes = _mm256_setr_epi8(
            0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23,
            24, 25, 26, 27, 28, 29, 30, 31,
        );
        let keep = _mm256_cmpgt_epi8(lanes, _mm256_set1_epi8(at));
        let previous = _mm256_permute2x128_si256::<0x08>(x, x);
        let shifted = _mm256_alignr_epi8::<15>(x, previous);
        x = _mm256_blendv_epi8(shifted, x, keep);
        e += i64::from(at) - 31;
    }
    let (high, low) = super::halves(x);
    Some((high as u128 * 10_000_000_000_000_000 + low as u128, e))
}

#[cfg(test)]
mod tests {
    use super::read;
    use crate::literal;

    /// Cover each overlap and alignment with all possible point positions,
    /// especially the shift across the two 128-bit lanes.
    #[test]
    fn offsets_and_points() {
        if !std::is_x86_feature_detected!("avx2") {
            return;
        }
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
                    // SAFETY: checked AVX2 on entry.
                    assert_eq!(unsafe { read(bytes) }, expected, "{text:?}");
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
        if !std::is_x86_feature_detected!("avx2") {
            return;
        }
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
                        // SAFETY: checked AVX2 on entry.
                        assert_eq!(unsafe { read(s.as_bytes()) }, expected, "{s:?}");
                    }
                }
            }
        }
    }

    /// A second point, a letter or any other stray byte must never turn
    /// into a digit, including in the overlap of the two reads.
    #[test]
    fn every_byte() {
        if !std::is_x86_feature_detected!("avx2") {
            return;
        }
        for n in 16..=32 {
            let mut digits = vec![b'9'; n];
            for i in 0..n {
                for b in 0..=u8::MAX {
                    *digits.get_mut(i).unwrap() = b;
                    // SAFETY: checked AVX2 on entry.
                    let actual = unsafe { read(&digits) };
                    let marker = matches!(b, b'e' | b'E') && (1..=9).contains(&(n - 1 - i));
                    if b.is_ascii_digit() || b == b'.' || marker {
                        let text = core::str::from_utf8(&digits).unwrap();
                        assert_eq!(actual, literal::short(text).map(|(_, m, e)| (m, e)));
                    } else {
                        assert_eq!(actual, None, "n={n}, i={i}, b={b}");
                    }
                }
                *digits.get_mut(i).unwrap() = b'.';
                for j in 0..i {
                    *digits.get_mut(j).unwrap() = b'.';
                    // SAFETY: checked AVX2 on entry.
                    assert_eq!(unsafe { read(&digits) }, None);
                    *digits.get_mut(j).unwrap() = b'9';
                }
                *digits.get_mut(i).unwrap() = b'9';
            }
        }
    }
}
