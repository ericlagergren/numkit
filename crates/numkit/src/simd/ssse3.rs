//! Scan 16–32 bytes on x86-64 with SSSE3 and no wider vectors.

use core::arch::x86_64::{
    __m128i, _mm_add_epi8, _mm_cmpeq_epi8, _mm_cmpgt_epi8, _mm_cvtsi128_si64, _mm_loadu_si128,
    _mm_madd_epi16, _mm_maddubs_epi16, _mm_movemask_epi8, _mm_or_si128, _mm_packs_epi32,
    _mm_set1_epi8, _mm_set1_epi16, _mm_set1_epi32, _mm_setr_epi8, _mm_shuffle_epi8, _mm_srli_si128,
    _mm_sub_epi8, _mm_xor_si128,
};

/// Mark non-digits after XOR with ASCII '0'. The high bit catches
/// 128..=255 directly and 10..=127 after adding 118.
#[target_feature(enable = "ssse3")]
fn other(x: __m128i) -> u32 {
    let flags = _mm_or_si128(x, _mm_add_epi8(x, _mm_set1_epi8(118)));
    _mm_movemask_epi8(flags) as u32
}

/// Convert sixteen digits to four groups of four, each at most 9,999.
#[target_feature(enable = "ssse3")]
fn groups(x: __m128i) -> __m128i {
    let pairs = _mm_maddubs_epi16(x, _mm_set1_epi16(0x010a));
    _mm_madd_epi16(pairs, _mm_set1_epi32(0x0001_0064))
}

/// Read an unsigned field. Other widths, malformed input and long
/// exponents go to the scalar parser.
#[target_feature(enable = "ssse3")]
pub(super) fn read(bytes: &[u8]) -> Option<(u128, i64)> {
    let (hi, lo) = load(bytes)?;
    let invalid = other(hi) | (other(lo) << 16);
    finish(bytes, hi, lo, invalid)
}

/// Compare SSE4.2 unsigned byte ranges to the SSSE3 digit check. Both
/// registers contain 16 digit candidates after padding and XOR. Explicit
/// lengths are essential because a valid zero digit is now a NUL byte.
#[cfg(test)]
#[target_feature(enable = "ssse3,sse4.2")]
pub(super) fn read_sse42(bytes: &[u8]) -> Option<(u128, i64)> {
    use core::arch::x86_64::{
        _SIDD_CMP_RANGES, _SIDD_NEGATIVE_POLARITY, _SIDD_UBYTE_OPS, _mm_cmpestrm,
        _mm_cvtsi32_si128, _mm_cvtsi128_si32,
    };

    let (hi, lo) = load(bytes)?;
    let range = _mm_cvtsi32_si128(9 << 8);
    const MODE: i32 = _SIDD_UBYTE_OPS | _SIDD_CMP_RANGES | _SIDD_NEGATIVE_POLARITY;
    let a = _mm_cmpestrm::<MODE>(range, 2, hi, 16);
    let b = _mm_cmpestrm::<MODE>(range, 2, lo, 16);
    let invalid = _mm_cvtsi128_si32(a) as u32 | ((_mm_cvtsi128_si32(b) as u32) << 16);
    finish(bytes, hi, lo, invalid)
}

/// Right-align the digits in two 128-bit registers, padding with zeros.
#[inline]
#[target_feature(enable = "ssse3")]
fn load(bytes: &[u8]) -> Option<(__m128i, __m128i)> {
    if bytes.len() > 32 {
        return None;
    }
    let first = bytes.first_chunk::<16>()?;
    let last = bytes.last_chunk::<16>()?;
    // SAFETY: both references cover exactly sixteen bytes inside the
    // slice. The two unaligned reads may overlap.
    let (a, b) = unsafe {
        (
            _mm_loadu_si128(first.as_ptr().cast()),
            _mm_loadu_si128(last.as_ptr().cast()),
        )
    };
    let zero = _mm_set1_epi8(b'0' as i8);
    let lanes = _mm_setr_epi8(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
    // Keep only the prefix outside the second read. A negative index
    // inserts zero, right-aligning the field in a pair of registers.
    let start = _mm_add_epi8(lanes, _mm_set1_epi8(bytes.len() as i8 - 32));
    let hi = _mm_shuffle_epi8(_mm_xor_si128(a, zero), start);
    Some((hi, _mm_xor_si128(b, zero)))
}

/// Validate non-digits and convert the coefficient.
#[inline]
#[target_feature(enable = "ssse3")]
fn finish(bytes: &[u8], mut hi: __m128i, mut lo: __m128i, invalid: u32) -> Option<(u128, i64)> {
    let lanes = _mm_setr_epi8(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
    let mut e = 0;
    if invalid != 0 {
        let dot = _mm_set1_epi8(0x1e);
        let mut dots = _mm_movemask_epi8(_mm_cmpeq_epi8(hi, dot)) as u32
            | ((_mm_movemask_epi8(_mm_cmpeq_epi8(lo, dot)) as u32) << 16);
        let count = 32 - (invalid & !dots).trailing_zeros();
        if count != 0 {
            e = super::exponent(bytes, count)?;
            dots <<= count;
        }

        // Remove the exponent and the point together. Move the digits
        // before the point one extra position to the right.
        let through = if dots == 0 {
            0
        } else {
            if !dots.is_power_of_two() {
                return None;
            }
            let position = dots.trailing_zeros();
            e -= i64::from(31 - position);
            position as i8 + 1
        };
        let shift = _mm_sub_epi8(lanes, _mm_set1_epi8(count as i8));
        let left = _mm_add_epi8(shift, _mm_cmpgt_epi8(_mm_set1_epi8(through), lanes));
        let right = _mm_add_epi8(shift, _mm_cmpgt_epi8(_mm_set1_epi8(through - 16), lanes));
        // Each shift is at most 12. Negative indices in the low block
        // select the preceding block by their low four bits. Toggling
        // the high bit makes exactly one shuffle contribute per byte.
        let across = _mm_xor_si128(right, _mm_set1_epi8(i8::MIN));
        lo = _mm_or_si128(_mm_shuffle_epi8(lo, right), _mm_shuffle_epi8(hi, across));
        hi = _mm_shuffle_epi8(hi, left);
    }

    // All groups fit in a signed 16-bit word, so SSE2 packing is exact.
    let four = _mm_packs_epi32(groups(hi), groups(lo));
    let eight = _mm_madd_epi16(four, _mm_set1_epi32(0x0001_2710));
    let join = |x: u64| (x & 0xffff_ffff) * 100_000_000 + (x >> 32);
    let high = join(_mm_cvtsi128_si64(eight) as u64);
    let low = join(_mm_cvtsi128_si64(_mm_srli_si128::<8>(eight)) as u64);
    Some((high as u128 * 10_000_000_000_000_000 + low as u128, e))
}
