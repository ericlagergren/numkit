//! An AVX2 fast path for medium-length decimal fields.

use core::arch::x86_64::{
    __m256i, _mm_add_epi8, _mm_loadu_si128, _mm_set1_epi8, _mm_setr_epi8, _mm_shuffle_epi8,
    _mm_xor_si128, _mm256_add_epi8, _mm256_alignr_epi8, _mm256_blendv_epi8, _mm256_cmpeq_epi8,
    _mm256_cmpgt_epi8, _mm256_movemask_epi8, _mm256_or_si256, _mm256_permute2x128_si256,
    _mm256_set_m128i, _mm256_set1_epi8, _mm256_setr_epi8, _mm256_shuffle_epi8, _mm256_sub_epi8,
    _mm256_xor_si256,
};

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
        e = super::exponent(bytes, count)?;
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
