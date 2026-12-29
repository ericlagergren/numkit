//! Eight products of signed scale-two coefficients with AVX2.

use core::arch::x86_64::{
    __m256i, _mm256_abs_epi32, _mm256_add_epi32, _mm256_and_si256, _mm256_cmpeq_epi32,
    _mm256_cmpgt_epi32, _mm256_extract_epi32, _mm256_mul_epu32, _mm256_mullo_epi32,
    _mm256_or_si256, _mm256_set1_epi32, _mm256_setr_epi32, _mm256_slli_epi64, _mm256_srai_epi32,
    _mm256_srli_epi64, _mm256_sub_epi32, _mm256_testz_si256, _mm256_xor_si256,
};

use super::{Block, Cents};

/// Number of signed coefficients in each register.
pub(super) const WIDTH: usize = 8;
/// Name in the native benchmark output.
pub(super) const LABEL: &str = "avx2";

/// Detect once per batch, including in generic x86-64 builds.
pub(super) fn available() -> bool {
    std::is_x86_feature_detected!("avx2")
}

/// Form the register without relying on an array layout or vector alignment.
#[target_feature(enable = "avx2")]
fn lanes(block: &Block) -> __m256i {
    let [a, b, c, d, e, f, g, h] = block.map(Cents::raw);
    _mm256_setr_epi32(a, b, c, d, e, f, g, h)
}

/// The widening multiply processes the low word of each pair. Shift the
/// other four into place and restore their positions after division.
#[target_feature(enable = "avx2")]
fn round_cents(n: __m256i) -> __m256i {
    let m = _mm256_set1_epi32(super::RECIPROCAL as i32);
    let even = _mm256_mul_epu32(n, m);
    let odd = _mm256_mul_epu32(_mm256_srli_epi64::<32>(n), m);
    let q = _mm256_or_si256(
        _mm256_srli_epi64::<37>(even),
        _mm256_slli_epi64::<32>(_mm256_srli_epi64::<37>(odd)),
    );
    let r = _mm256_sub_epi32(n, _mm256_mullo_epi32(q, _mm256_set1_epi32(100)));
    // The remainder is 0..=99, so a signed comparison is exact.
    let half = _mm256_set1_epi32(50);
    let up = _mm256_or_si256(
        _mm256_cmpgt_epi32(r, half),
        _mm256_and_si256(_mm256_cmpeq_epi32(r, half), q),
    );
    _mm256_add_epi32(q, _mm256_and_si256(up, _mm256_set1_epi32(1)))
}

/// Reject magnitudes with any bit above bit 15, including the sign bit
/// left by the absolute value of i32::MIN. No stores precede the check.
#[target_feature(enable = "avx2")]
pub(super) fn kernel(a: &Block, b: &Block) -> Option<Block> {
    let (a, b) = (lanes(a), lanes(b));
    let (x, y) = (_mm256_abs_epi32(a), _mm256_abs_epi32(b));
    if _mm256_testz_si256(_mm256_or_si256(x, y), _mm256_set1_epi32(!0xffff)) == 0 {
        return None;
    }
    let q = round_cents(_mm256_mullo_epi32(x, y));
    let mask = _mm256_srai_epi32::<31>(_mm256_xor_si256(a, b));
    let z = _mm256_sub_epi32(_mm256_xor_si256(q, mask), mask);
    Some(
        [
            _mm256_extract_epi32::<0>(z),
            _mm256_extract_epi32::<1>(z),
            _mm256_extract_epi32::<2>(z),
            _mm256_extract_epi32::<3>(z),
            _mm256_extract_epi32::<4>(z),
            _mm256_extract_epi32::<5>(z),
            _mm256_extract_epi32::<6>(z),
            _mm256_extract_epi32::<7>(z),
        ]
        .map(Cents::from_raw),
    )
}
