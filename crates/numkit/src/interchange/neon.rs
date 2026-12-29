//! AArch64 parser experiment. Test builds only, with no runtime dispatch.

use core::arch::aarch64::{
    uint8x16_t, uint8x16x2_t, vaddq_u8, vaddv_u8, vandq_u8, vceqq_u8, vcgtq_u8, vcltq_u8,
    vcombine_u8, vcreate_u8, vdupq_n_u8, vdupq_n_u16, vdupq_n_u32, vdupq_n_u64, vget_high_u8,
    vget_low_u8, vgetq_lane_u64, vmaxq_u8, vmaxvq_u8, vmulq_u8, vmulq_u16, vmulq_u32, vpaddlq_u8,
    vpaddlq_u16, vpaddlq_u32, vqtbl1q_u8, vqtbl2q_u8, vreinterpretq_u8_u16, vreinterpretq_u8_u64,
    vreinterpretq_u16_u32, vreinterpretq_u32_u64, vsubq_u8,
};

use crate::literal::parse::{load, sign, sixteen};

#[path = "products.rs"]
mod products;

#[path = "../simd/blocks.rs"]
mod blocks;
mod comparison;
mod prefix;

/// Preserve leading signs, even on zero, for the usual rounding step.
fn short(text: &str) -> Option<(bool, u128, i64)> {
    let (neg, bytes) = sign(text.as_bytes());
    let (m, e) = read(bytes)?;
    Some((neg, m, e))
}

/// Read exactly two 16-byte blocks inside the field. They may overlap.
#[expect(unsafe_code, reason = "one call to a NEON target-feature function")]
fn read(bytes: &[u8]) -> Option<(u128, i64)> {
    if bytes.len() > 32 {
        return None;
    }
    let first = bytes.first_chunk::<16>()?;
    let last = bytes.last_chunk::<16>()?;
    // SAFETY: the entire module requires AArch64 NEON at compile time.
    unsafe { kernel(bytes, first, last) }
}

/// Construct two little-endian lanes without raw pointers or alignment assumptions.
#[target_feature(enable = "neon")]
fn vector(&[a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p]: &[u8; 16]) -> uint8x16_t {
    vcombine_u8(
        vcreate_u8(u64::from_le_bytes([a, b, c, d, e, f, g, h])),
        vcreate_u8(u64::from_le_bytes([i, j, k, l, m, n, o, p])),
    )
}

/// Gather 16 comparison results into bits. Each half sums distinct powers of two.
#[target_feature(enable = "neon")]
fn mask(flags: uint8x16_t) -> u32 {
    let bits = vandq_u8(
        flags,
        vreinterpretq_u8_u64(vdupq_n_u64(0x8040_2010_0804_0201)),
    );
    u32::from(u16::from_le_bytes([
        vaddv_u8(vget_low_u8(bits)),
        vaddv_u8(vget_high_u8(bits)),
    ]))
}

/// Remove the suffix, moving the digits before a decimal point one extra place.
#[target_feature(enable = "neon")]
fn indices(lanes: uint8x16_t, suffix: u32, through: u32) -> uint8x16_t {
    let shifted = vsubq_u8(lanes, vdupq_n_u8(suffix as u8));
    // A true comparison adds 255, subtracting one modulo 256.
    vaddq_u8(shifted, vcltq_u8(lanes, vdupq_n_u8(through as u8)))
}

/// Fold pairs of decimal groups. The products and sums fit at each stage
/// (at most 99, 9,999 and 99,999,999 respectively).
#[target_feature(enable = "neon")]
fn half(digits: uint8x16_t) -> u64 {
    let two = vpaddlq_u8(vmulq_u8(digits, vreinterpretq_u8_u16(vdupq_n_u16(0x010a))));
    let four = vpaddlq_u16(vmulq_u16(
        two,
        vreinterpretq_u16_u32(vdupq_n_u32(0x0001_0064)),
    ));
    let eight = vpaddlq_u32(vmulq_u32(
        four,
        vreinterpretq_u32_u64(vdupq_n_u64(0x0000_0001_0000_2710)),
    ));
    vgetq_lane_u64::<0>(eight) * 100_000_000 + vgetq_lane_u64::<1>(eight)
}

/// Validate and remove an exponent marker, optional sign and one to nine digits.
fn exponent(bytes: &[u8], count: u32) -> Option<i64> {
    let at = bytes.len().checked_sub(count as usize)?;
    let [b'e' | b'E', suffix @ ..] = bytes.get(at..)? else {
        return None;
    };
    let (down, suffix) = sign(suffix);
    if !(1..=9).contains(&suffix.len()) {
        return None;
    }
    let magnitude = sixteen(load(suffix))? as i64;
    Some(if down { -magnitude } else { magnitude })
}

/// Validate all 16–32 bytes after the leading sign, including an optional
/// point and exponent. Leave at least four digits even on a maximum shift.
#[target_feature(enable = "neon")]
fn kernel(bytes: &[u8], first: &[u8; 16], last: &[u8; 16]) -> Option<(u128, i64)> {
    let lanes = vcombine_u8(
        vcreate_u8(0x0706_0504_0302_0100),
        vcreate_u8(0x0f0e_0d0c_0b0a_0908),
    );
    let zero = vdupq_n_u8(b'0');
    // Keep only the bytes before the last block. Wrapped indices are outside
    // the table, padding the coefficient with zeroes on the left.
    let prefix = vsubq_u8(lanes, vdupq_n_u8(32 - bytes.len() as u8));
    let mut hi = vqtbl1q_u8(vsubq_u8(vector(first), zero), prefix);
    let mut lo = vsubq_u8(vector(last), zero);
    let mut e = 0;
    if vmaxvq_u8(vmaxq_u8(hi, lo)) > 9 {
        let nine = vdupq_n_u8(9);
        let other = mask(vcgtq_u8(hi, nine)) | mask(vcgtq_u8(lo, nine)) << 16;
        let dot = vdupq_n_u8(b'.'.wrapping_sub(b'0'));
        let dots = mask(vceqq_u8(hi, dot)) | mask(vceqq_u8(lo, dot)) << 16;
        if dots.count_ones() > 1 {
            return None;
        }
        let count = 32 - (other & !dots).trailing_zeros();
        if count != 0 {
            e = exponent(bytes, count)?;
        }
        let through = if dots == 0 {
            0
        } else {
            let position = dots.trailing_zeros() + count + 1;
            e -= i64::from(32_u32.checked_sub(position)?);
            position
        };
        // A low-block digit can come from either block, but high-block
        // digits only move right or are replaced by leading zeroes.
        let right = vaddq_u8(lanes, vdupq_n_u8(16));
        lo = vqtbl2q_u8(uint8x16x2_t(hi, lo), indices(right, count, through));
        hi = vqtbl1q_u8(hi, indices(lanes, count, through));
    }
    Some((
        u128::from(half(hi)) * 10_000_000_000_000_000 + u128::from(half(lo)),
        e,
    ))
}
