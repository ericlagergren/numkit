//! WebAssembly SIMD128 short decimal scanner. Compiled only when the
//! target enables vector instructions. All loads stay inside the slice.

use core::arch::wasm32::{
    u8x16, u8x16_bitmask, u8x16_eq, u8x16_gt, u8x16_splat, u8x16_sub, u8x16_swizzle, u16x8,
    u16x8_add, u16x8_mul, u16x8_shr, u16x8_splat, u32x4_extadd_pairwise_u16x8, u32x4_extract_lane,
    v128, v128_and,
};

use crate::literal::parse::sign;

/// A vector of exactly sixteen bytes. The compiler can emit an unaligned
/// vector load when all the bytes are present.
#[inline]
const fn vector(&[a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p]: &[u8; 16]) -> v128 {
    u8x16(a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p)
}

/// Read sixteen bytes with at most one decimal point, returning
/// the integer and the count of places after the point if present.
#[inline]
fn block(bytes: &[u8]) -> Option<(u64, Option<u32>)> {
    let v = vector(bytes.try_into().ok()?);
    let mut digits = u8x16_sub(v, u8x16_splat(b'0'));
    let other = u8x16_bitmask(u8x16_gt(digits, u8x16_splat(9)));
    let mut places = None;
    if other != 0 {
        if !other.is_power_of_two() || u8x16_bitmask(u8x16_eq(v, u8x16_splat(b'.'))) != other {
            return None;
        }
        let point = other.trailing_zeros();
        places = Some(15 - point);
        // For every lane through the point, read its left neighbor.
        // Swizzle zero-fills the first lane when its index wraps to 255.
        let index = u8x16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
        let left = u8x16_gt(u8x16_splat(point as u8 + 1), index);
        let map = u8x16_sub(index, v128_and(left, u8x16_splat(1)));
        digits = u8x16_swizzle(digits, map);
    }
    // WebAssembly interprets each adjacent pair as a little-endian u16.
    let pairs = u16x8_add(
        u16x8_mul(v128_and(digits, u16x8_splat(255)), u16x8_splat(10)),
        u16x8_shr(digits, 8),
    );
    let groups =
        u32x4_extadd_pairwise_u16x8(u16x8_mul(pairs, u16x8(100, 1, 100, 1, 100, 1, 100, 1)));
    let hi = u32x4_extract_lane::<0>(groups) * 10_000 + u32x4_extract_lane::<1>(groups);
    let lo = u32x4_extract_lane::<2>(groups) * 10_000 + u32x4_extract_lane::<3>(groups);
    Some((u64::from(hi) * 100_000_000 + u64::from(lo), places))
}

/// Try an ordinary decimal mantissa. Leave exponent syntax, malformed
/// text and lengths outside the vector path to the generic scanner.
#[inline]
pub(crate) fn short(s: &str) -> Option<(bool, u128, i64)> {
    // Only enter the vector path for full blocks. A sign adds one byte.
    if !matches!(s.len(), 16 | 17 | 32 | 33) {
        return None;
    }
    let (neg, bytes) = sign(s.as_bytes());
    if !matches!(bytes.len(), 16 | 32) {
        return None;
    }
    let (high, low) = bytes.split_at(bytes.len() - 16);
    let (lo, lp) = block(low)?;
    if high.is_empty() {
        return Some((neg, u128::from(lo), -i64::from(lp.unwrap_or(0))));
    }
    let (hi, hp) = block(high)?;
    let (power, places) = match (hp, lp) {
        (Some(_), Some(_)) => return None,
        (Some(p), None) => (10_000_000_000_000_000, 16 + p),
        (None, Some(p)) => (1_000_000_000_000_000, p),
        (None, None) => (10_000_000_000_000_000, 0),
    };
    Some((
        neg,
        u128::from(hi) * power + u128::from(lo),
        -i64::from(places),
    ))
}
