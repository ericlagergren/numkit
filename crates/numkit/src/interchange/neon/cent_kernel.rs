//! Four products of signed scale-two coefficients with NEON.

use core::arch::aarch64::{
    int32x4_t, uint32x4_t, vabsq_s32, vaddq_u32, vandq_u32, vceqq_u32, vcgtq_u32, vcombine_s32,
    vcombine_u32, vcreate_s32, vdup_n_u32, vdupq_n_u32, veorq_s32, veorq_u32, vget_high_u32,
    vget_low_u32, vgetq_lane_s32, vmaxq_u32, vmaxvq_u32, vmovn_u64, vmull_u32, vmulq_u32,
    vorrq_u32, vreinterpretq_s32_u32, vreinterpretq_u32_s32, vshrq_n_s32, vshrq_n_u64, vsubq_u32,
};

use super::{Block, Cents};

/// Number of signed coefficients in each register.
pub(super) const WIDTH: usize = 4;
/// Name in the native benchmark output.
pub(super) const LABEL: &str = "neon";

/// The containing module requires NEON at compile time.
pub(super) const fn available() -> bool {
    true
}

/// The module requires little-endian AArch64. Only word alignment is needed.
#[target_feature(enable = "neon")]
fn lanes(block: &Block) -> int32x4_t {
    let [a, b, c, d] = block.map(|x| u64::from(x.raw() as u32));
    vcombine_s32(vcreate_s32(a | (b << 32)), vcreate_s32(c | (d << 32)))
}

/// Widen the low and high halves independently before rounding.
#[target_feature(enable = "neon")]
fn round_cents(n: uint32x4_t) -> uint32x4_t {
    let m = vdup_n_u32(super::RECIPROCAL);
    let lo = vmull_u32(vget_low_u32(n), m);
    let hi = vmull_u32(vget_high_u32(n), m);
    let q = vcombine_u32(
        vmovn_u64(vshrq_n_u64::<37>(lo)),
        vmovn_u64(vshrq_n_u64::<37>(hi)),
    );
    let r = vsubq_u32(n, vmulq_u32(q, vdupq_n_u32(100)));
    let half = vdupq_n_u32(50);
    let up = vorrq_u32(vcgtq_u32(r, half), vandq_u32(vceqq_u32(r, half), q));
    vaddq_u32(q, vandq_u32(up, vdupq_n_u32(1)))
}

/// A rejected vector has no side effects. Even MIN has its full unsigned
/// magnitude after the wrapping absolute value and unsigned reinterpretation.
#[target_feature(enable = "neon")]
pub(super) fn kernel(a: &Block, b: &Block) -> Option<Block> {
    let (a, b) = (lanes(a), lanes(b));
    let x = vreinterpretq_u32_s32(vabsq_s32(a));
    let y = vreinterpretq_u32_s32(vabsq_s32(b));
    if vmaxvq_u32(vmaxq_u32(x, y)) > u32::from(u16::MAX) {
        return None;
    }
    // 65,535² fits in u32 and its rounded quotient fits in i32.
    let q = round_cents(vmulq_u32(x, y));
    let mask = vreinterpretq_u32_s32(vshrq_n_s32::<31>(veorq_s32(a, b)));
    let result = vreinterpretq_s32_u32(vsubq_u32(veorq_u32(q, mask), mask));
    Some(
        [
            vgetq_lane_s32::<0>(result),
            vgetq_lane_s32::<1>(result),
            vgetq_lane_s32::<2>(result),
            vgetq_lane_s32::<3>(result),
        ]
        .map(Cents::from_raw),
    )
}
