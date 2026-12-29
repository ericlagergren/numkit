//! Isolated AArch64 zero-prefix probe. Use the predicated build in check.sh.
#![no_std]
#![forbid(unsafe_code)]

#[cfg(not(all(target_arch = "aarch64", target_feature = "sve")))]
compile_error!("the prefix probe requires an AArch64 SVE target");

/// The driver must detect SVE before calling this separately compiled kernel.
#[inline(never)]
pub fn ascii_zeros(bytes: &[u8]) -> bool {
    bytes.iter().fold(0, |diff, b| diff | (b ^ b'0')) == 0
}
