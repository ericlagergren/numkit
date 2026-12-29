//! Three-prime radix-2 convolution. Each input word is one decimal limb.

include!("../convolution.rs");

/// Decimal limbs are below 3P, so two subtractions suffice.
#[inline(always)]
const fn reduce_word<const M: u64>(v: u64) -> u64 {
    red::<M>(red::<M>(v))
}

/// For a product with n+h output words, the first h cyclic coefficients
/// contain one extra term C[n+i]. Only the top h words of each factor
/// can contribute there. Recover that high window before CRT and carries.
const fn windows<const M: u64, const SQUARE: bool>(
    out: &mut [u64],
    a: &[u64],
    b: &[u64],
    x: &mut [u64],
    y: &mut [u64],
    w: &[u64],
) {
    let n = x.len();
    if out.len() <= n {
        window::<M, SQUARE>(out, 0, a, b, x, y, w);
        return;
    }
    let (low, high) = out.split_at_mut(n);
    window::<M, SQUARE>(low, 0, a, b, x, y, w);
    let h = high.len();
    let t = (2 * h).next_power_of_two();
    debug_assert!(t <= n / 2);
    window::<M, SQUARE>(
        high,
        h,
        a.split_at(a.len() - h).1,
        b.split_at(b.len() - h).1,
        x.split_at_mut(t).0,
        if SQUARE { y } else { y.split_at_mut(t).0 },
        w,
    );
    let mut i = 0;
    while i < h {
        low[i] = sub::<M>(low[i], high[i]);
        i += 1;
    }
}

/// A retained plan holds at most three 32768-word tables (768 KiB).
/// Tables for every smaller transform are prefixes, including for repair.
pub(super) const MAX_PLAN: usize = 1 << 15;

/// Initialize the three prime tables. No mutable spectra are retained here.
pub(super) fn prepare(roots: &mut [u64]) {
    let n = roots.len() / 3;
    let (p, rest) = roots.split_at_mut(n);
    let (q, r) = rest.split_at_mut(n);
    table::<P, 3>(p);
    table::<Q, 19>(q);
    table::<R, 3>(r);
}

/// An equal-length product using the retained plan.
pub(super) fn planned(z: &mut [u64], a: &[u64], b: &[u64], roots: &[u64], s: &mut [u64]) {
    let n = super::transform_len(a.len());
    let stride = roots.len() / 3;
    let (p, rest) = roots.split_at(stride);
    let (q, r) = rest.split_at(stride);
    let (second, s) = s.split_at_mut(z.len());
    let (third, s) = s.split_at_mut(z.len());
    let (x, s) = s.split_at_mut(n);
    let y = &mut s[..n];
    windows::<P, false>(z, a, b, x, y, p);
    windows::<Q, false>(second, a, b, x, y, q);
    windows::<R, false>(third, a, b, x, y, r);
    reconstruct(z, second, third);
}
