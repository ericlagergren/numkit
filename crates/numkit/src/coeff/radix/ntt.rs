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
    repair::<M, SQUARE>(low, high, a, b, x, y, w);
}

/// Repair the high window using only suffixes of the current operands.
const fn repair<const M: u64, const SQUARE: bool>(
    low: &mut [u64],
    high: &mut [u64],
    a: &[u64],
    b: &[u64],
    x: &mut [u64],
    y: &mut [u64],
    w: &[u64],
) {
    let n = x.len();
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
pub(super) const fn prepare(roots: &mut [u64]) {
    let n = roots.len() / 3;
    let (p, rest) = roots.split_at_mut(n);
    let (q, r) = rest.split_at_mut(n);
    table::<P, 3>(p);
    table::<Q, 19>(q);
    table::<R, 3>(r);
}

/// Forward transform of a coefficient padded to the plan length.
fn spectrum<const M: u64>(a: &[u64], x: &mut [u64], w: &[u64]) {
    for (dst, &v) in x.iter_mut().zip(a) {
        *dst = reduce_word::<M>(v);
    }
    x[a.len()..].fill(0);
    transform::<M, false>(x, w);
}

/// The shorter operand is unchanged for the duration of one multiplication.
pub(super) fn spectra(a: &[u64], roots: &[u64], dst: &mut [u64]) {
    let n = dst.len() / 3;
    let stride = roots.len() / 3;
    spectrum::<P>(a, &mut dst[..n], roots);
    spectrum::<Q>(a, &mut dst[n..2 * n], &roots[stride..]);
    spectrum::<R>(a, &mut dst[2 * n..], &roots[2 * stride..]);
}

/// Reuse only the main spectrum. Cyclic repair still uses the original limbs.
fn block<const M: u64>(
    out: &mut [u64],
    a: &[u64],
    b: &[u64],
    x: &mut [u64],
    y: &mut [u64],
    roots: &[u64],
    saved: &[u64],
) {
    if saved.is_empty() {
        windows::<M, false>(out, a, b, x, y, roots);
        return;
    }
    spectrum::<M>(b, x, roots);
    let (low, high) = out.split_at_mut(out.len().min(x.len()));
    finish_window::<M, false>(low, 0, x, saved, roots);
    if !high.is_empty() {
        repair::<M, false>(low, high, a, b, x, y, roots);
    }
}

/// An equal-length product using the retained plan.
pub(super) fn planned(
    z: &mut [u64],
    a: &[u64],
    b: &[u64],
    roots: &[u64],
    saved: &[u64],
    s: &mut [u64],
) {
    let n = super::transform_len(a.len());
    let stride = roots.len() / 3;
    let (p, rest) = roots.split_at(stride);
    let (q, r) = rest.split_at(stride);
    let (second, s) = s.split_at_mut(z.len());
    let (third, s) = s.split_at_mut(z.len());
    let (x, s) = s.split_at_mut(n);
    let y = &mut s[..n];
    let t = saved.len() / 3;
    block::<P>(z, a, b, x, y, p, &saved[..t]);
    block::<Q>(second, a, b, x, y, q, &saved[t..2 * t]);
    block::<R>(third, a, b, x, y, r, &saved[2 * t..]);
    reconstruct(z, second, third);
}

/// Just beyond a cyclic repair boundary a few rows cost less than
/// doubling all six forward transforms and three inverse transforms.
pub(super) const fn prefix(n: usize) -> usize {
    if cfg!(target_arch = "x86_64") && n >= 1024 {
        let base = 1usize << n.ilog2();
        let m = base + base / 4;
        if n > m && n - m <= 4 {
            return m;
        }
    }
    n
}

/// Split a=a0+B^m*a1 and likewise b. Only the cross terms use schoolbook
/// rows. The a1*b term already includes the high-high product. Each
/// nonnegative partial sum fits the full output. The scratch for the low
/// product exceeds the largest row buffer n+4 for m >= 1280.
pub(super) fn balanced(z: &mut [u64], a: &[u64], b: &[u64], roots: &[u64], s: &mut [u64]) {
    let m = prefix(a.len());
    planned(&mut z[..2 * m], &a[..m], &b[..m], roots, &[], s);
    if m == a.len() {
        return;
    }
    for (short, long) in [(&a[m..], b), (&b[m..], &a[..m])] {
        let temp = &mut s[..short.len() + long.len()];
        super::school(temp, short, long);
        let carry = super::update::<false>(&mut z[m..], temp);
        debug_assert!(!carry);
    }
}
