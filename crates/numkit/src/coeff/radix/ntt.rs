//! Native decimal convolution and retained transform tables.

pub(super) mod packed;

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
fn block<const M: u64, const SQUARE: bool>(
    out: &mut [u64],
    a: &[u64],
    b: &[u64],
    x: &mut [u64],
    y: &mut [u64],
    roots: &[u64],
    saved: &[u64],
) {
    if SQUARE || saved.is_empty() {
        windows::<M, SQUARE>(out, a, b, x, y, roots);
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
    planned_impl::<false>(z, a, b, roots, saved, s);
}

/// Share the root tables with both the square and product schedules.
fn planned_impl<const SQUARE: bool>(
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
    let y = &mut s[..if SQUARE { 0 } else { n }];
    let t = saved.len() / 3;
    block::<P, SQUARE>(z, a, b, x, y, p, &saved[..t]);
    block::<Q, SQUARE>(second, a, b, x, y, q, &saved[t..2 * t]);
    block::<R, SQUARE>(third, a, b, x, y, r, &saved[2 * t..]);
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
pub(super) fn balanced<const SQUARE: bool>(
    z: &mut [u64],
    a: &[u64],
    b: &[u64],
    roots: &[u64],
    s: &mut [u64],
) {
    let m = prefix(a.len());
    planned_impl::<SQUARE>(&mut z[..2 * m], &a[..m], &b[..m], roots, &[], s);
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

/// Above a power of two N, the two repairs use (t+1)(t+2) products
/// for t extra words. Keep t <= N/8 and cap the repair at 384 extra
/// words. Both children still need at most half the transform length.
pub(super) const fn middle_len(k: usize) -> usize {
    let n = k.next_power_of_two();
    let extra = if n >= 8192 { 384 } else { n / 16 };
    if n >= 2048 && k <= n / 2 + extra {
        n / 2
    } else {
        n
    }
}

/// Carry a triangular correction into one limb beyond its last coefficient.
/// The coefficient lengths descend from s to 1. An incoming carry at a
/// column of length c is at most (c+1)*(B-1), so the final carry is below B.
fn middle_edge(out: &mut [u64], a: &[u64], edge: &[u64]) {
    let mut carry = 0u128;
    for (digit, count) in out.iter_mut().zip((1..=edge.len()).rev()) {
        let mut sum = carry;
        let mut wraps = 0;
        for (&x, &y) in a[a.len() - count..].iter().zip(&edge[..count]) {
            let (next, over) = sum.overflowing_add(u128::from(x) * u128::from(y));
            sum = next;
            wraps += u64::from(over);
        }
        (carry, *digit) = super::column_split(wraps, sum);
    }
    out[edge.len()] = carry as u64;
}

/// Carry the reversed divisor's transforms between matching middle bands.
pub(super) enum MiddleSpectra<'a> {
    /// Transform the divisor in the ordinary work buffer.
    Transient,
    /// Keep all three forward transforms in the parent’s free space.
    Save(&'a mut [u64]),
    /// Read the matching high child’s transforms.
    Reuse(&'a [u64]),
}

impl MiddleSpectra<'_> {
    /// Isolate the next prime without aliasing any mutable slices.
    const fn split_at(self, n: usize) -> (Self, Self) {
        match self {
            Self::Transient => (Self::Transient, Self::Transient),
            Self::Save(words) => {
                let (left, right) = words.split_at_mut(n);
                (Self::Save(left), Self::Save(right))
            }
            Self::Reuse(words) => {
                let (left, right) = words.split_at(n);
                (Self::Reuse(left), Self::Reuse(right))
            }
        }
    }
}

/// Write the middle band, ignoring the carry into the first coefficient.
/// The divisor words are most significant first. All three transforms
/// consume the same scratch, one prime at a time.
pub(super) fn middle(
    out: &mut [u64],
    a: &[u64],
    d: &[u64],
    roots: &[u64],
    work: &mut [u64],
    saved: MiddleSpectra<'_>,
) {
    let k = d.len() - 1;
    let n = middle_len(k);
    let (second, work) = work.split_at_mut(out.len());
    let (third, work) = work.split_at_mut(out.len());
    let (work, tmp) = work.split_at_mut(2 * n);
    let omitted = d.len().saturating_sub(n);
    let lo = a.len() - 1 - omitted;
    let b = &d[..d.len() - omitted];
    fn reversed<const M: u64>(b: &[u64], y: &mut [u64], t: &[u64]) {
        for (dst, &v) in y.iter_mut().zip(b.iter().rev()) {
            *dst = reduce_word::<M>(v);
        }
        y[b.len()..].fill(0);
        transform::<M, false>(y, t);
    }
    fn one<const M: u64>(
        out: &mut [u64],
        lo: usize,
        a: &[u64],
        b: &[u64],
        work: &mut [u64],
        t: &[u64],
        saved: MiddleSpectra<'_>,
    ) {
        let (x, y) = work.split_at_mut(work.len() / 2);
        spectrum::<M>(a, x, t);
        let y = match saved {
            MiddleSpectra::Transient => {
                reversed::<M>(b, y, t);
                y
            }
            MiddleSpectra::Save(y) => {
                reversed::<M>(b, y, t);
                y
            }
            MiddleSpectra::Reuse(y) => y,
        };
        finish_window::<M, false>(out, lo, x, y, t);
    }
    let (p, rest) = saved.split_at(n);
    let (q, r) = rest.split_at(n);
    if roots.is_empty() {
        // Share one table between primes. No new long-lived plan is
        // needed for division, even with a retained Scratch.
        let t = &mut tmp[..n];
        table::<P, 3>(t);
        one::<P>(out, lo, a, b, work, t, p);
        table::<Q, 19>(t);
        one::<Q>(second, lo, a, b, work, t, q);
        table::<R, 3>(t);
        one::<R>(third, lo, a, b, work, t, r);
    } else {
        let stride = roots.len() / 3;
        one::<P>(out, lo, a, b, work, roots, p);
        one::<Q>(second, lo, a, b, work, &roots[stride..], q);
        one::<R>(third, lo, a, b, work, &roots[stride * 2..], r);
    }
    let _ = reconstruct_window(out, second, third);
    if omitted != 0 {
        // Dropping s low words shifts [h-1,k] to [h-1-s,n-1].
        // At offset j < s, the cyclic alias pairs the top s-j words of
        // a with d[..s-j]. The missing terms pair the same words with
        // d[n..d.len()-j]. Neither correction reaches later coefficients.
        // CRT gives the exact unsigned cyclic sums. Carry out may be
        // dropped because we only need the band modulo B^out.len().
        let edge = &mut second[..omitted + 1];
        middle_edge(edge, a, &d[..omitted]);
        super::update::<true>(out, edge);
        middle_edge(edge, a, &d[n..]);
        super::update::<false>(out, edge);
    }
}

/// A saved main spectrum can serve several products and a shorter repair
/// stage can reuse the main root table.
#[test]
fn cached_spectra_with_cyclic_repair() {
    use num_bigint::BigUint;

    let base = super::BASE;
    let value = |x: &[u64]| x.iter().rev().fold(BigUint::ZERO, |a, &b| a * base + b);
    let a = [base - 1; 513];
    let n = super::transform_len(a.len());
    assert_eq!(n, 1024);
    let mut roots = vec![0; 6 * n];
    prepare(&mut roots);
    let mut saved = vec![0; 3 * n];
    spectra(&a, &roots, &mut saved);
    let mut scratch = vec![u64::MAX; 4 * a.len() + 2 * n];
    for pattern in [1, 17, 37] {
        let b: Vec<_> = (0..a.len())
            .map(|i| base - 1 - (i as u64) * pattern)
            .collect();
        let mut out = vec![u64::MAX; 2 * a.len()];
        planned(&mut out, &a, &b, &roots, &saved, &mut scratch);
        assert_eq!(value(&out), value(&a) * value(&b));
        assert!(out.iter().all(|&v| v < base));
    }
}

/// Compare the repaired and full-size transforms with open schoolbook columns.
#[test]
fn middle_repairs_small_overhangs() {
    use num_bigint::BigUint;

    let mut roots = vec![0; 3 * 2048];
    prepare(&mut roots);
    let base = super::B as u64;
    for extra in [0, 1, 2, 4, 8, 16, 17, 128, 129] {
        let k = 1024usize + extra;
        let h = k.div_ceil(2);
        let a: Vec<_> = (0..h).map(|i| base - 1 - i as u64).collect();
        let d: Vec<_> = (0..=k).map(|i| base - 1 - (i as u64) * 59).collect();
        let width = k - h + 2;
        let n = middle_len(k);
        assert_eq!(n, if extra <= 128 { 1024 } else { 2048 });
        let mut work = vec![u64::MAX; 2 * (width + n)];
        let mut got = vec![0; width];
        middle(
            &mut got,
            &a,
            &d,
            &roots,
            &mut work,
            MiddleSpectra::Transient,
        );
        work.resize(work.len() + n, 0);
        let mut streamed = vec![0; width];
        middle(
            &mut streamed,
            &a,
            &d,
            &[],
            &mut work,
            MiddleSpectra::Transient,
        );
        assert_eq!(got, streamed);

        let mut sum = BigUint::ZERO;
        for (j, digit) in ((h - 1)..=k).zip(got) {
            for (&x, &y) in a.iter().zip(&d[k - j..]) {
                sum += u128::from(x) * u128::from(y);
            }
            assert_eq!(&sum % base, BigUint::from(digit), "k={k}, j={j}");
            sum /= base;
        }
    }
}

#[test]
fn middle_reuses_the_reversed_divisor() {
    use alloc::vec;

    let mut state = 1_234_567_890u64;
    let mut word = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % super::BASE
    };
    let mut roots = vec![0; 3 * 4096];
    prepare(&mut roots);
    for k in [1024usize, 1025, 1059, 2048, 2049] {
        let h = k.div_ceil(2);
        let n = middle_len(k);
        let d: Vec<_> = (0..=k).map(|_| word()).collect();
        let mut saved = vec![u64::MAX; 3 * n];
        let mut expected = vec![0; k - h + 2];
        let mut got = expected.clone();
        let mut work = vec![0; 2 * (expected.len() + n)];
        for save in [true, false] {
            let a: Vec<_> = (0..h).map(|_| word()).collect();
            middle(
                &mut expected,
                &a,
                &d,
                &roots,
                &mut work,
                MiddleSpectra::Transient,
            );
            let spectra = if save {
                MiddleSpectra::Save(&mut saved)
            } else {
                MiddleSpectra::Reuse(&saved)
            };
            middle(&mut got, &a, &d, &roots, &mut work, spectra);
            assert_eq!(got, expected, "k={k}, save={save}");
        }
    }
}

#[test]
fn middle_transform_boundaries() {
    for (n, extra) in [(1024, 128), (2048, 256), (4096, 384), (8192, 384)] {
        assert_eq!(middle_len(n + extra), n);
        assert_eq!(middle_len(n + extra + 1), 2 * n);
    }
    for k in 2048usize..=16384 {
        assert!(middle_len(k.div_ceil(2)) <= middle_len(k) / 2);
    }
}

/// Forward transform after folding a second block into the first.
/// Folding polynomial coefficients modulo each prime avoids an extra
/// decimal-limb buffer and any carries before the transform.
fn cyclic_spectrum<const M: u64>(a: &[u64], x: &mut [u64], w: &[u64]) {
    let (low, high) = a.split_at(a.len().min(x.len()));
    for (dst, &v) in x.iter_mut().zip(low) {
        *dst = reduce_word::<M>(v);
    }
    x[low.len()..].fill(0);
    for (dst, &v) in x.iter_mut().zip(high) {
        *dst = red::<M>(*dst + reduce_word::<M>(v));
    }
    transform::<M, false>(x, w);
}

/// Compute q*b modulo B^n-1, with no high-product repair. Either
/// operand can have a second block. The raw coefficients are below
/// 4*n*B^2, within the three-prime range for n <= LIMIT.
/// Both all-zero and all-nine words can represent zero.
pub(super) fn cyclic_product<'a>(
    b: &[u64],
    q: &[u64],
    n: usize,
    s: &'a mut [u64],
) -> &'a mut [u64] {
    debug_assert!(
        n.is_power_of_two() && (2..=LIMIT).contains(&n) && b.len() <= 2 * n && q.len() <= 2 * n
    );
    debug_assert_eq!(s.len(), 6 * n);
    let (z, s) = s.split_at_mut(n);
    let (second, s) = s.split_at_mut(n);
    let (third, s) = s.split_at_mut(n);
    let (x, s) = s.split_at_mut(n);
    let (y, w) = s.split_at_mut(n);
    fn run<const M: u64, const G: u64>(
        out: &mut [u64],
        b: &[u64],
        q: &[u64],
        x: &mut [u64],
        y: &mut [u64],
        w: &mut [u64],
    ) {
        table::<M, G>(w);
        cyclic_spectrum::<M>(b, x, w);
        cyclic_spectrum::<M>(q, y, w);
        finish_window::<M, false>(out, 0, x, y, w);
    }
    run::<P, 3>(z, b, q, x, y, w);
    run::<Q, 19>(second, b, q, x, y, w);
    run::<R, 3>(third, b, q, x, y, w);
    let (hi, lo) = reconstruct_window(z, second, third);
    // B^n = 1 mod B^n-1. The final carry fits two words.
    if super::update::<false>(z, &[lo, hi]) {
        let overflow = super::update_in::<false>(z, &[], true);
        debug_assert!(!overflow);
    }
    z
}

/// Each subtraction borrow adds B^n. Decrement to add B^n-1 instead.
pub(super) fn cyclic_subtract(z: &mut [u64], a: &[u64]) {
    for block in a.chunks(z.len()) {
        if super::update::<true>(z, block) {
            let under = super::update_in::<true>(z, &[], true);
            debug_assert!(!under);
        }
    }
}

#[test]
fn cyclic_difference_wraps_both_blocks() {
    const N: usize = 32;
    const NINES: u64 = super::BASE - 1;
    let mut work = [0; 6 * N];
    let b = [NINES; N];
    // b = B^N - 1. Subtract 2*b and its neighbors as two blocks.
    let mut a = [NINES; N + 1];
    a[N] = 1;
    a[0] = NINES - 1;
    let mut difference = |a: &[u64]| {
        let z = cyclic_product(&b, &[2], N, &mut work);
        cyclic_subtract(z, a);
        let mut out = [0; N];
        out.copy_from_slice(z);
        out
    };
    let exact = difference(&a);
    assert!(exact == [0; N] || exact == [NINES; N]);
    a[0] -= 1;
    let mut plus = [0; N];
    plus[0] = 1;
    assert_eq!(difference(&a), plus);
    a[0] += 2;
    let mut minus = [NINES; N];
    minus[0] -= 1;
    assert_eq!(difference(&a), minus);
}
