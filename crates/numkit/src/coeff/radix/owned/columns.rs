//! Division by columns. Each step evaluates one diagonal of
//! quotient times divisor, with no normalization pass over the tail.
//! An uncertain digit can indicate an exact result on that radix grid.
use core::cmp::Ordering;

#[cfg(has_allocator_api)]
use super::Allocator;
use super::{Coeff, SHIFTS, Scratch, TEN, Vec, split, update, update_in};
use crate::coeff::{
    ColumnQuotient,
    radix::{self, ntt::MiddleSpectra},
};

/// Read digits from the top of a magnitude, highest word first. The first
/// word takes `first` digits (0..=19), every other one 19.
fn leading_window(a: &[u64], first: usize, out: &mut [u64]) {
    let n = a.len();
    let count = 1 + a[n - 1].ilog10() as usize;
    // Each word passes its r low digits on to the next one.
    if count < first {
        // The top word of a is a remainder of the first output word.
        let r = count + 19 - first;

        let shift = SHIFTS[r];
        let mut rest = a[n - 1];
        for (i, slot) in out.iter_mut().enumerate() {
            let x = if i + 1 < n { a[n - 2 - i] } else { 0 };
            let q = shift.quotient(x);
            *slot = rest * shift.factor + q;
            rest = x - q * shift.divisor;
        }
        return;
    }
    let r = count - first;
    if r == 0 {
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = if i < n { a[n - 1 - i] } else { 0 };
        }
        return;
    }
    let shift = SHIFTS[r];
    let mut rest = 0;
    for (i, slot) in out.iter_mut().enumerate() {
        let x = if i < n { a[n - 1 - i] } else { 0 };
        let q = shift.quotient(x);
        *slot = rest * shift.factor + q;
        rest = x - q * shift.divisor;
    }
}

/// Read a later word from the same alignment as leading_window.
fn aligned_word(a: &[u64], first: usize, index: usize) -> u64 {
    let count = 1 + a[a.len() - 1].ilog10() as usize;
    let index = index + usize::from(count < first);
    let word = |i| a.iter().rev().nth(i).copied().unwrap_or(0);
    if count == first {
        return word(index);
    }
    let shift = SHIFTS[count + 19 * usize::from(count < first) - first];
    let prev = word(index - 1);
    shift.join(shift.quotient(word(index)), prev, shift.quotient(prev))
}

/// First quotient width in radix words to use a recursive middle product.
const COLUMN_SPLIT: usize = 1024;

/// Maximum divisor width for a direct quotient longer than two divisor widths.
const SHORT_DIVISOR: usize = 768;

/// Three CRT bands, two transform buffers and, if needed, one
/// reusable table. The high child borrows the whole space. The low
/// child skips its m+2 input words but needs at most two of the
/// parent's three bands and a transform no larger than the parent’s.
fn split_space(k: usize, roots: &[u64]) -> usize {
    if k < COLUMN_SPLIT {
        0
    } else {
        let n = radix::ntt::middle_len(k);
        3 * (k / 2 + 2) + (2 + usize::from(roots.is_empty())) * n
    }
}

/// Reason to stop the inexact pass, with a possible exact prefix.
#[derive(Debug, PartialEq, Eq)]
enum ColumnStop {
    /// The leading two words alone could not separate the operands.
    LeadingResidual,
    /// Number of high quotient words, including the uncertain last one.
    Candidate(usize),
}

/// Certify every quotient word and a strictly positive residual. Only
/// the last block needs its side of the midpoint. Inputs are most
/// significant first, while q is least significant first. B = 10^19.
fn certified_columns(
    u: &[u64],
    d: &[u64],
    q: &mut [u64],
    base: usize,
    half: Option<&mut Ordering>,
) -> Result<(), ColumnStop> {
    use radix::B;

    use crate::limbs::{inverse_pair, three_by_two};
    let pair = |a: u64, b: u64| u128::from(a) * B + u128::from(b);
    let p = pair(d[0], d[1]);
    let shift = p.leading_zeros();
    let normalized = p << shift;
    let inv = inverse_pair(normalized);
    let mut r = pair(u[0], u[1]);
    if r >= p {
        return Err(ColumnStop::LeadingResidual);
    }
    // A quotient wider than the divisor still needs only one product
    // per nonzero divisor position in its column.
    let tail = &d[2..];
    let tail = &tail[..tail
        .iter()
        .rposition(|&word| word != 0)
        .map_or(0, |i| i + 1)];
    let mut error = base as u128 * B;
    for j in 0..q.len() {
        // Bring down a word. r < p < B^2, hence r*B + u < p*B.
        let low = pair(r as u64, u[j + 2]);
        let high = pair((r >> 64) as u64, (low >> 64) as u64);
        let (mut hi, mut lo) = ((high >> 64) as u64, (high << 64) | low as u64 as u128);
        let index = q.len() - 1 - j;
        if j != 0 {
            // Each previous residual is at least j*B. Therefore the
            // next column, at most j*(B-1)^2, cannot underflow.
            #[cfg(target_arch = "x86_64")]
            {
                let a = &q[index + 1..];
                let b = tail;
                // Three radix products fit in u128 since 3(B−1)² < 2¹²⁸.
                // Each partial sum is at most the whole column, so
                // subtracting batches directly cannot underflow either.
                let (a, b) = if b.len() >= 64 {
                    let len = a.len().min(b.len());
                    let (xs, xr) = a[..len].as_chunks::<3>();
                    let (ys, yr) = b[..len].as_chunks::<3>();
                    for (x, y) in xs.iter().zip(ys) {
                        let batch = u128::from(x[0]) * u128::from(y[0])
                            + u128::from(x[1]) * u128::from(y[1])
                            + u128::from(x[2]) * u128::from(y[2]);
                        let (next, borrow) = lo.overflowing_sub(batch);
                        lo = next;
                        hi -= u64::from(borrow);
                    }
                    (xr, yr)
                } else {
                    (a, b)
                };
                for (&x, &y) in a.iter().zip(b) {
                    let (next, borrow) = lo.overflowing_sub(u128::from(x) * u128::from(y));
                    lo = next;
                    hi -= u64::from(borrow);
                }
            }
            #[cfg(not(target_arch = "x86_64"))]
            {
                let mut sum = 0u128;
                let mut carry = 0;
                for (&a, &b) in q[index + 1..].iter().zip(tail) {
                    let (next, over) = sum.overflowing_add(u128::from(a) * u128::from(b));
                    sum = next;
                    carry += u64::from(over);
                }
                let (next, borrow) = lo.overflowing_sub(sum);
                lo = next;
                hi -= carry + u64::from(borrow);
            }
        }
        // 1 <= shift <= 5. The quotient is below B, so the normalized
        // dividend fits three binary words with the top two below the divisor.
        let top = (u128::from(hi) << 64) | (lo >> 64);
        let upper = (top << shift) | (u128::from(lo as u64) >> (64 - shift));
        let (digit, rem) = three_by_two(upper, (lo as u64) << shift, normalized, inv);
        r = rem >> shift;
        // Each previous or current digit multiplies an omitted divisor
        // fraction below one. The omitted numerator fraction is below one.
        // Thus r - (base+j+1)B < true residual < r + 1 <= p.
        error += B;
        q[index] = digit;
        if r < error {
            // The uncertainty is much smaller than the divisor. Only the
            // candidate using this digit can have an exact zero residual.
            return Err(ColumnStop::Candidate(base + j + 1));
        }
    }
    if let Some(half) = half {
        // The actual divisor is in [p,p+1). If these bounds overlap
        // its midpoint, project one more column after the split completes.
        *half = if r < p / 2 {
            Ordering::Less
        } else if r - error > p / 2 {
            Ordering::Greater
        } else {
            Ordering::Equal
        };
    }
    Ok(())
}

/// Per-call transform data for a split of the quotient.
struct MiddlePlan<'a> {
    /// Existing multiplication roots, empty when streamed.
    roots: &'a [u64],
    /// Share the divisor prefix when both children have the same width.
    spectra: MiddleSpectra<'a>,
}

/// Compute an exact high quotient before multiplying just its middle
/// band by the divisor. At entry, the omitted rows cost at most base*B
/// in the last place of u. A split adds one omitted fraction per high
/// quotient word.
fn split_columns(
    u: &[u64],
    d: &[u64],
    q: &mut [u64],
    base: usize,
    plan: MiddlePlan<'_>,
    work: &mut [u64],
    half: Option<&mut Ordering>,
) -> Result<(), ColumnStop> {
    let k = q.len();
    if k < COLUMN_SPLIT {
        return certified_columns(u, d, q, base, half);
    }
    let h = k.div_ceil(2);
    let m = k - h;
    // The two half-size middle products use exactly the same divisor
    // prefix for even k. Keep its spectra alive across the parent product
    // only if a larger ancestor supplied enough spare workspace.
    let roots = plan.roots;
    let cache = if h == m && m >= COLUMN_SPLIT {
        let need = 3 * radix::ntt::middle_len(m);
        if work.len() >= split_space(k, roots) + need {
            need
        } else {
            0
        }
    } else {
        0
    };
    let (work, cache) = work.split_at_mut(work.len() - cache);
    let (low, high) = q.split_at_mut(m);
    let spectra = if cache.is_empty() {
        MiddleSpectra::Transient
    } else {
        MiddleSpectra::Save(cache)
    };
    split_columns(
        &u[..h + 2],
        &d[..h + 1],
        high,
        base,
        MiddlePlan { roots, spectra },
        work,
        None,
    )?;
    let (rest, subwork) = work.split_at_mut(m + 2);
    radix::ntt::middle(rest, high, d, roots, subwork, plan.spectra);
    // The high quotient is certified, so the exact shifted remainder
    // is below B*floor(D). The omitted rows cost less than (base+h)B
    // low units. Both the exact and computed values fit this window.
    let mut borrow = false;
    for (word, &x) in rest.iter_mut().zip(u[h..].iter().rev()) {
        (*word, borrow) = radix::sub(x, *word, borrow);
    }
    rest.reverse();
    let spectra = if cache.is_empty() {
        MiddleSpectra::Transient
    } else {
        MiddleSpectra::Reuse(cache)
    };
    split_columns(
        rest,
        &d[..m + 1],
        low,
        base + h,
        MiddlePlan { roots, spectra },
        subwork,
        half,
    )
}

/// Resolve a close midpoint one word further down, without another division.
/// For the certified quotient q, compute
/// Z = floor(B * scaled_dividend) - sum(q[i] * floor(D * B^(i+1))).
/// The true residual times B is between Z - kB and Z + 1.
#[cold]
fn column_midpoint(u: &[u64], d: &[u64], q: &[u64], u_next: u64, d_next: u64) -> Option<Ordering> {
    use radix::{B, BASE, column_split};

    let k = q.len();
    let mut sums = [(0u128, 0u64); 3];
    let word = |i| {
        if i == k + 1 {
            d_next
        } else {
            d.get(i).copied().unwrap_or(0)
        }
    };
    for (i, (&digit, &high)) in q.iter().zip(d).enumerate() {
        for ((sum, wraps), word) in sums.iter_mut().zip([word(i + 2), word(i + 1), high]) {
            let (next, over) = sum.overflowing_add(u128::from(digit) * u128::from(word));
            *sum = next;
            *wraps += u64::from(over);
        }
    }
    let mut product = [0; 3];
    let mut carry = 0;
    for ((sum, wraps), word) in sums.into_iter().zip(&mut product) {
        let (low, over) = sum.overflowing_add(carry);
        (carry, *word) = column_split(wraps + u64::from(over), low);
    }
    // The previous check left the residual near D/2, within (k+1)B,
    // so Z fits three radix words. The final borrow discards only
    // contributions above this window.
    let mut z = [u_next, u[k + 1], u[k]];
    update::<true>(&mut z, &product);

    let p = u128::from(d[0]) * B + u128::from(d[1]);
    let (hi, mid) = split(p / 2);
    let lo = (d[1] % 2) * (BASE / 2) + word(2) / 2;
    let mut half = [lo, mid, hi]; // floor((BP + d[2])/2)
    if z.iter().rev().lt(half.iter().rev()) {
        return Some(Ordering::Less);
    }
    update::<false>(&mut half[1..], &[k as u64]);
    half.iter()
        .rev()
        .lt(z.iter().rev())
        .then_some(Ordering::Greater)
}

#[test]
fn projected_column_midpoint_preserves_ties() {
    use radix::{B, BASE};

    for count in 1..=19 {
        let a = [BASE - 1234, 123_456_789, TEN[count - 1]];
        for first in 0..=19 {
            let mut u = [0; 6];
            leading_window(&a, first, &mut u);
            for (i, &word) in u.iter().enumerate().skip(1) {
                assert_eq!(aligned_word(&a, first, i), word);
            }
        }
    }
    let d = [5_000_000_000_000_000_002, 3_456_789_012_345_678_640, 0, 0];
    let p = u128::from(d[0]) * B + u128::from(d[1]);
    let q = [BASE / 3; 3];
    for (r, next, want) in [
        (p / 2 - 1, BASE - 1, Some(Ordering::Less)),
        (p / 2, 0, None),
        (p / 2 + 3, 0, None),
        (p / 2 + 3, 1, Some(Ordering::Greater)),
    ] {
        let mut u = [0; 5];
        radix::school(&mut u, &q, &[d[1], d[0]]);
        let (hi, lo) = split(r);
        assert!(!update::<false>(&mut u, &[lo, hi]));
        u.reverse();
        assert_eq!(column_midpoint(&u, &d, &q, next, 0), want);
        assert_eq!(column_midpoint(&u, &d[..2], &q, next, 0), want);
    }
}

#[test]
fn column_split_accepts_a_high_midpoint() {
    use radix::{B, BASE};

    let k = 1024;
    let h = k / 2;
    let divisor = [5_000_000_000_000_000_002, 3_456_789_012_345_678_640];
    let p = u128::from(divisor[0]) * B + u128::from(divisor[1]);
    let mut want = alloc::vec![(BASE - 1) / 3; k];
    // The high block's residual is above half by about 125B, within
    // its 512B error bound. The final residual is one third.
    want[h - 1] = BASE / 2 + 250;
    let mut u = alloc::vec![0; k + 2];
    radix::school(&mut u, &want, &[divisor[1], divisor[0]]);
    let (hi, lo) = split(p / 3);
    assert!(!update::<false>(&mut u, &[lo, hi]));
    u.reverse();
    let mut d = alloc::vec![0; k + 1];
    d[..2].copy_from_slice(&divisor);
    let mut q = alloc::vec![0; k];
    let mut half = Ordering::Equal;
    assert_eq!(
        certified_columns(&u[..h + 2], &d[..h + 1], &mut q[h..], 0, Some(&mut half)),
        Ok(()),
    );
    assert_eq!(half, Ordering::Equal);
    assert_eq!(q[h..], want[h..]);
    let mut roots = alloc::vec![0; 3 * k];
    radix::ntt::prepare(&mut roots);
    let mut work = alloc::vec![0; 3 * (h + 2) + 2 * k];
    assert_eq!(
        split_columns(
            &u,
            &d,
            &mut q,
            0,
            MiddlePlan {
                roots: &roots,
                spectra: MiddleSpectra::Transient
            },
            &mut work,
            Some(&mut half)
        ),
        Ok(()),
    );
    assert_eq!(q, want);
    assert_eq!(half, Ordering::Less);
}

#[test]
fn short_divisors_preflight_before_reserving_the_quotient() {
    let a = [234_567_890_123_456_789, 3_456_789_012_345_678_901, 54_321];
    let mut b = [0; 4];
    let mut out = Vec::new();
    let mut scratch = Scratch::new();
    let p = 19 * 2048;
    let (hi, lo) = split(1u128 << 120);
    let saturated = [lo, hi, 1];
    assert!(
        scratch
            .column_quotient(&mut out, &[1], &saturated, p, p as i64 + 39, |_, _| false)
            .is_none()
    );
    assert_eq!(out.capacity(), 0);
    assert_eq!(scratch.scratch.0.capacity(), 0);
    radix::school(&mut b, &a, &[125]);
    assert!(matches!(
        scratch.column_quotient(&mut out, &a, &b[..3], p, p as i64 + 3, |_, _| false),
        Some(ColumnQuotient::Scalar { word: 8, places: 3 })
    ));
    assert_eq!(out.capacity(), 0);
    assert_eq!(scratch.scratch.0.capacity(), 0);
    out.clear();
    radix::school(&mut b, &a, &[126]);
    assert!(matches!(
        scratch.column_quotient(&mut out, &a, &b[..3], p, p as i64 + 3, |_, _| false),
        Some(ColumnQuotient::Rounded {
            less: true,
            carry: false
        })
    ));
    assert_eq!(out.len(), 2048);
}

#[test]
fn terminating_scalar_preflight_needs_no_allocation() {
    let g = [radix::BASE - 1; 64];
    let mut b = [0; 65];
    radix::school(&mut b, &g, &[125]);
    let digits = |x: &[u64]| (19 * (x.len() - 1) + 1 + x[x.len() - 1].ilog10() as usize) as i64;
    for (n, t) in [(1, 8), (13, 104)] {
        let mut a = [0; 65];
        radix::school(&mut a, &g, &[n]);
        let a = &a[..radix::len(&a)];
        for p in [19 * 32 - 18, 19 * 32 - 17, 19 * 32] {
            let mut out = Vec::new();
            let mut scratch = Scratch::new();
            let shift = p as i64 + 1 + digits(&b) - digits(a);
            assert!(matches!(
                scratch.column_quotient(&mut out, a, &b, p, shift, |_, _| panic!()),
                Some(ColumnQuotient::Scalar { word, places: 3 }) if word == t
            ));
            assert_eq!(out.capacity(), 0);
            assert_eq!(scratch.scratch.0.capacity(), 0);
        }
    }
}

#[test]
fn exact_column_candidates_in_both_split_children() {
    let k = 1024;
    let p = 19 * k;
    let mut d = alloc::vec![0; k + 1];
    d[0] = 177;
    d[k / 2] = 19;
    d[k] = 1;
    let high = [5_366_853_718_426_671_600, 8_623_245_382_761_453_619, 3713];
    let mut low = alloc::vec![5_366_853_718_426_671_603; 600];
    low[0] -= 3;
    low[599] = 3713;
    let digits = |x: &[u64]| (19 * (x.len() - 1) + 1 + x[x.len() - 1].ilog10() as usize) as i64;
    let mut scratch = Scratch::new();
    let mut got = Vec::new();
    for q in [&high[..], &low] {
        let mut a = alloc::vec![0; d.len() + q.len()];
        radix::school(&mut a, &d, q);
        a.truncate(radix::len(&a));
        let shift = p as i64 + 1 + digits(&d) - digits(&a);
        assert!(matches!(
            scratch.column_quotient(&mut got, &a, &d, p, shift, |_, _| false),
            Some(ColumnQuotient::Exact { places: 0 })
        ));
        assert_eq!(got, q);
        got.clear();
    }
}

impl Coeff {
    /// Certify a one-word integer ratio by multiplying back. This also
    /// works below the general divider's wide-context integer probe.
    pub(crate) fn exact_word_ratio(a: &[u64], b: &[u64]) -> Option<u64> {
        let m = b.len();
        if m < 3 || !(m..=m + 1).contains(&a.len()) {
            return None;
        }
        // Discard the same low words. For an integer ratio t the
        // remaining tops satisfy X = tD + floor(tf), 0 <= f < 1.
        // Thus X % D < t <= X / D. Equality was handled by the caller.
        let d = b[m - 1];
        let pair = |x: &[u64]| u128::from(x[x.len() - 1]) * radix::B + u128::from(x[x.len() - 2]);
        let x = pair(a);
        let y = if a.len() == m {
            let h = a[m - 1];
            if h <= d || h % d >= h / d {
                return None;
            }
            pair(b)
        } else {
            u128::from(d)
        };
        let t = x / y;
        if t >= radix::B || x % y >= t {
            return None;
        }
        // A top estimate may be too large. Accept only an exact product
        // including the final carry. All other cases use ordinary division.
        let mut carry = 0;
        for (&word, &want) in b.iter().zip(a) {
            // For a matching word, wt + incoming = want + outgoing*B.
            // Splitting wt + (B-1-want) gives (outgoing, B-1-incoming).
            // This removes the carry dependency from the next split.
            let z = u128::from(word) * t + u128::from(radix::BASE - 1 - want);
            let (hi, lo) = split(z);
            if carry != radix::BASE - 1 - lo {
                return None;
            }
            carry = hi;
        }
        (carry == a.get(m).copied().unwrap_or(0)).then_some(t as u64)
    }
}

/// For equal p-digit inputs differing only in their low word, the
/// scaled coefficient is 10^(p-1) + delta*10^(p-1)/b above one and
/// 10^p - delta*10^p/b below it. Bound just this small displacement.
fn displacement(delta: u64, less: bool, b: &[u64]) -> Option<(u64, Ordering)> {
    let mut leading = [0];
    leading_window(b, 19, &mut leading);
    let d = u128::from(leading[0]);
    let n = u128::from(delta) * if less { radix::B } else { radix::B / 10 };
    let (t, r) = (n / d, n % d);
    // The scaled denominator lies in [d, d+1). Require a nonzero
    // fractional part and prove its side of the midpoint.
    if t >= radix::B || r <= t {
        return None;
    }
    let side = if 2 * r < d {
        Ordering::Less
    } else if 2 * (r - t) > d + 1 {
        Ordering::Greater
    } else {
        return None;
    };
    Some((t as u64, if less { side.reverse() } else { side }))
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Scratch) {
    /// Try a rounded quotient or verify an exact candidate by multiplication.
    pub(crate) fn column_quotient<#[cfg(has_allocator_api)] D: Allocator + Clone>(
        &mut self,
        out: &mut allocated!(D, Vec, u64),
        a: &[u64],
        b: &[u64],
        p: usize,
        shift: i64,
        increment: impl FnOnce(u8, Ordering) -> bool,
    ) -> Option<ColumnQuotient> {
        let k = p.div_ceil(19);
        let m = b.len();
        // Short denominators keep each column cheap even past two
        // divisor widths. Long ones can amortize an inverse instead.
        let short = k > 2 * m;
        if !(3..=16384).contains(&k)
            || m < 3
            || (short && m > SHORT_DIVISOR)
            || (k >= m && self.prepared.len() == 2 * m + 2 && self.prepared[..m] == *b)
        {
            return None;
        }
        let top = p - 19 * (k - 1);
        if a.len() == k
            && b.len() == k
            && a[k - 1] == b[k - 1]
            && b[k - 1].ilog10() as usize + 1 == top
            && a[1..] == b[1..]
        {
            let less = a[0] < b[0];
            let (t, side) = displacement(a[0].abs_diff(b[0]), less, b)?;
            if less {
                // floor(10^p - t - fraction) = 10^p - 1 - t.
                out.resize(k, radix::BASE - 1);
                out[k - 1] = TEN[top] - 1;
                out[0] -= t;
            } else {
                out.resize(k, 0);
                out[k - 1] = TEN[top - 1];
                out[0] = t;
            }
            let carry = round_columns(out, top, side, increment);
            return Some(ColumnQuotient::Rounded { less, carry });
        }
        let mut head_x = [0; 2];
        let mut head_y = [0; 2];
        leading_window(a, 19, &mut head_x);
        leading_window(b, 19, &mut head_y);
        if head_x == head_y {
            return None;
        }
        let less = head_x < head_y;
        let first = top - usize::from(!less);
        let high_scale =
            short && shift > 4 * (19 * (m - 1) + 1 + b[m - 1].ilog10() as usize) as i64;
        // A noninteger terminating ratio needs a factor of 2 or 5 in
        // its divisor. The caller already tested one-word integers.
        let can_terminate = b[0].is_multiple_of(2) || b[0].is_multiple_of(5);
        if high_scale || (k >= 32 && a.len().abs_diff(m) <= 1 && can_terminate) {
            // A saturated low valuation can hide a long exact fraction
            // beyond the short-divisor prefix, such as 1 / 2^120.
            if high_scale && (b[0].trailing_zeros() >= 19 || b[0].is_multiple_of(TEN[19] >> 19)) {
                return None;
            }
            let cols = if high_scale { 2 } else { 3 };
            let (mut u, mut d, mut q) = ([0; 5], [0; 4], [0; 3]);
            let (u, d, q) = (&mut u[..cols + 2], &mut d[..cols + 1], &mut q[..cols]);
            leading_window(a, first, u);
            leading_window(b, 19, d);
            let stop = certified_columns(u, d, q, 0, None);
            if let Err(ColumnStop::Candidate(count)) = stop {
                // Later columns do not change this candidate. Use the
                // same scale as the full pass, including the less bit.
                let places = shift - 2 + i64::from(less) - 19 * (k - count) as i64;
                if let Some((t, places)) = exact_scalar_prefix(a, b, &q[cols - count..], places) {
                    return Some(ColumnQuotient::Scalar { word: t, places });
                }
            }
            if high_scale {
                // Leave the remaining uncertain high-scale prefixes
                // to the general divider.
                stop.ok()?;
            }
        }
        let mut local = [0; 48];
        // Reuse a multiplication plan if available. Otherwise generate
        // one prime table at a time inside the temporary workspace.
        let split = !short && k >= COLUMN_SPLIT;
        let roots = if split && self.roots.len() >= 3 * radix::ntt::middle_len(k) {
            &self.roots[..]
        } else {
            &[]
        };
        let divisor = if split { k + 1 } else { (k + 1).min(m + 1) };
        let work = if split { split_space(k, roots) } else { 0 };
        let size = k + 2 + divisor + work;
        let buf = if size <= local.len() {
            &mut local[..size]
        } else {
            self.scratch.words(size)
        };
        let (u, buf) = buf.split_at_mut(k + 2);
        let (d, work) = buf.split_at_mut(divisor);
        leading_window(a, first, u);
        leading_window(b, 19, d);
        // Write directly to the destination. Restore its empty invariant
        // if any digit or the midpoint needs the general divider.
        out.resize(k, 0);
        let mut side = Ordering::Equal;
        let result = if split {
            split_columns(
                u,
                d,
                out,
                0,
                MiddlePlan {
                    roots,
                    spectra: MiddleSpectra::Transient,
                },
                work,
                Some(&mut side),
            )
        } else {
            certified_columns(u, d, out, 0, Some(&mut side))
        };
        let side = match result {
            Ok(()) if side != Ordering::Equal => Some(side),
            Ok(()) => column_midpoint(
                u,
                d,
                out,
                aligned_word(a, first, k + 2),
                aligned_word(b, 19, k + 1),
            ),
            Err(ColumnStop::LeadingResidual) => None,
            Err(ColumnStop::Candidate(count)) => {
                let skip = k - count;
                // The destination's ordinary scale includes at least two
                // guard digits. Discard those and the uncomputed radix words.
                let places = shift - 2 + i64::from(less) - 19 * skip as i64;
                match self.resolve_candidate(out, a, b, skip, places, top) {
                    Some(Candidate::Exact(places)) => {
                        return Some(ColumnQuotient::Exact { places });
                    }
                    Some(Candidate::Rounded(side)) => Some(side),
                    None => None,
                }
            }
        };
        let Some(side) = side else {
            out.clear();
            return None;
        };
        let carry = round_columns(out, top, side, increment);
        Some(ColumnQuotient::Rounded { less, carry })
    }

    /// Use the residual sign to distinguish a small displacement from
    /// an exact prefix. Large products retain the existing planner.
    #[cold]
    fn resolve_candidate<#[cfg(has_allocator_api)] D: Allocator + Clone>(
        &mut self,
        out: &mut allocated!(D, Vec, u64),
        a: &[u64],
        b: &[u64],
        skip: usize,
        places: i64,
        top: usize,
    ) -> Option<Candidate> {
        let places = usize::try_from(places).ok()?;
        let k = out.len();
        if out[k - 1] == 0 {
            return None;
        }
        let q = &out[skip..];
        // A one-word prefix often represents a short terminating
        // fraction. Compare both multiples without allocating a product.
        if q.len() == 1 {
            let zeros = radix::trailing(q, places);
            let reduced = places - zeros;
            let t = q[0] / TEN[zeros];
            if reduced < 19 && t <= radix::BASE - TEN[reduced] {
                if word_equal(a, b, t, TEN[reduced]) {
                    out[0] = t;
                    out.truncate(1);
                    return Some(Candidate::Exact(reduced as i64));
                }
                return None;
            }
        }
        let m = b.len();
        if skip > m {
            // A nonzero integer residual would move the quotient by
            // at least one radix word. Keep the cheaper exact check.
            return self
                .column_exact(out, a, b, skip, places as i64)
                .map(Candidate::Exact);
        }
        let n = 1usize << m.ilog2();
        let (sign, steps, side) = if (1024..=16384).contains(&m)
            && m - n <= 128
            && (m / 3..=m).contains(&q.len())
            && a.len() <= 3 * n
            && places / 19 <= n
        {
            let z = cyclic_residual(a, b, q, places, n, self.scratch.words(6 * n));
            signed_tail(&[], b, q, 0, skip, Some(z))?
        } else {
            let low_q = &q[..q.len().min(m)];
            let product = if m > 384 && low_q.len() >= radix::KAR {
                let size = m + low_q.len();
                self.temp.clear();
                self.temp.resize(size, 0);
                let planned = self.plan(m, low_q.len());
                radix::write_planned(
                    &mut self.temp,
                    b,
                    low_q,
                    &mut self.scratch,
                    if planned { &self.roots } else { &[] },
                );
                Some(&self.temp[..m])
            } else {
                None
            };
            signed_tail(a, b, q, places, skip, product)?
        };
        if sign == Ordering::Equal {
            let zeros = radix::trailing(q, places);
            super::truncate(out, 19 * skip + zeros);
            return Some(Candidate::Exact((places - zeros) as i64));
        }
        out[..skip].fill(0);
        if sign == Ordering::Less && update_in::<true>(out, &[], true) {
            return None;
        }
        if steps != 0 {
            debug_assert!(skip != 0 && steps < radix::BASE);
            if sign == Ordering::Less {
                out[0] -= steps;
            } else {
                out[0] = steps;
            }
        }
        (TEN[top - 1]..TEN[top])
            .contains(&out[k - 1])
            .then_some(Candidate::Rounded(side))
    }

    /// Compare the only exact candidate with the original, untruncated inputs.
    #[cold]
    fn column_exact<#[cfg(has_allocator_api)] D: Allocator + Clone>(
        &mut self,
        out: &mut allocated!(D, Vec, u64),
        a: &[u64],
        b: &[u64],
        skip: usize,
        places: i64,
    ) -> Option<i64> {
        // Use the general divider at a coarser exponent to preserve
        // preferred trailing zeros and the Rounded status.
        let places = usize::try_from(places).ok()?;
        if out.last().is_none_or(|&word| word == 0) {
            return None;
        }
        let zeros = radix::trailing(&out[skip..], places);
        let places = places - zeros;
        super::truncate(out, 19 * skip + zeros);

        let actual_low = split(u128::from(out[0]) * u128::from(b[0])).1;
        let expected_low = if places < 19 {
            split(u128::from(a[0]) * u128::from(TEN[places])).1
        } else {
            0
        };
        if actual_low != expected_low {
            return None;
        }
        let expected_len = super::shifted_words(a, places)?;
        let size = b.len() + out.len();
        if !(size - 1..=size).contains(&expected_len) {
            return None;
        }
        self.temp.clear();
        self.temp.resize(size, 0);
        let planned = self.plan(b.len(), out.len());
        radix::write_planned(
            &mut self.temp,
            b,
            out,
            &mut self.scratch,
            if planned { &self.roots } else { &[] },
        );
        let len = radix::len(&self.temp);
        if len != expected_len {
            return None;
        }
        self.temp.truncate(len);
        let sticky = super::truncate(&mut self.temp, places);
        (!sticky && self.temp == a).then_some(places as i64)
    }
}

/// Certified result at a tentative quotient prefix.
enum Candidate {
    /// Exact coefficient and number of decimal places.
    Exact(i64),
    /// Inexact floor and the residual relative to the midpoint.
    Rounded(Ordering),
}

/// Remove trailing zeros through the preferred exponent and verify any
/// candidate that reduces to one coefficient word and one scale word.
fn exact_scalar_prefix(a: &[u64], b: &[u64], q: &[u64], places: i64) -> Option<(u64, u8)> {
    let places = usize::try_from(places).ok()?;
    let zeros = radix::trailing(q, places);
    let places = places - zeros;
    if places >= 19 {
        return None;
    }
    let f = TEN[places];
    let div = TEN[zeros % 19];
    let t = match q[zeros / 19..] {
        [lo] => lo / div,
        [lo, hi] if hi < div => lo / div + hi * TEN[19 - zeros % 19],
        _ => return None,
    };
    (0 < t && t <= radix::BASE - f && word_equal(a, b, t, f)).then_some((t, places as u8))
}

/// Compare t*b with f*a. Both factors fit one word, so equal products
/// can only come from operands whose lengths differ by at most one.
fn word_equal(a: &[u64], b: &[u64], t: u64, f: u64) -> bool {
    if a.len().abs_diff(b.len()) > 1 {
        return false;
    }
    // The prediction needs two rounded multipliers. Keep the direct
    // split for short inputs and for weights outside its error bound.
    if b.len() >= 32 && t + f <= 1 << 56 {
        return predicted_word_equal(a, b, t, f);
    }
    let mut carry = f;
    let step = |x, y, carry| {
        // The carry in the signed difference is biased by f. Adding B-1
        // in place of the true carry allows independent radix splits.
        let z = u128::from(t) * u128::from(x)
            + u128::from(f) * u128::from(radix::BASE - 1 - y)
            + radix::B
            - 1;
        let (hi, lo) = split(z);
        (lo == radix::BASE - 1 - carry).then_some(hi)
    };
    for (&x, &y) in b.iter().zip(a) {
        let Some(next) = step(x, y, carry) else {
            return false;
        };
        carry = next;
    }
    if a.len() == b.len() {
        return carry == f;
    }
    let end = a.len().min(b.len());
    step(
        b.get(end).copied().unwrap_or(0),
        a.get(end).copied().unwrap_or(0),
        carry,
    ) == Some(f)
}

/// Verify the same product identity with an independent carry prediction.
/// For each weight w, round 4*2^64*w/B to an integer. The high words
/// of the weighted products then estimate 4*z/B, where z is the
/// biased column sum. Centering the two truncations leaves error below
/// (1+B/2^64)/4. The incoming carry contributes less than 1/128
/// because t+f <= 2^56. With the final rounding, the estimate differs
/// from (z+carry)/B by strictly less than one. Hence the difference
/// between the predicted multiple of B and z+carry is below B < 2^64,
/// so a wrapping comparison certifies equality.
fn predicted_word_equal(a: &[u64], b: &[u64], t: u64, f: u64) -> bool {
    use radix::{B, BASE};

    let magic = |weight| split((u128::from(weight) << 66) + B / 2).0;
    let (t_magic, f_magic) = (magic(t), magic(f));
    let mulhi = |x, y| ((u128::from(x) * u128::from(y)) >> 64) as u64;
    let mut carry = f;
    let mut step = |x: u64, y| {
        let complement = BASE - 1 - y;
        let next = (mulhi(x, t_magic) + mulhi(complement, f_magic) + 3) >> 2;
        let sum = x
            .wrapping_mul(t)
            .wrapping_add(complement.wrapping_mul(f))
            .wrapping_add(carry);
        carry = next;
        sum == next.wrapping_mul(BASE)
    };
    for (&x, &y) in b.iter().zip(a) {
        if !step(x, y) {
            return false;
        }
    }
    let end = a.len().min(b.len());
    if a.len() != b.len()
        && !step(
            b.get(end).copied().unwrap_or(0),
            a.get(end).copied().unwrap_or(0),
        )
    {
        return false;
    }
    carry == f
}

/// Round a certified inexact floor. Report a carry into the exponent.
fn round_columns(
    q: &mut [u64],
    top: usize,
    side: Ordering,
    increment: impl FnOnce(u8, Ordering) -> bool,
) -> bool {
    let k = q.len();
    if increment((q[0] % 10) as u8, side)
        && (update_in::<false>(q, &[], true) || q[k - 1] == TEN[top])
    {
        q[k - 1] = TEN[top - 1];
        return true;
    }
    false
}

/// Normalize the next low product word using the preceding carry.
#[inline]
fn product_word(carry: u128, q: &[u64], divisor: &[u64]) -> (u128, u64) {
    let mut sum = carry;
    let mut wraps = 0;
    for (&x, &y) in q.iter().zip(divisor.iter().rev()) {
        let (next, over) = sum.overflowing_add(u128::from(x) * u128::from(y));
        sum = next;
        wraps += u64::from(over);
    }
    radix::column_split(wraps, sum)
}

/// Let m = b.len() and let pad be the decimal padding of its top word.
/// At a candidate stop after t quotient words, E = a*10^places - Q*b
/// has |E| < t*B^(m-1)/10^pad. Since 2*t < B, its low m words uniquely
/// determine the signed difference, including the exact zero case.
#[cold]
fn signed_tail(
    a: &[u64],
    b: &[u64],
    q: &[u64],
    places: usize,
    skip: usize,
    product: Option<&[u64]>,
) -> Option<(Ordering, u64, Ordering)> {
    let whole = places / 19;
    let scale = SHIFTS[19 - places % 19];
    let mut carry = 0u128;
    let mut high = 0;
    let mut borrow = false;
    let residue = (0..b.len()).map(|i| {
        let digit = if let Some(full) = product {
            full[i]
        } else {
            let (next, digit) = product_word(carry, q, &b[..=i]);
            carry = next;
            digit
        };
        let want = if i < whole {
            0
        } else {
            let x = a.get(i - whole).copied().unwrap_or(0);
            let hi = scale.quotient(x);
            let word = scale.join(high, x, hi);
            high = hi;
            word
        };
        let (word, under) = radix::sub(want, digit, borrow);
        borrow = under;
        word
    });
    residual_rounding(residue, b, skip)
}

/// Read E modulo B^m, using the candidate bound to recover its sign.
fn residual_rounding(
    mut residue: impl Iterator<Item = u64>,
    b: &[u64],
    skip: usize,
) -> Option<(Ordering, u64, Ordering)> {
    let m = b.len();
    if skip == 0 {
        // No missing words, so |E|/b < t/10^18.
        let low = residue.by_ref().take(m - 1).fold(0, |acc, word| acc | word);
        let top = residue.next()?;
        return Some(match top {
            0 if low == 0 => (Ordering::Equal, 0, Ordering::Equal),
            top if top < radix::BASE / 2 => (Ordering::Greater, 0, Ordering::Less),
            _ => (Ordering::Less, 0, Ordering::Greater),
        });
    }
    let cut = m.checked_sub(skip)?;
    // The middle word is the units position of |E|*B^skip/B^(m-1).
    // Its lower neighbor supplies the carry from decimal normalization.
    let low = residue
        .by_ref()
        .take(cut.saturating_sub(2))
        .fold(0, |acc, word| acc | word);
    let mut words = [0; 3];
    for word in &mut words[2 - cut.min(2)..] {
        *word = residue.next()?;
    }
    let mut top = words[2];
    let mut high_zero = true;
    let mut high_nines = true;
    for word in residue {
        high_zero &= word == 0;
        high_nines &= word == radix::BASE - 1;
        top = word;
    }
    if high_zero && words == [0; 3] && low == 0 {
        return Some((Ordering::Equal, 0, Ordering::Equal));
    }

    let positive = top < radix::BASE / 2;
    if positive {
        if !high_zero {
            return None;
        }
    } else {
        // Negate the window modulo B^m. Nonzero discarded low words
        // produce an incoming borrow, and high nines absorb it.
        let mut borrow = low != 0;
        for word in &mut words {
            (*word, borrow) = radix::sub(0, *word, borrow);
        }
        if !high_nines || !borrow {
            return None;
        }
    }
    final_word(b, words, positive)
}

/// Bound the displacement using three aligned residual words. After
/// decimal normalization its numerator is in [n, n+1) and the divisor
/// in [d, d+1). The omitted low digits cannot carry into n because
/// 10^pad divides B. Certify the floor and the side of the midpoint.
fn final_word(
    b: &[u64],
    [low, middle, high]: [u64; 3],
    positive: bool,
) -> Option<(Ordering, u64, Ordering)> {
    let pad = 18 - b[b.len() - 1].ilog10() as usize;
    let mut leading = [0];
    leading_window(b, 19, &mut leading);
    let d = u128::from(leading[0]);
    let n = (u128::from(high) * radix::B + u128::from(middle))
        .checked_mul(u128::from(TEN[pad]))?
        .checked_add(u128::from(SHIFTS[19 - pad].quotient(low)))?;
    let (t, r) = (n / d, n % d);
    if t >= radix::B || r < t {
        return None;
    }
    let side = if 2 * (r + 1) <= d {
        Ordering::Less
    } else if 2 * (r - t) > d {
        Ordering::Greater
    } else {
        return None;
    };
    Some(if positive {
        (Ordering::Greater, t as u64, side)
    } else {
        (Ordering::Less, t as u64, side.reverse())
    })
}

/// Compute D=b*q-a*10^places modulo B^m with a length-n cycle. If m=n, the
/// bound |2D| < B^n-1 identifies D directly. Otherwise write M=B^n-1,
/// K=B^(m-n) and D=C+jM, with 0<=C<M and |2D|<KM. Since M=-1 mod K,
/// the low m-n words of C-D give j mod K. The bound places j in
/// [-K/2, K/2), so an upper-half representative must be reduced by K.
fn cyclic_residual<'a>(
    a: &[u64],
    b: &[u64],
    q: &[u64],
    places: usize,
    n: usize,
    work: &'a mut [u64],
) -> &'a [u64] {
    let m = b.len();
    radix::ntt::cyclic_product(b, q, n, work);
    let (result, free) = work.split_at_mut(m);
    // Reuse a transform lane for the shifted numerator. At most 4n+1
    // words are required, including a possible final carry. The same
    // digits serve both the wrapped subtraction and the low product.
    let a = if places == 0 {
        a
    } else {
        let count = places / 19;
        let dst = &mut free[..count + a.len() + 1];
        dst[..count].fill(0);
        let shift = SHIFTS[19 - places % 19];
        dst[count] = shift.apply(a, &mut dst[count + 1..]) * shift.factor;
        &dst[..]
    };
    let z = &mut result[..n];
    radix::ntt::cyclic_subtract(z, a);
    if m == n {
        // Adding one converts a negative residue to its modulo-B^m
        // representation. It also maps the all-nine zero to zero.
        if z[n - 1] >= radix::BASE / 2 {
            update_in::<false>(z, &[], true);
        }
        return result;
    }
    // Canonicalize C before extracting the low words of C-D.
    if z.iter().all(|&x| x == radix::BASE - 1) {
        z.fill(0);
    }

    let d = m - n;
    let (low, high) = result.split_at_mut(n);
    // Overwrite the now-dead CRT workspace with H = j mod K.
    let mut carry = 0;
    let mut borrow = false;
    for i in 0..d {
        let (next, digit) = product_word(carry, q, &b[..=i]);
        carry = next;
        (high[i], borrow) = radix::sub(low[i], digit, borrow);
    }
    update::<false>(high, &a[..d.min(a.len())]);

    // B^n*H is already in place. Subtract H to obtain C+H*M.
    let negative = high[d - 1] >= radix::BASE / 2;
    if update::<true>(low, high) {
        update_in::<true>(high, &[], true);
    }
    if negative {
        // Subtracting K*M is equivalent to adding K modulo B^m.
        update_in::<false>(&mut result[d..], &[], true);
    }
    result
}

#[test]
fn signed_tail_declines_halfway_inputs() {
    let b = [0, 0, 6];
    let q = [2];
    // One uncomputed radix word. The displacement is exactly
    // ±3B * B / (6B²) = ±1/2 and must remain on the general path.
    for a in [[0, 3, 12], [0, radix::BASE - 3, 11]] {
        assert_eq!(signed_tail(&a, &b, &q, 0, 1, None), None);
        assert_eq!(signed_tail(&a, &b, &q, 0, 1, Some(&[0, 0, 12])), None);
    }
}

#[test]
fn signed_tail_rounds_on_both_sides_of_an_integer() {
    let d = [9, 237, 4_000_000_000_000_000_000];
    let q = [3, 123_456_789];
    let mut a = [0; 5];
    radix::school(&mut a, &d, &q);
    let mut expected = q.to_vec();
    super::scale(&mut expected, 29);
    let mut scratch = Scratch::new();
    let mut result = Vec::new();
    for below in [false, true] {
        let mut x = a;
        if below {
            x[0] -= 1;
        } else {
            x[0] += 1;
        }
        let status = scratch.column_quotient(&mut result, &x, &d, 57, 31, |digit, side| {
            assert_eq!(digit, if below { 9 } else { 0 });
            assert_eq!(
                side,
                if below {
                    Ordering::Greater
                } else {
                    Ordering::Less
                }
            );
            below
        });
        assert!(matches!(
            status,
            Some(ColumnQuotient::Rounded {
                less: false,
                carry: false
            })
        ));
        assert_eq!(result, expected);
        result.clear();
    }
}

#[test]
fn short_ratio_after_removing_scale_zeros() {
    let a = [983, 593, 3_456_789_123];
    let mut d = [0; 4];
    radix::school(&mut d, &a, &[125]);
    let mut scratch = Scratch::new();
    let mut out = Vec::new();
    let status = scratch.column_quotient(&mut out, &a, &d[..3], 57, 60, |_, _| false);
    assert!(matches!(status, Some(ColumnQuotient::Exact { places: 3 })));
    assert_eq!(out, [8]);
    d[0] += 1;
    assert!(!word_equal(&a, &d[..3], 8, 1000));
}

#[test]
fn scaled_near_multiple_corrects_multiple_units() {
    const WORDS: usize = 1024;
    const PRECISION: usize = 38_912;
    let g = vec![3_000_000_000_000_000_007; WORDS];
    let q = vec![7_000_000_000_000_000_007; WORDS];
    let mut d = vec![0; WORDS + 1];
    radix::school(&mut d, &g, &[125]);
    let mut a = vec![0; 2 * WORDS];
    radix::school(&mut a, &g, &q);
    // At the output scale q/125 is an integer and the perturbation is
    // 100*B^1024/d, between 2.5 and 3 units.
    let mut center = vec![0; WORDS + 1];
    radix::school(&mut center, &q, &[8]);
    super::scale(&mut center, PRECISION / 2 - 1);
    let mut scratch = Scratch::new();
    let mut result = Vec::new();
    for below in [false, true] {
        let mut x = a.clone();
        let mut expected = center.clone();
        if below {
            x[0] -= 1;
            assert!(!update::<true>(&mut expected, &[3]));
        } else {
            x[0] += 1;
            assert!(!update::<false>(&mut expected, &[2]));
        }
        let status =
            scratch.column_quotient(&mut result, &x, &d, PRECISION, 19_459, |digit, side| {
                assert_eq!(digit, if below { 7 } else { 2 });
                assert_eq!(
                    side,
                    if below {
                        Ordering::Less
                    } else {
                        Ordering::Greater
                    }
                );
                false
            });
        assert!(matches!(
            status,
            Some(ColumnQuotient::Rounded {
                less: true,
                carry: false
            })
        ));
        assert_eq!(result, expected);
        result.clear();
    }
}

#[test]
fn cyclic_overhang_recovers_signed_residual() {
    const N: usize = 32;
    const NINES: u64 = radix::BASE - 1;
    let mut work = [0; 6 * N];
    for d in [1, 3, 7, 13] {
        let m = N + d;
        let b = vec![NINES; m];
        let q = [NINES - 2; N / 2];
        let mut a = vec![0; m + q.len()];
        radix::school(&mut a, &b, &q);
        assert!(
            cyclic_residual(&a, &b, &q, 0, N, &mut work)
                .iter()
                .all(|&x| x == 0)
        );

        let mut check = |delta: &[u64]| {
            let mut below = a.clone();
            assert!(!update::<true>(&mut below, delta));
            assert_eq!(cyclic_residual(&below, &b, &q, 0, N, &mut work), delta);
            let mut above = a.clone();
            assert!(!update::<false>(&mut above, delta));
            let mut negative = vec![0; m];
            update::<true>(&mut negative, delta);
            assert_eq!(cyclic_residual(&above, &b, &q, 0, N, &mut work), negative);
        };
        for i in [0, d, N - 1, N, m - 1] {
            let mut delta = vec![0; m];
            delta[i] = 234;
            check(&delta);
        }
        // ±(B^N-1) both disappear if the verifier uses only the cycle.
        let mut alias = vec![0; m];
        alias[..N].fill(NINES);
        check(&alias);
    }
}

#[test]
fn cyclic_residual_shifts_after_the_transform() {
    const N: usize = 32;
    let mut work = [0; 6 * N];
    let base = [radix::BASE - 3; N];
    for m in [N, N + 1, N + 5] {
        let b = vec![radix::BASE - 1; m];
        let mut a = vec![0; m + N];
        radix::school(&mut a, &b, &base);
        for places in [1, 18, 19, 21, 37, 38] {
            let mut q = base.to_vec();
            super::scale(&mut q, places);
            for below in [false, true] {
                let mut x = a.clone();
                let mut delta = vec![1];
                super::scale(&mut delta, places);
                let mut expected = vec![0; m];
                if below {
                    assert!(!update::<true>(&mut x, &[1]));
                    update::<false>(&mut expected, &delta);
                } else {
                    assert!(!update::<false>(&mut x, &[1]));
                    update::<true>(&mut expected, &delta);
                }
                assert_eq!(cyclic_residual(&x, &b, &q, places, N, &mut work), expected);
            }
        }
    }
}

#[test]
fn predicted_scalar_products_match_exact_products() {
    use radix::BASE;

    let mut g = [BASE - 1; 64];
    for word in g.iter_mut().step_by(3) {
        *word = 0;
    }
    for (t, f) in [(8, 1000), (104, 1000), ((1 << 56) - 1, 1), (1 << 56, 1)] {
        let (mut a, mut b) = ([0; 65], [0; 65]);
        radix::school(&mut a, &g, &[t]);
        radix::school(&mut b, &g, &[f]);
        let (a_len, b_len) = (radix::len(&a), radix::len(&b));
        let (a, b) = (&mut a[..a_len], &b[..b_len]);
        assert!(word_equal(a, b, t, f));
        for i in [0, a.len() / 2, a.len() - 1] {
            let word = a[i];
            // Also exercise changes that vanish modulo 2^19.
            for delta in [1, 1 << 19] {
                a[i] = if word < delta {
                    word + delta
                } else {
                    word - delta
                };
                assert!(!word_equal(a, b, t, f));
            }
            a[i] = word;
        }
    }
    // Here 3*b-a differs from a multiple of B by 2^64. A wrapping
    // comparison against that multiple alone would wrongly accept.
    let b = 7_000_000_000_000_000_000u64;
    let a = (3 * u128::from(b) - (1u128 << 64)) as u64;
    assert!(!predicted_word_equal(&[a], &[b], 3, 1));
}
