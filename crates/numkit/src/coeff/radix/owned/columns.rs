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
    radix::school(&mut b, &a, &[125]);
    assert!(
        scratch
            .column_quotient(&mut out, &a, &b[..3], p, p as i64 + 3, |_, _| false)
            .is_none()
    );
    let (hi, lo) = split(1u128 << 120);
    let saturated = [lo, hi, 1];
    assert!(
        scratch
            .column_quotient(&mut out, &[1], &saturated, p, p as i64 + 39, |_, _| false)
            .is_none()
    );
    assert_eq!(out.capacity(), 0);
    assert_eq!(scratch.scratch.0.capacity(), 0);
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
        if short {
            let dy = 19 * (m - 1) + b[m - 1].ilog10() as usize + 1;
            if shift > 4 * dy as i64 {
                // A saturated low valuation can hide a long exact
                // fraction beyond the prefix, such as 1 / 2^120.
                if b[0].trailing_zeros() >= 19 || b[0].is_multiple_of(TEN[19] >> 19) {
                    return None;
                }
                // At the fallback's high-scale cutoff, look for a short
                // terminating prefix before reserving the full precision.
                // A failed digit here would also fail in the full pass.
                let (mut u, mut d) = ([0; 4], [0; 3]);
                leading_window(a, first, &mut u);
                leading_window(b, 19, &mut d);
                certified_columns(&u, &d, &mut [0; 2], 0, None).ok()?;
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
                if let Some(places) = self.column_exact(out, a, b, skip, places) {
                    return Some(ColumnQuotient::Exact { places });
                }
                None
            }
        };
        let Some(side) = side else {
            out.clear();
            return None;
        };
        let carry = round_columns(out, top, side, increment);
        Some(ColumnQuotient::Rounded { less, carry })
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
        let planned = self.plan(b.len(), out.len(), false);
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
