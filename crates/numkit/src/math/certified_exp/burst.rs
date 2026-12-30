//! Decimal bit burst. Powers of ten stay implicit in the split tree.
//! See docs/math/certified-exp.md for the enclosure and size arguments.
use alloc::vec::Vec;

use super::{Coeff, Decimal, Small, reconstruct};

/// A truncated positive fraction, with its (possibly tiny) residual.
pub(super) struct Fraction {
    /// Integer numerator of the retained portion.
    head: Coeff,
    /// Implicit denominator 10^places.
    places: usize,
    /// The input exceeds the retained portion by less than 10^-w.
    sticky: bool,
}

/// Use only enough halvings to put the argument below one. Pre-cut x so
/// even a large input with a very distant last digit costs O(w) storage.
pub(super) fn reduce(x: &Decimal, w: usize) -> Option<(Fraction, usize)> {
    let d = usize::try_from(x.adjusted().checked_add(1)?.max(0)).ok()?;
    let k = d.checked_mul(4)?;
    if w == 0 || w > super::Context::MAX_PRECISION || k > 76 {
        return None;
    }
    // Check before cloning, shifting or building the first coefficient.
    // Like coeff::fits this is a probe, not a reservation of all future
    // infallible allocations inside the shared arithmetic backend.
    Vec::<u64>::new()
        .try_reserve_exact(workspace(w)? / 19 + 1)
        .ok()?;
    let shift = x.exp.checked_add(w as i64)?;
    let (mut head, mut sticky) = if shift < 0 {
        let (q, lost, _) = x.coeff.discard(-shift, false);
        (q, lost)
    } else {
        (x.coeff.clone(), false)
    };
    // Multiplication by 5^k and a shift of k places divide by 2^k.
    // If the pre-cut discarded digits, the retained multiple of 10^-w
    // divided by 2^k cannot cross another grid point on restoring them.
    let mut exp = shift.max(0).checked_sub(k as i64)?;
    if k != 0 {
        head = head.mul(&Small(5).pow(k));
    }
    if exp < 0 {
        let (q, lost, _) = head.discard(-exp, false);
        head = q;
        sticky |= lost;
        exp = 0;
    }
    let mut places = w.checked_sub(usize::try_from(exp).ok()?)?;
    places -= head.strip(places);
    Some((
        Fraction {
            head,
            places,
            sticky,
        },
        k,
    ))
}

/// Integer factors for indices a+1 through a+n. Relative to the term at
/// index a, the final term and the sum have common denominator q·10^(en).
struct Split {
    /// Final numerator c^n.
    p: Coeff,
    /// Product of the n indices.
    q: Coeff,
    /// Numerator of the sum excluding the term at a.
    t: Coeff,
}

/// All index additions and shifts are bounded by the root's checked plan.
fn split(c: &Coeff, e: usize, a: usize, n: usize) -> Split {
    if n == 1 {
        return Split {
            p: c.clone(),
            q: Small((a + 1) as u128),
            t: c.clone(),
        };
    }
    let l = n / 2;
    let r = n - l;
    let left = split(c, e, a, l);
    let right = split(c, e, a + l, r);
    let t = left.t.mul(&right.q).scale(e * r).add(&left.p.mul(&right.t));
    Split {
        p: if l == r {
            left.p.square()
        } else {
            left.p.mul(&right.p)
        },
        q: left.q.mul(&right.q),
        t,
    }
}

/// Lower bound on -log10((c/10^e)^n/n!). Each new power of ten
/// in the index range starts another contribution to floor(log10 j).
const fn decay(n: usize, gap: usize) -> u128 {
    let mut units = n as u128 * gap as u128;
    let mut decade = 10u128;
    while decade <= n as u128 {
        units += n as u128 + 1 - decade;
        decade *= 10;
    }
    units
}

/// First sufficient term count, found without floating point or a cap.
fn terms(w: usize, gap: usize) -> Option<usize> {
    let (mut lo, mut hi) = (0, w.checked_add(9)?);
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if decay(mid, gap) >= w as u128 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Some(hi)
}

/// Upper bound on individual coefficient lengths, including the decimal
/// alignment before division. For the first window e*n <= 2*(w+9).
/// Later, with previous end h, e <= 2h and n <= ceil(w/h), so e*n <= 4w.
/// All products of indices fit in n0 * digits(n0), n0 = terms(w,0).
/// Reserve headroom for radix scratch offsets on the target machine.
pub(super) fn workspace(w: usize) -> Option<usize> {
    let n = terms(w, 0)?;
    let q = n.checked_mul(n.ilog10() as usize + 1)?;
    let size = w.checked_mul(5)?.checked_add(q)?.checked_add(20)?;
    (size <= usize::MAX / 16).then_some(size)
}

/// Enclose exp(c·10^-e) in units of 10^-w. After the last included
/// term (at most one unit), every ratio is at most 1/2.
fn chunk(c: &Coeff, e: usize, w: usize, unit: &Coeff) -> Option<(Coeff, Coeff)> {
    let n = terms(w, e.checked_sub(c.digits())?)?;
    let Split { q, t, .. } = split(c, e, 0, n);
    let shift = e * n;
    let dividend = if shift > w {
        t.discard((shift - w) as i64, false).0
    } else {
        t.scale(w - shift)
    };
    // Discarding before division leaves the floor unchanged. One unit
    // covers this floor error and one covers the entire omitted suffix.
    let lo = unit.add(&dividend.div_rem(&q).0);
    let hi = lo.add(&Small(2));
    Some((lo, hi))
}

/// Multiply nonnegative fixed-point bounds in the requested direction.
fn product(a: &Coeff, b: &Coeff, w: usize, up: bool) -> Coeff {
    let (mut q, lost, _) = a.mul(b).discard(w as i64, false);
    if up && lost {
        q.increment();
    }
    q
}

/// Process consecutive decimal windows ending at 2,4,8,... places.
/// Empty windows need no exponential and no table of chunks is kept.
pub(super) fn series(mut x: Fraction, w: usize) -> Option<(Coeff, Coeff)> {
    let unit = Small(1).scale(w);
    let mut pair = None;
    let mut end = 2;
    while x.head != Small(0) {
        end = end.min(x.places);
        let rest = x.places - end;
        let (mut c, _, _) = x.head.discard(rest as i64, false);
        if c != Small(0) {
            x.head = x.head.sub(&c.scale(rest));
            let e = end - c.strip(end);
            let (l, h) = chunk(&c, e, w, &unit)?;
            pair = Some(match pair {
                None => (l, h),
                Some((a, b)) => (product(&a, &l, w, false), product(&b, &h, w, true)),
            });
        }
        end = end.checked_mul(2)?;
    }
    let (lo, mut hi) = pair.unwrap_or_else(|| (unit.clone(), unit));
    // Both the prefix and the full argument are below one. The mean
    // value theorem bounds the change by exp(1) times the residual.
    if x.sticky {
        hi = hi.add(&Small(3));
    }
    Some((lo, hi))
}

/// One attempt, sharing reciprocal and square rounding with the control.
pub(super) fn bounds(x: &Decimal, w: usize, negative: bool) -> Option<(Decimal, Decimal)> {
    let (a, k) = reduce(x, w)?;
    reconstruct(series(a, w)?, w, k, negative)
}

#[cfg(test)]
mod tests {
    use super::{decay, terms, workspace};

    #[test]
    fn sizes_and_cutoffs() -> Result<(), &'static str> {
        assert_eq!(workspace(usize::MAX), None);
        assert_eq!(workspace(usize::MAX / 16), None);
        assert!(workspace(1_000_000).is_some());
        for w in [
            1,
            9,
            10,
            99,
            1024,
            100_000,
            1_000_000,
            u32::MAX as usize / 16,
        ] {
            for gap in [0, 1, 2, 19, w / 2, w - 1] {
                let n = terms(w, gap).ok_or("missing cutoff")?;
                assert!(decay(n, gap) >= w as u128);
                assert!(decay(n - 1, gap) < w as u128);
            }
        }
        Ok(())
    }
}
