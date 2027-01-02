//! Exact binary splitting for short rational squares in the central region.

use super::{Coeff, Endpoints, Small};

/// Consecutive ratios of terms, relative to the term before this segment.
struct Split {
    /// Numerator of the last term, `(2c)^n`.
    last: Coeff,
    /// Product of the segment's odd divisors.
    divisors: Coeff,
    /// Numerator of the relative sum over `divisors * 10^(places * n)`.
    sum: Coeff,
}

/// Sum terms starting at `start + 1` with the relative power reset to zero.
fn split(numerator: &Coeff, places: usize, start: usize, count: usize) -> Split {
    if count == 1 {
        return Split {
            last: numerator.clone(),
            divisors: Small((2 * (start + 1) + 1) as u128),
            sum: numerator.clone(),
        };
    }
    let left_count = count / 2;
    let right_count = count - left_count;
    let left = split(numerator, places, start, left_count);
    let right = split(numerator, places, start + left_count, right_count);
    let sum = left
        .sum
        .mul(&right.divisors)
        .scale(places * right_count)
        .add(&left.last.mul(&right.sum));
    let last = if left_count == right_count {
        left.last.square()
    } else {
        left.last.mul(&right.last)
    };
    Split {
        last,
        divisors: left.divisors.mul(&right.divisors),
        sum,
    }
}

/// Sum the lower decade bounds on factors of `n!`. When `odd` is
/// true, count the digits of the factors `3, 5, ..., 2n+1` instead.
const fn decades(n: usize, odd: bool) -> u128 {
    let n = n as u128;
    let mut power = 10;
    let mut sum = if odd { n } else { 0 };
    loop {
        let start = if odd { power / 2 } else { power };
        if start > n {
            return sum;
        }
        sum += n + 1 - start;
        power *= 10;
    }
}

/// Number of nonconstant terms to retain. The first omitted index
/// `m` is at least two and has `m! >= 10^w`.
fn terms(w: usize) -> Option<usize> {
    let (mut lo, mut hi) = (1, w.checked_add(9)?);
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if decades(mid, false) >= w as u128 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Some(hi - 1)
}

/// Enclose the central series on the w-place grid, using only short,
/// exactly representable squares. The fallback handles other arguments.
pub(super) fn series(z: &Endpoints, w: usize) -> Option<Endpoints> {
    if w < 1024 || z.0 != z.1 {
        return None;
    }
    let mut places = 16;
    let (mut square, lost, _) = z.0.discard((w - places) as i64, false);
    if lost || square > Small(1).scale(places) {
        return None;
    }
    if square == Small(0) {
        let unit = Small(1).scale(w);
        return Some((unit.clone(), unit));
    }
    places -= square.strip(places);
    let n = terms(w)?;
    let shift = places.checked_mul(n)?;
    // Every relative sum is below exp(1) - 1 < 2. Account for the
    // common denominator and final decimal alignment before division.
    let divisors = usize::try_from(decades(n, true)).ok()?;
    let width = divisors.checked_add(shift.max(w))?.checked_add(2)?;
    if width > w.checked_mul(3)?.checked_add(16)? || !crate::coeff::fits(width as u64) {
        return None;
    }
    let numerator = square.add(&square);
    let Split { divisors, sum, .. } = split(&numerator, places, 0, n);
    let scaled = if shift > w {
        sum.discard(i64::try_from(shift - w).ok()?, false).0
    } else {
        sum.scale(w - shift)
    };
    // The selected factorial cutoff makes the tail at most one unit.
    // A further unit covers the floor of the exact truncated sum.
    let lo = Small(1).scale(w).add(&scaled.div_rem(&divisors).0);
    let hi = lo.add(&Small(2));
    Some((lo, hi))
}

#[cfg(test)]
mod tests {
    use super::{Small, decades, series, terms};
    use crate::math::certified_exp::gaussian::series_recurrence;

    #[test]
    /// The first omitted index is minimal for the decade bound.
    fn factorial_cutoff() -> Result<(), &'static str> {
        for w in [1, 2, 9, 10, 100, 1000, 1_000_000] {
            let n = terms(w).ok_or("series cutoff did not fit")?;
            assert!(n >= 1);
            assert!(decades(n, false) < w as u128);
            assert!(decades(n + 1, false) >= w as u128);
        }
        assert_eq!(terms(usize::MAX), None);
        Ok(())
    }

    #[test]
    /// The split encloses short squares and defers ineligible inputs.
    fn short_square_and_dense_fallback() -> Result<(), &'static str> {
        let w = 1024;
        let z = Small(49).scale(w - 2);
        let pair = (z.clone(), z);
        let (lo, hi) = series(&pair, w).ok_or("short square did not split")?;
        let (control_lo, control_hi) =
            series_recurrence(&pair, w).ok_or("series recurrence did not converge")?;
        assert!(control_lo <= lo && hi <= control_hi);
        assert_eq!(hi.sub(&lo), Small(2));

        let z = pair.0.add(&Small(1));
        assert!(series(&(z.clone(), z), w).is_none());
        assert!(series(&(pair.0, pair.1.add(&Small(1))), w).is_none());
        // Sixteen significant places need more than three grid widths.
        let z = Small(1_234_567_890_123_457).scale(w - 16);
        assert!(series(&(z.clone(), z), w).is_none());
        Ok(())
    }

    #[test]
    /// A zero square leaves only the constant term.
    fn zero_square_is_exact() {
        let one = Small(1).scale(1024);
        let pair = series(&(Small(0), Small(0)), 1024);
        assert_eq!(pair, Some((one.clone(), one)));
    }
}
