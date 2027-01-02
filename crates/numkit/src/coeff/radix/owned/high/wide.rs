//! Lower enclosures for balanced products with a wide rounded result.
#![expect(
    clippy::indexing_slicing,
    reason = "ranges follow the balanced product and its planned workspace"
)]

use alloc::vec::Vec;

#[cfg(has_allocator_api)]
use super::Allocator;
use super::{Coeff, Scratch, column, len};
use crate::{
    coeff::radix::{B, SHIFTS, mul, product, space, split, square, trailing, update},
    limbs::TEN,
};

/// Upper diagonals are cheaper than splitting these small children.
const LEAF: usize = 96;
/// Leave the exact algorithms selected outside the measured band.
const MIN_PRODUCT: usize = 160;
/// Smallest input width for the recursive square.
const MIN_SQUARE: usize = 128;
/// Upper end of the sampled balanced widths, before padding.
const MAX_WIDTH: usize = 768;
/// An error below nB in the retained units should consume less than
/// one percent of even the smallest guard interval.
const GUARD: usize = 24;

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Scratch) {
    /// Certify a leading window before taking the destination buffer.
    #[inline(never)]
    pub(super) fn recursive_high_product<#[cfg(has_allocator_api)] D: Allocator + Clone>(
        &mut self,
        a: &[u64],
        b: &[u64],
        precision: usize,
        destination: impl FnOnce() -> allocated!(D, Vec, u64),
    ) -> Option<(allocated!(D, Coeff), i64, bool)> {
        let n = a.len();
        let square = core::ptr::eq(a, b);
        let minimum = if square { MIN_SQUARE } else { MIN_PRODUCT };
        if n != b.len() || !(minimum..=MAX_WIDTH).contains(&n) {
            return None;
        }

        // The exact product has at least da+db-1 digits. If that would
        // leave too little room for the error bound, multiplying both
        // operands by B brings one more original column into the window.
        let min_cut = (digits(a) + digits(b)).checked_sub(precision + 2)?;
        let pad = min_cut < 19 * (n - 2) + GUARD;
        let width = n + usize::from(pad);
        let cutoff = 19 * (n - 2 - usize::from(pad));
        if min_cut < cutoff + GUARD {
            return None;
        }
        // A product just above a decimal boundary can be known to
        // straddle it before we spend any time on the approximation.
        if straddles(a, b, min_cut + 1) {
            return None;
        }
        let padded = if pad {
            width * if square { 1 } else { 2 }
        } else {
            0
        };
        let need = 2 * width + padded + workspace(width, square);
        let scratch = &mut self.scratch.0;
        if need > scratch.len() {
            scratch.try_reserve_exact(need - scratch.len()).ok()?;
            scratch.resize(need, 0);
        }
        let (out, rest) = scratch[..need].split_at_mut(2 * width);
        let (inputs, work) = rest.split_at_mut(padded);
        let (x, y) = if pad {
            let (x, y) = inputs.split_at_mut(width);
            x[0] = 0;
            x[1..].copy_from_slice(a);
            if square {
                (&*x, &*x)
            } else {
                y[0] = 0;
                y[1..].copy_from_slice(b);
                (&*x, &*y)
            }
        } else {
            (a, b)
        };
        if square {
            write::<true>(out, x, y, work);
        } else {
            write::<false>(out, x, y, work);
        }
        // The highest term alone reaches B^(2*width-2).
        let lower = &out[width - 2..];
        let (cut, mut sticky) = certify(lower, precision, width - 2)?;
        let drop = cut + cutoff;
        if !sticky {
            // A square has twice as many trailing decimal zeros as
            // its operand. For other products, a nonzero units digit
            // is enough to prove a tail. An unknown tail can change
            // rounding or status, so leave it to exact multiplication.
            if square {
                let need = drop.div_ceil(2);
                sticky = trailing(a, need) < need;
            } else if (a[0] % 10 * (b[0] % 10)).is_multiple_of(10) {
                return None;
            } else {
                sticky = true;
            }
        }
        let head = &lower[cut / 19..];
        let mut words = destination();
        if cut.is_multiple_of(19) {
            words.extend_from_slice(head);
        } else {
            words.resize(head.len(), 0);
            SHIFTS[cut % 19].apply(head, &mut words);
        }
        Some((Coeff::pack_reusing(&mut words), drop as i64, sticky))
    }
}

/// Detect operands congruent to -x and -y modulo 10^places, with
/// 0 < x,y < B and x+y < B. Their product has remainder xy at every
/// possible cut (at least 38 digits and at most places). The low-low
/// term (B-x)(B-y) > xy is omitted entirely, so the lower bound must
/// cross that cut. Check the first full word of nines before scanning.
fn straddles(a: &[u64], b: &[u64], places: usize) -> bool {
    let base = B as u64;
    if a[1] != base - 1 || b[1] != base - 1 || a[0] <= base - b[0] {
        return false;
    }
    let full = places / 19;
    let part = places % 19;
    let near = |x: &[u64]| {
        x[2..full].iter().all(|&w| w == base - 1)
            && (part == 0 || (x[full] + 1).is_multiple_of(TEN[part]))
    };
    places <= 19 * a.len() && near(a) && near(b)
}

/// Decimal digits of a nonzero, normalized coefficient.
const fn digits(words: &[u64]) -> usize {
    19 * (words.len() - 1) + 1 + words[words.len() - 1].ilog10() as usize
}

/// Return a cut that leaves at least p+1 explicit digits and whether the
/// lower bound already proves a nonzero tail. Proving a common quotient
/// for the interval also proves the digit count, including at a decade.
fn certify(lower: &[u64], precision: usize, error: usize) -> Option<(usize, bool)> {
    let cut = digits(&lower[..len(lower)]).checked_sub(precision + 1)?;
    // Beyond two words, pin down the quotient after two words first.
    // A further whole-word cut of that same quotient is then exact.
    let (cut, limit, high) = if cut >= 38 {
        (cut / 19 * 19, B, lower[1])
    } else {
        let limit = TEN[cut.checked_sub(19)?];
        (cut, u128::from(limit), lower[1] % limit)
    };
    let remainder = B * u128::from(high) + u128::from(lower[0]);
    // In units B^c, the true error is strictly less than cB, so equality
    // means the upper endpoint is itself the excluded rounding boundary.
    if remainder + error as u128 * B > limit * B {
        return None;
    }
    let sticky = remainder != 0 || lower[..cut / 19].iter().skip(2).any(|&word| word != 0);
    Some((cut, sticky))
}

/// A square has one cross child and can use a smaller exact top block.
const fn top_width(n: usize, square: bool) -> usize {
    let percent = if square { 60 } else { 67 };
    n * percent / 100
}

/// The exact top and the single reusable cross buffer have disjoint lives.
const fn workspace(n: usize, is_square: bool) -> usize {
    if n <= LEAF {
        return 0;
    }
    let top = top_width(n, is_square);
    let low = n - top;
    let exact = if is_square {
        square::workspace(top)
    } else {
        space(top)
    };
    let cross = 2 * low + workspace(low, false);
    if exact > cross { exact } else { cross }
}

/// Write a lower approximation in out[c..], where c = n-2. Its value
/// times B^c is no smaller than the sum of all whole terms with degree
/// at least c. Thus the missing terms cost at most
/// (B-1)^2 Σ(j+1)B^j, j<c. This is strictly less than cB^(c+1)
/// for c > 0 and zero for c = 0.
fn write<const SQUARE: bool>(out: &mut [u64], a: &[u64], b: &[u64], work: &mut [u64]) {
    let n = a.len();
    let c = n - 2;
    if n <= LEAF {
        let mut carry = 0;
        let (words, top) = out[c..].split_at_mut(n + 1);
        for (k, word) in (c..).zip(words) {
            (carry, *word) = if SQUARE {
                square::column(carry, a, k)
            } else {
                column(carry, a, b, k)
            };
        }
        debug_assert!(carry < B);
        top[0] = carry as u64;
        return;
    }

    let k = top_width(n, SQUARE);
    let low = n - k;
    debug_assert!(2 * low <= c);
    let top = &mut out[2 * low..];
    if SQUARE {
        square::write(top, &a[low..], &mut work[..square::workspace(k)]);
    } else {
        product(top, &a[low..], &b[low..], &mut work[..space(k)]);
    }
    // The exact top dominates its included terms even after flooring
    // at c. Outside it, each cross child contributes the terms on or
    // above its own cutoff. Only one pair at degree c lies past each
    // cross child. The low-low block ends below c.
    let (cross, work) = work.split_at_mut(2 * low);
    let out = &mut out[c..];
    wing(out, a, b, k, cross, work);
    if SQUARE {
        // Both ordered wings are identical. Reuse the general product.
        add_wing(out, a, a, k, &cross[low - 2..]);
    } else {
        wing(out, b, a, k, cross, work);
    }
}

/// Recurse on the low words of a and the highest words of b.
fn wing(out: &mut [u64], a: &[u64], b: &[u64], k: usize, cross: &mut [u64], work: &mut [u64]) {
    let low = a.len() - k;
    write::<false>(cross, &a[..low], &b[k..], work);
    add_wing(out, a, b, k, &cross[low - 2..]);
}

/// Add one cross product and the single pair just outside the child.
fn add_wing(out: &mut [u64], a: &[u64], b: &[u64], k: usize, cross: &[u64]) {
    let low = a.len() - k;
    let (hi, lo) = split(mul(a[low - 1], b[k - 1]));
    let carry = update::<false>(out, &[lo, hi]);
    debug_assert!(!carry);
    let carry = update::<false>(out, cross);
    debug_assert!(!carry);
}

#[cfg(test)]
mod tests {
    use alloc::vec;

    use super::{
        LEAF, MAX_WIDTH, MIN_PRODUCT, MIN_SQUARE, Scratch, Vec, certify, workspace, write,
    };
    use crate::{BigUint, coeff::radix::BASE};

    /// Convert a limb slice for comparison with the integer oracle.
    fn integer(words: &[u64]) -> BigUint {
        words
            .iter()
            .rev()
            .fold(BigUint::ZERO, |n, &word| n * BASE + word)
    }

    #[test]
    fn wide_enclosures_on_dirty_workspace() {
        let mut seed = 0xfea3_3c0a_f189_29d7u64;
        for n in [2, 3, LEAF, LEAF + 1, 128, 215, 216, 321, 513, MAX_WIDTH + 1] {
            let scale = BigUint::from(BASE).pow((n - 2) as u32);
            let budget = &scale * BASE * (n - 2) as u64;
            let mut a = vec![0; n];
            let mut b = vec![0; n];
            for pattern in 0..3 {
                for (i, (x, y)) in a.iter_mut().zip(&mut b).enumerate() {
                    seed ^= seed << 13;
                    seed ^= seed >> 7;
                    seed ^= seed << 17;
                    (*x, *y) = match pattern {
                        0 => (BASE - 1, BASE - 1),
                        1 => (seed % BASE, seed.rotate_left(17) % BASE),
                        _ => (u64::from(i == n - 1), u64::from(i == 0 || i == n - 1)),
                    };
                }
                let x = integer(&a);
                for square in [false, true] {
                    let y = if square { x.clone() } else { integer(&b) };
                    let exact = &x * y;
                    let mut out = vec![u64::MAX; 2 * n + 2];
                    let need = workspace(n, square);
                    let mut work = vec![u64::MAX; need + 2];
                    if square {
                        write::<true>(&mut out[1..=2 * n], &a, &a, &mut work[1..=need]);
                    } else {
                        write::<false>(&mut out[1..=2 * n], &a, &b, &mut work[1..=need]);
                    }
                    assert_eq!((out[0], out[2 * n + 1]), (u64::MAX, u64::MAX));
                    assert_eq!((work[0], work[need + 1]), (u64::MAX, u64::MAX));
                    let approx = &out[n - 1..=2 * n];
                    assert!(approx.iter().all(|&word| word < BASE));
                    let approx = integer(approx) * &scale;
                    assert!(approx <= exact, "{n} {square} {pattern}");
                    let error = exact - approx;
                    assert!(
                        error == BigUint::ZERO || error < budget,
                        "{n} {square} {pattern}"
                    );
                }
            }
        }
    }

    #[test]
    fn boundary_retries_skip_the_workspace() {
        let mut a = vec![BASE - 1; 216];
        a[215] = 99_999_999_999;
        let mut b = a.clone();
        b[0] -= 412;
        let mut scratch = Scratch::new();
        for rhs in [&a, &b] {
            assert!(super::straddles(&a, rhs, 4095));
            assert!(scratch.high_product(&a, rhs, 4096, Vec::new).is_none());
            assert!(scratch.scratch.0.is_empty());
        }
        assert!(super::straddles(&a, &b, 4085));
        assert!(!super::straddles(&a, &b, 4105));
        b[215] -= 1;
        assert!(!super::straddles(&a, &b, 4095));
        b[0] = 1;
        assert!(!super::straddles(&a, &b, 4085));
    }

    #[test]
    fn wide_prefix_and_sticky_match_exact_products() {
        let mut scratch = Scratch::new();
        for n in [MIN_SQUARE, MIN_PRODUCT, 216, 320, 512, MAX_WIDTH] {
            // The small leading word forces padding at equal precision.
            for top in [3, BASE / 2] {
                let mut a = vec![123_456_789_816_527_394; n];
                let mut b = vec![712_581_926_351_087_241; n];
                a[n - 1] = top;
                b[n - 1] = top + 1;
                let p = super::digits(&a);
                for (b, minimum) in [(&a, MIN_SQUARE), (&b, MIN_PRODUCT)] {
                    let certificate = scratch.high_product(&a, b, p, Vec::new);
                    if n < minimum {
                        assert!(certificate.is_none());
                        continue;
                    }
                    let Some((q, cut, sticky)) = certificate else {
                        panic!("missing certificate at {n} words and precision {p}");
                    };
                    let div = BigUint::from(10u8).pow(cut as u32);
                    let exact = integer(&a) * integer(b);
                    assert!(q.digits() > p);
                    assert_eq!(integer(q.words(&mut [0; 3])), &exact / &div);
                    assert_eq!(sticky, exact % &div != BigUint::ZERO);
                }
            }
        }
    }

    #[test]
    fn open_error_endpoint_and_unknown_tail() {
        let cut = 24;
        let limit = 10u64.pow((cut - 19) as u32);
        let mut lower = [0, limit - 160, 0, 1];
        let precision = super::digits(&lower) - cut - 1;
        assert_eq!(certify(&lower, precision, 160), Some((cut, true)));
        lower[0] = 1;
        assert_eq!(certify(&lower, precision, 160), None);
        let mut scratch = Scratch::new();
        let n = MIN_PRODUCT;
        let mut a = vec![0; n];
        a[n - 1] = 3;
        let p = super::digits(&a);
        let mut acquired = false;
        let b = a.clone();
        let cert = scratch.high_product(&a, &b, p, || {
            acquired = true;
            Vec::new()
        });
        assert!(cert.is_none());
        assert!(!acquired);
        let square = scratch.high_product(&a, &a, p, Vec::new);
        assert_eq!(square.map(|(_, _, sticky)| sticky), Some(false));
    }
}
