//! Certified leading products in radix 10^19.
#![expect(
    clippy::indexing_slicing,
    reason = "guards, prefixes and diagonals are bounded by the selected widths"
)]

use alloc::vec::Vec;

#[cfg(has_allocator_api)]
use super::Allocator;
use super::{Coeff, SHIFTS, Scratch, len};
use crate::coeff::radix::{B, BASE, column_split, mul, square};

mod wide;

mod difference;

/// Above this output width, a recursive prefix product better bounds the work.
pub(super) const DIAGONAL_LIMIT: usize = 64;
/// At smaller widths the extra doubling and center checks cost more
/// than the handful of duplicate products they avoid.
const SQUARE_MIN: usize = 12;

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Scratch) {
    /// Return the exact leading coefficient, the number of omitted decimal
    /// digits and whether any of those digits are nonzero. Leave at least
    /// one explicit guard digit for the single, contextual rounding step.
    #[inline]
    pub(crate) fn high_product<#[cfg(has_allocator_api)] D: Allocator + Clone>(
        &mut self,
        a: &[u64],
        b: &[u64],
        precision: usize,
        destination: impl FnOnce() -> allocated!(D, Vec, u64),
    ) -> Option<(allocated!(D, Coeff), i64, bool)> {
        let longer = a.len().max(b.len());
        if precision == 34
            && longer >= 4
            && let Some((q, drop, sticky)) = crate::coeff::prefix::product_guard(a, b)
        {
            return Some((Coeff::Small(q), drop, sticky));
        }
        let shorter = a.len().min(b.len());
        let h = precision.div_ceil(19);
        if longer < 12 || longer < h || longer + shorter < h + 8 {
            return None;
        }

        // Nonzero inputs have a product of at least B^(n+m-2), so
        // removing n+m-h-2 words leaves a coefficient of at least B^h.
        let first = longer + shorter - h - 4;
        let drop = 19 * (first as i64 + 2);
        if h > DIAGONAL_LIMIT {
            let keep = h + 3;
            if longer / 2 < keep {
                return self.recursive_high_product(a, b, precision, destination);
            }
            let (low_a, a) = a.split_at(a.len().saturating_sub(keep));
            let (low_b, b) = b.split_at(b.len().saturating_sub(keep));
            self.temp_product(a, b);
            let t = a.len().min(b.len());

            // The rescaled factors are a+alpha and b+beta, with both
            // tails in [0, 1). Their product differs from ab by a
            // nonnegative amount below 2 B^t. If only one tail was omitted,
            // its opposite factor has at most t words. If both were omitted,
            // both have t. Two spare units in word t exclude a carry into t+1.
            if self.temp[t] > BASE - 3
                && !prefix_guard_fits(&self.temp[..=t], a, b, !low_a.is_empty(), !low_b.is_empty())
            {
                return None;
            }
            let sticky = self.temp[..=t]
                .iter()
                .chain(low_a)
                .chain(low_b)
                .any(|&word| word != 0);
            let mut words = destination();
            words.extend_from_slice(&self.temp[t + 1..]);
            return Some((Coeff::pack_reusing(&mut words), drop, sticky));
        }

        // A narrow row product is cheap. Only clip it when substantially
        // less of the longer operand is needed.
        if shorter <= 3 && longer < 2 * (h + 4) {
            return None;
        }
        if h >= SQUARE_MIN && core::ptr::eq(a, b) {
            diagonal_product(a, b, precision, h, first, destination, |carry, a, _, k| {
                square::column(carry, a, k)
            })
        } else {
            diagonal_product(a, b, precision, h, first, destination, column)
        }
    }
}

/// Certify the leading columns using either the product or the square kernel.
#[inline]
fn diagonal_product<#[cfg(has_allocator_api)] D: Allocator + Clone>(
    a: &[u64],
    b: &[u64],
    precision: usize,
    h: usize,
    first: usize,
    destination: impl FnOnce() -> allocated!(D, Vec, u64),
    column: impl Fn(u128, &[u64], &[u64], usize) -> (u128, u64),
) -> Option<(allocated!(D, Coeff), i64, bool)> {
    let (carry, low) = column(0, a, b, first);
    let (carry, high) = column(carry, a, b, first + 1);

    // The missing part of XY/B^first is less than shorter * (B-1),
    // by the geometric sum of the omitted column weights. Usually
    // the high guard alone suffices to rule out an incoming carry.
    let shorter = a.len().min(b.len());
    if high >= BASE - shorter as u64 {
        // The omitted column at first-r has at most h+r+3 terms.
        // Bound the two endpoint terms by the leading input words times
        // B-1, with missing words treated as zero. The other terms cost
        // at most (B-1)^2 each. Summing with weights B^-r for r >= 1
        // gives this strict bound. It fits below B^2 since h <= 64.
        let bound =
            (h as u128 + 2) * (B - 1) + u128::from(a[a.len() - 1]) + u128::from(b[b.len() - 1]) + 1;
        let guard = u128::from(high) * B + u128::from(low);
        if guard > B * B - bound && guard >= B * B - split_carry_bound(a, b, first) {
            return None;
        }
    }

    // With zero guards, a tail remains only if the lowest nonzero
    // cross term belongs to an omitted column.
    let sticky = low != 0 || high != 0 || first_nonzero(a) + first_nonzero(b) < first;
    let start = first + 2;
    let drop = 19 * start as i64;
    if precision < 38 {
        // At most four words including one possible leading zero.
        // Reduce to p+1 digits before packing so the guard also fits inline.
        let mut buf = [0; 4];
        let words = &mut buf[..h + 2];
        upper_columns(words, a, b, start, carry, column);
        let (q, extra, tail) = inline_guard(words, precision + 1);
        return Some((Coeff::Small(q), drop + extra as i64, sticky || tail));
    }
    let mut words = destination();
    words.resize(h + 2, 0);
    upper_columns(&mut words, a, b, start, carry, column);
    Some((Coeff::pack_reusing(&mut words), drop, sticky))
}

/// Bound the integer carry from columns below `first`.
fn split_carry_bound(a: &[u64], b: &[u64], first: usize) -> u128 {
    // Split the factors at i and j with i + j = first, keeping roughly
    // equal numbers of leading words where the operand lengths allow it.
    let keep = a.len() + b.len() - first;
    let keep_a = (keep / 2).clamp(keep.saturating_sub(b.len()), a.len());
    let i = a.len() - keep_a;
    let j = first - i;

    // In units of B^first, the product of the two low parts is less than
    // one, and all high-by-high terms are already included. For a word
    // a[r] with i <= r < first, the omitted part of its row contains only
    // the low first-r words of b and contributes at most a[r]. The same
    // holds for b's high words. Taking the floor removes the extra unit
    // from the two low parts. At most `keep` (h + 4 <= 68) words are summed.
    a[i..a.len().min(first)]
        .iter()
        .chain(&b[j..b.len().min(first)])
        .map(|&word| u128::from(word))
        .sum()
}

/// Check the open upper endpoint of the scaled prefix product.
fn prefix_guard_fits(
    guards: &[u64],
    a: &[u64],
    b: &[u64],
    omitted_a: bool,
    omitted_b: bool,
) -> bool {
    // At least one factor was clipped. A clipped factor lies in [a, a+1)
    // or [b, b+1), and an unclipped factor equals its prefix. Thus the
    // increase is strictly below omitted_a*b + omitted_b*a + omitted_a*omitted_b.
    // If the open endpoint lands on the next B^(t+1) boundary, the exact
    // product still lies below it.
    let add_a = if omitted_b { a } else { &[] };
    let add_b = if omitted_a { b } else { &[] };
    let mut carry = u128::from(omitted_a && omitted_b);
    let mut zero = true;
    for (i, &word) in guards.iter().enumerate() {
        let sum = carry
            + u128::from(word)
            + u128::from(add_a.get(i).copied().unwrap_or(0))
            + u128::from(add_b.get(i).copied().unwrap_or(0));
        carry = sum / B;
        zero &= sum % B == 0;
    }
    carry == 0 || (carry == 1 && zero)
}

/// Add the products whose indices sum to k to the carry from column k-1.
#[inline]
fn column(carry: u128, a: &[u64], b: &[u64], k: usize) -> (u128, u64) {
    let start = (k + 1).saturating_sub(b.len());
    let end = a.len().min(k + 1);
    let left = &a[start..end];
    let right = &b[k + 1 - end..k + 1 - start];
    let mut low = carry;
    let mut wraps = 0;
    for (&x, &y) in left.iter().zip(right.iter().rev()) {
        let (sum, over) = low.overflowing_add(mul(x, y));
        low = sum;
        wraps += u64::from(over);
    }
    column_split(wraps, low)
}

/// Write the columns above the guards, including their final carry.
fn upper_columns(
    out: &mut [u64],
    a: &[u64],
    b: &[u64],
    start: usize,
    mut carry: u128,
    column: impl Fn(u128, &[u64], &[u64], usize) -> (u128, u64),
) {
    let (columns, top) = out.split_at_mut(out.len() - 1);
    for (k, word) in (start..).zip(columns) {
        (carry, *word) = column(carry, a, b, k);
    }
    debug_assert!(carry < u128::from(BASE));
    top[0] = carry as u64;
}

/// Inputs are nonzero with a nonzero most significant word.
fn first_nonzero(words: &[u64]) -> usize {
    words.iter().take_while(|&&word| word == 0).count()
}

/// Keep up to 38 leading digits, including the explicit guard digit.
fn inline_guard(words: &[u64], keep: usize) -> (u128, usize, bool) {
    let words = &words[..len(words)];
    let digits = 19 * (words.len() - 1) + 1 + words[words.len() - 1].ilog10() as usize;
    let drop = digits - keep;
    let (low, head) = words.split_at(drop / 19);
    let mut sticky = low.iter().any(|&word| word != 0);
    let mut shifted = [0; 3];
    let head = if drop.is_multiple_of(19) {
        head
    } else {
        // With at most 38 kept digits and at most 18 digits still to
        // discard, the head occupies no more than three words.
        let out = &mut shifted[..head.len()];
        sticky |= SHIFTS[drop % 19].apply(head, out) != 0;
        out
    };
    let q = head
        .iter()
        .rev()
        .fold(0, |q, &word| q * B + u128::from(word));
    (q, drop, sticky)
}

#[cfg(test)]
mod tests {
    //! Compare certificates to an independent integer product.

    use core::cmp::Ordering;

    use super::{BASE, Scratch};
    use crate::BigUint;

    /// Convert decimal words to the independent integer representation.
    fn integer(words: &[u64]) -> BigUint {
        words
            .iter()
            .rev()
            .fold(BigUint::ZERO, |n, &word| n * BASE + word)
    }

    #[test]
    fn leading_product_certificates() {
        let mut scratch = Scratch::new();
        let mut seed = 0x4601_10db_5e39_1701u64;
        let mut words = |n| {
            (0..n)
                .map(|_| {
                    seed ^= seed << 13;
                    seed ^= seed >> 7;
                    seed ^= seed << 17;
                    1 + seed % (BASE - 1)
                })
                .collect::<Vec<_>>()
        };
        for (n, m, p) in [
            (12, 1, 1),
            (100, 2, 19),
            (13, 15, 37),
            (40, 40, 38),
            (48, 64, 912),
            (64, 64, 1216),
            (140, 143, 1217),
            (150, 27, 1280),
        ] {
            for _ in 0..8 {
                let a = words(n);
                let b = words(m);
                let exact = integer(&a) * integer(&b);
                let certified = scratch.high_product(&a, &b, p, Vec::new);
                assert!(certified.is_some(), "{n} × {m}, p={p}");
                if let Some((q, cut, sticky)) = certified {
                    let divisor = BigUint::from(10u8).pow(cut as u32);
                    assert!(q.digits() > p);
                    assert_eq!(integer(q.words(&mut [0; 3])), &exact / &divisor);
                    assert_eq!(sticky, exact % divisor != BigUint::ZERO);
                }
            }
        }
    }

    #[test]
    fn near_full_guards_certify_products() {
        let full = [BASE - 1; 140];
        let mut partial = full;
        partial[139] = 999_999;
        let mut short = [BASE - 1; 27];
        short[26] = 7;
        let mut below_boundary = partial;
        // Decrement the least significant retained word at precision 1217.
        below_boundary[140 - 68] -= 1;
        let mut narrow = [BASE - 1; 12];
        narrow[7] -= 1;

        // The dense suffixes reach one unit below the diagonal boundary
        // and exactly the open prefix boundary. The rectangular prefix
        // products clip only one factor. The one-word factor forces the
        // diagonal split to keep fewer words on one side.
        let mut scratch = Scratch::new();
        for (a, b, p) in [
            (&full[..], &full[..], 16),
            (&full[..], &full[..], 1217),
            (&partial[..], &partial[..], 16),
            (&partial[..], &partial[..], 38),
            (&partial[..], &partial[..], 1216),
            (&partial[..], &partial[..], 1217),
            (&partial[..], &short[..], 16),
            (&partial[..], &short[..], 1217),
            (&short[..], &partial[..], 1217),
            (&below_boundary[..], &short[..], 1217),
            (&narrow[..], &[7][..], 38),
            (&[7][..], &narrow[..], 38),
        ] {
            let exact = integer(a) * integer(b);
            let (q, cut, sticky) = scratch.high_product(a, b, p, Vec::new).unwrap();
            let unit = BigUint::from(10u8).pow(cut as u32);
            assert!(q.digits() > p);
            assert_eq!(integer(q.words(&mut [0; 3])), &exact / &unit);
            assert_eq!(sticky, exact % unit != BigUint::ZERO);
        }
    }

    #[test]
    fn ambiguous_guards_do_not_acquire_the_destination() {
        // (2 B^139 - 1)(5 B^139 + 3) crosses 10 B^278 from below the cut.
        let mut a = [BASE - 1; 140];
        a[139] = 1;
        let mut b = [0; 140];
        b[139] = 5;
        b[0] = 3;
        let mut scratch = Scratch::new();
        for p in [16, 38, 1217] {
            let mut acquired = false;
            assert!(
                scratch
                    .high_product(&a, &b, p, || {
                        acquired = true;
                        Vec::new()
                    })
                    .is_none(),
                "p={p}"
            );
            assert!(!acquired);
        }
    }

    #[test]
    fn dense_nines_certify_at_the_guard_boundary() {
        let mut a = [BASE - 1; 527];
        a[526] = 999_999; // Exactly 10,000 decimal nines.
        let b = a;
        let exact = integer(&a).pow(2);
        let mut scratch = Scratch::new();
        for p in [16, 37, 38, 1216] {
            for rhs in [&a, &b] {
                let (prefix, drop, sticky) = scratch
                    .high_product(&a, rhs, p, || {
                        assert!(p >= 38, "inline certificates need no destination");
                        Vec::new()
                    })
                    .expect("certified nines");
                let divisor = BigUint::from(10u8).pow(drop as u32);
                assert!(prefix.digits() > p);
                assert_eq!(integer(prefix.words(&mut [0; 3])), &exact / &divisor);
                assert!(sticky);
                assert_ne!(&exact % &divisor, BigUint::ZERO);
            }
        }
    }

    #[test]
    fn flat_guard_straddles_do_not_acquire_the_destination() {
        const N: usize = 140;
        let mut a = [0; N];
        a[N - 1] = BASE / 2;
        let b = [BASE - 1; N];
        let rhs = integer(&b);
        let boundary = BigUint::from(BASE).pow(2 * N as u32) / 2u8;
        let mut scratch = Scratch::new();
        for (low, side) in [(0, Ordering::Less), (1, Ordering::Greater)] {
            a[0] = low;
            assert_eq!((integer(&a) * &rhs).cmp(&boundary), side);
            for p in [16, 38] {
                let mut acquired = false;
                assert!(
                    scratch
                        .high_product(&a, &b, p, || {
                            acquired = true;
                            Vec::new()
                        })
                        .is_none()
                );
                assert!(!acquired);
            }
        }
    }

    #[test]
    fn guard_failures_do_not_acquire_the_destination() {
        // All nines now certify at the open endpoint. Instead, straddle
        // B^135 between the squares of consecutive 68-word prefixes.
        let mut prefix = BigUint::from(BASE).pow(135).sqrt();
        let mut a = [0; 140];
        for word in &mut a[72..] {
            *word = u64::try_from(&prefix % BASE).unwrap();
            prefix /= BASE;
        }
        let mut scratch = Scratch::new();
        let mut acquired = false;
        assert!(
            scratch
                .high_product(&a, &a, 1217, || {
                    acquired = true;
                    Vec::new()
                })
                .is_none()
        );
        assert!(!acquired);
    }

    #[test]
    fn zero_square_guards_preserve_exactness_and_distant_sticky_bits() {
        let mut a = [0; 64];
        a[63] = 4;
        let mut scratch = Scratch::new();
        for p in [16, 38, 760] {
            a[0] = 0;
            let exact = scratch.high_product(&a, &a, p, Vec::new);
            assert_eq!(exact.map(|(_, _, sticky)| sticky), Some(false));
            a[0] = 1;
            let inexact = scratch.high_product(&a, &a, p, Vec::new);
            assert_eq!(inexact.map(|(_, _, sticky)| sticky), Some(true));
        }
    }

    #[test]
    fn zero_guards_preserve_exactness_and_distant_sticky_bits() {
        let mut a = [0; 140];
        a[139] = 4;
        let mut scratch = Scratch::new();
        for p in [16, 1217] {
            a[0] = 0;
            let exact = scratch.high_product(&a, &[1], p, Vec::new);
            assert_eq!(exact.map(|(_, _, sticky)| sticky), Some(false));
            a[0] = 1;
            let inexact = scratch.high_product(&a, &[1], p, Vec::new);
            assert_eq!(inexact.map(|(_, _, sticky)| sticky), Some(true));
        }
    }
}
