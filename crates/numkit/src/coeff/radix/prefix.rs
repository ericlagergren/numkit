//! Leading decimal words for products with a short rounded result.

use super::{B, SHIFTS, Shift, column_split, mul};
use crate::bounded::compact::{POW10, compact_digits};

/// Normalize a positive coefficient to two full decimal words and a fraction.
/// Short coefficients are padded with zeros.
pub(crate) struct Prefix<'a> {
    /// Decimal digits in the original coefficient.
    pub(crate) digits: usize,
    /// First 19 normalized digits.
    pub(crate) high: u64,
    /// Next 19 normalized digits.
    pub(crate) low: u64,
    /// Digits of the third input word that fall below the prefix.
    omitted: u64,
    /// Input words below the third input word, least significant first.
    rest: &'a [u64],
    /// Alignment and reciprocal for the width of the leading input word.
    shift: Shift,
}

impl<'a> Prefix<'a> {
    /// Read the leading words of a canonical nonzero coefficient.
    #[inline]
    pub(crate) fn new(words: &'a [u64]) -> Self {
        let n = words.len();
        let first = words[n - 1];
        debug_assert_ne!(first, 0);
        let digits = compact_digits(u128::from(first));
        let shift = SHIFTS[digits];
        let mut lower = words[..n - 1].iter().rev().copied();
        let second = lower.next().unwrap_or(0);
        let third = lower.next().unwrap_or(0);
        let middle = shift.quotient(second);
        let low = shift.quotient(third);
        Self {
            digits: 19 * (n - 1) + digits,
            high: first * shift.factor + middle,
            low: shift.join(low, second, middle),
            omitted: third - low * shift.divisor,
            rest: &words[..n.saturating_sub(3)],
            shift,
        }
    }

    /// The next 19 digits, including any padding.
    pub(crate) fn next(&self) -> u64 {
        self.omitted * self.shift.factor + self.rest.last().map_or(0, |&x| self.shift.quotient(x))
    }

    /// Any nonzero digits after the two leading words.
    pub(crate) fn has_tail(&self) -> bool {
        self.omitted != 0 || self.rest.iter().any(|&x| x != 0)
    }
}

/// The first two columns of a product of normalized coefficients.
pub(crate) struct ProductPrefix {
    /// The high product plus the carry from the cross products.
    pub(crate) high: u128,
    /// The remainder of the cross products after division by the radix.
    pub(crate) low: u64,
}

impl ProductPrefix {
    /// Form the leading estimate from three partial products.
    #[inline]
    pub(crate) const fn new(x: &Prefix<'_>, y: &Prefix<'_>) -> Self {
        // For X = aB+b+e and Y = cB+d+f with e,f in [0, 1),
        // write XY/B = H*B+r+E, where E = af+ce+(b+e)(d+f)/B.
        // The two cross products sum to less than 2 B² and E < a+c+B.
        let (carry, low) = column_split(0, mul(x.high, y.low) + mul(x.low, y.high));
        Self {
            high: mul(x.high, y.high) + carry,
            low,
        }
    }
}

/// Bound the omitted part E by [correction, correction + 5).
pub(crate) fn correction(x: &Prefix<'_>, y: &Prefix<'_>) -> u128 {
    const _: () = assert!(3 * B * B < u128::MAX);
    // For u=floor(Be) and v=floor(Bf), take floor((av+cu+bd)/B).
    // The floor loses less than one unit. The discarded portions of af
    // and ce cost less than two. The omitted (bf+de+ef)/B costs less
    // than two more since b,d <= B-1 and e,f < 1.
    let (units, _) = column_split(
        0,
        mul(x.high, y.next()) + mul(y.high, x.next()) + mul(x.low, y.low),
    );
    units
}

/// Certify the literal leading 35 digits of a long product.
/// At least one factor has four or more words.
pub(super) fn product_guard(a: &[u64], b: &[u64]) -> Option<(u128, i64, bool)> {
    let x = Prefix::new(a);
    let y = Prefix::new(b);
    let product = ProductPrefix::new(&x, &y);
    let digits = x.digits as i64 + y.digits as i64;
    // Undoing normalization scales XY/B by 10^(digits-57). Each guard
    // cell has width CELL*B in XY/B. The next decade lies on a cell
    // edge, and E < 3B is too small to cross two edges.
    if product.high < POW10[37] {
        guard_cell::<100>(x, y, product, digits - 36)
    } else {
        guard_cell::<1000>(x, y, product, digits - 35)
    }
}

/// The scaled product is (guard + (residue + E)/(CELL*B)) * 10^drop.
#[inline]
fn guard_cell<const CELL: u128>(
    x: Prefix<'_>,
    y: Prefix<'_>,
    product: ProductPrefix,
    mut drop: i64,
) -> Option<(u128, i64, bool)> {
    let mut guard = product.high / CELL;
    let residue = (product.high % CELL) * B + u128::from(product.low);
    let edge = CELL * B;
    let sticky = if residue + u128::from(x.high) + u128::from(y.high) + B <= edge {
        // If the residue vanishes, so must E for an exact guard.
        // Positivity of both high words forces both fractions to vanish,
        // and at least one low word must be zero for bd to vanish.
        residue != 0 || (x.low != 0 && y.low != 0) || x.has_tail() || y.has_tail()
    } else {
        guard += u128::from(refine(&x, &y, residue, edge)?);
        // The initial ambiguity required a positive residue. The retry
        // also proves a strictly positive residue if the guard increases.
        true
    };
    if guard == POW10[35] {
        guard /= 10;
        drop += 1;
    }
    Some((guard, drop, sticky))
}

/// Whether a tighter bound proves the product crossed the next guard edge.
#[cold]
fn refine(x: &Prefix<'_>, y: &Prefix<'_>, residue: u128, edge: u128) -> Option<bool> {
    let lower = residue + correction(x, y);
    if lower > edge {
        Some(true)
    } else if lower + 5 <= edge {
        Some(false)
    } else {
        // The product may be exactly on the edge. Leave its sticky bit
        // and leading digits to the existing fallback.
        None
    }
}

#[cfg(test)]
mod tests {
    use alloc::{vec, vec::Vec};

    use super::{B, Prefix, ProductPrefix, correction, product_guard, refine};
    use crate::{
        BigUint,
        coeff::{Scratch, radix::BASE},
        limbs::TEN,
    };

    /// Pack the input words into an independent integer representation.
    fn integer(words: &[u64]) -> BigUint {
        words
            .iter()
            .rev()
            .fold(BigUint::ZERO, |n, &word| n * BASE + word)
    }

    /// Extract the exact guard, drop and sticky from the full product.
    fn exact_guard(a: &[u64], b: &[u64]) -> (u128, i64, bool) {
        let product = (integer(a) * integer(b)).to_str_radix(10);
        let (head, tail) = product.split_at(35);
        (
            head.bytes().fold(0, |n, d| n * 10 + u128::from(d - b'0')),
            tail.len() as i64,
            tail.bytes().any(|x| x != b'0'),
        )
    }

    #[test]
    fn normalized_prefix_and_retry_word_match_decimal_digits() {
        for width in 1..=19 {
            for len in 1..=5 {
                let mut words = vec![BASE - 21; len];
                words[len - 1] = TEN[width - 1] + 1;
                let prefix = Prefix::new(&words);
                let mut decimal = integer(&words).to_str_radix(10).into_bytes();
                assert_eq!(prefix.digits, decimal.len());
                let tail = decimal
                    .get(38..)
                    .is_some_and(|x| x.iter().any(|&d| d != b'0'));
                assert_eq!(prefix.has_tail(), tail);
                decimal.resize(57, b'0');
                let word = |s: &[u8]| s.iter().fold(0u64, |n, &d| n * 10 + u64::from(d - b'0'));
                assert_eq!(prefix.high, word(&decimal[..19]));
                assert_eq!(prefix.low, word(&decimal[19..38]));
                assert_eq!(prefix.next(), word(&decimal[38..]));
            }
        }
    }

    #[test]
    fn certified_guards_match_exact_products_for_all_leading_width_pairs() {
        let mut seed = 0x9b3e_1b8c_de89_18a2u64;
        let mut words = |len: usize, width: usize| {
            let mut next = || {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                seed
            };
            let mut out = (0..len).map(|_| next() % BASE).collect::<Vec<_>>();
            let lower = TEN[width - 1];
            out[len - 1] = lower + next() % (9 * lower);
            out
        };
        for (n, m) in [(1, 4), (2, 4), (3, 4), (4, 4), (27, 54)] {
            let mut accepted = 0;
            for left in 1..=19 {
                for right in 1..=19 {
                    let a = words(n, left);
                    let b = words(m, right);
                    if let Some(result) = product_guard(&a, &b) {
                        assert_eq!(result, exact_guard(&a, &b), "{n} × {m}, {left} × {right}");
                        accepted += 1;
                    }
                }
            }
            assert!(accepted >= 360, "{n} × {m} accepted {accepted}/361");
        }
    }

    #[test]
    fn certificate_sees_low_products_and_both_kinds_of_omitted_digits() {
        let dist = [0, 0, 0, 1];
        let cases: &[(&[u64], &[u64], bool)] = &[
            (&dist, &[1], false),
            (&[0, 1, 0, 1], &[1], true),
            (&[1, 0, 0, 1], &[1], true),
            // With these low words, the coarse residual vanishes and
            // the omitted low-word product is the only source of sticky.
            (&[0, 0, 500, BASE / 10], &[0, 0, 500, BASE / 10], true),
        ];
        for &(a, b, sticky) in cases {
            let expected = exact_guard(a, b);
            assert_eq!(expected.2, sticky);
            assert_eq!(product_guard(a, b), Some(expected));
            assert_eq!(product_guard(b, a), Some(expected));
        }
    }

    #[test]
    fn retry_certifies_both_sides_of_the_decade() {
        for (a, b, crosses, drop) in [
            (
                [0, 0, 2, BASE / 5],
                [0, 0, BASE - 6, BASE / 2 - 1],
                false,
                116,
            ),
            (
                [0, BASE / 2, 2, BASE / 5],
                [0, 0, BASE - 5, BASE / 2 - 1],
                true,
                117,
            ),
        ] {
            let x = Prefix::new(&a);
            let y = Prefix::new(&b);
            let product = ProductPrefix::new(&x, &y);
            let edge = 100 * B;
            let residue = product.high % 100 * B + u128::from(product.low);
            assert!(residue + u128::from(x.high) + u128::from(y.high) + B > edge);
            assert_eq!(refine(&x, &y, residue, edge), Some(crosses));
            let expected = exact_guard(&a, &b);
            assert_eq!((expected.1, expected.2), (drop, true));
            assert_eq!(product_guard(&a, &b), Some(expected));
        }
    }

    #[test]
    fn retry_leaves_exact_guard_edge_to_fallback() {
        // The coefficients are 2^60 and 5^60, both padded with two zero
        // words. Neither leading estimate can certify a nonzero remainder.
        let a = [0, 0, 1u64 << 60];
        let b = [
            0,
            0,
            2_240_695_953_369_140_625,
            6_173_798_840_354_720_596,
            8673,
        ];
        let x = Prefix::new(&a);
        let y = Prefix::new(&b);
        let product = ProductPrefix::new(&x, &y);
        let residue = product.high % 100 * B + u128::from(product.low);
        assert_eq!(residue + correction(&x, &y), 100 * B);
        assert_eq!(product_guard(&a, &b), None);

        let mut scratch = Scratch::new();
        assert!(scratch.high_product(&a, &b, 34, Vec::new).is_none());
        let (guard, drop, sticky) = scratch.short_product(&a, &b, 35);
        assert!(!sticky);
        assert_eq!((guard, drop as i64, sticky), exact_guard(&a, &b));
    }
}
