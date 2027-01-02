//! High-to-low certification of a short fused product difference.
#![expect(
    clippy::indexing_slicing,
    reason = "the input widths and diagonal budget bound every window"
)]

#[cfg(has_allocator_api)]
use super::Allocator;
use super::{Scratch, column, inline_guard};
use crate::{
    coeff::radix::{SHIFTS, len, split, update},
    traits::number::DecimalRef,
};

/// Maximum number of diagonals when the difference interval excludes zero.
const DIAGONALS: usize = 7;
/// Stop at this depth if the difference interval still contains zero.
const ZERO_CHECK_DEPTH: usize = 5;
/// One word above the first diagonal and one to hold interval endpoint carries.
const WORDS: usize = DIAGONALS + 2;

/// Outcome of comparing the difference interval to a rounding half-cell.
enum HalfCell {
    /// The closed difference interval includes zero.
    ContainsZero,
    /// The interval excludes zero but does not fit inside an open half-cell.
    Inconclusive,
    /// An interior coefficient, its decimal shift, and whether it was reflected.
    Witness(u128, usize, bool),
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Scratch) {
    /// Return a rounding witness for |xy| - |z|, its decimal exponent and
    /// whether the difference is negative in product-sign coordinates.
    /// The witness lies strictly within the difference's precision half-cell
    /// and has the same adjusted exponent. It may have different guard digits.
    pub(crate) fn high_product_difference(
        &self,
        x: &[u64],
        y: &[u64],
        product_exp: i64,
        z: DecimalRef<'_>,
        precision: usize,
    ) -> Option<(u128, i64, bool)> {
        if precision > 34 || x.len().min(y.len()) < 12 {
            return None;
        }
        let first = x.len() + y.len() - 2;
        let top = product_exp.checked_add(i64::try_from(first).ok()?.checked_mul(19)?)?;
        let (&z_top, lower) = z.limbs.split_last()?;
        if z_top == 0 {
            return None;
        }
        let z_digits = i64::try_from(lower.len())
            .ok()?
            .checked_mul(19)?
            .checked_add(i64::from(z_top.ilog10()))?;
        let z_adjusted = z.exp.checked_add(z_digits)?;
        // The exact product lies in [10^top, 10^(top+38)). Attempt
        // cancellation only for addends near its possible leading range.
        if !(-1..38).contains(&z_adjusted.checked_sub(top)?) {
            return None;
        }

        let gap = top.checked_sub(z.exp)?;
        let shift = gap.rem_euclid(19) as usize;
        let index = gap.div_euclid(19);
        let addend_word = |at: i64| {
            // Negative and out-of-range indices read implicit zero digits.
            let word = |at| {
                usize::try_from(at)
                    .ok()
                    .and_then(|i| z.limbs.get(i))
                    .copied()
                    .unwrap_or(0)
            };
            let low = word(at);
            if shift == 0 {
                low
            } else {
                let high = word(at + 1);
                let s = SHIFTS[shift];
                s.join(s.quotient(low), high, s.quotient(high))
            }
        };

        let mut product = [0; WORDS];
        let mut addend = [0; WORDS];
        addend[DIAGONALS] = addend_word(index + 1);
        // At cut f, split the low blocks at a+b=f so that the
        // leading blocks have depth+1 words in total. The omitted
        // low-by-low block contributes less than one cut unit. Each
        // leading word's partial row contributes at most that word.
        // Thus omitted product / B^f is in [0, bound), including +1.
        let mut bound = u128::from(x[x.len() - 1]) + u128::from(y[y.len() - 1]) + 1;
        for depth in 1..=DIAGONALS {
            let start = DIAGONALS - depth;
            let (carry, low) = column(0, x, y, first + 1 - depth);
            let (high, middle) = split(carry);
            product[start] = low;
            let overflow = update::<false>(&mut product[start + 1..], &[middle, high]);
            debug_assert!(!overflow);
            addend[start] = addend_word(index + 1 - depth as i64);
            if depth > 1 {
                let words = if depth.is_multiple_of(2) { y } else { x };
                bound += u128::from(words[words.len() - 1 - depth / 2]);
            }
            if depth >= 3 {
                match half_cell(product, addend, start, bound, precision) {
                    HalfCell::Witness(witness, extra, reverse) => {
                        let exp = top.checked_add(extra as i64 - 19 * (depth as i64 - 1))?;
                        return Some((witness, exp, reverse));
                    }
                    HalfCell::ContainsZero if depth == ZERO_CHECK_DEPTH => return None,
                    HalfCell::ContainsZero | HalfCell::Inconclusive => {}
                }
            }
        }
        None
    }
}

/// Use closed endpoints conservatively. Before reflection, the true signed
/// difference in cut units lies in [P - Z - 1, P - Z + bound], since the
/// omitted addend tail is below one unit and the omitted product is nonnegative.
fn half_cell(
    product: [u64; WORDS],
    addend: [u64; WORDS],
    start: usize,
    bound: u128,
    precision: usize,
) -> HalfCell {
    let reverse = product[start..]
        .iter()
        .rev()
        .cmp(addend[start..].iter().rev())
        .is_lt();
    let (mut lower, subtract) = if reverse {
        (addend, product)
    } else {
        (product, addend)
    };
    let borrow = update::<true>(&mut lower[start..], &subtract[start..]);
    debug_assert!(!borrow);
    let mut upper = lower;
    let (hi, lo) = split(bound);
    let bound = [lo, hi];
    let (below, above): (&[u64], &[u64]) = if reverse {
        (&bound, &[1])
    } else {
        (&[1], &bound)
    };
    if update::<true>(&mut lower[start..], below) {
        return HalfCell::ContainsZero;
    }
    let n = len(&lower[start..]);
    if n == 0 {
        return HalfCell::ContainsZero;
    }
    let top = lower[start + n - 1];
    if 19 * (n - 1) + (top.ilog10() as usize) < precision {
        return HalfCell::Inconclusive;
    }
    let overflow = update::<false>(&mut upper[start..], above);
    debug_assert!(!overflow);
    let (lo, drop, tail) = inline_guard(&lower[start..], precision + 1);
    let (hi, upper_drop, _) = inline_guard(&upper[start..], precision + 1);
    let cell = lo / 5;
    if drop != upper_drop || cell != hi / 5 || (!tail && lo.is_multiple_of(5)) {
        return HalfCell::Inconclusive;
    }
    // Half-cells determine both inexactness and the side of the midpoint.
    // Coarser Etiny units have grid points and midpoints on the same
    // boundaries. An interior witness therefore has the same outcome for
    // every rounding mode, including when the context cuts at Etiny.
    HalfCell::Witness(5 * cell + 2, drop, reverse)
}

#[cfg(test)]
mod tests {
    //! Compare adaptive certificates against independently aligned integer sums.

    use super::Scratch;
    use crate::{BigUint, Context, Decimal, Rounding, Status, traits::number::Operand};

    /// All context rounding modes.
    const MODES: [Rounding; 10] = [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
        Rounding::Down,
        Rounding::Up,
        Rounding::Ceiling,
        Rounding::Floor,
        Rounding::ZeroFiveUp,
    ];

    /// Construct a power of ten in the independent integer representation.
    fn ten(places: usize) -> BigUint {
        BigUint::from(10u8).pow(places as u32)
    }

    /// Dense factors of the same decimal width with different leading words.
    fn aligned_factors(width: usize) -> (BigUint, BigUint) {
        let power = ten(width);
        (&power * 2u8 / 7u8, power * 8u8 / 9u8)
    }

    #[test]
    fn certified_cancellation_matches_an_exact_integer_sum() {
        let mut scratch = Scratch::new();
        let mut out = Decimal::ZERO;
        let mut seed = 0x9704_e30b_6c2a_5f8du64;
        let mut integer = |n| {
            (0..n).fold(BigUint::ZERO, |v, _| {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                v * 1_000_000_000u32 + (seed % 900_000_000 + 100_000_000)
            })
        };
        let mut certificates = 0;
        let mut subnormal_certificates = 0;
        let mut refinements = 0;
        for i in 0..40 {
            let (a, b) = (integer(50 + i % 19), integer(41 + i % 4));
            let product = &a * &b;
            let digits = product.to_str_radix(10).len();
            let p = [1, 16, 19, 20, 34][i % 5];
            // Some columns discard addend digits and some extend the addend
            // with zeros. Compute the exact result at the product's quantum.
            for depth in [1, 20, 34, 47] {
                let scale = ten(digits - depth);
                let prefix = &product / &scale;
                for reverse in [false, true] {
                    let head = &prefix + u8::from(reverse);
                    let z_exact = &head * &scale;
                    let magnitude = if reverse {
                        &z_exact - &product
                    } else {
                        &product - &z_exact
                    };
                    let pad = (i + depth) % 19;
                    let z_coeff = head * ten(pad);
                    let adjusted = [0, -10, -11, -10 - p as i64, 11][i % 5];
                    let e = adjusted + 1 - magnitude.to_str_radix(10).len() as i64;
                    let sign = i.is_multiple_of(2);
                    let x = Decimal::from_parts(sign, a.clone(), e - 17).unwrap();
                    let y = Decimal::from_parts(false, b.clone(), 17).unwrap();
                    let z = Decimal::from_parts(!sign, z_coeff, e + (digits - depth - pad) as i64)
                        .unwrap();
                    let exact = Decimal::from_parts(sign ^ reverse, magnitude, e).unwrap();

                    let (mut x_buf, mut y_buf) = ([0; 5], [0; 5]);
                    let x_words = x.decimal_ref(&mut x_buf).limbs;
                    let y_words = y.decimal_ref(&mut y_buf).limbs;
                    let cert = scratch.high_product_difference(
                        x_words,
                        y_words,
                        e,
                        z.decimal_ref(&mut [0; 5]),
                        p,
                    );
                    certificates += usize::from(cert.is_some());
                    subnormal_certificates += usize::from(cert.is_some() && adjusted < -10);
                    // A three-diagonal candidate never uses a finer grid than this.
                    let initial_grid = e + 19 * (x_words.len() + y_words.len() - 4) as i64;
                    refinements += usize::from(cert.is_some_and(|(_, exp, _)| exp < initial_grid));
                    for mode in MODES {
                        let mut ctx = Context::new(p)
                            .unwrap()
                            .with_exponents(-10, 10)
                            .unwrap()
                            .with_clamp(i.is_multiple_of(2))
                            .with_rounding(mode);
                        ctx.traps = Status::INEXACT | Status::UNDERFLOW | Status::ROUNDED;
                        let mut oracle = ctx;
                        let expected = oracle.round(&exact);
                        ctx.fma_into_with_scratch(&mut out, &x, &y, &z, &mut scratch);
                        assert_eq!(out.total_cmp(&expected), core::cmp::Ordering::Equal);
                        assert_eq!(ctx.status(), oracle.status());
                        assert_eq!(ctx.check(), oracle.check());
                    }
                }
            }
        }
        assert!(certificates > 300 && subnormal_certificates > 110 && refinements > 25);
    }

    #[test]
    fn refined_cancellation_across_leading_word_widths() {
        let mut scratch = Scratch::new();
        let mut out = Decimal::ZERO;
        // The 47-digit cancellations first fit a half-cell at depths 7, 6,
        // and 5, respectively, for either side of the exact product.
        for width in [1008, 1016, 1024] {
            let (a, b) = aligned_factors(width);
            let product = &a * &b;
            let shift = product.to_str_radix(10).len() - 47;
            let scale = ten(shift);
            let prefix = &product / &scale;
            let y = Decimal::from_parts(false, b, 0).unwrap();
            for negative in [false, true] {
                let x = Decimal::from_parts(negative, a.clone(), 0).unwrap();
                for reverse in [false, true] {
                    let head = &prefix + u8::from(reverse);
                    let aligned = &head * &scale;
                    let magnitude = if reverse {
                        aligned - &product
                    } else {
                        &product - aligned
                    };
                    let z = Decimal::from_parts(!negative, head, shift as i64).unwrap();
                    let exact = Decimal::from_parts(negative ^ reverse, magnitude, 0).unwrap();
                    let (coefficient, exponent, reflected) = scratch
                        .high_product_difference(
                            x.decimal_ref(&mut [0; 5]).limbs,
                            y.decimal_ref(&mut [0; 5]).limbs,
                            0,
                            z.decimal_ref(&mut [0; 5]),
                            34,
                        )
                        .unwrap();
                    assert_eq!(reflected, reverse);
                    let witness =
                        Decimal::from_parts(negative ^ reflected, coefficient.into(), exponent)
                            .unwrap();
                    for mode in MODES {
                        let mut ctx = Context::new(34).unwrap().with_rounding(mode);
                        let mut oracle = ctx;
                        let mut certify = ctx;
                        let expected = oracle.round(&exact);
                        let rounded_witness = certify.round(&witness);
                        assert_eq!(
                            rounded_witness.total_cmp(&expected),
                            core::cmp::Ordering::Equal
                        );
                        assert_eq!(certify.status(), oracle.status());
                        ctx.fma_into_with_scratch(&mut out, &x, &y, &z, &mut scratch);
                        assert_eq!(out.total_cmp(&expected), core::cmp::Ordering::Equal);
                        assert_eq!(ctx.status(), oracle.status());
                    }
                }
            }
        }
    }

    #[test]
    fn ambiguous_sign_stops_refinement() {
        let scratch = Scratch::new();
        let (a, b) = aligned_factors(1008);
        let product = &a * &b;
        // Both 60-digit cancellations could be certified at depth seven.
        // Their depth-five intervals still contain zero, as does the exact
        // cancellation's interval, so the adaptive path must fall back.
        let scale = ten(product.to_str_radix(10).len() - 60);
        let prefix = &product / &scale;
        let below = &prefix * &scale;
        let above = (prefix + 1u8) * scale;
        for negative in [false, true] {
            let x = Decimal::from_parts(negative, a.clone(), 0).unwrap();
            let y = Decimal::from_parts(false, b.clone(), 0).unwrap();
            for coefficient in [&below, &product, &above] {
                let z = Decimal::from_parts(!negative, coefficient.clone(), 0).unwrap();
                assert!(
                    scratch
                        .high_product_difference(
                            x.decimal_ref(&mut [0; 5]).limbs,
                            y.decimal_ref(&mut [0; 5]).limbs,
                            0,
                            z.decimal_ref(&mut [0; 5]),
                            34,
                        )
                        .is_none(),
                );
            }
        }
    }

    #[test]
    fn unresolved_exact_results_and_ties_fall_back() {
        // Almost-full words exercise the wrap counter as well as long runs
        // of borrow digits around the candidate rounding boundaries.
        let a = ten(19 * 20 - 1) * 9u8 - 1u8;
        let product = &a * &a;
        let x = Decimal::from_parts(false, a, 0).unwrap();
        let scratch = Scratch::new();
        let mut words = [0; 5];
        let x_ref = x.decimal_ref(&mut words);
        for (residual, certified) in [
            (BigUint::ZERO, false),
            (ten(700) * 120u8, false),
            (ten(700) * 125u8, false),
            (ten(700) * 121u8, true),
            (ten(590) * 121u8, false),
        ] {
            for reverse in [false, true] {
                let z = if reverse {
                    &product + &residual
                } else {
                    &product - &residual
                };
                let z = Decimal::from_parts(true, z, 0).unwrap();
                assert_eq!(
                    scratch
                        .high_product_difference(
                            x_ref.limbs,
                            x_ref.limbs,
                            0,
                            z.decimal_ref(&mut [0; 5]),
                            2
                        )
                        .is_some(),
                    certified,
                );
            }
        }
    }
}
