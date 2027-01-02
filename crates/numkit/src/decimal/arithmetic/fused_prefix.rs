//! Certify rounded sums of products using leading decimal words.

use core::ops::Range;

use crate::{
    Decimal, DecimalUint,
    bounded::compact::{POW10, compact_digits},
    coeff::prefix::{Prefix, ProductPrefix, correction},
};

/// Decimal digits per coefficient word.
const WORD_DIGITS: i64 = 19;
/// Radix widened for arithmetic on the low word.
const BASE: u128 = DecimalUint::RADIX as u128;
/// A 35-digit lower bound needs at least 16 head digits.
pub(super) const MIN_HEAD: u128 = 10_u128.pow(15);

/// The lower bound, in units of the third word. Keep the head unsigned.
struct Split {
    /// The leading two decimal words and any carry.
    head: u128,
    /// The last decimal word, in [0, BASE).
    low: u64,
}

impl Split {
    /// Carry or borrow whole words, accounting for a possible underflow.
    fn with_carry(head: u128, low: i128) -> Option<Self> {
        let radix = BASE as i128;
        Some(Self {
            head: head.checked_add_signed(low.div_euclid(radix))?,
            low: low.rem_euclid(radix) as u64,
        })
    }

    /// Floor the estimate after moving it to a coarser decimal grid.
    fn shift(self, places: i64) -> Option<Self> {
        if places == 0 {
            return Some(self);
        }
        if places >= 3 * WORD_DIGITS {
            return Some(Self { head: 0, low: 0 });
        }
        if places >= WORD_DIGITS {
            // The low word cannot affect the floor once the entire word
            // is discarded. Split the quotient at the radix again.
            let quotient = self.head / POW10.get((places - WORD_DIGITS) as usize)?;
            return Some(Self {
                head: quotient / BASE,
                low: (quotient % BASE) as u64,
            });
        }
        let scale = *POW10.get(places as usize)?;
        let head = self.head / scale;
        // The remaining head digits and the shifted low word occupy
        // disjoint places within the new low word.
        let low = (self.head % scale) * (BASE / scale) + u128::from(self.low) / scale;
        Some(Self {
            head,
            low: low as u64,
        })
    }

    /// Return a synthetic guard when the enclosure lies strictly inside
    /// one half-ulp cell. Its remainder class is then known and nonzero.
    fn guard(self, width: u128, scale: i64, digits: usize) -> Option<(u128, i64)> {
        if self.head == 0 {
            return None;
        }
        let drop = compact_digits(self.head) as i64 - digits as i64;
        let low = u128::from(self.low);
        let (cell, inside) = if drop >= 0 {
            let half_ulp = 5 * POW10.get(drop as usize)?;
            let cell = self.head / half_ulp;
            let offset = self.head - cell * half_ulp;
            // Compare the two-word offset to (half_ulp, 0). Scaling
            // half_ulp by BASE could overflow for low precisions.
            let upper = offset + u128::from(low + width >= BASE);
            (cell, (offset != 0 || low != 0) && upper < half_ulp)
        } else {
            // Append just enough low digits to get the guard.
            if drop < -WORD_DIGITS {
                return None;
            }
            let append = *POW10.get((-drop) as usize)?;
            let unit = BASE / append;
            let prefix = self.head * append + low / unit;
            let offset = (prefix % 5) * unit + low % unit;
            (prefix / 5, offset != 0 && offset + width < 5 * unit)
        };
        inside.then_some((cell * 5, scale + drop))
    }
}

/// Reuse the product's cross-product remainder and read one more word
/// from each operand. The scale arguments are for the 38-digit heads.
#[cold]
pub(super) fn retry_guard(
    [a, b, c]: [&Prefix<'_>; 3],
    product: ProductPrefix,
    px: i64,
    pz: i64,
    product_neg: bool,
    addend_neg: bool,
    normal_exponents: Range<i64>,
) -> Option<(bool, u128, i64)> {
    let scale = px.max(pz);
    let gap = scale - px;
    let p = Split::with_carry(
        product.high,
        i128::from(product.low) + correction(a, b) as i128,
    )?
    .shift(gap)?;
    let z = Split {
        head: u128::from(c.high) * BASE + u128::from(c.low),
        low: c.next(),
    }
    .shift(scale - pz)?;

    // The unshifted product omits less than 5 units. For a positive
    // shift the omitted fraction and the flooring error total less
    // than 2 units. Beyond three words the entire product is below 1.
    // The addend's error is always less than 1, including after a shift.
    let error = if gap == 0 {
        5
    } else if gap < 3 * WORD_DIGITS {
        2
    } else {
        1
    };
    let p_low = i128::from(p.low);
    let z_low = i128::from(z.low);
    // The sum of two unsigned heads and a carry fits u128. For opposite
    // signs, subtract the upper endpoint to obtain the lower magnitude.
    let (neg, head, low) = if product_neg == addend_neg {
        (product_neg, p.head + z.head, p_low + z_low)
    } else if p.head > z.head {
        (product_neg, p.head - z.head, p_low - z_low - 1)
    } else if z.head > p.head {
        (addend_neg, z.head - p.head, z_low - p_low - error)
    } else {
        // Equal heads leave fewer than 35 digits in the magnitude.
        return None;
    };
    let (guard, exp) = Split::with_carry(head, low)?.guard((error + 1) as u128, scale, 35)?;
    // Leave room for a carry at Emax and a full guard digit at Emin.
    normal_exponents
        .contains(&(exp + 34))
        .then_some((neg, guard, exp))
}

/// The factors' normalized prefixes, their product and its scale.
struct Product<'a> {
    /// The two factors, retained for a third-word retry.
    factors: [Prefix<'a>; 2],
    /// Leading product and cross-product remainder.
    leading: ProductPrefix,
    /// Exponent of the leading two words.
    exp: i64,
    /// Sign, including subtraction for the second product.
    neg: bool,
}

impl<'a> Product<'a> {
    /// Read the two normalized factors and form their leading product.
    fn new(x: &'a Decimal, y: &'a Decimal, buffers: &'a mut [[u64; 3]; 2], subtract: bool) -> Self {
        let [a_buf, b_buf] = buffers;
        let a = Prefix::new(x.coeff.words(a_buf));
        let b = Prefix::new(y.coeff.words(b_buf));
        let exp = x.exp + y.exp + (a.digits + b.digits) as i64 - 2 * WORD_DIGITS;
        Self {
            leading: ProductPrefix::new(&a, &b),
            factors: [a, b],
            exp,
            neg: x.neg ^ y.neg ^ subtract,
        }
    }

    /// A lower bound and strict error in units of the aligned two-word grid.
    #[expect(
        clippy::indexing_slicing,
        reason = "the common scale is at least self.exp, and only gaps below 38 index the table"
    )]
    const fn coarse(&self, scale: i64) -> (u128, u128) {
        let gap = scale - self.exp;
        if gap == 0 {
            // The cross-product remainder is below B and the omitted
            // terms are below 3 B in units of the next word.
            (self.leading.high, 4)
        } else if gap < 2 * WORD_DIGITS {
            (self.leading.high / POW10[gap as usize], 2)
        } else {
            // The unrounded normalized product is strictly below B².
            (0, 1)
        }
    }

    /// A lower bound and strict error in units of the aligned third word.
    fn fine(&self, scale: i64) -> Option<(Split, u128)> {
        let [a, b] = &self.factors;
        let bound = Split::with_carry(
            self.leading.high,
            i128::from(self.leading.low) + correction(a, b) as i128,
        )?;
        let gap = scale - self.exp;
        // A positive shift makes the omitted portion less than half a
        // unit and flooring the aligned lower bound costs less than one.
        let error = if gap == 0 {
            5
        } else if gap < 3 * WORD_DIGITS {
            2
        } else {
            1
        };
        Some((bound.shift(gap)?, error))
    }
}

/// Certify a rounded signed pair of products at a normal exponent.
/// Both products have nonzero finite factors. The output is the left
/// edge of a half-ulp cell and must be rounded with sticky set.
pub(super) fn product_pair_guard(
    [a, b, c, d]: [&Decimal; 4],
    subtract: bool,
    precision: usize,
    normal_exponents: Range<i64>,
) -> Option<(bool, u128, i64)> {
    let mut first = [[0; 3]; 2];
    let mut second = [[0; 3]; 2];
    let x = Product::new(a, b, &mut first, false);
    let y = Product::new(c, d, &mut second, subtract);
    let scale = x.exp.max(y.exp);
    let (a, a_error) = x.coarse(scale);
    let (b, b_error) = y.coarse(scale);
    let (neg, low) = if x.neg == y.neg {
        (x.neg, a + b)
    } else if a >= b {
        (x.neg, a.saturating_sub(b + b_error))
    } else {
        (y.neg, b.saturating_sub(a + a_error))
    };
    let width = a_error + b_error;
    if low != 0
        && let Some(drop) = compact_digits(low).checked_sub(precision + 1)
    {
        let exp = scale + drop as i64;
        let cell = 5 * POW10.get(drop)?;
        let quotient = low / cell;
        let offset = low - quotient * cell;
        if offset != 0 && offset + width < cell {
            return normal_exponents
                .contains(&(exp + precision as i64))
                .then_some((neg, quotient * 5, exp));
        }
    }

    // The extra word cannot provide a guard if even the upper
    // magnitude has too few digits after cancellation.
    let minimum = POW10.get(precision.saturating_sub(WORD_DIGITS as usize))?;
    if low + width <= *minimum {
        return None;
    }
    retry_pair(&x, &y, scale, precision, normal_exponents)
}

/// Recompute the enclosure after extending both products by one word.
#[cold]
fn retry_pair(
    x: &Product<'_>,
    y: &Product<'_>,
    scale: i64,
    precision: usize,
    normal_exponents: Range<i64>,
) -> Option<(bool, u128, i64)> {
    let (a, a_error) = x.fine(scale)?;
    let (b, b_error) = y.fine(scale)?;
    let (al, bl) = (i128::from(a.low), i128::from(b.low));
    // An opposite-sign lower bound subtracts the high endpoint of
    // the smaller magnitude. Borrowing across zero rejects the sign.
    let (neg, head, low) = if x.neg == y.neg {
        (x.neg, a.head + b.head, al + bl)
    } else if a.head > b.head {
        (x.neg, a.head - b.head, al - bl - b_error as i128)
    } else if b.head > a.head {
        (y.neg, b.head - a.head, bl - al - a_error as i128)
    } else {
        return None;
    };
    let (guard, exp) =
        Split::with_carry(head, low)?.guard(a_error + b_error, scale, precision + 1)?;
    normal_exponents
        .contains(&(exp + precision as i64))
        .then_some((neg, guard, exp))
}

#[cfg(test)]
mod tests {
    use super::{BASE, MIN_HEAD, Prefix, ProductPrefix, Split, product_pair_guard, retry_guard};
    use crate::{BigUint, Decimal, Operand};

    #[test]
    fn shifts_across_word_boundaries() {
        for (gap, expected) in [
            (18, (70, 329)),
            (19, (7, 32)),
            (20, (0, 7_000_000_000_000_000_003)),
            (38, (0, 7)),
        ] {
            let value = Split {
                head: 7 * BASE + 32,
                low: BASE as u64 - 1,
            };
            assert_eq!(value.shift(gap).map(|v| (v.head, v.low)), Some(expected));
        }
        for (gap, digit) in [(56, 9), (57, 0)] {
            let value = Split {
                head: BASE * BASE - 1,
                low: BASE as u64 - 1,
            };
            assert_eq!(value.shift(gap).map(|v| (v.head, v.low)), Some((0, digit)));
        }
    }

    #[test]
    fn enforces_borrows_and_strict_cell_edges() {
        assert!(Split::with_carry(1, -(BASE as i128) - 1).is_none());
        assert_eq!(
            Split::with_carry(2, -(BASE as i128) - 1).map(|v| (v.head, v.low)),
            Some((0, BASE as u64 - 1))
        );

        let below = Split {
            head: MIN_HEAD - 1,
            low: BASE as u64 - 1,
        };
        assert_eq!(below.guard(1, 20, 35), None);
        for (low, width, accepted) in [(10, 1, false), (11, 1, true), (11, 4, false)] {
            let value = Split {
                head: MIN_HEAD,
                low,
            };
            assert_eq!(
                value.guard(width, 20, 35),
                accepted.then_some((10_u128.pow(34) + 10, 1))
            );
        }
        for (head, low, accepted) in [(49, BASE as u64 - 5, false), (50, 0, false), (51, 7, true)] {
            let value = Split {
                head: 10_u128.pow(35) + head,
                low,
            };
            assert_eq!(
                value.guard(6, 20, 35),
                accepted.then_some((10_u128.pow(34) + 5, 21))
            );
        }
    }

    #[test]
    fn retries_cancellation_in_both_directions() -> Result<(), Box<dyn core::error::Error>> {
        let x: Decimal = "123456789012345678901234567890123456789012345678901234567".parse()?;
        // Each addend differs from its product by
        // 987654321098765432109876543210987654321098765 in magnitude.
        // The first pair shifts the product. The second shares its scale.
        for (factor, below, above) in [
            (
                7,
                "864197523085432097987543209798754320979875432097987543204",
                "864197523087407406629740740662974074066297407406629740734",
            ),
            (
                9,
                "1111111101110123455790012345579001234557900123455790012338",
                "1111111101112098764432209876443220987644322098764432209868",
            ),
        ] {
            let mut x_buf = [0; 5];
            let a = Prefix::new(x.decimal_ref(&mut x_buf).limbs);
            let factor_words = [factor];
            let b = Prefix::new(&factor_words);
            let px = (a.digits + b.digits) as i64 - 38;
            for (addend, neg) in [(below, false), (above, true)] {
                let z: Decimal = addend.parse()?;
                let mut z_buf = [0; 5];
                let c = Prefix::new(z.decimal_ref(&mut z_buf).limbs);
                let pz = c.digits as i64 - 38;
                let retry = |range| {
                    retry_guard(
                        [&a, &b, &c],
                        ProductPrefix::new(&a, &b),
                        px,
                        pz,
                        false,
                        true,
                        range,
                    )
                };
                assert_eq!(
                    retry(44..45),
                    Some((neg, 98_765_432_109_876_543_210_987_654_321_098_765, 10))
                );
                assert_eq!(retry(0..44), None);
                assert_eq!(retry(45..100), None);
            }
        }
        Ok(())
    }

    /// Force the wider cell comparison to resolve a midpoint or defer it.
    #[test]
    fn pair_retry_certifies_both_sides_of_a_one_digit_tie()
    -> Result<(), Box<dyn core::error::Error>> {
        let padding = BigUint::from(10u8).pow(100u32);
        let perturbation = BigUint::from(10u8).pow(60u32);
        let a = Decimal::from_parts(false, 125u8 * &padding, -102)?;
        let middle = 25u8 * padding;
        for (n, want) in [
            (&middle - &perturbation, Some((false, 10, -1))),
            (middle.clone(), None),
            (middle + perturbation, Some((false, 15, -1))),
        ] {
            let b = Decimal::from_parts(false, n, -102)?;
            let inputs = [&a, &Decimal::ONE, &b, &Decimal::ONE];
            assert_eq!(product_pair_guard(inputs, false, 1, -2..2), want);
        }
        Ok(())
    }
}
