//! Fixed-size blocks let the compiler vectorize the row loop. A rejected
//! block leaves the destination untouched so a smaller group or the scalar
//! method can locate the first actual error. Fixed64 products instead use
//! the overflow flag to choose the intermediate width for each row.

use super::BatchError;
use crate::{
    ConversionError, Fixed32, Fixed64, Fixed128, Rounding,
    limbs::{Divisor, divide_power},
};

/// A power of ten in a word, or zero outside `0..=18` places. This leaves
/// room to add a divisor to a 63-bit product.
const fn power(places: i32) -> u64 {
    if places >= 0 && places <= 18 {
        10u64.pow(places as u32)
    } else {
        0
    }
}

/// Rounding expressed as an offset ahead of a truncating division.
#[derive(Clone, Copy)]
struct Offset {
    /// Added to positive magnitudes.
    positive: u64,
    /// Added to negative magnitudes.
    negative: u64,
    /// A tie has been rounded away from zero. Undo it for an odd result.
    even: bool,
}

impl Offset {
    /// Divisors above one are even, so half of one is exact. The last mode
    /// depends on the quotient and has no offset.
    const fn new(d: u64, mode: Rounding) -> Option<Self> {
        let mode = match d {
            0 => return None,
            1 => Rounding::Down,
            _ => mode,
        };
        let (positive, negative) = match mode {
            Rounding::HalfEven | Rounding::HalfUp => (d / 2, d / 2),
            Rounding::HalfDown => (d / 2 - 1, d / 2 - 1),
            Rounding::HalfCeiling => (d / 2, d / 2 - 1),
            Rounding::HalfFloor => (d / 2 - 1, d / 2),
            Rounding::Down => (0, 0),
            Rounding::Up => (d - 1, d - 1),
            Rounding::Ceiling => (d - 1, 0),
            Rounding::Floor => (0, d - 1),
            Rounding::ZeroFiveUp => return None,
        };
        Some(Self {
            positive,
            negative,
            even: matches!(mode, Rounding::HalfEven),
        })
    }

    /// Round a magnitude at most 2^63. The caller passes a constant divisor
    /// so that the division becomes a multiplication.
    #[inline(always)]
    const fn divide(self, m: u64, d: u64, negative: bool) -> u64 {
        let n = m + if negative {
            self.negative
        } else {
            self.positive
        };
        let q = n / d;
        q - (self.even && q * d == n) as u64 * (q & 1)
    }

    /// The magnitude of MIN casts back to MIN for a divisor of one.
    #[inline(always)]
    const fn signed(self, p: i64, d: u64) -> i64 {
        let q = self.divide(p.unsigned_abs(), d, p < 0) as i64;
        if p < 0 { q.wrapping_neg() } else { q }
    }

    /// The divisor and its reciprocal are known at compile time. The
    /// product, aligned addend and offset together fit in 128 bits.
    #[inline(always)]
    const fn wide<const OUT: i16>(
        self,
        p: i128,
        divisor: &Divisor<1>,
    ) -> Result<Fixed64<OUT>, ConversionError> {
        let [d] = divisor.power;
        let offset = if p < 0 { self.negative } else { self.positive };
        let n = p.unsigned_abs() + offset as u128;
        let hi = (n >> 64) as u64;
        if hi >= d {
            return Err(ConversionError::Range);
        }
        let ([q], [rem]) = divide_power(([n as u64], [hi]), divisor);
        // The remainder is shifted by the normalization of the divisor.
        // Only zero matters when undoing an odd half-even tie.
        let q = (q - (self.even && rem == 0) as u64 * (q & 1)) as i128;
        Fixed64::narrow(if p < 0 { -q } else { q })
    }
}

/// A power with a precomputed reciprocal, limited to the same cuts as
/// the word path so the offset always fits alongside a signed magnitude.
const fn product_divisor(cut: i32) -> Option<Divisor<1>> {
    if cut >= 0 && cut <= 18 {
        Divisor::power(cut as u32)
    } else {
        None
    }
}

impl<const S: i16> Fixed64<S> {
    /// A signed word multiply checks the width while computing the product.
    /// Only a row that overflows needs the full 128-bit intermediate.
    pub(super) fn mul_rows<const B: i16, const OUT: i16>(
        a: &[Self],
        b: &[Fixed64<B>],
        out: &mut [Fixed64<OUT>],
        mode: Rounding,
    ) -> Result<(), BatchError> {
        let divisor = const { product_divisor(S as i32 + B as i32 - OUT as i32) };
        if let Some(divisor) = divisor
            && let Some(offset) = Offset::new(divisor.power[0], mode)
        {
            rows!(out; a => x, b => y; match x.raw().checked_mul(y.raw()) {
                Some(p) => Ok(Fixed64::from_raw(offset.signed(p, divisor.power[0]))),
                None => offset.wide(i128::from(x.raw()) * i128::from(y.raw()), &divisor),
            })
        } else {
            rows!(out; a => x, b => y; x.checked_mul_to(y, mode))
        }
    }

    /// Fuse a × b + c with one rounding per row.
    ///
    /// # Errors
    ///
    /// Returns a length mismatch or the first scalar error. See [crate::batch].
    pub fn batch_mul_add(
        a: &[Self],
        b: &[Self],
        c: &[Self],
        out: &mut [Self],
        mode: Rounding,
    ) -> Result<(), BatchError> {
        let divisor = const { product_divisor(S as i32) };
        if let Some(divisor) = divisor
            && let Some(offset) = Offset::new(divisor.power[0], mode)
        {
            let [d] = divisor.power;
            rows!(out; a => x, b => y, c => z; {
                // |x*y| <= 2^126 and |z*d| <= 2^63 * 10^18 < 2^123.
                let sum = i128::from(x.raw()) * i128::from(y.raw())
                    + i128::from(z.raw()) * i128::from(d);
                match i64::try_from(sum) {
                    Ok(p) => Ok(Self::from_raw(offset.signed(p, d))),
                    Err(_) => offset.wide(sum, &divisor),
                }
            })
        } else {
            rows!(out; a => x, b => y, c => z; x.checked_mul_add(y, z, mode))
        }
    }

    /// Dropping places cannot overflow, so write each result directly.
    pub(super) fn rescale_rows<const OUT: i16>(
        a: &[Self],
        out: &mut [Fixed64<OUT>],
        mode: Rounding,
    ) -> Result<(), BatchError> {
        let d = const { power(S as i32 - OUT as i32) };
        if let Some(offset) = Offset::new(d, mode) {
            rows!(out; a => x; Ok(Fixed64::from_raw(offset.signed(x.raw(), d))))
        } else if OUT > S {
            blocks!(out; a => x; Self::rescale_block(x, mode); x.checked_rescale(mode))
        } else {
            rows!(out; a => x; x.checked_rescale(mode))
        }
    }
}

/// Products that benefit from checking the whole block.
macro_rules! products {
    ($t:ident, $n:ty) => {
        #[expect(clippy::indexing_slicing, reason = "every array and loop has N rows")]
        impl<const S: i16> $t<S> {
            /// Multiply if every product stays below 2^63 before rounding.
            pub(super) const fn mul_block<const B: i16, const OUT: i16, const N: usize>(
                a: &[Self; N],
                b: &[$t<B>; N],
                mode: Rounding,
            ) -> Option<[$t<OUT>; N]> {
                let d = const { power(S as i32 + B as i32 - OUT as i32) };
                let Some(offset) = Offset::new(d, mode) else {
                    return None;
                };
                // Even MIN × MIN is only 2^62 for i32. The wider rows
                // still need a block bound before casting into one word.
                if <$n>::BITS > 32 && Self::magnitude_bits(a) + $t::magnitude_bits(b) > 63 {
                    return None;
                }
                let mut out = [$t::<OUT>::ZERO; N];
                let (mut lost, mut i) = (false, 0);
                while i < N {
                    // The block bound lets us take the magnitude once per product.
                    let product = a[i].raw() as i64 * b[i].raw() as i64;
                    let negative = product < 0;
                    let q = offset.divide(product.unsigned_abs(), d, negative) as i64;
                    let n = if negative { -q } else { q };
                    lost |= n as $n as i64 != n;
                    out[i] = $t::from_raw(n as $n);
                    i += 1;
                }
                if lost { None } else { Some(out) }
            }
        }
    };
}

products!(Fixed32, i32);
products!(Fixed128, i128);

/// Kernels that change the scale.
macro_rules! scales {
    ($t:ident, $n:ty, $u:ty) => {
        #[expect(clippy::indexing_slicing, reason = "every array and loop has N rows")]
        impl<const S: i16> $t<S> {
            /// Bits that hold every magnitude in the block.
            #[inline(always)]
            const fn magnitude_bits<const N: usize>(a: &[Self; N]) -> u32 {
                let (mut all, mut i) = (0, 0);
                while i < N {
                    all |= a[i].raw().unsigned_abs();
                    i += 1;
                }
                <$u>::BITS - all.leading_zeros()
            }

            /// Round to fewer places, or append zeros that cannot overflow.
            pub(super) const fn rescale_block<const OUT: i16, const N: usize>(
                a: &[Self; N],
                mode: Rounding,
            ) -> Option<[$t<OUT>; N]> {
                let d = const { power(S as i32 - OUT as i32) };
                let factor = const { power(OUT as i32 - S as i32) };
                let mut out = [$t::<OUT>::ZERO; N];
                let mut i = 0;
                if let Some(offset) = Offset::new(d, mode)
                    && (<$n>::BITS <= 64 || Self::magnitude_bits(a) <= 63)
                {
                    while i < N {
                        let x = a[i].raw();
                        // The quotient is no larger than the input. At equal
                        // scales MIN keeps its magnitude, which wraps to MIN.
                        let q = offset.divide(x.unsigned_abs() as u64, d, x < 0) as $n;
                        out[i] = $t::from_raw(if x < 0 { q.wrapping_neg() } else { q });
                        i += 1;
                    }
                } else if factor != 0
                    && Self::magnitude_bits(a) + u64::BITS - factor.leading_zeros() < <$n>::BITS
                {
                    while i < N {
                        out[i] = $t::from_raw(a[i].raw() * factor as $n);
                        i += 1;
                    }
                } else {
                    return None;
                }
                Some(out)
            }
        }
    };
}

scales!(Fixed32, i32, u32);
scales!(Fixed64, i64, u64);
scales!(Fixed128, i128, u128);

/// Kernels that find overflow from the signs. No vector unit adds 128-bit
/// words, so [`Fixed128`] keeps the scalar carry.
macro_rules! sums {
    ($t:ident) => {
        #[expect(clippy::indexing_slicing, reason = "every array and loop has N rows")]
        impl<const S: i16> $t<S> {
            /// Add if no row overflows.
            pub(super) const fn add_block<const N: usize>(
                a: &[Self; N],
                b: &[Self; N],
            ) -> Option<[Self; N]> {
                let mut out = [Self::ZERO; N];
                let (mut overflow, mut i) = (0, 0);
                while i < N {
                    let (x, y) = (a[i].raw(), b[i].raw());
                    let n = x.wrapping_add(y);
                    overflow |= (x ^ n) & (y ^ n);
                    out[i] = Self::from_raw(n);
                    i += 1;
                }
                if overflow < 0 { None } else { Some(out) }
            }

            /// Subtract if no row overflows.
            pub(super) const fn sub_block<const N: usize>(
                a: &[Self; N],
                b: &[Self; N],
            ) -> Option<[Self; N]> {
                let mut out = [Self::ZERO; N];
                let (mut overflow, mut i) = (0, 0);
                while i < N {
                    let (x, y) = (a[i].raw(), b[i].raw());
                    let n = x.wrapping_sub(y);
                    overflow |= (x ^ y) & (x ^ n);
                    out[i] = Self::from_raw(n);
                    i += 1;
                }
                if overflow < 0 { None } else { Some(out) }
            }
        }
    };
}

sums!(Fixed32);
sums!(Fixed64);

impl<const S: i16> Fixed32<S> {
    /// Add every row. Only the total has to fit, not the running sum.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the total does not fit.
    pub fn batch_sum(a: &[Self]) -> Result<Self, ConversionError> {
        let blocks = a.chunks(1 << 24).map(|block| {
            let sum: i64 = block.iter().map(|x| i64::from(x.raw())).sum();
            i128::from(sum)
        });
        Self::narrow(blocks.sum())
    }
}

impl<const S: i16> Fixed64<S> {
    /// Add every row. Only the total has to fit, not the running sum.
    ///
    /// ```
    /// use numkit::Fixed64;
    /// let rows = [Fixed64::<2>::MAX, Fixed64::from_raw(1), Fixed64::from_raw(-1)];
    /// assert_eq!(Fixed64::batch_sum(&rows), Ok(Fixed64::MAX));
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the total does not fit.
    pub fn batch_sum(a: &[Self]) -> Result<Self, ConversionError> {
        // Neither half of a word can overflow its own sum within a block.
        let blocks = a.chunks(1 << 24).map(|block| {
            let (low, high) = block.iter().fold((0u64, 0i64), |(low, high), x| {
                (low + u64::from(x.raw() as u32), high + (x.raw() >> 32))
            });
            i128::from(low) + (i128::from(high) << 32)
        });
        Self::narrow(blocks.sum())
    }
}

impl<const S: i16> Fixed128<S> {
    /// Add every row. Only the total has to fit, not the running sum.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the total does not fit.
    pub fn batch_sum(a: &[Self]) -> Result<Self, ConversionError> {
        let (sum, lost) = a.iter().fold((0i128, false), |(sum, lost), x| {
            let (sum, carry) = sum.overflowing_add(x.raw());
            (sum, lost | carry)
        });
        if !lost {
            return Ok(Self::from_raw(sum));
        }
        // Start over with one more signed word.
        let (low, high) = a.iter().fold((0u128, 0i64), |(low, high), x| {
            let (sum, carry) = low.overflowing_add(x.raw() as u128);
            (sum, high + (x.raw() >> 127) as i64 + i64::from(carry))
        });
        if high == ((low as i128) >> 127) as i64 {
            Ok(Self::from_raw(low as i128))
        } else {
            Err(ConversionError::Range)
        }
    }
}
