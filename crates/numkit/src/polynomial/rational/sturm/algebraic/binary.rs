//! Direct binary rounding of an isolated real root.

use core::cmp::Ordering;

use super::AlgebraicReal;
use crate::{Conversion, HalfFormat, Rational, Rounding, binary};

impl AlgebraicReal {
    /// Determine the sign, then compare the magnitude with dyadics
    /// in the destination layout. The largest comparison components
    /// are 1,076 bits (the denominator at half the least binary64
    /// subnormal), within the input bound for rational comparisons.
    fn binary_cut(&self, format: binary::Format) -> (bool, binary::BinaryCut) {
        let neg = self.compare_at(&Rational::ZERO).is_lt();
        let cut = format.compare_cut(|x| {
            if neg {
                self.compare_at(&-x).reverse()
            } else {
                self.compare_at(&x)
            }
        });
        (neg, cut)
    }

    /// Round directly to binary16 or bfloat16 with ties to even.
    pub fn to_half_bits(&self, format: HalfFormat) -> Conversion<u16> {
        let (neg, cut) = self.binary_cut(format.layout());
        binary::signed16(neg, cut.round(neg, Rounding::HalfEven).0)
    }

    /// Round directly to the chosen 16-bit format. The ordering compares
    /// the signed result with the exact root. See [`Self::to_f64_round`].
    pub fn to_half_bits_round(&self, format: HalfFormat, mode: Rounding) -> (u16, Ordering) {
        let (neg, cut) = self.binary_cut(format.layout());
        let (bits, order) = cut.round(neg, mode);
        (binary::signed16(neg, bits).value(), order)
    }

    /// Round directly to binary32 with ties to even.
    pub fn to_f32(&self) -> Conversion<f32> {
        let (neg, cut) = self.binary_cut(binary::F32);
        binary::signed32(neg, cut.round(neg, Rounding::HalfEven).0)
    }

    /// Round directly to binary32. The ordering compares the signed
    /// result with the exact root. See [`Self::to_f64_round`].
    pub fn to_f32_round(&self, mode: Rounding) -> (f32, Ordering) {
        let (neg, cut) = self.binary_cut(binary::F32);
        let (bits, order) = cut.round(neg, mode);
        (binary::signed32(neg, bits).value(), order)
    }

    /// Round directly to binary64 with ties to even.
    pub fn to_f64(&self) -> Conversion<f64> {
        let (neg, cut) = self.binary_cut(binary::F64);
        binary::signed64(neg, cut.round(neg, Rounding::HalfEven).0)
    }

    /// Round to binary64, comparing the signed result with the exact
    /// root. [`Ordering::Less`] means below the root, [`Ordering::Greater`]
    /// above and [`Ordering::Equal`] exact. The isolating bounds do not
    /// change.
    ///
    /// Exact zero gives +0. Underflow preserves sign. The overflow
    /// midpoint is half a final spacing beyond the largest finite
    /// magnitude. Rounding outward gives infinity. As for
    /// [`Rational::to_f64_round`], [`Rounding::ZeroFiveUp`] makes
    /// inexact significands odd.
    ///
    /// ```
    /// use core::cmp::Ordering;
    /// use numkit::{AlgebraicReal, Rational as Q, RationalPolynomial as P, Rounding};
    /// let p = P::new([1, 0, -2].map(Q::from_integer));
    /// let x = AlgebraicReal::new(p, Q::ONE..=Q::from_integer(2))?;
    /// let (lo, a) = x.to_f64_round(Rounding::Floor);
    /// let (hi, b) = x.to_f64_round(Rounding::Ceiling);
    /// assert_eq!((a, b), (Ordering::Less, Ordering::Greater));
    /// assert_eq!(lo.next_up(), hi);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn to_f64_round(&self, mode: Rounding) -> (f64, Ordering) {
        let (neg, cut) = self.binary_cut(binary::F64);
        let (bits, order) = cut.round(neg, mode);
        (binary::signed64(neg, bits).value(), order)
    }
}
