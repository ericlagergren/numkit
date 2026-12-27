//! Simplest round-tripping ratios and directly rounded binary output.

use core::cmp::Ordering;

use super::{Parts, Rational32, Rational64, Rational128, Rational256, Wide, approx, extend};
#[cfg(feature = "alloc")]
use crate::{BigUint, Rational};
use crate::{ConversionError, Rounding, binary};

/// Positive rounding interval. Both endpoint integers have the same binary
/// exponent, and both ties are decided by the target's low significand bit.
struct Midpoints {
    /// Lower midpoint in units of 2^exp.
    lo: u64,
    /// Upper midpoint in units of 2^exp.
    hi: u64,
    /// Shared exponent.
    exp: i32,
    /// True when both neighbors win their midpoint.
    open: bool,
}

impl Midpoints {
    /// Decode nonzero finite magnitude bits. Use quarter-ulp units so the
    /// midpoint below a normal power of two is integral even where spacing
    /// halves. At the smallest normal the subnormal spacing is unchanged.
    const fn new(bits: u64, fraction: u32, bias: i32) -> Self {
        let field = (bits >> fraction) as i32;
        let hidden = 1u64 << fraction;
        let tail = bits & (hidden - 1);
        let m = if field == 0 { tail } else { hidden + tail };
        let e = if field == 0 { 1 } else { field };
        Self {
            lo: 4 * m - if field > 1 && tail == 0 { 1 } else { 2 },
            // The same spacing gives the overflow threshold above MAX.
            hi: 4 * m + 2,
            exp: e - bias - fraction as i32 - 2,
            open: m & 1 != 0,
        }
    }

    /// Exclude intervals too far from one for any bounded ratio. The
    /// endpoint integers have at most 55 bits. The remaining shifts leave
    /// room for both endpoints and their mediant in the 512-bit workspace.
    const fn bounded(self, neg: bool) -> Result<Parts, ConversionError> {
        if self.exp >= 256 || self.exp <= -(256 + 55) {
            return Err(ConversionError::Range);
        }
        let shift = if self.exp > 0 { self.exp as usize } else { 0 };
        let down = if self.exp < 0 { -self.exp as usize } else { 0 };
        let a = extend(self.lo as u128).wrapping_shl(shift);
        let c = extend(self.hi as u128).wrapping_shl(shift);
        let d = Wide::ONE.wrapping_shl(down);
        let (n, d) = approx::interval(a, d, c, d, self.open, self.open);
        Ok(Parts { neg, n, d })
    }
}

/// Share the floating-point boundary checks across both storage policies.
macro_rules! conversions {
    ($($qual:tt)*) => {
        /// Decode an exact binary16 or bfloat16 fraction. Both zeros give zero.
        ///
        /// # Errors
        ///
        /// Rejects nonfinite values and fractions outside the component range.
        pub $($qual)* fn from_half_bits(bits: u16, format: crate::HalfFormat) -> Result<Self, ConversionError> {
            Self::from_f32(format.to_f32(bits))
        }

        /// Round directly to the requested 16-bit layout with ties to even.
        pub $($qual)* fn to_half_bits(&self, format: crate::HalfFormat) -> crate::Conversion<u16> {
            let (neg, cut) = self.binary_cut(format.layout());
            binary::signed16(neg, cut.round(neg, Rounding::HalfEven).0)
        }

        /// Round once to 16 bits. The ordering compares the signed result
        /// with the exact fraction. See [`Self::to_f64_round`] for the
        /// signed zero, overflow and rounding conventions.
        pub $($qual)* fn to_half_bits_round(&self, format: crate::HalfFormat, mode: Rounding) -> (u16, Ordering) {
            let (neg, cut) = self.binary_cut(format.layout());
            let (bits, order) = cut.round(neg, mode);
            (binary::signed16(neg, bits).value(), order)
        }

        /// Round directly to binary32. The ordering compares the signed
        /// result with the exact fraction. Equal means exact.
        ///
        /// Ties use the binary significand. [`Rounding::ZeroFiveUp`]
        /// rounds inexact results to an odd significand. See
        /// [`Self::to_f64_round`] for range and signed zero rules.
        pub $($qual)* fn to_f32_round(&self, mode: Rounding) -> (f32, Ordering) {
            let (neg, cut) = self.binary_cut(binary::F32);
            let (bits, order) = cut.round(neg, mode);
            (binary::signed32(neg, bits).value(), order)
        }

        /// Round directly to binary64. [`Ordering::Less`] means the signed
        /// result is below the exact fraction, [`Ordering::Greater`] above
        /// and [`Ordering::Equal`] exact.
        ///
        /// Exact zero gives +0. Underflow preserves the input sign.
        /// The overflow midpoint lies half a final spacing beyond the
        /// largest finite magnitude. Rounding outward there gives infinity.
        /// [`Rounding::ZeroFiveUp`] increments an inexact truncated magnitude
        /// when its low bit is zero, producing an odd significand. This
        /// gives the least subnormal for a smaller nonzero magnitude and
        /// the largest finite value in magnitude at overflow.
        pub $($qual)* fn to_f64_round(&self, mode: Rounding) -> (f64, Ordering) {
            let (neg, cut) = self.binary_cut(binary::F64);
            let (bits, order) = cut.round(neg, mode);
            (binary::signed64(neg, bits).value(), order)
        }

        /// Find the fraction with the smallest denominator that rounds
        /// to `x` under binary32 round-to-nearest, ties-to-even. Break
        /// ties by absolute numerator. Both signed zeros give zero.
        ///
        /// # Errors
        ///
        /// Rejects nonfinite inputs and results outside the component range.
        pub $($qual)* fn from_f32_simplest(x: f32) -> Result<Self, ConversionError> {
            if !x.is_finite() {
                return Err(ConversionError::NonFinite);
            }
            if x == 0.0 {
                return Ok(Self::ZERO);
            }
            let bounds = Midpoints::new(x.abs().to_bits() as u64, 23, 127);
            Self::from_midpoints(bounds, x.is_sign_negative())
        }

        /// Find the fraction with the smallest denominator that rounds
        /// to `x` under binary64 round-to-nearest, ties-to-even. For
        /// example, `0.1_f64` gives 1/10. Break ties by absolute numerator.
        /// Both signed zeros give zero.
        ///
        /// # Errors
        ///
        /// Rejects nonfinite inputs and results outside the component range.
        pub $($qual)* fn from_f64_simplest(x: f64) -> Result<Self, ConversionError> {
            if !x.is_finite() {
                return Err(ConversionError::NonFinite);
            }
            if x == 0.0 {
                return Ok(Self::ZERO);
            }
            let bounds = Midpoints::new(x.abs().to_bits(), 52, 1023);
            Self::from_midpoints(bounds, x.is_sign_negative())
        }
    };
}

/// Only narrow after the exact midpoint search.
macro_rules! bounded {
    ($($ty:ident),+) => {$(
        impl $ty {
            conversions!(const);

            const fn binary_cut(&self, format: binary::Format) -> (bool, binary::BinaryCut) {
                let p = self.parts();
                (p.neg, format.rational_cut(p.n, p.d))
            }

            /// Search the positive interval, restoring the sign before fitting.
            const fn from_midpoints(bounds: Midpoints, neg: bool) -> Result<Self, ConversionError> {
                match bounds.bounded(neg) {
                    Ok(x) => Self::fit(x),
                    Err(e) => Err(e),
                }
            }
        }
    )+};
}
bounded!(Rational32, Rational64, Rational128, Rational256);

#[cfg(feature = "alloc")]
impl Rational {
    conversions!();

    /// Complete the search even at the largest and smallest binary64 values.
    fn from_midpoints(bounds: Midpoints, neg: bool) -> Result<Self, ConversionError> {
        let shift = bounds.exp.max(0) as usize;
        let a = BigUint::from(bounds.lo) << shift;
        let c = BigUint::from(bounds.hi) << shift;
        let d = BigUint::from(1u8) << (-bounds.exp).max(0) as usize;
        let (n, d) = approx::big_interval(a, d.clone(), c, d, bounds.open, bounds.open);
        Ok(Self::reduced(neg, n.into(), d.into()))
    }
}
