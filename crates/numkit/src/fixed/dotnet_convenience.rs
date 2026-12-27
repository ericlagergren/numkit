//! Constants and conversions that let application code use
//! [`DotNetDecimal`] like a primitive number.

use super::DotNetDecimal;
use crate::{ConversionError, Rounding, binary, bounded, traits::round::rounded_cut};

impl DotNetDecimal {
    /// Two at scale zero.
    pub const TWO: Self = Self([2, 0, 0, 0]);
    /// Ten at scale zero.
    pub const TEN: Self = Self([10, 0, 0, 0]);
    /// One hundred at scale zero.
    pub const ONE_HUNDRED: Self = Self([100, 0, 0, 0]);

    /// Place a machine word at scale zero.
    pub(crate) const fn integer(neg: bool, n: u64) -> Self {
        Self([n as u32, (n >> 32) as u32, 0, (neg as u32) << 31])
    }

    /// Clear the sign, preserving the scale.
    pub const fn abs(self) -> Self {
        let [low, mid, high, flags] = self.0;
        Self([low, mid, high, flags & !(1 << 31)])
    }

    /// Round an `f64` to a number of significant digits, without trailing
    /// zeros. Fifteen digits recover any short decimal that was stored in
    /// the `f64`, and hide the binary noise of a few operations.
    ///
    /// ```
    /// use numkit::{DotNetDecimal, dec};
    /// assert_eq!(DotNetDecimal::from_f64_digits(0.05 * 0.1, 15)?, dec!(0.005 as DotNetDecimal));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite values, overflow and a count outside `1..=28`.
    pub fn from_f64_digits(x: f64, digits: usize) -> Result<Self, ConversionError> {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if !(1..=28).contains(&digits) {
            return Err(ConversionError::Invalid);
        }
        // Round to the requested precision before enforcing the .NET
        // scale limit. Reduction removes any trailing zeros from a carry.
        let mut v = binary::finite(x);
        let cut = bounded::digits(v.m) - digits as i64;
        if cut > 0 {
            let (m, _) = rounded_cut(v, cut, Rounding::HalfEven);
            v = bounded::Value::new(v.neg, m, v.e + cut);
        }
        Self::fit(v, Some(Rounding::HalfEven))?.reduce()
    }
}
