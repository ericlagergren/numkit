//! Exact plain notation bounded by the caller's output storage.

use crate::{Context, ConversionError, Decimal, Rounding};

impl Decimal {
    /// Round to `places` fractional digits and write fixed-point notation.
    /// The output slice sets the byte budget, including sign and point.
    /// Padding is written directly, without expanding the coefficient.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for special values or
    /// [`ConversionError::Range`] if the result does not fit the buffer.
    /// On error the buffer is unchanged.
    pub fn write_fixed<'a>(
        &self,
        places: usize,
        mode: Rounding,
        out: &'a mut [u8],
    ) -> Result<&'a str, ConversionError> {
        use ConversionError::Range;
        if !self.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if places >= out.len() {
            return Err(Range);
        }
        let rounded;
        let x = if self.exp < -(places as i64) {
            rounded = Context::UNLIMITED
                .with_rounding(mode)
                .quantize(self, places as i64);
            if !rounded.is_finite() {
                return Err(Range);
            }
            &rounded
        } else {
            self
        };
        let len = x.plain_len()?;
        let present = usize::try_from(-x.exp).unwrap_or(0);
        let point = places != 0 && present == 0;
        let end = len
            .checked_add(places - present + usize::from(point))
            .ok_or(Range)?;
        let text = out.get_mut(..end).ok_or(Range)?;
        x.write_plain(text)?;
        let padding = text.get_mut(len..).ok_or(Range)?;
        padding.fill(b'0');
        if point {
            *padding.first_mut().ok_or(Range)? = b'.';
        }
        core::str::from_utf8(text).map_err(|_| ConversionError::Invalid)
    }

    /// Number of bytes for [`Self::write_plain`], including a minus sign
    /// and decimal point when present. Runs in constant time without
    /// expanding the coefficient or exponent. Check this length against
    /// an application limit before allocating storage.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for NaNs and infinities and
    /// [`ConversionError::Range`] if the length cannot fit a byte slice
    /// on this target.
    pub const fn plain_len(&self) -> Result<usize, ConversionError> {
        if !self.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        // Compute before narrowing to usize. A valid exponent can exceed
        // the address space on 32-bit targets.
        let digits = self.precision() as u128;
        let places = self.exp.unsigned_abs() as u128;
        let size = if self.exp < 0 {
            // The integer part always has at least one digit.
            if places >= digits {
                places + 2
            } else {
                digits + 1
            }
        } else if self.is_zero() {
            1
        } else {
            digits + places
        };
        let total = size + self.neg as u128;
        if total > isize::MAX as u128 {
            return Err(ConversionError::Range);
        }
        Ok(total as usize)
    }

    /// Write a finite decimal exactly without exponent notation, rounding
    /// or allocation. Return the written prefix and leave the rest of
    /// `out` untouched. A negative exponent preserves the fractional scale,
    /// including trailing zeros. A positive exponent expands into integer
    /// zeros, so parsing the result can change the exponent. Zero keeps
    /// its sign and a nonnegative exponent produces `0` or `-0`.
    ///
    /// ```
    /// use numkit::Decimal;
    /// let value: Decimal = "-1.20e-8".parse()?;
    /// let mut bytes = [0; 16];
    /// assert_eq!(value.plain_len()?, 13);
    /// assert_eq!(value.write_plain(&mut bytes)?, "-0.0000000120");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for NaNs and infinities and
    /// [`ConversionError::Range`] if the output does not fit. Both errors
    /// leave the entire buffer unchanged.
    pub fn write_plain<'a>(&self, out: &'a mut [u8]) -> Result<&'a str, ConversionError> {
        use ConversionError::Range;

        let text = out.get_mut(..self.plain_len()?).ok_or(Range)?;
        let body = if self.neg {
            let (sign, rest) = text.split_first_mut().ok_or(Range)?;
            *sign = b'-';
            rest
        } else {
            &mut *text
        };
        let digits = self.iter_digits().map(|d| b'0' + d);
        if self.exp >= 0 {
            let (coefficient, padding) = body.split_at_mut_checked(digits.len()).ok_or(Range)?;
            for (slot, d) in coefficient.iter_mut().zip(digits) {
                *slot = d;
            }
            padding.fill(b'0');
        } else {
            let places = self.exp.unsigned_abs() as usize;
            let point = body.len() - places - 1;
            let (integer, rest) = body.split_at_mut_checked(point).ok_or(Range)?;
            let (dot, fraction) = rest.split_first_mut().ok_or(Range)?;
            *dot = b'.';
            let zeros = core::iter::repeat_n(b'0', point + places - digits.len());
            for (slot, d) in integer.iter_mut().chain(fraction).zip(zeros.chain(digits)) {
                *slot = d;
            }
        }
        core::str::from_utf8(text).map_err(|_| ConversionError::Invalid)
    }
}
