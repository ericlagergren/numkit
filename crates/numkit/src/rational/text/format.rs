//! Single-rounding display adapters for exact fractions.
#[cfg(feature = "alloc")]
use alloc::string::String;
use core::{fmt, fmt::Write};

use super::{Parts, Wide};
use crate::{
    ConversionError::{self, Range},
    Rounding,
    bounded::{digits, div_small, last_digit, power},
    literal::format::{Buffer, put, write_digits},
    rational::decimal::wide,
    traits::integer::divide,
};

/// Requested notation. Scientific holds the exponent after rounding.
#[derive(Clone, Copy)]
enum Style {
    /// Plain decimal.
    Fixed,
    /// One leading digit and a signed exponent.
    Scientific(i64),
    /// Shift the point two places before rounding.
    Percent,
}

/// A rounded magnitude and its placement on the page.
struct Rounded<T> {
    /// Unsigned coefficient.
    coefficient: T,
    /// Sign of the input, including negative values rounded to zero.
    negative: bool,
    /// Number of digits after the decimal point.
    places: usize,
    /// Position of the point and optional suffix.
    style: Style,
}

impl<T> Rounded<T> {
    /// Width, alignment and padding apply to the complete result. No
    /// formatter settings can round an already rounded coefficient.
    fn render(&self, f: &mut fmt::Formatter<'_>, text: &str) -> fmt::Result {
        let mut suffix = Buffer::default();
        let pos = match self.style {
            Style::Scientific(exp) => {
                write!(suffix, "E{exp:+}")?;
                1
            }
            Style::Fixed | Style::Percent => {
                if matches!(self.style, Style::Percent) {
                    suffix.write_char('%')?;
                }
                text.len() as i64 - self.places as i64
            }
        };
        write_digits(f, self.negative, text, pos, self.places, suffix.text()?)
    }
}

impl fmt::Display for Rounded<Wide> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut bytes = [0; 155];
        let mut m = self.coefficient;
        let out = bytes.get_mut(..digits(m) as usize).ok_or(fmt::Error)?;
        for group in out.rchunks_mut(19) {
            let (q, r) = div_small(m, 10u64.pow(19));
            put(group, r);
            m = q;
        }
        self.render(f, core::str::from_utf8(out).map_err(|_| fmt::Error)?)
    }
}

impl Parts {
    /// Divide once to the requested quantum. A digit estimate from the
    /// unrounded leading position bounds each accumulated integer by
    /// 10^154, including a possible carry. The remainder stays below d.
    fn formatted(
        self,
        places: usize,
        mode: Rounding,
        mut style: Style,
    ) -> Result<Rounded<Wide>, ConversionError> {
        if places > 154 || (places == 154 && matches!(style, Style::Scientific(_))) {
            return Err(Range);
        }
        // A positive numerator over a 256-bit denominator has a
        // nonzero digit no later than the 78th fractional place.
        let adjusted = self.quotient(78, 1).adjusted();
        let scale = match style {
            Style::Fixed => places as i64,
            Style::Percent => places as i64 + 2,
            Style::Scientific(_) => {
                style = Style::Scientific(adjusted);
                places as i64 - adjusted
            }
        };
        if adjusted + scale >= 154 && self.n != Wide::ZERO {
            return Err(Range);
        }
        // A negative scale occurs only for scientific notation. The
        // rescaled denominator then fits below the original numerator.
        let d = self.d * power((-scale).max(0) as usize);
        let (mut q, mut r) = divide(self.n, d);
        let mut remaining = scale;
        while remaining > 0 {
            let k = remaining.min(76);
            let (next, rest) = wide(r, k, d);
            q = q * power(k as usize) + next;
            r = rest;
            remaining -= k;
        }
        if r != Wide::ZERO && mode.increment(self.neg, last_digit(q), r.cmp(&(d - r))) {
            q += Wide::ONE;
            if let Style::Scientific(exp) = &mut style
                && digits(q) > places as i64 + 1
            {
                q = div_small(q, 10).0;
                *exp += 1;
            }
        }
        Ok(Rounded {
            coefficient: q,
            negative: self.neg,
            places,
            style,
        })
    }
}

#[cfg(feature = "alloc")]
impl fmt::Display for Rounded<String> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.render(f, &self.coefficient)
    }
}

#[cfg(feature = "alloc")]
impl crate::Rational {
    /// Use the same one-step division as the scale and precision APIs.
    fn formatted(
        &self,
        places: usize,
        mode: Rounding,
        mut style: Style,
    ) -> Result<Rounded<String>, ConversionError> {
        if places >= crate::Context::MAX_PRECISION {
            return Err(Range);
        }
        let x = match style {
            Style::Fixed => {
                self.to_decimal_scale_with_limit(
                    places as i64,
                    mode,
                    crate::Context::MAX_PRECISION,
                )?
                .0
            }
            Style::Percent => {
                self.to_decimal_scale_with_limit(
                    places as i64 + 2,
                    mode,
                    crate::Context::MAX_PRECISION,
                )?
                .0
            }
            Style::Scientific(_) => {
                let mut cx = crate::Context::new(places + 1)
                    .map_err(|_| Range)?
                    .with_rounding(mode);
                let x = self.to_decimal(&mut cx);
                if !x.is_finite()
                    || cx
                        .status()
                        .intersects(crate::Status::UNDERFLOW | crate::Status::OVERFLOW)
                {
                    return Err(Range);
                }
                style = Style::Scientific(x.adjusted());
                x
            }
        };
        Ok(Rounded {
            coefficient: x.coeff.decimal_string(),
            negative: x.is_sign_negative(),
            places,
            style,
        })
    }
}

/// All widths choose the rounding mode and the number of digits explicitly.
macro_rules! adapters {
    ($ty:ty, $source:expr, $limits:literal) => {
        impl $ty {
            /// Display the exact ratio rounded once to `places` digits
            /// after the decimal point. A negative input keeps its sign
            /// even if the rounded value is zero.
            ///
            /// # Errors
            #[doc = $limits]
            pub fn fixed(
                &self,
                places: usize,
                mode: Rounding,
            ) -> Result<impl fmt::Display + use<>, ConversionError> {
                ($source)(self).formatted(places, mode, Style::Fixed)
            }

            /// Display a single leading digit, `places` fractional digits
            /// and a signed exponent (for example `1.20E-3`). Round once
            /// to `places + 1` significant digits.
            ///
            /// # Errors
            #[doc = $limits]
            pub fn scientific(
                &self,
                places: usize,
                mode: Rounding,
            ) -> Result<impl fmt::Display + use<>, ConversionError> {
                ($source)(self).formatted(places, mode, Style::Scientific(0))
            }

            /// Display 100 times the ratio with a trailing `%`. Round
            /// once to `places` fractional digits after scaling.
            ///
            /// # Errors
            #[doc = $limits]
            pub fn percent(
                &self,
                places: usize,
                mode: Rounding,
            ) -> Result<impl fmt::Display + use<>, ConversionError> {
                ($source)(self).formatted(places, mode, Style::Percent)
            }
        }
    };
}

/// Bounded widths share an exact 512-bit workspace.
macro_rules! bounded {
    ($ty:ty) => {
        adapters!(
            $ty,
            |x: &$ty| x.parts(),
            "Returns [`ConversionError::Range`] for more than 154 fractional places or more than 154 coefficient digits before a rounding carry. Scientific notation reserves one digit before the point."
        );
    };
}
bounded!(crate::Rational32);
bounded!(crate::Rational64);
bounded!(crate::Rational128);
bounded!(crate::Rational256);
#[cfg(feature = "alloc")]
adapters!(
    crate::Rational,
    core::convert::identity,
    "Returns [`ConversionError::Range`] if the required scale (including two extra places for percent), scientific precision or coefficient length exceeds [`crate::Context::MAX_PRECISION`]."
);
