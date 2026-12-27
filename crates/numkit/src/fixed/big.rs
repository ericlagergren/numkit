//! Fixed decimal scale with a variable-width integer coefficient.

use core::{fmt, str::FromStr};

use num_bigint::Sign;

use super::{Fixed32, Fixed64, Fixed96, Fixed128, Fixed256};
use crate::{BigInt, Context, ConversionError, Decimal, MAX_PRECISION, Rounding, Status, Total};

/// A signed integer of up to [`MAX_PRECISION`] digits in units of `10^(-S)`.
///
/// Use [`Self::from_raw`] for an already scaled integer, or parse an exact
/// decimal value. A negative scale counts places left of the decimal point.
/// The scale is part of the type. Rescale explicitly to compare two scales.
///
/// Uses [`Decimal`]'s integer storage, with small magnitudes inline and
/// larger magnitudes in base 10¹⁹. Every value is finite, has exponent
/// `-S` and uses positive zero, so total order and hashing agree with
/// numerical equality. Use [`Self::as_decimal`] for a borrowed view.
///
/// ```
/// use numkit::{BigFixed, BigInt, Rounding};
///
/// type Cents = BigFixed<2>;
/// let raw = BigInt::from(1) << 300usize;
/// let balance = Cents::from_raw(raw.clone())?;
/// let fee = "0.025".parse::<BigFixed<3>>()?;
/// let total = balance.checked_add(&fee.checked_rescale(Rounding::HalfEven)?)?;
/// assert_eq!(total.raw(), raw + 2);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// Check the exponent and length of untrusted inputs. A short literal
/// such as `1e9999999` can require ten million coefficient digits.
#[derive(Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
#[must_use]
pub struct BigFixed<const S: i16>(Total<Decimal>);

impl<const S: i16> BigFixed<S> {
    /// Signed decimal scale.
    pub const SCALE: i16 = S;
    /// Zero at the declared scale.
    pub const ZERO: Self = Self::from_i128(0);

    /// Construct from a signed raw coefficient without allocating.
    pub const fn from_i128(coefficient: i128) -> Self {
        Self(Total::new(Decimal::new(coefficient, S as i32)))
    }

    /// Store an already scaled integer without rounding.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] above the coefficient digit limit.
    pub fn from_raw(coefficient: BigInt) -> Result<Self, ConversionError> {
        let mut x = Decimal::from(coefficient);
        x.exp = -i64::from(S);
        Self::store(x)
    }

    /// Convert the signed coefficient to a binary integer.
    pub fn raw(&self) -> BigInt {
        let x = self.as_decimal();
        BigInt::from_biguint(
            if x.neg { Sign::Minus } else { Sign::Plus },
            x.coefficient(),
        )
    }

    /// Borrow the exact value with its fixed exponent.
    pub fn as_decimal(&self) -> &Decimal {
        self.0.as_ref()
    }

    /// Check the storage invariant after arithmetic. An invalid result
    /// from a finite scale operation signals a coefficient limit.
    fn store(x: Decimal) -> Result<Self, ConversionError> {
        if !x.is_finite() || x.exp != -i64::from(S) || x.precision() > MAX_PRECISION {
            return Err(ConversionError::Range);
        }
        if x.is_zero() {
            return Ok(Self::ZERO);
        }
        Ok(Self(Total::new(x)))
    }

    /// Apply one explicit scale operation and optionally require exactness.
    fn at_scale(
        mode: Option<Rounding>,
        op: impl FnOnce(&mut Context, i64) -> Decimal,
    ) -> Result<Self, ConversionError> {
        let mut cx = Context::UNLIMITED.with_rounding(mode.unwrap_or(Rounding::Down));
        let x = Self::store(op(&mut cx, i64::from(S)))?;
        if mode.is_none() && cx.status().contains(Status::INEXACT) {
            return Err(ConversionError::Inexact);
        }
        Ok(x)
    }

    /// Quantize a finite decimal or exact product directly to this scale.
    fn fit(x: &Decimal, mode: Option<Rounding>) -> Result<Self, ConversionError> {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        Self::at_scale(mode, |cx, scale| cx.quantize(x, scale))
    }

    /// Round a finite decimal to this scale.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite input and coefficient overflow.
    pub fn round_from(x: &Decimal, mode: Rounding) -> Result<Self, ConversionError> {
        Self::fit(x, Some(mode))
    }

    /// Parse a decimal, requiring an exact numerical fit.
    ///
    /// # Errors
    ///
    /// Rejects invalid or nonfinite input, inexact conversion and overflow.
    pub fn parse_exact(s: &str) -> Result<Self, ConversionError> {
        Self::try_from(&parse(s)?)
    }

    /// Parse a decimal and round once to this scale.
    ///
    /// # Errors
    ///
    /// Rejects invalid or nonfinite input and overflow.
    pub fn parse_round(s: &str, mode: Rounding) -> Result<Self, ConversionError> {
        Self::round_from(&parse(s)?, mode)
    }

    /// Parse exactly, requiring the original exponent and zero sign.
    ///
    /// # Errors
    ///
    /// As for [`Self::parse_exact`]. Also rejects a different quantum or negative zero.
    pub fn parse_quantum(s: &str) -> Result<Self, ConversionError> {
        let x = parse(s)?;
        let value = Self::try_from(&x)?;
        if !x.total_cmp(value.as_decimal()).is_eq() {
            return Err(ConversionError::Inexact);
        }
        Ok(value)
    }

    /// Change scale with one rounding at the output scale.
    ///
    /// # Errors
    ///
    /// Rejects an output exceeding the coefficient digit limit.
    pub fn checked_rescale<const OUT: i16>(
        &self,
        mode: Rounding,
    ) -> Result<BigFixed<OUT>, ConversionError> {
        BigFixed::round_from(self.as_decimal(), mode)
    }

    /// Change scale without changing the numerical value.
    ///
    /// # Errors
    ///
    /// Rejects overflow and loss of nonzero digits.
    pub fn rescale_exact<const OUT: i16>(&self) -> Result<BigFixed<OUT>, ConversionError> {
        BigFixed::try_from(self.as_decimal())
    }

    /// Add two coefficients exactly at their common scale.
    ///
    /// # Errors
    ///
    /// Rejects an output exceeding the coefficient digit limit.
    pub fn checked_add(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let mut cx = Context::UNLIMITED;
        Self::store(cx.add(self.as_decimal(), rhs.as_decimal()))
    }

    /// Subtract two coefficients exactly at their common scale.
    ///
    /// # Errors
    ///
    /// Rejects an output exceeding the coefficient digit limit.
    pub fn checked_sub(&self, rhs: &Self) -> Result<Self, ConversionError> {
        let mut cx = Context::UNLIMITED;
        Self::store(cx.sub(self.as_decimal(), rhs.as_decimal()))
    }

    /// Form the complete product before any rounding. For nonzero factors
    /// of m and n digits, the product has at least m + n − 1 digits.
    fn product<const B: i16, const OUT: i16>(
        &self,
        rhs: &BigFixed<B>,
        mode: Option<Rounding>,
    ) -> Result<BigFixed<OUT>, ConversionError> {
        let (a, b) = (self.as_decimal(), rhs.as_decimal());
        if a.is_zero() || b.is_zero() {
            return Ok(BigFixed::ZERO);
        }
        let shift = i64::from(OUT) - i64::from(S) - i64::from(B);
        if (a.precision() + b.precision() - 1) as i64 + shift > MAX_PRECISION as i64 {
            return Err(ConversionError::Range);
        }
        let mut cx = Context::UNLIMITED;
        let product = cx.product(a, b);
        if shift == 0 {
            return BigFixed::store(product);
        }
        BigFixed::fit(&product, mode)
    }

    /// Multiply and round once to the declared scale.
    ///
    /// # Errors
    ///
    /// Rejects coefficient overflow.
    pub fn checked_mul(&self, rhs: &Self, mode: Rounding) -> Result<Self, ConversionError> {
        self.checked_mul_to(rhs, mode)
    }

    /// Multiply at the declared scale without rounding.
    ///
    /// # Errors
    ///
    /// Rejects coefficient overflow and an inexact product.
    pub fn checked_mul_exact(&self, rhs: &Self) -> Result<Self, ConversionError> {
        self.product(rhs, None)
    }

    /// Multiply at full width and round once to the chosen output scale.
    ///
    /// # Errors
    ///
    /// Rejects coefficient overflow.
    pub fn checked_mul_to<const B: i16, const OUT: i16>(
        &self,
        rhs: &BigFixed<B>,
        mode: Rounding,
    ) -> Result<BigFixed<OUT>, ConversionError> {
        self.product(rhs, Some(mode))
    }

    /// Divide the integer coefficients directly at the destination scale.
    fn quotient<const B: i16, const OUT: i16>(
        &self,
        rhs: &BigFixed<B>,
        mode: Option<Rounding>,
    ) -> Result<BigFixed<OUT>, ConversionError> {
        let (a, b) = (self.as_decimal(), rhs.as_decimal());
        if b.is_zero() {
            return Err(ConversionError::DivisionByZero);
        }
        BigFixed::at_scale(mode, |cx, scale| cx.div_to_scale(a, b, scale))
    }

    /// Divide and round once to the declared scale.
    ///
    /// # Errors
    ///
    /// Rejects a zero divisor and coefficient overflow.
    pub fn checked_div(&self, rhs: &Self, mode: Rounding) -> Result<Self, ConversionError> {
        self.checked_div_to(rhs, mode)
    }

    /// Divide exactly at the declared scale.
    ///
    /// # Errors
    ///
    /// Rejects a zero divisor, overflow and an inexact quotient.
    pub fn checked_div_exact(&self, rhs: &Self) -> Result<Self, ConversionError> {
        self.quotient(rhs, None)
    }

    /// Divide at mixed scales, rounding once to the chosen output scale.
    ///
    /// # Errors
    ///
    /// Rejects a zero divisor and coefficient overflow.
    pub fn checked_div_to<const B: i16, const OUT: i16>(
        &self,
        rhs: &BigFixed<B>,
        mode: Rounding,
    ) -> Result<BigFixed<OUT>, ConversionError> {
        self.quotient(rhs, Some(mode))
    }
}

/// Keep the exact input until the output scale is known.
fn parse(s: &str) -> Result<Decimal, ConversionError> {
    s.parse().map_err(|_| ConversionError::Invalid)
}

impl<const S: i16> Default for BigFixed<S> {
    fn default() -> Self {
        Self::ZERO
    }
}

impl<const S: i16> TryFrom<&Decimal> for BigFixed<S> {
    type Error = ConversionError;

    fn try_from(x: &Decimal) -> Result<Self, Self::Error> {
        Self::fit(x, None)
    }
}

impl<const S: i16> From<BigFixed<S>> for Decimal {
    fn from(x: BigFixed<S>) -> Self {
        x.0.into_inner()
    }
}

impl<const S: i16> FromStr for BigFixed<S> {
    type Err = ConversionError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse_exact(s)
    }
}

impl<const S: i16> fmt::Display for BigFixed<S> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let x = self.as_decimal();
        if f.precision().is_some() {
            return fmt::Display::fmt(x, f);
        }
        let mut digits = x.coeff.decimal_string();
        if S > 0 {
            let scale = S as usize;
            if scale >= digits.len() {
                digits = alloc::format!("0.{digits:0>scale$}");
            } else {
                digits.insert(digits.len() - scale, '.');
            }
        } else if S < 0 && !x.is_zero() {
            digits.extend(core::iter::repeat_n('0', S.unsigned_abs() as usize));
        }
        f.pad_integral(!x.neg, "", &digits)
    }
}

/// Widen any signed fixed word at its own scale. Narrow exactly to a
/// requested scale, retaining the bounded destination's range checks.
macro_rules! bridge {
    ($($t:ident),+) => {$(
        impl<const S: i16> From<$t<S>> for BigFixed<S> {
            fn from(x: $t<S>) -> Self {
                Self(Total::new(Decimal::from(x)))
            }
        }

        impl<const S: i16, const OUT: i16> TryFrom<&BigFixed<S>> for $t<OUT> {
            type Error = ConversionError;

            fn try_from(x: &BigFixed<S>) -> Result<Self, Self::Error> {
                Self::try_from(x.as_decimal())
            }
        }
    )+};
}

bridge!(Fixed32, Fixed64, Fixed96, Fixed128, Fixed256);
