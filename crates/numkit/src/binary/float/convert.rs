//! Direct interchange with IEEE values, rationals and decimals.

use num_bigint::Sign;
use num_traits::ToPrimitive;

use super::{Context, Float};
use crate::{BigInt, BigUint, Conversion, ConversionError, Decimal, Rational, Status};

impl Float {
    /// Decode an IEEE word using its format's precision and exponent bias.
    fn decode(bits: u64, format: Context) -> Self {
        let width = format.precision() - 1;
        let bias = format.exponents().1;
        let special = 2 * bias + 1;
        let fraction = bits & ((1 << width) - 1);
        let field = (bits >> width) as i64 & special;
        let neg = bits >> width > special as u64;
        if field == special {
            let x = if fraction == 0 {
                Self::INFINITY
            } else if fraction >> (width - 1) == 0 {
                Self::SNAN
            } else {
                Self::NAN
            };
            return x.with_sign(neg);
        }
        let sig = fraction | (u64::from(field != 0) << width);
        Self::finite(neg, sig.into(), field.max(1) - bias - width as i64)
    }

    /// Encode the unsigned IEEE magnitude after a single rounding. The
    /// stored exponent field for subnormals is zero, with no hidden bit.
    fn encode(&self, mut format: Context) -> Conversion<u64> {
        let encode = |bits, exact| {
            if exact {
                Conversion::Exact(bits)
            } else {
                Conversion::Inexact(bits)
            }
        };
        let width = format.precision() - 1;
        let (emin, bias) = format.exponents();
        let x = format.round(self);
        if !x.is_finite() {
            let special = (2 * bias + 1) as u64;
            let quiet = u64::from(x.is_nan()) << (width - 1);
            return encode((special << width) | quiet, self.is_infinite());
        }
        if x.is_zero() {
            return encode(0, self.is_zero());
        }
        let adjusted = x.adjusted();
        let exp = adjusted.max(emin) - width as i64;
        let sig = x.sig.to_u64().unwrap_or_default() << (x.exp - exp);
        // For normal values the leading bit carries into the exponent.
        let field = (adjusted - emin).max(0) as u64;
        encode(
            (field << width) + sig,
            !format.flags.contains(Status::INEXACT),
        )
    }

    /// Round to nearest binary64, ties to even, and report exactness.
    pub fn to_f64(&self) -> Conversion<f64> {
        crate::binary::signed64(self.neg, self.encode(Context::BINARY64))
    }

    /// Round directly to nearest binary32, ties to even, and report exactness.
    pub fn to_f32(&self) -> Conversion<f32> {
        crate::binary::signed32(self.neg, self.encode(Context::BINARY32))
    }

    /// Truncate toward zero and return the integer part.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite values, shifts larger than [`Context::MAX_PRECISION`]
    /// and expansions that exceed available storage.
    pub fn to_bigint(&self) -> Result<BigInt, ConversionError> {
        if !self.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if self.adjusted() < 0 {
            return Ok(BigInt::ZERO);
        }
        if self.exp > Context::MAX_PRECISION as i64
            || !Context::fits_shift(self.sig.bits(), self.exp.max(0))
        {
            return Err(ConversionError::Range);
        }
        let mag = if self.exp >= 0 {
            &self.sig << self.exp
        } else {
            &self.sig >> -self.exp
        };
        Ok(BigInt::from_biguint(
            if self.neg { Sign::Minus } else { Sign::Plus },
            mag,
        ))
    }

    /// Return the reduced signed numerator and positive denominator.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::NonFinite`] for special values or
    /// [`ConversionError::Range`] for powers larger than [`Context::MAX_PRECISION`]
    /// or expansions that exceed available storage.
    pub fn to_ratio(&self) -> Result<(BigInt, BigUint), ConversionError> {
        if !self.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if self.exp.unsigned_abs() > Context::MAX_PRECISION as u64
            || !Context::fits_shift(self.sig.bits(), self.exp.max(0))
            || !Context::fits_shift(1, (-self.exp).max(0))
        {
            return Err(ConversionError::Range);
        }
        let sign = if self.neg { Sign::Minus } else { Sign::Plus };
        let n = BigInt::from_biguint(sign, &self.sig << self.exp.max(0));
        Ok((n, BigUint::ONE << (-self.exp).max(0)))
    }

    /// Convert exactly to a rational, discarding the sign of zero.
    ///
    /// # Errors
    ///
    /// Propagates errors from [`Self::to_ratio`].
    pub fn to_rational(&self) -> Result<Rational, ConversionError> {
        let (n, d) = self.to_ratio()?;
        Rational::from_ratio(n, d)
    }

    /// Expand exactly in base ten, preserving signed zeros and special values.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the absolute exponent exceeds
    /// [`Context::MAX_PRECISION`] or the expansion exceeds available storage.
    pub fn to_decimal_exact(&self) -> Result<Decimal, ConversionError> {
        if !self.is_finite() {
            return Ok(Decimal {
                kind: self.kind,
                neg: self.neg,
                ..Decimal::ZERO
            });
        }
        if self.exp.unsigned_abs() > Context::MAX_PRECISION as u64 {
            return Err(ConversionError::Range);
        }
        if self.exp >= 0 {
            if !Context::fits_shift(self.sig.bits(), self.exp) {
                return Err(ConversionError::Range);
            }
            Decimal::from_parts(self.neg, &self.sig << self.exp, 0)
        } else {
            // 5^3 < 2^7, so ceil(7k/3) bounds the added coefficient bits.
            let bits = (7 * self.exp.unsigned_abs()).div_ceil(3);
            if !Context::fits_shift(self.sig.bits(), bits as i64) {
                return Err(ConversionError::Range);
            }
            Decimal::from_parts(
                self.neg,
                &self.sig * num_traits::pow(BigUint::from(5u8), (-self.exp) as usize),
                self.exp,
            )
        }
    }

    /// Convert a reduced fraction exactly if its denominator is a power of two.
    fn dyadic(neg: bool, n: BigUint, d: BigUint) -> Result<Self, ConversionError> {
        let power = d.bits() - 1;
        if d.trailing_zeros() != Some(power) {
            return Err(ConversionError::Inexact);
        }
        Self::from_parts(neg, n, -(power as i64))
    }
}

impl From<f64> for Float {
    fn from(x: f64) -> Self {
        Self::decode(x.to_bits(), Context::BINARY64)
    }
}

impl From<f32> for Float {
    fn from(x: f32) -> Self {
        Self::decode(x.to_bits().into(), Context::BINARY32)
    }
}

impl TryFrom<&Rational> for Float {
    type Error = ConversionError;

    fn try_from(x: &Rational) -> Result<Self, Self::Error> {
        Self::dyadic(
            x.is_sign_negative(),
            x.numerator().into_parts().1,
            x.denominator(),
        )
    }
}

impl TryFrom<&Decimal> for Float {
    type Error = ConversionError;

    fn try_from(x: &Decimal) -> Result<Self, Self::Error> {
        if !x.is_finite() {
            return Ok(Self {
                kind: x.kind,
                neg: x.neg,
                ..Self::ZERO
            });
        }
        let (n, d) = x.to_ratio()?;
        Self::dyadic(x.neg, n.into_parts().1, d)
    }
}

impl Context {
    /// Divide two integers with a single binary rounding.
    pub fn from_ratio(&mut self, n: BigInt, d: BigUint) -> Float {
        self.div(&n.into(), &d.into())
    }

    /// Round a rational directly to the destination precision.
    pub fn from_rational(&mut self, x: &Rational) -> Float {
        self.from_ratio(x.numerator(), x.denominator())
    }

    /// Round an exact decimal directly to the destination precision.
    /// Decimal NaN payloads are discarded. Exceeding the expansion limit
    /// of [`Decimal::to_ratio`] returns NaN and raises [`Status::INSUFFICIENT_STORAGE`].
    pub fn from_decimal(&mut self, x: &Decimal) -> Float {
        if !x.is_finite() || x.is_zero() {
            return self.round(&Float {
                kind: x.kind,
                neg: x.neg,
                ..Float::ZERO
            });
        }
        match x.to_ratio() {
            Ok((n, d)) => self.from_ratio(n, d),
            Err(_) => self.storage(),
        }
    }
}

impl Rational {
    /// Round directly to a binary float in the supplied context.
    pub fn to_binary(&self, cx: &mut Context) -> Float {
        cx.from_rational(self)
    }

    /// Convert to binary without rounding.
    ///
    /// # Errors
    ///
    /// Rejects nondyadic fractions and values outside the expansion limits.
    pub fn to_binary_exact(&self) -> Result<Float, ConversionError> {
        Float::try_from(self)
    }
}

impl Decimal {
    /// Round directly to a binary float in the supplied context.
    pub fn to_binary(&self, cx: &mut Context) -> Float {
        cx.from_decimal(self)
    }
}

impl TryFrom<&Float> for Decimal {
    type Error = ConversionError;
    fn try_from(x: &Float) -> Result<Self, Self::Error> {
        x.to_decimal_exact()
    }
}

impl TryFrom<&Float> for Rational {
    type Error = ConversionError;
    fn try_from(x: &Float) -> Result<Self, Self::Error> {
        x.to_rational()
    }
}
