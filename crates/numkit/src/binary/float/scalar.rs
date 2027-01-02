//! Ordering, decomposition, integral rounding and binary digit inspection.
use core::{
    cmp::Ordering,
    hash::{Hash, Hasher},
    iter::FusedIterator,
};

use super::{Context, Float};
use crate::{
    BigInt, BigUint, ConversionError, Decompose, Inspect, MAX_EXPONENT, Round, Rounding, Status,
    Total,
};

impl Float {
    /// Order all values, distinguishing signed zeros and NaN kinds.
    pub fn total_cmp(&self, other: &Self) -> Ordering {
        other.neg.cmp(&self.neg).then_with(|| {
            if self.neg {
                other.total_cmp_abs(self)
            } else {
                self.total_cmp_abs(other)
            }
        })
    }

    /// Total order ignoring the sign bit.
    pub fn total_cmp_abs(&self, other: &Self) -> Ordering {
        if self.is_nan() && other.is_nan() {
            other.is_signaling().cmp(&self.is_signaling())
        } else {
            self.cmp_abs(other)
        }
    }

    /// Magnitude of this value with the sign of the other operand.
    pub fn copy_sign(&self, other: &Self) -> Self {
        self.clone().with_sign(other.neg)
    }

    /// Integer part truncated toward zero and signed fractional part.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs.
    pub fn split(&self) -> Result<(Self, Self), ConversionError> {
        if !self.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        let zero = Self::ZERO.with_sign(self.neg);
        if self.exp >= 0 {
            return Ok((self.clone(), zero));
        }
        if self.adjusted() < 0 {
            return Ok((zero, self.clone()));
        }
        let hi = &self.sig >> -self.exp;
        let lo = &self.sig - (&hi << -self.exp);
        Ok((
            Self::finite(self.neg, hi, 0),
            Self::finite(self.neg, lo, self.exp),
        ))
    }

    /// Fractional part with the original sign.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs.
    pub fn fract(&self) -> Result<Self, ConversionError> {
        Ok(self.split()?.1)
    }

    /// Test whether the value is a positive power of two.
    pub fn is_power_of_two(&self) -> bool {
        !self.neg && self.sig == BigUint::ONE
    }
}

impl Hash for Total<Float> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        let x = self.as_ref();
        x.neg.hash(state);
        x.is_infinite().hash(state);
        x.is_nan().hash(state);
        x.is_signaling().hash(state);
        x.exp.hash(state);
        x.sig.hash(state);
    }
}

impl Decompose for Float {
    type Ratio = (BigInt, BigUint);
    fn try_split(&self) -> Result<(Self, Self), ConversionError> {
        self.split()
    }
    fn try_fract(&self) -> Result<Self, ConversionError> {
        self.fract()
    }
    fn try_reduce(&self) -> Result<Self, ConversionError> {
        if self.is_finite() {
            Ok(self.clone())
        } else {
            Err(ConversionError::NonFinite)
        }
    }
    fn try_significand(&self) -> Result<Self, ConversionError> {
        let mut x = self.try_reduce()?;
        x.exp -= x.adjusted();
        Ok(x)
    }
    fn try_to_ratio(&self) -> Result<Self::Ratio, ConversionError> {
        self.to_ratio()
    }
}

impl Inspect for Float {
    const RADIX: u8 = 2;
    type DigitIter = alloc::vec::IntoIter<u8>;
    fn digits(&self) -> Self::DigitIter {
        if self.is_finite() {
            self.sig.to_radix_be(2).into_iter()
        } else {
            Default::default()
        }
    }
    fn iter_digits(
        &self,
    ) -> impl DoubleEndedIterator<Item = u8> + ExactSizeIterator + FusedIterator {
        (0..self.coefficient_digits())
            .rev()
            .map(|i| u8::from(self.sig.bit(i as u64)))
    }
    fn coefficient_digits(&self) -> usize {
        self.precision().max(usize::from(self.is_finite()))
    }
    fn integer_digits(&self) -> u64 {
        if self.is_finite() {
            self.adjusted().max(0) as u64 + 1
        } else {
            0
        }
    }
    fn fractional_digits(&self) -> u64 {
        self.exp.min(0).unsigned_abs()
    }
    fn significant_digits(&self) -> usize {
        self.coefficient_digits()
    }
    fn trailing_zeros(&self) -> usize {
        0
    }
    fn digit_at(&self, position: i64) -> Option<u8> {
        self.is_finite().then(|| {
            u8::from(
                position >= self.exp
                    && position <= self.adjusted()
                    && self.sig.bit((position - self.exp) as u64),
            )
        })
    }
    fn is_power_of_ten(&self) -> bool {
        !self.neg
            && self.exp >= 0
            && self.exp <= self.precision() as i64
            && self.sig == BigUint::from(5u8).pow(self.exp as u32)
    }
    fn is_even(&self) -> bool {
        self.is_integer() && (self.is_zero() || self.exp > 0)
    }
    fn is_odd(&self) -> bool {
        self.is_integer() && !self.is_zero() && self.exp == 0
    }
    fn fits_precision_scale(&self, p: usize, scale: i64) -> bool {
        self.to_decimal_exact()
            .is_ok_and(|x| x.fits_precision_scale(p, scale))
    }
}

impl Context {
    /// Merge arithmetic conditions into the current context.
    pub const fn raise(&mut self, flags: Status) {
        self.flags.0 |= flags.0;
    }

    /// Apply traps to just the operations in a block.
    ///
    /// # Errors
    ///
    /// Returns newly raised trapped conditions.
    pub fn checked<T>(&mut self, f: impl FnOnce(&mut Self) -> T) -> Result<T, Status> {
        let mut c = *self;
        c.clear_status();
        let v = f(&mut c);
        self.raise(c.status());
        c.status().check_traps(self.traps)?;
        Ok(v)
    }

    /// Unary plus with rounding.
    pub fn plus(&mut self, x: &Float) -> Float {
        self.round(x)
    }

    /// Negate with rounding, preserving NaN signs.
    pub fn minus(&mut self, x: &Float) -> Float {
        if x.is_nan() {
            self.round(x)
        } else {
            self.round(&-x)
        }
    }

    /// Absolute value with rounding.
    pub fn abs(&mut self, x: &Float) -> Float {
        self.round(&x.abs())
    }

    /// Multiply by a power of two and round once.
    pub fn scaleb(&mut self, x: &Float, power: i32) -> Float {
        if !x.is_finite() {
            return self.round(x);
        }
        self.finish(x.neg, x.sig.clone(), x.exp + i64::from(power), false)
    }

    /// Round to a multiple of 2^(-scale), using the context rounding mode.
    pub fn quantize(&mut self, x: &Float, scale: i64) -> Float {
        if !x.is_finite() {
            return self.round(x);
        }
        if scale.unsigned_abs() > (MAX_EXPONENT + Context::MAX_PRECISION as i64) as u64 {
            return self.invalid();
        }
        if x.is_zero() || x.exp >= -scale {
            return self.round(x);
        }
        if self.exact {
            return self.invalid();
        }
        self.finish_at(x.neg, x.sig.clone(), x.exp, false, -scale)
    }

    /// Round to the same power of two as the low bit of y.
    pub fn quantize_like(&mut self, x: &Float, y: &Float) -> Float {
        if let Some(z) = self.nan(&[x, y]) {
            return z;
        }
        if x.is_infinite() != y.is_infinite() {
            return self.invalid();
        }
        self.quantize(x, -y.exp)
    }

    /// Round down to an integer.
    pub fn floor(&mut self, x: &Float) -> Float {
        let mut c = self.with_rounding(Rounding::Floor);
        let z = c.round_to_int(x);
        self.flags = c.flags;
        z
    }

    /// Round up to an integer.
    pub fn ceil(&mut self, x: &Float) -> Float {
        let mut c = self.with_rounding(Rounding::Ceiling);
        let z = c.round_to_int(x);
        self.flags = c.flags;
        z
    }

    /// Round to the nearest integral value in the selected direction.
    pub fn round_to_int(&mut self, x: &Float) -> Float {
        self.quantize(x, 0)
    }
}

impl Round for Float {
    fn try_quantize(&self, scale: i64, mode: Rounding) -> Result<Self, ConversionError> {
        let mut c = Context::new(Context::MAX_PRECISION)
            .unwrap_or_default()
            .with_rounding(mode);
        Ok(c.quantize(self, scale))
    }
    fn try_scaleb(&self, power: i32, mode: Rounding) -> Result<Self, ConversionError> {
        Ok(Context::UNLIMITED.with_rounding(mode).scaleb(self, power))
    }
    fn try_round_to_int(&self, mode: Rounding) -> Result<Self, ConversionError> {
        self.try_quantize(0, mode)
    }
}
