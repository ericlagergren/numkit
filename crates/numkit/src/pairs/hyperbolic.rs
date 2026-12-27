//! Chain rules for the real hyperbolic functions.

use crate::{
    ConversionError, DecimalArithmetic, DecimalExp, DecimalFloat, DecimalHyperbolic, DecimalRoots,
    Dual, PairScalar,
};

impl<T: PairScalar + DecimalArithmetic + DecimalHyperbolic + DecimalExp> Dual<T> {
    /// Once sinh or cosh overflows at a finite x, the relative correction
    /// exp(−2|x|) to exp(|x|)/2 is far below the scalar precision. Split
    /// the latter as a³b. Even half the argument can overflow exp when
    /// a subnormal seed would make the final product representable.
    fn large_factors(&self) -> Result<(T, T), ConversionError> {
        let x = self.value.try_abs()?;
        let two = T::PAIR_ONE.try_add(&T::PAIR_ONE)?;
        let three = two.try_add(&T::PAIR_ONE)?;
        let quarter = x.try_div(&two.try_add(&two)?)?;
        // A finite Decimal can exceed the working context even after
        // division by four. The residual would then be negative infinity,
        // introducing a spurious zero factor alongside the infinite one.
        if quarter.is_infinite() {
            return Ok((quarter, T::PAIR_ONE));
        }
        // Retain the remainder when the division by four rounded.
        let tail = three.try_neg()?.try_mul_add(&quarter, &x)?;
        let a = quarter.try_exp()?;
        let last = if tail == quarter {
            a.clone()
        } else {
            tail.try_exp()?
        };
        Ok((a, last.try_div(&two)?))
    }

    /// Apply the seed before rebuilding an overflowing derivative factor.
    fn hyperbolic_product(&self, factor: T) -> Result<T, ConversionError> {
        let seed = &self.derivative;
        if !factor.is_infinite()
            || !self.value.is_finite()
            || !seed.is_finite()
            || seed.try_abs()? >= T::PAIR_ONE
        {
            return seed.try_mul(&factor);
        }
        let signed = if factor.is_sign_negative() {
            seed.try_neg()?
        } else {
            seed.clone()
        };
        if seed.is_zero() {
            return Ok(signed);
        }
        let (a, b) = self.large_factors()?;
        signed.try_mul(&a)?.try_mul(&a)?.try_mul(&a)?.try_mul(&b)
    }

    /// Hyperbolic sine with derivative `x′ cosh(x)`.
    ///
    /// # Errors
    ///
    /// Propagates scalar hyperbolic, exponential and arithmetic errors.
    pub fn try_sinh(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_sinh()?;
        let slope = self.hyperbolic_product(self.value.try_cosh()?)?;
        Ok(Self::new(value, slope))
    }

    /// Hyperbolic cosine with derivative `x′ sinh(x)`.
    ///
    /// # Errors
    ///
    /// Propagates scalar hyperbolic, exponential and arithmetic errors.
    pub fn try_cosh(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_cosh()?;
        let slope = self.hyperbolic_product(self.value.try_sinh()?)?;
        Ok(Self::new(value, slope))
    }

    /// Hyperbolic tangent with derivative `x′ / cosh²(x)`. Divide in
    /// stages so a rounded tangent of ±1 can retain a nonzero slope.
    ///
    /// # Errors
    ///
    /// Propagates scalar hyperbolic, exponential and arithmetic errors.
    pub fn try_tanh(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_tanh()?;
        let c = self.value.try_cosh()?;
        let seed = &self.derivative;
        let slope = if self.value.is_finite() && seed.is_infinite() {
            // The derivative factor is strictly positive for every finite x.
            seed.clone()
        } else if c.is_infinite() && self.value.is_finite() && seed.try_abs()? > T::PAIR_ONE {
            let (a, b) = self.large_factors()?;
            let mut d = seed.clone();
            for _ in 0..2 {
                d = d.try_div(&a)?.try_div(&a)?.try_div(&a)?.try_div(&b)?;
            }
            d
        } else {
            seed.try_div(&c)?.try_div(&c)?
        };
        Ok(Self::new(value, slope))
    }
}

impl<T: PairScalar + DecimalArithmetic + DecimalHyperbolic + DecimalFloat + DecimalRoots> Dual<T> {
    /// Inverse hyperbolic sine with derivative `x′ / √(1 + x²)`.
    ///
    /// # Errors
    ///
    /// Propagates scalar inverse hyperbolic, root and arithmetic errors.
    pub fn try_asinh(&self) -> Result<Self, ConversionError> {
        let x = &self.value;
        let value = x.try_asinh()?;
        let root = match Self::one_plus_square(x)? {
            Some(square) => square.try_sqrt()?,
            None => x.try_abs()?,
        };
        Ok(Self::new(value, self.derivative.try_div(&root)?))
    }

    /// Inverse hyperbolic cosine with derivative `x′ / √(x² − 1)`.
    ///
    /// At one the denominator is positive zero. A nonzero seed gives
    /// infinity with its sign and a zero seed gives NaN. Below one
    /// both components are NaN.
    ///
    /// # Errors
    ///
    /// Propagates scalar inverse hyperbolic, root and arithmetic errors.
    pub fn try_acosh(&self) -> Result<Self, ConversionError> {
        let x = &self.value;
        let value = x.try_acosh()?;
        let slope = if value.is_nan() {
            value.clone()
        } else if Self::dominant_square(x) {
            self.derivative.try_div(x)?
        } else {
            let root = x.try_mul_add(x, &T::PAIR_ONE.try_neg()?)?.try_sqrt()?;
            self.derivative.try_div(&root)?
        };
        Ok(Self::new(value, slope))
    }
}

impl<T: PairScalar + DecimalArithmetic + DecimalHyperbolic + DecimalFloat> Dual<T> {
    /// Inverse hyperbolic tangent with derivative `x′ / (1 − x²)`.
    ///
    /// At ±1 the denominator is positive zero. A nonzero seed gives
    /// infinity with its sign and a zero seed gives NaN. Outside the
    /// closed interval [−1, 1] both components are NaN.
    ///
    /// # Errors
    ///
    /// Propagates scalar inverse hyperbolic and arithmetic errors.
    pub fn try_atanh(&self) -> Result<Self, ConversionError> {
        let value = self.value.try_atanh()?;
        let slope = if value.is_nan() {
            value.clone()
        } else {
            self.derivative
                .try_div(&Self::one_minus_square(&self.value)?)?
        };
        Ok(Self::new(value, slope))
    }
}
