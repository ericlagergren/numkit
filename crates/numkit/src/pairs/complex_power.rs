//! Polar coordinates and principal powers of finite complex decimal numbers.

use core::ops::Div;

use crate::{
    Complex, ConversionError, DecimalArithmetic, DecimalConvert, DecimalExp, DecimalFloat,
    DecimalInspect, DecimalRoots, DecimalTrig, Fixed32, PairScalar, Rounding,
};

impl<T: PairScalar + DecimalArithmetic + DecimalTrig + DecimalRoots> Complex<T> {
    /// Modulus and principal argument in radians, including the scalar
    /// `atan2` convention for signed zeros.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, modulus overflow and scalar errors.
    pub fn try_to_polar(&self) -> Result<(T, T), ConversionError> {
        self.finite_components()?;
        let radius = self.try_abs()?;
        if !radius.is_finite() {
            return Err(ConversionError::Range);
        }
        Ok((radius, self.try_arg()?))
    }

    /// Cartesian components from a nonnegative radius and an angle in
    /// radians. The scalar sine and cosine round before multiplication.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, negative radii and scalar errors.
    pub fn try_from_polar(radius: &T, angle: &T) -> Result<Self, ConversionError> {
        if !radius.is_finite() || !angle.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if radius < &T::PAIR_ZERO {
            return Err(ConversionError::Invalid);
        }
        let (s, c) = angle.try_sin_cos()?;
        Self::scale_unit(&radius.try_abs()?, c, s)
    }

    /// Accept only finite input pairs.
    fn finite_components(&self) -> Result<(), ConversionError> {
        if !self.re.is_finite() || !self.im.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        Ok(())
    }

    /// An exactly vanishing component stays zero even when the positive
    /// radial factor overflows.
    fn scale_unit(radius: &T, c: T, s: T) -> Result<Self, ConversionError> {
        let scale = |x: T| {
            if x.is_zero() {
                Ok(x)
            } else {
                radius.try_mul(&x)
            }
        };
        Ok(Self::new(scale(c)?, scale(s)?))
    }
}

impl<
    T: PairScalar
        + DecimalArithmetic
        + DecimalFloat
        + DecimalTrig
        + DecimalRoots
        + DecimalExp
        + Div<Output = T>,
> Complex<T>
{
    /// Raise a finite complex decimal to a signed integer power by
    /// repeated squaring. Negative powers invert the base first.
    /// Decimal products round at the default context precision.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, zero to a nonpositive power and overflow
    /// in an intermediate complex product.
    pub fn try_powi(&self, n: i32) -> Result<Self, ConversionError> {
        self.finite_components()?;
        let one = Self::new(T::PAIR_ONE, T::PAIR_ZERO);
        if self.re.is_zero() && self.im.is_zero() {
            return match n.cmp(&0) {
                core::cmp::Ordering::Equal => Err(ConversionError::Invalid),
                core::cmp::Ordering::Less => Err(ConversionError::DivisionByZero),
                core::cmp::Ordering::Greater => Ok(Self::new(T::PAIR_ZERO, T::PAIR_ZERO)),
            };
        }
        if n == 0 {
            return Ok(one);
        }
        if n == 1 {
            return Ok(self.clone());
        }
        let mut x = if n < 0 {
            one / self.clone()
        } else {
            self.clone()
        };
        let mut k = n.unsigned_abs();
        let mut result: Option<Self> = None;
        loop {
            if !x.re.is_finite() || !x.im.is_finite() {
                return Err(ConversionError::Range);
            }
            if k & 1 != 0 {
                let product = if let Some(a) = result {
                    T::power_product(&a, &x)
                } else {
                    x.clone()
                };
                if !product.re.is_finite() || !product.im.is_finite() {
                    return Err(ConversionError::Range);
                }
                result = Some(product);
            }
            k >>= 1;
            if k == 0 {
                return result.ok_or(ConversionError::Invalid);
            }
            x = T::power_product(&x, &x);
        }
    }

    /// Principal power with a real exponent. Negative real bases use
    /// the sign of the imaginary zero to distinguish the two sides of
    /// the cut. For integer exponents fitting i32, use [`Self::try_powi`].
    /// Operations round in stages.
    ///
    /// ```
    /// use numkit::{Complex, d64, dec};
    /// let z=Complex::new(dec!(-4 as d64),-d64::ZERO);
    /// let w=z.try_powf(&dec!(0.5 as d64))?;
    /// assert_eq!(w.im,dec!(-2 as d64));
    /// # Ok::<(),numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, zero to a nonpositive power, unsupported
    /// intermediate ranges and scalar failures.
    pub fn try_powf(&self, p: &T) -> Result<Self, ConversionError>
    where
        T: DecimalInspect,
    {
        self.finite_components()?;
        if !p.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if p.is_zero() {
            return self.try_powi(0);
        }
        if p.is_integer()
            && let Ok(integer) = Fixed32::<0>::try_from_exact(p)
        {
            return self.try_powi(integer.raw());
        }
        if self.re.is_zero() && self.im.is_zero() {
            if p.is_sign_negative() {
                return Err(ConversionError::DivisionByZero);
            }
            return Ok(Self::new(T::PAIR_ZERO, T::PAIR_ZERO));
        }
        let two = T::PAIR_ONE.try_add(&T::PAIR_ONE)?;
        if p == &T::PAIR_ONE.try_div(&two)? {
            return self.try_sqrt();
        }
        if self.re.is_zero() {
            // The phase is ±πp/2. Halving p before reduction can round
            // an odd integer to a whole turn or erase a small fraction.
            // Only the last two integer digits affect the quadrant.
            let nearest = p.try_round_to_int(Rounding::HalfEven)?;
            let units = nearest.digit_at(0).ok_or(ConversionError::Range)?;
            let tens = nearest.digit_at(1).ok_or(ConversionError::Range)?;
            let residue = (units + 2 * tens) % 4;
            let quadrant = if nearest.is_sign_negative() {
                (4 - residue) % 4
            } else {
                residue
            };
            let turns = p.try_sub(&nearest)?.try_div(&two)?;
            let c = turns.try_cos_pi()?;
            let s = turns.try_sin_pi()?;
            let (c, s) = match quadrant {
                0 => (c, s),
                1 => (s.try_neg()?, c),
                2 => (c.try_neg()?, s.try_neg()?),
                _ => (s, c.try_neg()?),
            };
            let s = if self.im.is_sign_negative() {
                s.try_neg()?
            } else {
                s
            };
            let r = self.try_abs()?.try_pow(p)?;
            return Self::scale_unit(&r, c, s);
        }
        if self.im.is_zero() {
            let mut turns = if self.re.is_sign_negative() {
                p.clone()
            } else {
                T::PAIR_ZERO.try_copy_sign(p)?
            };
            if self.im.is_sign_negative() {
                turns = turns.try_neg()?;
            }
            let r = self.try_abs()?.try_pow(p)?;
            return Self::scale_unit(&r, turns.try_cos_pi()?, turns.try_sin_pi()?);
        }
        let log = self.try_ln()?;
        Self::polar_exp(&p.try_mul(&log.re)?, &p.try_mul(&log.im)?)
    }

    /// Principal power `exp(w ln(z))` for a complex exponent. A real
    /// exponent uses [`Self::try_powf`]. With a nonzero imaginary exponent
    /// the logarithm requires a nonzero base.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs, unsupported powers of zero, intermediate
    /// range failures and scalar errors.
    pub fn try_powc(&self, w: &Self) -> Result<Self, ConversionError>
    where
        T: DecimalInspect,
    {
        self.finite_components()?;
        w.finite_components()?;
        if w.im.is_zero() {
            return self.try_powf(&w.re);
        }
        if self.re.is_zero() && self.im.is_zero() {
            return Err(ConversionError::Invalid);
        }
        let z = T::power_product(w, &self.try_ln()?);
        Self::polar_exp(&z.re, &z.im)
    }

    /// Split the exponential when an overflowing radial factor would
    /// obscure a smaller representable component.
    fn polar_exp(log_r: &T, theta: &T) -> Result<Self, ConversionError> {
        if !log_r.is_finite() || !theta.is_finite() {
            return Err(ConversionError::Range);
        }
        let (s, c) = theta.try_sin_cos()?;
        let r = log_r.try_exp()?;
        if !r.is_infinite() {
            return Self::scale_unit(&r, c, s);
        }
        let two = T::PAIR_ONE.try_add(&T::PAIR_ONE)?;
        let half = log_r.try_div(&two)?.try_exp()?;
        let part = Self::scale_unit(&half, c, s)?;
        Self::scale_unit(&half, part.re, part.im)
    }
}
