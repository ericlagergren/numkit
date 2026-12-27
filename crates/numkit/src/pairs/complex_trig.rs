//! Complex tangent and hyperbolic functions on decimal floats.

use crate::{
    Complex, ConversionError, DecimalArithmetic, DecimalExp, DecimalFloat, DecimalHyperbolic,
    DecimalTrig, PairScalar,
};

impl<T: PairScalar + DecimalArithmetic + DecimalTrig + DecimalHyperbolic + DecimalFloat>
    Complex<T>
{
    /// Tangent in radians. On the real axis use the scalar tangent and
    /// preserve the imaginary zero. For a finite angle and infinite
    /// imaginary part, the result is a signed zero plus ±i.
    ///
    /// Intermediate operations round separately. The poles at odd multiples
    /// of π/2 are not representable as finite decimal inputs.
    ///
    /// ```
    /// use numkit::{Complex, d64};
    /// let z = Complex::new(-d64::ZERO, d64::ONE);
    /// let t = z.try_tan()?;
    /// assert!(t.re.is_zero() && t.re.is_sign_negative());
    /// assert_eq!(t.im, d64::ONE.try_tanh()?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Propagates scalar trigonometric, hyperbolic and arithmetic errors.
    pub fn try_tan(&self) -> Result<Self, ConversionError> {
        let (re, im) = Self::tangent(&self.re, &self.im)?;
        Ok(Self::new(re, im))
    }

    /// Hyperbolic tangent. On the imaginary axis use the scalar tangent
    /// and preserve the real zero. Interchanges coordinates in
    /// [`Self::try_tan`], including its rounding and infinity conventions.
    ///
    /// # Errors
    ///
    /// Propagates scalar trigonometric, hyperbolic and arithmetic errors.
    pub fn try_tanh(&self) -> Result<Self, ConversionError> {
        let (im, re) = Self::tangent(&self.im, &self.re)?;
        Ok(Self::new(re, im))
    }

    /// Evaluate tan(x + iy). Swapping both input and output coordinates
    /// gives tanh(x + iy) with the same scaling near the imaginary poles.
    fn tangent(x: &T, y: &T) -> Result<(T, T), ConversionError> {
        if y.is_zero() {
            return Ok((x.try_tan()?, y.clone()));
        }
        if x.is_zero() {
            return Ok((x.clone(), y.try_tanh()?));
        }
        let (s, c) = x.try_sin_cos()?;
        if s.is_nan() || c.is_nan() {
            return Ok((s, c));
        }
        let h = y.try_sinh()?;
        if h.is_infinite() {
            // The real part is smaller than half a minimum subnormal.
            return Ok((s.try_mul(&c)?.try_mul(&T::PAIR_ZERO)?, y.try_tanh()?));
        }
        let k = y.try_cosh()?;

        // tan(x + iy) = (s c + i h k) / (c² + h²). Divide through by
        // the larger factor in magnitude. This avoids squaring h at
        // large |y| and cancellation in cos(2x) + cosh(2y) near a pole.
        let cosine_larger = c.try_abs()? >= h.try_abs()?;
        let (a, b) = if cosine_larger { (&c, &h) } else { (&h, &c) };
        let r = b.try_div(a)?;
        // The relative correction is r². Avoid an unbounded exponent
        // gap in Decimal's exact multiply-add when r is negligible.
        let d = if r.is_zero()
            || (r.is_finite() && r.adjusted() < T::PAIR_ONE.next_down().exponent())
        {
            a.clone()
        } else {
            b.try_mul_add(&r, a)?
        };
        if cosine_larger {
            Ok((s.try_div(&d)?, k.try_mul(&r)?.try_div(&d)?))
        } else {
            Ok((s.try_mul(&r)?.try_div(&d)?, k.try_div(&d)?))
        }
    }
}

impl<T: PairScalar + DecimalArithmetic + DecimalTrig + DecimalHyperbolic + DecimalExp> Complex<T> {
    /// Hyperbolic sine, `sinh(x) cos(y) + i cosh(x) sin(y)`.
    /// Products round in stages and may overflow independently.
    ///
    /// # Errors
    ///
    /// Propagates scalar hyperbolic, trigonometric, exponential and arithmetic errors.
    pub fn try_sinh(&self) -> Result<Self, ConversionError> {
        self.hyperbolic(false)
    }

    /// Hyperbolic cosine, `cosh(x) cos(y) + i sinh(x) sin(y)`.
    /// Products round in stages and may overflow independently.
    ///
    /// # Errors
    ///
    /// Propagates scalar hyperbolic, trigonometric, exponential and arithmetic errors.
    pub fn try_cosh(&self) -> Result<Self, ConversionError> {
        self.hyperbolic(true)
    }

    /// Project the two real hyperbolic factors onto the coordinate axes,
    /// exchanging the factors for cosh.
    fn hyperbolic(&self, cosine: bool) -> Result<Self, ConversionError> {
        let x = &self.re;
        if self.im.is_zero() {
            let re = if cosine { x.try_cosh()? } else { x.try_sinh()? };
            let im = if cosine && x.is_sign_negative() {
                self.im.try_neg()?
            } else {
                self.im.clone()
            };
            return Ok(Self::new(re, im));
        }
        let (s, c) = self.im.try_sin_cos()?;
        let (h, k) = (x.try_sinh()?, x.try_cosh()?);
        let (a, b) = if cosine { (k, h) } else { (h, k) };
        if !x.is_finite() || (!a.is_infinite() && !b.is_infinite()) {
            return Ok(Self::new(c.try_mul(&a)?, s.try_mul(&b)?));
        }

        // Both magnitudes are exp(|x|)/2 to working precision on overflow.
        // Apply the circular factor first. Even exp(|x|/2) can overflow
        // when a subnormal sine makes the final component representable.
        let x = x.try_abs()?;
        let two = T::PAIR_ONE.try_add(&T::PAIR_ONE)?;
        let three = two.try_add(&T::PAIR_ONE)?;
        let third = x.try_div(&three)?;
        // Preserve the remainder only when the third fits. Otherwise
        // subtracting infinity from finite x would create a zero factor
        // and turn overflowing projections into NaNs.
        let tail = if third.is_infinite() {
            third.clone()
        } else {
            two.try_neg()?.try_mul_add(&third, &x)?
        };
        let p = third.try_exp()?;
        let q = if tail == third {
            p.clone()
        } else {
            tail.try_exp()?
        }
        .try_div(&two)?;
        let project = |v: T, factor: T| {
            if !factor.is_infinite() {
                return v.try_mul(&factor);
            }
            let v = if factor.is_sign_negative() {
                v.try_neg()?
            } else {
                v
            };
            if v.is_zero() {
                return Ok(v);
            }
            v.try_mul(&p)?.try_mul(&p)?.try_mul(&q)
        };
        Ok(Self::new(project(c, a)?, project(s, b)?))
    }
}
