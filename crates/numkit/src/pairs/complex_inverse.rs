//! Principal inverse functions on finite Cartesian decimal components.

use crate::{
    Complex, ConversionError, DecimalArithmetic, DecimalExp, DecimalFloat, DecimalHyperbolic,
    DecimalRoots, DecimalTrig, PairScalar,
};

impl<
    T: PairScalar
        + DecimalArithmetic
        + DecimalFloat
        + DecimalExp
        + DecimalRoots
        + DecimalTrig
        + DecimalHyperbolic,
> Complex<T>
{
    /// Beyond this scale the relative quadratic corrections are below
    /// working precision. Avoid squaring the components or adding one.
    fn far_from_unit(&self) -> bool {
        let p = -T::PAIR_ONE.next_down().exponent();
        (!self.re.is_zero() && self.re.adjusted() >= p)
            || (!self.im.is_zero() && self.im.adjusted() >= p)
    }

    /// For w = asin(z) and z = x + iy, take u + iv = cos(w) using
    /// sqrt(1-z) sqrt(1+z). Thus x/u = tan(Re w) and
    /// hypot(y,v) = |sinh(Im w)|. In particular, u is a sum of two
    /// nonnegative products even very close to a branch cut.
    fn inverse_sine(&self, complement: bool) -> Result<Self, ConversionError> {
        let (x, y) = (&self.re, &self.im);
        if !x.is_finite() || !y.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if y.is_zero() && x.try_abs()? <= T::PAIR_ONE {
            return Ok(if complement {
                Self::new(x.try_acos()?, y.try_neg()?)
            } else {
                Self::new(x.try_asin()?, y.clone())
            });
        }
        let (u, b) = if self.far_from_unit() {
            let ln2 = T::PAIR_ONE.try_add(&T::PAIR_ONE)?.try_ln()?;
            (y.try_abs()?, self.try_ln()?.re.try_add(&ln2)?)
        } else {
            let minus = Self::new(T::PAIR_ONE.try_sub(x)?, y.try_neg()?).try_sqrt()?;
            let plus = Self::new(T::PAIR_ONE.try_add(x)?, y.clone()).try_sqrt()?;
            // Ordinary scalar products avoid building an unbounded exact
            // sum across a large exponent gap in an allocating Decimal.
            let u = minus
                .re
                .try_mul(&plus.re)?
                .try_sub(&minus.im.try_mul(&plus.im)?)?
                .try_abs()?;
            let v = minus
                .re
                .try_mul(&plus.im)?
                .try_add(&minus.im.try_mul(&plus.re)?)?;
            (u, y.try_hypot(&v)?.try_asinh()?)
        };
        let im = b.try_copy_sign(y)?;
        Ok(if complement {
            Self::new(u.try_atan2(x)?, im.try_neg()?)
        } else {
            Self::new(x.try_atan2(&u)?, im)
        })
    }

    /// Principal inverse sine in radians. The sign of the imaginary
    /// component selects the side of the cuts outside `[−1, 1]`. Scalar
    /// operations round separately.
    ///
    /// ```
    /// use numkit::{Complex, d64};
    /// let z=Complex::new(d64::ONE, -d64::ZERO);
    /// let a=z.try_asin()?;
    /// assert!(a.im.is_zero() && a.im.is_sign_negative());
    /// # Ok::<(),numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs and propagates scalar errors.
    pub fn try_asin(&self) -> Result<Self, ConversionError> {
        self.inverse_sine(false)
    }

    /// Principal inverse cosine. The real part lies in `[0, π]`. The
    /// imaginary part has the opposite sign to that of the input.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs and propagates scalar errors.
    pub fn try_acos(&self) -> Result<Self, ConversionError> {
        self.inverse_sine(true)
    }

    /// Principal inverse hyperbolic sine via −i asin(iz). Signed real
    /// zeros select the side of the cuts on the imaginary axis.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs and propagates scalar errors.
    pub fn try_asinh(&self) -> Result<Self, ConversionError> {
        let w = Self::new(self.im.try_neg()?, self.re.clone()).try_asin()?;
        Ok(Self::new(w.im, w.re.try_neg()?))
    }

    /// Principal inverse hyperbolic cosine with nonnegative real part.
    /// The imaginary part retains the input sign on the cut below one.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs and propagates scalar errors.
    pub fn try_acosh(&self) -> Result<Self, ConversionError> {
        let w = self.try_acos()?;
        Ok(Self::new(w.im.try_abs()?, w.re.try_copy_sign(&self.im)?))
    }

    /// Principal inverse hyperbolic tangent. The imaginary part lies
    /// in `[−π/2, π/2]`. At ±1 with a zero imaginary part use the real
    /// scalar pole convention and preserve the imaginary zero.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs and propagates scalar errors.
    pub fn try_atanh(&self) -> Result<Self, ConversionError> {
        let (x, y) = (&self.re, &self.im);
        if !x.is_finite() || !y.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if x.is_zero() {
            return Ok(Self::new(x.clone(), y.try_atan()?));
        }
        let a = x.try_abs()?;
        if y.is_zero() && a <= T::PAIR_ONE {
            return Ok(Self::new(x.try_atanh()?, y.clone()));
        }
        let two = T::PAIR_ONE.try_add(&T::PAIR_ONE)?;
        if self.far_from_unit() {
            // The leading real term is x/(x²+y²). Divide by the large
            // factor last. The imaginary correction is O(1/|z|).
            let b = y.try_abs()?;
            let (hi, lo) = if a >= b { (a, b) } else { (b, a) };
            let ratio = lo.try_div(&hi)?;
            // Decimal's fused sum is exact and cannot align 1 with a
            // square billions of places away. Keep the fused operation
            // whenever the square can affect the scalar precision.
            let scale = if super::Dual::<T>::negligible_square(&ratio) {
                T::PAIR_ONE
            } else {
                ratio.try_mul_add(&ratio, &T::PAIR_ONE)?
            };
            let re = x.try_div(&hi)?.try_div(&scale)?.try_div(&hi)?;
            let im = T::PAIR_ONE.try_asin()?.try_copy_sign(y)?;
            return Ok(Self::new(re, im));
        }
        let l = T::PAIR_ONE.try_sub(&a)?;
        let h = T::PAIR_ONE.try_add(&a)?;
        let near = l.try_hypot(y)?;
        let far = h.try_hypot(y)?;
        // sinh(2 Re w) = 2x / (|1-z| |1+z|). This avoids subtracting
        // nearly equal logarithms. Very near a pole the ratio may
        // overflow, but the two logarithms are then well separated.
        let ratio = two.try_mul(&a)?.try_div(&far)?.try_div(&near)?;
        let twice = if ratio.is_infinite() {
            far.try_ln()?.try_sub(&near.try_ln()?)?
        } else {
            ratio.try_asinh()?
        };
        let re = twice.try_div(&two)?.try_copy_sign(x)?;
        // atan2(2y, 1-x²-y²) keeps the signed side of the real cut.
        let horizontal = l.try_mul(&h)?.try_sub(&y.try_mul(y)?)?;
        let im = two.try_mul(y)?.try_atan2(&horizontal)?.try_div(&two)?;
        Ok(Self::new(re, im))
    }

    /// Principal inverse tangent via −i atanh(iz). Signed real zeros
    /// select the side of the imaginary-axis cuts beyond ±i.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs and propagates scalar errors.
    pub fn try_atan(&self) -> Result<Self, ConversionError> {
        let w = Self::new(self.im.try_neg()?, self.re.clone()).try_atanh()?;
        Ok(Self::new(w.im, w.re.try_neg()?))
    }
}
