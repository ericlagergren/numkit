//! Binary Cartesian arithmetic with outward-rounded component intervals.

use super::{Ball, Complex, ConversionError, Interval, Status, bounds, guarded};
use crate::binary::{Context, Float};

impl Complex<Ball<Float>> {
    /// Add corresponding real and imaginary balls.
    ///
    /// # Errors
    /// Rejects bounds outside the context range.
    pub fn add_with(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(Self::new(
            self.re.add_with(&rhs.re, cx)?,
            self.im.add_with(&rhs.im, cx)?,
        ))
    }

    /// Subtract corresponding real and imaginary balls.
    ///
    /// # Errors
    /// Rejects bounds outside the context range.
    pub fn sub_with(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        Ok(Self::new(
            self.re.sub_with(&rhs.re, cx)?,
            self.im.sub_with(&rhs.im, cx)?,
        ))
    }

    /// Keep the product in endpoint form until the final rounding or division.
    fn product_bounds(
        &self,
        rhs: &Self,
        work: &mut Context,
    ) -> Result<Complex<Interval<Float>>, ConversionError> {
        let a = bounds(&self.re, work)?;
        let b = bounds(&self.im, work)?;
        let c = bounds(&rhs.re, work)?;
        let d = bounds(&rhs.im, work)?;
        let re = a.mul_add_with(&c, &b.mul_with(&d, work)?.try_neg()?, work)?;
        let im = b.mul_add_with(&c, &a.mul_with(&d, work)?, work)?;
        Ok(Complex::new(re, im))
    }

    /// Enclose the product of independent boxes.
    ///
    /// # Errors
    /// Rejects unrepresentable intermediate or result bounds.
    pub fn mul_with(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        guarded(cx, |out, work| {
            let z = self.product_bounds(rhs, work)?;
            Ok(Self::new(
                Ball::from_interval_with(z.re, out)?,
                Ball::from_interval_with(z.im, out)?,
            ))
        })
    }

    /// Enclose the quotient via the conjugate and squared modulus.
    ///
    /// # Errors
    /// Rejects divisors containing the origin or unrepresentable bounds.
    pub fn div_with(&self, rhs: &Self, cx: &mut Context) -> Result<Self, ConversionError> {
        if rhs.contains_zero() {
            cx.raise(Status::DIVISION_BY_ZERO);
            return Err(ConversionError::DivisionByZero);
        }
        guarded(cx, |out, work| {
            let d = rhs.squared(work)?;
            if d.contains_zero() {
                return Err(ConversionError::Range);
            }
            let n = self.product_bounds(&rhs.clone().conj(), work)?;
            Ok(Self::new(
                Ball::from_interval_with(n.re.div_with(&d, work)?, out)?,
                Ball::from_interval_with(n.im.div_with(&d, work)?, out)?,
            ))
        })
    }
}
