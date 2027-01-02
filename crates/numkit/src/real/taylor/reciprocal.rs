//! Reciprocal, quotient and integer power models.

use super::{Bounds, RealError, TaylorModel, guard_context, midpoint};
use crate::real::RealEndpoint;

impl<T: RealEndpoint> TaylorModel<T> {
    /// Enclose the reciprocal on the full seed domain.
    ///
    /// Require the full range, including the remainder, to exclude zero.
    /// A finite geometric identity bounds the error even for displacements
    /// as large as the expansion point. Such results can be wide.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit::real::{Bounds, RealError, RealSet};
    ///
    /// let input = RealSet::from(Bounds::new(-D::ONE, D::ONE)?);
    /// let x = input.taylor(1, 20)?.ok_or(RealError::Domain)?;
    /// let y = x.add(&x.constant(D::from(2))?)?;
    /// let inverse = y.recip()?;
    /// // 1/(2+x) = 1/2 − x/4 + x²/(4(2+x)).
    /// assert_eq!(inverse.remainder(), &Bounds::new(D::ZERO, D::new(25, 2))?);
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for a singleton zero range and
    /// [`RealError::Unresolved`] if the enclosure includes zero and
    /// other values. Propagates arithmetic limits, including those of
    /// intermediate powers and interval division.
    #[expect(
        clippy::indexing_slicing,
        reason = "a model has at least two coefficients"
    )]
    pub fn recip(&self) -> Result<Self, RealError> {
        let range = self.range()?;
        if range.contains_zero() {
            return Err(if range.is_singleton() {
                RealError::Domain
            } else {
                RealError::Unresolved
            });
        }
        let mut cx = self.axis.cx;
        let mut a = midpoint(&self.terms[0], &mut cx)?;
        if !range.encloses(a.clone()) {
            a = midpoint(&range, &mut cx)?;
        }
        // a lies in the certified nonzero range. For D = (a − Y)/a,
        // 1/Y = (1 + D + ... + D^(m−1))/a + D^m/Y.
        let mut d = self.constant_interval(a.clone())?.sub(self)?;
        divide(&mut d, &a, &mut cx)?;
        let one = self.constant(T::ONE)?;
        let mut p = one.try_clone()?;
        let m = self.terms.len();
        for _ in 1..m {
            p = p.mul(&d)?.add(&one)?;
        }
        divide(&mut p, &a, &mut cx)?;

        // Bound the exact ratio from the original range. The products
        // above already include the errors of the model for D.
        let mut work = guard_context::<T>(&cx)?;
        let ratio = a.sub_with(&range, &mut work)?.div_with(&a, &mut work)?;
        let power = ratio.powi_with(i32::try_from(m).map_err(|_| RealError::Limit)?, &mut work)?;
        let tail = power.div_with(&range, &mut work)?;
        p.remainder = p.remainder.add_with(&tail, &mut cx)?;
        Ok(p)
    }

    /// Divide two models of the same input by multiplying the numerator
    /// by the denominator's [reciprocal](Self::recip).
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for distinct seeds. Propagates the
    /// errors of [`Self::recip`] and [`Self::mul`].
    pub fn div(&self, rhs: &Self) -> Result<Self, RealError> {
        self.shared(rhs)?;
        self.mul(&rhs.recip()?)
    }

    /// Enclose an integer power, retaining the original seed and order.
    ///
    /// Exponent zero gives the constant one, including at zero. For
    /// negative exponents first enclose the [reciprocal](Self::recip)
    /// on the entire domain. Binary exponentiation then needs at most
    /// 60 model products for any `i32`, including `i32::MIN`.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit::real::{Bounds, RealError, RealSet};
    ///
    /// let input = RealSet::from(Bounds::new(-D::ONE, D::ONE)?);
    /// let x = input.taylor(2, 20)?.ok_or(RealError::Domain)?;
    /// let y = x.add(&x.constant(D::from(2))?)?;
    /// let cube = y.powi(3)?;
    /// // (2+x)³ = 8 + 12x + 6x² + x³. Keep the first three terms.
    /// assert_eq!(cube.coefficients()[0], Bounds::singleton(D::from(8))?);
    /// assert_eq!(cube.remainder(), &Bounds::new(-D::ONE, D::ONE)?);
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A negative exponent gives [`RealError::Domain`] for a singleton
    /// zero range or [`RealError::Unresolved`] for a range including
    /// zero and other values. Propagates intermediate arithmetic limits.
    pub fn powi(&self, exponent: i32) -> Result<Self, RealError> {
        let magnitude = exponent.unsigned_abs();
        let Some(top) = magnitude.checked_ilog2() else {
            return self.constant(T::ONE);
        };
        let inverse;
        let base = if exponent < 0 {
            inverse = self.recip()?;
            &inverse
        } else {
            self
        };
        // Start at the leading one. For each following bit b replace
        // the current power j by 2j + b, retaining every product error.
        let mut result = base.try_clone()?;
        for bit in (0..top).rev() {
            result = result.mul(&result)?;
            if magnitude & (1 << bit) != 0 {
                result = result.mul(base)?;
            }
        }
        Ok(result)
    }
}

/// Divide every retained coefficient and the uniform remainder together.
fn divide<T: RealEndpoint>(
    p: &mut TaylorModel<T>,
    a: &Bounds<T>,
    cx: &mut T::Context,
) -> Result<(), RealError> {
    for c in p.terms.iter_mut().chain(core::iter::once(&mut p.remainder)) {
        *c = c.div_with(a, cx)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::{
        Decimal,
        real::{Bounds, RealError, RealSet},
    };

    #[test]
    fn zero_constant_with_a_nonzero_full_range() -> Result<(), RealError> {
        let input = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ONE)?);
        let mut x = input.taylor(1, 20)?.ok_or(RealError::Domain)?;
        // A valid decomposition of 2 + x with the shift stored in R.
        // The polynomial midpoint alone would give a zero divisor.
        x.remainder = Bounds::singleton(Decimal::from(2))?;
        assert!(x.coefficients().first().is_some_and(Bounds::contains_zero));
        let inverse = x.recip()?;
        let image = inverse.range()?;
        assert!(image.contains(Decimal::ONE));
        assert!(image.contains(Decimal::new(5, 1)));
        Ok(())
    }
}
