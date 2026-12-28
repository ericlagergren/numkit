//! Reciprocal and quotient models from a finite geometric identity.

use numkit::{Context, Decimal};

use super::{Bounds, RealError, TaylorModel, midpoint};

impl TaylorModel {
    /// Enclose the reciprocal on the full seed domain.
    ///
    /// Require the full range, including the remainder, to exclude zero.
    /// A finite geometric identity bounds the error even for displacements
    /// as large as the expansion point. Such results can be wide.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit_real::{Bounds, RealError, RealSet};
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
        let one = self.constant(Decimal::ONE)?;
        let mut p = one.clone();
        let m = self.terms.len();
        for _ in 1..m {
            p = p.mul(&d)?.add(&one)?;
        }
        divide(&mut p, &a, &mut cx)?;

        // Bound the exact ratio from the original range. The products
        // above already include the errors of the model for D.
        let mut work = Context::new(cx.precision() + 24).map_err(|_| RealError::Limit)?;
        let ratio = a.sub_with(&range, &mut work)?.div_with(&a, &mut work)?;
        let power = ratio.powi_with(m as i32, &mut work)?;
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
}

// Divide every retained coefficient and the uniform remainder together.
fn divide(p: &mut TaylorModel, a: &Bounds, cx: &mut Context) -> Result<(), RealError> {
    for c in p.terms.iter_mut().chain(core::iter::once(&mut p.remainder)) {
        *c = c.div_with(a, cx)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use numkit::Decimal;

    use crate::{Bounds, RealError, RealSet};

    #[test]
    fn zero_constant_with_a_nonzero_full_range() -> Result<(), RealError> {
        let input = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ONE)?);
        let mut x = input.taylor(1, 20)?.ok_or(RealError::Domain)?;
        // A valid decomposition of 2 + x with the shift stored in R.
        // The polynomial midpoint alone would give a zero divisor.
        x.remainder = Bounds::singleton(Decimal::from(2))?;
        assert!(x.coefficients()[0].contains_zero());
        let inverse = x.recip()?;
        let image = inverse.range()?;
        assert!(image.contains(Decimal::ONE));
        assert!(image.contains(Decimal::new(5, 1)));
        Ok(())
    }
}
