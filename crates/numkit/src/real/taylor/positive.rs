//! Taylor models with a strictly positive expansion interval.

use super::{Bounds, RealError, TaylorModel, midpoint};
use crate::{
    FloatContext,
    real::{RealEndpoint, endpoint::ElementaryBounds},
};

impl<T: RealEndpoint> TaylorModel<T> {
    /// Enclose the natural logarithm on a certified positive range.
    ///
    /// Expand at a positive point in the full range of the input and
    /// enclose the derivative remainder over that same range. The result
    /// keeps the original seed, order and precision.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit::real::{Bounds, RealError, RealSet};
    ///
    /// let r = D::new(25, 2);
    /// let input = RealSet::from(Bounds::new(-&r, r)?);
    /// let x = input.taylor(1, 20)?.ok_or(RealError::Domain)?;
    /// let y = x.add(&x.constant(D::ONE)?)?.ln()?;
    /// // ln(1+x) ≤ x on the entire domain.
    /// assert_eq!(y.sub(&x)?.range()?.as_bounds().1, &D::ZERO);
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] when the full range is nonpositive
    /// and [`RealError::Unresolved`] when it includes positive and
    /// nonpositive values. Propagates logarithm and arithmetic limits.
    pub fn ln(&self) -> Result<Self, RealError> {
        Function::Log.apply(self)
    }

    /// Enclose the nonnegative square root on the original seed domain.
    ///
    /// On a strictly positive range, use a Taylor expansion with a
    /// derivative remainder. If the range starts at zero, the derivative
    /// can be singular. Return a zero polynomial with the entire square
    /// root range in its remainder. A singleton zero remains exact.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] when the full range is negative and
    /// [`RealError::Unresolved`] when it contains both negative and
    /// nonnegative values. Propagates arithmetic limits.
    pub fn sqrt(&self) -> Result<Self, RealError> {
        Function::Root.apply(self)
    }
}

/// The functions of a positive argument.
#[derive(Clone, Copy)]
enum Function {
    /// Natural logarithm.
    Log,
    /// Square root.
    Root,
}

impl Function {
    /// Compose this function with a model.
    #[expect(
        clippy::indexing_slicing,
        reason = "a model has at least two coefficients"
    )]
    fn apply<T: RealEndpoint>(self, y: &TaylorModel<T>) -> Result<TaylorModel<T>, RealError> {
        let mut cx = y.axis.cx;
        let range = y.range()?;
        let (lo, hi) = range.as_bounds();
        if hi < &T::ZERO || (hi.is_zero() && matches!(self, Self::Log)) {
            return Err(RealError::Domain);
        }
        if lo < &T::ZERO || (lo.is_zero() && matches!(self, Self::Log)) {
            return Err(RealError::Unresolved);
        }
        if lo.is_zero() {
            let mut p = y.constant(T::ZERO)?;
            p.remainder = range.sqrt_with(&mut cx)?;
            return Ok(p);
        }

        let mut a = midpoint(&y.terms[0], &mut cx)?;
        if !range.encloses(a.clone()) {
            a = midpoint(&range, &mut cx)?;
        }
        let mut d = y.sub(&y.constant_interval(a.clone())?)?;
        for t in d.terms.iter_mut().chain(core::iter::once(&mut d.remainder)) {
            *t = t.div_with(&a, &mut cx)?;
        }

        // D = (Y − a)/a. In these coordinates the nonconstant
        // coefficients are rational weights times 1 or sqrt(a).
        let mut work = T::Context::new(cx.precision() + 24).map_err(|_| RealError::Limit)?;
        let (constant, scale) = match self {
            Self::Log => (a.ln_bounds(&mut work)?, Bounds::singleton(T::ONE)?),
            Self::Root => {
                let root = a.sqrt_with(&mut work)?;
                (root.clone(), root)
            }
        };
        let m = y.terms.len();
        let mut p = y.constant(T::ZERO)?;
        for k in (1..m).rev() {
            let coefficient = self.weight::<T>(k, &mut work)?.mul_with(&scale, &mut cx)?;
            p.terms[0] = p.terms[0].add_with(&coefficient, &mut cx)?;
            p = p.mul(&d)?;
        }
        p.terms[0] = p.terms[0].add_with(&constant, &mut cx)?;

        // The Lagrange point lies between Y and a, both in range.
        // Use the same normalized weight at that point for degree m.
        let ratio = range.sub_with(&a, &mut work)?.div_with(&range, &mut work)?;
        let power = ratio.powi_with(m as i32, &mut work)?;
        let mut factor = self.weight::<T>(m, &mut work)?;
        if matches!(self, Self::Root) {
            factor = factor.mul_with(&range.sqrt_with(&mut work)?, &mut work)?;
        }
        p.remainder = factor.mul_add_with(&power, &p.remainder, &mut cx)?;
        Ok(p)
    }

    /// Taylor coefficient of degree `k` at one.
    /// For k ≥ 1 the weights are (−1)^(k−1)/k and binom(1/2, k).
    /// With k ≤ 17 even the unreduced denominator 2^k k! fits in i128.
    fn weight<T: RealEndpoint>(
        self,
        k: usize,
        cx: &mut T::Context,
    ) -> Result<Bounds<T>, RealError> {
        let n = k as i128;
        let (a, b) = match self {
            Self::Log => (if k.is_multiple_of(2) { -1 } else { 1 }, n),
            Self::Root => (
                (0..n).map(|j| 1 - 2 * j).product::<i128>(),
                (1..=n).map(|j| 2 * j).product::<i128>(),
            ),
        };
        let numerator = Bounds::singleton(T::from(a))?;
        let denominator = Bounds::singleton(T::from(b))?;
        Ok(numerator.div_with(&denominator, cx)?)
    }
}

#[cfg(test)]
mod tests {
    use crate::{
        Decimal,
        real::{Bounds, RealError, RealSet},
    };

    #[test]
    fn expand_inside_the_range_when_the_constant_is_zero() -> Result<(), RealError> {
        let input = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ONE)?);
        let mut y = input.taylor(2, 20)?.ok_or(RealError::Domain)?;
        // Model 2+x by keeping the shift in the remainder.
        y.remainder = Bounds::singleton(Decimal::from(2))?;
        let left = Bounds::singleton(-Decimal::ONE)?;
        assert!(y.ln()?.range_on(&left)?.contains(Decimal::ZERO));
        assert!(y.sqrt()?.range_on(&left)?.contains(Decimal::ONE));
        Ok(())
    }
}
