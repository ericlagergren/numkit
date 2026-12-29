//! Tangent and hyperbolic tangent on one measurement.

use alloc::vec::Vec;

use super::{Bounds, RealError, TaylorModel, guard_context, midpoint};
use crate::{
    FloatContext,
    real::{Limits, RealEndpoint, adaptive::Meter, series},
};

impl<T: RealEndpoint> TaylorModel<T> {
    /// Enclose the tangent in radians on the original seed.
    ///
    /// The full argument range, including its remainder, must have
    /// width strictly less than π. Both endpoint cosines must have
    /// the same certified nonzero sign. Together these tests exclude
    /// every pole on the path used for the Taylor remainder.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit::real::{Bounds, RealError, RealSet};
    ///
    /// let input = RealSet::from(Bounds::new(D::ONE, D::from(2))?);
    /// let x = input.taylor(8, 24)?.ok_or(RealError::Domain)?;
    /// assert!(matches!(x.tan(), Err(RealError::Unresolved)));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Unresolved`] if a pole cannot be excluded.
    /// A possible pole in the enclosure need not occur in the actual
    /// argument. Propagates arithmetic limits and the circular argument
    /// reduction limit of 32 halvings to magnitude at most one half.
    pub fn tan(&self) -> Result<Self, RealError> {
        Function::Circular.apply(self)
    }

    /// Enclose the hyperbolic tangent on the original seed.
    ///
    /// On a range uniformly close to either asymptote, return the
    /// limiting constant with a signed remainder. This avoids large
    /// exponential intermediates and powers of a large displacement.
    ///
    /// # Errors
    ///
    /// Propagates arithmetic limits, including on wide ranges.
    pub fn tanh(&self) -> Result<Self, RealError> {
        Function::Hyperbolic.apply(self)
    }
}

/// The two tangents.
#[derive(Clone, Copy)]
enum Function {
    /// Tangent.
    Circular,
    /// Hyperbolic tangent.
    Hyperbolic,
}

impl Function {
    /// Compose this function with a model.
    #[expect(
        clippy::indexing_slicing,
        reason = "a model has at least two coefficients, and weights has m + 1"
    )]
    fn apply<T: RealEndpoint>(self, y: &TaylorModel<T>) -> Result<TaylorModel<T>, RealError> {
        let mut cx = y.axis.cx;
        let mut work = guard_context::<T>(&cx)?;
        let mut meter = Meter::new(Limits::new(work.precision()));
        let range = y.range()?;
        let (lo, hi) = range.as_bounds();
        match self {
            Self::Circular if lo != hi => {
                let width = range.width_with(&mut work)?;
                let pi = series::pi(&mut work, &mut meter)?;
                if &width >= pi.as_bounds().0 {
                    return Err(RealError::Unresolved);
                }
            }
            Self::Hyperbolic => {
                let limit = T::from(work.precision().saturating_mul(2));
                if lo >= &limit || hi <= &-limit {
                    let (constant, error) = asymptote(lo, &work)?;
                    let mut p = y.constant(constant)?;
                    p.remainder = error;
                    return Ok(p);
                }
            }
            Self::Circular => {}
        }

        let (left, sign) = self.value(lo, &mut work, &mut meter)?;
        if lo == hi {
            return y.constant_interval(left.round_with(&mut cx)?);
        }
        let (right, other) = self.value(hi, &mut work, &mut meter)?;
        if sign != other {
            return Err(RealError::Unresolved);
        }
        let mut a = midpoint(&y.terms[0], &mut cx)?;
        if !range.encloses(a.clone()) {
            a = midpoint(&range, &mut cx)?;
        }
        let center = a.as_bounds().0;
        let at_center = if center == lo {
            left.clone()
        } else if center == hi {
            right.clone()
        } else {
            self.value(center, &mut work, &mut meter)?.0
        };
        // Both functions are increasing throughout the certified range.
        let values = left.hull(right);
        let d = y.sub(&y.constant_interval(a)?)?;
        let m = y.terms.len();
        let mut terms = self.coefficients(at_center, m - 1, &mut work)?;
        let top = terms.pop().ok_or(RealError::Limit)?;
        let mut p = y.constant_interval(top.round_with(&mut cx)?)?;
        for c in terms.iter().rev() {
            p = p.mul(&d)?;
            p.terms[0] = p.terms[0].add_with(c, &mut cx)?;
        }

        let weights = self.coefficients(values, m, &mut work)?;
        let power = d
            .range()?
            .powi_with(i32::try_from(m).map_err(|_| RealError::Limit)?, &mut work)?;
        p.remainder = weights[m].mul_add_with(&power, &p.remainder, &mut cx)?;
        Ok(p)
    }

    /// Return the point value and whether the denominator is negative.
    /// Hyperbolic cosine is always positive.
    fn value<T: RealEndpoint>(
        self,
        x: &T,
        cx: &mut T::Context,
        meter: &mut Meter,
    ) -> Result<(Bounds<T>, bool), RealError> {
        let point = Bounds::singleton(x.clone())?;
        match self {
            Self::Circular => {
                let (s, c) = series::sin_cos(&point, cx, meter)?;
                if c.contains_zero() {
                    return Err(RealError::Unresolved);
                }
                Ok((s.div_with(&c, cx)?, c.as_bounds().1 < &T::ZERO))
            }
            Self::Hyperbolic if x.abs() >= T::from(cx.precision().saturating_mul(2)) => {
                let (constant, error) = asymptote(x, cx)?;
                Ok((Bounds::singleton(constant)?.add_with(&error, cx)?, false))
            }
            Self::Hyperbolic => Ok((series::tanh(&point, cx, meter)?, false)),
        }
    }

    /// Taylor coefficients through `degree` where the function equals `value`.
    /// f' = 1 ± f². The same recurrence works for all values in a
    /// certified interval, including at the unknown Lagrange point.
    fn coefficients<T: RealEndpoint>(
        self,
        value: Bounds<T>,
        degree: usize,
        cx: &mut T::Context,
    ) -> Result<Vec<Bounds<T>>, RealError> {
        let len = degree.checked_add(1).ok_or(RealError::Limit)?;
        let mut terms = Vec::new();
        terms
            .try_reserve_exact(len)
            .map_err(|_| RealError::Limit)?;
        let one = Bounds::singleton(T::ONE)?;
        let square = value.square_with(cx)?;
        terms.push(value);
        terms.push(match self {
            Self::Circular => one.add_with(&square, cx)?,
            Self::Hyperbolic => one.sub_with(&square, cx)?,
        });
        for k in 1..degree {
            let mut sum = Bounds::singleton(T::ZERO)?;
            for (a, b) in terms.iter().zip(terms.iter().rev()) {
                sum = a.mul_add_with(b, &sum, cx)?;
            }
            if matches!(self, Self::Hyperbolic) {
                sum = sum.try_neg()?;
            }
            terms.push(sum.div_with(&Bounds::singleton(T::from(k + 1))?, cx)?);
        }
        Ok(terms)
    }
}

/// The limit of tanh on the side of `x`, and bounds on the difference.
/// For |x| ≥ 2p, 0 < 1−tanh(|x|) < 2 exp(−4p) < 2 × 10^−p.
fn asymptote<T: RealEndpoint>(x: &T, cx: &T::Context) -> Result<(T, Bounds<T>), RealError> {
    let places = i64::try_from(cx.precision()).map_err(|_| RealError::Limit)?;
    let error = T::from(2).try_mul(&T::unit(places)?)?;
    if x.is_sign_negative() {
        Ok((-T::ONE, Bounds::new(T::ZERO, error)?))
    } else {
        Ok((T::ONE, Bounds::new(-error, T::ZERO)?))
    }
}
