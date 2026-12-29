//! Principal arcsine and arccosine on one measurement.

use alloc::vec::Vec;

use super::{Bounds, RealError, TaylorModel, guard_context, midpoint};
use crate::{
    FloatContext,
    real::{Limits, RealEndpoint, adaptive::Meter, series::Inverse},
};

impl<T: RealEndpoint> TaylorModel<T> {
    /// Enclose arcsine and arccosine in radians, in that order.
    ///
    /// Share the nonconstant polynomial and its error. Evaluate each angle
    /// directly at the expansion point to retain small positive arccosines.
    /// If the full range touches −1 or 1, return zero polynomials with the
    /// validated angle ranges in their remainders.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit::real::{Bounds, RealError, RealSet};
    ///
    /// let input = RealSet::from(Bounds::new(D::ZERO, D::ONE)?);
    /// let x = input.taylor(4, 20)?.ok_or(RealError::Domain)?;
    /// let (s, c) = x.asin_acos()?;
    /// assert!(s.remainder().contains_zero());
    /// assert!(c.remainder().contains_zero());
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] if the range is disjoint from [−1, 1]
    /// and [`RealError::Unresolved`] if it overlaps but extends outside.
    /// Propagates arithmetic and point evaluation limits.
    pub fn asin_acos(&self) -> Result<(Self, Self), RealError> {
        let parts = Expansion::new(self)?;
        let sine = parts.angle(self, Inverse::Asin)?;
        let cosine = parts.angle(self, Inverse::Acos)?;
        Ok((sine, cosine))
    }

    /// Enclose principal arcsine in radians.
    ///
    /// # Errors
    ///
    /// As for [`Self::asin_acos`].
    pub fn asin(&self) -> Result<Self, RealError> {
        Expansion::new(self)?.angle(self, Inverse::Asin)
    }

    /// Enclose principal arccosine in radians.
    ///
    /// # Errors
    ///
    /// As for [`Self::asin_acos`].
    pub fn acos(&self) -> Result<Self, RealError> {
        Expansion::new(self)?.angle(self, Inverse::Acos)
    }
}

/// At a singular endpoint the argument is the whole input range and
/// the increment is absent. Otherwise expand at a singleton in the range.
struct Expansion<T: RealEndpoint> {
    /// Where to evaluate the inverse function.
    argument: Bounds<T>,
    /// A model of asin(y) − asin(`argument`).
    increment: Option<TaylorModel<T>>,
}

impl<T: RealEndpoint> Expansion<T> {
    /// Expand the inverse sine about the center of `y`.
    #[expect(
        clippy::indexing_slicing,
        reason = "a model has at least two coefficients"
    )]
    fn new(y: &TaylorModel<T>) -> Result<Self, RealError> {
        let range = y.range()?;
        let (lo, hi) = range.as_bounds();
        if lo > &T::ONE || hi < &-T::ONE {
            return Err(RealError::Domain);
        }
        if lo < &-T::ONE || hi > &T::ONE {
            return Err(RealError::Unresolved);
        }
        if lo == &-T::ONE || hi == &T::ONE {
            return Ok(Self {
                argument: range,
                increment: None,
            });
        }

        let mut cx = y.axis.cx;
        let mut work = guard_context::<T>(&cx)?;
        let mut a = midpoint(&y.terms[0], &mut cx)?;
        if !range.encloses(a.clone()) {
            a = midpoint(&range, &mut cx)?;
        }
        let d = y.sub(&y.constant_interval(a.clone())?)?;
        let m = y.terms.len();
        let mut p = y.constant(T::ZERO)?;
        for c in coefficients(&a, m - 1, &mut work)?.iter().rev() {
            p.terms[0] = p.terms[0].add_with(c, &mut cx)?;
            p = p.mul(&d)?;
        }

        let power = d
            .range()?
            .powi_with(i32::try_from(m).map_err(|_| RealError::Limit)?, &mut work)?;
        let factor = lagrange(&range, m, &mut work)?;
        p.remainder = factor.mul_add_with(&power, &p.remainder, &mut cx)?;
        Ok(Self {
            argument: a,
            increment: Some(p),
        })
    }

    /// A model of asin(y) or acos(y).
    fn angle(&self, y: &TaylorModel<T>, op: Inverse) -> Result<TaylorModel<T>, RealError> {
        let mut cx = y.axis.cx;
        let mut work = guard_context::<T>(&cx)?;
        let mut meter = Meter::new(Limits::new(work.precision()));
        let value = op.enclose(&self.argument, &mut work, &mut meter)?;
        let value = value.round_with(&mut cx)?;
        if let Some(p) = &self.increment {
            let base = y.constant_interval(value)?;
            if matches!(op, Inverse::Acos) {
                base.sub(p)
            } else {
                base.add(p)
            }
        } else {
            let mut result = y.constant(T::ZERO)?;
            result.remainder = value;
            Ok(result)
        }
    }
}

/// Taylor coefficients of the inverse sine at `a` for degrees 1 through `n`.
/// b_k is the coefficient of t^k in the derivative at a+t.
/// (1−x²)g'(x) = x g(x) for g(x) = 1/sqrt(1−x²). Factor the
/// denominator before rounding to preserve the gap to either endpoint.
fn coefficients<T: RealEndpoint>(
    a: &Bounds<T>,
    n: usize,
    cx: &mut T::Context,
) -> Result<Vec<Bounds<T>>, RealError> {
    let one = Bounds::singleton(T::ONE)?;
    let gap = one.sub_with(a, cx)?.mul_with(&one.add_with(a, cx)?, cx)?;
    let mut previous = Bounds::singleton(T::ZERO)?;
    let mut current = one.div_with(&gap.sqrt_with(cx)?, cx)?;
    let mut result = Vec::new();
    result
        .try_reserve_exact(n)
        .map_err(|_| RealError::Limit)?;
    result.push(current.clone());
    for k in 1..n {
        let left = Bounds::singleton(T::from(k - 1))?.mul_with(&previous, cx)?;
        let odd = k
            .checked_mul(2)
            .and_then(|v| v.checked_sub(1))
            .ok_or(RealError::Limit)?;
        let right = Bounds::singleton(T::from(odd))?.mul_with(a, cx)?;
        let denominator = Bounds::singleton(T::from(k))?.mul_with(&gap, cx)?;
        let next = right
            .mul_add_with(&current, &left, cx)?
            .div_with(&denominator, cx)?;
        previous = current;
        current = next;
        result.push(current.div_with(&Bounds::singleton(T::from(k + 1))?, cx)?);
    }
    Ok(result)
}

/// The coefficient of degree `m` over the whole range.
/// The recurrence makes b_k positive for even k and gives it the sign
/// of x for odd k. Since b_k' = (k+1)b_{k+1}, extrema occur at endpoints
/// or at zero. The Lagrange factor at order m is b_{m−1}/m.
fn lagrange<T: RealEndpoint>(
    range: &Bounds<T>,
    m: usize,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    let mut weight = |x: &T| -> Result<Bounds<T>, RealError> {
        coefficients(&Bounds::singleton(x.clone())?, m, cx)?
            .pop()
            .ok_or(RealError::Limit)
    };
    let (lo, hi) = range.as_bounds();
    let mut result = weight(lo)?;
    if lo != hi {
        result = result.hull(weight(hi)?);
    }
    if lo < &T::ZERO && hi > &T::ZERO {
        result = result.hull(weight(&T::ZERO)?);
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::{Bounds, RealError, lagrange};
    use crate::{Context, Decimal};

    #[test]
    fn third_order_weight_has_an_interior_minimum() -> Result<(), RealError> {
        let half = Decimal::new(5, 1);
        let range = Bounds::new(-&half, half)?;
        let mut cx = Context::new(24).map_err(|_| RealError::Limit)?;
        let weight = lagrange(&range, 3, &mut cx)?;
        let six = Bounds::singleton(Decimal::from(6))?;
        assert!(weight.mul_with(&six, &mut cx)?.contains(Decimal::ONE));
        assert!(weight.as_bounds().0 > &Decimal::ZERO);
        Ok(())
    }
}
