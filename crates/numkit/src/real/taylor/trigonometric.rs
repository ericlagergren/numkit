//! Paired circular and hyperbolic Taylor models.

use super::{Bounds, RealError, TaylorModel, midpoint};
use crate::{
    FloatContext,
    real::{Limits, RealEndpoint, adaptive::Meter, series},
};

impl<T: RealEndpoint> TaylorModel<T> {
    /// Enclose the sine and cosine of this model in radians, in that order.
    ///
    /// Both outputs share the input seed. One certified point evaluation
    /// supplies both constants. Each model includes all truncation errors
    /// from substitution and an additional Taylor remainder based on the
    /// full displacement of the input from the expansion point.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit::real::{Bounds, RealError, RealSet};
    ///
    /// let r = D::new(125, 3);
    /// let seed = RealSet::from(Bounds::new(-&r, r)?);
    /// let x = seed.taylor(8, 20)?.ok_or(RealError::Domain)?;
    /// let (s, c) = x.sin_cos()?;
    /// // Retaining dependence cancels the linear terms in sin(x) − x.
    /// let (lo, hi) = s.sub(&x)?.range()?.into_bounds();
    /// assert!(lo > D::new(-4, 4) && hi < D::new(4, 4));
    /// assert!(c.range()?.contains(D::ONE));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Propagates arithmetic and argument reduction limits. The midpoint
    /// of the constant coefficient must reduce to magnitude at most
    /// one half in at most 32 halvings.
    pub fn sin_cos(&self) -> Result<(Self, Self), RealError> {
        self.pair(false)
    }

    /// Enclose hyperbolic sine and cosine in that order on the same seed.
    ///
    /// Share point evaluations and propagate both polynomial and analytic
    /// remainders. Bound each next derivative over the hull of the expansion
    /// point and the full input range, including the minimum of cosh at zero.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit::real::{Bounds, RealError, RealSet};
    ///
    /// let input = RealSet::from(Bounds::new(-D::ONE, D::ONE)?);
    /// let x = input.taylor(1, 16)?.ok_or(RealError::Domain)?;
    /// let (s, c) = x.sinh_cosh()?;
    /// // At order one the whole cosh correction is nonnegative.
    /// assert_eq!(c.range()?.as_bounds().0, &D::ONE);
    /// assert!(s.range()?.contains(D::ZERO));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The expansion point and both ends of the hull must reduce to
    /// magnitude at most one half in at most 32 halvings. Propagates
    /// argument reduction and arithmetic limits.
    pub fn sinh_cosh(&self) -> Result<(Self, Self), RealError> {
        self.pair(true)
    }

    /// Enclose hyperbolic sine.
    ///
    /// # Errors
    ///
    /// As for [`Self::sinh_cosh`].
    pub fn sinh(&self) -> Result<Self, RealError> {
        Ok(self.sinh_cosh()?.0)
    }

    /// Enclose hyperbolic cosine.
    ///
    /// # Errors
    ///
    /// As for [`Self::sinh_cosh`].
    pub fn cosh(&self) -> Result<Self, RealError> {
        Ok(self.sinh_cosh()?.1)
    }

    /// Sine and cosine models, or sinh and cosh if `hyperbolic`.
    #[expect(
        clippy::indexing_slicing,
        reason = "a model has at least two coefficients"
    )]
    fn pair(&self, hyperbolic: bool) -> Result<(Self, Self), RealError> {
        let mut cx = self.axis.cx;
        let a = midpoint(&self.terms[0], &mut cx)?;
        let delta = self.sub(&self.constant_interval(a.clone())?)?;
        let mut work = T::Context::new(cx.precision() + 24).map_err(|_| RealError::Limit)?;
        let mut meter = Meter::new(Limits::new(work.precision()));
        let m = self.terms.len();
        let (sin, cos) = if hyperbolic {
            series::sinh_cosh(&a, &mut work, &mut meter)?
        } else {
            series::sin_cos(&a, &mut work, &mut meter)?
        };
        let (ds, dc) = if hyperbolic {
            let hull = a.clone().hull(self.range()?);
            let pair = (sin.clone(), cos.clone());
            derivatives(hull, &a, pair, m, &mut work, &mut meter)?
        } else {
            let unit = Bounds::new(-T::ONE, T::ONE)?;
            (unit.clone(), unit)
        };
        let s0 = self.constant_interval(sin.round_with(&mut cx)?)?;
        let c0 = self.constant_interval(cos.round_with(&mut cx)?)?;
        let (mut s, mut c) = (s0.clone(), c0.clone());

        // Form Y(a) + (delta/k) J Y using the old pair at each step.
        // J(s, c) is (c, s) for hyperbolic and (c, −s) for circular.
        for k in (1..m).rev() {
            let divisor = Bounds::singleton(T::from(k))?;
            let mut scaled = |model: &Self| -> Result<Self, RealError> {
                let mut p = delta.mul(model)?;
                for t in p.terms.iter_mut().chain(core::iter::once(&mut p.remainder)) {
                    *t = t.div_with(&divisor, &mut cx)?;
                }
                Ok(p)
            };
            let next_s = s0.add(&scaled(&c)?)?;
            let step = scaled(&s)?;
            c = if hyperbolic {
                c0.add(&step)?
            } else {
                c0.sub(&step)?
            };
            s = next_s;
        }

        // The displacement includes the full error of the input model.
        let power = delta.range()?.powi_with(m as i32, &mut work)?;
        let factorial = (1..=m as i128).product::<i128>();
        let divisor = Bounds::singleton(T::from(factorial))?;
        let tail = power.div_with(&divisor, &mut work)?;
        s.remainder = ds.mul_add_with(&tail, &s.remainder, &mut cx)?;
        c.remainder = dc.mul_add_with(&tail, &c.remainder, &mut cx)?;
        Ok((s, c))
    }

    /// Enclose sine in radians.
    ///
    /// # Errors
    ///
    /// As for [`Self::sin_cos`].
    pub fn sin(&self) -> Result<Self, RealError> {
        Ok(self.sin_cos()?.0)
    }

    /// Enclose cosine in radians.
    ///
    /// # Errors
    ///
    /// As for [`Self::sin_cos`].
    pub fn cos(&self) -> Result<Self, RealError> {
        Ok(self.sin_cos()?.1)
    }
}

/// Enclose sinh and cosh over `hull`.
/// Sinh is increasing. Cosh has a unique minimum at zero. The center and
/// each distinct endpoint require at most one paired evaluation apiece.
fn derivatives<T: RealEndpoint>(
    hull: Bounds<T>,
    center: &Bounds<T>,
    pair: (Bounds<T>, Bounds<T>),
    order: usize,
    work: &mut T::Context,
    meter: &mut Meter,
) -> Result<(Bounds<T>, Bounds<T>), RealError> {
    let (mut s, mut c) = pair;
    if hull.contains_zero() {
        c = c.hull(Bounds::singleton(T::ONE)?);
    }
    let (lo, hi) = hull.into_bounds();
    for x in [lo, hi] {
        if center.contains(x.clone()) {
            continue;
        }
        let (u, v) = series::sinh_cosh(&Bounds::singleton(x)?, work, meter)?;
        s = s.hull(u);
        c = c.hull(v);
    }
    if order.is_multiple_of(2) {
        Ok((s, c))
    } else {
        Ok((c, s))
    }
}

#[cfg(test)]
mod tests {
    use crate::{
        Decimal,
        real::{Bounds, RealError, RealSet},
    };

    #[test]
    fn derivative_hull_includes_the_minimum_between_points() -> Result<(), RealError> {
        let input = RealSet::from(Bounds::singleton(-Decimal::ONE)?);
        let x = input.taylor(1, 20)?.ok_or(RealError::Domain)?;
        let expected = x.cosh()?.range()?;
        // The expansion point is −1, the input value is 1. Both endpoint
        // coshes agree, but their hull alone misses the derivative at zero.
        let mut y = x;
        y.remainder = Bounds::singleton(Decimal::from(2))?;
        assert!(y.cosh()?.range()?.encloses(expected));
        Ok(())
    }
}
