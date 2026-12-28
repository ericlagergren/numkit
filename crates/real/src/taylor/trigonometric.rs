//! Paired sine and cosine models in radians.

use numkit::{Context, Decimal};

use super::{Bounds, RealError, TaylorModel, midpoint};
use crate::{Limits, adaptive::Meter, series};

impl TaylorModel {
    /// Enclose the sine and cosine of this model in radians, in that order.
    ///
    /// Both outputs share the input seed. One certified point evaluation
    /// supplies both constants. Each model includes all truncation errors
    /// from substitution and an additional Taylor remainder based on the
    /// full displacement of the input from the expansion point.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit_real::{Bounds, RealError, RealSet};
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
        let mut cx = self.axis.cx;
        let a = midpoint(&self.terms[0], &mut cx)?;
        let delta = self.sub(&self.constant_interval(a.clone())?)?;
        let mut work = Context::new(cx.precision() + 24).map_err(|_| RealError::Limit)?;
        let mut meter = Meter::new(Limits::new(work.precision()));
        let (sin, cos) = series::sin_cos(&a, &mut work, &mut meter)?;
        let s0 = self.constant_interval(sin.round_with(&mut cx)?)?;
        let c0 = self.constant_interval(cos.round_with(&mut cx)?)?;
        let (mut s, mut c) = (s0.clone(), c0.clone());

        // For Y = (sin, cos) the derivative map is J(s, c) = (c, −s).
        // Form Y(a) + (delta/k) J Y using the old pair at each step.
        let m = self.terms.len();
        for k in (1..m).rev() {
            let divisor = Bounds::singleton(Decimal::from(k))?;
            let mut scaled = |model: &Self| -> Result<Self, RealError> {
                let mut p = delta.mul(model)?;
                for t in p.terms.iter_mut().chain(core::iter::once(&mut p.remainder)) {
                    *t = t.div_with(&divisor, &mut cx)?;
                }
                Ok(p)
            };
            let next_s = s0.add(&scaled(&c)?)?;
            c = c0.sub(&scaled(&s)?)?;
            s = next_s;
        }

        // Every real derivative is in [−1, 1]. The displacement range
        // already includes the full remainder of the input model.
        let derivative = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
        let power = delta.range()?.powi_with(m as i32, &mut work)?;
        let factorial = (1..=m as i128).product::<i128>();
        let divisor = Bounds::singleton(Decimal::from(factorial))?;
        let tail = power.div_with(&divisor, &mut work)?;
        s.remainder = derivative.mul_add_with(&tail, &s.remainder, &mut cx)?;
        c.remainder = derivative.mul_add_with(&tail, &c.remainder, &mut cx)?;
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
