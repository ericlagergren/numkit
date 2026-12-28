//! Directed hyperbolic functions on decorated decimal intervals.

use super::{Ceiling, Context, ConversionError, Decimal, Floor, Hyperbolic};
use crate::ExtendedInterval;

impl ExtendedInterval<Decimal> {
    /// Enclose the hyperbolic sine. Each unbounded side stays unbounded.
    ///
    /// # Errors
    ///
    /// Required finite endpoints have the limits of [`crate::Interval::sinh_with`].
    pub fn sinh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        let f = Hyperbolic::Sinh;
        let lower = lo.map(|x| f.bound(x, Floor, cx)).transpose()?;
        let upper = hi.map(|x| f.bound(x, Ceiling, cx)).transpose()?;
        Ok(Self::new(lower, upper).weaken(self.decoration()))
    }

    /// Enclose the hyperbolic cosine. The minimum is one if the input
    /// contains zero. Either unbounded side gives an unbounded upper end.
    ///
    /// ```
    /// use numkit::{Context, Decimal, ExtendedInterval};
    /// let x = ExtendedInterval::new(Some(-Decimal::ONE), None);
    /// let y = x.cosh_with(&mut Context::new(5)?)?;
    /// assert_eq!(y.into_bounds(), Some((Some(Decimal::ONE), None)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Required finite extrema have the limits of [`crate::Interval::cosh_with`].
    pub fn cosh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        // The nearest point is the finite end of a one-sided input
        // or zero. A ray needs no evaluation of its distant end.
        let zero = Decimal::ZERO;
        let near = match (lo, hi) {
            (Some(a), _) if *a > zero => a,
            (_, Some(b)) if *b < zero => b,
            _ => &zero,
        };
        let lower = Hyperbolic::Cosh.bound(near, Floor, cx)?;
        let upper = match (lo, hi) {
            (Some(a), Some(b)) => {
                let far = if a.cmp_mag(b).is_gt() { a } else { b };
                Some(Hyperbolic::Cosh.bound(far, Ceiling, cx)?)
            }
            _ => None,
        };
        Ok(Self::new(Some(lower), upper).weaken(self.decoration()))
    }

    /// Enclose the hyperbolic tangent. Use the closed limits −1 and 1
    /// for unbounded inputs and retain at most the input decoration.
    ///
    /// # Errors
    ///
    /// Required finite endpoints have the limits of [`crate::Interval::tanh_with`].
    pub fn tanh_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        let Some((lo, hi)) = self.as_bounds() else {
            return Ok(self.clone());
        };
        let lower = match lo {
            Some(x) => Hyperbolic::Tanh.bound(x, Floor, cx)?,
            None => cx.round(&-Decimal::ONE),
        };
        let upper = match hi {
            Some(x) => Hyperbolic::Tanh.bound(x, Ceiling, cx)?,
            None => cx.round(&Decimal::ONE),
        };
        let image = Self::new(Some(lower), Some(upper));
        Ok(image.weaken(self.decoration()))
    }
}
