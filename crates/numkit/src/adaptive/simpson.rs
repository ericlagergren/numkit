//! Adaptive Simpson panels with a fourth-derivative remainder.

use super::{
    Bounds, Context, ConversionError, Decimal, Half, IntegralBound, integrate, midpoint, restrict,
};

/// Values and fourth derivative enclosure for a single Simpson panel.
struct Samples {
    /// Function value at the lower endpoint.
    left: Bounds,
    /// Function value at the exact midpoint.
    middle: Bounds,
    /// Function value at the upper endpoint.
    right: Bounds,
    /// Fourth derivative over the full panel, restricted by ancestors.
    fourth: Bounds,
}

impl Samples {
    /// For length h, the panel integral is Simpson's estimate minus
    /// h^5 f''''(ξ) / 2880. Keep a common denominator until the final
    /// outward division so cancellation is exact within storage limits.
    fn area(
        &self,
        h: Decimal,
        exact: &mut Context,
        mut out: Context,
    ) -> Result<Bounds, ConversionError> {
        let integer = |value: i32| Bounds::singleton(Decimal::from(value));
        let h = Bounds::singleton(h)?;
        let sum = self
            .middle
            .mul_with(&integer(4)?, exact)?
            .add_with(&self.left, exact)?
            .add_with(&self.right, exact)?;
        let mut numerator = sum.mul_with(&integer(480)?, exact)?;
        if !self.fourth.is_singleton() || !self.fourth.contains_zero() {
            let h4 = h.square_with(exact)?.square_with(exact)?;
            numerator = numerator.sub_with(&h4.mul_with(&self.fourth, exact)?, exact)?;
        }
        numerator
            .mul_with(&h, exact)?
            .div_with(&integer(2880)?, &mut out)
    }
}

impl Decimal {
    /// Enclose a signed integral by adaptive Simpson quadrature. The same
    /// real function must have a continuous fourth derivative on the
    /// closed segment. For every call, `value` must enclose the function
    /// at the supplied singleton and `fourth` must enclose its fourth
    /// derivative **throughout** the supplied panel. Invalid callbacks
    /// can give false certificates.
    ///
    /// Each callback gets a fresh context at `precision` significant
    /// digits. Panel areas round outward at that precision. Point nodes,
    /// panel lengths, weighted numerators and endpoint sums are exact.
    /// On a nonempty segment with distinct endpoints and s splits there
    /// are 3 + 2s value calls and 1 + 2s derivative calls. Equal endpoints
    /// return zero without calling either function. Reversed endpoints
    /// negate the integral.
    ///
    /// Each panel of length h uses the signed remainder −h⁵ f⁽⁴⁾(ξ)/2880.
    /// Bisect the widest area enclosure first. Both stopping reasons
    /// retain valid bounds. Only [crate::IntegralStop::Tolerance]
    /// certifies a full width no greater than `tolerance`.
    ///
    /// ```
    /// use numkit::{Decimal, IntegralStop, Interval};
    /// let r = Decimal::integrate_simpson(
    ///     Decimal::ZERO, Decimal::ONE, 12, &Decimal::ZERO, 0,
    ///     |cx, x| x.square_with(cx)?.square_with(cx),
    ///     |_, _| Interval::singleton(Decimal::from(24)),
    /// )?;
    /// // The fourth derivative of x⁴ is constant. The correction is exact.
    /// assert_eq!(r.stop, IntegralStop::Tolerance);
    /// assert_eq!(r.enclosure, Interval::singleton(Decimal::new(2, 1))?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite endpoints, invalid precision, negative or nonfinite
    /// tolerance and detectable contradictions in callback bounds. Propagates
    /// callback errors and exact arithmetic limits.
    pub fn integrate_simpson(
        start: Self,
        end: Self,
        precision: usize,
        tolerance: &Self,
        limit: u32,
        mut value: impl FnMut(&mut Context, &Bounds) -> Result<Bounds, ConversionError>,
        mut fourth: impl FnMut(&mut Context, &Bounds) -> Result<Bounds, ConversionError>,
    ) -> Result<IntegralBound, ConversionError> {
        let base = Context::new(precision).map_err(|_| ConversionError::Range)?;
        let reverse = start > end;
        let domain = if reverse {
            Bounds::new(end, start)?
        } else {
            Bounds::new(start, end)?
        };
        let mut result = integrate(
            &domain,
            tolerance,
            limit,
            |panel, parent: Option<(&Samples, Half)>, exact| {
                let derivative = restrict(
                    fourth(&mut { base }, panel)?,
                    parent.map(|(p, _)| &p.fourth),
                )?;
                let mut at = |x| value(&mut { base }, &Bounds::singleton(x)?);
                let (left, right) = match parent {
                    None => {
                        let (lo, hi) = panel.as_bounds();
                        (at(lo.clone())?, at(hi.clone())?)
                    }
                    Some((p, Half::Left)) => (p.left.clone(), p.middle.clone()),
                    Some((p, Half::Right)) => (p.middle.clone(), p.right.clone()),
                };
                let state = Samples {
                    left,
                    right,
                    middle: at(midpoint(panel)?)?,
                    fourth: derivative,
                };
                let area = state.area(panel.width_with(exact)?, exact, base)?;
                Ok((area, state))
            },
        )?;
        if reverse {
            result.enclosure = result.enclosure.try_neg()?;
        }
        Ok(result)
    }
}
