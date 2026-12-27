//! Adaptive Boole panels with a signed sixth-derivative remainder.

use super::{
    Bounds, Context, ConversionError, Decimal, Half, IntegralBound, integrate, midpoint, restrict,
};

/// Five equally spaced samples and a derivative enclosure on one closed panel.
struct Samples {
    /// Values from left to right, including both endpoints.
    nodes: [Bounds; 5],
    /// Sixth derivative over this panel intersected with all ancestor bounds.
    sixth: Bounds,
}

impl Samples {
    /// Integrate over a panel of width h. Combine the weighted average
    /// and the signed correction −h⁷ f⁽⁶⁾(ξ)/1935360 before rounding.
    fn area(
        &self,
        h: Decimal,
        exact: &mut Context,
        mut out: Context,
    ) -> Result<Bounds, ConversionError> {
        let integer = |n: i32| Bounds::singleton(Decimal::from(n));
        let h = Bounds::singleton(h)?;
        let [a, b, c, d, e] = &self.nodes;
        let endpoints = a.add_with(e, exact)?.mul_with(&integer(7)?, exact)?;
        let quarters = b
            .add_with(d, exact)?
            .mul_add_with(&integer(32)?, &endpoints, exact)?;
        let sum = c.mul_add_with(&integer(12)?, &quarters, exact)?;
        // 1,935,360 / 90 = 21,504.
        let mut numerator = sum.mul_with(&integer(21_504)?, exact)?;
        if !self.sixth.is_singleton() || !self.sixth.contains_zero() {
            let h2 = h.square_with(exact)?;
            let h6 = h2.square_with(exact)?.mul_with(&h2, exact)?;
            numerator = numerator.sub_with(&h6.mul_with(&self.sixth, exact)?, exact)?;
        }
        numerator
            .mul_with(&h, exact)?
            .div_with(&integer(1_935_360)?, &mut out)
    }
}

impl Decimal {
    /// Enclose a signed integral by adaptive Boole quadrature.
    ///
    /// The integrand must have a continuous sixth derivative on the
    /// closed segment. For that same function, `value` must enclose
    /// its value at the supplied singleton and `sixth` must enclose its
    /// sixth derivative **throughout** each supplied panel. Incorrect
    /// callbacks can invalidate the certificate. Each callback receives
    /// a fresh context at `precision` significant digits.
    ///
    /// Each panel uses five equally spaced samples, weights 7, 32,
    /// 12, 32, 7 and the correction −h⁷ f⁽⁶⁾(ξ)/1,935,360 for full
    /// panel width h. Nodes and weighted numerators use exact arithmetic
    /// within storage limits. Each panel area rounds outward. The widest
    /// area is split first. Both stopping reasons retain valid bounds.
    ///
    /// Equal endpoints return zero without sampling. Reversing the
    /// endpoints negates the enclosure. Otherwise s splits require
    /// 5 + 4s value calls and 1 + 2s derivative calls, with s ≤ `limit`.
    ///
    /// ```
    /// use numkit::{Decimal, IntegralStop, Interval};
    /// let result = Decimal::integrate_boole(
    ///     Decimal::ZERO, Decimal::ONE, 20, &Decimal::ZERO, 0,
    ///     |cx, x| x.powi_with(6, cx)?.mul_with(&Interval::singleton(Decimal::from(7))?, cx),
    ///     |_, _| Interval::singleton(Decimal::from(5040)),
    /// )?;
    /// // The sixth derivative of 7x⁶ is constant. The correction is exact.
    /// assert_eq!(result.stop, IntegralStop::Tolerance);
    /// assert_eq!(result.enclosure, Interval::singleton(Decimal::ONE)?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite endpoints, invalid precision, negative or nonfinite
    /// tolerance and detectable contradictions in callback bounds. Propagates
    /// callback errors and exact arithmetic limits.
    pub fn integrate_boole(
        start: Self,
        end: Self,
        precision: usize,
        tolerance: &Self,
        limit: u32,
        mut value: impl FnMut(&mut Context, &Bounds) -> Result<Bounds, ConversionError>,
        mut sixth: impl FnMut(&mut Context, &Bounds) -> Result<Bounds, ConversionError>,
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
                let derivative =
                    restrict(sixth(&mut { base }, panel)?, parent.map(|(p, _)| &p.sixth))?;
                let mut at = |x| value(&mut { base }, &Bounds::singleton(x)?);
                let (lo, hi) = panel.as_bounds();
                let mid = midpoint(panel)?;
                // Three nodes are inherited from the parent. A split
                // needs only the two new quarter points in each child.
                let (a, c, e) = match parent {
                    None => (at(lo.clone())?, at(mid.clone())?, at(hi.clone())?),
                    Some((p, side)) => {
                        let [a, b, c, d, e] = &p.nodes;
                        match side {
                            Half::Left => (a.clone(), b.clone(), c.clone()),
                            Half::Right => (c.clone(), d.clone(), e.clone()),
                        }
                    }
                };
                let b = at(midpoint(&Bounds::new(lo.clone(), mid.clone())?)?)?;
                let d = at(midpoint(&Bounds::new(mid, hi.clone())?)?)?;
                let samples = Samples {
                    nodes: [a, b, c, d, e],
                    sixth: derivative,
                };
                let area = samples.area(panel.width_with(exact)?, exact, base)?;
                Ok((area, samples))
            },
        )?;
        if reverse {
            result.enclosure = result.enclosure.try_neg()?;
        }
        Ok(result)
    }
}
