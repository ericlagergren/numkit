//! Compact enclosures from certified scalar midpoint rounding.

use super::{Ball, Binary, Context, Error, Mag, Round, TOP};
use crate::MAX_WORK_BITS;

impl Mag {
    // Convexity puts the larger change at m+r. For r > 1/2,
    // exp(m+r) min(r,1) bounds exp(m+r) (1-exp(-r)).
    fn wide_exp_radius(self, m: &Binary, limit: u32) -> Result<Option<Self>, Error> {
        // A successful midpoint exp already implies |m| < 2^15.
        // A radius at least 2^17 puts exp(m+r) above even Mag's range.
        if self.exponent + 29 >= 17 {
            return Err(Error::Range);
        }
        // Round (m+r)/2 upward before the second scalar evaluation.
        // Halving allows exp(m+r) to extend beyond Binary's range.
        let up = Context::new(64, Round::Up)?;
        let r = up.from_parts(&self.mantissa.into(), self.exponent)?.value;
        let upper = up.add(m, &r)?.value;
        let half = up.from_parts(&1.into(), -1)?.value;
        let arg = up.mul(&upper, &half)?.value;
        let Some(root) = Context::new(30, Round::Up)?.exp(&arg, limit)? else {
            return Ok(None);
        };
        let bound = Self::from_abs(&root.value);
        let square = bound.checked_mul(bound)?;
        if self.exponent + 29 < 0 {
            square.checked_mul(self).map(Some)
        } else {
            Ok(Some(square))
        }
    }

    // Concavity puts the larger change at m-r. A lower bound g on
    // m-r gives ln(1 + r/g) as a bound on that change.
    fn ln_radius(self, gap: Self) -> Result<Self, Error> {
        let ratio = self.product_over(Self::from_parts(1, 0)?, gap)?;
        let h = ratio.exponent + 29;
        if ratio.is_zero() || h < 0 {
            return Ok(ratio);
        }
        // For ratio < 2^(h+1) also use (h+2) ln 2 < (h+2) × 45/64.
        let cap = Self::from_parts(45 * (h + 2) as u64, -6)?;
        Ok(if ratio.difference_units(cap).is_some() {
            cap
        } else {
            ratio
        })
    }
}

impl Ball {
    /// Enclose the exponential over the whole ball. Each scalar
    /// exponential uses the given grid limit. Return `Ok(None)` if
    /// either the midpoint or the extra upper bound for a radius
    /// larger than one half remains undecided.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Precision`] for a limit outside 1..=[`MAX_WORK_BITS`]
    /// and [`Error::Range`] for an out-of-range rounded midpoint or
    /// an overflowing upper bound.
    pub fn exp(&self, cx: Context, limit: u32) -> Result<Option<Self>, Error> {
        let Some(center) = cx.exp(&self.midpoint, limit)? else {
            return Ok(None);
        };
        let mut result = Self::finish(cx, center, Mag::ZERO)?;
        if self.radius.is_zero() {
            return Ok(Some(result));
        }
        let one = Mag::from_parts(1, 0)?;
        let gap = one.difference_units(self.radius);
        let variation = if let Some(g) = gap.filter(|&n| n >= TOP / 2) {
            // r ≤ 1/2. The exponential series is bounded by the
            // geometric series, so exp(r)-1 ≤ r/(1-r).
            let denominator = Mag::from_parts(u64::from(g), one.exponent)?;
            let bound = Mag::from_abs(&result.midpoint).checked_add(result.radius)?;
            bound.product_over(self.radius, denominator)?
        } else {
            let Some(v) = self.radius.wide_exp_radius(&self.midpoint, limit)? else {
                return Ok(None);
            };
            v
        };
        result.radius = result.radius.checked_add(variation)?;
        Ok(Some(result))
    }

    /// Enclose the natural logarithm of a strictly positive ball.
    /// Return `Ok(None)` if the midpoint rounding or its direction
    /// remains undecided at the given grid limit.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Precision`] for a limit outside 1..=[`MAX_WORK_BITS`],
    /// [`Error::Domain`] for any nonpositive input and [`Error::Range`]
    /// for an out-of-range midpoint or an overflowing bound.
    pub fn ln(&self, cx: Context, limit: u32) -> Result<Option<Self>, Error> {
        if !(1..=MAX_WORK_BITS).contains(&limit) {
            return Err(Error::Precision);
        }
        if self.midpoint.negative {
            return Err(Error::Domain);
        }
        let gap = self.radius.gap(&self.midpoint).map_err(|err| match err {
            Error::DivisionByZero => Error::Domain,
            other => other,
        })?;
        let Some(center) = cx.ln(&self.midpoint, limit)? else {
            return Ok(None);
        };
        Self::finish(cx, center, self.radius.ln_radius(gap)?).map(Some)
    }
}
