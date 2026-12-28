//! Independent real powers and logarithms, including unbounded images.

use super::{Bounds, PartialRange, RealError, RealSet, SetImage, context};
use crate::{Context, Decimal};

impl RealSet {
    /// Natural exponential over the measurement.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, overflow and unresolved endpoint rounding.
    pub fn exp_at(&self, precision: usize) -> Result<SetImage, RealError> {
        let mut cx = context(precision)?;
        let Some(x) = self.bounds(&mut cx)? else {
            return Ok(SetImage::Empty);
        };
        Ok(SetImage::Defined(x.exp_with(&mut cx)?))
    }

    /// Natural logarithm over the strictly positive part. An input
    /// containing zero and a positive value gives a lower-unbounded ray.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision and arithmetic failures. Returns
    /// [`RealError::Unresolved`] if only rounding introduced zero.
    pub fn ln_at(&self, precision: usize) -> Result<SetImage, RealError> {
        let mut cx = context(precision)?;
        let Some(x) = self.bounds(&mut cx)? else {
            return Ok(SetImage::Empty);
        };
        Ok(match self.logarithms(x, &mut cx)? {
            None => SetImage::Undefined,
            Some(Logs { lo: Some(lo), hi }) => SetImage::Defined(Bounds::new(lo, hi)?),
            Some(Logs { lo: None, hi }) => SetImage::Partial(PartialRange::AtMost(hi)),
        })
    }

    /// Raise the strictly positive part of the base to independent
    /// exponents. Approaching zero with negative exponents gives an
    /// upper-unbounded ray. Nonpositive bases are excluded even for
    /// integral exponents.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision and arithmetic failures. Returns
    /// [`RealError::Unresolved`] if only rounding introduced a zero base.
    pub fn pow_at(&self, exponent: &Self, precision: usize) -> Result<SetImage, RealError> {
        let mut cx = context(precision)?;
        let Some((x, y)) = self.pair(exponent, &mut cx)? else {
            return Ok(SetImage::Empty);
        };
        let Some(Logs { lo, hi }) = self.logarithms(x, &mut cx)? else {
            return Ok(SetImage::Undefined);
        };
        if let Some(lo) = lo {
            let product = Bounds::new(lo, hi)?.mul_with(&y, &mut cx)?;
            return Ok(SetImage::Defined(product.exp_with(&mut cx)?));
        }
        // ln(x) ranges down to −∞. Each finite extremum of y ln(x)
        // uses the largest x and one of the two exponent endpoints.
        let (a, b) = y.as_bounds();
        let image = if y.is_singleton() && y.contains_zero() {
            PartialRange::Bounded(Bounds::singleton(Decimal::ONE)?)
        } else if *a < Decimal::ZERO && *b > Decimal::ZERO {
            PartialRange::AtLeast(Decimal::ZERO)
        } else {
            let product = Bounds::singleton(hi)?.mul_with(&y, &mut cx)?;
            let (min, max) = product.into_bounds();
            if *a < Decimal::ZERO {
                let low = Bounds::singleton(min)?.exp_with(&mut cx)?;
                PartialRange::AtLeast(low.into_bounds().0)
            } else {
                let high = Bounds::singleton(max)?.exp_with(&mut cx)?;
                PartialRange::Bounded(Bounds::new(Decimal::ZERO, high.into_bounds().1)?)
            }
        };
        Ok(SetImage::Partial(image))
    }

    /// Enclose logarithms for independent positive arguments and positive
    /// bases other than one. A base spanning one can give two rays.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision and arithmetic failures. Returns
    /// [`RealError::Unresolved`] if rounding alone introduces a domain
    /// boundary into an otherwise valid input.
    pub fn log_at(&self, base: &Self, precision: usize) -> Result<SetImage, RealError> {
        let mut cx = context(precision)?;
        let Some((x, b)) = self.pair(base, &mut cx)? else {
            return Ok(SetImage::Empty);
        };
        if *x.as_bounds().1 <= Decimal::ZERO || *b.as_bounds().1 <= Decimal::ZERO {
            return Ok(SetImage::Undefined);
        }
        let pole = match base {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(i) => i.contains(Decimal::ONE),
            Self::Ball(ball) => ball.contains(&Decimal::ONE),
        };
        if b.is_singleton() && b.contains(Decimal::ONE) {
            return Ok(SetImage::Undefined);
        }
        if !pole && b.contains(Decimal::ONE) {
            return Err(RealError::Unresolved);
        }
        let Some(u) = self.logarithms(x, &mut cx)? else {
            return Ok(SetImage::Undefined);
        };
        let Some(v) = base.logarithms(b, &mut cx)? else {
            return Ok(SetImage::Undefined);
        };
        if !pole && let (Some(a), Some(c)) = (&u.lo, &v.lo) {
            let top = Bounds::new(a.clone(), u.hi)?;
            let bottom = Bounds::new(c.clone(), v.hi)?;
            return Ok(SetImage::Defined(top.div_with(&bottom, &mut cx)?));
        }
        Ok(SetImage::Partial(u.quotient(v, &mut cx)?))
    }

    /// Enclose the logarithms of the positive part of `x`, if any.
    fn logarithms(&self, x: Bounds, cx: &mut Context) -> Result<Option<Logs>, RealError> {
        let (lo, hi) = x.as_bounds();
        if *hi <= Decimal::ZERO {
            return Ok(None);
        }
        if *lo > Decimal::ZERO {
            let (a, b) = x.ln_with(cx)?.into_bounds();
            return Ok(Some(Logs { lo: Some(a), hi: b }));
        }
        if !self.contains_zero() {
            return Err(RealError::Unresolved);
        }
        let high = Bounds::singleton(hi.clone())?.ln_with(cx)?;
        Ok(Some(Logs {
            lo: None,
            hi: high.into_bounds().1,
        }))
    }
}

/// A valid log image has a finite upper endpoint. A missing lower
/// endpoint means the original measurement also contains invalid values.
struct Logs {
    /// Lower endpoint, or `None` if unbounded.
    lo: Option<Decimal>,
    /// Upper endpoint.
    hi: Decimal,
}

/// Lower and upper ends of a range. A missing end is unbounded.
type Ends = (Option<Decimal>, Option<Decimal>);

impl Logs {
    /// Divide by a range of positive numbers from `near` to `far`.
    /// For positive divisors, the lower bound uses the least numerator,
    /// paired with the nearest divisor for negative values and the farthest
    /// otherwise. Reverse the choice for the upper bound. A zero near end
    /// or an absent far end represents an open limit.
    fn positive(
        &self,
        near: &Decimal,
        far: Option<&Decimal>,
        cx: &mut Context,
    ) -> Result<Ends, RealError> {
        let mut divide =
            |x: &Decimal, nearest: bool, lower: bool| -> Result<Option<Decimal>, RealError> {
                let Some(d) = (if nearest { Some(near) } else { far }) else {
                    return Ok(Some(Decimal::ZERO));
                };
                if d.is_zero() {
                    return Ok(None);
                }
                let q =
                    Bounds::singleton(x.clone())?.div_with(&Bounds::singleton(d.clone())?, cx)?;
                let (lo, hi) = q.into_bounds();
                Ok(Some(if lower { lo } else { hi }))
            };
        let lo = match &self.lo {
            None => None,
            Some(x) => divide(x, *x < Decimal::ZERO, true)?,
        };
        Ok((lo, divide(&self.hi, self.hi > Decimal::ZERO, false)?))
    }

    /// Divide by another range, which may contain zero.
    fn quotient(&self, v: Self, cx: &mut Context) -> Result<PartialRange, RealError> {
        if self.lo.as_ref().is_some_and(Decimal::is_zero) && self.hi.is_zero() {
            return Ok(PartialRange::Bounded(Bounds::singleton(Decimal::ZERO)?));
        }
        let negative = if v.lo.as_ref().is_none_or(|x| *x < Decimal::ZERO) {
            let near = if v.hi < Decimal::ZERO {
                -&v.hi
            } else {
                Decimal::ZERO
            };
            let far = v.lo.as_ref().map(Decimal::abs);
            let (lo, hi) = self.positive(&near, far.as_ref(), cx)?;
            Some((hi.map(|d| -d), lo.map(|d| -d)))
        } else {
            None
        };
        let positive = if v.hi > Decimal::ZERO {
            let zero = Decimal::ZERO;
            let near =
                v.lo.as_ref()
                    .filter(|x| **x > Decimal::ZERO)
                    .unwrap_or(&zero);
            Some(self.positive(near, Some(&v.hi), cx)?)
        } else {
            None
        };
        Ok(match (negative, positive) {
            (Some((None, Some(left_upper))), Some((Some(right_lower), None)))
            | (Some((Some(right_lower), None)), Some((None, Some(left_upper))))
                if left_upper < right_lower =>
            {
                PartialRange::Split {
                    left_upper,
                    right_lower,
                }
            }
            // With both signs present, the two unbounded images meet.
            (Some(_), Some(_)) => PartialRange::Entire,
            (Some(ends), None) | (None, Some(ends)) => match ends {
                (Some(lo), Some(hi)) => PartialRange::Bounded(Bounds::new(lo, hi)?),
                (Some(lo), None) => PartialRange::AtLeast(lo),
                (None, Some(hi)) => PartialRange::AtMost(hi),
                (None, None) => PartialRange::Entire,
            },
            (None, None) => return Err(RealError::Unresolved),
        })
    }
}
