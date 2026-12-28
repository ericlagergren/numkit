//! Fisher F tails with even degrees of freedom on measured arguments.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// Weights proportional to (a x, b). Above one divide both through
/// by x to avoid overflow and retain the small complementary weight.
pub(super) fn weights(
    x: &Decimal,
    a: u32,
    b: u32,
    cx: &mut Context,
) -> Result<(Bounds, Bounds), RealError> {
    let u = Bounds::singleton(Decimal::from(a))?;
    let v = Bounds::singleton(Decimal::from(b))?;
    let arg = Bounds::singleton(x.clone())?;
    let (u, v) = if *x > Decimal::ONE {
        (u, v.div_with(&arg, cx)?)
    } else {
        (u.mul_with(&arg, cx)?, v)
    };
    Ok((u, v))
}

/// Bound both beta coordinates in the same direction. Divide both
/// weights through by x above one so neither can overflow on large x.
/// The denominator is at least one even if the smaller weight underflows.
fn fisher_endpoint(
    x: &Decimal,
    a: u32,
    b: u32,
    upper: bool,
    mut cx: Context,
) -> Result<Decimal, RealError> {
    if x.is_zero() {
        return Ok(if upper { Decimal::ONE } else { Decimal::ZERO });
    }
    let (u, v) = weights(x, a, b, &mut cx)?;
    let total = u.add_with(&v, &mut cx)?;
    let (u, v, d) = if cx.rounding == Rounding::Floor {
        (u.as_bounds().0, v.as_bounds().0, total.as_bounds().1)
    } else {
        (u.as_bounds().1, v.as_bounds().1, total.as_bounds().0)
    };
    let z = cx.div(u, d);
    let w = cx.div(v, d);
    super::probability(z, w, a, b, upper, cx)
}

impl RealSet {
    /// Enclose the Fisher F cumulative probability Pr(X ≤ x) for measured
    /// x and fixed, even numerator and denominator degrees of freedom.
    /// Nonpositive arguments have probability zero.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ONE)?);
    /// let range = Bounds::new(Decimal::ZERO, Decimal::new(5, 1))?;
    /// assert_eq!(x.f_cdf_at(2, 2, 16)?, SetImage::Defined(range));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Zero degrees of freedom gives [`RealError::Domain`]. Odd degrees
    /// of freedom, a sum above 130 or precision outside 1 through 4,096
    /// digits give [`RealError::Limit`]. Arithmetic errors propagate.
    pub fn f_cdf_at(&self, df1: u32, df2: u32, precision: usize) -> Result<SetImage, RealError> {
        self.f_tail(df1, df2, precision, false)
    }

    /// Enclose the strict Fisher F survival probability Pr(X > x) directly.
    /// Nonpositive arguments have probability one.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::f_cdf_at`].
    pub fn f_sf_at(&self, df1: u32, df2: u32, precision: usize) -> Result<SetImage, RealError> {
        self.f_tail(df1, df2, precision, true)
    }

    /// Reverse endpoints for the decreasing survival probability.
    fn f_tail(
        &self,
        df1: u32,
        df2: u32,
        precision: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        if df1 == 0 || df2 == 0 {
            return Err(RealError::Domain);
        }
        if !df1.is_multiple_of(2)
            || !df2.is_multiple_of(2)
            || u64::from(df1) + u64::from(df2) > 130
            || !(1..=4096).contains(&precision)
        {
            return Err(RealError::Limit);
        }
        let mut work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let Some(x) = self.fisher_input(&mut work)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = x.as_bounds();
        let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
        let (a, b) = (df1 / 2, df2 / 2);
        work.clear_status();
        let low = fisher_endpoint(left, a, b, upper, work.with_rounding(Rounding::Floor))?;
        let high = fisher_endpoint(right, a, b, upper, work.with_rounding(Rounding::Ceiling))?;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let range = Bounds::new(low, high)?.round_with(&mut out)?;
        Ok(SetImage::Defined(range))
    }

    /// Replace x by max(0, x) before rounding. A large negative endpoint
    /// need not fit the context. The original domain remains fully covered.
    pub(super) fn fisher_input(&self, work: &mut Context) -> Result<Option<Bounds>, RealError> {
        match self {
            Self::Interval(x) if *x.as_bounds().0 < Decimal::ZERO => {
                let hi = x.as_bounds().1;
                if *hi <= Decimal::ZERO {
                    return Ok(Some(Bounds::singleton(Decimal::ZERO)?));
                }
                let x = Bounds::new(Decimal::ZERO, hi.clone())?;
                Ok(Some(x.round_with(work)?))
            }
            Self::Ball(b) if b.center() < b.radius() => {
                if !b.contains(&Decimal::ZERO) {
                    return Ok(Some(Bounds::singleton(Decimal::ZERO)?));
                }
                let mut up = work.with_rounding(Rounding::Ceiling);
                let hi = up.add(b.center(), b.radius());
                let failed = Status::OVERFLOW | Status::INSUFFICIENT_STORAGE;
                if !hi.is_finite() || up.status().intersects(failed) {
                    return Err(RealError::Arithmetic(crate::ConversionError::Range));
                }
                Ok(Some(Bounds::new(Decimal::ZERO, hi)?))
            }
            _ => self.bounds(work),
        }
    }
}
