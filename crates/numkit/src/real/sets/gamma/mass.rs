//! Direct Poisson mass over a measured nonnegative rate.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Reject nonfinite or invalid intermediate mass bounds.
fn checked(value: Decimal, cx: &Context) -> Result<Decimal, RealError> {
    let failed = Status::OVERFLOW | Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE;
    if !value.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    Ok(value)
}

/// Directed Poisson mass divided by a positive scale. Apply a scale
/// below one early so amplification can prevent intermediate underflow.
fn mass(k: u32, x: &Decimal, scale: &Decimal, mut cx: Context) -> Result<Decimal, RealError> {
    if x.is_zero() {
        return if k == 0 {
            checked(cx.div(&Decimal::ONE, scale), &cx)
        } else {
            Ok(Decimal::ZERO)
        };
    }
    if x.adjusted() >= 19 {
        // Q(k+1,x) ≤ 2^k exp(−x/2). Even division by the least
        // positive Decimal leaves this below the working grid.
        return Ok(if cx.rounding == Rounding::Ceiling {
            cx.next_plus(&Decimal::ZERO)
        } else {
            Decimal::ZERO
        });
    }
    // Below 10^19, exp(−x/8) is normal throughout. Use this
    // reduction when a tiny scale might restore a very small tail.
    // For scale ≥ 1 the Poisson half split suffices.
    let parts = if x.adjusted() < 18 {
        1
    } else if *scale < Decimal::ONE {
        8
    } else {
        2
    };
    let exponent = if parts == 1 {
        -x
    } else {
        Context::UNLIMITED.clone().div(&(-x), &Decimal::from(parts))
    };
    let weight = cx.exp_certified(&exponent);
    if !weight.is_finite() {
        return Err(RealError::Limit);
    }
    let mut value = if *scale < Decimal::ONE {
        checked(cx.div(&weight, scale), &cx)?
    } else {
        weight.clone()
    };
    for j in 1..=k {
        let product = cx.mul(&value, x);
        value = cx.div(&product, &Decimal::from(j));
    }
    for _ in 1..parts {
        value = cx.mul(&value, &weight);
    }
    if *scale >= Decimal::ONE {
        if value > Decimal::ONE {
            value = Decimal::ONE;
        }
        if *scale > Decimal::ONE {
            value = cx.div(&value, scale);
        }
    }
    checked(value, &cx)
}

/// Enclose the scaled mass on a nonnegative interval of rates.
pub(super) fn envelope(
    k: u32,
    rates: &Bounds,
    scale: &Decimal,
    mut work: Context,
) -> Result<Bounds, RealError> {
    work.clear_status();
    let (l, h) = rates.as_bounds();
    let mode = Decimal::from(k);
    // The derivative for positive x has the sign of k−x. Thus
    // projecting k onto the interval locates its maximum.
    let peak = if &mode < l {
        l
    } else if &mode > h {
        h
    } else {
        &mode
    };
    let down = work.with_rounding(Rounding::Floor);
    let mut low = mass(k, l, scale, down)?;
    if l != h {
        let right = mass(k, h, scale, down)?;
        if right < low {
            low = right;
        }
    }
    let high = mass(k, peak, scale, work.with_rounding(Rounding::Ceiling))?;
    Ok(Bounds::new(low, high)?)
}

impl RealSet {
    /// Enclose Pr(X = k) for a Poisson count at the nonnegative rates
    /// in this measurement. Include the maximum at rate k if present.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let rate = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let one = Bounds::singleton(Decimal::ONE)?;
    /// assert_eq!(rate.poisson_pmf_at(0, 8)?, SetImage::Defined(one));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Counts above 63, precision outside 1 through 4,096 digits and
    /// exponential certification failures give [`RealError::Limit`].
    /// Endpoint arithmetic errors propagate.
    pub fn poisson_pmf_at(&self, k: u32, precision: usize) -> Result<SetImage, RealError> {
        if k > 63 || !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        let mut work = Context::new(precision + 36).map_err(|_| RealError::Limit)?;
        let (rates, partial) = match self.gamma_input(&mut work)? {
            SetImage::Defined(x) => (x, false),
            SetImage::Partial(PartialRange::Bounded(x)) => (x, true),
            other => return Ok(other),
        };
        let density = envelope(k, &rates, &Decimal::ONE, work)?;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let range = density.round_with(&mut out)?;
        Ok(if partial {
            SetImage::Partial(PartialRange::Bounded(range))
        } else {
            SetImage::Defined(range)
        })
    }
}
