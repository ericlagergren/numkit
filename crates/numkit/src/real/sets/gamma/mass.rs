//! Direct Poisson mass over a measured nonnegative rate.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// x^k exp(−x)/k!, rounded in the direction of `cx` and capped at one.
fn mass(k: u32, x: &Decimal, mut cx: Context) -> Result<Decimal, RealError> {
    if x.is_zero() {
        return Ok(if k == 0 { Decimal::ONE } else { Decimal::ZERO });
    }
    if x.adjusted() >= 19 {
        // The mass is at most Q(k+1,x) ≤ 2^k exp(−x/2), below the
        // smallest positive working decimal for x ≥ 10^19 and k ≤ 63.
        return Ok(if cx.rounding == Rounding::Ceiling {
            cx.next_plus(&Decimal::ZERO)
        } else {
            Decimal::ZERO
        });
    }
    // Near 10^18 the exponential can underflow before multiplying by
    // x^k/k!. Halve the working decimal exactly and apply its exponential
    // on both sides. A working endpoint has at most 4,132 digits.
    let split = x.adjusted() >= 18;
    let exponent = if split {
        Context::UNLIMITED.clone().div(&(-x), &Decimal::from(2))
    } else {
        -x
    };
    let weight = cx.exp_certified(&exponent);
    if !weight.is_finite() {
        return Err(RealError::Limit);
    }
    let mut value = weight.clone();
    for j in 1..=k {
        let product = cx.mul(&value, x);
        value = cx.div(&product, &Decimal::from(j));
    }
    if split {
        value = cx.mul(&value, &weight);
    }
    let failed = Status::OVERFLOW | Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE;
    if !value.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    Ok(if value > Decimal::ONE {
        Decimal::ONE
    } else {
        value
    })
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
        let mut low = mass(k, l, down)?;
        if l != h {
            let right = mass(k, h, down)?;
            if right < low {
                low = right;
            }
        }
        let high = mass(k, peak, work.with_rounding(Rounding::Ceiling))?;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let range = Bounds::new(low, high)?.round_with(&mut out)?;
        Ok(if partial {
            SetImage::Partial(PartialRange::Bounded(range))
        } else {
            SetImage::Defined(range)
        })
    }
}
