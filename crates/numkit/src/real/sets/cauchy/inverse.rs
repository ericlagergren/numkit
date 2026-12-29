//! Standard Cauchy quantiles on the open probability interval.

use super::{HALF, QUARTER};
use crate::{
    Context, Decimal, DecimalSum, Rounding, Status,
    real::{Bounds, Limits, PartialRange, RealError, RealSet, SetImage, adaptive::Meter, series},
};

/// The larger probability at magnitude one.
const THREE_QUARTERS: Decimal = Decimal::new(75, 2);

/// Center and signed radius, or interval endpoint and zero.
type Endpoint = (Decimal, Decimal);

/// Decide whether the ball misses the open unit interval. At the
/// right boundary floor(c - r) ≥ 1 iff c - r ≥ 1, since 1 is exact.
fn misses(c: &Decimal, r: &Decimal, cx: &Context) -> Result<bool, RealError> {
    if *c <= Decimal::ZERO {
        return Ok(*r <= c.abs());
    }
    if *c < Decimal::ONE {
        return Ok(false);
    }
    let mut down = cx.with_rounding(Rounding::Floor);
    let lo = down.sub(c, r);
    if lo.is_nan() || down.status().intersects(Status::INSUFFICIENT_STORAGE) {
        return Err(RealError::Limit);
    }
    Ok(lo >= Decimal::ONE)
}

/// Form p - base from the original components. In particular an endpoint
/// rounding to 1 at working precision can have a positive gap from 1.
fn shifted(at: &Endpoint, base: Decimal, cx: &mut Context) -> Result<Bounds, RealError> {
    let (center, offset) = at;
    if *center == base {
        return Ok(Bounds::singleton(offset.clone())?.round_with(cx)?);
    }
    if base.is_zero() {
        let point = Bounds::singleton(center.clone())?;
        return Ok(point.add_with(&Bounds::singleton(offset.clone())?, cx)?);
    }
    if offset.is_zero() || center.is_zero() {
        let value = if offset.is_zero() { center } else { offset };
        let point = Bounds::singleton(value.clone())?;
        return Ok(point.sub_with(&Bounds::singleton(base)?, cx)?);
    }
    let mut sum = DecimalSum::new();
    sum.push(center)?;
    sum.push(offset)?;
    sum.push(&-base)?;
    let mut down = cx.with_rounding(Rounding::Floor);
    let mut up = cx.with_rounding(Rounding::Ceiling);
    let lo = sum.finish_round(&mut down);
    let hi = sum.finish_round(&mut up);
    let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW;
    if (down.status() | up.status()).intersects(failed) {
        return Err(RealError::Limit);
    }
    Ok(Bounds::new(lo, hi)?)
}

/// Evaluate the inverse CDF at one interior endpoint. Shift by the
/// nearest multiple of 1/2, keeping the angle inside [−π/4, π/4].
fn quantile(
    at: Endpoint,
    pi: &mut Option<Bounds>,
    cx: &mut Context,
    meter: &mut Meter,
) -> Result<Bounds, RealError> {
    let p = shifted(&at, Decimal::ZERO, cx)?;
    let (lo, hi) = p.as_bounds();
    if lo == hi {
        if *lo == HALF {
            return Ok(Bounds::singleton(Decimal::ZERO)?);
        }
        if *lo == QUARTER {
            return Ok(Bounds::singleton(-Decimal::ONE)?);
        }
        if *lo == THREE_QUARTERS {
            return Ok(Bounds::singleton(Decimal::ONE)?);
        }
    }
    let central = *hi > QUARTER && *lo < THREE_QUARTERS;
    let d = if central {
        shifted(&at, HALF, cx)?
    } else if *lo >= THREE_QUARTERS {
        shifted(&at, Decimal::ONE, cx)?
    } else {
        p
    };
    let pi = match pi {
        Some(value) => value,
        None => pi.insert(series::pi(cx, meter)?),
    };
    let angle = d.mul_with(pi, cx)?;
    let tangent = series::tan(&angle, cx, meter)?;
    if central {
        return Ok(tangent);
    }
    if tangent.contains_zero() {
        return Err(RealError::Unresolved);
    }
    Ok(Bounds::singleton(-Decimal::ONE)?.div_with(&tangent, cx)?)
}

/// Reflect the finite bounds for inverse survival, keeping an exact
/// median at zero.
fn reflect(x: Decimal) -> Decimal {
    if x.is_zero() { Decimal::ZERO } else { -x }
}

impl RealSet {
    /// Enclose the increasing standard Cauchy inverse CDF for measured
    /// probabilities strictly between zero and one. A measurement
    /// crossing or touching an end from inside gives a partial ray,
    /// or the entire line if both ends are reached.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let p = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::new(25, 2))?);
    /// let expected = SetImage::Partial(PartialRange::AtMost(-Decimal::ONE));
    /// assert_eq!(p.cauchy_inv_at(16)?, expected);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Precision outside 1 through 4,096 significant digits gives
    /// [`RealError::Limit`]. An unresolved reciprocal gives
    /// [`RealError::Unresolved`]. Arithmetic errors, including the
    /// [`DecimalSum`] span for ball offsets, and series limits propagate.
    pub fn cauchy_inv_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.cauchy_quantiles(precision, false)
    }

    /// Enclose standard Cauchy inverse survival. Pass the small right
    /// tail directly. Negation reverses finite bounds and partial rays.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::cauchy_inv_at`].
    pub fn cauchy_isf_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.cauchy_quantiles(precision, true)
    }

    /// A missing endpoint indicates an infinite limit. Classify the
    /// original measurement before rounding any probability.
    fn cauchy_quantiles(&self, precision: usize, upper: bool) -> Result<SetImage, RealError> {
        if !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        let work = 2 * precision + 24;
        let mut cx = Context::new(work).map_err(|_| RealError::Limit)?;
        let (left, right) = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(x) => {
                let (lo, hi) = x.as_bounds();
                if *hi <= Decimal::ZERO || *lo >= Decimal::ONE {
                    return Ok(SetImage::Undefined);
                }
                let left = (*lo > Decimal::ZERO).then(|| (lo.clone(), Decimal::ZERO));
                let right = (*hi < Decimal::ONE).then(|| (hi.clone(), Decimal::ZERO));
                (left, right)
            }
            Self::Ball(b) => {
                let (c, r) = (b.center(), b.radius());
                if misses(c, r, &cx)? {
                    return Ok(SetImage::Undefined);
                }
                let left = (!b.contains(&Decimal::ZERO)).then(|| (c.clone(), -r));
                let right = (!b.contains(&Decimal::ONE)).then(|| (c.clone(), r.clone()));
                (left, right)
            }
        };
        // Two odd series for π and one sine/cosine series per endpoint.
        let mut limits = Limits::new(work);
        limits.max_terms = 4 * (4 * work + 9);
        let mut meter = Meter::new(limits);
        let mut pi = None;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let mut bound = |at| -> Result<Bounds, RealError> {
            let range = quantile(at, &mut pi, &mut cx, &mut meter)?;
            Ok(range.round_with(&mut out)?)
        };
        let same = left == right;
        let low = left.map(&mut bound).transpose()?;
        let high = if same {
            low.clone()
        } else {
            right.map(bound).transpose()?
        };
        let a = low.map(|x| x.into_bounds().0);
        let b = high.map(|x| x.into_bounds().1);
        let (lo, hi) = if upper {
            (b.map(reflect), a.map(reflect))
        } else {
            (a, b)
        };
        Ok(match (lo, hi) {
            (Some(l), Some(h)) => SetImage::Defined(Bounds::new(l, h)?),
            (Some(l), None) => SetImage::Partial(PartialRange::AtLeast(l)),
            (None, Some(h)) => SetImage::Partial(PartialRange::AtMost(h)),
            (None, None) => SetImage::Partial(PartialRange::Entire),
        })
    }
}
