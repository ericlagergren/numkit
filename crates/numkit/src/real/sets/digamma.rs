//! Measured digamma on increasing real branches separated by simple poles.

mod complete;
mod evaluate;
mod polygamma;

use self::evaluate::endpoint;
use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

mod signed;

/// Working digit cap for a ball endpoint close to an integer.
const PROJECTION: usize = 8192;

/// Classification of all nonpositive integers in the work window.
enum Branches {
    /// No pole in the outward bounds.
    Regular,
    /// Exactly one pole, with genuine contact.
    One(Decimal),
    /// At least two poles, hence an entire branch in between.
    Entire,
    /// Projection introduced an extra pole.
    Retry,
}

/// Use the original measurement for every candidate pole.
fn branches(x: &RealSet, lo: &Decimal, hi: &Decimal) -> Branches {
    let mut pole = None;
    let mut retry = false;
    for k in 0..=64 {
        let t = Decimal::from(-k);
        if *lo > t || *hi < t {
            continue;
        }
        let present = match x {
            RealSet::Empty => false,
            RealSet::Interval(_) => true,
            RealSet::Ball(b) => b.contains(&t),
        };
        if !present {
            retry = true;
        } else if pole.is_some() {
            return Branches::Entire;
        } else {
            pole = Some(t);
        }
    }
    if retry {
        Branches::Retry
    } else if let Some(t) = pole {
        Branches::One(t)
    } else {
        Branches::Regular
    }
}

/// A value strictly inside a branch can need more projection digits
/// to preserve a small distance from a nonzero integer.
fn near(x: &Decimal, mut cx: Context, p: usize) -> bool {
    if !cx.status().contains(Status::INEXACT) || *x > Decimal::new(-5, 1) {
        return false;
    }
    let gap = cx.add(x, &Decimal::from(evaluate::nearest(x)));
    !gap.is_zero() && gap.adjusted() + (cx.precision() as i64) < p as i64 + 8
}

/// At a pole ψ tends to +∞ from the left and −∞ from the right.
/// On each branch ψ increases. A gap exists in the enclosure only
/// when the two outward-rounded finite endpoints prove it.
fn image(
    lo: &Decimal,
    hi: &Decimal,
    location: Branches,
    out: Context,
) -> Result<SetImage, RealError> {
    if *lo < Decimal::from(-64) {
        return Err(RealError::Limit);
    }
    let low = || Ok::<_, RealError>(endpoint(lo, out)?.into_bounds().0);
    let high = || Ok::<_, RealError>(endpoint(hi, out)?.into_bounds().1);
    let partial = match location {
        Branches::Regular => {
            let y = if lo == hi {
                endpoint(lo, out)?
            } else {
                Bounds::new(low()?, high()?)?
            };
            return Ok(SetImage::Defined(y));
        }
        Branches::One(t) => match (*lo < t, *hi > t) {
            (false, false) => return Ok(SetImage::Undefined),
            (true, false) => PartialRange::AtLeast(low()?),
            (false, true) => PartialRange::AtMost(high()?),
            (true, true) => {
                let right_lower = low()?;
                let left_upper = high()?;
                if left_upper < right_lower {
                    PartialRange::Split {
                        left_upper,
                        right_lower,
                    }
                } else {
                    PartialRange::Entire
                }
            }
        },
        Branches::Entire => PartialRange::Entire,
        Branches::Retry => return Err(RealError::Unresolved),
    };
    Ok(SetImage::Partial(partial))
}

impl RealSet {
    /// Enclose real digamma ψ(x) = Γ′(x)/Γ(x). Exclude the poles at
    /// nonpositive integers. A measurement containing a pole and valid
    /// values gives a ray, two disjoint rays or the entire real line.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// let hi = Decimal::new(-57721, 5);
    /// assert_eq!(x.digamma_at(5)?, SetImage::Partial(PartialRange::AtMost(hi)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires 1 through 128 output digits and x ≥ −64. Unsupported
    /// work or a certification failure gives [`RealError::Limit`].
    /// If only projection introduces a pole at 8192 digits, returns
    /// [`RealError::Unresolved`]. Arithmetic failures propagate.
    pub fn digamma_at(&self, precision: usize) -> Result<SetImage, RealError> {
        if !(1..=128).contains(&precision) {
            return Err(RealError::Limit);
        }
        let out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let b = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(i) => {
                let (lo, hi) = i.as_bounds();
                return image(lo, hi, branches(self, lo, hi), out);
            }
            Self::Ball(b) if b.is_singleton() => {
                let x = b.center();
                return image(x, x, branches(self, x, x), out);
            }
            Self::Ball(b) => b,
        };
        let mut digits = precision + 16;
        loop {
            let work = Context::new(digits).map_err(|_| RealError::Limit)?;
            let mut down = work.with_rounding(Rounding::Floor);
            let mut up = work.with_rounding(Rounding::Ceiling);
            let lo = down.sub(b.center(), b.radius());
            let hi = up.add(b.center(), b.radius());
            if !lo.is_finite() || !hi.is_finite() || lo < Decimal::from(-64) {
                return Err(RealError::Limit);
            }
            let location = branches(self, &lo, &hi);
            if digits == PROJECTION
                || matches!(location, Branches::Entire)
                || !(matches!(location, Branches::Retry)
                    || near(&lo, down, precision)
                    || near(&hi, up, precision))
            {
                return image(&lo, &hi, location, out);
            }
            digits = (2 * digits).min(PROJECTION);
        }
    }
}
