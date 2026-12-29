//! Measured real exponential integrals and their behavior at zero.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// The scalar series supports both signs through magnitude 128.
const LIMIT: Decimal = Decimal::new(128, 0);

/// Destination and outward ball projection contexts.
fn contexts(precision: usize) -> Result<(Context, Context), RealError> {
    if !(1..=Context::MAX_PRECISION).contains(&precision) {
        return Err(RealError::Limit);
    }
    let out = Context::new(precision).map_err(|_| RealError::Limit)?;
    let work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
    Ok((out, work))
}

/// Directed scalar value away from a singularity. The order is absent
/// for Ei and present for the generalized integral.
fn point(order: Option<u32>, x: &Decimal, mut cx: Context) -> Result<Decimal, RealError> {
    let y = match order {
        None => cx.ei(x),
        Some(n) => cx.expint(n, x),
    };
    let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW;
    if !y.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    Ok(y)
}

/// Each nonempty side of zero has the same infinite lower limit.
/// Take the larger of the endpoint maxima when both sides occur.
fn singular(lo: &Decimal, hi: &Decimal, up: Context) -> Result<SetImage, RealError> {
    let high = match (lo.is_zero(), hi.is_zero()) {
        (true, true) => return Ok(SetImage::Undefined),
        (false, true) => point(None, lo, up)?,
        (true, false) => point(None, hi, up)?,
        (false, false) => {
            let a = point(None, lo, up)?;
            let b = point(None, hi, up)?;
            if a > b { a } else { b }
        }
    };
    Ok(SetImage::Partial(PartialRange::AtMost(high)))
}

impl RealSet {
    /// Enclose the real exponential integral Ei(x) on a measured set.
    /// Zero is excluded. Measurements containing zero and other points
    /// have a lower-unbounded partial image.
    ///
    /// # Errors
    ///
    /// Requires x ≥ −128 and positive precision. Unsupported
    /// work or undecided scalar rounding gives [`RealError::Limit`].
    /// If rounding alone introduces zero, returns [`RealError::Unresolved`].
    /// Arithmetic failures propagate.
    pub fn ei_at(&self, precision: usize) -> Result<SetImage, RealError> {
        let (out, mut work) = contexts(precision)?;
        let x = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(x) => x.clone(),
            Self::Ball(b) if b.is_singleton() => Bounds::singleton(b.center().clone())?,
            Self::Ball(b) => {
                // A center below −128 is already outside the supported
                // range. A center or radius ≥ 10^19 then forces either
                // an unsupported negative end or overflow of Ei.
                let huge = Decimal::new(1, -19);
                if *b.center() < -LIMIT || *b.center() >= huge || *b.radius() >= huge {
                    return Err(RealError::Limit);
                }
                b.interval_with(&mut work)?
            }
        };
        let (lo, hi) = x.as_bounds();
        if *lo < -LIMIT {
            return Err(RealError::Limit);
        }
        let up = out.with_rounding(Rounding::Ceiling);
        if self.contains_zero() {
            return singular(lo, hi, up);
        }
        if x.contains_zero() {
            return Err(RealError::Unresolved);
        }
        // Ei'(x) = exp(x)/x, negative on the left and positive on the right.
        let (a, b) = if *hi < Decimal::ZERO {
            (hi, lo)
        } else {
            (lo, hi)
        };
        let lower = point(None, a, out.with_rounding(Rounding::Floor))?;
        let upper = point(None, b, up)?;
        Ok(SetImage::Defined(Bounds::new(lower, upper)?))
    }

    /// Enclose Eₙ(x), the integral of exp(−xt)/tⁿ from 1 to infinity,
    /// over a measurement. Negative arguments are excluded. Zero is
    /// excluded at orders 0 and 1 and gives 1/(n−1) at higher orders.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ZERO)?);
    /// assert_eq!(x.expint_at(1, 16)?, SetImage::Undefined);
    /// let one = Bounds::singleton(Decimal::ONE)?;
    /// assert_eq!(x.expint_at(2, 16)?, SetImage::Partial(PartialRange::Bounded(one)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires n ≤ 64, x ≤ 128 and a positive precision.
    /// Unsupported work or undecided scalar rounding gives [`RealError::Limit`].
    /// If rounding alone introduces a pole, returns [`RealError::Unresolved`].
    /// Arithmetic failures propagate.
    pub fn expint_at(&self, n: u32, precision: usize) -> Result<SetImage, RealError> {
        if n > 64 {
            return Err(RealError::Limit);
        }
        let (out, work) = contexts(precision)?;
        // Clip before projection so a discarded negative endpoint cannot
        // overflow. A missing lower bound records a negative original part.
        let (lo, hi) = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(i) => {
                let (a, b) = i.as_bounds();
                if *b < Decimal::ZERO {
                    return Ok(SetImage::Undefined);
                }
                ((*a >= Decimal::ZERO).then(|| a.clone()), b.clone())
            }
            Self::Ball(b) => {
                let (c, r) = (b.center(), b.radius());
                if *c < -r {
                    return Ok(SetImage::Undefined);
                }
                if r.is_zero() {
                    (Some(c.clone()), c.clone())
                } else {
                    let l = (c >= r).then(|| work.with_rounding(Rounding::Floor).sub(c, r));
                    (l, work.with_rounding(Rounding::Ceiling).add(c, r))
                }
            }
        };
        if !hi.is_finite() || hi > LIMIT {
            return Err(RealError::Limit);
        }
        if n < 2 && hi.is_zero() {
            return Ok(SetImage::Undefined);
        }
        let clipped = lo.is_none();
        let first = lo.unwrap_or(Decimal::ZERO);
        let pole = n < 2 && first.is_zero();
        if pole && !self.contains_zero() {
            return Err(RealError::Unresolved);
        }
        // The integrand decreases pointwise as the argument increases.
        let left = point(Some(n), &hi, out.with_rounding(Rounding::Floor))?;
        if pole {
            return Ok(SetImage::Partial(PartialRange::AtLeast(left)));
        }
        let right = point(Some(n), &first, out.with_rounding(Rounding::Ceiling))?;
        let range = Bounds::new(left, right)?;
        Ok(if clipped {
            SetImage::Partial(PartialRange::Bounded(range))
        } else {
            SetImage::Defined(range)
        })
    }
}
