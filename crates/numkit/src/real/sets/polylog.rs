//! Real polylogarithms of positive integer order over measurements.

use crate::{
    Ball, Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Maximum precision of the outward ball projection near the Li₁ pole.
const PROJECTION: usize = 8192;

/// Evaluate only required finite endpoints, using the scalar kernel's
/// directed bounds. Underflow can still provide a valid enclosure.
fn point(s: u32, x: &Decimal, mut cx: Context) -> Result<Decimal, RealError> {
    let y = cx.polylog(s, x);
    let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW;
    if !y.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    Ok(y)
}

/// A rounded endpoint near one may lose significant digits in 1−x.
/// Retry from the original ball when fewer than eight guard digits
/// remain for the logarithm. An exact contact needs no upper value.
fn project(
    ball: &Ball<Decimal>,
    logarithm: bool,
    meets_one: bool,
    p: usize,
) -> Result<(Decimal, Decimal), RealError> {
    let (c, r) = (ball.center(), ball.radius());
    let mut digits = p + 16;
    loop {
        let work = Context::new(digits).map_err(|_| RealError::Limit)?;
        let mut down = work.with_rounding(Rounding::Floor);
        let mut up = work.with_rounding(Rounding::Ceiling);
        let lo = down.sub(c, r);
        let hi = up.add(c, r);
        // An overflow to +∞ above the cut only affects discarded data.
        if !lo.is_finite() || hi.is_nan() {
            return Err(RealError::Limit);
        }
        let near = |x: &Decimal, mut cx: Context| {
            if !cx.status().contains(Status::INEXACT)
                || *x < Decimal::new(5, 1)
                || *x > Decimal::ONE
            {
                return false;
            }
            let gap = cx.sub(&Decimal::ONE, x);
            gap.is_zero() || gap.adjusted() + (digits as i64) < p as i64 + 8
        };
        if !logarithm || digits == PROJECTION || !(near(&lo, down) || (!meets_one && near(&hi, up)))
        {
            return Ok((lo, hi));
        }
        digits = (2 * digits).min(PROJECTION);
    }
}

/// All supported orders are increasing in x. The pole at one is open
/// only at order one. Above the cut there are no real values.
fn image(
    s: u32,
    lo: &Decimal,
    hi: &Decimal,
    meets_one: bool,
    out: Context,
) -> Result<SetImage, RealError> {
    if *lo > Decimal::ONE || (*lo == Decimal::ONE && (s == 1 || !meets_one)) {
        return Ok(SetImage::Undefined);
    }
    if s >= 3 && *lo < -Decimal::ONE {
        return Err(RealError::Limit);
    }
    let left = point(s, lo, out.with_rounding(Rounding::Floor))?;
    if s == 1 {
        if meets_one {
            return Ok(SetImage::Partial(PartialRange::AtLeast(left)));
        }
        if *hi >= Decimal::ONE {
            return Err(RealError::Unresolved);
        }
    }
    let clipped = *hi > Decimal::ONE;
    let last = if clipped { &Decimal::ONE } else { hi };
    let right = point(s, last, out.with_rounding(Rounding::Ceiling))?;
    let y = Bounds::new(left, right)?;
    Ok(if clipped {
        SetImage::Partial(PartialRange::Bounded(y))
    } else {
        SetImage::Defined(y)
    })
}

impl RealSet {
    /// Enclose Liₛ(x) over the real part of a measurement's domain.
    /// For s = 1 the function −ln(1−x) is defined for x < 1. Higher
    /// orders also include x = 1, where the value is ζ(s).
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// assert_eq!(x.polylog_at(1, 12)?, SetImage::Partial(PartialRange::AtLeast(Decimal::ZERO)));
    /// assert!(matches!(x.polylog_at(2, 12)?, SetImage::Defined(_)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires s in 1..=64, 1 through 128 output digits, and x ≥ −1
    /// for s ≥ 3. Unsupported work or refused scalar rounding gives
    /// [`RealError::Limit`]. If only outward ball projection introduces
    /// the logarithmic pole after 8192 digits, returns [`RealError::Unresolved`].
    /// Arithmetic failures propagate.
    pub fn polylog_at(&self, s: u32, precision: usize) -> Result<SetImage, RealError> {
        if !(1..=64).contains(&s) || !(1..=128).contains(&precision) {
            return Err(RealError::Limit);
        }
        let out = Context::new(precision).map_err(|_| RealError::Limit)?;
        match self {
            Self::Empty => Ok(SetImage::Empty),
            Self::Interval(i) => {
                let (lo, hi) = i.as_bounds();
                image(s, lo, hi, i.contains(Decimal::ONE), out)
            }
            Self::Ball(b) => {
                let meets_one = b.contains(&Decimal::ONE);
                if *b.center() > Decimal::ONE && !meets_one {
                    return Ok(SetImage::Undefined);
                }
                if b.is_singleton() {
                    return image(s, b.center(), b.center(), meets_one, out);
                }
                let (lo, hi) = project(b, s == 1, meets_one, precision)?;
                image(s, &lo, &hi, meets_one, out)
            }
        }
    }
}
