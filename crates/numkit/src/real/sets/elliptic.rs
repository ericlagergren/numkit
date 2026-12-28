//! Legendre elliptic integrals with independent real measurements.
//! K and Π have open poles where E has a closed endpoint.

mod incomplete;
mod third;

use crate::{
    Ball, Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Digit cap for projecting either end near m = 1.
const PROJECTION: usize = 8192;

/// Test whether rounding a parameter near one could leave fewer
/// than eight guard digits in its complement.
fn lost_digits(x: &Decimal, mut cx: Context, digits: usize, p: usize) -> bool {
    if !cx.status().contains(Status::INEXACT) || *x < Decimal::new(5, 1) || *x > Decimal::ONE {
        return false;
    }
    let gap = cx.sub(&Decimal::ONE, x);
    gap.is_zero() || gap.adjusted() + (digits as i64) < p as i64 + 8
}

/// Always restart from the original center and radius. Ignore the
/// upper parameter for refinement when exact membership proves contact.
fn project(b: &Ball<Decimal>, meets_one: bool, p: usize) -> Result<(Decimal, Decimal), RealError> {
    let mut digits = p + 16;
    loop {
        let cx = Context::new(digits).map_err(|_| RealError::Limit)?;
        let mut down = cx.with_rounding(Rounding::Floor);
        let mut up = cx.with_rounding(Rounding::Ceiling);
        let lo = down.sub(b.center(), b.radius());
        let hi = up.add(b.center(), b.radius());
        // An upper overflow lies entirely on the discarded side.
        if !lo.is_finite() || hi.is_nan() {
            return Err(RealError::Limit);
        }
        if digits == PROJECTION
            || !(lost_digits(&lo, down, digits, p)
                || (!meets_one && lost_digits(&hi, up, digits, p)))
        {
            return Ok((lo, hi));
        }
        digits = (digits * 2).min(PROJECTION);
    }
}

/// Accept only finite, directed scalar results. The scalar kernel
/// bounds the AGM and, for E, the remaining positive corrections.
fn point(m: &Decimal, second: bool, mut cx: Context) -> Result<Decimal, RealError> {
    let y = if second {
        cx.elliptic_e(m)
    } else {
        cx.elliptic_k(m)
    };
    checked(y, cx)
}

/// Propagate failures of the scalar rounding test for all three kinds.
fn checked(y: Decimal, cx: Context) -> Result<Decimal, RealError> {
    let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW;
    if !y.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    Ok(y)
}

/// K increases and E decreases. The comparisons lo < 1 and hi > 1
/// survive outward rounding because 1 is exactly representable.
fn image(
    lo: &Decimal,
    hi: &Decimal,
    meets_one: bool,
    second: bool,
    cx: Context,
) -> Result<SetImage, RealError> {
    if *lo > Decimal::ONE || (*lo == Decimal::ONE && (!second || !meets_one)) {
        return Ok(SetImage::Undefined);
    }
    let down = cx.with_rounding(Rounding::Floor);
    let up = cx.with_rounding(Rounding::Ceiling);
    if second {
        let min = if *hi >= Decimal::ONE {
            Decimal::ONE
        } else {
            point(hi, true, down)?
        };
        let range = Bounds::new(min, point(lo, true, up)?)?;
        return Ok(if *hi > Decimal::ONE {
            SetImage::Partial(PartialRange::Bounded(range))
        } else {
            SetImage::Defined(range)
        });
    }
    if !meets_one && *hi >= Decimal::ONE {
        return Err(RealError::Unresolved);
    }
    let min = point(lo, false, down)?;
    if meets_one {
        return Ok(SetImage::Partial(PartialRange::AtLeast(min)));
    }
    Ok(SetImage::Defined(Bounds::new(min, point(hi, false, up)?)?))
}

impl RealSet {
    /// Enclose the complete elliptic integral K(m) of the first kind.
    /// The measured argument is the parameter (squared modulus), m < 1.
    /// Approaching 1 from below gives a partial upper ray.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let m = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// let left = Decimal::new(15707, 4);
    /// assert_eq!(m.elliptic_k_at(5)?, SetImage::Partial(PartialRange::AtLeast(left)));
    /// assert!(matches!(m.elliptic_e_at(5)?, SetImage::Defined(_)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires 1 through 512 output digits. Unsupported work or scalar
    /// rounding failure gives [`RealError::Limit`]. If only ball projection
    /// introduces the pole at 8192 digits, returns [`RealError::Unresolved`].
    /// Arithmetic errors propagate.
    pub fn elliptic_k_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.elliptic_image(false, precision)
    }

    /// Enclose the complete elliptic integral E(m) of the second kind.
    /// The parameter m may be negative or equal to 1, where E(1) = 1.
    /// A measurement extending above 1 is clipped to m ≤ 1.
    ///
    /// # Errors
    ///
    /// The precision and work limits of [`Self::elliptic_k_at`] apply.
    /// The closed endpoint always supplies a finite lower bound.
    pub fn elliptic_e_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.elliptic_image(true, precision)
    }

    /// Preserve exact interval endpoints and zero-radius balls.
    fn elliptic_image(&self, second: bool, p: usize) -> Result<SetImage, RealError> {
        if !(1..=512).contains(&p) {
            return Err(RealError::Limit);
        }
        let cx = Context::new(p).map_err(|_| RealError::Limit)?;
        match self {
            Self::Empty => Ok(SetImage::Empty),
            Self::Interval(i) => {
                let (lo, hi) = i.as_bounds();
                image(lo, hi, i.contains(Decimal::ONE), second, cx)
            }
            Self::Ball(b) => {
                let meets_one = b.contains(&Decimal::ONE);
                if *b.center() > Decimal::ONE && !meets_one {
                    return Ok(SetImage::Undefined);
                }
                if b.is_singleton() {
                    return image(b.center(), b.center(), meets_one, second, cx);
                }
                let (lo, hi) = project(b, meets_one, p)?;
                image(&lo, &hi, meets_one, second, cx)
            }
        }
    }
}
