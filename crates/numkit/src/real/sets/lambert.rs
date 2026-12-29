//! Real Lambert W branches on measurements. Decide the irrational
//! branch boundary separately from the open zero of the lower branch.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Maximum working digits for domain comparisons and ball projection.
const WORK: usize = Context::MAX_PRECISION;

/// Location of the original measurement relative to −1/e.
enum Domain {
    /// Entirely to the left.
    Outside,
    /// Reaches both sides.
    Crossing,
    /// Entirely to the right.
    Inside,
}

/// Test the original measurement, without using rounded endpoints.
fn contains(x: &RealSet, point: Decimal) -> bool {
    match x {
        RealSet::Empty => false,
        RealSet::Interval(i) => i.contains(point),
        RealSet::Ball(b) => b.contains(&point),
    }
}

/// Given l < −1/e < h, one outward endpoint can prove exclusion
/// or full coverage. Crossing requires exact membership of both l
/// and h so that outward projection cannot introduce a partial domain.
fn classify(x: &RealSet, lo: &Decimal, hi: &Decimal, l: Decimal, h: Decimal) -> Option<Domain> {
    if *hi <= l {
        Some(Domain::Outside)
    } else if *lo >= h {
        Some(Domain::Inside)
    } else if contains(x, l) && contains(x, h) {
        Some(Domain::Crossing)
    } else {
        None
    }
}

/// Use 1/4 < 1/e < 1/2 before requesting certified exponentials.
/// The inequalities at the decimal bounds are strict since e is irrational.
fn domain(
    x: &RealSet,
    lo: &Decimal,
    hi: &Decimal,
    work: Context,
) -> Result<Option<Domain>, RealError> {
    let rough = classify(x, lo, hi, Decimal::new(-5, 1), Decimal::new(-25, 2));
    if rough.is_some() {
        return Ok(rough);
    }
    let bound = |mode| {
        let mut cx = work.with_rounding(mode);
        -cx.exp_certified(&-Decimal::ONE)
    };
    let l = bound(Rounding::Ceiling);
    let h = bound(Rounding::Floor);
    if !l.is_finite() || !h.is_finite() || l >= h {
        return Err(RealError::Unresolved);
    }
    Ok(classify(x, lo, hi, l, h))
}

/// Retain exact interval endpoints and singleton balls. A discarded
/// endpoint may overflow outward, but every required point must be finite.
fn project(x: &RealSet, work: Context) -> Result<Option<(Decimal, Decimal)>, RealError> {
    match x {
        RealSet::Empty => Ok(None),
        RealSet::Interval(i) => Ok(Some(i.clone().into_bounds())),
        RealSet::Ball(b) => {
            let (c, r) = (b.center(), b.radius());
            if r.is_zero() {
                return Ok(Some((c.clone(), c.clone())));
            }
            let lo = work.with_rounding(Rounding::Floor).sub(c, r);
            let hi = work.with_rounding(Rounding::Ceiling).add(c, r);
            if lo.is_nan() || hi.is_nan() {
                return Err(RealError::Limit);
            }
            Ok(Some((lo, hi)))
        }
    }
}

/// The scalar kernels verify a branch-specific bracket independently
/// of the Newton proposal before accepting a rounding decision.
fn point(x: &Decimal, lower: bool, mut cx: Context) -> Result<Decimal, RealError> {
    if !x.is_finite() {
        return Err(RealError::Limit);
    }
    let y = if lower {
        cx.lambert_wm1(x)
    } else {
        cx.lambert_w0(x)
    };
    let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE | Status::OVERFLOW;
    if !y.is_finite() || cx.status().intersects(failed) {
        return Err(RealError::Limit);
    }
    Ok(y)
}

/// The principal branch increases and the lower branch decreases.
/// At a clipped left end the exact value on either branch is −1.
fn image(
    lo: &Decimal,
    hi: &Decimal,
    lower: bool,
    pole: bool,
    side: Domain,
    out: Context,
) -> Result<SetImage, RealError> {
    let down = out.with_rounding(Rounding::Floor);
    let up = out.with_rounding(Rounding::Ceiling);
    let left = match side {
        Domain::Outside => return Ok(SetImage::Undefined),
        Domain::Crossing => -Decimal::ONE,
        Domain::Inside => point(lo, lower, if lower { up } else { down })?,
    };
    if pole {
        return Ok(SetImage::Partial(PartialRange::AtMost(left)));
    }
    let range = if lower {
        Bounds::new(point(hi, true, down)?, left)?
    } else {
        Bounds::new(left, point(hi, false, up)?)?
    };
    Ok(if matches!(side, Domain::Crossing) {
        SetImage::Partial(PartialRange::Bounded(range))
    } else {
        SetImage::Defined(range)
    })
}

impl RealSet {
    /// Enclose principal Lambert W₀(x), the solution w ≥ −1 of
    /// w exp(w) = x. Its real domain is [−1/e, ∞).
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ZERO)?);
    /// let y = Bounds::new(-Decimal::ONE, Decimal::ZERO)?;
    /// assert_eq!(x.lambert_w0_at(16)?, SetImage::Partial(PartialRange::Bounded(y)));
    /// assert_eq!(x.lambert_wm1_at(16)?, SetImage::Partial(PartialRange::AtMost(-Decimal::ONE)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires a positive precision. Unsupported work or scalar
    /// rounding failure gives [`RealError::Limit`]. A domain comparison
    /// undecided at maximum working precision gives [`RealError::Unresolved`].
    /// Arithmetic failures propagate.
    pub fn lambert_w0_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.lambert(false, precision)
    }

    /// Enclose lower Lambert W₋₁(x), the solution w ≤ −1 of
    /// w exp(w) = x. Its real domain is [−1/e, 0). Approaching zero
    /// from the left gives a lower-unbounded partial image.
    ///
    /// # Errors
    ///
    /// The limits of [`Self::lambert_w0_at`] apply. Returns
    /// [`RealError::Unresolved`] if projection alone still introduces
    /// zero at the working precision cap.
    pub fn lambert_wm1_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.lambert(true, precision)
    }

    /// Refine both the original ball and the irrational threshold.
    fn lambert(&self, lower: bool, precision: usize) -> Result<SetImage, RealError> {
        if !(1..=Context::MAX_PRECISION).contains(&precision) {
            return Err(RealError::Limit);
        }
        let out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let pole = lower && self.contains_zero();
        let mut digits = precision + 24;
        loop {
            let work = Context::new(digits).map_err(|_| RealError::Limit)?;
            let Some((lo, hi)) = project(self, work)? else {
                return Ok(SetImage::Empty);
            };
            if lower && lo >= Decimal::ZERO {
                return Ok(SetImage::Undefined);
            }
            let rounded_zero = lower && !pole && hi.is_zero();
            if !rounded_zero && let Some(side) = domain(self, &lo, &hi, work)? {
                return image(&lo, &hi, lower, pole, side, out);
            }
            if digits == WORK {
                return Err(RealError::Unresolved);
            }
            digits = (2 * digits).min(WORK);
        }
    }
}
