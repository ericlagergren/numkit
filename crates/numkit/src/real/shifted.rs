//! Natural exponential minus one and natural logarithm of one plus x.

#[cfg(feature = "real")]
use crate::real::{PartialRange, RealSet, SetImage};
use crate::{
    FloatContext,
    real::{Bounds, Real, RealEndpoint, RealError, adaptive::Meter, series},
};

impl<T: RealEndpoint> Real<T> {
    /// Build exp(x) − 1 without subtracting nearly equal numbers near zero.
    /// A sufficiently negative argument uses a spacing bound near −1.
    /// Other large arguments have the reduction limit of [Self::exp].
    ///
    /// ```
    /// use numkit::real::DecimalReal;
    /// let y = DecimalReal::from(-1).exp_m1();
    /// assert_eq!(y.enclose(5)?.to_string(), "[-0.63213, -0.63212]");
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn exp_m1(self) -> Self {
        self.unary(crate::real::UnaryOp::ExpM1)
    }

    /// Build ln(1 + x). Evaluation refines an input that might reach −1
    /// and reports [RealError::Domain] if the entire enclosure is at or
    /// below −1. Near zero the odd series avoids cancellation.
    pub fn ln_1p(self) -> Self {
        self.unary(crate::real::UnaryOp::Ln1p)
    }
}

/// On [-1/2, 1], x/(2+x) lies in [-1/3, 1/3]. The metered series
/// checks the rounded argument against its own wider domain.
async fn small_log<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let denominator = Bounds::singleton(T::from(2))?.add_with(x, cx)?;
    let t = x.div_with(&denominator, cx)?;
    let y = series::odd_series_kernel(&t, false, cx, meter).await?;
    Ok(y.add_with(&y, cx)?)
}

/// Exponential minus one, keeping small arguments.
pub(in crate::real) fn exp_m1<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    crate::real::adaptive::run!(exp_m1_kernel(x, cx, meter))
}

/// Point-pass continuation for the same kernel.
pub(in crate::real) async fn exp_m1_kernel<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let (lo, hi) = x.as_bounds();
    if x.is_singleton() && lo.is_zero() {
        return Ok(x.clone());
    }
    let one = Bounds::singleton(T::ONE)?;
    let p = cx.precision();
    // exp(3) > 10. Both exp(x) and this positive proxy are
    // below the spacing immediately above -1 after subtraction.
    if *hi <= -T::from(3 * (p as u64 + 1)) {
        let tiny = Bounds::singleton(T::unit(p as i64 + 1)?)?;
        return Ok(tiny.sub_with(&one, cx)?);
    }
    if *lo >= -T::ONE && *hi <= T::ONE {
        // For t = x/2, exp(x) - 1 = 2 sinh(t) exp(t).
        // The paired series retains the linear term even for
        // inputs below the evaluator's absolute tail threshold.
        let t = x.div_with(&Bounds::singleton(T::from(2))?, cx)?;
        let (s, c) = series::pair_kernel(&t, false, cx, meter).await?;
        let y = s.mul_with(&c.add_with(&s, cx)?, cx)?;
        return Ok(y.add_with(&y, cx)?);
    }
    Ok(series::exp_kernel(x, cx, meter).await?.sub_with(&one, cx)?)
}

/// Logarithm of one plus x, keeping small arguments.
pub(in crate::real) fn ln_1p<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    crate::real::adaptive::run!(ln_1p_kernel(x, cx, meter))
}

/// Point-pass continuation for the same kernel.
pub(in crate::real) async fn ln_1p_kernel<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let (lo, hi) = x.as_bounds();
    if *hi <= -T::ONE {
        return Err(RealError::Domain);
    }
    if *lo <= -T::ONE {
        return Err(RealError::Unresolved);
    }
    if x.is_singleton() && lo.is_zero() {
        return Ok(x.clone());
    }
    if *lo >= T::from(-0.5) && *hi <= T::ONE {
        return small_log(x, cx, meter).await;
    }
    let one = Bounds::singleton(T::ONE)?;
    if *lo >= T::ONE {
        // Avoid overflow from x + 1. Both terms enclose the
        // entire input, including the decreasing correction.
        let reciprocal = one.div_with(x, cx)?;
        let correction = small_log(&reciprocal, cx, meter).await?;
        return Ok(series::ln_kernel(x, cx, meter)
            .await?
            .add_with(&correction, cx)?);
    }
    series::ln_kernel(&one.add_with(x, cx)?, cx, meter).await
}
#[cfg(feature = "real")]
impl<T: RealEndpoint> RealSet<T> {
    /// Enclose exp(x) − 1 for every value in the measurement.
    /// A finite lower bound can round down to the limiting value −1.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision, arithmetic overflow or exhausted precision.
    pub fn exp_m1_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        let mut cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        // Below the cutoff all values have the same p-digit enclosure.
        // Clamp before arithmetic so a discarded endpoint cannot overflow.
        let cut = -T::from(3 * (precision + 1));
        let x = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(x) if *x.as_bounds().0 <= cut => {
                let hi = x.as_bounds().1;
                if *hi <= cut {
                    Bounds::singleton(cut)?
                } else {
                    Bounds::new(cut, hi.clone())?.round_with(&mut cx)?
                }
            }
            Self::Ball(b) if *b.center() <= cut => {
                if b.contains(&cut) {
                    let c = Bounds::singleton(b.center().clone())?;
                    let r = Bounds::singleton(b.radius().clone())?;
                    let hi = c.add_with(&r, &mut cx)?.into_bounds().1;
                    Bounds::new(cut, hi)?
                } else {
                    Bounds::singleton(cut)?
                }
            }
            Self::Interval(x) => x.round_with(&mut cx)?,
            Self::Ball(b) => b.interval_with(&mut cx)?,
        };
        Ok(SetImage::Defined(T::monotone(
            &x,
            &mut cx,
            Bounds::exp_m1_with,
            exp_m1,
        )?))
    }

    /// Enclose ln(1 + x) on the part strictly above −1. A measurement
    /// reaching −1 and containing a larger value gives a lower-unbounded ray.
    ///
    /// # Errors
    ///
    /// Returns [RealError::Unresolved] if rounding alone added −1 to
    /// the input. Other limits are those of [Self::exp_m1_at].
    pub fn ln_1p_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        let mut cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        let x = match self {
            Self::Empty => return Ok(SetImage::Empty),
            Self::Interval(x) => {
                let (lo, hi) = x.as_bounds();
                if *hi <= -T::ONE {
                    return Ok(SetImage::Undefined);
                }
                if *lo <= -T::ONE {
                    let upper = Bounds::singleton(hi.clone())?.round_with(&mut cx)?;
                    return ray(upper, &mut cx);
                }
                x.round_with(&mut cx)?
            }
            Self::Ball(b) if b.contains(&-T::ONE) => {
                // Evaluate only the upper endpoint. The discarded lower
                // endpoint can be outside the arithmetic range.
                let c = Bounds::singleton(b.center().clone())?;
                let r = Bounds::singleton(b.radius().clone())?;
                return ray(c.add_with(&r, &mut cx)?, &mut cx);
            }
            Self::Ball(b) if *b.center() < -T::ONE => return Ok(SetImage::Undefined),
            Self::Ball(b) => b.interval_with(&mut cx)?,
        };
        if *x.as_bounds().0 <= -T::ONE {
            return Err(RealError::Unresolved);
        }
        Ok(SetImage::Defined(T::monotone(
            &x,
            &mut cx,
            Bounds::ln_1p_with,
            ln_1p,
        )?))
    }
}

/// The original measurement contains −1. Rounding the upper endpoint
/// upward preserves the strict comparison with this representable pole.
#[cfg(feature = "real")]
fn ray<T: RealEndpoint>(
    endpoint: Bounds<T>,
    cx: &mut T::Context,
) -> Result<SetImage<T>, RealError> {
    let hi = endpoint.into_bounds().1;
    if hi <= -T::ONE {
        return Ok(SetImage::Undefined);
    }
    let y = T::monotone(&Bounds::singleton(hi)?, cx, Bounds::ln_1p_with, ln_1p)?;
    Ok(SetImage::Partial(PartialRange::AtMost(y.into_bounds().1)))
}
