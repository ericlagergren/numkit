//! Gaussian error functions with a signed alternating-series remainder.
#[cfg(feature = "real")]
mod inverse;
pub(super) mod normal;

pub(crate) use normal::mills_ratio;

#[cfg(feature = "real")]
use crate::real::{RealSet, SetImage};
use crate::{
    ConversionError, FloatContext,
    real::{Bounds, Limits, Real, RealEndpoint, RealError, adaptive::Meter, series},
};

impl<T: RealEndpoint> Real<T> {
    /// Gaussian error function. Large arguments use the direct normal tail.
    ///
    /// ```
    /// use numkit::real::DecimalReal;
    /// assert_eq!(DecimalReal::from(1).erf().enclose(5)?.to_string(), "[0.84270, 0.84271]");
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn erf(self) -> Self {
        self.unary(crate::real::UnaryOp::Erf)
    }

    /// Complementary error function.
    /// Near 8, subtracting from one can require additional working digits.
    pub fn erfc(self) -> Self {
        self.unary(crate::real::UnaryOp::Erfc)
    }
}

#[cfg(feature = "real")]
impl<T: RealEndpoint> RealSet<T> {
    /// Enclose the Gaussian error function over the original measurement.
    /// Both interval and ball inputs use monotonicity at the endpoints.
    ///
    /// # Errors
    ///
    /// Requires a positive output precision with room for working digits.
    /// Arithmetic and series limits also propagate.
    pub fn erf_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.gaussian(precision, |x, c, m| {
            crate::real::adaptive::run!(point(x, false, c, m))
        })
    }

    /// Enclose the complementary error function over the measurement.
    /// Apply the complement at working precision before rounding outward.
    ///
    /// # Errors
    ///
    /// The precision and argument limits are the same as for [Self::erf_at].
    pub fn erfc_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.gaussian(precision, |x, c, m| {
            crate::real::adaptive::run!(point(x, true, c, m))
        })
    }

    /// Apply a monotone Gaussian kernel.
    fn gaussian(
        &self,
        precision: usize,
        op: crate::real::Unary<T>,
    ) -> Result<SetImage<T>, RealError> {
        if !(1..=T::MAX_WORK).contains(&precision) {
            return Err(RealError::Limit);
        }
        // Guard cancellation near 8 in the alternating sum and in 1 - erf.
        // Containment depends on outward rounding, never on the guard count.
        let work = precision + if T::RADIX == 2 { 240 } else { 72 };
        let mut cx = T::Context::new(work).map_err(|_| RealError::Limit)?;
        let Some(x) = self.bounds(&mut cx)? else {
            return Ok(SetImage::Empty);
        };
        let mut meter = Meter::new(Limits::new(work));
        let result = op(&x, &mut cx, &mut meter)?;
        let mut out = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(result.round_with(&mut out)?))
    }
}

/// For a lazy point outside the central series, use erfc(x) = 2 Q(√2 x).
/// Keep this dispatch separate from the central series used by Q itself.
pub(super) async fn point<T: RealEndpoint>(
    x: &Bounds<T>,
    complement: bool,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let (lo, hi) = x.as_bounds();
    if lo >= &T::from(-8) && hi <= &T::from(8) {
        let value = erf(x, cx, meter).await?;
        return if complement {
            one_minus(&value, cx)
        } else {
            Ok(value)
        };
    }
    let two = Bounds::singleton(T::from(2))?;
    let arg = x.mul_with(&two.sqrt_with(cx)?, cx)?;
    let tail = normal::sf_kernel(&arg, cx, meter)
        .await?
        .mul_with(&two, cx)?;
    if complement {
        Ok(tail)
    } else {
        one_minus(&tail, cx)
    }
}

/// Form a probability's complement with outward rounding.
fn one_minus<T: RealEndpoint>(x: &Bounds<T>, cx: &mut T::Context) -> Result<Bounds<T>, RealError> {
    Ok(Bounds::singleton(T::ONE)?.sub_with(x, cx)?)
}

/// Enclose erf(x).
pub(in crate::real) async fn erf<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let (lo, hi) = x.as_bounds();
    if lo > &T::from(8) || hi < &T::from(-8) {
        return Err(RealError::Limit);
    }
    if lo < &T::from(-8) || hi > &T::from(8) {
        return Err(RealError::Unresolved);
    }
    if x.is_singleton() && x.contains_zero() {
        return Ok(x.clone());
    }

    // The derivative is always positive. Evaluate each distinct endpoint
    // with the same outward enclosure of the normalizing constant.
    let pi = series::pi_kernel(cx, meter).await?;
    if pi.as_bounds().0 <= &T::ZERO {
        return Err(RealError::Unresolved);
    }
    let factor = erf_factor(&pi, cx)?;
    let mut lower = None;
    let count = if lo == hi { 1 } else { 2 };
    for t in [lo, hi].into_iter().take(count) {
        let estimate = endpoint(t, &factor, cx, meter).await?;
        if lo == hi {
            return Ok(estimate);
        }
        if let Some(lo) = lower {
            return Ok(Bounds::new(lo, estimate.into_bounds().1)?);
        }
        lower = Some(estimate.into_bounds().0);
    }
    Err(RealError::Unresolved)
}

/// Enclose the normalizing constant 2/√π.
fn erf_factor<T: RealEndpoint>(
    pi: &Bounds<T>,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    Ok(Bounds::singleton(T::from(2))?.div_with(&pi.sqrt_with(cx)?, cx)?)
}

/// erf at one point. `factor` encloses the normalizing constant.
async fn endpoint<T: RealEndpoint>(
    t: &T,
    factor: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    if t.is_zero() {
        return Ok(Bounds::singleton(t.clone())?);
    }
    let x = Bounds::singleton(t.try_abs()?)?;
    let square = x.square_with(cx)?;
    meter.term().await?;
    let mut power = Bounds::singleton(T::ONE)?;
    let mut sum = power.clone();
    // Context::MAX_PRECISION leaves room for 2*n+1 in u64.
    // The extra terms cover initial growth up to x² = 64.
    for n in 1..=4 * cx.precision() as u64 + 512 {
        meter.term().await?;
        if erf_term(&square, &mut power, &mut sum, n, cx)? {
            return erf_finish(&sum, &x, factor, t.is_sign_negative(), cx);
        }
    }
    Err(RealError::Limit)
}

/// Add a term or the signed remainder of the alternating series.
fn erf_term<T: RealEndpoint>(
    square: &Bounds<T>,
    power: &mut Bounds<T>,
    sum: &mut Bounds<T>,
    n: u64,
    cx: &mut T::Context,
) -> Result<bool, RealError> {
    *power = power
        .mul_with(square, cx)?
        .div_with(&Bounds::singleton(T::from(n))?, cx)?;
    let term = power.div_with(&Bounds::singleton(T::from(2 * n + 1))?, cx)?;
    let upper = term.as_bounds().1;
    // a_n = x^(2n)/(n! (2n+1)). The ratio a_(n+1)/a_n is at
    // most x²/(n+1). Prove this is <= 1 before using the alternating
    // remainder. The small-term test controls accuracy only.
    let stop = (upper.is_zero() || upper.adjusted() < -(cx.precision() as i64))
        && square.as_bounds().1 <= &T::from(n + 1);
    let next = if stop {
        Bounds::new(T::ZERO, upper.clone())?
    } else {
        term
    };
    *sum = if n.is_multiple_of(2) {
        sum.add_with(&next, cx)?
    } else {
        sum.sub_with(&next, cx)?
    };
    Ok(stop)
}

/// Normalize the series, intersect with its known range, and reflect.
fn erf_finish<T: RealEndpoint>(
    sum: &Bounds<T>,
    x: &Bounds<T>,
    factor: &Bounds<T>,
    negative: bool,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    let positive = sum
        .mul_with(x, cx)?
        .mul_with(factor, cx)?
        .intersection(Bounds::new(T::ZERO, T::ONE)?)
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))?;
    if negative {
        Ok(positive.try_neg()?)
    } else {
        Ok(positive)
    }
}
