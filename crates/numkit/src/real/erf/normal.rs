//! Standard normal probabilities with a positive continued fraction in the tails.
pub(in crate::real) mod inverse;

#[cfg(feature = "real")]
use crate::real::{RealSet, SetImage};
use crate::{
    ConversionError, FloatContext,
    real::{Bounds, Real, RealEndpoint, RealError, adaptive::Meter, series},
};

impl<T: RealEndpoint> Real<T> {
    /// Standard normal cumulative probability Φ(x).
    ///
    /// ```
    /// use numkit::real::DecimalReal;
    /// assert_eq!(DecimalReal::from(1).normal_cdf().enclose(5)?.to_string(), "[0.84134, 0.84135]");
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn normal_cdf(self) -> Self {
        self.unary(crate::real::UnaryOp::NormalCdf)
    }

    /// Standard normal survival probability Φ(−x).
    /// For a small tail, choose an absolute width below the tail. Computing one
    /// minus an already rounded CDF can erase all significant digits.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Accuracy, DecimalReal};
    /// let goal = Accuracy::absolute(Decimal::new(1, 370));
    /// let mut eval = DecimalReal::from(40).normal_sf().evaluator();
    /// let tail = loop {
    ///     eval.step()?;
    ///     if let Some(b) = eval.bounds()
    ///         && goal.satisfied(b, &mut { numkit::Context::DEFAULT })? {
    ///         break b.clone();
    ///     }
    /// };
    /// let (lo, hi) = tail.into_bounds();
    /// assert!(lo > Decimal::new(365, 352) && hi < Decimal::new(366, 352));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn normal_sf(self) -> Self {
        self.unary(crate::real::UnaryOp::NormalSf)
    }
}

#[cfg(feature = "real")]
impl<T: RealEndpoint> RealSet<T> {
    /// Enclose the standard normal CDF over an interval or ball.
    ///
    /// # Errors
    ///
    /// Requires positive precision and room for working digits. Arithmetic and series limits propagate. Precision
    /// controls the output grid, without a guarantee of adjacent bounds.
    pub fn normal_cdf_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.gaussian(precision, cdf)
    }

    /// Enclose the decreasing standard normal survival function Φ(−x).
    /// Compute the small right tail directly at working precision.
    ///
    /// # Errors
    ///
    /// The precision and argument limits are those of [Self::normal_cdf_at].
    pub fn normal_sf_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.gaussian(precision, sf)
    }
}

/// Enclose the standard normal distribution function.
pub(in crate::real) fn cdf<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    crate::real::adaptive::run!(cdf_kernel(x, cx, meter))
}

/// Point-pass continuation for the same kernel.
pub(in crate::real) async fn cdf_kernel<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    sf_kernel(&x.clone().try_neg()?, cx, meter).await
}

/// Enclose the standard normal upper tail probability.
pub(in crate::real) fn sf<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    crate::real::adaptive::run!(sf_kernel(x, cx, meter))
}

/// Point-pass continuation for the same kernel.
pub(in crate::real) async fn sf_kernel<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let (lo, hi) = x.as_bounds();
    if lo >= &-T::from(10) && hi <= &T::from(10) {
        return central(x, cx, meter).await;
    }
    // The upper argument gives the lower tail probability.
    let lower = endpoint(hi, cx, meter).await?;
    if lo == hi {
        return Ok(lower);
    }
    let upper = endpoint(lo, cx, meter).await?;
    Ok(Bounds::new(lower.into_bounds().0, upper.into_bounds().1)?)
}

/// Upper tail probability near the center, from erfc(x/√2)/2.
async fn central<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let t = central_argument(x, cx)?;
    let value = super::erf(&t, cx, meter).await?;
    central_probability(&value, cx)
}

/// Argument of the error function used for normal probabilities near zero.
fn central_argument<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    let two = Bounds::singleton(T::from(2))?;
    Ok(x.div_with(&two.sqrt_with(cx)?, cx)?)
}

/// Convert an error function enclosure to an upper tail probability.
fn central_probability<T: RealEndpoint>(
    erf: &Bounds<T>,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    let complement = super::one_minus(erf, cx)?;
    Ok(complement.div_with(&Bounds::singleton(T::from(2))?, cx)?)
}

/// Upper tail probability at one point.
async fn endpoint<T: RealEndpoint>(
    t: &T,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let magnitude = t.try_abs()?;
    if magnitude <= T::from(10) {
        return central(&Bounds::singleton(t.clone())?, cx, meter).await;
    }
    if magnitude >= T::from(10_000_000_000u64) {
        return tiny_tail(t.is_sign_negative(), cx);
    }
    tail_endpoint(magnitude, t.is_sign_negative(), cx, meter).await
}

/// Bound the tail beyond the argument range that can be safely squared.
fn tiny_tail<T: RealEndpoint>(reflect: bool, cx: &mut T::Context) -> Result<Bounds<T>, RealError> {
    // Q(t) < exp(-t²/2) < 10^-p for t² > 6p. At enormous
    // arguments a width of one working unit avoids squaring overflow.
    let tiny = Bounds::new(
        T::ZERO,
        T::unit(cx.precision() as i64 - 1 - cx.exponents().0)?,
    )?;
    if reflect {
        super::one_minus(&tiny, cx)
    } else {
        Ok(tiny)
    }
}

/// Upper tail probability outside the central error-function series.
async fn tail_endpoint<T: RealEndpoint>(
    magnitude: T,
    reflect: bool,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let x = Bounds::singleton(magnitude)?;
    let power = tail_power(&x, cx)?;
    let ratio = mills_ratio_kernel(&x, cx, meter).await?;
    let pi = series::pi_kernel(cx, meter).await?;
    if pi.as_bounds().0 <= &T::ZERO {
        return Err(RealError::Unresolved);
    }
    let divisor = Bounds::singleton(T::from(2))?
        .mul_with(&pi, cx)?
        .sqrt_with(cx)?;
    let exponential = series::exp_kernel(&power, cx, meter).await?;
    tail_probability(&exponential, &ratio, &divisor, reflect, cx)
}

/// Enclose the exponent of the normal density over an argument interval.
fn tail_power<T: RealEndpoint>(x: &Bounds<T>, cx: &mut T::Context) -> Result<Bounds<T>, RealError> {
    let two = Bounds::singleton(T::from(2))?;
    Ok(x.square_with(cx)?.div_with(&two, cx)?.try_neg()?)
}

/// Scale the tail exponential by the Mills ratio and density normalizer.
fn tail_probability<T: RealEndpoint>(
    exponential: &Bounds<T>,
    ratio: &Bounds<T>,
    divisor: &Bounds<T>,
    reflect: bool,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    let probability = exponential
        .mul_with(ratio, cx)?
        .div_with(divisor, cx)?
        .intersection(Bounds::new(T::ZERO, T::from(0.5))?)
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))?;
    if reflect {
        super::one_minus(&probability, cx)
    } else {
        Ok(probability)
    }
}

/// Laplace's continued fraction for the survival probability divided by
/// the density. For J_n = ∫₀^∞ tⁿ exp(−xt − t²/2) dt, integration by parts
/// gives R_n = J_n/J_(n−1) = n/(x + R_(n+1)) and J_0 = 1/(x + R_1).
/// Every R_n is positive, so start with [0, depth/x] for R_depth.
pub(crate) fn mills_ratio<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    crate::real::adaptive::run!(mills_ratio_kernel(x, cx, meter))
}

/// Point-pass continuation for the same kernel.
pub(crate) async fn mills_ratio_kernel<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let one = Bounds::singleton(T::ONE)?;
    let target = cx.precision().saturating_sub(8).max(1);
    let cap = 4 * cx.precision() as u64 + 512;
    let mut depth = 8;
    loop {
        meter.term().await?;
        let mut r = Bounds::new(T::ZERO, T::from(depth))?.div_with(x, cx)?;
        for n in (1..depth).rev() {
            meter.term().await?;
            r = Bounds::singleton(T::from(n))?.div_with(&x.add_with(&r, cx)?, cx)?;
        }
        meter.term().await?;
        let ratio = one.div_with(&x.add_with(&r, cx)?, cx)?;
        let width = ratio.width_with(cx)?;
        // Each depth encloses the exact ratio. The width threshold only
        // controls work. At the cap the caller gets the proven bounds.
        if depth == cap || width.is_zero() || width.adjusted() < -(target as i64) {
            return Ok(ratio);
        }
        depth = (depth * 2).min(cap);
    }
}
