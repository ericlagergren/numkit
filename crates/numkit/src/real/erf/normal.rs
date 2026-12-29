//! Standard normal probabilities with a positive continued fraction in the tails.
pub(in crate::real) mod inverse;

use crate::{
    ConversionError, FloatContext,
    real::{Bounds, Real, RealEndpoint, RealError, RealSet, SetImage, adaptive::Meter, series},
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
    /// For a small tail, use a relative accuracy goal. Computing one
    /// minus an already rounded CDF can erase all significant digits.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Accuracy, DecimalReal};
    /// let goal = Accuracy::relative(Decimal::new(1, 20));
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

impl<T: RealEndpoint> RealSet<T> {
    /// Enclose the standard normal CDF over an interval or ball.
    ///
    /// # Errors
    ///
    /// Requires 1 to 4096 output digits and a measurement enclosed in
    /// [−64, 64]. Arithmetic and series limits propagate. Precision
    /// controls the output grid, without a guarantee of adjacent bounds.
    pub fn normal_cdf_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.gaussian(precision, &T::from(64), cdf)
    }

    /// Enclose the decreasing standard normal survival function Φ(−x).
    /// Compute the small right tail directly at working precision.
    ///
    /// # Errors
    ///
    /// The precision and argument limits are those of [Self::normal_cdf_at].
    pub fn normal_sf_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.gaussian(precision, &T::from(64), sf)
    }
}

/// Enclose the standard normal distribution function.
pub(in crate::real) fn cdf<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    sf(&x.clone().try_neg()?, cx, meter)
}

/// Enclose the standard normal upper tail probability.
pub(in crate::real) fn sf<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    let (lo, hi) = x.as_bounds();
    if !meter.is_point() && (lo > &T::from(64) || hi < &-T::from(64)) {
        return Err(RealError::Limit);
    }
    if !meter.is_point() && (lo < &-T::from(64) || hi > &T::from(64)) {
        return Err(RealError::Unresolved);
    }
    if lo >= &-T::from(10) && hi <= &T::from(10) {
        return central(x, cx, meter);
    }
    // The upper argument gives the lower tail probability.
    let lower = endpoint(hi, cx, meter)?;
    if lo == hi {
        return Ok(lower);
    }
    let upper = endpoint(lo, cx, meter)?;
    Ok(Bounds::new(lower.into_bounds().0, upper.into_bounds().1)?)
}

/// Upper tail probability near the center, from erfc(x/√2)/2.
fn central<T: RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    let two = Bounds::singleton(T::from(2))?;
    let t = x.div_with(&two.sqrt_with(cx)?, cx)?;
    Ok(super::erfc(&t, cx, meter)?.div_with(&two, cx)?)
}

/// Upper tail probability at one point.
fn endpoint<T: RealEndpoint>(
    t: &T,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    let magnitude = t.try_abs()?;
    if magnitude <= T::from(10) {
        return central(&Bounds::singleton(t.clone())?, cx, meter);
    }
    // Q(t) < exp(-t²/2) < 10^-p for t² > 6p. At enormous
    // arguments a width of one working unit avoids squaring overflow.
    if meter.is_point() && magnitude >= T::from(10_000_000_000u64) {
        let tiny = Bounds::new(T::ZERO, T::unit(cx.precision() as i64)?)?;
        return if t.is_sign_negative() {
            Ok(Bounds::singleton(T::ONE)?.sub_with(&tiny, cx)?)
        } else {
            Ok(tiny)
        };
    }
    let x = Bounds::singleton(magnitude)?;
    let two = Bounds::singleton(T::from(2))?;
    let power = x.square_with(cx)?.div_with(&two, cx)?.try_neg()?;
    let ratio = mills_ratio(&x, cx, meter)?;
    let pi = series::pi(cx, meter)?;
    if pi.as_bounds().0 <= &T::ZERO {
        return Err(RealError::Unresolved);
    }
    let divisor = two.mul_with(&pi, cx)?.sqrt_with(cx)?;
    let probability = series::exp(&power, cx, meter)?
        .mul_with(&ratio, cx)?
        .div_with(&divisor, cx)?
        .intersection(Bounds::new(T::ZERO, T::from(0.5))?)
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))?;
    if t.is_sign_negative() {
        Ok(Bounds::singleton(T::ONE)?.sub_with(&probability, cx)?)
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
    let one = Bounds::singleton(T::ONE)?;
    let target = cx.precision().saturating_sub(8).max(1);
    let cap = 4 * cx.precision() as u64 + 512;
    let mut depth = 8;
    loop {
        meter.term()?;
        let mut r = Bounds::new(T::ZERO, T::from(depth))?.div_with(x, cx)?;
        for n in (1..depth).rev() {
            meter.term()?;
            r = Bounds::singleton(T::from(n))?.div_with(&x.add_with(&r, cx)?, cx)?;
        }
        meter.term()?;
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
