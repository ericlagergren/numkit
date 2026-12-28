//! Standard normal probabilities with a positive continued fraction in the tails.
mod inverse;

use crate::{
    Context, ConversionError, Decimal,
    real::{Bounds, Real, RealError, RealSet, SetImage, adaptive::Meter, series},
};

/// Largest supported magnitude of an argument.
const LIMIT: Decimal = Decimal::new(64, 0);
/// Largest magnitude evaluated through erfc.
const CENTRAL: Decimal = Decimal::new(10, 0);

impl Real {
    /// Standard normal cumulative probability Φ(x) on [−64, 64].
    /// Arguments proved beyond these implementation limits yield
    /// [RealError::Limit]. An enclosure crossing a limit needs refinement.
    ///
    /// ```
    /// use numkit::real::Real;
    /// assert_eq!(Real::from(1).normal_cdf().enclose(5)?.to_string(), "[0.84134, 0.84135]");
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn normal_cdf(self) -> Self {
        self.unary(cdf)
    }

    /// Standard normal survival probability Φ(−x) on [−64, 64].
    /// For a small tail, use a relative accuracy goal. Computing one
    /// minus an already rounded CDF can erase all significant digits.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Accuracy, Limits, Real};
    /// let goal = Accuracy::relative(Decimal::new(1, 20));
    /// let tail = Real::from(40).normal_sf().evaluate(goal, Limits::new(64)).result()?;
    /// let (lo, hi) = tail.into_bounds();
    /// assert!(lo > Decimal::new(365, 352) && hi < Decimal::new(366, 352));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn normal_sf(self) -> Self {
        self.unary(sf)
    }
}

impl RealSet {
    /// Enclose the standard normal CDF over an interval or ball.
    ///
    /// # Errors
    ///
    /// Requires 1 to 4096 output digits and a measurement enclosed in
    /// [−64, 64]. Arithmetic and series limits propagate. Precision
    /// controls the output grid, without a guarantee of adjacent bounds.
    pub fn normal_cdf_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.gaussian(precision, &LIMIT, cdf)
    }

    /// Enclose the decreasing standard normal survival function Φ(−x).
    /// Compute the small right tail directly at working precision.
    ///
    /// # Errors
    ///
    /// The precision and argument limits are those of [Self::normal_cdf_at].
    pub fn normal_sf_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.gaussian(precision, &LIMIT, sf)
    }
}

/// Enclose the standard normal distribution function.
fn cdf(x: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    sf(&x.clone().try_neg()?, cx, meter)
}

/// Enclose the standard normal upper tail probability.
fn sf(x: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    let (lo, hi) = x.as_bounds();
    if lo > &LIMIT || hi < &-LIMIT {
        return Err(RealError::Limit);
    }
    if lo < &-LIMIT || hi > &LIMIT {
        return Err(RealError::Unresolved);
    }
    if lo >= &-CENTRAL && hi <= &CENTRAL {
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
fn central(x: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    let two = Bounds::singleton(Decimal::from(2))?;
    let t = x.div_with(&two.sqrt_with(cx)?, cx)?;
    Ok(super::erfc(&t, cx, meter)?.div_with(&two, cx)?)
}

/// Upper tail probability at one point.
fn endpoint(t: &Decimal, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    let magnitude = t.abs();
    if magnitude <= CENTRAL {
        return central(&Bounds::singleton(t.clone())?, cx, meter);
    }
    let x = Bounds::singleton(magnitude)?;
    let two = Bounds::singleton(Decimal::from(2))?;
    let power = x.square_with(cx)?.div_with(&two, cx)?.try_neg()?;
    let ratio = mills_ratio(&x, cx, meter)?;
    let pi = series::pi(cx, meter)?;
    if pi.as_bounds().0 <= &Decimal::ZERO {
        return Err(RealError::Unresolved);
    }
    let divisor = two.mul_with(&pi, cx)?.sqrt_with(cx)?;
    let probability = series::exp(&power, cx, meter)?
        .mul_with(&ratio, cx)?
        .div_with(&divisor, cx)?
        .intersection(Bounds::new(Decimal::ZERO, Decimal::new(5, 1))?)
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))?;
    if t.is_sign_negative() {
        Ok(Bounds::singleton(Decimal::ONE)?.sub_with(&probability, cx)?)
    } else {
        Ok(probability)
    }
}

/// Laplace's continued fraction for the survival probability divided by
/// the density. For J_n = ∫₀^∞ tⁿ exp(−xt − t²/2) dt, integration by parts
/// gives R_n = J_n/J_(n−1) = n/(x + R_(n+1)) and J_0 = 1/(x + R_1).
/// Every R_n is positive, so start with [0, depth/x] for R_depth.
pub(crate) fn mills_ratio(
    x: &Bounds,
    cx: &mut Context,
    meter: &mut Meter,
) -> Result<Bounds, RealError> {
    let one = Bounds::singleton(Decimal::ONE)?;
    let target = cx.precision().saturating_sub(8).max(1);
    let cap = 4 * cx.precision() as u32 + 512;
    let mut depth = 8;
    loop {
        meter.term()?;
        let mut r = Bounds::new(Decimal::ZERO, Decimal::from(depth))?.div_with(x, cx)?;
        for n in (1..depth).rev() {
            meter.term()?;
            r = Bounds::singleton(Decimal::from(n))?.div_with(&x.add_with(&r, cx)?, cx)?;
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
