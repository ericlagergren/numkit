//! Measured log-normal density in logarithmic coordinates.

use crate::{
    Context, ConversionError, Decimal, Rounding, Status,
    real::{Bounds, Limits, RealError, RealSet, SetImage, adaptive::Meter, series},
};

/// An exact two.
const TWO: Decimal = Decimal::new(2, 0);
/// Standardized distance beyond which the density underflows.
const CUTOFF: Decimal = Decimal::new(5_000_000_000, 0);

/// Directed bounds for an increasing certified function.
fn certified(
    x: &Bounds,
    work: Context,
    op: fn(&mut Context, &Decimal, usize) -> Decimal,
) -> Result<Bounds, RealError> {
    let evaluate = |v, mode| {
        let mut cx = work.with_rounding(mode);
        cx.clear_status();
        let y = op(&mut cx, v, 4096);
        if !y.is_finite() || cx.status().contains(Status::OVERFLOW) {
            Err(RealError::Limit)
        } else {
            Ok(y)
        }
    };
    let (a, b) = x.as_bounds();
    Ok(Bounds::new(
        evaluate(a, Rounding::Floor)?,
        evaluate(b, Rounding::Ceiling)?,
    )?)
}

/// A projection near one avoids requiring thousands of places
/// to certify an arbitrarily small logarithm.
fn log(x: &Decimal, cx: &mut Context) -> Result<Bounds, RealError> {
    let mut arg = Bounds::singleton(x.clone())?;
    if *x >= Decimal::new(5, 1) && *x <= TWO {
        arg = arg.round_with(cx)?;
    }
    certified(&arg, *cx, Context::ln_certified_with_limit)
}

/// A distribution prepared for repeated evaluation.
struct Law {
    /// The parameter μ.
    center: Bounds,
    /// The parameter σ.
    scale: Bounds,
    /// Bounds on ln(σ) + ln(2π)/2.
    constant: Bounds,
}

impl Law {
    /// Prepare the constants for valid parameters.
    fn new(mu: &Decimal, sigma: &Decimal, cx: &mut Context) -> Result<Self, RealError> {
        let mut limits = Limits::new(cx.precision());
        limits.max_terms = 8 * cx.precision() + 18;
        let pi = series::pi(cx, &mut Meter::new(limits))?;
        let two = Bounds::singleton(TWO)?;
        let twice = pi.mul_with(&two, cx)?;
        let log_pi = certified(&twice, *cx, Context::ln_certified_with_limit)?;
        let constant = log(sigma, cx)?.add_with(&log_pi.div_with(&two, cx)?, cx)?;
        Ok(Self {
            center: Bounds::singleton(mu.clone())?,
            scale: Bounds::singleton(sigma.clone())?,
            constant,
        })
    }

    /// Evaluate f and z at x > 0. For |z| ≥ 5·10⁹ the negative
    /// quadratic dominates even the largest possible −ln(xσ).
    /// On overlap, enclose the in-window part and include underflow.
    fn endpoint(&self, x: &Decimal, cx: &mut Context) -> Result<(Bounds, Bounds), RealError> {
        let u = log(x, cx)?;
        let z = u.sub_with(&self.center, cx)?.div_with(&self.scale, cx)?;
        let window = Bounds::new(-CUTOFF, CUTOFF)?;
        let tiny = Bounds::new(Decimal::ZERO, cx.next_plus(&Decimal::ZERO))?;
        let Some(t) = z.clone().intersection(window) else {
            return Ok((tiny, z));
        };
        let half = t.square_with(cx)?.div_with(&Bounds::singleton(TWO)?, cx)?;
        let exponent = half
            .add_with(&u, cx)?
            .add_with(&self.constant, cx)?
            .try_neg()?;
        let mut y = certified(&exponent, *cx, Context::exp_certified_with_limit)?;
        if t != z {
            y = y.hull(tiny);
        }
        Ok((y, z))
    }

    /// The sign of the logarithmic derivative is the sign of −σ−z.
    /// Compare directly to −σ to avoid forming an irrelevant σ².
    fn envelope(&self, x: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
        let (a, b) = x.as_bounds();
        let (mut y, right) = self.endpoint(b, cx)?;
        if a == b {
            return Ok(y);
        }
        let turn = -self.scale.as_bounds().0;
        let below = if a.is_zero() {
            y = y.hull(Bounds::singleton(Decimal::ZERO)?);
            true
        } else {
            let (value, left) = self.endpoint(a, cx)?;
            y = y.hull(value);
            *left.as_bounds().0 <= turn
        };
        if below && *right.as_bounds().1 >= turn {
            // ln x at the mode is μ−σ². Evaluate the peak directly
            // without rounding or even constructing this x.
            let half = self
                .scale
                .round_with(cx)?
                .square_with(cx)?
                .div_with(&Bounds::singleton(TWO)?, cx)?;
            let exponent = half
                .sub_with(&self.center, cx)?
                .sub_with(&self.constant, cx)?;
            let peak = certified(&exponent, *cx, Context::exp_certified_with_limit)?;
            y = y.hull(peak);
        }
        Ok(y)
    }
}

/// Enclose the density for parameters `mu` and `sigma` over a measurement.
fn density(
    input: &RealSet,
    mu: &Decimal,
    sigma: &Decimal,
    p: usize,
) -> Result<SetImage, RealError> {
    if !mu.is_finite() || !sigma.is_finite() || *sigma <= Decimal::ZERO {
        return Err(RealError::Domain);
    }
    if !(1..=256).contains(&p) {
        return Err(RealError::Limit);
    }
    let guard = sigma.adjusted().saturating_neg().clamp(0, 512) as usize;
    let mut cx = Context::new(p + 48 + guard).map_err(|_| RealError::Limit)?;
    let x = match input {
        // A singleton can have a quantum below the working grid.
        // Preserve its log even if rounding would introduce zero.
        RealSet::Ball(b) if b.is_singleton() && *b.center() > Decimal::ZERO => {
            Bounds::singleton(b.center().clone())?
        }
        _ => match super::super::nonnegative(input, &mut cx)? {
            Some(x) => x,
            None => return Ok(SetImage::Empty),
        },
    };
    if x.as_bounds().1.is_zero() {
        return Ok(SetImage::Defined(Bounds::singleton(Decimal::ZERO)?));
    }
    let law = Law::new(mu, sigma, &mut cx)?;
    let y = law.envelope(&x, &mut cx)?;
    let mut out = Context::new(p).map_err(|_| RealError::Limit)?;
    Ok(SetImage::Defined(y.round_with(&mut out)?))
}

impl RealSet {
    /// Enclose the log-normal density at a measurement, with fixed
    /// mean `mu` and standard deviation `sigma` of ln X. Nonpositive
    /// arguments contribute zero. Include the mode at exp(μ−σ²)
    /// whenever it may be present.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::from(2))?);
    /// let pdf = x.lognormal_pdf_at(&Decimal::ONE, &Decimal::ONE, 5)?;
    /// let range = Bounds::new(Decimal::ZERO, Decimal::new(24198, 5))?;
    /// assert_eq!(pdf, SetImage::Defined(range));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonfinite parameters and nonpositive scales give [`RealError::Domain`].
    /// Precision outside 1 through 256 significant digits, arithmetic
    /// overflow or failed certification at 4096 working places gives
    /// [`RealError::Limit`]. Other arithmetic errors propagate.
    /// The bounds can widen under cancellation.
    pub fn lognormal_pdf_at(
        &self,
        mu: &Decimal,
        sigma: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        match density(self, mu, sigma, precision) {
            Err(RealError::Arithmetic(ConversionError::Range)) => Err(RealError::Limit),
            other => other,
        }
    }
}
