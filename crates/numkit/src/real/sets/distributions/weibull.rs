//! Weibull probabilities from the log of the cumulative hazard.

use crate::{
    Context, ConversionError, Decimal, Rounding, Status,
    real::{Bounds, RealError, RealSet, SetImage},
};

mod density;
mod inverse;

/// Common parameter and precision checks for both directions.
fn check(shape: &Decimal, scale: &Decimal, precision: usize) -> Result<(), RealError> {
    if !shape.is_finite()
        || !scale.is_finite()
        || *shape <= Decimal::ZERO
        || *scale <= Decimal::ZERO
    {
        return Err(RealError::Domain);
    }
    if !(1..=4096).contains(&precision) {
        return Err(RealError::Limit);
    }
    Ok(())
}

/// Evaluate exp(u) only on this interval. Outside it use the limiting
/// probability on one side and the nearest boundary value on the other.
const MIN: Decimal = Decimal::new(-1024, 0);
/// Upper end of the interval described at [`MIN`].
const MAX: Decimal = Decimal::new(8, 0);

/// One directed bound on u = shape × (ln x − ln scale). Subtract
/// logarithms to avoid forming a ratio outside the decimal range.
fn log_hazard(
    x: &Decimal,
    shape: &Decimal,
    scale: &Decimal,
    mut cx: Context,
) -> Result<Decimal, RealError> {
    if x.is_zero() {
        return Ok(Decimal::NEG_INFINITY);
    }
    if x == scale {
        return Ok(Decimal::ZERO);
    }
    let direction = if cx.rounding == Rounding::Floor {
        Rounding::Ceiling
    } else {
        Rounding::Floor
    };
    cx.clear_status();
    let mut other = cx.with_rounding(direction);
    let log = cx.ln_certified(x);
    let base = other.ln_certified(scale);
    let diff = cx.sub(&log, &base);
    let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE;
    let flags = cx.status() | other.status();
    if !diff.is_finite() || flags.intersects(failed | Status::OVERFLOW) {
        return Err(RealError::Arithmetic(ConversionError::Range));
    }
    // Directed overflow of the final product still gives an ordered
    // bound, either infinite or beyond the probability window.
    let u = cx.mul(&diff, shape);
    if u.is_nan() || cx.status().intersects(failed) {
        return Err(RealError::Arithmetic(ConversionError::Range));
    }
    Ok(u)
}

/// Compute 1 − exp(−h) at a single hazard. Below one half use
/// exp(−h) times the sum of h^j / j! for j ≥ 1, with a positive tail.
fn cumulative(h: &Decimal, cx: &mut Context) -> Result<Bounds, RealError> {
    let x = Bounds::singleton(h.clone())?;
    let survival = Bounds::singleton(-h)?.exp_with(cx)?;
    if *h > Decimal::new(5, 1) {
        return Ok(Bounds::singleton(Decimal::ONE)?.sub_with(&survival, cx)?);
    }
    let mut term = x.clone();
    let mut sum = x.clone();
    let target = h.adjusted() - cx.precision() as i64;
    let cap = 4 * cx.precision() as u32 + 8;
    for j in 2..=cap {
        let divisor = Bounds::singleton(Decimal::from(j))?;
        term = term.mul_with(&x, cx)?.div_with(&divisor, cx)?;
        if term.as_bounds().1.adjusted() < target || j == cap {
            // The ratio to the next term is h/(j+1) ≤ 1/6.
            // Twice this first omitted term bounds the entire remainder.
            let error = term.add_with(&term, cx)?;
            let high = sum.add_with(&error, cx)?.into_bounds().1;
            let series = Bounds::new(sum.into_bounds().0, high)?;
            return Ok(survival.mul_with(&series, cx)?);
        }
        sum = sum.add_with(&term, cx)?;
    }
    Err(RealError::Limit)
}

/// Project onto the log-hazard window.
fn project(u: Decimal) -> Decimal {
    if u < MIN {
        MIN
    } else if u > MAX {
        MAX
    } else {
        u
    }
}

/// Apply monotonicity to the two log-hazard bounds. No large positive
/// exponential is formed outside the supported window.
fn probabilities(
    lo: Decimal,
    hi: Decimal,
    upper: bool,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    let below = lo < MIN;
    let above = hi > MAX;
    if below && above {
        return Ok(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    }
    let window = if below {
        Bounds::singleton(project(hi))?
    } else if above {
        Bounds::singleton(project(lo))?
    } else {
        Bounds::new(lo, hi)?
    };
    let hazard = window.exp_with(cx)?;
    let result = if upper {
        hazard.try_neg()?.exp_with(cx)?
    } else {
        let (l, h) = hazard.as_bounds();
        let low = cumulative(l, cx)?;
        if l == h {
            low
        } else {
            let high = cumulative(h, cx)?;
            Bounds::new(low.into_bounds().0, high.into_bounds().1)?
        }
    };
    let (l, h) = result.into_bounds();
    let left = if upper { above } else { below };
    let right = if upper { below } else { above };
    let l = if left { Decimal::ZERO } else { l };
    let h = if right { Decimal::ONE } else { h };
    Bounds::new(l, h)?
        .intersection(Bounds::new(Decimal::ZERO, Decimal::ONE)?)
        .ok_or(RealError::Unresolved)
}

impl RealSet {
    /// Enclose the Weibull cumulative probability Pr(X ≤ x) with fixed
    /// positive finite shape and scale. Nonpositive x give zero.
    ///
    /// The bounds may extend to zero or one when the log of the
    /// cumulative hazard is outside [−1024, 8]. Bounds need not be adjacent.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ZERO)?);
    /// let image = x.weibull_cdf_at(&Decimal::from(2), &Decimal::ONE, 16)?;
    /// assert_eq!(image, SetImage::Defined(Bounds::singleton(Decimal::ZERO)?));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonpositive or nonfinite parameters give [`RealError::Domain`].
    /// Precision outside 1 through 4,096 digits gives [`RealError::Limit`].
    /// Arithmetic and certification failures propagate.
    pub fn weibull_cdf_at(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.weibull_probability(shape, scale, precision, false)
    }

    /// Enclose the strict Weibull survival probability Pr(X > x) directly
    /// as exp(−h) at cumulative hazard h. Nonpositive x give one.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::weibull_cdf_at`].
    pub fn weibull_sf_at(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.weibull_probability(shape, scale, precision, true)
    }

    /// A large shape amplifies cancellation in ln x − ln scale.
    /// Use additional guard digits only on the log-hazard calculation.
    fn weibull_probability(
        &self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        check(shape, scale, precision)?;
        let extra = shape.adjusted().clamp(0, 512);
        let guard = usize::try_from(extra).map_err(|_| RealError::Limit)?;
        let mut work = Context::new(precision + 48 + guard).map_err(|_| RealError::Limit)?;
        let Some(x) = super::nonnegative(self, &mut work)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = x.as_bounds();
        if hi.is_zero() {
            let value = if upper { Decimal::ONE } else { Decimal::ZERO };
            return Ok(SetImage::Defined(Bounds::singleton(value)?));
        }
        let down = work.with_rounding(Rounding::Floor);
        let up = work.with_rounding(Rounding::Ceiling);
        let a = log_hazard(lo, shape, scale, down)?;
        let b = log_hazard(hi, shape, scale, up)?;
        let mut cx = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let range = probabilities(a, b, upper, &mut cx)?;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(range.round_with(&mut out)?))
    }
}
