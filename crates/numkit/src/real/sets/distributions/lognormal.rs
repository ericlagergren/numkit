//! Log-normal probabilities from the validated standard normal tails.

use crate::{
    Context, Decimal,
    real::{Bounds, RealError, RealSet, SetImage},
};

mod inverse;

/// Common checks for fixed parameters and precision in both directions.
fn check(mu: &Decimal, sigma: &Decimal, precision: usize) -> Result<(), RealError> {
    if !mu.is_finite() || !sigma.is_finite() || *sigma <= Decimal::ZERO {
        return Err(RealError::Domain);
    }
    if !(1..=4096).contains(&precision) {
        return Err(RealError::Limit);
    }
    Ok(())
}

/// The supported argument interval of the standard normal kernel.
const LIMIT: Decimal = Decimal::new(64, 0);

mod density;

/// Project onto the supported normal interval, preserving order.
fn project(z: Decimal) -> Decimal {
    if z < -LIMIT {
        -LIMIT
    } else if z > LIMIT {
        LIMIT
    } else {
        z
    }
}

/// Intersect the range of probabilities with [0, 1]. At either end
/// beyond the normal kernel use the corresponding limiting probability
/// and the bound at the nearest supported point, by monotonicity.
fn standard_normal_range(
    z: Bounds,
    zero: bool,
    upper: bool,
    precision: usize,
) -> Result<Bounds, RealError> {
    let (lo, hi) = z.into_bounds();
    let below = zero || lo < -LIMIT;
    let above = hi > LIMIT;
    if below && above {
        return Ok(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    }
    let x = RealSet::from(Bounds::new(project(lo), project(hi))?);
    let image = if upper {
        x.normal_sf_at(precision)?
    } else {
        x.normal_cdf_at(precision)?
    };
    let SetImage::Defined(bounds) = image else {
        return Err(RealError::Unresolved);
    };
    let (lo, hi) = bounds.into_bounds();
    let left = if upper { above } else { below };
    let right = if upper { below } else { above };
    let lo = if left || lo < Decimal::ZERO {
        Decimal::ZERO
    } else {
        lo
    };
    let hi = if right || hi > Decimal::ONE {
        Decimal::ONE
    } else {
        hi
    };
    Ok(Bounds::new(lo, hi)?)
}

impl RealSet {
    /// Enclose Pr(X ≤ x) when ln X is normal with fixed mean `mu` and
    /// standard deviation `sigma`. The argument x is measured. Every
    /// nonpositive argument gives zero.
    ///
    /// Beyond standardized arguments ±64 the bounds may extend from
    /// the nearest standard normal boundary probability to zero or one.
    /// These are outward bounds without an adjacency guarantee.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ONE)?);
    /// let range = Bounds::new(Decimal::ZERO, Decimal::new(5, 1))?;
    /// let image = x.lognormal_cdf_at(&Decimal::ZERO, &Decimal::ONE, 16)?;
    /// assert_eq!(image, SetImage::Defined(range));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonfinite parameters and nonpositive `sigma` give [`RealError::Domain`].
    /// Precision outside 1 through 4,096 digits gives [`RealError::Limit`].
    /// Arithmetic and certification errors propagate.
    pub fn lognormal_cdf_at(
        &self,
        mu: &Decimal,
        sigma: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.lognormal_probability(mu, sigma, precision, false)
    }

    /// Enclose Pr(X > x) directly using the standard normal survival
    /// function. Every nonpositive argument gives one.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::lognormal_cdf_at`].
    pub fn lognormal_sf_at(
        &self,
        mu: &Decimal,
        sigma: &Decimal,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        self.lognormal_probability(mu, sigma, precision, true)
    }

    /// Standardize positive endpoints with directed arithmetic. If the
    /// input reaches zero, the lower standardized endpoint is unbounded,
    /// so only the upper one needs an actual logarithm.
    fn lognormal_probability(
        &self,
        mu: &Decimal,
        sigma: &Decimal,
        precision: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        check(mu, sigma, precision)?;
        // Allow extra places for cancellation in ln(x) - mu before
        // division by a tiny scale. The cap affects tightness only.
        let guard = sigma.adjusted().saturating_neg().clamp(0, 512);
        let extra = usize::try_from(guard).map_err(|_| RealError::Limit)?;
        let mut cx = Context::new(precision + 32 + extra).map_err(|_| RealError::Limit)?;
        let Some(x) = super::nonnegative(self, &mut cx)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = x.as_bounds();
        if hi.is_zero() {
            let value = if upper { Decimal::ONE } else { Decimal::ZERO };
            return Ok(SetImage::Defined(Bounds::singleton(value)?));
        }
        let zero = lo.is_zero();
        let positive = if zero {
            Bounds::singleton(hi.clone())?
        } else {
            x
        };
        let center = Bounds::singleton(mu.clone())?;
        let scale = Bounds::singleton(sigma.clone())?;
        let z = positive
            .ln_with(&mut cx)?
            .sub_with(&center, &mut cx)?
            .div_with(&scale, &mut cx)?;
        let bounds = standard_normal_range(z, zero, upper, precision)?;
        Ok(SetImage::Defined(bounds))
    }
}
