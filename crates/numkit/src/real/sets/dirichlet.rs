//! The real nonprincipal Dirichlet L-function modulo four.

use crate::{
    Context, Decimal, Rounding,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// For s ≥ 0 the function increases from 1/2 towards 1. Negative
/// arguments only reach this helper as exact singletons. A projected
/// upper bound overflowing to +∞ may safely use the limiting value.
fn image(lo: &Decimal, hi: &Decimal, out: Context) -> Result<SetImage, RealError> {
    let a = out.with_rounding(Rounding::Floor).dirichlet_beta(lo);
    let b = out.with_rounding(Rounding::Ceiling).dirichlet_beta(hi);
    if !a.is_finite() || !b.is_finite() {
        return Err(RealError::Limit);
    }
    Ok(SetImage::Defined(Bounds::new(a, b)?))
}

impl RealSet {
    /// Enclose Dirichlet beta β(s) on a nonnegative measurement.
    /// For positive s this is 1 − 3^−s + 5^−s − 7^−s + … .
    /// At zero the continuation is 1/2. Negative odd integer singletons
    /// give zero. Negative even integer singletons use exact signed
    /// Euler numbers with outward division by two when their index and
    /// workspace fit.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let s = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// // β(1) is π/4.
    /// let y = Bounds::new(Decimal::new(5, 1), Decimal::new(78540, 5))?;
    /// assert_eq!(s.dirichlet_beta_at(5)?, SetImage::Defined(y));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires a positive precision. Unsupported negative inputs,
    /// invalid precision, storage limits or unresolved scalar rounding give
    /// [`RealError::Limit`]. The function has no real singularity. No input
    /// is discarded.
    pub fn dirichlet_beta_at(&self, precision: usize) -> Result<SetImage, RealError> {
        if !(1..=Context::MAX_PRECISION).contains(&precision) {
            return Err(RealError::Limit);
        }
        let out = Context::new(precision).map_err(|_| RealError::Limit)?;
        match self {
            Self::Empty => Ok(SetImage::Empty),
            Self::Interval(i) => {
                let (lo, hi) = i.as_bounds();
                if *lo < Decimal::ZERO && lo != hi {
                    return Err(RealError::Limit);
                }
                image(lo, hi, out)
            }
            Self::Ball(b) if b.is_singleton() => image(b.center(), b.center(), out),
            Self::Ball(b) => {
                let (c, r) = (b.center(), b.radius());
                if c < r {
                    return Err(RealError::Limit);
                }
                let work = precision
                    .checked_add(16)
                    .and_then(|p| Context::new(p).ok())
                    .ok_or(RealError::Limit)?;
                let lo = work.with_rounding(Rounding::Floor).sub(c, r);
                let hi = work.with_rounding(Rounding::Ceiling).add(c, r);
                image(&lo, &hi, out)
            }
        }
    }
}
