//! Integrable algebraic singularities at one finite endpoint.

use super::{End, ImproperIntegral, checked, context, integrate, scalar};
use crate::{
    Context, Decimal,
    real::{Bounds, RealError},
};

/// Signed power bound on an open tail of exact length h > 0.
///
/// For every distance t from the singular endpoint with 0 < t ≤ h,
/// the integrand must belong to envelope × (t/h)^(−a/b). Use integers
/// 0 ≤ a < b. This condition implies absolute integrability at the
/// endpoint. No value is required at t = 0.
#[derive(Clone, Debug, PartialEq)]
pub struct EndpointPower {
    /// Signed interval multiplying the positive weight.
    pub envelope: Bounds,
    /// Numerator a of the singular exponent.
    pub numerator: u32,
    /// Denominator b, strictly greater than a.
    pub denominator: u32,
}

impl EndpointPower {
    /// Bound the integral of the power envelope between the two
    /// coordinates, always in increasing orientation. The integrated
    /// weight is |cutoff − endpoint| × b/(b−a).
    ///
    /// # Errors
    ///
    /// Rejects equal or nonfinite coordinates, a ≥ b and inputs outside
    /// the numeric limits of [`integrate_endpoint`].
    pub fn integral_between(
        &self,
        endpoint: &Decimal,
        cutoff: &Decimal,
        precision: usize,
    ) -> Result<Bounds, RealError> {
        let mut cx = context(precision)?;
        let e = scalar(endpoint.clone())?;
        let c = scalar(cutoff.clone())?;
        if e == c || self.numerator >= self.denominator {
            return Err(RealError::Domain);
        }
        let (lo, hi) = if e < c { (e, c) } else { (c, e) };
        // Both bounds matter for signed envelopes, even when the two
        // coordinates are exact and differ only in low digits.
        let length = Bounds::singleton(hi)?.sub_with(&Bounds::singleton(lo)?, &mut cx)?;
        let area = checked(self.envelope.clone())?.mul_with(&length, &mut cx)?;
        if self.numerator == 0 {
            return Ok(area);
        }
        let b = Bounds::singleton(Decimal::from(self.denominator))?;
        let gap = Bounds::singleton(Decimal::from(self.denominator - self.numerator))?;
        Ok(area.mul_with(&b, &mut cx)?.div_with(&gap, &mut cx)?)
    }
}

/// Enclose an improper integral up to a finite singular endpoint.
///
/// For an initial closed panel `[l,r]` and endpoint e < l, cover `(e,r]`.
/// For e > r, cover `[l,e)`. Both integrals run from left to right.
/// The finite panel callback must enclose the integral of one locally
/// integrable function on each supplied interval. At cutoff c the tail
/// callback must prove [`EndpointPower`]'s condition with **exact**
/// h = |c − e|. If h enters that proof, use exact arithmetic or an
/// enclosure of the difference. A rounded point estimate may be unsafe.
///
/// The solver never evaluates the function at e. It refines the widest
/// eligible contribution, splitting a finite panel or taking a strictly
/// interior rounded mean of c and e as a new cutoff. As for
/// [`super::integrate_ray`], at most 2 + 2 × `max_steps` callbacks run.
/// Check [`super::ImproperStop::Target`] for the combined width.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, EndpointPower, ImproperStop, integrate_endpoint};
///
/// // Integral of 1/√x over (0,1]. The primitive is 2√x.
/// let initial = Bounds::new(D::new(25, 2), D::ONE)?;
/// let r = integrate_endpoint(&initial, &D::ZERO, 12, &D::ZERO, 0,
///     |x, mut cx| {
///         let (lo, hi) = x.as_bounds();
///         let a = Bounds::singleton(lo.clone())?.sqrt_with(&mut cx)?;
///         let b = Bounds::singleton(hi.clone())?.sqrt_with(&mut cx)?;
///         let d = b.sub_with(&a, &mut cx)?;
///         Ok(d.add_with(&d, &mut cx)?)
///     },
///     |c, mut cx| {
///         let h = Bounds::singleton(c.clone())?.sqrt_with(&mut cx)?;
///         let envelope = Bounds::singleton(D::ONE)?.div_with(&h, &mut cx)?;
///         Ok(EndpointPower { envelope, numerator: 1, denominator: 2 })
///     })?;
/// assert_eq!(r.stop, ImproperStop::Target);
/// assert_eq!(r.bounds, Bounds::singleton(D::from(2))?);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// The endpoint must be finite and strictly outside a positive-length
/// initial panel. Requires nonnegative finite tolerance, 1 through 4096
/// digits and at most 255 steps. Nonzero parameters and callback results
/// require at most 4096 digits and absolute adjusted exponent at most
/// 16384. Other errors and retention of a previous certificate follow
/// [`super::integrate_ray`].
pub fn integrate_endpoint(
    initial: &Bounds,
    endpoint: &Decimal,
    precision: usize,
    tolerance: &Decimal,
    max_steps: usize,
    panel: impl FnMut(&Bounds, Context) -> Result<Bounds, RealError>,
    mut tail: impl FnMut(&Decimal, Context) -> Result<EndpointPower, RealError>,
) -> Result<ImproperIntegral, RealError> {
    let e = scalar(endpoint.clone())?;
    integrate(
        initial,
        End::Open(&e),
        precision,
        tolerance,
        max_steps,
        panel,
        |c, cx| tail(c, cx)?.integral_between(&e, c, precision),
    )
}
