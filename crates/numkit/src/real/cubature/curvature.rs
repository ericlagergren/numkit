//! Signed midpoint corrections using only pure second partial derivatives.

use super::{Bounds, RealError, Report, Sample, length, restrict, run_slices};
use crate::{
    Context, Decimal,
    real::workspace::{try_as_array, try_vec},
};

/// Verified data supplied on a closed cubature panel.
#[derive(Clone, Debug, PartialEq)]
pub struct Midpoint<const N: usize> {
    /// Pointwise range of the function on the whole panel.
    pub range: Bounds,
    /// Pointwise range of the function on the supplied center box.
    pub center: Bounds,
    /// Pointwise range of ∂²f/∂xᵢ² throughout the whole panel, per axis.
    pub second: [Bounds; N],
}

/// Enclose a signed box integral by bounding the deviation from its
/// midpoint rule. The controls, orientation, target width, panel
/// selection and work limits match [`super::integrate`].
///
/// # Callback contract
///
/// The callback receives the whole panel X, a smaller box C enclosing
/// the exact geometric center of X and a fresh context. Enclose the
/// same twice continuously differentiable function on X and C. Enclose
/// every pure second partial derivative on **all of X**. Include the
/// boundary and account for rounding throughout.
///
/// The panel average lies in the center value plus the sum over axes i
/// of (widthᵢ²/24) times the signed range of the corresponding second
/// derivative. Averaging one coordinate at a time avoids mixed partials.
/// Intersect this mean with the whole-panel range before multiplying by
/// the volume. Each visited panel needs one joint callback.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, cubature::{Midpoint, Stop, integrate_midpoint}};
///
/// // xy is affine along either coordinate. Both pure second partials vanish.
/// let r = integrate_midpoint(&[D::ZERO, D::ZERO], &[D::from(2), D::ONE],
///     16, &D::ZERO, 1, |[x,y], [a,b], mut cx| Ok(Midpoint {
///         range: x.mul_with(y, &mut cx)?,
///         center: a.mul_with(b, &mut cx)?,
///         second: [Bounds::singleton(D::ZERO)?, Bounds::singleton(D::ZERO)?],
///     }))?;
/// assert_eq!(r.stop, Stop::Target);
/// assert_eq!(r.bounds, Bounds::singleton(D::ONE)?);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// As for [`super::integrate`]. A detected contradiction in any range
/// or in the resulting mean gives [`RealError::Domain`]. Consistency
/// alone cannot verify the callback contract.
pub fn integrate_midpoint<const N: usize>(
    from: &[Decimal; N],
    to: &[Decimal; N],
    precision: usize,
    target: &Decimal,
    max_panels: usize,
    mut sample: impl FnMut(&[Bounds; N], &[Bounds; N], Context) -> Result<Midpoint<N>, RealError>,
) -> Result<Report, RealError> {
    run_slices(
        from,
        to,
        precision,
        target,
        max_panels,
        &mut |domain, cx, work| {
            // Scale first so a+b need not fit the exponent range.
            let half = Bounds::singleton(Decimal::new(5, 1))?;
            let mut center = try_vec(domain.len())?;
            for axis in domain {
                let (a, b) = axis.as_bounds();
                let lo = Bounds::singleton(a.clone())?.mul_with(&half, work)?;
                let point = Bounds::singleton(b.clone())?.mul_add_with(&half, &lo, work)?;
                center.push(
                    point
                        .intersection(axis.clone())
                        .ok_or(RealError::Unresolved)?,
                );
            }
            let data = sample(try_as_array(domain)?, try_as_array(&center)?, cx)?;
            let mut second = try_vec(N)?;
            second.extend(data.second);
            Ok(Sample {
                range: data.range,
                center: Some((data.center, second)),
            })
        },
    )
}

/// The corrected average need only fit the whole-panel range. It need
/// not intersect the average of an adjacent box or its parent.
pub(super) fn mean(
    domain: &[Bounds],
    image: &Bounds,
    center: Bounds,
    second: &mut [Bounds],
    prior: Option<&[Bounds]>,
    work: &mut Context,
) -> Result<Bounds, RealError> {
    if domain.len() != second.len() || prior.is_some_and(|p| p.len() != domain.len()) {
        return Err(RealError::Domain);
    }
    let mut average = restrict(center, Some(image))?;
    let divisor = Bounds::singleton(Decimal::from(24))?;
    for (i, (axis, bound)) in domain.iter().zip(second).enumerate() {
        *bound = restrict(bound.clone(), prior.and_then(|x| x.get(i)))?;
        if bound.is_singleton() && bound.contains_zero() {
            continue;
        }
        let h = length(axis, work)?;
        let scaled = bound.mul_with(&h, work)?.div_with(&divisor, work)?;
        average = scaled.mul_add_with(&h, &average, work)?;
    }
    average.intersection(image.clone()).ok_or(RealError::Domain)
}
