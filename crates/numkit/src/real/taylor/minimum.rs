//! Local Taylor bounds for the one-dimensional box minimizer.

use alloc::vec::Vec;

use super::{TaylorModel, model_context};
use crate::{
    Ball, Decimal,
    real::{
        Bounds, RealError, RealSet, SetImage,
        global::{Report, minimize},
    },
};

/// Minimize one function on a closed interval using local Taylor models.
///
/// Construct one model per box and another for each distinct probe. The
/// callback must enclose the **same function** over each full supplied
/// seed domain. Use the given seed, including when building constants.
/// Outward rounding may extend its domain beyond either exact endpoint
/// even for a point probe. This routine checks seed identity and evaluates
/// the result on the original input interval.
///
/// Each box uses the intersection of the direct Taylor range and a
/// Bernstein enclosure of the polynomial plus the uniform remainder.
/// Singleton probes retain the direct enclosure. Rebuilding a model on
/// a smaller domain can reduce its remainder. No derivative bound on
/// the discarded terms is required.
///
/// See [`minimize`] for search order, work limits and stop conditions.
/// The sum of the reported box and point counts is the number of calls
/// to `model`. Order, working precision and split budget follow
/// [`RealSet::taylor`] and [`minimize`].
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, global::{Stop, minimize_taylor}};
///
/// // Minimize x² − x on [1,3]. At the center h=x−2 this is
/// // 2 + 3h + h². Its natural Taylor range extends down to −1.
/// let domain = Bounds::new(D::ONE, D::from(3))?;
/// let result = minimize_taylor(&domain, 2, 16, &D::ZERO, 0, |x| x.mul(x)?.sub(x))?;
/// assert_eq!(result.stop, Stop::Target);
/// assert_eq!(result.point, [D::ONE]);
/// assert_eq!(result.minimum, Bounds::singleton(D::ZERO)?);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// Returns [`RealError::Limit`] for an invalid order and
/// [`RealError::Domain`] for a model on a different seed. Propagates
/// callback errors, arithmetic failures and the errors of [`minimize`].
pub fn minimize_taylor(
    domain: &Bounds,
    order: usize,
    precision: usize,
    target: &Decimal,
    max_splits: usize,
    model: impl Fn(&TaylorModel) -> Result<TaylorModel, RealError>,
) -> Result<Report<1>, RealError> {
    model_context::<Decimal>(order, precision)?;
    let local = |input: &Bounds| {
        let seed = RealSet::from(input.clone())
            .taylor(order, precision)?
            .ok_or(RealError::Domain)?;
        let value = model(&seed)?;
        seed.shared(&value)?;
        enclosure(&value, input)
    };
    minimize(
        core::array::from_ref(domain),
        precision,
        target,
        max_splits,
        |[input], _| local(input),
        |[point], _| local(&Bounds::singleton(point.clone())?),
    )
}

/// Intersect the direct range and Bernstein enclosure on a nonsingleton box.
fn enclosure(value: &TaylorModel, input: &Bounds) -> Result<Bounds, RealError> {
    let natural = value.range_on(input)?;
    if input.is_singleton() || natural.is_singleton() {
        return Ok(natural);
    }

    // Coefficients ascend in powers of h, whereas polynomial_at takes
    // descending powers. Enclose each coefficient independently, then
    // add the original signed remainder once to the polynomial hull.
    let mut cx = value.axis.cx;
    let mut coefficients = Vec::new();
    coefficients
        .try_reserve_exact(value.terms.len())
        .map_err(|_| RealError::Limit)?;
    for c in value.terms.iter().rev() {
        let coefficient = if c.is_singleton() {
            Ball::new(c.as_bounds().0.clone(), Decimal::ZERO)?
        } else {
            Ball::from_interval_with(c.clone(), &mut cx)?
        };
        coefficients.push(coefficient);
    }
    let h = input.sub_with(&value.axis.center, &mut cx)?;
    let SetImage::Defined(hull) =
        RealSet::from(h).polynomial_at(&coefficients, cx.precision(), 1)?
    else {
        return Err(RealError::Unresolved);
    };
    natural
        .intersection(hull.add_with(&value.remainder, &mut cx)?)
        .ok_or(RealError::Domain)
}
