//! Adaptive quadrature by rebuilding local Taylor models.

use alloc::vec;

use super::{TaylorModel, model_context};
use crate::{
    Decimal, FloatContext,
    real::{Bounds, RealEndpoint, RealError, RealSet},
};

/// Why the last complete partition was retained.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TaylorStop {
    /// The upward-rounded enclosure width meets the target.
    Target,
    /// The panel budget was reached before certifying the target.
    Budget,
    /// Every panel has an exact integral or no strictly interior seed center.
    Stalled,
}

/// An enclosure of the entire signed integral, including on budget exhaustion.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct TaylorIntegral<T: RealEndpoint = Decimal> {
    /// Bounds on the integral in the requested orientation.
    pub bounds: Bounds<T>,
    /// Number of panels in the final partition. Zero for identical limits.
    pub panels: usize,
    /// Whether the requested width was certified or a work limit intervened.
    pub stop: TaylorStop,
}

/// One piece of the interval.
struct Panel<T: RealEndpoint> {
    /// Where the piece lies.
    domain: Bounds<T>,
    /// Point the model expands about, and where to split.
    center: T,
    /// Bounds on its integral.
    integral: Bounds<T>,
    /// Width of `integral`, rounded up.
    width: T,
}

impl<T: RealEndpoint> Panel<T> {
    /// Model the function over `domain` and integrate it.
    fn build(
        domain: Bounds<T>,
        order: usize,
        precision: usize,
        model: &mut impl FnMut(&TaylorModel<T>) -> Result<TaylorModel<T>, RealError>,
    ) -> Result<Self, RealError> {
        let seed = RealSet::from(domain.clone())
            .taylor(order, precision)?
            .ok_or(RealError::Domain)?;
        let value = model(&seed)?;
        let mut cx = seed.shared(&value)?;
        // The seed may extend past either endpoint of the desired panel.
        let integral = value.integral_on(&domain)?;
        let width = integral.width_with(&mut cx)?;
        Ok(Self {
            domain,
            center: seed.center().clone(),
            integral,
            width,
        })
    }
}

/// The splittable panel with the widest integral.
/// Ties go to the leftmost panel. Never split at an endpoint or outside
/// the exact interval, even when the outward-rounded seed is much wider.
#[expect(
    clippy::indexing_slicing,
    reason = "j is the index of an earlier panel"
)]
fn widest<T: RealEndpoint>(panels: &[Panel<T>]) -> Option<usize> {
    let mut best: Option<usize> = None;
    for (i, panel) in panels.iter().enumerate() {
        let (a, b) = panel.domain.as_bounds();
        if !panel.width.is_zero()
            && a < &panel.center
            && &panel.center < b
            && best.is_none_or(|j| panel.width > panels[j].width)
        {
            best = Some(i);
        }
    }
    best
}

/// Enclose a signed integral by bisecting panels and rebuilding Taylor models.
///
/// The callback must return a model on the **supplied seed** that encloses
/// the same integrable function on every call, over the full seed domain.
/// The seed can extend beyond the integration limits due to outward rounding.
/// The seed identity is checked. The mathematical contract is the caller's
/// responsibility, including consistency between successive calls.
///
/// `width` is an absolute target on the full enclosure. Each split uses
/// the center of the widest splittable panel by integral uncertainty.
/// The result intersects the enclosures from every complete partition.
/// Check `stop` on [`TaylorIntegral`] before relying on the target width.
///
/// Accepts 1 through 256 panels. A run ending with m positive-length
/// panels invokes the callback 2m − 1 times. Equal finite limits produce
/// exact zero without invoking it. Internally both orientations visit
/// panels from the same increasing initial interval.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{TaylorStop, integrate_taylor};
///
/// let target = D::new(2, 2);
/// let result = integrate_taylor(&D::ZERO, &D::ONE, 1, 16, &target, 8, |x| x.mul(x))?;
/// assert_eq!(result.stop, TaylorStop::Target);
/// assert_eq!(result.panels, 4);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// Returns [`RealError::Limit`] for an invalid panel budget, order or
/// precision (see [`RealSet::taylor`]). Returns [`RealError::Domain`]
/// for nonfinite arguments, negative width, a model on a different seed
/// or disjoint integral enclosures. Propagates callback and arithmetic
/// errors, even if an earlier partition succeeded.
#[expect(
    clippy::indexing_slicing,
    reason = "panels only grows, and i is the index of a panel"
)]
pub fn integrate_taylor<T: RealEndpoint>(
    from: &T,
    to: &T,
    order: usize,
    precision: usize,
    width: &T,
    max_panels: usize,
    mut model: impl FnMut(&TaylorModel<T>) -> Result<TaylorModel<T>, RealError>,
) -> Result<TaylorIntegral<T>, RealError> {
    let mut out = model_context::<T>(order, precision)?;
    if !(1..=256).contains(&max_panels) {
        return Err(RealError::Limit);
    }
    if !from.is_finite() || !to.is_finite() || !width.is_finite() || width < &T::ZERO {
        return Err(RealError::Domain);
    }
    if from == to {
        return Ok(TaylorIntegral {
            bounds: Bounds::singleton(T::ZERO)?,
            panels: 0,
            stop: TaylorStop::Target,
        });
    }
    let reversed = from > to;
    let (a, b) = if reversed { (to, from) } else { (from, to) };
    let mut build = |domain| Panel::build(domain, order, precision, &mut model);
    let first = build(Bounds::new(a.clone(), b.clone())?)?;
    let mut bounds = first.integral.clone();
    let mut panels = vec![first];
    let mut cx = T::Context::new(precision + 24).map_err(|_| RealError::Limit)?;
    let stop = loop {
        if bounds.width_with(&mut out)? <= *width {
            break TaylorStop::Target;
        }
        if panels.len() == max_panels {
            break TaylorStop::Budget;
        }
        let Some(i) = widest(&panels) else {
            break TaylorStop::Stalled;
        };
        let panel = &panels[i];
        let (a, b) = panel.domain.as_bounds();
        let left = build(Bounds::new(a.clone(), panel.center.clone())?)?;
        let right = build(Bounds::new(panel.center.clone(), b.clone())?)?;
        panels[i] = left;
        panels.insert(i + 1, right);

        // Sum the entire new partition with guard digits. Subtracting the
        // old panel interval from a running sum would retain its uncertainty.
        let mut sum = panels[0].integral.clone();
        for p in &panels[1..] {
            sum = sum.add_with(&p.integral, &mut cx)?;
        }
        bounds = bounds
            .intersection(sum.round_with(&mut out)?)
            .ok_or(RealError::Domain)?;
    };
    if reversed {
        let (lo, hi) = bounds.as_bounds();
        bounds = Bounds::new(-hi.clone(), -lo.clone())?;
    }
    Ok(TaylorIntegral {
        bounds,
        panels: panels.len(),
        stop,
    })
}
