//! Double-exponential panels with exact-weight moment enclosures.

mod moments;
mod power_log;
use alloc::{rc::Rc, vec, vec::Vec};

use moments::Node;
pub use power_log::{PowerLog, integrate_power_log_tanh_sinh};

use super::{TaylorModel, model_context};
use crate::{
    Context, Decimal,
    real::{Bounds, RealError, RealSet},
};

/// Reason for retaining the final partition.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TanhSinhStop {
    /// The returned enclosure meets the requested absolute width.
    Target,
    /// No further split was allowed.
    Budget,
    /// Every uncertain panel lacks an interior parameter cut or reached
    /// the endpoint extension limit.
    Stalled,
}

/// Certified weighted integral on the unit interval.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct TanhSinhIntegral {
    /// Outward bounds on the whole integral, including both endpoint tails.
    pub bounds: Bounds,
    /// Number of subdivisions after the two initial half-intervals.
    pub splits: usize,
    /// Of these subdivisions, how many split an endpoint panel.
    pub tail_splits: usize,
    /// Whether the requested width was proved.
    pub stop: TanhSinhStop,
}

pub use TanhSinhIntegral as ArcsineIntegral;
pub use TanhSinhStop as ArcsineStop;

/// One interval on either side of the midpoint.
#[derive(Clone)]
struct Panel {
    /// Boundary closer to the midpoint.
    near: Rc<Node>,
    /// Boundary closer to an endpoint.
    far: Rc<Node>,
    /// Whether the panel belongs to the right half.
    right: bool,
}

/// An active panel with its candidate subdivision.
struct Leaf {
    /// Parameter interval and orientation.
    panel: Panel,
    /// Enclosure of the unweighted integrand.
    range: Bounds,
    /// Parameter at which the panel can be split.
    cut: Option<Decimal>,
    /// Width of the integral enclosure.
    width: Decimal,
    /// Position of this panel in the area tree.
    index: usize,
}

/// Integral bounds retained across subdivisions.
struct Area {
    /// Weighted integral over the panel.
    bounds: Bounds,
    /// Positions of both children after subdivision.
    children: Option<[usize; 2]>,
}

/// Shared integration settings and constants.
struct Work {
    /// Degree of the Taylor models.
    order: usize,
    /// Requested significant digits.
    precision: usize,
    /// Arcsine mass of either half of the domain.
    half_pi: Bounds,
    /// Power-log weight, or the arcsine weight when absent.
    weight: Option<PowerLog>,
    /// Arithmetic context with guard digits.
    base: Context,
}

impl Panel {
    /// The parameter increases towards either endpoint. The two tails
    /// keep the exact t=∞ boundary, even after the extension limit.
    fn cut(&self, cx: &mut Context) -> Result<Option<Decimal>, RealError> {
        let a = self.near.t.as_ref().ok_or(RealError::Domain)?;
        if let Some(b) = &self.far.t {
            let mid = cx.mean(&[a.clone(), b.clone()])?;
            Ok((a < &mid && &mid < b).then_some(mid))
        } else if a < &Decimal::from(6) {
            Ok(Some(cx.add(a, &Decimal::ONE)))
        } else {
            Ok(None)
        }
    }

    /// Evaluate the model and store the weighted area of this panel.
    fn build(
        self,
        work: &Work,
        parent: Option<&Bounds>,
        areas: &mut Vec<Area>,
        model: &mut impl FnMut(&TaylorModel) -> Result<TaylorModel, RealError>,
    ) -> Result<Leaf, RealError> {
        let mut cx = work.base;
        let w = self.near.w.clone().hull(self.far.w.clone());
        let domain = if self.right {
            Bounds::singleton(Decimal::ONE)?.sub_with(&w, &mut cx)?
        } else {
            w
        };
        let seed = RealSet::from(domain.clone())
            .taylor(work.order, work.precision)?
            .ok_or(RealError::Domain)?;
        let value = model(&seed)?;
        seed.shared(&value)?;
        let mut range = value.range_on(&domain)?;
        if let Some(parent) = parent {
            range = range
                .intersection(parent.clone())
                .ok_or(RealError::Domain)?;
        }
        let bounds = moments::integrate(&self, work.weight, &value, &range, &mut cx)?;
        let width = bounds.width_with(&mut cx)?;
        let cut = self.cut(&mut cx)?;
        let index = areas.len();
        areas.push(Area {
            bounds,
            children: None,
        });
        Ok(Leaf {
            panel: self,
            range,
            cut,
            width,
            index,
        })
    }
}

/// Adjacent models must agree at their shared boundary.
fn check_contacts(leaves: &[Leaf]) -> Result<(), RealError> {
    for (a, b) in leaves.iter().zip(leaves.iter().skip(1)) {
        let (lo, hi) = a.range.as_bounds();
        let (x, y) = b.range.as_bounds();
        if hi < x || y < lo {
            return Err(RealError::Domain);
        }
    }
    Ok(())
}

/// Choose the widest panel that can still be refined.
fn select(leaves: &[Leaf]) -> Option<usize> {
    let mut best = None;
    let mut width = &Decimal::ZERO;
    for (i, leaf) in leaves.iter().enumerate() {
        if leaf.cut.is_some() && &leaf.width > width {
            best = Some(i);
            width = &leaf.width;
        }
    }
    best
}

/// Intersect each parent with its refined sum and add the two root areas.
#[expect(
    clippy::indexing_slicing,
    reason = "both root areas are built first and each child index refers to an appended area"
)]
fn total(areas: &mut [Area], mut cx: Context) -> Result<Bounds, RealError> {
    // Both children follow their parent. Every ancestor retains all
    // information from the previous complete partition.
    for i in (0..areas.len()).rev() {
        if let Some([a, b]) = areas[i].children {
            let refined = areas[a].bounds.add_with(&areas[b].bounds, &mut cx)?;
            areas[i].bounds = refined
                .intersection(areas[i].bounds.clone())
                .ok_or(RealError::Domain)?;
        }
    }
    Ok(areas[0].bounds.add_with(&areas[1].bounds, &mut cx)?)
}

/// Integrate g(x)/√(x(1−x)) over (0,1) using tanh-sinh panels.
///
/// Supply a Taylor model for **g alone**. The weight is unnormalized,
/// with total mass π. The same bounded integrable g must be enclosed
/// on every full supplied seed, including endpoints. A returned model
/// must use the supplied seed. These checks cannot establish the
/// mathematical callback contract.
///
/// On each side of 1/2 the distance to the nearer endpoint is
/// (1 − tanh(π sinh(t)/2))/2. Bisect finite parameter panels or
/// advance the endpoint cutoff by 1 up to t=6. Choose the refinable
/// panel with the greatest integral width. Each boundary is shared by
/// the two children. Weighted polynomial moments and a signed Taylor
/// remainder include both complete tails, even on budget exhaustion.
/// No convergence test based on successive trapezoid estimates is used.
///
/// Two half-intervals initialize the search. Each split adds two
/// model calls. A successful return with s splits took 2 + 2s calls.
/// Only [`ArcsineStop::Target`] certifies the requested absolute width.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{ArcsineStop, integrate_arcsine_tanh_sinh};
///
/// // The integral of x/√(x(1−x)) is π/2.
/// let result = integrate_arcsine_tanh_sinh(1, 12, &D::new(1,10), 0, |x| Ok(x.clone()))?;
/// assert_eq!(result.stop, ArcsineStop::Target);
/// assert_eq!(result.splits, 0);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// Requires order 1–8, precision 1–128 and 0–128 splits. Exceeding
/// these limits or 4,096 digits in the target gives [`RealError::Limit`].
/// A negative or nonfinite target, mismatched seed or a detected
/// contradiction gives [`RealError::Domain`]. Arithmetic and callback
/// failures propagate, including during later refinements.
pub fn integrate_arcsine_tanh_sinh(
    order: usize,
    precision: usize,
    target: &Decimal,
    max_splits: usize,
    model: impl FnMut(&TaylorModel) -> Result<TaylorModel, RealError>,
) -> Result<ArcsineIntegral, RealError> {
    integrate(None, order, precision, target, max_splits, model)
}

/// Integrate either weight with the same partition and subdivision limits.
#[expect(
    clippy::indexing_slicing,
    reason = "each leaf retains the index of its area in the append-only tree"
)]
fn integrate(
    weight: Option<PowerLog>,
    order: usize,
    precision: usize,
    target: &Decimal,
    max_splits: usize,
    mut model: impl FnMut(&TaylorModel) -> Result<TaylorModel, RealError>,
) -> Result<TanhSinhIntegral, RealError> {
    if !(1..=8).contains(&order) || !(1..=128).contains(&precision) || max_splits > 128 {
        return Err(RealError::Limit);
    }
    if !target.is_finite() || *target < Decimal::ZERO {
        return Err(RealError::Domain);
    }
    if target.precision() > 4096 {
        return Err(RealError::Limit);
    }
    let mut out = model_context::<Decimal>(order, precision)?;
    let mut base = model_context::<Decimal>(order, precision + 24)?;
    let (center, half_pi) = Node::center(order, weight, &mut base)?;
    let work = Work {
        order,
        precision,
        half_pi,
        weight,
        base,
    };
    let center = Rc::new(center);
    let half = |right| -> Result<Panel, RealError> {
        Ok(Panel {
            near: center.clone(),
            far: Rc::new(Node::endpoint(&work, right)?),
            right,
        })
    };
    let mut areas = Vec::new();
    let left = half(false)?.build(&work, None, &mut areas, &mut model)?;
    let right = half(true)?.build(&work, None, &mut areas, &mut model)?;
    let mut leaves = vec![left, right];
    let mut splits = 0;
    let mut tail_splits = 0;
    loop {
        check_contacts(&leaves)?;
        let bounds = total(&mut areas, base)?.round_with(&mut out)?;
        let stop = if bounds.width_with(&mut out)? <= *target {
            TanhSinhStop::Target
        } else if splits == max_splits {
            TanhSinhStop::Budget
        } else if let Some(i) = select(&leaves) {
            let leaf = leaves.remove(i);
            let cut = leaf.cut.ok_or(RealError::Unresolved)?;
            let shared = Rc::new(Node::interior(cut, &work, leaf.panel.right)?);
            if leaf.panel.far.t.is_none() {
                tail_splits += 1;
            }
            let a = Panel {
                far: shared.clone(),
                ..leaf.panel.clone()
            }
            .build(&work, Some(&leaf.range), &mut areas, &mut model)?;
            let b = Panel {
                near: shared,
                ..leaf.panel
            }
            .build(&work, Some(&leaf.range), &mut areas, &mut model)?;
            areas[leaf.index].children = Some([a.index, b.index]);
            // Keep leaves in increasing x, reversing t on the left.
            let (a, b) = if a.panel.right { (a, b) } else { (b, a) };
            leaves.insert(i, a);
            leaves.insert(i + 1, b);
            splits += 1;
            continue;
        } else {
            TanhSinhStop::Stalled
        };
        return Ok(TanhSinhIntegral {
            bounds,
            splits,
            tail_splits,
            stop,
        });
    }
}
