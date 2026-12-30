//! Global minimization by interval branch and bound on finite boxes.

mod constraints;
use alloc::vec::Vec;

pub use constraints::{
    ConstrainedOutcome, ConstrainedReport, ConstrainedStop, MAX_CONSTRAINTS, Values,
    minimize_constrained,
};
use constraints::{RawConstrainedReport, RawOutcome, RawValues};

use crate::{
    Context, ConversionError, Decimal, Status,
    real::{
        Bounds, RealError,
        workspace::{
            max_elements, try_as_array, try_insert, try_into_array, try_push, try_vec,
            try_vec_filled, try_vec_from_slice,
        },
    },
};

/// Maximum number of coordinates.
pub const MAX_DIMENSION: usize = max_elements::<Bounds>(isize::MAX as usize);
/// Maximum number of subdivisions, including those yielding pruned boxes.
/// Allow three initial probes and two further probes per split.
pub const MAX_SPLITS: usize = (usize::MAX - 3) / 2;
/// Maximum precision in significant digits for callbacks and bisection.
pub const MAX_PRECISION: usize = Context::MAX_PRECISION;
/// Maximum coefficient length per input or callback endpoint.
pub const MAX_DIGITS: usize = Context::MAX_PRECISION;

pub use crate::real::taylor::minimum::minimize_taylor;

/// Reason for reporting the current bounds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// The absolute objective gap is at most the requested target.
    Target,
    /// No more splits were allowed.
    Budget,
    /// No box that could improve the incumbent had an interior midpoint.
    Stalled,
}

/// Bounds on the objective and a corresponding feasible point.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Report<const N: usize> {
    /// Feasible point with the least upper value seen, first on ties.
    pub point: [Decimal; N],
    /// Enclosure of f(point), including any applicable range refinements.
    pub value: Bounds,
    /// Global infimum enclosure. The upper endpoint equals that of `value`.
    pub minimum: Bounds,
    /// Upper bound on f(point) − inf f, rounded upward at the requested precision.
    pub gap: Decimal,
    /// Number of completed binary subdivisions.
    pub splits: usize,
    /// Final boxes excluded by strict comparison with the incumbent upper bound.
    pub pruned: usize,
    /// Calls to the whole-box function.
    pub box_evaluations: usize,
    /// Calls to the pointwise function, skipping duplicate points.
    pub point_evaluations: usize,
    /// Whether the requested absolute gap was established.
    pub stop: Stop,
}

/// Bound the infimum of one real-valued function over a closed box.
///
/// # Callback contract
///
/// For every box X, `range(X, cx)` must contain all f(x) for x in X,
/// including boundary points. For each feasible x, `evaluate(x, cx)`
/// must contain f(x). Enclose the **same function** throughout the run,
/// accounting for rounding. Each callback receives a fresh context.
/// Contradictions between enclosures are errors. The checks cannot
/// establish the callback contract on their own.
///
/// Search the box with the least lower bound among splittable boxes
/// that could improve the best upper bound. Retain stalled and pruned
/// boxes in the global lower bound. The initial probes are the rounded
/// center and the two opposite corners formed by all lower and all
/// upper endpoints. Each split adds at most two center probes.
/// Coordinates are clipped to their intervals. Singleton axes are valid.
///
/// Inspect [`Report::stop`] and [`Report::gap`]. A small objective gap
/// does not locate a minimizer in coordinate space. The bounds apply
/// even when the infimum is unattained.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, global::{Stop, minimize}};
///
/// // Constrain x to [1,3]. The minimum of x² is 1 at x=1.
/// let domain = [Bounds::new(D::ONE, D::from(3))?];
/// let r = minimize(&domain, 16, &D::ZERO, 8,
///     |[x], mut cx| Ok(x.square_with(&mut cx)?),
///     |[x], mut cx| Ok(Bounds::singleton(x.clone())?.square_with(&mut cx)?),
/// )?;
/// assert_eq!(r.stop, Stop::Target);
/// assert_eq!(r.point, [D::ONE]);
/// assert_eq!(r.minimum, Bounds::singleton(D::ONE)?);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// Returns [`RealError::Limit`] outside 1–[`MAX_DIMENSION`] axes, 1–[`MAX_PRECISION`] digits,
/// 0–[`MAX_SPLITS`] splits or above [`MAX_DIGITS`] digits per external coefficient. A negative
/// or nonfinite target or detected inconsistent bounds give
/// [`RealError::Domain`]. Arithmetic and callback failures propagate.
pub fn minimize<const N: usize>(
    domain: &[Bounds; N],
    precision: usize,
    target: &Decimal,
    max_splits: usize,
    mut range: impl FnMut(&[Bounds; N], Context) -> Result<Bounds, RealError>,
    mut evaluate: impl FnMut(&[Decimal; N], Context) -> Result<Bounds, RealError>,
) -> Result<Report<N>, RealError> {
    let result = search_slices(
        domain,
        0,
        precision,
        target,
        max_splits,
        &mut |box_domain, cx| {
            Ok(RawValues {
                objective: range(try_as_array(box_domain)?, cx)?,
                constraints: Vec::new(),
            })
        },
        &mut |point, cx| {
            Ok(RawValues {
                objective: evaluate(try_as_array(point)?, cx)?,
                constraints: Vec::new(),
            })
        },
    )?;
    let RawOutcome::Feasible {
        point,
        values,
        minimum,
        gap,
    } = result.outcome
    else {
        return Err(RealError::Unresolved);
    };
    Ok(Report {
        point: try_into_array(point)?,
        value: values.objective,
        minimum,
        gap,
        splits: result.splits,
        pruned: result.pruned,
        box_evaluations: result.box_evaluations,
        point_evaluations: result.point_evaluations,
        stop: match result.stop {
            ConstrainedStop::Target => Stop::Target,
            ConstrainedStop::Budget => Stop::Budget,
            ConstrainedStop::Stalled => Stop::Stalled,
            ConstrainedStop::Infeasible => return Err(RealError::Unresolved),
        },
    })
}

/// Callback returning objective and constraint enclosures on a slice box or point.
type SliceCallback<'a, T> = &'a mut dyn FnMut(&[T], Context) -> Result<RawValues, RealError>;

/// Validate dimensions and work limits before starting the search.
fn search_slices(
    domain: &[Bounds],
    constraints: usize,
    precision: usize,
    target: &Decimal,
    max_splits: usize,
    range: SliceCallback<'_, Bounds>,
    evaluate: SliceCallback<'_, Decimal>,
) -> Result<RawConstrainedReport, RealError> {
    let dimension = domain.len();
    if !(1..=MAX_DIMENSION).contains(&dimension)
        || constraints > MAX_CONSTRAINTS
        || !(1..=MAX_PRECISION).contains(&precision)
        || max_splits > MAX_SPLITS
    {
        return Err(RealError::Limit);
    }
    if !target.is_finite() || *target < Decimal::ZERO {
        return Err(RealError::Domain);
    }
    if target.precision() > MAX_DIGITS {
        return Err(RealError::Limit);
    }
    domain.iter().try_for_each(check)?;
    let base = Context::new(precision).map_err(|_| RealError::Limit)?;
    bounded_slices(
        domain,
        constraints,
        base,
        target,
        max_splits,
        range,
        evaluate,
    )
}

/// Enforce the coefficient length limit on both endpoints.
fn check(value: &Bounds) -> Result<(), RealError> {
    let (lo, hi) = value.as_bounds();
    if lo.precision().max(hi.precision()) > MAX_DIGITS {
        return Err(RealError::Limit);
    }
    Ok(())
}

/// Whether two closed intervals share at least one point.
fn overlap(a: &Bounds, b: &Bounds) -> bool {
    let (lo, hi) = a.as_bounds();
    let (x, y) = b.as_bounds();
    lo <= y && x <= hi
}

/// A probe and its objective and constraint enclosures.
struct Sample {
    /// Coordinates of the probe.
    point: Vec<Decimal>,
    /// Pointwise enclosure intersected with all containing box ranges.
    value: RawValues,
}

/// One box in the current partition of the domain.
struct Leaf {
    /// Closed coordinate intervals.
    domain: Vec<Bounds>,
    /// Objective and constraint bounds throughout the box.
    range: RawValues,
    /// Rounded midpoint clamped to the box.
    center: Vec<Decimal>,
    /// Number of previous subdivisions on each axis.
    depth: Vec<usize>,
    /// Least subdivided axis with an interior midpoint, if any.
    axis: Option<usize>,
}

impl Leaf {
    /// Compute the center and choose a subdivision axis.
    fn new(
        domain: Vec<Bounds>,
        range: RawValues,
        depth: Vec<usize>,
        mut cx: Context,
    ) -> Result<Self, RealError> {
        if domain.is_empty() || domain.len() != depth.len() {
            return Err(RealError::Domain);
        }
        let mut center = try_vec(domain.len())?;
        let mut axis = None;
        let mut count = usize::MAX;
        let half = Decimal::new(5, 1);
        for (i, (x, &level)) in domain.iter().zip(&depth).enumerate() {
            let (lo, hi) = x.as_bounds();
            if lo == hi {
                center.push(lo.clone());
                continue;
            }
            let v = cx.mul_add_mul(lo, &half, hi, &half);
            if !v.is_finite()
                || cx
                    .status()
                    .intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE)
            {
                return Err(ConversionError::Range.into());
            }
            let clamped = if v <= *lo {
                lo.clone()
            } else if v >= *hi {
                hi.clone()
            } else {
                if level < count {
                    axis = Some(i);
                    count = level;
                }
                v
            };
            center.push(clamped);
        }
        Ok(Self {
            domain,
            range,
            center,
            depth,
            axis,
        })
    }

    /// Test membership including every boundary face.
    fn contains(&self, point: &[Decimal]) -> bool {
        self.domain.len() == point.len()
            && self.domain.iter().zip(point).all(|(x, v)| {
                let (a, b) = x.as_bounds();
                a <= v && v <= b
            })
    }

    /// Smallest possible objective value according to the range enclosure.
    const fn lower(&self) -> &Decimal {
        self.range.objective.as_bounds().0
    }
}

/// State of the search, including boxes retained for consistency checks.
struct Partition {
    /// Working precision for callbacks and bisection.
    base: Context,
    /// Number of coordinates.
    dimension: usize,
    /// Number of constraints.
    constraints: usize,
    /// Current boxes in subdivision order.
    leaves: Vec<Leaf>,
    /// Distinct points evaluated so far.
    samples: Vec<Sample>,
}

impl Partition {
    /// Retain all leaves, even if pruned, for boundary consistency checks.
    fn insert(&mut self, index: usize, leaf: Leaf) -> Result<(), RealError> {
        if leaf.domain.len() != self.dimension || leaf.range.constraints.len() != self.constraints {
            return Err(RealError::Domain);
        }
        for prior in &self.leaves {
            if !leaf.range.compatible(&prior.range)
                && prior
                    .domain
                    .iter()
                    .zip(&leaf.domain)
                    .all(|(a, b)| overlap(a, b))
            {
                return Err(RealError::Domain);
            }
        }
        for sample in &mut self.samples {
            if leaf.contains(&sample.point) {
                sample.value = sample.value.try_clone()?.restrict(&leaf.range)?;
            }
        }
        try_insert(&mut self.leaves, index, leaf)
    }

    /// Evaluate a new point and check all boxes containing it.
    fn probe(
        &mut self,
        point: Vec<Decimal>,
        evaluate: SliceCallback<'_, Decimal>,
    ) -> Result<(), RealError> {
        if point.len() != self.dimension {
            return Err(RealError::Domain);
        }
        if self.samples.iter().any(|s| s.point == point) {
            return Ok(());
        }
        let mut value = evaluate(&point, self.base)?;
        value.check(self.constraints)?;
        for leaf in &mut self.leaves {
            if leaf.contains(&point) {
                value = value.restrict(&leaf.range)?;
                if leaf.domain.iter().all(Bounds::is_singleton) {
                    leaf.range = value.try_clone()?;
                }
            }
        }
        try_push(&mut self.samples, Sample { point, value })
    }

    /// Search breadth first until a feasible point sets an upper bound.
    /// Then prefer the least lower bound. Keep the earlier leaf on ties.
    fn select(&self, upper: Option<&Decimal>) -> Option<usize> {
        let mut choice = None;
        let mut key = None;
        for (i, leaf) in self.leaves.iter().enumerate() {
            if leaf.axis.is_none()
                || leaf.range.excludes()
                || upper.is_some_and(|u| leaf.lower() >= u)
            {
                continue;
            }
            let lower = leaf.lower();
            let depth = leaf.depth.iter().sum::<usize>();
            if key.is_none_or(|(best, level)| {
                if upper.is_some() {
                    (lower, depth) < (best, level)
                } else {
                    (depth, lower) < (level, best)
                }
            }) {
                choice = Some(i);
                key = Some((lower, depth));
            }
        }
        choice
    }

    /// Bisect one box and probe the centers of both children.
    fn split(
        &mut self,
        index: usize,
        range: SliceCallback<'_, Bounds>,
        evaluate: SliceCallback<'_, Decimal>,
    ) -> Result<(), RealError> {
        let mut parent = self.leaves.remove(index);
        let axis = parent.axis.ok_or(RealError::Unresolved)?;
        let mid = parent
            .center
            .get(axis)
            .ok_or(RealError::Unresolved)?
            .clone();
        let (a, b) = parent
            .domain
            .get(axis)
            .ok_or(RealError::Unresolved)?
            .as_bounds();
        let children = [
            Bounds::new(a.clone(), mid.clone())?,
            Bounds::new(mid, b.clone())?,
        ];
        let mut depth = parent.depth;
        let level = depth.get_mut(axis).ok_or(RealError::Unresolved)?;
        *level = level.checked_add(1).ok_or(RealError::Limit)?;
        for (offset, x) in children.into_iter().enumerate() {
            let mut domain = if offset == 0 {
                try_vec_from_slice(&parent.domain)?
            } else {
                core::mem::take(&mut parent.domain)
            };
            *domain.get_mut(axis).ok_or(RealError::Unresolved)? = x;
            let image = range(&domain, self.base)?;
            image.check(self.constraints)?;
            let image = image.restrict(&parent.range)?;
            let child_depth = if offset == 0 {
                try_vec_from_slice(&depth)?
            } else {
                core::mem::take(&mut depth)
            };
            let leaf = Leaf::new(domain, image, child_depth, self.base)?;
            let point = try_vec_from_slice(&leaf.center)?;
            self.insert(index + offset, leaf)?;
            self.probe(point, evaluate)?;
        }
        Ok(())
    }
}

/// Allocate point and partition workspaces only after validation.
#[inline(never)]
fn bounded_slices(
    domain: &[Bounds],
    constraints: usize,
    base: Context,
    target: &Decimal,
    max_splits: usize,
    range: SliceCallback<'_, Bounds>,
    evaluate: SliceCallback<'_, Decimal>,
) -> Result<RawConstrainedReport, RealError> {
    let dimension = domain.len();
    let image = range(domain, base)?;
    image.check(constraints)?;
    let root_domain = try_vec_from_slice(domain)?;
    let root_depth = try_vec_filled(&0usize, dimension)?;
    let root = Leaf::new(root_domain, image, root_depth, base)?;
    let center = try_vec_from_slice(&root.center)?;
    let mut lower_corner = try_vec(dimension)?;
    let mut upper_corner = try_vec(dimension)?;
    for x in domain {
        let (lo, hi) = x.as_bounds();
        lower_corner.push(lo.clone());
        upper_corner.push(hi.clone());
    }
    let mut search = Partition {
        base,
        dimension,
        constraints,
        leaves: Vec::new(),
        samples: Vec::new(),
    };
    search.insert(0, root)?;
    search.probe(center, evaluate)?;
    search.probe(lower_corner, evaluate)?;
    search.probe(upper_corner, evaluate)?;
    let mut splits = 0usize;
    let mut out = base;
    loop {
        let best = search
            .samples
            .iter()
            .filter(|s| s.value.certified())
            .reduce(|a, b| {
                if a.value.objective.as_bounds().1 <= b.value.objective.as_bounds().1 {
                    a
                } else {
                    b
                }
            });
        let upper = best.map(|s| s.value.objective.as_bounds().1);
        let mut lower = None;
        let mut pruned = 0;
        let mut infeasible_boxes = 0;
        for leaf in &search.leaves {
            if leaf.range.excludes() {
                infeasible_boxes += 1;
                continue;
            }
            if lower.is_none_or(|l| leaf.lower() < l) {
                lower = Some(leaf.lower());
            }
            if upper.is_some_and(|u| leaf.lower() > u) {
                pruned += 1;
            }
        }
        let bounds = match (lower, upper) {
            (Some(l), Some(u)) if l <= u => {
                let minimum = Bounds::new(l.clone(), u.clone())?;
                let gap = minimum.width_with(&mut out)?;
                Some((minimum, gap))
            }
            (_, Some(_)) => return Err(RealError::Domain),
            (_, None) => None,
        };
        let stop = if lower.is_none() {
            ConstrainedStop::Infeasible
        } else if bounds.as_ref().is_some_and(|(_, gap)| gap <= target) {
            ConstrainedStop::Target
        } else if splits == max_splits {
            ConstrainedStop::Budget
        } else if let Some(index) = search.select(upper) {
            search.split(index, range, evaluate)?;
            splits = splits.checked_add(1).ok_or(RealError::Limit)?;
            continue;
        } else {
            ConstrainedStop::Stalled
        };
        let outcome = match (best, bounds, lower) {
            (Some(s), Some((minimum, gap)), _) => RawOutcome::Feasible {
                point: try_vec_from_slice(&s.point)?,
                values: s.value.try_clone()?,
                minimum,
                gap,
            },
            (_, _, Some(l)) => RawOutcome::Unresolved {
                lower_bound: l.clone(),
            },
            (_, _, None) => RawOutcome::Infeasible,
        };
        let box_evaluations = splits
            .checked_mul(2)
            .and_then(|v| v.checked_add(1))
            .ok_or(RealError::Limit)?;
        return Ok(RawConstrainedReport {
            outcome,
            splits,
            infeasible_boxes,
            pruned,
            box_evaluations,
            point_evaluations: search.samples.len(),
            stop,
        });
    }
}

#[cfg(test)]
mod tests {
    use super::{
        Bounds, Decimal, MAX_CONSTRAINTS, MAX_DIMENSION, RawValues, RealError, Vec, max_elements,
        search_slices, try_vec,
    };
    use crate::real::workspace::checked_elements;

    #[test]
    fn dimension_constraint_and_allocation_guards() {
        let zero = Bounds::singleton(Decimal::ZERO).expect("zero interval");
        let empty: &[Bounds] = &[];
        assert_eq!(
            search_slices(
                empty,
                0,
                8,
                &Decimal::ZERO,
                0,
                &mut |_, _| Err(RealError::Unresolved),
                &mut |_, _| Err(RealError::Unresolved),
            )
            .err(),
            Some(RealError::Limit)
        );
        assert_eq!(
            search_slices(
                core::slice::from_ref(&zero),
                MAX_CONSTRAINTS + 1,
                8,
                &Decimal::ZERO,
                0,
                &mut |_, _| Err(RealError::Unresolved),
                &mut |_, _| Err(RealError::Unresolved),
            )
            .err(),
            Some(RealError::Limit)
        );
        assert_eq!(
            search_slices(
                core::slice::from_ref(&zero),
                1,
                8,
                &Decimal::ZERO,
                0,
                &mut |_, _| Ok(RawValues {
                    objective: zero.clone(),
                    constraints: Vec::new(),
                }),
                &mut |_, _| Err(RealError::Unresolved),
            )
            .err(),
            Some(RealError::Domain)
        );
        // 32-bit target byte-size overflow and fallible reservation failure.
        let thirty_two_limit = i32::MAX as usize;
        let max_32 = max_elements::<Bounds>(thirty_two_limit);
        assert_eq!(
            checked_elements::<Bounds>(max_32 + 1, thirty_two_limit),
            Err(RealError::Limit)
        );
        assert_eq!(
            try_vec::<Bounds>(MAX_DIMENSION.saturating_add(1)).err(),
            Some(RealError::Limit)
        );
        assert_eq!(try_vec::<Bounds>(usize::MAX).err(), Some(RealError::Limit));
        #[cfg(target_pointer_width = "64")]
        assert_eq!(
            try_vec::<Bounds>(MAX_DIMENSION).err(),
            Some(RealError::Limit)
        );
    }
}
