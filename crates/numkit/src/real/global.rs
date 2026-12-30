//! Global minimization by interval branch and bound on finite boxes.

mod constraints;
use alloc::vec::Vec;

pub use constraints::{
    ConstrainedOutcome, ConstrainedReport, ConstrainedStop, MAX_CONSTRAINTS, Values,
    minimize_constrained,
};

use crate::{
    Context, ConversionError, Decimal, Status,
    real::{Bounds, RealError},
};

/// Maximum number of coordinates.
pub const MAX_DIMENSION: usize = 8;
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
/// Returns [`RealError::Limit`] outside 1–8 axes, 1–[`MAX_PRECISION`] digits,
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
    let result = search(
        domain,
        precision,
        target,
        max_splits,
        |domain, cx| {
            Ok(Values {
                objective: range(domain, cx)?,
                constraints: [],
            })
        },
        |point, cx| {
            Ok(Values {
                objective: evaluate(point, cx)?,
                constraints: [],
            })
        },
    )?;
    let ConstrainedOutcome::Feasible {
        point,
        values,
        minimum,
        gap,
    } = result.outcome
    else {
        return Err(RealError::Unresolved);
    };
    Ok(Report {
        point,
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

/// Validate dimensions and work limits before starting the search.
fn search<const N: usize, const M: usize>(
    domain: &[Bounds; N],
    precision: usize,
    target: &Decimal,
    max_splits: usize,
    mut range: impl FnMut(&[Bounds; N], Context) -> Result<Values<M>, RealError>,
    mut evaluate: impl FnMut(&[Decimal; N], Context) -> Result<Values<M>, RealError>,
) -> Result<ConstrainedReport<N, M>, RealError> {
    if !(1..=MAX_DIMENSION).contains(&N)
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
    bounded(domain, base, target, max_splits, &mut range, &mut evaluate)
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
struct Sample<const N: usize, const M: usize> {
    /// Coordinates of the probe.
    point: [Decimal; N],
    /// Pointwise enclosure intersected with all containing box ranges.
    value: Values<M>,
}

/// One box in the current partition of the domain.
struct Leaf<const N: usize, const M: usize> {
    /// Closed coordinate intervals.
    domain: [Bounds; N],
    /// Objective and constraint bounds throughout the box.
    range: Values<M>,
    /// Rounded midpoint clamped to the box.
    center: [Decimal; N],
    /// Number of previous subdivisions on each axis.
    depth: [usize; N],
    /// Least subdivided axis with an interior midpoint, if any.
    axis: Option<usize>,
}

impl<const N: usize, const M: usize> Leaf<N, M> {
    /// Compute the center and choose a subdivision axis.
    fn new(
        domain: [Bounds; N],
        range: Values<M>,
        depth: [usize; N],
        mut cx: Context,
    ) -> Result<Self, RealError> {
        let mut center = [const { Decimal::ZERO }; N];
        let mut axis = None;
        let mut count = usize::MAX;
        let half = Decimal::new(5, 1);
        for (i, ((m, x), &level)) in center.iter_mut().zip(&domain).zip(&depth).enumerate() {
            let (lo, hi) = x.as_bounds();
            if lo == hi {
                *m = lo.clone();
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
            *m = if v <= *lo {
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
    fn contains(&self, point: &[Decimal; N]) -> bool {
        self.domain.iter().zip(point).all(|(x, v)| {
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
struct Partition<const N: usize, const M: usize> {
    /// Working precision for callbacks and bisection.
    base: Context,
    /// Current boxes in subdivision order.
    leaves: Vec<Leaf<N, M>>,
    /// Distinct points evaluated so far.
    samples: Vec<Sample<N, M>>,
}

impl<const N: usize, const M: usize> Partition<N, M> {
    /// Retain all leaves, even if pruned, for boundary consistency checks.
    fn insert(&mut self, index: usize, leaf: Leaf<N, M>) -> Result<(), RealError> {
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
                sample.value = sample.value.clone().restrict(&leaf.range)?;
            }
        }
        self.leaves.try_reserve(1).map_err(|_| RealError::Limit)?;
        self.leaves.insert(index, leaf);
        Ok(())
    }

    /// Evaluate a new point and check all boxes containing it.
    fn probe(
        &mut self,
        point: [Decimal; N],
        evaluate: &mut impl FnMut(&[Decimal; N], Context) -> Result<Values<M>, RealError>,
    ) -> Result<(), RealError> {
        if self.samples.iter().any(|s| s.point == point) {
            return Ok(());
        }
        let mut value = evaluate(&point, self.base)?;
        value.check()?;
        for leaf in &mut self.leaves {
            if leaf.contains(&point) {
                value = value.restrict(&leaf.range)?;
                if leaf.domain.iter().all(Bounds::is_singleton) {
                    leaf.range = value.clone();
                }
            }
        }
        self.samples.try_reserve(1).map_err(|_| RealError::Limit)?;
        self.samples.push(Sample { point, value });
        Ok(())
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
    #[expect(
        clippy::indexing_slicing,
        reason = "Leaf::new chooses the split axis by enumerating the N coordinates"
    )]
    fn split(
        &mut self,
        index: usize,
        range: &mut impl FnMut(&[Bounds; N], Context) -> Result<Values<M>, RealError>,
        evaluate: &mut impl FnMut(&[Decimal; N], Context) -> Result<Values<M>, RealError>,
    ) -> Result<(), RealError> {
        let parent = self.leaves.remove(index);
        let axis = parent.axis.ok_or(RealError::Unresolved)?;
        let mid = &parent.center[axis];
        let (a, b) = parent.domain[axis].as_bounds();
        let mut depth = parent.depth;
        depth[axis] += 1;
        for (offset, x) in [
            Bounds::new(a.clone(), mid.clone())?,
            Bounds::new(mid.clone(), b.clone())?,
        ]
        .into_iter()
        .enumerate()
        {
            let mut domain = parent.domain.clone();
            domain[axis] = x;
            let image = range(&domain, self.base)?;
            image.check()?;
            let image = image.restrict(&parent.range)?;
            let leaf = Leaf::new(domain, image, depth, self.base)?;
            let point = leaf.center.clone();
            self.insert(index + offset, leaf)?;
            self.probe(point, evaluate)?;
        }
        Ok(())
    }
}

/// Allocate point and partition workspaces only after validation.
#[inline(never)]
fn bounded<const N: usize, const M: usize>(
    domain: &[Bounds; N],
    base: Context,
    target: &Decimal,
    max_splits: usize,
    range: &mut impl FnMut(&[Bounds; N], Context) -> Result<Values<M>, RealError>,
    evaluate: &mut impl FnMut(&[Decimal; N], Context) -> Result<Values<M>, RealError>,
) -> Result<ConstrainedReport<N, M>, RealError> {
    let image = range(domain, base)?;
    image.check()?;
    let root = Leaf::new(domain.clone(), image, [0; N], base)?;
    let center = root.center.clone();
    let mut search = Partition {
        base,
        leaves: Vec::new(),
        samples: Vec::new(),
    };
    search.insert(0, root)?;
    search.probe(center, evaluate)?;
    search.probe(domain.each_ref().map(|x| x.as_bounds().0.clone()), evaluate)?;
    search.probe(domain.each_ref().map(|x| x.as_bounds().1.clone()), evaluate)?;
    let mut splits = 0;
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
            splits += 1;
            continue;
        } else {
            ConstrainedStop::Stalled
        };
        let outcome = match (best, bounds, lower) {
            (Some(s), Some((minimum, gap)), _) => ConstrainedOutcome::Feasible {
                point: s.point.clone(),
                values: s.value.clone(),
                minimum,
                gap,
            },
            (_, _, Some(l)) => ConstrainedOutcome::Unresolved {
                lower_bound: l.clone(),
            },
            (_, _, None) => ConstrainedOutcome::Infeasible,
        };
        return Ok(ConstrainedReport {
            outcome,
            splits,
            infeasible_boxes,
            pruned,
            box_evaluations: 2 * splits + 1,
            point_evaluations: search.samples.len(),
            stop,
        });
    }
}
