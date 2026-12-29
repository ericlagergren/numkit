//! Validated adaptive integration on finite Cartesian boxes.

use alloc::{boxed::Box, vec};

use crate::{
    Context, ConversionError, Decimal, Status,
    real::{Bounds, RealError},
};

mod curvature;
pub use curvature::{Midpoint, integrate_midpoint};

/// Maximum number of integration axes.
pub const MAX_DIMENSION: usize = 8;
/// Maximum number of boxes in the final partition.
/// The evaluation count for n panels is n + (n − 1).
pub const MAX_PANELS: usize = usize::MAX / 2 + 1;
/// Maximum requested precision in significant digits.
pub const MAX_PRECISION: usize = Context::MAX_PRECISION - 16;
/// Maximum digits per input and callback endpoint.
pub const MAX_DIGITS: usize = Context::MAX_PRECISION;

/// Why the current partition was retained.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// The returned integral enclosure meets the absolute width target.
    Target,
    /// No more panels were allowed.
    Budget,
    /// Each panel has an exact contribution or lacks a strictly interior
    /// midpoint on every axis at the working precision.
    Stalled,
}

/// Bounds for the whole signed integral, including after an early stop.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Report {
    /// Intersection of outward bounds from every complete partition.
    pub bounds: Bounds,
    /// Final panel count, zero for a zero-volume box.
    pub panels: usize,
    /// Calls to the range function.
    pub evaluations: usize,
    /// Whether the requested width was established.
    pub stop: Stop,
}

/// Enclose an integral over a Cartesian product of finite intervals.
/// Reversing a single pair of limits negates the result. A zero width
/// on any axis gives an exact zero integral without calling `range`.
///
/// # Callback contract
///
/// For every closed box X, `range(X, context)` must enclose all values
/// of **the same** integrable function throughout X, including the faces.
/// The callback gets a fresh context at `precision` significant digits.
/// Account for rounding in that enclosure. Disjoint values on intersecting
/// boxes are rejected. Consistency alone cannot verify the contract.
///
/// Bisect a splittable panel with the greatest integral uncertainty.
/// Prefer an axis with the fewest previous splits along that branch.
/// Compare the **full width** of the returned bounds, rounded up at
/// `precision`, against the absolute target. Inspect [`Report::stop`].
/// A nondegenerate run with m final panels uses 2m − 1 callbacks.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, cubature};
///
/// // Integrate x + y over [0, 2] × [0, 1]. The exact integral is 3.
/// let r = cubature::integrate(&[D::ZERO, D::ZERO], &[D::from(2), D::ONE],
///     16, &D::from(3), 4, |[x, y], mut cx| Ok(x.add_with(y, &mut cx)?))?;
/// assert_eq!(r.stop, cubature::Stop::Target);
/// assert!(r.bounds.contains(D::from(3)));
/// assert_eq!(r.evaluations, 7);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// Returns [`RealError::Limit`] outside 1–8 axes, 1–[`MAX_PRECISION`] digits,
/// 1–[`MAX_PANELS`] panels or above [`MAX_DIGITS`] digits per external coefficient.
/// Nonfinite arguments, a negative target and detected inconsistent
/// enclosures give [`RealError::Domain`]. Callback errors and arithmetic
/// failures including intermediate overflow propagate.
pub fn integrate<const N: usize>(
    from: &[Decimal; N],
    to: &[Decimal; N],
    precision: usize,
    target: &Decimal,
    max_panels: usize,
    mut range: impl FnMut(&[Bounds; N], Context) -> Result<Bounds, RealError>,
) -> Result<Report, RealError> {
    run(
        from,
        to,
        precision,
        target,
        max_panels,
        &mut |domain, cx, _| {
            Ok(Sample {
                range: range(domain, cx)?,
                center: None,
            })
        },
    )
}

/// Range and optional midpoint data on a panel.
struct Sample<const N: usize> {
    /// Enclosure over the whole panel.
    range: Bounds,
    /// Midpoint value and pure second derivative bounds.
    center: Option<(Bounds, [Bounds; N])>,
}

/// Joint evaluation of the range and optional curvature data.
type Callback<'a, const N: usize> =
    dyn FnMut(&[Bounds; N], Context, &mut Context) -> Result<Sample<N>, RealError> + 'a;

/// Validate the domain and integration options before refinement.
fn run<const N: usize>(
    from: &[Decimal; N],
    to: &[Decimal; N],
    precision: usize,
    target: &Decimal,
    max_panels: usize,
    range: &mut Callback<'_, N>,
) -> Result<Report, RealError> {
    if !(1..=MAX_DIMENSION).contains(&N)
        || !(1..=MAX_PRECISION).contains(&precision)
        || !(1..=MAX_PANELS).contains(&max_panels)
    {
        return Err(RealError::Limit);
    }
    for x in from.iter().chain(to).chain([target]) {
        if !x.is_finite() {
            return Err(RealError::Domain);
        }
        if x.precision() > MAX_DIGITS {
            return Err(RealError::Limit);
        }
    }
    if *target < Decimal::ZERO {
        return Err(RealError::Domain);
    }
    if from.iter().zip(to).any(|(a, b)| a == b) {
        return Ok(Report {
            bounds: Bounds::singleton(Decimal::ZERO)?,
            panels: 0,
            evaluations: 0,
            stop: Stop::Target,
        });
    }
    bounded(from, to, precision, target, max_panels, range)
}

/// A rectangular part of the domain with its integral enclosure.
struct Panel<const N: usize> {
    /// Closed interval on each axis.
    domain: [Bounds; N],
    /// Number of previous subdivisions on each axis.
    depth: [usize; N],
    /// Range of the integrand after intersecting with the parent range.
    image: Bounds,
    /// Bounds for the pure second derivatives, when available.
    second: Option<Box<[Bounds; N]>>,
    /// Product of the mean and volume bounds.
    integral: Bounds,
    /// Upper bound on the width of the integral enclosure.
    uncertainty: Decimal,
    /// Axis and interior midpoint for the next subdivision, if possible.
    split: Option<(usize, Decimal)>,
}

/// Choose the least subdivided axis whose rounded midpoint is interior.
fn midpoint<const N: usize>(
    domain: &[Bounds; N],
    depth: &[usize; N],
    mut cx: Context,
) -> Result<Option<(usize, Decimal)>, RealError> {
    let mut best = None;
    let mut count = usize::MAX;
    let half = Decimal::new(5, 1);
    for (axis, (x, &cuts)) in domain.iter().zip(depth).enumerate() {
        if cuts >= count {
            continue;
        }
        let (lo, hi) = x.as_bounds();
        let mid = cx.mul_add_mul(lo, &half, hi, &half);
        if !mid.is_finite()
            || cx
                .status()
                .intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE)
        {
            return Err(ConversionError::Range.into());
        }
        if *lo < mid && mid < *hi {
            best = Some((axis, mid));
            count = cuts;
        }
    }
    Ok(best)
}

impl<const N: usize> Panel<N> {
    /// Evaluate the range, enclose the integral and plan the next split.
    fn build(
        domain: [Bounds; N],
        depth: [usize; N],
        parent: Option<&Self>,
        base: Context,
        work: &mut Context,
        range: &mut Callback<'_, N>,
    ) -> Result<Self, RealError> {
        let Sample { range, center } = range(&domain, base, work)?;
        let image = restrict(range, parent.map(|p| &p.image))?;
        let (mean, second) = if let Some((center, mut second)) = center {
            let prior = parent.and_then(|p| p.second.as_deref());
            let mean = curvature::mean(&domain, &image, center, &mut second, prior, work)?;
            (mean, Some(Box::new(second)))
        } else {
            (image.clone(), None)
        };
        let mut volume = Bounds::singleton(Decimal::ONE)?;
        for axis in &domain {
            // The upper length alone would be unsafe for an image
            // bounded strictly above or below zero.
            volume = volume.mul_with(&length(axis, work)?, work)?;
        }
        let integral = volume.mul_with(&mean, work)?;
        let uncertainty = integral.width_with(work)?;
        let split = if uncertainty.is_zero() {
            None
        } else {
            midpoint(&domain, &depth, base)?
        };
        Ok(Self {
            domain,
            depth,
            image,
            second,
            integral,
            uncertainty,
            split,
        })
    }

    /// Adjacent closed boxes agree on shared faces, edges and corners.
    fn check(&self, others: &[Self]) -> Result<(), RealError> {
        for b in others {
            let incompatible = !overlap(&self.image, &b.image)
                || self
                    .second
                    .as_deref()
                    .zip(b.second.as_deref())
                    .is_some_and(|(x, y)| x.iter().zip(y).any(|(a, b)| !overlap(a, b)));
            if incompatible
                && self
                    .domain
                    .iter()
                    .zip(&b.domain)
                    .all(|(a, b)| overlap(a, b))
            {
                return Err(RealError::Domain);
            }
        }
        Ok(())
    }
}

/// Enclose the length of one axis.
fn length(axis: &Bounds, work: &mut Context) -> Result<Bounds, RealError> {
    let (lo, hi) = axis.as_bounds();
    Ok(Bounds::singleton(hi.clone())?.sub_with(&Bounds::singleton(lo.clone())?, work)?)
}

/// Check the digit budget and intersect with the parent enclosure.
fn restrict(value: Bounds, parent: Option<&Bounds>) -> Result<Bounds, RealError> {
    let (a, b) = value.as_bounds();
    if a.precision().max(b.precision()) > MAX_DIGITS {
        return Err(RealError::Limit);
    }
    match parent {
        Some(bound) => value.intersection(bound.clone()).ok_or(RealError::Domain),
        None => Ok(value),
    }
}

/// Whether two closed intervals share at least one point.
fn overlap(a: &Bounds, b: &Bounds) -> bool {
    let (lo, hi) = a.as_bounds();
    let (x, y) = b.as_bounds();
    lo <= y && x <= hi
}

/// Prefer the earlier panel on a tie. Left children precede right ones.
fn widest<const N: usize>(panels: &[Panel<N>]) -> Option<usize> {
    let mut best = None;
    let mut width = &Decimal::ZERO;
    for (index, panel) in panels.iter().enumerate() {
        if panel.split.is_some() && panel.uncertainty > *width {
            best = Some(index);
            width = &panel.uncertainty;
        }
    }
    best
}

/// Refine the largest uncertainty after checking input sizes and limits.
#[expect(
    clippy::indexing_slicing,
    reason = "midpoint chooses the split axis by enumerating the N coordinates"
)]
#[inline(never)]
fn bounded<const N: usize>(
    from: &[Decimal; N],
    to: &[Decimal; N],
    precision: usize,
    target: &Decimal,
    max_panels: usize,
    range: &mut Callback<'_, N>,
) -> Result<Report, RealError> {
    let base = Context::new(precision).map_err(|_| RealError::Limit)?;
    let mut out = base;
    let mut work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
    let zero = Bounds::singleton(Decimal::ZERO)?;
    let mut domain = core::array::from_fn(|_| zero.clone());
    let mut reversed = false;
    for ((a, b), axis) in from.iter().zip(to).zip(&mut domain) {
        *axis = if a < b {
            Bounds::new(a.clone(), b.clone())?
        } else {
            reversed = !reversed;
            Bounds::new(b.clone(), a.clone())?
        };
    }
    let first = Panel::build(domain, [0; N], None, base, &mut work, range)?;
    let mut bounds = first.integral.round_with(&mut out)?;
    let mut panels = vec![first];
    let stop = loop {
        if bounds.width_with(&mut out)? <= *target {
            break Stop::Target;
        }
        if panels.len() == max_panels {
            break Stop::Budget;
        }
        let Some(index) = widest(&panels) else {
            break Stop::Stalled;
        };
        panels.try_reserve(1).map_err(|_| RealError::Limit)?;
        let parent = panels.remove(index);
        let (axis, mid) = parent.split.clone().ok_or(RealError::Unresolved)?;
        let (lo, hi) = parent.domain[axis].as_bounds();
        let mut depth = parent.depth;
        depth[axis] += 1;
        for (offset, child) in [
            Bounds::new(lo.clone(), mid.clone())?,
            Bounds::new(mid, hi.clone())?,
        ]
        .into_iter()
        .enumerate()
        {
            let mut domain = parent.domain.clone();
            domain[axis] = child;
            let panel = Panel::build(domain, depth, Some(&parent), base, &mut work, range)?;
            panel.check(&panels)?;
            panels.insert(index + offset, panel);
        }
        // Sum the complete partition with guard digits. Ordinary
        // interval subtraction would retain a removed panel's uncertainty.
        let mut total = zero.clone();
        for panel in &panels {
            total = total.add_with(&panel.integral, &mut work)?;
        }
        bounds = bounds
            .intersection(total.round_with(&mut out)?)
            .ok_or(RealError::Domain)?;
    };
    if reversed {
        bounds = bounds.try_neg()?;
    }
    let n = panels.len();
    Ok(Report {
        bounds,
        panels: n,
        evaluations: n + (n - 1),
        stop,
    })
}
