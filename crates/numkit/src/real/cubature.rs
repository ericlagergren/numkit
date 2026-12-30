//! Validated adaptive integration on finite Cartesian boxes.

use alloc::vec::Vec;

use crate::{
    Context, ConversionError, Decimal, Status,
    real::{
        Bounds, RealError,
        workspace::{max_elements, try_as_array, try_vec, try_vec_filled, try_vec_from_slice},
    },
};

mod curvature;
pub use curvature::{Midpoint, integrate_midpoint};

/// Maximum number of integration axes.
pub const MAX_DIMENSION: usize = max_elements::<Bounds>(isize::MAX as usize);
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
/// Returns [`RealError::Limit`] outside 1–[`MAX_DIMENSION`] axes, 1–[`MAX_PRECISION`] digits,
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
    run_slices(
        from,
        to,
        precision,
        target,
        max_panels,
        &mut |domain, cx, _| {
            Ok(Sample {
                range: range(try_as_array(domain)?, cx)?,
                center: None,
            })
        },
    )
}

/// Range and optional midpoint data on a panel.
struct Sample {
    /// Enclosure over the whole panel.
    range: Bounds,
    /// Midpoint value and pure second derivative bounds.
    center: Option<(Bounds, Vec<Bounds>)>,
}

/// Joint evaluation of the range and optional curvature data.
type Callback<'a> = dyn FnMut(&[Bounds], Context, &mut Context) -> Result<Sample, RealError> + 'a;

/// Validate the domain and integration options before refinement.
fn run_slices(
    from: &[Decimal],
    to: &[Decimal],
    precision: usize,
    target: &Decimal,
    max_panels: usize,
    range: &mut Callback<'_>,
) -> Result<Report, RealError> {
    if from.len() != to.len() {
        return Err(RealError::Domain);
    }
    let dimension = from.len();
    if !(1..=MAX_DIMENSION).contains(&dimension)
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
    bounded_slices(from, to, precision, target, max_panels, range)
}

/// A rectangular part of the domain with its integral enclosure.
struct Panel {
    /// Closed interval on each axis.
    domain: Vec<Bounds>,
    /// Number of previous subdivisions on each axis.
    depth: Vec<usize>,
    /// Range of the integrand after intersecting with the parent range.
    image: Bounds,
    /// Bounds for the pure second derivatives, when available.
    second: Option<Vec<Bounds>>,
    /// Product of the mean and volume bounds.
    integral: Bounds,
    /// Upper bound on the width of the integral enclosure.
    uncertainty: Decimal,
    /// Axis and interior midpoint for the next subdivision, if possible.
    split: Option<(usize, Decimal)>,
}

/// Choose the least subdivided axis whose rounded midpoint is interior.
fn midpoint(
    domain: &[Bounds],
    depth: &[usize],
    mut cx: Context,
) -> Result<Option<(usize, Decimal)>, RealError> {
    if domain.len() != depth.len() {
        return Err(RealError::Domain);
    }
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

impl Panel {
    /// Evaluate the range, enclose the integral and plan the next split.
    fn build(
        domain: Vec<Bounds>,
        depth: Vec<usize>,
        parent: Option<(&Bounds, Option<&[Bounds]>)>,
        base: Context,
        work: &mut Context,
        range: &mut Callback<'_>,
    ) -> Result<Self, RealError> {
        let Sample { range, center } = range(&domain, base, work)?;
        let image = restrict(range, parent.map(|(image, _)| image))?;
        let (mean, second) = if let Some((center, mut second)) = center {
            if second.len() != domain.len() {
                return Err(RealError::Domain);
            }
            let prior = parent.and_then(|(_, second)| second);
            let mean = curvature::mean(&domain, &image, center, &mut second, prior, work)?;
            (mean, Some(second))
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
fn widest(panels: &[Panel]) -> Option<usize> {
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
#[inline(never)]
fn bounded_slices(
    from: &[Decimal],
    to: &[Decimal],
    precision: usize,
    target: &Decimal,
    max_panels: usize,
    range: &mut Callback<'_>,
) -> Result<Report, RealError> {
    let dimension = from.len();
    let base = Context::new(precision).map_err(|_| RealError::Limit)?;
    let mut out = base;
    let mut work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
    let zero = Bounds::singleton(Decimal::ZERO)?;
    let mut domain = try_vec(dimension)?;
    let mut reversed = false;
    for (a, b) in from.iter().zip(to) {
        let axis = if a < b {
            Bounds::new(a.clone(), b.clone())?
        } else {
            reversed = !reversed;
            Bounds::new(b.clone(), a.clone())?
        };
        domain.push(axis);
    }
    let depth = try_vec_filled(&0usize, dimension)?;
    let first = Panel::build(domain, depth, None, base, &mut work, range)?;
    let mut bounds = first.integral.round_with(&mut out)?;
    let mut panels = try_vec(1)?;
    panels.push(first);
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
        let mut parent = panels.remove(index);
        let (axis, mid) = parent.split.clone().ok_or(RealError::Unresolved)?;
        let (lo, hi) = parent
            .domain
            .get(axis)
            .ok_or(RealError::Unresolved)?
            .as_bounds();
        let children = [
            Bounds::new(lo.clone(), mid.clone())?,
            Bounds::new(mid, hi.clone())?,
        ];
        let mut depth = parent.depth;
        let cuts = depth.get_mut(axis).ok_or(RealError::Unresolved)?;
        *cuts = cuts.checked_add(1).ok_or(RealError::Limit)?;
        for (offset, child) in children.into_iter().enumerate() {
            let mut domain = if offset == 0 {
                try_vec_from_slice(&parent.domain)?
            } else {
                core::mem::take(&mut parent.domain)
            };
            *domain.get_mut(axis).ok_or(RealError::Unresolved)? = child;
            let child_depth = if offset == 0 {
                try_vec_from_slice(&depth)?
            } else {
                core::mem::take(&mut depth)
            };
            let panel = Panel::build(
                domain,
                child_depth,
                Some((&parent.image, parent.second.as_deref())),
                base,
                &mut work,
                range,
            )?;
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
    let evaluations = n
        .checked_sub(1)
        .and_then(|m| n.checked_add(m))
        .ok_or(RealError::Limit)?;
    Ok(Report {
        bounds,
        panels: n,
        evaluations,
        stop,
    })
}

#[cfg(test)]
mod tests {
    use super::{
        Bounds, Decimal, MAX_DIMENSION, RealError, Sample, Vec, max_elements, run_slices, try_vec,
    };
    use crate::real::workspace::checked_elements;

    #[test]
    fn dimension_and_allocation_guards() {
        let empty: &[Decimal] = &[];
        assert_eq!(
            run_slices(empty, empty, 8, &Decimal::ZERO, 1, &mut |_, _, _| Err(
                RealError::Unresolved
            ),)
            .err(),
            Some(RealError::Limit)
        );
        assert_eq!(
            run_slices(
                &[Decimal::ZERO],
                &[Decimal::ZERO, Decimal::ONE],
                8,
                &Decimal::ZERO,
                1,
                &mut |_, _, _| Err(RealError::Unresolved),
            )
            .err(),
            Some(RealError::Domain)
        );
        assert_eq!(
            run_slices(
                &[Decimal::ZERO],
                &[Decimal::ONE],
                8,
                &Decimal::ZERO,
                1,
                &mut |_, _, _| Ok(Sample {
                    range: Bounds::singleton(Decimal::ONE)?,
                    center: Some((Bounds::singleton(Decimal::ONE)?, Vec::new())),
                }),
            )
            .err(),
            Some(RealError::Domain)
        );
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
