//! Adaptive integration from certified ranges on closed subintervals.

use alloc::collections::BTreeMap;

use crate::{Context, ConversionError, Decimal, Finite, Interval, Status};

/// Why adaptive interval quadrature stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntegralStop {
    /// The width of the enclosure is at most the requested tolerance.
    Tolerance,
    /// The split budget was exhausted before reaching the tolerance.
    Limit,
}

/// A validated integral enclosure, conditional on the supplied range bounds.
#[derive(Debug, Clone, PartialEq)]
#[must_use]
pub struct IntegralBound {
    /// Contains the integral even on a budget stop. Its width bounds the
    /// absolute error of either endpoint. The exact midpoint has half that bound.
    pub enclosure: Interval<Decimal>,
    /// Total number of bisections.
    pub splits: u32,
    /// Whether the requested width was achieved.
    pub stop: IntegralStop,
}

/// Local range and its contribution to both endpoint sums.
struct Panel {
    /// Closed subinterval of integration.
    domain: Interval<Decimal>,
    /// Integrand range intersected with all ancestor bounds.
    range: Interval<Decimal>,
    /// Panel length times range.
    area: Interval<Decimal>,
}

/// Prioritize the largest area uncertainty. The unique left endpoint breaks ties.
type Queue = BTreeMap<(Finite<Decimal>, Finite<Decimal>), Panel>;

/// Add a panel to the queue and accumulate its endpoint contributions.
fn insert(
    queue: &mut Queue,
    total: &mut Interval<Decimal>,
    domain: Interval<Decimal>,
    range: Interval<Decimal>,
    cx: &mut Context,
) -> Result<(), ConversionError> {
    let length = Interval::singleton(domain.width_with(cx)?)?;
    let area = length.mul_with(&range, cx)?;
    *total = total.add_with(&area, cx)?;
    let width = area.width_with(cx)?;
    if !width.is_zero() {
        let key = (
            Finite::new(width)?,
            Finite::new(domain.as_bounds().0.clone())?,
        );
        queue.insert(
            key,
            Panel {
                domain,
                range,
                area,
            },
        );
    }
    Ok(())
}

impl Interval<Decimal> {
    /// Bound the definite integral over this interval by adaptive subdivision.
    ///
    /// For **every** closed panel, `range` must enclose all values of the same
    /// integrable function throughout that panel. Point samples alone do not
    /// suffice. If m ≤ f ≤ M on a panel of length h, its integral lies between
    /// h·m and h·M. Exact sums of these bounds include the integration error.
    ///
    /// Bisect the panel with largest h·(M−m) until the total enclosure width
    /// is at most `tolerance` or `limit` splits have been made. A singleton
    /// domain returns zero without evaluating the callback. Otherwise there
    /// are 1 + 2·splits calls, with at most 1 + splits panels in storage.
    /// Convert the result with [`crate::Ball::from_interval_with`] to obtain
    /// a rounded midpoint and a radius that also covers the rounding error.
    ///
    /// ```
    /// use numkit::{Context, Decimal, IntegralStop, Interval};
    /// let domain = Interval::new(Decimal::ZERO, Decimal::ONE)?;
    /// let mut cx = Context::new(12)?;
    /// let result = domain.integrate_range(&Decimal::new(5, 2), 32, |x| x.square_with(&mut cx))?;
    /// assert_eq!(result.stop, IntegralStop::Tolerance);
    /// // The integral of x² on [0,1] is 1/3.
    /// let three = Interval::singleton(Decimal::from(3))?;
    /// assert!(result.enclosure.mul_with(&three, &mut cx)?.contains(Decimal::ONE));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite or negative tolerances and disjoint child and parent
    /// ranges. Propagates callback errors and exact arithmetic limits.
    pub fn integrate_range(
        &self,
        tolerance: &Decimal,
        limit: u32,
        mut range: impl FnMut(&Self) -> Result<Self, ConversionError>,
    ) -> Result<IntegralBound, ConversionError> {
        if !tolerance.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if *tolerance < Decimal::ZERO {
            return Err(ConversionError::Invalid);
        }
        let mut cx = Context::UNLIMITED;
        let mut queue = Queue::new();
        let mut total = Self::singleton(Decimal::ZERO)?;
        if !self.is_singleton() {
            insert(&mut queue, &mut total, self.clone(), range(self)?, &mut cx)?;
        }
        let mut splits = 0;
        let stop = loop {
            let width = total.width_with(&mut cx)?;
            if cx.status().intersects(Status::INEXACT) {
                return Err(ConversionError::Range);
            }
            if width <= *tolerance {
                break IntegralStop::Tolerance;
            }
            if splits == limit {
                break IntegralStop::Limit;
            }
            let (_, parent) = queue.pop_last().ok_or(ConversionError::Range)?;
            // Remove exactly the two contributions previously added. Ordinary
            // interval subtraction would cross the endpoints and widen the sum.
            let (lo, hi) = total.as_bounds();
            let (a, b) = parent.area.as_bounds();
            let lower = cx.sub(lo, a);
            let upper = cx.sub(hi, b);
            if cx
                .status()
                .intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE | Status::INEXACT)
            {
                return Err(ConversionError::Range);
            }
            total = Self::new(lower, upper)?;
            let (lo, hi) = parent.domain.into_bounds();
            let endpoints = [lo, hi];
            let mid = Decimal::mean_exact(&endpoints)?;
            let [lo, hi] = endpoints;
            if mid <= lo || mid >= hi {
                return Err(ConversionError::Range);
            }
            for child in [Self::new(lo, mid.clone())?, Self::new(mid, hi)?] {
                let bounds = parent
                    .range
                    .clone()
                    .intersection(range(&child)?)
                    .ok_or(ConversionError::Invalid)?;
                insert(&mut queue, &mut total, child, bounds, &mut cx)?;
            }
            splits += 1;
        };
        Ok(IntegralBound {
            enclosure: total,
            splits,
            stop,
        })
    }
}
