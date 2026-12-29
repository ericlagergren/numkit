//! Monotone threshold contacts on validated trajectories.

use super::{
    Field, MAX_DIGITS, PolynomialOptions, PolynomialReport, point, restrict, validate_polynomial,
};
use crate::{
    Context, Decimal,
    real::{Bounds, RealError},
};

/// Validation and time localization controls for yᵢ(t) = level.
#[derive(Clone, Debug, PartialEq)]
pub struct Threshold {
    /// Polynomial trajectory validation options.
    pub options: PolynomialOptions,
    /// Zero-based state coordinate.
    pub component: usize,
    /// Exact target value of the coordinate.
    pub level: Decimal,
    /// Absolute width goal for the physical time interval.
    pub target: Decimal,
    /// Maximum interval Newton passes, 0 through 128.
    pub max_iterations: usize,
}

/// Why the certified contact time bracket was retained.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ThresholdStop {
    /// The reported physical time interval meets the width goal.
    Target,
    /// All allowed updates have been used.
    Budget,
    /// A further normalized update could not shrink the enclosure.
    Stalled,
}

/// A conclusion about all admitted initial conditions and fixed fields.
#[derive(Clone, Debug, PartialEq)]
pub enum ThresholdOutcome {
    /// No admissible trajectory meets the threshold.
    Absent,
    /// Neither absence nor one contact per trajectory has been proved.
    Unresolved,
    /// Every trajectory meets the threshold exactly once, possibly at
    /// different times. Includes contacts at either endpoint.
    Unique {
        /// Time interval in increasing order, even for backward integration.
        time: Bounds,
        /// Number of attempted Newton updates.
        iterations: usize,
        /// Whether the width goal was achieved.
        stop: ThresholdStop,
    },
}

/// Trajectory certificate and threshold decision.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct ThresholdReport<const N: usize> {
    /// Full validated trajectory, independent of event localization.
    pub validation: PolynomialReport<N>,
    /// Contact certificate or undecided result.
    pub outcome: ThresholdOutcome,
    /// Total field calls, including trajectory validation.
    pub evaluations: usize,
}

/// Validate a polynomial trajectory and decide a coordinate threshold.
///
/// Uses [`validate_polynomial`]'s inputs, callback contract and limits.
/// Exclude a threshold outside the certified path. Otherwise, for a
/// nonzero step evaluate the field once more on the product of the
/// time interval and path enclosure. A strict velocity sign proves
/// monotonicity. Inclusive opposite sides at the two endpoints then
/// prove a unique contact for every admitted trajectory. Use interval
/// Newton to narrow the enclosure of **all** their contact times.
///
/// A derivative enclosure containing zero leaves a possible contact
/// unresolved, including possible tangencies. Equal times compare only
/// the exact initial box with the level. A proved contact at a common
/// endpoint preserves the supplied time. Other brackets round outward
/// to the requested precision and stay inside the exact time interval.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, picard::{
///     Field, PolynomialOptions, Threshold, ThresholdOutcome, locate_threshold,
/// }};
/// let query = Threshold {
///     options: PolynomialOptions {precision: 16, depth: 0}, component: 0,
///     level: D::ONE, target: D::ZERO, max_iterations: 3,
/// };
/// // y′=1, y(0)=0 and normalized trajectory P(s)=2s for 0≤t≤2.
/// let r = locate_threshold(&[Bounds::singleton(D::ZERO)?],
///     &[Bounds::new(D::ZERO, D::from(2))?], &D::ZERO, &D::from(2),
///     &[&[D::from(2),D::ZERO]], &query,
///     |_,_,_| Ok(Field {
///         value:[Bounds::singleton(D::ONE)?], time:[Bounds::singleton(D::ZERO)?],
///         jacobian:[[Bounds::singleton(D::ZERO)?]],
///     }))?;
/// let ThresholdOutcome::Unique{time,..}=r.outcome else {panic!()};
/// assert_eq!(time, Bounds::singleton(D::ONE)?);
/// # Ok::<(),numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// An invalid component, nonfinite level, negative or nonfinite
/// target or detected contradiction gives [`RealError::Domain`].
/// More than eight dimensions, 128 passes or [`MAX_DIGITS`] digits in a query decimal gives
/// [`RealError::Limit`]. Validation, field and arithmetic errors
/// propagate. A failed trajectory proof is an error. A valid trajectory
/// with an undecided threshold gives [`ThresholdOutcome::Unresolved`].
pub fn locate_threshold<const N: usize>(
    initial: &[Bounds; N],
    tube: &[Bounds; N],
    from: &Decimal,
    to: &Decimal,
    coefficients: &[&[Decimal]; N],
    query: &Threshold,
    mut field: impl FnMut(&Bounds, &[Bounds; N], Context) -> Result<Field<N>, RealError>,
) -> Result<ThresholdReport<N>, RealError> {
    let i = query.component;
    if i >= N
        || !query.level.is_finite()
        || !query.target.is_finite()
        || query.target < Decimal::ZERO
    {
        return Err(RealError::Domain);
    }
    if query.max_iterations > 128
        || query.level.precision().max(query.target.precision()) > MAX_DIGITS
    {
        return Err(RealError::Limit);
    }
    if N > super::MAX_DIMENSION {
        return Err(RealError::Limit);
    }
    bounded(initial, tube, from, to, coefficients, query, &mut field)
}

/// Validate the trajectory and decide the threshold for checked inputs.
/// Keep the quadratic [`Field`] storage out of the dimension check's stack frame.
#[expect(
    clippy::indexing_slicing,
    reason = "the caller checks that the component is below N"
)]
#[inline(never)]
fn bounded<const N: usize>(
    initial: &[Bounds; N],
    tube: &[Bounds; N],
    from: &Decimal,
    to: &Decimal,
    coefficients: &[&[Decimal]; N],
    query: &Threshold,
    field: &mut impl FnMut(&Bounds, &[Bounds; N], Context) -> Result<Field<N>, RealError>,
) -> Result<ThresholdReport<N>, RealError> {
    let i = query.component;
    let mut full = None;
    let validation = validate_polynomial(
        initial,
        tube,
        from,
        to,
        coefficients,
        query.options,
        |t, y, cx| {
            let f = field(t, y, cx)?;
            if full.is_none() {
                full = Some(f.clone());
            }
            Ok(f)
        },
    )?;
    let mut evaluations = validation.evaluations;
    let path = &validation.path[i];
    let outcome = if !path.contains(query.level.clone()) {
        ThresholdOutcome::Absent
    } else if from == to {
        if path.is_singleton() {
            exact(from)?
        } else {
            ThresholdOutcome::Unresolved
        }
    } else {
        let mut cx = Context::new(query.options.precision + 24).map_err(|_| RealError::Limit)?;
        let domain = point(from.clone())?.hull(point(to.clone())?);
        let mut f = field(&domain, &validation.path, cx)?;
        evaluations += 1;
        f.check()?;
        f.restrict(full.as_ref().ok_or(RealError::Domain)?)?;
        let crossing = Crossing {
            query,
            from,
            to,
            domain,
            velocity: &f.value[i],
            start: &initial[i],
            end: &validation.endpoint[i],
            path,
            coefficients: coefficients[i],
            radius: &validation.radius,
        };
        crossing.decide(&mut cx)?
    };
    Ok(ThresholdReport {
        validation,
        outcome,
        evaluations,
    })
}

/// Report a contact at exactly the supplied time.
fn exact(time: &Decimal) -> Result<ThresholdOutcome, RealError> {
    Ok(ThresholdOutcome::Unique {
        time: point(time.clone())?,
        iterations: 0,
        stop: ThresholdStop::Target,
    })
}

/// The selected coordinate over one nonzero step.
struct Crossing<'a> {
    /// Level, width goal and iteration limit.
    query: &'a Threshold,
    /// Initial time.
    from: &'a Decimal,
    /// Final time.
    to: &'a Decimal,
    /// Time interval in increasing order.
    domain: Bounds,
    /// Velocity bounds over the whole path.
    velocity: &'a Bounds,
    /// Bounds at the initial time.
    start: &'a Bounds,
    /// Bounds at the final time.
    end: &'a Bounds,
    /// Bounds over the whole step.
    path: &'a Bounds,
    /// Polynomial coefficients in descending order.
    coefficients: &'a [Decimal],
    /// Validated distance from the polynomial.
    radius: &'a Decimal,
}

impl Crossing<'_> {
    /// Exclude the level, prove a unique contact or leave it unresolved.
    fn decide(&self, cx: &mut Context) -> Result<ThresholdOutcome, RealError> {
        if self.velocity.contains_zero() {
            return Ok(ThresholdOutcome::Unresolved);
        }
        let increasing = (*self.velocity.as_bounds().0 > Decimal::ZERO) == (self.from < self.to);
        let (low, high) = if increasing {
            (self.start, self.end)
        } else {
            (self.end, self.start)
        };
        let level = &self.query.level;
        if low.as_bounds().0 >= high.as_bounds().1 {
            return Err(RealError::Domain);
        }
        if low.as_bounds().0 > level || high.as_bounds().1 < level {
            return Ok(ThresholdOutcome::Absent);
        }
        // A singleton at the level already proves contact even when
        // the opposite endpoint enclosure straddles the level.
        if self.start.is_singleton() && self.start.as_bounds().0 == level {
            return exact(self.from);
        }
        if self.end.is_singleton() && self.end.as_bounds().0 == level {
            return exact(self.to);
        }
        if low.as_bounds().1 > level || high.as_bounds().0 < level {
            return Ok(ThresholdOutcome::Unresolved);
        }
        self.narrow(cx)
    }

    /// Map normalized time to physical time inside the domain.
    fn time(
        &self,
        s: &Bounds,
        h: &Bounds,
        cx: &mut Context,
        out: &mut Context,
    ) -> Result<Bounds, RealError> {
        let mut time = h.mul_add_with(s, &point(self.from.clone())?, cx)?;
        let back = s.sub_with(&point(1)?, cx)?;
        restrict(
            &mut time,
            &h.mul_add_with(&back, &point(self.to.clone())?, cx)?,
        )?;
        time = time.round_with(out)?;
        restrict(&mut time, &self.domain)?;
        Ok(time)
    }

    /// Enclose the coordinate minus the level at normalized time m.
    fn residual(&self, m: &Bounds, h: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
        let mut value = point(0)?;
        for c in self.coefficients {
            value = value.mul_add_with(m, &point(c.clone())?, cx)?;
        }
        let spread = Bounds::new(-self.radius, self.radius.clone())?;
        value = value.add_with(&spread, cx)?;
        restrict(&mut value, self.path)?;
        // Also integrate the velocity enclosure from each endpoint.
        let forward = h.mul_with(m, cx)?;
        let backward = h.mul_with(&m.sub_with(&point(1)?, cx)?, cx)?;
        restrict(
            &mut value,
            &forward.mul_add_with(self.velocity, self.start, cx)?,
        )?;
        restrict(
            &mut value,
            &backward.mul_add_with(self.velocity, self.end, cx)?,
        )?;
        Ok(value.sub_with(&point(self.query.level.clone())?, cx)?)
    }

    /// Narrow the contact times by interval Newton updates.
    fn narrow(&self, cx: &mut Context) -> Result<ThresholdOutcome, RealError> {
        let mut out = Context::new(self.query.options.precision).map_err(|_| RealError::Limit)?;
        let h = point(self.to.clone())?.sub_with(&point(self.from.clone())?, cx)?;
        let slope = h.mul_with(self.velocity, cx)?;
        let mut s = Bounds::new(Decimal::ZERO, Decimal::ONE)?;
        let mut iterations = 0;
        loop {
            let time = self.time(&s, &h, cx, &mut out)?;
            let stop = if time.width_with(&mut out)? <= self.query.target {
                ThresholdStop::Target
            } else if iterations == self.query.max_iterations {
                ThresholdStop::Budget
            } else if slope.contains_zero() || s.is_singleton() {
                ThresholdStop::Stalled
            } else {
                let (a, b) = s.as_bounds();
                let mid = cx.mean(&[a.clone(), b.clone()])?;
                if a < &mid && &mid < b {
                    let m = point(mid)?;
                    let correction = self.residual(&m, &h, cx)?.div_with(&slope, cx)?;
                    let image = m.sub_with(&correction, cx)?;
                    let prior = s.clone();
                    restrict(&mut s, &image)?;
                    iterations += 1;
                    if s != prior {
                        continue;
                    }
                }
                ThresholdStop::Stalled
            };
            return Ok(ThresholdOutcome::Unique {
                time,
                iterations,
                stop,
            });
        }
    }
}
