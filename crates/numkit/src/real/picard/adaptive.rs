//! Bounded retries by bisection of unresolved time intervals.

use alloc::vec;

use super::{Derivatives, Field, checked_step, validate};
use crate::{
    Context, ConversionError, Decimal, Status,
    real::{Bounds, RealError},
};

mod control;
pub use control::{ControlledReport, FlowSegment, integrate_controlled};

/// Maximum total number of attempted steps, including rejections.
pub const MAX_TRIALS: usize = usize::MAX;

/// Work limits for one call to [`integrate`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Adaptive {
    /// Output precision of each successful step in significant digits.
    pub precision: usize,
    /// Maximum further enclosure passes in each trial, including retries.
    pub refinements: usize,
    /// Maximum number of successful and rejected trials together.
    pub max_trials: usize,
}

/// Reason for stopping at the last certified time.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AdaptiveStop {
    /// The final requested time was reached.
    Reached,
    /// The trial count reached the requested limit.
    Budget,
    /// A rejected trial had no strictly interior rounded midpoint.
    Stalled,
}

/// Enclosures over a certified prefix, possibly of zero duration.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct AdaptiveReport<const N: usize> {
    /// Exact time reached. Check this or [`Self::stop`] before using the state.
    pub time: Decimal,
    /// State enclosure at the reported time.
    pub endpoint: [Bounds; N],
    /// Coordinate hull from the initial time through the reported time.
    pub path: [Bounds; N],
    /// Successful steps contributing to the result.
    pub accepted: usize,
    /// Trials ending in [`RealError::Unresolved`], including failed tube calls
    /// and accuracy rejections under [`integrate_controlled`].
    pub rejected: usize,
    /// All field callback invocations, including those in rejected trials.
    pub evaluations: usize,
    /// Whether the requested end time was reached.
    pub stop: AdaptiveStop,
}

/// Advance through certified [`super::enclose_step`] calls, bisecting on uncertainty.
///
/// Try the whole interval first, in either direction. The `tube` callback
/// receives the exact start and end of each trial, the **entire** current
/// state box and a fresh context with 16 guard digits. Supply a candidate
/// closed box containing that starting box. The same field and regularity
/// requirements as [`super::enclose_step`] apply throughout. Bounds for a family
/// of fields must cover every admissible member on every call. Propagating
/// state boxes independently of fixed parameter values can widen later
/// enclosures.
///
/// [`RealError::Unresolved`] from the proof or either callback discards
/// the whole trial and requests bisection. Retry the first half before
/// the second in integration order. Every success propagates its rounded
/// endpoint and joins its whole path to the accumulated hull. This adapts
/// to failed proofs, with no prescribed objective on enclosure width.
///
/// Only [`AdaptiveStop::Reached`] establishes coverage through `to`.
/// All reports certify the prefix through the returned time. If no step
/// succeeds this is the original unrounded initial box. Equal times
/// succeed without callbacks even with zero trial budget.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, picard::{Adaptive, AdaptiveStop, Field, integrate}};
///
/// // y′=y, y(0)=0 stays at zero. A step of length 1 cannot
/// // certify a strict contraction, but two half steps can.
/// let zero = Bounds::singleton(D::ZERO)?;
/// let limits = Adaptive { precision: 16, refinements: 1, max_trials: 3 };
/// let r = integrate(&[zero.clone()], &D::ZERO, &D::ONE, limits,
///     |_, _, state, _| Ok(state.clone()),
///     |_, [y], _| Ok(Field {
///         value: [y.clone()], time: [zero.clone()],
///         jacobian: [[Bounds::singleton(D::ONE)?]],
///     }))?;
/// assert_eq!(r.stop, AdaptiveStop::Reached);
/// assert_eq!((r.accepted, r.rejected), (2, 1));
/// assert_eq!(r.endpoint, [zero]);
/// # Ok::<(),numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// The same limits as [`super::enclose_step`] apply. An unrepresentable total
/// field count gives [`RealError::Limit`]. Invalid tubes, arithmetic failures and
/// errors other than [`RealError::Unresolved`] from the step or callbacks
/// propagate, even after a successful prefix.
pub fn integrate<const N: usize>(
    initial: &[Bounds; N],
    from: &Decimal,
    to: &Decimal,
    limits: Adaptive,
    tube: impl FnMut(&Decimal, &Decimal, &[Bounds; N], Context) -> Result<[Bounds; N], RealError>,
    field: impl FnMut(&Bounds, &[Bounds; N], Context) -> Result<Field<N>, RealError>,
) -> Result<AdaptiveReport<N>, RealError> {
    advance(initial, from, to, limits, tube, field, |_, _, _, _| Ok(()))
}

/// Bisect unresolved trials and retain only steps approved by `accept`.
fn advance<const N: usize>(
    initial: &[Bounds; N],
    from: &Decimal,
    to: &Decimal,
    limits: Adaptive,
    mut tube: impl FnMut(&Decimal, &Decimal, &[Bounds; N], Context) -> Result<[Bounds; N], RealError>,
    mut field: impl FnMut(&Bounds, &[Bounds; N], Context) -> Result<Field<N>, RealError>,
    mut accept: impl FnMut(&Decimal, &Decimal, Derivatives<N>, Context) -> Result<(), RealError>,
) -> Result<AdaptiveReport<N>, RealError> {
    validate(initial, from, to, limits.precision, limits.refinements)?;
    let base = Context::new(limits.precision + 16).map_err(|_| RealError::Limit)?;
    let mut report = AdaptiveReport {
        time: from.clone(),
        endpoint: initial.clone(),
        path: initial.clone(),
        accepted: 0,
        rejected: 0,
        evaluations: 0,
        stop: AdaptiveStop::Reached,
    };
    if from == to {
        return Ok(report);
    }
    // Only rejected trials grow the stack. Each new cut is the exact
    // end of the first substep and the exact start of the next one.
    let mut pending = vec![to.clone()];
    while let Some(end) = pending.pop() {
        if report.accepted + report.rejected == limits.max_trials {
            report.stop = AdaptiveStop::Budget;
            break;
        }
        let trial = tube(&report.time, &end, &report.endpoint, base).and_then(|candidate| {
            let trial = checked_step(
                &report.endpoint,
                &candidate,
                &report.time,
                &end,
                limits.precision,
                limits.refinements,
                |time, state, cx| {
                    // Count actual calls across trials. The product of both
                    // requested budgets can overflow even on short runs.
                    report.evaluations =
                        report.evaluations.checked_add(1).ok_or(RealError::Limit)?;
                    field(time, state, cx)
                },
            )?;
            let data = trial.derivatives.ok_or(RealError::Domain)?;
            accept(&report.time, &end, data, base)?;
            Ok(trial.report)
        });
        match trial {
            Ok(step) => {
                report.time = end;
                report.endpoint = step.endpoint;
                for (path, part) in report.path.iter_mut().zip(step.path) {
                    *path = path.clone().hull(part);
                }
                report.accepted += 1;
            }
            Err(RealError::Unresolved) => {
                report.rejected += 1;
                if report.accepted + report.rejected == limits.max_trials {
                    report.stop = AdaptiveStop::Budget;
                    break;
                }
                let Some(mid) = midpoint(&report.time, &end, base)? else {
                    report.stop = AdaptiveStop::Stalled;
                    break;
                };
                pending.try_reserve(2).map_err(|_| RealError::Limit)?;
                pending.push(end);
                pending.push(mid);
            }
            Err(error) => return Err(error),
        }
    }
    Ok(report)
}

/// Round the average in one operation and check its range.
fn half_sum(a: &Decimal, b: &Decimal, mut cx: Context) -> Result<Decimal, RealError> {
    let half = Decimal::new(5, 1);
    let mid = cx.mul_add_mul(a, &half, b, &half);
    if !mid.is_finite()
        || cx
            .status()
            .intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE)
    {
        return Err(ConversionError::Range.into());
    }
    Ok(mid)
}

/// Choose a strictly interior time or stop subdivision.
fn midpoint(a: &Decimal, b: &Decimal, cx: Context) -> Result<Option<Decimal>, RealError> {
    let mid = half_sum(a, b, cx)?;
    Ok(((a < &mid && &mid < b) || (b < &mid && &mid < a)).then_some(mid))
}
