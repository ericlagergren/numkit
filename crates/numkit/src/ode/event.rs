//! Terminal scalar events on accepted Dormand–Prince steps.

use alloc::{boxed::Box, vec::Vec};

use super::{
    Options, Solution, Trial, arithmetic,
    embedded::{End, Monitor, Step},
    rk45, validate,
};
use crate::{Context, ConversionError, Decimal, Rounding};

/// Sign transition in the direction of integration, including reverse time.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EventDirection {
    /// Either direction, including a zero at the initial point.
    Any,
    /// A negative value followed by a nonnegative value.
    Rising,
    /// A positive value followed by a nonpositive value.
    Falling,
}

/// Limits on endpoint sampling and terminal event localization.
#[derive(Clone, Debug, PartialEq)]
pub struct EventOptions {
    /// Which transitions stop the solve.
    pub direction: EventDirection,
    /// Optional positive maximum time interval between accepted points.
    pub max_step: Option<Decimal>,
    /// Positive absolute tolerance for the width of a time bracket.
    pub time_tolerance: Decimal,
    /// Maximum midpoint evaluations after detecting a transition.
    pub max_bisections: u32,
}

impl EventOptions {
    /// Historical midpoint evaluation limit, no longer enforced.
    pub const MAX_BISECTIONS: u32 = 4096;

    /// Reject invalid controls before either callback.
    fn validate(&self) -> Result<(), ConversionError> {
        for x in core::iter::once(&self.time_tolerance).chain(&self.max_step) {
            validate(x)?;
            if *x <= Decimal::ZERO {
                return Err(ConversionError::Invalid);
            }
        }
        Ok(())
    }
}

/// One evaluated point on the numerical trajectory.
#[derive(Clone, Debug, PartialEq)]
pub struct EventPoint {
    /// Sample time.
    pub time: Decimal,
    /// Accepted or interpolated state.
    pub state: Vec<Decimal>,
    /// Value returned by the event function.
    pub value: Decimal,
}

/// How localization of an observed event stopped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EventStatus {
    /// The callback returned zero at a sampled numerical state.
    Zero,
    /// Opposite signs with a time span at most the requested tolerance.
    Bracketed,
    /// Opposite signs remain beyond tolerance at the bisection budget.
    Limit,
    /// Working precision could no longer separate the midpoint.
    Resolution,
}

/// First detected terminal transition. This is a numerical estimate.
#[derive(Clone, Debug, PartialEq)]
pub struct EventHit {
    /// Samples in increasing time order, also for backward integration.
    /// A zero duplicates the same sample.
    pub bracket: Box<[EventPoint; 2]>,
    /// Whether localization met the time tolerance.
    pub status: EventStatus,
    /// Number of midpoint event calls.
    pub bisections: u32,
    /// Number of accepted steps including the one containing this event.
    pub accepted: u32,
    /// Number of rejected trials.
    pub rejected: u32,
    /// Number of derivative calls.
    pub evaluations: u32,
    /// Full accepted trial containing the event, absent at an initial zero.
    pub last: Option<Trial>,
}

/// A normal solver stop or an observed terminal transition.
#[derive(Clone, Debug, PartialEq)]
pub enum EventOutcome {
    /// No matching transition was observed. Inspect [`Solution::stop`].
    Integration(Solution),
    /// Inspect [`EventHit::status`] before using the time bracket.
    Event(EventHit),
}

/// Result and event work of [`solve_rk45_until`].
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct EventReport {
    /// Solver stop or terminal event.
    pub outcome: EventOutcome,
    /// Initial, accepted endpoint and midpoint calls to the event function.
    pub event_evaluations: u32,
}

/// Evaluate the cubic Hermite interpolant using the nearer endpoint
/// as origin. Reverse both the step and the slopes' roles on the far half.
fn interpolate(
    mut cx: Context,
    step: &Step<'_>,
    time: &Decimal,
) -> Result<Option<Vec<Decimal>>, ConversionError> {
    let [a, b] = &step.ends;
    let da = cx.sub(time, a.time);
    let db = cx.sub(time, b.time);
    let (left, right, dt, h) = if da.abs() <= db.abs() {
        (a, b, da, step.trial.step.clone())
    } else {
        (b, a, db, -&step.trial.step)
    };
    let r = cx.div(&dt, &h);
    arithmetic(&cx)?;
    if r <= Decimal::ZERO || r >= Decimal::ONE {
        return Ok(None);
    }
    let u = cx.sub(&Decimal::ONE, &r);
    let twice = cx.add(&r, &r);
    let factor = cx.sub(&Decimal::from(3), &twice);
    let w = cx.mul(&r, &factor);
    let u2 = cx.mul(&u, &u);
    let neg_ru = -cx.mul(&r, &u);
    let mut state = crate::nonlinear::try_vec(left.state.len())?;
    for ((a, b), (f, g)) in left
        .state
        .iter()
        .zip(right.state)
        .zip(left.slope.iter().zip(right.slope))
    {
        let delta = cx.sub(b, a);
        let slope = cx.mul_add_mul(&u2, f, &neg_ru, g);
        let increment = cx.mul_add_mul(&w, &delta, &h, &slope);
        state.push(cx.fma(&r, &increment, a));
    }
    arithmetic(&cx)?;
    Ok(Some(state))
}

/// One user function and the last accepted event value.
struct Watch<'a, F> {
    /// Context copied afresh for each callback.
    base: Context,
    /// Localization controls.
    options: &'a EventOptions,
    /// Scalar event function.
    event: F,
    /// Cached value at the start of the current trial.
    previous: Decimal,
    /// Event calls so far.
    evaluations: u32,
}

impl<F> Watch<'_, F>
where
    F: FnMut(&mut Context, &Decimal, &[Decimal]) -> Result<Decimal, ConversionError>,
{
    /// Check the callback result and arithmetic before retaining its sign.
    fn call(&mut self, t: &Decimal, y: &[Decimal]) -> Result<Decimal, ConversionError> {
        let mut cx = self.base;
        super::count_call(&mut self.evaluations)?;
        let value = (self.event)(&mut cx, t, y)?;
        validate(&value)?;
        arithmetic(&cx)?;
        Ok(value)
    }

    /// Bisect a strict sign change on the original accepted cubic.
    fn refine(
        &mut self,
        step: &Step<'_>,
        points: &mut [EventPoint; 2],
    ) -> Result<(EventStatus, u32), ConversionError> {
        if points[0].time > points[1].time {
            points.reverse();
        }
        let [lo, hi] = points;
        let mut up = self.base.with_rounding(Rounding::Ceiling);
        up.p = up.p.max(self.options.time_tolerance.precision());
        let half = Decimal::new(5, 1);
        let mut calls = 0;
        loop {
            let width = up.sub(&hi.time, &lo.time);
            arithmetic(&up)?;
            if width <= self.options.time_tolerance {
                return Ok((EventStatus::Bracketed, calls));
            }
            if calls == self.options.max_bisections {
                return Ok((EventStatus::Limit, calls));
            }
            let mut cx = self.base;
            let time = cx.mul_add_mul(&lo.time, &half, &hi.time, &half);
            arithmetic(&cx)?;
            if time <= lo.time || time >= hi.time {
                return Ok((EventStatus::Resolution, calls));
            }
            let Some(state) = interpolate(self.base, step, &time)? else {
                return Ok((EventStatus::Resolution, calls));
            };
            let value = self.call(&time, &state)?;
            calls += 1;
            let mid = EventPoint { time, state, value };
            if mid.value.is_zero() {
                *lo = clone_point(&mid)?;
                *hi = mid;
                return Ok((EventStatus::Zero, calls));
            }
            if mid.value.is_sign_negative() == lo.value.is_sign_negative() {
                *lo = mid;
            } else {
                *hi = mid;
            }
        }
    }
}

/// Fallibly clone an event point's coordinate vector.
fn clone_point(point: &EventPoint) -> Result<EventPoint, ConversionError> {
    Ok(EventPoint {
        time: point.time.clone(),
        state: crate::nonlinear::try_vec_from_slice(&point.state)?,
        value: point.value.clone(),
    })
}

/// Fallibly clone a trial record's component error vector.
fn clone_trial(trial: &Trial) -> Result<Trial, ConversionError> {
    Ok(Trial {
        step: trial.step.clone(),
        errors: crate::nonlinear::try_vec_from_slice(&trial.errors)?,
        ratio: trial.ratio.clone(),
    })
}

impl<F> Monitor for Watch<'_, F>
where
    F: FnMut(&mut Context, &Decimal, &[Decimal]) -> Result<Decimal, ConversionError>,
{
    type Report = EventReport;

    fn cap(&self) -> Option<&Decimal> {
        self.options.max_step.as_ref()
    }

    fn observe(&mut self, step: Step<'_>) -> Result<Option<EventReport>, ConversionError> {
        let [a, b] = &step.ends;
        let next = self.call(b.time, b.state)?;
        let rising = self.previous < Decimal::ZERO && next >= Decimal::ZERO;
        let falling = self.previous > Decimal::ZERO && next <= Decimal::ZERO;
        let matches = match self.options.direction {
            EventDirection::Any => rising || falling,
            EventDirection::Rising => rising,
            EventDirection::Falling => falling,
        };
        if !matches {
            self.previous = next;
            return Ok(None);
        }
        let sample = |end: &End<'_>, value| -> Result<EventPoint, ConversionError> {
            Ok(EventPoint {
                time: end.time.clone(),
                state: crate::nonlinear::try_vec_from_slice(end.state)?,
                value,
            })
        };
        let (bracket, status, bisections) = if next.is_zero() {
            let point = sample(b, next)?;
            ([clone_point(&point)?, point], EventStatus::Zero, 0)
        } else {
            let mut bracket = [sample(a, self.previous.clone())?, sample(b, next)?];
            let (status, bisections) = self.refine(&step, &mut bracket)?;
            (bracket, status, bisections)
        };
        let hit = EventHit {
            bracket: Box::new(bracket),
            status,
            bisections,
            accepted: step.accepted,
            rejected: step.rejected,
            evaluations: step.evaluations,
            last: Some(clone_trial(step.trial)?),
        };
        Ok(Some(EventReport {
            outcome: EventOutcome::Event(hit),
            event_evaluations: self.evaluations,
        }))
    }

    fn finish(self, solution: Solution) -> EventReport {
        EventReport {
            outcome: EventOutcome::Integration(solution),
            event_evaluations: self.evaluations,
        }
    }
}

/// Run [`super::solve_rk45`] until the first detected scalar event or
/// normal solver stop. The event callback receives a fresh context, time
/// and numerical state. It must be deterministic and continuous along
/// the interpolated trajectory.
///
/// Sample once at the initial point even at zero span or zero attempt
/// budget. An initial zero triggers only [`EventDirection::Any`].
/// Directional filters require a preceding strict sign. Sample accepted
/// endpoints, excluding all rejected steps and internal stages.
///
/// A crossing is bisected on the cubic Hermite interpolant using both
/// endpoint derivatives. Tangencies and multiple roots within one step
/// can be missed. A narrow time bracket does not bound the error in the
/// solution or in the true event time. Inspect [`EventHit::status`].
/// At most `1 + options.max_attempts + events.max_bisections` event
/// calls are made. The event search needs no extra derivative calls.
/// Event calls have their own checked `u32` counter.
///
/// ```
/// use numkit::{Decimal as D, ode};
/// let options = ode::Options {
///     precision: 24,
///     initial_step: D::ONE,
///     absolute_tolerance: D::new(1, 10),
///     relative_tolerance: D::ZERO,
///     max_attempts: 100,
/// };
/// let events = ode::EventOptions {
///     direction: ode::EventDirection::Rising,
///     max_step: None,
///     time_tolerance: D::new(1, 6),
///     max_bisections: 40,
/// };
/// // y′ = 1, y(0) = 0. Stop when y reaches 0.5.
/// let report = ode::solve_rk45_until(D::ZERO, D::ONE, &[D::ZERO], &options, &events,
///     |_, _, _, out| { out.fill(D::ONE); Ok(()) },
///     |cx, _, y| Ok(cx.sub(&y[0], &D::new(5, 1))),
/// )?;
/// let ode::EventOutcome::Event(hit) = report.outcome else { panic!("expected event") };
/// assert_eq!(hit.status, ode::EventStatus::Zero);
/// assert_eq!(hit.bracket[0].time, D::new(5, 1));
/// assert_eq!(report.event_evaluations, 3);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// # Errors
///
/// As for [`super::solve_rk45`]. Requires positive finite time tolerance
/// and optional step cap. Event values must be finite and representable.
/// Invalid controls, resource exhaustion and arithmetic failures follow
/// the solver's error rules. Callback errors propagate.
pub fn solve_rk45_until(
    start: Decimal,
    end: Decimal,
    initial: &[Decimal],
    options: &Options,
    events: &EventOptions,
    derivative: impl FnMut(
        &mut Context,
        &Decimal,
        &[Decimal],
        &mut [Decimal],
    ) -> Result<(), ConversionError>,
    event: impl FnMut(&mut Context, &Decimal, &[Decimal]) -> Result<Decimal, ConversionError>,
) -> Result<EventReport, ConversionError> {
    let base = options.context(&start, &end, initial)?;
    events.validate()?;
    let mut watch = Watch {
        base,
        options: events,
        event,
        previous: Decimal::ZERO,
        evaluations: 0,
    };
    let value = watch.call(&start, initial)?;
    if value.is_zero() && events.direction == EventDirection::Any {
        let point = EventPoint {
            time: start,
            state: crate::nonlinear::try_vec_from_slice(initial)?,
            value,
        };
        return Ok(EventReport {
            outcome: EventOutcome::Event(EventHit {
                bracket: Box::new([clone_point(&point)?, point]),
                status: EventStatus::Zero,
                bisections: 0,
                accepted: 0,
                rejected: 0,
                evaluations: 0,
                last: None,
            }),
            event_evaluations: 1,
        });
    }
    watch.previous = value;
    rk45::pair().integrate(start, end, initial, options, derivative, watch)
}
