//! Adaptive integration of decimal initial value problems.
//!
//! [`solve`] uses the explicit Bogacki–Shampine 3(2) pair and [`solve_rk45`]
//! uses Dormand–Prince 5(4). [`solve_rk78`] uses Fehlberg 8(7). For stiff
//! systems [`solve_stiff`] uses linearly implicit Euler step doubling.
//! [`solve_rk45_until`] monitors one terminal event. All methods
//! report local numerical estimates without a global error bound.
//!
//! Choose practical `u32` budgets. Each trial increments either the
//! accepted or rejected count, whose sum cannot exceed `max_attempts`.
//! Derivative, joint Jacobian and event calls can outnumber trials.
//! A solver returns [`ConversionError::Range`] before making a call
//! that would overflow the corresponding `u32` report counter.

use alloc::vec::Vec;
use core::mem;

use crate::{Context, ConversionError, Decimal, Rounding, Status};

mod embedded;
mod event;
mod rk45;
mod rk78;
mod stiff;
pub use event::{
    EventDirection, EventHit, EventOptions, EventOutcome, EventPoint, EventReport, EventStatus,
    solve_rk45_until,
};
pub use rk45::solve_rk45;
pub use rk78::solve_rk78;
pub use stiff::solve_stiff;

mod bdf;
pub use bdf::{BdfReport, solve_bdf2};

/// Controls shared by every component and trial.
#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// Working precision in significant decimal digits.
    pub precision: usize,
    /// Positive magnitude. The target time sets the direction.
    pub initial_step: Decimal,
    /// Positive error scale even when a component vanishes.
    pub absolute_tolerance: Decimal,
    /// Nonnegative scale relative to the larger endpoint magnitude.
    pub relative_tolerance: Decimal,
    /// Maximum number of attempted steps, including rejected trials.
    pub max_attempts: u32,
}

/// Reason for returning the current solution.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// The last accepted time equals the requested final time.
    Reached,
    /// The next attempt would exceed the supplied budget.
    Limit,
    /// Stage times could no longer be separated, or rounding erased a
    /// nonzero component increment in an otherwise acceptable step.
    Resolution,
}

/// Diagnostics for the last completed trial, even if it was rejected.
#[derive(Clone, Debug, PartialEq)]
pub struct Trial {
    /// Signed interval from the start of the trial to its proposed endpoint.
    pub step: Decimal,
    /// Absolute difference between the two approximations per component.
    pub errors: Vec<Decimal>,
    /// Maximum component error divided by its own tolerance scale.
    pub ratio: Decimal,
}

/// The last accepted point and work counts. Inspect [`Self::stop`] before
/// using this as an approximation at the requested final time.
#[must_use]
#[derive(Clone, Debug, PartialEq)]
pub struct Solution {
    /// Time reached, possibly the initial time.
    pub time: Decimal,
    /// Approximate state at that time.
    pub state: Vec<Decimal>,
    /// Number of steps committed.
    pub accepted: u32,
    /// Trials discarded for excessive error, singularity or lost state resolution.
    pub rejected: u32,
    /// Number of calls to the system derivative.
    pub evaluations: u32,
    /// Absent before the first attempt or after a failed implicit solve.
    pub last: Option<Trial>,
    /// Termination condition.
    pub stop: Stop,
}

impl Options {
    /// Historical component limit for explicit solvers, retained for compatibility and no longer enforced.
    pub const MAX_COMPONENTS: usize = 1024;
    /// Historical component limit for stiff solvers, retained for compatibility and no longer enforced.
    pub const MAX_STIFF_COMPONENTS: usize = 16;
    /// Historical precision and coefficient digit limit, retained for compatibility and no longer enforced.
    pub const MAX_DIGITS: usize = 4096;
    /// Historical attempt limit, retained for compatibility and no longer enforced.
    pub const MAX_ATTEMPTS: u32 = 1_000_000;

    /// Validate all parameters before evaluating the derivative.
    fn context(
        &self,
        start: &Decimal,
        end: &Decimal,
        y: &[Decimal],
    ) -> Result<Context, ConversionError> {
        for value in [
            start,
            end,
            &self.initial_step,
            &self.absolute_tolerance,
            &self.relative_tolerance,
        ]
        .into_iter()
        .chain(y)
        {
            validate(value)?;
        }
        if y.is_empty()
            || self.initial_step <= Decimal::ZERO
            || self.absolute_tolerance <= Decimal::ZERO
            || self.relative_tolerance < Decimal::ZERO
        {
            return Err(ConversionError::Invalid);
        }
        let cx = Context::new(self.precision).map_err(|_| ConversionError::Range)?;
        if !crate::coeff::fits((self.precision as u64).saturating_add(2052)) {
            return Err(ConversionError::Range);
        }
        Ok(cx)
    }
}

/// Check external inputs before large arithmetic or allocation.
fn validate(x: &Decimal) -> Result<(), ConversionError> {
    if !x.is_finite() {
        Err(ConversionError::NonFinite)
    } else if x.precision() > Context::MAX_PRECISION || !crate::coeff::fits(x.precision() as u64) {
        Err(ConversionError::Range)
    } else {
        Ok(())
    }
}

/// A lost nonzero estimate could falsely justify accepting a step.
fn arithmetic(cx: &Context) -> Result<(), ConversionError> {
    let failed = Status::INVALID_OPERATION
        | Status::DIVISION_BY_ZERO
        | Status::UNDERFLOW
        | Status::OVERFLOW
        | Status::INSUFFICIENT_STORAGE;
    if cx.status().intersects(failed) {
        Err(ConversionError::Range)
    } else {
        Ok(())
    }
}

/// Count each call before invoking user code. A large budget is safe
/// whenever the work actually performed fits the report.
fn count_call(counter: &mut u32) -> Result<(), ConversionError> {
    *counter = counter.checked_add(1).ok_or(ConversionError::Range)?;
    Ok(())
}

/// A callback with the original context and its evaluation count.
struct Explicit<F> {
    /// Fresh settings for every evaluation.
    base: Context,
    /// User's derivative function.
    derivative: F,
    /// Initial evaluation and all subsequent stage calls.
    evaluations: u32,
}

impl<F> Explicit<F>
where
    F: FnMut(&mut Context, &Decimal, &[Decimal], &mut [Decimal]) -> Result<(), ConversionError>,
{
    /// Reset the output to catch unwritten entries, including on reuse.
    fn evaluate(
        &mut self,
        time: &Decimal,
        state: &[Decimal],
        out: &mut [Decimal],
    ) -> Result<(), ConversionError> {
        let mut local = self.base;
        out.fill(Decimal::NAN);
        count_call(&mut self.evaluations)?;
        (self.derivative)(&mut local, time, state, out)?;
        out.iter().try_for_each(validate)?;
        arithmetic(&local)?;
        Ok(())
    }
}

/// Euler stage of length dt using the preceding derivative.
fn stage(cx: &mut Context, y: &[Decimal], dt: &Decimal, k: &[Decimal], out: &mut [Decimal]) {
    for ((v, slope), dest) in y.iter().zip(k).zip(out) {
        *dest = cx.fma(dt, slope, v);
    }
}

/// Form the trial state and detect increments lost at working precision.
fn advance(
    cx: &mut Context,
    state: &[Decimal],
    candidate: &mut [Decimal],
    step: &Decimal,
    [k1, k2, k3]: [&[Decimal]; 3],
) -> bool {
    // Third-order weights (2, 3, 4)/9.
    let mut stalled = false;
    for ((old, new), ((a, b), c)) in state.iter().zip(candidate).zip(k1.iter().zip(k2).zip(k3)) {
        let sum = cx.mul_add_mul(a, &Decimal::from(2), b, &Decimal::from(3));
        let sum = cx.fma(c, &Decimal::from(4), &sum);
        let increment = cx.mul_div(&sum, step, &Decimal::from(9));
        *new = cx.add(old, &increment);
        stalled |= !increment.is_zero() && old == new;
    }
    stalled
}

/// Estimate the local error. Round each scaled ratio upward so an error
/// already exceeding its computed scale cannot round down to one.
fn estimate(
    cx: &mut Context,
    options: &Options,
    state: &[Decimal],
    candidate: &[Decimal],
    step: Decimal,
    [k1, k2, k3, k4]: [&[Decimal]; 4],
) -> Result<Trial, ConversionError> {
    // Difference of embedded weights (-5, 6, 8, -9)/72. Subtract
    // the first slope before weighting to cancel constant terms.
    let mut errors = crate::nonlinear::try_vec(state.len())?;
    let slopes = k1.iter().zip(k2).zip(k3.iter().zip(k4));
    for ((a, b), (c, d)) in slopes {
        let db = cx.sub(b, a);
        let dc = cx.sub(c, a);
        let dd = cx.sub(d, a);
        let sum = cx.mul_add_mul(&db, &Decimal::from(6), &dc, &Decimal::from(8));
        let sum = cx.fma(&dd, &Decimal::from(-9), &sum);
        let error = cx.mul_div(&sum, &step, &Decimal::from(72)).abs();
        errors.push(error);
    }
    scaled_trial(cx, options, state, candidate, step, errors)
}

/// Use the same component scales and upward-rounded ratios in every method.
fn scaled_trial(
    cx: &mut Context,
    options: &Options,
    state: &[Decimal],
    candidate: &[Decimal],
    step: Decimal,
    errors: Vec<Decimal>,
) -> Result<Trial, ConversionError> {
    let mut ceiling = cx.with_rounding(Rounding::Ceiling);
    let mut ratio = Decimal::ZERO;
    for ((old, new), error) in state.iter().zip(candidate).zip(&errors) {
        let size = if old.total_cmp_abs(new).is_gt() {
            old
        } else {
            new
        };
        let scale = cx.fma(
            &options.relative_tolerance,
            &size.abs(),
            &options.absolute_tolerance,
        );
        let scaled = ceiling.div(error, &scale);
        if scaled > ratio {
            ratio = scaled;
        }
    }
    arithmetic(cx)?;
    arithmetic(&ceiling)?;
    Ok(Trial {
        step,
        errors,
        ratio,
    })
}

/// Clip to the target even if working precision rounds a time past it.
fn endpoint(
    cx: &mut Context,
    time: &Decimal,
    end: &Decimal,
    width: &Decimal,
    forward: bool,
) -> Decimal {
    // The initial proposal may have more digits than the working
    // precision. Keep it representable so a distance within the
    // proposal cannot round above it and leave a spurious final step.
    let mut distance = *cx;
    distance.p = distance.p.max(width.precision());
    let remaining = distance.sub(end, time).abs();
    cx.raise(distance.status());
    if *width >= remaining {
        end.clone()
    } else if forward {
        let t = cx.add(time, width);
        if t > *end { end.clone() } else { t }
    } else {
        let t = cx.sub(time, width);
        if t < *end { end.clone() } else { t }
    }
}

/// Integrate y′ = f(t, y) forward or backward. The callback receives a
/// fresh context at the requested precision, the time, the state and an
/// output slice. Fill every output component. Return the same derivative
/// at repeated arguments. The final slope of an accepted trial is reused
/// at the next start, and a retry uses the unchanged initial slope.
///
/// The accepted formula is third order. For component i divide the
/// absolute embedded difference by
/// `absolute_tolerance + relative_tolerance * max(|old_i|, |new_i|)`.
/// Halve the step if the maximum exceeds one. After accepting a trial
/// double the magnitude if the maximum is at most 0.1. Clip the last
/// trial to the target. The estimate can miss rapid changes, arithmetic
/// rounding and accumulated global error.
///
/// At most `1 + 3 * max_attempts` derivative evaluations are made. A zero
/// budget or zero time span makes none. The initial point and the target
/// are used as supplied. The solver uses nearest rounding with even ties,
/// except for the final error ratios, which it rounds upward.
///
/// ```
/// use numkit::{Decimal, ode};
/// let options = ode::Options {
///     precision: 24,
///     initial_step: Decimal::ONE,
///     absolute_tolerance: Decimal::new(1, 10),
///     relative_tolerance: Decimal::ZERO,
///     max_attempts: 100,
/// };
/// // y′ = t, y(0) = 0.
/// let answer = ode::solve(Decimal::ZERO, Decimal::ONE, &[Decimal::ZERO],
///     &options, |_, t, _, out| {
///         out[0] = t.clone();
///         Ok(())
///     })?;
/// assert_eq!(answer.stop, ode::Stop::Reached);
/// assert_eq!(answer.state, [Decimal::new(5, 1)]);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// # Errors
///
/// Requires nonempty initial data, positive initial step and absolute
/// tolerance, and nonnegative relative tolerance. Returns
/// [`ConversionError::Invalid`] for violations, [`ConversionError::NonFinite`]
/// for nonfinite inputs or incomplete or nonfinite derivatives, and
/// [`ConversionError::Range`] for invalid precision, unrepresentable
/// evaluation counts, resource exhaustion or arithmetic failures. Callback
/// errors propagate.
pub fn solve(
    start: Decimal,
    end: Decimal,
    initial: &[Decimal],
    options: &Options,
    derivative: impl FnMut(
        &mut Context,
        &Decimal,
        &[Decimal],
        &mut [Decimal],
    ) -> Result<(), ConversionError>,
) -> Result<Solution, ConversionError> {
    let base = options.context(&start, &end, initial)?;
    let mut system = Explicit {
        base,
        derivative,
        evaluations: 0,
    };

    let mut cx = base;
    let mut time = start;
    let forward = time < end;
    let mut width = options.initial_step.clone();
    let mut state = crate::nonlinear::try_vec_from_slice(initial)?;
    let mut candidate = crate::nonlinear::try_vec_filled(&Decimal::ZERO, state.len())?;
    let mut k1 = crate::nonlinear::try_vec_filled(&Decimal::ZERO, state.len())?;
    let mut k2 = crate::nonlinear::try_vec_filled(&Decimal::ZERO, state.len())?;
    let mut k3 = crate::nonlinear::try_vec_filled(&Decimal::ZERO, state.len())?;
    let mut k4 = crate::nonlinear::try_vec_filled(&Decimal::ZERO, state.len())?;
    let (mut accepted, mut rejected) = (0, 0);
    let mut last = None;
    let stop = loop {
        if time == end {
            break Stop::Reached;
        }
        if accepted + rejected == options.max_attempts {
            break Stop::Limit;
        }
        let next = endpoint(&mut cx, &time, &end, &width, forward);
        let step = cx.sub(&next, &time);
        let half = cx.mul(&step, &Decimal::new(5, 1));
        let three_quarters = cx.mul(&step, &Decimal::new(75, 2));
        let t2 = cx.add(&time, &half);
        let t3 = cx.add(&time, &three_quarters);
        arithmetic(&cx)?;
        let ordered = if forward {
            time < t2 && t2 < t3 && t3 < next
        } else {
            time > t2 && t2 > t3 && t3 > next
        };
        if !ordered {
            break Stop::Resolution;
        }
        if last.is_none() {
            system.evaluate(&time, &state, &mut k1)?;
        }
        stage(&mut cx, &state, &half, &k1, &mut candidate);
        arithmetic(&cx)?;
        system.evaluate(&t2, &candidate, &mut k2)?;
        stage(&mut cx, &state, &three_quarters, &k2, &mut candidate);
        arithmetic(&cx)?;
        system.evaluate(&t3, &candidate, &mut k3)?;

        let stalled = advance(&mut cx, &state, &mut candidate, &step, [&k1, &k2, &k3]);
        arithmetic(&cx)?;
        system.evaluate(&next, &candidate, &mut k4)?;

        let trial = estimate(
            &mut cx,
            options,
            &state,
            &candidate,
            step,
            [&k1, &k2, &k3, &k4],
        )?;
        let accept = trial.ratio <= Decimal::ONE;
        let grow = trial.ratio <= Decimal::new(1, 1);
        width = trial.step.abs();
        last = Some(trial);
        if accept && !stalled {
            accepted += 1;
            time = next;
            mem::swap(&mut state, &mut candidate);
            mem::swap(&mut k1, &mut k4);
            if grow && time != end && accepted + rejected < options.max_attempts {
                width = cx.add(&width, &width);
            }
        } else {
            rejected += 1;
            if accept {
                break Stop::Resolution;
            }
            width = half.abs();
        }
    };
    Ok(Solution {
        time,
        state,
        accepted,
        rejected,
        evaluations: system.evaluations,
        last,
        stop,
    })
}

#[test]
fn derivative_count_stops_before_an_unreportable_call() -> Result<(), ConversionError> {
    let mut calls = 0;
    let mut system = Explicit {
        base: Context::DEFAULT,
        derivative: |_: &mut Context, _: &Decimal, _: &[Decimal], out: &mut [Decimal]| {
            calls += 1;
            out.fill(Decimal::ZERO);
            Ok(())
        },
        evaluations: u32::MAX - 1,
    };
    let state = [Decimal::ZERO];
    let mut out = [Decimal::ZERO];
    system.evaluate(&Decimal::ZERO, &state, &mut out)?;
    assert_eq!(
        system.evaluate(&Decimal::ZERO, &state, &mut out),
        Err(ConversionError::Range)
    );
    assert_eq!(system.evaluations, u32::MAX);
    assert_eq!(calls, 1);
    Ok(())
}
