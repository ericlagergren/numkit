//! Linearly implicit Euler step doubling for dense systems.

use alloc::vec::Vec;
use core::mem;

use super::{Options, Solution, Stop, arithmetic, endpoint, scaled_trial, validate};
use crate::{Context, ConversionError, Decimal, DecimalSum, nonlinear};

/// Integrate a stiff decimal system using linearly implicit Euler steps.
/// Supply a positive number of components. At each call fill the derivative
/// and all entries of the Jacobian (row i, column j is ∂fᵢ/∂yⱼ). The callback
/// receives a fresh context, the proposed substep **end time** and its
/// **starting state**. Repeated arguments must give the same outputs.
///
/// For step h, solve (I − hJ) Δ = h f with partial pivoting. Compare one
/// full step to two half steps. Accept the latter if the scaled difference
/// passes the [`super::solve`] tolerance test. The estimate is local and
/// can miss accumulated error, roundoff or an inaccurate Jacobian. The
/// method is first order. For y′ = λy the ideal two-half-step amplification
/// is 1/(1 − hλ/2)², which tends to zero for large negative hλ.
///
/// Each attempt makes at most three joint evaluations and linear solves.
/// A zero pivot rejects the trial and halves the step without a state
/// update. Such a trial has no error estimate and clears [`Solution::last`].
/// See [`Solution::stop`] before using the result at the target.
///
/// ```
/// use numkit::{Decimal as D, ode};
/// let options = ode::Options {
///     precision: 24,
///     initial_step: D::ONE,
///     absolute_tolerance: D::new(1, 3),
///     relative_tolerance: D::ZERO,
///     max_attempts: 1,
/// };
/// let result = ode::solve_stiff(D::ZERO, D::ONE, &[D::ONE], &options,
///     |cx, _, [y], [f], [[jac]]| {
///         *jac = D::from(-1000);
///         *f = cx.mul(jac, y);
///         Ok(())
///     })?;
/// assert_eq!(result.stop, ode::Stop::Reached);
/// assert_eq!(result.evaluations, 3);
/// assert!(result.state[0].abs() < D::new(4, 6));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// # Errors
///
/// As for [`super::solve`]. Jacobian entries have the same finiteness and
/// representation requirements as derivative outputs. Callback errors
/// propagate.
pub fn solve_stiff<const N: usize>(
    start: Decimal,
    end: Decimal,
    initial: &[Decimal; N],
    options: &Options,
    mut system: impl FnMut(
        &mut Context,
        &Decimal,
        &[Decimal; N],
        &mut [Decimal; N],
        &mut [[Decimal; N]; N],
    ) -> Result<(), ConversionError>,
) -> Result<Solution, ConversionError> {
    let mut wrapped = |cx: &mut Context,
                       time: &Decimal,
                       state: &[Decimal],
                       f: &mut [Decimal],
                       matrix: &mut [Decimal]| {
        evaluate_array(&mut system, cx, time, state, f, matrix)
    };
    solve_slices(start, end, initial, options, &mut wrapped)
}

/// Joint derivative and flat row-major Jacobian evaluation at one point.
pub(super) type System<'a> = dyn FnMut(
        &mut Context,
        &Decimal,
        &[Decimal],
        &mut [Decimal],
        &mut [Decimal],
    ) -> Result<(), ConversionError>
    + 'a;

/// Adapt a fixed-size joint callback to flat heap slices without copying the
/// Jacobian onto the stack.
pub(super) fn evaluate_array<const N: usize>(
    system: &mut impl FnMut(
        &mut Context,
        &Decimal,
        &[Decimal; N],
        &mut [Decimal; N],
        &mut [[Decimal; N]; N],
    ) -> Result<(), ConversionError>,
    cx: &mut Context,
    time: &Decimal,
    state: &[Decimal],
    f: &mut [Decimal],
    matrix: &mut [Decimal],
) -> Result<(), ConversionError> {
    if N == 0 {
        return Err(ConversionError::Invalid);
    }
    let state: &[Decimal; N] = state.try_into().map_err(|_| ConversionError::Invalid)?;
    let f: &mut [Decimal; N] = f.try_into().map_err(|_| ConversionError::Invalid)?;
    let (rows, rem) = matrix.as_chunks_mut::<N>();
    if !rem.is_empty() {
        return Err(ConversionError::Invalid);
    }
    let matrix: &mut [[Decimal; N]; N] = rows.try_into().map_err(|_| ConversionError::Invalid)?;
    system(cx, time, state, f, matrix)
}

/// Evaluate at a fresh point, resetting outputs to NaN and checking every
/// derivative and Jacobian entry before the numerical solver consumes it.
pub(super) fn evaluate(
    mut local: Context,
    time: &Decimal,
    state: &[Decimal],
    system: &mut System<'_>,
    f: &mut [Decimal],
    matrix: &mut [Decimal],
) -> Result<(), ConversionError> {
    f.fill(Decimal::NAN);
    matrix.fill(Decimal::NAN);
    system(&mut local, time, state, f, matrix)?;
    f.iter().chain(matrix.iter()).try_for_each(validate)?;
    arithmetic(&local)
}

/// Linearize backward Euler once at (t + h, y), writing the increment into `f`.
/// A missing pivot leaves the state untouched so the caller can retry at a smaller width.
fn increment(
    mut cx: Context,
    time: &Decimal,
    state: &[Decimal],
    step: &Decimal,
    system: &mut System<'_>,
    f: &mut [Decimal],
    matrix: &mut [Decimal],
) -> Result<bool, ConversionError> {
    let n = state.len();
    evaluate(cx, time, state, system, f, matrix)?;

    let neg = -step;
    for (i, (row, value)) in matrix.chunks_exact_mut(n).zip(f.iter_mut()).enumerate() {
        *value = cx.mul(step, value);
        for (j, x) in row.iter_mut().enumerate() {
            let identity = if i == j { Decimal::ONE } else { Decimal::ZERO };
            *x = cx.fma(&neg, x, &identity);
        }
    }
    arithmetic(&cx)?;
    let solved = nonlinear::pivoted(n, matrix, f, &mut cx)?;
    arithmetic(&cx)?;
    Ok(solved)
}

/// Heap-backed solver loop for arbitrary component counts.
fn solve_slices(
    start: Decimal,
    end: Decimal,
    initial: &[Decimal],
    options: &Options,
    system: &mut System<'_>,
) -> Result<Solution, ConversionError> {
    let base = options.context(&start, &end, initial)?;
    let n = initial.len();
    let cells = nonlinear::try_square_len::<Decimal>(n)?;
    let mut cx = base;
    let mut time = start;
    let forward = time < end;
    let mut width = options.initial_step.clone();
    let mut state = nonlinear::try_vec_from_slice(initial)?;
    let mut candidate = nonlinear::try_vec_filled(&Decimal::ZERO, n)?;
    let mut f = nonlinear::try_vec_filled(&Decimal::NAN, n)?;
    let mut matrix = nonlinear::try_vec_filled(&Decimal::NAN, cells)?;
    let mut errors: Vec<DecimalSum> = nonlinear::try_vec(n)?;
    let (mut accepted, mut rejected, mut evaluations) = (0, 0, 0);
    let mut last = None;
    let stop = 'trials: loop {
        if time == end {
            break Stop::Reached;
        }
        if accepted + rejected == options.max_attempts {
            break Stop::Limit;
        }
        let next = endpoint(&mut cx, &time, &end, &width, forward);
        let step = cx.sub(&next, &time);
        let half = cx.mul(&step, &Decimal::new(5, 1));
        let mid = cx.add(&time, &half);
        arithmetic(&cx)?;
        let ordered = if forward {
            time < mid && mid < next
        } else {
            time > mid && mid > next
        };
        if !ordered {
            break Stop::Resolution;
        }
        // A rounded midpoint can make the two represented widths differ.
        let first = cx.sub(&mid, &time);
        let second = cx.sub(&next, &mid);
        arithmetic(&cx)?;

        candidate.clone_from_slice(&state);
        errors.clear();
        for _ in 0..n {
            errors.push(DecimalSum::new());
        }
        let mut stalled = false;
        for (t, h, coarse) in [
            (&next, &step, true),
            (&mid, &first, false),
            (&next, &second, false),
        ] {
            super::count_call(&mut evaluations)?;
            if !increment(base, t, &candidate, h, system, &mut f, &mut matrix)? {
                rejected += 1;
                width = half.abs();
                last = None;
                continue 'trials;
            }
            // Accumulate the difference in increments without subtracting
            // two rounded, potentially large states.
            for ((v, sum), d) in candidate.iter_mut().zip(&mut errors).zip(&f) {
                if coarse {
                    sum.push(&(-d))?;
                } else {
                    sum.push(d)?;
                    let updated = cx.add(v, d);
                    stalled |= !d.is_zero() && updated == *v;
                    *v = updated;
                }
            }
            arithmetic(&cx)?;
        }
        let mut estimates = nonlinear::try_vec(n)?;
        for x in &errors {
            estimates.push(x.finish_round(&mut cx).abs());
        }
        arithmetic(&cx)?;
        let trial = scaled_trial(&mut cx, options, &state, &candidate, step, estimates)?;
        let accept = trial.ratio <= Decimal::ONE;
        let grow = trial.ratio <= Decimal::new(1, 1);
        width = trial.step.abs();
        last = Some(trial);
        if !accept || stalled {
            rejected += 1;
            if accept {
                break Stop::Resolution;
            }
            width = half.abs();
            continue;
        }
        accepted += 1;
        time = next;
        mem::swap(&mut state, &mut candidate);
        if grow && time != end && accepted + rejected < options.max_attempts {
            width = cx.add(&width, &width);
            arithmetic(&cx)?;
        }
    };
    Ok(Solution {
        time,
        state,
        accepted,
        rejected,
        evaluations,
        last,
        stop,
    })
}
