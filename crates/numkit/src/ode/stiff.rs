//! Linearly implicit Euler step doubling for small dense systems.

use super::{Options, Solution, Stop, arithmetic, endpoint, scaled_trial, validate};
use crate::{Context, ConversionError, Decimal, DecimalSum, nonlinear};

/// Integrate a stiff decimal system using linearly implicit Euler steps.
/// Supply 1 to 16 components. At each call fill the derivative and all
/// entries of the Jacobian (row i, column j is ∂fᵢ/∂yⱼ). The callback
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
/// As for [`super::solve`]. Dimensions above 16 give
/// [`ConversionError::Range`]. Jacobian entries have the same finiteness
/// and digit requirements as derivative outputs. Callback errors propagate.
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
    if N > Options::MAX_STIFF_COMPONENTS {
        return Err(ConversionError::Range);
    }
    bounded(start, end, initial, options, &mut system)
}

/// Joint derivative and Jacobian evaluation at one linearization point.
pub(super) type System<'a, const N: usize> = dyn FnMut(
        &mut Context,
        &Decimal,
        &[Decimal; N],
        &mut [Decimal; N],
        &mut [[Decimal; N]; N],
    ) -> Result<(), ConversionError>
    + 'a;

/// Evaluate at a fresh point, checking every derivative and Jacobian
/// entry before the numerical solver consumes it.
pub(super) fn evaluate<const N: usize>(
    mut local: Context,
    time: &Decimal,
    state: &[Decimal; N],
    system: &mut System<'_, N>,
    f: &mut [Decimal; N],
    matrix: &mut [[Decimal; N]; N],
) -> Result<(), ConversionError> {
    system(&mut local, time, state, f, matrix)?;
    f.iter()
        .chain(matrix.iter().flatten())
        .try_for_each(validate)?;
    arithmetic(&local)
}

/// Linearize backward Euler once at (t + h, y). A missing pivot leaves
/// the state untouched so the caller can retry at a smaller width.
fn increment<const N: usize>(
    mut cx: Context,
    time: &Decimal,
    state: &[Decimal; N],
    step: &Decimal,
    system: &mut System<'_, N>,
) -> Result<Option<[Decimal; N]>, ConversionError> {
    let mut f = [const { Decimal::NAN }; N];
    let mut matrix = [const { [const { Decimal::NAN }; N] }; N];
    evaluate(cx, time, state, system, &mut f, &mut matrix)?;

    let neg = -step;
    for (i, (row, value)) in matrix.iter_mut().zip(&mut f).enumerate() {
        *value = cx.mul(step, value);
        for (j, x) in row.iter_mut().enumerate() {
            let identity = if i == j { Decimal::ONE } else { Decimal::ZERO };
            *x = cx.fma(&neg, x, &identity);
        }
    }
    arithmetic(&cx)?;
    let delta = nonlinear::pivoted(&mut matrix, f, &mut cx)?;
    arithmetic(&cx)?;
    Ok(delta)
}

/// Reserve component and matrix storage only after the dimension check.
fn bounded<const N: usize>(
    start: Decimal,
    end: Decimal,
    initial: &[Decimal; N],
    options: &Options,
    system: &mut System<'_, N>,
) -> Result<Solution, ConversionError> {
    let base = options.context(&start, &end, initial)?;
    let mut cx = base;
    let mut time = start;
    let forward = time < end;
    let mut width = options.initial_step.clone();
    let mut state = initial.clone();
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

        let mut candidate = state.clone();
        let mut errors = [const { DecimalSum::new() }; N];
        let mut stalled = false;
        for (t, h, coarse) in [
            (&next, &step, true),
            (&mid, &first, false),
            (&next, &second, false),
        ] {
            super::count_call(&mut evaluations)?;
            let Some(delta) = increment(base, t, &candidate, h, system)? else {
                rejected += 1;
                width = half.abs();
                last = None;
                continue 'trials;
            };
            // Accumulate the difference in increments without subtracting
            // two rounded, potentially large states.
            for ((v, sum), d) in candidate.iter_mut().zip(&mut errors).zip(delta) {
                if coarse {
                    sum.push(&(-d))?;
                } else {
                    sum.push(&d)?;
                    let updated = cx.add(v, &d);
                    stalled |= !d.is_zero() && updated == *v;
                    *v = updated;
                }
            }
            arithmetic(&cx)?;
        }
        let estimates = errors
            .iter()
            .map(|x| x.finish_round(&mut cx).abs())
            .collect();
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
        state = candidate;
        if grow && time != end && accepted + rejected < options.max_attempts {
            width = cx.add(&width, &width);
            arithmetic(&cx)?;
        }
    };
    Ok(Solution {
        time,
        state: state.into(),
        accepted,
        rejected,
        evaluations,
        last,
        stop,
    })
}
