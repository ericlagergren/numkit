//! Dormand–Prince 5(4) with a reusable endpoint derivative.

use alloc::{vec, vec::Vec};
use core::mem;

use super::{Explicit, Options, Solution, Stop, arithmetic, endpoint, scaled_trial};
use crate::{Context, ConversionError, Decimal, DecimalDot};

/// Integer coefficients with one common positive denominator.
type Row = (&'static [i32], u32);

/// Stages 2 through 7. The last row also advances the accepted state.
const STAGES: [Row; 6] = [
    (&[1], 5),
    (&[3, 9], 40),
    (&[44, -168, 160], 45),
    (&[19372, -76080, 64448, -1908], 6561),
    (&[477901, -1806240, 1495424, 46746, -45927], 167904),
    (&[12985, 0, 64000, 92750, -45927, 18656], 142464),
];

/// Fifth-order weights minus the embedded fourth-order weights.
const DIFFERENCE: Row = (
    &[26341, 0, -90880, 790230, -1086939, 895488, -534240],
    21369600,
);

/// Keep distinct mathematical nodes strictly ordered before any
/// callback. Stages six and seven both use the clipped endpoint.
fn interior(
    cx: &mut Context,
    time: &Decimal,
    next: &Decimal,
    step: &Decimal,
    forward: bool,
) -> Result<Option<[Decimal; 4]>, ConversionError> {
    let mut nodes = [const { Decimal::ZERO }; 4];
    for (t, (a, b)) in nodes.iter_mut().zip([(1, 5), (3, 10), (4, 5), (8, 9)]) {
        let dt = cx.mul_div(step, &Decimal::from(a), &Decimal::from(b));
        *t = cx.add(time, &dt);
    }
    arithmetic(cx)?;
    let ordered = core::iter::once(time)
        .chain(&nodes)
        .zip(nodes.iter().chain([next]))
        .all(|(a, b)| if forward { a < b } else { a > b });
    Ok(ordered.then_some(nodes))
}

/// Compute h Σ wⱼ kⱼ / d. Exact integer weights retain cancellation,
/// notably in the zero-sum error row. Bound the exact numerator span.
fn increment(
    cx: &mut Context,
    step: &Decimal,
    slopes: &[Vec<Decimal>],
    (weights, divisor): Row,
    component: usize,
) -> Result<Decimal, ConversionError> {
    let mut sum = DecimalDot::with_limits(3 * Options::MAX_DIGITS, 7)?;
    for (slope, &weight) in slopes.iter().zip(weights) {
        let x = slope.get(component).ok_or(ConversionError::Range)?;
        if weight != 0 && !x.is_zero() {
            sum.add_product(x, &Decimal::from(weight))?;
        }
    }
    let mut exact = Context::UNLIMITED;
    let numerator = sum.finish_round(&mut exact);
    arithmetic(&exact)?;
    Ok(cx.mul_div(&numerator, step, &Decimal::from(divisor)))
}

/// Integrate a smooth nonstiff decimal initial value problem with
/// Dormand–Prince 5(4). The callback and [`Options`] match [`super::solve`].
/// Use the fifth-order state and estimate its local error from the
/// difference with the fourth-order formula. The estimate can miss
/// rapid variation, arithmetic rounding and accumulated global error.
///
/// Reject a scaled ratio above one and halve the step. After accepting
/// a step, double its magnitude if the ratio is at most 1/32. The two
/// endpoint evaluations generally see different states. Reuse only
/// the last derivative on acceptance. A retry retains the starting
/// derivative. For K completed trials there are 1 + 6K evaluations
/// when K > 0 and none otherwise.
///
/// ```
/// use numkit::{Decimal as D, ode};
/// let options = ode::Options {
///     precision: 24,
///     initial_step: D::ONE,
///     absolute_tolerance: D::new(1, 8),
///     relative_tolerance: D::ZERO,
///     max_attempts: 100,
/// };
/// let r = ode::solve_rk45(D::ZERO, D::ONE, &[D::ONE], &options, |_, _, y, out| {
///     out.clone_from_slice(y);
///     Ok(())
/// })?;
/// assert_eq!(r.stop, ode::Stop::Reached);
/// assert_eq!(r.evaluations, 1 + 6 * (r.accepted + r.rejected));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// # Errors
///
/// As for [`super::solve`]. The exact weighted numerators of the stage
/// and error increments must fit the decimal exponent range and their
/// nonzero products must span at most 12,288 digits. Excess work gives
/// [`ConversionError::Range`]. Callback errors propagate.
pub fn solve_rk45(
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
    let mut state = initial.to_vec();
    let mut candidate = vec![Decimal::ZERO; state.len()];
    let mut slopes: [_; 7] = core::array::from_fn(|_| candidate.clone());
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
        let Some(times) = interior(&mut cx, &time, &next, &step, forward)? else {
            break Stop::Resolution;
        };
        if last.is_none() {
            let [first, ..] = &mut slopes;
            system.evaluate(&time, &state, first)?;
        }
        let mut stalled = false;
        for ((i, row), t) in STAGES
            .into_iter()
            .enumerate()
            .zip(times.iter().chain([&next, &next]))
        {
            let (known, rest) = slopes
                .split_at_mut_checked(i + 1)
                .ok_or(ConversionError::Range)?;
            // Only a lost increment in the fifth-order update stalls
            // the solver. Intermediate states can coincide by rounding.
            stalled = false;
            for (j, (old, new)) in state.iter().zip(&mut candidate).enumerate() {
                let delta = increment(&mut cx, &step, known, row, j)?;
                *new = cx.add(old, &delta);
                stalled |= !delta.is_zero() && *new == *old;
            }
            arithmetic(&cx)?;
            let out = rest.first_mut().ok_or(ConversionError::Range)?;
            system.evaluate(t, &candidate, out)?;
        }
        let mut errors = Vec::with_capacity(state.len());
        for j in 0..state.len() {
            errors.push(increment(&mut cx, &step, &slopes, DIFFERENCE, j)?.abs());
        }
        let trial = scaled_trial(&mut cx, options, &state, &candidate, step, errors)?;
        let accept = trial.ratio <= Decimal::ONE;
        let grow = trial.ratio <= Decimal::new(3125, 5);
        width = trial.step.abs();
        last = Some(trial);
        if accept && !stalled {
            accepted += 1;
            time = next;
            mem::swap(&mut state, &mut candidate);
            let [first, .., final_slope] = &mut slopes;
            mem::swap(first, final_slope);
            if grow && time != end && accepted + rejected < options.max_attempts {
                width = cx.add(&width, &width);
            }
        } else {
            rejected += 1;
            if accept {
                break Stop::Resolution;
            }
            if accepted + rejected < options.max_attempts {
                width = cx.mul(&width, &Decimal::new(5, 1));
            }
        }
        arithmetic(&cx)?;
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
