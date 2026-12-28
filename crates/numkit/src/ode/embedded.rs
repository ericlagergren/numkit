//! Shared controls for Dormand–Prince and Fehlberg embedded pairs.

use alloc::{vec, vec::Vec};
use core::mem;

use super::{Explicit, Options, Solution, Stop, arithmetic, endpoint, scaled_trial};
use crate::{Context, ConversionError, Decimal, DecimalDot};

/// Integer coefficients with one common positive denominator.
pub(super) type Row = (&'static [i32], u32);

/// A trial stage can repeat any node, including an endpoint.
#[derive(Clone, Copy)]
pub(super) enum Node {
    /// Time at the start of the trial.
    Start,
    /// Zero-based index in the sorted interior nodes.
    At(usize),
    /// Clipped trial endpoint.
    End,
}

/// Fixed Butcher tableau with N distinct interior nodes.
pub(super) struct Pair<const N: usize> {
    /// Strictly increasing fractions of the step between zero and one.
    pub(super) nodes: [(i32, i32); N],
    /// Node and row for each stage after the first, in evaluation order.
    pub(super) stages: &'static [(Node, Row)],
    /// Weights of the accepted formula. None means the final stage
    /// state is the accepted state and its derivative may be reused.
    pub(super) advance: Option<Row>,
    /// Higher-order weights minus lower-order weights.
    pub(super) difference: Row,
    /// Maximum scaled error at which the next step may double.
    pub(super) growth: Decimal,
}

/// Keep distinct mathematical nodes strictly ordered before any
/// callback, even when evaluations visit nodes out of order.
fn interior<const N: usize>(
    cx: &mut Context,
    time: &Decimal,
    next: &Decimal,
    step: &Decimal,
    forward: bool,
    fractions: [(i32, i32); N],
) -> Result<Option<[Decimal; N]>, ConversionError> {
    let mut nodes = [const { Decimal::ZERO }; N];
    for (t, (a, b)) in nodes.iter_mut().zip(fractions) {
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
    let mut sum = DecimalDot::with_limits(3 * Options::MAX_DIGITS, slopes.len())?;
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

/// Form a stage or final state from the original accepted state.
/// Only a lost increment in the final update stops integration.
fn advance(
    cx: &mut Context,
    state: &[Decimal],
    candidate: &mut [Decimal],
    step: &Decimal,
    slopes: &[Vec<Decimal>],
    row: Row,
) -> Result<bool, ConversionError> {
    let mut stalled = false;
    for (j, (old, new)) in state.iter().zip(candidate).enumerate() {
        let delta = increment(cx, step, slopes, row, j)?;
        *new = cx.add(old, &delta);
        stalled |= !delta.is_zero() && *new == *old;
    }
    arithmetic(cx)?;
    Ok(stalled)
}

impl<const N: usize> Pair<N> {
    /// Integrate with fixed nodes, stage rows and a local controller.
    pub(super) fn integrate(
        &self,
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
        let mut slopes = vec![candidate.clone(); self.stages.len() + 1];
        let mut have_start = false;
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
            let Some(times) = interior(&mut cx, &time, &next, &step, forward, self.nodes)? else {
                break Stop::Resolution;
            };
            if !have_start {
                let first = slopes.first_mut().ok_or(ConversionError::Range)?;
                system.evaluate(&time, &state, first)?;
                have_start = true;
            }
            let mut stalled = false;
            for (i, &(node, row)) in self.stages.iter().enumerate() {
                let t = match node {
                    Node::Start => &time,
                    Node::At(node) => times.get(node).ok_or(ConversionError::Range)?,
                    Node::End => &next,
                };
                let (known, rest) = slopes
                    .split_at_mut_checked(i + 1)
                    .ok_or(ConversionError::Range)?;
                stalled = advance(&mut cx, &state, &mut candidate, &step, known, row)?;
                let out = rest.first_mut().ok_or(ConversionError::Range)?;
                system.evaluate(t, &candidate, out)?;
            }
            if let Some(row) = self.advance {
                stalled = advance(&mut cx, &state, &mut candidate, &step, &slopes, row)?;
            }
            let mut errors = Vec::with_capacity(state.len());
            for j in 0..state.len() {
                errors.push(increment(&mut cx, &step, &slopes, self.difference, j)?.abs());
            }
            let trial = scaled_trial(&mut cx, options, &state, &candidate, step, errors)?;
            let accept = trial.ratio <= Decimal::ONE;
            let grow = trial.ratio <= self.growth;
            width = trial.step.abs();
            last = Some(trial);
            if accept && !stalled {
                accepted += 1;
                time = next;
                mem::swap(&mut state, &mut candidate);
                have_start = self.advance.is_none();
                if have_start {
                    let [first, .., final_slope] = slopes.as_mut_slice() else {
                        return Err(ConversionError::Range);
                    };
                    mem::swap(first, final_slope);
                }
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
}
