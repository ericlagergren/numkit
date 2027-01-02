//! Shared controls for Dormand–Prince and Fehlberg embedded pairs.

use alloc::vec::Vec;
use core::mem;

use super::{Explicit, Options, Solution, Stop, Trial, arithmetic, endpoint, scaled_trial};
use crate::{Context, ConversionError, Decimal, DecimalDot, Rounding};

/// Endpoint data of an accepted FSAL step.
pub(super) struct End<'a> {
    /// Time of the endpoint.
    pub(super) time: &'a Decimal,
    /// State at this time.
    pub(super) state: &'a [Decimal],
    /// Derivative of the accepted state.
    pub(super) slope: &'a [Decimal],
}

/// Borrowed observations before the endpoint slope replaces the first.
pub(super) struct Step<'a> {
    /// Start and end in integration order.
    pub(super) ends: [End<'a>; 2],
    /// Estimate for this step.
    pub(super) trial: &'a Trial,
    /// Accepted steps, including this one.
    pub(super) accepted: u32,
    /// Earlier rejections.
    pub(super) rejected: u32,
    /// Derivative calls to date.
    pub(super) evaluations: u32,
}

/// Optional terminal events for pairs with an accepted endpoint slope.
pub(super) trait Monitor {
    /// Public result for the selected integration mode.
    type Report;

    /// Optional cap on accepted step lengths.
    fn cap(&self) -> Option<&Decimal> {
        None
    }

    /// Return an early result only at an accepted FSAL step.
    fn observe(&mut self, _: Step<'_>) -> Result<Option<Self::Report>, ConversionError> {
        Ok(None)
    }

    /// Report an ordinary integration stop.
    fn finish(self, solution: Solution) -> Self::Report;
}

impl Monitor for () {
    type Report = Solution;

    fn finish(self, solution: Solution) -> Solution {
        solution
    }
}

/// Compare the exact distance to the target against the proposal before
/// rounding a new time. Round time ± cap inward if nearest overshoots.
fn capped_endpoint(
    cx: &mut Context,
    time: &Decimal,
    end: &Decimal,
    width: &Decimal,
    cap: &Decimal,
    forward: bool,
) -> Result<Decimal, ConversionError> {
    let proposal = if cap < width { cap } else { width };
    let mut up = cx.with_rounding(Rounding::Ceiling);
    up.p = up.p.max(cap.precision()).max(proposal.precision());
    let remaining = if forward {
        up.sub(end, time)
    } else {
        up.sub(time, end)
    };
    arithmetic(&up)?;
    if remaining <= *proposal {
        return Ok(end.clone());
    }
    let next = endpoint(cx, time, end, proposal, forward);
    let width = if forward {
        up.sub(&next, time)
    } else {
        up.sub(time, &next)
    };
    arithmetic(&up)?;
    if width <= *cap {
        return Ok(next);
    }
    let mut inward = cx.with_rounding(if forward {
        Rounding::Floor
    } else {
        Rounding::Ceiling
    });
    let bound = if forward {
        inward.add(time, cap)
    } else {
        inward.sub(time, cap)
    };
    arithmetic(&inward)?;
    Ok(if (forward && next > bound) || (!forward && next < bound) {
        bound
    } else {
        next
    })
}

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
/// notably in the zero-sum error row.
fn increment(
    cx: &mut Context,
    step: &Decimal,
    slopes: &[Vec<Decimal>],
    (weights, divisor): Row,
    component: usize,
) -> Result<Decimal, ConversionError> {
    let mut sum = DecimalDot::new();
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
    pub(super) fn integrate<M: Monitor>(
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
        mut monitor: M,
    ) -> Result<M::Report, ConversionError> {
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
        let mut slopes = crate::nonlinear::try_vec(self.stages.len() + 1)?;
        for _ in 0..=self.stages.len() {
            slopes.push(crate::nonlinear::try_vec_filled(
                &Decimal::ZERO,
                state.len(),
            )?);
        }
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
            let next = match monitor.cap() {
                Some(cap) => capped_endpoint(&mut cx, &time, &end, &width, cap, forward)?,
                None => endpoint(&mut cx, &time, &end, &width, forward),
            };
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
            let mut errors = crate::nonlinear::try_vec(state.len())?;
            for j in 0..state.len() {
                errors.push(increment(&mut cx, &step, &slopes, self.difference, j)?.abs());
            }
            let trial = scaled_trial(&mut cx, options, &state, &candidate, step, errors)?;
            let accept = trial.ratio <= Decimal::ONE;
            let grow = trial.ratio <= self.growth;
            width = trial.step.abs();
            if accept && !stalled {
                accepted += 1;
                have_start = self.advance.is_none();
                if have_start {
                    let [first, .., final_slope] = slopes.as_mut_slice() else {
                        return Err(ConversionError::Range);
                    };
                    let step = Step {
                        ends: [
                            End {
                                time: &time,
                                state: &state,
                                slope: first,
                            },
                            End {
                                time: &next,
                                state: &candidate,
                                slope: final_slope,
                            },
                        ],
                        trial: &trial,
                        accepted,
                        rejected,
                        evaluations: system.evaluations,
                    };
                    if let Some(report) = monitor.observe(step)? {
                        return Ok(report);
                    }
                    mem::swap(first, final_slope);
                }
                last = Some(trial);
                time = next;
                mem::swap(&mut state, &mut candidate);
                if grow && time != end && accepted + rejected < options.max_attempts {
                    if let Some(limit) = monitor.cap() {
                        // A doubled width can overflow even when the
                        // capped next step is representable.
                        let mut scratch = base;
                        let doubled = scratch.add(&width, &width);
                        if doubled.is_infinite() {
                            width = limit.clone();
                        } else {
                            arithmetic(&scratch)?;
                            width = doubled;
                        }
                    } else {
                        width = cx.add(&width, &width);
                    }
                }
            } else {
                last = Some(trial);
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
        Ok(monitor.finish(Solution {
            time,
            state,
            accepted,
            rejected,
            evaluations: system.evaluations,
            last,
            stop,
        }))
    }
}
