//! Variable-step backward differentiation for small dense systems.

use alloc::vec::Vec;
use core::mem;

use super::{Options, Solution, Stop, arithmetic, scaled_trial, stiff};
use crate::{Context, ConversionError, Decimal, Rounding, Status};

mod newton;
use newton::{Equation, Failure, Solver};

/// Last accepted solution and diagnostics for failed implicit solves.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct BdfReport {
    /// Inspect the stop reason before using the state at the target.
    pub solution: Solution,
    /// Trials rejected for a zero pivot in a Newton system.
    pub singular: u32,
    /// Trials rejected after exhausting a Newton correction budget.
    pub nonconverged: u32,
}

impl BdfReport {
    /// Maximum corrections per implicit equation, plus one final check.
    pub const MAX_NEWTON: u32 = 32;
}

/// Integrate a stiff system with variable-step BDF2. The derivative and
/// Jacobian callback matches [`super::solve_stiff`], with 1 to 16 components.
/// It receives the proposed end time and **current Newton iterate**.
///
/// Start with two backward Euler half steps. Later steps use the two
/// most recent accepted states with a step ratio at most two. Compare
/// the candidate to one full backward Euler step at the same endpoint.
/// Reject and halve a step when the scaled difference exceeds one or a
/// Newton solve fails. Double only for ratios at most 1/4.
///
/// Each equation permits `max_newton` corrections and one final check.
/// Both the scaled equation residual and the correction must fit 1/16
/// of each component's local tolerance scale. The startup requires up to
/// three solves per trial, later trials two. `solution.evaluations` counts
/// joint derivative and Jacobian calls. Failed solves leave no estimate
/// in `solution.last`. Lost time or Newton resolution stops integration.
///
/// The estimates concern the represented equations. They can miss
/// accumulated errors, rounding, other nonlinear roots or an inaccurate
/// Jacobian. Always inspect [`Solution::stop`].
///
/// ```
/// use numkit::{Decimal as D, ode};
/// let options = ode::Options {
///     precision: 24,
///     initial_step: D::ONE,
///     absolute_tolerance: D::new(1, 3),
///     relative_tolerance: D::ZERO,
///     max_attempts: 100,
/// };
/// // y′ = 1 − 1000(y − t), y(0) = 0. The solution is y(t) = t.
/// let report = ode::solve_bdf2(D::ZERO, D::from(3), &[D::ZERO], &options, 4,
///     |cx, t, [y], [f], [[jac]]| {
///         *jac = D::from(-1000);
///         *f = cx.fma(jac, &(y - t), &D::ONE);
///         Ok(())
///     })?;
/// let s = report.solution;
/// assert_eq!(s.stop, ode::Stop::Reached);
/// assert_eq!(s.accepted, 2);
/// assert_eq!(s.state, [D::from(3)]);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// # Errors
///
/// As for [`super::solve_stiff`]. [`ConversionError::Range`] covers
/// `max_newton` outside 1 through 32, exact step widths over 4,096
/// digits, coefficients over 16,384 digits, residual product spans over
/// 20,480 digits and arithmetic range failures. Callback errors propagate.
pub fn solve_bdf2<const N: usize>(
    start: Decimal,
    end: Decimal,
    initial: &[Decimal; N],
    options: &Options,
    max_newton: u32,
    mut system: impl FnMut(
        &mut Context,
        &Decimal,
        &[Decimal; N],
        &mut [Decimal; N],
        &mut [[Decimal; N]; N],
    ) -> Result<(), ConversionError>,
) -> Result<BdfReport, ConversionError> {
    if N > Options::MAX_STIFF_COMPONENTS || !(1..=BdfReport::MAX_NEWTON).contains(&max_newton) {
        return Err(ConversionError::Range);
    }
    let base = options.context(&start, &end, initial)?;
    let solver = Solver {
        base,
        options,
        limit: max_newton,
        system: &mut system,
        calls: 0,
    };
    bounded(start, end, initial, solver)
}

/// Exact operations may discard insignificant trailing zeros only.
fn check_exact(cx: &Context) -> Result<(), ConversionError> {
    arithmetic(cx)?;
    if cx.status().intersects(Status::INEXACT) {
        return Err(ConversionError::Range);
    }
    Ok(())
}

/// The method and the ratio test both use the represented interval.
fn gap(t: &Decimal, s: &Decimal) -> Result<Decimal, ConversionError> {
    let mut cx = Context::new(Options::MAX_DIGITS).map_err(|_| ConversionError::Range)?;
    let h = cx.sub(s, t);
    check_exact(&cx)?;
    Ok(h)
}

/// Keep the represented gap within the proposal, even if rounding to
/// nearest would exceed twice the previous accepted step.
fn endpoint(
    base: Context,
    t: &Decimal,
    end: &Decimal,
    width: &Decimal,
    forward: bool,
) -> Result<Decimal, ConversionError> {
    let mut up = base.with_rounding(Rounding::Ceiling);
    up.p = up.p.max(width.precision());
    let remaining = if forward {
        up.sub(end, t)
    } else {
        up.sub(t, end)
    };
    arithmetic(&up)?;
    if remaining <= *width {
        return Ok(end.clone());
    }
    let mut inward = base.with_rounding(if forward {
        Rounding::Floor
    } else {
        Rounding::Ceiling
    });
    let next = if forward {
        inward.add(t, width)
    } else {
        inward.sub(t, width)
    };
    arithmetic(&inward)?;
    Ok(next)
}

/// Width control without rounding above the requested step ratio.
fn resize(step: &Decimal, grow: bool) -> Result<Decimal, ConversionError> {
    let mut cx = Context::new(Options::MAX_DIGITS + 1).map_err(|_| ConversionError::Range)?;
    let factor = if grow {
        Decimal::from(2)
    } else {
        Decimal::new(5, 1)
    };
    let width = cx.mul(&step.abs(), &factor);
    check_exact(&cx)?;
    Ok(width)
}

/// Retain prior accepted history across all retries.
#[inline(never)]
fn bounded<const N: usize>(
    start: Decimal,
    end: Decimal,
    initial: &[Decimal; N],
    mut solver: Solver<'_, '_, N>,
) -> Result<BdfReport, ConversionError> {
    let opts = solver.options;
    let mut cx = solver.base;
    let mut time = start;
    let forward = time < end;
    let mut width = opts.initial_step.clone();
    let mut state = initial.clone();
    let mut previous = initial.clone();
    let mut past_step = None;
    let (mut accepted, mut rejected, mut singular, mut nonconverged) = (0, 0, 0, 0);
    let mut last = None;
    let stop = loop {
        if time == end {
            break Stop::Reached;
        }
        if accepted + rejected == opts.max_attempts {
            break Stop::Limit;
        }
        let next = endpoint(solver.base, &time, &end, &width, forward)?;
        if (forward && next <= time) || (!forward && next >= time) {
            break Stop::Resolution;
        }
        let h = gap(&time, &next)?;
        let startup = if past_step.is_none() {
            let half = Decimal::new(5, 1);
            let mid = cx.mul_add_mul(&time, &half, &next, &half);
            arithmetic(&cx)?;
            if !(if forward {
                time < mid && mid < next
            } else {
                next < mid && mid < time
            }) {
                break Stop::Resolution;
            }
            let first = gap(&time, &mid)?;
            let second = gap(&mid, &next)?;
            Some((mid, first, second))
        } else {
            None
        };
        let attempt = (|| {
            let coarse = solver.solve(&Equation::euler(&h), &next, &state, &state)?;
            let fine = if let Some((mid, first, second)) = startup {
                let middle = solver.solve(&Equation::euler(&first), &mid, &state, &state)?;
                solver.solve(&Equation::euler(&second), &next, &middle, &middle)?
            } else {
                let k = past_step.as_ref().ok_or(ConversionError::Invalid)?;
                let eq = Equation::bdf(&h, k)?;
                solver.solve(&eq, &next, &state, &previous)?
            };
            Ok((coarse, fine))
        })();
        let (coarse, fine) = match attempt {
            Ok(pair) => pair,
            Err(cause) => {
                rejected += 1;
                last = None;
                match cause {
                    Failure::Error(error) => return Err(error),
                    Failure::Singular => singular += 1,
                    Failure::Exhausted => nonconverged += 1,
                    Failure::Resolution => break Stop::Resolution,
                }
                if accepted + rejected < opts.max_attempts {
                    width = resize(&h, false)?;
                }
                continue;
            }
        };
        let mut up = solver.base.with_rounding(Rounding::Ceiling);
        let errors: Vec<_> = coarse
            .iter()
            .zip(&fine)
            .map(|(a, b)| if a > b { up.sub(a, b) } else { up.sub(b, a) })
            .collect();
        arithmetic(&up)?;
        let trial = scaled_trial(&mut cx, opts, &state, &fine, h.clone(), errors)?;
        let accept = trial.ratio <= Decimal::ONE;
        let grow = trial.ratio <= Decimal::new(25, 2);
        last = Some(trial);
        if !accept {
            rejected += 1;
            if accepted + rejected < opts.max_attempts {
                width = resize(&h, false)?;
            }
            continue;
        }
        accepted += 1;
        time = next;
        previous = mem::replace(&mut state, fine);
        if time != end && accepted + rejected < opts.max_attempts {
            width = if grow { resize(&h, true)? } else { h.abs() };
        }
        past_step = Some(h);
    };
    Ok(BdfReport {
        solution: Solution {
            time,
            state: state.into(),
            accepted,
            rejected,
            evaluations: solver.calls,
            last,
            stop,
        },
        singular,
        nonconverged,
    })
}
