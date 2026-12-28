//! Limited-memory BFGS for smooth decimal objectives.
//!
//! See [`Options::minimize`] for the callback contract and stopping rules.

use alloc::{collections::VecDeque, vec::Vec};

pub use bounded::{BarrierOptions, BarrierReport, BarrierSample, BarrierStop};

use crate::{Context, ConversionError, Decimal, DecimalDot};

mod bounded;
pub use bounded::{
    AugmentedOptions, AugmentedReport, AugmentedSample, AugmentedStop, BoundedReport,
};

/// Working precision and budgets for a local search.
#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// Working significant digits, from 1 to 4,096.
    pub precision: usize,
    /// Number of recent displacement and gradient-change pairs to keep, 1 to 32.
    pub history: usize,
    /// Tolerance on gradient components, projected for bounded problems.
    pub gradient_tolerance: Decimal,
    /// Maximum number of accepted steps.
    pub max_iterations: u32,
    /// Maximum trial steps per iteration, from 1 to 64.
    pub max_line_search: u32,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            precision: 34,
            history: 8,
            gradient_tolerance: Decimal::new(1, 12),
            max_iterations: 128,
            max_line_search: 32,
        }
    }
}

/// Why the optimizer returned the last accepted point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// Every gradient component (projected for bounded problems) was zero.
    Zero,
    /// The largest absolute (projected for bounded) component met the tolerance.
    Tolerance,
    /// The accepted step budget was exhausted.
    Limit,
    /// No trial met the required Wolfe or bounded Armijo conditions.
    LineSearch,
    /// Working precision could no longer distinguish a descent slope,
    /// a new point or an interior step length.
    Resolution,
}

/// Last accepted point and its cached objective and gradient.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Report<const N: usize> {
    /// Coordinates, in input order.
    pub point: [Decimal; N],
    /// Objective at [`Self::point`].
    pub value: Decimal,
    /// Gradient at [`Self::point`].
    pub gradient: [Decimal; N],
    /// Accepted steps.
    pub iterations: u32,
    /// Objective and gradient calls, including the start and rejected trials.
    pub evaluations: u64,
    /// Stopping reason.
    pub stop: Stop,
}

/// Objective and derivatives from the same evaluation.
struct Sample<const N: usize> {
    /// Current coordinates.
    point: [Decimal; N],
    /// Objective.
    value: Decimal,
    /// Gradient in coordinate order.
    gradient: [Decimal; N],
}

/// One positive-curvature update to the inverse Hessian approximation.
struct Pair<const N: usize> {
    /// Displacement of the actual rounded coordinates.
    s: [Decimal; N],
    /// Corresponding gradient change.
    y: [Decimal; N],
    /// Inner product sᵀ y.
    sy: Decimal,
    /// Squared gradient change yᵀ y.
    yy: Decimal,
}

/// Limit externally supplied coefficient sizes.
const fn validate(x: &Decimal) -> Result<(), ConversionError> {
    if !x.is_finite() {
        Err(ConversionError::NonFinite)
    } else if x.precision() > 4096 {
        Err(ConversionError::Range)
    } else {
        Ok(())
    }
}

/// Reject arithmetic overflow separately from callback errors.
fn finite(value: Decimal) -> Result<Decimal, ConversionError> {
    value
        .is_finite()
        .then_some(value)
        .ok_or(ConversionError::Range)
}

/// Infinity norm for the gradient stopping rule.
fn norm(g: &[Decimal]) -> Decimal {
    g.iter()
        .max_by(|a, b| a.total_cmp_abs(b))
        .map_or(Decimal::ZERO, Decimal::abs)
}

/// Single-rounded inner product, with an explicit exponent span limit.
fn dot(cx: &mut Context, x: &[Decimal], y: &[Decimal]) -> Result<Decimal, ConversionError> {
    let mut sum = DecimalDot::with_limits(65_536, 64)?;
    for (a, b) in x.iter().zip(y) {
        sum.add_product(a, b)?;
    }
    finite(sum.finish_round(cx))
}

/// In-place q += a v with one rounding per component.
fn axpy(
    cx: &mut Context,
    q: &mut [Decimal],
    a: &Decimal,
    v: &[Decimal],
) -> Result<(), ConversionError> {
    for (out, item) in q.iter_mut().zip(v) {
        *out = finite(cx.fma(a, item, out))?;
    }
    Ok(())
}

/// Save a correction only when rounded secant information has positive curvature.
fn update<const N: usize>(
    cx: &mut Context,
    history: &mut VecDeque<Pair<N>>,
    capacity: usize,
    old: &Sample<N>,
    new: &Sample<N>,
) -> Result<(), ConversionError> {
    let mut s = new.point.clone();
    let mut y = new.gradient.clone();
    axpy(cx, &mut s, &(-Decimal::ONE), &old.point)?;
    axpy(cx, &mut y, &(-Decimal::ONE), &old.gradient)?;
    let sy = dot(cx, &s, &y)?;
    if sy > Decimal::ZERO {
        let yy = dot(cx, &y, &y)?;
        if yy > Decimal::ZERO {
            if history.len() == capacity {
                history.pop_front();
            }
            history.push_back(Pair { s, y, sy, yy });
        }
    }
    Ok(())
}

/// Two-loop recursion for −H g. Apply the newest pair first on the
/// backward pass, then the oldest first on the forward pass.
fn direction<const N: usize>(
    cx: &mut Context,
    g: &[Decimal; N],
    history: &VecDeque<Pair<N>>,
) -> Result<[Decimal; N], ConversionError> {
    let mut q = g.clone();
    let mut alpha = Vec::with_capacity(history.len());
    for pair in history.iter().rev() {
        let inner = dot(cx, &pair.s, &q)?;
        let a = finite(cx.div(&inner, &pair.sy))?;
        axpy(cx, &mut q, &(-&a), &pair.y)?;
        alpha.push(a);
    }
    if let Some(last) = history.back() {
        for v in &mut q {
            *v = finite(cx.mul_div(v, &last.sy, &last.yy))?;
        }
    }
    for (pair, a) in history.iter().zip(alpha.into_iter().rev()) {
        let inner = dot(cx, &pair.y, &q)?;
        let beta = finite(cx.div(&inner, &pair.sy))?;
        let factor = finite(cx.sub(&a, &beta))?;
        axpy(cx, &mut q, &factor, &pair.s)?;
    }
    Ok(q.map(|x| -x))
}

/// Outcome of a strong Wolfe search.
enum Step<const N: usize> {
    /// A finite strictly improving trial satisfying both tests.
    Accept(Sample<N>),
    /// No acceptable trial. Retain the original sample.
    Reject(Stop),
}

/// Expand or bisect the step length. A lower endpoint has sufficient
/// decrease but a slope still too negative. An upper endpoint fails
/// decrease, has a slope too positive or is outside the finite domain.
fn search<const N: usize>(
    cx: &mut Context,
    current: &Sample<N>,
    d: &[Decimal; N],
    slope: &Decimal,
    mut step: Decimal,
    trials: u32,
    evaluate: &mut impl FnMut([Decimal; N]) -> Result<Option<Sample<N>>, ConversionError>,
) -> Result<Step<N>, ConversionError> {
    let armijo = finite(cx.mul(slope, &Decimal::new(1, 4)))?;
    let curvature = finite(cx.mul(&slope.abs(), &Decimal::new(9, 1)))?;
    let mut lo = Decimal::ZERO;
    let mut low_value = current.value.clone();
    let mut hi = None;
    let half = Decimal::new(5, 1);
    for _ in 0..trials {
        let mut point = current.point.clone();
        for (x, v) in point.iter_mut().zip(d) {
            *x = cx.fma(&step, v, x);
        }
        if point == current.point {
            return Ok(Step::Reject(Stop::Resolution));
        }
        let mut expand = false;
        if point.iter().all(Decimal::is_finite)
            && let Some(trial) = evaluate(point)?
            && trial.value < low_value
        {
            let delta = finite(cx.sub(&trial.value, &current.value))?;
            if delta <= finite(cx.mul(&step, &armijo))? {
                let derivative = dot(cx, &trial.gradient, d)?;
                if derivative.abs() <= curvature {
                    return Ok(Step::Accept(trial));
                }
                if derivative < Decimal::ZERO {
                    lo = step.clone();
                    low_value = trial.value;
                    expand = true;
                }
            }
        }
        if !expand {
            hi = Some(step.clone());
        }
        if let Some(right) = &hi {
            step = finite(cx.mul_add_mul(&lo, &half, right, &half))?;
            if step <= lo || step >= *right {
                return Ok(Step::Reject(Stop::Resolution));
            }
        } else {
            step = finite(cx.add(&step, &step))?;
        }
    }
    Ok(Step::Reject(Stop::LineSearch))
}

/// Evaluate the objective and gradient in a fresh context. A nonfinite
/// result lets either line search reject a trial without losing its start.
fn sample<const N: usize>(
    base: Context,
    point: [Decimal; N],
    f: &mut impl FnMut(&mut Context, &[Decimal; N]) -> Result<(Decimal, [Decimal; N]), ConversionError>,
) -> Result<Option<Sample<N>>, ConversionError> {
    let mut fresh = base;
    let (value, gradient) = f(&mut fresh, &point)?;
    if !value.is_finite() || gradient.iter().any(|v| !v.is_finite()) {
        return Ok(None);
    }
    validate(&value)?;
    gradient.iter().try_for_each(validate)?;
    Ok(Some(Sample {
        point,
        value,
        gradient,
    }))
}

impl Options {
    /// Validate common settings and starting coordinates before any callback.
    fn prepare<const N: usize>(&self, start: &[Decimal; N]) -> Result<Context, ConversionError> {
        if N > 64
            || self.precision > 4096
            || !(1..=32).contains(&self.history)
            || !(1..=64).contains(&self.max_line_search)
        {
            return Err(ConversionError::Range);
        }
        validate(&self.gradient_tolerance)?;
        if N == 0 || self.gradient_tolerance < Decimal::ZERO {
            return Err(ConversionError::Invalid);
        }
        start.iter().try_for_each(validate)?;
        Context::new(self.precision).map_err(|_| ConversionError::Range)
    }

    /// Estimate an unconstrained local minimum by limited-memory BFGS.
    /// Supply 1 through 64 coordinates. Return the objective and its gradient
    /// in one callback, using a fresh nearest-even context on each call.
    /// Keep the objective consistent and differentiable. A small gradient
    /// is a stationarity test and does not certify a minimum.
    ///
    /// Each accepted step must decrease the computed objective and pass
    /// both strong Wolfe tests with c₁ = 0.0001 and c₂ = 0.9. The search
    /// doubles the trial length until it brackets a step, then bisects.
    /// A nonfinite trial is rejected. Explicit callback errors abort.
    /// A failed search returns the last accepted point. The callback
    /// count is at most 1 + max_iterations × max_line_search.
    ///
    /// ```
    /// use numkit::{Decimal as D, lbfgs::{Options, Stop}};
    /// let r = Options::default().minimize([D::from(3)], |cx, [x]| {
    ///     let y = cx.sub(x, &D::from(2));
    ///     Ok((cx.mul(&y, &y), [cx.add(&y, &y)]))
    /// })?;
    /// assert_eq!(r.point, [D::from(2)]);
    /// assert_eq!(r.stop, Stop::Zero);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for empty input or negative
    /// tolerance and [`ConversionError::NonFinite`] for nonfinite inputs
    /// or a nonfinite initial evaluation. Returns [`ConversionError::Range`]
    /// for invalid limits, more than 64 coordinates, inputs or callback
    /// values over 4,096 digits, inner products spanning over 65,536 places
    /// or arithmetic limits. Propagates callback errors.
    pub fn minimize<const N: usize>(
        &self,
        start: [Decimal; N],
        mut f: impl FnMut(
            &mut Context,
            &[Decimal; N],
        ) -> Result<(Decimal, [Decimal; N]), ConversionError>,
    ) -> Result<Report<N>, ConversionError> {
        let base = self.prepare(&start)?;
        let mut cx = base;
        let mut evaluations = 0;
        let mut evaluate = |point: [Decimal; N]| {
            evaluations += 1;
            sample(base, point, &mut f)
        };
        let mut current = evaluate(start)?.ok_or(ConversionError::NonFinite)?;
        let mut history = VecDeque::with_capacity(self.history);
        let mut iterations = 0;
        let stop = loop {
            let magnitude = norm(&current.gradient);
            if magnitude.is_zero() {
                break Stop::Zero;
            }
            if magnitude <= self.gradient_tolerance {
                break Stop::Tolerance;
            }
            if iterations == self.max_iterations {
                break Stop::Limit;
            }
            let mut d = direction(&mut cx, &current.gradient, &history)?;
            let mut slope = dot(&mut cx, &current.gradient, &d)?;
            if slope >= Decimal::ZERO && !history.is_empty() {
                history.clear();
                d = current.gradient.each_ref().map(|g| -g);
                slope = dot(&mut cx, &current.gradient, &d)?;
            }
            if slope >= Decimal::ZERO {
                break Stop::Resolution;
            }
            let step = if history.is_empty() && magnitude > Decimal::ONE {
                finite(cx.div(&Decimal::ONE, &magnitude))?
            } else {
                Decimal::ONE
            };
            let next = match search(
                &mut cx,
                &current,
                &d,
                &slope,
                step,
                self.max_line_search,
                &mut evaluate,
            )? {
                Step::Accept(trial) => trial,
                Step::Reject(reason) => break reason,
            };
            iterations += 1;
            if iterations < self.max_iterations && norm(&next.gradient) > self.gradient_tolerance {
                update(&mut cx, &mut history, self.history, &current, &next)?;
            }
            current = next;
        };
        Ok(Report {
            point: current.point,
            value: current.value,
            gradient: current.gradient,
            iterations,
            evaluations,
            stop,
        })
    }
}
