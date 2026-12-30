//! Primal logarithmic barriers for smooth inequalities inside a finite box.

use alloc::vec::Vec;

use super::{
    Bounds, Context, D, Error, Options, Result, Sample, Stop, finite, norm, validate,
    vec_from_array, vec_from_slice, vec_to_array,
};
use crate::{DecimalDot, Status};

/// Objective and smooth inequality values at a box-feasible point.
/// The solver can probe the nonlinear boundary and its exterior.
#[derive(Clone, Debug, PartialEq)]
pub struct BarrierSample<const N: usize> {
    /// Original objective value.
    pub value: D,
    /// Original objective gradient.
    pub gradient: [D; N],
    /// Ordered rows (c, ∇c) for inequalities c ≤ 0.
    pub inequalities: Vec<(D, [D; N])>,
}

/// Controls for a sequence of bounded logarithmic barrier solves.
#[derive(Clone, Debug, PartialEq)]
pub struct BarrierOptions {
    /// Box-constrained inner solve.
    /// Defaults to 64 line-search trials for short steps near a boundary.
    pub inner: Options,
    /// Absolute tolerance for stationarity and complementarity.
    pub tolerance: D,
    /// Positive initial log-barrier weight τ.
    pub initial_weight: D,
    /// Maximum number of box solves.
    pub max_outer_iterations: u32,
}

impl Default for BarrierOptions {
    fn default() -> Self {
        Self {
            inner: Options {
                max_line_search: 64,
                ..Options::default()
            },
            tolerance: D::new(1, 10),
            initial_weight: D::ONE,
            max_outer_iterations: 32,
        }
    }
}

/// Why a strict interior point was returned.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BarrierStop {
    /// Both computed KKT residuals met the requested tolerance.
    Tolerance,
    /// No further box solve was budgeted.
    OuterLimit,
    /// The final box solve ended before meeting its own tolerance.
    Inner(Stop),
}

/// A point strict for all computed nonlinear inequalities. Coordinates
/// may lie on box faces. No stop certifies a minimum or a true feasible
/// point beyond the precision and accuracy of the callback.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct BarrierReport<const N: usize> {
    /// Last accepted coordinates or the projected start.
    pub point: [D; N],
    /// Original objective value.
    pub value: D,
    /// Original objective gradient.
    pub gradient: [D; N],
    /// Raw constraint values c, all strictly negative.
    pub inequalities: Vec<D>,
    /// Positive multipliers τ / (−c).
    pub multipliers: Vec<D>,
    /// x − project(x − ∇L) for L = f + μᵀc at the reported multipliers.
    pub projected_gradient: [D; N],
    /// Largest positive violation of c ≤ 0, always zero at returned points.
    pub feasibility: D,
    /// Infinity norm of the projected Lagrangian gradient.
    pub stationarity: D,
    /// Maximum absolute μᵢ cᵢ, zero for an empty family.
    pub complementarity: D,
    /// Weight used for the reported multipliers and last inner problem.
    pub weight: D,
    /// Completed box solves.
    pub iterations: u32,
    /// Accepted steps summed over box solves.
    pub inner_iterations: u64,
    /// Callback calls including all trials and rechecks.
    pub evaluations: u64,
    /// Stop for the latest box solve, absent at initialization.
    pub inner_stop: Option<Stop>,
    /// Reason for returning this report.
    pub stop: BarrierStop,
}

/// Reject failed barrier arithmetic, including a rounded positive
/// multiplier that would be indistinguishable from zero.
fn positive(x: D) -> Result<D> {
    if x.is_finite() && x > D::ZERO {
        Ok(x)
    } else {
        Err(Error::Range)
    }
}

/// Reject arithmetic underflow even if the result stayed finite.
fn check_status(cx: &Context) -> Result<()> {
    if cx.status().intersects(Status::UNDERFLOW | Status::OVERFLOW) {
        return Err(Error::Range);
    }
    Ok(())
}

impl<const N: usize> BarrierSample<N> {
    /// Validate lengths and numerical budgets before entering the log domain.
    /// Only a line search may reject a point and try a shorter step.
    fn interior(&self, rows: usize, trial: bool) -> Result<bool> {
        if self.inequalities.len() != rows {
            return Err(Error::Invalid);
        }
        let objective = core::iter::once(&self.value).chain(&self.gradient);
        let derivatives = self
            .inequalities
            .iter()
            .flat_map(|(c, g)| core::iter::once(c).chain(g));
        for x in objective.chain(derivatives) {
            if trial && !x.is_finite() {
                return Ok(false);
            }
            validate(x)?;
        }
        if self.inequalities.iter().any(|(c, _)| c >= &D::ZERO) {
            return if trial {
                Ok(false)
            } else {
                Err(Error::Invalid)
            };
        }
        Ok(true)
    }

    /// The gradient of f − τ ∑ ln(−c) equals the Lagrangian gradient
    /// with μᵢ = τ / (−cᵢ). Every slack is strictly positive here.
    fn derivatives(&self, cx: &mut Context, weight: &D) -> Result<(Vec<D>, Vec<D>)> {
        let mut gradient = vec_from_slice(&self.gradient)?;
        let mut multipliers = Vec::new();
        multipliers
            .try_reserve_exact(self.inequalities.len())
            .map_err(|_| Error::Range)?;
        if self.inequalities.is_empty() {
            return Ok((gradient, multipliers));
        }
        for (c, _) in &self.inequalities {
            multipliers.push(positive(cx.div(weight, &-c))?);
        }
        // Opposing barrier terms can dwarf and then cancel the objective
        // derivative. Round once after summing the represented products.
        for (i, component) in gradient.iter_mut().enumerate() {
            let mut sum = DecimalDot::new();
            sum.add_product(component, &D::ONE)?;
            for (mu, (_, row)) in multipliers.iter().zip(&self.inequalities) {
                sum.add_product(mu, row.get(i).ok_or(Error::Invalid)?)?;
            }
            *component = finite(sum.finish_round(cx))?;
        }
        check_status(cx)?;
        Ok((gradient, multipliers))
    }

    /// Evaluate the barrier at a valid trial point only.
    fn barrier(&self, cx: &mut Context, weight: &D) -> Result<(D, [D; N])> {
        let mut value = self.value.clone();
        let scale = -weight;
        for (c, _) in &self.inequalities {
            let log = finite(cx.ln(&-c))?;
            value = finite(cx.fma(&scale, &log, &value))?;
        }
        let (gradient, _) = self.derivatives(cx, weight)?;
        Ok((value, vec_to_array(gradient)?))
    }

    /// Compute residuals from the represented multipliers and slacks
    /// instead of substituting their theoretical product τ.
    fn complementarity(&self, cx: &mut Context, multipliers: &[D]) -> Result<D> {
        let mut maximum = D::ZERO;
        for ((c, _), mu) in self.inequalities.iter().zip(multipliers) {
            let residual = positive(cx.mul(mu, &-c))?;
            if residual > maximum {
                maximum = residual;
            }
        }
        check_status(cx)?;
        Ok(maximum)
    }
}

impl BarrierOptions {
    /// Check settings before the first call to user code.
    fn settings(&self) -> Result<()> {
        validate(&self.tolerance)?;
        validate(&self.initial_weight)?;
        if self.tolerance < D::ZERO || self.initial_weight <= D::ZERO {
            return Err(Error::Invalid);
        }
        Ok(())
    }

    /// Seek a local minimum on a finite box with smooth inequalities
    /// c ≤ 0. The projected start must have c < 0 for every row. The
    /// primal log barrier enforces this strict inequality at each accepted
    /// point. Trial points can cross the boundary. Provide a deterministic
    /// callback with a fixed number and order of rows.
    ///
    /// Minimize f − τ ∑ ln(−c) by fresh bounded L-BFGS solves. After each
    /// stationary inner solve, divide τ by ten for the next one. Check
    /// projected stationarity and complementarity at the starting point
    /// and after every solve, using μᵢ = τ / (−cᵢ). These numerical tests
    /// depend on scaling and precision and do not certify optimality.
    ///
    /// At most 1 + max_outer_iterations × (2 + inner.max_iterations ×
    /// inner.max_line_search) callback calls are made.
    ///
    /// ```
    /// use numkit::{
    ///     Decimal as D,
    ///     lbfgs::{BarrierOptions, BarrierSample, BarrierStop},
    /// };
    /// // Minimize −x with x ≤ 1. The first barrier minimizer is 1 − τ.
    /// let options = BarrierOptions {
    ///     initial_weight: D::new(5, 1),
    ///     max_outer_iterations: 1,
    ///     ..Default::default()
    /// };
    /// let r = options.minimize([D::ZERO], &[D::ZERO], &[D::from(2)], |cx, [x]| {
    ///     Ok(BarrierSample {
    ///         value: -x,
    ///         gradient: [-D::ONE],
    ///         inequalities: vec![(cx.sub(x, &D::ONE), [D::ONE])],
    ///     })
    /// })?;
    /// assert_eq!(r.stop, BarrierStop::OuterLimit);
    /// assert_eq!(r.point, [D::new(5, 1)]);
    /// assert_eq!(r.multipliers, [D::ONE]);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Applies [`Options::minimize_bounded`] limits. Rejects invalid
    /// settings and changing counts. Nonfinite or noninterior samples are
    /// errors on initialization and recheck, and rejected in the line search.
    /// Explicit callback errors, allocation failures and arithmetic limits,
    /// including barrier underflow, propagate.
    pub fn minimize<const N: usize>(
        &self,
        start: [D; N],
        lower: &[D; N],
        upper: &[D; N],
        mut f: impl FnMut(&mut Context, &[D; N]) -> Result<BarrierSample<N>>,
    ) -> Result<BarrierReport<N>> {
        self.settings()?;
        let base = self.inner.prepare(&start)?;
        let bounds = Bounds { lower, upper };
        let mut point = bounds.start(start)?;
        let mut initial = base;
        let coords: &[D; N] = point.as_slice().try_into().map_err(|_| Error::Invalid)?;
        let mut s = f(&mut initial, coords)?;
        let rows = s.inequalities.len();
        s.interior(rows, false)?;
        let mut weight = self.initial_weight.clone();
        let mut iterations = 0;
        let mut inner_iterations = 0;
        let mut evaluations = 1;
        let mut inner_stop = None;
        loop {
            let mut cx = base;
            let (gradient, multipliers) = s.derivatives(&mut cx, &weight)?;
            let at = Sample {
                point,
                value: s.value.clone(),
                gradient,
            };
            let projected_gradient = bounds.projected(&mut cx, &at)?;
            point = at.point;
            let stationarity = norm(&projected_gradient);
            let complementarity = s.complementarity(&mut cx, &multipliers)?;
            let stop = if stationarity <= self.tolerance && complementarity <= self.tolerance {
                Some(BarrierStop::Tolerance)
            } else if let Some(reason) = inner_stop
                && !matches!(reason, Stop::Zero | Stop::Tolerance)
            {
                Some(BarrierStop::Inner(reason))
            } else if iterations == self.max_outer_iterations {
                Some(BarrierStop::OuterLimit)
            } else {
                None
            };
            if let Some(stop) = stop {
                return Ok(BarrierReport {
                    point: vec_to_array(point)?,
                    value: s.value,
                    gradient: s.gradient,
                    inequalities: s.inequalities.into_iter().map(|(c, _)| c).collect(),
                    multipliers,
                    projected_gradient: vec_to_array(projected_gradient)?,
                    feasibility: D::ZERO,
                    stationarity,
                    complementarity,
                    weight,
                    iterations,
                    inner_iterations,
                    evaluations,
                    inner_stop,
                    stop,
                });
            }
            if iterations > 0 {
                weight = positive(cx.mul(&weight, &D::new(1, 1)))?;
                check_status(&cx)?;
            }
            let solve =
                self.inner
                    .minimize_bounded(vec_to_array(point)?, lower, upper, |work, x| {
                        evaluations += 1;
                        let mut fresh = base;
                        let trial = f(&mut fresh, x)?;
                        if !trial.interior(rows, true)? {
                            return Ok((D::NAN, core::array::from_fn(|_| D::ZERO)));
                        }
                        trial.barrier(work, &weight)
                    })?;
            iterations += 1;
            inner_iterations += u64::from(solve.iterations);
            inner_stop = Some(solve.stop);
            point = vec_from_array(solve.point)?;
            evaluations += 1;
            let mut fresh = base;
            let coords: &[D; N] = point.as_slice().try_into().map_err(|_| Error::Invalid)?;
            s = f(&mut fresh, coords)?;
            s.interior(rows, false)?;
        }
    }
}
