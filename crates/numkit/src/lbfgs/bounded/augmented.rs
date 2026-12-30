//! Powell–Hestenes–Rockafellar augmented Lagrangians over a closed box.
use alloc::vec::Vec;

use super::{
    Bounds, Context, D, Error, Options, Result, Sample, Stop, finite, norm, try_vec, validate,
    vec_from_array, vec_from_slice, vec_to_array,
};
use crate::DecimalDot;

/// One simultaneous evaluation of a smooth constrained objective.
/// Keep both row counts and their order fixed throughout a solve.
#[derive(Clone, Debug, PartialEq)]
pub struct AugmentedSample<const N: usize> {
    /// Value of the original objective.
    pub value: D,
    /// Gradient of the original objective.
    pub gradient: [D; N],
    /// Rows (h, ∇h) for equalities h = 0.
    pub equalities: Vec<(D, [D; N])>,
    /// Rows (c, ∇c) for inequalities c ≤ 0.
    pub inequalities: Vec<(D, [D; N])>,
}

/// Settings for a sequence of box-constrained augmented problems.
#[derive(Clone, Debug, PartialEq)]
pub struct AugmentedOptions {
    /// Fresh bounded L-BFGS solve at each outer step.
    pub inner: Options,
    /// Absolute tolerance for all three reported residual norms.
    pub tolerance: D,
    /// Positive starting quadratic penalty ρ.
    pub initial_penalty: D,
    /// Upper bound on ρ, at least `initial_penalty`.
    pub max_penalty: D,
    /// Maximum number of inner solves.
    pub max_outer_iterations: u32,
}

impl Default for AugmentedOptions {
    fn default() -> Self {
        Self {
            inner: Options::default(),
            tolerance: D::new(1, 10),
            initial_penalty: D::from(10),
            max_penalty: D::new(1, -20),
            max_outer_iterations: 32,
        }
    }
}

/// Reason for returning the current point and multiplier estimates.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AugmentedStop {
    /// Feasibility, stationarity and complementarity all met the tolerance.
    Tolerance,
    /// The outer iteration budget was exhausted.
    OuterLimit,
    /// The penalty cannot increase despite insufficient constraint progress.
    PenaltyLimit,
    /// A bounded solve stopped before reaching projected stationarity.
    Inner(Stop),
}

/// Computed first-order residuals at a box-feasible point. Nonlinear
/// constraints may still be violated. No stop certifies a minimum or
/// proves infeasibility.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct AugmentedReport<const N: usize> {
    /// Last accepted coordinates, or the projected start.
    pub point: [D; N],
    /// Original objective value.
    pub value: D,
    /// Original objective gradient.
    pub gradient: [D; N],
    /// Raw equality values h.
    pub equalities: Vec<D>,
    /// Raw inequality values c, including negative slack values.
    pub inequalities: Vec<D>,
    /// Unrestricted equality multipliers λ.
    pub equality_multipliers: Vec<D>,
    /// Nonnegative inequality multipliers μ.
    pub inequality_multipliers: Vec<D>,
    /// x − project(x − ∇L), with L = f + λᵀh + μᵀc.
    pub projected_gradient: [D; N],
    /// Largest absolute equality or positive inequality violation.
    pub feasibility: D,
    /// Infinity norm of the projected Lagrangian gradient.
    pub stationarity: D,
    /// Maximum absolute μᵢ cᵢ.
    pub complementarity: D,
    /// Most recently used penalty, initially the requested starting value.
    pub penalty: D,
    /// Number of completed box solves.
    pub iterations: u32,
    /// Accepted inner steps across all solves.
    pub inner_iterations: u64,
    /// Calls to the original callback including all trials and rechecks.
    pub evaluations: u64,
    /// Reason the last box solve returned, absent at the projected start.
    pub inner_stop: Option<Stop>,
    /// Reason the outer method stopped.
    pub stop: AugmentedStop,
}

/// Bounds on the number of residuals and their derivatives.
type Shape = (usize, usize);

impl<const N: usize> AugmentedSample<N> {
    /// Counts in the two constraint families.
    const fn shape(&self) -> Shape {
        (self.equalities.len(), self.inequalities.len())
    }

    /// Check lengths before consuming derivatives. A nonfinite callback
    /// value can be rejected by the inner line search.
    fn check(&self, expected: Shape) -> Result<bool> {
        let (m, p) = self.shape();
        m.checked_add(p).ok_or(Error::Range)?;
        if expected != (m, p) {
            return Err(Error::Invalid);
        }
        let objective = core::iter::once(&self.value).chain(&self.gradient);
        let rows = self
            .equalities
            .iter()
            .chain(&self.inequalities)
            .flat_map(|(x, g)| core::iter::once(x).chain(g));
        for v in objective.chain(rows) {
            if !v.is_finite() {
                return Ok(false);
            }
            validate(v)?;
        }
        Ok(true)
    }
}

/// Current dual point for the two constraint families.
struct Dual {
    /// Multipliers for h = 0.
    lambda: Vec<D>,
    /// Multipliers for c ≤ 0.
    mu: Vec<D>,
}

impl Dual {
    /// Zero initial estimates, including when there are no constraints.
    fn zero((m, p): Shape) -> Result<Self> {
        Ok(Self {
            lambda: try_vec(D::ZERO, m)?,
            mu: try_vec(D::ZERO, p)?,
        })
    }

    /// Evaluate the multiplier update at a trial or accepted point.
    fn shifted<const N: usize>(
        &self,
        cx: &mut Context,
        rho: &D,
        s: &AugmentedSample<N>,
    ) -> Result<Self> {
        let mut next = Self::zero(s.shape())?;
        for ((slot, old), (h, _)) in next.lambda.iter_mut().zip(&self.lambda).zip(&s.equalities) {
            *slot = finite(cx.fma(rho, h, old))?;
        }
        for ((slot, old), (c, _)) in next.mu.iter_mut().zip(&self.mu).zip(&s.inequalities) {
            let v = finite(cx.fma(rho, c, old))?;
            if v > D::ZERO {
                *slot = v;
            }
        }
        Ok(next)
    }

    /// ∇f + J_hᵀλ + J_cᵀμ. With shifted multipliers this is also the
    /// gradient of the current augmented objective.
    fn gradient<const N: usize>(&self, cx: &mut Context, s: &AugmentedSample<N>) -> Result<Vec<D>> {
        let weights = self.lambda.iter().chain(&self.mu);
        if weights.clone().all(D::is_zero) {
            return vec_from_slice(&s.gradient);
        }
        let rows = s.equalities.iter().chain(&s.inequalities);
        let active = weights.zip(rows).filter(|(weight, _)| !weight.is_zero());
        // Large opposing constraint terms can cancel. Round only after
        // combining them with the original objective derivative.
        let mut g = vec_from_slice(&s.gradient)?;
        for (i, component) in g.iter_mut().enumerate() {
            let mut sum = DecimalDot::new();
            sum.add_product(component, &D::ONE)?;
            for (weight, (_, row)) in active.clone() {
                sum.add_product(weight, row.get(i).ok_or(Error::Invalid)?)?;
            }
            *component = finite(sum.finish_round(cx))?;
        }
        Ok(g)
    }

    /// Use the difference of squares factored into the average
    /// multiplier times the raw residual on each active branch.
    fn merit<const N: usize>(
        &self,
        cx: &mut Context,
        rho: &D,
        s: &AugmentedSample<N>,
    ) -> Result<(D, [D; N])> {
        let next = self.shifted(cx, rho, s)?;
        let mut value = s.value.clone();
        let half = D::new(5, 1);
        let mut add = |old: &D, new: &D, r: &D, inequality: bool| -> Result<()> {
            value = if inequality && new.is_zero() {
                let constant = finite(cx.mul_div(old, old, rho))?;
                finite(cx.fma(&-constant, &half, &value))?
            } else {
                let weight = finite(cx.mul_add_mul(old, &half, new, &half))?;
                finite(cx.fma(&weight, r, &value))?
            };
            Ok(())
        };
        for ((old, new), (h, _)) in self.lambda.iter().zip(&next.lambda).zip(&s.equalities) {
            add(old, new, h, false)?;
        }
        for ((old, new), (c, _)) in self.mu.iter().zip(&next.mu).zip(&s.inequalities) {
            add(old, new, c, true)?;
        }
        Ok((value, vec_to_array(next.gradient(cx, s)?)?))
    }
}

/// Maximum feasibility and complementarity residuals at an accepted point.
fn residuals<const N: usize>(
    cx: &mut Context,
    s: &AugmentedSample<N>,
    dual: &Dual,
) -> Result<(D, D)> {
    let mut feasibility = D::ZERO;
    let mut complementarity = D::ZERO;
    for (h, _) in &s.equalities {
        if h.abs() > feasibility {
            feasibility = h.abs();
        }
    }
    for ((c, _), mu) in s.inequalities.iter().zip(&dual.mu) {
        if c > &feasibility {
            feasibility = c.clone();
        }
        let product = finite(cx.mul(mu, c))?.abs();
        if product.is_zero() && !mu.is_zero() && !c.is_zero() {
            return Err(Error::Range);
        }
        if product > complementarity {
            complementarity = product;
        }
    }
    Ok((feasibility, complementarity))
}

impl AugmentedOptions {
    /// Validate work and penalty limits before invoking user code.
    fn settings(&self) -> Result<()> {
        validate(&self.tolerance)?;
        validate(&self.initial_penalty)?;
        validate(&self.max_penalty)?;
        if self.tolerance < D::ZERO
            || self.initial_penalty <= D::ZERO
            || self.initial_penalty > self.max_penalty
        {
            return Err(Error::Invalid);
        }
        Ok(())
    }

    /// Seek a local minimum with equalities h = 0, inequalities c ≤ 0 and
    /// finite box bounds by the Powell–Hestenes–Rockafellar method.
    ///
    /// Start from zero multipliers at the projected input. Each outer step
    /// performs one bounded solve, reevaluates the original objective at the
    /// returned point and updates both sets of multipliers. Keep the callback
    /// deterministic and the order and number of constraint rows fixed.
    /// At most 1 + max_outer_iterations × (2 + inner.max_iterations ×
    /// inner.max_line_search) evaluations are made, each with a fresh context.
    /// If the maximum violation exceeds tolerance and has not halved,
    /// increase the penalty tenfold, up to the cap, for the next solve.
    /// Inspect the [residuals](AugmentedReport) even on an early stop.
    ///
    /// ```
    /// use numkit::{
    ///     Decimal as D,
    ///     lbfgs::{AugmentedOptions, AugmentedSample, AugmentedStop},
    /// };
    ///
    /// // Minimize (x−2)² / 2 subject to x−1 = 0 in [0, 3].
    /// let options = AugmentedOptions::default();
    /// let r = options.minimize([D::ZERO], &[D::ZERO], &[D::from(3)], |cx, [x]| {
    ///     let g = cx.sub(x, &D::from(2));
    ///     let square = cx.mul(&g, &g);
    ///     Ok(AugmentedSample {
    ///         value: cx.mul(&square, &D::new(5, 1)),
    ///         gradient: [g],
    ///         equalities: vec![(cx.sub(x, &D::ONE), [D::ONE])],
    ///         inequalities: vec![],
    ///     })
    /// })?;
    /// assert_eq!(r.stop, AugmentedStop::Tolerance);
    /// assert!(r.feasibility <= options.tolerance);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Applies [`Options::minimize_bounded`] limits. Rejects invalid settings
    /// and changing row counts. Nonfinite callback values are errors at
    /// accepted points and rejected at trial points. Allocation failures,
    /// arithmetic limits and explicit callback errors propagate.
    pub fn minimize<const N: usize>(
        &self,
        start: [D; N],
        lower: &[D; N],
        upper: &[D; N],
        mut f: impl FnMut(&mut Context, &[D; N]) -> Result<AugmentedSample<N>>,
    ) -> Result<AugmentedReport<N>> {
        self.settings()?;
        let base = self.inner.prepare(&start)?;
        let mut cx = base;
        let bounds = Bounds { lower, upper };
        let mut point = bounds.start(start)?;
        let mut initial = base;
        let coords: &[D; N] = point.as_slice().try_into().map_err(|_| Error::Invalid)?;
        let mut s = f(&mut initial, coords)?;
        let shape = s.shape();
        if !s.check(shape)? {
            return Err(Error::NonFinite);
        }
        let mut evaluations = 1;
        let mut dual = Dual::zero(shape)?;
        let mut penalty = self.initial_penalty.clone();
        let mut iterations = 0;
        let mut inner_iterations = 0;
        let mut inner_stop = None;
        let mut half_previous_violation = None;
        loop {
            let gradient = dual.gradient(&mut cx, &s)?;
            let at = Sample {
                point,
                value: s.value.clone(),
                gradient,
            };
            let projected_gradient = bounds.projected(&mut cx, &at)?;
            point = at.point;
            let stationarity = norm(&projected_gradient);
            let (feasibility, complementarity) = residuals(&mut cx, &s, &dual)?;
            let met = feasibility <= self.tolerance
                && stationarity <= self.tolerance
                && complementarity <= self.tolerance;
            // Increase ρ if primal violations have not halved. Complementarity
            // and stationarity still have to pass independently.
            let increase = half_previous_violation
                .as_ref()
                .is_some_and(|goal| &feasibility > goal)
                && feasibility > self.tolerance;
            let stop = if met {
                Some(AugmentedStop::Tolerance)
            } else if let Some(reason) = inner_stop
                && !matches!(reason, Stop::Zero | Stop::Tolerance)
            {
                Some(AugmentedStop::Inner(reason))
            } else if iterations == self.max_outer_iterations {
                Some(AugmentedStop::OuterLimit)
            } else if increase && penalty >= self.max_penalty {
                Some(AugmentedStop::PenaltyLimit)
            } else {
                None
            };
            if let Some(stop) = stop {
                return Ok(AugmentedReport {
                    point: vec_to_array(point)?,
                    value: s.value,
                    gradient: s.gradient,
                    equalities: s.equalities.into_iter().map(|(v, _)| v).collect(),
                    inequalities: s.inequalities.into_iter().map(|(v, _)| v).collect(),
                    equality_multipliers: dual.lambda,
                    inequality_multipliers: dual.mu,
                    projected_gradient: vec_to_array(projected_gradient)?,
                    feasibility,
                    stationarity,
                    complementarity,
                    penalty,
                    iterations,
                    inner_iterations,
                    evaluations,
                    inner_stop,
                    stop,
                });
            }
            if increase {
                let larger = finite(cx.mul(&penalty, &D::from(10)))?;
                penalty = if larger > self.max_penalty {
                    self.max_penalty.clone()
                } else {
                    larger
                };
            }
            half_previous_violation = Some(finite(cx.mul(&feasibility, &D::new(5, 1)))?);
            let solved =
                self.inner
                    .minimize_bounded(vec_to_array(point)?, lower, upper, |work, x| {
                        evaluations += 1;
                        let mut fresh = base;
                        let trial = f(&mut fresh, x)?;
                        if !trial.check(shape)? {
                            return Ok((D::NAN, core::array::from_fn(|_| D::ZERO)));
                        }
                        dual.merit(work, &penalty, &trial)
                    })?;
            point = vec_from_array(solved.point)?;
            iterations += 1;
            inner_iterations += u64::from(solved.iterations);
            inner_stop = Some(solved.stop);
            evaluations += 1;
            let mut fresh = base;
            let coords: &[D; N] = point.as_slice().try_into().map_err(|_| Error::Invalid)?;
            s = f(&mut fresh, coords)?;
            if !s.check(shape)? {
                return Err(Error::NonFinite);
            }
            dual = dual.shifted(&mut cx, &penalty, &s)?;
        }
    }
}
