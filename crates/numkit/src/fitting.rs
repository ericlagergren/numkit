//! Decimal model fitting with explicit work budgets.
//!
//! Use [`Options::levenberg_marquardt`] for nonlinear least squares
//! with a supplied Jacobian, [`logistic::fit`] for binary outcomes or
//! [`poisson::fit`] for event counts with exposure offsets.

use alloc::vec::Vec;

use crate::{Context, ConversionError, Decimal, DecimalDot};

mod glm;
pub mod logistic;
pub mod poisson;

/// Working precision and budgets for damped least squares.
#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// Significant digits for working arithmetic, at least 1 and within [`Context::MAX_PRECISION`].
    pub precision: usize,
    /// Absolute tolerance on each component of Jᵀr.
    pub gradient_tolerance: Decimal,
    /// Positive starting coefficient λ of the squared step penalty.
    pub initial_damping: Decimal,
    /// Maximum number of accepted steps.
    pub max_iterations: u32,
    /// Maximum damped solves per iteration, at least 1.
    pub max_trials: u32,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            precision: 34,
            gradient_tolerance: Decimal::new(1, 12),
            initial_damping: Decimal::new(1, 3),
            max_iterations: 128,
            max_trials: 32,
        }
    }
}

/// Reason for returning the last accepted point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// Every computed residual vanished.
    Zero,
    /// The computed gradient vanished with a nonzero residual.
    Stationary,
    /// The gradient met the componentwise tolerance.
    Tolerance,
    /// The accepted step budget was exhausted.
    Limit,
    /// None of the trial steps supplied enough decrease.
    NoDecrease,
    /// A trial could not change any coordinate at the working precision.
    Resolution,
}

/// Last accepted model and work counts.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Report<const N: usize, const M: usize> {
    /// Model parameters in input order.
    pub point: [Decimal; N],
    /// Residual vector at [`Self::point`].
    pub residual: [Decimal; M],
    /// Sum of squares of the returned residuals, rounded once.
    pub sum_squares: Decimal,
    /// Gradient of half the sum of squares, Jᵀr.
    pub gradient: [Decimal; N],
    /// Damping in the last attempted solve, or the initial damping if none.
    pub damping: Decimal,
    /// Number of accepted steps.
    pub iterations: u32,
    /// Number of damped solves, including rejected trials.
    pub trials: u64,
    /// Residual and Jacobian calls, including the initial evaluation.
    pub evaluations: u64,
    /// Reason for stopping.
    pub stop: Stop,
}

/// M residuals followed by M rows of N partial derivatives.
pub type Evaluation<const N: usize, const M: usize> = ([Decimal; M], [[Decimal; N]; M]);

/// Preserve the Jacobian across all rejected trials.
struct Model {
    /// Parameter vector.
    point: Vec<Decimal>,
    /// Residuals at the current parameters.
    residual: Vec<Decimal>,
    /// Jacobian rows.
    rows: Vec<Vec<Decimal>>,
}

/// Reserve a vector of repeated values without panicking on allocation failure.
fn try_vec<T: Clone>(value: T, len: usize) -> Result<Vec<T>, ConversionError> {
    let mut out = Vec::new();
    out.try_reserve_exact(len)
        .map_err(|_| ConversionError::Range)?;
    out.resize(len, value);
    Ok(out)
}

/// Copy a slice into a heap vector with fallible exact reservation.
fn vec_from_slice<T: Clone>(slice: &[T]) -> Result<Vec<T>, ConversionError> {
    let mut out = Vec::new();
    out.try_reserve_exact(slice.len())
        .map_err(|_| ConversionError::Range)?;
    out.extend_from_slice(slice);
    Ok(out)
}

/// Move a fixed-size array into a heap vector without cloning its elements.
fn vec_from_array<const N: usize>(array: [Decimal; N]) -> Result<Vec<Decimal>, ConversionError> {
    let mut out = Vec::new();
    out.try_reserve_exact(N)
        .map_err(|_| ConversionError::Range)?;
    out.extend(array);
    Ok(out)
}

/// Convert a heap vector back to the public fixed-size array.
fn vec_to_array<const N: usize>(values: Vec<Decimal>) -> Result<[Decimal; N], ConversionError> {
    values.try_into().map_err(|_| ConversionError::Invalid)
}

/// Reject nonfinite externally supplied values.
const fn validate(x: &Decimal) -> Result<(), ConversionError> {
    if x.is_finite() {
        Ok(())
    } else {
        Err(ConversionError::NonFinite)
    }
}

/// Distinguish internal arithmetic overflow from a nonfinite observation.
fn finite(x: Decimal) -> Result<Decimal, ConversionError> {
    x.is_finite().then_some(x).ok_or(ConversionError::Range)
}

/// Each trial reduction uses an unbounded exact product accumulator.
const fn accumulator() -> DecimalDot {
    DecimalDot::new()
}

/// Round an inner product only at the end.
fn dot<'a>(
    cx: &mut Context,
    pairs: impl Iterator<Item = (&'a Decimal, &'a Decimal)>,
) -> Result<Decimal, ConversionError> {
    let mut sum = accumulator();
    for (x, y) in pairs {
        sum.add_product(x, y)?;
    }
    finite(sum.finish_round(cx))
}

/// Rotate the two entries with one rounding per output component.
fn rotate(
    cx: &mut Context,
    c: &Decimal,
    s: &Decimal,
    upper: &mut Decimal,
    lower: &mut Decimal,
) -> Result<(), ConversionError> {
    let a = finite(cx.mul_add_mul(c, upper, s, lower))?;
    let b = finite(cx.mul_sub_mul(c, lower, s, upper))?;
    *upper = a;
    *lower = b;
    Ok(())
}

impl Model {
    /// Apply the transposed Jacobian to the residual vector.
    fn gradient(&self, cx: &mut Context) -> Result<Vec<Decimal>, ConversionError> {
        let mut gradient = try_vec(Decimal::ZERO, self.point.len())?;
        for (j, g) in gradient.iter_mut().enumerate() {
            let mut sum = accumulator();
            for (row, r) in self.rows.iter().zip(&self.residual) {
                sum.add_product(row.get(j).ok_or(ConversionError::Invalid)?, r)?;
            }
            *g = finite(sum.finish_round(cx))?;
        }
        Ok(gradient)
    }

    /// Start with the triangular block sqrt(λ) I. Append one row of
    /// [J | −r] at a time, eliminating it with Givens rotations.
    fn step(&self, cx: &mut Context, lambda: &Decimal) -> Result<Vec<Decimal>, ConversionError> {
        let n = self.point.len();
        let root = finite(cx.sqrt(lambda))?;
        let mut upper = try_vec(
            Decimal::ZERO,
            n.checked_mul(n).ok_or(ConversionError::Range)?,
        )?;
        let mut rhs = try_vec(Decimal::ZERO, n)?;
        let mut scratch = Vec::new();
        scratch
            .try_reserve_exact(n)
            .map_err(|_| ConversionError::Range)?;
        for (i, row) in upper.chunks_exact_mut(n).enumerate() {
            *row.get_mut(i).ok_or(ConversionError::Invalid)? = root.clone();
        }
        for (row, r) in self.rows.iter().zip(&self.residual) {
            scratch.clear();
            scratch.extend_from_slice(row);
            let mut value = -r;
            for (k, (top, b)) in upper.chunks_exact_mut(n).zip(&mut rhs).enumerate() {
                let below = scratch.get(k).ok_or(ConversionError::Invalid)?;
                if below.is_zero() {
                    continue;
                }
                let diagonal = top.get_mut(k).ok_or(ConversionError::Invalid)?;
                let norm = finite(cx.hypot(diagonal, below))?;
                let c = finite(cx.div(diagonal, &norm))?;
                let s = finite(cx.div(below, &norm))?;
                *diagonal = norm;
                for (x, y) in top.iter_mut().zip(&mut scratch).skip(k + 1) {
                    rotate(cx, &c, &s, x, y)?;
                }
                rotate(cx, &c, &s, b, &mut value)?;
            }
        }
        let mut step = try_vec(Decimal::ZERO, n)?;
        for (i, (row, b)) in upper.chunks_exact(n).zip(&rhs).enumerate().rev() {
            let mut sum = accumulator();
            sum.add_product(b, &Decimal::ONE)?;
            for (v, d) in row.iter().zip(&step).skip(i + 1) {
                sum.add_product(&(-v), d)?;
            }
            let diagonal = row.get(i).ok_or(ConversionError::Invalid)?;
            let y = finite(sum.finish_round(cx))?;
            *step.get_mut(i).ok_or(ConversionError::Invalid)? = finite(cx.div(&y, diagonal))?;
        }
        Ok(step)
    }

    /// Predicted reduction in the unpenalized sum of squares for the
    /// actual rounded displacement. Accumulate −2rᵀJd − ‖Jd‖² directly.
    fn predicted(&self, cx: &mut Context, point: &[Decimal]) -> Result<Decimal, ConversionError> {
        let mut step = vec_from_slice(point)?;
        for (v, x) in step.iter_mut().zip(&self.point) {
            *v = finite(cx.sub(v, x))?;
        }
        let mut sum = accumulator();
        for (row, r) in self.rows.iter().zip(&self.residual) {
            let change = dot(cx, row.iter().zip(&step))?;
            let neg = -&change;
            sum.add_product(&neg, r)?;
            sum.add_product(&neg, r)?;
            sum.add_product(&neg, &change)?;
        }
        finite(sum.finish_round(cx))
    }

    /// Compare two model costs before rounding either sum of squares.
    fn actual(&self, cx: &mut Context, next: &Self) -> Result<Decimal, ConversionError> {
        let mut sum = accumulator();
        for (old, new) in self.residual.iter().zip(&next.residual) {
            sum.add_product(old, old)?;
            sum.add_product(&(-new), new)?;
        }
        finite(sum.finish_round(cx))
    }
}

impl Options {
    /// Fit parameters to residuals by Levenberg–Marquardt.
    /// Return both the residual vector r and the Jacobian J in one call,
    /// using a fresh nearest-even context. Each row is the derivative
    /// of the corresponding residual in parameter order.
    ///
    /// Minimize ‖r + Jd‖² + λ‖d‖² at each trial by triangularizing the
    /// augmented system. Positive damping allows dependent columns.
    /// Accept only a strict decrease of at least 0.0001 times the
    /// positive predicted reduction. Adjust damping by factors of four.
    /// A nonfinite trial is rejected. Explicit callback errors abort.
    /// A small gradient can occur with large residuals or a deficient
    /// Jacobian. No stop certifies a local minimum or unique parameters.
    ///
    /// ```
    /// use numkit::{Decimal as D, fitting::Options};
    /// let r = Options::default().levenberg_marquardt([D::ZERO], |cx, [x]| {
    ///     Ok(([cx.sub(x, &D::ONE), cx.sub(x, &D::from(3))], [[D::ONE], [D::ONE]]))
    /// })?;
    /// assert!((&r.point[0] - D::from(2)).abs() < D::new(1, 12));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for an empty dimension, negative
    /// tolerance or nonpositive damping. Returns [`ConversionError::NonFinite`]
    /// for nonfinite inputs or initial evaluation, and [`ConversionError::Range`]
    /// for a zero trial budget, precision outside `1..=Context::MAX_PRECISION`,
    /// allocation failure or arithmetic limits. Propagates callback errors.
    pub fn levenberg_marquardt<const N: usize, const M: usize>(
        &self,
        start: [Decimal; N],
        mut f: impl FnMut(&mut Context, &[Decimal; N]) -> Result<Evaluation<N, M>, ConversionError>,
    ) -> Result<Report<N, M>, ConversionError> {
        if self.max_trials == 0 {
            return Err(ConversionError::Range);
        }
        validate(&self.initial_damping)?;
        validate(&self.gradient_tolerance)?;
        if N == 0
            || M == 0
            || self.gradient_tolerance < Decimal::ZERO
            || self.initial_damping <= Decimal::ZERO
        {
            return Err(ConversionError::Invalid);
        }
        start.iter().try_for_each(validate)?;
        if !crate::coeff::fits(
            (self.precision as u64)
                .saturating_mul(2)
                .saturating_add(2052),
        ) {
            return Err(ConversionError::Range);
        }
        let base = Context::new(self.precision).map_err(|_| ConversionError::Range)?;
        let mut cx = base;
        let mut evaluations = 0;
        let mut evaluate = |point: Vec<Decimal>| {
            evaluations += 1;
            let mut fresh = base;
            let coords: &[Decimal; N] = point
                .as_slice()
                .try_into()
                .map_err(|_| ConversionError::Invalid)?;
            let (residual, rows) = f(&mut fresh, coords)?;
            for v in residual.iter().chain(rows.iter().flatten()) {
                if !v.is_finite() {
                    return Ok(None);
                }
            }
            let mut heap_rows = Vec::new();
            heap_rows
                .try_reserve_exact(M)
                .map_err(|_| ConversionError::Range)?;
            for row in rows {
                heap_rows.push(vec_from_array(row)?);
            }
            Ok::<_, ConversionError>(Some(Model {
                point,
                residual: vec_from_array(residual)?,
                rows: heap_rows,
            }))
        };
        let mut current = evaluate(vec_from_array(start)?)?.ok_or(ConversionError::NonFinite)?;
        let mut gradient = current.gradient(&mut cx)?;
        let mut lambda = self.initial_damping.clone();
        let mut damping = lambda.clone();
        let mut iterations = 0;
        let mut trials = 0;
        let four = Decimal::from(4);
        let stop = 'search: loop {
            if current.residual.iter().all(Decimal::is_zero) {
                break Stop::Zero;
            }
            if gradient.iter().all(Decimal::is_zero) {
                break Stop::Stationary;
            }
            if gradient.iter().all(|g| g.abs() <= self.gradient_tolerance) {
                break Stop::Tolerance;
            }
            if iterations == self.max_iterations {
                break Stop::Limit;
            }
            for attempt in 1..=self.max_trials {
                damping = lambda.clone();
                trials += 1;
                let step = current.step(&mut cx, &lambda)?;
                let mut point = vec_from_slice(&current.point)?;
                for (x, d) in point.iter_mut().zip(&step) {
                    *x = cx.add(x, d);
                }
                if point == current.point {
                    break 'search Stop::Resolution;
                }
                let predicted = if point.iter().all(Decimal::is_finite) {
                    current.predicted(&mut cx, &point)?
                } else {
                    Decimal::ZERO
                };
                if predicted > Decimal::ZERO
                    && let Some(next) = evaluate(point)?
                {
                    let actual = current.actual(&mut cx, &next)?;
                    if actual > Decimal::ZERO
                        && actual >= finite(cx.mul(&predicted, &Decimal::new(1, 4)))?
                    {
                        if actual >= finite(cx.mul(&predicted, &Decimal::new(75, 2)))? {
                            let smaller = finite(cx.div(&lambda, &four))?;
                            if !smaller.is_zero() {
                                lambda = smaller;
                            }
                        } else if actual < finite(cx.mul(&predicted, &Decimal::new(25, 2)))? {
                            lambda = finite(cx.mul(&lambda, &four))?;
                        }
                        current = next;
                        gradient = current.gradient(&mut cx)?;
                        iterations += 1;
                        continue 'search;
                    }
                }
                if attempt == self.max_trials {
                    break 'search Stop::NoDecrease;
                }
                lambda = finite(cx.mul(&lambda, &four))?;
            }
        };
        let sum_squares = dot(&mut cx, current.residual.iter().zip(&current.residual))?;
        Ok(Report {
            point: vec_to_array(current.point)?,
            residual: vec_to_array(current.residual)?,
            sum_squares,
            gradient: vec_to_array(gradient)?,
            damping,
            iterations,
            trials,
            evaluations,
            stop,
        })
    }
}
