//! Local root searches for small square systems of decimal equations.
//!
//! Both solvers require strict decrease of the computed maximum absolute
//! residual. An accepted result remains an estimate. A small residual
//! alone gives no bound on the distance to a root.

use crate::{Context, ConversionError, Decimal};

/// Precision and finite work budgets for the two methods.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    /// Working significant digits, from 1 to 4,096.
    pub precision: usize,
    /// Nonnegative absolute tolerance on each residual component.
    pub tolerance: Decimal,
    /// Maximum number of accepted steps.
    pub max_iterations: u32,
    /// Maximum halvings after each full proposal, from 0 to 64.
    pub max_halvings: u32,
}

/// Why the solver returned its last accepted point.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stop {
    /// Every residual component was zero, possibly due to rounding.
    Zero,
    /// The largest absolute residual met the tolerance.
    Tolerance,
    /// The accepted step budget was exhausted.
    Limit,
    /// A zero pivot prevented solving the rounded linear system.
    Singular,
    /// Rounding left the trial point unchanged.
    Resolution,
    /// No trial reduced the maximum absolute residual within the halving budget.
    NoDecrease,
}

/// The last accepted point, or the original input before any progress.
#[derive(Debug, Clone, PartialEq)]
#[must_use]
pub struct Report<const N: usize> {
    /// Coordinates in input order.
    pub point: [Decimal; N],
    /// Cached residual at the returned point.
    pub residual: [Decimal; N],
    /// Number of accepted steps.
    pub iterations: u32,
    /// Function evaluations, including the initial and rejected points.
    pub evaluations: u64,
    /// Calls to the Jacobian callback. Always zero for Broyden.
    pub jacobians: u32,
    /// Termination reason.
    pub stop: Stop,
}

/// A small row-major Jacobian.
type Matrix<const N: usize> = [[Decimal; N]; N];

/// Largest supported order of a square system.
pub(crate) const MAX_DIMENSION: usize = 16;

/// Require bounded coefficient sizes for all external inputs.
const fn validate(x: &Decimal) -> Result<(), ConversionError> {
    if !x.is_finite() {
        Err(ConversionError::NonFinite)
    } else if x.precision() > 4096 {
        Err(ConversionError::Range)
    } else {
        Ok(())
    }
}

/// Distinguish working-arithmetic overflow from a nonfinite callback.
fn finite(x: Decimal) -> Result<Decimal, ConversionError> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(ConversionError::Range)
    }
}

/// Maximum absolute component.
fn norm(x: &[Decimal]) -> Decimal {
    x.iter()
        .max_by(|a, b| a.total_cmp_abs(b))
        .map_or(Decimal::ZERO, Decimal::abs)
}

/// Gaussian elimination with partial row pivoting for J d = −F.
/// Store the right hand side separately. A missing pivot is a numerical
/// stopping reason, not a rank certificate.
fn direction<const N: usize>(
    a: &mut Matrix<N>,
    f: &[Decimal; N],
    mut cx: Context,
) -> Result<Option<[Decimal; N]>, ConversionError> {
    pivoted(a, f.each_ref().map(|v| -v), &mut cx)
}

/// Solve A x = b, exposing the working arithmetic status to the caller.
/// Both users bound N before reserving a square workspace.
pub(crate) fn pivoted<const N: usize>(
    a: &mut Matrix<N>,
    mut b: [Decimal; N],
    cx: &mut Context,
) -> Result<Option<[Decimal; N]>, ConversionError> {
    for k in 0..N {
        let mut best = k;
        let mut magnitude = Decimal::ZERO;
        for (i, row) in a.iter().enumerate().skip(k) {
            let x = row.get(k).ok_or(ConversionError::Invalid)?;
            if x.total_cmp_abs(&magnitude).is_gt() {
                best = i;
                magnitude = x.abs();
            }
        }
        if magnitude.is_zero() {
            return Ok(None);
        }
        a.swap(k, best);
        b.swap(k, best);
        let [pivot, rows @ ..] = a.split_at_mut(k).1 else {
            return Err(ConversionError::Invalid);
        };
        let [rhs, rest @ ..] = b.split_at_mut(k).1 else {
            return Err(ConversionError::Invalid);
        };
        let diagonal = pivot.get(k).ok_or(ConversionError::Invalid)?;
        for (row, value) in rows.iter_mut().zip(rest) {
            let entry = row.get(k).ok_or(ConversionError::Invalid)?;
            let factor = -finite(cx.div(entry, diagonal))?;
            for (x, y) in row.iter_mut().zip(pivot.iter()).skip(k + 1) {
                *x = finite(cx.fma(&factor, y, x))?;
            }
            *value = finite(cx.fma(&factor, rhs, value))?;
        }
    }
    for (i, row) in a.iter().enumerate().rev() {
        let [v, solved @ ..] = b.split_at_mut(i).1 else {
            return Err(ConversionError::Invalid);
        };
        let [pivot, coeffs @ ..] = row.split_at(i).1 else {
            return Err(ConversionError::Invalid);
        };
        for (c, x) in coeffs.iter().zip(solved) {
            *v = finite(cx.fma(&(-c), x, v))?;
        }
        *v = finite(cx.div(v, pivot))?;
    }
    Ok(Some(b))
}

/// Good Broyden update on the actual rounded displacement s.
/// Use u = s / max|s| so forming the normalizer cannot lose a tiny s².
fn update<const N: usize>(
    a: &mut Matrix<N>,
    step: &[Decimal; N],
    before: &[Decimal; N],
    after: &[Decimal; N],
    mut cx: Context,
) -> Result<(), ConversionError> {
    let size = norm(step);
    if size.is_zero() {
        return Err(ConversionError::Range);
    }
    let mut u = [const { Decimal::ZERO }; N];
    let mut sum = Decimal::ZERO;
    for (unit, s) in u.iter_mut().zip(step) {
        *unit = finite(cx.div(s, &size))?;
        sum = finite(cx.fma(unit, unit, &sum))?;
    }
    for ((row, old), new) in a.iter_mut().zip(before).zip(after) {
        let mut error = finite(cx.sub(new, old))?;
        for (c, s) in row.iter().zip(step) {
            error = finite(cx.fma(&(-c), s, &error))?;
        }
        let ratio = finite(cx.div(&error, &size))?;
        let factor = finite(cx.div(&ratio, &sum))?;
        for (c, s) in row.iter_mut().zip(&u) {
            *c = finite(cx.fma(&factor, s, c))?;
        }
    }
    Ok(())
}

impl Options {
    /// Solve F(x) = 0 using the supplied Jacobian at every accepted point.
    /// Supply 1 to 16 components and one row per equation. The trial step
    /// solves J d = −F with partial pivoting. A failed decrease halves
    /// the step until the budget is exhausted. Each factor 2⁻ᵏ is exact.
    /// A fused multiply-add rounds the trial coordinate once. Rejected
    /// points never replace the last accepted solution. Each callback receives a fresh
    /// nearest-even context. Callback errors abort immediately.
    ///
    /// ```
    /// use numkit::{Decimal as D, nonlinear::{Options, Stop}};
    /// let options = Options {
    ///     precision: 32, tolerance: D::new(1, 24),
    ///     max_iterations: 20, max_halvings: 8,
    /// };
    /// let r = options.newton(
    ///     [D::ONE, D::ONE],
    ///     |cx, [x,y]| Ok([cx.fma(x,x,&D::from(-2)), cx.sub(y,x)]),
    ///     |cx, [x,_]| Ok([[cx.add(x,x), D::ZERO], [-D::ONE, D::ONE]]),
    /// )?;
    /// assert!(matches!(r.stop, Stop::Zero | Stop::Tolerance));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for zero dimensions or negative
    /// tolerance, [`ConversionError::NonFinite`] for nonfinite inputs or
    /// callback outputs and [`ConversionError::Range`] for invalid limits,
    /// arithmetic overflow, dimension above 16 or any input or callback
    /// coefficient longer than 4,096 digits. Propagates callback errors.
    pub fn newton<const N: usize>(
        &self,
        start: [Decimal; N],
        f: impl FnMut(&mut Context, &[Decimal; N]) -> Result<[Decimal; N], ConversionError>,
        jacobian: impl FnMut(&mut Context, &[Decimal; N]) -> Result<[[Decimal; N]; N], ConversionError>,
    ) -> Result<Report<N>, ConversionError> {
        if N > MAX_DIMENSION {
            return Err(ConversionError::Range);
        }
        self.newton_bounded(start, f, jacobian)
    }

    /// Keep the quadratic workspace out of the caller's stack frame even
    /// in unoptimized builds that reserve space before checking the limit.
    fn newton_bounded<const N: usize>(
        &self,
        start: [Decimal; N],
        f: impl FnMut(&mut Context, &[Decimal; N]) -> Result<[Decimal; N], ConversionError>,
        jacobian: impl FnMut(&mut Context, &[Decimal; N]) -> Result<Matrix<N>, ConversionError>,
    ) -> Result<Report<N>, ConversionError> {
        self.solve(
            start,
            f,
            Some(jacobian),
            [const { [const { Decimal::ZERO }; N] }; N],
        )
    }

    /// Solve F(x) = 0 using a rank-one update of an initial Jacobian.
    /// Supply a Jacobian approximation B, in row order. Each accepted
    /// displacement s and residual difference y update the next matrix
    /// to B + (y − B s) sᵀ / (sᵀ s). No derivative callbacks are needed.
    /// The line search, context and limits match [`Self::newton`].
    ///
    /// # Errors
    ///
    /// As for [`Self::newton`], also checking the initial approximation.
    pub fn broyden<const N: usize>(
        &self,
        start: [Decimal; N],
        initial: [[Decimal; N]; N],
        f: impl FnMut(&mut Context, &[Decimal; N]) -> Result<[Decimal; N], ConversionError>,
    ) -> Result<Report<N>, ConversionError> {
        type Unused<const K: usize> =
            fn(&mut Context, &[Decimal; K]) -> Result<Matrix<K>, ConversionError>;
        self.solve(start, f, None::<Unused<N>>, initial)
    }

    /// Share work accounting, stopping decisions and backtracking.
    fn solve<const N: usize>(
        &self,
        start: [Decimal; N],
        mut f: impl FnMut(&mut Context, &[Decimal; N]) -> Result<[Decimal; N], ConversionError>,
        mut jacobian: Option<
            impl FnMut(&mut Context, &[Decimal; N]) -> Result<Matrix<N>, ConversionError>,
        >,
        mut matrix: Matrix<N>,
    ) -> Result<Report<N>, ConversionError> {
        if N > MAX_DIMENSION || self.precision > 4096 || self.max_halvings > 64 {
            return Err(ConversionError::Range);
        }
        validate(&self.tolerance)?;
        if N == 0 || self.tolerance < Decimal::ZERO {
            return Err(ConversionError::Invalid);
        }
        let base = Context::new(self.precision).map_err(|_| ConversionError::Range)?;
        start.iter().try_for_each(validate)?;
        matrix.iter().flatten().try_for_each(validate)?;
        let mut evaluate = |x: &[Decimal; N]| {
            let mut fresh = base;
            let result = f(&mut fresh, x)?;
            result.iter().try_for_each(validate)?;
            Ok::<_, ConversionError>(result)
        };
        let mut cx = base;
        let mut r = Report {
            residual: evaluate(&start)?,
            point: start,
            iterations: 0,
            evaluations: 1,
            jacobians: 0,
            stop: Stop::Limit,
        };
        let mut error = norm(&r.residual);
        r.stop = 'search: loop {
            if error.is_zero() {
                break Stop::Zero;
            }
            if error <= self.tolerance {
                break Stop::Tolerance;
            }
            if r.iterations == self.max_iterations {
                break Stop::Limit;
            }
            let mut a = if let Some(j) = &mut jacobian {
                let mut fresh = base;
                let a = j(&mut fresh, &r.point)?;
                a.iter().flatten().try_for_each(validate)?;
                r.jacobians += 1;
                a
            } else {
                matrix.clone()
            };
            let Some(d) = direction(&mut a, &r.residual, base)? else {
                break Stop::Singular;
            };
            let mut scale = Decimal::ONE;
            for attempt in 0..=self.max_halvings {
                let mut trial = [const { Decimal::ZERO }; N];
                for ((v, x), delta) in trial.iter_mut().zip(&r.point).zip(&d) {
                    *v = finite(cx.fma(&scale, delta, x))?;
                }
                if trial == r.point {
                    break 'search Stop::Resolution;
                }
                let value = evaluate(&trial)?;
                r.evaluations += 1;
                let candidate = norm(&value);
                if candidate < error {
                    r.iterations += 1;
                    if jacobian.is_none()
                        && candidate > self.tolerance
                        && r.iterations < self.max_iterations
                    {
                        let mut s = [const { Decimal::ZERO }; N];
                        for ((v, x), y) in s.iter_mut().zip(&trial).zip(&r.point) {
                            *v = finite(cx.sub(x, y))?;
                        }
                        update(&mut matrix, &s, &r.residual, &value, base)?;
                    }
                    r.point = trial;
                    r.residual = value;
                    error = candidate;
                    continue 'search;
                }
                if attempt == self.max_halvings {
                    break 'search Stop::NoDecrease;
                }
                // Through 64 halvings the coefficient 5^k has at most 45
                // digits. Even at one working digit, retain the exact
                // factor until the trial coordinate is rounded by fma.
                scale = finite({ Context::UNLIMITED }.mul(&scale, &Decimal::new(5, 1)))?;
            }
        };
        Ok(r)
    }
}
