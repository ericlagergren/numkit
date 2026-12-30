//! Local root searches for square systems of decimal equations.
//!
//! Both solvers require strict decrease of the computed maximum absolute
//! residual. An accepted result remains an estimate. A small residual
//! alone gives no bound on the distance to a root.

use alloc::vec::Vec;
use core::mem::size_of;

use crate::{Context, ConversionError, Decimal};

/// Precision and finite work budgets for the two methods.
#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    /// Working significant digits, from 1 up to [`Context::MAX_PRECISION`].
    pub precision: usize,
    /// Nonnegative absolute tolerance on each residual component.
    pub tolerance: Decimal,
    /// Maximum number of accepted steps.
    pub max_iterations: u32,
    /// Maximum halvings after each full proposal.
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

/// Dynamic counterpart of [`Report`] used by the slice-backed solver core.
struct RawReport {
    /// Coordinates in input order.
    point: Vec<Decimal>,
    /// Cached residual at the returned point.
    residual: Vec<Decimal>,
    /// Number of accepted steps.
    iterations: u32,
    /// Function evaluations, including the initial and rejected points.
    evaluations: u64,
    /// Calls to the Jacobian callback. Always zero for Broyden.
    jacobians: u32,
    /// Termination reason.
    stop: Stop,
}

/// Fallibly reserve an exact `Vec<T>` after verifying its byte size.
pub(crate) fn try_vec<T>(len: usize) -> Result<Vec<T>, ConversionError> {
    len.checked_mul(size_of::<T>())
        .filter(|&bytes| bytes <= isize::MAX as usize)
        .ok_or(ConversionError::Range)?;
    let mut vec = Vec::new();
    vec.try_reserve_exact(len)
        .map_err(|_| ConversionError::Range)?;
    Ok(vec)
}

/// Fallibly allocate a `Vec<T>` containing `len` clones of `value`.
pub(crate) fn try_vec_filled<T: Clone>(value: &T, len: usize) -> Result<Vec<T>, ConversionError> {
    if len == 0 {
        return Ok(Vec::new());
    }
    let mut vec = try_vec(len)?;
    vec.resize(len, value.clone());
    Ok(vec)
}

/// Fallibly clone a slice into a new `Vec<T>`.
pub(crate) fn try_vec_from_slice<T: Clone>(slice: &[T]) -> Result<Vec<T>, ConversionError> {
    let mut vec = try_vec(slice.len())?;
    vec.extend_from_slice(slice);
    Ok(vec)
}

/// Verify that an `n × n` matrix of `T` fits within allocation limits.
pub(crate) fn try_square_len<T>(n: usize) -> Result<usize, ConversionError> {
    let cells = n.checked_mul(n).ok_or(ConversionError::Range)?;
    cells
        .checked_mul(size_of::<T>())
        .filter(|&bytes| bytes <= isize::MAX as usize)
        .ok_or(ConversionError::Range)?;
    Ok(cells)
}

/// Require finite, representable coefficients for all external inputs.
fn validate(x: &Decimal) -> Result<(), ConversionError> {
    if !x.is_finite() {
        Err(ConversionError::NonFinite)
    } else if x.precision() > Context::MAX_PRECISION || !crate::coeff::fits(x.precision() as u64) {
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
fn direction(
    n: usize,
    a: &mut [Decimal],
    f: &[Decimal],
    d: &mut [Decimal],
    mut cx: Context,
) -> Result<bool, ConversionError> {
    for (dest, v) in d.iter_mut().zip(f) {
        *dest = -v;
    }
    pivoted(n, a, d, &mut cx)
}

/// Solve A x = b in place, storing x in `b` and exposing the working
/// arithmetic status to the caller. `a` is an `n × n` row-major matrix and
/// `b` has length `n`. Returns `Ok(false)` when a zero pivot is encountered.
pub(crate) fn pivoted(
    n: usize,
    a: &mut [Decimal],
    b: &mut [Decimal],
    cx: &mut Context,
) -> Result<bool, ConversionError> {
    if n == 0 || b.len() != n || n.checked_mul(n) != Some(a.len()) {
        return Err(ConversionError::Invalid);
    }
    for k in 0..n {
        let mut best = k;
        let mut magnitude = Decimal::ZERO;
        for (i, row) in a.chunks_exact(n).enumerate().skip(k) {
            let x = row.get(k).ok_or(ConversionError::Invalid)?;
            if x.total_cmp_abs(&magnitude).is_gt() {
                best = i;
                magnitude = x.abs();
            }
        }
        if magnitude.is_zero() {
            return Ok(false);
        }
        if best != k {
            let (head, tail) = a
                .split_at_mut_checked(best * n)
                .ok_or(ConversionError::Invalid)?;
            let row_k = head
                .get_mut(k * n..(k + 1) * n)
                .ok_or(ConversionError::Invalid)?;
            let row_best = tail.get_mut(..n).ok_or(ConversionError::Invalid)?;
            row_k.swap_with_slice(row_best);
            b.swap(k, best);
        }
        let (_, active) = a
            .split_at_mut_checked(k * n)
            .ok_or(ConversionError::Invalid)?;
        let (pivot, rows) = active
            .split_at_mut_checked(n)
            .ok_or(ConversionError::Invalid)?;
        let [rhs, rest @ ..] = b.split_at_mut_checked(k).ok_or(ConversionError::Invalid)?.1 else {
            return Err(ConversionError::Invalid);
        };
        let diagonal = pivot.get(k).ok_or(ConversionError::Invalid)?;
        for (row, value) in rows.chunks_exact_mut(n).zip(rest) {
            let entry = row.get(k).ok_or(ConversionError::Invalid)?;
            let factor = -finite(cx.div(entry, diagonal))?;
            for (x, y) in row.iter_mut().zip(pivot.iter()).skip(k + 1) {
                *x = finite(cx.fma(&factor, y, x))?;
            }
            *value = finite(cx.fma(&factor, rhs, value))?;
        }
    }
    for (i, row) in a.chunks_exact(n).enumerate().rev() {
        let [v, solved @ ..] = b.split_at_mut_checked(i).ok_or(ConversionError::Invalid)?.1 else {
            return Err(ConversionError::Invalid);
        };
        let [pivot, coeffs @ ..] = row.split_at_checked(i).ok_or(ConversionError::Invalid)?.1
        else {
            return Err(ConversionError::Invalid);
        };
        for (c, x) in coeffs.iter().zip(solved) {
            *v = finite(cx.fma(&(-c), x, v))?;
        }
        *v = finite(cx.div(v, pivot))?;
    }
    Ok(true)
}

/// Good Broyden update on the actual rounded displacement s.
/// Use u = s / max|s| so forming the normalizer cannot lose a tiny s².
fn update(
    n: usize,
    a: &mut [Decimal],
    step: &[Decimal],
    before: &[Decimal],
    after: &[Decimal],
    u: &mut [Decimal],
    mut cx: Context,
) -> Result<(), ConversionError> {
    let size = norm(step);
    if size.is_zero() {
        return Err(ConversionError::Range);
    }
    let mut sum = Decimal::ZERO;
    for (unit, s) in u.iter_mut().zip(step) {
        *unit = finite(cx.div(s, &size))?;
        sum = finite(cx.fma(unit, unit, &sum))?;
    }
    for ((row, old), new) in a.chunks_exact_mut(n).zip(before).zip(after) {
        let mut error = finite(cx.sub(new, old))?;
        for (c, s) in row.iter().zip(step) {
            error = finite(cx.fma(&(-c), s, &error))?;
        }
        let ratio = finite(cx.div(&error, &size))?;
        let factor = finite(cx.div(&ratio, &sum))?;
        for (c, s) in row.iter_mut().zip(u.iter()) {
            *c = finite(cx.fma(&factor, s, c))?;
        }
    }
    Ok(())
}

/// Slice-backed residual callback writing into a preallocated output slice.
type ResidualFn<'a> =
    &'a mut dyn FnMut(&mut Context, &[Decimal], &mut [Decimal]) -> Result<(), ConversionError>;

/// Slice-backed row-major Jacobian callback writing into a preallocated slice.
type JacobianFn<'a> =
    &'a mut dyn FnMut(&mut Context, &[Decimal], &mut [Decimal]) -> Result<(), ConversionError>;

impl Options {
    /// Solve F(x) = 0 using the supplied Jacobian at every accepted point.
    /// Supply a positive dimension and one row per equation. The trial step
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
    /// callback outputs and [`ConversionError::Range`] for invalid precision,
    /// arithmetic overflow or resource exhaustion. Propagates callback errors.
    pub fn newton<const N: usize>(
        &self,
        start: [Decimal; N],
        mut f: impl FnMut(&mut Context, &[Decimal; N]) -> Result<[Decimal; N], ConversionError>,
        mut jacobian: impl FnMut(
            &mut Context,
            &[Decimal; N],
        ) -> Result<[[Decimal; N]; N], ConversionError>,
    ) -> Result<Report<N>, ConversionError> {
        let report = self.solve_slices(
            &start,
            None,
            &mut |cx, x, out| {
                let x: &[Decimal; N] = x.try_into().map_err(|_| ConversionError::Invalid)?;
                let values = f(cx, x)?;
                for (dest, val) in out.iter_mut().zip(values) {
                    *dest = val;
                }
                Ok(())
            },
            Some(&mut |cx, x, out| {
                let x: &[Decimal; N] = x.try_into().map_err(|_| ConversionError::Invalid)?;
                let matrix = jacobian(cx, x)?;
                for (dest, val) in out.iter_mut().zip(matrix.into_iter().flatten()) {
                    *dest = val;
                }
                Ok(())
            }),
        )?;
        Ok(Report {
            point: report
                .point
                .try_into()
                .map_err(|_| ConversionError::Invalid)?,
            residual: report
                .residual
                .try_into()
                .map_err(|_| ConversionError::Invalid)?,
            iterations: report.iterations,
            evaluations: report.evaluations,
            jacobians: report.jacobians,
            stop: report.stop,
        })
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
        mut f: impl FnMut(&mut Context, &[Decimal; N]) -> Result<[Decimal; N], ConversionError>,
    ) -> Result<Report<N>, ConversionError> {
        let report = self.solve_slices(
            &start,
            Some(initial.as_flattened()),
            &mut |cx, x, out| {
                let x: &[Decimal; N] = x.try_into().map_err(|_| ConversionError::Invalid)?;
                let values = f(cx, x)?;
                for (dest, val) in out.iter_mut().zip(values) {
                    *dest = val;
                }
                Ok(())
            },
            None,
        )?;
        Ok(Report {
            point: report
                .point
                .try_into()
                .map_err(|_| ConversionError::Invalid)?,
            residual: report
                .residual
                .try_into()
                .map_err(|_| ConversionError::Invalid)?,
            iterations: report.iterations,
            evaluations: report.evaluations,
            jacobians: report.jacobians,
            stop: report.stop,
        })
    }

    /// Share work accounting, stopping decisions and backtracking on heap storage.
    fn solve_slices(
        &self,
        start: &[Decimal],
        initial: Option<&[Decimal]>,
        f: ResidualFn<'_>,
        mut jacobian: Option<JacobianFn<'_>>,
    ) -> Result<RawReport, ConversionError> {
        validate(&self.tolerance)?;
        let n = start.len();
        if n == 0 || self.tolerance < Decimal::ZERO {
            return Err(ConversionError::Invalid);
        }
        let base = Context::new(self.precision).map_err(|_| ConversionError::Range)?;
        if !crate::coeff::fits(self.precision as u64) {
            return Err(ConversionError::Range);
        }
        let cells = try_square_len::<Decimal>(n)?;
        if let Some(init) = initial
            && init.len() != cells
        {
            return Err(ConversionError::Invalid);
        }
        start.iter().try_for_each(validate)?;
        if let Some(init) = initial {
            init.iter().try_for_each(validate)?;
        }

        let point = try_vec_from_slice(start)?;
        let mut residual = try_vec_filled(&Decimal::ZERO, n)?;
        let mut trial = try_vec_filled(&Decimal::ZERO, n)?;
        let mut value = try_vec_filled(&Decimal::ZERO, n)?;
        let mut d = try_vec_filled(&Decimal::ZERO, n)?;
        let mut s = try_vec_filled(&Decimal::ZERO, n)?;
        let mut u = try_vec_filled(&Decimal::ZERO, n)?;
        let mut matrix = match initial {
            Some(init) => try_vec_from_slice(init)?,
            None => Vec::new(),
        };
        let mut a = Vec::new();

        let mut evaluate = |x: &[Decimal], out: &mut [Decimal]| {
            let mut fresh = base;
            f(&mut fresh, x, out)?;
            out.iter().try_for_each(validate)?;
            Ok::<_, ConversionError>(())
        };
        evaluate(&point, &mut residual)?;
        let mut cx = base;
        let mut r = RawReport {
            point,
            residual,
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
            if a.is_empty() {
                a = try_vec_filled(&Decimal::ZERO, cells)?;
            }
            if let Some(j) = jacobian.as_deref_mut() {
                let mut fresh = base;
                j(&mut fresh, &r.point, &mut a)?;
                a.iter().try_for_each(validate)?;
                r.jacobians += 1;
            } else {
                a.clone_from_slice(&matrix);
            }
            if !direction(n, &mut a, &r.residual, &mut d, base)? {
                break Stop::Singular;
            }
            let mut scale = Decimal::ONE;
            for attempt in 0..=self.max_halvings {
                for ((v, x), delta) in trial.iter_mut().zip(&r.point).zip(&d) {
                    *v = finite(cx.fma(&scale, delta, x))?;
                }
                if trial == r.point {
                    break 'search Stop::Resolution;
                }
                evaluate(&trial, &mut value)?;
                r.evaluations += 1;
                let candidate = norm(&value);
                if candidate < error {
                    r.iterations += 1;
                    if jacobian.is_none()
                        && candidate > self.tolerance
                        && r.iterations < self.max_iterations
                    {
                        for ((v, x), y) in s.iter_mut().zip(&trial).zip(&r.point) {
                            *v = finite(cx.sub(x, y))?;
                        }
                        update(n, &mut matrix, &s, &r.residual, &value, &mut u, base)?;
                    }
                    core::mem::swap(&mut r.point, &mut trial);
                    core::mem::swap(&mut r.residual, &mut value);
                    error = candidate;
                    continue 'search;
                }
                if attempt == self.max_halvings {
                    break 'search Stop::NoDecrease;
                }
                // Even at one working digit, retain the exact halving factor
                // 2^-k until the trial coordinate is rounded by fma.
                let next_digits = (scale.precision() as u64).saturating_add(1);
                if next_digits > Context::MAX_PRECISION as u64
                    || !crate::coeff::fits(
                        next_digits
                            .saturating_add(self.precision as u64)
                            .saturating_add(1)
                            .saturating_mul(8),
                    )
                {
                    return Err(ConversionError::Range);
                }
                scale = finite({ Context::UNLIMITED }.mul(&scale, &Decimal::new(5, 1)))?;
            }
        };
        Ok(r)
    }
}

#[cfg(test)]
mod tests {
    use super::{Options, try_square_len, try_vec};
    use crate::{ConversionError, Decimal};

    #[test]
    fn allocation_and_dimension_guards() {
        assert_eq!(try_vec::<Decimal>(usize::MAX), Err(ConversionError::Range));
        assert_eq!(
            try_square_len::<Decimal>(usize::MAX),
            Err(ConversionError::Range)
        );
        let opts = Options {
            precision: 16,
            tolerance: Decimal::ZERO,
            max_iterations: 1,
            max_halvings: 1,
        };
        assert_eq!(
            opts.solve_slices(&[], None, &mut |_, _, _| Ok(()), None)
                .err(),
            Some(ConversionError::Invalid)
        );
        assert_eq!(
            opts.solve_slices(
                &[Decimal::ZERO, Decimal::ZERO],
                Some(&[Decimal::ZERO]),
                &mut |_, _, _| Ok(()),
                None,
            )
            .err(),
            Some(ConversionError::Invalid)
        );
    }
}
