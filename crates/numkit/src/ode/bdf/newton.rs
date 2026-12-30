//! Newton solves for one backward Euler or variable-step BDF2 equation.

use alloc::vec::Vec;

use super::{Options, arithmetic, check_exact, stiff};
use crate::{Context, ConversionError, Decimal, DecimalDot, Rounding, nonlinear};

/// Cause of a failed implicit equation.
pub(super) enum Failure {
    /// A numerical zero pivot in the Newton system.
    Singular,
    /// Exhausted the Newton correction budget.
    Exhausted,
    /// A required correction no longer moves the represented state.
    Resolution,
    /// A callback or arithmetic failed.
    Error(ConversionError),
}

impl From<ConversionError> for Failure {
    fn from(value: ConversionError) -> Self {
        Self::Error(value)
    }
}

/// A(z − y) − B(y − p) = C f(t,z), where y and p are past states.
pub(super) struct Equation {
    /// Positive leading coefficient.
    a: Decimal,
    /// History coefficient, zero for backward Euler.
    b: Decimal,
    /// Signed derivative coefficient.
    c: Decimal,
}

impl Equation {
    /// Backward Euler uses no history.
    pub(super) fn euler(h: &Decimal) -> Self {
        Self {
            a: Decimal::ONE,
            b: Decimal::ZERO,
            c: h.clone(),
        }
    }

    /// Exact coefficients from the current width h and the previous k.
    pub(super) fn bdf(h: &Decimal, k: &Decimal) -> Result<Self, ConversionError> {
        let mut cx = Context::UNLIMITED;
        let twice = cx.add(k, k);
        check_exact(&cx)?;
        if h.is_sign_negative() != k.is_sign_negative() || h.abs() > twice.abs() {
            return Err(ConversionError::Range);
        }
        let sum = cx.add(h, k);
        let p = cx.add(&sum, h);
        check_exact(&cx)?;
        let a_max = (k.precision() as u64).saturating_add(p.precision() as u64);
        let b_max = (h.precision() as u64).saturating_mul(2);
        let c_max = (h.precision() as u64)
            .saturating_add(k.precision() as u64)
            .saturating_add(sum.precision() as u64);
        let peak = a_max.max(b_max).max(c_max);
        if a_max.saturating_sub(1) > Context::MAX_PRECISION as u64
            || b_max.saturating_sub(1) > Context::MAX_PRECISION as u64
            || c_max.saturating_sub(2) > Context::MAX_PRECISION as u64
            || !crate::coeff::fits(peak.saturating_mul(8))
        {
            return Err(ConversionError::Range);
        }
        let a = cx.mul(k, &p);
        let b = cx.mul(h, h);
        let hk = cx.mul(h, k);
        let c = cx.mul(&hk, &sum);
        check_exact(&cx)?;
        Ok(Self { a, b, c })
    }

    /// Negative residual of the represented data, accumulating all five
    /// products before conversion. Zero terms need no alignment work.
    fn rhs(
        &self,
        z: &Decimal,
        y: &Decimal,
        p: &Decimal,
        f: &Decimal,
    ) -> Result<Decimal, ConversionError> {
        let mut dot = DecimalDot::new();
        for (weight, value) in [
            (&self.a, y),
            (&self.a, &-z),
            (&self.b, y),
            (&self.b, &-p),
            (&self.c, f),
        ] {
            if !weight.is_zero() && !value.is_zero() {
                dot.add_product(weight, value)?;
            }
        }
        let mut cx = Context::UNLIMITED;
        let rhs = dot.finish_round(&mut cx);
        check_exact(&cx)?;
        Ok(rhs)
    }
}

/// Heap-backed joint callback and scratch workspace for Newton solves.
pub(super) struct Solver<'a, 'b> {
    /// Arithmetic for iterates and linear solves.
    pub(super) base: Context,
    /// Local tolerance scales.
    pub(super) options: &'a Options,
    /// Maximum corrections per implicit solve.
    pub(super) limit: u32,
    /// Joint derivative and Jacobian callback.
    pub(super) system: &'a mut stiff::System<'b>,
    /// Joint calls including failed trials.
    pub(super) calls: u32,
    /// Scratch vector for derivative, residual, and linear solve delta.
    pub(super) f: Vec<Decimal>,
    /// Scratch row-major Jacobian and Newton matrix.
    pub(super) matrix: Vec<Decimal>,
    /// Scratch vector for per-component convergence thresholds.
    pub(super) bounds: Vec<Decimal>,
}

impl Solver<'_, '_> {
    /// Re-evaluate at each proposed iterate before testing convergence.
    /// The final check also solves for a correction to detect a small
    /// residual hiding a large change near a singular Jacobian.
    pub(super) fn solve(
        &mut self,
        eq: &Equation,
        time: &Decimal,
        state: &[Decimal],
        previous: &[Decimal],
        point: &mut [Decimal],
    ) -> Result<(), Failure> {
        let n = state.len();
        point.clone_from_slice(state);
        // The inclusive range keeps the final check without computing
        // limit + 1, even for u32::MAX. Count actual calls separately.
        for count in 0..=self.limit {
            crate::ode::count_call(&mut self.calls)?;
            stiff::evaluate(
                self.base,
                time,
                point,
                self.system,
                &mut self.f,
                &mut self.matrix,
            )?;
            let mut cx = self.base;
            let mut up = self.base.with_rounding(Rounding::Ceiling);
            let mut down = self.base.with_rounding(Rounding::Floor);
            let mut small = true;
            let neg = -&eq.c;
            let samples = point.iter().zip(state).zip(previous);
            for ((rhs, bound), ((z, y), p)) in self.f.iter_mut().zip(&mut self.bounds).zip(samples)
            {
                *rhs = eq.rhs(z, y, p, rhs)?;
                let magnitude = if y.total_cmp_abs(z).is_gt() { y } else { z };
                let scale = down.fma(
                    &self.options.relative_tolerance,
                    &magnitude.abs(),
                    &self.options.absolute_tolerance,
                );
                *bound = down.div(&scale, &Decimal::from(16));
                small &= up.div(&rhs.abs(), &eq.a) <= *bound;
            }
            for (i, row) in self.matrix.chunks_exact_mut(n).enumerate() {
                for (j, x) in row.iter_mut().enumerate() {
                    let diagonal = if i == j { &eq.a } else { &Decimal::ZERO };
                    *x = cx.fma(&neg, x, diagonal);
                }
            }
            arithmetic(&up)?;
            arithmetic(&down)?;
            arithmetic(&cx)?;
            // Always take a first update unless this is already a root.
            small &= count > 0 || self.f.iter().all(Decimal::is_zero);
            let solved = nonlinear::pivoted(n, &mut self.matrix, &mut self.f, &mut cx)?;
            arithmetic(&cx)?;
            if !solved {
                return Err(Failure::Singular);
            }
            if small
                && self
                    .f
                    .iter()
                    .zip(&self.bounds)
                    .all(|(d, limit)| d.abs() <= *limit)
            {
                // Other coordinates can move even when an entire
                // component update is lost at the starting value.
                for ((z, y), d) in point.iter().zip(state).zip(&self.f) {
                    if z == y && !d.is_zero() && cx.add(z, d) == *z {
                        arithmetic(&cx)?;
                        return Err(Failure::Resolution);
                    }
                }
                arithmetic(&cx)?;
                return Ok(());
            }
            if count == self.limit {
                return Err(Failure::Exhausted);
            }
            let mut changed = false;
            for (z, d) in point.iter_mut().zip(&self.f) {
                if d.is_zero() {
                    continue;
                }
                let candidate = cx.add(z, d);
                changed |= candidate != *z;
                *z = candidate;
            }
            arithmetic(&cx)?;
            if !changed {
                return Err(Failure::Resolution);
            }
        }
        Err(Failure::Exhausted)
    }
}
