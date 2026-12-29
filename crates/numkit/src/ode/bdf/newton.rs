//! Newton solves for one backward Euler or variable-step BDF2 equation.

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
        // h and k have at most 4,096 digits each. Bound the sums too,
        // since their exact values can have widely separated exponents.
        let mut cx = Context::new(4 * Options::MAX_DIGITS).map_err(|_| ConversionError::Range)?;
        let twice = cx.add(k, k);
        if h.is_sign_negative() != k.is_sign_negative() || h.abs() > twice.abs() {
            return Err(ConversionError::Range);
        }
        let sum = cx.add(h, k);
        let p = cx.add(&sum, h);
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
        let mut dot = DecimalDot::with_limits(5 * Options::MAX_DIGITS, 5)?;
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

/// Bounded joint callback and its work count.
pub(super) struct Solver<'a, 'b, const N: usize> {
    /// Arithmetic for iterates and linear solves.
    pub(super) base: Context,
    /// Local tolerance scales.
    pub(super) options: &'a Options,
    /// Maximum corrections per implicit solve.
    pub(super) limit: u32,
    /// Joint derivative and Jacobian callback.
    pub(super) system: &'a mut stiff::System<'b, N>,
    /// Joint calls including failed trials.
    pub(super) calls: u32,
}

impl<const N: usize> Solver<'_, '_, N> {
    /// Re-evaluate at each proposed iterate before testing convergence.
    /// The final check also solves for a correction to detect a small
    /// residual hiding a large change near a singular Jacobian.
    pub(super) fn solve(
        &mut self,
        eq: &Equation,
        time: &Decimal,
        state: &[Decimal; N],
        previous: &[Decimal; N],
    ) -> Result<[Decimal; N], Failure> {
        let mut point = state.clone();
        // The inclusive range keeps the final check without computing
        // limit + 1, even for u32::MAX. Count actual calls separately.
        for count in 0..=self.limit {
            let mut f = [const { Decimal::NAN }; N];
            let mut matrix = [const { [const { Decimal::NAN }; N] }; N];
            crate::ode::count_call(&mut self.calls)?;
            stiff::evaluate(self.base, time, &point, self.system, &mut f, &mut matrix)?;
            let mut cx = self.base;
            let mut up = self.base.with_rounding(Rounding::Ceiling);
            let mut down = self.base.with_rounding(Rounding::Floor);
            let mut bounds = [const { Decimal::ZERO }; N];
            let mut small = true;
            let neg = -&eq.c;
            let samples = point.iter().zip(state).zip(previous);
            for ((rhs, bound), ((z, y), p)) in f.iter_mut().zip(&mut bounds).zip(samples) {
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
            for (i, row) in matrix.iter_mut().enumerate() {
                for (j, x) in row.iter_mut().enumerate() {
                    let diagonal = if i == j { &eq.a } else { &Decimal::ZERO };
                    *x = cx.fma(&neg, x, diagonal);
                }
            }
            arithmetic(&up)?;
            arithmetic(&down)?;
            arithmetic(&cx)?;
            // Always take a first update unless this is already a root.
            small &= count > 0 || f.iter().all(Decimal::is_zero);
            let delta = nonlinear::pivoted(&mut matrix, f, &mut cx)?;
            arithmetic(&cx)?;
            let delta = delta.ok_or(Failure::Singular)?;
            if small
                && delta
                    .iter()
                    .zip(&bounds)
                    .all(|(d, limit)| d.abs() <= *limit)
            {
                // Other coordinates can move even when an entire
                // component update is lost at the starting value.
                for ((z, y), d) in point.iter().zip(state).zip(&delta) {
                    if z == y && !d.is_zero() && cx.add(z, d) == *z {
                        arithmetic(&cx)?;
                        return Err(Failure::Resolution);
                    }
                }
                arithmetic(&cx)?;
                return Ok(point);
            }
            if count == self.limit {
                return Err(Failure::Exhausted);
            }
            let mut changed = false;
            for (z, d) in point.iter_mut().zip(delta) {
                if d.is_zero() {
                    continue;
                }
                let candidate = cx.add(z, &d);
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
