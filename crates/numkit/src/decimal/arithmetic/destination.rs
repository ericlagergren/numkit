//! Arithmetic with a caller-owned result.

use core::ops::{Deref, DerefMut};

use super::{Context, Decimal, DecimalOperand, Large, RESIDUE, Rounding, Small};
#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};
use crate::{Workspace, coeff::Destination};

/// Lend the previous result's heap allocation to this operation.
fn store(out: &mut Decimal, f: impl FnOnce(&mut Destination) -> Decimal) -> &Decimal {
    let mut work = Destination::default();
    if let Large(words) = core::mem::take(out).coeff {
        work.words = words;
    }
    *out = f(&mut work);
    out
}

/// A borrowed context that reuses temporary storage for destination arithmetic.
/// Other operations are available through [`DerefMut`] and use the original context.
pub struct WorkspaceContext<'a, #[cfg(has_allocator_api)] A: Allocator = Global> {
    /// All status changes apply directly to this context.
    context: &'a mut Context,
    /// Scratch is separate from every destination.
    workspace: &'a mut allocated!(A, Workspace),
}

impl<#[cfg(has_allocator_api)] A: Allocator> core::fmt::Debug for allocated!(A, WorkspaceContext, '_) {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("WorkspaceContext")
            .field("context", self.context)
            .field("workspace", self.workspace)
            .finish()
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator> Deref for allocated!(A, WorkspaceContext, '_) {
    type Target = Context;
    fn deref(&self) -> &Context {
        self.context
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator> DerefMut for allocated!(A, WorkspaceContext, '_) {
    fn deref_mut(&mut self) -> &mut Context {
        self.context
    }
}

impl Context {
    /// Borrow temporary storage across destination operations. The returned
    /// decimals borrow only their destinations and can outlive both borrows.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Workspace};
    /// let mut ctx = Context::new(100)?;
    /// let mut work = Workspace::new();
    /// let mut out = Decimal::ZERO;
    /// let mut other = Decimal::ZERO;
    /// let mut cx = ctx.with_workspace(&mut work);
    /// let third = cx.div_into(&mut out, &Decimal::ONE, &Decimal::from(3));
    /// cx.mul_into(&mut other, third, &Decimal::from(3));
    /// assert!(other < Decimal::ONE);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub const fn with_workspace<'a, #[cfg(has_allocator_api)] A: Allocator + Clone>(
        &'a mut self,
        workspace: &'a mut allocated!(A, Workspace),
    ) -> allocated!(A, WorkspaceContext, 'a) {
        WorkspaceContext {
            context: self,
            workspace,
        }
    }

    /// Like [`Self::add`], storing the result in `out` and returning a
    /// reference to it. Reuses coefficient capacity where possible.
    /// An inline result releases the previous heap allocation. Temporary
    /// storage, growth and operand conversion may still allocate.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut ctx = Context::new(80)?;
    /// let mut out = Decimal::ZERO;
    /// let sum = ctx.add_into(&mut out, &Decimal::ONE, &Decimal::ONE);
    /// assert_eq!(sum, &Decimal::from(2));
    /// assert_eq!(out, Decimal::from(2));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn add_into<'a>(
        &mut self,
        out: &'a mut Decimal,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a Decimal {
        store(out, |work| {
            self.sum_into(work, &x.as_decimal(), &y.as_decimal(), false)
        })
    }

    /// Like [`Self::sub`], reusing the destination as in [`Self::add_into`].
    pub fn sub_into<'a>(
        &mut self,
        out: &'a mut Decimal,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a Decimal {
        store(out, |work| {
            self.sum_into(work, &x.as_decimal(), &y.as_decimal(), true)
        })
    }

    /// Choose the same short alignment as the returning operation. Beyond
    /// the precision window let the normal path bound any exponent gap.
    fn sum_into(
        &mut self,
        work: &mut Destination,
        x: &Decimal,
        y: &Decimal,
        subtract: bool,
    ) -> Decimal {
        let gap = x.exp - y.exp;
        if !x.is_finite() || !y.is_finite() || gap.unsigned_abs() > self.p as u64 + 1 {
            return self.sum(x, y, subtract);
        }
        let ys = y.neg ^ subtract;
        if gap != 0 {
            let (a, b, neg) = if gap > 0 { (x, y, x.neg) } else { (y, x, ys) };
            if let Some(z) = self.sum_at_precision(a, b, neg, x.neg != ys, &mut work.words) {
                return z;
            }
        }
        if let (Small(a), Small(b)) = (&x.coeff, &y.coeff)
            && (gap == 0 && (x.neg != ys || a.checked_add(*b).is_some())
                || gap != 0
                    && x.precision().max(y.precision()) + (gap.unsigned_abs() as usize) < 38)
        {
            return self.sum(x, y, subtract);
        }
        let (coeff, reversed) = work.sum(&x.coeff, &y.coeff, gap, x.neg != ys);
        let neg = if x.neg != ys && coeff == Small(0) {
            self.rounding == Rounding::Floor
        } else {
            x.neg ^ reversed
        };
        self.finish_into(Decimal::raw(neg, coeff, x.exp.min(y.exp)), false)
    }

    /// Like [`Self::mul`], reusing the destination as in [`Self::add_into`].
    pub fn mul_into<'a>(
        &mut self,
        out: &'a mut Decimal,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a Decimal {
        self.with_workspace(&mut Workspace::new())
            .mul_into(out, x, y)
    }

    /// Like [`Self::fma`], accumulating into the exact product before
    /// the single rounding step.
    pub fn fma_into<'a>(
        &mut self,
        out: &'a mut Decimal,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
        z: &impl DecimalOperand,
    ) -> &'a Decimal {
        self.with_workspace(&mut Workspace::new())
            .fma_into(out, x, y, z)
    }

    /// Like [`Self::div`], reusing the destination as in [`Self::add_into`].
    pub fn div_into<'a>(
        &mut self,
        out: &'a mut Decimal,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a Decimal {
        self.with_workspace(&mut Workspace::new())
            .div_into(out, x, y)
    }

    /// Like [`Self::rem`], reusing the destination as in [`Self::add_into`].
    pub fn rem_into<'a>(
        &mut self,
        out: &'a mut Decimal,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a Decimal {
        self.with_workspace(&mut Workspace::new())
            .rem_into(out, x, y)
    }

    /// Like [`Self::round`], reusing the destination as in [`Self::add_into`].
    pub fn round_into<'a>(&mut self, out: &'a mut Decimal, x: &Decimal) -> &'a Decimal {
        store(out, |work| {
            if !x.is_finite() {
                return self.round(x);
            }
            let q = work.copy(&x.coeff);
            self.finish_into(Decimal::raw(x.neg, q, x.exp), false)
        })
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, WorkspaceContext, '_) {
    /// Like [`Context::mul_into`], reusing workspace storage when needed.
    pub fn mul_into<'a>(
        &mut self,
        out: &'a mut Decimal,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a Decimal {
        let ctx = &mut *self.context;
        let workspace = &mut *self.workspace;
        store(out, |work| {
            let (x, y) = (&*x.as_decimal(), &*y.as_decimal());
            if !x.is_finite()
                || !y.is_finite()
                || Context::inline_product(x, y)
                // The short binary product kernel returns an inline result.
                || (ctx.p <= 38 && matches!((&x.coeff, &y.coeff), (Small(_), Small(_))))
                || x.is_zero()
                || y.is_zero()
            {
                return ctx.multiply(x, y);
            }
            let q = work.product(workspace, &x.coeff, &y.coeff);
            ctx.finish_into(Decimal::raw(x.neg ^ y.neg, q, x.exp + y.exp), false)
        })
    }

    /// Like [`Context::fma_into`], reusing workspace storage when needed.
    pub fn fma_into<'a>(
        &mut self,
        out: &'a mut Decimal,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
        z: &impl DecimalOperand,
    ) -> &'a Decimal {
        let ctx = &mut *self.context;
        let workspace = &mut *self.workspace;
        store(out, |work| {
            let (x, y, z) = (&*x.as_decimal(), &*y.as_decimal(), &*z.as_decimal());
            let exp = x.exp + y.exp;
            let gap = exp - z.exp;
            if !x.is_finite()
                || !y.is_finite()
                || !z.is_finite()
                || (ctx.p <= 38
                    && matches!(
                        (&x.coeff, &y.coeff, &z.coeff),
                        (Small(_), Small(_), Small(_))
                    ))
                || gap.unsigned_abs() > ctx.p as u64 + 1
            {
                return ctx.fused(x, y, z);
            }
            let sign = x.neg ^ y.neg;
            if Context::inline_product(x, y) || x.is_zero() || y.is_zero() {
                let product = ctx.product(x, y);
                return ctx.sum_into(work, &product, z, false);
            }
            let (coeff, reversed) =
                work.fused(workspace, &x.coeff, &y.coeff, &z.coeff, gap, sign != z.neg);
            let neg = if coeff == Small(0) {
                ctx.rounding == Rounding::Floor
            } else {
                sign ^ reversed
            };
            ctx.finish_into(Decimal::raw(neg, coeff, exp.min(z.exp)), false)
        })
    }

    /// Like [`Context::div_into`], reusing workspace storage when needed.
    pub fn div_into<'a>(
        &mut self,
        out: &'a mut Decimal,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a Decimal {
        let ctx = &mut *self.context;
        let workspace = &mut *self.workspace;
        store(out, |work| {
            let (x, y) = (&*x.as_decimal(), &*y.as_decimal());
            if ctx.exact
                || !x.is_finite()
                || !y.is_finite()
                || x.is_zero()
                || y.is_zero()
                || ctx.few_blocks(x, y)
            {
                return ctx.divide(x, y);
            }
            let mut exp = x.exp - y.exp;
            let neg = x.neg ^ y.neg;
            if y.coeff == Small(1) {
                let q = work.copy(&x.coeff);
                return ctx.finish_into(Decimal::raw(neg, q, exp), false);
            }
            // Preserve cheap terminating quotients in wide contexts.
            if ctx.p > x.precision() + y.precision() {
                if let Some(q) = Context::simple_quotient(x, y) {
                    return ctx.finish(q, false);
                }
                // Reuse the exact-quotient probe before scaling a large dividend.
                if matches!(y.coeff, Large(_)) && ctx.p >= 128 && x.coeff >= y.coeff {
                    return ctx.divide(x, y);
                }
            }
            let shift = ctx.p as i64 + 1 + y.precision() as i64 - x.precision() as i64;
            let (q, sticky, removed) = work.quotient(workspace, &x.coeff, &y.coeff, shift);
            exp += removed as i64 - shift;
            ctx.finish_into(Decimal::raw(neg, q, exp), sticky)
        })
    }

    /// Like [`Context::rem_into`], reusing workspace storage when needed.
    pub fn rem_into<'a>(
        &mut self,
        out: &'a mut Decimal,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a Decimal {
        let ctx = &mut *self.context;
        let workspace = &mut *self.workspace;
        store(out, |work| {
            let (x, y) = (&*x.as_decimal(), &*y.as_decimal());
            let gap = x.exp - y.exp;
            let delta = x.adjusted() - y.adjusted();
            if !x.is_finite()
                || !y.is_finite()
                || x.is_zero()
                || y.is_zero()
                || gap >= RESIDUE
                || delta >= ctx.p as i64
                || (matches!((&x.coeff, &y.coeff), (Small(_), Small(_))) && gap == 0)
            {
                return ctx.remainder(x, y, false);
            }
            let r = if delta < 0 && gap <= 0 {
                work.copy(&x.coeff)
            } else {
                work.remainder(workspace, &x.coeff, &y.coeff, gap)
            };
            ctx.finish_into(Decimal::raw(x.neg, r, x.exp.min(y.exp)), false)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::{Context, Decimal, Large};
    use crate::BigUint;

    fn address(x: &Decimal) -> Option<*const u64> {
        match &x.coeff {
            Large(a) => Some(a.as_ptr()),
            _ => None,
        }
    }

    #[test]
    fn exact_large_ratio_in_wide_context() {
        let x = Decimal::from(BigUint::from(10u8).pow(39));
        let mut ctx = Context::new(4096).unwrap_or_default();
        let mut out = Decimal::ZERO;
        assert_eq!(ctx.div_into(&mut out, &x, &x), &Decimal::ONE);
        assert!(ctx.status().is_empty());
    }

    #[test]
    fn reuse_large_coefficient_across_rounding() {
        let x = Decimal::from(BigUint::from(10u8).pow(99) + 7u8);
        let mut ctx = Context::new(100).unwrap_or_default();
        let mut out = Decimal::ZERO;
        let original = address(ctx.mul_into(&mut out, &x, &x));
        assert!(original.is_some());
        assert_eq!(address(ctx.add_into(&mut out, &x, &x)), original);
        assert_eq!(
            address(ctx.div_into(&mut out, &x, &Decimal::from(3))),
            original
        );
        assert_eq!(address(ctx.round_into(&mut out, &x)), original);
        assert_eq!(ctx.sub_into(&mut out, &x, &x), &Decimal::ZERO);
        assert_eq!(address(&out), None);
        assert_eq!(ctx.add_into(&mut out, &x, &x), &ctx.add(&x, &x));
    }
}
