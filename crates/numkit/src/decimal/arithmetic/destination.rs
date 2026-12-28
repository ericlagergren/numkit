//! Arithmetic with a caller-owned result.

#[cfg(has_allocator_api)]
mod allocated;

use super::{Context, Decimal, DecimalOperand, Large, RESIDUE, Rounding, Small};
#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, DecimalAllocator};
use crate::{Scratch, coeff::Destination};

/// Keep the optimized ordinary kernels for ordinary operands. Otherwise
/// borrow the digits and pass the original destination to the kernel.
macro_rules! store {
    ($out:ident, [$($arg:ident),+], $direct:expr, $ordinary:expr) => {{
        #[cfg(has_allocator_api)]
        if let Some(global) = DecimalAllocator::global_mut($out)
            $(&& $arg.decimal_allocator().is_none())+
        {
            store_global(global, $ordinary);
        } else {
            // A bounded 256-bit operand needs at most five decimal words.
            $(
                let mut $arg = ($arg, [0; 5]);
                let $arg = $arg.0.decimal_ref(&mut $arg.1);
            )+
            $direct;
        }
        #[cfg(not(has_allocator_api))]
        store_global($out, $ordinary);
        &*$out
    }};
}

/// Transfer a compatible buffer to the result, preserving its capacity.
fn store_global(out: &mut Decimal, f: impl FnOnce(&mut Destination) -> Decimal) {
    let mut work = Destination::default();
    if let Large(words) = core::mem::take(out).coeff {
        work.words = words;
    }
    *out = f(&mut work);
}

impl Context {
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
    pub fn add_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a allocated!(D, Decimal) {
        store!(out, [x, y], self.sum_in(out, x, y, false), |work| {
            self.sum_into(work, &x.as_decimal(), &y.as_decimal(), false)
        })
    }

    /// Like [`Self::sub`], reusing the destination as in [`Self::add_into`].
    pub fn sub_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a allocated!(D, Decimal) {
        store!(out, [x, y], self.sum_in(out, x, y, true), |work| {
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
    /// Use [`Self::mul_into_with_scratch`] to reuse temporary storage across calls.
    pub fn mul_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a allocated!(D, Decimal) {
        #[cfg(has_allocator_api)]
        let mut scratch = Scratch::new_in(out.allocator().clone());
        #[cfg(not(has_allocator_api))]
        let mut scratch = Scratch::new();
        self.mul_into_with_scratch(out, x, y, &mut scratch)
    }

    /// Like [`Self::fma`], accumulating into the exact product before
    /// the single rounding step.
    /// Use [`Self::fma_into_with_scratch`] to reuse temporary storage across calls.
    pub fn fma_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
        z: &impl DecimalOperand,
    ) -> &'a allocated!(D, Decimal) {
        #[cfg(has_allocator_api)]
        let mut scratch = Scratch::new_in(out.allocator().clone());
        #[cfg(not(has_allocator_api))]
        let mut scratch = Scratch::new();
        self.fma_into_with_scratch(out, x, y, z, &mut scratch)
    }

    /// Like [`Self::div`], reusing the destination as in [`Self::add_into`].
    /// Use [`Self::div_into_with_scratch`] to reuse temporary storage across calls.
    pub fn div_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a allocated!(D, Decimal) {
        #[cfg(has_allocator_api)]
        let mut scratch = Scratch::new_in(out.allocator().clone());
        #[cfg(not(has_allocator_api))]
        let mut scratch = Scratch::new();
        self.div_into_with_scratch(out, x, y, &mut scratch)
    }

    /// Like [`Self::rem`], reusing the destination as in [`Self::add_into`].
    /// Use [`Self::rem_into_with_scratch`] to reuse temporary storage across calls.
    pub fn rem_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
    ) -> &'a allocated!(D, Decimal) {
        #[cfg(has_allocator_api)]
        let mut scratch = Scratch::new_in(out.allocator().clone());
        #[cfg(not(has_allocator_api))]
        let mut scratch = Scratch::new();
        self.rem_into_with_scratch(out, x, y, &mut scratch)
    }

    /// Like [`Self::round`], reusing the destination as in [`Self::add_into`].
    pub fn round_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl DecimalOperand,
    ) -> &'a allocated!(D, Decimal) {
        store!(out, [x], self.round_in(out, x), |work| {
            let x = &*x.as_decimal();
            if !x.is_finite() {
                return self.round(x);
            }
            let q = work.copy(&x.coeff);
            self.finish_into(Decimal::raw(x.neg, q, x.exp), false)
        })
    }

    /// Like [`Self::mul_into`], reusing temporary buffers in [`Scratch`].
    pub fn mul_into_with_scratch<
        'a,
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
        scratch: &mut allocated!(A, Scratch),
    ) -> &'a allocated!(D, Decimal) {
        store!(
            out,
            [x, y],
            self.product_in(out, x, y, None, scratch),
            |work| {
                let (x, y) = (&*x.as_decimal(), &*y.as_decimal());
                if !x.is_finite()
                || !y.is_finite()
                || Self::inline_product(x, y)
                // The short binary product kernel returns an inline result.
                || (self.p <= 38 && matches!((&x.coeff, &y.coeff), (Small(_), Small(_))))
                || x.is_zero()
                || y.is_zero()
                {
                    return self.multiply(x, y);
                }
                let q = work.product(scratch, &x.coeff, &y.coeff);
                self.finish_into(Decimal::raw(x.neg ^ y.neg, q, x.exp + y.exp), false)
            }
        )
    }

    /// Like [`Self::fma_into`], reusing temporary buffers in [`Scratch`].
    pub fn fma_into_with_scratch<
        'a,
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
        z: &impl DecimalOperand,
        scratch: &mut allocated!(A, Scratch),
    ) -> &'a allocated!(D, Decimal) {
        store!(
            out,
            [x, y, z],
            self.product_in(out, x, y, Some(z), scratch),
            |work| {
                let (x, y, z) = (&*x.as_decimal(), &*y.as_decimal(), &*z.as_decimal());
                let exp = x.exp + y.exp;
                let gap = exp - z.exp;
                if !x.is_finite()
                    || !y.is_finite()
                    || !z.is_finite()
                    || (self.p <= 38
                        && matches!(
                            (&x.coeff, &y.coeff, &z.coeff),
                            (Small(_), Small(_), Small(_))
                        ))
                    || gap.unsigned_abs() > self.p as u64 + 1
                {
                    return self.fused(x, y, z);
                }
                let sign = x.neg ^ y.neg;
                if Self::inline_product(x, y) || x.is_zero() || y.is_zero() {
                    let product = self.product(x, y);
                    return self.sum_into(work, &product, z, false);
                }
                let (coeff, reversed) =
                    work.fused(scratch, &x.coeff, &y.coeff, &z.coeff, gap, sign != z.neg);
                let neg = if coeff == Small(0) {
                    self.rounding == Rounding::Floor
                } else {
                    sign ^ reversed
                };
                self.finish_into(Decimal::raw(neg, coeff, exp.min(z.exp)), false)
            }
        )
    }

    /// Like [`Self::div_into`], reusing temporary buffers in [`Scratch`].
    pub fn div_into_with_scratch<
        'a,
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
        scratch: &mut allocated!(A, Scratch),
    ) -> &'a allocated!(D, Decimal) {
        store!(out, [x, y], self.division_in(out, x, y, scratch), |work| {
            let (x, y) = (&*x.as_decimal(), &*y.as_decimal());
            if self.exact
                || !x.is_finite()
                || !y.is_finite()
                || x.is_zero()
                || y.is_zero()
                || self.few_blocks(x, y)
            {
                return self.divide(x, y);
            }
            let mut exp = x.exp - y.exp;
            let neg = x.neg ^ y.neg;
            if y.coeff == Small(1) {
                let q = work.copy(&x.coeff);
                return self.finish_into(Decimal::raw(neg, q, exp), false);
            }
            // Preserve cheap terminating quotients in wide contexts.
            if self.p > x.precision() + y.precision() {
                if let Some(q) = Self::simple_quotient(x, y) {
                    return self.finish(q, false);
                }
                // Reuse the exact-quotient probe before scaling a large dividend.
                if matches!(y.coeff, Large(_)) && self.p >= 128 && x.coeff >= y.coeff {
                    return self.divide(x, y);
                }
            }
            let shift = self.p as i64 + 1 + y.precision() as i64 - x.precision() as i64;
            let (q, sticky, removed) = work.quotient(scratch, &x.coeff, &y.coeff, shift);
            exp += removed as i64 - shift;
            self.finish_into(Decimal::raw(neg, q, exp), sticky)
        })
    }

    /// Like [`Self::rem_into`], reusing temporary buffers in [`Scratch`].
    pub fn rem_into_with_scratch<
        'a,
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
        scratch: &mut allocated!(A, Scratch),
    ) -> &'a allocated!(D, Decimal) {
        store!(out, [x, y], self.remainder_in(out, x, y, scratch), |work| {
            let (x, y) = (&*x.as_decimal(), &*y.as_decimal());
            let gap = x.exp - y.exp;
            let delta = x.adjusted() - y.adjusted();
            if !x.is_finite()
                || !y.is_finite()
                || x.is_zero()
                || y.is_zero()
                || gap >= RESIDUE
                || delta >= self.p as i64
                || (matches!((&x.coeff, &y.coeff), (Small(_), Small(_))) && gap == 0)
            {
                return self.remainder(x, y, false);
            }
            let r = if delta < 0 && gap <= 0 {
                work.copy(&x.coeff)
            } else {
                work.remainder(scratch, &x.coeff, &y.coeff, gap)
            };
            self.finish_into(Decimal::raw(x.neg, r, x.exp.min(y.exp)), false)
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
