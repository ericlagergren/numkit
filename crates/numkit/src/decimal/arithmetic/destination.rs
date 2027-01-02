//! Arithmetic with a caller-owned result.

/// Whether an operand uses the arbitrary-precision binary representation.
#[cfg(feature = "apb")]
fn is_binary(x: &impl Operand) -> bool {
    x.as_binary().is_some()
}

/// Whether an operand uses the arbitrary-precision binary representation.
#[cfg(not(feature = "apb"))]
const fn is_binary(x: &impl Operand) -> bool {
    let _ = x;
    false
}

mod allocated;
mod fma_retry;

use super::{Context, Decimal, Large, Operand, Rounding, Small};
use crate::Scratch;
#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, DecimalAllocator};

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
        x: &impl Operand,
        y: &impl Operand,
    ) -> &'a allocated!(D, Decimal) {
        if let (Some(a), Some(b)) = (x.inline_decimal(), y.inline_decimal())
            && let Some(result) = self.short_sum(&a, &b, false)
        {
            out.set_inline(result);
            return out;
        }
        let x_owned;
        let mut x_buf = [0; 5];
        let y_owned;
        let mut y_buf = [0; 5];
        self.sum_in(
            out,
            if is_binary(x) {
                x_owned = x.as_decimal();
                x_owned.decimal_ref(&mut x_buf)
            } else {
                x.decimal_ref(&mut x_buf)
            },
            if is_binary(y) {
                y_owned = y.as_decimal();
                y_owned.decimal_ref(&mut y_buf)
            } else {
                y.decimal_ref(&mut y_buf)
            },
            false,
        );
        out
    }

    /// Like [`Self::sub`], reusing the destination as in [`Self::add_into`].
    pub fn sub_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl Operand,
        y: &impl Operand,
    ) -> &'a allocated!(D, Decimal) {
        if let (Some(a), Some(b)) = (x.inline_decimal(), y.inline_decimal())
            && let Some(result) = self.short_sum(&a, &b, true)
        {
            out.set_inline(result);
            return out;
        }
        let x_owned;
        let mut x_buf = [0; 5];
        let y_owned;
        let mut y_buf = [0; 5];
        self.sum_in(
            out,
            if is_binary(x) {
                x_owned = x.as_decimal();
                x_owned.decimal_ref(&mut x_buf)
            } else {
                x.decimal_ref(&mut x_buf)
            },
            if is_binary(y) {
                y_owned = y.as_decimal();
                y_owned.decimal_ref(&mut y_buf)
            } else {
                y.decimal_ref(&mut y_buf)
            },
            true,
        );
        out
    }

    /// Like [`Self::mul`], reusing the destination as in [`Self::add_into`].
    /// Use [`Self::mul_into_with_scratch`] to reuse temporary storage across calls.
    pub fn mul_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl Operand,
        y: &impl Operand,
    ) -> &'a allocated!(D, Decimal) {
        #[cfg(has_allocator_api)]
        let mut scratch = Scratch::new_in(out.allocator().clone()).transient();
        #[cfg(not(has_allocator_api))]
        let mut scratch = Scratch::new().transient();
        self.mul_into_with_scratch(out, x, y, &mut scratch)
    }

    /// Like [`Self::fma`], accumulating into the exact product before
    /// the single rounding step.
    /// Use [`Self::fma_into_with_scratch`] to reuse temporary storage across calls.
    pub fn fma_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl Operand,
        y: &impl Operand,
        z: &impl Operand,
    ) -> &'a allocated!(D, Decimal) {
        #[cfg(has_allocator_api)]
        let mut scratch = Scratch::new_in(out.allocator().clone()).transient();
        #[cfg(not(has_allocator_api))]
        let mut scratch = Scratch::new().transient();
        self.fma_into_with_scratch(out, x, y, z, &mut scratch)
    }

    /// Like [`Self::div`], reusing the destination as in [`Self::add_into`].
    /// Use [`Self::div_into_with_scratch`] to reuse temporary storage across calls.
    pub fn div_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl Operand,
        y: &impl Operand,
    ) -> &'a allocated!(D, Decimal) {
        #[cfg(has_allocator_api)]
        let mut scratch = Scratch::new_in(out.allocator().clone()).transient();
        #[cfg(not(has_allocator_api))]
        let mut scratch = Scratch::new().transient();
        self.div_into_with_scratch(out, x, y, &mut scratch)
    }

    /// Like [`Self::rem`], reusing the destination as in [`Self::add_into`].
    /// Use [`Self::rem_into_with_scratch`] to reuse temporary storage across calls.
    pub fn rem_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl Operand,
        y: &impl Operand,
    ) -> &'a allocated!(D, Decimal) {
        #[cfg(has_allocator_api)]
        let mut scratch = Scratch::new_in(out.allocator().clone()).transient();
        #[cfg(not(has_allocator_api))]
        let mut scratch = Scratch::new().transient();
        self.rem_into_with_scratch(out, x, y, &mut scratch)
    }

    /// Like [`Self::round`], reusing the destination as in [`Self::add_into`].
    pub fn round_into<'a, #[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl Operand,
    ) -> &'a allocated!(D, Decimal) {
        let x_owned;
        let mut x_buf = [0; 5];
        self.round_in(
            out,
            if is_binary(x) {
                x_owned = x.as_decimal();
                x_owned.decimal_ref(&mut x_buf)
            } else {
                x.decimal_ref(&mut x_buf)
            },
        );
        out
    }

    /// Like [`Self::mul_into`], reusing temporary buffers in [`Scratch`].
    pub fn mul_into_with_scratch<
        'a,
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl Operand,
        y: &impl Operand,
        scratch: &mut allocated!(A, Scratch),
    ) -> &'a allocated!(D, Decimal) {
        // A wide product can write directly into a promoted destination.
        if (self.p <= 38 || !matches!(out.coeff, Large(_)))
            && let (Some(a), Some(b)) = (x.inline_decimal(), y.inline_decimal())
            && let Some(result) = self.short_product(&a, &b, None)
        {
            out.set_inline(result);
            return out;
        }
        let x_owned;
        let mut x_buf = [0; 5];
        let y_owned;
        let mut y_buf = [0; 5];
        self.product_in(
            out,
            if is_binary(x) {
                x_owned = x.as_decimal();
                x_owned.decimal_ref(&mut x_buf)
            } else {
                x.decimal_ref(&mut x_buf)
            },
            if is_binary(y) {
                y_owned = y.as_decimal();
                y_owned.decimal_ref(&mut y_buf)
            } else {
                y.decimal_ref(&mut y_buf)
            },
            None,
            scratch,
        );
        out
    }

    /// Like [`Self::fma_into`], reusing temporary buffers in [`Scratch`].
    pub fn fma_into_with_scratch<
        'a,
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl Operand,
        y: &impl Operand,
        z: &impl Operand,
        scratch: &mut allocated!(A, Scratch),
    ) -> &'a allocated!(D, Decimal) {
        if let (Some(a), Some(b), Some(c)) =
            (x.inline_decimal(), y.inline_decimal(), z.inline_decimal())
            && let Some(result) = self.short_product(&a, &b, Some(&c))
        {
            out.set_inline(result);
            return out;
        }
        let x_owned;
        let mut x_buf = [0; 5];
        let y_owned;
        let mut y_buf = [0; 5];
        let z_owned;
        let mut z_buf = [0; 5];
        self.fma_in(
            out,
            if is_binary(x) {
                x_owned = x.as_decimal();
                x_owned.decimal_ref(&mut x_buf)
            } else {
                x.decimal_ref(&mut x_buf)
            },
            if is_binary(y) {
                y_owned = y.as_decimal();
                y_owned.decimal_ref(&mut y_buf)
            } else {
                y.decimal_ref(&mut y_buf)
            },
            if is_binary(z) {
                z_owned = z.as_decimal();
                z_owned.decimal_ref(&mut z_buf)
            } else {
                z.decimal_ref(&mut z_buf)
            },
            scratch,
        );
        out
    }

    /// Like [`Self::div_into`], reusing temporary buffers in [`Scratch`].
    pub fn div_into_with_scratch<
        'a,
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl Operand,
        y: &impl Operand,
        scratch: &mut allocated!(A, Scratch),
    ) -> &'a allocated!(D, Decimal) {
        if let (Some(a), Some(b)) = (x.inline_decimal(), y.inline_decimal())
            && let Some(result) = self.short_quotient(&a, &b)
        {
            out.set_inline(result);
            return out;
        }
        let x_owned;
        let mut x_buf = [0; 5];
        let y_owned;
        let mut y_buf = [0; 5];
        self.division_in(
            out,
            if is_binary(x) {
                x_owned = x.as_decimal();
                x_owned.decimal_ref(&mut x_buf)
            } else {
                x.decimal_ref(&mut x_buf)
            },
            if is_binary(y) {
                y_owned = y.as_decimal();
                y_owned.decimal_ref(&mut y_buf)
            } else {
                y.decimal_ref(&mut y_buf)
            },
            scratch,
        );
        out
    }

    /// Like [`Self::rem_into`], reusing temporary buffers in [`Scratch`].
    pub fn rem_into_with_scratch<
        'a,
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &'a mut allocated!(D, Decimal),
        x: &impl Operand,
        y: &impl Operand,
        scratch: &mut allocated!(A, Scratch),
    ) -> &'a allocated!(D, Decimal) {
        let x_owned;
        let mut x_buf = [0; 5];
        let y_owned;
        let mut y_buf = [0; 5];
        self.remainder_in(
            out,
            if is_binary(x) {
                x_owned = x.as_decimal();
                x_owned.decimal_ref(&mut x_buf)
            } else {
                x.decimal_ref(&mut x_buf)
            },
            if is_binary(y) {
                y_owned = y.as_decimal();
                y_owned.decimal_ref(&mut y_buf)
            } else {
                y.decimal_ref(&mut y_buf)
            },
            scratch,
        );
        out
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
