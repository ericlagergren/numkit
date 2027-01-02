//! Decimal assignments own the left operand. Use its promoted coefficient
//! directly and keep the borrowed operations for special values.

use super::{Context, Decimal, Large, RESIDUE, Small};
#[cfg(has_allocator_api)]
use crate::DecimalAllocator;
use crate::{Operand, coeff::Coeff, limbs};

/// Add with the operator's unlimited context.
pub(crate) fn add_assign<
    #[cfg(has_allocator_api)] A: DecimalAllocator,
    #[cfg(has_allocator_api)] B: DecimalAllocator,
>(
    x: &mut allocated!(A, Decimal),
    y: &allocated!(B, Decimal),
) {
    sum(x, y, false);
}

/// Subtract without changing the sign of a NaN.
pub(crate) fn sub_assign<
    #[cfg(has_allocator_api)] A: DecimalAllocator,
    #[cfg(has_allocator_api)] B: DecimalAllocator,
>(
    x: &mut allocated!(A, Decimal),
    y: &allocated!(B, Decimal),
) {
    sum(x, y, true);
}

/// A finite left operand is already the accumulator.
fn sum<
    #[cfg(has_allocator_api)] A: DecimalAllocator,
    #[cfg(has_allocator_api)] B: DecimalAllocator,
>(
    x: &mut allocated!(A, Decimal),
    y: &allocated!(B, Decimal),
    subtract: bool,
) {
    if x.is_finite() && y.is_finite() {
        let mut ctx = Context::UNLIMITED;
        ctx.accumulate_in(x, y.decimal_ref(&mut [0; 5]), subtract);
    } else if subtract {
        *x = &*x - y;
    } else {
        *x = &*x + y;
    }
}

/// Inline factors need at most 76 digits in the two-word kernel.
/// Away from the exponent limits the exact context has no work to do.
pub(crate) fn mul_assign<
    #[cfg(has_allocator_api)] A: DecimalAllocator,
    #[cfg(has_allocator_api)] B: DecimalAllocator,
>(
    x: &mut allocated!(A, Decimal),
    y: &allocated!(B, Decimal),
) {
    let mut ctx = Context::UNLIMITED;
    let exp = x.exp + y.exp;
    if let (Small(a), Small(b)) = (&x.coeff, &y.coeff)
        && x.is_finite()
        && y.is_finite()
        && (ctx.emin..=ctx.emax - 75).contains(&exp)
        && let Some(product) = Coeff::short_product(
            *a,
            *b,
            #[cfg(has_allocator_api)]
            &x.alloc,
        )
    {
        x.coeff = product;
        x.neg ^= y.neg;
        x.exp = exp;
    } else if x.is_finite()
        && y.is_finite()
        && !y.is_zero()
        && let Large(a) = &mut x.coeff
    {
        Coeff::product_owned(a, y.coeff.words(&mut [0; 3]));
        x.neg ^= y.neg;
        x.exp = exp;
        ctx.finish_finite(x, false);
    } else {
        *x = &*x * y;
    }
}

/// Divide a scaled inline coefficient by a two-limb divisor when the
/// quotient fits one word. The normalized dividend fits three limbs and
/// its upper two are strictly less than the normalized divisor.
#[inline]
pub(in crate::decimal) const fn short_quotient(a: u128, b: u128, scale: u64) -> limbs::Quotient<2> {
    let ([lo, mid], hi) = limbs::scale(limbs::unpair(a), scale, 0);
    let shift = b.leading_zeros();
    let d = b << shift;
    // b exceeds u64::MAX, so the shift is less than one limb.
    let top = (limbs::pair([mid, hi]) << shift) | (((lo as u128) << shift) >> 64);
    let (q, rem) = limbs::three_by_two(top, lo << shift, d, limbs::inverse_pair(d));
    limbs::Quotient {
        quotient: [q, 0],
        rem: limbs::unpair(rem),
        divisor: limbs::unpair(d),
        shift,
    }
}

/// Reuse a promoted dividend for the remainder. For inline operands of
/// similar width, one division supplies both the guard digits and sticky bit.
pub(crate) fn div_assign<
    #[cfg(has_allocator_api)] A: DecimalAllocator,
    #[cfg(has_allocator_api)] B: DecimalAllocator,
>(
    x: &mut allocated!(A, Decimal),
    y: &allocated!(B, Decimal),
) {
    const _: () = assert!(Context::DEFAULT.p + 2 <= 19);
    let mut ctx = Context::DEFAULT;
    if !x.is_finite() || !y.is_finite() || y.is_zero() || x.is_zero() {
        *x = &*x / y;
        return;
    }
    let shift = ctx.p as i64 + 1 + y.precision() as i64 - x.precision() as i64;
    let (mut q, sticky) = if let Large(a) = &mut x.coeff {
        Coeff::quotient_owned(a, y.coeff.words(&mut [0; 3]), shift)
    } else if let (Small(a), Small(b)) = (&x.coeff, &y.coeff)
        && *b > u64::MAX as u128
        && shift >= 0
        && let Some(&scale) = limbs::TEN.get(shift as usize)
    {
        let z = short_quotient(*a, *b, scale);
        (limbs::pair(z.quotient), !limbs::is_zero(&z.rem))
    } else {
        *x = &*x / y;
        return;
    };
    let mut exp = x.exp - y.exp - shift;
    if !sticky && shift > 0 {
        while exp < x.exp - y.exp && q.is_multiple_of(10) {
            q /= 10;
            exp += 1;
        }
    }
    x.coeff = Small(q);
    x.neg ^= y.neg;
    x.exp = exp;
    ctx.finish_finite(x, sticky);
}

/// Preserve the sign and preferred exponent of the truncating remainder.
/// The general path handles very distant operands without expanding them.
pub(crate) fn rem_assign<
    #[cfg(has_allocator_api)] A: DecimalAllocator,
    #[cfg(has_allocator_api)] B: DecimalAllocator,
>(
    x: &mut allocated!(A, Decimal),
    y: &allocated!(B, Decimal),
) {
    let mut ctx = Context::UNLIMITED;
    let gap = x.exp - y.exp;
    let delta = x.adjusted() - y.adjusted();
    if x.is_finite()
        && y.is_finite()
        && !y.is_zero()
        && gap < RESIDUE
        && delta < ctx.p as i64
        && let Large(a) = &mut x.coeff
    {
        if gap > 0 || delta >= 0 {
            x.coeff = Coeff::remainder_owned(a, y.coeff.words(&mut [0; 3]), gap);
        }
        x.exp = x.exp.min(y.exp);
        ctx.finish_finite(x, false);
    } else {
        *x = &*x % y;
    }
}

#[cfg(test)]
mod tests {
    use super::{Decimal, Large};
    use crate::BigUint;

    fn pointer(x: &Decimal) -> Option<*const u64> {
        match &x.coeff {
            Large(a) => Some(a.as_ptr()),
            _ => None,
        }
    }

    #[test]
    fn stable_allocation() {
        let n = BigUint::from(10u8).pow(99);
        let mut x = Decimal::from(&n * 3u8);
        let ptr = pointer(&x);
        assert!(ptr.is_some());
        let y = Decimal::from(&n * 8u8);
        x -= &y;
        assert_eq!(pointer(&x), ptr);
        x += y;
        assert_eq!(pointer(&x), ptr);
        x *= Decimal::from(2);
        assert_eq!(pointer(&x), ptr);
        x %= Decimal::from(&n * 4u8);
        assert_eq!(pointer(&x), ptr);
        assert_eq!(x, Decimal::from(n * 2u8));
        x /= Decimal::from(3);
        assert!(pointer(&x).is_none());
    }
}
