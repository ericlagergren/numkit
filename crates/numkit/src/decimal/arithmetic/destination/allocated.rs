//! Arithmetic over borrowed decimal limbs. The result and scratch allocators
//! are independent of each other and of the lifetimes of all operands.

use alloc::vec::Vec;

#[cfg(has_allocator_api)]
use super::{Allocator, DecimalAllocator};
use super::{Context, Decimal, Large, Rounding, Scratch, Small};
use crate::{Coeff, Kind, Status, traits::number::DecimalRef};

impl DecimalRef<'_> {
    /// Count significant digits of a canonical magnitude.
    const fn digits(self) -> i64 {
        match self.limbs {
            [low @ .., high] if *high != 0 => (19 * low.len() + high.ilog10() as usize + 1) as i64,
            _ => 1,
        }
    }

    /// Infinities also have an empty magnitude, but are never zero.
    fn zero(self) -> bool {
        self.kind == Kind::Finite && self.small == Some(0)
    }
}

impl<#[cfg(has_allocator_api)] D: DecimalAllocator> allocated!(D, Decimal) {
    /// Keep the old vector while replacing the magnitude.
    fn result_words(&mut self) -> allocated!(D, Vec, u64) {
        match core::mem::replace(&mut self.coeff, Small(0)) {
            Large(mut words) => {
                words.clear();
                words
            }
            Small(_) => vec_in!(0, self.alloc.clone()),
        }
    }

    /// Reuse the destination for a borrowed operand or diagnostic payload.
    fn set_magnitude(&mut self, x: DecimalRef<'_>) {
        self.coeff = if let Some(n) = x.small {
            Small(n)
        } else {
            let mut words = self.result_words();
            words.extend_from_slice(x.limbs);
            Large(words)
        };
    }

    /// Set a special result without changing the stored allocator.
    fn special(&mut self, kind: Kind, neg: bool) {
        self.coeff = Small(0);
        self.kind = kind;
        self.neg = neg;
        self.exp = 0;
    }
}

impl Context {
    /// Signal invalid arithmetic and clear the previous coefficient.
    fn invalid_in<#[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &mut allocated!(D, Decimal),
    ) {
        self.flags |= Status::INVALID_OPERATION;
        out.special(Kind::Quiet, false);
    }

    /// Preserve the first signaling diagnostic, or else the first quiet one.
    fn nan_in<#[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &mut allocated!(D, Decimal),
        args: &[DecimalRef<'_>],
    ) -> bool {
        let Some(x) = args
            .iter()
            .find(|x| x.kind == Kind::Signaling)
            .or_else(|| args.iter().find(|x| x.kind == Kind::Quiet))
        else {
            return false;
        };
        if x.kind == Kind::Signaling {
            self.flags |= Status::INVALID_OPERATION;
        }
        out.kind = Kind::Quiet;
        out.exp = 0;
        out.neg = x.neg;
        let keep = self.p - usize::from(self.clamp);
        if x.digits() <= keep as i64 {
            out.set_magnitude(*x);
        } else {
            let mut words = out.result_words();
            let (whole, tail) = x.limbs.split_at(keep / 19);
            words.extend_from_slice(whole);
            if let Some(&next) = tail.first()
                && !keep.is_multiple_of(19)
            {
                words.push(next % 10u64.pow((keep % 19) as u32));
            }
            out.coeff = Coeff::pack_reusing(&mut words);
        }
        true
    }

    /// Round the completed magnitude, including the discarded quotient tail.
    fn finish_in<#[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &mut allocated!(D, Decimal),
        neg: bool,
        exp: i64,
        sticky: bool,
    ) {
        out.kind = Kind::Finite;
        out.neg = neg;
        out.exp = exp;
        self.finish_finite(out, sticky);
    }

    /// Copy only the result buffer before rounding.
    #[cfg(has_allocator_api)]
    pub(super) fn round_in<D: DecimalAllocator>(
        &mut self,
        out: &mut Decimal<D>,
        x: DecimalRef<'_>,
    ) {
        if self.nan_in(out, &[x]) {
            return;
        }
        if x.kind == Kind::Infinite {
            return out.special(Kind::Infinite, x.neg);
        }
        out.set_magnitude(x);
        self.finish_in(out, x.neg, x.exp, false);
    }

    /// Add a borrowed operand to the exact value already in the result
    /// buffer. For distant exponents retain two guards and a sticky digit.
    fn accumulate_in<#[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &mut allocated!(D, Decimal),
        y: DecimalRef<'_>,
        subtract: bool,
    ) {
        let opposite = out.neg ^ y.neg ^ subtract;
        let mut exp = out.exp;
        let mut ye = y.exp;
        let mut b = y.limbs;
        let mut a = core::mem::replace(&mut out.coeff, Small(0));
        let mut small = y.small;
        if exp != ye {
            let guard = exp.min(exp + a.digits() as i64 - self.p as i64 - 2) - 1;
            let other = ye.min(ye + y.digits() - self.p as i64 - 2) - 1;
            if !matches!(a, Small(0)) && ye < guard && (y.zero() || ye + y.digits() <= guard) {
                small = Some(u128::from(!y.zero()));
                b = if y.zero() { &[0] } else { &[1] };
                ye = guard;
            } else if !y.zero()
                && exp < other
                && (matches!(a, Small(0)) || exp + a.digits() as i64 <= other)
            {
                a = Small(u128::from(!matches!(a, Small(0))));
                exp = other;
            }
            if self.exact && (exp != out.exp || ye != y.exp) {
                self.flags |= Status::INSUFFICIENT_STORAGE;
                return out.special(Kind::Quiet, false);
            }
        }
        let gap = exp - ye;
        let (q, reverse) = if let (Small(left), Some(right)) = (&a, small)
            && gap.unsigned_abs() <= 38
            && let Some(l) = left.checked_mul(10u128.pow(gap.max(0) as u32))
            && let Some(r) = right.checked_mul(10u128.pow((-gap).max(0) as u32))
            && let Some(n) = if opposite {
                Some(l.abs_diff(r))
            } else {
                l.checked_add(r)
            } {
            (Small(n), opposite && l < r)
        } else {
            let mut words = match a {
                Large(w) => w,
                Small(_) => {
                    let mut w = vec_in!(0, out.alloc.clone());
                    w.extend_from_slice(a.words(&mut [0; 3]));
                    w
                }
            };
            Coeff::combine_words(&mut words, b, gap, opposite)
        };
        let neg = if opposite && matches!(q, Small(0)) {
            self.rounding == Rounding::Floor
        } else {
            out.neg ^ reverse
        };
        out.coeff = q;
        self.finish_in(out, neg, exp.min(ye), false);
    }

    /// Add or subtract without constructing ordinary decimal operands.
    #[cfg(has_allocator_api)]
    pub(super) fn sum_in<D: DecimalAllocator>(
        &mut self,
        out: &mut Decimal<D>,
        x: DecimalRef<'_>,
        y: DecimalRef<'_>,
        subtract: bool,
    ) {
        if self.nan_in(out, &[x, y]) {
            return;
        }
        if x.kind == Kind::Infinite {
            if y.kind == Kind::Infinite && x.neg != (y.neg ^ subtract) {
                return self.invalid_in(out);
            }
            return out.special(Kind::Infinite, x.neg);
        }
        if y.kind == Kind::Infinite {
            return out.special(Kind::Infinite, y.neg ^ subtract);
        }
        out.neg = x.neg;
        out.exp = x.exp;
        out.set_magnitude(x);
        self.accumulate_in(out, y, subtract);
    }

    /// Form the full product before adding an optional third operand.
    pub(super) fn product_in<
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &mut allocated!(D, Decimal),
        x: DecimalRef<'_>,
        y: DecimalRef<'_>,
        z: Option<DecimalRef<'_>>,
        scratch: &mut allocated!(A, Scratch),
    ) {
        if (x.kind == Kind::Infinite && y.zero()) || (x.zero() && y.kind == Kind::Infinite) {
            return self.invalid_in(out);
        }
        if self.nan_in(out, &[x, y, z.unwrap_or(y)]) {
            return;
        }
        let neg = x.neg ^ y.neg;
        let exp = x.exp + y.exp;
        if x.kind == Kind::Infinite || y.kind == Kind::Infinite {
            if z.is_some_and(|v| v.kind == Kind::Infinite && v.neg != neg) {
                return self.invalid_in(out);
            }
            return out.special(Kind::Infinite, neg);
        }
        if let Some(v) = z
            && v.kind == Kind::Infinite
        {
            return out.special(Kind::Infinite, v.neg);
        }
        out.coeff = if x.zero() || y.zero() {
            Small(0)
        } else if let (Some(a), Some(b)) = (x.small, y.small)
            && let Some(n) = a.checked_mul(b)
        {
            Small(n)
        } else if z.is_none()
            && self.p <= 38
            && let (Some(a), Some(b)) = (x.small, y.small)
            && let Some(Decimal {
                coeff: Small(q),
                exp,
                ..
            }) = self.product_limbs(
                &Decimal::raw(x.neg, Small(a), x.exp),
                &Decimal::raw(y.neg, Small(b), y.exp),
            )
        {
            // The binary kernel has already rounded the product inline.
            out.kind = Kind::Finite;
            out.neg = neg;
            out.exp = exp;
            out.coeff = Small(q);
            return;
        } else if z.is_none() && self.p < 38 {
            let (q, drop, sticky) = scratch.short_product(x.limbs, y.limbs, self.p + 1);
            out.coeff = Small(q);
            return self.finish_in(out, neg, exp + drop as i64, sticky);
        } else {
            let mut words = out.result_words();
            scratch.write_mul(&mut words, x.limbs, y.limbs);
            Coeff::pack_reusing(&mut words)
        };
        if let Some(v) = z {
            out.neg = neg;
            out.exp = exp;
            self.accumulate_in(out, v, false);
        } else {
            self.finish_in(out, neg, exp, false);
        }
    }

    /// For a terminating ratio the reduced denominator contains only twos
    /// and fives. Fewer than four times its decimal length places suffice.
    #[cfg(has_allocator_api)]
    pub(super) fn division_in<D: DecimalAllocator, A: Allocator + Clone>(
        &mut self,
        out: &mut Decimal<D>,
        x: DecimalRef<'_>,
        y: DecimalRef<'_>,
        scratch: &mut Scratch<A>,
    ) {
        if self.nan_in(out, &[x, y]) {
            return;
        }
        let neg = x.neg ^ y.neg;
        if x.kind == Kind::Infinite {
            if y.kind == Kind::Infinite {
                return self.invalid_in(out);
            }
            return out.special(Kind::Infinite, neg);
        }
        if y.kind == Kind::Infinite {
            self.flags |= Status::CLAMPED;
            out.coeff = Small(0);
            return self.finish_in(out, neg, self.etiny(), false);
        }
        if y.zero() {
            if x.zero() {
                self.flags |= Status::DIVISION_UNDEFINED;
                return self.invalid_in(out);
            }
            self.flags |= Status::DIVISION_BY_ZERO;
            return out.special(Kind::Infinite, neg);
        }
        let exp = x.exp - y.exp;
        if x.zero() || y.small == Some(1) {
            out.set_magnitude(x);
            return self.finish_in(out, neg, exp, false);
        }
        if x.limbs == y.limbs {
            out.coeff = Small(1);
            return self.finish_in(out, neg, exp, false);
        }
        let shift = self.p as i64 + 1 + y.digits() - x.digits();
        let bound = 4 * y.digits();
        let mut words = out.result_words();
        let (a, b) = (x.limbs, y.limbs);
        if self.exact || shift > bound {
            let (q, sticky, removed) = scratch.write_quotient(&mut words, a, b, bound);
            if !sticky {
                // As in exact_ratio, check the place limit only after
                // establishing that the quotient terminates.
                let places = bound - removed as i64;
                if self.exact && places > crate::MAX_PRECISION as i64 {
                    self.flags |= Status::INSUFFICIENT_STORAGE;
                    return out.special(Kind::Quiet, false);
                }
                out.coeff = q;
                return self.finish_in(out, neg, exp - places, false);
            }
            if self.exact {
                return self.invalid_in(out);
            }
            if let Large(w) = q {
                words = w;
            }
        }
        let (q, sticky, removed) = scratch.write_quotient(&mut words, a, b, shift);
        out.coeff = q;
        self.finish_in(out, neg, exp - shift + removed as i64, sticky);
    }

    /// Compute a truncating remainder and check the integer quotient's width.
    #[cfg(has_allocator_api)]
    pub(super) fn remainder_in<D: DecimalAllocator, A: Allocator + Clone>(
        &mut self,
        out: &mut Decimal<D>,
        x: DecimalRef<'_>,
        y: DecimalRef<'_>,
        scratch: &mut Scratch<A>,
    ) {
        if self.nan_in(out, &[x, y]) {
            return;
        }
        if x.zero() && y.zero() {
            self.flags |= Status::DIVISION_UNDEFINED;
        }
        if x.kind == Kind::Infinite || y.zero() {
            return self.invalid_in(out);
        }
        if y.kind == Kind::Infinite {
            return self.round_in(out, x);
        }
        let gap = x.exp - y.exp;
        let delta = gap + x.digits() - y.digits();
        let exp = x.exp.min(y.exp);
        if x.zero() || (delta < 0 && gap <= 0) {
            out.set_magnitude(x);
            return self.finish_in(out, x.neg, exp, false);
        }
        if delta <= self.p as i64 {
            let mut words = out.result_words();
            let (r, digits) = scratch.write_remainder(&mut words, x.limbs, y.limbs, gap);
            if digits <= self.p {
                out.coeff = r;
                return self.finish_in(out, x.neg, exp, false);
            }
        }
        self.flags |= Status::DIVISION_IMPOSSIBLE;
        self.invalid_in(out);
    }
}
