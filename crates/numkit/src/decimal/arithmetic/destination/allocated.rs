//! Arithmetic over borrowed decimal limbs. The result and scratch allocators
//! are independent of each other and of the lifetimes of all operands.

use alloc::vec::Vec;

#[cfg(has_allocator_api)]
use super::{Allocator, DecimalAllocator};
use super::{Context, Decimal, Large, Rounding, Scratch, Small};
use crate::{Coeff, Kind, Operand, Status, traits::number::DecimalRef};

impl DecimalRef<'_> {
    /// Count significant digits of a canonical magnitude.
    const fn digits(self) -> i64 {
        match self.limbs {
            [low @ .., high] if *high != 0 => (19 * low.len() + high.ilog10() as usize + 1) as i64,
            _ => 1,
        }
    }

    /// Supply a finite operand to the fixed-width binary kernels.
    fn inline(self) -> Option<Decimal> {
        Some(Decimal::raw(self.neg, Small(self.small?), self.exp))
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

    /// A completed binary operation at up to 38 digits always fits inline.
    pub(super) fn set_inline(&mut self, x: Decimal) {
        if let Small(n) = x.coeff {
            self.coeff = Small(n);
        } else {
            self.set_magnitude(x.decimal_ref(&mut [0; 5]));
        }
        self.kind = x.kind;
        self.neg = x.neg;
        self.exp = x.exp;
    }

    /// Set a special result without changing the stored allocator.
    fn special(&mut self, kind: Kind, neg: bool) {
        self.coeff = Small(0);
        self.kind = kind;
        self.neg = neg;
        self.exp = 0;
    }
}

/// Finite inline operands need neither decimal limbs nor a result buffer
/// when the exact value fits u128 or the precision suits the binary kernels.
/// Every method returns `None`, with no flags changed, for all other cases.
impl Context {
    /// An exact coefficient below 10^p needs no rounding. Inside this
    /// conservative exponent range even a p-digit result fits, no result
    /// is subnormal and even a clamped context leaves the exponent alone.
    #[inline]
    fn finish_inline(&mut self, neg: bool, n: u128, exp: i64) -> Decimal {
        use crate::bounded::compact::POW10;
        let value = Decimal::raw(neg, Small(n), exp);
        let upper = self.emax - self.p as i64 + 1;
        if exp >= self.emin && exp <= upper {
            let Some(&limit) = POW10.get(self.p) else {
                return value;
            };
            if n < limit {
                return value;
            }
            // An inline sum commonly needs to discard just its carry digit.
            // Leave an extra exponent position for a rounding carry.
            if exp <= upper - 2 && !self.exact {
                return self.finish_inline_carry(value, n, limit);
            }
        }
        self.finish(value, false)
    }

    /// Round a single excess digit, with room in the exponent for a carry.
    /// Defer wider cuts to the general finishing path.
    #[inline(never)]
    fn finish_inline_carry(&mut self, value: Decimal, n: u128, limit: u128) -> Decimal {
        let q = n / 10;
        if q >= limit {
            return self.finish(value, false);
        }
        let r = n % 10;
        self.flags |= Status::ROUNDED;
        if r != 0 {
            self.flags |= Status::INEXACT;
        }
        // After division by ten, incrementing q cannot overflow u128.
        let q = crate::midpoint::round_parts(q, r, 10, value.neg, self.rounding).unwrap_or(q);
        let (q, shift) = if q == limit { (limit / 10, 2) } else { (q, 1) };
        Decimal::raw(value.neg, Small(q), value.exp + shift)
    }

    /// Add y, or -y when subtracting, with one rounding of the exact sum.
    #[inline]
    pub(in crate::decimal::arithmetic) fn short_sum(
        &mut self,
        x: &Decimal,
        y: &Decimal,
        subtract: bool,
    ) -> Option<Decimal> {
        let (&Small(mut a), &Small(mut b)) = (&x.coeff, &y.coeff) else {
            return None;
        };
        let ys = y.neg ^ subtract;
        if x.exp != y.exp {
            // Next to a full significand only a guard digit and a sticky bit
            // of the other operand matter, unless cancellation exposes more.
            let full = if x.exp > y.exp { x } else { y };
            if full.precision() == self.p {
                let (high, low, neg) = if x.exp > y.exp {
                    (a, b, x.neg)
                } else {
                    (b, a, ys)
                };
                let gap = usize::try_from(x.exp.abs_diff(y.exp)).ok()?;
                let scale = u128::from(*crate::limbs::TEN.get(gap - 1)?);
                let (n, sticky) = (low / scale, low % scale != 0);
                let high = high.checked_mul(10)?;
                let sum = if x.neg == ys {
                    high.checked_add(n)?
                } else {
                    high.checked_sub(n)?.checked_sub(sticky.into())?
                };
                if (sum.checked_ilog10()? as usize) < self.p {
                    return None;
                }
                return Some(self.finish(Decimal::raw(neg, Small(sum), full.exp - 1), sticky));
            }
            // Align the operand with the higher exponent.
            let high = if x.exp > y.exp { &mut a } else { &mut b };
            let scaled = usize::try_from(x.exp.abs_diff(y.exp))
                .ok()
                .and_then(|gap| crate::limbs::TEN.get(gap))
                .and_then(|&scale| high.checked_mul(scale.into()));
            let Some(n) = scaled else {
                return self.sum_limbs(x, y, ys);
            };
            *high = n;
        }
        let (neg, n) = if x.neg == ys {
            let Some(n) = a.checked_add(b) else {
                // At equal exponents use the caller's storage for a sum
                // that might need a promoted result.
                if x.exp == y.exp && self.p > 38 {
                    return None;
                }
                return self.sum_limbs(x, y, ys);
            };
            (ys, n)
        } else if a == b {
            (self.rounding == Rounding::Floor, 0)
        } else {
            (x.neg ^ (a < b), a.abs_diff(b))
        };
        Some(self.finish_inline(neg, n, x.exp.min(y.exp)))
    }

    /// Multiply once, before adding an optional third operand.
    #[inline]
    pub(in crate::decimal::arithmetic) fn short_product(
        &mut self,
        x: &Decimal,
        y: &Decimal,
        z: Option<&Decimal>,
    ) -> Option<Decimal> {
        let (Small(a), Small(b)) = (&x.coeff, &y.coeff) else {
            return None;
        };
        let Some(n) = a.checked_mul(*b) else {
            return match z {
                None => self.product_limbs(x, y),
                Some(z) => self.fused_limbs(x, y, z),
            };
        };
        let neg = x.neg ^ y.neg;
        let exp = x.exp + y.exp;
        match z {
            None => Some(self.finish_inline(neg, n, exp)),
            Some(z) => self.short_sum(&Decimal::raw(neg, Small(n), exp), z, false),
        }
    }

    /// Divide by a nonzero divisor too wide for quotient blocks.
    pub(in crate::decimal::arithmetic) fn short_quotient(
        &mut self,
        x: &Decimal,
        y: &Decimal,
    ) -> Option<Decimal> {
        if let Some(q) = self.quotient_pair(x, y) {
            return Some(q);
        }
        let Small(d) = y.coeff else {
            return None;
        };
        if d == 0 || (self.p <= 36 && d >> 96 == 0) {
            return None;
        }
        if let Some(q) = Self::simple_quotient(x, y) {
            return Some(self.finish(q, false));
        }
        self.quotient_limbs(x, y)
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
    pub(super) fn round_in<#[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &mut allocated!(D, Decimal),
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
    pub(in crate::decimal::arithmetic) fn accumulate_in<
        #[cfg(has_allocator_api)] D: DecimalAllocator,
    >(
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
        if self.exact {
            if matches!(a, Small(0)) {
                exp = exp.min(ye);
            }
            if y.zero() {
                ye = exp.min(ye);
            }
        } else if exp != ye {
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
            let combine = || {
                let mut words = match a {
                    Large(w) => w,
                    Small(_) => {
                        let mut buffer = [0; 3];
                        let seed = a.words(&mut buffer);
                        let mut w = vec_in!(0, out.alloc.clone());
                        w.try_reserve(seed.len()).ok()?;
                        w.extend_from_slice(seed);
                        w
                    }
                };
                Coeff::try_combine_words(&mut words, b, gap, opposite)
            };
            let Some(result) = combine() else {
                self.flags |= Status::INSUFFICIENT_STORAGE;
                return out.special(Kind::Quiet, false);
            };
            result
        };
        let neg = if opposite && matches!(q, Small(0)) {
            self.rounding == Rounding::Floor
        } else {
            out.neg ^ reverse
        };
        out.coeff = q;
        self.finish_in(out, neg, exp.min(ye), false);
    }

    /// Split off up to one word of fractional digits when the higher
    /// exponent fills the precision. Cancellation can bring the fraction
    /// back into range, so commit no flags until the width is known.
    fn sum_at_precision<#[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &mut allocated!(D, Decimal),
        a: DecimalRef<'_>,
        b: DecimalRef<'_>,
    ) -> Option<()> {
        let places = usize::try_from(a.exp - b.exp).ok()?;
        let divisor = *crate::limbs::TEN.get(places)?;
        if self.exact || a.zero() || a.exp < self.etiny() || a.exp + self.p as i64 > self.emax {
            return None;
        }
        let sub = a.neg != b.neg;
        let width = a.digits() as usize;
        if width != self.p || b.digits() > self.p as i64 {
            // A three-word alignment can still round to an inline result.
            let n = a.small?;
            if !(39..=57).contains(&(width + places)) || b.limbs.len() > 3 {
                return None;
            }
            let (q, reverse, drop, sticky) =
                Coeff::aligned_sum(b.limbs, n, places, sub, self.p, &mut out.result_words())?;
            out.coeff = q;
            self.finish_in(out, a.neg ^ reverse, b.exp + drop as i64, sticky);
            return Some(());
        }
        // The larger exponent guarantees that a retains its sign.
        let (mut q, r) = if let (Some(x), Some(y)) = (a.small, b.small) {
            let d = u128::from(divisor);
            let (n, r) = (y / d, y % d);
            if !sub {
                (Small(x.checked_add(n)?), r as u64)
            } else if r == 0 {
                (Small(x - n), 0)
            } else {
                (Small(x - n - 1), (d - r) as u64)
            }
        } else if sub {
            Coeff::shifted_sum::<true>(a.limbs, b.limbs, places, &mut out.result_words())
        } else {
            Coeff::shifted_sum::<false>(a.limbs, b.limbs, places, &mut out.result_words())
        };
        let digits = q.digits();
        if digits < self.p || matches!(q, Small(0)) {
            out.coeff = q;
            return None;
        }
        if digits == self.p {
            self.flags |= Status::ROUNDED;
            if r != 0 {
                self.flags |= Status::INEXACT;
                if self
                    .rounding
                    .increment(a.neg, q.last(), r.cmp(&(divisor / 2)))
                {
                    q.increment_in(
                        #[cfg(has_allocator_api)]
                        &out.alloc,
                    );
                }
            }
        }
        out.coeff = q;
        self.finish_in(out, a.neg, a.exp, digits > self.p && r != 0);
        Some(())
    }

    /// Add or subtract without constructing ordinary decimal operands.
    pub(super) fn sum_in<#[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &mut allocated!(D, Decimal),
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
        let mut y = y;
        y.neg ^= subtract;
        if x.exp == y.exp && x.limbs.len().max(y.limbs.len()) <= 3 {
            let opposite = x.neg != y.neg;
            let Some((q, reversed)) =
                Coeff::sum_stack_words(x.limbs, y.limbs, opposite, || out.result_words())
            else {
                self.flags |= Status::INSUFFICIENT_STORAGE;
                return out.special(Kind::Quiet, false);
            };
            let neg = if opposite && matches!(q, Small(0)) {
                self.rounding == Rounding::Floor
            } else {
                x.neg ^ reversed
            };
            out.coeff = q;
            return self.finish_in(out, neg, x.exp, false);
        }
        if x.exp != y.exp {
            let (a, b) = if x.exp > y.exp { (x, y) } else { (y, x) };
            if self.sum_at_precision(out, a, b).is_some() {
                return;
            }
        }
        if self.p <= 38
            && x.exp != y.exp
            && x.digits().max(y.digits()) + x.exp.abs_diff(y.exp) as i64 >= 38
            && let (Some(a), Some(b)) = (x.inline(), y.inline())
            && let Some(q) = self.sum_limbs(&a, &b, y.neg)
        {
            return out.set_inline(q);
        }
        // Start from a promoted operand if either needs the result buffer.
        let (x, y) = if x.small.is_some() && y.small.is_none() {
            (y, x)
        } else {
            (x, y)
        };
        out.neg = x.neg;
        out.exp = x.exp;
        out.set_magnitude(x);
        self.accumulate_in(out, y, false);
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
        } else if self.p <= 38
            && let (Some(a), Some(b)) = (x.inline(), y.inline())
            && let Some(result) = match z {
                None => self.product_limbs(&a, &b),
                Some(c) => c.inline().and_then(|c| self.fused_limbs(&a, &b, &c)),
            }
        {
            return out.set_inline(result);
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
    pub(super) fn division_in<
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &mut allocated!(D, Decimal),
        x: DecimalRef<'_>,
        y: DecimalRef<'_>,
        scratch: &mut allocated!(A, Scratch),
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
        if let (Some(a), Some(b)) = (x.small, y.small) {
            if let Some((Small(q), places)) = Small(a).terminating(b) {
                out.coeff = Small(q);
                return self.finish_in(out, neg, exp - i64::from(places), false);
            }
            // At most p+2 digits, with room for at least nine digits
            // per division block. Neither the quotient nor remainder spills.
            if self.p <= 36
                && b >> 96 == 0
                && shift >= 0
                && let (Small(mut q), Small(r)) = Small(a).scaled_div(&Small(b), shift as usize)
            {
                let mut places = shift;
                while r == 0 && places > 0 && q.is_multiple_of(10) {
                    q /= 10;
                    places -= 1;
                }
                out.coeff = Small(q);
                return self.finish_in(out, neg, exp - places, r != 0);
            }
            if self.p <= 38
                && let Some(q) = self.quotient_limbs(
                    &Decimal::raw(x.neg, Small(a), x.exp),
                    &Decimal::raw(y.neg, Small(b), y.exp),
                )
            {
                return out.set_inline(q);
            }
        }
        let bound = 4 * y.digits();
        let mut words = out.result_words();
        let (a, b) = (x.limbs, y.limbs);
        if !self.exact
            && let Some(q) = scratch.inexact_prefix(&mut words, a, b, shift, self.p + 2)
        {
            out.coeff = q;
            return self.finish_in(out, neg, exp - shift, true);
        }
        // An integer quotient in a wide context needs no scale expansion.
        if self.p >= 128 && y.small.is_none() && a.len() >= b.len() {
            let (q, sticky, _) = scratch.write_quotient(&mut words, a, b, 0);
            if !sticky {
                out.coeff = q;
                return self.finish_in(out, neg, exp, false);
            }
            if let Large(w) = q {
                words = w;
            }
        }
        if self.exact || shift > bound {
            let (q, sticky, removed) = scratch.write_quotient(&mut words, a, b, bound);
            if !sticky {
                // As in exact_ratio, the divisor already supplies every
                // factor behind these places, so no budget applies.
                let places = bound - removed as i64;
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
    pub(super) fn remainder_in<
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &mut allocated!(D, Decimal),
        x: DecimalRef<'_>,
        y: DecimalRef<'_>,
        scratch: &mut allocated!(A, Scratch),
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
        // An exact context accepts a quotient of any width.
        let width = if self.exact {
            i64::MAX as u64
        } else {
            self.p as u64
        };
        let delta = gap + x.digits() - y.digits();
        let exp = x.exp.min(y.exp);
        if x.zero() || (delta < 0 && gap <= 0) {
            out.set_magnitude(x);
            return self.finish_in(out, x.neg, exp, false);
        }
        if gap == 0
            && let (Some(a), Some(b)) = (x.small, y.small)
            && (delta < width as i64 || u64::from((a / b).ilog10()) < width)
        {
            out.coeff = Small(a % b);
            return self.finish_in(out, x.neg, exp, false);
        }
        if (self.exact || delta < width as i64)
            && gap >= crate::decimal::arithmetic::RESIDUE
            && gap / 64 >= y.digits() + 8
        {
            out.coeff =
                scratch.shifted_remainder(&mut out.result_words(), x.limbs, y.limbs, gap as u64);
            return self.finish_in(out, x.neg, exp, false);
        }
        if delta <= width as i64 {
            let mut words = out.result_words();
            let (r, digits) = scratch.write_remainder(&mut words, x.limbs, y.limbs, gap);
            if digits as u64 <= width {
                out.coeff = r;
                return self.finish_in(out, x.neg, exp, false);
            }
        }
        self.flags |= Status::DIVISION_IMPOSSIBLE;
        self.invalid_in(out);
    }
}
