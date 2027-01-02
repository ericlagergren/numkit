//! Arithmetic over borrowed decimal limbs. The result and scratch allocators
//! are independent of each other and of the lifetimes of all operands.

use alloc::vec::Vec;

#[cfg(has_allocator_api)]
use super::{Allocator, DecimalAllocator};
use super::{Context, Decimal, Large, Rounding, Scratch, Small};
use crate::{Coeff, Kind, Operand, Status, coeff::ColumnQuotient, traits::number::DecimalRef};

/// The least scale that supplies the divisor's uncancelled twos and fives.
/// The low word gives each valuation exactly below 19 because all higher
/// words are multiples of 10^19. The numerator only needs that many factors.
fn minimum_termination_scale(mut dividend_low: u64, mut divisor_low: u64) -> Option<i64> {
    let twos = divisor_low.trailing_zeros();
    if twos >= 19 {
        return None;
    }
    let twos = twos.saturating_sub(dividend_low.trailing_zeros());
    let mut fives = 0;
    while divisor_low.is_multiple_of(5) {
        fives += 1;
        if fives == 19 {
            return None;
        }
        divisor_low /= 5;
    }
    while fives > 0 && dividend_low.is_multiple_of(5) {
        fives -= 1;
        dividend_low /= 5;
    }
    Some(i64::from(twos.max(fives)))
}

impl DecimalRef<'_> {
    /// Count significant digits of a canonical magnitude.
    const fn digits(self) -> i64 {
        match self.limbs {
            [low @ .., high] if *high != 0 => (19 * low.len() + high.ilog10() as usize + 1) as i64,
            _ => 1,
        }
    }

    /// Read 20 or 38 leading digits from at most three words, padding
    /// short coefficients on the right with zeros.
    #[expect(
        clippy::indexing_slicing,
        reason = "a top decimal word has 1 to 19 digits"
    )]
    pub(in crate::decimal::arithmetic) fn leading_digits(
        self,
        digits: i64,
        wide: bool,
    ) -> Option<u128> {
        use crate::limbs::TEN;

        let (&top, lower) = self.limbs.split_last()?;
        let (mid, low) = match lower {
            [.., low, mid] => (*mid, *low),
            &[mid] => (mid, 0),
            [] => (0, 0),
        };
        let cut = digits as usize - 19 * lower.len() - 1;
        if wide {
            let head = u128::from(top) * u128::from(TEN[19]) + u128::from(mid);
            Some(head * u128::from(TEN[18 - cut]) + u128::from(low / TEN[cut + 1]))
        } else {
            Some(u128::from(top) * u128::from(TEN[19 - cut]) + u128::from(mid / TEN[cut]))
        }
    }

    /// Bound the fraction below exp in units of 10^-19. The word
    /// containing the first discarded digit gives a half-open interval.
    #[expect(clippy::indexing_slicing, reason = "the width is in 1..=19")]
    fn tail_interval(self, exp: i64) -> (u64, u64) {
        use crate::limbs::TEN;

        let place = exp - 1 - self.exp;
        if place < 0 {
            return (0, 1);
        }
        let word = usize::try_from(place / 19)
            .ok()
            .and_then(|i| self.limbs.get(i))
            .copied()
            .unwrap_or(0);
        let width = (place % 19 + 1) as usize;
        let unit = TEN[19 - width];
        let low = word % TEN[width] * unit;
        (low, low + unit)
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

/// Prove a guarded quotient and a nonzero tail using one bounded division.
/// The caller has already handled equal and zero coefficients.
fn leading_quotient(
    p: usize,
    x: DecimalRef<'_>,
    y: DecimalRef<'_>,
    dx: i64,
    dy: i64,
) -> Option<u128> {
    use crate::{bounded::compact::POW10, limbs};

    let wide = p > 17;
    let a = x.leading_digits(dx, wide)?;
    let b = y.leading_digits(dy, wide)?;
    let scale = *POW10.get(p + 1)?;

    // The scaled ratio is scale * (a + alpha) / (b + beta), with both
    // fractions in [0, 1). Equal heads put it within one unit of scale
    // because scale < b. Compare the tails to decide the side of scale.
    if a == b {
        return (dx == dy).then(|| {
            let ord = x.limbs.iter().rev().cmp(y.limbs.iter().rev());
            scale - u128::from(ord.is_lt())
        });
    }

    let (q, r) = if wide {
        // The guarded quotient is below 10^(p+2), so it fits two limbs.
        let n = limbs::mul::<2>(limbs::unpair(a), limbs::unpair(scale));
        let z = limbs::divide(n, limbs::unpair(b));
        (limbs::pair(z.quotient), limbs::pair(z.rem) >> z.shift)
    } else {
        let n = a * scale;
        let q = n / b;
        (q, n - q * b)
    };
    // The residual r + scale*alpha - q*beta is strictly positive if
    // r >= q, and strictly below b + beta if r + scale <= b.
    (r >= q && r + scale <= b).then_some(q)
}

/// Find a prefix with the same rounding inputs as the exact sum.
/// At least one operand has more than three words, so the prefix
/// exponent is strictly above the preferred exponent.
#[expect(
    clippy::indexing_slicing,
    reason = "the aligned gap is below 38 and the positive cut is at most 38"
)]
fn certified_sum_prefix(
    p: usize,
    x: DecimalRef<'_>,
    y: DecimalRef<'_>,
) -> Option<(bool, u128, i64)> {
    use crate::bounded::compact::{POW10, compact_digits};

    if x.zero() || y.zero() {
        return None;
    }
    const WIDTH: i64 = 38;
    let (dx, dy) = (x.digits(), y.digits());
    let (ex, ey) = (x.exp + dx, y.exp + dy);
    let top = ex.max(ey);
    let head = |z: DecimalRef<'_>, digits, gap| {
        if gap >= WIDTH {
            return Some(0);
        }
        let n = z.leading_digits(digits, true)?;
        Some(if gap == 0 { n } else { n / POW10[gap as usize] })
    };
    let a = head(x, dx, top - ex)?;
    let b = head(y, dy, top - ey)?;
    let opposite = x.neg != y.neg;
    // Both heads are below 10^38, so even their sum fits in u128.
    let h = if opposite { a.abs_diff(b) } else { a + b };
    let cut = compact_digits(h).checked_sub(p)?;
    if cut == 0 {
        return None;
    }

    // The unread fractions put the magnitude in [h, h+2) for addition
    // and (h-1, h+1) for subtraction. Accept only if that entire interval
    // lies strictly between consecutive multiples of half an ulp. This
    // preserves the sign, decade, retained digits, inexactness and side
    // of half. Any larger cut at Etiny uses a subset of these boundaries.
    let half = POW10[cut] / 2;
    let r = h % half;
    let exp = top - WIDTH;
    let reverse = opposite && a < b;
    let h = if r == 0 || (!opposite && r == half - 1) {
        // The first discarded digit is among the first 39 digits of
        // either coefficient when present. Read only its word and pick
        // an integer strictly inside the proven rounding interval.
        let (x, y) = if reverse { (y, x) } else { (x, y) };
        let (u, end_u) = x.tail_interval(exp);
        let (v, end_v) = y.tail_interval(exp);
        const BASE: u64 = crate::limbs::TEN[19];
        if opposite {
            if u >= end_v {
                h + 1
            } else if v >= end_u && h > POW10[p] {
                // Keep a guard digit even if the decade changes.
                h - 1
            } else {
                return None;
            }
        } else if r == 0 {
            if u == 0 && v == 0 {
                return None;
            }
            h + 1
        } else if end_u <= BASE - end_v {
            // The tails sum to strictly less than one.
            h
        } else if u > BASE - v {
            h + 2
        } else {
            return None;
        }
    } else {
        h
    };
    Some((x.neg ^ reverse, h, exp))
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
    fn finish_inline<const PRODUCT: bool>(&mut self, neg: bool, n: u128, exp: i64) -> Decimal {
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
            // Leave an extra exponent position for a rounding carry.
            if exp <= upper - 2 && !self.exact {
                return self.round_inline::<PRODUCT>(value, n, limit, upper);
            }
        }
        self.finish(value, false)
    }

    /// Round a single excess digit or a bounded reciprocal cut of a product.
    #[inline(never)]
    fn round_inline<const PRODUCT: bool>(
        &mut self,
        value: Decimal,
        n: u128,
        limit: u128,
        upper: i64,
    ) -> Decimal {
        let q = n / 10;
        let (q, inexact, cut) = if q < limit {
            // After division by ten, incrementing q cannot overflow u128.
            let r = n % 10;
            let q = crate::midpoint::round_parts(q, r, 10, value.neg, self.rounding).unwrap_or(q);
            (q, r != 0, 1)
        } else if PRODUCT && self.p <= 34 {
            let cut = crate::bounded::compact::compact_digits(n) - self.p;
            // The reciprocal needs a cut and quotient of at most 34 digits.
            // Keep the result exponent below the ceiling even after a carry.
            if cut > 34 || value.exp + cut as i64 >= upper {
                return self.finish(value, false);
            }
            let (q, inexact) = crate::interchange::round_compact(value.neg, n, cut, self.rounding);
            (q, inexact, cut as i64)
        } else {
            return self.finish(value, false);
        };
        self.flags |= Status::ROUNDED;
        if inexact {
            self.flags |= Status::INEXACT;
        }
        let (q, shift) = if q == limit {
            (limit / 10, cut + 1)
        } else {
            (q, cut)
        };
        Decimal::raw(value.neg, Small(q), value.exp + shift)
    }

    /// Round at the padded coarser exponent. The positive gap to the
    /// preferred exponent leaves at least one digit to discard.
    /// When the finer coefficient exceeds the precision, a separate
    /// specialization checks whether a single carry or borrow is enough.
    #[inline(never)]
    fn round_mixed_inline<const WIDE: bool>(
        &mut self,
        (a, b): (u128, u128),
        mut exp: i64,
        gap: u64,
        pad: usize,
        neg: bool,
        sub: bool,
    ) -> Option<Decimal> {
        use crate::bounded::compact::POW10;

        let limit = *POW10.get(self.p)?;
        if self.exact || a == 0 {
            return None;
        }
        if !WIDE && b >= limit {
            return self.round_wider_mixed_inline((a, b), exp, gap, pad, neg, sub);
        }
        // Allow one place of refinement or carry without entering the
        // subnormal, clamped or overflow range.
        if exp <= self.etiny() || exp + self.p as i64 > self.emax {
            return None;
        }
        let a = a * POW10.get(pad)?;
        let (d, n, r) = if WIDE && gap == 39 {
            // A borrow can reveal one extra digit. Keep the first two
            // fractional digits and a sticky digit to preserve every tie.
            const UNIT: u128 = 10u128.pow(37);
            let hundredths = b / UNIT;
            (
                1000,
                0,
                hundredths * 10 + u128::from(b != hundredths * UNIT),
            )
        } else if gap > 38 {
            // The fraction is below 0.1. Keep its exactness and its
            // relation to 0.05 in case a borrow reveals one more digit.
            const HALF_TENTH_AT_GAP_39: u128 = 5 * 10u128.pow(37);
            let r = if b == 0 {
                0
            } else if gap > 39 || b < HALF_TENTH_AT_GAP_39 {
                1
            } else {
                5 + u128::from(b > HALF_TENTH_AT_GAP_39)
            };
            (100, 0, r)
        } else {
            let d = *POW10.get(gap as usize)?;
            if let (Ok(b), Ok(d)) = (u64::try_from(b), u64::try_from(d)) {
                (u128::from(d), u128::from(b / d), u128::from(b % d))
            } else {
                (d, b / d, b % d)
            }
        };
        // The padded coefficient is below 10^38. The finer quotient is at
        // most u128::MAX / 10, so their sum fits even for wider operands.
        let (mut q, r) = if !sub {
            (a + n, r)
        } else if WIDE && n >= a {
            // Cancellation to zero or a sign change needs exact alignment.
            return None;
        } else if r == 0 {
            (a - n, 0)
        } else {
            (a - n - 1, d - r)
        };
        let min = limit / 10;
        let (lost, half) = if q >= limit {
            let digit = q % 10;
            q /= 10;
            if WIDE && q >= limit - 1 {
                // A wider sum can need more than one exponent position.
                return None;
            }
            exp += 1;
            crate::midpoint::with_tail(digit != 0, digit.cmp(&5), r != 0)
        } else if q < min {
            exp -= 1;
            if gap == 1 {
                // All digits are available at the preferred exponent.
                // Deep cancellation can still leave a subnormal.
                return Some(self.finish_inline::<false>(neg, q * 10 + r, exp));
            }
            let unit = d / 10;
            q = q * 10 + r / unit;
            if WIDE && q < min {
                // A wider subtrahend can expose more than one digit.
                return None;
            }
            let r = r % unit;
            (r != 0, r.cmp(&(unit / 2)))
        } else {
            (r != 0, r.cmp(&(d / 2)))
        };
        self.flags |= Status::ROUNDED;
        if lost {
            self.flags |= Status::INEXACT;
            q += u128::from(self.rounding.increment(neg, (q % 10) as u8, half));
            if q == limit {
                q = min;
                exp += 1;
            }
        }
        Some(Decimal::raw(neg, Small(q), exp))
    }

    /// Keep the wider-operand checks outside the common inline sum.
    #[cold]
    #[inline(never)]
    fn round_wider_mixed_inline(
        &mut self,
        coefficients: (u128, u128),
        exp: i64,
        gap: u64,
        pad: usize,
        neg: bool,
        sub: bool,
    ) -> Option<Decimal> {
        self.round_mixed_inline::<true>(coefficients, exp, gap, pad, neg, sub)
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
            let x_coarser = x.exp > y.exp;
            let (full, high, low, neg) = if x_coarser {
                (x, a, b, x.neg)
            } else {
                (y, b, a, ys)
            };
            let gap = x.exp.abs_diff(y.exp);
            let digits = full.precision();
            // Keep exact alignment when it fits the requested width.
            if let Some(pad) = self.p.checked_sub(digits)
                && (pad as u64) < gap
                && let Some(result) = self.round_mixed_inline::<false>(
                    (high, low),
                    full.exp - pad as i64,
                    gap - pad as u64,
                    pad,
                    neg,
                    x.neg != ys,
                )
            {
                return Some(result);
            }
            // Next to a full significand only a guard digit and a sticky bit
            // of the other operand matter, unless cancellation exposes more.
            if digits == self.p {
                let gap = usize::try_from(gap).ok()?;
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
            let scaled = usize::try_from(gap)
                .ok()
                .and_then(|gap| crate::limbs::TEN.get(gap))
                .and_then(|&scale| high.checked_mul(scale.into()));
            let Some(n) = scaled else {
                return self.sum_limbs(x, y, ys);
            };
            if x_coarser {
                a = n;
            } else {
                b = n;
            }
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
        Some(self.finish_inline::<false>(neg, n, x.exp.min(y.exp)))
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
            None => Some(self.finish_inline::<true>(neg, n, exp)),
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

    /// Round a borrowed coefficient into the destination's storage.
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
        if x.small.is_none() && !self.exact && self.round_prefix_in(out, &x) {
            return;
        }
        out.set_magnitude(x);
        self.finish_in(out, x.neg, x.exp, false);
    }

    /// Round a promoted coefficient after retaining a guarded prefix.
    // Keep this work out of the common inline-coefficient path.
    #[inline(never)]
    #[expect(
        clippy::indexing_slicing,
        reason = "the retained head is nonempty and a partial word has fewer than 19 digits"
    )]
    fn round_prefix_in<#[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &mut allocated!(D, Decimal),
        x: &DecimalRef<'_>,
    ) -> bool {
        let digits = x.digits();
        // Keep an explicit guard digit for the larger of the precision
        // and Etiny cuts. Raising the exponent by the skipped digits
        // preserves the adjusted exponent and leaves one final rounding.
        let keep = (x.exp + digits - self.etiny()).clamp(0, self.p as i64) + 1;
        if keep <= 38
            && digits > 38
            && let Some(prefix) = x.leading_digits(digits, true)
        {
            let cut = (digits - 38) as usize;
            let (tail, head) = x.limbs.split_at(cut / 19);
            let sticky = !head[0].is_multiple_of(crate::limbs::TEN[cut % 19])
                || tail.iter().any(|&word| word != 0);
            out.coeff = Small(prefix);
            self.finish_in(out, x.neg, x.exp + cut as i64, sticky);
            return true;
        }
        let whole = (digits - keep).max(0) as usize / 19;
        if whole == 0 {
            return false;
        }
        let (tail, head) = x.limbs.split_at(whole);
        let sticky = tail.iter().any(|&word| word != 0);
        let mut words = out.result_words();
        words.extend_from_slice(head);
        out.coeff = Coeff::pack_reusing(&mut words);
        self.finish_in(out, x.neg, x.exp + 19 * whole as i64, sticky);
        true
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

    /// Split off fractional digits when the higher exponent fills the
    /// precision. Cancellation can bring the fraction back into range,
    /// so commit no flags until the width is known.
    fn sum_at_precision<#[cfg(has_allocator_api)] D: DecimalAllocator>(
        &mut self,
        out: &mut allocated!(D, Decimal),
        a: DecimalRef<'_>,
        b: DecimalRef<'_>,
    ) -> Option<()> {
        let places = usize::try_from(a.exp - b.exp).ok()?;
        let divisor = crate::limbs::TEN.get(places).copied();
        if divisor.is_none() && self.p <= 38 {
            return None;
        }
        if self.exact || a.zero() || a.exp < self.etiny() || a.exp + self.p as i64 > self.emax {
            return None;
        }
        let sub = a.neg != b.neg;
        let width = a.digits() as usize;
        if width != self.p || b.digits() > self.p as i64 {
            // A three-word alignment can still round to an inline result.
            let n = a.small?;
            if divisor.is_none() || !(39..=57).contains(&(width + places)) || b.limbs.len() > 3 {
                return None;
            }
            let (q, reverse, drop, sticky) =
                Coeff::aligned_sum(b.limbs, n, places, sub, self.p, &mut out.result_words())?;
            out.coeff = q;
            self.finish_in(out, a.neg ^ reverse, b.exp + drop as i64, sticky);
            return Some(());
        }
        // The larger exponent guarantees that a retains its sign.
        let (mut q, r, divisor) = if let (Some(x), Some(y)) = (a.small, b.small)
            && let Some(divisor) = divisor
        {
            let d = u128::from(divisor);
            let (n, r) = (y / d, y % d);
            if !sub {
                (Small(x.checked_add(n)?), r as u64, divisor)
            } else if r == 0 {
                (Small(x - n), 0, divisor)
            } else {
                (Small(x - n - 1), (d - r) as u64, divisor)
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
        let long = x.limbs.len().max(y.limbs.len()) > 3;
        if x.exp == y.exp && !long {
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
        if long && x.exp == y.exp && x.neg != y.neg && core::ptr::eq(x.limbs, y.limbs) {
            // The same coefficient cancels exactly at the preferred exponent.
            out.coeff = Small(0);
            return self.finish_in(out, self.rounding == Rounding::Floor, x.exp, false);
        }
        if long && self.p <= 37 && !self.exact {
            // The prefix can also round equal-exponent sums directly.
            // Exact and deeply cancelled results use the full coefficients.
            if let Some((neg, n, exp)) = certified_sum_prefix(self.p, x, y) {
                out.coeff = Small(n);
                return self.finish_in(out, neg, exp, false);
            }
        } else if x.exp != y.exp {
            let (a, b) = if x.exp > y.exp { (x, y) } else { (y, x) };
            if self.sum_at_precision(out, a, b).is_some() {
                return;
            }
        }
        if !long
            && self.p <= 38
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

    /// Certify a signed prefix before acquiring destination storage or
    /// committing any flags. A failed proof leaves full FMA available.
    fn try_high_fma<
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &mut allocated!(D, Decimal),
        x: DecimalRef<'_>,
        y: DecimalRef<'_>,
        z: DecimalRef<'_>,
        scratch: &mut allocated!(A, Scratch),
    ) -> Option<()> {
        let p = self.p;
        let neg = x.neg ^ y.neg;
        let exp = x.exp + y.exp;
        if z.zero() {
            // Enough digits are retained for a precision cut, so the
            // preferred exponent of a zero addend cannot affect it.
            let (q, drop, sticky) =
                scratch.high_product(x.limbs, y.limbs, p, || out.result_words())?;
            out.coeff = q;
            self.finish_in(out, neg, exp + drop, sticky);
            return Some(());
        }

        let (dx, dy, dz) = (x.digits(), y.digits(), z.digits());
        let gap = z.exp.checked_sub(exp)?;
        // The upper bound on the product's digit count is dx+dy. Avoid
        // extending a temporary coefficient for a much larger addend.
        if gap > dx + dy + 19 - dz {
            return None;
        }
        let subtract = neg != z.neg;
        // When a wide result needs much of both factors, avoid paying for
        // a prefix twice under deep cancellation. For longer inputs, also
        // screen possible exact opposites at the product's quantum. Their
        // low words must agree modulo the radix. A match only selects the
        // leading-digit test, which in turn can only select exact FMA.
        if subtract && p >= 200 {
            let scale = dx + dy - dz - gap;
            if (-1..=2).contains(&scale)
                && (dx.max(dy) <= 2 * p as i64
                    || (gap == 0
                        && u128::from(*x.limbs.first()?) * u128::from(*y.limbs.first()?)
                            % 10u128.pow(19)
                            == u128::from(*z.limbs.first()?)))
            {
                let a = x.leading_digits(dx, false)? / 100;
                let b = y.leading_digits(dy, false)? / 100;
                let c = z.leading_digits(dz, false)? / 100;
                if (a * b).abs_diff(c * 10u128.pow((18 - scale) as u32)) < 10u128.pow(25) {
                    return None;
                }
            }
        }

        scratch.high_fma(
            x.limbs,
            y.limbs,
            p,
            (z.limbs, gap, subtract),
            |q, drop, reversed, sticky| {
                match q {
                    Small(n) => out.coeff = Small(*n),
                    Large(src) => {
                        if let Large(dest) = &mut out.coeff {
                            dest.try_reserve_exact(src.len().saturating_sub(dest.len()))
                                .ok()?;
                            dest.clear();
                            dest.extend_from_slice(src);
                        } else {
                            let mut dest = vec_in!(0, out.alloc.clone());
                            dest.try_reserve_exact(src.len()).ok()?;
                            dest.extend_from_slice(src);
                            out.coeff = Large(dest);
                        }
                    }
                }
                self.finish_in(out, neg ^ reversed, exp + drop, sticky);
                Some(())
            },
        )
    }

    /// Multiply, adding an optional third operand before rounding.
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
        } else if !self.exact
            && let Some(v) = z
            && (x.small.is_none() || y.small.is_none())
            && self.try_high_fma(out, x, y, v, scratch).is_some()
        {
            return;
        } else if z.is_none()
            && !self.exact
            && let Some((q, drop, sticky)) =
                scratch.high_product(x.limbs, y.limbs, self.p, || out.result_words())
        {
            out.coeff = q;
            return self.finish_in(out, neg, exp + drop, sticky);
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

    /// Try the precision-34 certificate before dispatching a general FMA.
    /// Only canonical nonzero finite magnitudes may enter the prefix kernel.
    pub(super) fn fma_in<
        #[cfg(has_allocator_api)] D: DecimalAllocator,
        #[cfg(has_allocator_api)] A: Allocator + Clone,
    >(
        &mut self,
        out: &mut allocated!(D, Decimal),
        x: DecimalRef<'_>,
        y: DecimalRef<'_>,
        z: DecimalRef<'_>,
        scratch: &mut allocated!(A, Scratch),
    ) {
        if self.p == 34
            && !self.exact
            && (x.small.is_none() || y.small.is_none())
            && x.kind == Kind::Finite
            && y.kind == Kind::Finite
            && z.kind == Kind::Finite
            && !x.zero()
            && !y.zero()
            && let Some((neg, guard, exp)) = self.certified_fma_guard(x, y, z)
        {
            out.coeff = Small(guard);
            return self.finish_in(out, neg, exp, true);
        }
        self.product_in(out, x, y, Some(z), scratch);
    }

    /// Certify a normal 34-digit FMA after enclosing the signed sum.
    /// The caller has excluded nonfinite operands and zero factors.
    fn certified_fma_guard(
        &self,
        x: DecimalRef<'_>,
        y: DecimalRef<'_>,
        z: DecimalRef<'_>,
    ) -> Option<(bool, u128, i64)> {
        use crate::{
            DecimalUint,
            bounded::compact::{POW10, compact_digits},
            coeff::prefix::{Prefix, ProductPrefix},
            decimal::arithmetic::fused_prefix::{MIN_HEAD, retry_guard},
        };

        if z.zero() {
            return None;
        }
        let (a, b, c) = (
            Prefix::new(x.limbs),
            Prefix::new(y.limbs),
            Prefix::new(z.limbs),
        );
        let prefix = ProductPrefix::new(&a, &b);
        let mut product = prefix.high;
        let mut addend = u128::from(c.high) * u128::from(DecimalUint::RADIX) + u128::from(c.low);
        let px = x.exp + y.exp + (a.digits + b.digits) as i64 - 38;
        let pz = z.exp + c.digits as i64 - 38;

        // At their own scales the heads omit less than 4 units for the
        // product and less than 1 for the addend. Align to the coarser
        // scale. Flooring a shifted head adds less than one unit of error.
        let divisor = || {
            let gap = px.abs_diff(pz);
            if gap < 38 {
                POW10.get(gap as usize)
            } else {
                None
            }
        };
        let error = if px < pz {
            if let Some(&div) = divisor() {
                product /= div;
                2
            } else {
                // The normalized product is strictly below 10^38.
                // A shift of at least 38 places puts it below one unit.
                product = 0;
                1
            }
        } else {
            if px > pz {
                addend = divisor().map_or(0, |&div| addend / div);
            }
            4
        };

        // Use unsigned magnitudes. The sum plus slack fits u128, while
        // opposite signs require reversing the subtrahend's endpoints.
        let product_neg = x.neg ^ y.neg;
        let (neg, lo, hi) = if product_neg == z.neg {
            (product_neg, product + addend, product + error + addend + 1)
        } else if product > addend + 1 {
            (
                product_neg,
                product - (addend + 1),
                product + error - addend,
            )
        } else if addend > product + error {
            (z.neg, addend - (product + error), addend + 1 - product)
        } else {
            // An uncertain sign leaves too few digits even after refinement.
            return None;
        };

        if let Some(drop) = compact_digits(lo).checked_sub(35) {
            let exp = px.max(pz) + drop as i64;
            // A normal 35-digit guard loses one digit, even at Emin. Leave
            // room for a carry into the next decade.
            if !(self.emin..self.emax).contains(&(exp + 34)) {
                return None;
            }
            let half_ulp = 5 * POW10.get(drop)?;
            let cell = lo / half_ulp;
            let offset = lo - cell * half_ulp;
            if offset != 0 && offset + (hi - lo) < half_ulp {
                // A strict half-ulp cell fixes the sign, decade and remainder
                // class. Its left edge gives a guard of 0 or 5 with sticky set.
                return Some((neg, cell * 5, exp));
            }
        }
        // A third word cannot supply 35 digits below this magnitude.
        if hi <= MIN_HEAD {
            return None;
        }
        retry_guard(
            [&a, &b, &c],
            prefix,
            px,
            pz,
            product_neg,
            z.neg,
            self.emin..self.emax,
        )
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
        let dx = x.digits();
        let dy = y.digits();
        let shift = self.p as i64 + 1 + dy - dx;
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
        } else if !self.exact
            && self.p <= 34
            && let Some(q) = leading_quotient(self.p, x, y, dx, dy)
        {
            out.coeff = Small(q);
            return self.finish_in(out, neg, exp - shift, true);
        }
        let bound = 4 * dy;
        let mut words = out.result_words();
        let (a, b) = (x.limbs, y.limbs);
        if self.p > 38
            && let Some(q) = Coeff::exact_word_ratio(a, b)
        {
            out.coeff = Small(u128::from(q));
            return self.finish_in(out, neg, exp, false);
        }
        let adjusted = exp + (self.p as i64 + 1 - shift);
        if !self.exact
            && self.p > 38
            && adjusted > self.emin
            && adjusted < self.emax
            && adjusted - self.p as i64 + 1 < self.etop()
            && exp < self.etop()
            && let Some(quotient) =
                scratch.column_quotient(&mut words, a, b, self.p, shift, |last, half| {
                    self.rounding.increment(neg, last, half)
                })
        {
            out.coeff = Coeff::pack_reusing(&mut words);
            match quotient {
                ColumnQuotient::Rounded { less, carry } => {
                    self.flags |= Status::ROUNDED | Status::INEXACT;
                    out.kind = Kind::Finite;
                    out.neg = neg;
                    out.exp = adjusted - i64::from(less) - self.p as i64 + 1 + i64::from(carry);
                    return;
                }
                ColumnQuotient::Exact { places } => {
                    return self.finish_in(out, neg, exp - places, false);
                }
            }
        }
        if !self.exact
            && let Some(q) = scratch.inexact_prefix(&mut words, a, b, shift, self.p + 2)
        {
            out.coeff = q;
            return self.finish_in(out, neg, exp - shift, true);
        }
        let probe_termination = self.exact || shift > bound;
        let minimum_places =
            if probe_termination && let (Some(&low_a), Some(&low_b)) = (a.first(), b.first()) {
                minimum_termination_scale(low_a, low_b)
            } else {
                None
            };
        // An integer quotient in a wide context needs no scale expansion.
        // A negative shift already discards digits in a rounded context.
        // A certified scale covers the integer probe or rules out an integer.
        if self.p >= 128
            && (shift >= 0 || self.exact)
            && y.small.is_none()
            && a.len() >= b.len()
            && minimum_places.is_none()
        {
            let (q, sticky, _) = scratch.write_quotient(&mut words, a, b, 0);
            if !sticky {
                out.coeff = q;
                return self.finish_in(out, neg, exp, false);
            }
            if let Large(w) = q {
                words = w;
            }
        }
        if probe_termination {
            let scale = minimum_places.unwrap_or(bound);
            // A positive scaled dividend smaller than the divisor has a
            // nonzero remainder. The kernel requires at least its width.
            if x.digits() + scale >= y.digits() {
                let (q, sticky, removed) = scratch.write_quotient(&mut words, a, b, scale);
                if !sticky {
                    // As in exact_ratio, the divisor already supplies every
                    // factor behind these places, so no budget applies.
                    let places = scale - removed as i64;
                    out.coeff = q;
                    return self.finish_in(out, neg, exp - places, false);
                }
                if let Large(w) = q {
                    words = w;
                }
            }
            if self.exact {
                return self.invalid_in(out);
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

#[test]
fn low_words_certify_termination_scale() {
    for (a, b, want) in [
        (11, 7, Some(0)),
        (2, 40, Some(2)),
        (10, 40, Some(2)),
        (12, 125, Some(3)),
        (25, 125, Some(1)),
        (0, 40, Some(0)),
        (1, 1 << 18, Some(18)),
        (1, 1 << 19, None),
        (1, 1 << 20, None),
        (1, 5u64.pow(18), Some(18)),
        (1, 5u64.pow(19), None),
        (1, 5u64.pow(20), None),
        (1, 0, None),
    ] {
        assert_eq!(minimum_termination_scale(a, b), want, "{a} / {b}");
    }
}

#[test]
fn certified_fma_guard_encloses_signed_sum() -> Result<(), Box<dyn core::error::Error>> {
    let cx = Context::DECIMAL128;
    let x: Decimal = "12345678901234567890123456789012345678901234567890".parse()?;
    let y = Decimal::from(7);
    let mut x_buf = [0; 5];
    let mut y_buf = [0; 5];
    let x = x.decimal_ref(&mut x_buf);
    let y = y.decimal_ref(&mut y_buf);
    for (z, expected) in [
        (
            "3",
            (false, 86_419_752_308_641_975_230_864_197_523_086_415, 15),
        ),
        (
            "3e14",
            (false, 86_419_752_308_641_975_230_864_197_523_086_420, 15),
        ),
        (
            "-98765432109876543210987654321098765432109876543210",
            (true, 12_345_679_801_234_567_980_123_456_798_012_345, 15),
        ),
        (
            "-98765432109876543210987654321098765432109876543210e40",
            (true, 98_765_432_109_876_543_210_987_654_321_098_765, 55),
        ),
        (
            "-98765432109876543210987654321098765432109876543210e-1",
            (false, 76_543_209_097_654_320_909_765_432_090_976_540, 15),
        ),
    ] {
        let z: Decimal = z.parse()?;
        assert_eq!(
            cx.certified_fma_guard(x, y, z.decimal_ref(&mut [0; 5])),
            Some(expected)
        );
    }
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn certified_fma_guard_declines_boundaries() -> Result<(), Box<dyn core::error::Error>> {
    let wide = Context::DECIMAL128;
    let narrow = wide.with_exponents(-49, 49)?;
    let one = Decimal::ONE;
    let x: Decimal = "12345678901234567890123456789012345678901234567890".parse()?;
    let exact: Decimal = "12345678901234567890123456789012339999999999999999".parse()?;
    let midpoint: Decimal = "12345678901234567890123456789012344999999999999999".parse()?;
    let tiny: Decimal = "12345678901234567890123456789012345678901234567890e-100".parse()?;
    let mut y_buf = [0; 5];
    let y = one.decimal_ref(&mut y_buf);
    for (cx, x, z) in [
        // Exact rounding boundary and midpoint.
        (wide, &exact, &one),
        (wide, &midpoint, &one),
        // Zero after cancellation.
        (wide, &x, &-&x),
        // A rounding cell at Emax and a rounding cell below Emin.
        (narrow, &x, &one),
        (narrow, &tiny, &crate::dec!(1e-151)),
    ] {
        assert_eq!(
            cx.certified_fma_guard(x.decimal_ref(&mut [0; 5]), y, z.decimal_ref(&mut [0; 5])),
            None
        );
        assert_eq!(cx.status(), Status::EMPTY);
    }
    Ok(())
}
