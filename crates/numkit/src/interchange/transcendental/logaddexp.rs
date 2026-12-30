//! Stable ln(exp(a) + exp(b)) on bounded decimals. The positive correction
//! to max(a,b) has its own exponent and 150 fractional working places.

use super::{
    Answer, Bounds, Int, Kind, LN10_FINE, Layout, Math, Rounding, Status, UNCERTAIN, Value, Wide,
    Word, ceil, diagnostic, div_rem, infinity, lt, narrow, order, product, quotient, regular, same,
    small, word,
};
use crate::{ConversionError, elementary::arith::extend, fixed::fused_sum};

/// One on the fine scale.
const ONE: Bounds = Bounds::exact(small::one());

/// Compute a*b/n with positive n on the fine scale. All three factors
/// are small enough that the largest product stays below 10^302.
const fn times_over(a: Bounds, b: Bounds, n: u64) -> Bounds {
    let den = product(small::one(), word(n));
    Bounds {
        lo: quotient(product(a.lo, b.lo), den),
        hi: ceil(product(a.hi, b.hi), den),
    }
}

/// Divide by a strictly positive interval.
const fn ratio(a: Bounds, b: Bounds) -> Bounds {
    Bounds {
        lo: quotient(product(a.lo, small::one()), b.hi),
        hi: ceil(product(a.hi, small::one()), b.lo),
    }
}

/// Enclose exp(−d) = m * 10^−k for a nonnegative gap of width at most
/// two fine units and lower endpoint below 10^10.
const fn decaying(d: Bounds) -> (Bounds, i64) {
    // Divide by the upper bound of ln(10), keeping both remainders
    // nonnegative. Here k < 5 × 10^9. The upper remainder is below
    // ln(10) + (k+3)*10^-150 < 2.31.
    let (k, lo) = div_rem(d.lo, LN10_FINE.wrapping_add(Int::ONE));
    let hi = d.hi.wrapping_sub(product(k, LN10_FINE));
    let remainder = Bounds { lo, hi };
    let mut sum = ONE;
    let mut term = ONE;
    let mut n = 1;
    loop {
        term = times_over(term, remainder, 256 * n);
        sum = sum.plus(term);
        if n == 64 || !lt(Int::ONE, term.hi) {
            // Every ratio is < 1/100, so the last term covers the tail.
            sum.hi = sum.hi.wrapping_add(term.hi);
            break;
        }
        n += 1;
    }
    let mut i = 0;
    while i < 8 {
        sum = times_over(sum, sum, 1);
        i += 1;
    }
    (ratio(ONE, sum), -(k.as_limbs()[0] as i64))
}

/// For t = exp(−d) in (0,1], write ln(1+t)/t as 2/(2+t) times
/// sum (t/(2+t))^(2j)/(2j+1). Only the factor uses t at absolute scale.
const fn correction(d: Bounds) -> (Bounds, i64) {
    let (m, e) = decaying(d);
    let t = m.shift(e);
    let two = ONE.plus(ONE);
    let den = two.plus(t);
    let z = ratio(t, den);
    let square = times_over(z, z, 1);
    let mut power = ONE;
    let mut sum = ONE;
    let mut j = 1;
    loop {
        power = times_over(power, square, 1);
        let term = power.divide(word(2 * j + 1));
        sum = sum.plus(term);
        if j == 160 || !lt(Int::ONE, term.hi) {
            // The true ratio is <= 1/9. A last term covers the tail.
            sum.hi = sum.hi.wrapping_add(term.hi);
            break;
        }
        j += 1;
    }
    let factor = times_over(ratio(two, den), sum, 1);
    (times_over(m, factor, 1), e - small::PLACES)
}

/// A zero can carry either extreme of the runtime scale range.
const fn magnitude(x: Value) -> Bounds {
    if x.exact_zero() {
        Bounds::exact(Int::ZERO)
    } else {
        Bounds::exact(extend(x.m)).shift(small::PLACES + x.e)
    }
}

/// Add the correction to the larger fixed or runtime-scaled operand.
/// Keep the full endpoints for the destination's own scale selection.
pub(crate) const fn fixed_logaddexp(
    x: Value,
    y: Value,
) -> Result<(Value, Option<Value>), ConversionError> {
    // The bounded sum preserves the sign and leading position even
    // when the smaller term lands entirely in the sticky tail.
    let gap = x.sum(Value { neg: !y.neg, ..y }, false);
    let (a, b) = if gap.neg { (y, x) } else { (x, y) };
    if (!a.exact_zero() && a.adjusted() >= 78) || (!gap.exact_zero() && gap.adjusted() >= 10) {
        // At order >= 78 even the smallest spacing toward +infinity
        // for 77 digits exceeds twice ln(2). For d >= 10^10,
        // exp(−d) < 10^(-i32::MAX−2), below half the finest quantum.
        // In both cases the same strict positive change suffices.
        let tiny = Value::new(false, Wide::ONE, -(i32::MAX as i64) - 2);
        return Ok((a.sum(tiny, false), None));
    }
    // |a| < 10^78 and |b| < 10^79. Each scaled operand fits in
    // 229 digits. Enclose the gap afresh at 150 fractional places.
    let (lo, hi) = endpoints(a, distance(a, b));
    if lo.neg != hi.neg {
        return Err(ConversionError::Inexact);
    }
    Ok((lo, Some(hi)))
}

/// Enclose a − b for ordered operands at the fine scale.
const fn distance(a: Value, b: Value) -> Bounds {
    let u = magnitude(a);
    let v = magnitude(b);
    if a.neg != b.neg {
        u.plus(v)
    } else if a.neg {
        v.minus(u)
    } else {
        u.minus(v)
    }
}

/// Fuse both endpoints of the positive correction with a.
const fn endpoints(a: Value, d: Bounds) -> (Value, Value) {
    let (delta, e) = correction(d);
    let lo = fused_sum(a, Value::new(false, narrow(delta.lo), e), false);
    let hi = fused_sum(a, Value::new(false, narrow(delta.hi), e), false);
    (lo, hi)
}

/// Sort without changing the representation of either input.
const fn descending(x: Word, y: Word) -> (Word, Word) {
    let swap = if x.neg != y.neg {
        x.neg
    } else if x.neg {
        x.magnitude(y).is_gt()
    } else {
        x.magnitude(y).is_lt()
    };
    if swap { (y, x) } else { (x, y) }
}

impl<T: Layout<N>, const N: usize> Math<T, N> {
    /// Add a strictly positive correction below half the least subnormal.
    const fn tiny_increment(self, a: Word, r: Rounding) -> Answer {
        if a.coeff.const_is_zero() {
            self.round(&Value::new(false, Wide::ONE, T::LOW - 2), r)
        } else {
            self.beside(a, !a.neg, r)
        }
    }

    /// Evaluate a + ln(1 + exp(b−a)), a >= b, with a single final cut.
    pub(in crate::interchange) const fn logaddexp(self, x: Word, y: Word, r: Rounding) -> Answer {
        if let Some(nan) = diagnostic(x, y) {
            return nan;
        }
        let (a, b) = descending(x, y);
        if matches!(a.kind, Kind::Infinite) {
            return infinity(a.neg, Status::EMPTY);
        }
        if matches!(b.kind, Kind::Infinite) {
            return self.round(&a.wide(), r);
        }
        let limit = T::P as i64 + 1;
        if regular(a) && order(a) >= limit {
            // Even at a negative power of ten the next spacing toward
            // +infinity is at least 10^(order(a)-p) >= 10. The correction
            // is positive and at most ln 2.
            return self.beside(a, !a.neg, r);
        }
        if regular(b) && order(b) > limit {
            // |b| >= 10^(p+2), |a| < 10^(p+1), hence d > 4,000,000.
            return self.tiny_increment(a, r);
        }

        // Each scaled magnitude is below 10^(p+2+150) <= 10^222.
        let d = distance(a.wide(), b.wide());
        if !lt(d.lo, product(small::one(), word(4_000_000))) {
            // exp(-4,000,000) < 10^-1,700,000 in every format.
            return self.tiny_increment(a, r);
        }
        let (lo, hi) = endpoints(a.wide(), d);
        if lo.neg != hi.neg {
            return UNCERTAIN;
        }
        let (left, flags) = self.round(&lo, r);
        let (right, other) = self.round(&hi, r);
        if !same(left, right) || flags.0 != other.0 || !flags.contains(Status::INEXACT) {
            return UNCERTAIN;
        }
        // Two inexact endpoints with the same floor exclude every
        // representable number from the enclosure, even in nearest modes.
        let floor = self.round(&lo, Rounding::Floor).0;
        if !same(floor, self.round(&hi, Rounding::Floor).0) {
            return UNCERTAIN;
        }
        (left, flags)
    }
}
