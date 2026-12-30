//! Arithmetic on exact operands, with one final rounding.

use core::cmp::Ordering;

use num_integer::Integer;

use super::{Context, Float};
use crate::{BigUint, Rounding, Status};

impl Context {
    /// Add and round once.
    pub fn add(&mut self, x: &Float, y: &Float) -> Float {
        self.sum(x, y, y.neg)
    }

    /// Subtract and round once.
    pub fn sub(&mut self, x: &Float, y: &Float) -> Float {
        self.sum(x, y, !y.neg)
    }

    /// Add with an effective sign for the second operand.
    fn sum(&mut self, x: &Float, y: &Float, y_neg: bool) -> Float {
        if let Some(nan) = self.nan(&[x, y]) {
            return nan;
        }
        if x.is_infinite() || y.is_infinite() {
            if x.is_infinite() && y.is_infinite() && x.neg != y_neg {
                return self.invalid();
            }
            return Float::INFINITY.with_sign(if x.is_infinite() { x.neg } else { y_neg });
        }
        let cancel_neg = self.rounding == Rounding::Floor;
        if x.is_zero() && y.is_zero() {
            return Float::ZERO.with_sign(if x.neg == y_neg { x.neg } else { cancel_neg });
        }
        if x.is_zero() {
            return self.finish(y_neg, y.sig.clone(), y.exp, false);
        }
        if y.is_zero() {
            return self.round(x);
        }

        let (hi, lo, neg) = match x.cmp_abs(y) {
            Ordering::Equal if x.neg != y_neg => return Float::ZERO.with_sign(cancel_neg),
            Ordering::Less => (y, x, y_neg),
            _ => (x, y, x.neg),
        };
        // Below both the low bit of hi and two extra precision bits,
        // lo can only change the sticky bit. Borrow one unit for subtraction.
        // The second extra bit covers a borrow across a power of two.
        let keep = hi.exp.min(hi.adjusted() - self.precision() as i64 - 1);
        let tail = lo.adjusted() < keep;
        if tail && self.exact {
            return self.storage();
        }
        let exp = if tail { keep } else { hi.exp.min(lo.exp) };
        let subtract = x.neg != y_neg;
        if tail
            && hi.adjusted() - exp >= Self::PROBE_BITS
            && hi.precision() <= self.precision()
            && hi.exp >= self.etiny()
        {
            // A sufficiently small correction cannot reach the midpoint
            // to the next value. If rounding selects hi, there is no need
            // to materialize its zero guard bits.
            let adjusted = hi.adjusted() - i64::from(subtract && hi.sig == BigUint::ONE);
            if adjusted > self.exponents().1 {
                return self.overflow(neg);
            }
            let unit = (adjusted - self.precision() as i64 + 1).max(self.etiny());
            let last = u8::from((hi.exp == unit) ^ subtract);
            let half = if subtract {
                Ordering::Greater
            } else {
                Ordering::Less
            };
            if self.rounding.increment(neg, last, half) == subtract {
                if hi.adjusted() > self.exponents().1 {
                    return self.overflow(neg);
                }
                self.flags |= Status::INEXACT | Status::ROUNDED;
                if adjusted < self.exponents().0 {
                    self.flags |= Status::SUBNORMAL | Status::UNDERFLOW;
                }
                return hi.clone().with_sign(neg);
            }
        }
        // The larger magnitude also has the wider aligned significand.
        if !usize::try_from(hi.adjusted() - exp + 2).is_ok_and(Self::fits_bits) {
            return self.storage();
        }
        let mut sig = &hi.sig << (hi.exp - exp);
        if tail {
            if subtract {
                sig -= 1u8;
            }
        } else if x.neg == y_neg {
            sig += &lo.sig << (lo.exp - exp);
        } else {
            sig -= &lo.sig << (lo.exp - exp);
        }
        self.finish(neg, sig, exp, tail)
    }

    /// Multiply and round once.
    pub fn mul(&mut self, x: &Float, y: &Float) -> Float {
        if let Some(nan) = self.nan(&[x, y]) {
            return nan;
        }
        let neg = x.neg ^ y.neg;
        if x.is_infinite() || y.is_infinite() {
            if x.is_zero() || y.is_zero() {
                return self.invalid();
            }
            return Float::INFINITY.with_sign(neg);
        }
        self.finish(neg, &x.sig * &y.sig, x.exp + y.exp, false)
    }

    /// Compute `x * y + z` with no intermediate rounding or exponent limits.
    pub fn fma(&mut self, x: &Float, y: &Float, z: &Float) -> Float {
        if !x.is_finite() || !y.is_finite() {
            let product = self.mul(x, y);
            return self.add(&product, z);
        }
        if !z.is_finite() {
            return self.round(z);
        }
        let product = Float::finite(x.neg ^ y.neg, &x.sig * &y.sig, x.exp + y.exp);
        self.add(&product, z)
    }

    /// Divide and round once. A nonzero finite dividend over zero signals
    /// division by zero. Zero over zero and infinity over infinity are invalid.
    pub fn div(&mut self, x: &Float, y: &Float) -> Float {
        if let Some(nan) = self.nan(&[x, y]) {
            return nan;
        }
        let neg = x.neg ^ y.neg;
        if x.is_infinite() && y.is_infinite() {
            return self.invalid();
        }
        if x.is_infinite() {
            return Float::INFINITY.with_sign(neg);
        }
        if y.is_zero() {
            if x.is_zero() {
                self.flags |= Status::DIVISION_UNDEFINED;
                return self.invalid();
            }
            self.flags |= Status::DIVISION_BY_ZERO;
            return Float::INFINITY.with_sign(neg);
        }
        if x.is_zero() || y.is_infinite() {
            return Float::ZERO.with_sign(neg);
        }
        self.quotient(neg, &x.sig, &y.sig, x.exp - y.exp)
    }

    /// Truncate the quotient to an integer, then round it to this context.
    pub fn div_int(&mut self, x: &Float, y: &Float) -> Float {
        if !x.is_finite()
            || !y.is_finite()
            || y.is_zero()
            || x.is_zero()
            || (y.sig == BigUint::ONE && x.exp >= y.exp)
        {
            return self.div(x, y);
        }
        let leading = x.adjusted() - y.adjusted() - 1;
        let divisor_bits = y.precision() as i64;
        if !self.exact
            && (leading > self.exponents().1
                || (x.exp - y.exp > divisor_bits
                    && leading - self.precision() as i64 >= divisor_bits))
        {
            // For an inexact quotient q truncated after scaling the
            // numerator, q times the odd divisor differs from the scaled
            // numerator by a nonzero remainder. Its trailing zeros are
            // those of q, fewer than divisor_bits. All rounding boundaries
            // (including midpoints) are multiples of 2^divisor_bits here,
            // so the omitted fraction cannot cross or leave a boundary.
            return self.div(x, y);
        }
        match x.checked_div_int(y) {
            Ok(q) => self.round(&q),
            Err(_) => self.storage(),
        }
    }

    /// Truncated quotient and its signed remainder, rounded independently.
    pub fn div_rem(&mut self, x: &Float, y: &Float) -> (Float, Float) {
        (self.div_int(x, y), self.rem(x, y))
    }

    /// Remainder after division rounded to the nearest integer, ties to even.
    pub fn rem_near(&mut self, x: &Float, y: &Float) -> Float {
        if !x.is_finite() || !y.is_finite() || y.is_zero() {
            return self.rem(x, y);
        }
        match x.checked_rem_near(y) {
            Ok(r) => self.round(&r),
            Err(_) => self.storage(),
        }
    }

    /// Remainder after division with the integer quotient truncated
    /// toward zero. Only the remainder is rounded.
    pub fn rem(&mut self, x: &Float, y: &Float) -> Float {
        if let Some(nan) = self.nan(&[x, y]) {
            return nan;
        }
        if x.is_infinite() || y.is_zero() {
            return self.invalid();
        }
        if y.is_infinite() || x.cmp_abs(y).is_lt() {
            return self.round(x);
        }
        if x.exp <= y.exp {
            let divisor = &y.sig << (y.exp - x.exp);
            return self.finish(x.neg, &x.sig % divisor, x.exp, false);
        }
        // Reduce the power of two modulo the divisor without constructing
        // the quotient or allocating in proportion to the exponent gap.
        let power = BigUint::from((x.exp - y.exp) as u64);
        let scale = BigUint::from(2u8).modpow(&power, &y.sig);
        self.finish(x.neg, (&x.sig * scale) % &y.sig, y.exp, false)
    }

    /// Scale nonzero magnitudes so the quotient has at least p+1 bits.
    /// The remainder distinguishes an exact midpoint from a larger tail.
    fn quotient(&mut self, neg: bool, n: &BigUint, d: &BigUint, exp: i64) -> Float {
        if *d == BigUint::ONE {
            return self.finish(neg, n.clone(), exp, false);
        }
        let diff = n.bits() as i64 - d.bits() as i64;
        if !self.exact && exp + diff - 1 > self.exponents().1 {
            return self.overflow(neg);
        }
        let shift = self.precision() as i64 + 1 - diff;
        if self.exact || shift >= Self::PROBE_BITS {
            // The significands are odd, so a remaining denominator cannot
            // be absorbed into the binary exponent. Try compact exact
            // division before building a large numerator.
            let (q, r) = n.div_rem(d);
            if r == BigUint::ZERO {
                return self.finish(neg, q, exp, false);
            }
            if self.exact {
                return self.invalid();
            }
        }
        if shift > 0 && !Self::fits_shift(n.bits(), shift) {
            return self.storage();
        }
        let (q, r) = if shift >= 0 {
            (n << shift).div_rem(d)
        } else {
            n.div_rem(&(d << -shift))
        };
        self.finish(neg, q, exp - shift, r != BigUint::ZERO)
    }

    /// Principal square root, rounded in the selected direction.
    /// Negative zero keeps its sign. Negative nonzero inputs signal invalid.
    pub fn sqrt(&mut self, x: &Float) -> Float {
        if x.is_nan() || x.is_zero() {
            return self.round(x);
        }
        if x.neg {
            return self.invalid();
        }
        if x.is_infinite() {
            return Float::INFINITY;
        }
        let adjusted = x.adjusted().div_euclid(2);
        if !self.exact && adjusted > self.exponents().1 {
            return self.overflow(false);
        }
        // Use an even exponent for the radicand. The integer root retains
        // a guard bit, and the square test supplies the sticky bit.
        let exp = adjusted - self.precision() as i64;
        let exp = exp.min(x.exp.div_euclid(2));
        let shift = x.exp - 2 * exp;
        if self.exact || shift >= Self::PROBE_BITS {
            if x.exp % 2 == 0 {
                let q = x.sig.sqrt();
                if &q * &q == x.sig {
                    return self.finish(false, q, x.exp / 2, false);
                }
            }
            if self.exact {
                return self.invalid();
            }
        }
        if !Self::fits_shift(x.sig.bits(), shift) {
            return self.storage();
        }
        let n = &x.sig << shift;
        let q = n.sqrt();
        let tail = &q * &q != n;
        self.finish(false, q, exp, tail)
    }
}

impl Context {
    /// Product without intermediate exponent or precision checks.
    pub(crate) fn product(&mut self, x: &Float, y: &Float) -> Float {
        if x.is_finite() && y.is_finite() {
            Float::finite(x.neg ^ y.neg, &x.sig * &y.sig, x.exp + y.exp)
        } else {
            self.mul(x, y)
        }
    }

    /// Sum of two products with one final rounding.
    pub fn mul_add_mul(&mut self, a: &Float, b: &Float, c: &Float, d: &Float) -> Float {
        let x = self.product(a, b);
        let y = self.product(c, d);
        self.add(&x, &y)
    }

    /// Difference of two products with one final rounding.
    pub fn mul_sub_mul(&mut self, a: &Float, b: &Float, c: &Float, d: &Float) -> Float {
        let x = self.product(a, b);
        let y = self.product(c, d);
        self.sub(&x, &y)
    }
}
