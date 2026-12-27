//! Nonnegative continued fraction recurrences, shared by both storage policies.

use core::ops::Bound;

use super::{Wide, divide, greater};
#[cfg(feature = "alloc")]
use crate::BigUint;

/// Operations on the bounded recurrence. An open interval can require
/// the mediant of its endpoints, at most 257 bits for 256-bit inputs.
mod fixed {
    use super::{Wide, divide, greater};
    /// Context inputs have up to 512 bits. Weights have up to 256.
    pub(super) const fn heavier(a: &Wide, b: &Wide, c: &Wide, d: &Wide) -> bool {
        let l: ruint::aliases::U1024 = a.widening_mul(*b);
        let r: ruint::aliases::U1024 = c.widening_mul(*d);
        r.checked_sub(l).is_none()
    }
    /// Subtract a known smaller or equal component.
    pub(super) const fn sub(a: &Wide, b: &Wide) -> Wide {
        a.wrapping_sub(*b)
    }
    /// Unsigned quotient and remainder.
    pub(super) const fn qr(a: &Wide, b: &Wide) -> (Wide, Wide) {
        divide(*a, *b)
    }
    /// Compare without narrowing.
    pub(super) const fn gt(a: &Wide, b: &Wide) -> bool {
        greater(*a, *b)
    }
    /// Zero test.
    pub(super) const fn zero(a: &Wide) -> bool {
        a.bit_len() == 0
    }
    /// Multiply and add a continuant.
    pub(super) const fn step(a: &Wide, x: &Wide, y: &Wide) -> Wide {
        a.wrapping_mul(*x).wrapping_add(*y)
    }
}

#[cfg(feature = "alloc")]
/// Exact arbitrary-precision recurrence operations.
mod big {
    use num_integer::Integer;

    use super::BigUint;
    /// Compare exact weighted residuals.
    pub(super) fn heavier(a: &BigUint, b: &BigUint, c: &BigUint, d: &BigUint) -> bool {
        a * b > c * d
    }
    /// Subtract a known smaller or equal component.
    pub(super) fn sub(a: &BigUint, b: &BigUint) -> BigUint {
        a - b
    }
    /// Unsigned quotient and remainder.
    pub(super) fn qr(a: &BigUint, b: &BigUint) -> (BigUint, BigUint) {
        a.div_rem(b)
    }
    /// Compare without narrowing.
    pub(super) fn gt(a: &BigUint, b: &BigUint) -> bool {
        a > b
    }
    /// Zero test.
    pub(super) fn zero(a: &BigUint) -> bool {
        *a == BigUint::ZERO
    }
    /// Multiply and add a continuant.
    pub(super) fn step(a: &BigUint, x: &BigUint, y: &BigUint) -> BigUint {
        a * x + y
    }
}

/// Split a finite bound into its value and whether it is open.
pub(super) const fn endpoint<T: Copy>(x: Bound<T>) -> Option<(T, bool)> {
    match x {
        Bound::Included(value) => Some((value, false)),
        Bound::Excluded(value) => Some((value, true)),
        Bound::Unbounded => None,
    }
}

/// Consume the common prefix until the interval contains an integer.
/// Taking reciprocal tails reverses the two endpoints.
macro_rules! simplest {
    ($name:ident,$ops:ident,$t:ty,$one:expr,$zero:expr,$($q:tt)*)=>{
        /// Minimum denominator, then minimum numerator magnitude.
        pub(super) $($q)* fn $name(
            mut a: $t, mut b: $t, mut c: $t, mut d: $t,
            mut lo_open: bool, mut hi_open: bool,
        ) -> ($t, $t) {
            use $ops::{gt, qr, step, zero};
            let (mut p, mut u, mut q, mut v) = ($one, $zero, $zero, $one);
            loop {
                let (x, r) = qr(&a, &b);
                if zero(&r) && !lo_open {
                    return (step(&x, &p, &u), step(&x, &q, &v));
                }
                let k = step(&$one, &x, &$one);
                // A reciprocal of an excluded zero gives an infinite upper bound.
                if zero(&d) {
                    return (step(&k, &p, &u), step(&k, &q, &v));
                }
                let (y, s) = qr(&c, &d);
                if gt(&y, &x) && (!hi_open || !zero(&s) || gt(&y, &k)) {
                    return (step(&k, &p, &u), step(&k, &q, &v));
                }
                (p, u) = (step(&x, &p, &u), p);
                (q, v) = (step(&x, &q, &v), q);
                // If the excluded upper endpoint is x+1 its tail is 1.
                (a, b, c, d) = if zero(&s) { ($one, $one, b, r) } else { (d, s, b, r) };
                (lo_open, hi_open) = (hi_open, lo_open);
            }
        }
    };
}
simplest!(interval, fixed, Wide, Wide::ONE, Wide::ZERO, const);
#[cfg(feature = "alloc")]
simplest!(
    big_interval,
    big,
    BigUint,
    BigUint::from(1u8),
    BigUint::ZERO,
);

use super::RationalRounding;
use crate::ConversionError;

/// Cap both coordinates of each continuant. At the first clipped step
/// the two remaining neighbors exclude every admissible interior point.
/// Residual magnitudes a,b decrease throughout, even for huge quotients.
macro_rules! bounds {
    ($name:ident,$ops:ident,$t:ty,$one:expr,$zero:expr,$($q:tt)*)=>{
        /// Return magnitudes. A directed choice may have no finite candidate.
        pub(super) $($q)* fn $name(
            mut a: $t,
            mut b: $t,
            n: $t,
            d: $t,
            neg: bool,
            mode: RationalRounding,
        ) -> Result<($t, $t), ConversionError> {
            use $ops::{gt, heavier, qr, step, sub, zero};
            if zero(&d) {
                return Err(ConversionError::Invalid);
            }
            let (mut p, mut u, mut q, mut v) = ($one, $zero, $zero, $one);
            let mut lower = !neg;
            loop {
                let (mut k, r) = qr(&a, &b);
                let mut clipped = false;
                if !zero(&p) {
                    let cap = qr(&sub(&n, &u), &p).0;
                    if gt(&k, &cap) {
                        k = cap;
                        clipped = true;
                    }
                }
                if !zero(&q) {
                    let cap = qr(&sub(&d, &v), &q).0;
                    if gt(&k, &cap) {
                        k = cap;
                        clipped = true;
                    }
                }
                let x = step(&k, &p, &u);
                let y = step(&k, &q, &v);
                if clipped {
                    let candidate = match mode {
                        RationalRounding::Floor => lower,
                        RationalRounding::Ceiling => !lower,
                        RationalRounding::Nearest => {
                            let residual = sub(&a, &step(&k, &b, &$zero));
                            zero(&q)
                                || !zero(&y)
                                    && (heavier(&b, &y, &residual, &q)
                                        || (!heavier(&residual, &q, &b, &y)
                                            && (gt(&q, &y) || (!gt(&y, &q) && lower))))
                        }
                    };
                    return if candidate && zero(&y) {
                        Err(ConversionError::Range)
                    } else if candidate {
                        Ok((x, y))
                    } else if zero(&q) {
                        Err(ConversionError::Range)
                    } else {
                        Ok((p, q))
                    };
                }
                if zero(&r) {
                    return Ok((x, y));
                }
                (p, u, q, v) = (x, p, y, q);
                (a, b) = (b, r);
                lower = !lower;
            }
        }
    };
}
bounds!(bounded, fixed, Wide, Wide::ONE, Wide::ZERO, const);
#[cfg(feature = "alloc")]
bounds!(big_bounded, big, BigUint, BigUint::from(1u8), BigUint::ZERO,);

/// The same budget recurrence for the full numerator and denominator
/// of a sum of two bounded products.
mod fused {
    use ruint::aliases::{U1024, U2048};

    /// Residuals have at most 1024 bits and weights have at most 256.
    pub(super) fn heavier(a: &U1024, b: &U1024, c: &U1024, d: &U1024) -> bool {
        let left: U2048 = a.widening_mul(*b);
        let right: U2048 = c.widening_mul(*d);
        left > right
    }
    /// The subtrahend never exceeds the minuend.
    pub(super) fn sub(a: &U1024, b: &U1024) -> U1024 {
        *a - *b
    }
    /// Unsigned quotient and remainder.
    pub(super) fn qr(a: &U1024, b: &U1024) -> (U1024, U1024) {
        a.div_rem(*b)
    }
    /// Compare full components.
    pub(super) fn gt(a: &U1024, b: &U1024) -> bool {
        a > b
    }
    /// Test a residual or denominator.
    pub(super) fn zero(a: &U1024) -> bool {
        *a == U1024::ZERO
    }
    /// The clipped continuant fits its budget. For a residual, a*x is
    /// bounded by the current dividend and y is zero.
    pub(super) fn step(a: &U1024, x: &U1024, y: &U1024) -> U1024 {
        *a * *x + *y
    }
}
use ruint::aliases::U1024;
bounds!(fused_bounded, fused, U1024, U1024::ONE, U1024::ZERO,);
