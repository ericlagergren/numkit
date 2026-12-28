//! Exact signed fixed-point arithmetic in wider formats.
//!
//! A sum or difference of two signed n-bit coefficients fits n+1 signed
//! bits. Products fit 2n, including MIN × MIN. A sum of two i16 scales
//! always fits i32. No operation here shifts or rounds a coefficient.

use super::{Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Scaled96, Scaled128, Scaled256};
use crate::limbs;

impl<const S: i16> Fixed32<S> {
    /// Add exactly at this scale in a signed 64-bit coefficient.
    pub const fn widening_add(self, rhs: Self) -> Fixed64<S> {
        Fixed64::from_raw(self.raw() as i64 + rhs.raw() as i64)
    }

    /// Subtract exactly at this scale in a signed 64-bit coefficient.
    pub const fn widening_sub(self, rhs: Self) -> Fixed64<S> {
        Fixed64::from_raw(self.raw() as i64 - rhs.raw() as i64)
    }

    /// Multiply exactly, storing the full sum of both input scales.
    pub const fn widening_mul<const B: i16>(self, rhs: Fixed32<B>) -> Scaled96 {
        Scaled96::pack(self.raw() as i128 * rhs.raw() as i128, S as i32 + B as i32)
    }
}

impl<const S: i16> Fixed64<S> {
    /// Add exactly at this scale in a signed 96-bit coefficient.
    pub const fn widening_add(self, rhs: Self) -> Fixed96<S> {
        Fixed96::pack(self.raw() as i128 + rhs.raw() as i128)
    }

    /// Subtract exactly at this scale in a signed 96-bit coefficient.
    pub const fn widening_sub(self, rhs: Self) -> Fixed96<S> {
        Fixed96::pack(self.raw() as i128 - rhs.raw() as i128)
    }

    /// Multiply exactly, storing the full sum of both input scales.
    pub const fn widening_mul<const B: i16>(self, rhs: Fixed64<B>) -> Scaled128 {
        Scaled128::new(self.raw() as i128 * rhs.raw() as i128, S as i32 + B as i32)
    }
}

impl<const S: i16> Fixed96<S> {
    /// Add exactly at this scale in a signed 128-bit coefficient.
    pub const fn widening_add(self, rhs: Self) -> Fixed128<S> {
        Fixed128::from_raw(self.raw() + rhs.raw())
    }

    /// Subtract exactly at this scale in a signed 128-bit coefficient.
    pub const fn widening_sub(self, rhs: Self) -> Fixed128<S> {
        Fixed128::from_raw(self.raw() - rhs.raw())
    }

    /// Multiply exactly, storing the full sum of both input scales.
    pub const fn widening_mul<const B: i16>(self, rhs: Fixed96<B>) -> Scaled256 {
        product(self.raw(), rhs.raw(), S as i32 + B as i32)
    }
}

impl<const S: i16> Fixed128<S> {
    /// Add exactly at this scale in a signed 256-bit coefficient.
    pub const fn widening_add(self, rhs: Self) -> Fixed256<S> {
        // Sign extension makes the low four words the signed result,
        // regardless of the unsigned carry.
        let a = Fixed256::<S>::from_i128(self.raw()).raw();
        let b = Fixed256::<S>::from_i128(rhs.raw()).raw();
        Fixed256::from_raw(limbs::add(a, b, false).0)
    }

    /// Subtract exactly at this scale in a signed 256-bit coefficient.
    pub const fn widening_sub(self, rhs: Self) -> Fixed256<S> {
        let a = Fixed256::<S>::from_i128(self.raw()).raw();
        let b = Fixed256::<S>::from_i128(rhs.raw()).raw();
        Fixed256::from_raw(limbs::sub(a, b, false).0)
    }

    /// Multiply exactly, storing the full sum of both input scales.
    pub const fn widening_mul<const B: i16>(self, rhs: Fixed128<B>) -> Scaled256 {
        product(self.raw(), rhs.raw(), S as i32 + B as i32)
    }
}

/// Multiply unsigned magnitudes before applying the sign. The largest
/// possible magnitude is 2^254, so both signs fit in four words.
const fn product(x: i128, y: i128, scale: i32) -> Scaled256 {
    let ([a, b], [c, d]) = limbs::mul(
        limbs::unpair(x.unsigned_abs()),
        limbs::unpair(y.unsigned_abs()),
    );
    let m = [a, b, c, d];
    let words = if (x < 0) != (y < 0) {
        limbs::sub([0; 4], m, false).0
    } else {
        m
    };
    Scaled256::new(words, scale)
}
