//! Exact products and square roots on a binary output grid.

use core::cmp::Ordering;

use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, Zero};

use crate::{Binary, Context, Error, Rounded, zero};

impl Context {
    /// Round x × y + z once. The unrounded product can be outside the
    /// exponent range when cancellation brings the result back inside it.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Range`] if the final rounded result is out of range.
    pub fn mul_add(self, x: &Binary, y: &Binary, z: &Binary) -> Result<Rounded, Error> {
        if x.significand.is_zero() || y.significand.is_zero() {
            return self.round(z);
        }
        if z.significand.is_zero() {
            return self.mul(x, y);
        }
        let e = x.exponent + y.exponent;
        let low = e.min(z.exponent);
        let sign = if x.negative != y.negative {
            Sign::Minus
        } else {
            Sign::Plus
        };
        let product = (&x.significand * &y.significand) << (e - low) as u32;
        let sum = BigInt::from_biguint(sign, product) + z.aligned(low);
        let (sign, magnitude) = sum.into_parts();
        self.dyadic(sign == Sign::Minus, magnitude, i64::from(low))
    }

    /// Round the nonnegative square root once, including exact halfway cases.
    ///
    /// # Errors
    ///
    /// Negative inputs give [`Error::Domain`].
    pub fn sqrt(self, x: &Binary) -> Result<Rounded, Error> {
        if x.negative {
            return Err(Error::Domain);
        }
        self.root(&x.significand, x.exponent)
    }

    /// Round √(x² + y²) once. Both squares and their sum are exact even
    /// when they would exceed the exponent range as standalone results.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Range`] if the final rounded result is out of range.
    pub fn hypot(self, x: &Binary, y: &Binary) -> Result<Rounded, Error> {
        if x.significand.is_zero() || y.significand.is_zero() {
            let a = if x.significand.is_zero() { y } else { x };
            return self.dyadic(false, a.significand.clone(), i64::from(a.exponent));
        }
        let low = x.exponent.min(y.exponent);
        // Before addition the highest possible bit is 65,537 and the
        // lowest is -81,918. The carry adds at most one bit.
        let square =
            |a: &Binary| (&a.significand * &a.significand) << (2 * (a.exponent - low)) as u32;
        self.root(&(square(x) + square(y)), 2 * low)
    }

    // Let u = 2^unit be the spacing in the binade of the exact root.
    // Compute g = floor(2 sqrt(n 2^e) / u). The last bit of g is the
    // guard bit. A right shift of the radicand preserves floor(sqrt),
    // but any lost bit excludes both an exact answer and an exact tie.
    fn root(self, n: &BigUint, e: i32) -> Result<Rounded, Error> {
        let Some(zeros) = n.trailing_zeros() else {
            return Ok(zero());
        };
        let leading = (n.bits() as i32 - 1 + e).div_euclid(2);
        let unit = leading + 1 - self.bits as i32;
        let shift = e + 2 - 2 * unit;
        let (scaled, lost) = if shift >= 0 {
            (n << shift as u32, false)
        } else {
            (n >> (-shift) as u32, zeros < (-shift) as u64)
        };
        let g = floor_root(&scaled);
        let exact = !lost && &g * &g == scaled;
        let half = match (g.bit(0), exact) {
            (false, true) => None,
            (false, false) => Some(Ordering::Less),
            (true, true) => Some(Ordering::Equal),
            (true, false) => Some(Ordering::Greater),
        };
        self.finish(false, g >> 1u32, i64::from(unit), half)
    }
}

// Positive input of at most 2p + 2 bits. Integer Newton iteration from
// an upper bound decreases strictly until floor(sqrt(n)) is reached.
fn floor_root(n: &BigUint) -> BigUint {
    let mut g = BigUint::one() << n.bits().div_ceil(2);
    loop {
        let next = (&g + n / &g) >> 1u32;
        if next >= g {
            return g;
        }
        g = next;
    }
}
